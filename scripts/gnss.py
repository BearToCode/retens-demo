#!/usr/bin/env python3
"""
Download current orbital elements for all GNSS satellites from CelesTrak
and save them to a single CSV file. Standard library only (no sgp4, no pandas).

Usage:
    python fetch_gnss_elements.py
    python fetch_gnss_elements.py -o my_gnss.csv --include-regional

Notes:
  * CelesTrak asks users not to request the same data more than about once
    every 2 hours. Cache the CSV and reuse it.
  * The elements are SGP4-style *mean* elements. They are fine for visibility /
    DOP studies, but a plain two-body Kepler propagation of them will be off by
    several km after a day or so. For metre-level GNSS orbits, use broadcast
    ephemerides or IGS SP3 files instead.
"""
import argparse
import csv
import io
import math
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timedelta, timezone

BASE_URL = "https://celestrak.org/NORAD/elements/gp.php?GROUP={group}&FORMAT=csv"

# constellation label -> CelesTrak group name
GROUPS = {
    "GPS": "gps-ops",
    "GLONASS": "glo-ops",
    "GALILEO": "galileo",
    "BEIDOU": "beidou",
}
REGIONAL_GROUP = "gnss"  # all GNSS incl. QZSS, NavIC, SBAS; extras get label OTHER

MU_EARTH = 398600.4418  # km^3/s^2
R_EARTH = 6378.137      # km


def fetch_group(group, retries=3, timeout=30):
    """Return the list of CSV rows (dicts) for one CelesTrak group."""
    url = BASE_URL.format(group=group)
    req = urllib.request.Request(url, headers={"User-Agent": "gnss-elements-fetch/1.0"})
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                text = resp.read().decode("utf-8-sig")
            if "OBJECT_NAME" not in text.splitlines()[0]:
                raise ValueError(f"Unexpected response for group '{group}': {text[:100]!r}")
            return list(csv.DictReader(io.StringIO(text)))
        except (urllib.error.URLError, TimeoutError, ValueError, IndexError) as e:
            last_err = e
            print(f"  attempt {attempt}/{retries} failed for '{group}': {e}", file=sys.stderr)
            time.sleep(2 * attempt)
    raise RuntimeError(f"Could not fetch group '{group}': {last_err}")


def unix_microseconds(epoch):
    """Whole microseconds of Unix time of a CelesTrak epoch, an ISO 8601 date and time in UTC."""
    utc = datetime.fromisoformat(epoch).replace(tzinfo=timezone.utc)
    # Integer division of timedeltas is exact, unlike the float of datetime.timestamp()
    return (utc - datetime(1970, 1, 1, tzinfo=timezone.utc)) // timedelta(microseconds=1)


def add_derived(row):
    """Add semi-major axis, perigee and apogee altitude from mean motion and eccentricity."""
    try:
        n_rad_s = float(row["MEAN_MOTION"]) * 2.0 * math.pi / 86400.0
        ecc = float(row["ECCENTRICITY"])
        a = (MU_EARTH / n_rad_s ** 2) ** (1.0 / 3.0)
        row["SEMI_MAJOR_AXIS_KM"] = f"{a:.3f}"
        row["PERIGEE_ALT_KM"] = f"{a * (1 - ecc) - R_EARTH:.3f}"
        row["APOGEE_ALT_KM"] = f"{a * (1 + ecc) - R_EARTH:.3f}"
    except (KeyError, ValueError, ZeroDivisionError):
        row["SEMI_MAJOR_AXIS_KM"] = row["PERIGEE_ALT_KM"] = row["APOGEE_ALT_KM"] = ""
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--output", default="gnss_orbital_elements.csv", help="output CSV path")
    ap.add_argument("--include-regional", action="store_true",
                    help="also add QZSS, NavIC and other GNSS objects from CelesTrak's 'gnss' group")
    args = ap.parse_args()

    retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    all_rows, seen = [], set()

    groups = dict(GROUPS)
    if args.include_regional:
        groups["OTHER"] = REGIONAL_GROUP

    for label, group in groups.items():
        print(f"Fetching {label} ({group}) ...")
        rows = fetch_group(group)
        added = 0
        for row in rows:
            norad = row.get("NORAD_CAT_ID")
            if norad in seen:  # skip duplicates across groups
                continue
            seen.add(norad)
            row["CONSTELLATION"] = label
            row["RETRIEVED_UTC"] = retrieved
            row["EPOCH_UNIX_US"] = unix_microseconds(row.pop("EPOCH"))
            all_rows.append(add_derived(row))
            added += 1
        print(f"  {added} satellites")
        time.sleep(1)  # be polite to the server

    if not all_rows:
        sys.exit("No data retrieved.")

    # Put our columns first, then everything CelesTrak provided (original order)
    first = ["CONSTELLATION", "OBJECT_NAME", "OBJECT_ID", "NORAD_CAT_ID", "EPOCH_UNIX_US",
             "MEAN_MOTION", "ECCENTRICITY", "INCLINATION", "RA_OF_ASC_NODE",
             "ARG_OF_PERICENTER", "MEAN_ANOMALY", "SEMI_MAJOR_AXIS_KM",
             "PERIGEE_ALT_KM", "APOGEE_ALT_KM"]
    rest = [k for k in all_rows[0].keys() if k not in first and k != "RETRIEVED_UTC"]
    fields = [k for k in first if k in all_rows[0]] + rest + ["RETRIEVED_UTC"]

    with open(args.output, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(all_rows)

    print(f"\nSaved {len(all_rows)} satellites to {args.output}")


if __name__ == "__main__":
    main()