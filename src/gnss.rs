//! The Galileo constellation, from a table of orbit mean elements.

use std::sync::LazyLock;

use retens::{
    builtin::math::integration::ode::{SolveIVPOptions, solve_ivp},
    prelude::*,
};
use retens_aerospace::astro::{
    constants::planets::earth,
    conversions::{inertial_to_keplerian, keplerian_to_inertial},
    coordinates::Keplerian,
    gravity::point_mass_gravity,
    time::{Epoch, Utc},
};
use retens_optimization::{equations::root, univariate::UnivariateOptions};
use uom::{
    ConstZero,
    si::{angle::degree, length::kilometer, ratio::ratio},
};

use crate::EPOCH;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GnssSatellite<'a> {
    pub name: &'a str,
    pub object_id: &'a str,
    pub norad_id: u32,
    pub epoch: Epoch<Utc>,
    pub orbit: Keplerian,
}

pub static GNSS_SATELLITES: LazyLock<Vec<GnssSatellite<'static>>> = LazyLock::new(|| {
    let mut satellites = parse_table(GALILEO).expect("a valid embedded table");

    for sat in satellites.iter_mut().by_ref() {
        // Propagate the orbit up to the current timestamp
        let delta_time: Time = EPOCH - sat.epoch;
        let (pos_eci, vel_eci) = keplerian_to_inertial(&sat.orbit, earth::gm());
        let initial_state = pos_eci.concat(&vel_eci);

        let (final_state, _) = solve_ivp(
            |_: Time, y: QVector<axis![Length: 3, Velocity: 3], 6>| {
                let pos_eci: UVector3<Length> = y.slice::<0, 3>().into();
                let vel_eci: UVector3<Velocity> = y.slice::<3, 3>().into();

                let acc_eci: UVector3<Acceleration> = point_mass_gravity(pos_eci, earth::gm());

                let y_dot: QVector<axis![Velocity: 3, Acceleration: 3], 6> =
                    vel_eci.concat(&acc_eci);

                y_dot
            },
            [Time::ZERO, delta_time],
            initial_state,
            SolveIVPOptions {
                integrator: rk4(q!(time: 10.0 second)),
                t_eval: [],
            },
        );

        let pos_eci: UVector3<Length> = final_state.slice::<0, 3>().into();
        let vel_eci: UVector3<Velocity> = final_state.slice::<3, 3>().into();

        sat.orbit = inertial_to_keplerian(&pos_eci, &vel_eci, earth::gm());
    }

    satellites
});

/// Parses a comma-separated table whose first line names the columns, which may be in any order
/// and padded with spaces. Blank lines are skipped. The error says which line and column is wrong.
fn parse_table(table: &str) -> Result<Vec<GnssSatellite<'_>>, String> {
    let mut lines = table
        .lines()
        .enumerate()
        .filter(|(_, line)| !line.trim().is_empty());
    let (_, header) = lines.next().ok_or("empty table")?;
    let header: Vec<&str> = header.split(',').map(str::trim).collect();
    let column = |name: &str| {
        header
            .iter()
            .position(|&field| field == name)
            .ok_or_else(|| format!("missing column {name}"))
    };

    let name = column("OBJECT_NAME")?;
    let object_id = column("OBJECT_ID")?;
    let norad_id = column("NORAD_CAT_ID")?;
    let epoch = column("EPOCH_UNIX_US")?;
    let a = column("SEMI_MAJOR_AXIS_KM")?;
    let e = column("ECCENTRICITY")?;
    let i = column("INCLINATION")?;
    let raan = column("RA_OF_ASC_NODE")?;
    let omega = column("ARG_OF_PERICENTER")?;
    let mean_anomaly = column("MEAN_ANOMALY")?;

    lines
        .map(|(index, line)| {
            let line_number = index + 1;
            let fields: Vec<&str> = line.split(',').map(str::trim).collect();
            if fields.len() != header.len() {
                return Err(format!(
                    "line {line_number}: {} fields, expected {}",
                    fields.len(),
                    header.len()
                ));
            }
            let invalid =
                |c: usize| format!("line {line_number}: invalid {} `{}`", header[c], fields[c]);
            let number = |c: usize| {
                fields[c]
                    .parse::<f64>()
                    .ok()
                    .filter(|value| value.is_finite())
                    .ok_or_else(|| invalid(c))
            };

            let a: Length = Length::new::<kilometer>(number(a)? as Scalar);
            let e: Ratio = Ratio::new::<ratio>(number(e)? as Scalar);
            let i: Angle = Angle::new::<degree>(number(i)? as Scalar);
            let raan: Angle = Angle::new::<degree>(number(raan)? as Scalar);
            let omega: Angle = Angle::new::<degree>(number(omega)? as Scalar);
            let mean_anomaly: Angle = Angle::new::<degree>(number(mean_anomaly)? as Scalar);

            let theta: Angle = true_anomaly(mean_anomaly, e);

            let microseconds: i64 = fields[epoch].parse().map_err(|_| invalid(epoch))?;
            let epoch = Epoch::<Utc>::from_unix(
                microseconds.div_euclid(1_000_000),
                microseconds.rem_euclid(1_000_000) as u32 * 1_000,
            );

            Ok(GnssSatellite {
                name: fields[name],
                object_id: fields[object_id],
                norad_id: fields[norad_id].parse().map_err(|_| invalid(norad_id))?,
                epoch,
                orbit: Keplerian {
                    a,
                    e,
                    i,
                    omega,
                    raan,
                    theta,
                },
            })
        })
        .collect()
}

/// The true anomaly in `[0, 2π)` of the mean anomaly `mean`, both in radians, on an ellipse of
/// eccentricity `e`: Kepler's equation `M = E - e sin E` solved for `E` by Newton's method.
fn true_anomaly(mean: Angle, e: Ratio) -> Angle {
    let mean: Angle = mean % Angle::FULL_TURN;
    let equation = |eccentric: Angle| eccentric - Angle::from(e * eccentric.sin()) - mean;
    let radian: Angle = q!(angle: 1.0 radian);
    let mut options = UnivariateOptions::default();
    options.rel_tol = 1e-12;
    let eccentric: Angle = root(equation, [mean - radian, mean + radian], options)
        .unwrap()
        .x;

    let (sin, cos) = eccentric.sin_cos();
    ((r!(1.0) - e * e).sqrt() * sin).atan2(cos - e) % Angle::FULL_TURN
}

/// Orbit mean elements of the Galileo satellites. Angles are in degrees, the mean motion in
/// revolutions per day, and the epochs in microseconds of Unix time.
const GALILEO: &str = "
OBJECT_NAME,            OBJECT_ID, NORAD_CAT_ID, EPOCH_UNIX_US,    MEAN_MOTION, ECCENTRICITY, INCLINATION, RA_OF_ASC_NODE, ARG_OF_PERICENTER, MEAN_ANOMALY, SEMI_MAJOR_AXIS_KM, PERIGEE_ALT_KM, APOGEE_ALT_KM, EPHEMERIS_TYPE, CLASSIFICATION_TYPE, ELEMENT_SET_NO, REV_AT_EPOCH, BSTAR, MEAN_MOTION_DOT, MEAN_MOTION_DDOT, RETRIEVED_UTC
GSAT0101 (GALILEO-PFM), 2011-060A, 37846,        1795730598489600, 1.70475469,  .0002569,     56.9284,     337.3392,       316.0585,          43.9436,      29600.150,          23214.409,      23229.617,     0,              U,                   999,            9389,         0,     -.67E-6,         0,                2026-11-27T09:32:56Z
GSAT0102 (GALILEO-FM2), 2011-060B, 37847,        1795749535562112, 1.70475767,  .0004547,     56.9289,     337.3337,       312.2400,          228.0590,     29600.116,          23208.519,      23235.438,     0,              U,                   999,            9390,         0,     -.67E-6,         0,                2026-11-27T09:32:56Z
GSAT0103 (GALILEO-FM3), 2012-055A, 38857,        1795683485220192, 1.70473127,  .00021327,    55.9149,     97.0950,        279.7318,          80.2049,      29600.421,          23215.971,      23228.597,     0,              U,                   999,            8777,         0,     .16E-6,          0,                2026-11-27T09:32:56Z
GSAT0201 (GALILEO 5),   2014-050A, 40128,        1795707497726784, 1.85519516,  .16965003,    48.7028,     266.7546,       185.5803,          172.3068,     27977.492,          16852.972,      26345.737,     0,              U,                   999,            8133,         0,     -.3E-6,          0,                2026-11-27T09:32:56Z
GSAT0202 (GALILEO 6),   2014-050B, 40129,        1795729525193376, 1.85520212,  .1698107,     48.7201,     265.8310,       186.2828,          171.3319,     27977.422,          16848.419,      26350.150,     0,              U,                   999,            8350,         0,     -.3E-6,          0,                2026-11-27T09:32:56Z
GSAT0203 (GALILEO 7),   2015-017A, 40544,        1795711345935264, 1.70475832,  .0006313,     56.7204,     337.1572,       272.4727,          87.4778,      29600.108,          23203.284,      23240.658,     0,              U,                   999,            7197,         0,     -.66E-6,         0,                2026-11-27T09:32:56Z
GSAT0204 (GALILEO 8),   2015-017B, 40545,        1795733486540928, 1.70475453,  .0006131,     56.7269,     337.1695,       263.7173,          96.2348,      29600.152,          23203.867,      23240.163,     0,              U,                   999,            3502,         0,     -.67E-6,         0,                2026-11-27T09:32:56Z
GSAT0206 (GALILEO 10),  2015-045B, 40890,        1795681867276512, 1.70472959,  .00039171,    54.9005,     217.1309,       32.2422,           327.8824,     29600.441,          23210.709,      23233.898,     0,              U,                   999,            6980,         0,     .42E-6,          0,                2026-11-27T09:32:56Z
GSAT0209 (GALILEO 12),  2015-079A, 41174,        1795645701142848, 1.70474121,  .0002586,     55.9362,     96.8252,        10.5575,           349.4077,     29600.306,          23214.514,      23229.824,     0,              U,                   999,            6753,         0,     .16E-6,          0,                2026-11-27T09:32:56Z
GSAT0208 (GALILEO 11),  2015-079B, 41175,        1795614067285344, 1.70473881,  .00021626,    55.9340,     96.8319,        17.2549,           342.7118,     29600.334,          23215.795,      23228.598,     0,              U,                   999,            6794,         0,     .17E-6,          0,                2026-11-27T09:32:56Z
GSAT0211 (GALILEO 14),  2016-030A, 41549,        1795726135196928, 1.70472970,  .0004325,     55.0507,     217.2250,       12.5168,           347.5934,     29600.439,          23209.500,      23235.104,     0,              U,                   999,            6544,         0,     .38E-6,          0,                2026-11-27T09:32:56Z
GSAT0210 (GALILEO 13),  2016-030B, 41550,        1795596287662656, 1.70473393,  .00012582,    55.0507,     217.2643,       258.2673,          101.8194,     29600.390,          23218.529,      23225.978,     0,              U,                   999,            6541,         0,     .46E-6,          0,                2026-11-27T09:32:56Z
GSAT0207 (GALILEO 15),  2016-069A, 41859,        1795721712494112, 1.70474065,  .00021825,    55.6098,     96.5865,        340.3332,          19.6208,      29600.313,          23215.715,      23228.636,     0,              U,                   999,            6217,         0,     .14E-6,          0,                2026-11-27T09:32:56Z
GSAT0212 (GALILEO 16),  2016-069B, 41860,        1795607671603968, 1.70474304,  .00027499,    55.6068,     96.6178,        43.2225,           316.7584,     29600.285,          23214.008,      23230.288,     0,              U,                   999,            6240,         0,     .16E-6,          0,                2026-11-27T09:32:56Z
GSAT0213 (GALILEO 17),  2016-069C, 41861,        1795639369487328, 1.70474576,  .00019376,    55.6089,     96.6158,        297.7618,          62.1785,      29600.253,          23216.381,      23227.852,     0,              U,                   999,            6227,         0,     .15E-6,          0,                2026-11-27T09:32:56Z
GSAT0214 (GALILEO 18),  2016-069D, 41862,        1795652026634592, 1.70474417,  .0001094,     55.6076,     96.6043,        316.0383,          43.9132,      29600.272,          23218.897,      23225.373,     0,              U,                   999,            6240,         0,     .15E-6,          0,                2026-11-27T09:32:56Z
GSAT0215 (GALILEO 19),  2017-079A, 43055,        1795643645323104, 1.70473739,  .0001671,     55.0294,     217.0609,       334.3725,          25.7205,      29600.350,          23217.267,      23227.159,     0,              U,                   999,            5574,         0,     .45E-6,          0,                2026-11-27T09:32:56Z
GSAT0216 (GALILEO 20),  2017-079B, 43056,        1795567430683008, 1.70473846,  .00029347,    55.0300,     217.0852,       321.8959,          38.1838,      29600.338,          23213.514,      23230.888,     0,              U,                   999,            5574,         0,     .47E-6,          0,                2026-11-27T09:32:56Z
GSAT0217 (GALILEO 21),  2017-079C, 43057,        1795687874772192, 1.70473737,  .00031732,    55.0276,     217.0443,       345.0110,          15.0803,      29600.351,          23212.821,      23231.606,     0,              U,                   999,            5575,         0,     .42E-6,          0,                2026-11-27T09:32:56Z
GSAT0218 (GALILEO 22),  2017-079D, 43058,        1795656207134016, 1.70473805,  .00031453,    55.0280,     217.0522,       311.8721,          48.2023,      29600.343,          23212.895,      23231.516,     0,              U,                   999,            5577,         0,     .44E-6,          0,                2026-11-27T09:32:56Z
GSAT0221 (GALILEO 25),  2018-060A, 43564,        1795698596140416, 1.70475711,  .0006398,     57.1039,     337.3874,       284.0322,          75.9206,      29600.122,          23203.047,      23240.923,     0,              U,                   999,            5193,         0,     -.65E-6,         0,                2026-11-27T09:32:56Z
GSAT0222 (GALILEO 26),  2018-060B, 43565,        1795717594023840, 1.70475443,  .00060382,    57.1074,     337.3854,       263.7148,          96.2396,      29600.153,          23204.143,      23239.889,     0,              U,                   999,            5198,         0,     -.66E-6,         0,                2026-11-27T09:32:56Z
GSAT0219 (GALILEO 23),  2018-060C, 43566,        1795685980638816, 1.70475660,  .0005507,     57.1068,     337.3968,       288.2675,          71.6971,      29600.128,          23205.690,      23238.292,     0,              U,                   999,            5195,         0,     -.64E-6,         0,                2026-11-27T09:32:56Z
GSAT0220 (GALILEO 24),  2018-060D, 43567,        1795705083734112, 1.70475347,  .00058696,    57.1065,     337.3907,       284.8971,          75.0616,      29600.164,          23204.653,      23239.401,     0,              U,                   999,            5194,         0,     -.65E-6,         0,                2026-11-27T09:32:56Z
GSAT0223 (GALILEO 27),  2021-116A, 49809,        1795616749780704, 1.70475543,  .0004696,     57.0952,     337.3067,       250.6925,          292.7600,     29600.141,          23208.104,      23235.905,     0,              U,                   999,            3093,         0,     -.61E-6,         0,                2026-11-27T09:32:56Z
GSAT0224 (GALILEO 28),  2021-116B, 49810,        1795726358629056, 1.70475584,  .000396,      57.0954,     337.2709,       254.2524,          100.4423,     29600.137,          23210.278,      23233.721,     0,              U,                   999,            3097,         0,     -.66E-6,         0,                2026-11-27T09:32:56Z
GSAT0225 (GALILEO 29),  2024-079A, 59598,        1795576170886272, 1.70474340,  .00017036,    55.2308,     96.5833,        165.3543,          195.7220,     29600.281,          23217.101,      23227.186,     0,              U,                   999,            1606,         0,     .17E-6,          0,                2026-11-27T09:32:56Z
GSAT0227 (GALILEO 30),  2024-079C, 59600,        1795642546390272, 1.70474492,  .00036306,    55.2266,     96.5595,        109.0921,          250.9072,     29600.263,          23211.379,      23232.873,     0,              U,                   999,            1612,         0,     .14E-6,          0,                2026-11-27T09:32:56Z
GSAT0232 (GALILEO 32),  2024-167A, 61182,        1795586692677408, 1.70473302,  .00033054,    55.1418,     216.9001,       221.9308,          316.7174,     29600.401,          23212.480,      23232.048,     0,              U,                   999,            1362,         0,     .47E-6,          0,                2026-11-27T09:32:56Z
GSAT0226 (GALILEO 31),  2024-167B, 61183,        1795665518548416, 1.70473268,  .00003152,    55.1403,     216.8820,       133.4154,          336.4818,     29600.405,          23221.335,      23223.201,     0,              U,                   999,            1361,         0,     .44E-6,          0,                2026-11-27T09:32:56Z
GSAT0233 (GALILEO 33),  2025-302A, 67160,        1795684460145696, 1.70474255,  .00032638,    54.4477,     97.5106,        159.6052,          181.8034,     29600.291,          23212.493,      23231.814,     0,              U,                   999,            588,          0,     .14E-6,          0,                2026-11-27T09:32:56Z
GSAT0234 (GALILEO 34),  2025-302C, 67162,        1795706081393184, 1.70474275,  .000065,      54.4496,     97.5026,        211.7198,          103.3677,     29600.288,          23220.227,      23224.075,     0,              U,                   999,            594,          0,     .14E-6,          0,                2026-11-27T09:32:56Z
";
