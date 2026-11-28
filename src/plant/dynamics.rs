use retens::{arch::simulation::State, prelude::*};
use retens_aerospace::astro::{
    constants::planets::earth,
    conversions::{
        ecef_to_eci, eci_to_ecef, fixed_to_geocentric, inertial_to_keplerian, keplerian_to_inertial,
    },
    coordinates::Geocentric,
    earth::FINALS2000A,
    gravity::{GravityModel, TONGJI_GMMG2025S_4, point_mass_gravity, spherical_harmonics_gravity},
    time::{Epoch, Utc},
};

use crate::{dispersions, gnss::GnssSatellite};

#[retens_api]
pub fn satellite_dynamics(
    sim: &Simulation,
    epoch: Epoch<Utc>,
) -> (UVector3<Length>, UVector3<Velocity>) {
    let pos_eci: State<UVector3<Length>> = state!(random!(dispersions::initial_position_eci()));
    let vel_eci: State<UVector3<Velocity>> = state!(random!(dispersions::initial_velocity_eci()));

    let pos_ecef: UVector3<Length> =
        eci_to_ecef(epoch, &FINALS2000A).transform_position(pos_eci.get());
    let pos_geocentric: Geocentric = fixed_to_geocentric(&pos_ecef);

    let acc_ecef: UVector3<Acceleration> =
        spherical_harmonics_gravity(pos_geocentric, &TONGJI_GMMG2025S_4, 4);
    let acc_eci: UVector3<Acceleration> = ecef_to_eci(epoch, &FINALS2000A).rotation * acc_ecef;

    pos_eci.derive(vel_eci.get());
    vel_eci.derive(acc_eci);

    let kep = inertial_to_keplerian(&pos_eci.get(), &vel_eci.get(), TONGJI_GMMG2025S_4.gm());

    record!("pos_eci", pos_eci.get());
    record!("vel_eci", vel_eci.get());
    record!("acc_eci", acc_eci);

    record!("kep.a", kep.a);
    record!("kep.e", kep.e);
    record!("kep.i", kep.i);
    record!("kep.omega", kep.omega);
    record!("kep.raan", kep.raan);
    record!("kep.theta", kep.theta);

    (pos_eci.get(), vel_eci.get())
}

#[retens_api]
pub fn gnss_satellite_dynamics(
    sim: &Simulation,
    sat: &GnssSatellite,
) -> (UVector3<Length>, UVector3<Velocity>) {
    let pos_eci = state!(keplerian_to_inertial(&sat.orbit, earth::gm()).0);
    let vel_eci = state!(keplerian_to_inertial(&sat.orbit, earth::gm()).1);

    let acc_eci: UVector3<Acceleration> = point_mass_gravity(pos_eci.get(), earth::gm());

    pos_eci.derive(vel_eci.get());
    vel_eci.derive(acc_eci);

    (pos_eci.get(), vel_eci.get())
}
