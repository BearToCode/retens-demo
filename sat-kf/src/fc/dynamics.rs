//! The model of the motion of the satellite and of its clock, which the filter predicts with.

use retens::prelude::*;
use retens_aerospace::astro::{
    conversions::{ecef_to_eci, eci_to_ecef, fixed_to_geocentric},
    coordinates::Geocentric,
    earth::FINALS2000A,
    gravity::{TONGJI_GMMG2025S_4, spherical_harmonics_gravity},
    time::{Epoch, Utc},
};
use uom::ConstZero;

use super::pseudorange::X;

/// The degree of the gravity field, lower than the one of the plant, as an on-board model would be.
const GRAVITY_DEGREE: usize = 4;

/// How much each state changes the dynamics noticeably, which sets the steps of the differences.
pub fn scale() -> QVector<X, 8> {
    let pos: Length = q!(length: 1000.0 kilometer);
    let vel: Velocity = q!(velocity: 1000.0 meter_per_second);
    let bias: Time = q!(time: 1.0e-3 second);
    let drift: Ratio = q!(ratio: 1.0e-7 ratio);

    QVector::from((pos, pos, pos, vel, vel, vel, bias, drift))
}

/// The derivative of the state at `epoch`.
pub fn dynamics(epoch: Epoch<Utc>, x: QVector<X, 8>) -> QVector<Derivative<X>, 8> {
    let pos_eci: UVector3<Length> = x.slice::<0, 3>().into();
    let vel_eci: UVector3<Velocity> = x.slice::<3, 3>().into();
    let clock_drift: Ratio = x.get::<7>();

    let pos_ecef: UVector3<Length> = eci_to_ecef(epoch, &FINALS2000A).transform_position(pos_eci);
    let pos_geocentric: Geocentric = fixed_to_geocentric(&pos_ecef);

    let acc_ecef: UVector3<Acceleration> =
        spherical_harmonics_gravity(pos_geocentric, &TONGJI_GMMG2025S_4, GRAVITY_DEGREE);
    let acc_eci: UVector3<Acceleration> = ecef_to_eci(epoch, &FINALS2000A).rotation * acc_ecef;

    // The drift of the clock is modelled as constant
    vel_eci
        .concat(&acc_eci)
        .concat(&UVector1::new(clock_drift))
        .concat(&UVector1::new(Frequency::ZERO))
}
