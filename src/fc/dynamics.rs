//! The model of the motion of the satellite and of its clock, which the filter predicts with.

use retens::builtin::math::linalg::*;
use retens::prelude::*;
use retens_aerospace::astro::{
    constants::planets::earth,
    conversions::{ecef_to_eci, eci_to_ecef, fixed_to_geocentric},
    coordinates::Geocentric,
    earth::FINALS2000A,
    gravity::{TONGJI_GMMG2025S_4, spherical_harmonics_gravity},
    time::{Epoch, Utc},
};
use uom::ConstZero;
use uom::typenum::P3;

use super::pseudorange::X;

/// The degree of the gravity field, lower than the one of the plant, as an on-board model would be.
const GRAVITY_DEGREE: usize = 2;

/// The derivative of the state at `epoch`.
pub fn dynamics(epoch: Epoch<Utc>, x: QVector<X, 8>) -> QVector<Derivative<X>, 8> {
    let pos_eci: UVector3<Length> = x.slice::<0, 3>().into();
    let vel_eci: UVector3<Velocity> = x.slice::<3, 3>().into();
    let clock_drift: Ratio = x.get::<7>();

    let pos_ecef: UVector3<Length> =
        eci_to_ecef(epoch, &FINALS2000A).transform_position(pos_eci);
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

/// The Jacobian of [`dynamics`] by the state, with the gravity of a point mass, which is close
/// enough to carry the covariance.
pub fn jacobian(x: QVector<X, 8>) -> QMatrix<Derivative<X>, X, 8, 8> {
    let pos_eci: UVector3<Length> = x.slice::<0, 3>().into();
    let radius: Length = norm(&pos_eci);
    let direction: UVector3<Ratio> = pos_eci / radius;
    // μ / r³, per second squared
    let gradient = earth::gm() / radius.powi(P3::new());
    let gradient_scale: Scalar = gradient.value;

    // Filled in base SI units, as the entries have different quantities
    let mut a = QMatrix::<Derivative<X>, X, 8, 8>::zeros().to_base();

    for i in 0..3 {
        // The derivative of the position is the velocity
        a[(i, i + 3)] = 1.0;

        for j in 0..3 {
            let identity = if i == j { 1.0 } else { 0.0 };
            a[(i + 3, j)] =
                gradient_scale * (3.0 * direction[i].value * direction[j].value - identity);
        }
    }
    // The derivative of the clock bias is its drift
    a[(6, 7)] = 1.0;

    QMatrix::from_base(a)
}
