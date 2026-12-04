//! The launch rail: it holds the rocket until the thrust overcomes its weight, then guides it
//! along its length, at an elevation that a Monte Carlo analysis disperses.

use nalgebra::{UnitQuaternion, Vector3};
use retens::{
    builtin::{math::linalg::dot, physics::qty::vector::QuaternionOrder},
    prelude::*,
    si::angle::radian,
};

/// The distance the rocket travels along the rail before it flies free.
pub const RAIL_LENGTH: Length = q!(length: 5.0 meter);
/// The elevation of the rail above the horizon.
pub const RAIL_ELEVATION: Random<Angle> =
    Random::gaussian(q!(angle: 85.0 degree), q!(angle: 1.0 degree));
/// The azimuth of the rail, from North toward East.
pub const RAIL_AZIMUTH: Random<Angle> =
    Random::gaussian(q!(angle: 0.0 degree), q!(angle: 1.0 degree));

/// A straight rail from the origin, along which the rocket slides with its nose forward.
#[derive(Clone, Copy, Debug)]
pub struct LaunchRail {
    /// The attitude of a rocket on the rail, Body -> NED
    attitude: UnitQuaternion<Scalar>,
    /// The unit vector along the rail, toward its top end, in NED
    direction: UVector3<Ratio>,
    length: Length,
}

impl LaunchRail {
    pub fn new(elevation: Angle, azimuth: Angle, length: Length) -> Self {
        // Yawed by the azimuth, then pitched up by the elevation, so that body X, out of the
        // nose, runs along the rail
        let attitude = UnitQuaternion::from_euler_angles(
            0.0,
            elevation.get::<radian>(),
            azimuth.get::<radian>(),
        );
        let direction = UVector3::<Ratio>::from_base(attitude * Vector3::x());

        Self {
            attitude,
            direction,
            length,
        }
    }

    /// The attitude quaternion of a rocket on the rail, Body -> NED, as the state holds it.
    pub fn attitude(&self) -> UVector4<Ratio> {
        UVector4::from_quaternion(&self.attitude, QuaternionOrder::WIJK)
    }

    /// Whether the rocket at `p` is still on the rail.
    pub fn holds(&self, p: UVector3<Length>) -> bool {
        dot(&p, &self.direction) < self.length
    }

    /// The net force on a rocket on the rail, of mass `mass`, moving at `v`, under the applied
    /// `force`: the rail takes up all of it but the component along the rail, and that too while
    /// the rocket rests on it and is pushed back, until the thrust overcomes the weight.
    pub fn constrain(&self, force: UVector3<Force>, v: UVector3<Velocity>) -> UVector3<Force> {
        let along = dot(&force, &self.direction);
        let speed = dot(&v, &self.direction);

        let resting = speed <= Velocity::ZERO && along < Force::ZERO;
        let along = if resting { Force::ZERO } else { along };

        self.direction * along
    }
}
