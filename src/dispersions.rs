//! All the uncertainties: the dispersions and the noises of the simulated truth, and in [`filter`]
//! the ones that the filter assumes, which are tuned apart and need not match them.

use retens::prelude::*;
use uom::ConstZero;

// The initial state of the satellite

pub fn initial_position_eci() -> Random<UVector3<Length>> {
    Random::gaussian(
        qvector![length: 7.0e6 meter, 0.0 meter, 0.0 meter],
        qvector![length: 3.0 meter, 3.0 meter, 3.0 meter],
    )
}

pub fn initial_velocity_eci() -> Random<UVector3<Velocity>> {
    Random::gaussian(
        qvector![velocity: 0.0 meter_per_second, 4686.0 meter_per_second, 5917.0 meter_per_second],
        qvector![velocity: 20.0 meter_per_second, 20.0 meter_per_second, 20.0 meter_per_second],
    )
}

// The clock of the receiver

pub const CLOCK_INITIAL_TIME_OFFSET: Random<Time> = Random::gaussian(Time::ZERO, from_base(1e-4));
pub const CLOCK_INITIAL_FREQUENCY_OFFSET: Random<Ratio> =
    Random::gaussian(Ratio::ZERO, from_base(1e-7));
pub const CLOCK_FREQUENCY_RANDOM_WALK: Random<Scalar> = Random::gaussian(0.0, 6e-10);

// The measurements

/// The effects on the pseudorange that are not modelled
pub const UNMODELED_EFFECTS_STD: Length = from_base(3.0);
/// The error of the position of a GNSS satellite
pub const GNSS_POSITION_STD: Length = from_base(0.5);
/// The error of the velocity of a GNSS satellite
pub const GNSS_VELOCITY_STD: Velocity = from_base(0.005);

/// The uncertainties that the filter assumes.
pub mod filter {
    use retens::prelude::*;

    // The initial estimate

    pub const INITIAL_POSITION_STD: Length = from_base(3.0);
    pub const INITIAL_VELOCITY_STD: Velocity = from_base(20.0);
    pub const INITIAL_CLOCK_BIAS_STD: Time = from_base(1.0e-3);
    pub const INITIAL_CLOCK_DRIFT_STD: Ratio = from_base(1.0e-7);

    // The process noise, as square roots of spectral densities in base SI units

    /// The gravity that the filter leaves out, in m/s^1.5, tuned in simulation
    pub const ACCELERATION_NOISE: Scalar = 1.0e-3;
    /// The noise of the frequency of the clock, in s^0.5
    pub const CLOCK_BIAS_NOISE: Scalar = 1.0e-8;
    /// The wander of the frequency of the clock, in s^-0.5
    pub const CLOCK_DRIFT_NOISE: Scalar = 1.0e-11;

    // The measurement noise

    pub const PSEUDORANGE_STD: Length = from_base(3.0);
    pub const GNSS_POSITION_STD: Length = from_base(0.5);
}
