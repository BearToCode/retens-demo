use retens::builtin::{
    math::linalg::*, physics::constants::fundamental::universal::SPEED_OF_LIGHT,
};
use retens::prelude::*;
use retens::si::ratio::ratio;
use retens_aerospace::astro::constants::planets::earth;

use crate::{
    dispersions::{
        CLOCK_FREQUENCY_RANDOM_WALK, CLOCK_INITIAL_FREQUENCY_OFFSET, CLOCK_INITIAL_TIME_OFFSET,
        UNMODELED_EFFECTS_STD,
    },
    plant::random::gaussian_rng,
};

const SENSOR_FREQUENCY: Frequency = from_base(1.0);

#[retens_api(frequency = SENSOR_FREQUENCY, initial = None)]
pub fn pseudorange(
    sim: &Simulation,
    sat_pos: UVector3<Length>,
    gnss_pos: UVector3<Length>,
    gnss_vel: UVector3<Velocity>,
    rx_clock_bias: Time,
) -> Option<Length> {
    if !can_signal_pass(sat_pos, gnss_pos) {
        return None;
    }

    // Apply light travel-time offset
    let exact: Length = norm(&(sat_pos - gnss_pos));
    let tau: Time = exact / SPEED_OF_LIGHT;
    let shifted: Length = norm(&(sat_pos - (gnss_pos - tau * gnss_vel)));

    // Clock offset (only rx for now)
    let clock_correction: Length = SPEED_OF_LIGHT * rx_clock_bias;

    // Relativistic error
    let relativistic_bias: Time = -2.0 / SPEED_OF_LIGHT.powi::<2>() * dot(&gnss_pos, &gnss_vel);
    let relativistic_correction: Length = SPEED_OF_LIGHT * relativistic_bias;

    // Remaining, un-modeled effects
    let random_error: Length = gaussian_rng(sim, Length::ZERO, UNMODELED_EFFECTS_STD);

    let measured: Length = shifted + clock_correction + relativistic_correction + random_error;
    record!("clock_correction", clock_correction);
    record!("relativistic_correction", relativistic_correction);
    record!("measured", measured);

    Some(measured)
}

fn can_signal_pass(sat_pos: UVector3<Length>, gnss_pos: UVector3<Length>) -> bool {
    let min_ray_altitude: Length = q!(length: 100.0 kilometer);

    // Estimate the minimum altitude of the traveling signal
    let r_sat_gnss: UVector3<Length> = gnss_pos - sat_pos;
    let theta: Angle = dot(
        &(sat_pos / norm(&sat_pos)).into(),
        &(r_sat_gnss / norm(&r_sat_gnss)).into(),
    )
    .acos();
    let distance_from_earth: Length = norm(&sat_pos) * theta.sin();

    // Below 90 degrees, the signal travels away from the Earth, so its lowest point is at the
    // receiver
    theta < q!(angle: 90.0 degree)
        || distance_from_earth > min_ray_altitude + earth::EQUATORIAL_RADIUS
}

#[retens_api]
pub fn clock_bias(sim: &Simulation) -> Time {
    let x0: Time = random!(CLOCK_INITIAL_TIME_OFFSET);
    let y0: Ratio = random!(CLOCK_INITIAL_FREQUENCY_OFFSET);
    let q: Scalar = random!(CLOCK_FREQUENCY_RANDOM_WALK);

    let x: Delay<Time> = delay!(x0);
    let prev_time: Delay<Time> = delay!(sim.time());

    let dt: Time = sim.time() - prev_time.get();

    let y: Ratio = y0 + gaussian_rng(sim, Ratio::ZERO, Ratio::new::<ratio>(q * dt.value.sqrt()));

    let bias: Time = x.get();

    x.set(bias + y * dt);
    prev_time.set(sim.time());

    bias
}
