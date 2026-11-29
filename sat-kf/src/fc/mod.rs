use retens::{
    builtin::math::differentiation::{BroydenJacobian, Refresh},
    prelude::*,
};
use retens_optimization::estimation::ExtendedKalmanFilter;

use crate::{EPOCH, dispersions, plant::PlantOutput};

mod dynamics;
mod pseudorange;

const FLIGHT_COMPUTER_FREQUENCY: Frequency = from_base(1.0);

/// The estimate of the position in the ECI frame.
#[retens_api(
    frequency = FLIGHT_COMPUTER_FREQUENCY,
    initial = dispersions::initial_position_eci().nominal
)]
pub fn flight_computer(sim: &Simulation, from_plant: PlantOutput) -> UVector3<Length> {
    // Just include the navigation model using an extended kalman filter
    let kf = memory!(ExtendedKalmanFilter::new(
        sim.time(),
        pseudorange::initial_guess(),
        pseudorange::initial_covariance()
    ));
    let mut kf = kf.get_mut();

    // The Jacobian of the dynamics, which the covariance is propagated with
    let jacobian = memory!(BroydenJacobian::new(dynamics::scale(), Refresh::default()));

    // Prediction, along the dynamics of the orbit and of the clock
    let dt: Time = 1.0 / FLIGHT_COMPUTER_FREQUENCY;
    kf.propagate(
        sim.time(),
        |time, x| dynamics::dynamics(EPOCH + time, x),
        |time, x| {
            jacobian
                .get_mut()
                .at(|x| dynamics::dynamics(EPOCH + time, x), x)
        },
        &pseudorange::process_noise(dt),
        rk4(dt),
    );

    let mut measurements = from_plant.measurements;
    record!("sat_count", measurements.len() as Scalar);
    if measurements.len() > pseudorange::MAX_SUPPORTED_SATS {
        log!(
            warn,
            "ignoring the measurements past the supported number of satellites"
        );
        measurements.truncate(pseudorange::MAX_SUPPORTED_SATS);
    }

    // Correction
    let result = kf.update(
        &pseudorange::observations(&measurements),
        pseudorange::get_model(&measurements),
        pseudorange::get_jacobian(&measurements),
        &pseudorange::measurement_noise(),
    );
    if let Err(error) = result {
        log!(warn, "the filter update failed: {error:?}");
    }

    let position: UVector3<Length> = kf.state().slice::<0, 3>().into();
    let velocity: UVector3<Velocity> = kf.state().slice::<3, 3>().into();
    let clock_bias: Time = kf.state().get::<6>();
    let clock_drift: Ratio = kf.state().get::<7>();
    record!("pos_estimate", position);
    record!("vel_estimate", velocity);
    record!("clock_bias_estimate", clock_bias);
    record!("clock_drift_estimate", clock_drift);

    position
}
