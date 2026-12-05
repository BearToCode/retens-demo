use std::cell::RefCell;

use retens::{
    builtin::math::differentiation::{BroydenJacobian, Refresh},
    prelude::*,
};
use retens_optimization::estimation::ExtendedKalmanFilter;

use crate::{
    EPOCH,
    plant::{GnssSensorMeasurement, PlantOutput},
};

mod dynamics;
mod pseudorange;

const FLIGHT_COMPUTER_FREQUENCY: Frequency = q!(frequency: 1.0 hertz);

#[derive(Initial, Clone, Copy)]
#[allow(unused)]
pub struct FlightComputerOutput {
    pub position: UVector3<Length>,
    pub velocity: UVector3<Velocity>,
}

#[discrete(FLIGHT_COMPUTER_FREQUENCY)]
pub fn flight_computer(sim: &Simulation, from_plant: PlantOutput) -> FlightComputerOutput {
    let fc = memory!(FlightComputer::new(sim.time()));
    fc.get_mut().step(sim.time(), from_plant.measurements)
}

struct FlightComputer {
    kf: ExtendedKalmanFilter<pseudorange::X, 8>,
    jacobian: BroydenJacobian<pseudorange::X, Derivative<pseudorange::X>, 8, 8>,
}

impl FlightComputer {
    fn new(time: Time) -> Self {
        let kf = ExtendedKalmanFilter::new(
            time,
            pseudorange::initial_guess(),
            pseudorange::initial_covariance(),
        );
        let jacobian = BroydenJacobian::new(dynamics::scale(), Refresh::default());

        Self { kf, jacobian }
    }

    fn step(
        &mut self,
        time: Time,
        mut measurements: Vec<GnssSensorMeasurement>,
    ) -> FlightComputerOutput {
        // Prediction, from the last run to the time the measurements are taken at, along the
        // dynamics of the orbit and of the clock. The integrator wants a `Fn` jacobian, while
        // the Broyden estimate updates itself.
        let jacobian = RefCell::new(&mut self.jacobian);
        let dt: Time = 1.0 / FLIGHT_COMPUTER_FREQUENCY;
        self.kf.propagate(
            time,
            |time, x| dynamics::dynamics(EPOCH + time, x),
            |time, x| {
                jacobian
                    .borrow_mut()
                    .at(|x| dynamics::dynamics(EPOCH + time, x), x)
            },
            &pseudorange::process_noise(dt),
            rk4(dt),
        );

        record!("sat_count", measurements.len() as Scalar);
        if measurements.len() > pseudorange::MAX_SUPPORTED_SATS {
            log!(
                warn,
                "ignoring the measurements past the supported number of satellites"
            );
            measurements.truncate(pseudorange::MAX_SUPPORTED_SATS);
        }

        // Correction
        let result = self.kf.update(
            &pseudorange::observations(&measurements),
            pseudorange::get_model(&measurements),
            pseudorange::get_jacobian(&measurements),
            &pseudorange::measurement_noise(),
        );
        if let Err(error) = result {
            log!(warn, "the filter update failed: {error:?}");
        }

        let position: UVector3<Length> = self.kf.state().slice::<0, 3>().into();
        let velocity: UVector3<Velocity> = self.kf.state().slice::<3, 3>().into();
        let clock_bias: Time = self.kf.state().get::<6>();
        let clock_drift: Ratio = self.kf.state().get::<7>();

        record!("pos_estimate", position);
        record!("vel_estimate", velocity);
        record!("clock_bias_estimate", clock_bias);
        record!("clock_drift_estimate", clock_drift);

        FlightComputerOutput { position, velocity }
    }
}
