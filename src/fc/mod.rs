use retens::prelude::*;
use retens_optimization::estimation::ExtendedKalmanFilter;
use uom::ConstZero;

use crate::{EPOCH, dispersions, plant::PlantOutput};

mod dynamics;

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

    // Prediction, along the dynamics of the orbit and of the clock
    let dt: Time = sim.time() - kf.time();
    if dt > Time::ZERO {
        kf.propagate(
            sim.time(),
            |time, x| dynamics::dynamics(EPOCH + time, x),
            |_, x| dynamics::jacobian(x),
            &pseudorange::process_noise(dt),
            rk4(dt),
        );
    }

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

mod pseudorange {
    use retens::builtin::math::linalg::*;
    use retens::builtin::physics::constants::fundamental::universal::speed_of_light;
    use retens::prelude::*;
    use uom::ConstZero;
    use uom::typenum::P2;

    use crate::dispersions;
    use crate::plant::GnssSensorMeasurement;

    pub const MAX_SUPPORTED_SATS: usize = 32;

    /// The position and the velocity in the ECI frame, and the bias and the drift of the clock.
    pub type X = axis![Length: 3, Velocity: 3, Time: 1, Ratio: 1];
    type Y = Same<Length>;

    pub fn initial_guess() -> QVector<X, 8> {
        let pos_guess = dispersions::initial_position_eci().nominal;
        let vel_guess = dispersions::initial_velocity_eci().nominal;

        pos_guess
            .concat(&vel_guess)
            .concat(&UVector1::new(Time::ZERO))
            .concat(&UVector1::new(Ratio::ZERO))
    }

    pub fn initial_covariance() -> QMatrix<X, <X as Axis<8>>::Inv, 8, 8> {
        let pos_std: Length = q!(length: 3.0 meter);
        let vel_std: Velocity = q!(velocity: 20.0 meter_per_second);
        let bias_std: Time = q!(time: 1.0e-3 second);
        let drift_std: Ratio = q!(ratio: 1.0e-7 ratio);

        let pos_var = pos_std.powi(P2::new());
        let vel_var = vel_std.powi(P2::new());
        let bias_var = bias_std.powi(P2::new());
        let drift_var = drift_std.powi(P2::new());

        QMatrix::from_diagonal(&QVector::from((
            pos_var, pos_var, pos_var, vel_var, vel_var, vel_var, bias_var, drift_var,
        )))
    }

    /// The covariance of what the dynamics leave out over `dt`: white noise on the acceleration
    /// and on the clock, integrated into the states.
    pub fn process_noise(dt: Time) -> QMatrix<X, <X as Axis<8>>::Inv, 8, 8> {
        // Square roots of the spectral densities, in base SI units
        // The gravity above the degree of the filter, in m/s^1.5, tuned in simulation
        const ACCELERATION: Scalar = 3.0e-3;
        // The noise of the frequency of the clock, in s^0.5
        const CLOCK_BIAS: Scalar = 1.0e-9;
        // The wander of the frequency of the clock, in s^-0.5
        const CLOCK_DRIFT: Scalar = 1.0e-11;

        let dt: Scalar = dt.value;
        let acc = ACCELERATION * ACCELERATION;
        let bias = CLOCK_BIAS * CLOCK_BIAS;
        let drift = CLOCK_DRIFT * CLOCK_DRIFT;

        // Filled in base SI units, as the entries have different quantities
        let mut noise = QMatrix::<X, <X as Axis<8>>::Inv, 8, 8>::zeros().to_base();

        for i in 0..3 {
            noise[(i, i)] = acc * dt.powi(3) / 3.0;
            noise[(i, i + 3)] = acc * dt.powi(2) / 2.0;
            noise[(i + 3, i)] = acc * dt.powi(2) / 2.0;
            noise[(i + 3, i + 3)] = acc * dt;
        }
        noise[(6, 6)] = bias * dt + drift * dt.powi(3) / 3.0;
        noise[(6, 7)] = drift * dt.powi(2) / 2.0;
        noise[(7, 6)] = drift * dt.powi(2) / 2.0;
        noise[(7, 7)] = drift * dt;

        QMatrix::from_base(noise)
    }

    /// The covariance of the noise of the observations. The rows without a measurement have it
    /// too, which keeps the covariance of the innovation invertible.
    pub fn measurement_noise()
    -> QMatrix<Y, <Y as Axis<MAX_SUPPORTED_SATS>>::Inv, MAX_SUPPORTED_SATS, MAX_SUPPORTED_SATS>
    {
        // The un-modeled effects on the pseudorange, and the error of the GNSS position
        let range_std: Length = q!(length: 10.0 meter);
        let gnss_pos_std: Length = q!(length: 1.0 meter);

        let var = range_std.powi(P2::new()) + gnss_pos_std.powi(P2::new());

        QMatrix::from_diagonal(&UVector::from([var; MAX_SUPPORTED_SATS]))
    }

    pub fn observations(
        measurements: &Vec<GnssSensorMeasurement>,
    ) -> QVector<Y, MAX_SUPPORTED_SATS> {
        let mut y = UVector::<Length, MAX_SUPPORTED_SATS>::zeros();
        for (idx, m) in measurements.iter().enumerate() {
            y[idx] = m.pseudorange;
        }

        y
    }

    /// The measurements model of GNSS observations.
    pub fn get_model(
        measurements: &Vec<GnssSensorMeasurement>,
    ) -> impl Fn(QVector<X, 8>) -> QVector<Y, MAX_SUPPORTED_SATS> {
        move |x: QVector<X, 8>| -> QVector<Y, MAX_SUPPORTED_SATS> {
            let sat_pos: UVector3<Length> = x.slice::<0, 3>().into();
            let rx_clock_bias: Time = x.get::<6>();

            let mut y = UVector::<Length, MAX_SUPPORTED_SATS>::zeros();

            for (idx, m) in measurements.iter().enumerate() {
                let tau: Time = m.pseudorange / speed_of_light();

                // Apply light travel-time offset
                let corrected_gnss_pos: UVector3<Length> = m.gnss_pos_eci - tau * m.gnss_vel_eci;
                let shifted: Length = norm(&(sat_pos - corrected_gnss_pos));

                // Clock offset (only rx for now)
                let clock_correction: Length = speed_of_light() * rx_clock_bias;

                // Relativistic error
                let relativistic_bias: Time =
                    -2.0 / speed_of_light().powi(P2::new()) * dot(&m.gnss_pos_eci, &m.gnss_vel_eci);
                let relativistic_correction: Length = speed_of_light() * relativistic_bias;

                y[idx] = shifted + clock_correction + relativistic_correction;
            }

            y
        }
    }

    /// The Jacobian of the model of [`get_model`]: a row for each measurement, and zeros after
    /// the last one.
    pub fn get_jacobian(
        measurements: &Vec<GnssSensorMeasurement>,
    ) -> impl Fn(QVector<X, 8>) -> QMatrix<Y, X, MAX_SUPPORTED_SATS, 8> {
        move |x: QVector<X, 8>| -> QMatrix<Y, X, MAX_SUPPORTED_SATS, 8> {
            let sat_pos: UVector3<Length> = x.slice::<0, 3>().into();

            // Filled in base SI units, as the columns have different quantities
            let mut h = QMatrix::<Y, X, MAX_SUPPORTED_SATS, 8>::zeros().to_base();

            for (idx, m) in measurements.iter().enumerate() {
                let tau: Time = m.pseudorange / speed_of_light();

                // Apply light travel-time offset
                let corrected_gnss_pos: UVector3<Length> = m.gnss_pos_eci - tau * m.gnss_vel_eci;
                let relative_pos: UVector3<Length> = sat_pos - corrected_gnss_pos;
                let range: Length = norm(&relative_pos);

                // Derivative by the position: the unit vector from the GNSS satellite to us
                let d_pos: UVector3<Ratio> = relative_pos / range;
                // Derivative by the clock bias
                let d_bias: Velocity = speed_of_light();

                for axis in 0..3 {
                    h[(idx, axis)] = d_pos[axis].value;
                }
                h[(idx, 6)] = d_bias.value;
            }

            QMatrix::from_base(h)
        }
    }
}
