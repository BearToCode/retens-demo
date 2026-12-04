use retens::{
    builtin::{
        math::linalg::{cross, hamilton_product, solve_positive_definite},
        physics::qty::vector::QuaternionOrder,
    },
    prelude::*,
};
use retens_aerospace::astro;

use crate::plant::aero::{AerodynamicData, REFERENCE_AREA, REFERENCE_LENGTH};

pub const STATE_SIZE: usize = 13;
/// State axis: NED position, NED velocity, Body -> NED quaternion, Body angular velocity
pub type StateAxis = axis![Length: 3, Velocity: 3, Ratio: 4, AngularVelocity: 3];
pub type StateVector = QVector<StateAxis, STATE_SIZE>;
pub type StateVectorDerivative = QVector<Derivative<StateAxis>, STATE_SIZE>;

pub fn eom(
    x: StateVector,
    force: UVector3<Force>,
    torque: UVector3<Torque>,
    mass: Mass,
    inertia: Uniform<MomentOfInertia, 3, 3>,
) -> StateVectorDerivative {
    let _: UVector3<Length> = x.slice::<0, 3>().into();
    let v: UVector3<Velocity> = x.slice::<3, 3>().into();
    let q: UVector4<Ratio> = x.slice::<6, 4>().into();
    let omega: UVector3<AngularVelocity> = x.slice::<10, 3>().into();

    let p_dot = v;
    let q_dot = 0.5
        * hamilton_product(
            &q.into(),
            &UVector4::new(AngularVelocity::ZERO, omega.x(), omega.y(), omega.z()).into(),
            QuaternionOrder::WIJK,
        );

    // `v` and `force` are in the NED frame, taken as inertial, so there is no `ω × v` term
    let v_dot = force / mass;
    let h = inertia.acting_on() * omega;
    let gyroscopic = cross(&omega, &h).convert();
    // Euler's equation, `I ω̇ = τ - ω × (I ω)`, by a Cholesky decomposition of the inertia
    let omega_dot = solve_positive_definite(&inertia.acting_on(), &(torque - gyroscopic))
        .expect("the inertia is positive definite");

    p_dot.concat(&v_dot).concat(&q_dot).concat(&omega_dot)
}

/// Gravity in the NED reference frame.
pub fn gravity(p: UVector3<Length>, m: Mass) -> UVector3<Force> {
    use astro::constants::planets::earth;

    let altitude = -p.z(); // Supposing starting from water level
    let radius = earth::EQUATORIAL_RADIUS + altitude;
    let g = earth::GM / radius.powi::<2>();

    m * g * UVector3::Z
}

/// Engine thrust in the NED reference frame.
/// `thrust_norm` is the norm of the generated thrust, while `q` is the state vector
/// quaternion, which goes from Body to NED.
pub fn thrust(thrust_norm: Force, q: UVector4<Ratio>) -> UVector3<Force> {
    // Body X points out of the nose, which the engine pushes toward
    let thrust_body = UVector3::X * thrust_norm;
    // Convert from body to NED
    let quat = q.as_quaternion(QuaternionOrder::default());
    let rotation = quat.to_rotation_matrix();
    let rotation = QRotation3::from(rotation);

    rotation * thrust_body
}

pub fn aerodynamics(aero: AerodynamicData, burning: bool) -> (UVector3<Force>, UVector3<Torque>) {
    if aero.airspeed == Velocity::ZERO {
        return (UVector3::zeros(), UVector3::zeros());
    }

    let ca = if burning {
        aero.ca_boost
    } else {
        aero.ca_coast
    };
    let p_hat = aero.roll_rate * REFERENCE_LENGTH / (2.0 * aero.airspeed);
    let q_hat = aero.pitch_rate * REFERENCE_LENGTH / (2.0 * aero.airspeed);
    let r_hat = aero.yaw_rate * REFERENCE_LENGTH / (2.0 * aero.airspeed);
    let aoa_hat = q_hat; // Approximate expression

    let f_x = -aero.dyn_pressure * REFERENCE_AREA * ca;
    let f_y = aero.dyn_pressure * REFERENCE_AREA * (aero.cy + aero.cyr * r_hat + aero.cyp * p_hat);
    let f_z =
        -aero.dyn_pressure * REFERENCE_AREA * (aero.cn + aero.cnq * q_hat + aero.cnad * aoa_hat);

    let m_x = aero.dyn_pressure
        * REFERENCE_AREA
        * REFERENCE_LENGTH
        * (aero.cll + aero.cllp * p_hat + aero.cllr * r_hat);
    let m_y = aero.dyn_pressure
        * REFERENCE_AREA
        * REFERENCE_LENGTH
        * (aero.cm + aero.cmq * q_hat + aero.cmad * aoa_hat);
    let m_z = aero.dyn_pressure
        * REFERENCE_AREA
        * REFERENCE_LENGTH
        * (aero.cln + aero.clnr * r_hat + aero.clnp * p_hat);

    let f = UVector3::new(f_x, f_y, f_z);
    let m = UVector3::new(m_x, m_y, m_z).convert();

    (f, m)
}
