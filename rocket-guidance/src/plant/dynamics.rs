use retens::{
    builtin::math::linalg::{cross, hamilton_product, solve_positive_definite},
    prelude::*,
};

pub const STATE_SIZE: usize = 13;
pub type State = axis![Length: 3, Velocity: 3, Ratio: 4, AngularVelocity: 3];

pub fn eom(
    x: QVector<State, STATE_SIZE>,
    force: UVector3<Force>,
    torque: UVector3<Torque>,
    mass: Mass,
    inertia: Uniform<MomentOfInertia, 3, 3>,
) -> QVector<Derivative<State>, STATE_SIZE> {
    let _: UVector3<Length> = x.slice::<0, 3>().into();
    let v: UVector3<Velocity> = x.slice::<3, 3>().into();
    let q: UVector4<Ratio> = x.slice::<6, 4>().into();
    let omega: UVector3<AngularVelocity> = x.slice::<10, 3>().into();

    let p_dot = v;
    let q_dot = 0.5
        * hamilton_product(
            &q.into(),
            &UVector4::new(AngularVelocity::ZERO, omega.x(), omega.y(), omega.z()).into(),
        );

    let v_dot = force / mass - cross(&omega, &v);
    let h = inertia.acting_on() * omega;
    // `uom` drops the angle kind of the cross product, which a torque has
    let gyroscopic = cross(&omega, &h).convert();
    // Euler's equation, `I ω̇ = τ - ω × (I ω)`, by a Cholesky decomposition of the inertia
    let omega_dot = solve_positive_definite(&inertia.acting_on(), &(torque - gyroscopic))
        .expect("the inertia is positive definite");

    p_dot.concat(&v_dot).concat(&q_dot).concat(&omega_dot)
}
