mod aero;
mod dynamics;
mod mass;
mod rail;

use retens::prelude::*;

pub use dynamics::StateVector;
pub use dynamics::StateVectorDerivative;
pub use rail::{LaunchRail, RAIL_AZIMUTH, RAIL_ELEVATION, RAIL_LENGTH};

use crate::plant::aero::aero;
use crate::plant::dynamics::aerodynamics;
use crate::plant::dynamics::eom;
use crate::plant::dynamics::gravity;
use crate::plant::dynamics::thrust;
use crate::plant::mass::MASS_LOOKUP_TABLE;

pub struct PlantInput {
    pub x: StateVector,
    pub rail: LaunchRail,
}
pub struct PlantOutput {
    pub x_dot: StateVectorDerivative,
}

#[retens_api]
pub fn plant(sim: &Simulation, input: PlantInput) -> PlantOutput {
    let PlantInput { x, rail } = input;

    // State components
    let p: UVector3<Length> = x.slice::<0, 3>().into();
    let v: UVector3<Velocity> = x.slice::<3, 3>().into();
    let q: UVector4<Ratio> = x.slice::<6, 4>().into();
    let omega: UVector3<AngularVelocity> = x.slice::<10, 3>().into();

    // Mass properties
    let burn_time = sim.time();
    let mass = MASS_LOOKUP_TABLE.mass(burn_time);
    let inertia = MASS_LOOKUP_TABLE.inertia(burn_time);
    let thrust_norm = MASS_LOOKUP_TABLE.thrust(burn_time);
    let x_cg = MASS_LOOKUP_TABLE.x_cg(burn_time);

    // Aerodynamics properties
    let aero_data = aero(sim, p, v, q, omega, x_cg);

    // Forces
    let gravity = gravity(p, mass);
    let thrust = thrust(thrust_norm, q);
    let (aero_force, aero_torque) = aerodynamics(aero_data, thrust_norm > Force::ZERO);

    // The aerodynamic force is in body axes, the others in NED
    let body_to_ned = QRotation3::from(q.as_quaternion(QuaternionOrder::WIJK).to_rotation_matrix());
    let aero_force = body_to_ned * aero_force;

    let force = gravity + thrust + aero_force;
    let torque = aero_torque;

    // On the rail, the rocket only slides along it, without turning
    let on_rail = rail.holds(p);
    let (force, torque) = if on_rail {
        (rail.constrain(force, v), UVector3::zeros())
    } else {
        (force, torque)
    };

    let x_dot = eom(x, force, torque, mass, inertia);

    record!("mass", mass);
    record!("inertia", inertia);
    record!("p", p);
    record!("q", q);
    record!("gravity", gravity);
    record!("thrust", thrust);
    record!("aero_force", aero_force);
    record!("aero_torque", aero_torque);
    record!("force", force);

    PlantOutput { x_dot }
}
