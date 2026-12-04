use retens::prelude::*;
use retens_app::Viewer;

use crate::plant::{LaunchRail, RAIL_AZIMUTH, RAIL_ELEVATION, RAIL_LENGTH, StateVector, plant};

mod lookup;
mod plant;
mod view;

fn main() -> iced::Result {
    // Run 0 is nominal, the others draw the rail elevation
    let analysis = Analysis::monte_carlo(100, 1).with_duration(q!(time: 100.0 second));
    // let config = Config::decode(include_str!("../layout.json")).expect("Invalid configuration");
    Viewer::new(analysis, model, || rk4(q!(time: 10.0 millisecond)))
        .with_environment(view::environment())
        // .with_config(config)
        .run()
}

#[retens_api]
fn model(sim: &Simulation) {
    // At rest at the foot of the rail, pointing along it
    let elevation = random!(RAIL_ELEVATION);
    let azimuth = random!(RAIL_AZIMUTH);
    let rail = LaunchRail::new(elevation, azimuth, RAIL_LENGTH);

    let x: StateVector = UVector3::<Length>::zeros()
        .concat(&UVector3::<Velocity>::zeros())
        .concat(&rail.attitude())
        .concat(&UVector3::<AngularVelocity>::zeros());
    let x = state!(x);

    let plant_output = plant(sim, plant::PlantInput { x: x.get(), rail });

    // For the view of space, which draws Z up: the model runs in NED
    let state = x.get();
    let p: UVector3<Length> = state.slice::<0, 3>().into();
    let q: UVector4<Ratio> = state.slice::<6, 4>().into();
    record!("position_enu", view::position_to_enu(p));
    record!("attitude_enu", view::attitude_to_enu(q));

    // Stop at landing
    if p.z() > q!(length: 0.0 meter) {
        sim.stop();
    }

    x.derive(plant_output.x_dot);
}
