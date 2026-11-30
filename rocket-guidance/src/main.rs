use retens::prelude::*;
use retens_app::{Environment, Viewer};

mod plant;

fn main() -> iced::Result {
    let analysis = Analysis::nominal().with_duration(q!(time: 100.0 second));
    // let config = Config::decode(include_str!("../layout.json")).expect("Invalid configuration");
    Viewer::new(analysis, model, || rk4(q!(time: 10.0 millisecond)))
        .with_environment(environment())
        // .with_config(config)
        .run()
}

fn environment() -> Environment {
    Environment::new("Field").in_frame("ENU").with_grid()
}

#[retens_api]
fn model(sim: &Simulation) {}
