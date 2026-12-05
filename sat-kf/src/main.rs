use retens::{builtin::math::linalg::norm, prelude::*};
use retens_aerospace::astro::time::{Epoch, Utc};
use retens_app::{Config, Viewer};

use crate::{
    fc::flight_computer,
    plant::{PlantInput, plant},
};

mod dispersions;
mod environment;
mod fc;
mod gnss;
mod plant;

pub const EPOCH: Epoch<Utc> = Epoch::<Utc>::from_unix(1_795_750_000, 0);

fn main() -> iced::Result {
    let analysis = Analysis::monte_carlo(50, 0).with_duration(q!(time: 12_000.0 second));
    let config = Config::decode(include_str!("../layout.json")).expect("Invalid configuration");
    Viewer::new(analysis, model, || rk4(q!(time: 10.0 second)))
        .with_environment(environment::earth(EPOCH))
        .with_config(config)
        .run()
}

#[continuous]
fn model(sim: &Simulation) {
    let epoch = EPOCH + sim.time();

    let from_plant = plant(sim, PlantInput { epoch });
    let true_pos = from_plant.true_pos_eci;

    let from_fc = flight_computer(sim, from_plant);

    let pos_error: Length = norm(&(from_fc.position - true_pos));
    record!("pos_error", pos_error);
}
