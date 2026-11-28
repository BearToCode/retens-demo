use retens::{builtin::math::linalg::norm, prelude::*};
use retens_aerospace::astro::time::{Epoch, Utc};
use retens_app::Viewer;

use crate::{
    fc::flight_computer,
    plant::{PlantInput, plant},
};

mod environment;
mod fc;
mod gnss;
mod plant;

pub const EPOCH: Epoch<Utc> = Epoch::<Utc>::from_unix(1_795_750_000, 0);

mod dispersions {
    use retens::prelude::*;

    pub fn initial_position_eci() -> Random<UVector3<Length>> {
        Random::gaussian(
            qvector![length: 7.0e6 meter, 0.0 meter, 0.0 meter],
            qvector![length: 3.0 meter, 3.0 meter, 3.0 meter],
        )
    }
    pub fn initial_velocity_eci() -> Random<UVector3<Velocity>> {
        Random::gaussian(
            qvector![velocity: 0.0 meter_per_second, 4686.0 meter_per_second, 5917.0 meter_per_second],
            qvector![velocity: 20.0 meter_per_second, 20.0 meter_per_second, 20.0 meter_per_second],
        )
    }
}

fn main() -> iced::Result {
    let analysis = Analysis::monte_carlo(3, 0).with_duration(q!(time: 12_000.0 second));
    Viewer::new(analysis, model, || rk4(q!(time: 10.0 second)))
        .with_environment(environment::earth(EPOCH))
        .run()
}

#[retens_api]
fn model(sim: &Simulation) {
    let epoch = EPOCH + sim.time();

    let from_plant = plant(sim, PlantInput { epoch });
    let true_pos = from_plant.true_pos_eci;
    let estimated_pos = flight_computer(sim, from_plant);

    let pos_error: Length = norm(&(estimated_pos - true_pos));
    record!("pos_error", pos_error);
}
