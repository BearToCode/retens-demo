mod dynamics;
mod pseudorange;
mod random;

use retens::{builtin::physics::qty::vector::IsQuantity, prelude::*};
use retens_aerospace::astro::time::{Epoch, Utc};

use crate::{
    gnss::GNSS_SATELLITES,
    plant::{
        dynamics::{gnss_satellite_dynamics, satellite_dynamics},
        pseudorange::{clock_bias, pseudorange},
        random::gaussian_rng,
    },
};

const GNSS_POS_STD: Length = from_base(0.5);
const GNSS_VEL_STD: Velocity = from_base(0.005);

pub struct PlantInput {
    pub epoch: Epoch<Utc>,
}

pub struct PlantOutput {
    /// The true position, to assess the estimates against
    pub true_pos_eci: UVector3<Length>,
    pub measurements: Vec<GnssSensorMeasurement>,
}

pub struct GnssSensorMeasurement {
    /// At the time of the measurement as the clock of the receiver reads it
    pub gnss_pos_eci: UVector3<Length>,
    pub gnss_vel_eci: UVector3<Velocity>,
    pub pseudorange: Length,
}

/// Adds zero-mean isotropic Gaussian noise to a 3-vector.
#[retens_api]
fn add_noise<Q: IsQuantity + Copy>(sim: &Simulation, value: UVector3<Q>, std: Q) -> UVector3<Q> {
    value + gaussian_rng(sim, QVector3::zeros(), QVector3::new(std, std, std))
}

#[retens_api]
pub fn plant(sim: &Simulation, input: PlantInput) -> PlantOutput {
    let (sat_pos, _) = satellite_dynamics(sim, input.epoch);
    let rx_clock_bias = clock_bias(sim);
    record!("rx_clock_bias", rx_clock_bias);

    let measurements: Vec<GnssSensorMeasurement> = GNSS_SATELLITES
        .iter()
        .filter_map(|sat| {
            sim.keyed(sat.norad_id as usize, || {
                let (gnss_pos, gnss_vel) = gnss_satellite_dynamics(sim, sat);
                let pseudorange = pseudorange(sim, sat_pos, gnss_pos, gnss_vel, rx_clock_bias)?;
                // The receiver reads the time on its own clock, so it takes the position of
                // the GNSS satellite at that time rather than at the true one
                let stamped_gnss_pos: UVector3<Length> = gnss_pos + rx_clock_bias * gnss_vel;
                let gnss_pos_eci = add_noise(sim, stamped_gnss_pos, GNSS_POS_STD);
                let gnss_vel_eci = add_noise(sim, gnss_vel, GNSS_VEL_STD);

                Some(GnssSensorMeasurement {
                    gnss_pos_eci,
                    gnss_vel_eci,
                    pseudorange,
                })
            })
        })
        .collect();

    PlantOutput {
        true_pos_eci: sat_pos,
        measurements,
    }
}
