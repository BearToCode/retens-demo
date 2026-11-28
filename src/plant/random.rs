use retens::{arch::simulation::NumericallySerializable, builtin::math::rng::Rng, prelude::*};

#[retens_api]
pub fn gaussian_rng<T: NumericallySerializable>(sim: &Simulation, nominal: T, deviation: T) -> T {
    let call_seed = random!(Random::uniform(0.0, 0.0, u64::MAX as f64)) as u64;

    let seed = call_seed ^ (sim.time().value.to_bits());
    let mut rng = Rng::new(seed);

    let mut value = T::from_arr(nominal.to_arr());
    let scalars = value.to_arr_mut().iter_mut();

    for (scalar, &deviation) in scalars.zip(deviation.to_arr()) {
        *scalar += deviation * rng.normal();
    }

    value
}
