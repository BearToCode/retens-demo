use retens::prelude::*;
use retens_aerospace::astro::{
    constants::planets::earth,
    conversions::ecef_to_eci,
    earth::FINALS2000A,
    time::{Epoch, Utc},
};
use retens_app::{Color, Environment, Mesh, Object, Rotation, Texture};

pub fn earth(epoch: Epoch<Utc>) -> Environment {
    let radius = earth::mean_radius().value;
    let day = Texture::decode(include_bytes!("assets/day.jpg")).expect("a valid image");
    let clouds = Texture::decode(include_bytes!("assets/clouds.jpg")).expect("a valid image");
    // From the frame of the Earth, whose prime meridian is that of the maps, into the ECI
    let turn = move |time| {
        let utc = epoch + from_base(time);
        Rotation::from(ecef_to_eci(utc, &FINALS2000A).rotation)
    };
    let sphere = |radius| Mesh::sphere(radius, 72, 36);
    Environment::new("Earth")
        .in_frame("ECI")
        .with(Object::new(sphere(radius)).textured(day).turning(turn))
        .with(
            Object::new(sphere(radius * 1.003))
                .textured(clouds.brightness_as_opacity())
                .turning(turn),
        )
        .with(Object::atmosphere(
            radius,
            1.0e5,
            Color::from_rgb8(90, 150, 255),
        ))
}
