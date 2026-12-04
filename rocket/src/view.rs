//! The view of space: the rocket and its launch rail over the field.
//!
//! The view draws Z up, with the ground on its XY plane, while the model runs in NED, Z down. So
//! the model also records its position and its attitude in ENU, which [`position_to_enu`] and
//! [`attitude_to_enu`] turn them into, and the objects here follow those channels.

use std::f64::consts::{FRAC_PI_2, TAU};

use nalgebra::{Matrix3, Rotation3, UnitQuaternion};
use retens::{builtin::physics::qty::vector::QuaternionOrder, prelude::*};
use retens_app::{Color, Environment, Mesh, Object, Rotation};

use crate::plant::RAIL_LENGTH;

/// The channels that `model` records for the view: the position of the rocket's cg and its
/// attitude, Body -> ENU, and the attitude of the rail.
const POSITION: &str = "model.position_enu";
const ATTITUDE: &str = "model.attitude_enu";
const RAIL_ATTITUDE: &str = "model.rail_attitude_enu";

/// The shape of the rocket, in meters. The body is as wide as the reference length of the
/// aerodynamics, and as long as its pitch inertia makes it.
const DIAMETER: Scalar = 0.1;
const LENGTH: Scalar = 2.0;
const NOSE_LENGTH: Scalar = 0.4;
/// From the tip of the nose back to the cg at launch, as the mass properties give it
const NOSE_TO_CG: Scalar = 1.3;
/// The three fins at the tail: their chord at the body and at the tip, how far they reach out,
/// and how far back the leading edge of the tip is from that of the root
const ROOT_CHORD: Scalar = 0.25;
const TIP_CHORD: Scalar = 0.10;
const SPAN: Scalar = 0.12;
const SWEEP: Scalar = 0.15;
const FINS: usize = 3;
/// The sides of the round parts
const SIDES: usize = 32;
/// The side of the square section of the rail
const RAIL_WIDTH: Scalar = 0.02;

/// The rotation from NED to ENU: North and East swap, and Down turns Up.
fn ned_to_enu() -> UnitQuaternion<Scalar> {
    let matrix = Matrix3::new(0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, -1.0);
    UnitQuaternion::from_rotation_matrix(&Rotation3::from_matrix_unchecked(matrix))
}

/// A position in NED, in ENU.
pub fn position_to_enu(p: UVector3<Length>) -> UVector3<Length> {
    UVector3::new(p.y(), p.x(), -p.z())
}

/// An attitude quaternion, Body -> NED, as Body -> ENU, both `w, x, y, z`.
pub fn attitude_to_enu(q: UVector4<Ratio>) -> UVector4<Ratio> {
    let body_to_ned = q.as_quaternion(QuaternionOrder::WIJK);
    UVector4::from_quaternion(&(ned_to_enu() * body_to_ned), QuaternionOrder::WIJK)
}

/// `mesh` turned by `rotation`, then moved by `offset`.
fn placed(mut mesh: Mesh, rotation: &Rotation, offset: [Scalar; 3]) -> Mesh {
    for vertex in &mut mesh.vertices {
        let [x, y, z] = rotation.apply(*vertex);
        *vertex = [x + offset[0], y + offset[1], z + offset[2]];
    }
    for normal in &mut mesh.normals {
        *normal = rotation.apply(*normal);
    }
    mesh
}

/// The rotation that lays a mesh built along the Z axis, as the cones and the cylinders are,
/// along the X axis of the body, out of the nose.
fn along_x() -> Rotation {
    Rotation::about_y(FRAC_PI_2)
}

/// The nose cone, its tip at the front.
fn nose() -> Mesh {
    let cone = Mesh::cone(DIAMETER / 2.0, NOSE_LENGTH, SIDES);
    placed(cone, &along_x(), [NOSE_TO_CG - NOSE_LENGTH, 0.0, 0.0])
}

/// The body tube, from the base of the nose to the tail.
fn body() -> Mesh {
    let length = LENGTH - NOSE_LENGTH;
    let tube = Mesh::cylinder(DIAMETER / 2.0, length, SIDES);
    placed(tube, &along_x(), [NOSE_TO_CG - NOSE_LENGTH - length / 2.0, 0.0, 0.0])
}

/// The fin `index`, a flat trapezoid at the tail: the first along the Z axis of the body, the
/// others turned from it about the X axis, evenly around.
fn fin(index: usize) -> Mesh {
    let (tail, root) = (NOSE_TO_CG - LENGTH, DIAMETER / 2.0);
    let tip_leading = tail + ROOT_CHORD - SWEEP;
    let vertices = vec![
        [tail, 0.0, root],
        [tail + ROOT_CHORD, 0.0, root],
        [tip_leading, 0.0, root + SPAN],
        [tip_leading - TIP_CHORD, 0.0, root + SPAN],
    ];
    // Both sides, so that it shows from either
    let fin = Mesh::new(vertices, &[vec![0, 1, 2, 3], vec![3, 2, 1, 0]]);
    let angle = index as Scalar * TAU / FINS as Scalar;
    placed(fin, &Rotation::about_x(angle), [0.0; 3])
}

/// The rail, along the X axis of its attitude: from the tail of the rocket at launch to where
/// its cg leaves the rail, on the side of the body between two fins.
fn rail() -> Mesh {
    let (start, end) = (NOSE_TO_CG - LENGTH, RAIL_LENGTH.value);
    let beam = Mesh::cuboid([end - start, RAIL_WIDTH, RAIL_WIDTH]);
    let below = -(DIAMETER + RAIL_WIDTH) / 2.0;
    placed(beam, &Rotation::IDENTITY, [(start + end) / 2.0, 0.0, below])
}

/// The field in ENU, with the rocket where the model records it, turned as it records it, and
/// the rail it leaves from.
pub fn environment() -> Environment {
    let part = |mesh, color| {
        Object::new(mesh)
            .colored(color)
            .following(POSITION)
            .turned_by(ATTITUDE)
    };
    let white = Color::from_rgb8(215, 220, 230);
    let orange = Color::from_rgb8(242, 140, 55);
    let gray = Color::from_rgb8(120, 130, 148);
    let dark = Color::from_rgb8(55, 60, 70);

    let mut environment = Environment::new("Field")
        .in_frame("ENU")
        .with_grid()
        .with(Object::new(rail()).colored(dark).turned_by(RAIL_ATTITUDE))
        .with(part(body(), white))
        .with(part(nose(), orange));
    for index in 0..FINS {
        environment = environment.with(part(fin(index), gray));
    }
    environment
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rocket pointing up, level with North, has its nose straight up in ENU, and the North
    /// and the East of NED where ENU has them.
    #[test]
    fn turns_ned_into_enu() {
        let p = UVector3::<Length>::from_base(nalgebra::Vector3::new(1.0, 2.0, -3.0));
        assert_eq!(position_to_enu(p).to_base(), nalgebra::Vector3::new(2.0, 1.0, 3.0));

        // Pitched up by 90° from level, heading North: body X is up
        let up = UnitQuaternion::from_euler_angles(0.0, FRAC_PI_2, 0.0);
        let q = UVector4::from_quaternion(&up, QuaternionOrder::WIJK);
        let enu = attitude_to_enu(q).as_quaternion(QuaternionOrder::WIJK);
        let nose = enu * nalgebra::Vector3::x();
        assert!((nose - nalgebra::Vector3::z()).norm() < 1e-12);

        // Level, heading East: body X is East, body Z (down) is down
        let east = UnitQuaternion::from_euler_angles(0.0, 0.0, FRAC_PI_2);
        let q = UVector4::from_quaternion(&east, QuaternionOrder::WIJK);
        let enu = attitude_to_enu(q).as_quaternion(QuaternionOrder::WIJK);
        assert!((enu * nalgebra::Vector3::x() - nalgebra::Vector3::x()).norm() < 1e-12);
        assert!((enu * nalgebra::Vector3::z() + nalgebra::Vector3::z()).norm() < 1e-12);
    }
}
