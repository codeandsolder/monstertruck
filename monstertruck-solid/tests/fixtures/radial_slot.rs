//! Independently authored turned host and radial slot cutter.
//! The bore starts at z=0 and the cutter overruns that trim by 0.0001 mm.
//! Both half-cylinders of the outer upper wall cross the cutter root cap.
use anyhow::Result;
use monstertruck_geometry::prelude::BoundingBox;
use monstertruck_modeling::{Point3, Solid, Vector3, Wire, builder, primitive};

pub const AXIS_X: f64 = 17.25;
pub const AXIS_Y: f64 = -3.5;
pub const BORE_RADIUS: f64 = 0.65;
pub const BORE_TOP: f64 = 2.8;
pub const ROOT_RADIUS: f64 = 1.2;
pub const ROOT_Z: f64 = 3.4;

pub fn operands() -> Result<(Solid, Solid)> {
    let point = |radius, z| Point3::new(AXIS_X + radius, AXIS_Y, z);
    let vertices = builder::vertices([
        point(0., 4.5),
        point(ROOT_RADIUS, 4.5),
        point(ROOT_RADIUS, 2.),
        point(1.4, 2.),
        point(1.4, 0.),
        point(BORE_RADIUS, 0.),
        point(BORE_RADIUS, BORE_TOP),
        point(0., 3.1),
    ]);
    let profile: Wire = vertices
        .windows(2)
        .map(|pair| builder::line(&pair[0], &pair[1]))
        .collect::<Vec<_>>()
        .into();
    let shell = builder::revolve_wire(
        &profile,
        Point3::new(AXIS_X, AXIS_Y, 0.),
        Vector3::unit_z(),
        builder::SweepAngle::Closed,
        2,
    )?;
    let host = Solid::new(vec![shell])?;
    let cutter = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(AXIS_X, AXIS_Y - 0.35, -0.0001),
        Point3::new(AXIS_X + 1.4001, AXIS_Y + 0.35, ROOT_Z),
    ]));
    Ok((host, cutter))
}
