//! Authored spherical shell with collapsed pole topology.

use monstertruck_modeling::{Point3, Solid, Vector3, Wire, builder};
use std::f64::consts::PI;

pub fn build() -> monstertruck_modeling::Result<Solid> {
    let v0 = builder::vertex(Point3::new(0.0, 0.5, 0.0));
    let wire: Wire = builder::revolve(
        &v0,
        Point3::origin(),
        Vector3::x(),
        builder::SweepAngle::Partial(PI),
        3,
    )?;
    let shell = builder::revolve_wire(
        &wire,
        Point3::origin(),
        Vector3::y(),
        builder::SweepAngle::Closed,
        4,
    )?;
    Ok(Solid::new(vec![shell])?)
}
