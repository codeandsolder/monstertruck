//! Authored circular-section ring torus.

use monstertruck_modeling::{Point3, Result, Solid, Vector3, builder};

pub fn build(radius0: f64, radius1: f64) -> Result<Solid> {
    let v = builder::vertex(Point3::new(radius0, 0.0, radius1));
    let w = builder::revolve(
        &v,
        Point3::new(radius0, 0.0, 0.0),
        Vector3::y(),
        builder::SweepAngle::Closed,
        2,
    )?;
    let shell = builder::revolve(
        &w,
        Point3::origin(),
        Vector3::z(),
        builder::SweepAngle::Closed,
        2,
    )?;
    Ok(Solid::new(vec![shell])?)
}
