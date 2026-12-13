//! Compact, independently dimensioned native modeling fixtures. No saved
//! JSON, imported model, external corpus, or Boolean solver is required.
use anyhow::{Result, ensure};
use monstertruck_modeling::{
    BoundingBox, EuclideanSpace, Point3, Solid, Vector3, Wire, builder, primitive, profile,
};

#[path = "sphere.rs"]
pub mod sphere;
#[path = "torus.rs"]
pub mod torus;
#[path = "torus_punched_cube.rs"]
pub mod torus_punched_cube;

pub fn unit_cube() -> Solid {
    primitive::cuboid(BoundingBox::from_iter([
        Point3::origin(),
        Point3::new(1., 1., 1.),
    ]))
}

fn plate_with_round_hole() -> Result<Solid> {
    let vertices = builder::vertices([
        Point3::new(-1., -0.8, 0.),
        Point3::new(1.3, -0.8, 0.),
        Point3::new(1.3, 1.1, 0.),
        Point3::new(-1., 1.1, 0.),
    ]);
    let outer: Wire = (0..vertices.len())
        .map(|i| builder::line(&vertices[i], &vertices[(i + 1) % vertices.len()]))
        .collect::<Vec<_>>()
        .into();
    let center = Point3::new(-0.15, 0.1, 0.);
    let hole: Wire = primitive::circle(
        center + Vector3::unit_x() * 0.35,
        center,
        Vector3::unit_z(),
        4,
    );
    Ok(profile::solid_from_planar_profile(
        vec![outer, hole],
        Vector3::new(0., 0., 0.7),
    )?)
}

fn turned_shoulder() -> Result<Solid> {
    // The top-to-bottom meridian gives outward orientation. The
    // noncylindrical band, caps and radius transition are real carriers.
    let vertices = builder::vertices([
        Point3::new(0., 0., 3.8),
        Point3::new(0.65, 0., 3.8),
        Point3::new(0.65, 0., 2.4),
        Point3::new(1.2, 0., 1.9),
        Point3::new(1.2, 0., 0.),
        Point3::origin(),
    ]);
    let wire: Wire = vertices
        .windows(2)
        .map(|p| builder::line(&p[0], &p[1]))
        .collect::<Vec<_>>()
        .into();
    let shell = builder::revolve_wire(
        &wire,
        Point3::origin(),
        Vector3::unit_z(),
        builder::SweepAngle::Closed,
        2,
    )?;
    Ok(Solid::new(vec![shell])?)
}

fn cavity_cube() -> Result<Solid> {
    let inner: Solid = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.2, 0.25, 0.3),
        Point3::new(0.8, 0.75, 0.7),
    ]));
    let mut shells = unit_cube().into_boundaries();
    for mut cavity in inner.into_boundaries() {
        for face in cavity.iter_mut() {
            face.invert();
        }
        shells.push(cavity);
    }
    Ok(Solid::new(shells)?)
}

pub fn suite() -> Result<Vec<(&'static str, Solid)>> {
    let shapes = vec![
        ("unit cube", unit_cube()),
        ("round hole", plate_with_round_hole()?),
        ("turned shoulder", turned_shoulder()?),
        ("quarter torus channel", torus_punched_cube::build()?),
        ("box with void", cavity_cube()?),
        ("sphere", sphere::build()?),
        ("torus", torus::build(0.75, 0.25)?),
    ];
    for (name, solid) in &shapes {
        ensure!(
            solid.is_geometric_consistent(),
            "{name}: authored fixture is geometrically inconsistent"
        );
    }
    Ok(shapes)
}
