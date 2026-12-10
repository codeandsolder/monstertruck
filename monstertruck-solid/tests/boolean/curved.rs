use super::{common::*, profile_fixtures::*};
use anyhow::Result;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::*;

#[test]
fn union_with_thin_overlapping_bezier_protrusion_keeps_host() -> Result<()> {
    let host = unit_cube(Point3::origin());
    let feature = bezier_disk_extrusion(0.5, 0.5, 0.999_99, 0.2, 0.100_01)?;
    let result = monstertruck_solid::or(
        &host,
        &feature,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "union must stay consistent"
    );
    let mesh = result.triangulation(0.005).to_polygon();
    let volume = mesh.volume();
    anyhow::ensure!(
        volume > 1.0 && volume < 1.02,
        "union volume {volume:.9} dropped the host or added unrelated material"
    );
    Ok(())
}

#[test]
fn union_with_thin_holed_profile_boss() -> Result<()> {
    fn rect_wire(x0: f64, y0: f64, x1: f64, y1: f64) -> Wire {
        let v = builder::vertices([
            Point3::new(x0, y0, 0.0),
            Point3::new(x1, y0, 0.0),
            Point3::new(x1, y1, 0.0),
            Point3::new(x0, y1, 0.0),
        ]);
        vec![
            builder::line(&v[0], &v[1]),
            builder::line(&v[1], &v[2]),
            builder::line(&v[2], &v[3]),
            builder::line(&v[3], &v[0]),
        ]
        .into()
    }

    let host = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rect_wire(-6.0, -6.0, 6.0, 6.0)],
        Vector3::new(0.0, 0.0, 0.7),
    )?;
    let boss = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rect_wire(0.0, 0.0, 1.0, 1.0), rect_wire(0.3, 0.3, 0.7, 0.7)],
        Vector3::new(0.0, 0.0, 0.01001),
    )?;
    let boss = builder::transformed(
        &boss,
        Matrix4::from_translation(Vector3::new(4.0, 4.0, 0.69999)),
    );
    let result = monstertruck_solid::or(
        &host,
        &boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    // Independent closed form: host = 12*12*0.7 = 100.8. The boss profile
    // area is 1 - 0.4^2 = 0.84; only 0.01000 of its 0.01001 height lies
    // above the host, so the union adds exactly 0.0084.
    assert_solid(
        "thin holed profile boss",
        &result,
        0.84f64.mul_add(0.01, 100.8),
    )
}

#[test]
fn union_with_step_redox_116_thin_holed_bezier_boss() -> Result<()> {
    let host_wire_0 = CURVED_HOST_WIRE_0.build();
    let host = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![host_wire_0],
        Vector3::new(40.64, 0.0, 0.0),
    )?;
    let feature_wire_0 = CURVED_FEATURE_WIRE_0.build();
    let feature_wire_1 = CURVED_FEATURE_WIRE_1.build();
    let feature = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![feature_wire_0, feature_wire_1],
        Vector3::new(0.0, 0.010_010_000_000_000_675, 0.0),
    )?;
    let result = monstertruck_solid::or(
        &host,
        &feature,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "step-redox 116 root1+microboss union must stay consistent"
    );
    let stats = assert_union_matches_operand_occupancy(
        "step-redox 116 root1+microboss",
        &host,
        &feature,
        &result,
    )?;
    anyhow::ensure!(
        stats.lhs_only > 0 && stats.rhs_only > 0,
        "step-redox 116 oracle must sample host-only and boss-only material: {stats:?}"
    );
    Ok(())
}
