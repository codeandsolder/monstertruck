//! Crossing cylinders with independent analytic material and seam oracles.
//! Two unequal radii, displaced perpendicular axes, and a complete
//! through-cut exercise the regular two-branch SSI leader attachment.
use super::common::prepare_solid_angle_contains;
use anyhow::{Context, Result, ensure};
use monstertruck_geometry::{
    analytic_carrier::AnalyticSupport,
    analytic_curve_incidence::certify_nurbs_curve_on_support,
    prelude::{NurbsCurve, ParametricCurve, TryIntoHomogeneousBsplineCurve},
};
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::{Curve, Solid, Wire, builder};
use monstertruck_solid::{GeometryPolicy, difference};

const HOST_RADIUS: f64 = 2.;
const HOST_HEIGHT: f64 = 4.4;
const CUT_RADIUS: f64 = 0.65;
const CUT_Y: f64 = 0.23;
const CUT_Z: f64 = 0.37;
const CUT_LENGTH: f64 = 4.8;

fn cylinder(
    center: Point3,
    axis: Vector3,
    radial: Vector3,
    radius: f64,
    length: f64,
) -> Result<Solid> {
    let low = center - axis * (length / 2.);
    let high = center + axis * (length / 2.);
    // The top-to-bottom meridian gives outward material orientation.
    let vertices = builder::vertices([high, high + radial * radius, low + radial * radius, low]);
    let profile: Wire = vertices
        .windows(2)
        .map(|p| builder::line(&p[0], &p[1]))
        .collect::<Vec<_>>()
        .into();
    let shell = builder::revolve_wire(&profile, center, axis, builder::SweepAngle::Closed, 2)?;
    Ok(Solid::new(vec![shell])?)
}

#[test]
fn displaced_crossing_cylinders_close_both_exact_interfaces() -> Result<()> {
    let source = cylinder(
        Point3::origin(),
        Vector3::z(),
        Vector3::x(),
        HOST_RADIUS,
        HOST_HEIGHT,
    )?;
    let cut_center = Point3::new(0., CUT_Y, CUT_Z);
    let cutter = cylinder(
        cut_center,
        Vector3::x(),
        Vector3::y(),
        CUT_RADIUS,
        CUT_LENGTH,
    )?;
    let result = difference(&source, &cutter, GeometryPolicy::standard(1e-5))?;
    let [shell] = result.boundaries().as_slice() else {
        anyhow::bail!("through-cut must leave one connected solid")
    };
    shell.check_solid_boundary()?;
    assert!(result.is_geometric_consistent());
    assert!(shell.edge_iter().all(|edge| edge.is_geometric_consistent()));
    certify_crossings(&result, cut_center)?;
    assert_crossing_material(&result)
}

fn certify_crossings(result: &Solid, cut_center: Point3) -> Result<()> {
    let supports = [
        AnalyticSupport::Cylinder {
            origin: Point3::origin(),
            axis: Vector3::z(),
            radius: HOST_RADIUS,
        },
        AnalyticSupport::Cylinder {
            origin: cut_center,
            axis: Vector3::x(),
            radius: CUT_RADIUS,
        },
    ];
    let on_both = |p: Point3| {
        (p.x.hypot(p.y) - HOST_RADIUS).abs() < 1e-5
            && ((p.y - CUT_Y).hypot(p.z - CUT_Z) - CUT_RADIUS).abs() < 1e-5
    };
    let mut edges = std::collections::HashSet::new();
    let mut branches = [0usize; 2];
    for edge in result.edge_iter() {
        let start = edge.absolute_front().point();
        let end = edge.absolute_back().point();
        if !on_both(start) || !on_both(end) || !edges.insert(edge.id()) {
            continue;
        }
        let curve = edge.curve();
        let (lo, hi) = curve.range_tuple();
        // Neighboring host/cutter seams can share endpoints with the SSI.
        // A genuine intersection edge stays on both carriers at its middle.
        if !on_both(curve.evaluate(lo.midpoint(hi))) {
            continue;
        }
        // A projected intersection is not itself a rational spline. Its
        // spatial leader, however, must independently satisfy both
        // carriers over the entire bounded interval.
        let leader = match &curve {
            Curve::Intersection(intersection) => intersection.leader().as_ref(),
            other => other,
        };
        let rational = NurbsCurve::new(
            leader
                .try_into_homogeneous_bspline_curve()
                .context("crossing edge must expose a bounded spatial leader")?,
        );
        for support in supports {
            ensure!(
                certify_nurbs_curve_on_support(&rational, support, 1e-5).is_proven(),
                "finite cylinder-cylinder leader leaves an authored carrier"
            );
        }
        let branch = usize::from(start.x.is_sign_positive());
        assert_eq!(start.x.is_sign_positive(), end.x.is_sign_positive());
        branches[branch] += 1;
        for i in 0..=64 {
            let t = (hi - lo).mul_add(f64::from(i) / 64., lo);
            assert!(on_both(curve.evaluate(t)));
        }
    }
    ensure!(
        branches.into_iter().all(|count| count >= 2),
        "missing split SSI branches {branches:?}"
    );
    Ok(())
}

fn assert_crossing_material(result: &Solid) -> Result<()> {
    let mesh = result.triangulation(0.005).to_polygon();
    let mut contains = prepare_solid_angle_contains(&mesh);
    let mut retained = 0;
    let mut removed = 0;
    let mut outside = 0;
    // The oracle is the two independently authored finite cylinders,
    // not the Boolean classifier or a saved golden mesh.
    for ix in 0..11 {
        for iy in 0..11 {
            for iz in 0..11 {
                let p = Point3::new(
                    0.4f64.mul_add(f64::from(ix), -1.97),
                    0.4f64.mul_add(f64::from(iy), -2.03),
                    0.44f64.mul_add(f64::from(iz), -2.17),
                );
                let host_distance = p.x.hypot(p.y) - HOST_RADIUS;
                let cut_distance = (p.y - CUT_Y).hypot(p.z - CUT_Z) - CUT_RADIUS;
                if host_distance.abs() < 0.015
                    || cut_distance.abs() < 0.015
                    || (p.z.abs() - HOST_HEIGHT / 2.).abs() < 0.015
                {
                    continue;
                }
                let in_host = host_distance < 0. && p.z.abs() < HOST_HEIGHT / 2.;
                let in_cutter = cut_distance < 0. && p.x.abs() < CUT_LENGTH / 2.;
                ensure!(
                    contains(p) == (in_host && !in_cutter),
                    "incorrect crossing-cylinder material at {p:?}"
                );
                retained += usize::from(in_host && !in_cutter);
                removed += usize::from(in_host && in_cutter);
                outside += usize::from(!in_host);
            }
        }
    }
    ensure!(
        retained > 0 && removed > 0 && outside > 0,
        "analytic occupancy oracle must cover all classes"
    );
    // Integrate the exact removed cross-section with a midpoint rule.
    // The cutter spans the host in x, and stays within the host's z caps.
    let n = 8192_u32;
    let dy = 2. * CUT_RADIUS / f64::from(n);
    let removed_volume = (0..n)
        .map(|i| {
            let y = dy.mul_add(f64::from(i) + 0.5, CUT_Y - CUT_RADIUS);
            let width = y.mul_add(-y, HOST_RADIUS * HOST_RADIUS).sqrt() * 2.;
            let offset = y - CUT_Y;
            let height = offset.mul_add(-offset, CUT_RADIUS * CUT_RADIUS).sqrt() * 2.;
            width * height * dy
        })
        .sum::<f64>();
    let expected =
        (std::f64::consts::PI * HOST_RADIUS * HOST_RADIUS).mul_add(HOST_HEIGHT, -removed_volume);
    let volume = mesh.volume();
    ensure!(
        (volume - expected).abs() < 0.1,
        "volume {volume} != analytic {expected}"
    );
    Ok(())
}
