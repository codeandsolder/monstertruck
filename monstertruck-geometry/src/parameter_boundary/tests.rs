//! Unit tests for the parent module.
//!
//! Split out of the module file so the source stays readable; the module
//! path is unchanged.

use super::*;
use std::f64::consts::FRAC_PI_4;

#[test]
fn plane_line_pcurve_converts_to_bspline_curve() {
    let plane = Plane::xy();
    let line = Line(Point2::new(0.25, 0.5), Point2::new(1.25, -0.5));
    let curve = (BsplineCurve::<Point3>::try_from(ParameterCurve::new(line, plane)))
        .expect("plane line parameter curve should convert to a `BsplineCurve`.");

    assert!(
        curve
            .evaluate(0.0)
            .near(&plane.evaluate(line.0.x, line.0.y))
    );
    assert!(
        curve
            .evaluate(1.0)
            .near(&plane.evaluate(line.1.x, line.1.y))
    );
    assert_eq!(curve.control_points().len(), 2);
}

#[test]
fn revolution_surface_exact_boundary_recovers_internal_iso_angle_line() {
    let profile = BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(1),
        vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0)],
    );
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
    let angle = FRAC_PI_4;
    let curve = Line(
        Point3::new(angle.cos(), angle.sin(), 0.25),
        Point3::new(angle.cos(), angle.sin(), 0.75),
    );

    let boundary = (curve.exact_parameter_boundary_2d(&surface))
        .expect("iso-angle line must have an exact surface parameter boundary");
    let line = boundary.curve();

    assert!((line.0.x - 0.25).abs() <= KERNEL_EPSILON);
    assert!((line.1.x - 0.75).abs() <= KERNEL_EPSILON);
    assert!((line.0.y - angle).abs() <= KERNEL_EPSILON);
    assert!((line.1.y - angle).abs() <= KERNEL_EPSILON);
}

#[test]
fn revolution_line_profile_exact_boundary_extends_beyond_placeholder_range() {
    let profile = Line(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 1.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
    let angle = FRAC_PI_4;
    let curve = Line(surface.evaluate(-3.0, angle), surface.evaluate(4.0, angle));

    let boundary = curve
        .exact_parameter_boundary_2d(&surface)
        .expect("analytic line profile must extend exactly beyond its placeholder range");
    let line = boundary.curve();
    assert!((line.0.x + 3.0).abs() <= KERNEL_EPSILON);
    assert!((line.1.x - 4.0).abs() <= KERNEL_EPSILON);
    assert!((line.0.y - angle).abs() <= KERNEL_EPSILON);
    assert!((line.1.y - angle).abs() <= KERNEL_EPSILON);
}

#[test]
fn revolution_surface_exact_boundary_recovers_iso_angle_nurbs_with_fixed_endpoint() {
    let profile = BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(1),
        vec![Point3::origin(), Point3::new(1.0, 0.0, 1.0)],
    );
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
    let angle = FRAC_PI_4;
    let curve = NurbsCurve::<Vector4>::from(BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(1),
        vec![surface.evaluate(0.0, angle), surface.evaluate(1.0, angle)],
    ));

    let boundary = (curve.exact_parameter_boundary_2d(&surface))
        .expect("iso-angle NURBS with a fixed endpoint must have an exact boundary");
    let line = boundary.curve();

    assert!(line.0.x.abs() <= KERNEL_EPSILON);
    assert!((line.1.x - 1.0).abs() <= KERNEL_EPSILON);
    assert!((line.0.y - angle).abs() <= KERNEL_EPSILON);
    assert!((line.1.y - angle).abs() <= KERNEL_EPSILON);
}

#[test]
fn exact_bspline_boundary_rejects_five_checkpoint_false_positive() {
    let surface = BsplineSurface::new(
        (KnotVector::bezier_knot(1), KnotVector::bezier_knot(1)),
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
    )
    .expect("valid bilinear test surface");
    // z(t) = t(t-1/4)(t-1/2)(t-3/4)(t-1).  Its degree-5 Bernstein
    // coefficients below make the curve coincide with the y=0 surface edge at
    // exactly the five checkpoints used by the removed sampled "exact" test,
    // while the nonzero interior control values prove it is not that edge.
    let z = [
        0.0,
        3.0 / 160.0,
        -13.0 / 320.0,
        13.0 / 320.0,
        -3.0 / 160.0,
        0.0,
    ];
    let curve = BsplineCurve::new(
        KnotVector::bezier_knot(5),
        z.into_iter()
            .enumerate()
            .map(|(index, z)| Point3::new(crate::usize_to_f64(index) / 5.0, 0.0, z))
            .collect(),
    )
    .expect("valid degree-5 regression curve");

    for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
        assert!(curve.evaluate(t).z.abs() <= KERNEL_EPSILON);
    }
    assert!(curve.evaluate(0.125).z.abs() > KERNEL_EPSILON);
    assert!(curve.exact_parameter_boundary_2d(&surface).is_none());
}

#[test]
fn nurbs_extrusion_exact_boundary_recovers_generator_line() {
    let vector = Vector3::new(0.0, 0.0, 2.0);
    let control_points = vec![
        vec![
            Vector4::new(1.0, 0.0, 0.0, 1.0),
            Vector4::new(1.0, 0.0, 2.0, 1.0),
        ],
        vec![
            Vector4::new(1.0, 1.0, 0.0, 1.0),
            Vector4::new(1.0, 1.0, 2.0, 1.0),
        ],
        vec![
            Vector4::new(0.0, 1.0, 0.0, 1.0),
            Vector4::new(0.0, 1.0, 2.0, 1.0),
        ],
    ];
    let surface = NurbsSurface::new(BsplineSurface::new_unchecked(
        (KnotVector::bezier_knot(2), KnotVector::bezier_knot(1)),
        control_points,
    ));
    let u = 0.5;
    let v0 = 0.25;
    let v1 = 0.75;
    let curve = Line(surface.evaluate(u, v0), surface.evaluate(u, v1));

    assert!((curve.1 - curve.0).near(&Vector3::new(0.0, 0.0, vector.z * (v1 - v0))));

    let boundary = (curve.exact_parameter_boundary_2d(&surface))
        .expect("extrusion generator line must have an exact surface parameter boundary");
    let line = boundary.curve();

    assert!(line.0.near(&Point2::new(u, v0)));
    assert!(line.1.near(&Point2::new(u, v1)));
}

#[test]
fn certified_knot_span_preserves_nonuniform_parameter_stations_and_reversal() {
    // Two cubic spans, the first is a degree-elevated line, the second
    // curves away. The exact station must survive extraction in either sense.
    let station = 0.173_428_812_321_f64;
    let u = KnotVector::from(vec![
        0.0, 0.0, 0.0, 0.0, station, station, station, 1.0, 1.0, 1.0, 1.0,
    ]);
    let row = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(3.0, 0.0, 0.0),
        Point3::new(4.0, 0.0, 1.0),
        Point3::new(5.0, 0.0, -0.5),
        Point3::new(6.0, 0.0, 0.0),
    ];
    let surface = BsplineSurface::new(
        (u, KnotVector::bezier_knot(1)),
        row.iter()
            .map(|p| vec![*p, *p + Vector3::unit_y()])
            .collect(),
    )
    .unwrap();
    let straight = Line(row[0], row[3]);
    let uv = straight.exact_parameter_boundary_2d(&surface).unwrap();
    assert_eq!(uv.curve().0.x.to_bits(), 0.0_f64.to_bits());
    assert_eq!(uv.curve().1.x.to_bits(), station.to_bits());
    let reversed = BsplineCurve::new(
        KnotVector::bezier_knot(3),
        row[3..].iter().rev().copied().collect(),
    )
    .unwrap();
    let uv = reversed.exact_parameter_boundary_2d(&surface).unwrap();
    assert_eq!(uv.curve().0.x.to_bits(), 1.0_f64.to_bits());
    assert_eq!(uv.curve().1.x.to_bits(), station.to_bits());
    assert_eq!(uv.curve().0.y.to_bits(), 0.0_f64.to_bits());
    assert_eq!(uv.curve().1.y.to_bits(), 0.0_f64.to_bits());
}

#[test]
fn exact_revolution_generator_trim_retains_angle_at_an_extrapolated_apex() {
    // A STEP cone's line profile starts on the reference circle; its apex
    // is an ordinary point of the analytic continuation, outside [0, 1].
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 1.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
    for angle in [FRAC_PI_4, std::f64::consts::PI, 5.0] {
        let apex = surface.evaluate(-1.0, angle);
        let rim = surface.evaluate(0.0, angle);
        for (u0, u1, curve) in [(-1.0, 0.0, Line(apex, rim)), (0.0, -1.0, Line(rim, apex))] {
            let boundary = curve
                .exact_parameter_boundary_2d(&surface)
                .expect("the apex-to-rim generator is an exact isoparametric trim");
            let line = boundary.curve();
            assert!((line.0.x - u0).abs() <= KERNEL_EPSILON);
            assert!((line.1.x - u1).abs() <= KERNEL_EPSILON);
            assert!((line.0.y - line.1.y).abs() <= KERNEL_EPSILON);
            for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let uv = line.evaluate(t);
                assert!(surface.evaluate(uv.x, uv.y).near(&curve.evaluate(t)));
            }
        }
    }
}
