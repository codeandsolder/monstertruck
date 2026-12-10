//! Unit tests for the parent module.
//!
//! Split out of the module file so the source stays readable; the module
//! path is unchanged.

use super::*;
use std::f64::consts::{FRAC_1_SQRT_2, PI};

const GRID: usize = 17;

fn as_nurbs(surface: BsplineSurface<Vector4>) -> NurbsSurface<Vector4> {
    NurbsSurface::new(surface)
}

fn grid_params() -> impl Iterator<Item = f64> {
    (0..GRID).map(|i| crate::usize_to_f64(i) / crate::usize_to_f64(GRID - 1))
}

/// Exact `param -> angle` map of the full rational-quadratic unit circle the
/// conversion uses. The map is non-linear inside each 90-degree arc, so it
/// must be *evaluated*, not assumed to be `2*pi*t`.
fn full_circle_angle(t: f64) -> f64 {
    let p = full_unit_circle_curve().evaluate(t);
    let angle = p.y.atan2(p.x);
    if angle < 0.0 {
        2.0f64.mul_add(PI, angle)
    } else {
        angle
    }
}

/// Exact `param -> colatitude` map of the sphere meridian semicircle.
fn meridian_colatitude(s: f64) -> f64 {
    let w = FRAC_1_SQRT_2;
    let curve = BsplineCurve::new_unchecked(
        KnotVector::from(vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
        vec![
            Vector4::new(0.0, 1.0, 0.0, 1.0),
            Vector4::new(w, w, 0.0, w),
            Vector4::new(1.0, 0.0, 0.0, 1.0),
            Vector4::new(w, -w, 0.0, w),
            Vector4::new(0.0, -1.0, 0.0, 1.0),
        ],
    );
    let p = curve.evaluate(s);
    // sin(colatitude) = radial = x/w, cos(colatitude) = axis = y/w.
    p.x.atan2(p.y)
}

fn torus_surface_residual(torus: &Torus, point: Point3) -> f64 {
    let c = torus.center();
    let rho = (point.x - c.x).hypot(point.y - c.y);
    let z = point.z - c.z;
    // A spindle has two signed-radial branches q = +/-rho.  Ring tori only
    // reach the positive branch, so the same residual covers all regimes.
    let positive = z.mul_add(z, (rho - torus.large_radius()).powi(2)).sqrt();
    let negative = z.mul_add(z, (-rho - torus.large_radius()).powi(2)).sqrt();
    (positive.min(negative) - torus.small_radius()).abs()
}

fn assert_torus_grid(torus: Torus) {
    let hom = (torus.try_into_homogeneous_bspline_surface())
        .expect("torus converts to homogeneous NURBS");
    let conv = as_nurbs(hom);
    let tol = 1.0e-9 * (torus.large_radius() + torus.small_radius());
    for s in grid_params() {
        let u_ang = full_circle_angle(s);
        for t in grid_params() {
            let v_ang = full_circle_angle(t);
            let got = conv.evaluate(s, t);
            let want = torus.evaluate(u_ang, v_ang);
            assert!(
                got.distance(want) <= tol,
                "torus evaluation mismatch at ({s},{t}) -> ({u_ang},{v_ang}): \
                 got {got:?} want {want:?} d={}",
                got.distance(want)
            );
        }
    }
}

fn assert_sphere_grid(sphere: Sphere) {
    let hom = (sphere.try_into_homogeneous_bspline_surface())
        .expect("sphere converts to homogeneous NURBS");
    let conv = as_nurbs(hom);
    let tol = 1.0e-9 * sphere.radius();
    for s in grid_params() {
        let u_ang = meridian_colatitude(s);
        for t in grid_params() {
            let v_ang = full_circle_angle(t);
            let got = conv.evaluate(s, t);
            let want = sphere.evaluate(u_ang, v_ang);
            assert!(
                got.distance(want) <= tol,
                "sphere evaluation mismatch at ({s},{t}) -> ({u_ang},{v_ang}): \
                 got {got:?} want {want:?} d={}",
                got.distance(want)
            );
            let off = (got.distance(sphere.center()) - sphere.radius()).abs();
            assert!(off <= tol, "sphere off-surface at ({s},{t}): {off}");
        }
    }
}

#[test]
fn torus_ring_matches_analytic_on_grid() {
    assert_torus_grid(Torus::new_unchecked(Point3::new(1.0, -2.0, 0.5), 3.0, 1.0));
}

#[test]
fn torus_horn_matches_analytic_on_grid() {
    assert_torus_grid(Torus::new_unchecked(Point3::origin(), 2.0, 2.0));
}

#[test]
fn torus_tiny_pi_scale_matches_analytic() {
    // Pi horn-fillet scale (0.1 mm).
    assert_torus_grid(Torus::new_unchecked(
        Point3::new(0.03, -0.01, 0.02),
        0.1,
        0.1,
    ));
}

#[test]
fn torus_spindle_matches_analytic_on_grid() {
    // Real STEP witness ratio: the generating circle crosses the revolution axis.
    // The rational surface itself stays exact; only inverse-parameter recovery
    // used to make this regime unsafe to expose.
    assert_torus_grid(Torus::new_unchecked(
        Point3::new(-0.25, 0.5, 1.25),
        0.633_974_596_215_563,
        1.0,
    ));
}

#[test]
fn torus_fp_near_horn_is_representable() {
    // Pi torus #1: large radius a few ulps below small radius. Must NOT be
    // rejected as a spindle and must convert geometrically-exactly.
    let torus = Torus::new_unchecked(
        Point3::origin(),
        0.099_999_999_992_725,
        0.099_999_999_999_987_88,
    );
    assert!(torus.try_into_homogeneous_bspline_surface().is_some());
    assert_torus_grid(torus);
}

#[test]
fn torus_horn_inner_equator_collapses_to_center() {
    let torus = Torus::new_unchecked(Point3::new(0.5, 0.5, 0.5), 1.5, 1.5);
    let conv = as_nurbs((torus.try_into_homogeneous_bspline_surface()).unwrap());
    // Tube angle pi (v-knot 0.5) is the inner equator -> a single point at
    // the center for a horn torus.
    for s in grid_params() {
        let p = conv.evaluate(s, 0.5);
        assert!(
            p.distance(torus.center()) <= 1.0e-9 * torus.large_radius(),
            "horn inner equator not at center at s={s}: {p:?}"
        );
    }
}

#[test]
fn torus_seams_are_periodic() {
    let torus = Torus::new_unchecked(Point3::origin(), 4.0, 1.0);
    let conv = as_nurbs((torus.try_into_homogeneous_bspline_surface()).unwrap());
    let tol = 1.0e-9 * (torus.large_radius() + torus.small_radius());
    for g in grid_params() {
        assert!(
            conv.evaluate(0.0, g).distance(conv.evaluate(1.0, g)) <= tol,
            "ring seam not periodic at v={g}"
        );
        assert!(
            conv.evaluate(g, 0.0).distance(conv.evaluate(g, 1.0)) <= tol,
            "tube seam not periodic at u={g}"
        );
    }
}

#[test]
fn torus_spindle_is_representable() {
    // The complete spindle is an immersed surface, while trimmed patches can be
    // perfectly valid B-rep faces. The geometry layer therefore represents it;
    // manifold policy belongs to the topology using the patch.
    let torus = Torus::new_unchecked(Point3::origin(), 1.0, 2.0);
    assert!(torus.try_into_homogeneous_bspline_surface().is_some());
    assert!(torus.try_into_bspline_surface().is_none());
    assert_torus_grid(torus);
}

#[test]
fn torus_is_rational_not_polynomial() {
    let torus = Torus::new_unchecked(Point3::origin(), 3.0, 1.0);
    assert!(torus.try_into_bspline_surface().is_none());
}

#[test]
fn sphere_unit_matches_analytic_on_grid() {
    assert_sphere_grid(Sphere::new(Point3::origin(), 1.0));
}

#[test]
fn sphere_offset_matches_analytic_on_grid() {
    assert_sphere_grid(Sphere::new(Point3::new(1.0, 2.0, 3.0), 4.56));
}

#[test]
fn sphere_tiny_matches_analytic_on_grid() {
    assert_sphere_grid(Sphere::new(Point3::new(-0.02, 0.05, 0.01), 0.1));
}

#[test]
fn sphere_poles_collapse() {
    let sphere = Sphere::new(Point3::new(1.0, -1.0, 2.0), 2.5);
    let conv = as_nurbs((sphere.try_into_homogeneous_bspline_surface()).unwrap());
    let north = sphere.center() + Vector3::new(0.0, 0.0, sphere.radius());
    let south = sphere.center() + Vector3::new(0.0, 0.0, -sphere.radius());
    let tol = 1.0e-9 * sphere.radius();
    for t in grid_params() {
        assert!(
            conv.evaluate(0.0, t).distance(north) <= tol,
            "north pole at t={t}"
        );
        assert!(
            conv.evaluate(1.0, t).distance(south) <= tol,
            "south pole at t={t}"
        );
    }
}

#[test]
fn sphere_longitude_seam_is_periodic() {
    let sphere = Sphere::new(Point3::origin(), 3.0);
    let conv = as_nurbs((sphere.try_into_homogeneous_bspline_surface()).unwrap());
    let tol = 1.0e-9 * sphere.radius();
    for s in grid_params() {
        assert!(
            conv.evaluate(s, 0.0).distance(conv.evaluate(s, 1.0)) <= tol,
            "longitude seam not periodic at u={s}"
        );
    }
}

#[test]
fn sphere_is_rational_not_polynomial() {
    assert!(
        Sphere::new(Point3::origin(), 1.0)
            .try_into_bspline_surface()
            .is_none()
    );
}

// -----------------------------------------------------------------------
// Trim-driven span of the swept analytic surfaces (stage P-CONV).
//
// A STEP `CYLINDRICAL_SURFACE` loads as
// `Processor<RevolutionSurface<Line<Point3>>, Matrix4>` with a UNIT-LENGTH
// profile line and `orientation = false`, so the untrimmed conversion emits
// one axial unit of a surface the analytic form treats as unbounded. Nothing
// in the workspace pinned that before, which is why it survived.
// -----------------------------------------------------------------------

/// The STEP loader's own construction (`step_types.rs`, `CylindricalSurface`
/// -> `step_geometry::CylindricalSurface`): a unit-length profile line at
/// `center + x * radius`, revolved about `axis`, wrapped in an INVERTED
/// processor (which swaps the `(u, v)` axes, so `v` is the profile axis).
fn step_cylinder(
    center: Point3,
    axis: Vector3,
    radius: f64,
) -> Processor<RevolutionSurface<Line<Point3>>, Matrix4> {
    let radial = Vector3::unit_x();
    let start = center + radial * radius;
    let mut cylinder = Processor::new(RevolutionSurface::by_revolution(
        Line(start, start + axis),
        center,
        axis,
    ));
    cylinder.invert();
    cylinder
}

fn control_net_bbox(surface: &BsplineSurface<Vector4>) -> (Point3, Point3) {
    surface
        .control_points()
        .iter()
        .flat_map(|row| row.iter())
        .map(|point| point.to_point())
        .fold(
            (
                Point3::new(f64::MAX, f64::MAX, f64::MAX),
                Point3::new(f64::MIN, f64::MIN, f64::MIN),
            ),
            |(min, max), point| {
                (
                    Point3::new(min.x.min(point.x), min.y.min(point.y), min.z.min(point.z)),
                    Point3::new(max.x.max(point.x), max.y.max(point.y), max.z.max(point.z)),
                )
            },
        )
}

/// THE REGRESSION PIN. A cylinder whose face is trimmed to `v` in `[0, 80]`
/// must convert to a control net that spans all 80 units, not the profile
/// line's incidental 1.
#[test]
fn trimmed_cylinder_control_net_spans_the_face_not_the_profile() {
    let cylinder = step_cylinder(Point3::origin(), Vector3::unit_z(), 8.0);

    // Untrimmed: the one-unit stub, unchanged.
    let stub = (cylinder.try_into_homogeneous_bspline_surface()).expect("cylinder converts");
    let (stub_min, stub_max) = control_net_bbox(&stub);
    assert!(
        (stub_max.z - stub_min.z - 1.0).abs() < 1.0e-12,
        "{stub_min:?} {stub_max:?}"
    );

    // `v` is the profile axis (the processor is inverted), so the face's
    // trim rectangle is (angle, height).
    let converted = (cylinder
        .try_into_homogeneous_bspline_surface_over(Some(((0.0, 1.0), (0.0, 80.0)))))
    .expect("trimmed cylinder converts");
    assert_eq!(
        converted.surface_frame_axes,
        (false, true),
        "the re-spanned axis must be reported to the consumer"
    );
    let trimmed = converted.surface;
    let (min, max) = control_net_bbox(&trimmed);
    assert!(
        min.z <= 0.0 + 1.0e-12 && max.z >= 80.0 - 1.0e-12,
        "converted control net must cover the whole 80-unit face, got z in [{}, {}]",
        min.z,
        max.z
    );
    // Radially it is still exactly the r = 8 cylinder's control polygon: the
    // rational-quadratic circle's control points project onto the square
    // circumscribing radius 8, so the net's x/y extent is exactly +-8.
    assert!((max.x - 8.0).abs() < 1.0e-9 && (min.x + 8.0).abs() < 1.0e-9);
    assert!((max.y - 8.0).abs() < 1.0e-9 && (min.y + 8.0).abs() < 1.0e-9);

    // Knot span: the emitted `v` parameter IS the surface's own profile
    // parameter over the requested interval, not a renormalized copy.
    let (_, v_knots) = trimmed.knot_vectors();
    assert!((v_knots[0] - 0.0).abs() < 1.0e-12);
    assert!((v_knots[v_knots.len() - 1] - 80.0).abs() < 1.0e-12);

    // And it is still EXACTLY the same cylinder: every evaluated point sits
    // on radius 8, and `evaluate` agrees with the analytic surface.
    let conv = as_nurbs(trimmed);
    for s in grid_params() {
        for t in grid_params() {
            let v = 80.0 * t;
            let got = conv.evaluate(s, v);
            let want = ParametricSurface::evaluate(&cylinder, s * 2.0 * PI, v);
            let radius = got.x.hypot(got.y);
            assert!(
                (radius - 8.0).abs() <= 1.0e-9 * 80.0,
                "off-cylinder at ({s},{v}): r={radius}"
            );
            assert!(
                (got.z - v).abs() <= 1.0e-9 * 80.0,
                "height mismatch at ({s},{v}): {got:?}"
            );
            // The angular map is the exact rational-circle map, so compare
            // against the analytic surface at the SAME evaluated angle.
            let angle = full_circle_angle(s);
            let want_at_angle = ParametricSurface::evaluate(&cylinder, angle, v);
            assert!(
                got.distance(want_at_angle) <= 1.0e-9 * 80.0,
                "evaluation mismatch at ({s},{v}): got {got:?} want {want_at_angle:?} \
                 (untrimmed reference {want:?})"
            );
        }
    }
}

/// Overlapping trims do not require a re-span, but that is an optimization detail:
/// the correctness contract is simply that the emitted surface still represents the
/// requested analytic cylinder wherever the face actually uses it.
#[test]
fn overlapping_trim_stays_on_the_exact_cylinder() {
    let cylinder = step_cylinder(Point3::new(1.0, -2.0, 3.0), Vector3::unit_z(), 2.5);
    for trim in [
        // Exactly the profile's own range.
        ((0.0, 1.0), (0.0, 1.0)),
        // The upstream trim pad (`expand_param_axis_range`, at least
        // KERNEL_EPSILON): exercise only the actual profile overlap.
        ((0.0, 1.0), (-1.0e-6, 1.0 + 1.0e-6)),
        // Strictly inside.
        ((0.0, 1.0), (0.25, 0.75)),
    ] {
        let converted = (cylinder.try_into_homogeneous_bspline_surface_over(Some(trim)))
            .expect("cylinder converts");
        let surface = as_nurbs(converted.surface);
        let v0 = trim.1.0.max(0.0);
        let v1 = trim.1.1.min(1.0);
        for s in grid_params() {
            let angle = full_circle_angle(s);
            for fraction in grid_params() {
                let v = f64::mul_add(v1 - v0, fraction, v0);
                let got = surface.evaluate(s, v);
                let want = ParametricSurface::evaluate(&cylinder, angle, v);
                assert!(
                    got.distance(want) <= 1.0e-9,
                    "overlapping trim {trim:?} moved the cylinder at ({s}, {v}): got {got:?}, want {want:?}"
                );
            }
        }
    }

    // A trim that genuinely reaches below the profile start must cover that
    // geometry too; how the converter chooses its control net is irrelevant.
    let below = (cylinder
        .try_into_homogeneous_bspline_surface_over(Some(((0.0, 1.0), (-0.6, 1.0)))))
    .expect("cylinder converts");
    let below = as_nurbs(below.surface);
    for s in grid_params() {
        let angle = full_circle_angle(s);
        for fraction in grid_params() {
            let v = 1.6f64.mul_add(fraction, -0.6);
            let got = below.evaluate(s, v);
            let want = ParametricSurface::evaluate(&cylinder, angle, v);
            assert!(
                got.distance(want) <= 1.0e-9,
                "expanded trim must remain the exact cylinder at ({s}, {v})"
            );
        }
    }
}

/// Supplying no trim, or supplying a trim to a surface whose conversion does not
/// need sweep-domain recovery, must still produce the correct analytic geometry.
/// We deliberately do not require identical control points or knot vectors.
#[test]
fn optional_trim_preserves_analytic_geometry() {
    let cylinder = step_cylinder(Point3::origin(), Vector3::unit_z(), 3.0);
    let cylinder_surface = as_nurbs(
        (cylinder.try_into_homogeneous_bspline_surface_over(None))
            .expect("cylinder converts")
            .surface,
    );
    for s in grid_params() {
        let angle = full_circle_angle(s);
        for v in grid_params() {
            let got = cylinder_surface.evaluate(s, v);
            let want = ParametricSurface::evaluate(&cylinder, angle, v);
            assert!(got.distance(want) <= 1.0e-9);
        }
    }

    let trim = Some(((0.0, 1.0), (-500.0, -400.0)));

    let sphere = Sphere::new(Point3::new(1.0, 2.0, 3.0), 4.0);
    let sphere_surface = as_nurbs(
        (sphere.try_into_homogeneous_bspline_surface_over(trim))
            .expect("sphere converts")
            .surface,
    );
    for s in grid_params() {
        let u = meridian_colatitude(s);
        for v in grid_params() {
            let angle = full_circle_angle(v);
            let got = sphere_surface.evaluate(s, v);
            let want = sphere.evaluate(u, angle);
            assert!(got.distance(want) <= 4.0e-9);
        }
    }

    let torus = Torus::new_unchecked(Point3::origin(), 3.0, 1.0);
    let torus_surface = as_nurbs(
        (torus.try_into_homogeneous_bspline_surface_over(trim))
            .expect("torus converts")
            .surface,
    );
    for s in grid_params() {
        let u = full_circle_angle(s);
        for v in grid_params() {
            let angle = full_circle_angle(v);
            let got = torus_surface.evaluate(s, v);
            let want = torus.evaluate(u, angle);
            assert!(got.distance(want) <= 4.0e-9);
        }
    }

    let plane = Plane::new(
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    );
    let plane_surface = as_nurbs(
        (plane.try_into_homogeneous_bspline_surface_over(trim))
            .expect("plane converts")
            .surface,
    );
    for u in grid_params() {
        for v in grid_params() {
            let got = plane_surface.evaluate(u, v);
            let want = plane.evaluate(u, v);
            assert!(got.distance(want) <= 1.0e-12);
        }
    }
}

/// A cone is the same `RevolutionSurface<Line>` with a slanted profile, so
/// the widened sweep must stay the exact cone -- the radius has to keep
/// growing linearly along the axis, not freeze at the stub's.
#[test]
fn trimmed_cone_stays_an_exact_cone() {
    // Half-angle 45 degrees: profile from (1, 0, 0) towards (2, 0, 1).
    let start = Point3::new(1.0, 0.0, 0.0);
    let mut cone = Processor::new(RevolutionSurface::by_revolution(
        Line(start, start + Vector3::new(1.0, 0.0, 1.0)),
        Point3::origin(),
        Vector3::unit_z(),
    ));
    cone.invert();
    let converted_surface = as_nurbs(
        (cone.try_into_homogeneous_bspline_surface_over(Some(((0.0, 1.0), (10.0, 40.0)))))
            .expect("cone converts")
            .surface,
    );
    for s in grid_params() {
        for t in grid_params() {
            let v = 30.0f64.mul_add(t, 10.0);
            let point = converted_surface.evaluate(s, v);
            let radius = point.x.hypot(point.y);
            // On this cone radius == 1 + height and height == v.
            assert!((point.z - v).abs() <= 1.0e-9 * 40.0, "height at ({s},{v})");
            assert!(
                (radius - (1.0 + v)).abs() <= 1.0e-9 * 40.0,
                "off-cone at ({s},{v}): r={radius} expected {}",
                1.0 + v
            );
        }
    }
}

#[test]
fn transformed_torus_via_processor_lies_on_surface() {
    // General placement rides the pre-existing `Processor<_, Matrix4>` arm;
    // confirm the composed surface is the correctly reoriented torus.
    let torus = Torus::new_unchecked(Point3::origin(), 3.0, 1.0);
    // Rotate about x by 0.6 rad (tilts the torus axis off +z), then translate.
    let (sn, cs) = 0.6f64.sin_cos();
    let rot_x = Matrix4::from_cols(
        Vector4::new(1.0, 0.0, 0.0, 0.0),
        Vector4::new(0.0, cs, sn, 0.0),
        Vector4::new(0.0, -sn, cs, 0.0),
        Vector4::new(0.0, 0.0, 0.0, 1.0),
    );
    let transform = Matrix4::from_translation(Vector3::new(5.0, -3.0, 2.0)) * rot_x;
    let placed = Processor::with_transform(torus, transform);
    let converted_surface =
        as_nurbs((placed.try_into_homogeneous_bspline_surface()).expect("placed torus converts"));
    let inv = (transform.invert()).expect("rigid transform is invertible");
    let tol = 1.0e-9 * (torus.large_radius() + torus.small_radius());
    for s in grid_params() {
        for t in grid_params() {
            let got = converted_surface.evaluate(s, t);
            let local_h = inv * got.to_homogeneous();
            let local = Point3::new(
                local_h.x / local_h.w,
                local_h.y / local_h.w,
                local_h.z / local_h.w,
            );
            let off = torus_surface_residual(&torus, local);
            assert!(off <= tol, "placed torus off-surface at ({s},{t}): {off}");
        }
    }
}

#[test]
fn bounded_revolution_net_preserves_nonzero_near_axis_orbits() {
    let radius = KERNEL_EPSILON * 0.5;
    let profile = BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(1),
        vec![Point3::new(radius, 0.0, 0.0), Point3::new(radius, 0.0, 1.0)],
    );
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
    assert!(surface.homogeneous_net_covers_domain());
    assert!(!surface.supports_exact_patch_domains());
    let converted = as_nurbs(
        surface
            .try_into_homogeneous_bspline_surface()
            .expect("bounded orbit"),
    );
    for u in [0.0, 0.5, 1.0] {
        for v in grid_params() {
            let expected = surface.evaluate(u, full_circle_angle(v));
            assert!(converted.evaluate(u, v).distance(expected) <= 1.0e-12);
        }
    }
    let line = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0));
    let cylinder = RevolutionSurface::by_revolution(line, Point3::origin(), Vector3::unit_z());
    assert!(!cylinder.homogeneous_net_covers_domain());
    assert!(cylinder.try_into_homogeneous_bspline_surface().is_some());
}
