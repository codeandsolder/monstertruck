use monstertruck_geometry::prelude::*;
use proptest::prelude::*;
use std::f64::consts::{PI, TAU};

proptest! {
    #[test]
    fn test_der_mn(
        (u, v) in (0f64..=PI, 0f64..=2.0 * PI),
        (m, n) in (0usize..=4, 0usize..=4),
        center in prop::array::uniform3(-100f64..=100.0),
        radius in 0.1f64..=10.0,
        u_derivate in prop::bool::ANY,
    ) {
        const EPS: f64 = 1.0e-4;
        let sphere = Sphere::new(Point3::from(center), radius);

        let (der0, der1) = if u_derivate {
            let der0 = sphere.derivative_mn(m + 1, n, u, v);
            let der1 = (sphere.derivative_mn(m, n, u + EPS, v) - sphere.derivative_mn(m, n, u - EPS, v)) / (2.0 * EPS);
            (der0, der1)
        } else {
            let der0 = sphere.derivative_mn(m, n + 1, u, v);
            let der1 = (sphere.derivative_mn(m, n, u, v + EPS) - sphere.derivative_mn(m, n, u, v - EPS)) / (2.0 * EPS);
            (der0, der1)
        };
        prop_assert!((der0 - der1).magnitude() < 0.01 * der0.magnitude());
    }
}

fn exec_search_parameter_test(
    center: [f64; 3],
    radius: f64,
    (u, v): (f64, f64),
    radial_offset: f64,
) -> std::result::Result<(), TestCaseError> {
    let center = Point3::from(center);
    let sphere = Sphere::new(center, radius);
    let point = sphere.evaluate(u, v);
    let parameter = sphere.search_parameter(point, None, 100);
    prop_assert!(parameter.is_some());
    if let Some((u0, v0)) = parameter {
        prop_assert_near!(sphere.evaluate(u0, v0), point);
    }

    let direction = (point - center).normalize();
    let off_surface = center + direction * (radius + radial_offset);
    prop_assert!(sphere.search_parameter(off_surface, None, 100).is_none());
    let nearest = sphere.search_nearest_parameter(off_surface, None, 100);
    prop_assert!(nearest.is_some());
    if let Some((u0, v0)) = nearest {
        prop_assert_near!(sphere.evaluate(u0, v0), point);
    }
    Ok(())
}

#[test]
fn search_parameter_round_trip_accepts_pole_coordinate_non_uniqueness() {
    let sphere = Sphere::new(Point3::origin(), 0.1);
    let source = (0.0, 3.156_350_833_534_037_6);
    let point = sphere.evaluate(source.0, source.1);
    let result = sphere.search_parameter(point, None, 100);

    assert!(result.is_some());
    if let Some((u, v)) = result {
        assert_near!(sphere.evaluate(u, v), point);
    }
}

#[test]
fn search_parameter_round_trip_accepts_periodic_seam_equivalence() {
    let sphere = Sphere::new(Point3::origin(), 1.0);
    let source = (PI / 2.0, 2.0 * PI);
    let point = sphere.evaluate(source.0, source.1);
    let result = sphere.search_parameter(point, None, 100);

    assert!(result.is_some());
    if let Some((u, v)) = result {
        assert_near!(sphere.evaluate(u, v), point);
    }
}

proptest! {
    #[test]
    fn search_parameter_test(
        center in prop::array::uniform3(-50f64..=50f64),
        radius in 0.1f64..100f64,
        (u, v) in (0f64..=PI, 0f64..=(2.0 * PI)),
        radial_offset in 0.01f64..0.1f64,
    ) {
        exec_search_parameter_test(center, radius, (u, v), radial_offset)?;
    }

}

proptest! {
    /// `search_nearest_parameter` must return a finite `(u, v)` for any
    /// point on the sphere's axis-of-symmetry through `center`, including
    /// the exact poles. Without the `sinu == 0` guard, the algorithm
    /// computes `0 / 0` and propagates `NaN` through `clamp` and `acos`.
    ///
    /// Three regimes all hit the pole singularity:
    /// - `axis_displacement == radius`: point sits exactly at a pole on
    ///   the sphere surface.
    /// - `axis_displacement < radius` (non-zero): point is inside the
    ///   sphere on the axis; nearest sphere point is still a pole.
    /// - `axis_displacement > radius`: point is outside the sphere on
    ///   the axis; nearest sphere point is still a pole.
    ///
    /// `axis_displacement` is bounded away from zero because
    /// `point == center` is a *different* singularity, handled by its
    /// own guard and covered by `search_nearest_parameter_at_exact_center_is_finite`.
    #[test]
    fn search_nearest_parameter_on_axis_is_finite(
        center in prop::array::uniform3(-50f64..=50f64),
        radius in 0.1f64..50f64,
        axis_displacement in 0.01f64..100f64,
        positive_axis in prop::bool::ANY,
    ) {
        let center = Point3::from(center);
        let sphere = Sphere::new(center, radius);
        let direction = if positive_axis { 1.0 } else { -1.0 };
        let axis_point = center + Vector3::new(0.0, 0.0, direction * axis_displacement);
        let (u, v) = sphere
            .search_nearest_parameter(axis_point, None, 100)
            .expect("a point on the axis-of-symmetry must yield a (u, v).");
        prop_assert!(u.is_finite() && v.is_finite());
        let projected = sphere.evaluate(u, v);
        let expected = center + Vector3::new(0.0, 0.0, direction * radius);
        // The pole evaluation drifts by ~`sqrt(2 * ulp(1.0))` in `u`,
        // which becomes ~`radius * 1.5e-8` in 3D distance. Accept up to
        // the kernel's standard `KERNEL_EPSILON`.
        prop_assert_near!(projected, expected);
    }
}

#[test]
fn sphere_derivation_test() {
    const N: u32 = 100;
    let center = Point3::new(1.0, 2.0, 3.0);
    let radius = 4.56;
    let sphere = Sphere::new(center, radius);
    for i in 0..N {
        for j in 0..N {
            let u = PI * f64::from(i) / f64::from(N);
            let v = 2.0 * PI * f64::from(j) / f64::from(N);
            let normal = sphere.normal(u, v);
            assert!(normal.dot(sphere.derivative_u(u, v)).so_small());
            assert!(normal.dot(sphere.derivative_v(u, v)).so_small());
        }
    }
}

#[test]
fn search_nearest_parameter_at_exact_north_pole_is_finite() {
    // At `u = 0` the sphere parameterisation has a coordinate singularity:
    // `sinu == 0` and `cosv = radius[0] / sinu` would be `0 / 0 = NaN`.
    // The pole guard picks `v = 0` arbitrarily so the result is finite.
    let center = Point3::new(0.5, 0.5, 0.5);
    let sphere = Sphere::new(center, 1.0);
    let north_pole = center + Vector3::unit_z();
    let (u, v) = sphere
        .search_nearest_parameter(north_pole, None, 100)
        .expect("north pole should map to a valid (u, v).");
    assert!(u.is_finite() && v.is_finite());
    assert!(sphere.evaluate(u, v).distance(north_pole) < 1.0e-9);
}

#[test]
fn search_nearest_parameter_at_exact_south_pole_is_finite() {
    // Same singularity at `u = π`. Symmetric to the north-pole case.
    let center = Point3::origin();
    let sphere = Sphere::new(center, 2.0);
    let south_pole = center + Vector3::new(0.0, 0.0, -2.0);
    let (u, v) = sphere
        .search_nearest_parameter(south_pole, None, 100)
        .expect("south pole should map to a valid (u, v).");
    assert!(u.is_finite() && v.is_finite());
    assert!(sphere.evaluate(u, v).distance(south_pole) < 1.0e-9);
}

#[test]
fn search_nearest_parameter_at_exact_center_is_finite() {
    // `point == center` is the second coordinate singularity (the first
    // being the poles): `radial_vector.normalize()` would divide by zero
    // and propagate `NaN`. Every (u, v) on the sphere is equidistant
    // from the center; the guard returns the arbitrary `(0, 0)`.
    let center = Point3::new(1.5, -2.5, 3.5);
    let sphere = Sphere::new(center, 0.7);
    let (u, v) = sphere
        .search_nearest_parameter(center, None, 100)
        .expect("the sphere's center must yield a (u, v).");
    assert!(u.is_finite() && v.is_finite());
    // The returned `(u, v)` must be a valid point on the sphere.
    assert_near!(sphere.evaluate(u, v).distance(center), 0.7);
}

#[test]
fn search_nearest_parameter_near_north_pole_is_finite() {
    // Catastrophic cancellation in `point - center` for a center far
    // from the origin produces a unit vector whose `z`-coordinate is
    // slightly above `1.0` after `normalize()`. Without the
    // `f64::clamp` guard the subsequent `acos` returns `NaN`.
    let center = Point3::new(1.0e6, 1.0e6, 1.0e6);
    let sphere = Sphere::new(center, 1.0);
    let near_north_pole = center + Vector3::new(1.0e-10, 1.0e-10, 1.0);
    let (u, v) = sphere
        .search_nearest_parameter(near_north_pole, None, 100)
        .expect("near-pole point should map to a valid (u, v).");
    assert!(u.is_finite() && v.is_finite());
}

/// **A coarse chord on a small sphere must not panic** -- spec 012 U1.2.
///
/// `Sphere::parameter_division` carried `assert!(tol < self.radius)`. While
/// STEP spheres reached the tessellator as rational nets, nothing dispatched
/// here and the assert was unreachable; U1.2 routes them onto this closed form
/// so that they stop costing 2,876,754 adaptive refinement cells over ROTOR's
/// ten sphere faces, and the assert became reachable from the DISPLAY path.
///
/// The reaching input is ordinary: a viewer picks its chord from the assembly's
/// bbox diagonal, so a 2 mm fillet ball inside a 5 m assembly is asked for a
/// chord several times its own radius. `ParameterDivision2D` returns
/// `(Vec<f64>, Vec<f64>)` and has no refusal channel, and its ~20 impls are
/// consumed by viewers, area/volume and mesh export, none of which has anywhere
/// to put one -- so a panic there is ledger C11, not a diagnostic.
///
/// The contract is geometric rather than algorithmic: every positive chord
/// tolerance yields finite, monotone coverage of the requested domain, and no
/// interval exceeds the angular step implied by the allowed sagitta.
#[test]
fn a_chord_coarser_than_the_radius_divides_instead_of_panicking() {
    let sphere = Sphere::new(Point3::new(1.0, -2.0, 3.0), 0.002);
    let range = ((0.0, PI), (0.0, 2.0 * PI));

    for tol in [0.002, 0.005, 5.0, 5000.0] {
        let (polar_samples, azimuth_samples) = sphere.parameter_division(range, tol);
        assert!(
            polar_samples.len() >= 2 && azimuth_samples.len() >= 2,
            "tol {tol} must still yield a division, got {}x{}",
            polar_samples.len(),
            azimuth_samples.len(),
        );
        assert!((polar_samples[0] - range.0.0).abs() <= 1.0e-12);
        assert!((*polar_samples.last().unwrap() - range.0.1).abs() <= 1.0e-12);
        assert!((azimuth_samples[0] - range.1.0).abs() <= 1.0e-12);
        assert!((*azimuth_samples.last().unwrap() - range.1.1).abs() <= 1.0e-12);
        assert!(
            polar_samples
                .iter()
                .chain(azimuth_samples.iter())
                .all(|t| t.is_finite()),
            "tol {tol} produced a non-finite parameter",
        );
    }

    let big = Sphere::new(Point3::origin(), 53.0);
    for tol in [1.0e-3, 1.0e-2, 1.0e-1, 1.0, 10.0, 53.0, 100.0] {
        let effective_ratio = f64::min(tol / big.radius(), 1.0);
        let max_delta = 2.0 * f64::acos(1.0 - effective_ratio);
        let (polar_samples, azimuth_samples) = big.parameter_division(range, tol);

        for (label, division, expected_range) in [
            ("u", &polar_samples, range.0),
            ("v", &azimuth_samples, range.1),
        ] {
            assert!(
                (division[0] - expected_range.0).abs() <= 1.0e-12
                    && (*division.last().unwrap() - expected_range.1).abs() <= 1.0e-12,
                "{label} division at tol {tol} must cover the full requested parameter range",
            );
            assert!(
                division.windows(2).all(|w| {
                    w[0].is_finite()
                        && w[1].is_finite()
                        && w[1] > w[0]
                        && w[1] - w[0] <= max_delta + 1.0e-12
                }),
                "{label} division at tol {tol} violates finite monotone coverage or the sagitta-derived angular limit {max_delta}",
            );
        }
    }
}

/// A degree-one rational curve can touch the sphere at its sole interior
/// sample even though its endpoints are a full distance off the surface.
#[test]
fn rational_curve_inclusion_rejects_tangent_chord_with_outside_endpoints() {
    let sphere = Sphere::new(Point3::origin(), 1.0);
    let tangent = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(1),
        vec![
            Vector4::new(1.0, -1.0, 0.0, 1.0),
            Vector4::new(1.0, 1.0, 0.0, 1.0),
        ],
    ));
    assert_near!(tangent.evaluate(0.5), Point3::new(1.0, 0.0, 0.0));
    assert!(!IncludeCurve::include(&sphere, &tangent));
}

/// Degree zero must not accidentally pass an empty interior-sampling loop.
#[test]
fn rational_curve_inclusion_checks_constant_curves() {
    let sphere = Sphere::new(Point3::origin(), 1.0);
    let inside = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(0),
        vec![Vector4::new(1.0, 0.0, 0.0, 1.0)],
    ));
    let outside = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(0),
        vec![Vector4::new(2.0, 0.0, 0.0, 1.0)],
    ));
    assert!(IncludeCurve::include(&sphere, &inside));
    assert!(!IncludeCurve::include(&sphere, &outside));

    // Degree-zero splines may contain multiple constant spans: verifying
    // only their endpoints is not enough if a middle span goes off-sphere.
    let piecewise = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::from(vec![0.0, 1.0, 2.0, 3.0]),
        vec![
            Vector4::new(1.0, 0.0, 0.0, 1.0),
            Vector4::new(2.0, 0.0, 0.0, 1.0),
            Vector4::new(0.0, 1.0, 0.0, 1.0),
        ],
    ));
    assert!(!IncludeCurve::include(&sphere, &piecewise));
}

/// Interior-only sampling plus global endpoints can still miss a curve
/// passing outside at a *middle* knot between two sampled sphere crossings.
#[test]
fn rational_curve_inclusion_rejects_off_sphere_internal_knots() {
    let sphere = Sphere::new(Point3::origin(), 1.0);
    let excursion = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::from(vec![0.0, 0.0, 1.0, 2.0, 2.0]),
        vec![
            Vector4::new(-1.0, 0.0, 0.0, 1.0),
            Vector4::new(3.0, 0.0, 0.0, 1.0),
            Vector4::new(-1.0, 0.0, 0.0, 1.0),
        ],
    ));
    for t in [0.0, 0.5, 1.5, 2.0] {
        assert!(sphere.include(excursion.evaluate(t)), "t={t}");
    }
    assert!(!sphere.include(excursion.evaluate(1.0)));
    assert!(!IncludeCurve::include(&sphere, &excursion));
}

/// Exact rational quadratic quarter-circle arcs remain included.
#[test]
fn rational_curve_inclusion_accepts_true_spherical_arc() {
    let sphere = Sphere::new(Point3::origin(), 1.0);
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(2),
        vec![
            Vector4::new(1.0, 0.0, 0.0, 1.0),
            Vector4::new(w, w, 0.0, w),
            Vector4::new(0.0, 1.0, 0.0, 1.0),
        ],
    ));
    assert!(IncludeCurve::include(&sphere, &arc));
}

#[test]
fn spherical_inverse_preserves_small_transverse_displacements_and_seam_angles() {
    // Atan2 preserves both angular coordinates without subtracting nearly
    // equal squared lengths. Exercise the exact and nearest query paths.
    let sphere = Sphere::new(Point3::origin(), 3.0);
    for polar in [1.0e-9, 0.6, PI - 1.0e-9] {
        for longitude in [1.0e-9, 1.2, TAU - 1.0e-9] {
            let point = sphere.evaluate(polar, longitude);
            for projected in [
                sphere.search_parameter(point, Some((polar, longitude)), 0),
                sphere.search_nearest_parameter(point, Some((polar, longitude)), 0),
            ] {
                let (u, v) = projected.expect("finite spherical inverse");
                assert!(sphere.evaluate(u, v).distance(point) < 1.0e-13);
                assert!((u - polar).abs() < 1.0e-13);
                assert!((v - longitude).abs() < 1.0e-13);
            }
        }
    }
}

#[test]
fn nearest_spherical_inverse_does_not_replace_small_nonzero_radial_vectors() {
    let sphere = Sphere::new(Point3::origin(), 2.0);
    let near_center = Point3::new(1.0e-9, -2.0e-9, 3.0e-9);
    let (u, v) = sphere
        .search_nearest_parameter(near_center, None, 0)
        .expect("nonzero radial direction determines the nearest point");
    let expected = Point3::origin() + near_center.to_vec().normalize() * 2.0;
    assert!(sphere.evaluate(u, v).distance(expected) < 1.0e-13);
}
