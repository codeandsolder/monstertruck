//! Unit tests for the parent module (`double_projection_tests`).
//!
//! Split out of the module file so the source stays readable. The module
//! name is unchanged, so every test keeps its path and its identity.

use super::*;
use crate::prelude::{RevolutionSurface, Sphere, prop_assert_near};
use monstertruck_core::{MetricSpace, Transform, Zero};
use monstertruck_traits::ParametricSurface;
use proptest::prelude::*;
use std::f64::consts::PI;
type PResult = std::result::Result<(), TestCaseError>;

#[test]
fn surface_curve_cut_preserves_exact_split_without_deforming_approximate_leader() {
    // The two orthogonal carrier planes intersect exactly on the X axis.
    // The imported 3D leader merely approximates their intersection.
    let plane0 = Plane::xy();
    let plane1 = Plane::zx();
    let leader = Line(
        Point3::new(0.0, 0.002, 0.002),
        Point3::new(2.0, 0.002, 0.002),
    );
    let mut curve = SurfaceCurve::with_boundaries(
        plane0,
        plane1,
        leader,
        None::<Line<Point3>>,
        None::<Line<Point3>>,
    );
    let t = 0.43;
    let exact = curve.evaluate(t);
    assert!(exact.distance(Point3::new(0.86, 0.0, 0.0)) < 1e-10);
    let original_leader = *curve.leader();
    let mut later = curve.cut(t);
    assert!(curve.back().distance(exact) < 1e-10);
    assert!(later.front().distance(exact) < 1e-10);
    assert!(curve.leader().back().distance(exact) > 0.001);
    assert!(later.leader().front().distance(exact) > 0.001);
    assert!(original_leader.evaluate(t).distance(exact) > 0.001);
    for part in [&curve, &later] {
        assert!(part.front().x.is_finite());
        assert!(part.back().x.is_finite());
    }
    later.invert();
    assert!(later.back().distance(exact) < 1e-10);
    later.invert();
    assert!(later.front().distance(exact) < 1e-10);
    let translation = Matrix4::from_translation(Vector3::new(4.0, -3.0, 2.0));
    later.transform_by(translation);
    assert!(later.front().distance(translation.transform_point(exact)) < 1e-10);
}

#[test]
fn surface_curve_multiple_cuts_keep_both_analytic_nodes() {
    let mut curve = SurfaceCurve::with_boundaries(
        Plane::xy(),
        Plane::zx(),
        Line(
            Point3::new(0.0, 0.001, 0.002),
            Point3::new(3.0, 0.001, 0.002),
        ),
        None::<Line<Point3>>,
        None::<Line<Point3>>,
    );
    let first = curve.evaluate(0.25);
    let second = curve.evaluate(0.75);
    let mut remainder = curve.cut(0.25);
    let tail = remainder.cut(0.5 / (1.0 - 0.25));
    assert!(curve.back().distance(first) < 1e-10);
    assert!(remainder.front().distance(first) < 1e-10);
    assert!(remainder.back().distance(second) < 1e-10);
    assert!(tail.front().distance(second) < 1e-10);
    assert!(tail.back().distance(Point3::new(3.0, 0.001, 0.002)) < 1e-10);
}

// A chart supporting local inverses but with no global inverse oracle.
// Explicit local UVs are enough to solve the exact transverse intersection.
#[derive(Clone, Copy, Debug, PartialEq)]
struct LocalPlane(Plane);

impl ParametricSurface for LocalPlane {
    type Point = Point3;
    type Vector = Vector3;

    fn evaluate(&self, u: f64, v: f64) -> Point3 { self.0.evaluate(u, v) }
    fn derivative_u(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_u(u, v) }
    fn derivative_v(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_v(u, v) }
    fn derivative_uu(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_uu(u, v) }
    fn derivative_uv(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_uv(u, v) }
    fn derivative_vv(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_vv(u, v) }
    fn derivative_mn(&self, m: usize, n: usize, u: f64, v: f64) -> Vector3 {
        self.0.derivative_mn(m, n, u, v)
    }
}

impl ParametricSurface3D for LocalPlane {}

impl SearchNearestParameter<SurfaceParameter> for LocalPlane {
    type Point = Point3;

    fn search_nearest_parameter<H: Into<crate::prelude::SearchParameterHint2D>>(
        &self,
        point: Point3,
        hint: H,
        trials: usize,
    ) -> Option<(f64, f64)> {
        let hint = hint.into();
        if matches!(hint, crate::prelude::SearchParameterHint2D::Parameter(..)) {
            self.0.search_nearest_parameter(point, hint, trials)
        } else {
            None
        }
    }
}

#[test]
fn local_chart_witnesses_survive_surface_curve_split_and_reversal() -> anyhow::Result<()> {
    let a = LocalPlane(Plane::xy());
    let b = LocalPlane(Plane::zx());
    let witnesses = [0.0, 0.5, 1.0, 1.5, 2.0]
        .into_iter()
        .map(|x| {
            let point = Point3::new(x, 0.0, 0.0);
            let uv0 = a.0.search_nearest_parameter(point, None, 100).unwrap();
            let uv1 = b.0.search_nearest_parameter(point, None, 100).unwrap();
            IntersectionSeedWitness {
                point,
                uv: [uv0.into(), uv1.into()],
            }
        })
        .collect();
    let guide = IntersectionSeedGuide::new(witnesses, 0.01, 1e-8)
        .ok_or_else(|| anyhow::anyhow!("valid local witnesses"))?;
    let leader = Line(
        Point3::new(0.0, 0.002, 0.002),
        Point3::new(2.0, 0.002, 0.002),
    );
    let unguided = IntersectionCurve::new(a, b, leader);
    let guided = unguided.clone().with_seed_guide(Some(guide.clone()));
    assert_eq!(
        guided, unguided,
        "solver hints do not change geometric identity"
    );
    for i in 1..40 {
        let t = f64::from(i) / 40.0;
        let (p, uv0, uv1) = guided
            .search_triple(t, 100)
            .ok_or_else(|| anyhow::anyhow!("local chart intersection"))?;
        assert!(p.distance(Point3::new(2.0 * t, 0.0, 0.0)) < 1e-10);
        assert!(p.distance(a.evaluate(uv0.x, uv0.y)) < 1e-10);
        assert!(p.distance(b.evaluate(uv1.x, uv1.y)) < 1e-10);
    }

    let mut surface_curve =
        SurfaceCurve::with_boundaries(a, b, leader, None::<Line<Point3>>, None::<Line<Point3>>)
            .with_seed_guide(Some(guide));
    let split = surface_curve.evaluate(0.4);
    let mut later = surface_curve.cut(0.4);
    assert!(surface_curve.back().distance(split) < 1e-10);
    assert!(later.front().distance(split) < 1e-10);
    assert!(later.evaluate(0.5).distance(Point3::new(1.4, 0.0, 0.0)) < 1e-10);
    later.invert();
    assert!(later.evaluate(0.5).distance(Point3::new(1.4, 0.0, 0.0)) < 1e-10);
    assert!(later.back().distance(split) < 1e-10);
    Ok(())
}

#[test]
fn advisory_witnesses_cannot_certify_disjoint_carriers() -> anyhow::Result<()> {
    let a = Plane::xy();
    let b = Plane::new(
        Point3::new(0.0, 0.0, 0.1),
        Point3::new(1.0, 0.0, 0.1),
        Point3::new(0.0, 1.0, 0.1),
    );
    let witnesses = [0.0, 1.0]
        .into_iter()
        .map(|x| IntersectionSeedWitness {
            point: Point3::new(x, 0.0, 0.0),
            uv: [Point2::new(x, 0.0); 2],
        })
        .collect();
    let guide = IntersectionSeedGuide::new(witnesses, 0.01, 1e-8)
        .ok_or_else(|| anyhow::anyhow!("finite advisory samples"))?;
    let curve = IntersectionCurve::new(a, b, Line(Point3::origin(), Point3::new(1.0, 0.0, 0.0)))
        .with_seed_guide(Some(guide));
    assert!(curve.search_triple(0.5, 100).is_none());
    Ok(())
}

fn unit_normal_candidate(u: [f64; 2]) -> Vector3 {
    let angle = 2.0 * PI * u[0];
    let w = f64::sqrt(u[1].mul_add(-u[1], 1.0));
    Vector3::new(w * f64::cos(angle), w * f64::sin(angle), u[1])
}

fn create_axis(n: Vector3) -> (Vector3, Vector3) {
    let idx = usize::from(n[0].abs() >= n[1].abs());
    let idx = if n[idx].abs() < n[2].abs() { idx } else { 2 };
    let mut e = Vector3::zero();
    e[idx] = 1.0;
    let x = n.cross(e).normalize();
    (x, n.cross(x))
}

fn exec_plane_case(c0: [f64; 3], n0: [f64; 2], c1: [f64; 3], n1: [f64; 2]) -> PResult {
    let c0 = Point3::from(c0);
    let n0 = unit_normal_candidate(n0);
    let (x, y) = create_axis(n0);
    let plane0 = Plane::new(c0, c0 + x, c0 + y);
    let c1 = Point3::from(c1);
    let n1 = unit_normal_candidate(n1);
    let (x, y) = create_axis(n1);
    let plane1 = Plane::new(c1, c1 + x, c1 + y);
    let n = n0.cross(n1).normalize();
    let mut o = None;
    for i in 0..10 {
        let t = f64::from(i);
        let p = Point3::origin() + t * n;
        let (q, p0, p1) = double_projection(&plane0, None, &plane1, None, p, n, 100)
            .unwrap_or_else(|| panic!("plane0: {plane0:?}\nplane1: {plane1:?}\n p: {p:?}"));
        prop_assert_near!(q, plane0.evaluate(p0.x, p0.y));
        prop_assert_near!(q, plane1.evaluate(p1.x, p1.y));
        if let Some(o) = o {
            prop_assert_near!(q.distance2(o), t * t);
        } else {
            o = Some(q);
        }
    }
    Ok(())
}

proptest! {
    #[test]
    fn plane_case(
        c0 in prop::array::uniform3(-1f64..=1f64),
        n0 in prop::array::uniform2(0f64..=1f64),
        c1 in prop::array::uniform3(-1f64..=1f64),
        n1 in prop::array::uniform2(0f64..=1f64),
    ) {
        exec_plane_case(c0, n0, c1, n1)?;
    }
}

fn exec_sphere_case(t: f64, r: f64) -> PResult {
    let sphere0 = Sphere::new(Point3::new(0.0, 0.0, 1.0), f64::sqrt(2.0));
    let sphere1 = Sphere::new(Point3::new(0.0, 0.0, -1.0), f64::sqrt(2.0));
    let p = Point3::new(r * f64::cos(t), r * f64::sin(t), 0.0);
    let n = Vector3::new(-f64::sin(t), f64::cos(t), 0.0);
    let (q, p0, p1) = double_projection(&sphere0, None, &sphere1, None, p, n, 100)
        .unwrap_or_else(|| panic!("p: {p:?}"));
    prop_assert_near!(q, sphere0.evaluate(p0.x, p0.y));
    prop_assert_near!(q, sphere1.evaluate(p1.x, p1.y));
    prop_assert_near!(q, Point3::new(f64::cos(t), f64::sin(t), 0.0));
    Ok(())
}

proptest! {
    #[test]
    fn sphere_case(t in 0f64..=(2.0 * PI), r in 0.5f64..=1.5f64) {
        exec_sphere_case(t, r)?;
    }
}

#[test]
fn transformed_inverted_supports_continue_local_intersection_branch() {
    let transform = Matrix4::from_cols(
        Vector4::unit_x(),
        Vector4::unit_y(),
        Vector4::unit_z(),
        Vector4::new(3.0, -2.0, 5.0, 1.0),
    );
    let sphere: Processor<Sphere, Matrix4> =
        Processor::with_transform(Sphere::new(Point3::origin(), f64::sqrt(2.0)), transform);

    let cylinder_profile = Line(Point3::new(1.0, 0.0, -2.0), Point3::new(1.0, 0.0, 2.0));
    let mut cylinder: Processor<RevolutionSurface<Line<Point3>>, Matrix4> =
        Processor::with_transform(
            RevolutionSurface::by_revolution(cylinder_profile, Point3::origin(), Vector3::unit_z()),
            transform,
        );
    cylinder.invert();

    // The untransformed surfaces intersect in two circles z=+-1. Continue on
    // the z=+1 branch from angle 0.2 to a transverse slice at angle 0.3.
    let source_angle = 0.2_f64;
    let target_angle = 0.3_f64;
    let transform_point = |point: Point3| transform.transform_point(point);
    let expected = transform_point(Point3::new(target_angle.cos(), target_angle.sin(), 1.0));
    let tangent = Vector3::new(-target_angle.sin(), target_angle.cos(), 0.0);
    let leader = Line(
        transform_point(Point3::new(source_angle.cos(), source_angle.sin(), 1.0)),
        expected,
    );
    let intersection = IntersectionCurve::new(sphere, cylinder, leader);

    let (point, uv0, uv1) = intersection
        .search_intersection_in_plane(
            expected,
            tangent,
            Some((std::f64::consts::FRAC_PI_4, source_angle)),
            Some((source_angle, 0.75)),
            100,
        )
        .expect("regular transverse continuation must converge");

    assert!(
        point.distance(expected) < 1.0e-8,
        "{point:?} != {expected:?}"
    );
    assert!(
        intersection
            .surface0()
            .evaluate(uv0.x, uv0.y)
            .distance(point)
            < 1.0e-8
    );
    assert!(
        intersection
            .surface1()
            .evaluate(uv1.x, uv1.y)
            .distance(point)
            < 1.0e-8
    );
}
