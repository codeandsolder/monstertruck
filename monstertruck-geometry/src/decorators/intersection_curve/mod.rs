#![expect(
    clippy::many_single_char_names,
    reason = "compact U/V and system-coordinate symbols mirror the surface-intersection equations"
)]
#![expect(
    clippy::similar_names,
    reason = "paired surface-0/1 and U/V derivative names mirror the intersection equations"
)]

use super::intersection_trace;
use super::{
    BoundedCurve, BsplineCurve, CurveDerivatives, CurveParameter, Cut, Debug, EuclideanSpace,
    InnerSpace, IntersectionCurve, IntersectionSeedGuide, IntersectionSeedWitness, Invertible,
    KERNEL_EPSILON, Line, Matrix, Matrix3, Matrix4, MetricSpace, NurbsCurve, ParameterCurve,
    ParameterDivision1D, ParameterRange, ParametricCurve, ParametricCurve3D, ParametricSurface3D,
    Plane, Point2, Point3, Processor, SearchNearestParameter, SearchParameter,
    SearchParameterHint1D, SquareMatrix, SurfaceCurve, SurfaceDerivatives, SurfaceParameter,
    Tolerance, Transformed, TrimmedCurve, Vector2, Vector3, Vector4, algo,
};
use monstertruck_core::Transform;
use monstertruck_core::newton::{self, CalcOutput};
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use monstertruck_traits::{ParametricCurve as ParametricCurveTrait, SnapCurveEndpoints};
use std::ops::Bound;

impl<P> SnapCurveEndpoints for Line<P> {}

impl<P> SnapCurveEndpoints for BsplineCurve<P> {}

impl<V> SnapCurveEndpoints for NurbsCurve<V> {}

impl<C: SnapCurveEndpoints, T> SnapCurveEndpoints for Processor<C, T> {
    fn snap_endpoints(&mut self, front: Point3, back: Point3) {
        self.entity.snap_endpoints(front, back);
    }
}

impl<C: SnapCurveEndpoints> SnapCurveEndpoints for TrimmedCurve<C> {
    fn snap_endpoints(&mut self, front: Point3, back: Point3) {
        self.curve_mut().snap_endpoints(front, back);
    }
}

impl<C, S> SnapCurveEndpoints for ParameterCurve<C, S> {}

impl<C: SnapCurveEndpoints, S0, S1> SnapCurveEndpoints for IntersectionCurve<C, S0, S1> {
    fn snap_endpoints(&mut self, front: Point3, back: Point3) {
        self.leader.snap_endpoints(front, back);
    }
}

fn double_projection<S0, S1>(
    surface0: &S0,
    hint0: Option<(f64, f64)>,
    surface1: &S1,
    hint1: Option<(f64, f64)>,
    plane_point: Point3,
    plane_normal: Vector3,
    trials: usize,
) -> Option<(Point3, Point2, Point2)>
where
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    intersection_trace::mark(3);
    let function = move |Vector4 { x, y, z, w }| {
        // The 4-variable surface/surface Newton solve needs two first-order
        // surface jets. Asking for six independent derivative_mn evaluations
        // at every iteration duplicates NURBS rational basis work.
        let (pt0, uder0, vder0) = surface0.evaluate_with_first_derivatives(x, y);
        let (pt1, uder1, vder1) = surface1.evaluate_with_first_derivatives(z, w);
        let (pt0, pt1) = (pt0.to_vec(), pt1.to_vec());
        CalcOutput {
            value: (pt0 - pt1).extend(plane_normal.dot((pt0 + pt1) / 2.0 - plane_point.to_vec())),
            derivation: Matrix4::from_cols(
                uder0.extend(plane_normal.dot(uder0) / 2.0),
                vder0.extend(plane_normal.dot(vder0) / 2.0),
                (-uder1).extend(plane_normal.dot(uder1) / 2.0),
                (-vder1).extend(plane_normal.dot(vder1) / 2.0),
            ),
        }
    };
    let (x, y) = hint0.or_else(|| surface0.search_nearest_parameter(plane_point, hint0, trials))?;
    let (z, w) = hint1.or_else(|| surface1.search_nearest_parameter(plane_point, hint1, trials))?;
    let res = newton::solve(
        function,
        Vector4 { x, y, z, w },
        trials,
        DEFAULT_NUMERICAL_TOLERANCES.newton_intersection_parameter_step,
    );
    let Ok(Vector4 { x, y, z, w }) = res else {
        let pt0 = surface0.evaluate(x, y);
        let pt1 = surface1.evaluate(z, w);
        let n0 = surface0.normal(x, y);
        let n1 = surface1.normal(z, w);
        // Newton's method may fail when the Jacobian is singular, which happens
        // when surfaces are coplanar or tangent.
        // If the points are close enough and normals are parallel (indicating
        // coplanarity), accept the initial guess as a valid intersection point.
        if pt0.near(&pt1) && n0.cross(n1).magnitude() < KERNEL_EPSILON {
            let point = pt0.midpoint(pt1);
            return Some((point, Point2::new(x, y), Point2::new(z, w)));
        }
        return None;
    };
    let point = surface0.evaluate(x, y).midpoint(surface1.evaluate(z, w));
    Some((point, Point2::new(x, y), Point2::new(z, w)))
}

impl IntersectionSeedGuide {
    /// Build a local hint guide from the actual corrected intersection samples.
    /// The two radii are the caller's independent mesh-discovery and exact
    /// carrier-incidence tolerances, in model-space length units.
    #[must_use]
    pub fn new(
        witnesses: Vec<IntersectionSeedWitness>,
        mesh_radius: f64,
        support_residual: f64,
    ) -> Option<Self> {
        if witnesses.len() < 2
            || !mesh_radius.is_finite()
            || mesh_radius <= 0.0
            || !support_residual.is_finite()
            || support_residual <= 0.0
            || witnesses.iter().any(|w| {
                [
                    w.point.x, w.point.y, w.point.z, w.uv[0].x, w.uv[0].y, w.uv[1].x, w.uv[1].y,
                ]
                .iter()
                .any(|value| !value.is_finite())
            })
        {
            return None;
        }
        Some(Self {
            witnesses: witnesses.into(),
            mesh_radius,
            support_residual,
        })
    }

    fn local_hint(&self, point: Point3) -> Option<(&IntersectionSeedWitness, f64)> {
        let (index, witness) = self.witnesses.iter().enumerate().min_by(|(_, a), (_, b)| {
            a.point
                .distance2(point)
                .total_cmp(&b.point.distance2(point))
        })?;
        let span = [
            index.checked_sub(1).and_then(|i| self.witnesses.get(i)),
            self.witnesses.get(index + 1),
        ]
        .into_iter()
        .flatten()
        .map(|other| witness.point.distance(other.point))
        .fold(0.0_f64, f64::max);
        let radius = span + self.mesh_radius;
        (radius.is_finite() && witness.point.distance(point) <= radius).then_some((witness, radius))
    }

    fn certifies<S0: ParametricSurface3D, S1: ParametricSurface3D>(
        &self,
        surfaces: (&S0, &S1),
        query: Point3,
        radius: f64,
        candidate: (Point3, Point2, Point2),
    ) -> bool {
        let (point, uv0, uv1) = candidate;
        let a = surfaces.0.evaluate(uv0.x, uv0.y);
        let b = surfaces.1.evaluate(uv1.x, uv1.y);
        let tolerance = self.support_residual.min(KERNEL_EPSILON);
        a.distance(b) <= tolerance
            && a.distance(point) <= tolerance
            && b.distance(point) <= tolerance
            && point.distance(query) <= radius
    }
}

impl<C, S0, S1> IntersectionCurve<C, S0, S1> {
    /// Constructor
    #[inline]
    pub const fn new(surface0: S0, surface1: S1, leader: C) -> Self {
        Self {
            surface0,
            surface1,
            leader,
            seed_guide: None,
        }
    }

    /// Retain the certified chart seeds as advisory evaluation hints.
    #[must_use]
    pub fn with_seed_guide(mut self, guide: Option<IntersectionSeedGuide>) -> Self {
        self.seed_guide = guide;
        self
    }

    /// Previously corrected local chart seeds, if available.
    pub const fn seed_guide(&self) -> Option<&IntersectionSeedGuide> { self.seed_guide.as_ref() }

    /// This curve is a part of intersection of `self.surface0()` and `self.surface1()`.
    #[inline]
    pub const fn surface0(&self) -> &S0 { &self.surface0 }
    /// This curve is a part of intersection of `self.surface0()` and `self.surface1()`.
    #[inline]
    pub const fn surface1(&self) -> &S1 { &self.surface1 }
    /// Returns the polyline leading this curve.
    #[inline]
    pub const fn leader(&self) -> &C { &self.leader }
    /// This curve is a part of intersection of `self.surface0()` and `self.surface1()`.
    #[inline]
    pub fn surface0_mut(&mut self) -> &mut S0 {
        self.seed_guide = None;
        &mut self.surface0
    }
    /// This curve is a part of intersection of `self.surface0()` and `self.surface1()`.
    #[inline]
    pub fn surface1_mut(&mut self) -> &mut S1 {
        self.seed_guide = None;
        &mut self.surface1
    }
    /// Returns the curve leading this curve.
    #[inline]
    pub fn leader_mut(&mut self) -> &mut C {
        self.seed_guide = None;
        &mut self.leader
    }
    /// destruct `self`.
    #[inline]
    pub fn destruct(self) -> (S0, S1, C) { (self.surface0, self.surface1, self.leader) }
}

/// Owned components of an exact surface intersection, including boundary
/// charts and optional topological endpoint anchors.
type SurfaceCurveParts<C, S0, S1, T0, T1> = (
    S0,
    S1,
    C,
    Option<T0>,
    Option<T1>,
    Option<Point3>,
    Option<Point3>,
);

impl<C, S0, S1, T0, T1> SurfaceCurve<C, S0, S1, T0, T1> {
    /// Constructor with face-local boundary curves.
    #[inline]
    pub const fn with_boundaries(
        surface0: S0,
        surface1: S1,
        leader: C,
        boundary0: Option<T0>,
        boundary1: Option<T1>,
    ) -> Self {
        Self {
            surface0,
            surface1,
            leader,
            boundary0,
            boundary1,
            front_anchor: None,
            back_anchor: None,
            seed_guide: None,
        }
    }

    /// Retain the local chart seeds through native leader conversion.
    #[must_use]
    pub fn with_seed_guide(mut self, guide: Option<IntersectionSeedGuide>) -> Self {
        self.seed_guide = guide;
        self
    }

    /// Previously corrected local chart seeds, if available.
    pub const fn seed_guide(&self) -> Option<&IntersectionSeedGuide> { self.seed_guide.as_ref() }

    /// Snap the existing leader endpoints without discarding the nearby
    /// advisory chart seeds. Arbitrary leader edits instead invalidate them.
    pub fn snap_leader_endpoints(&mut self, front: Point3, back: Point3)
    where C: SnapCurveEndpoints {
        self.leader.snap_endpoints(front, back);
    }

    fn as_intersection(&self) -> IntersectionCurve<&C, &S0, &S1> {
        IntersectionCurve::new(&self.surface0, &self.surface1, &self.leader)
            .with_seed_guide(self.seed_guide.clone())
    }

    /// This curve is carried by `self.surface0()` and `self.surface1()`.
    #[inline]
    pub const fn surface0(&self) -> &S0 { &self.surface0 }
    /// This curve is carried by `self.surface0()` and `self.surface1()`.
    #[inline]
    pub const fn surface1(&self) -> &S1 { &self.surface1 }
    /// Returns the 3D leader curve.
    #[inline]
    pub const fn leader(&self) -> &C { &self.leader }
    /// This curve is carried by `self.surface0()` and `self.surface1()`.
    #[inline]
    pub fn surface0_mut(&mut self) -> &mut S0 {
        self.seed_guide = None;
        &mut self.surface0
    }
    /// This curve is carried by `self.surface0()` and `self.surface1()`.
    #[inline]
    pub fn surface1_mut(&mut self) -> &mut S1 {
        self.seed_guide = None;
        &mut self.surface1
    }
    /// Returns the 3D leader curve.
    #[inline]
    pub fn leader_mut(&mut self) -> &mut C {
        self.seed_guide = None;
        &mut self.leader
    }
    /// Returns the exact face-local boundary on `surface0`, if available.
    #[inline]
    pub const fn boundary0(&self) -> Option<&T0> { self.boundary0.as_ref() }
    /// Returns the exact face-local boundary on `surface1`, if available.
    #[inline]
    pub const fn boundary1(&self) -> Option<&T1> { self.boundary1.as_ref() }
    /// Returns the mutable exact face-local boundary on `surface0`, if available.
    #[inline]
    pub const fn boundary0_mut(&mut self) -> Option<&mut T0> { self.boundary0.as_mut() }
    /// Returns the mutable exact face-local boundary on `surface1`, if available.
    #[inline]
    pub const fn boundary1_mut(&mut self) -> Option<&mut T1> { self.boundary1.as_mut() }
    /// Certified exact topological endpoints, if the curve has been cut or snapped.
    pub const fn endpoint_anchors(&self) -> (Option<Point3>, Option<Point3>) {
        (self.front_anchor, self.back_anchor)
    }
    /// Set the world-space topological endpoint anchors of this curve.
    pub const fn set_endpoint_anchors(&mut self, front: Option<Point3>, back: Option<Point3>) {
        self.front_anchor = front;
        self.back_anchor = back;
    }
    /// Destructs `self`, preserving face-local boundaries.
    #[inline]
    pub fn destruct_with_boundaries(self) -> SurfaceCurveParts<C, S0, S1, T0, T1> {
        (
            self.surface0,
            self.surface1,
            self.leader,
            self.boundary0,
            self.boundary1,
            self.front_anchor,
            self.back_anchor,
        )
    }
}

impl<C, S0, S1> IntersectionCurve<C, S0, S1>
where
    C: ParametricCurve3D,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    /// Search triple value of the point corresponding to the parameter `t`.
    /// - the coordinate on 3D space
    /// - the uv coordinate on `self.surface0()`
    /// - the uv coordinate on `self.surface1()`
    #[inline]
    pub fn search_triple(&self, t: f64, trials: usize) -> Option<(Point3, Point2, Point2)> {
        intersection_trace::mark(1);
        let point = self.leader.evaluate(t);
        let normal = self.leader.derivative(t);
        let guided = self.seed_guide.as_ref().and_then(|guide| {
            let (witness, radius) = guide.local_hint(point)?;
            let length = normal.magnitude();
            if !length.is_finite() || length <= 0.0 {
                return None;
            }
            let normal = normal / length;
            let certifies = |candidate: (Point3, Point2, Point2)| {
                guide.certifies((&self.surface0, &self.surface1), point, radius, candidate)
                    && normal.dot(candidate.0 - point).abs()
                        <= guide.support_residual.min(KERNEL_EPSILON)
            };
            let existing = (witness.point, witness.uv[0], witness.uv[1]);
            if witness.point == point && certifies(existing) {
                return Some(existing);
            }
            double_projection(
                self.surface0(),
                Some(witness.uv[0].into()),
                self.surface1(),
                Some(witness.uv[1].into()),
                point,
                normal,
                trials,
            )
            .filter(|&candidate| certifies(candidate))
        });
        guided
            .or_else(|| {
                double_projection(
                    self.surface0(),
                    None,
                    self.surface1(),
                    None,
                    point,
                    normal,
                    trials,
                )
            })
            .or_else(|| self.search_nearest_point(point, None, None, trials))
    }
    /// Searches this surface/surface intersection in a slicing plane.
    ///
    /// The returned point simultaneously satisfies both support surfaces and the
    /// plane through `plane_point` with normal `plane_normal`. Supplying the UV
    /// coordinates of a nearby already-known intersection point makes this a
    /// useful continuation corrector: successive transverse planes can trace one
    /// local branch without turning the problem into a global nearest-point
    /// search.
    ///
    /// Returns `None` when Newton cannot prove a common point (for example at a
    /// singular/tangent intersection or when the supplied branch hints are too
    /// far from the requested slice).
    pub fn search_intersection_in_plane(
        &self,
        plane_point: Point3,
        plane_normal: Vector3,
        hint0: Option<(f64, f64)>,
        hint1: Option<(f64, f64)>,
        trials: usize,
    ) -> Option<(Point3, Point2, Point2)> {
        double_projection(
            self.surface0(),
            hint0,
            self.surface1(),
            hint1,
            plane_point,
            plane_normal,
            trials,
        )
    }

    /// Search triple value of the point nearest to `point`.
    /// - the coordinate on 3D space
    /// - the uv coordinate on `self.surface0()`
    /// - the uv coordinate on `self.surface1()`
    pub fn search_nearest_point(
        &self,
        point: Point3,
        hint0: Option<(f64, f64)>,
        hint1: Option<(f64, f64)>,
        trials: usize,
    ) -> Option<(Point3, Point2, Point2)> {
        if hint0.is_none()
            && hint1.is_none()
            && let Some(guide) = &self.seed_guide
            && let Some((witness, radius)) = guide.local_hint(point)
        {
            let existing = (witness.point, witness.uv[0], witness.uv[1]);
            if witness.point == point
                && guide.certifies((&self.surface0, &self.surface1), point, radius, existing)
            {
                return Some(existing);
            }
            if let Some(candidate) = self
                .nearest_projection(
                    point,
                    Some(witness.uv[0].into()),
                    Some(witness.uv[1].into()),
                    trials,
                )
                .filter(|&candidate| {
                    guide.certifies((&self.surface0, &self.surface1), point, radius, candidate)
                })
            {
                return Some(candidate);
            }
        }
        self.nearest_projection(point, hint0, hint1, trials)
    }

    fn nearest_projection(
        &self,
        point: Point3,
        hint0: Option<(f64, f64)>,
        hint1: Option<(f64, f64)>,
        trials: usize,
    ) -> Option<(Point3, Point2, Point2)> {
        intersection_trace::mark(2);
        let (surface0, surface1) = (self.surface0(), self.surface1());
        let function = |Vector4 { x, y, z, w }| {
            let (pt0, uder0, vder0, uuder0, uvder0, vvder0) =
                surface0.evaluate_with_second_derivatives(x, y);
            let (pt1, uder1, vder1, uuder1, uvder1, vvder1) =
                surface1.evaluate_with_second_derivatives(z, w);
            let (pt0, pt1) = (pt0.to_vec(), pt1.to_vec());
            let diff = (pt0 + pt1) / 2.0 - point.to_vec();
            let (n0, n1) = (uder0.cross(vder0), uder1.cross(vder1));
            let n = n0.cross(n1);
            let n_xder = (uuder0.cross(vder0) + uder0.cross(uvder0)).cross(n1);
            let n_yder = (uvder0.cross(vder0) + uder0.cross(vvder0)).cross(n1);
            let n_zder = n0.cross(uuder1.cross(vder1) + uder1.cross(uvder1));
            let n_wder = n0.cross(uvder1.cross(vder1) + uder1.cross(vvder1));
            CalcOutput {
                value: (pt0 - pt1).extend(n.dot(diff)),
                derivation: Matrix4::from_cols(
                    uder0.extend(n_xder.dot(diff) + n.dot(uder0) / 2.0),
                    vder0.extend(n_yder.dot(diff) + n.dot(vder0) / 2.0),
                    (-uder1).extend(n_zder.dot(diff) + n.dot(uder1) / 2.0),
                    (-vder1).extend(n_wder.dot(diff) + n.dot(vder1) / 2.0),
                ),
            }
        };
        let (x, y) = hint0.or_else(|| surface0.search_nearest_parameter(point, hint0, trials))?;
        let (z, w) = hint1.or_else(|| surface1.search_nearest_parameter(point, hint1, trials))?;
        let Vector4 { x, y, z, w } = newton::solve(
            function,
            Vector4 { x, y, z, w },
            trials,
            DEFAULT_NUMERICAL_TOLERANCES.newton_intersection_parameter_step,
        )
        .ok()?;
        let point = surface0.evaluate(x, y).midpoint(surface1.evaluate(z, w));
        Some((point, Point2::new(x, y), Point2::new(z, w)))
    }
}

impl<C, S0, S1, T0, T1> SurfaceCurve<C, S0, S1, T0, T1>
where
    C: ParametricCurve3D,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    /// Search triple value of the point corresponding to the parameter `t`.
    /// - the coordinate on 3D space
    /// - the uv coordinate on `self.surface0()`
    /// - the uv coordinate on `self.surface1()`
    #[inline]
    pub fn search_triple(&self, t: f64, trials: usize) -> Option<(Point3, Point2, Point2)> {
        self.as_intersection().search_triple(t, trials)
    }
    /// Search triple value of the point nearest to `point`.
    /// - the coordinate on 3D space
    /// - the uv coordinate on `self.surface0()`
    /// - the uv coordinate on `self.surface1()`
    pub fn search_nearest_point(
        &self,
        point: Point3,
        hint0: Option<(f64, f64)>,
        hint1: Option<(f64, f64)>,
        trials: usize,
    ) -> Option<(Point3, Point2, Point2)> {
        let intersection = self.as_intersection();
        intersection.search_nearest_point(point, hint0, hint1, trials)
    }
}

#[derive(Clone, Copy, Debug)]
struct DerRoutineImmutableArgs {
    s0ders: SurfaceDerivatives<Vector3>,
    s0normal: Vector3,
    s1ders: SurfaceDerivatives<Vector3>,
    s1normal: Vector3,
    leaders: CurveDerivatives<Vector3>,
}

fn curve_der_n(
    sum0: Vector3,
    s0normal: Vector3,
    sum1: Vector3,
    s1normal: Vector3,
    leaders: &CurveDerivatives<Vector3>,
    cders: &CurveDerivatives<Vector3>,
    n: usize,
) -> Option<Vector3> {
    let mat = Matrix3::from_cols(s0normal, s1normal, leaders[1]).transpose();
    let sub = leaders.element_wise_derivatives(cders, |x, y| x - y);
    let suml = leaders
        .derivative()
        .combinatorial_derivative(&sub, Vector3::dot, n);
    let b = Vector3::new(s0normal.dot(sum0), s1normal.dot(sum1), suml);
    Some(mat.invert()? * b)
}

fn uv_der_n(
    uder: Vector3,
    vder: Vector3,
    sum: Vector3,
    normal: Vector3,
    cder_n: Vector3,
) -> Option<Vector2> {
    let mat = Matrix3::from_cols(uder, vder, normal);
    let b = cder_n - sum;
    let uv_der_n = mat.invert()? * b;
    debug_assert!(
        uv_der_n.z.abs() < DEFAULT_NUMERICAL_TOLERANCES.derivative_residual,
        "{}",
        uv_der_n.z.abs()
    );
    Some(Vector2::new(uv_der_n.x, uv_der_n.y))
}

fn der_routine(
    DerRoutineImmutableArgs {
        s0ders,
        s0normal,
        s1ders,
        s1normal,
        leaders,
    }: &DerRoutineImmutableArgs,
    uv0ders: &mut CurveDerivatives<Vector2>,
    uv1ders: &mut CurveDerivatives<Vector2>,
    cders: &mut CurveDerivatives<Vector3>,
    n: usize,
) -> Option<()> {
    let sum0 = s0ders.composite_der(uv0ders, n)?;
    let sum1 = s1ders.composite_der(uv1ders, n)?;
    cders[n] = curve_der_n(sum0, *s0normal, sum1, *s1normal, leaders, cders, n)?;
    let (uder0, vder0) = (s0ders[1][0], s0ders[0][1]);
    uv0ders[n] = uv_der_n(uder0, vder0, sum0, *s0normal, cders[n])?;
    let (uder1, vder1) = (s1ders[1][0], s1ders[0][1]);
    uv1ders[n] = uv_der_n(uder1, vder1, sum1, *s1normal, cders[n])?;
    Some(())
}

impl<C, S0, S1> ParametricCurveTrait for IntersectionCurve<C, S0, S1>
where
    C: ParametricCurve3D,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    type Point = Point3;
    type Vector = Vector3;
    fn evaluate(&self, t: f64) -> Point3 {
        intersection_trace::mark(0);
        if let (Bound::Included(t0), Bound::Included(_)) = self.leader.parameter_range()
            && t.near(&t0)
        {
            self.leader.evaluate(t0)
        } else if let (Bound::Included(_), Bound::Included(t1)) = self.leader.parameter_range()
            && t.near(&t1)
        {
            self.leader.evaluate(t1)
        } else {
            self.search_triple(t, 100)
                .map_or_else(|| self.leader.evaluate(t), |triple| triple.0)
        }
    }
    fn derivative(&self, t: f64) -> Vector3 {
        let Self {
            surface0,
            surface1,
            leader,
            ..
        } = self;
        let Some([l, l_der, l_der2]) = leader.derivatives(2, t).to_array::<3>() else {
            return leader.derivative(t);
        };
        let Some((c, uv0, uv1)) = self.search_triple(t, 100) else {
            return leader.derivative(t);
        };
        let (n0, n1) = (surface0.normal(uv0.x, uv0.y), surface1.normal(uv1.x, uv1.y));
        let n = n0.cross(n1);
        let k = (l_der.magnitude2() - (c - l).dot(l_der2)) / n.dot(l_der);
        n * k
    }
    #[inline]
    fn derivative_2(&self, t: f64) -> Vector3 { self.derivative_n(2, t) }
    #[inline]
    fn derivative_n(&self, n: usize, t: f64) -> Vector3 {
        match n {
            0 => return self.evaluate(t).to_vec(),
            1 => return self.derivative(t),
            _ => {}
        }
        self.derivatives(n, t)[n]
    }
    fn derivatives(&self, n: usize, t: f64) -> CurveDerivatives<Vector3> {
        let Some((c, uv0, uv1)) = self.search_triple(t, 100) else {
            let leader_ders = self.leader.derivatives(n, t);
            let mut cders = CurveDerivatives::new(n);
            (0..=n).for_each(|i| cders[i] = leader_ders[i]);
            return cders;
        };
        let mut uv0ders = CurveDerivatives::new(n);
        uv0ders[0] = uv0.to_vec();
        let mut uv1ders = CurveDerivatives::new(n);
        uv1ders[0] = uv1.to_vec();
        let mut cders = CurveDerivatives::new(n);
        cders[0] = c.to_vec();

        let Self {
            surface0,
            surface1,
            leader,
            ..
        } = self;
        let info = DerRoutineImmutableArgs {
            s0ders: surface0.derivatives(n, uv0.x, uv0.y),
            s0normal: surface0.normal(uv0.x, uv0.y),
            s1ders: surface1.derivatives(n, uv1.x, uv1.y),
            s1normal: surface1.normal(uv1.x, uv1.y),
            leaders: leader.derivatives(n + 1, t),
        };
        for i in 1..=n {
            if der_routine(&info, &mut uv0ders, &mut uv1ders, &mut cders, i).is_none() {
                for order in i..=n {
                    cders[order] = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
                }
                break;
            }
        }
        cders
    }
    #[inline]
    fn parameter_range(&self) -> ParameterRange { self.leader.parameter_range() }
}

impl<C, S0, S1> BoundedCurve for IntersectionCurve<C, S0, S1>
where
    C: ParametricCurve3D + BoundedCurve,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    fn range_tuple(&self) -> (f64, f64) { self.leader.range_tuple() }
}

impl<C, S0, S1> ParameterDivision1D for IntersectionCurve<C, S0, S1>
where
    C: ParametricCurve3D + BoundedCurve,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    type Point = Point3;
    #[inline]
    fn parameter_division(&self, range: (f64, f64), tol: f64) -> (Vec<f64>, Vec<Point3>) {
        let result = algo::curve::parameter_division(self, range, tol);
        intersection_trace::division(0, result.0.len(), tol);
        result
    }
}

impl<C, S0, S1> Cut for IntersectionCurve<C, S0, S1>
where
    C: Cut<Point = Point3, Vector = Vector3> + SnapCurveEndpoints,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    fn cut(&mut self, t: f64) -> Self {
        let split = self.search_triple(t, 100).map(|(point, _, _)| point);
        let front = self.front();
        let mut leader = self.leader.cut(t);
        let back = leader.back();
        if let Some(point) = split {
            self.leader.snap_endpoints(front, point);
            leader.snap_endpoints(point, back);
        }
        Self {
            surface0: self.surface0.clone(),
            surface1: self.surface1.clone(),
            leader,
            seed_guide: self.seed_guide.clone(),
        }
    }
}

impl<C: Invertible, S0: Clone, S1: Clone> Invertible for IntersectionCurve<C, S0, S1> {
    fn invert(&mut self) { self.leader.invert(); }
}

impl<C, S0, S1> SearchParameter<CurveParameter> for IntersectionCurve<C, S0, S1>
where
    C: ParametricCurve3D + SearchNearestParameter<CurveParameter, Point = Point3>,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    type Point = Point3;
    fn search_parameter<H: Into<SearchParameterHint1D>>(
        &self,
        point: Point3,
        hint: H,
        trials: usize,
    ) -> Option<f64> {
        let t = self
            .leader()
            .search_nearest_parameter(point, hint, trials)?;
        let pt = self.evaluate(t);
        if pt.near(&point) { Some(t) } else { None }
    }
}

impl<C, S0, S1> SearchNearestParameter<CurveParameter> for IntersectionCurve<C, S0, S1>
where
    C: ParametricCurve3D + SearchNearestParameter<CurveParameter, Point = Point3>,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    type Point = Point3;
    fn search_nearest_parameter<H: Into<SearchParameterHint1D>>(
        &self,
        point: Point3,
        hint: H,
        trials: usize,
    ) -> Option<f64> {
        let (near_point, _, _) = self.search_nearest_point(point, None, None, trials)?;
        self.leader()
            .search_nearest_parameter(near_point, hint, trials)
    }
}

impl<C, S0, S1> Transformed<Matrix4> for IntersectionCurve<C, S0, S1>
where
    C: Transformed<Matrix4>,
    S0: Transformed<Matrix4>,
    S1: Transformed<Matrix4>,
{
    fn transform_by(&mut self, trans: Matrix4) {
        self.seed_guide = None;
        self.surface0.transform_by(trans);
        self.surface1.transform_by(trans);
        self.leader.transform_by(trans);
    }
}

impl<C: BoundedCurve> IntersectionCurve<C, Plane, Plane> {
    /// Optimizes intersection curve of [`Plane`] into [`Line`].
    #[inline]
    pub fn optimize(&self) -> Line<C::Point> {
        let (s, t) = self.leader.range_tuple();
        Line(self.leader.evaluate(s), self.leader.evaluate(t))
    }
}

impl<C, S0, S1, T0, T1> ParametricCurveTrait for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: ParametricCurve3D,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    T0: Clone,
    T1: Clone,
{
    type Point = Point3;
    type Vector = Vector3;
    #[expect(
        clippy::float_cmp,
        reason = "topological endpoint anchor applies only to the exact native knot, not nearby parameters"
    )]
    fn evaluate(&self, t: f64) -> Point3 {
        let range = self.leader.parameter_range();
        if matches!(range.0, Bound::Included(start) if t == start)
            && let Some(point) = self.front_anchor
        {
            return point;
        }
        if matches!(range.1, Bound::Included(end) if t == end)
            && let Some(point) = self.back_anchor
        {
            return point;
        }
        self.as_intersection().evaluate(t)
    }
    fn derivative(&self, t: f64) -> Vector3 { self.as_intersection().derivative(t) }
    fn derivative_2(&self, t: f64) -> Vector3 { self.as_intersection().derivative_2(t) }
    fn derivative_n(&self, n: usize, t: f64) -> Vector3 {
        self.as_intersection().derivative_n(n, t)
    }
    fn derivatives(&self, n: usize, t: f64) -> CurveDerivatives<Vector3> {
        self.as_intersection().derivatives(n, t)
    }
    #[inline]
    fn parameter_range(&self) -> ParameterRange { self.leader.parameter_range() }
}

impl<C, S0, S1, T0, T1> BoundedCurve for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: ParametricCurve3D + BoundedCurve,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    T0: Clone,
    T1: Clone,
{
    fn range_tuple(&self) -> (f64, f64) { self.leader.range_tuple() }
}

impl<C, S0, S1, T0, T1> ParameterDivision1D for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: ParametricCurve3D + BoundedCurve,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    T0: Clone,
    T1: Clone,
{
    type Point = Point3;
    #[inline]
    fn parameter_division(&self, range: (f64, f64), tol: f64) -> (Vec<f64>, Vec<Point3>) {
        let result = algo::curve::parameter_division(self, range, tol);
        intersection_trace::division(0, result.0.len(), tol);
        result
    }
}

impl<C, S0, S1, T0, T1> Cut for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: Cut<Point = Point3, Vector = Vector3>,
    T0: Cut,
    T1: Cut,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
{
    #[inline]
    fn cut(&mut self, t: f64) -> Self {
        let (start, end) = self.leader.range_tuple();
        // The uncut curve evaluates the exact two-surface intersection at
        // this INTERIOR parameter. Retain that value before it becomes a
        // leader endpoint, which otherwise bypasses analytical correction.
        let split = (t > start && t < end).then(|| self.evaluate(t));
        let old_front = self.front_anchor;
        let old_back = self.back_anchor;
        let mut later = Self {
            surface0: self.surface0.clone(),
            surface1: self.surface1.clone(),
            leader: self.leader.cut(t),
            boundary0: self.boundary0.as_mut().map(|boundary| boundary.cut(t)),
            boundary1: self.boundary1.as_mut().map(|boundary| boundary.cut(t)),
            front_anchor: None,
            back_anchor: old_back,
            seed_guide: self.seed_guide.clone(),
        };
        if let Some(point) = split {
            self.back_anchor = Some(point);
            later.front_anchor = Some(point);
        } else if t <= start {
            let front = old_front.unwrap_or_else(|| self.evaluate(start));
            self.front_anchor = Some(front);
            self.back_anchor = Some(front);
            later.front_anchor = Some(front);
        } else {
            later.front_anchor = old_back.or_else(|| Some(self.evaluate(end)));
            later.back_anchor = later.front_anchor;
        }
        later
    }
}

impl<C, S0: Clone, S1: Clone, T0, T1> Invertible for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: Invertible,
    T0: Invertible,
    T1: Invertible,
{
    fn invert(&mut self) {
        self.leader.invert();
        if let Some(boundary) = self.boundary0_mut() {
            boundary.invert();
        }
        if let Some(boundary) = self.boundary1_mut() {
            boundary.invert();
        }
        std::mem::swap(&mut self.front_anchor, &mut self.back_anchor);
    }
}

impl<C, S0, S1, T0, T1> SearchParameter<CurveParameter> for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: ParametricCurve3D + SearchNearestParameter<CurveParameter, Point = Point3>,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    T0: Clone,
    T1: Clone,
{
    type Point = Point3;
    fn search_parameter<H: Into<SearchParameterHint1D>>(
        &self,
        point: Point3,
        hint: H,
        trials: usize,
    ) -> Option<f64> {
        let intersection = self.as_intersection();
        intersection.search_parameter(point, hint, trials)
    }
}

impl<C, S0, S1, T0, T1> SearchNearestParameter<CurveParameter> for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: ParametricCurve3D + SearchNearestParameter<CurveParameter, Point = Point3>,
    S0: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    S1: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3> + Clone,
    T0: Clone,
    T1: Clone,
{
    type Point = Point3;
    fn search_nearest_parameter<H: Into<SearchParameterHint1D>>(
        &self,
        point: Point3,
        hint: H,
        trials: usize,
    ) -> Option<f64> {
        let intersection = self.as_intersection();
        intersection.search_nearest_parameter(point, hint, trials)
    }
}

impl<C, S0, S1, T0, T1> Transformed<Matrix4> for SurfaceCurve<C, S0, S1, T0, T1>
where
    C: Transformed<Matrix4>,
    S0: Transformed<Matrix4>,
    S1: Transformed<Matrix4>,
    T0: Transformed<Matrix4>,
    T1: Transformed<Matrix4>,
{
    fn transform_by(&mut self, trans: Matrix4) {
        self.seed_guide = None;
        self.surface0.transform_by(trans);
        self.surface1.transform_by(trans);
        self.leader.transform_by(trans);
        if let Some(boundary) = self.boundary0_mut() {
            boundary.transform_by(trans);
        }
        if let Some(boundary) = self.boundary1_mut() {
            boundary.transform_by(trans);
        }
        self.front_anchor = self.front_anchor.map(|p| trans.transform_point(p));
        self.back_anchor = self.back_anchor.map(|p| trans.transform_point(p));
    }
}

#[cfg(test)]
mod double_projection_tests;
