use super::{
    Angle, Bound, BoundedCurve, BoundedSurface, BsplineCurve, Debug, EuclideanSpace,
    INCLUDE_CURVE_TRIALS, IncludeCurve, InnerSpace, Invertible, Matrix3, NurbsCurve, Origin,
    PRESEARCH_DIVISION, ParameterDivision1D, ParameterDivision2D, ParameterRange,
    ParametricCurve3D, ParametricSurface, ParametricSurface3D, Point2, Point3, Rad, Revolution,
    RevolutionSurface, SearchNearestParameter, SearchParameter, SearchParameterHint1D,
    SearchParameterHint2D, SurfaceParameter, SurfaceParameterRange, Tolerance, Vector2, Vector3,
    Vector4, Zero, algo,
};
use crate::{nearest_periodic_angle, parameter_hint_point};
use monstertruck_traits::ParametricCurve as ParametricCurveTrait;
use std::f64::consts::PI;

impl Revolution {
    fn new(origin: Point3, axis: Vector3) -> Self {
        Self {
            origin,
            axis: axis.normalize(),
        }
    }
    #[inline]
    fn rotation_matrix(self, v: f64) -> Matrix3 { Matrix3::from_axis_angle(self.axis, Rad(v)) }
    #[inline]
    fn invert(&mut self) { self.axis *= -1.0; }
    #[inline]
    fn inverse(mut self) -> Self {
        self.axis *= -1.0;
        self
    }
    #[inline]
    fn contains(self, p: Point3) -> bool { (p - self.origin).cross(self.axis).so_small() }
    /// Decompose a displacement or derivative into its axial coordinate and
    /// perpendicular component in the revolution frame.
    #[inline]
    fn split_vector(&self, vector: Vector3) -> (f64, Vector3) {
        let axial = vector.dot(self.axis);
        (axial, vector - axial * self.axis)
    }
    #[inline]
    fn proj_point(&self, point: Point3) -> Point2 {
        let (axial, transverse) = self.split_vector(point - self.origin);
        Point2::new(axial, transverse.magnitude())
    }
    #[inline]
    fn proj_vector(&self, point: Point3, tangent: Vector3) -> Vector2 {
        let displacement = point - self.origin;
        let radius = self.split_vector(displacement).1.magnitude();
        let (axial_speed, transverse_speed) = self.split_vector(tangent);
        Vector2::new(axial_speed, displacement.dot(transverse_speed) / radius)
    }
    #[inline]
    fn proj_vector2(&self, point: Point3, tangent: Vector3, acceleration: Vector3) -> Vector2 {
        let displacement = point - self.origin;
        let radius = self.split_vector(displacement).1.magnitude();
        let (axial_acceleration, transverse_acceleration) = self.split_vector(acceleration);
        let (_, transverse_speed) = self.split_vector(tangent);
        let radial_rate_change = (transverse_speed.dot(transverse_speed)
            + displacement.dot(transverse_acceleration))
            / radius;
        let norm_correction =
            displacement.dot(transverse_speed).powi(2) / (radius * radius * radius);
        Vector2::new(axial_acceleration, radial_rate_change - norm_correction)
    }
    #[inline]
    fn proj_angle(&self, source: Point3, target: Point3) -> f64 {
        let source_radial = self.split_vector(source - self.origin).1.normalize();
        let target_radial = self.split_vector(target - self.origin).1.normalize();
        let angle = source_radial.dot(target_radial).clamp(-1.0, 1.0).acos();
        if source_radial.cross(target_radial).dot(self.axis) >= 0.0 {
            angle
        } else {
            2.0f64.mul_add(PI, -angle)
        }
    }
}

impl<C: ParametricCurve3D> ParametricSurface for RevolutionSurface<C> {
    type Point = Point3;
    type Vector = Vector3;
    #[inline]
    fn derivative_mn(&self, m: usize, n: usize, u: f64, v: f64) -> Vector3 {
        let center = match (m, n) {
            (0, 0) => self.origin().to_vec(),
            _ => Vector3::zero(),
        };
        let generator_derivative = match m {
            0 => self.curve.evaluate(u) - self.origin(),
            _ => self.curve.derivative_n(m, u),
        };
        let rotation_derivative = from_axis_angle_derivation(n, self.axis(), Rad(v));
        rotation_derivative * generator_derivative + center
    }
    #[inline]
    fn evaluate(&self, u: f64, v: f64) -> Point3 {
        let mat = self.revolution.rotation_matrix(v);
        let (p, o) = (self.curve.evaluate(u), self.origin());
        o + mat * (p - o)
    }
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Vector3 {
        self.revolution.rotation_matrix(v) * self.curve.derivative(u)
    }
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Vector3 {
        let generator_derivative = self.curve.evaluate(u) - self.origin();
        let rotation_derivative = from_axis_angle_derivation(1, self.axis(), Rad(v));
        rotation_derivative * generator_derivative
    }
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Vector3 {
        self.revolution.rotation_matrix(v) * self.curve.derivative_2(u)
    }
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Vector3 {
        let generator_derivative = self.curve.evaluate(u) - self.origin();
        let rotation_derivative = from_axis_angle_derivation(2, self.axis(), Rad(v));
        rotation_derivative * generator_derivative
    }
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Vector3 {
        let generator_derivative = self.curve.derivative(u);
        let rotation_derivative = from_axis_angle_derivation(1, self.axis(), Rad(v));
        rotation_derivative * generator_derivative
    }
    #[inline]
    fn parameter_range(&self) -> (ParameterRange, ParameterRange) {
        (
            self.curve.parameter_range(),
            (Bound::Included(0.0), Bound::Excluded(2.0 * PI)),
        )
    }
    #[inline]
    fn period_u(&self) -> Option<f64> { self.curve.period() }
    #[inline]
    fn period_v(&self) -> Option<f64> { Some(2.0 * PI) }
}

impl<C: ParametricCurve3D + BoundedCurve> ParametricSurface3D for RevolutionSurface<C> {
    fn analytic_facet_model(
        &self,
    ) -> Option<monstertruck_core::analytic_support::AnalyticFacetModel> {
        let [a, b] = self.curve.affine_endpoints()?;
        let carrier = crate::analytic_carrier::AnalyticCarrier::linear_revolution(
            super::Line(a, b),
            self.origin(),
            self.axis(),
            super::Matrix4::from_scale(1.0),
            true,
        )?;
        Some(monstertruck_core::analytic_support::AnalyticFacetModel::new(carrier.support()))
    }

    #[inline]
    fn normal(&self, u: f64, v: f64) -> Vector3 {
        let (start, end) = self.curve.range_tuple();
        let generator_tangent = self.derivative_u(u, v);
        let endpoint_side = if u.near(&start) {
            Some(1.0)
        } else if u.near(&end) {
            Some(-1.0)
        } else {
            None
        };
        // At an axis endpoint the angular tangent vanishes. Its one-sided
        // direction is the cross product of the axis with the rotated
        // generator tangent, oriented into the bounded generator domain.
        let angular_tangent = match endpoint_side {
            Some(side) if self.revolution.contains(self.curve.evaluate(u)) => {
                self.axis().cross(generator_tangent) * side
            }
            _ => self.derivative_v(u, v),
        };
        generator_tangent.cross(angular_tangent).normalize()
    }
}

impl<C: ParametricCurve3D + BoundedCurve> BoundedSurface for RevolutionSurface<C> {
    fn range_tuple(&self) -> SurfaceParameterRange { (self.curve.range_tuple(), (0.0, 2.0 * PI)) }
}

// -- v2 scalar-generic impls ------------------------------------------------

use monstertruck_traits::v2;

impl<C: ParametricCurve3D> v2::ParametricSurface for RevolutionSurface<C> {
    type Scalar = f64;
    type Point = Point3;
    type Vector = Vector3;

    #[inline]
    fn evaluate(&self, u: f64, v: f64) -> Point3 { ParametricSurface::evaluate(self, u, v) }
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_u(self, u, v)
    }
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_v(self, u, v)
    }
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_uu(self, u, v)
    }
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_uv(self, u, v)
    }
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_vv(self, u, v)
    }
    #[inline]
    fn period_u(&self) -> Option<f64> { ParametricSurface::period_u(self) }
    #[inline]
    fn period_v(&self) -> Option<f64> { ParametricSurface::period_v(self) }
}

impl<C: ParametricCurve3D + BoundedCurve> v2::BoundedSurface for RevolutionSurface<C> {
    #[inline]
    fn range_tuple(&self) -> ((f64, f64), (f64, f64)) { BoundedSurface::range_tuple(self) }
}

impl<C: ParametricCurve3D + BoundedCurve> v2::ParametricSurface3D for RevolutionSurface<C> {
    #[inline]
    fn normal(&self, u: f64, v: f64) -> Vector3 { ParametricSurface3D::normal(self, u, v) }
}

impl<C: Clone> Invertible for RevolutionSurface<C> {
    #[inline]
    fn invert(&mut self) { self.revolution.invert(); }
    #[inline]
    fn inverse(&self) -> Self {
        Self {
            curve: self.curve.clone(),
            revolution: self.revolution.inverse(),
        }
    }
}

#[derive(Clone, Debug)]
struct ProjectedCurve<C> {
    curve: C,
    revolution: Revolution,
}

impl<C: ParametricCurve3D + BoundedCurve> ProjectedCurve<C> {
    /// Side of the one-sided radial derivative at a bounded endpoint fixed on
    /// the revolution axis. The special formula is valid at the endpoint
    /// itself, not merely at a nearby parameter whose radius is small.
    #[inline]
    fn fixed_endpoint_sign(&self, t: f64) -> Option<f64> {
        let (t0, t1) = self.curve.range_tuple();
        if matches!(t.partial_cmp(&t0), Some(std::cmp::Ordering::Equal))
            && self.revolution.contains(self.curve.front())
        {
            Some(1.0)
        } else if matches!(t.partial_cmp(&t1), Some(std::cmp::Ordering::Equal))
            && self.revolution.contains(self.curve.back())
        {
            Some(-1.0)
        } else {
            None
        }
    }
}

impl<C: ParametricCurve3D + BoundedCurve> ProjectedCurve<C> {
    /// Computes an arbitrary derivative of the meridian projection from the
    /// generator's Taylor jet. The axial component is linear. The radial
    /// component is the norm of the transverse jet, so after factoring any
    /// leading zero at a bounded axis endpoint its coefficients follow from
    /// the power-series identity `r(t)^2 = h(t) · h(t)`.
    fn derivative_n_from_jet(&self, n: usize, t: f64) -> Vector2 {
        let point = self.curve.evaluate(t);
        let mut factorials = Vec::with_capacity(n + 1);
        factorials.push(1.0);
        let mut factorial = 1.0;
        for order in 1..=n {
            factorial *= crate::usize_to_f64(order);
            factorials.push(factorial);
        }

        let axis = self.revolution.axis;
        let mut transverse = Vec::with_capacity(n + 1);
        transverse.push(
            self.revolution
                .split_vector(point - self.revolution.origin)
                .1,
        );
        for (order, &factorial) in factorials.iter().enumerate().skip(1) {
            let derivative = self.curve.derivative_n(order, t);
            transverse.push(self.revolution.split_vector(derivative).1 / factorial);
        }

        let axial = self.curve.derivative_n(n, t).dot(axis);
        let Some(leading_order) = transverse.iter().position(|value| !value.so_small()) else {
            return Vector2::new(axial, 0.0);
        };

        let radial_order = n - leading_order;
        let shifted = &transverse[leading_order..=n];
        let mut squared = vec![0.0; radial_order + 1];
        for order in 0..=radial_order {
            squared[order] = (0..=order)
                .map(|i| shifted[i].dot(shifted[order - i]))
                .sum();
        }

        let mut radial = vec![0.0; radial_order + 1];
        radial[0] = squared[0].sqrt();
        if radial[0].so_small() {
            return Vector2::new(axial, 0.0);
        }
        for order in 1..=radial_order {
            let cross_terms: f64 = (1..order).map(|i| radial[i] * radial[order - i]).sum();
            radial[order] = (squared[order] - cross_terms) / (2.0 * radial[0]);
        }

        let side = if leading_order == 0 {
            1.0
        } else {
            let Some(sign) = self.fixed_endpoint_sign(t) else {
                // The norm has a cusp when the generator crosses the axis in
                // the interior. The ordinary derivative does not exist there.
                return Vector2::new(axial, f64::NAN);
            };
            if leading_order.is_multiple_of(2) {
                1.0
            } else {
                sign
            }
        };
        Vector2::new(axial, side * radial[radial_order] * factorials[n])
    }
}

impl<C: ParametricCurve3D + BoundedCurve> ParametricCurveTrait for ProjectedCurve<C> {
    type Point = Point2;
    type Vector = Vector2;
    #[inline]
    fn derivative_n(&self, n: usize, t: f64) -> Self::Vector {
        match n {
            0 => self.evaluate(t).to_vec(),
            1 => self.derivative(t),
            2 => self.derivative_2(t),
            _ => self.derivative_n_from_jet(n, t),
        }
    }
    #[inline]
    fn evaluate(&self, t: f64) -> Self::Point { self.revolution.proj_point(self.curve.evaluate(t)) }
    #[inline]
    fn derivative(&self, t: f64) -> Self::Vector {
        let point = self.curve.evaluate(t);
        let derivative = self.curve.derivative(t);
        // The radial coordinate is a norm, so its ordinary derivative divides
        // by radius. At a bounded generator endpoint on the axis that derivative
        // has a finite one-sided limit even though the two-sided formula is 0/0.
        if let Some(sign) = self.fixed_endpoint_sign(t) {
            let (axial, transverse) = self.revolution.split_vector(derivative);
            return Vector2::new(axial, sign * transverse.magnitude());
        }
        self.revolution.proj_vector(point, derivative)
    }
    #[inline]
    fn derivative_2(&self, t: f64) -> Self::Vector {
        let point = self.curve.evaluate(t);
        let derivative = self.curve.derivative(t);
        let derivative_2 = self.curve.derivative_2(t);
        if let Some(sign) = self.fixed_endpoint_sign(t) {
            let (_, transverse) = self.revolution.split_vector(derivative);
            let (axial_acceleration, transverse_acceleration) =
                self.revolution.split_vector(derivative_2);
            let transverse_speed = transverse.magnitude();
            let radial_acceleration = if transverse_speed > 0.0 {
                sign * transverse.dot(transverse_acceleration) / transverse_speed
            } else if transverse_speed.is_nan() {
                f64::NAN
            } else {
                // If the transverse first derivative also vanishes, the first
                // non-zero radial term is quadratic: |a_perp| * dt^2 / 2.
                transverse_acceleration.magnitude()
            };
            return Vector2::new(axial_acceleration, radial_acceleration);
        }
        self.revolution
            .proj_vector2(point, derivative, derivative_2)
    }
    #[inline]
    fn parameter_range(&self) -> ParameterRange { self.curve.parameter_range() }
    #[inline]
    fn period(&self) -> Option<f64> { self.curve.period() }
}

impl<C: ParametricCurve3D + BoundedCurve> BoundedCurve for ProjectedCurve<C> {
    fn range_tuple(&self) -> (f64, f64) { self.curve.range_tuple() }
}

monstertruck_traits::impl_bounded_parameter_search!(
    curve,
    both,
    [C: ParametricCurve3D + BoundedCurve],
    ProjectedCurve<C>,
    Point2,
    PRESEARCH_DIVISION,
    []
);

impl<C> RevolutionSurface<C> {
    /// Creates a surface by revoluting a curve.
    #[inline]
    pub fn by_revolution(curve: C, origin: Point3, axis: Vector3) -> Self {
        Self {
            curve,
            revolution: Revolution::new(origin, axis),
        }
    }
    /// Returns the curve before revoluted.
    #[inline]
    pub const fn entity_curve(&self) -> &C { &self.curve }
    /// Into the curve before revoluted.
    #[inline]
    pub fn into_entity_curve(self) -> C { self.curve }
    /// Returns origin of revolution
    #[inline]
    pub const fn origin(&self) -> Point3 { self.revolution.origin }
    /// Returns axis of revolution
    #[inline]
    pub const fn axis(&self) -> Vector3 { self.revolution.axis }
}

impl<C: ParametricCurve3D + BoundedCurve> RevolutionSurface<C> {
    /// Returns true if the front point of the curve is on the axis of rotation.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::*;
    /// let line = BsplineCurve::new_unchecked(
    ///     KnotVector::bezier_knot(1),
    ///     vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 1.0)],
    /// );
    /// let surface0 = RevolutionSurface::by_revolution(line.clone(), Point3::origin(), Vector3::unit_y());
    /// assert!(surface0.is_front_fixed());
    /// let surface1 = RevolutionSurface::by_revolution(line, Point3::new(1.0, 0.0, 0.0), Vector3::unit_y());
    /// assert!(!surface1.is_front_fixed());
    /// ```
    #[inline]
    pub fn is_front_fixed(&self) -> bool { self.revolution.contains(self.curve.front()) }
    /// Returns true if the back point of the curve is on the axis of rotation.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::*;
    /// let line = BsplineCurve::new_unchecked(
    ///     KnotVector::bezier_knot(1),
    ///     vec![Point3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, 0.0)],
    /// );
    /// let surface0 = RevolutionSurface::by_revolution(line.clone(), Point3::origin(), Vector3::unit_y());
    /// assert!(surface0.is_back_fixed());
    /// let surface1 = RevolutionSurface::by_revolution(line, Point3::new(1.0, 0.0, 0.0), Vector3::unit_y());
    /// assert!(!surface1.is_back_fixed());
    /// ```
    #[inline]
    pub fn is_back_fixed(&self) -> bool { self.revolution.contains(self.curve.back()) }
}

impl<C: ParametricCurve3D + BoundedCurve> RevolutionSurface<C> {
    /// A target on the axis is unchanged by every rotation. Its exact
    /// inverse is therefore a point on the original generator, without
    /// differentiating the cusp in the projected radial norm. The pole
    /// can be inside or beyond the generator's nominal range.
    fn exact_axis_parameter(
        &self,
        point: Point3,
        hint: SearchParameterHint2D,
        trials: usize,
    ) -> Option<(f64, f64)> {
        if !self.revolution.contains(point) {
            return None;
        }
        let seed = match hint.first_axis() {
            SearchParameterHint1D::Parameter(parameter) => parameter,
            SearchParameterHint1D::Range(a, b) => {
                algo::curve::presearch(&self.curve, point, (a, b), PRESEARCH_DIVISION)
            }
            SearchParameterHint1D::None => algo::curve::presearch(
                &self.curve,
                point,
                self.curve.range_tuple(),
                PRESEARCH_DIVISION,
            ),
        };
        let t = algo::curve::search_parameter(&self.curve, point, seed, trials)?;
        let angle = pole_angle(hint, true);
        (self.revolution.contains(self.curve.evaluate(t)) && self.evaluate(t, angle).near(&point))
            .then_some((t, angle))
    }

    fn inverse_angle(&self, generator: Point3, point: Point3, hint: SearchParameterHint2D) -> f64 {
        if self.revolution.contains(generator) || self.revolution.contains(point) {
            pole_angle(hint, true)
        } else {
            nearest_periodic_angle(
                self.revolution.proj_angle(generator, point),
                parameter_hint_point(hint).map(|(_, angle)| angle),
            )
        }
    }
}

/// At a fixed pole every rotation has the same world point. Choose the
/// explicitly requested angle or the corresponding angular interval end.
const fn pole_angle(hint: SearchParameterHint2D, front: bool) -> f64 {
    match hint.second_axis() {
        SearchParameterHint1D::Parameter(angle) => angle,
        SearchParameterHint1D::Range(start, end) => {
            if front {
                start
            } else {
                end
            }
        }
        SearchParameterHint1D::None => {
            if front {
                0.0
            } else {
                2.0 * PI
            }
        }
    }
}

impl<C: ParametricCurve3D + BoundedCurve> SearchParameter<SurfaceParameter>
    for RevolutionSurface<C>
{
    type Point = Point3;
    fn search_parameter<H: Into<SearchParameterHint2D>>(
        &self,
        point: Point3,
        hint: H,
        trials: usize,
    ) -> Option<(f64, f64)> {
        let hint = hint.into();
        let (t0, t1) = self.curve.range_tuple();
        if self.is_front_fixed() && self.curve.front().near(&point) {
            Some((t0, pole_angle(hint, true)))
        } else if self.is_back_fixed() && self.curve.back().near(&point) {
            Some((t1, pole_angle(hint, false)))
        } else if let Some(parameter) = self.exact_axis_parameter(point, hint, trials) {
            Some(parameter)
        } else {
            let proj_curve = ProjectedCurve {
                curve: &self.curve,
                revolution: self.revolution,
            };
            let p = self.revolution.proj_point(point);
            let hint0 = hint.first_axis();
            let t = proj_curve.search_parameter(p, hint0, trials)?;
            let p = self.curve.evaluate(t);
            let ang = self.inverse_angle(p, point, hint);
            if self.evaluate(t, ang).near(&point) {
                Some((t, ang))
            } else {
                None
            }
        }
    }
}

impl<C: ParametricCurve3D + BoundedCurve> SearchNearestParameter<SurfaceParameter>
    for RevolutionSurface<C>
{
    type Point = Point3;
    fn search_nearest_parameter<H: Into<SearchParameterHint2D>>(
        &self,
        point: Point3,
        hint: H,
        trials: usize,
    ) -> Option<(f64, f64)> {
        let hint = hint.into();
        let (t0, t1) = self.curve.range_tuple();
        let on_axis = move |o: Point3, normal: Vector3| {
            let op = point - o;
            op.cross(self.revolution.axis).so_small() && op.dot(normal) >= 0.0
        };
        if self.is_front_fixed() && on_axis(self.curve.front(), self.normal(t0, 0.0)) {
            Some((t0, pole_angle(hint, true)))
        } else if self.is_back_fixed() && on_axis(self.curve.back(), self.normal(t1, 0.0)) {
            Some((t1, pole_angle(hint, false)))
        } else if let Some(parameter) = self.exact_axis_parameter(point, hint, trials) {
            Some(parameter)
        } else {
            let proj_curve = ProjectedCurve {
                curve: &self.curve,
                revolution: self.revolution,
            };
            let p = self.revolution.proj_point(point);
            let hint0 = hint.first_axis();
            let t = proj_curve.search_nearest_parameter(p, hint0, trials)?;
            let p = self.curve.evaluate(t);
            Some((t, self.inverse_angle(p, point, hint)))
        }
    }
}

fn sub_include<C0, C1>(
    surface: &RevolutionSurface<C0>,
    curve: &C1,
    knots: &[f64],
    degree: usize,
) -> bool
where
    C0: ParametricCurve3D + BoundedCurve,
    C1: ParametricCurve3D + BoundedCurve,
{
    let first = curve.evaluate(knots[0]);
    let Some(mut hint) = surface.search_parameter(first, None, INCLUDE_CURVE_TRIALS) else {
        return false;
    };
    knots
        .windows(2)
        .flat_map(move |knot| {
            (1..=degree).map(move |i| {
                let s = crate::usize_to_f64(i) / crate::usize_to_f64(degree);
                f64::mul_add(knot[1], s, knot[0] * (1.0 - s))
            })
        })
        .all(move |t| {
            let pt = ParametricCurveTrait::evaluate(curve, t);
            surface
                .search_parameter(pt, Some(hint), INCLUDE_CURVE_TRIALS)
                .or_else(|| surface.search_parameter(pt, None, INCLUDE_CURVE_TRIALS))
                .map(|res| hint = res)
                .is_some()
        })
}

/// Spline families supported by curve inclusion on a surface of revolution.
///
/// Rational generators and rational candidate curves require denser sampling
/// than a polynomial-on-polynomial pair. Keeping this information next to
/// the curve type avoids diverging sampling policies for owned/borrowed forms.
trait RevolutionInclusionSpline: ParametricCurve3D + BoundedCurve {
    const RATIONAL: bool;

    fn inclusion_knots(&self) -> Vec<f64>;
    fn inclusion_degree(&self) -> usize;
}

impl RevolutionInclusionSpline for BsplineCurve<Point3> {
    const RATIONAL: bool = false;

    fn inclusion_knots(&self) -> Vec<f64> { self.knot_vector().to_single_multi().0 }

    fn inclusion_degree(&self) -> usize { self.degree() }
}

impl RevolutionInclusionSpline for NurbsCurve<Vector4> {
    const RATIONAL: bool = true;

    fn inclusion_knots(&self) -> Vec<f64> { self.knot_vector().to_single_multi().0 }

    fn inclusion_degree(&self) -> usize { self.degree() }
}

impl<T: RevolutionInclusionSpline> RevolutionInclusionSpline for &T {
    const RATIONAL: bool = T::RATIONAL;

    fn inclusion_knots(&self) -> Vec<f64> { T::inclusion_knots(self) }

    fn inclusion_degree(&self) -> usize { T::inclusion_degree(self) }
}

impl<C, D> IncludeCurve<D> for RevolutionSurface<C>
where
    C: RevolutionInclusionSpline,
    D: RevolutionInclusionSpline,
{
    fn include(&self, curve: &D) -> bool {
        let knots = curve.inclusion_knots();
        let source_degree = self.curve.inclusion_degree();
        let candidate_degree = curve.inclusion_degree();

        // Preserve the historical polynomial-polynomial maximum-degree
        // density and the additive density of every rational combination.
        let degree = if C::RATIONAL || D::RATIONAL {
            candidate_degree + usize::max(2, source_degree)
        } else {
            usize::max(2, usize::max(candidate_degree, source_degree))
        };
        sub_include(self, curve, &knots, degree)
    }
}

impl<C> ParameterDivision2D for RevolutionSurface<C>
where C: ParametricCurve3D + ParameterDivision1D<Point = Point3>
{
    fn parameter_division(
        &self,
        (profile_range, angle_range): ((f64, f64), (f64, f64)),
        tol: f64,
    ) -> (Vec<f64>, Vec<f64>) {
        let curve_division = self.curve.parameter_division(profile_range, tol);
        let max = curve_division
            .1
            .into_iter()
            .fold(0.0, |max2, pt| {
                let h = self.revolution.proj_point(pt).y;
                f64::max(max2, h)
            })
            .sqrt();
        let acos = f64::acos(1.0 - tol / max);
        let Some(div) = crate::strict_segment_count(angle_range.1 - angle_range.0, acos) else {
            return algo::surface::parameter_division(self, (profile_range, angle_range), tol);
        };
        let max_cells =
            usize::try_from(algo::surface::MAX_PARAMETER_DIVISION_CELLS).unwrap_or(usize::MAX);
        if curve_division.0.len().saturating_sub(1).saturating_mul(div) > max_cells {
            return algo::surface::parameter_division(self, (profile_range, angle_range), tol);
        }
        let circle_division = (0..=div)
            .map(|j| {
                angle_range.0
                    + (angle_range.1 - angle_range.0) * crate::usize_to_f64(j)
                        / crate::usize_to_f64(div)
            })
            .collect();
        (curve_division.0, circle_division)
    }
}

fn from_axis_angle_derivation(n: usize, axis: Vector3, angle: Rad<f64>) -> Matrix3 {
    let (s, c) = Rad::sin_cos(angle);
    let (s, c) = match n % 4 {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    };
    let one_minus_cosine_derivative = match n {
        0 => 1.0 - c,
        _ => -c,
    };

    #[expect(clippy::deprecated_cfg_attr, reason = "rustfmt_skip is formatter-only and intentionally scoped through cfg_attr")]
    #[cfg_attr(rustfmt, rustfmt_skip)]
    Matrix3::new(
        (one_minus_cosine_derivative * axis.x).mul_add(axis.x, c),
        f64::mul_add(s, axis.z, one_minus_cosine_derivative * axis.x * axis.y),
        f64::mul_add(s, -axis.y, one_minus_cosine_derivative * axis.x * axis.z),

        f64::mul_add(s, -axis.z, one_minus_cosine_derivative * axis.x * axis.y),
        (one_minus_cosine_derivative * axis.y).mul_add(axis.y, c),
        f64::mul_add(s, axis.x, one_minus_cosine_derivative * axis.y * axis.z),

        f64::mul_add(s, axis.y, one_minus_cosine_derivative * axis.x * axis.z),
        f64::mul_add(s, -axis.x, one_minus_cosine_derivative * axis.y * axis.z),
        (one_minus_cosine_derivative * axis.z).mul_add(axis.z, c),
    )
}

#[cfg(test)]
use crate::prelude::{KnotVector, assert_near};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pole_normal_matches_one_sided_limit_at_nonzero_rotation() {
        use crate::prelude::Line;

        let pole = Point3::origin();
        let rim = Point3::new(1.0, 0.0, 2.0);
        for (profile, endpoint, interior) in [
            (Line(pole, rim), 0.0, 1.0e-3),
            (Line(rim, pole), 1.0, 1.0 - 1.0e-3),
        ] {
            let surface = RevolutionSurface::by_revolution(profile, pole, Vector3::unit_z());
            for angle in [0.0, 0.7, 2.2, 4.1] {
                assert_near!(
                    surface.normal(endpoint, angle),
                    surface.normal(interior, angle)
                );
            }
        }
    }

    #[test]
    fn pole_search_honors_angular_range() -> anyhow::Result<()> {
        use crate::prelude::Line;

        let range = SearchParameterHint2D::Range((0.0, 1.0), (3.0, 4.0));
        let axis_point = Point3::origin();
        let other_point = Point3::new(1.0, 0.0, 1.0);
        for (profile, expected) in [
            (Line(axis_point, other_point), (0.0, 3.0)),
            (Line(other_point, axis_point), (1.0, 4.0)),
        ] {
            let surface =
                RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
            let generic = v2::SearchParameter::<v2::SurfaceParameter<f64>>::search_parameter(
                &surface, axis_point, range, 10,
            )
            .ok_or_else(|| anyhow::anyhow!("generic inverse must preserve the supplied hint"))?;
            let nearest =
                v2::SearchNearestParameter::<v2::SurfaceParameter<f64>>::search_nearest_parameter(
                    &surface, axis_point, range, 10,
                )
                .ok_or_else(|| anyhow::anyhow!("nearest pole must preserve the angular hint"))?;
            assert_eq!(generic, expected);
            assert_eq!(nearest, expected);
        }
        Ok(())
    }

    #[test]
    fn scalar_generic_revolution_search_preserves_distant_periodic_hint() -> anyhow::Result<()> {
        use crate::prelude::Line;

        let surface = RevolutionSurface::by_revolution(
            Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0)),
            Point3::origin(),
            Vector3::unit_z(),
        );
        let angle = 20.0f64.mul_add(PI, 0.2);
        let point = surface.evaluate(0.35, angle);
        let exact = v2::SearchParameter::<v2::SurfaceParameter<f64>>::search_parameter(
            &surface,
            point,
            (0.35, angle),
            10,
        )
        .ok_or_else(|| anyhow::anyhow!("hinted exact parameter"))?;
        let nearest =
            v2::SearchNearestParameter::<v2::SurfaceParameter<f64>>::search_nearest_parameter(
                &surface,
                point,
                (0.35, angle),
                10,
            )
            .ok_or_else(|| anyhow::anyhow!("hinted nearest parameter"))?;
        assert_near!(exact.0, 0.35);
        assert_near!(exact.1, angle);
        assert_near!(nearest.0, 0.35);
        assert_near!(nearest.1, angle);
        Ok(())
    }

    #[test]
    fn projected_curve_third_derivative_matches_finite_difference() {
        let curve = BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(4),
            vec![
                Point3::new(1.0, -1.0, 0.3),
                Point3::new(1.4, -0.4, 0.8),
                Point3::new(0.7, 0.2, 1.2),
                Point3::new(1.8, 0.8, 0.5),
                Point3::new(1.1, 1.3, 1.4),
            ],
        );
        let projected = ProjectedCurve {
            curve,
            revolution: Revolution::new(Point3::origin(), Vector3::unit_y()),
        };
        let t = 0.43;
        let h = 1.0e-5;
        let exact = projected.derivative_n(3, t);
        let finite_difference =
            (projected.derivative_2(t + h) - projected.derivative_2(t - h)) / (2.0 * h);
        assert!((exact - finite_difference).magnitude() < 1.0e-4);
    }

    #[test]
    fn projected_curve_higher_derivative_is_total_at_fixed_axis_endpoint() {
        let curve = BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(1),
            vec![Point3::new(0.0, 0.0, 2.0), Point3::new(2.0, 1.0, 2.0)],
        );
        let projected = ProjectedCurve {
            curve,
            revolution: Revolution::new(Point3::origin(), Vector3::unit_z()),
        };
        assert_near!(projected.derivative_n(3, 0.0), Vector2::zero());
        assert_near!(projected.derivative_n(4, 0.0), Vector2::zero());
    }
}
