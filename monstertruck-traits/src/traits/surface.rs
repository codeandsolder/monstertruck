use super::{
    Bound, InnerSpace, ParameterRange, ParametricCurve, Point2, Point3, SurfaceDerivatives,
    Vector2, Vector3, Zero, bound2opt,
};

type Tuple = (f64, f64);
/// A complete second-order surface derivative jet `(point, du, dv, duu, duv, dvv)`.
pub type SurfaceSecondJet<P, V> = (P, V, V, V, V, V);
/// A surface defined by a mapping `S(u, v)` from two parameters to a point.
///
/// As `(u, v)` varies over the parameter domain, the returned points sweep out the surface.
/// Partial derivatives give tangent directions (`derivative_u`, `derivative_v`) and curvature
/// information (`derivative_uu`, `derivative_uv`, `derivative_vv`) at any parameter pair.
pub trait ParametricSurface: Clone {
    /// The point type the surface maps into (e.g. `Point3`).
    type Point;
    /// The derivative vector type (e.g. `Vector3`).
    type Vector: Zero + Copy;
    /// Evaluates the surface at `(u, v)`, returning the point `S(u, v)`.
    fn evaluate(&self, u: f64, v: f64) -> Self::Point;
    /// Returns `∂S/∂u` at `(u, v)`.
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Self::Vector { self.derivative_mn(1, 0, u, v) }
    /// Returns `∂S/∂v` at `(u, v)`.
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Self::Vector { self.derivative_mn(0, 1, u, v) }
    /// Returns `∂²S/∂u²` at `(u, v)`.
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Self::Vector { self.derivative_mn(2, 0, u, v) }
    /// Returns `∂²S/∂u∂v` at `(u, v)`.
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Self::Vector { self.derivative_mn(1, 1, u, v) }
    /// Returns `∂²S/∂v²` at `(u, v)`.
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Self::Vector { self.derivative_mn(0, 2, u, v) }
    /// Evaluate the point and its first derivatives at the same parameter.
    ///
    /// Implementors with a shared basis/evaluation kernel can override this
    /// without changing inverse-search semantics. The default preserves the
    /// previous, individually evaluated derivatives exactly.
    #[inline]
    fn evaluate_with_first_derivatives(
        &self,
        u: f64,
        v: f64,
    ) -> (Self::Point, Self::Vector, Self::Vector) {
        (
            self.evaluate(u, v),
            self.derivative_u(u, v),
            self.derivative_v(u, v),
        )
    }
    /// Evaluate the point, gradient and Hessian of the surface at once.
    ///
    /// This is the hot-path "jet" for 3D nearest-point Newton projection.
    /// Grouping the calls lets rational B-splines reuse homogeneous
    /// evaluations that would otherwise repeat 2--4 times.
    #[inline]
    fn evaluate_with_second_derivatives(
        &self,
        u: f64,
        v: f64,
    ) -> SurfaceSecondJet<Self::Point, Self::Vector> {
        (
            self.evaluate(u, v),
            self.derivative_u(u, v),
            self.derivative_v(u, v),
            self.derivative_uu(u, v),
            self.derivative_uv(u, v),
            self.derivative_vv(u, v),
        )
    }
    /// Returns the mixed partial `∂^(m+n)S / ∂u^m ∂v^n` at `(u, v)`.
    fn derivative_mn(&self, m: usize, n: usize, u: f64, v: f64) -> Self::Vector;
    /// Returns all derivatives at `(u, v)` up to order `max_order`.
    fn derivatives(&self, max_order: usize, u: f64, v: f64) -> SurfaceDerivatives<Self::Vector> {
        let mut derivs = SurfaceDerivatives::new(max_order);
        (0..=max_order).for_each(|m| {
            (0..=max_order - m).for_each(|n| derivs[m][n] = self.derivative_mn(m, n, u, v));
        });
        derivs
    }
    /// The range of the parameter of the surface.
    #[inline]
    fn parameter_range(&self) -> (ParameterRange, ParameterRange) {
        use Bound::Unbounded as X;
        ((X, X), (X, X))
    }
    /// Indicates which reported axis bounds constrain the intrinsic surface.
    /// False marks a synthetic meshing range that must not clamp projected UV.
    #[inline]
    fn parameter_bounds_are_intrinsic(&self) -> (bool, bool) { (true, true) }
    /// Return the ends of `parameter_range` by tuple.
    /// If the range is unbounded, return `None`.
    #[inline]
    fn try_range_tuple(&self) -> (Option<Tuple>, Option<Tuple>) {
        let ((u0, u1), (v0, v1)) = self.parameter_range();
        (
            bound2opt(u0).zip(bound2opt(u1)),
            bound2opt(v0).zip(bound2opt(v1)),
        )
    }
    /// `None` in default; `Some(period)` if periodic w.r.t. parameter u.
    #[inline]
    fn period_u(&self) -> Option<f64> { None }
    /// `None` in default; `Some(period)` if periodic w.r.t. parameter v.
    #[inline]
    fn period_v(&self) -> Option<f64> { None }
}

impl<S: ParametricSurface> ParametricSurface for &S {
    type Point = S::Point;
    type Vector = S::Vector;
    #[inline]
    fn evaluate(&self, u: f64, v: f64) -> Self::Point { (*self).evaluate(u, v) }
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Self::Vector { (*self).derivative_u(u, v) }
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Self::Vector { (*self).derivative_v(u, v) }
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Self::Vector { (*self).derivative_uu(u, v) }
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Self::Vector { (*self).derivative_uv(u, v) }
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Self::Vector { (*self).derivative_vv(u, v) }
    #[inline]
    fn evaluate_with_first_derivatives(
        &self,
        u: f64,
        v: f64,
    ) -> (Self::Point, Self::Vector, Self::Vector) {
        (*self).evaluate_with_first_derivatives(u, v)
    }
    #[inline]
    fn evaluate_with_second_derivatives(
        &self,
        u: f64,
        v: f64,
    ) -> (
        Self::Point,
        Self::Vector,
        Self::Vector,
        Self::Vector,
        Self::Vector,
        Self::Vector,
    ) {
        (*self).evaluate_with_second_derivatives(u, v)
    }
    #[inline]
    fn derivative_mn(&self, m: usize, n: usize, u: f64, v: f64) -> Self::Vector {
        (*self).derivative_mn(m, n, u, v)
    }
    #[inline]
    fn derivatives(&self, max_order: usize, u: f64, v: f64) -> SurfaceDerivatives<Self::Vector> {
        (*self).derivatives(max_order, u, v)
    }
    #[inline]
    fn parameter_range(&self) -> (ParameterRange, ParameterRange) { (*self).parameter_range() }
    #[inline]
    fn parameter_bounds_are_intrinsic(&self) -> (bool, bool) {
        (*self).parameter_bounds_are_intrinsic()
    }
    #[inline]
    fn period_u(&self) -> Option<f64> { (*self).period_u() }
    #[inline]
    fn period_v(&self) -> Option<f64> { (*self).period_v() }
}

impl<S: ParametricSurface> ParametricSurface for Box<S> {
    type Point = S::Point;
    type Vector = S::Vector;
    #[inline]
    fn evaluate(&self, u: f64, v: f64) -> Self::Point { (**self).evaluate(u, v) }
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Self::Vector { (**self).derivative_u(u, v) }
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Self::Vector { (**self).derivative_v(u, v) }
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Self::Vector { (**self).derivative_uu(u, v) }
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Self::Vector { (**self).derivative_uv(u, v) }
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Self::Vector { (**self).derivative_vv(u, v) }
    #[inline]
    fn evaluate_with_first_derivatives(
        &self,
        u: f64,
        v: f64,
    ) -> (Self::Point, Self::Vector, Self::Vector) {
        (**self).evaluate_with_first_derivatives(u, v)
    }
    #[inline]
    fn evaluate_with_second_derivatives(
        &self,
        u: f64,
        v: f64,
    ) -> (
        Self::Point,
        Self::Vector,
        Self::Vector,
        Self::Vector,
        Self::Vector,
        Self::Vector,
    ) {
        (**self).evaluate_with_second_derivatives(u, v)
    }
    #[inline]
    fn derivative_mn(&self, m: usize, n: usize, u: f64, v: f64) -> Self::Vector {
        (**self).derivative_mn(m, n, u, v)
    }
    #[inline]
    fn derivatives(&self, max_order: usize, u: f64, v: f64) -> SurfaceDerivatives<Self::Vector> {
        (**self).derivatives(max_order, u, v)
    }
    #[inline]
    fn parameter_range(&self) -> (ParameterRange, ParameterRange) { (**self).parameter_range() }
    #[inline]
    fn parameter_bounds_are_intrinsic(&self) -> (bool, bool) {
        (**self).parameter_bounds_are_intrinsic()
    }
    #[inline]
    fn period_u(&self) -> Option<f64> { (**self).period_u() }
    #[inline]
    fn period_v(&self) -> Option<f64> { (**self).period_v() }
}

/// 2D parametric surface
pub trait ParametricSurface2D: ParametricSurface<Point = Point2, Vector = Vector2> {}
impl<S: ParametricSurface<Point = Point2, Vector = Vector2>> ParametricSurface2D for S {}

/// 3D parametric surface
pub trait ParametricSurface3D: ParametricSurface<Point = Point3, Vector = Vector3> {
    /// Structurally known analytic carrier for continuous filled-facet bounds.
    /// No sampled fit or finite-trim certificate is implied. Unknown surface
    /// representations return no model.
    fn analytic_facet_model(
        &self,
    ) -> Option<monstertruck_core::analytic_support::AnalyticFacetModel> {
        None
    }

    /// Certify that evaluation is affine in the two chart coordinates.
    ///
    /// An affine chart maps straight parameter-space chords to straight
    /// spatial chords, so boundary-only triangulation requires no interior
    /// curvature samples. Unknown or nonlinear charts return false; agreement
    /// of finitely many normals is not an affine certificate.
    fn has_affine_parameterization(&self) -> bool { false }

    /// Exact closed parameter-chart spans, when opposite intrinsic boundary
    /// curves agree pointwise at the same transverse parameter.
    ///
    /// This is a C0 seam certificate, not a claim that the native
    /// evaluation or its derivatives are periodic outside the knot domain.
    /// A caller may tile the chart by wrapping evaluations into its domain.
    fn closed_chart_periods(&self) -> (Option<f64>, Option<f64>) { (None, None) }

    /// A certified collapsed intrinsic boundary containing this point.
    ///
    /// Returns a UV representative preserving the free coordinate of the
    /// hint (clamped to the active domain). The entire boundary must map
    /// to the point within the geometric tolerance, not just a sample or
    /// a vanishing derivative. Unknown surfaces return no certificate.
    fn collapsed_boundary_parameter(
        &self,
        _point: Point3,
        _hint: Point2,
        _tolerance: f64,
    ) -> Option<Point2> {
        None
    }

    /// Returns the normal vector at `(u, v)`.
    #[inline]
    fn normal(&self, u: f64, v: f64) -> Vector3 {
        self.derivative_u(u, v)
            .cross(self.derivative_v(u, v))
            .normalize()
    }
    /// Returns the derivation by `u` of the normal vector at `(u, v)`.
    fn normal_uder(&self, u: f64, v: f64) -> Vector3 {
        let uder = self.derivative_u(u, v);
        let vder = self.derivative_v(u, v);
        let uuder = self.derivative_uu(u, v);
        let uvder = self.derivative_uv(u, v);
        let cross = uder.cross(vder);
        let cross_uder = uuder.cross(vder) + uder.cross(uvder);
        let abs = cross.magnitude();
        let abs_uder = cross.dot(cross_uder) / abs;
        let abs_squared = abs * abs;
        (cross_uder * abs - cross * abs_uder) / abs_squared
    }
    /// Returns the derivation by `u` of the normal vector at `(u, v)`.
    fn normal_vder(&self, u: f64, v: f64) -> Vector3 {
        let uder = self.derivative_u(u, v);
        let vder = self.derivative_v(u, v);
        let uvder = self.derivative_uv(u, v);
        let vvder = self.derivative_vv(u, v);
        let cross = uder.cross(vder);
        let cross_vder = uvder.cross(vder) + uder.cross(vvder);
        let abs = cross.magnitude();
        let abs_vder = cross.dot(cross_vder) / abs;
        let abs_squared = abs * abs;
        (cross_vder * abs - cross * abs_vder) / abs_squared
    }
}

impl<S: ParametricSurface3D> ParametricSurface3D for &S {
    fn analytic_facet_model(
        &self,
    ) -> Option<monstertruck_core::analytic_support::AnalyticFacetModel> {
        (*self).analytic_facet_model()
    }

    fn has_affine_parameterization(&self) -> bool { (*self).has_affine_parameterization() }

    fn closed_chart_periods(&self) -> (Option<f64>, Option<f64>) { (*self).closed_chart_periods() }

    fn collapsed_boundary_parameter(
        &self,
        point: Point3,
        hint: Point2,
        tolerance: f64,
    ) -> Option<Point2> {
        (*self).collapsed_boundary_parameter(point, hint, tolerance)
    }

    #[inline]
    fn normal(&self, u: f64, v: f64) -> Vector3 { (*self).normal(u, v) }
}

impl<S: ParametricSurface3D> ParametricSurface3D for Box<S> {
    fn analytic_facet_model(
        &self,
    ) -> Option<monstertruck_core::analytic_support::AnalyticFacetModel> {
        (**self).analytic_facet_model()
    }

    fn has_affine_parameterization(&self) -> bool { (**self).has_affine_parameterization() }

    fn closed_chart_periods(&self) -> (Option<f64>, Option<f64>) { (**self).closed_chart_periods() }

    fn collapsed_boundary_parameter(
        &self,
        point: Point3,
        hint: Point2,
        tolerance: f64,
    ) -> Option<Point2> {
        (**self).collapsed_boundary_parameter(point, hint, tolerance)
    }

    #[inline]
    fn normal(&self, u: f64, v: f64) -> Vector3 { (**self).normal(u, v) }
}

/// Two-dimensional closed parameter range for a surface.
pub type SurfaceParameterRange<T = f64> = ((T, T), (T, T));

/// Bounded parametric surface.
///
/// Implementors must provide finite parameter endpoints explicitly; implementing
/// this trait is the proof that both parameter ranges are bounded.
pub trait BoundedSurface: ParametricSurface {
    /// Returns the finite ends of both parameter ranges.
    fn range_tuple(&self) -> SurfaceParameterRange;
}

impl<S: BoundedSurface> BoundedSurface for &S {
    #[inline]
    fn range_tuple(&self) -> SurfaceParameterRange { (*self).range_tuple() }
}

impl<S: BoundedSurface> BoundedSurface for Box<S> {
    #[inline]
    fn range_tuple(&self) -> SurfaceParameterRange { (**self).range_tuple() }
}

/// Whether the surface includes the boundary curve.
pub trait IncludeCurve<C: ParametricCurve> {
    /// Returns whether the curve `curve` is included in the surface `self`.
    fn include(&self, curve: &C) -> bool;
}

/// Dividable surface
pub trait ParameterDivision2D {
    /// Creates the surface division
    ///
    /// # Panics
    ///
    /// `tol` must be finite and positive in the surface's coordinate system.
    fn parameter_division(&self, range: SurfaceParameterRange, tol: f64) -> (Vec<f64>, Vec<f64>);
}

impl<S: ParameterDivision2D> ParameterDivision2D for &S {
    fn parameter_division(&self, range: SurfaceParameterRange, tol: f64) -> (Vec<f64>, Vec<f64>) {
        (*self).parameter_division(range, tol)
    }
}

impl<S: ParameterDivision2D> ParameterDivision2D for Box<S> {
    fn parameter_division(&self, range: SurfaceParameterRange, tol: f64) -> (Vec<f64>, Vec<f64>) {
        (**self).parameter_division(range, tol)
    }
}
