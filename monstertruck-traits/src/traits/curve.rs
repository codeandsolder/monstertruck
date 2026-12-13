use super::{
    Bound, CurveDerivatives, CurveParameter, Invertible, ParameterRange, SearchNearestParameter,
    Zero, bound2opt,
};
use monstertruck_core::{
    assert_near,
    bounding_box::BoundingBox,
    cgmath64::{Point2, Point3, Vector2, Vector3},
    tolerance::Tolerance,
};
use rand::{RngExt, SeedableRng, rngs::StdRng};
use std::fmt::Debug;
use thiserror::Error;

/// A curve defined by a mapping `P(t)` from a scalar parameter `t` to a point.
///
/// As `t` varies over the parameter range, the returned points trace out the curve.
/// Derivatives give the tangent (`derivative`), curvature direction (`derivative_2`), and
/// higher-order information (`derivative_n`) at any parameter value.
pub trait ParametricCurve: Clone {
    /// The point type the curve maps into (e.g. `Point2`, `Point3`).
    type Point;
    /// The derivative vector type (e.g. `Vector2`, `Vector3`).
    type Vector: Zero + Copy;
    /// Exact affine line representatives at parameters zero and one.
    /// This is a structural certificate for the carrier, never a sampled
    /// collinearity test. A non-affine parameterization returns None.
    fn affine_endpoints(&self) -> Option<[Self::Point; 2]> { None }
    /// Evaluates the curve at parameter `t`, returning the point `P(t)`.
    fn evaluate(&self, t: f64) -> Self::Point;
    /// Returns `dP/dt` -- the first derivative (tangent) at `t`.
    fn derivative(&self, t: f64) -> Self::Vector;
    /// Returns `d²P/dt²` -- the second derivative at `t`.
    fn derivative_2(&self, t: f64) -> Self::Vector;
    /// Evaluate the point and tangent together, sharing representation-specific work.
    #[inline]
    fn evaluate_with_first_derivative(&self, t: f64) -> (Self::Point, Self::Vector) {
        (self.evaluate(t), self.derivative(t))
    }
    /// Evaluate the point, tangent and second derivative together.
    #[inline]
    fn evaluate_with_second_derivatives(
        &self,
        t: f64,
    ) -> (Self::Point, Self::Vector, Self::Vector) {
        (self.evaluate(t), self.derivative(t), self.derivative_2(t))
    }
    /// Returns the `n`-th derivative `dⁿP/dtⁿ` at `t`.
    fn derivative_n(&self, n: usize, t: f64) -> Self::Vector;
    /// Returns all derivatives at parameter `t` with order `0..=n`.
    fn derivatives(&self, n: usize, t: f64) -> CurveDerivatives<Self::Vector> {
        let mut derivatives = CurveDerivatives::new(n);
        for (order, derivative) in derivatives.iter_mut().enumerate() {
            *derivative = self.derivative_n(order, t);
        }
        derivatives
    }
    /// Returns default parameter range
    #[inline]
    fn parameter_range(&self) -> ParameterRange { (Bound::Unbounded, Bound::Unbounded) }
    /// Return the ends of `parameter_range` by tuple.
    /// If the range is unbounded, return `None`.
    #[inline]
    fn try_range_tuple(&self) -> Option<(f64, f64)> {
        let (x, y) = self.parameter_range();
        bound2opt(x).zip(bound2opt(y))
    }
    /// `None` in default implementation; `Some(period)` if periodic.
    #[inline]
    fn period(&self) -> Option<f64> { None }
}

/// Bounded parametric curve.
///
/// Implementors must provide finite parameter endpoints explicitly; implementing
/// this trait is the proof that [`ParametricCurve::parameter_range`] is bounded.
pub trait BoundedCurve: ParametricCurve {
    /// Returns the finite ends of the parameter range.
    fn range_tuple(&self) -> (f64, f64);
    /// The front end point of the curve.
    #[inline]
    fn front(&self) -> Self::Point { self.evaluate(self.range_tuple().0) }
    /// The back end point of the curve.
    #[inline]
    fn back(&self) -> Self::Point { self.evaluate(self.range_tuple().1) }
    /// Returns a certified axis-aligned spatial enclosure when this curve
    /// representation can prove one cheaply. `None` means callers must not
    /// infer any spatial bound.
    #[inline]
    fn certified_spatial_bounds(&self) -> Option<BoundingBox<Self::Point>> { None }
}

/// Implementation for the test of topological methods.
impl ParametricCurve for (usize, usize) {
    type Point = usize;
    type Vector = usize;
    fn derivative_n(&self, _: usize, _: f64) -> Self::Vector { self.1 - self.0 }
    fn evaluate(&self, t: f64) -> Self::Point { if t < 0.5 { self.0 } else { self.1 } }
    fn derivative(&self, _: f64) -> Self::Vector { self.1 - self.0 }
    fn derivative_2(&self, _: f64) -> Self::Vector { self.1 - self.0 }
    fn parameter_range(&self) -> ParameterRange { (Bound::Included(0.0), Bound::Included(1.0)) }
}

/// Implementation for the test of topological methods.
impl BoundedCurve for (usize, usize) {
    fn range_tuple(&self) -> (f64, f64) { (0.0, 1.0) }
}

impl<C: ParametricCurve> ParametricCurve for &C {
    type Point = C::Point;
    type Vector = C::Vector;
    fn affine_endpoints(&self) -> Option<[Self::Point; 2]> { (*self).affine_endpoints() }
    fn evaluate(&self, t: f64) -> Self::Point { (*self).evaluate(t) }
    #[inline]
    fn derivative(&self, t: f64) -> Self::Vector { (*self).derivative(t) }
    #[inline]
    fn derivative_2(&self, t: f64) -> Self::Vector { (*self).derivative_2(t) }
    #[inline]
    fn evaluate_with_first_derivative(&self, t: f64) -> (Self::Point, Self::Vector) {
        (*self).evaluate_with_first_derivative(t)
    }
    #[inline]
    fn evaluate_with_second_derivatives(
        &self,
        t: f64,
    ) -> (Self::Point, Self::Vector, Self::Vector) {
        (*self).evaluate_with_second_derivatives(t)
    }
    #[inline]
    fn derivative_n(&self, n: usize, t: f64) -> Self::Vector { (*self).derivative_n(n, t) }
    #[inline]
    fn derivatives(&self, n: usize, t: f64) -> CurveDerivatives<Self::Vector> {
        (*self).derivatives(n, t)
    }
    #[inline]
    fn parameter_range(&self) -> ParameterRange { (*self).parameter_range() }
    #[inline]
    fn period(&self) -> Option<f64> { (*self).period() }
}

impl<C: BoundedCurve> BoundedCurve for &C {
    #[inline]
    fn range_tuple(&self) -> (f64, f64) { (*self).range_tuple() }
    #[inline]
    fn front(&self) -> Self::Point { (*self).front() }
    #[inline]
    fn back(&self) -> Self::Point { (*self).back() }
    #[inline]
    fn certified_spatial_bounds(&self) -> Option<BoundingBox<Self::Point>> {
        (*self).certified_spatial_bounds()
    }
}

impl<C: ParametricCurve> ParametricCurve for Box<C> {
    type Point = C::Point;
    type Vector = C::Vector;
    fn affine_endpoints(&self) -> Option<[Self::Point; 2]> { (**self).affine_endpoints() }
    fn evaluate(&self, t: f64) -> Self::Point { (**self).evaluate(t) }
    #[inline]
    fn derivative(&self, t: f64) -> Self::Vector { (**self).derivative(t) }
    #[inline]
    fn derivative_2(&self, t: f64) -> Self::Vector { (**self).derivative_2(t) }
    #[inline]
    fn evaluate_with_first_derivative(&self, t: f64) -> (Self::Point, Self::Vector) {
        (**self).evaluate_with_first_derivative(t)
    }
    #[inline]
    fn evaluate_with_second_derivatives(
        &self,
        t: f64,
    ) -> (Self::Point, Self::Vector, Self::Vector) {
        (**self).evaluate_with_second_derivatives(t)
    }
    #[inline]
    fn derivative_n(&self, n: usize, t: f64) -> Self::Vector { (**self).derivative_n(n, t) }
    #[inline]
    fn derivatives(&self, n: usize, t: f64) -> CurveDerivatives<Self::Vector> {
        (**self).derivatives(n, t)
    }
    #[inline]
    fn parameter_range(&self) -> ParameterRange { (**self).parameter_range() }
    #[inline]
    fn period(&self) -> Option<f64> { (**self).period() }
}

impl<C: BoundedCurve> BoundedCurve for Box<C> {
    #[inline]
    fn range_tuple(&self) -> (f64, f64) { (**self).range_tuple() }
    #[inline]
    fn front(&self) -> Self::Point { (**self).front() }
    #[inline]
    fn back(&self) -> Self::Point { (**self).back() }
    #[inline]
    fn certified_spatial_bounds(&self) -> Option<BoundingBox<Self::Point>> {
        (**self).certified_spatial_bounds()
    }
}

impl<C: Cut> Cut for Box<C> {
    #[inline]
    fn cut(&mut self, t: f64) -> Self { Self::new((**self).cut(t)) }
}

/// 2D parametric curve
pub trait ParametricCurve2D: ParametricCurve<Point = Point2, Vector = Vector2> {}
impl<C: ParametricCurve<Point = Point2, Vector = Vector2>> ParametricCurve2D for C {}
/// 3D parametric curve
pub trait ParametricCurve3D: ParametricCurve<Point = Point3, Vector = Vector3> {}
impl<C: ParametricCurve<Point = Point3, Vector = Vector3>> ParametricCurve3D for C {}

/// Dividable curve
pub trait ParameterDivision1D {
    /// The curve is in the space of `Self::Point`.
    type Point;

    /// Tries to create the curve division without panicking on invalid tolerance.
    fn try_parameter_division(
        &self,
        range: (f64, f64),
        tol: f64,
    ) -> Option<(Vec<f64>, Vec<Self::Point>)> {
        (tol.is_finite() && tol > 0.0).then(|| self.parameter_division(range, tol))
    }

    /// Creates the curve division (parameters, corresponding points).
    ///
    /// # Panics
    ///
    /// `tol` must be finite and positive in the curve's coordinate system.
    fn parameter_division(&self, range: (f64, f64), tol: f64) -> (Vec<f64>, Vec<Self::Point>);
}

impl<C: ParameterDivision1D> ParameterDivision1D for &C {
    type Point = C::Point;

    fn try_parameter_division(
        &self,
        range: (f64, f64),
        tol: f64,
    ) -> Option<(Vec<f64>, Vec<Self::Point>)> {
        (*self).try_parameter_division(range, tol)
    }

    fn parameter_division(&self, range: (f64, f64), tol: f64) -> (Vec<f64>, Vec<Self::Point>) {
        (*self).parameter_division(range, tol)
    }
}

impl<C: ParameterDivision1D> ParameterDivision1D for Box<C> {
    type Point = C::Point;

    fn try_parameter_division(
        &self,
        range: (f64, f64),
        tol: f64,
    ) -> Option<(Vec<f64>, Vec<Self::Point>)> {
        (**self).try_parameter_division(range, tol)
    }

    fn parameter_division(&self, range: (f64, f64), tol: f64) -> (Vec<f64>, Vec<Self::Point>) {
        (**self).parameter_division(range, tol)
    }
}

/// Face-local 2D trim of a 3D curve on a given surface.
///
/// Implementations may derive this polyline by sampled projection. Code that
/// requires proof-bearing trim geometry must use [`ExactParameterBoundary2D`]
/// instead.
pub trait ParameterBoundary2D<S> {
    /// Returns a boundary polyline in the parameter domain of `surface`.
    ///
    /// Returns `None` when no usable boundary can be derived on `surface`.
    fn parameter_boundary_2d(&self, _surface: &S, _tolerance: f64) -> Option<Vec<Point2>> { None }
}

/// Exact face-local trim of a 3D curve on a given surface.
pub trait ExactParameterBoundary2D<S> {
    /// The exact face-local boundary curve type carried by `self`.
    ///
    /// This is a curve-on-surface object in 3D, not a raw UV primitive.
    type BoundaryCurve: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Cut
        + Clone
        + Invertible;

    /// Returns the exact boundary curve in the parameter domain of `surface`.
    ///
    /// Returns `None` when `self` does not carry an exact trim on `surface`.
    fn exact_parameter_boundary_2d(&self, _surface: &S) -> Option<Self::BoundaryCurve> { None }
}

/// Builds a face-local boundary curve from sampled parameter-space points.
pub trait BoundaryCurveFromSamples<S>: Sized {
    /// Creates a boundary curve on `surface` from sampled [`Point2`] values.
    ///
    /// Returns `None` when the sample set is not usable for this boundary
    /// curve representation.
    fn boundary_curve_from_samples(surface: &S, points: Vec<Point2>) -> Option<Self>;
}

impl<C, S> ParameterBoundary2D<S> for &C
where C: ParameterBoundary2D<S>
{
    fn parameter_boundary_2d(&self, surface: &S, tolerance: f64) -> Option<Vec<Point2>> {
        (*self).parameter_boundary_2d(surface, tolerance)
    }
}

impl<C, S> ParameterBoundary2D<S> for Box<C>
where C: ParameterBoundary2D<S>
{
    fn parameter_boundary_2d(&self, surface: &S, tolerance: f64) -> Option<Vec<Point2>> {
        (**self).parameter_boundary_2d(surface, tolerance)
    }
}

impl<C, S> ExactParameterBoundary2D<S> for &C
where C: ExactParameterBoundary2D<S>
{
    type BoundaryCurve = C::BoundaryCurve;

    fn exact_parameter_boundary_2d(&self, surface: &S) -> Option<Self::BoundaryCurve> {
        (*self).exact_parameter_boundary_2d(surface)
    }
}

impl<C, S> ExactParameterBoundary2D<S> for Box<C>
where C: ExactParameterBoundary2D<S>
{
    type BoundaryCurve = C::BoundaryCurve;

    fn exact_parameter_boundary_2d(&self, surface: &S) -> Option<Self::BoundaryCurve> {
        (**self).exact_parameter_boundary_2d(surface)
    }
}

impl<C, S> BoundaryCurveFromSamples<S> for Box<C>
where C: BoundaryCurveFromSamples<S>
{
    fn boundary_curve_from_samples(surface: &S, points: Vec<Point2>) -> Option<Self> {
        C::boundary_curve_from_samples(surface, points).map(Self::new)
    }
}

/// parameter range move by affine transformation
pub trait ParameterTransform: BoundedCurve {
    /// parameter range move by affine transformation
    /// # Panics
    /// Panic occurs if `scalar` is not positive.
    fn parameter_transform(&mut self, scalar: f64, r#move: f64) -> &mut Self;
    /// parameter range move by affine transformation
    /// # Examples
    /// ```ignore
    /// let curve0 = ... // implemented ParameterTransform
    /// assert_eq!(curve0.range_tuple(), (0.0, 1.0));
    /// let curve1 = curve0.parameter_transformed(1.0, 2.0);
    /// assert_eq!(curve1.evaluate(0.5), curve0.evaluate(2.5));
    /// ```
    #[must_use = "This operation returns a new transformed value; it does not replace the original."]
    fn parameter_transformed(&self, scalar: f64, r#move: f64) -> Self {
        let mut curve = self.clone();
        curve.parameter_transform(scalar, r#move);
        curve
    }
    /// Makes the parameter range `(0.0, 1.0)`.
    fn parameter_normalization(&mut self) -> &mut Self {
        let (t0, t1) = self.range_tuple();
        let a = 1.0 / (t1 - t0);
        let b = -t0 * a;
        self.parameter_transform(a, b)
    }
}

impl<C: ParameterTransform> ParameterTransform for Box<C> {
    #[inline]
    fn parameter_transform(&mut self, scalar: f64, r#move: f64) -> &mut Self {
        (**self).parameter_transform(scalar, r#move);
        self
    }
    #[inline]
    fn parameter_transformed(&self, scalar: f64, r#move: f64) -> Self {
        Self::new((**self).parameter_transformed(scalar, r#move))
    }
    #[inline]
    fn parameter_normalization(&mut self) -> &mut Self {
        (**self).parameter_normalization();
        self
    }
}

/// Concats two curves
pub trait Concat<Rhs: BoundedCurve<Point = Self::Point, Vector = Self::Vector>>:
    BoundedCurve
where Self::Point: Debug {
    /// The result of concat two curves
    type Output: BoundedCurve<Point = Self::Point, Vector = Self::Vector>;
    /// Tries to concatenate two curves.
    ///
    /// # Errors
    ///
    /// Returns [`ConcatError`] when either curve is empty, their parameter ranges do not meet,
    /// or their endpoint positions do not match.
    fn try_concat(&self, rhs: &Rhs) -> Result<Self::Output, ConcatError<Self::Point>>;
}

impl<Rhs, C> Concat<Rhs> for Box<C>
where
    Rhs: BoundedCurve<Point = C::Point, Vector = C::Vector>,
    C: Concat<Rhs>,
    C::Point: Debug,
{
    type Output = C::Output;
    fn try_concat(&self, rhs: &Rhs) -> Result<Self::Output, ConcatError<C::Point>> {
        (**self).try_concat(rhs)
    }
}

/// Error for concat curves
#[derive(Clone, Copy, PartialEq, Debug, Error)]
pub enum ConcatError<Point> {
    /// Failed to concatenate because one curve has no control points.
    #[error("Cannot concatenate a curve with no control points.")]
    EmptyControlPoints,
    /// Failed to concat curves since the end parameter of the first curve is different form the start parameter of the second curve.
    #[error(
        "The end parameter {0} of the first curve is different from the start parameter {1} of the second curve."
    )]
    DisconnectedParameters(f64, f64),
    /// Failed to concat curves since the end point of the first curve is different from the start point of the second curve.
    #[error(
        "The end point {0:?} of the first curve is different from the start point {1:?} of the second curve."
    )]
    DisconnectedPoints(Point, Point),
}

impl<T: Debug> ConcatError<T> {
    /// into the
    #[inline]
    pub fn point_map<U: Debug, F>(self, f: F) -> ConcatError<U>
    where F: Fn(T) -> U {
        match self {
            Self::EmptyControlPoints => ConcatError::EmptyControlPoints,
            Self::DisconnectedParameters(a, b) => ConcatError::DisconnectedParameters(a, b),
            Self::DisconnectedPoints(p, q) => ConcatError::DisconnectedPoints(f(p), f(q)),
        }
    }
}

/// Curve for the recursive concatting.
#[derive(Clone, Debug)]
pub enum CurveCollector<C> {
    /// the empty curve
    Singleton,
    /// a non-empty curve
    Curve(C),
}

impl<C> CurveCollector<C> {
    /// Concatenates a curve onto this collector.
    ///
    /// # Errors
    ///
    /// Returns [`ConcatError`] if an existing collected curve cannot be joined to `curve`.
    #[inline]
    pub fn try_concat<Rhs>(&mut self, curve: &Rhs) -> Result<&mut Self, ConcatError<C::Point>>
    where
        C: Concat<Rhs, Output = C>,
        C::Point: Debug,
        Rhs: BoundedCurve<Point = C::Point, Vector = C::Vector> + Into<C>, {
        match self {
            Self::Singleton => {
                *self = Self::Curve(curve.clone().into());
            }
            Self::Curve(curve0) => {
                *curve0 = curve0.try_concat(curve)?;
            }
        }
        Ok(self)
    }
    /// Whether `self` is the singleton or not.
    #[inline]
    pub const fn is_singleton(&self) -> bool {
        match self {
            Self::Singleton => true,
            Self::Curve(_) => false,
        }
    }
    /// Returns the collected curve, or `None` when no curve was added.
    #[inline]
    pub fn into_curve(self) -> Option<C> {
        match self {
            Self::Curve(curve) => Some(curve),
            Self::Singleton => None,
        }
    }
}

impl<C> From<CurveCollector<C>> for Option<C> {
    #[inline]
    fn from(collector: CurveCollector<C>) -> Self {
        match collector {
            CurveCollector::Singleton => None,
            CurveCollector::Curve(curve) => Some(curve),
        }
    }
}

/// Cuts one curve into two curves.
pub trait Cut: BoundedCurve {
    /// Cuts one curve into two curves. Assigns the former curve to `self` and returns the later curve.
    #[must_use = "The other segment of the cut is returned separately from the mutated original."]
    fn cut(&mut self, t: f64) -> Self;
}

/// Aligns endpoint evaluation hints with resolved 3D vertices.
pub trait SnapCurveEndpoints {
    /// Updates endpoint-specific state to match resolved vertices.
    fn snap_endpoints(&mut self, _front: Point3, _back: Point3) {}
}

impl<C: SnapCurveEndpoints> SnapCurveEndpoints for Box<C> {
    fn snap_endpoints(&mut self, front: Point3, back: Point3) {
        (**self).snap_endpoints(front, back);
    }
}

/// Deterministic generator for the exported `*_random_test` helpers.
///
/// These helpers are called from three test files across two crates, and they
/// drew from the GLOBAL generator: every run explored a different sample, so a
/// failure was a coin flip that no diff explained and no proptest seed could
/// reproduce -- the randomness lives here, not in the caller's generated input.
/// Seeding fixes the sample. The trial counts and the geometry exercised are
/// unchanged; only the verdict became reproducible.
///
/// Changing the seed re-rolls what these helpers cover, in every caller at once.
fn trial_rng() -> StdRng { StdRng::seed_from_u64(0x4355_5256_455F_524E) }

/// positive test implementation for `ParameterTransform` by random transformation
pub fn parameter_transform_random_test<C>(curve: &C, trials: usize)
where
    C: ParameterTransform,
    C::Point: Debug + Tolerance,
    C::Vector: Debug + Tolerance + std::ops::Mul<f64, Output = C::Vector>, {
    let mut rng = trial_rng();
    (0..trials).for_each(|_| exec_parameter_transform_random_test(curve, &mut rng));
}

fn exec_parameter_transform_random_test<C>(curve: &C, rng: &mut StdRng)
where
    C: ParameterTransform,
    C::Point: Debug + Tolerance,
    C::Vector: Debug + Tolerance + std::ops::Mul<f64, Output = C::Vector>, {
    let a = rng.random::<f64>() + 0.5;
    let b = rng.random::<f64>() * 2.0;
    let transformed = curve.parameter_transformed(a, b);

    let (t0, t1) = curve.range_tuple();
    assert_near!(transformed.range_tuple().0, f64::mul_add(t0, a, b));
    assert_near!(transformed.range_tuple().1, f64::mul_add(t1, a, b));
    let p = rng.random::<f64>();
    let t = f64::mul_add(p, t1, (1.0 - p) * t0);
    assert_near!(
        transformed.evaluate(f64::mul_add(t, a, b)),
        curve.evaluate(t)
    );
    assert_near!(
        transformed.derivative(f64::mul_add(t, a, b)) * a,
        curve.derivative(t)
    );
    assert_near!(
        transformed.derivative_2(f64::mul_add(t, a, b)) * a * a,
        curve.derivative_2(t)
    );
    assert_near!(transformed.front(), curve.front());
    assert_near!(transformed.back(), curve.back());
}

/// Positive test implementation for [`Concat`].
///
/// # Errors
///
/// Returns [`ConcatError`] if the supplied curves cannot be concatenated.
pub fn concat_random_test<C0, C1>(
    curve0: &C0,
    curve1: &C1,
    trials: usize,
) -> Result<(), ConcatError<C0::Point>>
where
    C0: Concat<C1>,
    C0::Point: Debug + Tolerance,
    C0::Vector: Debug + Tolerance,
    C0::Output: BoundedCurve<Point = C0::Point, Vector = C0::Vector> + Debug,
    C1: BoundedCurve<Point = C0::Point, Vector = C0::Vector>,
{
    let mut rng = trial_rng();
    for _ in 0..trials {
        exec_concat_random_test(curve0, curve1, &mut rng)?;
    }
    Ok(())
}

fn exec_concat_random_test<C0, C1>(
    curve0: &C0,
    curve1: &C1,
    rng: &mut StdRng,
) -> Result<(), ConcatError<C0::Point>>
where
    C0: Concat<C1>,
    C0::Point: Debug + Tolerance,
    C0::Vector: Debug + Tolerance,
    C0::Output: BoundedCurve<Point = C0::Point, Vector = C0::Vector> + Debug,
    C1: BoundedCurve<Point = C0::Point, Vector = C0::Vector>,
{
    let concatted = curve0.try_concat(curve1)?;
    let (t0, t1) = curve0.range_tuple();
    let (_, t2) = curve1.range_tuple();
    assert_near!(concatted.range_tuple().0, t0);
    assert_near!(concatted.range_tuple().1, t2);

    let p = rng.random::<f64>();
    let t = f64::mul_add(t1, p, t0 * (1.0 - p));
    assert_near!(concatted.evaluate(t), curve0.evaluate(t));
    assert_near!(concatted.derivative(t), curve0.derivative(t));
    assert_near!(concatted.derivative_2(t), curve0.derivative_2(t));
    assert_near!(concatted.front(), curve0.front());

    let p = rng.random::<f64>();
    let t = f64::mul_add(t2, p, t1 * (1.0 - p));
    assert_near!(concatted.evaluate(t), curve1.evaluate(t));
    assert_near!(concatted.derivative(t), curve1.derivative(t));
    assert_near!(concatted.derivative_2(t), curve1.derivative_2(t));
    assert_near!(concatted.back(), curve1.back());
    Ok(())
}

/// positive test implementation for `Cut` by random transformation
pub fn cut_random_test<C>(curve: &C, trials: usize)
where
    C: Cut,
    C::Point: Debug + Tolerance,
    C::Vector: Debug + Tolerance, {
    let mut rng = trial_rng();
    (0..trials).for_each(|_| exec_cut_random_test(curve, &mut rng));
}

fn exec_cut_random_test<C>(curve: &C, rng: &mut StdRng)
where
    C: Cut,
    C::Point: Debug + Tolerance,
    C::Vector: Debug + Tolerance, {
    let mut part0 = curve.clone();
    let (t0, t1) = curve.range_tuple();
    let p = rng.random::<f64>();
    let t = f64::mul_add(t1, p, t0 * (1.0 - p));
    let part1 = part0.cut(t);
    assert_near!(part0.range_tuple().0, t0);
    assert_near!(part0.range_tuple().1, t);
    assert_near!(part1.range_tuple().0, t);
    assert_near!(part1.range_tuple().1, t1);

    let p = rng.random::<f64>();
    let s = f64::mul_add(t, p, t0 * (1.0 - p));
    assert_near!(part0.evaluate(s), curve.evaluate(s));
    assert_near!(part0.front(), curve.front());
    assert_near!(part0.back(), curve.evaluate(t));

    let p = rng.random::<f64>();
    let s = f64::mul_add(t1, p, t * (1.0 - p));
    assert_near!(part1.evaluate(s), curve.evaluate(s));
    assert_near!(part1.front(), curve.evaluate(t));
    assert_near!(part1.back(), curve.back());
}
