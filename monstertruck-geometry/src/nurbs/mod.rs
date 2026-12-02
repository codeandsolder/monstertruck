//! NURBS (Non-Uniform Rational B-Spline) curves and surfaces.
//!
//! A B-spline is a piecewise polynomial curve or surface defined by:
//! - **Degree** -- polynomial order (1 = linear, 2 = quadratic, 3 = cubic).
//! - **Control points** -- define the shape; the curve is attracted toward them
//!   but generally does not pass through them (except at endpoints of clamped knot vectors).
//! - **Knot vector** -- a non-decreasing sequence of parameter values that determines
//!   where each polynomial piece begins and ends. Knot count = control points + degree + 1.
//!
//! A NURBS curve is a rational B-spline: each control point carries a **weight**,
//! allowing exact representation of conics (circles, ellipses). When all weights are
//! equal the curve reduces to a non-rational B-spline.

use crate::{
    Bound, Bounded, Debug, Deserialize, INCLUDE_CURVE_TRIALS, PRESEARCH_DIVISION, Serialize,
    errors, prelude::*,
};
use monstertruck_core::cgmath64::control_point::ControlPoint;
use smallvec::SmallVec;

/// A non-decreasing sequence of parameter values defining the piecewise structure of a B-spline.
///
/// The knot vector length is always `control_points.len() + degree + 1`.
/// Repeated (multiple) knots reduce continuity at that parameter value;
/// a knot with multiplicity equal to degree creates a C⁰ joint.
#[derive(Clone, PartialEq, Debug, Default, Serialize)]
pub struct KnotVector(Vec<f64>);

/// Active window of non-zero B-spline basis-function values evaluated at a parameter.
///
/// Built by [`KnotVector::bspline_basis_functions`] and
/// [`KnotVector::try_bspline_basis_functions`]. The full basis-function
/// vector has length [`total_length`](Self::total_length) and is almost all
/// zeros; only the `degree + 1` consecutive entries starting at
/// [`start_index`](Self::start_index) are potentially non-zero.
///
/// Storing only the active window avoids the per-evaluation allocation of a
/// mostly-zero `Vec<f64>` and the redundant zip-with-zero work during
/// [`BsplineCurve`] and [`BsplineSurface`] evaluation.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct BasisWindow {
    start: usize,
    values: SmallVec<[f64; 32]>,
    total_length: usize,
}

impl BasisWindow {
    /// Index of the first basis function whose value is stored.
    ///
    /// The basis functions in the index range
    /// `start_index() .. start_index() + len()` may be non-zero; all others
    /// are exactly zero.
    #[inline]
    #[must_use = "The computed start index quantity is reported through this return value."]
    pub const fn start_index(&self) -> usize { self.start }

    /// Number of basis functions whose values are stored.
    ///
    /// Equals `degree + 1` for a non-degenerate evaluation; equals `0` for
    /// the empty window produced when `degree < der_rank`.
    #[inline]
    #[must_use = "The computed len quantity is reported through this return value."]
    pub fn len(&self) -> usize { self.values.len() }

    /// True when the window stores no values.
    #[inline]
    #[must_use = "The boolean result of `is_empty` must be observed to use the predicate."]
    pub fn is_empty(&self) -> bool { self.values.is_empty() }

    /// Stored basis-function values, ordered by ascending basis-function index.
    #[inline]
    #[must_use = "The values accessor exposes its value only through the returned reference."]
    pub fn values(&self) -> &[f64] { &self.values }

    /// Total length of the (sparse) basis-function vector this window was extracted from.
    ///
    /// Equal to the number of control points along the corresponding axis.
    #[inline]
    #[must_use = "The computed total length quantity is reported through this return value."]
    pub const fn total_length(&self) -> usize { self.total_length }

    /// Reconstructs the full basis-function vector with zeros outside the window.
    ///
    /// Intended for tests, debugging, and the few legacy code paths that
    /// still want the dense layout; production curve and surface evaluation
    /// should consume [`start_index`](Self::start_index) and
    /// [`values`](Self::values) directly.
    #[must_use = "The converted representation is returned; ignoring it discards the conversion."]
    pub fn to_full_values(&self) -> Vec<f64> {
        let mut full = vec![0.0; self.total_length];
        full[self.start..self.start + self.values.len()].copy_from_slice(&self.values);
        full
    }

    /// Builds a window from a precomputed `start` and `values` slice.
    #[inline]
    pub(crate) const fn new(
        start: usize,
        values: SmallVec<[f64; 32]>,
        total_length: usize,
    ) -> Self {
        Self {
            start,
            values,
            total_length,
        }
    }

    /// Builds an empty window for the degenerate case where every basis
    /// function evaluates to zero (e.g. `degree < der_rank`).
    #[inline]
    pub(crate) fn empty(total_length: usize) -> Self {
        Self {
            start: 0,
            values: SmallVec::new(),
            total_length,
        }
    }
}

impl AsRef<[f64]> for BasisWindow {
    #[inline]
    fn as_ref(&self) -> &[f64] { &self.values }
}

/// B-spline curve
/// # Examples
/// ```
/// use monstertruck_geometry::prelude::*;
///
/// // the knot vector
/// let knot_vec = KnotVector::from(
///     vec![0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0]
/// );
///
/// // sign up the control points in the vector of all points
/// let control_points = vec![ // the vector of the indices of control points
///     Vector4::new(0.0, -2.0, 0.0, 2.0),
///     Vector4::new(1.0, -1.0, 0.0, 1.0),
///     Vector4::new(1.0, 0.0, 0.0, 1.0),
///     Vector4::new(1.0, 1.0, 0.0, 1.0),
///     Vector4::new(0.0, 2.0, 0.0, 2.0),
///     Vector4::new(-1.0, 1.0, 0.0, 1.0),
///     Vector4::new(-1.0, 0.0, 0.0, 1.0),
///     Vector4::new(-1.0, -1.0, 0.0, 1.0),
///     Vector4::new(0.0, -2.0, 0.0, 2.0),
/// ];
///
/// // construct the B-spline curve
/// let bspline = BsplineCurve::new_unchecked(knot_vec, control_points);
///
/// // This B-spline curve is a nurbs representation of the unit circle.
/// const N : usize = 100; // sample size in test
/// for i in 0..N {
///     let t = 1.0 / (N as f64) * (i as f64);
///     let v = bspline.evaluate(t); // We can use the instances as a function.
///     let c = (v[0] / v[3]).powi(2) + (v[1] / v[3]).powi(2);
///     assert_near2!(c, 1.0);
/// }
/// ```
#[derive(Clone, PartialEq, Debug, Serialize, SelfSameGeometry)]
pub struct BsplineCurve<P> {
    knot_vec: KnotVector,   // the knot vector
    control_points: Vec<P>, // the indices of control points
}

/// B-spline surface
/// # Examples
/// ```
/// use monstertruck_geometry::prelude::*;
/// const N : usize = 100; // sample size in test
///
/// // the knot vectors
/// let knot_vec0 = KnotVector::bezier_knot(3);
/// let knot_vec1 = KnotVector::from(
///     vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0]
/// );
/// let knot_vecs = (knot_vec0, knot_vec1);
///
/// // the control points
/// let mut v = vec![vec![Vector4::zero(); 7]; 4];
/// v[0][0] = Vector4::new(0.0, 0.0, 1.0, 1.0);
/// v[0][1] = &v[0][0] / 3.0;
/// v[0][2] = v[0][1].clone();
/// v[0][3] = v[0][0].clone();
/// v[0][4] = v[0][1].clone();
/// v[0][5] = v[0][1].clone();
/// v[0][6] = v[0][0].clone();
/// v[1][0] = Vector4::new(2.0, 0.0, 1.0, 1.0) / 3.0;
/// v[1][1] = Vector4::new(2.0, 4.0, 1.0, 1.0) / 9.0;
/// v[1][2] = Vector4::new(-2.0, 4.0, 1.0, 1.0) / 9.0;
/// v[1][3] = Vector4::new(-2.0, 0.0, 1.0, 1.0) / 3.0;
/// v[1][4] = Vector4::new(-2.0, -4.0, 1.0, 1.0) / 9.0;
/// v[1][5] = Vector4::new(2.0, -4.0, 1.0, 1.0) / 9.0;
/// v[1][6] = Vector4::new(2.0, 0.0, 1.0, 1.0) / 3.0;
/// v[2][0] = Vector4::new(2.0, 0.0, -1.0, 1.0) / 3.0;
/// v[2][1] = Vector4::new(2.0, 4.0, -1.0, 1.0) / 9.0;
/// v[2][2] = Vector4::new(-2.0, 4.0, -1.0, 1.0) / 9.0;
/// v[2][3] = Vector4::new(-2.0, 0.0, -1.0, 1.0) / 3.0;
/// v[2][4] = Vector4::new(-2.0, -4.0, -1.0, 1.0) / 9.0;
/// v[2][5] = Vector4::new(2.0, -4.0, -1.0, 1.0) / 9.0;
/// v[2][6] = Vector4::new(2.0, 0.0, -1.0, 1.0) / 3.0;
/// v[3][0] = Vector4::new(0.0, 0.0, -1.0, 1.0);
/// v[3][1] = &v[3][0] / 3.0;
/// v[3][2] = v[3][1].clone();
/// v[3][3] = v[3][0].clone();
/// v[3][4] = v[3][1].clone();
/// v[3][5] = v[3][1].clone();
/// v[3][6] = v[3][0].clone();
///
/// // cunstruct the B-spline curve
/// let bspline = BsplineSurface::new_unchecked(knot_vecs, v);
///
/// // This B-spline curve is a nurbs representation of the unit sphere.
/// for i in 0..N {
///     for j in 0..N {
///         let u = 1.0 / (N as f64) * (i as f64);
///         let v = 1.0 / (N as f64) * (j as f64);
///         let v = bspline.evaluate(u, v); // We can use the instances as a function.
///         let c = (v[0] / v[3]).powi(2) + (v[1] / v[3]).powi(2) + (v[2] / v[3]).powi(2);
///         assert_near2!(c, 1.0);
///     }
/// }
/// ```
#[derive(Clone, PartialEq, Debug, Serialize, SelfSameGeometry)]
pub struct BsplineSurface<P> {
    knot_vecs: (KnotVector, KnotVector),
    control_points: Vec<Vec<P>>,
}

/// Rational B-spline curve -- a B-spline with weighted control points.
///
/// The generic parameter `V` is typically `Vector4`: the first three components
/// are `w·x, w·y, w·z` and the fourth is the weight `w`. This homogeneous
/// representation allows exact circles, ellipses, and other conics.
#[derive(Clone, PartialEq, Debug, Serialize, Deserialize, SelfSameGeometry)]
pub struct NurbsCurve<V>(BsplineCurve<V>);

/// Rational B-spline surface -- a tensor-product B-spline with weighted control points.
///
/// The generic parameter `V` is typically `Vector4` (homogeneous coordinates).
#[derive(Clone, PartialEq, Debug, Serialize, Deserialize, SelfSameGeometry)]
pub struct NurbsSurface<V>(BsplineSurface<V>);

/// Basis conversion utilities for importing non-B-spline representations.
pub mod basis;

/// Compatibility normalization for collections of curves and surfaces.
pub mod compat;

/// Fairing and reparameterization utilities for curves.
pub mod fair;

/// Curve and surface offset operations.
pub mod offset;

/// Resolve a one-dimensional curve search hint into a Newton seed.
///
/// A supplied parameter must bypass sampling; a bounded search range only
/// samples that range; an absent hint samples the curve's natural domain.
/// Both exact and nearest searches intentionally use the same presearch.
#[inline]
fn resolve_curve_search_hint<C, H>(curve: &C, point: C::Point, hint: H) -> f64
where
    C: BoundedCurve,
    C::Point: MetricSpace<Metric = f64> + Copy,
    H: Into<monstertruck_traits::SearchParameterHint1D>, {
    use monstertruck_traits::SearchParameterHint1D;

    match hint.into() {
        SearchParameterHint1D::Parameter(parameter) => parameter,
        SearchParameterHint1D::Range(start, end) => {
            algo::curve::presearch(curve, point, (start, end), PRESEARCH_DIVISION)
        }
        SearchParameterHint1D::None => {
            algo::curve::presearch(curve, point, curve.range_tuple(), PRESEARCH_DIVISION)
        }
    }
}

/// Apply a selected exact or nearest-point solver after resolving its
/// seed. Keeping the presearch/dispatch pair together avoids divergence
/// between search traits and between polynomial and rational splines.
#[inline]
fn search_curve_with_hint<C, H>(
    curve: &C,
    point: C::Point,
    hint: H,
    trials: usize,
    solver: fn(&C, C::Point, f64, usize) -> Option<f64>,
) -> Option<f64>
where
    C: BoundedCurve,
    C::Point: MetricSpace<Metric = f64> + Copy,
    H: Into<monstertruck_traits::SearchParameterHint1D>,
{
    let seed = resolve_curve_search_hint(curve, point, hint);
    solver(curve, point, seed, trials)
}

#[cfg(test)]
mod search_hint_tests;

mod bspline_curve;
mod bspline_surface;
/// Full-boundary continuity capability inspection.
mod continuity;
mod curve_inclusion;
pub(crate) mod iso_boundary;
mod knot_vector;
mod nurbs_curve;
mod nurbs_surface;
mod presearch_grid;
mod presearch_trace;
mod seed_index;

#[doc(hidden)]
#[inline]
#[must_use = "The computed inv or zero quantity is reported through this return value."]
pub const fn inv_or_zero(delta: f64) -> f64 { if delta == 0.0 { 0.0 } else { 1.0 / delta } }

mod gaussian_elimination {
    use super::ControlPoint;
    use monstertruck_core::cgmath64::cgmath::BaseFloat;

    /// Solve a square augmented system using Gaussian elimination with partial
    /// pivoting, overwriting the appended right-hand sides with the solutions.
    /// Singular systems and malformed/nonfinite input return None.
    /// No absolute pivot cutoff is imposed: a small but nonzero pivot can be
    /// valid for a well-scaled equation with small coefficients.
    fn solve_augmented<S: BaseFloat>(matrix: &mut [Vec<S>]) -> Option<()> {
        let size = matrix.len();
        let width = matrix.first()?.len();
        if width <= size
            || matrix
                .iter()
                .any(|row| row.len() != width || row.iter().any(|value| !value.is_finite()))
        {
            return None;
        }

        for column in 0..size {
            let pivot = select_pivot(matrix, column)?;
            matrix.swap(column, pivot);
            let (processed, remaining) = matrix.split_at_mut(column + 1);
            let pivot_row = &processed[column];
            let diagonal = pivot_row[column];
            for row in remaining {
                if row[column].is_zero() {
                    continue;
                }
                let factor = row[column] / diagonal;
                row[column] = S::zero();
                for (target, &source) in row[column + 1..].iter_mut().zip(&pivot_row[column + 1..])
                {
                    *target = (-factor).mul_add(source, *target);
                    if !target.is_finite() {
                        return None;
                    }
                }
            }
        }

        back_substitute(matrix)
    }

    fn select_pivot<S: BaseFloat>(matrix: &[Vec<S>], column: usize) -> Option<usize> {
        let mut pivot = column;
        let mut magnitude = matrix[column][column].abs();
        for (index, row) in matrix.iter().enumerate().skip(column + 1) {
            let candidate = row[column].abs();
            if candidate > magnitude {
                pivot = index;
                magnitude = candidate;
            }
        }
        (magnitude.is_finite() && !magnitude.is_zero()).then_some(pivot)
    }

    /// Share the coefficient elimination across all control-point coordinates.
    pub fn solve_control_points<P: ControlPoint<f64>>(mut matrix: Vec<Vec<f64>>) -> Option<Vec<P>> {
        let size = matrix.len();
        if matrix.first()?.len().checked_sub(size)? != P::DIM {
            return None;
        }
        solve_augmented(&mut matrix)?;
        Some(
            matrix
                .into_iter()
                .map(|row| {
                    let mut point = P::origin();
                    for (coordinate, &value) in row[size..].iter().enumerate() {
                        point[coordinate] = value;
                    }
                    point
                })
                .collect(),
        )
    }

    fn back_substitute<S: BaseFloat>(matrix: &mut [Vec<S>]) -> Option<()> {
        let size = matrix.len();
        for index in (0..size).rev() {
            let (remaining, solved) = matrix.split_at_mut(index + 1);
            let (coefficients, rhs) = remaining[index].split_at_mut(size);
            for (coordinate, value) in rhs.iter_mut().enumerate() {
                let mut residual = *value;
                for (&coefficient, solved_row) in
                    coefficients[index + 1..].iter().zip(solved.iter()).rev()
                {
                    residual = (-coefficient).mul_add(solved_row[size + coordinate], residual);
                }
                let solution = residual / coefficients[index];
                if !solution.is_finite() {
                    return None;
                }
                *value = solution;
            }
        }
        Some(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn pivoting_solves_reordered_and_small_coefficient_systems() {
            for mut matrix in [
                [vec![0.0, 2.0, 6.0], vec![1.0, 1.0, 5.0]],
                [vec![1.0e-20, 2.0, 6.0], vec![1.0, 1.0, 5.0]],
                [vec![1.0e-20, 0.0, 2.0e-20], vec![0.0, 1.0e-20, 3.0e-20]],
            ] {
                solve_augmented(&mut matrix).unwrap();
                assert!((matrix[0][2] - 2.0_f64).abs() < 1e-12);
                assert!((matrix[1][2] - 3.0_f64).abs() < 1e-12);
            }
        }

        #[test]
        fn shared_pivots_solve_independent_coordinates() {
            let mut matrix = [
                vec![0.0, 2.0, 6.0, -4.0, 8.0],
                vec![1.0, 1.0, 5.0, -1.0, 3.0],
            ];
            solve_augmented(&mut matrix).unwrap();
            assert_eq!(matrix[0][2..], [2.0, 1.0, -1.0]);
            assert_eq!(matrix[1][2..], [3.0, -2.0, 4.0]);
        }

        #[test]
        fn rejects_malformed_singular_and_nonfinite_systems() {
            for mut matrix in [
                vec![],
                vec![vec![]],
                vec![vec![1.0, 2.0, 3.0], vec![4.0, 5.0]],
                vec![vec![1.0, 2.0, 3.0], vec![2.0, 4.0, 6.0]],
                vec![vec![f64::NAN, 1.0]],
                vec![vec![1.0, f64::INFINITY]],
                vec![vec![1.0, 2.0, f64::NAN]],
                vec![vec![1.0e-300, 1.0e300]],
            ] {
                assert!(solve_augmented(&mut matrix).is_none());
            }
        }
    }
}

#[cfg(test)]
mod basis_window_tests;
