use super::{BasisValues, BasisWindow, Deserialize, KnotVector, Result, Tolerance, inv_or_zero};
use crate::errors::Error;
use std::slice::SliceIndex;
use std::vec::Vec;

/// The ordinary recurrence uses reciprocal multiplication. A subnormal
/// nonzero interval can have an overflowing reciprocal even though its
/// dimensionless basis weight is perfectly representable.
#[inline]
fn basis_weight(numerator: f64, interval: f64) -> f64 {
    if interval == 0.0 {
        return 0.0;
    }
    let reciprocal = inv_or_zero(interval);
    if reciprocal.is_finite() {
        reciprocal * numerator
    } else {
        numerator / interval
    }
}

impl KnotVector {
    /// empty constructor
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub const fn new() -> Self { Self(Vec::new()) }

    /// Returns the length of range.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::*;
    /// let knot_vec = KnotVector::from(vec![0.0, 6.0]);
    /// assert_eq!(knot_vec.range_length(), 6.0);
    /// ```
    #[inline]
    #[must_use = "Ignoring this result discards the length of range."]
    pub fn range_length(&self) -> f64 {
        if self.is_empty() {
            0.0
        } else {
            self[self.len() - 1] - self[0]
        }
    }

    fn validate_sorted_values(values: &[f64]) -> Result<()> {
        if values.iter().any(|value| !value.is_finite()) {
            return Err(Error::NonFiniteKnotDomain);
        }
        if values.windows(2).any(|pair| pair[0] > pair[1]) {
            return Err(Error::NotSortedVector);
        }
        Ok(())
    }

    /// Validate the domain once before an unchecked evaluation or fit.
    pub(super) fn validate_domain(&self) -> Result<f64> {
        Self::validate_sorted_values(self)?;
        let range = self.range_length();
        if !range.is_finite() {
            return Err(Error::NonFiniteKnotDomain);
        }
        if range <= 0.0 {
            return Err(Error::ZeroRange);
        }
        Ok(range)
    }

    pub(super) fn validated_basis_count(&self, degree: usize) -> Result<usize> {
        self.validate_domain()?;
        self.len()
            .checked_sub(degree)
            .and_then(|count| count.checked_sub(1))
            .filter(|&count| count > 0)
            .ok_or(Error::TooLargeDegree(self.len(), degree))
    }

    /// Returns whether two knot vectors have the same range.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::*;
    /// let knot_vec0 = KnotVector::new(); // empty knot vector
    /// let knot_vec1 = KnotVector::from(vec![0.0, 0.0, 1.0, 1.0]);
    /// let knot_vec2 = KnotVector::from(vec![0.0, 0.5, 1.0]);
    /// let knot_vec3 = KnotVector::from(vec![0.0, 0.0, 2.0, 2.0]);
    /// assert!(knot_vec0.same_range(&KnotVector::new())); // both empty knot vector
    /// assert!(!knot_vec0.same_range(&knot_vec1));
    /// assert!(knot_vec1.same_range(&knot_vec2)); // the range of both knot vector is [0, 1].
    /// assert!(!knot_vec1.same_range(&knot_vec3));
    /// ```
    #[inline]
    #[must_use = "The returned boolean reports whether two knot vectors have the same range."]
    pub fn same_range(&self, other: &Self) -> bool {
        match (self.is_empty(), other.is_empty()) {
            (false, false) => {
                self[0].near(&other[0]) && self.range_length().near(&other.range_length())
            }
            (true, true) => true,
            _ => false,
        }
    }

    /// Removes one item.
    #[inline]
    pub fn remove(&mut self, idx: usize) -> f64 { self.0.remove(idx) }

    /// Returns the maximum index `i` of `self[i] <= x`
    /// Return `None` if `x < self[0] or self.len() == 0`.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec = KnotVector::from(vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]);
    /// let idx = knot_vec.floor(1.5).unwrap();
    /// assert_eq!(idx, 2);
    /// ```
    #[inline]
    #[must_use = "Ignoring this result discards the maximum index `i` of `self[i] <= x` Return `None` if `x < self[0] or self.len() == 0`."]
    pub fn floor(&self, x: f64) -> Option<usize> { self.iter().rposition(|t| *t <= x) }

    /// Returns the algebraic multiplicity of the `i`th knot. Distinct
    /// parameters count separately, even inside the geometric tolerance.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let knot_vec = KnotVector::from(vec![0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0]);
    /// assert_eq!(knot_vec.multiplicity(5), 3);
    /// ```
    #[inline]
    #[must_use = "Ignoring this result discards the multiplicity of the `i`th knot."]
    pub fn multiplicity(&self, i: usize) -> usize {
        let knot = self[i];
        self.iter()
            .filter(|value| {
                matches!(
                    (**value).partial_cmp(&knot),
                    Some(std::cmp::Ordering::Equal)
                )
            })
            .count()
    }

    /// Adds a knot and return the index of the added knot.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec = KnotVector::from(vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]);
    /// let idx0 = knot_vec.add_knot(1.5);
    /// assert_eq!(idx0, 3);
    /// let idx1 = knot_vec.add_knot(-1.0);
    /// assert_eq!(idx1, 0);
    /// let ansvec = KnotVector::from(vec![-1.0, 0.0, 0.0, 1.0, 1.5, 2.0, 3.0, 3.0]);
    /// assert_eq!(knot_vec, ansvec);
    /// ```
    #[inline]
    pub fn add_knot(&mut self, knot: f64) -> usize {
        if let Some(idx) = self.floor(knot) {
            self.0.insert(idx + 1, knot);
            idx + 1
        } else {
            self.0.insert(0, knot);
            0
        }
    }

    /// Calculates B-spline basis functions at `t` with degree `degree` and `der_rank`th-order derivation.
    /// # Errors
    /// Returns an error for an invalid knot domain, nonfinite parameter, or a degree too large for the vector.
    /// # Remarks
    /// In this package, the B-spline basis function is based on the characteristic function of
    /// the right-open intervals [s, t). So, the value corresponding to the end point t = `t_n` is always 0.0.
    /// # Examples
    /// ```
    /// # fn main() -> monstertruck_geometry::errors::Result<()> {
    /// use monstertruck_geometry::prelude::*;
    ///
    /// // sample size in tests.
    /// const N: usize = 100;
    /// // B-spline basis functions is a partition of unity in (t_k, t_{n - k}).
    /// let vec = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
    /// let knot_vec = KnotVector::from(vec);
    /// let degree = 2;
    /// for i in 0..N {
    ///     let t = 2.0 + 4.0 / (N as f64) * (i as f64);
    ///     let res = knot_vec.bspline_basis_functions(degree, 0, t)?;
    ///     let sum = res.values().iter().sum::<f64>();
    ///     assert_near2!(sum, 1.0);
    /// }
    /// # Ok(())
    /// # }
    /// ```
    /// ```
    /// # fn main() -> monstertruck_geometry::errors::Result<()> {
    /// use monstertruck_geometry::prelude::*;
    ///
    /// // sample size in tests.
    /// const N: usize = 100;
    /// // In some case, B-spline basis functions coincide with Bernstein polynomials.
    /// let vec = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    /// let knot_vec = KnotVector::from(vec);
    /// let degree = 3;
    /// for i in 0..=N {
    ///     let t = 1.0 / (N as f64) * (i as f64);
    ///     // substitution
    ///     let res = knot_vec.bspline_basis_functions(degree, 0, t)?.to_full_values();
    ///     let ans = [
    ///         1.0 * (1.0 - t) * (1.0 - t) * (1.0 - t),
    ///         3.0 * t * (1.0 - t) * (1.0 - t),
    ///         3.0 * t * t * (1.0 - t),
    ///         1.0 * t * t * t,
    ///     ];
    ///     for i in 0..4 { assert_near2!(res[i], ans[i]); }
    ///
    ///     // 2nd-order derivation
    ///     let res = knot_vec.bspline_basis_functions(degree, 2, t)?.to_full_values();
    ///     let ans = [
    ///         6.0 * (1.0 - t),
    ///         6.0 * (3.0 * t - 2.0),
    ///         6.0 * (1.0 - 3.0 * t),
    ///         6.0 * t,
    ///     ];
    ///     for i in 0..4 { assert_near2!(res[i], ans[i]); }
    /// }
    /// # Ok(())
    /// # }
    /// ```
    pub fn bspline_basis_functions(
        &self,
        degree: usize,
        der_rank: usize,
        t: f64,
    ) -> Result<BasisWindow> {
        self.try_bspline_basis_functions(degree, der_rank, t)
    }

    /// Calculates B-spline basis functions at `t` with degree `degree` and `der_rank`th-order derivation.
    /// # Errors
    /// - If the range of the knot vector is zero, returns [`Error::ZeroRange`].
    /// - If the knot count does not provide at least one basis function for `degree`, returns [`Error::TooLargeDegree`].
    /// # Remarks
    /// In this package, the B-spline basis function is based on the characteristic function of
    /// the right-open intervals [s, t). So, the value corresponding to the end point t = `t_n` is always 0.0.
    /// # Examples
    /// ```
    /// # fn main() -> anyhow::Result<()> {
    /// use monstertruck_geometry::prelude::*;
    ///
    /// // sample size in tests.
    /// const N: usize = 100;
    /// // B-spline basis functions is a partition of unity in (t_k, t_{n - k}).
    /// let vec = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
    /// let knot_vec = KnotVector::from(vec);
    /// let degree = 2;
    /// for i in 0..N {
    ///     let t = 2.0 + 4.0 / (N as f64) * (i as f64);
    ///     let res = knot_vec.try_bspline_basis_functions(degree, 0, t)?;
    ///     let sum = res.values().iter().sum::<f64>();
    ///     assert_near2!(sum, 1.0);
    /// }
    /// # Ok(())
    /// # }
    /// ```
    /// ```
    /// # fn main() -> anyhow::Result<()> {
    /// use monstertruck_geometry::prelude::*;
    ///
    /// // sample size in tests.
    /// const N: usize = 100;
    /// // In some case, B-spline basis functions coincide with Bernstein polynomials.
    /// let vec = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    /// let knot_vec = KnotVector::from(vec);
    /// let degree = 3;
    /// for i in 0..=N {
    ///     let t = i as f64 / N as f64;
    ///     // substitution
    ///     let res = knot_vec.try_bspline_basis_functions(degree, 0, t)?.to_full_values();
    ///     let ans = [
    ///         1.0 * (1.0 - t) * (1.0 - t) * (1.0 - t),
    ///         3.0 * t * (1.0 - t) * (1.0 - t),
    ///         3.0 * t * t * (1.0 - t),
    ///         1.0 * t * t * t,
    ///     ];
    ///     for i in 0..4 { assert_near2!(res[i], ans[i]); }
    ///
    ///     // 2nd-order derivation
    ///     let res = knot_vec.try_bspline_basis_functions(degree, 2, t)?.to_full_values();
    ///     let ans = [
    ///         6.0 * (1.0 - t),
    ///         6.0 * (3.0 * t - 2.0),
    ///         6.0 * (1.0 - 3.0 * t),
    ///         6.0 * t,
    ///     ];
    ///     for i in 0..4 { assert_near2!(res[i], ans[i]); }
    /// }
    /// # Ok(())
    /// # }
    /// ```
    pub fn try_bspline_basis_functions(
        &self,
        degree: usize,
        der_rank: usize,
        t: f64,
    ) -> Result<BasisWindow> {
        self.validated_basis_count(degree)?;
        if !t.is_finite() {
            return Err(Error::NonFiniteParameter);
        }
        Ok(self.bspline_basis_functions_unchecked(degree, der_rank, t))
    }

    /// Evaluates a basis window for a knot vector already validated by its owning spline.
    pub(crate) fn bspline_basis_functions_unchecked(
        &self,
        degree: usize,
        der_rank: usize,
        t: f64,
    ) -> BasisWindow {
        let last_knot = self.len() - 1;
        if degree < der_rank {
            return BasisWindow::empty(last_knot - degree);
        }

        let span = self.basis_span(t);
        let start = span.saturating_sub(degree);
        let mut eval = Self::basis_seed(degree, span, start);
        for order in 1..=degree - der_rank {
            self.basis_step(&mut eval, start, span, order, t);
        }
        for order in degree - der_rank + 1..=degree {
            self.basis_derivative_step(&mut eval, start, span, order);
        }
        self.finish_basis(degree, start, eval)
    }

    /// Compute successive derivative ranks from the shared ordinary basis
    /// recurrence. Each rank follows the same sequence of arithmetic as a
    /// separate evaluation, including repeated knots and extrapolation.
    pub(crate) fn basis_derivatives_unchecked<const N: usize>(
        &self,
        degree: usize,
        t: f64,
    ) -> [BasisWindow; N] {
        let total = self.len() - 1 - degree;
        let mut windows = std::array::from_fn(|_| BasisWindow::empty(total));
        self.fill_basis_derivatives(degree, t, &mut windows);
        windows
    }

    /// Runtime-order counterpart of the fixed-size surface evaluator.
    /// Polynomial ranks beyond the degree are identically zero.
    pub(super) fn basis_derivative_windows(
        &self,
        degree: usize,
        order: usize,
        t: f64,
    ) -> smallvec::SmallVec<BasisWindow, 3> {
        let total = self.len() - 1 - degree;
        let mut windows = smallvec::SmallVec::new();
        windows.resize_with(order.min(degree) + 1, || BasisWindow::empty(total));
        self.fill_basis_derivatives(degree, t, &mut windows);
        windows
    }

    #[inline]
    fn fill_basis_derivatives(&self, degree: usize, t: f64, windows: &mut [BasisWindow]) {
        let total = self.len() - 1 - degree;
        let span = self.basis_span(t);
        let start = span.saturating_sub(degree);
        let Some((value, derivatives)) = windows.split_first_mut() else {
            return;
        };
        // The value window is also the ordinary recurrence workspace. Write
        // derivative windows directly into their output slots; avoid moving
        // the full inline SmallVec storage through temporary return values.
        value.start = start;
        value.values.resize(degree + 2, 0.0);
        value.values[span - start] = 1.0;
        let length = usize::min(degree + 1, total - start);
        for order in 0..degree {
            if order != 0 {
                self.basis_step(&mut value.values, start, span, order, t);
            }
            let rank = degree - order;
            if let Some(derivative) = derivatives.get_mut(rank - 1) {
                derivative.start = start;
                derivative.values.extend(value.values.iter());
                for derivative_order in order + 1..=degree {
                    self.basis_derivative_step(
                        &mut derivative.values,
                        start,
                        span,
                        derivative_order,
                    );
                }
                derivative.values.truncate(length);
            }
        }
        if degree != 0 {
            self.basis_step(&mut value.values, start, span, degree, t);
        }
        value.values.truncate(length);
    }

    /// Owning splines have already validated finite, ordered knots. A
    /// partition search finds the final occurrence even at repeated knots.
    #[inline]
    fn basis_span(&self, t: f64) -> usize {
        let last = self.len() - 1;
        let span = self
            .partition_point(|&knot| knot <= t)
            .checked_sub(1)
            .unwrap_or_else(|| {
                self.partition_point(|&knot| knot <= self[0])
                    .saturating_sub(1)
            });
        if span == last {
            self.partition_point(|&knot| knot < self[last])
                .saturating_sub(1)
        } else {
            span
        }
    }

    #[inline]
    fn basis_seed(degree: usize, span: usize, start: usize) -> BasisValues {
        // A trailing sentinel permits the same recurrence at the final span.
        let mut eval = BasisValues::new();
        eval.resize(degree + 2, 0.0);
        eval[span - start] = 1.0;
        eval
    }

    #[inline]
    fn basis_step(&self, eval: &mut [f64], start: usize, span: usize, order: usize, t: f64) {
        let base = span.saturating_sub(order);
        let delta = self[base + order] - self[base];
        let mut left_weight = basis_weight(t - self[base], delta);
        for basis_index in base..=usize::min(span, self.len() - order - 2) {
            let delta = self[basis_index + order + 1] - self[basis_index + 1];
            let right_weight = basis_weight(self[basis_index + order + 1] - t, delta);
            let offset = basis_index - start;
            eval[offset] = right_weight.mul_add(eval[offset + 1], left_weight * eval[offset]);
            left_weight = 1.0 - right_weight;
        }
    }

    #[inline]
    fn basis_derivative_step(&self, eval: &mut [f64], start: usize, span: usize, order: usize) {
        let base = span.saturating_sub(order);
        let delta = self[base + order] - self[base];
        let mut left_weight = inv_or_zero(delta);
        for basis_index in base..=usize::min(span, self.len() - order - 2) {
            let delta = self[basis_index + order + 1] - self[basis_index + 1];
            let right_weight = inv_or_zero(delta);
            let offset = basis_index - start;
            eval[offset] = right_weight.mul_add(-eval[offset + 1], left_weight * eval[offset])
                * crate::usize_to_f64(order);
            left_weight = right_weight;
        }
    }

    #[inline]
    fn finish_basis(&self, degree: usize, start: usize, mut eval: BasisValues) -> BasisWindow {
        let total = self.len() - 1 - degree;
        eval.truncate(usize::min(degree + 1, total - start));
        BasisWindow::new(start, eval, total)
    }

    #[doc(hidden)]
    pub fn maximum_points(&self, degree: usize) -> Result<Vec<f64>> {
        const N: i32 = 100;

        let count = self.validated_basis_count(degree)?;
        let range = self.range_length();

        let mut res = vec![0.0; count];
        let mut max = vec![0.0; count];
        for i in 1..N {
            let t = (f64::from(i) / f64::from(N)).mul_add(range, self[0]);
            let basis = self.bspline_basis_functions_unchecked(degree, 0, t);
            let start = basis.start_index();
            for (offset, &value) in basis.values().iter().enumerate() {
                let j = start + offset;
                if max[j] < value {
                    max[j] = value;
                    res[j] = t;
                }
            }
        }

        Ok(res)
    }

    /// Transforms the knot vector
    /// # Examples
    /// ```
    /// use std::vec::Vec;
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec = KnotVector::from(vec![1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]);
    /// knot_vec.transform(2.0, 3.0);
    /// let res : Vec<f64> = knot_vec.into();
    /// assert_eq!(res, vec![5.0, 5.0, 7.0, 9.0, 11.0, 13.0, 13.0]);
    /// ```
    /// # Panics
    /// Panic occurs if `scalar` is not positive.
    pub fn transform(&mut self, scalar: f64, r#move: f64) -> &mut Self {
        assert!(scalar > 0.0, "The scalar {scalar} is not positive.");
        self.0
            .iter_mut()
            .for_each(move |vec| *vec = f64::mul_add(*vec, scalar, r#move));
        self
    }

    /// Normalizes the knot vector i.e. makes the first value 0 and the last value 1.
    /// # Errors
    /// Returns [`Error::ZeroRange`] if the range of the knot vector is so small.
    /// # Examples
    /// ```
    /// # fn main() -> anyhow::Result<()> {
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec = KnotVector::from(vec![1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]);
    /// knot_vec.try_normalize()?;
    /// let res : Vec<f64> = knot_vec.into();
    /// assert_eq!(res, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]);
    /// # Ok(())
    /// # }
    /// ```
    pub fn try_normalize(&mut self) -> Result<&mut Self> {
        let range = self.validate_domain()?;
        Ok(self.normalize_with_range(range))
    }

    /// Normalizes the knot vector i.e. makes the first value 0 and the last value 1.
    /// # Errors
    /// Returns an error if the knot domain is invalid or has zero range.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec = KnotVector::from(vec![1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]);
    /// knot_vec.normalize();
    /// let res : Vec<f64> = knot_vec.into();
    /// assert_eq!(res, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]);
    /// ```
    #[inline]
    pub fn normalize(&mut self) -> Result<&mut Self> { self.try_normalize() }

    pub(crate) fn normalize_unchecked(&mut self) -> &mut Self {
        self.normalize_with_range(self.range_length())
    }

    fn normalize_with_range(&mut self, range: f64) -> &mut Self {
        let origin = self[0];
        // Subtract before dividing: the reciprocal may overflow on a tiny
        // valid range, and the affine form may lose the endpoint entirely.
        for knot in &mut self.0 {
            *knot = (*knot - origin) / range;
        }
        self
    }

    /// Translates the knot vector
    /// # Example
    /// ```
    /// use std::vec::Vec;
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec = KnotVector::from(vec![1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]);
    /// knot_vec.translate(3.0);
    /// let res : Vec<f64> = knot_vec.into();
    /// assert_eq!(res, vec![4.0, 4.0, 5.0, 6.0, 7.0, 8.0, 8.0]);
    /// ```
    pub fn translate(&mut self, x: f64) -> &mut Self { self.transform(1.0, x) }

    /// Inverts the knot vector
    /// # Example
    /// ```
    /// use std::vec::Vec;
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec = KnotVector::from(vec![1.0, 1.0, 1.0, 3.0, 5.0, 6.0]);
    /// knot_vec.invert();
    /// let res : Vec<f64> = knot_vec.into();
    /// assert_eq!(res, vec![1.0, 2.0, 4.0, 6.0, 6.0, 6.0]);
    ///
    /// ```
    pub fn invert(&mut self) -> &mut Self {
        let n = self.len();
        if n == 0 {
            return self;
        }
        let range = self[0] + self[n - 1];
        let clone = self.0.clone();
        for (knot1, knot0) in clone.iter().rev().zip(&mut self.0) {
            *knot0 = range - knot1;
        }
        self
    }

    /// Determines the knot vector is clamped for the given degree.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let knot_vec = KnotVector::from(vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0]);
    /// assert!(knot_vec.is_clamped(2));
    /// assert!(!knot_vec.is_clamped(3));
    /// ```
    #[inline]
    #[must_use = "The returned boolean reports whether the knot vector is clamped."]
    pub fn is_clamped(&self, degree: usize) -> bool {
        if self.is_empty() || self.len() <= degree {
            return false;
        }
        self.multiplicity(0) > degree && self.multiplicity(self.len() - 1) > degree
    }

    /// Concats two knot vectors.
    /// # Examples
    /// ```
    /// # fn main() -> anyhow::Result<()> {
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec0 = KnotVector::from(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    /// let knot_vec1 = KnotVector::from(vec![1.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
    /// knot_vec0.try_concat(&knot_vec1, 2)?;
    /// assert_eq!(knot_vec0.as_slice(), &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
    /// # Ok(())
    /// # }
    /// ```
    /// # Errors
    /// - If at least one of `self` or `other` is not clamped, returns [`Error::NotClampedKnotVector`]
    /// - If the last knot of `self` and the first knot of `other` are different, returns [`Error::DifferentBackFront`].
    pub fn try_concat(&mut self, other: &Self, degree: usize) -> Result<&mut Self> {
        if !self.is_clamped(degree) || !other.is_clamped(degree) {
            return Err(Error::NotClampedKnotVector);
        }
        let Some((back, front)) = self.0.last().zip(other.0.first()) else {
            return Err(Error::NotClampedKnotVector);
        };
        if front < back || !front.near(back) {
            return Err(Error::DifferentBackFront(*back, *front));
        }

        self.0.truncate(self.len() - degree - 1);
        self.0.extend(other.0.iter().copied());

        Ok(self)
    }

    /// Concats two knot vectors.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let mut knot_vec0 = KnotVector::from(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    /// let knot_vec1 = KnotVector::from(vec![1.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
    /// knot_vec0.concat(&knot_vec1, 2);
    /// assert_eq!(knot_vec0.as_slice(), &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
    /// ```
    /// # Errors
    /// Returns the same validation errors as [`KnotVector::try_concat`].
    #[inline]
    pub fn concat(&mut self, other: &Self, degree: usize) -> Result<&mut Self> {
        self.try_concat(other, degree)
    }

    /// Returns trimmed vector by the specified range.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::*;
    /// let knot_vec = KnotVector::from(vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]);
    /// let sub_vec = knot_vec.sub_vec(1..3);
    /// assert_eq!(sub_vec, KnotVector::from(vec![1.0, 2.0]));
    /// ```
    #[inline]
    #[must_use = "Ignoring this result discards trimmed vector by the specified range."]
    pub fn sub_vec<I: SliceIndex<[f64], Output = [f64]>>(&self, range: I) -> Self {
        Self(Vec::from(&self.0[range]))
    }

    /// To single-multi description. i.e. decompose the unique vector of knots and the vector of
    /// multiplicity of knots. This is a lossless structural conversion,
    /// not a geometric approximation: every positive-length span remains.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let knot_vec = KnotVector::from(vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0, 3.0, 3.0]);
    /// let (knots, mults) = knot_vec.to_single_multi();
    /// assert_eq!(knots, vec![0.0, 1.0, 2.0, 3.0]);
    /// assert_eq!(mults, vec![3, 1, 4, 2]);
    /// ```
    #[must_use = "The converted representation is returned; ignoring it discards the conversion."]
    pub fn to_single_multi(&self) -> (Vec<f64>, Vec<usize>) {
        let mut knots = Vec::new();
        let mut mults = Vec::new();

        let mut iter = self.as_slice().iter().peekable();
        let mut mult = 1;
        while let Some(knot) = iter.next() {
            if let Some(next) = iter.peek() {
                if knot
                    .partial_cmp(*next)
                    .is_some_and(std::cmp::Ordering::is_eq)
                {
                    mult += 1;
                } else {
                    knots.push(*knot);
                    mults.push(mult);
                    mult = 1;
                }
            } else {
                knots.push(*knot);
                mults.push(mult);
            }
        }
        (knots, mults)
    }

    /// Constructs from single-multi description.
    /// # Examples
    /// ```
    /// # fn main() -> anyhow::Result<()> {
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let knots = vec![0.0, 1.0, 2.0, 3.0];
    /// let mults = vec![3, 1, 4, 2];
    /// let knot_vec = KnotVector::from_single_multi(knots, mults)?;
    /// assert_eq!(knot_vec, KnotVector::from(vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0, 3.0, 3.0]));
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Rejects nonfinite or descending knots and invalid multiplicities.
    pub fn from_single_multi(knots: Vec<f64>, mults: Vec<usize>) -> Result<Self> {
        Self::validate_sorted_values(&knots)?;
        if knots.len() != mults.len() || mults.contains(&0) {
            return Err(Error::InvalidKnotMultiplicities);
        }
        let count = mults
            .iter()
            .try_fold(0_usize, |count, &multiplicity| {
                count.checked_add(multiplicity)
            })
            .ok_or(Error::InvalidKnotMultiplicities)?;
        let mut vec = Vec::new();
        vec.try_reserve_exact(count)
            .map_err(|_| Error::InvalidKnotMultiplicities)?;
        for (knot, multiplicity) in knots.into_iter().zip(mults) {
            vec.extend(std::iter::repeat_n(knot, multiplicity));
        }
        Ok(Self(vec))
    }
    /// Constructs from `Vec<f64>`. do not sort, only check sorted.
    /// # Errors
    /// Rejects nonfinite or descending knots.
    ///
    pub fn try_from(vec: Vec<f64>) -> Result<Self> {
        Self::validate_sorted_values(&vec)?;
        Ok(Self(vec))
    }

    /// Constructs the knot vector for the bezier spline.
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::*;
    /// assert_eq!(
    ///     *KnotVector::bezier_knot(3),
    ///     vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    /// );
    /// ```
    #[must_use = "The constructed knot vector for the bezier spline is returned rather than stored."]
    pub fn bezier_knot(degree: usize) -> Self {
        let mut vec = vec![0.0; degree + 1];
        vec.extend(std::iter::repeat_n(1.0, degree + 1));
        Self(vec)
    }

    /// Constructs the uniform knot vector
    /// # Examples
    /// ```
    /// use monstertruck_geometry::prelude::*;
    /// assert_eq!(
    ///     *KnotVector::uniform_knot(2, 5),
    ///     vec![0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0],
    /// );
    /// ```
    #[must_use = "The constructed uniform knot vector is returned rather than stored."]
    pub fn uniform_knot(degree: usize, division: usize) -> Self {
        let mut vec = vec![0.0; degree + 1];
        vec.extend((1..division).map(|i| crate::usize_to_f64(i) / crate::usize_to_f64(division)));
        vec.extend(std::iter::repeat_n(1.0, degree + 1));
        Self(vec)
    }
}

impl From<Vec<f64>> for KnotVector {
    /// constructs from `Vec<f64>`. The vector will sorted by the order.
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let knot_vec = KnotVector::from(vec![1.0, 0.0, 3.0, 2.0]);
    /// let arr : Vec<f64> = knot_vec.into();
    /// assert_eq!(arr, vec![0.0, 1.0, 2.0, 3.0]);
    /// ```
    fn from(mut vec: Vec<f64>) -> Self {
        vec.sort_by(f64::total_cmp);
        Self(vec)
    }
}

impl From<&[f64]> for KnotVector {
    /// Constructs by the reference of vector. The clone of vector is sorted by the order.
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let knot_vec = KnotVector::from([1.0, 0.0, 3.0, 2.0].as_slice());
    /// let arr : Vec<f64> = knot_vec.into();
    /// assert_eq!(arr, vec![0.0, 1.0, 2.0, 3.0]);
    /// ```
    #[inline]
    fn from(vec: &[f64]) -> Self {
        let mut copy_vec = vec.to_vec();
        copy_vec.sort_by(f64::total_cmp);
        Self(copy_vec)
    }
}

impl From<&Vec<f64>> for KnotVector {
    /// Constructs by the reference of vector. The clone of vector is sorted by the order.
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let knot_vec = KnotVector::from(&vec![1.0, 0.0, 3.0, 2.0]);
    /// let arr : Vec<f64> = knot_vec.into();
    /// assert_eq!(arr, vec![0.0, 1.0, 2.0, 3.0]);
    /// ```
    #[inline]
    fn from(vec: &Vec<f64>) -> Self {
        let mut copy_vec = vec.clone();
        copy_vec.sort_by(f64::total_cmp);
        Self(copy_vec)
    }
}

impl From<KnotVector> for Vec<f64> {
    /// `KnotVector` into `Vec<f64>`
    /// ```
    /// use monstertruck_geometry::prelude::KnotVector;
    /// let vec = vec![0.0, 1.0, 2.0, 3.0];
    /// let knot_vec = KnotVector::from(&vec);
    /// let vec0 : Vec<f64> = knot_vec.into();
    /// assert_eq!(vec, vec0);
    /// ```
    #[inline]
    fn from(knotvec: KnotVector) -> Self { knotvec.0 }
}

impl FromIterator<f64> for KnotVector {
    #[inline]
    fn from_iter<I: IntoIterator<Item = f64>>(iter: I) -> Self {
        Self::from(iter.into_iter().collect::<Vec<_>>())
    }
}

impl<'a> IntoIterator for &'a KnotVector {
    type Item = &'a f64;
    type IntoIter = std::slice::Iter<'a, f64>;
    #[inline]
    fn into_iter(self) -> Self::IntoIter { self.0.iter() }
}

impl std::ops::Deref for KnotVector {
    type Target = Vec<f64>;
    #[inline]
    fn deref(&self) -> &Vec<f64> { &self.0 }
}

impl AsRef<[f64]> for KnotVector {
    #[inline]
    fn as_ref(&self) -> &[f64] { &self.0 }
}

impl<'de> Deserialize<'de> for KnotVector {
    fn deserialize<D>(deserializer: D) -> std::result::Result<Self, D::Error>
    where D: serde::Deserializer<'de> {
        let vec = Vec::<f64>::deserialize(deserializer)?;
        Self::try_from(vec).map_err(serde::de::Error::custom)
    }
}

#[cfg(test)]
mod fused_basis_tests {
    use super::*;

    #[test]
    fn cubic_bezier_basis_and_derivatives_have_closed_form() {
        let knots = KnotVector::bezier_knot(3);
        for t in [-0.1_f64, 0.0, 0.25, 0.5, 0.75, 1.0, 1.1] {
            let [value, first, second] = knots.basis_derivatives_unchecked::<3>(3, t);
            let q = 1.0 - t;
            let expected = [
                [q * q * q, 3.0 * t * q * q, 3.0 * t * t * q, t * t * t],
                [
                    -3.0 * q * q,
                    3.0 * q * 3.0_f64.mul_add(-t, 1.0),
                    3.0 * t * 3.0_f64.mul_add(-t, 2.0),
                    3.0 * t * t,
                ],
                [
                    6.0 * q,
                    18.0_f64.mul_add(t, -12.0),
                    18.0_f64.mul_add(-t, 6.0),
                    6.0 * t,
                ],
            ];
            for (window, expected) in [value, first, second].into_iter().zip(expected) {
                assert_eq!(window.start_index(), 0);
                for (&actual, expected) in window.values().iter().zip(expected) {
                    assert!((actual - expected).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn high_degree_bezier_basis_and_derivatives_remain_supported() {
        let degree = 12;
        let knots = KnotVector::bezier_knot(degree);
        let t = 0.25_f64;
        let q = 1.0 - t;
        let [value, first, second] = knots.basis_derivatives_unchecked::<3>(degree, t);
        // Independent Bernstein closed form and its first two derivatives.
        let mut binomial = 1.0_f64;
        for (i, ((&b, &d), &dd)) in value
            .values()
            .iter()
            .zip(first.values())
            .zip(second.values())
            .enumerate()
        {
            let x = crate::usize_to_f64(i);
            let y = crate::usize_to_f64(degree - i);
            let expected = binomial * t.powf(x) * q.powf(y);
            let slope = x / t - y / q;
            assert!((b - expected).abs() < 1e-12);
            assert!(expected.mul_add(-slope, d).abs() < 1e-11);
            assert!(
                expected
                    .mul_add(-(slope.mul_add(slope, -(x / (t * t))) - y / (q * q)), dd)
                    .abs()
                    < 1e-10
            );
            binomial *= y / (x + 1.0);
        }
        assert_eq!(value.len(), degree + 1);
        assert_eq!(first.len(), degree + 1);
        assert_eq!(second.len(), degree + 1);
    }

    #[test]
    fn derivative_windows_preserve_repeated_knot_limits_and_degree_zero() {
        let knots = KnotVector::from(vec![0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 1.0, 1.0, 1.0]);
        for t in [0.0, 0.125, 0.25, 0.5, 0.75, 1.0] {
            let windows = knots.basis_derivatives_unchecked::<3>(2, t);
            assert!((windows[0].values().iter().sum::<f64>() - 1.0).abs() < 1e-12);
            for window in &windows[1..] {
                assert!(window.values().iter().sum::<f64>().abs() < 1e-12);
            }
        }
        let knots = KnotVector::from(vec![0.0, 0.5, 1.0]);
        let [value, first, second] = knots.basis_derivatives_unchecked::<3>(0, 0.5);
        assert_eq!(value.to_full_values(), [0.0, 1.0]);
        assert!(first.is_empty() && second.is_empty());
    }
}
