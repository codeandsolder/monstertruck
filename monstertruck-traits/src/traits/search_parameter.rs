use super::SurfaceParameterRange;
use monstertruck_core::scalar::NumericScalar;

/// Parameter-space dimension marker used by [`SearchParameter`] /
/// [`SearchNearestParameter`].
///
/// Implemented by [`CurveParameter`] (1D) and [`SurfaceParameter`] (2D);
/// not intended to be implemented by external code.
pub trait SearchParameterDimension {
    /// Number of parameter axes (`1` for a curve, `2` for a surface).
    const DIM: usize;
    /// Scalar used by the parameter domain.
    type Scalar: NumericScalar;
    /// A scalar for a curve or a pair for a surface.
    type Parameter;
    /// The hint payload: [`SearchParameterHint1D`] for a curve,
    /// [`SearchParameterHint2D`] for a surface.
    type Hint;
}

/// Parameter-space marker for curve geometry (`t: T`).
///
/// Used as the dimension type parameter of [`SearchParameter`] and
/// [`SearchNearestParameter`] on [`ParametricCurve`](crate::ParametricCurve)
/// implementors.
#[derive(Clone, Copy, Debug)]
pub struct CurveParameter<T = f64>(core::convert::Infallible, core::marker::PhantomData<T>);

impl<T: NumericScalar> SearchParameterDimension for CurveParameter<T> {
    const DIM: usize = 1;
    type Scalar = T;
    type Parameter = T;
    type Hint = SearchParameterHint1D<T>;
}

/// Parameter-space marker for surface geometry (`(u, v): (T, T)`).
///
/// Used as the dimension type parameter of [`SearchParameter`] and
/// [`SearchNearestParameter`] on [`ParametricSurface`](crate::ParametricSurface)
/// implementors.
#[derive(Clone, Copy, Debug)]
pub struct SurfaceParameter<T = f64>(core::convert::Infallible, core::marker::PhantomData<T>);

impl<T: NumericScalar> SearchParameterDimension for SurfaceParameter<T> {
    const DIM: usize = 2;
    type Scalar = T;
    type Parameter = (T, T);
    type Hint = SearchParameterHint2D<T>;
}

/// Search hint in a one-dimensional parameter domain, for either scalar family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SearchParameterHint1D<T = f64> {
    /// A parameter near the answer.
    Parameter(T),
    /// An interval containing the answer.
    Range(T, T),
    /// No hint; a bounded curve can supply its natural domain.
    None,
}

impl<T: NumericScalar> From<T> for SearchParameterHint1D<T> {
    #[inline]
    fn from(parameter: T) -> Self { Self::Parameter(parameter) }
}

impl<T: NumericScalar> From<(T, T)> for SearchParameterHint1D<T> {
    #[inline]
    fn from(range: (T, T)) -> Self { Self::Range(range.0, range.1) }
}

impl<T: NumericScalar> From<Option<T>> for SearchParameterHint1D<T> {
    #[inline]
    fn from(parameter: Option<T>) -> Self { parameter.map_or(Self::None, Self::Parameter) }
}

impl<T> SearchParameterHint1D<T> {
    /// Resolve a parameter directly, or search the supplied or natural range.
    /// The natural range and search callbacks are lazy.
    #[inline]
    #[must_use = "The resolved parameter is the initial seed for the search."]
    pub fn resolve(
        self,
        natural_range: impl FnOnce() -> (T, T),
        search: impl FnOnce((T, T)) -> T,
    ) -> T {
        match self {
            Self::Parameter(parameter) => parameter,
            Self::Range(start, end) => search((start, end)),
            Self::None => search(natural_range()),
        }
    }
}

/// Search hint in a two-dimensional parameter domain, for either scalar family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SearchParameterHint2D<T = f64> {
    /// A parameter pair near the answer.
    Parameter(T, T),
    /// Two axis intervals, respectively (first start, first end) and
    /// (second start, second end). These are not rectangle corners.
    Range((T, T), (T, T)),
    /// No hint; a bounded surface can supply its natural domain.
    None,
}

impl<T: NumericScalar> From<(T, T)> for SearchParameterHint2D<T> {
    #[inline]
    fn from(parameter: (T, T)) -> Self { Self::Parameter(parameter.0, parameter.1) }
}

impl<T: NumericScalar> From<((T, T), (T, T))> for SearchParameterHint2D<T> {
    #[inline]
    fn from(ranges: ((T, T), (T, T))) -> Self { Self::Range(ranges.0, ranges.1) }
}

impl<T: NumericScalar> From<Option<(T, T)>> for SearchParameterHint2D<T> {
    #[inline]
    fn from(parameter: Option<(T, T)>) -> Self { parameter.map_or(Self::None, Into::into) }
}

impl<T> SearchParameterHint2D<T> {
    /// Resolve a parameter pair directly, or search the supplied or natural
    /// rectangle. Neither callback is invoked for an explicit parameter.
    #[inline]
    #[must_use = "The resolved parameter pair is the initial seed for the search."]
    pub fn resolve(
        self,
        natural_range: impl FnOnce() -> SurfaceParameterRange<T>,
        search: impl FnOnce(SurfaceParameterRange<T>) -> (T, T),
    ) -> (T, T) {
        match self {
            Self::Parameter(first, second) => (first, second),
            Self::Range(first, second) => search((first, second)),
            Self::None => search(natural_range()),
        }
    }
}

impl<T: Copy> SearchParameterHint2D<T> {
    /// Project the hint onto the first parameter axis.
    #[must_use = "The projected hint is returned, rather than modifying the original."]
    pub const fn first_axis(self) -> SearchParameterHint1D<T> {
        match self {
            Self::Parameter(first, _) => SearchParameterHint1D::Parameter(first),
            Self::Range((start, end), _) => SearchParameterHint1D::Range(start, end),
            Self::None => SearchParameterHint1D::None,
        }
    }

    /// Project the hint onto the second parameter axis.
    #[must_use = "The projected hint is returned, rather than modifying the original."]
    pub const fn second_axis(self) -> SearchParameterHint1D<T> {
        match self {
            Self::Parameter(_, second) => SearchParameterHint1D::Parameter(second),
            Self::Range(_, (start, end)) => SearchParameterHint1D::Range(start, end),
            Self::None => SearchParameterHint1D::None,
        }
    }

    /// Exchange parameter axes, preserving the meaning of an interval.
    #[must_use = "The transformed hint must be used for the exchanged parameter domain."]
    pub const fn swapped_axes(self) -> Self {
        match self {
            Self::Parameter(first, second) => Self::Parameter(second, first),
            Self::Range(first, second) => Self::Range(second, first),
            Self::None => Self::None,
        }
    }
}

/// Search parameter `t` such that `self.evaluate(t)` is near point.
pub trait SearchParameter<Dim: SearchParameterDimension> {
    /// point
    type Point;
    /// Search parameter `t` such that `self.evaluate(t)` is near point.
    /// Returns `None` if could not find such parameter.
    fn search_parameter<H: Into<Dim::Hint>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<Dim::Parameter>;
}

impl<Dim: SearchParameterDimension, T: SearchParameter<Dim>> SearchParameter<Dim> for &T {
    type Point = T::Point;
    #[inline]
    fn search_parameter<H: Into<Dim::Hint>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<Dim::Parameter> {
        T::search_parameter(*self, point, hint, trials)
    }
}

impl<Dim: SearchParameterDimension, T: SearchParameter<Dim>> SearchParameter<Dim> for Box<T> {
    type Point = T::Point;
    #[inline]
    fn search_parameter<H: Into<Dim::Hint>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<Dim::Parameter> {
        T::search_parameter(&**self, point, hint, trials)
    }
}

/// Search parameter `t` such that `self.evaluate(t)` is nearest point.
pub trait SearchNearestParameter<Dim: SearchParameterDimension> {
    /// point
    type Point;
    /// Search nearest parameter `t` such that `self.evaluate(t)` is nearest point.
    /// Returns `None` if could not find such parameter.
    fn search_nearest_parameter<H: Into<Dim::Hint>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<Dim::Parameter>;
}

impl<Dim: SearchParameterDimension, T: SearchNearestParameter<Dim>> SearchNearestParameter<Dim>
    for &T
{
    type Point = T::Point;
    #[inline]
    fn search_nearest_parameter<H: Into<Dim::Hint>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<Dim::Parameter> {
        T::search_nearest_parameter(*self, point, hint, trials)
    }
}

impl<Dim: SearchParameterDimension, T: SearchNearestParameter<Dim>> SearchNearestParameter<Dim>
    for Box<T>
{
    type Point = T::Point;
    #[inline]
    fn search_nearest_parameter<H: Into<Dim::Hint>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<Dim::Parameter> {
        T::search_nearest_parameter(&**self, point, hint, trials)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    #[test]
    fn supplied_parameter_skips_both_range_and_presearch() {
        let calls = Cell::new(0);
        let range = || {
            calls.set(calls.get() + 1);
            ((1.0_f32, 2.0), (3.0, 4.0))
        };
        let search = |_: ((f32, f32), (f32, f32))| {
            calls.set(calls.get() + 1);
            (1.0, 3.0)
        };
        assert_eq!(
            SearchParameterHint2D::Parameter(7.0_f32, 9.0).resolve(range, search),
            (7.0, 9.0)
        );
        assert_eq!(calls.get(), 0);
        assert_eq!(
            SearchParameterHint2D::Range((7.0_f32, 8.0), (9.0, 10.0))
                .resolve(range, |ranges| (ranges.0.0, ranges.1.0)),
            (7.0, 9.0)
        );
        assert_eq!(calls.get(), 0);
        assert_eq!(
            SearchParameterHint2D::None.resolve(range, search),
            (1.0, 3.0)
        );
        assert_eq!(calls.get(), 2);
    }

    #[test]
    fn scalar_generic_hints_preserve_axis_intervals_and_swap() {
        let hint = SearchParameterHint2D::from(((1.0_f32, 2.0), (3.0, 4.0)));
        assert_eq!(hint.first_axis(), SearchParameterHint1D::Range(1.0, 2.0));
        assert_eq!(hint.second_axis(), SearchParameterHint1D::Range(3.0, 4.0));
        assert_eq!(hint.swapped_axes().first_axis(), hint.second_axis());
        assert_eq!(hint.swapped_axes().swapped_axes(), hint);
        assert_eq!(
            SearchParameterHint1D::from((7.0_f32, 8.0)).resolve(|| (0.0, 1.0), |range| range.1),
            8.0
        );
    }
}
