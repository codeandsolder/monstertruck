#![expect(
    clippy::similar_names,
    reason = "numerical geometry algorithms use paired u/v notation where similar names are semantically canonical"
)]

use crate::traits::{
    ParameterRange, ParametricCurve, ParametricCurve3D, ParametricSurface, ParametricSurface3D,
    SurfaceParameterRange,
};
use monstertruck_core::{
    cgmath64::{
        EuclideanSpace, InnerSpace, Matrix2, Matrix3, MetricSpace, Point2, Point3, Vector2,
        Vector3, VectorSpace, Zero,
    },
    hash::HashGen,
    newton::{self, CalcOutput},
    tolerance::{KERNEL_EPSILON, Tolerance},
};

/// curve algorithms
pub mod curve;
/// surface algorithms
pub mod surface;

pub(crate) mod uniform_grid;
pub use uniform_grid::{axis_samples, minimum_finite_sample, separable_surface_presearch};

/// Implement the standard bounded Newton search policy for a curve or surface.
///
/// Both search kinds use the same lazy hint resolution and sampling budget.
/// The selected solver retains its own mathematical objective and bounds.
/// Supply generic parameters and where predicates in brackets; use empty
/// brackets for a concrete type. Select `exact`, `nearest`, or `both`.
#[macro_export]
macro_rules! impl_bounded_parameter_search {
    ($space:ident, $kind:ident, $generics:tt, $target:ty, $point:ty,
        $division:expr, $bounds:tt) => {
        $crate::impl_bounded_parameter_search!(@kind $kind, $space, $generics,
            $target, $point, $division, $bounds);
    };
    (@kind both, $space:ident, $generics:tt, $target:ty, $point:ty,
        $division:expr, $bounds:tt) => {
        $crate::impl_bounded_parameter_search!(@kind exact, $space, $generics,
            $target, $point, $division, $bounds);
        $crate::impl_bounded_parameter_search!(@kind nearest, $space, $generics,
            $target, $point, $division, $bounds);
    };
    (@kind exact, $space:ident, $generics:tt, $target:ty, $point:ty,
        $division:expr, $bounds:tt) => {
        $crate::impl_bounded_parameter_search!(@dimension $space, SearchParameter,
            search_parameter, $generics, $target, $point, $division, $bounds);
    };
    (@kind nearest, $space:ident, $generics:tt, $target:ty, $point:ty,
        $division:expr, $bounds:tt) => {
        $crate::impl_bounded_parameter_search!(@dimension $space, SearchNearestParameter,
            search_nearest_parameter, $generics, $target, $point, $division, $bounds);
    };
    (@dimension curve, $trait:ident, $method:ident, $generics:tt, $target:ty,
        $point:ty, $division:expr, $bounds:tt) => {
        $crate::impl_bounded_parameter_search!(@impl curve, $trait, $method,
            CurveParameter, SearchParameterHint1D, f64, BoundedCurve,
            $generics, $target, $point, $division, $bounds);
    };
    (@dimension surface, $trait:ident, $method:ident, $generics:tt, $target:ty,
        $point:ty, $division:expr, $bounds:tt) => {
        $crate::impl_bounded_parameter_search!(@impl surface, $trait, $method,
            SurfaceParameter, SearchParameterHint2D, (f64, f64), BoundedSurface,
            $generics, $target, $point, $division, $bounds);
    };
    (@impl $space:ident, $trait:ident, $method:ident, $dimension:ident,
        $hint:ident, $parameter:ty, $bounded:ident, [$($generics:tt)*],
        $target:ty, $point:ty, $division:expr, [$($bounds:tt)*]) => {
        impl<$($generics)*> $crate::$trait<$crate::$dimension> for $target
        where
            $($bounds)*
        {
            type Point = $point;
            fn $method<H: Into<$crate::$hint>>(
                &self, point: Self::Point, hint: H, trials: usize,
            ) -> Option<$parameter> {
                let seed = hint.into().resolve(
                    || $crate::$bounded::range_tuple(self),
                    |range| $crate::algo::$space::presearch(self, point, range, $division),
                );
                $crate::algo::$space::$method(self, point, seed, trials)
            }
        }
    };
}
