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
