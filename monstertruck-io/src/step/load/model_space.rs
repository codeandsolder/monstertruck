//! Uniform conversion of authored STEP lengths to a selected model space.
//!
//! The transformation applies to the entire resolved 3-D geometry, including
//! the supporting surface of a parameter curve. Its UV curve and parameter
//! domains stay authored. Never scale individual pcurve coordinates.

use super::step_geometry::{EuclideanSpace, Matrix4, Point3, Transformed};

/// The positive uniform length scale of a source representation.
/// All physical conversion within a single solid uses the same value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepModelSpace(f64);

impl StepModelSpace {
    /// Retain the original coordinate units, e.g. for source-locus audits.
    pub const AUTHORED: Self = Self(1.0);

    /// Construct a physical conversion (usually millimetres per source unit).
    #[must_use = "A length conversion must be valid before importing geometry."]
    pub fn new(scale: f64) -> Option<Self> {
        (scale.is_finite() && scale > 0.0).then_some(Self(scale))
    }

    /// The original length multiplier.
    #[must_use = "The multiplier specifies the units of the imported geometry."]
    pub const fn scale(self) -> f64 { self.0 }

    pub(super) fn point(self, point: Point3) -> Point3 { Point3::from_vec(point.to_vec() * self.0) }

    pub(super) fn matrix(self) -> Matrix4 { Matrix4::from_scale(self.0) }

    /// Transform resolved three-dimensional geometry without changing
    /// its parameterization, rational weights or dimensionless directions.
    #[must_use = "Use the transformed geometry in the selected model space."]
    pub fn geometry<G: Transformed<Matrix4>>(self, mut geometry: G) -> G {
        if self != Self::AUTHORED {
            geometry.transform_by(self.matrix());
        }
        geometry
    }
}
