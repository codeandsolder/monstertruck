//! Uniform conversion of authored STEP lengths to a selected model space.
//!
//! The transformation applies to the entire resolved 3-D geometry, including
//! the supporting surface of a parameter curve. Its UV curve and parameter
//! domains stay authored. Never scale individual pcurve coordinates.

use super::step_geometry::{EuclideanSpace, Matrix4, Point3, Transformed};

/// The positive uniform length scale of a source representation.
/// All physical conversion within a single solid uses the same value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepModelSpace {
    length_scale: f64,
    plane_angle_scale: Option<f64>,
}

impl StepModelSpace {
    /// Retain the original coordinate units, e.g. for source-locus audits.
    pub const AUTHORED: Self = Self {
        length_scale: 1.0,
        plane_angle_scale: Some(1.0),
    };

    /// Construct a physical conversion (usually millimetres per source unit).
    #[must_use = "A length conversion must be valid before importing geometry."]
    pub fn new(scale: f64) -> Option<Self> {
        (scale.is_finite() && scale > 0.0).then_some(Self {
            length_scale: scale,
            plane_angle_scale: Some(1.0),
        })
    }

    /// The original length multiplier.
    #[must_use = "The multiplier specifies the units of the imported geometry."]
    pub const fn scale(self) -> f64 { self.length_scale }

    /// The resolved radians per authored plane-angle unit.
    #[must_use = "Unit context is part of geometric identity."]
    pub const fn plane_angle_scale_rad(self) -> Option<f64> { self.plane_angle_scale }

    /// Retain the representation's angular scale independently of its
    /// Cartesian length policy. Missing angular declarations cannot certify
    /// an explicitly angle-valued surface parameter.
    #[must_use = "Use the model space with its resolved angular context."]
    pub(crate) fn with_plane_angle_scale(mut self, scale: Option<f64>) -> Self {
        self.plane_angle_scale = scale.filter(|value| value.is_finite() && *value > 0.);
        self
    }

    /// Convert a declared plane-angle measure to radians, never a UV
    /// parameter, direction, or dimensionless spline coordinate.
    #[must_use = "An unresolved or invalid angular measure must not be used."]
    pub fn angle_rad(self, value: f64) -> Option<f64> {
        let angle = value * self.plane_angle_scale?;
        (angle.is_finite() && (value == 0. || angle != 0.)).then_some(angle)
    }

    /// Convert one dimensionful length. Overflow and non-finite source
    /// quantities cannot become physical geometry.
    #[must_use = "Use the converted length only when it is finite."]
    pub fn length(self, value: f64) -> Option<f64> {
        let length = value * self.length_scale;
        (length.is_finite() && (value == 0.0 || length != 0.0)).then_some(length)
    }

    /// Convert a three-dimensional position or displacement, never a direction
    /// or a surface parameter coordinate.
    #[must_use = "Use the converted physical coordinates."]
    pub fn position(self, [x, y, z]: [f64; 3]) -> Option<[f64; 3]> {
        Some([self.length(x)?, self.length(y)?, self.length(z)?])
    }

    pub(super) fn point(self, point: Point3) -> Point3 {
        Point3::from_vec(point.to_vec() * self.length_scale)
    }

    pub(super) fn matrix(self) -> Matrix4 { Matrix4::from_scale(self.length_scale) }

    /// Transform resolved three-dimensional geometry without changing
    /// its parameterization, rational weights or dimensionless directions.
    #[must_use = "Use the transformed geometry in the selected model space."]
    pub fn geometry<G: Transformed<Matrix4>>(self, mut geometry: G) -> G {
        if self.length_scale.to_bits() != 1.0_f64.to_bits() {
            geometry.transform_by(self.matrix());
        }
        geometry
    }
}
