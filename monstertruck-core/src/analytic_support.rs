//! Analytic support data shared by geometry certificates and meshing traits.

use crate::cgmath64::{InnerSpace, Matrix3, Matrix4, Point3, SquareMatrix, Transform, Vector3};

/// Unoriented analytic support in 3D physical coordinates.
///
/// This is geometric data, not a proof of a carrier or its finite trims.
/// Consumers needing a certificate must obtain it structurally.
#[derive(Clone, Copy, Debug)]
pub enum AnalyticSupport {
    Plane {
        origin: Point3,
        normal: Vector3,
    },
    Sphere {
        center: Point3,
        radius: f64,
    },
    Cylinder {
        origin: Point3,
        axis: Vector3,
        radius: f64,
    },
    Cone {
        apex: Point3,
        axis: Vector3,
        slope: f64,
        /// A cone's two nappes have the same implicit equation but are
        /// different physical surface carriers.
        positive_nappe: bool,
    },
    Torus {
        center: Point3,
        axis: Vector3,
        major_radius: f64,
        minor_radius: f64,
    },
}

/// A local analytic support and its affine embedding into physical space.
///
/// The local carrier is supplied structurally by a surface implementation.
/// The world-space deviation bound uses an upper bound on the operator norm
/// of the embedding, so nonuniform scales and shears remain supported without
/// pretending that a transformed sphere is still spherical.
#[derive(Clone, Copy, Debug)]
pub struct AnalyticFacetModel {
    support: AnalyticSupport,
    world_to_local: Option<Matrix4>,
    scale: f64,
}

impl AnalyticFacetModel {
    /// Construct a model for an analytic carrier already in physical coordinates.
    #[must_use = "Use the constructed analytic facet model for certification."]
    pub const fn new(support: AnalyticSupport) -> Self {
        Self {
            support,
            world_to_local: None,
            scale: 1.0,
        }
    }

    /// The local infinite carrier geometry.
    #[must_use = "Use the carrier to inspect its local geometry."]
    pub const fn support(&self) -> AnalyticSupport { self.support }

    /// The physical distance corresponding to one unit of local error is at
    /// most this scale.
    #[must_use = "Use the upper distance scale to bound physical error."]
    pub const fn distance_scale(&self) -> f64 { self.scale }

    /// Lower bound on the physical length of a unit local displacement.
    ///
    /// The reciprocal of the inverse embedding's operator norm provides
    /// a conservative scale for witnessed local carrier deviations.
    #[must_use = "Use the lower distance scale to bound witnessed error."]
    pub fn distance_lower_scale(&self) -> f64 {
        self.world_to_local.map_or(1.0, |matrix| {
            let norm = operator_norm_upper(linear_part(matrix));
            if norm.is_finite() && norm > 0.0 {
                norm.recip()
            } else {
                0.0
            }
        })
    }

    /// Map an actual physical point back to the carrier's local frame.
    #[must_use = "Use the local point for carrier evaluation."]
    pub fn local_point(&self, point: Point3) -> Point3 {
        self.world_to_local
            .map_or(point, |matrix| matrix.transform_point(point))
    }

    /// Compose an invertible affine embedding. A perspective transform does
    /// not preserve filled triangles and is not accepted.
    #[must_use = "Use the transformed model to preserve the physical embedding."]
    pub fn transformed(self, transform: Matrix4) -> Option<Self> {
        if (0..4).any(|column| (0..4).any(|row| !transform[column][row].is_finite()))
            || [transform.x.w, transform.y.w, transform.z.w]
                .into_iter()
                .any(|coefficient| coefficient != 0.0)
            || transform.w.w == 0.0
        {
            return None;
        }
        let matrix = transform / transform.w.w;
        let linear = linear_part(matrix);
        let scale = operator_norm_upper(linear);
        if !scale.is_finite() || scale <= 0.0 {
            return None;
        }
        // Normalize before inversion: a tiny but well-conditioned uniform
        // scale must not be rejected as a singular matrix.
        let inv = (linear / scale).invert()? / scale;
        let translation = -(inv * matrix.w.truncate());
        let inverse = Matrix4::from_cols(
            inv.x.extend(0.0),
            inv.y.extend(0.0),
            inv.z.extend(0.0),
            translation.extend(1.0),
        );
        let world_to_local = self.world_to_local.map_or(inverse, |local| local * inverse);
        let scale = self.scale * scale;
        if !scale.is_finite()
            || scale <= 0.0
            || (0..4).any(|column| (0..4).any(|row| !world_to_local[column][row].is_finite()))
        {
            return None;
        }
        Some(Self {
            support: self.support,
            world_to_local: Some(world_to_local),
            scale,
        })
    }
}

fn linear_part(matrix: Matrix4) -> Matrix3 {
    Matrix3::from_cols(
        matrix.x.truncate(),
        matrix.y.truncate(),
        matrix.z.truncate(),
    )
}

fn operator_norm_upper(linear: Matrix3) -> f64 {
    let columns = [linear.x, linear.y, linear.z];
    // Gershgorin's bound on the largest eigenvalue of A^T A. Unlike
    // Frobenius scaling this is tight for orthogonal scaled axes.
    let scale = columns
        .iter()
        .map(|column| {
            columns
                .iter()
                .map(|other| column.dot(*other).abs())
                .sum::<f64>()
        })
        .fold(0.0_f64, f64::max)
        .sqrt();
    scale * 16.0_f64.mul_add(f64::EPSILON, 1.0)
}
