//! A compact spherical patch admits an axis whose two poles lie outside
//! the common open hemisphere of the source facets and actual native trims.
//! Select an axis independently of the allowed source approximation error;
//! the actual source geometry and curve hulls supply the witnesses.

use super::{
    MeshEvidence, NativeTrimError,
    band::{curve_inside_halfspace, point_inside_halfspace},
    normal_basis,
};
use crate::mesh_recovery::RegionTrimLoops;
use crate::{Edge, InnerSpace, Point3, Vector3};
use monstertruck_geometry::prelude::TryIntoHomogeneousBsplineCurve;
use std::collections::BTreeSet;

// The returned direction is only a hypothesis. The final proof checks
// every source vertex and the complete continuous native boundary.
fn separator(vectors: &[Vector3], margin: f64) -> Option<Vector3> {
    let mut candidate =
        vectors.iter().copied().sum::<Vector3>() / crate::usize_to_f64(vectors.len());
    // Frank-Wolfe nearest point of the convex hull. In contrast with a
    // vertex centroid, this is not biased by the tessellation density.
    // The certificate is the minimum signed projection, not convergence.
    for _ in 0..256 {
        let length = candidate.magnitude();
        if !length.is_finite() || length <= margin {
            return None;
        }
        let direction = candidate / length;
        let support = *vectors
            .iter()
            .min_by(|a, b| a.dot(direction).total_cmp(&b.dot(direction)))?;
        if support.dot(direction) > margin {
            return Some(direction);
        }
        let delta = support - candidate;
        let denom = delta.magnitude2();
        if !denom.is_finite() || denom <= 0.0 {
            return None;
        }
        let step = (-candidate.dot(delta) / denom).clamp(0.0, 1.0);
        let next = candidate + delta * step;
        if next == candidate {
            return None;
        }
        candidate = next;
    }
    None
}

pub(super) fn compact_axis(
    center: Point3,
    boundary: &RegionTrimLoops,
    trims: &[Result<Vec<Edge>, NativeTrimError>],
    evidence: &MeshEvidence,
    supports: &[usize],
    points: &[Point3],
    margin: f64,
) -> Option<Vector3> {
    let mut vertices = BTreeSet::new();
    for &support in supports {
        for &polygon in &evidence.planar_supports.get(support)?.source_face_indices {
            vertices.extend(evidence.source_polygon_vertices(polygon)?.iter().copied());
        }
    }
    let mut vectors = vertices
        .iter()
        .map(|&id| points.get(id).map(|p| *p - center))
        .collect::<Option<Vec<_>>>()?;
    let edges = boundary
        .loops
        .iter()
        .flatten()
        .map(|r| trims.get(r.trim)?.as_ref().ok())
        .collect::<Option<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let certify = |direction| {
        vertices.iter().all(|&id| {
            points
                .get(id)
                .is_some_and(|&point| point_inside_halfspace(point, center, direction, margin))
        }) && edges
            .iter()
            .all(|edge| curve_inside_halfspace(edge, center, direction, margin))
    };
    if let Some(direction) = separator(&vectors, margin)
        && certify(direction)
    {
        return Some(normal_basis(direction).0);
    }
    // Trim geometry can move the best separator away from the source
    // vertex hull. Try its exact rational control hull as additional
    // constraints, still using the independent continuous curve proof.
    for edge in &edges {
        let curve = edge.curve().try_into_homogeneous_bspline_curve()?;
        for p in curve.control_points() {
            if p.w <= 0.0 || !p.w.is_finite() {
                return None;
            }
            vectors.push(Point3::new(p.x / p.w, p.y / p.w, p.z / p.w) - center);
        }
    }
    let direction = separator(&vectors, margin)?;
    certify(direction).then(|| normal_basis(direction).0)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn separating_direction_is_not_the_sample_centroid() {
        let mut points = vec![Vector3::new(1.0, 1.0, 0.0); 80];
        points.push(Vector3::new(-1.0, 1.0, 0.0));
        points.push(Vector3::new(-1.0, 0.2, 0.0));
        let direction = separator(&points, 1.0e-7);
        assert!(direction.is_some_and(|n| points.iter().all(|p| p.dot(n) > 1.0e-7)));
        points.push(Vector3::new(0.0, -1.0, 0.0));
        assert!(separator(&points, 1.0e-7).is_none());
    }
}
