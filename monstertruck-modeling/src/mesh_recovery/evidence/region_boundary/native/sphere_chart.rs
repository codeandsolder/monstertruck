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

// Propose a cap axis from the directed vector area of its source rim.
// This does not assume the native rim is circular or even planar. The
// candidate is only used by the continuous cap planner, which independently
// proves the winding, regularity, simplicity, source coverage and seams.
pub(super) fn rim_axis(
    center: Point3,
    boundary: &RegionTrimLoops,
    graph: &super::SharedTrimGraph,
    points: &[Point3],
) -> Option<Vector3> {
    let [cycle] = boundary.loops.as_slice() else {
        return None;
    };
    let mut area = Vector3::new(0.0, 0.0, 0.0);
    for reference in cycle {
        let trim = graph.trims.get(reference.trim)?;
        for edge in &trim.source_edges {
            let [a, b] = edge.vertices;
            let cross = (*points.get(a)? - center).cross(*points.get(b)? - center);
            area += if reference.reversed { -cross } else { cross };
        }
    }
    let magnitude = area.magnitude();
    (magnitude.is_finite() && magnitude > 0.0).then(|| area / magnitude)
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
    let source_and_native = vertices
        .iter()
        .map(|&id| Some([*evidence.source.positions.get(id)?, *points.get(id)?]))
        .collect::<Option<Vec<_>>>()?;
    let mut vectors = source_and_native
        .iter()
        .flatten()
        .map(|point| *point - center)
        .collect::<Vec<_>>();
    let edges = boundary
        .loops
        .iter()
        .flatten()
        .map(|r| {
            trims
                .get(r.trim)?
                .as_ref()
                .ok()
                .filter(|edges| !edges.is_empty())
        })
        .collect::<Option<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let certify = |direction| {
        source_and_native
            .iter()
            .flatten()
            .all(|&point| point_inside_halfspace(point, center, direction, margin))
            && edges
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
    fn reconciled_octant_cannot_hide_antipodal_source_vertices()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::{
            Curve, builder,
            mesh_recovery::{EvidenceOptions, OrientedTrim, analyze_mesh_evidence},
        };
        use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};
        let source = [
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let reconciled = [
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        ];
        let make_evidence =
            |positions: [Point3; 3]| -> Result<MeshEvidence, Box<dyn std::error::Error>> {
                let mesh = PolygonMesh::new(
                    StandardAttributes {
                        positions: positions.to_vec(),
                        ..Default::default()
                    },
                    Faces::from_iter([[0, 1, 2]]),
                )?;
                Ok(analyze_mesh_evidence(&mesh, EvidenceOptions::default())?)
            };
        let mut evidence = make_evidence(source)?;
        let positions = evidence
            .source
            .positions
            .iter()
            .map(|point| {
                let index = source
                    .iter()
                    .position(|p| p == point)
                    .ok_or("source point")?;
                Ok(reconciled[index])
            })
            .collect::<Result<Vec<_>, Box<dyn std::error::Error>>>()?;
        let vertices = builder::vertices(reconciled);
        let center = Point3::new(0.0, 0.0, 0.0);
        let edges = (0..3)
            .map(|id| {
                let next = (id + 1) % 3;
                let middle =
                    center + ((reconciled[id] - center) + (reconciled[next] - center)).normalize();
                builder::circle_arc::<Curve>(&vertices[id], &vertices[next], middle)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let boundary = RegionTrimLoops {
            loops: vec![vec![OrientedTrim {
                trim: 0,
                reversed: false,
            }]],
            pinched_vertices: Vec::new(),
        };
        let trims = [Ok(edges)];
        let supports = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        assert!(
            compact_axis(
                center, &boundary, &trims, &evidence, &supports, &positions, 1.0e-8
            )
            .is_none()
        );
        // The same native octant and ownership really do admit a compact
        // chart when the source positions also lie in that octant.
        std::sync::Arc::make_mut(&mut evidence.source).positions =
            std::sync::Arc::new(positions.clone());
        assert!(
            compact_axis(
                center, &boundary, &trims, &evidence, &supports, &positions, 1.0e-8
            )
            .is_some()
        );
        Ok(())
    }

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
