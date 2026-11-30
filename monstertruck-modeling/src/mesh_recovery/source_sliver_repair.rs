//! Explicit, source-uncertainty-bounded cancellation of thin triangle seams.
//!
//! Replace the pair of a sliver and its opposite long-edge facet by a
//! subdivision of that facet through the observed middle vertex. The
//! complete external oriented edge chain is unchanged. No vertex is moved,
//! and no unrelated nearby vertices are welded.
use super::{
    AnalyticRecoveryError, NativeRecoveryOptions,
    candidate_mesh::assemble,
    edge_key,
    interval::affine_segment_distance,
    planar_triangulation as planar,
    source_boundary_completion::{manifold_links, subdivide_observed_facet},
    source_edge_incidence, welded_source_polygons,
};
use crate::{InnerSpace, Point3};
use monstertruck_mesh::PolygonMesh;
use rustc_hash::{FxHashMap, FxHashSet};

/// One source-local seam normalization transaction.
#[derive(Clone, Debug)]
pub struct SourceSliverRepair {
    /// Original narrow triangle ID, removed by the transaction.
    pub removed_polygon: usize,
    /// Original opposite polygon, subdivided using the narrow triangle vertex.
    pub subdivided_polygon: usize,
    /// Directed long-edge coordinates of the removed triangle.
    pub long_edge: [Point3; 2],
    /// Existing narrow triangle vertex, preserved in the candidate.
    pub inserted_vertex: Point3,
    /// Bidirectional distance upper bound between the old and new local domains.
    pub deviation: f64,
}

struct Proposal {
    evidence: SourceSliverRepair,
    replacement: Vec<[usize; 3]>,
    vertices: Vec<usize>,
}

/// Explicit normalization of disjoint source seam patches.
#[derive(Debug)]
pub struct SourceSliverCandidate {
    mesh: PolygonMesh,
    polygon_origins: Vec<usize>,
    repairs: Vec<SourceSliverRepair>,
    deviation: f64,
}

impl SourceSliverCandidate {
    /// Candidate with unchanged original vertex positions.
    #[must_use = "use only as an explicit source uncertainty hypothesis"]
    pub const fn mesh(&self) -> &PolygonMesh { &self.mesh }

    /// Original source polygon owning each candidate polygon.
    #[must_use = "retain original polygon provenance"]
    pub fn polygon_origins(&self) -> &[usize] { &self.polygon_origins }

    /// Source polygons removed and subdivided, and local bounds.
    #[must_use = "account for every removed original polygon"]
    pub fn repairs(&self) -> &[SourceSliverRepair] { &self.repairs }

    /// Maximum bound over disjoint source patch replacements.
    #[must_use = "reserve this bound before further recovery"]
    pub const fn deviation(&self) -> f64 { self.deviation }

    /// Reserve the physical source change before native reconstruction.
    /// # Errors
    /// Invalid or insufficient declared source allowance.
    pub fn remaining_recovery_options(
        &self,
        options: &NativeRecoveryOptions,
    ) -> Result<NativeRecoveryOptions, AnalyticRecoveryError> {
        options.reserve_repair_allowance(self.deviation)
    }
}

fn regular_closed(incidence: &super::EdgeIncidence) -> bool {
    incidence
        .values()
        .all(|uses| matches!(uses.as_slice(), [a,b] if a.0 != b.0 && a.1 != b.1))
}

fn proposal(
    positions: &[Point3],
    polygons: &[Vec<usize>],
    incidence: &super::EdgeIncidence,
    polygon: usize,
    uncertainty: f64,
) -> Option<Proposal> {
    let ring = &polygons[polygon];
    if ring.len() != 3 {
        return None;
    }
    // Use the longest edge, so a valid projection is in its interior.
    let (start, end) = planar::edges(ring).max_by(|&(a, b), &(c, d)| {
        (positions[b] - positions[a])
            .magnitude2()
            .total_cmp(&(positions[d] - positions[c]).magnitude2())
    })?;
    let vertex = *ring.iter().find(|&&id| id != start && id != end)?;
    let [a, b, c] = [start, end, vertex].map(|id| positions[id]);
    let delta = b - a;
    let parameter = (c - a).dot(delta) / delta.magnitude2();
    let height = affine_segment_distance(a, b, c, parameter)?;
    if height > uncertainty {
        return None;
    }
    let (key, forward) = edge_key(start, end);
    let uses = incidence.get(&key)?;
    let &(neighbor, _) = uses
        .iter()
        .find(|&&(id, direction)| id != polygon && direction != forward)?;
    let (replacement, bound) = subdivide_observed_facet(
        positions,
        &polygons[neighbor],
        neighbor,
        [end, start],
        vertex,
        uncertainty,
    )?;
    // The old sliver is within height of its affine collapsed baseline.
    // The replacement subdivided facet is within bound of the original
    // neighbor, including that baseline. This gives a conservative
    // bidirectional union bound without assuming the sliver is zero area.
    let deviation = (height + bound).next_up();
    if !deviation.is_finite() || deviation > uncertainty {
        return None;
    }
    // Check identical oriented patch boundary, including the two short
    // edges of the original sliver. No new outside incidence is allowed.
    let before = planar::boundary([ring.as_slice(), polygons[neighbor].as_slice()].into_iter())?;
    let after = planar::boundary(replacement.iter().map(<[usize; 3]>::as_slice))?;
    if before.len() != 1
        || after.len() != 1
        || planar::edges(&before[0]).collect::<FxHashSet<_>>()
            != planar::edges(&after[0]).collect::<FxHashSet<_>>()
    {
        return None;
    }
    let vertices = ring.iter().chain(&polygons[neighbor]).copied().collect();
    Some(Proposal {
        evidence: SourceSliverRepair {
            removed_polygon: polygon,
            subdivided_polygon: neighbor,
            long_edge: [a, b],
            inserted_vertex: c,
            deviation,
        },
        replacement,
        vertices,
    })
}

/// Propose bounded thin-triangle seam normalization on a regular closed mesh.
///
/// The caller supplies declared positional uncertainty, not a tessellation
/// chord budget or a fitted scale. Only disjoint, oriented two-facet disks
/// with preserved external boundaries are replaced. Ambiguous overlapping
/// transactions remain unchanged and may be reconsidered in another pass.
/// This is an explicit hypothesis, not a proof of the original CAD intent.
/// # Errors
/// Invalid uncertainty, source coordinates or vertex indices.
pub fn source_sliver_candidate(
    mesh: &PolygonMesh,
    positional_uncertainty: f64,
) -> Result<Option<SourceSliverCandidate>, AnalyticRecoveryError> {
    if !positional_uncertainty.is_finite() || positional_uncertainty <= 0.0 {
        return Err(AnalyticRecoveryError::InvalidOptions);
    }
    let (positions, polygons) = welded_source_polygons(mesh)?;
    if polygons
        .iter()
        .any(|r| r.len() < 3 || r.iter().copied().collect::<FxHashSet<_>>().len() != r.len())
    {
        return Ok(None);
    }
    let incidence = source_edge_incidence(polygons.iter().map(Vec::as_slice));
    if !regular_closed(&incidence) {
        return Ok(None);
    }
    let mut proposals = (0..polygons.len())
        .filter_map(|id| {
            proposal(
                &positions,
                &polygons,
                &incidence,
                id,
                positional_uncertainty,
            )
        })
        .collect::<Vec<_>>();
    proposals.sort_unstable_by(|a, b| {
        a.evidence
            .deviation
            .total_cmp(&b.evidence.deviation)
            .then_with(|| a.evidence.removed_polygon.cmp(&b.evidence.removed_polygon))
    });
    let mut removed = FxHashSet::default();
    let mut replaced = FxHashMap::default();
    let mut affected = FxHashSet::default();
    let mut repairs = Vec::new();
    let mut deviation = 0.0_f64;
    for p in proposals {
        let [a, b] = [p.evidence.removed_polygon, p.evidence.subdivided_polygon];
        if [a, b]
            .into_iter()
            .any(|id| removed.contains(&id) || replaced.contains_key(&id))
        {
            continue;
        }
        removed.insert(a);
        replaced.insert(b, p.replacement);
        affected.extend(p.vertices);
        deviation = deviation.max(p.evidence.deviation);
        repairs.push(p.evidence);
    }
    if repairs.is_empty() {
        return Ok(None);
    }
    let source = polygons
        .iter()
        .enumerate()
        .map(|(i, r)| (r.clone(), i))
        .collect::<Vec<_>>();
    if !manifold_links(&source, &affected) {
        return Ok(None);
    }
    let mut faces = Vec::new();
    for (ring, id) in source {
        if removed.contains(&id) {
            continue;
        }
        if let Some(children) = replaced.remove(&id) {
            faces.extend(children.into_iter().map(|t| (t.to_vec(), id)));
        } else {
            faces.push((ring, id));
        }
    }
    if !regular_closed(&source_edge_incidence(
        faces.iter().map(|(r, _)| r.as_slice()),
    )) || !manifold_links(&faces, &affected)
    {
        return Ok(None);
    }
    let (mesh, polygon_origins) = assemble(&positions, faces);
    Ok(Some(SourceSliverCandidate {
        mesh,
        polygon_origins,
        repairs,
        deviation,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::{AnalyticRecoveryOptions, recover_native_mesh};
    use monstertruck_mesh::{Faces, StandardAttributes};

    fn thin_seam(height: f64, reverse: bool) -> PolygonMesh {
        let mut faces = vec![
            [0, 2, 1],
            [0, 1, 4],
            [0, 4, 3],
            [4, 1, 3],
            [0, 3, 2],
            [1, 2, 3],
        ];
        if reverse {
            for f in &mut faces {
                f.reverse();
            }
        }
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(2.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                    Point3::new(0.0, 0.0, 1.0),
                    Point3::new(1.0, 0.0, height),
                ],
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    #[test]
    fn bounded_sliver_repair_preserves_vertices_and_original_support()
    -> Result<(), Box<dyn std::error::Error>> {
        let height = 1e-8;
        for reverse in [false, true] {
            let mesh = thin_seam(height, reverse);
            assert!(source_sliver_candidate(&mesh, height * 0.5)?.is_none());
            let repaired = source_sliver_candidate(&mesh, 1e-6)?.ok_or("bounded sliver")?;
            assert_eq!(repaired.repairs().len(), 1);
            let e = &repaired.repairs()[0];
            assert_eq!(e.removed_polygon, 1);
            assert_eq!(e.subdivided_polygon, 0);
            assert!(repaired.deviation() >= height && repaired.deviation() <= 1e-6);
            assert_eq!(repaired.mesh().positions(), mesh.positions());
            let mut ids = repaired.polygon_origins().to_vec();
            ids.sort_unstable();
            assert_eq!(ids, [0, 0, 2, 3, 4, 5]);
            let options = NativeRecoveryOptions {
                analytic: AnalyticRecoveryOptions {
                    source_chord_budget: Some(1e-3),
                    ..Default::default()
                },
                hybrid: None,
            };
            let remaining = repaired.remaining_recovery_options(&options)?;
            assert!(remaining.analytic.source_chord_budget.ok_or("budget")? < 1e-3);
            // The output is a closed source shell even though the retained
            // narrow offset is not silently projected onto the old edge.
            let (_, faces) = welded_source_polygons(repaired.mesh())?;
            assert!(regular_closed(&source_edge_incidence(
                faces.iter().map(Vec::as_slice)
            )));
            let result = recover_native_mesh(repaired.mesh(), &remaining, |_| {})?;
            assert!(result.shell.is_some());
        }
        Ok(())
    }
}
