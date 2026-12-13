//! Optional cancellation of coincident, oppositely oriented planar sheets.
//! This preserves the oriented surface chain, not the original CAD topology:
//! an undersampled feature may have collapsed to a zero-thickness ribbon.
//! Never infer its missing width, profile or volume from cancellation.

use super::super::{
    EdgeIncidence, EdgeKey, InputPolygon, MeshRecoveryError, edge_key, input_polygon_from_ids,
};
use super::{EvidenceOptions, MeshEvidence, analyze_welded_evidence, validate_evidence_options};
use crate::{InnerSpace, KERNEL_EPSILON};
use std::collections::{BTreeMap, BTreeSet};

/// An oppositely oriented pair of source planar sheets with the same
/// geometric support and identical reverse directed boundary.
#[derive(Clone, Debug)]
pub struct CanceledSourceSheet {
    /// Source polygon IDs on each side before normalization.
    pub sides: [Vec<usize>; 2],
    /// Ambiguous original edges whose incidence this cancellation resolves.
    pub resolved_edges: Vec<[usize; 2]>,
    /// Largest source vertex residual from the common plane.
    pub max_plane_residual: f64,
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct SheetKey {
    boundary: Vec<EdgeKey>,
}
struct Sheet {
    support: usize,
    directions: Vec<bool>,
    vertices: Vec<usize>,
}

impl MeshEvidence {
    /// Cancel uniquely paired opposite planar sheets that have identical
    /// polygonal support domains and cause ambiguous source incidence.
    /// The input remains immutable. No vertices move, and no new open
    /// edges or ambiguous edges may be introduced. This is an opt-in
    /// oriented-chain simplification, not a certificate of the intended
    /// solid topology. An actual missing feature is not reconstructed.
    ///
    /// # Errors
    /// Invalid options or inconsistent source polygon references.
    pub fn normalize_coincident_sheets(
        &self,
        options: EvidenceOptions,
    ) -> Result<Option<Self>, MeshRecoveryError> {
        validate_evidence_options(options)?;
        if self.source.non_manifold_edge_count == 0 {
            return Ok(None);
        }
        if self.source_planar_support.len() != self.source.polygon_count() {
            return Err(MeshRecoveryError::InvalidEvidenceOptions);
        }
        let polygons = (0..self.source_planar_support.len())
            .map(|id| {
                let ids = self
                    .source_polygon_vertices(id)
                    .ok_or(MeshRecoveryError::DegeneratePolygon(id))?;
                input_polygon_from_ids(&self.source.positions, ids.to_vec(), id, KERNEL_EPSILON)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let incidence = self.source.incidence();
        let mut groups = BTreeMap::<SheetKey, Vec<Sheet>>::new();
        let incident_supports = incidence
            .values()
            .filter(|uses| uses.len() > 2)
            .flat_map(|uses| {
                uses.iter()
                    .map(|&(polygon, _)| self.source_planar_support[polygon])
            })
            .collect::<BTreeSet<_>>();
        for support in incident_supports {
            if let Some((key, sheet)) = sheet_key(self, support, &polygons, incidence) {
                groups.entry(key).or_default().push(sheet);
            }
        }
        let mut canceled_sheets = Vec::new();
        let mut removed = BTreeSet::new();
        for sheets in groups.into_values() {
            let [a, b] = sheets.as_slice() else {
                continue;
            };
            if !a.directions.iter().zip(&b.directions).all(|(a, b)| a != b) {
                continue;
            }
            let first = &self.planar_supports[a.support];
            let second = &self.planar_supports[b.support];
            if first.normal.dot(second.normal) >= 0.0 {
                continue;
            }
            // Exact common boundary samples anchor the plane. Every
            // interior vertex of either triangulation must also lie on
            // it within numerical resolution; nearby displaced sheets
            // cannot be paired by this operation.
            let residual = a
                .vertices
                .iter()
                .chain(&b.vertices)
                .map(|&id| {
                    (self.source.positions[id] - first.origin)
                        .dot(first.normal)
                        .abs()
                })
                .fold(0.0_f64, f64::max);
            if residual > KERNEL_EPSILON.min(options.planar_support.distance_tolerance) {
                continue;
            }
            let pair = first
                .source_face_indices
                .iter()
                .chain(&second.source_face_indices)
                .copied()
                .collect::<BTreeSet<_>>();
            let Some(resolved_edges) = cancellation_edges(&polygons, incidence, &pair, &removed)
            else {
                continue;
            };
            removed.extend(pair);
            canceled_sheets.push(CanceledSourceSheet {
                sides: [
                    first
                        .source_face_indices
                        .iter()
                        .map(|&id| self.source.provenance.original_polygon_ids[id])
                        .collect(),
                    second
                        .source_face_indices
                        .iter()
                        .map(|&id| self.source.provenance.original_polygon_ids[id])
                        .collect(),
                ],
                resolved_edges,
                max_plane_residual: residual,
            });
        }
        if canceled_sheets.is_empty() {
            return Ok(None);
        }
        let (original_polygon_ids, retained): (Vec<_>, Vec<_>) = polygons
            .into_iter()
            .enumerate()
            .filter(|(id, _)| !removed.contains(id))
            .map(|(id, polygon)| (self.source.provenance.original_polygon_ids[id], polygon))
            .unzip();
        let mut provenance = self.source.provenance.clone();
        provenance.original_polygon_ids = original_polygon_ids;
        provenance.canceled_sheets.extend(canceled_sheets);
        Ok(Some(analyze_welded_evidence(
            self.source.positions.clone(),
            &retained,
            options,
            provenance,
        )))
    }
}

// For a compact oriented planar chain its directed boundary determines
// its signed coverage. Require a consistently oriented manifold interior,
// the exact reverse boundary, and coplanarity of every vertex; this
// also handles differing triangulations of the same planar sheet.
fn sheet_key(
    evidence: &MeshEvidence,
    support: usize,
    polygons: &[InputPolygon],
    incidence: &EdgeIncidence,
) -> Option<(SheetKey, Sheet)> {
    let region = &evidence.planar_supports[support];
    let mut vertices = BTreeSet::new();
    let mut edges = BTreeMap::<EdgeKey, Vec<bool>>::new();
    for &id in &region.source_face_indices {
        let ids = &polygons[id].vertices;
        vertices.extend(ids.iter().copied());
        for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
            let (key, direction) = edge_key(a, b);
            edges.entry(key).or_default().push(direction);
        }
    }
    let mut boundary = Vec::new();
    let mut directions = Vec::new();
    for (key, uses) in edges {
        match uses.as_slice() {
            [forward] => {
                boundary.push(key);
                directions.push(*forward);
            }
            [a, b] if a != b => {}
            _ => return None,
        }
    }
    if boundary.is_empty()
        || !boundary
            .iter()
            .any(|key| incidence.get(key).is_some_and(|u| u.len() > 2))
    {
        return None;
    }
    Some((
        SheetKey { boundary },
        Sheet {
            support,
            directions,
            vertices: vertices.into_iter().collect(),
        },
    ))
}

// Test the entire affected incidence transaction. No additional geometric
// boundaries or nonmanifold contacts may be introduced by cancellation.
fn cancellation_edges(
    polygons: &[InputPolygon],
    incidence: &EdgeIncidence,
    pair: &BTreeSet<usize>,
    removed: &BTreeSet<usize>,
) -> Option<Vec<EdgeKey>> {
    let keys = pair
        .iter()
        .flat_map(|&id| {
            let ids = &polygons[id].vertices;
            ids.iter()
                .zip(ids.iter().cycle().skip(1))
                .map(|(&a, &b)| edge_key(a, b).0)
        })
        .collect::<BTreeSet<_>>();
    let mut resolved = Vec::new();
    for key in keys {
        let before = incidence
            .get(&key)?
            .iter()
            .filter(|(id, _)| !removed.contains(id))
            .copied()
            .collect::<Vec<_>>();
        let after = before
            .iter()
            .filter(|(id, _)| !pair.contains(id))
            .copied()
            .collect::<Vec<_>>();
        match after.as_slice() {
            [] if before.len() >= 2 => {}
            [single] if before.as_slice() == [*single] => {}
            [a, b] if a.1 != b.1 => {
                if before.len() > 2 {
                    resolved.push(key);
                }
            }
            _ => return None,
        }
        if after.is_empty() && before.len() > 2 {
            resolved.push(key);
        }
    }
    (!resolved.is_empty()).then_some(resolved)
}

#[cfg(test)]
mod tests {
    use super::super::analyze_mesh_evidence;
    use super::*;
    use crate::Point3;
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    #[test]
    fn cancels_differently_triangulated_opposite_sheet_attached_to_a_plane()
    -> Result<(), Box<dyn std::error::Error>> {
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                    Point3::new(0.0, -1.0, 0.0),
                    Point3::new(0.0, 0.0, 1.0),
                    Point3::new(1.0, 0.0, 1.0),
                ],
                ..Default::default()
            },
            Faces::from_iter([
                [0, 1, 2],
                [1, 0, 3],
                [0, 1, 4],
                [1, 5, 4],
                [1, 0, 5],
                [0, 4, 5],
            ]),
        )?;
        let options = EvidenceOptions::default();
        let source = analyze_mesh_evidence(&mesh, options)?;
        assert_eq!(source.source.non_manifold_edge_count, 1);
        let result = source
            .normalize_coincident_sheets(options)?
            .ok_or("cancel pair")?;
        assert_eq!(result.source.provenance.original_polygon_ids, vec![0, 1]);
        assert_eq!(result.source.non_manifold_edge_count, 0);
        assert_eq!(result.planar_supports.len(), 1);
        assert_eq!(result.source.provenance.canceled_sheets.len(), 1);
        assert_eq!(source.source_planar_support.len(), 6);
        Ok(())
    }

    #[test]
    fn sheet_cancellation_composes_original_ids_with_collapsed_facets()
    -> Result<(), Box<dyn std::error::Error>> {
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                    Point3::new(0.0, -1.0, 0.0),
                    Point3::new(0.0, 0.0, 1.0),
                    Point3::new(1.0, 0.0, 1.0),
                    Point3::new(2.0, 2.0, 2.0),
                    Point3::new(3.0, 3.0, 3.0),
                    Point3::new(4.0, 4.0, 4.0),
                ],
                ..Default::default()
            },
            Faces::from_iter([
                [6, 7, 8],
                [0, 1, 2],
                [1, 0, 3],
                [0, 1, 4],
                [1, 5, 4],
                [1, 0, 5],
                [0, 4, 5],
            ]),
        )?;
        let options = EvidenceOptions::default();
        let source = analyze_mesh_evidence(&mesh, options)?;
        let result = source
            .normalize_coincident_sheets(options)?
            .ok_or("canceled sheets")?;
        let provenance = &result.source.provenance;
        assert_eq!(provenance.original_polygon_count, 7);
        assert_eq!(provenance.original_polygon_ids, [1, 2]);
        assert_eq!(provenance.collapsed_facets.len(), 1);
        assert_eq!(provenance.collapsed_facets[0].polygon, 0);
        let mut canceled = provenance
            .canceled_sheets
            .iter()
            .flat_map(|s| s.sides.iter().flatten().copied())
            .collect::<Vec<_>>();
        canceled.sort_unstable();
        assert_eq!(canceled, [3, 4, 5, 6]);
        let refined = result.refine_source_facets(&[0])?;
        assert_eq!(
            refined.source.provenance.original_polygon_ids,
            provenance.original_polygon_ids
        );
        assert_eq!(
            refined.source.provenance.collapsed_facets,
            provenance.collapsed_facets
        );
        Ok(())
    }

    #[test]
    fn retains_ambiguous_noncoincident_faces_and_unattached_reverse_sheets()
    -> Result<(), Box<dyn std::error::Error>> {
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                    Point3::new(0.0, -1.0, 0.0),
                    Point3::new(0.0, 0.0, 1.0),
                    Point3::new(0.0, 0.0, -1.0),
                ],
                ..Default::default()
            },
            Faces::from_iter([[0, 1, 2], [1, 0, 3], [0, 1, 4], [1, 0, 5]]),
        )?;
        let options = EvidenceOptions::default();
        let source = analyze_mesh_evidence(&mesh, options)?;
        assert!(source.normalize_coincident_sheets(options)?.is_none());
        Ok(())
    }
}
