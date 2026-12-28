//! Partition recovery work only at certified independent source components.
//! Source points and polygon cycles are preserved exactly. Use the same
//! closed-chain and contact separation proofs as ordinary source ingestion,
//! including coincident edges and vertices. Retain all unresolved components
//! in a common pool for source repair.

use super::{
    MeshRecoveryError,
    evidence::{SourceProvenance, separate_closed_components},
    input_polygon_from_ids, welded_source_polygons,
};
use crate::{KERNEL_EPSILON, Point3};
use monstertruck_core::disjoint_set::DenseDisjointSet;
use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};
use rustc_hash::FxHashMap;
use std::borrow::Cow;

/// A geometry-only recovery partition with original polygon provenance.
#[derive(Debug)]
pub struct RecoveryMeshComponent<'a> {
    /// Original mesh if no split is needed; otherwise compact geometry with
    /// unchanged positions and directed polygon cycles.
    pub mesh: Cow<'a, PolygonMesh>,
    /// Original polygon index for every local polygon, in local face order.
    pub original_polygons: Vec<usize>,
    /// Every source polygon belongs to an independently closed, consistently
    /// oriented component with a certified nonzero signed volume. This does
    /// not classify material, exclude intersections, or guarantee recovery.
    pub independently_closed: bool,
}

pub(super) fn vertex_groups(vertex_count: usize, polygons: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut groups = DenseDisjointSet::new(polygons.len());
    let mut owner = vec![None; vertex_count];
    for (id, polygon) in polygons.iter().enumerate() {
        for &vertex in polygon {
            if let Some(first) = owner[vertex] {
                groups.union(first, id);
            } else {
                owner[vertex] = Some(id);
            }
        }
    }
    groups.components()
}

// A collapsed or otherwise invalid source facet may need the other
// polygons at its exact-coordinate contacts to certify its repair.
// Keep its entire raw vertex-connected group unresolved, rather than
// dropping the facet or separating it from the evidence it needs.
pub(super) fn certified_partition(
    positions: &mut Vec<Point3>,
    polygons: &[Vec<usize>],
    uncertainty: f64,
) -> Vec<(Vec<usize>, bool)> {
    let original_position_count = positions.len();
    let mut measured = Vec::new();
    let mut provenance = SourceProvenance::empty(polygons.len());
    let mut unresolved = Vec::new();
    for ids in vertex_groups(positions.len(), polygons) {
        let group = ids
            .iter()
            .map(|&id| input_polygon_from_ids(positions, polygons[id].clone(), id, KERNEL_EPSILON))
            .collect::<Result<Vec<_>, _>>();
        match group {
            Ok(group) => {
                measured.extend(group);
                provenance.original_polygon_ids.extend(ids);
            }
            Err(_) => unresolved.extend(ids),
        }
    }
    let closed = separate_closed_components(positions, &mut measured, &mut provenance, uncertainty);
    let normalized = measured
        .into_iter()
        .map(|polygon| polygon.vertices)
        .collect::<Vec<_>>();
    let mut partitions = Vec::new();
    for ids in vertex_groups(positions.len(), &normalized) {
        let independently_closed = ids.iter().all(|&id| closed[id]);
        let mut original = ids
            .into_iter()
            .map(|id| provenance.original_polygon_ids[id])
            .collect::<Vec<_>>();
        original.sort_unstable();
        if independently_closed {
            partitions.push((original, true));
        } else {
            unresolved.extend(original);
        }
    }
    // Contact separation only appends coordinate-identical proof vertices.
    // The returned groups reference original polygons, so the proof-only
    // positions must not leak into the caller's original geometry.
    positions.truncate(original_position_count);
    partitions.sort_unstable_by_key(|(ids, _)| ids[0]);
    if !unresolved.is_empty() || partitions.is_empty() {
        unresolved.sort_unstable();
        partitions.push((unresolved, false));
    }
    partitions
}

// A compact canonical source, not a second polygon mesh. The source
// coordinate table is already exactly welded, and a sorted subsequence
// preserves the face-order provenance used by the public mesh interface.
fn compact_source(
    positions: &[Point3],
    polygons: &[Vec<usize>],
    ids: &[usize],
) -> (Vec<Point3>, Vec<Vec<usize>>) {
    let mut members = ids
        .iter()
        .flat_map(|&id| polygons[id].iter().copied())
        .collect::<Vec<_>>();
    members.sort_unstable();
    members.dedup();
    let local_positions = members.iter().map(|&id| positions[id]).collect();
    let remap = members
        .into_iter()
        .enumerate()
        .map(|(local, global)| (global, local))
        .collect::<FxHashMap<_, _>>();
    let local_polygons = ids
        .iter()
        .map(|&id| polygons[id].iter().map(|vertex| remap[vertex]).collect())
        .collect();
    (local_positions, local_polygons)
}

pub(super) struct WeldedRecoveryComponent {
    pub(super) positions: Vec<Point3>,
    pub(super) polygons: Vec<Vec<usize>>,
    pub(super) original_polygons: Vec<usize>,
    pub(super) independently_closed: bool,
}

// Visit independent canonical components without creating intermediary
// meshes. Preserve all original welded positions when no split is needed,
// exactly as a subsequent full-source ingestion would have done.
pub(super) fn partition_welded_source(
    mut positions: Vec<Point3>,
    mut polygons: Vec<Vec<usize>>,
    uncertainty: f64,
) -> impl ExactSizeIterator<Item = WeldedRecoveryComponent> {
    let partitions = certified_partition(&mut positions, &polygons, uncertainty);
    let whole = partitions.len() == 1;
    partitions
        .into_iter()
        .map(move |(original_polygons, independently_closed)| {
            let (positions, polygons) = if whole {
                (
                    std::mem::take(&mut positions),
                    std::mem::take(&mut polygons),
                )
            } else {
                compact_source(&positions, &polygons, &original_polygons)
            };
            WeldedRecoveryComponent {
                positions,
                polygons,
                original_polygons,
                independently_closed,
            }
        })
}

/// Separate independently closed source components before global carrier
/// discovery.
///
/// Exact-coordinate incidence and closed-chain contact separation use the
/// ordinary source normalization proof, not tolerance welding or CAD labels.
/// Unresolved, degenerate and zero-volume source groups stay together for
/// source repair. Disconnected native shells need not be material solids.
/// Positive positional uncertainty constrains competing shell assignments;
/// zero uses exact-coordinate proofs only.
///
/// # Errors
/// Returns the original source-ingestion error for nonfinite coordinates or
/// invalid source position indices, or an invalid uncertainty.
pub fn partition_recovery_mesh(
    mesh: &PolygonMesh,
    source_position_uncertainty: f64,
) -> Result<Vec<RecoveryMeshComponent<'_>>, MeshRecoveryError> {
    if !source_position_uncertainty.is_finite() || source_position_uncertainty < 0.0 {
        return Err(MeshRecoveryError::InvalidTolerance);
    }
    let (positions, polygons) = welded_source_polygons(mesh)?;
    let partitions = partition_welded_source(positions, polygons, source_position_uncertainty);
    let whole = partitions.len() == 1;
    Ok(partitions
        .map(|part| RecoveryMeshComponent {
            mesh: if whole {
                Cow::Borrowed(mesh)
            } else {
                // Each index was allocated together with its position. The
                // original polygon order is triangles, quads, then remaining
                // n-gons; a sorted subsequence retains the local mapping.
                Cow::Owned(PolygonMesh::new_unchecked(
                    StandardAttributes {
                        positions: part.positions,
                        ..Default::default()
                    },
                    Faces::from_iter(part.polygons),
                ))
            },
            original_polygons: part.original_polygons,
            independently_closed: part.independently_closed,
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Shell,
        mesh_recovery::{AnalyticRecoveryOptions, recover_analytic_mesh},
    };
    use monstertruck_topology::shell::ShellCondition;

    fn tetrahedron(offset: f64, reversed: bool) -> PolygonMesh {
        let points = [
            Point3::new(offset, 0.0, 0.0),
            Point3::new(offset + 1.0, 0.0, 0.0),
            Point3::new(offset, 1.0, 0.0),
            Point3::new(offset, 0.0, 1.0),
        ];
        let mut faces = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
        if reversed {
            for face in &mut faces {
                face.reverse();
            }
        }
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: points.to_vec(),
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    #[test]
    fn disjoint_closed_components_preserve_source_cycles_and_inward_winding()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut mesh = tetrahedron(0.0, false);
        mesh.merge(tetrahedron(3.0, true));
        let parts = partition_recovery_mesh(&mesh, 0.0)?;
        assert_eq!(parts.len(), 2);
        let mut shell = Shell::new();
        let original = mesh.face_iter().collect::<Vec<_>>();
        for part in parts {
            assert!(part.independently_closed);
            assert_eq!(part.original_polygons.len(), 4);
            for (local, source) in part.mesh.face_iter().zip(&part.original_polygons) {
                let a = local
                    .iter()
                    .map(|v| part.mesh.positions()[v.pos])
                    .collect::<Vec<_>>();
                let b = original[*source]
                    .iter()
                    .map(|v| mesh.positions()[v.pos])
                    .collect::<Vec<_>>();
                assert_eq!(a, b);
            }
            let recovery = recover_analytic_mesh(&part.mesh, &AnalyticRecoveryOptions::default())?;
            shell.append(&mut recovery.complete_shell().ok_or("native component")?);
        }
        assert_eq!(shell.shell_condition(), ShellCondition::Closed);
        assert_eq!(shell.connected_components().len(), 2);
        Ok(())
    }

    #[test]
    fn exact_edge_contact_separates_certified_closed_chains()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut mesh = tetrahedron(0.0, false);
        // Rotate a second tetrahedron 180 degrees about the shared x-axis.
        // Its interior lies on the opposite side of the common edge.
        let mut other = tetrahedron(0.0, false);
        for p in other.positions_mut() {
            p.y = -p.y;
            p.z = -p.z;
        }
        mesh.merge(other);
        let parts = partition_recovery_mesh(&mesh, 0.0)?;
        assert_eq!(parts.len(), 2);
        assert!(parts.iter().all(|part| part.independently_closed));
        assert_eq!(parts[0].original_polygons, [0, 1, 2, 3]);
        assert_eq!(parts[1].original_polygons, [4, 5, 6, 7]);
        Ok(())
    }

    #[test]
    fn collapsed_contact_group_retains_original_repair_evidence()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut mesh = tetrahedron(0.0, false);
        mesh.merge(PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: vec![
                    Point3::new(0., 0., 0.),
                    Point3::new(0.5, 0., 0.),
                    Point3::new(1., 0., 0.),
                ],
                ..Default::default()
            },
            Faces::from_iter([[0, 1, 2]]),
        ));
        mesh.merge(tetrahedron(3.0, false));
        let parts = partition_recovery_mesh(&mesh, 0.0)?;
        assert_eq!(parts.len(), 2);
        assert!(parts[0].independently_closed);
        assert_eq!(parts[0].original_polygons, [5, 6, 7, 8]);
        assert!(!parts[1].independently_closed);
        assert_eq!(parts[1].original_polygons, [0, 1, 2, 3, 4]);
        Ok(())
    }

    #[test]
    fn touching_closed_vertices_separate_while_unresolved_groups_stay_together()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut touching = tetrahedron(0.0, false);
        touching.merge(tetrahedron(1.0, false));
        let parts = partition_recovery_mesh(&touching, 0.0)?;
        assert_eq!(parts.len(), 2);
        assert!(parts.iter().all(|part| part.independently_closed));
        assert!(parts.iter().all(|part| part.original_polygons.len() == 4));
        let mut mixed = tetrahedron(0.0, false);
        let open = |x| {
            PolygonMesh::new_unchecked(
                StandardAttributes {
                    positions: vec![
                        Point3::new(x, 0., 0.),
                        Point3::new(x + 1., 0., 0.),
                        Point3::new(x, 1., 0.),
                    ],
                    ..Default::default()
                },
                Faces::from_iter([[0, 1, 2]]),
            )
        };
        mixed.merge(open(4.));
        mixed.merge(open(8.));
        let parts = partition_recovery_mesh(&mixed, 0.0)?;
        assert_eq!(parts.len(), 2);
        assert!(parts[0].independently_closed);
        assert!(!parts[1].independently_closed);
        assert_eq!(parts[1].original_polygons, vec![4, 5]);
        Ok(())
    }
}
