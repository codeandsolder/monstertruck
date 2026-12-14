//! Repair inconsistent source winding without changing the polygonal locus.
//! Exact two-use edges give parity constraints. Each connected constraint
//! component has two complementary assignments; use the unique one that
//! reverses fewer original polygons, without inferring material orientation.

use super::{MeshRecoveryError, source_edge_incidence, welded_source_polygons};
use monstertruck_mesh::PolygonMesh;
use rustc_hash::FxHashSet;
use std::{borrow::Cow, collections::VecDeque};

/// Source winding repair with original polygon indices in face-iterator order.
#[derive(Debug)]
pub struct SourceWindingRepair<'a> {
    /// Original mesh if unchanged, otherwise the same mesh with corrected cycles.
    pub mesh: Cow<'a, PolygonMesh>,
    /// Original polygons whose winding was reversed. No vertices move.
    pub reversed_polygons: Vec<usize>,
    /// Inconsistent constraint components for which the source does not give
    /// a unique minimum reversal, or which touch an ambiguous edge or facet.
    /// These components are left entirely unchanged.
    pub unresolved_polygons: Vec<usize>,
}

/// Correct locally inconsistent source polygon winding using only exact
/// coordinate incidence and a unique minimum number of reversals.
///
/// Open components can be repaired, but remain open.
/// Consistent inward-oriented
/// components remain inward-oriented; this is not material classification.
/// Nonmanifold contacts and contradictory or tied parity assignments are
/// not arbitrarily resolved. Polygon IDs, all coordinates and authored
/// attributes are preserved. No geometric approximation budget is consumed.
///
/// # Errors
/// A source position is nonfinite or a polygon references an invalid position.
pub fn repair_source_winding(
    mesh: &PolygonMesh,
) -> Result<SourceWindingRepair<'_>, MeshRecoveryError> {
    let (_, polygons) = welded_source_polygons(mesh)?;
    let plan = winding_plan(&polygons);
    Ok(SourceWindingRepair {
        mesh: plan.apply_mesh(mesh),
        reversed_polygons: plan.reversed_polygons,
        unresolved_polygons: plan.unresolved_polygons,
    })
}

/// Winding constraints depend only on the exactly welded polygon cycles.
/// Keep their solution independent of materializing a corrected mesh.
#[derive(Default)]
pub(super) struct WindingPlan {
    pub(super) reversed_polygons: Vec<usize>,
    pub(super) unresolved_polygons: Vec<usize>,
}

impl WindingPlan {
    pub(super) fn apply<'a, T: 'a>(&self, cycles: impl IntoIterator<Item = &'a mut [T]>) {
        let mut reversed = self.reversed_polygons.iter().copied().peekable();
        for (id, cycle) in cycles.into_iter().enumerate() {
            let Some(&next) = reversed.peek() else { break };
            if next == id {
                // Keep the first corner: even a nonplanar polygon retains
                // exactly the same fan triangles, with opposite orientation.
                cycle[1..].reverse();
                let _ = reversed.next();
            }
        }
    }

    pub(super) fn apply_mesh<'a>(&self, mesh: &'a PolygonMesh) -> Cow<'a, PolygonMesh> {
        if self.reversed_polygons.is_empty() {
            return Cow::Borrowed(mesh);
        }
        let mut fixed = mesh.clone();
        self.apply(fixed.face_iter_mut());
        Cow::Owned(fixed)
    }
}

pub(super) fn winding_plan(polygons: &[Vec<usize>]) -> WindingPlan {
    let incidence = source_edge_incidence(polygons.iter().map(Vec::as_slice));
    let mut seeds = Vec::new();
    for uses in incidence.values() {
        if let [a, b] = uses.as_slice()
            && a.0 != b.0
            && a.1 == b.1
        {
            seeds.push(a.0);
        }
    }
    let mut report = WindingPlan::default();
    if seeds.is_empty() {
        return report;
    }

    // Only regular two-use edges constrain orientation. Ambiguous uses
    // block any affected component rather than implicitly selecting a pair.
    let mut neighbors = vec![Vec::new(); polygons.len()];
    let mut blocked = vec![false; polygons.len()];
    for (id, polygon) in polygons.iter().enumerate() {
        let distinct = polygon.iter().copied().collect::<FxHashSet<_>>();
        blocked[id] = polygon.len() < 3 || distinct.len() != polygon.len();
    }
    for uses in incidence.values() {
        match uses.as_slice() {
            [a, b] if a.0 != b.0 => {
                let different = a.1 == b.1;
                neighbors[a.0].push((b.0, different));
                neighbors[b.0].push((a.0, different));
            }
            [_] => {}
            _ => {
                for &(id, _) in uses {
                    blocked[id] = true;
                }
            }
        }
    }

    let mut parity = vec![None; polygons.len()];
    let mut queue = VecDeque::new();
    for seed in seeds {
        if parity[seed].is_some() {
            continue;
        }
        let mut component = Vec::new();
        let mut consistent = true;
        let mut ones = 0;
        parity[seed] = Some(false);
        queue.push_back((seed, false));
        while let Some((id, flip)) = queue.pop_front() {
            component.push(id);
            ones += usize::from(flip);
            consistent &= !blocked[id];
            for &(neighbor, different) in &neighbors[id] {
                let expected = flip ^ different;
                if let Some(previous) = parity[neighbor] {
                    consistent &= previous == expected;
                } else {
                    parity[neighbor] = Some(expected);
                    queue.push_back((neighbor, expected));
                }
            }
        }
        let zeros = component.len() - ones;
        if !consistent || ones == zeros {
            report.unresolved_polygons.extend(component);
            continue;
        }
        let invert = ones > zeros;
        report.reversed_polygons.extend(
            component
                .into_iter()
                .filter(|&id| parity[id] == Some(!invert)),
        );
    }
    report.reversed_polygons.sort_unstable();
    report.unresolved_polygons.sort_unstable();
    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Point3;
    use monstertruck_mesh::{Faces, StandardAttributes};

    fn mesh(points: usize, faces: impl IntoIterator<Item = Vec<usize>>) -> PolygonMesh {
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: (0_u32..)
                    .take(points)
                    .map(|i| Point3::new(f64::from(i), f64::from(i % 3), f64::from(i % 2)))
                    .collect(),
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    fn assert_cycles(actual: &PolygonMesh, expected: &[&[usize]]) {
        let faces = actual
            .face_iter()
            .map(|face| face.iter().map(|v| v.pos).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        assert_eq!(
            faces.iter().map(Vec::as_slice).collect::<Vec<_>>(),
            expected
        );
    }

    #[test]
    fn open_patch_repairs_unique_minimum_and_preserves_original_indices()
    -> Result<(), MeshRecoveryError> {
        let original = mesh(5, [vec![0, 1, 2], vec![1, 2, 3], vec![2, 3, 4]]);
        let repaired = repair_source_winding(&original)?;
        assert_eq!(repaired.reversed_polygons, [1]);
        assert_eq!(repaired.unresolved_polygons, [] as [usize; 0]);
        assert_eq!(repaired.mesh.positions(), original.positions());
        assert_cycles(&repaired.mesh, &[&[0, 1, 2], &[1, 3, 2], &[2, 3, 4]]);
        let repeat = repair_source_winding(&repaired.mesh)?;
        assert!(matches!(repeat.mesh, Cow::Borrowed(_)));
        assert_eq!(repeat.reversed_polygons, [] as [usize; 0]);
        Ok(())
    }

    #[test]
    fn tied_component_preserves_both_original_cycles() -> Result<(), MeshRecoveryError> {
        let original = mesh(4, [vec![0, 1, 2], vec![1, 2, 3]]);
        let repaired = repair_source_winding(&original)?;
        assert_eq!(repaired.reversed_polygons, [] as [usize; 0]);
        assert_eq!(repaired.unresolved_polygons, [0, 1]);
        assert!(matches!(repaired.mesh, Cow::Borrowed(_)));
        Ok(())
    }

    #[test]
    fn ambiguous_edge_blocks_only_its_incident_constraint_components()
    -> Result<(), MeshRecoveryError> {
        let original = mesh(
            12,
            [
                vec![0, 1, 2],
                vec![1, 2, 3],
                vec![2, 3, 4],
                vec![5, 6, 7],
                vec![6, 7, 8],
                vec![7, 8, 9],
                vec![8, 9, 10],
                vec![9, 8, 11],
            ],
        );
        let repaired = repair_source_winding(&original)?;
        assert_eq!(repaired.reversed_polygons, [1]);
        assert_eq!(repaired.unresolved_polygons, [3, 4, 5]);
        assert_cycles(
            &repaired.mesh,
            &[
                &[0, 1, 2],
                &[1, 3, 2],
                &[2, 3, 4],
                &[5, 6, 7],
                &[6, 7, 8],
                &[7, 8, 9],
                &[8, 9, 10],
                &[9, 8, 11],
            ],
        );
        Ok(())
    }

    #[test]
    fn contradictory_parity_cycle_does_not_change_source() -> Result<(), MeshRecoveryError> {
        // Three quadrilateral strips around a Mobius band. Their closing
        // edge has its endpoints interchanged.
        let original = mesh(6, [vec![0, 1, 3, 2], vec![2, 3, 5, 4], vec![4, 5, 0, 1]]);
        let repaired = repair_source_winding(&original)?;
        assert_eq!(repaired.reversed_polygons, [] as [usize; 0]);
        assert_eq!(repaired.unresolved_polygons, [0, 1, 2]);
        Ok(())
    }
}
