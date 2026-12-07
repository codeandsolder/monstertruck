//! A complete source support may interpolate two independently observed
//! carriers at a tangential or sparsely sampled contact. Do not let a
//! small ambiguous overlap suppress an otherwise complete carrier region.

use super::{RegionBoundaryIndex, SurfaceRegionPartition, SurfaceRegionProposal};
use crate::mesh_recovery::carrier_identity::{equivalent, source_ball};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

impl<'a> RegionBoundaryIndex<'a> {
    /// Generate fixed-carrier alternatives by relinquishing supports contested
    /// by an independently tested excluded region. Preserve the original
    /// proposals and remeasure every connected remainder under its original
    /// source-fit and approximation budgets. The ordinary partition objective
    /// chooses the compatible set; no contested support is assigned eagerly.
    pub(in crate::mesh_recovery) fn contested_remainders(
        &self,
        proposals: &[SurfaceRegionProposal<'a>],
        partition: &SurfaceRegionPartition,
        identity_tolerance: f64,
    ) -> Vec<SurfaceRegionProposal<'a>> {
        let selected = partition
            .selected_proposals
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let mut owners = vec![None; self.evidence.planar_supports.len()];
        for &id in &selected {
            for &support in &proposals[id].supports {
                owners[support] = Some(id);
            }
        }
        let mut balls = BTreeMap::new();
        let mut exclusions = BTreeMap::<usize, BTreeSet<Vec<usize>>>::new();
        for (id, proposal) in proposals.iter().enumerate() {
            if selected.contains(&id) || !proposal.independently_tested_profile {
                continue;
            }
            let mut overlaps = BTreeMap::<usize, Vec<usize>>::new();
            for &support in &proposal.supports {
                if let Some(owner) = owners[support] {
                    overlaps.entry(owner).or_default().push(support);
                }
            }
            for (owner, overlap) in overlaps {
                let blocker = &proposals[owner];
                if overlap.len() == blocker.supports.len() {
                    continue;
                }
                let ball = balls
                    .entry(owner)
                    .or_insert_with(|| source_ball(self.evidence, &blocker.supports));
                // Splitting coincident carriers just introduces an artificial
                // seam. Compare over the whole selected region, not merely
                // its intersection where distinct carriers can coincide.
                if ball.is_some_and(|ball| {
                    equivalent(blocker.carrier, proposal.carrier, ball, identity_tolerance)
                }) {
                    continue;
                }
                exclusions.entry(owner).or_default().insert(overlap);
            }
        }
        let mut result = Vec::new();
        for (owner, mut choices) in exclusions {
            let original = &proposals[owner];
            // Independent challengers may be disjoint from one another.
            // Retain each local subtraction and the union subtraction;
            // this is linear in distinct witnessed overlaps, not all subsets.
            let combined = choices
                .iter()
                .flatten()
                .copied()
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>();
            if combined.len() < original.supports.len() {
                choices.insert(combined);
            }
            let mut measured = BTreeSet::new();
            for excluded in choices {
                let remaining = original
                    .supports
                    .iter()
                    .copied()
                    .filter(|id| excluded.binary_search(id).is_err())
                    .collect::<BTreeSet<_>>();
                for component in self.contested_components(remaining) {
                    if component.len() < 2 || !measured.insert(component.clone()) {
                        continue;
                    }
                    if let Some(proposal) = self.measure_region(
                        &component,
                        original.carrier,
                        original.vertex_tolerance,
                        original.approximation,
                    ) {
                        result.push(proposal);
                    }
                }
            }
        }
        result
    }

    fn contested_components(&self, mut remaining: BTreeSet<usize>) -> Vec<Vec<usize>> {
        let mut components = Vec::new();
        while let Some(seed) = remaining.pop_first() {
            let mut component = vec![seed];
            let mut queue = VecDeque::from([seed]);
            while let Some(id) = queue.pop_front() {
                for &interface in &self.evidence.support_interface_indices[id] {
                    let [a, b] = self.evidence.support_interfaces[interface].supports;
                    let other = if a == id { b } else { a };
                    if remaining.remove(&other) {
                        component.push(other);
                        queue.push_back(other);
                    }
                }
            }
            component.sort_unstable();
            components.push(component);
        }
        components
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Point3, Vector3,
        mesh_recovery::{
            EvidenceOptions, SurfaceCarrier, SurfaceRegionBudget, analyze_mesh_evidence,
        },
    };
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    // Two perpendicular unit cylinders intersect along x=z. Three
    // observed points on that curve also define a source triangle that
    // satisfies both carriers exactly at every vertex.
    fn append_strip(
        positions: &mut Vec<Point3>,
        faces: &mut Vec<[usize; 3]>,
        edge: [usize; 2],
        angles: [f64; 3],
        transverse: bool,
    ) {
        let start = positions.len();
        for row in [2.0, 3.0, 4.0] {
            for angle in angles {
                let (s, c) = angle.sin_cos();
                let point = if transverse {
                    Point3::new(row, s, c)
                } else {
                    Point3::new(c, s, row)
                };
                positions.push(point);
            }
        }
        let [a, b] = edge;
        faces.extend([[b, a, start], [b, start, start + 1]]);
        for row in 0..2 {
            for i in 0..2 {
                let a = start + 3 * row + i;
                let b = a + 1;
                faces.extend([[b, a, a + 3], [b, a + 3, b + 3]]);
            }
        }
    }

    #[test]
    fn intersecting_carriers_keep_independent_remainders() -> Result<(), Box<dyn std::error::Error>>
    {
        let angles = [0.0_f64, 0.4, 0.8];
        let mut positions = angles
            .map(|angle| {
                let (s, c) = angle.sin_cos();
                Point3::new(c, s, c)
            })
            .to_vec();
        let mut faces = vec![[0, 1, 2]];
        append_strip(&mut positions, &mut faces, [0, 1], angles, false);
        let split = faces.len();
        append_strip(&mut positions, &mut faces, [1, 2], [0.4, 0.8, 1.2], true);
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let boundary = RegionBoundaryIndex::new(&evidence)?;
        let shared = evidence.source_planar_support[0];
        let ids = |start: usize, end: usize| {
            std::iter::once(shared)
                .chain(evidence.source_planar_support[start..end].iter().copied())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>()
        };
        let left = ids(1, split);
        let right = ids(split, evidence.source_planar_support.len());
        assert_eq!(
            left.iter()
                .filter(|id| right.contains(id))
                .copied()
                .collect::<Vec<_>>(),
            vec![shared]
        );
        let carrier = |axis| SurfaceCarrier::LinearRevolution {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis,
            radius_at_origin: 1.0,
            slope: 0.0,
        };
        let budget = SurfaceRegionBudget {
            vertex: 1.0e-8,
            chord: 0.2,
        };
        let mut proposals = vec![
            boundary
                .measure_surface_region(&left, carrier(Vector3::unit_z()), budget)
                .ok_or("left")?,
            boundary
                .measure_surface_region(&right, carrier(Vector3::unit_x()), budget)
                .ok_or("right")?,
        ];
        assert!(
            proposals
                .iter()
                .all(SurfaceRegionProposal::independently_tested_profile)
        );
        let initial = boundary.select_surface_partition(&proposals, &evidence, 100)?;
        assert_eq!(initial.selected_proposals.len(), 1);
        let rest = boundary.contested_remainders(&proposals, &initial, crate::KERNEL_EPSILON * 0.1);
        assert_eq!(rest.len(), 1);
        assert!(!rest[0].supports().contains(&shared));
        assert!(rest[0].independently_tested_profile());
        proposals.extend(rest);
        let selected = boundary.select_surface_partition(&proposals, &evidence, 100)?;
        assert_eq!(selected.selected_proposals.len(), 2);
        let covered = selected
            .selected_proposals
            .iter()
            .flat_map(|&id| proposals[id].supports().iter().copied())
            .collect::<BTreeSet<_>>();
        assert_eq!(covered.len(), evidence.planar_supports.len());
        Ok(())
    }
}
