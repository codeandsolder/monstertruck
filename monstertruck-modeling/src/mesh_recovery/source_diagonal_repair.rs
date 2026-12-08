//! Explicit, displacement-bounded removal of accidental coincident mesh chords.
//!
//! Distinct trimmed CAD edges may share a tessellated chord with an interior
//! triangulation diagonal. Changing that diagonal can resolve incidence without
//! moving a vertex. The repair is a hypothesis, not a proof of CAD topology.

use super::{
    AnalyticRecoveryError, EdgeIncidence, EdgeKey, MeshRecoveryError, NativeRecoveryOptions,
    candidate_mesh::assemble, component_partition::certified_partition, edge_key,
    source_edge_incidence, welded_source_polygons,
};
use crate::Point3;
use monstertruck_mesh::PolygonMesh;
use monstertruck_planar::domain::turn;
use monstertruck_planar::interval::Interval;
use std::collections::{BTreeMap, BTreeSet};

/// Physical and computational limits for source diagonal repair.
#[derive(Clone, Copy, Debug)]
pub struct SourceDiagonalRepairOptions {
    /// Maximum two-sided displacement of any repaired triangle pair.
    pub max_deviation: f64,
    /// Maximum number of opposite oriented triangle pairs examined.
    pub max_pair_trials: usize,
}

/// Provenance of an output polygon.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiagonalPolygonOrigin {
    /// Unmodified original polygon.
    Source(usize),
    /// Retriangulation of two original polygons, in original face order.
    Flipped([usize; 2]),
}

/// One local change, with vertex IDs in the exact-welded source.
#[derive(Clone, Copy, Debug)]
pub struct SourceDiagonalFlip {
    /// Removed diagonal (other incident uses are unchanged).
    pub old_edge: [usize; 2],
    /// Replacement diagonal.
    pub new_edge: [usize; 2],
    /// Original polygon IDs.
    pub polygons: [usize; 2],
    /// Certified two-sided geometric displacement.
    pub deviation_upper_bound: f64,
}

/// A candidate geometry and its independently bounded local changes.
#[derive(Debug)]
pub struct SourceDiagonalRepair {
    /// Candidate mesh. Original input is not modified.
    pub mesh: PolygonMesh,
    /// One provenance entry per candidate polygon.
    pub polygon_origins: Vec<DiagonalPolygonOrigin>,
    /// Disjoint local triangle pair repairs.
    pub flips: Vec<SourceDiagonalFlip>,
    /// Maximum (not sum) of bounds on disjoint source polygon pairs.
    pub deviation_upper_bound: f64,
    /// Number of edges with more than two uses before repair.
    pub initial_ambiguous_edges: usize,
    /// Number of edges with more than two uses after repair.
    pub remaining_ambiguous_edges: usize,
    /// Chords preserved because their original uses span distinct certified
    /// closed source components. These remain available for aperture repair.
    pub preserved_component_contacts: Vec<[usize; 2]>,
    /// Number of candidate pairs examined.
    pub trials: usize,
    /// Search reached its explicit work limit.
    pub limited: bool,
}

impl SourceDiagonalRepair {
    /// Reserve the certified source displacement before native recovery.
    ///
    /// # Errors
    /// Invalid or insufficient source budgets.
    pub fn remaining_recovery_options(
        &self,
        options: &NativeRecoveryOptions,
    ) -> Result<NativeRecoveryOptions, AnalyticRecoveryError> {
        options.reserve_repair_allowance(self.deviation_upper_bound)
    }
}

fn difference(a: [f64; 2], b: [f64; 2]) -> [Interval; 2] {
    std::array::from_fn(|i| Interval::point(a[i]).sub_outward(Interval::point(b[i])))
}

fn determinant(a: [Interval; 2], b: [Interval; 2]) -> Interval {
    a[0].mul_outward(b[1]).sub_outward(a[1].mul_outward(b[0]))
}

// Boundary order is a,d,b,c. In a strictly convex projection the two
// piecewise affine height functions have identical boundary values. Their
// difference is affine on each overlay triangle, so its absolute maximum
// occurs at the intersection of the old and new diagonals. Matching points
// along the omitted coordinate gives a two-sided Euclidean distance bound.
fn flip_bound(points: [Point3; 4]) -> Option<f64> {
    let coords = points.map(|p| [p.x, p.y, p.z]);
    (0..3)
        .filter_map(|axis| {
            let projected = coords.map(|p| [p[(axis + 1) % 3], p[(axis + 2) % 3]]);
            let turns = std::array::from_fn::<_, 4, _>(|i| {
                turn(projected[i], projected[(i + 1) % 4], projected[(i + 2) % 4])
            });
            if !turns.iter().all(|v| v.is_finite())
                || !(turns.iter().all(|&v| v > 0.0) || turns.iter().all(|&v| v < 0.0))
            {
                return None;
            }
            let [a, d, b, c] = projected;
            let old = difference(b, a);
            let new = difference(c, d);
            let offset = difference(d, a);
            let divisor = determinant(old, new);
            let unit = Interval::range(0.0, 1.0);
            let old_t = determinant(offset, new)
                .checked_div(divisor)?
                .intersection(unit)?;
            let new_t = determinant(offset, old)
                .checked_div(divisor)?
                .intersection(unit)?;
            let [ha, hd, hb, hc] = coords.map(|p| Interval::point(p[axis]));
            let error = ha
                .sub_outward(hd)
                .add_outward(hb.sub_outward(ha).mul_outward(old_t))
                .sub_outward(hc.sub_outward(hd).mul_outward(new_t));
            error.finite().then_some(error.magnitude())
        })
        .min_by(f64::total_cmp)
}

#[derive(Clone, Copy)]
struct Proposal {
    flip: SourceDiagonalFlip,
    replacement: [[usize; 3]; 2],
}

fn proposal(
    positions: &[Point3],
    polygons: &[Vec<usize>],
    incidence: &EdgeIncidence,
    edge: EdgeKey,
    forward: usize,
    reverse: usize,
) -> Option<Proposal> {
    let [a, b] = edge;
    let third = |id: usize| {
        let p = &polygons[id];
        (p.len() == 3)
            .then(|| p.iter().copied().find(|&v| v != a && v != b))
            .flatten()
    };
    let (c, d) = (third(forward)?, third(reverse)?);
    let new_edge = edge_key(c, d).0;
    if c == d || incidence.contains_key(&new_edge) {
        return None;
    }
    let bound = flip_bound([a, d, b, c].map(|id| positions[id]))?;
    let mut ids = [forward, reverse];
    let mut replacement = [[a, d, c], [d, b, c]];
    if forward > reverse {
        ids.swap(0, 1);
        replacement.swap(0, 1);
    }
    Some(Proposal {
        flip: SourceDiagonalFlip {
            old_edge: edge,
            new_edge,
            polygons: ids,
            deviation_upper_bound: bound,
        },
        replacement,
    })
}

struct AppliedFlip {
    flip: SourceDiagonalFlip,
    original: [Vec<usize>; 2],
}

fn apply(
    proposal: Proposal,
    polygons: &mut [Vec<usize>],
    incidence: &mut EdgeIncidence,
    changed: &mut [bool],
) -> AppliedFlip {
    let mut original = [Vec::new(), Vec::new()];
    for ((&id, replacement), saved) in proposal
        .flip
        .polygons
        .iter()
        .zip(proposal.replacement)
        .zip(&mut original)
    {
        let old = &polygons[id];
        for i in 0..old.len() {
            let key = edge_key(old[i], old[(i + 1) % old.len()]).0;
            if let Some(uses) = incidence.get_mut(&key) {
                uses.retain(|&(polygon, _)| polygon != id);
                if uses.is_empty() {
                    incidence.remove(&key);
                }
            }
        }
        *saved = std::mem::replace(&mut polygons[id], replacement.to_vec());
        for i in 0..3 {
            let (key, direction) = edge_key(replacement[i], replacement[(i + 1) % 3]);
            incidence.entry(key).or_default().push((id, direction));
        }
        changed[id] = true;
    }
    AppliedFlip {
        flip: proposal.flip,
        original,
    }
}

// A geometrically excellent flip may erase evidence of a collapsed
// aperture or another contact between separately closed source chains.
// Certify the tentative partition once, then retain every original use
// at a chord connecting distinct independently closed components.
fn preserve_component_contacts(
    positions: &[Point3],
    polygons: &mut [Vec<usize>],
    incidence: &EdgeIncidence,
    origins: &mut [DiagonalPolygonOrigin],
    applied: Vec<AppliedFlip>,
) -> (Vec<SourceDiagonalFlip>, Vec<EdgeKey>) {
    let mut proof_positions = positions.to_vec();
    // This guard only proves independently closed exact contacts. The
    // diagonal displacement allowance is not source positional uncertainty.
    let parts = certified_partition(&mut proof_positions, polygons, 0.0);
    let mut owners = vec![None; polygons.len()];
    for (owner, (ids, closed)) in parts.into_iter().enumerate() {
        if closed {
            for id in ids {
                owners[id] = Some(owner);
            }
        }
    }
    let mut contacts = BTreeMap::<EdgeKey, BTreeSet<usize>>::new();
    for change in &applied {
        let edge = change.flip.old_edge;
        let group = contacts.entry(edge).or_default();
        group.extend(change.flip.polygons.into_iter().filter_map(|id| owners[id]));
        if let Some(uses) = incidence.get(&edge) {
            group.extend(uses.iter().filter_map(|&(id, _)| owners[id]));
        }
    }
    let preserved = contacts
        .into_iter()
        .filter_map(|(edge, owners)| (owners.len() > 1).then_some(edge))
        .collect::<BTreeSet<_>>();
    let mut flips = Vec::new();
    for change in applied {
        if preserved.contains(&change.flip.old_edge) {
            for (id, original) in change.flip.polygons.into_iter().zip(change.original) {
                polygons[id] = original;
                origins[id] = DiagonalPolygonOrigin::Source(id);
            }
        } else {
            flips.push(change.flip);
        }
    }
    (flips, preserved.into_iter().collect())
}

/// Propose disjoint two-triangle flips at balanced multiply-used source edges.
///
/// Each replacement has the same oriented perimeter, strictly convex common
/// projection, and a certified displacement bound. New diagonals must be
/// unused. Preserve original chords between distinct certified closed
/// components so that a later aperture repair can use their contact.
/// The result can remain ambiguous or have the wrong shell topology;
/// callers must independently qualify the candidate before accepting it.
///
/// # Errors
/// Invalid tolerance, nonfinite source coordinates, or invalid/degenerate
/// source polygon indices.
pub fn repair_source_diagonals(
    mesh: &PolygonMesh,
    options: SourceDiagonalRepairOptions,
) -> Result<Option<SourceDiagonalRepair>, MeshRecoveryError> {
    if !options.max_deviation.is_finite() || options.max_deviation < 0.0 {
        return Err(MeshRecoveryError::InvalidTolerance);
    }
    let (positions, mut polygons) = welded_source_polygons(mesh)?;
    for (id, p) in polygons.iter().enumerate() {
        // General polygons are retained, but cannot supply a triangle pair.
        let mut distinct = p.clone();
        distinct.sort_unstable();
        distinct.dedup();
        if distinct.len() != p.len() || p.len() < 3 {
            return Err(MeshRecoveryError::DegeneratePolygon(id));
        }
    }
    let mut incidence = source_edge_incidence(polygons.iter().map(Vec::as_slice));
    let mut edges = incidence
        .iter()
        .filter_map(|(&key, uses)| (uses.len() > 2).then_some(key))
        .collect::<Vec<_>>();
    edges.sort_unstable();
    let mut changed = vec![false; polygons.len()];
    let mut origins = (0..polygons.len())
        .map(DiagonalPolygonOrigin::Source)
        .collect::<Vec<_>>();
    let mut flips = Vec::new();
    let mut trials = 0;
    let mut limited = false;
    'edges: for &edge in &edges {
        while let Some(uses) = incidence.get(&edge) {
            if uses.len() <= 2 || uses.iter().filter(|u| u.1).count() * 2 != uses.len() {
                break;
            }
            let mut best: Option<Proposal> = None;
            for &(forward, _) in uses.iter().filter(|&&(id, dir)| dir && !changed[id]) {
                for &(reverse, _) in uses.iter().filter(|&&(id, dir)| !dir && !changed[id]) {
                    if trials == options.max_pair_trials {
                        limited = true;
                        break 'edges;
                    }
                    trials += 1;
                    let Some(candidate) =
                        proposal(&positions, &polygons, &incidence, edge, forward, reverse)
                            .filter(|p| p.flip.deviation_upper_bound <= options.max_deviation)
                    else {
                        continue;
                    };
                    if best.as_ref().is_none_or(|old| {
                        candidate
                            .flip
                            .deviation_upper_bound
                            .total_cmp(&old.flip.deviation_upper_bound)
                            .then(candidate.flip.polygons.cmp(&old.flip.polygons))
                            .is_lt()
                    }) {
                        best = Some(candidate);
                    }
                }
            }
            let Some(best) = best else { break };
            let applied = apply(best, &mut polygons, &mut incidence, &mut changed);
            for id in best.flip.polygons {
                origins[id] = DiagonalPolygonOrigin::Flipped(best.flip.polygons);
            }
            flips.push(applied);
        }
    }
    if flips.is_empty() {
        return Ok(None);
    }
    let (flips, preserved_component_contacts) =
        preserve_component_contacts(&positions, &mut polygons, &incidence, &mut origins, flips);
    if flips.is_empty() {
        return Ok(None);
    }
    let remaining_ambiguous_edges = source_edge_incidence(polygons.iter().map(Vec::as_slice))
        .values()
        .filter(|uses| uses.len() > 2)
        .count();
    let deviation_upper_bound = flips
        .iter()
        .map(|f| f.deviation_upper_bound)
        .fold(0.0, f64::max);
    let (mesh, polygon_origins) = assemble(&positions, polygons.into_iter().zip(origins).collect());
    Ok(Some(SourceDiagonalRepair {
        mesh,
        polygon_origins,
        flips,
        deviation_upper_bound,
        initial_ambiguous_edges: edges.len(),
        remaining_ambiguous_edges,
        preserved_component_contacts,
        trials,
        limited,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_mesh::{Faces, StandardAttributes};

    #[test]
    fn overlay_bound_for_warped_quad() -> Result<(), Box<dyn std::error::Error>> {
        let p = [
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, -1.0, 0.1),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.1),
        ];
        let bound = flip_bound(p).ok_or("no bound")?;
        assert!((0.1..0.100_001).contains(&bound));
        assert!(flip_bound([p[0], p[2], p[1], p[3]]).is_none());
        Ok(())
    }

    #[test]
    fn disjoint_flip_resolves_coincident_chord() -> Result<(), Box<dyn std::error::Error>> {
        let points = vec![
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.1),
            Point3::new(0.0, -1.0, 0.1),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 2.0),
        ];
        let mesh = PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: points.clone(),
                ..Default::default()
            },
            Faces::from_iter([[0, 1, 2], [1, 0, 3], [0, 1, 4], [1, 0, 5]]),
        );
        let options = SourceDiagonalRepairOptions {
            max_deviation: 0.11,
            max_pair_trials: 16,
        };
        let result = repair_source_diagonals(&mesh, options)?.ok_or("no repair")?;
        assert_eq!(result.initial_ambiguous_edges, 1);
        assert_eq!(result.remaining_ambiguous_edges, 0);
        assert_eq!(result.flips.len(), 1);
        assert_eq!(result.mesh.positions(), &points);
        let (_, before) = welded_source_polygons(&mesh)?;
        let (_, after) = welded_source_polygons(&result.mesh)?;
        let before = source_edge_incidence(before.iter().map(Vec::as_slice));
        let after = source_edge_incidence(after.iter().map(Vec::as_slice));
        for (edge, uses) in before {
            if edge != result.flips[0].old_edge {
                let mut expected = uses.iter().map(|u| u.1).collect::<Vec<_>>();
                let mut actual = after[&edge].iter().map(|u| u.1).collect::<Vec<_>>();
                expected.sort_unstable();
                actual.sort_unstable();
                assert_eq!(actual, expected);
            }
        }
        assert!(
            repair_source_diagonals(
                &mesh,
                SourceDiagonalRepairOptions {
                    max_pair_trials: 0,
                    ..options
                }
            )?
            .is_none()
        );
        Ok(())
    }
}
