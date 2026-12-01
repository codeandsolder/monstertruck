//! Independent verification of the complete boundary of a count-edited chain.
//! The edit graph's clone maps, weld maps and source-face identities are not
//! trusted here. Recover the output correspondences from bounded geometry.
use super::PeriodicChainPattern;
mod body;
use super::translation::{
    Bijection, Correspondence, carrier_residual, edge_residual, match_patch, oriented_loop,
};
use crate::brep::{CurveSupport, OrientedEdgeUse, SurfaceSupport};
use crate::math3::{add, cross, distance, dot, mul, norm, sub};
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use anyhow::{Context, Result, ensure};
pub use body::prove_body_resize;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES as TOL;
use monstertruck_io::step::load::{StepModelSpace, units::SourceLengthUnits};
use serde::Serialize;
use std::collections::{BTreeMap, HashSet};
use step_p21::ast::EntityInstance;

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct PeriodicResizeBoundaryProof {
    /// Number of independently matched nonspanning output faces.
    pub placed_faces: usize,
    /// Number of spanning faces with invariant supports and checked trims.
    pub spanning_faces: usize,
    /// Number of directed spanning-face boundary uses checked.
    pub spanning_edge_uses: usize,
    /// Maximum geometric residual of the matched carriers and bounded edges.
    pub max_residual_mm: f64,
}

pub fn read_solid(entities: &[EntityInstance], id: u64) -> Result<ReducedSolid> {
    let index = crate::step_graph::build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let space = StepModelSpace::new(units.scale_mm(id)?).context("invalid source model space")?;
    let tolerance = monstertruck_core::tolerance::native_step_recovery_mm(
        units.declared_uncertainties_mm().get(&id).copied(),
    );
    ReducedSolid::from_step(id, entities, &index, space, tolerance)
        .context("could not decode the bounded chain solid")
}

#[derive(Default)]
struct Placements {
    by_step: BTreeMap<isize, Correspondence>,
}

impl Placements {
    fn insert(&mut self, step: isize, correspondence: Correspondence) -> Option<()> {
        self.by_step.entry(step).or_default().extend(correspondence)
    }

    fn vertex(&self, id: u64) -> Option<(u64, isize)> {
        let mut matches = self
            .by_step
            .iter()
            .filter_map(|(&step, map)| Some((*map.vertices.forward.get(&id)?, step)));
        let first = matches.next()?;
        // A stretch/stretch edge may not be incident to an arbitrarily
        // selected copy of a repeated vertex.
        matches.next().is_none().then_some(first)
    }
}

/// For a target station or gap, identify its independently prescribed
/// source exemplar. Two terminal sites (and their preceding gaps) move as
/// a group; an expansion inserts copies of the final interior unit.
fn source_group(target: usize, old_count: usize, new_count: usize) -> Option<usize> {
    let old_tail = old_count.checked_sub(2)?;
    let new_tail = new_count.checked_sub(2)?;
    if target >= new_tail {
        Some(old_tail + target - new_tail)
    } else {
        Some(target.min(old_tail.checked_sub(1)?))
    }
}

struct ResizeProofContext<'a> {
    source: &'a ReducedSolid,
    target: &'a ReducedSolid,
    axis: [f64; 3],
    pitch: f64,
    tolerance: f64,
    placements: Placements,
    report: PeriodicResizeBoundaryProof,
    target_faces: HashSet<u64>,
}

impl ResizeProofContext<'_> {
    fn signed_delta(&self, step: isize) -> Option<[f64; 3]> {
        let magnitude = crate::numeric::exact_usize_to_f64(step.unsigned_abs())?;
        let delta = mul(self.axis, magnitude * self.pitch);
        Some(if step < 0 { mul(delta, -1.) } else { delta })
    }

    fn match_group(&mut self, a: &[u64], b: &[u64], step: isize) -> Result<()> {
        let delta = self
            .signed_delta(step)
            .context("unrepresentable chain shift")?;
        let proof = match_patch(self.source, self.target, a, b, delta, self.tolerance)
            .with_context(|| {
                format!("translated patch correspondence failed at step {step}, source faces {a:?}")
            })?;
        self.admit_group(proof, step)
    }

    fn admit_group(&mut self, proof: Correspondence, step: isize) -> Result<()> {
        self.report.placed_faces += proof.faces.forward.len();
        for &face in proof.faces.forward.values() {
            ensure!(
                self.target_faces.insert(face),
                "duplicate output face correspondence"
            );
        }
        self.report.max_residual_mm = self.report.max_residual_mm.max(proof.residual);
        self.placements
            .insert(step, proof)
            .context("inconsistent topology in one placement")?;
        Ok(())
    }

    fn match_groups(&mut self, a: &[Vec<u64>], b: &[Vec<u64>]) -> Result<()> {
        for (j, group) in b.iter().enumerate() {
            let i = source_group(j, a.len(), b.len()).context("invalid station group counts")?;
            self.match_group(&a[i], group, j.cast_signed() - i.cast_signed())?;
        }
        Ok(())
    }
}

#[derive(Clone)]
struct ExpectedEdge {
    edge: OrientedEdgeUse,
    outer: bool,
    target_id: Option<u64>,
    delta: [f64; 3],
    source_stretch_edge: Option<u64>,
}

impl ResizeProofContext<'_> {
    fn expected_edges(
        &self,
        face: &ReducedFace,
        stretch_edges: &HashSet<u64>,
        stretch: impl Fn(OrientedEdgeUse, bool) -> Option<Vec<ExpectedEdge>>,
    ) -> Option<Vec<ExpectedEdge>> {
        let mut expected = Vec::new();
        for wire in &face.loops {
            for edge in oriented_loop(wire) {
                if stretch_edges.contains(&edge.edge_id) {
                    expected.extend(stretch(edge, wire.outer)?);
                } else {
                    for (&step, proof) in &self.placements.by_step {
                        let Some(&target_id) = proof.edges.forward.get(&edge.edge_id) else {
                            continue;
                        };
                        let mut placed = edge.clone();
                        placed.start_vertex = *proof.vertices.forward.get(&edge.start_vertex)?;
                        placed.end_vertex = *proof.vertices.forward.get(&edge.end_vertex)?;
                        expected.push(ExpectedEdge {
                            edge: placed,
                            outer: wire.outer,
                            target_id: Some(target_id),
                            delta: self.signed_delta(step)?,
                            source_stretch_edge: None,
                        });
                    }
                    // Removed source units contribute no boundary uses.
                    // All retained/copied nonspanning faces have already
                    // been covered by the placement correspondence.
                }
            }
        }
        Some(expected)
    }

    fn stretched_edge(&self, mut edge: OrientedEdgeUse, outer: bool) -> Option<ExpectedEdge> {
        let (start, sa) = self.placements.vertex(edge.start_vertex)?;
        let (end, sb) = self.placements.vertex(edge.end_vertex)?;
        let mut delta = self.signed_delta(sa)?;
        if sa != sb {
            let CurveSupport::Line(line) = edge.support else {
                return None;
            };
            // Extending a bounded line is valid only along its own carrier.
            // A transverse edge or reversed/collapsed interval is not a
            // legitimate stretch operation.
            let original = sub(edge.end_mm, edge.start_mm);
            let start_shift = delta;
            let end_shift = self.signed_delta(sb)?;
            if norm(cross(line.direction, sub(end_shift, start_shift))) > self.tolerance {
                return None;
            }
            edge.start_mm = add(edge.start_mm, start_shift);
            edge.end_mm = add(edge.end_mm, end_shift);
            if dot(original, sub(edge.end_mm, edge.start_mm)) <= 0. {
                return None;
            }
            delta = [0.; 3];
        }
        let source_id = edge.edge_id;
        edge.start_vertex = start;
        edge.end_vertex = end;
        Some(ExpectedEdge {
            edge,
            outer,
            target_id: None,
            delta,
            source_stretch_edge: Some(source_id),
        })
    }

    fn match_spanning_face(
        &self,
        a: &ReducedFace,
        b: &ReducedFace,
        expected: &[ExpectedEdge],
        total_shift: [f64; 3],
    ) -> Option<(f64, Bijection)> {
        // Only a carrier invariant under the count displacement may span
        // the changing chain. Check the carrier in both directions so the
        // longer output extent participates in the error bound.
        let invariance = match a.surface {
            SurfaceSupport::Plane(plane) => dot(plane.normal, total_shift).abs(),
            SurfaceSupport::Cylinder(cylinder) => norm(cross(cylinder.axis, total_shift)),
            _ => return None,
        };
        let mut residual = carrier_residual(a, b, [0.; 3], self.tolerance)?.max(carrier_residual(
            b,
            a,
            [0.; 3],
            self.tolerance,
        )?) + invariance;
        let mut used = HashSet::new();
        let mut topology = Bijection::default();
        for wire in &b.loops {
            for edge in oriented_loop(wire) {
                let mut matches = expected.iter().enumerate().filter_map(|(i, item)| {
                    if item.outer != wire.outer
                        || item.target_id.is_some_and(|id| id != edge.edge_id)
                        || item.edge.start_vertex != edge.start_vertex
                        || item.edge.end_vertex != edge.end_vertex
                    {
                        return None;
                    }
                    Some((
                        i,
                        edge_residual(&item.edge, &edge, item.delta, self.tolerance)?,
                    ))
                });
                let (index, error) = matches.next()?;
                if matches.next().is_some() || !used.insert(index) {
                    return None;
                }
                if let Some(source) = expected[index].source_stretch_edge {
                    topology.insert(source, edge.edge_id)?;
                }
                residual = residual.max(error + invariance);
            }
        }
        (used.len() == expected.len() && residual <= self.tolerance).then_some((residual, topology))
    }

    fn match_spanning(
        &mut self,
        a: &[u64],
        b: &[u64],
        total_shift: [f64; 3],
        expected_edges: impl Fn(&Self, &ReducedFace, &HashSet<u64>) -> Option<Vec<ExpectedEdge>>,
    ) -> Result<()> {
        ensure!(a.len() == b.len(), "spanning face count differs");
        let mut counts = BTreeMap::<u64, usize>::new();
        for &id in a {
            for edge in self
                .source
                .face(id)
                .context("missing source span")?
                .loop_edges()
            {
                *counts.entry(edge.edge_id).or_default() += 1;
            }
        }
        let stretch_edges = counts
            .into_iter()
            .filter_map(|(id, count)| (count == 2).then_some(id))
            .collect::<HashSet<_>>();
        let mut shared_topology = Correspondence::default();
        for &id in a {
            let source = self.source.face(id).context("missing source span")?;
            let expected = expected_edges(self, source, &stretch_edges)
                .with_context(|| format!("cannot derive spanning face #{id} trim"))?;
            let mut candidates = b.iter().filter_map(|&id| {
                let target = self.target.face(id)?;
                let (residual, topology) =
                    self.match_spanning_face(source, target, &expected, total_shift)?;
                Some((id, residual, topology))
            });
            let (target, residual, topology) = candidates.next().with_context(|| {
                format!("spanning face #{id} has no geometrically corresponding output trim")
            })?;
            ensure!(
                candidates.next().is_none() && self.target_faces.insert(target),
                "ambiguous spanning face correspondence"
            );
            let mut correspondence = Correspondence::default();
            correspondence.edges = topology;
            shared_topology
                .extend(correspondence)
                .context("inconsistent shared spanning edge correspondence")?;
            self.report.spanning_faces += 1;
            self.report.spanning_edge_uses += expected.len();
            self.report.max_residual_mm = self.report.max_residual_mm.max(residual);
        }
        Ok(())
    }
}

/// A closed undirected census alone accepts two identically traversed
/// uses of a shared edge. Check the effective `FACE_BOUND` orientation as
/// well as the actual parameter direction of the shared curve.
pub fn has_oriented_boundary(solid: &ReducedSolid) -> bool {
    let mut uses = BTreeMap::<u64, Vec<(u64, u64, bool)>>::new();
    for face in solid.faces() {
        for wire in &face.loops {
            for edge in oriented_loop(wire) {
                uses.entry(edge.edge_id).or_default().push((
                    edge.start_vertex,
                    edge.end_vertex,
                    edge.parameter_forward,
                ));
            }
        }
    }
    uses.values().all(|uses| {
        let [(a, b, forward), (c, d, reverse)] = uses.as_slice() else {
            return false;
        };
        a == d && b == c && forward != reverse
    })
}

fn proof_context<'a>(
    source: &'a ReducedSolid,
    target: &'a ReducedSolid,
    axis: [f64; 3],
    pitch: f64,
) -> Result<ResizeProofContext<'a>> {
    ensure!(
        pitch.is_finite() && pitch > 0. && (norm(axis) - 1.).abs() <= TOL.solid_direction,
        "invalid physical lattice direction or pitch"
    );
    ensure!(
        source.validate_closed_topology().is_some() && target.validate_closed_topology().is_some(),
        "open or disconnected count-edited boundary"
    );
    ensure!(
        has_oriented_boundary(source) && has_oriented_boundary(target),
        "count-edited solid has inconsistent directed shell incidence"
    );
    Ok(ResizeProofContext {
        source,
        target,
        axis,
        pitch,
        tolerance: source.recovery_tolerance_mm(),
        placements: Placements::default(),
        report: PeriodicResizeBoundaryProof {
            placed_faces: 0,
            spanning_faces: 0,
            spanning_edge_uses: 0,
            max_residual_mm: 0.,
        },
        target_faces: HashSet::new(),
    })
}

impl ResizeProofContext<'_> {
    fn finish(self) -> Result<PeriodicResizeBoundaryProof> {
        ensure!(
            self.target_faces.len() == self.target.faces().count(),
            "output boundary was not fully accounted for"
        );
        Ok(self.report)
    }
}

pub fn prove_resize(
    source: &ReducedSolid,
    target: &ReducedSolid,
    a: &PeriodicChainPattern,
    b: &PeriodicChainPattern,
) -> Result<PeriodicResizeBoundaryProof> {
    ensure!(
        distance(a.axis, b.axis) <= TOL.solid_direction,
        "chain axis changed"
    );
    ensure!(
        (a.pitch_mm - b.pitch_mm).abs() <= TOL.periodic_resize_mm,
        "chain pitch changed"
    );
    ensure!(a.sites >= 6 && b.sites >= 6, "insufficient periodic sites");
    let mut context = proof_context(source, target, a.axis, a.pitch_mm)?;
    let steps = b.sites.cast_signed() - a.sites.cast_signed();
    context.match_groups(&a.site_face_ids, &b.site_face_ids)?;
    context.match_groups(&a.gap_face_ids, &b.gap_face_ids)?;
    context.match_group(&a.fixed_negative_face_ids, &b.fixed_negative_face_ids, 0)?;
    context.match_group(
        &a.fixed_positive_face_ids,
        &b.fixed_positive_face_ids,
        steps,
    )?;
    let shift = context
        .signed_delta(steps)
        .context("unrepresentable count shift")?;
    context.match_spanning(
        &a.stretch_face_ids,
        &b.stretch_face_ids,
        shift,
        |context, face, edges| {
            context.expected_edges(face, edges, |edge, outer| {
                Some(vec![context.stretched_edge(edge, outer)?])
            })
        },
    )?;
    context.finish()
}
