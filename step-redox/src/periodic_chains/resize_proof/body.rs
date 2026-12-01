//! Housing count verification. Match the entire edited boundary independently
//! from the STEP graph's clone maps, weld maps and output face identities.
use super::{
    Correspondence, ExpectedEdge, ResizeProofContext, edge_residual, match_patch, oriented_loop,
    proof_context,
};
use crate::brep::OrientedEdgeUse;
use crate::math3::{add, dot};
use crate::periodic_bodies::PeriodicBodyPattern;
use crate::periodic_resize::VertexLookup;
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use anyhow::{Context, Result, ensure};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES as TOL;
use std::collections::{BTreeMap, HashSet};

use super::PeriodicResizeBoundaryProof;

fn face_center(face: &ReducedFace) -> Option<[f64; 3]> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for point in face
        .loop_edges()
        .flat_map(|edge| [edge.start_mm, edge.end_mm])
    {
        for i in 0..3 {
            lo[i] = lo[i].min(point[i]);
            hi[i] = hi[i].max(point[i]);
        }
    }
    let center = std::array::from_fn(|i| f64::midpoint(lo[i], hi[i]));
    center.iter().all(|v| v.is_finite()).then_some(center)
}

struct FaceLookup {
    axial: Vec<(f64, u64)>,
}

impl FaceLookup {
    fn new(target: &ReducedSolid, axis: [f64; 3]) -> Option<Self> {
        let mut axial = target
            .faces()
            .map(|face| Some((dot(face_center(face)?, axis), face.id)))
            .collect::<Option<Vec<_>>>()?;
        axial.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
        Some(Self { axial })
    }

    fn match_face(
        &self,
        context: &ResizeProofContext<'_>,
        id: u64,
        step: isize,
    ) -> Option<Correspondence> {
        let delta = context.signed_delta(step)?;
        let center = add(face_center(context.source.face(id)?)?, delta);
        let projected = dot(center, context.axis);
        let start = self
            .axial
            .partition_point(|entry| entry.0 < projected - context.tolerance);
        let end = self
            .axial
            .partition_point(|entry| entry.0 <= projected + context.tolerance);
        super::super::translation::unique_correspondence(self.axial[start..end].iter().filter_map(
            |&(_, target)| {
                match_patch(
                    context.source,
                    context.target,
                    &[id],
                    &[target],
                    delta,
                    context.tolerance,
                )
            },
        ))
    }

    fn match_group(
        &self,
        context: &mut ResizeProofContext<'_>,
        ids: &[u64],
        step: isize,
    ) -> Result<()> {
        let mut proof = Correspondence::default();
        for &id in ids {
            let face = self.match_face(context, id, step).with_context(|| {
                format!("housing face #{id} has no unique translated correspondence at step {step}")
            })?;
            proof
                .extend(face)
                .context("inconsistent topology in housing patch")?;
        }
        context.admit_group(proof, step)
    }
}

#[derive(Clone, Copy)]
enum StretchEdit {
    Extend,
    Translate(isize),
}

#[derive(Clone, Copy)]
struct Occurrence {
    identity: u64,
    edit: StretchEdit,
}

type StretchPlan = BTreeMap<u64, Vec<Occurrence>>;

fn place(plan: &mut StretchPlan, next: &mut u64, edge: u64, edit: StretchEdit) {
    plan.entry(edge).or_default().push(Occurrence {
        identity: *next,
        edit,
    });
    *next += 1;
}

fn spanning_pairs(
    solid: &ReducedSolid,
    spans: &[u64],
) -> Option<BTreeMap<[u64; 2], Vec<OrientedEdgeUse>>> {
    let mut uses = BTreeMap::<u64, Vec<(u64, OrientedEdgeUse)>>::new();
    for &id in spans {
        for wire in &solid.face(id)?.loops {
            for edge in oriented_loop(wire) {
                uses.entry(edge.edge_id).or_default().push((id, edge));
            }
        }
    }
    let mut pairs = BTreeMap::<[u64; 2], Vec<OrientedEdgeUse>>::new();
    for mut uses in uses.into_values() {
        if uses.len() == 1 {
            continue;
        }
        if uses.len() != 2 {
            return None;
        }
        uses.sort_unstable_by_key(|entry| entry.0);
        let (b, _) = uses.pop()?;
        let (a, edge) = uses.pop()?;
        pairs.entry([a, b]).or_default().push(edge);
    }
    Some(pairs)
}

fn span_plan(
    context: &ResizeProofContext<'_>,
    body: &PeriodicBodyPattern,
    new_sites: usize,
) -> Option<StretchPlan> {
    let mut plan = StretchPlan::new();
    let mut next = 0;
    let full_span = crate::numeric::exact_usize_to_f64(body.sites.checked_sub(1)?)? * body.pitch_mm;
    let steps = new_sites.cast_signed() - body.sites.cast_signed();
    for edges in spanning_pairs(context.source, &body.stretch_face_ids)?.into_values() {
        let mut short = Vec::new();
        for edge in edges {
            let start = dot(edge.start_mm, context.axis);
            let end = dot(edge.end_mm, context.axis);
            if (start - end).abs() > full_span {
                place(&mut plan, &mut next, edge.edge_id, StretchEdit::Extend);
            } else {
                plan.entry(edge.edge_id).or_default();
                short.push((f64::midpoint(start, end), edge));
            }
        }
        if short.is_empty() {
            continue;
        }
        short.sort_unstable_by(|a, b| {
            a.0.total_cmp(&b.0)
                .then_with(|| a.1.edge_id.cmp(&b.1.edge_id))
        });
        if short.len() != body.sites.checked_add(1)? {
            return None;
        }
        let (left, rest) = short.split_first()?;
        let (right, gaps) = rest.split_last()?;
        let (_, exemplar) = gaps.first()?;
        // A gap count alone cannot certify a spanning seam. Every internal
        // gap must have the same directed bounded geometry at its station.
        for (i, (_, edge)) in gaps.iter().enumerate() {
            let delta = context.signed_delta(i.cast_signed())?;
            edge_residual(exemplar, edge, delta, context.tolerance)?;
        }
        place(
            &mut plan,
            &mut next,
            left.1.edge_id,
            StretchEdit::Translate(0),
        );
        for (_, edge) in gaps.iter().take(new_sites.saturating_sub(1)) {
            place(
                &mut plan,
                &mut next,
                edge.edge_id,
                StretchEdit::Translate(0),
            );
        }
        let (_, last_gap) = gaps.last()?;
        if steps > 0 {
            for step in 1..=steps {
                place(
                    &mut plan,
                    &mut next,
                    last_gap.edge_id,
                    StretchEdit::Translate(step),
                );
            }
        }
        place(
            &mut plan,
            &mut next,
            right.1.edge_id,
            StretchEdit::Translate(steps),
        );
    }
    Some(plan)
}

fn placed_vertices(context: &ResizeProofContext<'_>) -> VertexLookup {
    let ids = context
        .placements
        .by_step
        .values()
        .flat_map(|proof| proof.vertices.forward.values().copied())
        .collect::<HashSet<_>>();
    let mut points = BTreeMap::new();
    for face in context.target.faces() {
        for edge in face.loop_edges() {
            for (id, point) in [
                (edge.start_vertex, edge.start_mm),
                (edge.end_vertex, edge.end_mm),
            ] {
                if ids.contains(&id) {
                    points.insert(id, point);
                }
            }
        }
    }
    VertexLookup::new(points.into_iter().map(|(id, point)| (point, id)).collect())
}

fn expected_shared_edge(
    context: &ResizeProofContext<'_>,
    vertices: &VertexLookup,
    plan: &StretchPlan,
    edge: &OrientedEdgeUse,
    outer: bool,
) -> Option<Vec<ExpectedEdge>> {
    plan.get(&edge.edge_id)?
        .iter()
        .map(|occurrence| {
            let mut expected = match occurrence.edit {
                StretchEdit::Extend => context.stretched_edge(edge.clone(), outer)?,
                StretchEdit::Translate(step) => {
                    let delta = context.signed_delta(step)?;
                    let mut placed = edge.clone();
                    placed.start_vertex = vertices.find(add(edge.start_mm, delta)).ok()?;
                    placed.end_vertex = vertices.find(add(edge.end_mm, delta)).ok()?;
                    ExpectedEdge {
                        edge: placed,
                        outer,
                        target_id: None,
                        delta,
                        source_stretch_edge: None,
                    }
                }
            };
            expected.source_stretch_edge = Some(occurrence.identity);
            Some(expected)
        })
        .collect()
}

fn site_faces(body: &PeriodicBodyPattern, site: usize) -> Option<Vec<u64>> {
    body.repeat_face_families
        .iter()
        .map(|family| family.face_ids.get(site).copied())
        .collect()
}

fn fixed_placement(
    context: &ResizeProofContext<'_>,
    body: &PeriodicBodyPattern,
    steps: isize,
) -> Option<[Vec<u64>; 2]> {
    let last = site_faces(body, body.sites.checked_sub(1)?)?;
    let count = crate::numeric::exact_usize_to_f64(last.len())?;
    if count <= 0. {
        return None;
    }
    let total = last.iter().try_fold(0., |total, id| {
        Some(total + dot(face_center(context.source.face(*id)?)?, body.axis))
    })?;
    let threshold = body.pitch_mm.mul_add(0.5, total / count) - TOL.periodic_resize_mm;
    let mut groups = [Vec::new(), Vec::new()];
    for &id in &body.fixed_face_ids {
        let projected = dot(face_center(context.source.face(id)?)?, body.axis);
        groups[usize::from(projected > threshold && steps != 0)].push(id);
    }
    Some(groups)
}

fn validate_source_grammar(
    source: &ReducedSolid,
    target: &ReducedSolid,
    body: &PeriodicBodyPattern,
    new_sites: usize,
) -> Result<()> {
    ensure!(
        source.solid_id() == body.solid_id && body.sites >= 4 && new_sites >= 4,
        "invalid housing identity or site count"
    );
    ensure!(
        !body.repeat_face_families.is_empty()
            && body
                .repeat_face_families
                .iter()
                .all(|family| family.face_ids.len() == body.sites),
        "incomplete housing repeat families"
    );
    let mut classified = HashSet::new();
    for &id in body
        .fixed_face_ids
        .iter()
        .chain(&body.stretch_face_ids)
        .chain(
            body.repeat_face_families
                .iter()
                .flat_map(|family| &family.face_ids),
        )
    {
        ensure!(
            source.face(id).is_some() && classified.insert(id),
            "housing source face #{id} has a missing or overlapping classification"
        );
    }
    ensure!(
        classified.len() == source.faces().count(),
        "source housing boundary is not fully classified"
    );
    let expected = body
        .repeat_face_families
        .len()
        .checked_mul(new_sites)
        .and_then(|n| n.checked_add(body.fixed_face_ids.len()))
        .and_then(|n| n.checked_add(body.stretch_face_ids.len()))
        .context("housing face count overflow")?;
    ensure!(
        expected == target.faces().count(),
        "output housing face count differs from source grammar"
    );
    Ok(())
}

/// Check every source-prescribed site, terminal patch and spanning trim
/// against independently recovered output geometry. The output grammar and
/// face identifiers are not used to derive the expected placement.
///
/// # Errors
/// Returns an error when the source partition is incomplete, the output
/// topology is inconsistent, or any bounded face lacks a unique geometric
/// correspondence.
pub fn prove_body_resize(
    source: &ReducedSolid,
    target: &ReducedSolid,
    body: &PeriodicBodyPattern,
    new_sites: usize,
) -> Result<PeriodicResizeBoundaryProof> {
    validate_source_grammar(source, target, body, new_sites)?;
    let mut context = proof_context(source, target, body.axis, body.pitch_mm)?;
    let lookup = FaceLookup::new(target, body.axis).context("cannot index housing faces")?;
    let steps = new_sites.cast_signed() - body.sites.cast_signed();
    for j in 0..new_sites {
        let i = if j < body.sites { j } else { body.sites / 2 };
        let group = site_faces(body, i).context("missing source housing site")?;
        lookup.match_group(&mut context, &group, j.cast_signed() - i.cast_signed())?;
    }
    let [left, right] =
        fixed_placement(&context, body, steps).context("cannot resolve fixed housing patches")?;
    lookup.match_group(&mut context, &left, 0)?;
    lookup.match_group(&mut context, &right, steps)?;
    let remaining = target
        .faces()
        .filter(|face| !context.target_faces.contains(&face.id))
        .map(|face| face.id)
        .collect::<Vec<_>>();
    let plan = span_plan(&context, body, new_sites)
        .context("cannot certify source housing spanning seam grammar")?;
    let vertices = placed_vertices(&context);
    let shift = context
        .signed_delta(steps)
        .context("unrepresentable count shift")?;
    context.match_spanning(
        &body.stretch_face_ids,
        &remaining,
        shift,
        |context, face, edges| {
            context.expected_edges(face, edges, |edge, outer| {
                expected_shared_edge(context, &vertices, &plan, &edge, outer)
            })
        },
    )?;
    context.finish()
}
