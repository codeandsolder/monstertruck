//! Recover a formed sheet from maximal parallel bend groups and the remaining
//! planar patches. A group can have branching flanges, multiple coaxial-radius pairs,
//! and partitioned end caps; a complete common transverse cap is an exact
//! analytic extrusion proposal for the group. All proposals remain subject to
//! the independent whole-solid reconstruction proof.
use super::{
    CadFragment, CadFragmentSource, SourceRecovery,
    cap_assembly::{AssemblyFrame, compose_caps},
};
use crate::brep::{CurveSupport, SurfaceSupport};

use crate::cad_kernel::CadKernel;
use crate::formed_sheet::{self, FormedSheetEvidence, SheetCylinderPair};
use crate::math3::{add, cross, dot, mul, norm, normalize, sub};
use crate::profile_curves::analytic_profile_area;
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use crate::solid_extrusions::{
    RecoveredSourceCapExtrusion, cap_contains, source_cap_extrusion_proposal_at_station,
};
use anyhow::Result;
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use std::collections::HashSet;

const LENGTH: f64 = NATIVE_STEP_RECOVERY_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

struct BendGroup<'a> {
    axis: [f64; 3],
    pairs: Vec<&'a SheetCylinderPair>,
}

fn groups(evidence: &FormedSheetEvidence) -> Option<Vec<BendGroup<'_>>> {
    let mut groups: Vec<BendGroup<'_>> = Vec::new();
    for pair in &evidence.cylinder_pairs {
        let axis = normalize(pair.axis, DIRECTION)?;
        if let Some(group) = groups
            .iter_mut()
            .find(|g| norm(cross(g.axis, axis)) <= DIRECTION)
        {
            group.pairs.push(pair);
        } else {
            groups.push(BendGroup {
                axis,
                pairs: vec![pair],
            });
        }
    }
    (groups.len() > 1).then_some(groups)
}

fn face_station(face: &ReducedFace, axis: [f64; 3]) -> Option<[f64; 2]> {
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for edge in face.loop_edges() {
        for point in [edge.start_mm, edge.end_mm] {
            let at = dot(point, axis);
            if !at.is_finite() {
                return None;
            }
            low = low.min(at);
            high = high.max(at);
        }
    }
    (high >= low).then_some([low, high])
}

fn group_caps(
    solid: &ReducedSolid,
    group: &BendGroup<'_>,
) -> Option<Vec<RecoveredSourceCapExtrusion>> {
    let axis = group.axis;
    let face_ids = group
        .pairs
        .iter()
        .flat_map(|pair| [pair.inner_face_id, pair.outer_face_id])
        .collect::<Vec<_>>();
    let mut edge_sets = Vec::new();
    let mut common: Option<[f64; 2]> = None;
    for face_id in face_ids {
        let face = solid.faces().find(|f| f.id == face_id)?;
        let [low, high] = face_station(face, axis)?;
        if high - low <= LENGTH {
            return None;
        }
        if let Some([a, b]) = common {
            if (low - a).abs() > LENGTH || (high - b).abs() > LENGTH {
                return None;
            }
        } else {
            common = Some([low, high]);
        }
        // A complete cap must witness the circular trim of every member,
        // not simply touch one outer radius at a shared vertex.
        let edges = face
            .loop_edges()
            .filter(|e| matches!(e.support, CurveSupport::Circle(_)))
            .map(|e| e.edge_id)
            .collect::<HashSet<_>>();
        if edges.is_empty() {
            return None;
        }
        edge_sets.push(edges);
    }
    let [low, high] = common?;
    let mut candidates = Vec::new();
    for face in solid.faces() {
        let SurfaceSupport::Plane(plane) = face.surface else {
            continue;
        };
        let normal = normalize(plane.normal, DIRECTION)?;
        if norm(cross(normal, axis)) > DIRECTION {
            continue;
        }
        let station = dot(plane.origin_mm, axis);
        let inward = if (station - low).abs() <= LENGTH {
            axis
        } else if (station - high).abs() <= LENGTH {
            mul(axis, -1.0)
        } else {
            continue;
        };
        let outward = mul(normal, if face.surface_forward { 1.0 } else { -1.0 });
        if dot(outward, inward) > -1.0 + DIRECTION {
            continue;
        }
        let cap_edges = face.loop_edges().map(|e| e.edge_id).collect::<HashSet<_>>();
        if !edge_sets.iter().all(|edges| !edges.is_disjoint(&cap_edges)) {
            continue;
        }
        let Some(cap) =
            source_cap_extrusion_proposal_at_station(solid, face.id, inward, high - low)
        else {
            continue;
        };
        let Some(area) = analytic_profile_area(&cap.profile_curves, &cap.inner_profile_loops)
        else {
            continue;
        };
        if area > LENGTH * LENGTH {
            candidates.push((area, cap));
        }
    }
    // Area is a ranking heuristic, not evidence that the opposite cap
    // produces an inferior constructive representation. In particular,
    // a rounding difference between equal areas can select different
    // parameterizations of the same volume.
    candidates.sort_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then_with(|| a.1.cap_face_id.cmp(&b.1.cap_face_id))
    });
    (!candidates.is_empty()).then(|| candidates.into_iter().map(|(_, cap)| cap).collect())
}

fn remaining_plane_caps(
    solid: &ReducedSolid,
    evidence: &FormedSheetEvidence,
    bend_caps: &[&RecoveredSourceCapExtrusion],
) -> Option<Vec<RecoveredSourceCapExtrusion>> {
    let mut caps = Vec::new();
    for pair in &evidence.plane_pairs {
        let negative = solid.faces().find(|f| f.id == pair.negative_face_id)?;
        let positive = solid.faces().find(|f| f.id == pair.positive_face_id)?;
        // Containment of corner witnesses is a proposal-selection heuristic,
        // not a material proof. A missing patch cannot pass full boundary equality.
        if [negative, positive]
            .into_iter()
            .flat_map(ReducedFace::loop_edges)
            .flat_map(|e| [e.start_mm, e.end_mm])
            .all(|p| bend_caps.iter().any(|cap| cap_contains(cap, p)))
        {
            continue;
        }
        let inward = normalize(pair.normal, DIRECTION)?;
        let cap = source_cap_extrusion_proposal_at_station(
            solid,
            negative.id,
            inward,
            pair.separation_mm,
        )?;
        caps.push(cap);
    }
    Some(caps)
}

fn bend_cap_choices(
    evidence: &FormedSheetEvidence,
    solid: &ReducedSolid,
) -> Option<Vec<Vec<RecoveredSourceCapExtrusion>>> {
    let mut groups = groups(evidence)?;
    if evidence.paired_cylindrical_faces != evidence.cylindrical_faces
        || !evidence.patch_graph_connected
    {
        return None;
    }
    // Start on a simple bend group; attach its planar flange before more
    // complicated branched groups. Prefer contact continuity over face IDs.
    groups.sort_by_key(|g| g.pairs.len());
    groups
        .iter()
        .map(|group| group_caps(solid, group))
        .collect()
}

/// Visit the ranked combinations lazily. Prefer alternatives in the first
/// (simplest) group before changing the next group. Each combination must
/// independently account for the remaining planar material and pass the
/// complete source proof; no area comparison can replace that proof.
fn cap_selection_indices(
    choices: &[Vec<RecoveredSourceCapExtrusion>],
) -> impl Iterator<Item = Vec<usize>> + use<> {
    let lengths = choices.iter().map(Vec::len).collect::<Vec<_>>();
    let mut next = (!lengths.is_empty() && lengths.iter().all(|&len| len != 0))
        .then(|| vec![0; lengths.len()]);
    std::iter::from_fn(move || {
        let indices = next.take()?;
        let mut following = indices.clone();
        let has_next = following.iter_mut().zip(&lengths).any(|(index, &len)| {
            *index += 1;
            if *index < len {
                true
            } else {
                *index = 0;
                false
            }
        });
        next = has_next.then_some(following);
        Some(indices)
    })
}

/// A common assembly frame determined by the terminal and branch directions,
/// not by world coordinate signs. Keep the original exact local sketches.
fn assembly_frame(
    caps: &[&RecoveredSourceCapExtrusion],
    solid: &ReducedSolid,
) -> Option<AssemblyFrame> {
    let first = caps.first()?;
    let last = caps.last()?;
    let transverse = cross(first.z_axis, last.z_axis);
    let mut y = normalize(transverse, DIRECTION)?;
    // The first uncovered flat flange supplies the free-end direction.
    let terminal = caps.get(1)?;
    let center = |cap: &RecoveredSourceCapExtrusion| {
        add(cap.origin_mm, mul(cap.z_axis, cap.height_mm * 0.5))
    };
    if dot(sub(center(terminal), center(last)), y) < 0.0 {
        y = mul(y, -1.0);
    }
    let mut z = last.z_axis;
    if dot(sub(center(last), center(first)), z) < 0.0 {
        z = mul(z, -1.0);
    }
    let x = normalize(cross(y, z), DIRECTION)?;
    let y = cross(z, x);
    AssemblyFrame::centered(
        [x, y, z],
        solid
            .faces()
            .flat_map(ReducedFace::loop_edges)
            .flat_map(|edge| [edge.start_mm, edge.end_mm]),
    )
}

/// Generate editable bend-group assemblies on either authored or native
/// topology. No material claim is made until the caller proves the whole
/// boundary (including any pending forward journal).
pub fn proposals(solid: &ReducedSolid) -> impl Iterator<Item = Result<CadFragment>> + '_ {
    let choices = formed_sheet::detect_from_reduced(solid, 2, 1)
        .filter(|_| solid.validate_closed_topology().is_some())
        .and_then(|evidence| {
            let choices = bend_cap_choices(&evidence, solid)?;
            Some((evidence, choices))
        });
    choices
        .into_iter()
        .flat_map(move |(evidence, choices)| {
            // Own only the ranked choice sets and the current index vector.
            // Keep each candidate's source caps borrowed until its model is
            // assembled; do not materialize the Cartesian product.
            let choices = std::sync::Arc::new(choices);
            cap_selection_indices(&choices).filter_map(move |indices| {
                let bend_caps = choices
                    .iter()
                    .zip(&indices)
                    .map(|(group, &index)| &group[index])
                    .collect::<Vec<_>>();
                let planar = remaining_plane_caps(solid, &evidence, &bend_caps)?;
                let (&first, remaining) = bend_caps.split_first()?;
                let caps = std::iter::once(first)
                    .chain(&planar)
                    .chain(remaining.iter().copied())
                    .collect::<Vec<_>>();
                let frame = assembly_frame(&caps, solid);
                Some((std::sync::Arc::clone(&choices), indices, planar, frame))
            })
        })
        .flat_map(move |(choices, indices, planar, frame)| {
            std::iter::once(None)
                .chain(frame.map(Some))
                .map(move |frame| {
                    let mut bend_caps = choices
                        .iter()
                        .zip(&indices)
                        .map(|(group, &index)| &group[index]);
                    let first = bend_caps
                        .next()
                        .ok_or_else(|| anyhow::anyhow!("empty bend selection"))?;
                    let caps = std::iter::once(first).chain(&planar).chain(bend_caps);
                    let cap_face_ids = caps.clone().map(|cap| cap.cap_face_id).collect();
                    let (model, root) = compose_caps(caps, frame, None)?;
                    Ok(CadFragment {
                        source: CadFragmentSource::FormedSheetExtrusionUnion {
                            solid_id: solid.solid_id(),
                            face_ids: solid.faces().map(|face| face.id).collect(),
                            cap_face_ids,
                        },
                        model,
                        root,
                    })
                })
        })
}

pub(super) fn recover<K: CadKernel>(
    source: &SourceRecovery<'_, K>,
    ceiling: Option<u64>,
) -> Result<Option<CadFragment>> {
    let Some(solid) = source.reduced_solid() else {
        return Ok(None);
    };
    source.first_proven_fragment(solid, proposals(solid), ceiling)
}
#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::cad_ir::CadNode;
    use crate::cad_recovery::rebuilt_kernel_boundary_matches_source;
    #[test]
    fn multi_axis_sheet_source_recovery() -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let cases: &[&[u8]] = &[
            include_bytes!("../../validation/fixtures/synthetic_formed_sheet_tab.step"),
            include_bytes!("../../validation/fixtures/synthetic_formed_sheet_wide_tab.step"),
        ];
        for &bytes in cases {
            let source = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
            let entities = &source.data[0].entities;
            let ids = crate::brep::manifold_solid_ids(entities);
            let &[id] = ids.as_slice() else {
                anyhow::bail!("expected one authored formed sheet");
            };
            let report = crate::complete_ir::recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
            assert_eq!(report.body_count, 1);
            assert_eq!(
                report.constructively_recovered_solid_count, 1,
                "source #{id}: {:?}",
                report.kernel_recovery_failures
            );
            let [selected] = report.extrusion_core_unions.as_slice() else {
                anyhow::bail!("expected one grouped-bend extrusion union for source #{id}")
            };
            let fragment = &selected.fragment;
            assert!(
                matches!(&fragment.source,CadFragmentSource::FormedSheetExtrusionUnion{solid_id,cap_face_ids,..} if *solid_id==id && cap_face_ids.len()==3),
                "{:?}",
                fragment.source
            );
            fragment.model.validate()?;
            assert_eq!(
                fragment
                    .model
                    .nodes
                    .iter()
                    .filter(|n| matches!(n, CadNode::Extrude { .. }))
                    .count(),
                3
            );
            let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
            assert!(kernel.summarize(&evaluated).is_single_solid());
            assert!(rebuilt_kernel_boundary_matches_source(
                &kernel, &evaluated, id, entities
            )?);
        }
        Ok(())
    }
}
