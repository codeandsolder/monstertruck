//! Find a constructive union of material-only source cap extrusions.
//!
//! Finite boundary witnesses are used solely to select proposals, never to
//! establish equivalence. Only a native whole-source boundary proof admits a
//! recovered solid.
use super::{
    CadFragment, CadFragmentSource, SourceRecovery,
    cap_assembly::{AssemblyFrame, proven_cap_assembly, proven_separated_cap_assembly},
};
use crate::cad_kernel::CadKernel;
use crate::math3::{dot, sub};
use crate::reduced_brep::ReducedFace;
use crate::solid_extrusions::{
    RecoveredSourceCapExtrusion, cap_contains, profile_contains_with_rotated_ray,
    signed_area_curves, source_boundary_edge_witness_points,
};
use anyhow::Result;
use monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
use rustc_hash::FxHashMap;
use std::collections::HashSet;

const LENGTH: f64 = NATIVE_STEP_RECOVERY_MM;

fn strict_contains(cap: &RecoveredSourceCapExtrusion, point: [f64; 3]) -> bool {
    let delta = sub(point, cap.origin_mm);
    let depth = dot(delta, cap.z_axis);
    let margin = 4.0 * LENGTH;
    if depth <= margin || depth >= cap.height_mm - margin {
        return false;
    }
    let point = [dot(delta, cap.x_axis), dot(delta, cap.y_axis)];
    profile_contains_with_rotated_ray(&cap.profile_curves, point, margin) == Some(true)
        && cap
            .inner_profile_loops
            .iter()
            .all(|ring| profile_contains_with_rotated_ray(ring, point, margin) == Some(false))
}

fn volume(cap: &RecoveredSourceCapExtrusion) -> Option<f64> {
    if cap
        .profile_curves
        .iter()
        .chain(cap.inner_profile_loops.iter().flatten())
        .any(crate::profile_curves::RecoveredProfileCurve::is_spline)
    {
        return None;
    }
    let volume = (signed_area_curves(&cap.profile_curves).abs()
        - cap
            .inner_profile_loops
            .iter()
            .map(|r| signed_area_curves(r).abs())
            .sum::<f64>())
        * cap.height_mm;
    (volume.is_finite() && volume > 0.0).then_some(volume)
}

struct Candidate<'a> {
    cap: &'a RecoveredSourceCapExtrusion,
    volume: f64,
    witnesses: Vec<usize>,
}

/// A geometric point can occur on several source edges. Evaluate it once
/// per cap, but retain its original multiplicity in greedy coverage scores.
/// Otherwise deduplication could silently change the selected cap sequence.
struct WeightedWitness {
    point: [f64; 3],
    weight: usize,
}

fn weighted_witnesses(points: &[[f64; 3]]) -> Vec<WeightedWitness> {
    let mut indices = FxHashMap::<[u64; 3], usize>::default();
    let mut witnesses: Vec<WeightedWitness> = Vec::new();
    for &point in points {
        let index = *indices.entry(point.map(f64::to_bits)).or_insert_with(|| {
            let index = witnesses.len();
            witnesses.push(WeightedWitness { point, weight: 0 });
            index
        });
        witnesses[index].weight += 1;
    }
    witnesses
}

fn select_caps<'a>(
    caps: &'a [RecoveredSourceCapExtrusion],
    witnesses: &[[f64; 3]],
) -> Option<Vec<&'a RecoveredSourceCapExtrusion>> {
    if witnesses.is_empty() {
        return None;
    }
    let remaining_weight = witnesses.len();
    let witnesses = weighted_witnesses(witnesses);
    let mut candidates = caps
        .iter()
        .filter_map(|cap| {
            let volume = volume(cap)?;
            if witnesses.iter().any(|w| strict_contains(cap, w.point)) {
                return None;
            }
            let covered = witnesses
                .iter()
                .enumerate()
                .filter_map(|(i, w)| cap_contains(cap, w.point).then_some(i))
                .collect::<Vec<_>>();
            (!covered.is_empty()).then_some(Candidate {
                cap,
                volume,
                witnesses: covered,
            })
        })
        .collect::<Vec<_>>();
    let mut uncovered = vec![true; witnesses.len()];
    let mut remaining = remaining_weight;
    let mut selected = Vec::new();
    while remaining > 0 {
        let (index, gain) = candidates
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let gain = c
                    .witnesses
                    .iter()
                    .filter(|&&j| uncovered[j])
                    .map(|&j| witnesses[j].weight)
                    .sum::<usize>();
                (i, gain)
            })
            .max_by(|(i, a), (j, b)| {
                a.cmp(b)
                    .then_with(|| candidates[*i].volume.total_cmp(&candidates[*j].volume))
                    .then_with(|| {
                        candidates[*i]
                            .cap
                            .cap_face_id
                            .cmp(&candidates[*j].cap.cap_face_id)
                    })
            })?;
        if gain == 0 {
            return None;
        }
        let candidate = candidates.swap_remove(index);
        for i in candidate.witnesses {
            uncovered[i] = false;
        }
        remaining -= gain;
        selected.push(candidate.cap);
    }
    (selected.len() >= 2).then_some(selected)
}

pub(super) fn recover<K: CadKernel>(
    source: &SourceRecovery<'_, K>,
    ceiling: Option<u64>,
) -> Result<Option<CadFragment>> {
    let solid_id = source.solid_id;
    let Some(solid) = source.reduced_solid() else {
        return Ok(None);
    };
    if solid.validate_closed_topology().is_none() {
        return Ok(None);
    }
    let mut seen = HashSet::new();
    let witnesses = solid
        .faces()
        .flat_map(ReducedFace::loop_edges)
        .filter(|edge| seen.insert(edge.edge_id))
        .flat_map(|edge| {
            [edge.start_mm, edge.end_mm]
                .into_iter()
                .chain(source_boundary_edge_witness_points(edge))
        })
        .collect::<Vec<_>>();
    let caps = source.partial_caps();
    let Some(caps) = select_caps(caps, &witnesses) else {
        return Ok(None);
    };
    // For more than two components, assemble smaller features before the
    // large host, in a shared local frame. This avoids repeatedly classifying
    // the largest curved shell against small, nearly coincident attachments.
    let mut compact = caps
        .iter()
        .map(|&cap| (cap, volume(cap).unwrap_or(0.0)))
        .collect::<Vec<_>>();
    compact.sort_by(|(a, av), (b, bv)| {
        av.total_cmp(bv)
            .then_with(|| a.cap_face_id.cmp(&b.cap_face_id))
    });
    let compact = compact.into_iter().map(|(cap, _)| cap).collect::<Vec<_>>();
    let centered = AssemblyFrame::centered(
        [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        witnesses.iter().copied(),
    );
    let mut proposals = Vec::new();
    if caps.len() > 2
        && let Some(frame) = centered
    {
        proposals.push((compact.as_slice(), Some(frame)));
    }
    proposals.push((caps.as_slice(), None));
    if caps.len() == 2
        && let Some(frame) = centered
    {
        proposals.push((compact.as_slice(), Some(frame)));
    }
    let mut admitted = None;
    for (parts, frame) in proposals {
        if let Some((model, root)) = proven_cap_assembly(parts, frame, source, ceiling)? {
            admitted = Some((model, root, parts));
            break;
        }
    }
    if admitted.is_none() {
        for frame in [None, centered] {
            if let Some((model, root)) =
                proven_separated_cap_assembly(&caps, frame, source, ceiling)?
            {
                admitted = Some((model, root, caps.as_slice()));
                break;
            }
        }
    }
    let Some((mut model, root, caps)) = admitted else {
        return Ok(None);
    };
    let face_ids = super::set_proven_source_boundary(&mut model, root, solid)?;
    Ok(Some(CadFragment {
        source: CadFragmentSource::SourceCapExtrusionUnion {
            solid_id,
            face_ids,
            cap_face_ids: caps.iter().map(|cap| cap.cap_face_id).collect(),
        },
        model,
        root,
    }))
}

#[cfg(test)]
mod selection_tests {
    use super::*;
    use crate::profile_curves::RecoveredProfileCurve;

    fn square(id: u64, x: f64) -> RecoveredSourceCapExtrusion {
        let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
        let curves = (0..corners.len())
            .map(|i| RecoveredProfileCurve::Line {
                source_edge_ids: vec![],
                start_mm: corners[i],
                end_mm: corners[(i + 1) % corners.len()],
            })
            .collect();
        RecoveredSourceCapExtrusion {
            solid_id: 1,
            source_tolerance_mm: 1e-6,
            cap_face_id: id,
            profile_curves: curves,
            inner_profile_loops: vec![],
            origin_mm: [x, 0., 0.],
            x_axis: [1., 0., 0.],
            y_axis: [0., 1., 0.],
            z_axis: [0., 0., 1.],
            height_mm: 1.,
            max_residual_mm: 0.,
        }
    }

    #[test]
    fn repeated_boundary_witnesses_retain_greedy_selection_weight() -> anyhow::Result<()> {
        let repeated = [0., 0., 0.];
        let witnesses = [repeated, repeated, repeated, [2., 0., 0.], [3., 1., 0.]];
        let proposals = [square(10, 0.), square(20, 2.)];
        let caps = select_caps(&proposals, &witnesses)
            .ok_or_else(|| anyhow::anyhow!("both disconnected cap proposals should be selected"))?;
        assert_eq!(
            caps.iter().map(|c| c.cap_face_id).collect::<Vec<_>>(),
            [10, 20]
        );
        Ok(())
    }
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::cad_ir::CadNode;
    use crate::cad_kernel::monstertruck::MonstertruckKernel;
    use crate::cad_recovery::rebuilt_kernel_boundary_matches_source;

    #[test]
    fn source_cap_cover_recovers_bent_sheets() -> Result<()> {
        for (bytes, id, count) in [
            (
                include_bytes!("../../validation/fixtures/native_cap_cover_0712fbbd.step")
                    .as_slice(),
                101,
                2,
            ),
            (
                include_bytes!("../../validation/fixtures/native_centered_cap_1968bb53.step")
                    .as_slice(),
                115,
                3,
            ),
        ] {
            let kernel = MonstertruckKernel::project_standard();
            let parsed = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
            let entities = &parsed.data[0].entities;
            let report = crate::complete_ir::recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
            assert_eq!(report.body_count, 1);
            assert_eq!(
                report.constructively_recovered_solid_count, 1,
                "{:?}",
                report.kernel_recovery_failures
            );
            // Exercise cap coverage independently of competing exact families.
            let index = crate::step_graph::build_index(entities);
            let source = SourceRecovery::from_physical(id, entities, &index, &kernel)
                .ok_or_else(|| anyhow::anyhow!("source boundary unsupported"))?;
            let fragment = recover(&source, None)?
                .ok_or_else(|| anyhow::anyhow!("cap cover failed for source #{id}"))?;
            assert!(
                matches!(&fragment.source, CadFragmentSource::SourceCapExtrusionUnion { solid_id, cap_face_ids, .. } if *solid_id == id && cap_face_ids.len() == count)
            );
            let selected = report.selected_fragments().collect::<Vec<_>>();
            let [winner] = selected.as_slice() else {
                anyhow::bail!("expected one selected source fragment");
            };
            let winner = &winner.fragment;
            eprintln!(
                "source #{id}: cap cover cost {}, selected {:?} cost {}",
                fragment.model.complexity_score(fragment.root)?,
                winner.source,
                winner.model.complexity_score(winner.root)?
            );
            assert_eq!(
                report.source_boundary_verified_solids,
                [report.body_scan.solids[0].source]
            );
            assert!(
                winner.model.complexity_score(winner.root)?
                    <= fragment.model.complexity_score(fragment.root)?
            );
            let shape = kernel.evaluate(&winner.model, winner.root)?;
            assert!(kernel.summarize(&shape).is_single_solid());
            assert!(rebuilt_kernel_boundary_matches_source(
                &kernel, &shape, id, entities
            )?);
            fragment.model.validate()?;
            assert_eq!(
                fragment
                    .model
                    .nodes
                    .iter()
                    .filter(|n| matches!(n, CadNode::Extrude { .. }))
                    .count(),
                count
            );
            let shape = kernel.evaluate(&fragment.model, fragment.root)?;
            assert!(kernel.summarize(&shape).is_single_solid());
            assert!(rebuilt_kernel_boundary_matches_source(
                &kernel, &shape, id, entities
            )?);
        }
        Ok(())
    }
}
