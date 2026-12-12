//! Constructive subtraction from translated, oppositely oriented source caps.
//!
//! The cap scanner identifies candidate filled and empty intervals, not
//! recovered solids. Replaying the host and its cutters must independently
//! reproduce the complete oriented source boundary before admission.

use super::{
    CadFragment, CadFragmentSource, CheapestProvenFragment, ConstructiveStep, MaterialFamily,
    SourceRecovery, channel_round_ends::RoundEndProposal, compose_constructive_sequence_model,
    solid::recover_source_cap_extrusion_model, source_incidence::FaceIncidence,
};
use crate::{
    cad_ir::{BooleanOp, CadModel, NodeId, ProofStatus, Provenance},
    cad_kernel::CadKernel,
    solid_extrusions::{
        CapInterval, RecoveredSolidExtrusion, RecoveredSourceCapExtrusion, SignedCapPairProposal,
        cap_contains, detect_signed_cap_pairs_from_reduced, source_boundary_edge_witness_points,
    },
};
use anyhow::Result;
use monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
use rustc_hash::{FxHashMap, FxHashSet};
use std::{
    cell::OnceCell,
    collections::{HashMap, HashSet},
};

mod convex;

fn cap(prism: &RecoveredSolidExtrusion) -> RecoveredSourceCapExtrusion {
    RecoveredSourceCapExtrusion {
        solid_id: prism.solid_id,
        source_tolerance_mm: prism.source_tolerance_mm,
        cap_face_id: prism.cap_face_ids[0],
        profile_curves: prism.profile_curves.clone(),
        inner_profile_loops: prism.inner_profile_loops.clone(),
        origin_mm: prism.origin_mm,
        x_axis: prism.x_axis,
        y_axis: prism.y_axis,
        z_axis: prism.z_axis,
        height_mm: prism.height_mm,
        max_residual_mm: prism.max_residual_mm,
    }
}

fn model(prism: &RecoveredSolidExtrusion) -> Result<(CadModel, NodeId)> {
    let (mut model, root) = recover_source_cap_extrusion_model(&cap(prism))?;
    model.set_provenance(
        root,
        Provenance {
            source_entity_ids: std::iter::once(prism.solid_id)
                .chain(prism.cap_face_ids)
                .collect(),
            proof: ProofStatus::HeuristicCandidate,
            max_residual_mm: None,
        },
    )?;
    Ok((model, root))
}

fn cutter_cap_witnesses(
    solid: &crate::reduced_brep::ReducedSolid,
    proposal: &SignedCapPairProposal,
) -> Option<Vec<[f64; 3]>> {
    let mut points = Vec::new();
    for id in proposal.prism.cap_face_ids {
        for edge in solid.face(id)?.loop_edges() {
            points.extend([edge.start_mm, edge.end_mm]);
            points.extend(source_boundary_edge_witness_points(edge));
        }
    }
    let mut seen = FxHashSet::default();
    points.retain(|point| seen.insert(point.map(f64::to_bits)));
    (!points.is_empty()).then_some(points)
}

/// Several cutter proposals share actual cap vertices and boundary witnesses.
/// Containment is a pure predicate for one fixed host. Cache exact coordinate
/// bits, never tolerance-quantized points, and discard the cache with the host.
struct HostContainment {
    cap: RecoveredSourceCapExtrusion,
    points: FxHashMap<[u64; 3], bool>,
}

impl HostContainment {
    fn new(host: &RecoveredSolidExtrusion) -> Self {
        Self {
            cap: cap(host),
            points: FxHashMap::default(),
        }
    }

    fn contains(&mut self, point: [f64; 3]) -> bool {
        *self
            .points
            .entry(point.map(f64::to_bits))
            .or_insert_with(|| cap_contains(&self.cap, point))
    }
}

/// Round-end evidence depends only on the source incidence and this cutter,
/// not on the material host currently being considered. Retain it lazily
/// for the lifetime of the immutable source search.
struct CutterEvidence<'a> {
    proposal: &'a SignedCapPairProposal,
    witnesses: Vec<[f64; 3]>,
    rounds: OnceCell<Vec<RoundEndProposal>>,
}

/// Each endpoint of an empty interval has at most one adjacent matching cap.
/// Select mutual unique shortest pairings; a tied endpoint remains ambiguous
/// rather than picking an entity ID. Disjoint intervals may share the same
/// profile and need not share a global axis.
fn adjacent_pairs<'a, 's>(candidates: &[&'a CutterEvidence<'s>]) -> Vec<&'a CutterEvidence<'s>> {
    let mut nearest = HashMap::<u64, (usize, f64, bool)>::new();
    let tolerance = NATIVE_STEP_RECOVERY_MM;
    for (index, candidate) in candidates.iter().enumerate() {
        let height = candidate.proposal.prism.height_mm;
        for face in candidate.proposal.prism.cap_face_ids {
            nearest
                .entry(face)
                .and_modify(|old| {
                    if height < old.1 - tolerance {
                        *old = (index, height, false);
                    } else if (height - old.1).abs() <= tolerance {
                        old.2 = true;
                    }
                })
                .or_insert((index, height, false));
        }
    }
    candidates
        .iter()
        .enumerate()
        .filter_map(|(index, &candidate)| {
            candidate
                .proposal
                .prism
                .cap_face_ids
                .iter()
                .all(|face| {
                    nearest
                        .get(face)
                        .is_some_and(|&(closest, _, tied)| closest == index && !tied)
                })
                .then_some(candidate)
        })
        .collect()
}

fn compose(
    host: &SignedCapPairProposal,
    additions: &[AdditiveFeature],
    cutters: &[&SignedCapPairProposal],
    rounds: &[&RoundEndProposal],
) -> Result<(CadModel, NodeId)> {
    let host_model = model(&host.prism)?;
    let mut models = Vec::with_capacity(cutters.len() + rounds.len());
    for cutter in cutters {
        let extended = convex::through_openings(&host.prism, &cutter.prism);
        models.push(model(extended.as_ref().unwrap_or(&cutter.prism))?);
    }
    for round in rounds {
        models.push(round.model()?);
    }
    let mut steps = vec![ConstructiveStep {
        model: &host_model.0,
        root: host_model.1,
        operation: None,
    }];
    steps.extend(additions.iter().map(|addition| ConstructiveStep {
        model: &addition.model,
        root: addition.root,
        operation: Some(BooleanOp::Union),
    }));
    steps.extend(models.iter().map(|(model, root)| ConstructiveStep {
        model,
        root: *root,
        operation: Some(BooleanOp::Difference),
    }));
    compose_constructive_sequence_model(&steps)
}

struct AdditiveFeature {
    model: CadModel,
    root: NodeId,
    face_ids: Vec<u64>,
}

/// Overlapping source wall claims describe competing terminal extensions,
/// not independent additions. Prefer the maximal witnessed wall coverage.
/// Tied incompatible claims are not selected by entity numbering.
fn select_ruled_extensions(mut candidates: Vec<AdditiveFeature>) -> Vec<AdditiveFeature> {
    for candidate in &mut candidates {
        candidate.face_ids.sort_unstable();
        candidate.face_ids.dedup();
    }
    let overlaps = |a: &AdditiveFeature, b: &AdditiveFeature| {
        a.face_ids
            .iter()
            .any(|id| b.face_ids.binary_search(id).is_ok())
    };
    let preferred = candidates
        .iter()
        .enumerate()
        .map(|(index, candidate)| {
            !candidates.iter().enumerate().any(|(other_index, other)| {
                index != other_index
                    && other.face_ids.len() >= candidate.face_ids.len()
                    && overlaps(candidate, other)
            })
        })
        .collect::<Vec<_>>();
    candidates
        .into_iter()
        .zip(preferred)
        .filter_map(|(candidate, preferred)| preferred.then_some(candidate))
        .collect()
}

fn additive_features(
    lips: &super::tapered_lip::Candidates<'_, '_>,
    host: &SignedCapPairProposal,
    extensions: &[crate::solid_lofts::RuledEndExtension],
    containment: &mut HostContainment,
) -> Result<Vec<AdditiveFeature>> {
    let mut features = Vec::new();
    for extension in extensions {
        if !containment.contains(extension.shoulder_point_mm)
            || containment.contains(extension.tip_point_mm)
        {
            continue;
        }
        let CadFragmentSource::RuledEndExtension {
            tip_face_id,
            wall_face_ids,
            ..
        } = &extension.fragment.source
        else {
            continue;
        };
        let face_ids = std::iter::once(*tip_face_id)
            .chain(wall_face_ids.iter().copied())
            .collect();
        features.push(AdditiveFeature {
            model: extension.fragment.model.clone(),
            root: extension.fragment.root,
            face_ids,
        });
    }
    let mut features = select_ruled_extensions(features);
    for lip in lips.detect(&host.prism) {
        let (model, root) = lip.model()?;
        features.push(AdditiveFeature {
            model,
            root,
            face_ids: lip.source_face_ids().to_vec(),
        });
    }
    Ok(features)
}

fn select_cutters<'a, 's>(
    host: &SignedCapPairProposal,
    cutters: &'a [CutterEvidence<'s>],
    containment: &mut HostContainment,
) -> Vec<&'a CutterEvidence<'s>> {
    // Actual boundary witnesses of a cutter must be contained by the
    // positive prism if this simple subtraction grammar is sufficient.
    // This is only candidate selection, never a material admission proof.
    // For spline profiles the analytic ray predicate is not available;
    // leave the decision to the complete source proof.
    let spline_host = host
        .prism
        .profile_loops()
        .flatten()
        .any(crate::profile_curves::RecoveredProfileCurve::is_spline);
    let eligible = cutters
        .iter()
        .filter(|cutter| spline_host || cutter.witnesses.iter().all(|&p| containment.contains(p)))
        .collect::<Vec<_>>();
    let mut selected: Vec<&CutterEvidence<'_>> = Vec::new();
    for candidate in adjacent_pairs(&eligible) {
        if !selected
            .iter()
            .any(|other| convex::equivalent(&candidate.proposal.prism, &other.proposal.prism))
        {
            selected.push(candidate);
        }
    }
    selected
}

/// Called only after the complete oriented source-boundary proof succeeds.
fn proven_assembly_fragment(
    solid_id: u64,
    host: &SignedCapPairProposal,
    additions: &[AdditiveFeature],
    selected: &[&SignedCapPairProposal],
    rounds: &[&RoundEndProposal],
    mut model: CadModel,
    root: NodeId,
) -> Result<CadFragment> {
    let cutter_cap_face_ids = selected
        .iter()
        .map(|c| c.prism.cap_face_ids)
        .collect::<Vec<_>>();
    let round_end_face_ids = rounds
        .iter()
        .flat_map(|round| round.round_face_ids().iter().copied())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    let additive_face_ids = additions
        .iter()
        .flat_map(|feature| feature.face_ids.iter().copied())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    let mut ids = HashSet::from([solid_id]);
    ids.extend(additive_face_ids.iter().copied());
    ids.extend(host.prism.cap_face_ids);
    ids.extend(cutter_cap_face_ids.iter().flatten().copied());
    for round in rounds {
        ids.extend(round.source_entity_ids().iter().copied());
    }
    let mut source_entity_ids = ids.into_iter().collect::<Vec<_>>();
    source_entity_ids.sort_unstable();
    model.set_provenance(
        root,
        Provenance {
            source_entity_ids,
            proof: ProofStatus::WithinTolerance,
            max_residual_mm: Some(crate::boundary_proof::ANALYTIC_BOUNDARY_PROOF_TOL_MM),
        },
    )?;
    Ok(CadFragment {
        source: CadFragmentSource::SignedCapAssembly {
            solid_id,
            host_cap_face_ids: host.prism.cap_face_ids,
            cutter_cap_face_ids,
            round_end_face_ids,
            additive_face_ids,
        },
        model,
        root,
    })
}

pub(super) fn recover<K: CadKernel>(
    source: &SourceRecovery<'_, K>,
    ceiling: Option<u64>,
) -> Result<Option<CadFragment>> {
    let Some(reduced) = source.reduced_solid() else {
        return Ok(None);
    };
    let proposals = detect_signed_cap_pairs_from_reduced(reduced);
    let incidence = FaceIncidence::new(reduced);
    let lips = super::tapered_lip::Candidates::new(&incidence, &proposals);
    let round_search = super::channel_round_ends::Candidates::new(&incidence);
    let cutters = proposals
        .iter()
        .filter(|p| p.interval == CapInterval::Void)
        .filter_map(|p| {
            Some(CutterEvidence {
                proposal: p,
                witnesses: cutter_cap_witnesses(reduced, p)?,
                rounds: OnceCell::new(),
            })
        })
        .collect::<Vec<_>>();
    let mut best = CheapestProvenFragment::default();
    let extensions = crate::solid_lofts::detect_extended_ruled_end_extensions(reduced);
    for host in proposals
        .iter()
        .filter(|p| p.interval == CapInterval::Material)
    {
        let mut containment = HostContainment::new(&host.prism);
        let selected = select_cutters(host, &cutters, &mut containment);
        let additions = match additive_features(&lips, host, &extensions, &mut containment) {
            Ok(features) => features,
            Err(error) => {
                best.consider(MaterialFamily::SignedCaps, Err(error))?;
                continue;
            }
        };
        if selected.is_empty() && additions.is_empty() {
            continue;
        }
        let rounds = selected
            .iter()
            .flat_map(|cutter| {
                cutter
                    .rounds
                    .get_or_init(|| round_search.detect(&cutter.proposal.prism))
                    .iter()
            })
            .collect::<Vec<_>>();
        let selected = selected
            .iter()
            .map(|cutter| cutter.proposal)
            .collect::<Vec<_>>();
        // Compare the plain interval grammar with all independently witnessed
        // additions and terminations. No arbitrary feature-subset search.
        for (additions, rounds) in [
            (&[][..], &[][..]),
            (&[][..], rounds.as_slice()),
            (additions.as_slice(), &[][..]),
            (additions.as_slice(), rounds.as_slice()),
        ]
        .into_iter()
        .enumerate()
        .filter_map(|(variant, pair)| {
            let (additions, rounds) = pair;
            if (variant & 1 != 0 && rounds.is_empty())
                || (variant & 2 != 0 && additions.is_empty())
                || (selected.is_empty() && additions.is_empty())
            {
                return None;
            }
            Some(pair)
        }) {
            let (model, root) = match compose(host, additions, &selected, rounds) {
                Ok(candidate) => candidate,
                Err(error) => {
                    best.consider(MaterialFamily::SignedCaps, Err(error))?;
                    continue;
                }
            };
            if !source
                .proves(
                    &model,
                    root,
                    best.ceiling(ceiling, MaterialFamily::SignedCaps),
                )
                .unwrap_or(false)
            {
                continue;
            }
            best.consider(
                MaterialFamily::SignedCaps,
                proven_assembly_fragment(
                    source.solid_id,
                    host,
                    additions,
                    &selected,
                    rounds,
                    model,
                    root,
                )
                .map(Some),
            )?;
        }
    }
    best.finish()
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        brep,
        cad_ir::{CadNode, Primitive, RigidTransform},
        cad_kernel::monstertruck::MonstertruckKernel,
        step_graph::build_index,
    };
    use anyhow::Context;
    use monstertruck_io::step::load::{ParsedStepSource, StepModelSpace};

    #[test]
    fn source_side_channel_recovers_as_editable_prism_difference() -> Result<()> {
        let kernel = MonstertruckKernel::project_standard();
        let mut design = CadModel::new();
        let host = design.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [10.0, 8.0, 6.0],
        }));
        let cutter = design.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [2.0, 3.0, 2.0],
        }));
        let cutter = design.add_node(CadNode::Transform {
            child: cutter,
            transform: RigidTransform::translation_mm([4.0, -1.0, 2.0]),
        });
        let root = design.add_node(CadNode::Boolean {
            op: BooleanOp::Difference,
            children: vec![host, cutter],
        });
        design.add_root(root)?;
        let evaluated = kernel.evaluate(&design, root)?;
        assert!(kernel.summarize(&evaluated).is_single_solid());
        let step = kernel.to_step(&evaluated)?;
        let exchange = ParsedStepSource::parse(step.as_bytes())?.exchange;
        let entities = &exchange.data[0].entities;
        let index = build_index(entities);
        let ids = brep::manifold_solid_ids(entities);
        let [id] = ids.as_slice() else {
            anyhow::bail!("expected one exported solid");
        };
        let source = SourceRecovery::from_physical(*id, entities, &index, &kernel)
            .context("original source boundary not certified")?;
        let fragment =
            recover(&source, None)?.context("source channel not automatically recovered")?;
        assert!(matches!(
            fragment.source,
            CadFragmentSource::SignedCapAssembly { .. }
        ));
        assert!(source.proves(&fragment.model, fragment.root, None)?);
        Ok(())
    }
    #[test]
    fn mixed_source_assembly_discovers_all_attached_features() -> Result<()> {
        use crate::{
            reduced_brep::ReducedSolid, solid_lofts::detect_extended_ruled_end_extensions,
        };
        let exchange = ParsedStepSource::parse(include_bytes!(
            "../../validation/fixtures/native_mixed_treatment_4a6356.step"
        ))?
        .exchange;
        let entities = &exchange.data[0].entities;
        let index = build_index(entities);
        let reduced = ReducedSolid::from_step(
            171,
            entities,
            &index,
            StepModelSpace::AUTHORED,
            crate::source_accuracy::source_recovery_tolerance_mm(171, entities, &index),
        )
        .context("mixed source")?;
        let proposals = detect_signed_cap_pairs_from_reduced(&reduced);
        let host = proposals
            .iter()
            .find(|p| p.interval == CapInterval::Material && p.prism.cap_face_ids == [620, 1159])
            .context("host")?;
        let cutter = proposals
            .iter()
            .find(|p| p.interval == CapInterval::Void && p.prism.cap_face_ids == [391, 429])
            .context("channel")?;
        let extensions = detect_extended_ruled_end_extensions(&reduced);
        let incidence = FaceIncidence::new(&reduced);
        let lips = super::super::tapered_lip::Candidates::new(&incidence, &proposals);
        let mut containment = HostContainment::new(&host.prism);
        let additions = additive_features(&lips, host, &extensions, &mut containment)?;
        assert!(
            additions.iter().any(|p| p
                .model
                .nodes
                .iter()
                .any(|n| matches!(n, CadNode::Loft { sections } if sections.len() == 4))),
            "missing attached multistage loft"
        );
        assert!(
            additions
                .iter()
                .any(|p| p.face_ids.contains(&175) && p.face_ids.contains(&299)),
            "missing attached tangent lip"
        );
        assert_eq!(
            additions.len(),
            2,
            "competing partial lofts must not be composed twice"
        );
        let rounds =
            super::super::channel_round_ends::Candidates::new(&incidence).detect(&cutter.prism);
        assert_eq!(rounds.len(), 2);
        let kernel = MonstertruckKernel::standard_mm(1e-5);
        let source = SourceRecovery::from_physical(171, entities, &index, &kernel);
        // The two off-carrier edges have independently bounded deviations
        // below the engineering recovery allowance (see the cylinder-healing
        // regression). The original source is admissible at that accuracy,
        // without replacing those edges or claiming exact geometry.
        assert!(source.is_some());
        let (model, root) = compose(
            host,
            &additions,
            &[cutter],
            &rounds.iter().collect::<Vec<_>>(),
        )?;
        assert_eq!(model.roots, [root]);
        model.validate()?;
        Ok(())
    }
    #[test]
    fn healed_mixed_source_recovers_as_complete_signed_cap_assembly() -> Result<()> {
        use crate::full_source_cylinder_healing::{
            FullSourceCylinderRepair, heal_cylinder_step_document,
        };
        let requests = [1049, 1063].map(|edge_id| FullSourceCylinderRepair {
            data_section: 0,
            solid_id: 171,
            edge_id,
            endpoint_tolerance_mm: 1e-8,
            target_gap_mm: 1e-9,
            max_source_displacement_mm: 0.000_4,
            leader_tolerance_mm: 2e-10,
            max_leader_segments: 8192,
        });
        let healed = heal_cylinder_step_document(
            include_bytes!("../../validation/fixtures/native_mixed_treatment_4a6356.step"),
            &requests,
        )?;
        let exchange = ParsedStepSource::parse(healed.step.as_bytes())?.exchange;
        let entities = &exchange.data[0].entities;
        let index = build_index(entities);
        let kernel = MonstertruckKernel::project_standard();
        let source = SourceRecovery::from_physical(171, entities, &index, &kernel)
            .context("repaired source boundary not certified")?;
        let report = crate::complete_ir::recover_complete_ir_with_kernel_bytes(
            healed.step.as_bytes(),
            &kernel,
        )?;
        assert_eq!(report.body_count, 1);
        assert_eq!(
            report.constructively_recovered_solid_count, 1,
            "{:?}",
            report.kernel_recovery_failures
        );
        assert_eq!(
            report.source_boundary_verified_solids,
            [report.body_scan.solids[0].source]
        );
        let selected = report.selected_fragments().collect::<Vec<_>>();
        let [chosen] = selected.as_slice() else {
            anyhow::bail!("complete mixed assembly not recovered");
        };
        let fragment = &chosen.fragment;
        let CadFragmentSource::SignedCapAssembly {
            host_cap_face_ids,
            cutter_cap_face_ids,
            round_end_face_ids,
            additive_face_ids,
            ..
        } = &fragment.source
        else {
            anyhow::bail!(
                "expected source-derived signed-cap assembly, got {:?}",
                fragment.source
            );
        };
        assert_eq!(*host_cap_face_ids, [620, 1159]);
        assert_eq!(cutter_cap_face_ids, &[[391, 429]]);
        assert_eq!(round_end_face_ids, &[68, 680, 1079]);
        assert!(additive_face_ids.contains(&175) && additive_face_ids.contains(&156));
        assert!(source.proves(&fragment.model, fragment.root, None)?);
        Ok(())
    }
}
