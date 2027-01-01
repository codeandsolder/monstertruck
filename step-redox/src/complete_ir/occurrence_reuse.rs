use super::{BodyReusePlan, source_solid_id};
use crate::body_reuse::BodyReuse;
use crate::cad_ir::{CadNode, ProofStatus, Provenance, RigidTransform};
use crate::cad_recovery::{CadFragment, CadFragmentSource};
use anyhow::Result;
use std::collections::{BTreeMap, HashMap};

/// Transfer every authored reference, never a kernel-local identity.
#[expect(
    clippy::too_many_lines,
    reason = "Map every fragment variant exhaustively to retain typed authored roles."
)]
fn remap_source(source: &mut CadFragmentSource, ids: &HashMap<u64, u64>) -> Option<()> {
    let remap = |values: &mut [u64]| -> Option<()> {
        for value in values {
            *value = *ids.get(value)?;
        }
        Some(())
    };
    let solid = match source {
        CadFragmentSource::SolidExtrusion {
            solid_id,
            cap_face_ids,
            side_face_ids,
        } => {
            remap(cap_face_ids)?;
            remap(side_face_ids)?;
            solid_id
        }
        CadFragmentSource::SolidLoft {
            solid_id,
            cap_face_groups,
            side_face_ids,
        } => {
            for group in cap_face_groups {
                remap(group)?;
            }
            remap(side_face_ids)?;
            solid_id
        }
        CadFragmentSource::SolidRevolution { solid_id, face_ids }
        | CadFragmentSource::SolidSweep {
            solid_id, face_ids, ..
        }
        | CadFragmentSource::SectionalExtrusionUnion {
            solid_id, face_ids, ..
        }
        | CadFragmentSource::SectionalLoftUnion {
            solid_id, face_ids, ..
        }
        | CadFragmentSource::SectionalExtrusionTransitions {
            solid_id, face_ids, ..
        }
        | CadFragmentSource::ClippedCoaxialExtrusion { solid_id, face_ids } => {
            remap(face_ids)?;
            solid_id
        }
        CadFragmentSource::RadialSlotRevolution {
            solid_id,
            base_face_ids,
            slot_face_ids,
        } => {
            remap(base_face_ids)?;
            remap(slot_face_ids)?;
            solid_id
        }
        CadFragmentSource::RevolvedRoundTail {
            solid_id,
            head_face_ids,
            tail_face_ids,
        } => {
            remap(head_face_ids)?;
            remap(tail_face_ids)?;
            solid_id
        }
        CadFragmentSource::ExtrusionCoreUnion {
            solid_id,
            cap_face_ids,
        } => {
            for pair in cap_face_ids {
                remap(pair)?;
            }
            solid_id
        }
        CadFragmentSource::FormedSheetPatchUnion {
            solid_id,
            face_ids,
            skin_face_pairs,
        } => {
            remap(face_ids)?;
            for pair in skin_face_pairs {
                remap(pair)?;
            }
            solid_id
        }
        CadFragmentSource::FormedSheetExtrusionUnion {
            solid_id,
            face_ids,
            cap_face_ids,
        }
        | CadFragmentSource::SourceCapExtrusionUnion {
            solid_id,
            face_ids,
            cap_face_ids,
        } => {
            remap(face_ids)?;
            remap(cap_face_ids)?;
            solid_id
        }
        CadFragmentSource::SignedCapAssembly {
            solid_id,
            host_cap_face_ids,
            cutter_cap_face_ids,
            round_end_face_ids,
            additive_face_ids,
        } => {
            remap(host_cap_face_ids)?;
            for pair in cutter_cap_face_ids {
                remap(pair)?;
            }
            remap(round_end_face_ids)?;
            remap(additive_face_ids)?;
            solid_id
        }
        CadFragmentSource::CapExtrusionRuledEnds {
            solid_id,
            cap_face_id,
            tip_face_ids,
        } => {
            *cap_face_id = *ids.get(cap_face_id)?;
            remap(tip_face_ids)?;
            solid_id
        }
        CadFragmentSource::ExtrusionCoreRuledEnds {
            solid_id,
            cap_face_ids,
            tip_face_ids,
        } => {
            for pair in cap_face_ids {
                remap(pair)?;
            }
            remap(tip_face_ids)?;
            solid_id
        }
        CadFragmentSource::EdgeTreatmentComposite {
            solid_id,
            treatment_face_ids,
        } => {
            remap(treatment_face_ids)?;
            solid_id
        }
        CadFragmentSource::ScrewGrooveComposite {
            solid_id,
            screw_face_ids,
        } => {
            remap(screw_face_ids)?;
            solid_id
        }
        CadFragmentSource::BoundaryFeatureComposite { solid_id, .. }
        | CadFragmentSource::SameDomainNormalized { solid_id } => solid_id,
        // Descriptive partial models or native-only face roles require their own recovery.
        CadFragmentSource::PeriodicChain { .. }
        | CadFragmentSource::RuledEndExtension { .. }
        | CadFragmentSource::NativeConstructive { .. } => return None,
    };
    *solid = *ids.get(solid)?;
    Some(())
}

/// Reuse the representative's geometry, but never its original-source proof or IDs.
pub(super) fn instantiate(fragment: &CadFragment, reuse: &BodyReuse) -> Option<CadFragment> {
    if source_solid_id(&fragment.source) != reuse.representative {
        return None;
    }
    let identical_placement = reuse.exact_values && reuse.transform == RigidTransform::identity();
    let mut fragment = fragment.clone();
    remap_source(&mut fragment.source, &reuse.entities)?;
    // Periodic-chain nodes also embed a source-solid ID and authored site coordinates.
    if fragment
        .model
        .nodes
        .iter()
        .any(|node| matches!(node, CadNode::PeriodicChain(_)))
    {
        return None;
    }
    for evidence in fragment.model.provenance.values_mut() {
        for id in &mut evidence.source_entity_ids {
            *id = *reuse.entities.get(id)?;
        }
        // An association survives the bijection; the source-specific numerical
        // residual does not. The native caller independently certifies the placed body.
        if !identical_placement {
            if matches!(
                evidence.proof,
                ProofStatus::Exact | ProofStatus::WithinTolerance
            ) {
                evidence.proof = ProofStatus::StructurallyProven;
            }
            evidence.max_residual_mm = None;
        }
    }
    if identical_placement {
        fragment.model.validate().ok()?;
        return Some(fragment);
    }
    let target = source_solid_id(&fragment.source);
    fragment.model.roots.clear();
    let root = fragment.model.add_node(CadNode::Transform {
        transform: reuse.transform,
        child: fragment.root,
    });
    fragment
        .model
        .set_provenance(
            root,
            Provenance {
                source_entity_ids: vec![target],
                proof: ProofStatus::StructurallyProven,
                max_residual_mm: None,
            },
        )
        .ok()?;
    fragment.model.add_root(root).ok()?;
    fragment.model.validate().ok()?;
    fragment.root = root;
    Some(fragment)
}

/// Share successful per-body parser proposals. Missing or unsupported proposals
/// fall back to the original detector, including when a group member is outside
/// the current unresolved scope.
pub(super) fn recover_grouped(
    ids: &[u64],
    plan: &BodyReusePlan,
    mut recover: impl FnMut(&[u64]) -> Result<Vec<CadFragment>>,
) -> Result<Vec<CadFragment>> {
    let mut targets = ids.to_vec();
    targets.sort_unstable();
    targets.dedup();
    let representative = |id| {
        plan.reuse_for(id)
            .filter(|reuse| targets.binary_search(&reuse.representative).is_ok())
            .map_or(id, |reuse| reuse.representative)
    };
    let first = targets
        .iter()
        .copied()
        .filter(|&id| representative(id) == id)
        .collect::<Vec<_>>();
    let mut fragments = recover(&first)?;
    let by_source = fragments.iter().fold(
        BTreeMap::<u64, Vec<&CadFragment>>::new(),
        |mut by_source, fragment| {
            by_source
                .entry(source_solid_id(&fragment.source))
                .or_default()
                .push(fragment);
            by_source
        },
    );
    let mut expanded = Vec::new();
    let mut fallback = Vec::new();
    for target in targets
        .iter()
        .copied()
        .filter(|&id| representative(id) != id)
    {
        let Some(reuse) = plan.reuse_for(target) else {
            fallback.push(target);
            continue;
        };
        let proposals = by_source
            .get(&reuse.representative)
            .filter(|candidates| !candidates.is_empty());
        if let Some(instances) = proposals.and_then(|candidates| {
            candidates
                .iter()
                .map(|candidate| instantiate(candidate, reuse))
                .collect::<Option<Vec<_>>>()
        }) {
            expanded.extend(instances);
        } else {
            fallback.push(target);
        }
    }
    fragments.extend(expanded);
    if !fallback.is_empty() {
        fragments.extend(recover(&fallback)?);
    }
    Ok(fragments)
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::cad_ir::{CadModel, Primitive};
    use anyhow::Context;

    fn sample() -> Result<CadFragment> {
        let mut model = CadModel::new();
        let root = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [2., 3., 4.],
        }));
        model.add_root(root)?;
        model.set_provenance(
            root,
            Provenance {
                source_entity_ids: vec![1, 2, 3],
                proof: ProofStatus::Exact,
                max_residual_mm: None,
            },
        )?;
        Ok(CadFragment {
            source: CadFragmentSource::SolidExtrusion {
                solid_id: 1,
                cap_face_ids: [2, 3],
                side_face_ids: vec![4],
            },
            model,
            root,
        })
    }

    fn translated() -> BodyReuse {
        BodyReuse {
            representative: 1,
            transform: RigidTransform::translation_mm([17., -5., 3.]),
            entities: HashMap::from([(1, 11), (2, 12), (3, 13), (4, 14)]),
            exact_values: true,
        }
    }

    #[test]
    fn placed_fragment_preserves_occurrence_identity_without_inherited_residual() -> Result<()> {
        let source = sample()?;
        let mapping = translated();
        let target = instantiate(&source, &mapping).context("placed fragment")?;
        assert_eq!(
            target.source,
            CadFragmentSource::SolidExtrusion {
                solid_id: 11,
                cap_face_ids: [12, 13],
                side_face_ids: vec![14],
            }
        );
        assert_eq!(
            target.model.node(target.root)?,
            &CadNode::Transform {
                transform: mapping.transform,
                child: source.root,
            }
        );
        assert_eq!(
            target.model.provenance[&source.root].source_entity_ids,
            [11, 12, 13]
        );
        assert_eq!(
            target.model.provenance[&source.root].proof,
            ProofStatus::StructurallyProven
        );
        assert_eq!(
            target.model.provenance[&target.root].source_entity_ids,
            [11]
        );
        target.model.validate()?;
        assert_eq!(
            source.model.provenance[&source.root].source_entity_ids,
            [1, 2, 3]
        );
        Ok(())
    }

    #[test]
    fn exact_same_placement_needs_no_transform_or_new_residual() -> Result<()> {
        let source = sample()?;
        let mut mapping = translated();
        mapping.transform = RigidTransform::identity();
        let target = instantiate(&source, &mapping).context("same placement fragment")?;
        assert_eq!(target.root, source.root);
        assert_eq!(target.model.nodes, source.model.nodes);
        assert_eq!(
            target.model.provenance[&target.root].proof,
            ProofStatus::Exact
        );
        assert_eq!(
            target.model.provenance[&target.root].source_entity_ids,
            [11, 12, 13]
        );
        mapping.exact_values = false;
        let approximate = instantiate(&source, &mapping).context("approximately equal fragment")?;
        assert_eq!(
            approximate.model.provenance[&source.root].proof,
            ProofStatus::StructurallyProven
        );
        Ok(())
    }

    #[test]
    fn missing_correspondence_and_native_only_face_roles_fall_back() -> Result<()> {
        let mut source = sample()?;
        let mut mapping = translated();
        mapping.entities.remove(&4);
        assert!(instantiate(&source, &mapping).is_none());
        source.source = CadFragmentSource::NativeConstructive {
            solid_id: 1,
            native_source: Box::new(source.source.clone()),
        };
        assert!(instantiate(&source, &translated()).is_none());
        Ok(())
    }
}
