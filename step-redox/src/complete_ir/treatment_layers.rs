//! Fixed-point inverse treatment layers on one backend-owned native solid.
use super::{
    CadFragment, ReplayTreatment, TreatmentReplayGroup, apply_treatment_replay_groups,
    make_treatment_replay_groups, replayable_edge_treatment, select_replayable_treatments,
};
use crate::{
    SourceEntity,
    edge_treatments::{EdgeTreatmentEvidence, detect_reduced_edge_treatments},
    inverse_edge_treatment::NativeTreatmentTopology,
    kernel_source_load::KernelTopologyProvenance,
    kernel_topology::{
        PlannedTreatmentLayer, PlannedTreatmentTransaction, SourceTopologyEditor,
        plan_treatment_layer, source_reduced_solid,
    },
};
use anyhow::{Context, Result, ensure};
use std::collections::BTreeSet;

#[derive(Clone)]
pub(super) struct ReplayLayer {
    groups: Vec<TreatmentReplayGroup>,
}

impl ReplayLayer {
    fn new(
        evidence: &[EdgeTreatmentEvidence],
        plan: PlannedTreatmentTransaction,
        source_ids: impl Fn(u64) -> Result<Vec<u64>>,
    ) -> Result<(crate::kernel_topology::KernelTopologyPatch, Self)> {
        let replay = evidence
            .iter()
            .map(|item| {
                let (profile, edge) = replayable_edge_treatment(item)
                    .context("planned treatment has no forward operation")?;
                Ok((item, profile, edge))
            })
            .collect::<Result<Vec<ReplayTreatment<'_>>>>()?;
        let mut groups = make_treatment_replay_groups(replay, plan.coupled_groups)?;
        ensure!(
            groups
                .iter()
                .map(|group| group.face_ids.len())
                .sum::<usize>()
                == plan.patch.remove_faces.len(),
            "inverse patch and forward replay face provenance counts disagree"
        );
        for group in &mut groups {
            group.face_ids = group
                .face_ids
                .iter()
                .copied()
                .map(&source_ids)
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .flatten()
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
        }
        Ok((plan.patch, Self { groups }))
    }
}

/// A layer commits all independent valid neighborhoods. Failed neighborhoods
/// are retained transactionally and reconsidered only against a fresh scan.
fn apply_layer<K: SourceTopologyEditor>(
    kernel: &K,
    edited: &mut K::EditedSource,
    planned: Vec<PlannedTreatmentLayer>,
    source_ids: impl Fn(u64) -> Result<Vec<u64>>,
) -> Result<Option<ReplayLayer>> {
    if planned.is_empty() {
        return Ok(None);
    }
    let mut prepared = Vec::new();
    let mut refusals = Vec::new();
    for item in planned {
        match ReplayLayer::new(&item.evidence, item.transaction, &source_ids) {
            Ok(value) => prepared.push(value),
            Err(error) => refusals.push(format!("{error:#}")),
        }
    }
    let patches = prepared
        .iter()
        .map(|(patch, _)| patch.clone())
        .collect::<Vec<_>>();
    if !patches.is_empty() && kernel.apply_edited_source_patches(edited, &patches).is_ok() {
        return Ok(Some(ReplayLayer {
            groups: prepared
                .into_iter()
                .flat_map(|(_, layer)| layer.groups)
                .collect(),
        }));
    }
    let mut groups = Vec::new();
    for (patch, layer) in prepared {
        match kernel.apply_edited_source_patches(edited, &[patch]) {
            Ok(()) => groups.extend(layer.groups),
            Err(error) => refusals.push(format!(
                "{:?}: {error:#}",
                layer
                    .groups
                    .iter()
                    .flat_map(|group| &group.face_ids)
                    .collect::<Vec<_>>()
            )),
        }
    }
    if groups.is_empty() {
        anyhow::bail!(
            "no native treatment neighborhood committed: {}",
            refusals.join("; ")
        );
    }
    Ok(Some(ReplayLayer { groups }))
}

pub(super) struct PeelOutcome<T> {
    pub edited: T,
    pub layers: Vec<ReplayLayer>,
    pub stop: Option<String>,
}

/// Distinct inverse histories for a rounded solid and a formed sheet.
#[derive(Clone, Copy, Default)]
pub(super) enum TreatmentPolicy {
    #[default]
    All,
    PreserveSheetBends,
}

fn inverse_treatment_evidence(
    solid: &crate::reduced_brep::ReducedSolid,
    policy: TreatmentPolicy,
) -> Vec<EdgeTreatmentEvidence> {
    let mut evidence = detect_reduced_edge_treatments(solid);
    if matches!(policy, TreatmentPolicy::PreserveSheetBends) {
        let bends = crate::formed_sheet::retained_bend_faces(solid);
        evidence.retain(|item| !bends.contains(&item.treatment_face_id));
    }
    select_replayable_treatments(evidence)
}

/// Use authored first-layer evidence when available, but independently
/// discover treatments on the kernel-owned solid even if that pass
/// produced no viable transaction.
pub(super) fn peel<K: SourceTopologyEditor>(
    kernel: &K,
    document: &K::Document,
    source: SourceEntity,
    provenance: &KernelTopologyProvenance,
    policy: TreatmentPolicy,
) -> Result<PeelOutcome<K::EditedSource>> {
    let reduced = source_reduced_solid(document.as_ref(), source).ok();
    let edited = kernel.edit_source_topology(document, source, &[])?;
    peel_loaded(kernel, edited, source, provenance, reduced.as_ref(), policy)
}

fn peel_loaded<K: SourceTopologyEditor>(
    kernel: &K,
    mut edited: K::EditedSource,
    source: SourceEntity,
    provenance: &KernelTopologyProvenance,
    authored: Option<&crate::reduced_brep::ReducedSolid>,
    policy: TreatmentPolicy,
) -> Result<PeelOutcome<K::EditedSource>> {
    let mut layers = Vec::new();
    let mut authored_stop = None;
    if let Some(reduced) = authored {
        let initial = inverse_treatment_evidence(reduced, policy);
        let first = plan_treatment_layer(reduced, source.data_section, &initial, provenance)
            .and_then(|planned| apply_layer(kernel, &mut edited, planned, |id| Ok(vec![id])));
        match first {
            Ok(Some(layer)) => layers.push(layer),
            Ok(None) => {}
            Err(error) => authored_stop = Some(format!("{error:#}")),
        }
    }

    // Always use fresh native geometry, including the unmodified imported
    // solid. A parser refusal is not evidence that native recognition cannot
    // discover a treatment. Keep successful partial journals when the
    // remaining native fixed point is reached.
    let (additional, reason) = peel_native(kernel, &mut edited, policy)?;
    let stop = if additional.is_empty() {
        match (authored_stop, reason) {
            (Some(authored), Some(native)) => Some(format!(
                "authored discovery: {authored}; native discovery: {native}"
            )),
            (authored, native) => native.or(authored),
        }
    } else {
        reason
    };
    layers.extend(additional);
    Ok(PeelOutcome {
        edited,
        layers,
        stop,
    })
}

/// Continue treatment inversion on an already edited native solid. Its
/// retained source identities still address the original STEP provenance,
/// regardless of which outer feature was removed to expose the treatments.
pub(super) fn peel_native<K: SourceTopologyEditor>(
    kernel: &K,
    edited: &mut K::EditedSource,
    policy: TreatmentPolicy,
) -> Result<(Vec<ReplayLayer>, Option<String>)> {
    let mut layers = Vec::new();
    loop {
        let state = kernel.inspect_edited_source(edited)?;
        let current = kernel.edited_source_reduced_brep(edited)?;
        let evidence = inverse_treatment_evidence(&current, policy);
        let lookup = NativeTreatmentTopology::new(&current);
        let next = plan_treatment_layer(&current, state.source.data_section, &evidence, &lookup)
            .and_then(|planned| {
                apply_layer(kernel, edited, planned, |id| {
                    state.authored_face_ids(crate::kernel_source_load::KernelTopologyId::from_raw(
                        id,
                    ))
                })
            });
        match next {
            Ok(Some(layer)) => {
                ensure!(
                    kernel.inspect_edited_source(edited)?.faces < state.faces,
                    "native inverse treatment layer did not decrease face count"
                );
                layers.push(layer);
            }
            Ok(None) => return Ok((layers, None)),
            Err(error) => return Ok((layers, Some(format!("{error:#}")))),
        }
    }
}

pub(super) fn replay(
    host: CadFragment,
    solid_id: u64,
    layers: Vec<ReplayLayer>,
) -> Result<CadFragment> {
    apply_treatment_replay_groups(
        host,
        solid_id,
        layers.into_iter().rev().flat_map(|layer| layer.groups),
    )
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        cad_kernel::{CadKernel, monstertruck::MonstertruckKernel},
        cad_recovery::test_source::SourceFixture,
        kernel_source_load::SourceStepLoadInspector,
    };

    #[test]
    fn native_miter_and_sphere_rounds_roundtrip_one_network() -> Result<()> {
        use crate::cad_ir::{
            CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile, Primitive,
        };
        let kernel = MonstertruckKernel::project_standard();
        let mut model = CadModel::new();
        let child = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [6., 5., 4.],
        }));
        let corners = [[0., 0., 4.], [6., 0., 4.], [6., 5., 4.], [0., 5., 4.]];
        let segments = [
            (corners[0], corners[1]),
            (corners[1], corners[2]),
            (corners[2], corners[3]),
            (corners[1], [6., 0., 0.]),
        ];
        let root = model.add_node(CadNode::EdgeTreatment {
            child,
            profile: EdgeTreatmentProfile::Round,
            edges: segments
                .into_iter()
                .map(|(start_mm, end_mm)| EdgeTreatmentEdge {
                    selector: EdgeSelector::Segment { start_mm, end_mm },
                    radius_mm: 0.25,
                })
                .collect(),
        });
        model.add_root(root)?;
        let rounded = kernel.evaluate_replay(
            &model,
            root,
            None,
            crate::cad_kernel::ReplayMode::AnalyticOnly,
        )?;
        assert_eq!(kernel.summarize(&rounded).faces, 11);
        let step = kernel.to_step(&rounded)?;
        let report = super::super::recover_complete_ir_with_kernel_bytes(step.as_bytes(), &kernel)?;
        assert_eq!(
            report.source_boundary_verified_solids.len(),
            1,
            "{:?}",
            report.kernel_recovery_failures
        );
        Ok(())
    }

    #[test]
    fn native_miter_rounds_peel_as_one_connected_chain() -> Result<()> {
        let bytes =
            include_bytes!("../../validation/fixtures/native_contracting_chamfer_57495.step");
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let loaded = &load.solids[0];
        let source = loaded.source;
        let provenance = loaded
            .topology_provenance
            .as_ref()
            .context("missing provenance")?;
        let result = peel(&kernel, &document, source, provenance, TreatmentPolicy::All)?;
        let rounds = result
            .layers
            .iter()
            .flat_map(|layer| &layer.groups)
            .find(|group| {
                group.profile == crate::cad_ir::EdgeTreatmentProfile::Round
                    && group.edges.len() == 5
            })
            .with_context(|| {
                format!(
                    "five mitered source rounds must invert together: {:?}",
                    result.stop
                )
            })?;
        assert_eq!(rounds.face_ids.len(), 5);
        let reduced = kernel.edited_source_reduced_brep(&result.edited)?;
        assert!(reduced.validate_closed_topology().is_some());
        assert!(
            reduced
                .faces()
                .all(|face| matches!(face.surface, crate::brep::SurfaceSupport::Plane(_)))
        );
        Ok(())
    }

    #[test]
    fn native_inverse_chamfer_consumes_terminal_at_existing_corner() -> Result<()> {
        let bytes =
            include_bytes!("../../validation/fixtures/native_contracting_chamfer_57495.step");
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one real connector body");
        };
        let source = loaded.source;
        let provenance = loaded
            .topology_provenance
            .as_ref()
            .context("missing provenance")?;
        let reduced = source_reduced_solid(document.as_ref(), source)?;
        let evidence = select_replayable_treatments(detect_reduced_edge_treatments(&reduced))
            .into_iter()
            .filter(|item| item.treatment_face_id == 1340)
            .collect::<Vec<_>>();
        let [item] = evidence.as_slice() else {
            anyhow::bail!("expected the source chamfer at the end of the comb");
        };
        let crate::edge_treatments::EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } =
            item.virtual_edge
        else {
            anyhow::bail!("expected the sharp chamfer segment");
        };
        let corner = provenance
            .vertex_for_source_id(source.data_section, 1460)
            .context("missing original sharp corner")?
            .raw();
        let terminal = provenance
            .face_for_source_id(source.data_section, 602)
            .context("missing triangular terminal")?
            .raw();
        let chamfer = provenance
            .face_for_source_id(source.data_section, 1340)
            .context("missing chamfer face")?
            .raw();
        let mut edited = kernel.edit_source_topology(&document, source, &[])?;
        let before = kernel.inspect_edited_source(&edited)?;
        let planned = plan_treatment_layer(&reduced, source.data_section, &evidence, provenance)?;
        let layer = apply_layer(&kernel, &mut edited, planned, |id| Ok(vec![id]))?
            .context("terminal-consuming chamfer must commit as one inverse transaction")?;
        let [group] = layer.groups.as_slice() else {
            anyhow::bail!("expected one forward chamfer operation");
        };
        assert_eq!(group.face_ids, [602, 1340]);
        assert_eq!(group.edges.len(), 1);
        let after = kernel.inspect_edited_source(&edited)?;
        assert_eq!(after.faces, before.faces - 2);
        assert_eq!(after.boundary_shells, 1);
        let native = kernel.edited_source_reduced_brep(&edited)?;
        assert!(native.validate_closed_topology().is_some());
        assert!(native.face(terminal).is_none());
        assert!(native.face(chamfer).is_none());
        let close =
            |a, b| crate::math3::distance(a, b) <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
        let uses = native
            .faces()
            .flat_map(crate::reduced_brep::ReducedFace::loop_edges)
            .filter(|edge| {
                (close(edge.start_mm, start_mm) && close(edge.end_mm, end_mm)
                    || close(edge.start_mm, end_mm) && close(edge.end_mm, start_mm))
                    && matches!(edge.support, crate::brep::CurveSupport::Line(_))
            })
            .collect::<Vec<_>>();
        assert_eq!(
            uses.len(),
            2,
            "sharp segment must have two manifold coedges"
        );
        assert_eq!(uses[0].edge_id, uses[1].edge_id);
        assert!(
            uses.iter()
                .all(|edge| edge.start_vertex == corner || edge.end_vertex == corner),
            "existing corner identity must be retained, not duplicated"
        );
        Ok(())
    }

    #[test]
    fn native_treatment_layers_reverse_replay_order() -> Result<()> {
        use crate::cad_ir::{
            CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile, Primitive,
        };
        use crate::cad_recovery::CadFragmentSource;
        let mut model = CadModel::new();
        let root = model.add_node(CadNode::Primitive(Primitive::Box { size_mm: [5.0; 3] }));
        model.add_root(root)?;
        let host = CadFragment {
            source: CadFragmentSource::SolidExtrusion {
                solid_id: 42,
                cap_face_ids: [1, 2],
                side_face_ids: Vec::new(),
            },
            model,
            root,
        };
        let layer = |id, radius_mm| ReplayLayer {
            groups: vec![TreatmentReplayGroup {
                face_ids: vec![id],
                profile: EdgeTreatmentProfile::Round,
                edges: vec![EdgeTreatmentEdge {
                    selector: EdgeSelector::Segment {
                        start_mm: [0.0; 3],
                        end_mm: [0.0, 0.0, 5.0],
                    },
                    radius_mm,
                }],
                max_residual_mm: 0.0,
            }],
        };
        // Outer feature removed first; its carrier exists only after the
        // second inverse layer has been replayed forward.
        let recovered = replay(host, 42, vec![layer(100, 0.1), layer(50, 0.5)])?;
        assert_eq!(
            recovered.source,
            CadFragmentSource::EdgeTreatmentComposite {
                solid_id: 42,
                treatment_face_ids: vec![50, 100]
            }
        );
        let CadNode::EdgeTreatment { child, edges, .. } = recovered.model.node(recovered.root)?
        else {
            anyhow::bail!("missing outer replay");
        };
        assert!((edges[0].radius_mm - 0.1).abs() < f64::EPSILON);
        assert_eq!(
            recovered.model.provenance[&recovered.root].source_entity_ids,
            vec![42, 100]
        );
        assert_eq!(
            recovered.model.provenance[child].source_entity_ids,
            vec![42, 50]
        );
        let CadNode::EdgeTreatment { child: inner, .. } = recovered.model.node(*child)? else {
            anyhow::bail!("missing inner replay");
        };
        assert_eq!(*inner, root);
        Ok(())
    }

    fn assert_te_coupled_rounds(layers: &[ReplayLayer], stop: Option<&str>) -> Result<()> {
        // Native face-sense composition must permit the four radius-2
        // vertical rounds of the reversed planar carrier shell to peel.
        let removed = layers
            .iter()
            .flat_map(|layer| &layer.groups)
            .flat_map(|group| group.face_ids.iter().copied())
            .collect::<std::collections::BTreeSet<_>>();
        for id in [8019, 8047, 8075, 8102] {
            assert!(
                removed.contains(&id),
                "reversed native carrier blocked treatment #{id}"
            );
        }
        assert!(layers.first().is_some_and(|layer| {
            layer
                .groups
                .iter()
                .map(|group| group.face_ids.len())
                .sum::<usize>()
                >= 64
        }));
        // The last four spherical corner patches belong to the same
        // eight-edge network as the surrounding cylindrical fillets.
        for id in [
            8430, 8459, 8487, 8513, 8527, 8554, 8581, 9149, 8472, 9160, 8567, 9171,
        ] {
            assert!(
                removed.contains(&id),
                "spherical round network retained #{id}: {stop:?}"
            );
        }
        let spherical_faces = std::collections::BTreeSet::from([
            8430, 8459, 8487, 8513, 8527, 8554, 8581, 9149, 8472, 9160, 8567, 9171,
        ]);
        let network = layers
            .iter()
            .flat_map(|layer| &layer.groups)
            .find(|group| {
                group
                    .face_ids
                    .iter()
                    .copied()
                    .collect::<std::collections::BTreeSet<_>>()
                    == spherical_faces
            })
            .context("spherical junctions must share one replay operation")?;
        assert_eq!(network.edges.len(), 8);
        assert_eq!(network.profile, crate::cad_ir::EdgeTreatmentProfile::Round);
        assert!(
            network
                .edges
                .iter()
                .all(|edge| matches!(edge.selector, crate::cad_ir::EdgeSelector::Segment { .. }))
        );
        Ok(())
    }

    #[test]
    fn inverse_treatments_preserve_actual_paired_sheet_bend_skins() -> Result<()> {
        // Original supplier part has a constant-thickness paired bend.
        // Its inward skin used to be peeled as a standalone edge fillet,
        // leaving a sharp inside corner and destroying the bend pairing.
        let bytes =
            include_bytes!("../../validation/fixtures/native_terminal_sector_cada3171.step");
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            anyhow::bail!("expected one real formed sheet");
        };
        let provenance = solid
            .topology_provenance
            .as_ref()
            .context("missing source identity")?;
        let source = source_reduced_solid(document.as_ref(), solid.source)?;
        let authored = crate::formed_sheet::retained_bend_faces(&source);
        assert!(
            authored.contains(&193) && authored.contains(&519),
            "authored bend faces {authored:?}"
        );

        let native = kernel.edit_source_topology(&document, solid.source, &[])?;
        let reduced = kernel.edited_source_reduced_brep(&native)?;
        let state = kernel.inspect_edited_source(&native)?;
        let native_bends = crate::formed_sheet::retained_bend_faces(&reduced);
        let identities = native_bends
            .iter()
            .flat_map(|&id| {
                state
                    .authored_face_ids(crate::kernel_source_load::KernelTopologyId::from_raw(id))
                    .unwrap_or_default()
            })
            .collect::<BTreeSet<_>>();
        assert!(
            identities.contains(&193) && identities.contains(&519),
            "native bend identities {identities:?}"
        );

        let mut outcome = peel(
            &kernel,
            &document,
            solid.source,
            provenance,
            TreatmentPolicy::PreserveSheetBends,
        )?;
        loop {
            let _ = kernel.normalize_edited_source(&mut outcome.edited)?;
            let (layers, _) = peel_native(
                &kernel,
                &mut outcome.edited,
                TreatmentPolicy::PreserveSheetBends,
            )?;
            if layers.is_empty() {
                break;
            }
            outcome.layers.extend(layers);
        }
        let remaining = kernel.edited_source_reduced_brep(&outcome.edited)?;
        assert!(remaining.validate_closed_topology().is_some());
        let state = kernel.inspect_edited_source(&outcome.edited)?;
        let identities = crate::formed_sheet::retained_bend_faces(&remaining)
            .iter()
            .flat_map(|&id| {
                state
                    .authored_face_ids(crate::kernel_source_load::KernelTopologyId::from_raw(id))
                    .unwrap_or_default()
            })
            .collect::<BTreeSet<_>>();
        assert!(
            identities.contains(&193) && identities.contains(&519),
            "inverse editing destroyed paired skins: {identities:?}"
        );
        let removed = outcome
            .layers
            .iter()
            .flat_map(|layer| &layer.groups)
            .flat_map(|group| &group.face_ids)
            .copied()
            .collect::<BTreeSet<_>>();
        assert!(!removed.contains(&193) && !removed.contains(&519));
        assert!(
            removed.contains(&562),
            "unrelated terminal treatment was not removed: {removed:?}"
        );
        Ok(())
    }

    #[test]
    fn native_treatment_layers_real_te_outer_layer() -> Result<()> {
        let bytes = crate::inverse_edge_treatment::te_treatment_fixture()?;
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(&bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let solid = load
            .solids
            .iter()
            .find(|s| s.source.id == 9354)
            .context("missing TE")?;
        let provenance = solid
            .topology_provenance
            .as_ref()
            .context("missing provenance")?;
        let source = solid.source;
        let result = peel(&kernel, &document, source, provenance, TreatmentPolicy::All)?;
        let summary = kernel.inspect_edited_source(&result.edited)?;
        let reduced = kernel.edited_source_reduced_brep(&result.edited)?;
        assert!(reduced.faces().all(|face| {
            summary.source_face_lineage.contains_key(
                &crate::kernel_source_load::KernelTopologyId::from_raw(face.id),
            )
        }));
        let counts = result
            .layers
            .iter()
            .map(|layer| {
                layer
                    .groups
                    .iter()
                    .map(|group| group.face_ids.len())
                    .sum::<usize>()
            })
            .collect::<Vec<_>>();
        eprintln!(
            "TE layers {counts:?}, remaining {}, stop {:?}",
            summary.faces, result.stop
        );
        assert_eq!(summary.boundary_shells, 1);
        assert_eq!(summary.faces, 309 - counts.iter().sum::<usize>());
        assert_te_coupled_rounds(&result.layers, result.stop.as_deref())?;
        assert!(summary.faces <= 225);
        assert!(
            counts.len() >= 2,
            "TE must peel at least two native layers: {:?}",
            result.stop
        );
        // The same real fixture must now admit a constructive peeled host,
        // not merely operate on its native face topology.
        let mut edited = result.edited;
        kernel.normalize_edited_source(&mut edited)?;
        let snapshot = kernel.edited_source_to_step(&edited)?;
        let exchange =
            monstertruck_io::step::load::ParsedStepSource::parse(snapshot.as_bytes())?.exchange;
        let host = super::super::recognize_single_healed_host(
            &exchange,
            &kernel,
            None,
            crate::cad_kernel::ReplayMode::General,
        )?
        .context("normalized TE host did not pass analytic boundary proof")?;
        assert!(matches!(
            host.source,
            crate::cad_recovery::CadFragmentSource::SectionalExtrusionUnion { .. }
        ));
        let rebuilt = kernel.evaluate(&host.model, host.root)?;
        assert!(kernel.summarize(&rebuilt).is_single_solid());
        let recovered = replay(host, source.id, result.layers)?;
        let reconstructed = kernel.evaluate(&recovered.model, recovered.root)?;
        let reconstructed_summary = kernel.summarize(&reconstructed);
        assert!(
            reconstructed_summary.is_single_solid(),
            "{reconstructed_summary:?}"
        );
        assert_eq!(reconstructed_summary.faces, 309);
        // Every reconstructed support, bounded edge locus, and oriented
        // boundary chain must agree with the original, including the
        // cylindrical, toroidal, and spherical treatment surfaces.
        assert!(
            crate::cad_recovery::rebuilt_kernel_boundary_matches_source(
                &kernel,
                &reconstructed,
                source.id,
                &document.as_ref().data[source.data_section].entities,
            )?,
            "replayed TE differs from the original analytic boundary"
        );
        Ok(())
    }

    fn native_replay_matches_fixture(
        kernel: &MonstertruckKernel,
        fixture: &SourceFixture<MonstertruckKernel>,
        result: &PeelOutcome<<MonstertruckKernel as SourceTopologyEditor>::EditedSource>,
    ) -> Result<bool> {
        let proof = fixture.proof(kernel)?;
        for host in super::super::recognize_native_edited_hosts(kernel, &result.edited)? {
            let recovered = replay(host, fixture.loaded.source.id, result.layers.clone())?;
            if proof.proves(&recovered.model, recovered.root, None)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    #[test]
    fn native_treatment_discovery_without_authored_reduced_brep() -> Result<()> {
        use crate::cad_ir::{
            CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile, Primitive,
        };
        let kernel = MonstertruckKernel::project_standard();
        let mut model = CadModel::new();
        let host = model.add_node(CadNode::Primitive(Primitive::Box { size_mm: [5.0; 3] }));
        let root = model.add_node(CadNode::EdgeTreatment {
            child: host,
            profile: EdgeTreatmentProfile::Round,
            edges: vec![EdgeTreatmentEdge {
                selector: EdgeSelector::Segment {
                    start_mm: [0.0; 3],
                    end_mm: [0.0, 0.0, 5.0],
                },
                radius_mm: 0.5,
            }],
        });
        model.add_root(root)?;
        let fixture = SourceFixture::from_evaluated(&kernel, &kernel.evaluate(&model, root)?)?;
        let solid = &fixture.loaded;
        let provenance = solid
            .topology_provenance
            .as_ref()
            .context("missing authored topology identities")?;
        let edited = fixture.edited(&kernel)?;
        let original_faces = kernel.inspect_edited_source(&edited)?.faces;
        let result = peel_loaded(
            &kernel,
            edited,
            solid.source,
            provenance,
            None,
            TreatmentPolicy::All,
        )?;
        assert!(
            !result.layers.is_empty(),
            "native discovery failed: {:?}",
            result.stop
        );
        assert!(kernel.inspect_edited_source(&result.edited)?.faces < original_faces);

        anyhow::ensure!(
            native_replay_matches_fixture(&kernel, &fixture, &result)?,
            "native-only inverse treatment did not certify the full authored boundary"
        );
        Ok(())
    }

    #[test]
    fn coplanar_terminal_normalization_exposes_native_round_inverse() -> Result<()> {
        let bytes = include_bytes!("../../validation/fixtures/partitioned_round_terminal.step");
        let kernel = MonstertruckKernel::project_standard();
        let fixture = SourceFixture::from_bytes(&kernel, bytes)?;
        let solid = &fixture.loaded;
        let provenance = solid
            .topology_provenance
            .as_ref()
            .context("missing original identities")?;
        let mut result = peel(
            &kernel,
            &fixture.document,
            solid.source,
            provenance,
            TreatmentPolicy::All,
        )?;
        // A more capable native inverse may now handle this partition
        // before normalization. Either ordering must retain the complete
        // original boundary, not just a particular intermediate topology.
        kernel.normalize_edited_source(&mut result.edited)?;
        let (additional, stop) = peel_native(&kernel, &mut result.edited, TreatmentPolicy::All)?;
        result.layers.extend(additional);
        assert!(
            !result.layers.is_empty(),
            "partitioned terminal did not expose inverse round: {stop:?}"
        );
        assert!(
            kernel
                .edited_source_reduced_brep(&result.edited)?
                .validate_closed_topology()
                .is_some()
        );
        anyhow::ensure!(
            native_replay_matches_fixture(&kernel, &fixture, &result)?,
            "replayed round did not certify the partitioned original"
        );
        Ok(())
    }

    #[test]
    fn merged_round_replay_retains_all_authored_treatment_faces() -> Result<()> {
        let bytes = include_bytes!("../../validation/fixtures/partitioned_round_carrier.step");
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            anyhow::bail!("expected one partitioned cylindrical treatment body");
        };
        let authored = source_reduced_solid(document.as_ref(), solid.source)?;
        let rounds = authored
            .faces()
            .filter(|face| matches!(face.surface, crate::brep::SurfaceSupport::Cylinder(_)))
            .map(|face| face.id)
            .collect::<BTreeSet<_>>();
        assert_eq!(rounds.len(), 2);

        let mut edited = kernel.edit_source_topology(&document, solid.source, &[])?;
        assert_eq!(kernel.normalize_edited_source(&mut edited)?, 2);
        let normalized = kernel.edited_source_reduced_brep(&edited)?;
        let normalized_rounds = normalized
            .faces()
            .filter(|face| matches!(face.surface, crate::brep::SurfaceSupport::Cylinder(_)))
            .collect::<Vec<_>>();
        let [round] = normalized_rounds.as_slice() else {
            anyhow::bail!("expected a single normalized cylindrical treatment");
        };
        let native_id = crate::kernel_source_load::KernelTopologyId::from_raw(round.id);
        let state = kernel.inspect_edited_source(&edited)?;
        assert_eq!(
            state
                .authored_face_ids(native_id)?
                .into_iter()
                .collect::<BTreeSet<_>>(),
            rounds
        );
        let (layers, stop) = peel_native(&kernel, &mut edited, TreatmentPolicy::All)?;
        assert!(
            !layers.is_empty(),
            "merged treatment did not invert: {stop:?}"
        );
        let entities = &document.as_ref().data[solid.source.data_section].entities;
        let index = crate::step_graph::build_index(entities);
        let proof = crate::cad_recovery::SourceRecovery::from_physical(
            solid.source.id,
            entities,
            &index,
            &kernel,
        )
        .context("missing original split-round boundary proof")?;
        for host in super::super::recognize_native_edited_hosts(&kernel, &edited)? {
            let recovered = replay(host, solid.source.id, layers.clone())?;
            if !proof.proves(&recovered.model, recovered.root, None)? {
                continue;
            }
            let crate::cad_recovery::CadFragmentSource::EdgeTreatmentComposite {
                treatment_face_ids,
                ..
            } = recovered.source
            else {
                anyhow::bail!("expected editable treatment composite");
            };
            assert_eq!(
                treatment_face_ids.into_iter().collect::<BTreeSet<_>>(),
                rounds
            );
            return Ok(());
        }
        anyhow::bail!("merged treatment failed original split-round boundary qualification")
    }

    #[test]
    fn original_spherical_round_treatments_reconstruct_and_prove_the_whole_body() -> Result<()> {
        let bytes =
            include_bytes!("../../validation/fixtures/native_round_treatment_abda7f6d.step");
        let kernel = MonstertruckKernel::project_standard();
        let report = crate::complete_ir::recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        let [selected] = report.edge_treatment_composites.as_slice() else {
            anyhow::bail!("expected fully editable treatment composite");
        };
        assert_eq!(
            report.source_boundary_verified_solids,
            [selected.source_solid]
        );
        assert_eq!(report.source_orientation_reconciled_solids, []);
        let fragment = &selected.fragment;
        assert!(
            matches!(&fragment.source, crate::cad_recovery::CadFragmentSource::EdgeTreatmentComposite { treatment_face_ids, .. } if treatment_face_ids.len() == 22)
        );
        let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
        let summary = kernel.summarize(&evaluated);
        assert!(summary.is_single_solid(), "{summary:?}");
        assert_eq!(summary.faces, 30);
        Ok(())
    }

    #[test]
    fn real_te_is_automatically_admitted_with_source_boundary_proof() -> Result<()> {
        let bytes = crate::inverse_edge_treatment::te_treatment_fixture()?;
        let kernel = MonstertruckKernel::project_standard();
        let report = crate::complete_ir::recover_complete_ir_with_kernel_bytes(&bytes, &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(
            report.unrecovered_solid_count, 0,
            "{:?}",
            report.kernel_recovery_failures
        );
        assert_eq!(report.constructively_recovered_solid_count, 1);
        let [selected] = report.edge_treatment_composites.as_slice() else {
            anyhow::bail!(
                "expected recovered treatment composite, failures: {:?}",
                report.kernel_recovery_failures
            );
        };
        assert_eq!(selected.source_solid.id, 9354);
        assert_eq!(
            report.source_boundary_verified_solids,
            [selected.source_solid]
        );
        let fragment = &selected.fragment;
        fragment.model.validate()?;
        let reconstructed = kernel.evaluate(&fragment.model, fragment.root)?;
        let summary = kernel.summarize(&reconstructed);
        assert!(summary.is_single_solid(), "{summary:?}");
        let original = monstertruck_io::step::load::ParsedStepSource::parse(&bytes)?.exchange;
        assert!(crate::cad_recovery::rebuilt_kernel_boundary_matches_source(
            &kernel,
            &reconstructed,
            selected.source_solid.id,
            &original.data[selected.source_solid.data_section].entities,
        )?);
        // An editable result must respond to a real parameter change, not
        // just reproduce a fixed source snapshot. The terminal round has no
        // downstream dependent selectors and can be reduced independently.
        let mut edited = fragment.model.clone();
        let Some(crate::cad_ir::CadNode::EdgeTreatment {
            profile: crate::cad_ir::EdgeTreatmentProfile::Round,
            edges,
            ..
        }) = edited.nodes.get_mut(fragment.root.0)
        else {
            anyhow::bail!("expected an editable terminal round");
        };
        ensure!(!edges.is_empty(), "terminal round has no selectors");
        for edge in edges {
            edge.radius_mm *= 0.75;
        }
        edited.provenance.remove(&fragment.root);
        edited.validate()?;
        let shape = kernel.evaluate(&edited, fragment.root)?;
        let summary = kernel.summarize(&shape);
        assert!(summary.is_single_solid(), "edited round: {summary:?}");
        let step = kernel.to_step(&shape)?;
        let exchange =
            monstertruck_io::step::load::ParsedStepSource::parse(step.as_bytes())?.exchange;
        let [section] = exchange.data.as_slice() else {
            anyhow::bail!("edited round export must contain one DATA section");
        };
        let solids = section
            .entities
            .iter()
            .filter_map(|entity| {
                crate::step_graph::simple_record(entity)
                    .is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
                    .then_some(crate::step_graph::entity_id(entity))
            })
            .collect::<Vec<_>>();
        let [id] = solids.as_slice() else {
            anyhow::bail!("edited round export must contain one solid");
        };
        let comparison = crate::boundary_proof::compare_analytic_boundaries(
            selected.source_solid.id,
            &original.data[selected.source_solid.data_section].entities,
            *id,
            &section.entities,
        );
        assert!(
            comparison.first.supported && comparison.second.supported,
            "edited boundary must remain certifiable: {:?}",
            comparison.second.reason
        );
        assert!(
            !comparison.equivalent,
            "radius edit must change the certified boundary"
        );
        Ok(())
    }
}
