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
use std::collections::BTreeMap;

#[derive(Clone)]
pub(super) struct ReplayLayer {
    groups: Vec<TreatmentReplayGroup>,
}

impl ReplayLayer {
    fn new(
        evidence: &[EdgeTreatmentEvidence],
        plan: PlannedTreatmentTransaction,
        source_ids: impl Fn(u64) -> Result<u64>,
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
                .collect::<Result<_>>()?;
            group.face_ids.sort_unstable();
        }
        Ok((plan.patch, Self { groups }))
    }
}

pub(super) fn original_face_ids(
    provenance: &KernelTopologyProvenance,
) -> Result<BTreeMap<u64, u64>> {
    let mut ids = BTreeMap::new();
    for face in &provenance.faces {
        let Some(source) = face.shell_member.or(face.source) else {
            continue;
        };
        let id = face.topology_id.raw();
        if let Some(previous) = ids.insert(id, source.id) {
            ensure!(
                previous == source.id,
                "native face #{id} has ambiguous original provenance"
            );
        }
    }
    Ok(ids)
}

/// A layer commits all independent valid neighborhoods. Failed neighborhoods
/// are retained transactionally and reconsidered only against a fresh scan.
fn apply_layer<K: SourceTopologyEditor>(
    kernel: &K,
    edited: &mut K::EditedSource,
    planned: Vec<PlannedTreatmentLayer>,
    source_ids: impl Fn(u64) -> Result<u64>,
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

/// Apply first-layer STEP-backed evidence, then redetect from the exact
/// edited native geometry after each committed removal. No intermediate
/// serialization, reimport, or stale face/carrier geometry.
pub(super) fn peel<K: SourceTopologyEditor>(
    kernel: &K,
    document: &K::Document,
    source: SourceEntity,
    provenance: &KernelTopologyProvenance,
) -> Result<PeelOutcome<K::EditedSource>> {
    let mut edited = kernel.edit_source_topology(document, source, &[])?;
    let mut layers = Vec::new();
    let mut stop = None;
    if let Ok(reduced) = source_reduced_solid(document.as_ref(), source) {
        let initial = select_replayable_treatments(detect_reduced_edge_treatments(&reduced));
        let first = plan_treatment_layer(&reduced, source.data_section, &initial, provenance)
            .and_then(|planned| apply_layer(kernel, &mut edited, planned, Ok));
        match first {
            Ok(Some(layer)) => layers.push(layer),
            Ok(None) => {}
            Err(error) => stop = Some(format!("{error:#}")),
        }
    }
    if !layers.is_empty() {
        let (additional, reason) =
            peel_native(kernel, &mut edited, source.data_section, provenance)?;
        layers.extend(additional);
        stop = reason;
    }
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
    section: usize,
    provenance: &KernelTopologyProvenance,
) -> Result<(Vec<ReplayLayer>, Option<String>)> {
    let original = original_face_ids(provenance)?;
    let mut layers = Vec::new();
    loop {
        let faces = kernel.inspect_edited_source(edited)?.faces;
        let current = kernel.edited_source_reduced_brep(edited)?;
        let evidence = select_replayable_treatments(detect_reduced_edge_treatments(&current));
        let lookup = NativeTreatmentTopology::new(&current);
        let next =
            plan_treatment_layer(&current, section, &evidence, &lookup).and_then(|planned| {
                apply_layer(kernel, edited, planned, |id| {
                    original.get(&id).copied().with_context(|| {
                        format!("native treatment face #{id} has no original STEP provenance")
                    })
                })
            });
        match next {
            Ok(Some(layer)) => {
                ensure!(
                    kernel.inspect_edited_source(edited)?.faces < faces,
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
        use crate::cad_ir::{
            CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile, Profile2d,
        };
        let kernel = MonstertruckKernel::project_standard();
        let outline = [[0., 0.], [6., 0.], [6., 2.], [3., 2.], [3., 5.], [0., 5.]];
        let mut model = CadModel::new();
        let host = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(outline.to_vec())?,
            vector_mm: [0., 0., 3.],
        });
        let edges = outline
            .windows(2)
            .map(|ends| {
                let at_top = |p: [f64; 2]| [p[0], p[1], 3.];
                EdgeTreatmentEdge {
                    selector: EdgeSelector::Segment {
                        start_mm: at_top(ends[0]),
                        end_mm: at_top(ends[1]),
                    },
                    radius_mm: 0.2,
                }
            })
            .collect();
        let root = model.add_node(CadNode::EdgeTreatment {
            child: host,
            profile: EdgeTreatmentProfile::Round,
            edges,
        });
        model.add_root(root)?;
        let rounded = kernel.evaluate_replay(
            &model,
            root,
            None,
            crate::cad_kernel::ReplayMode::AnalyticOnly,
        )?;
        assert_eq!(kernel.summarize(&rounded).faces, 13);
        let step = kernel.to_step(&rounded)?;
        let bytes = step.as_bytes();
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
        let result = peel(&kernel, &document, source, provenance)?;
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
        let close =
            |a, b| crate::math3::distance(a, b) <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
        for ends in outline.windows(2) {
            let at_top = |p: [f64; 2]| [p[0], p[1], 3.];
            let [a, b] = [at_top(ends[0]), at_top(ends[1])];
            assert!(
                rounds.edges.iter().any(|edge| {
                    (edge.radius_mm - 0.2).abs() <= 1e-8
                        && matches!(edge.selector, EdgeSelector::Segment { start_mm, end_mm }
                        if (close(a, start_mm) && close(b, end_mm))
                            || (close(a, end_mm) && close(b, start_mm)))
                }),
                "missing sharp original rim interval {ends:?}"
            );
        }
        assert_eq!(kernel.inspect_edited_source(&result.edited)?.faces, 8);
        let reduced = kernel.edited_source_reduced_brep(&result.edited)?;
        assert!(reduced.validate_closed_topology().is_some());
        assert!(
            reduced
                .faces()
                .all(|face| matches!(face.surface, crate::brep::SurfaceSupport::Plane(_)))
        );
        Ok(())
    }

    /// Identify the terminal and sharp corner from the independently
    /// authored geometry, not from exporter-assigned entity numbers.
    fn contracting_chamfer_source(
        reduced: &crate::reduced_brep::ReducedSolid,
    ) -> Result<(u64, u64, Vec<EdgeTreatmentEvidence>)> {
        let close =
            |a, b| crate::math3::distance(a, b) <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
        let corner_mm = [2., 0., 3.];
        let terminal_face = reduced.faces().find(|face| {
            matches!(face.surface, crate::brep::SurfaceSupport::Plane(plane)
                if (plane.normal[0].abs() - 1.).abs() <= 1e-10 && (plane.origin_mm[0] - 2.).abs() <= 1e-10)
            && face.loop_edges().count() == 3
        }).context("authored triangular terminal at x=2")?;
        let corner_id = terminal_face
            .loop_edges()
            .find_map(|edge| close(edge.start_mm, corner_mm).then_some(edge.start_vertex))
            .context("surviving authored corner")?;
        let terminal_id = terminal_face.id;
        let evidence = select_replayable_treatments(detect_reduced_edge_treatments(reduced))
            .into_iter()
            .filter(|item| {
                matches!(
                    item.virtual_edge,
                    crate::edge_treatments::EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm }
                        if (close(start_mm, [0., 0., 3.]) && close(end_mm, corner_mm))
                            || (close(end_mm, [0., 0., 3.]) && close(start_mm, corner_mm))
                ) && item.kind == crate::edge_treatments::EdgeTreatmentKind::PlanarChamfer
            })
            .collect::<Vec<_>>();
        Ok((terminal_id, corner_id, evidence))
    }

    #[test]
    fn native_inverse_chamfer_consumes_terminal_at_existing_corner() -> Result<()> {
        let bytes = include_bytes!("../../validation/fixtures/synthetic_contracting_chamfer.step");
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one authored chamfered box");
        };
        let source = loaded.source;
        let provenance = loaded
            .topology_provenance
            .as_ref()
            .context("missing provenance")?;
        let reduced = source_reduced_solid(document.as_ref(), source)?;
        let (terminal_id, corner_id, evidence) = contracting_chamfer_source(&reduced)?;
        let close =
            |a, b| crate::math3::distance(a, b) <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
        let [item] = evidence.as_slice() else {
            anyhow::bail!("expected the authored partial chamfer");
        };
        let crate::edge_treatments::EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } =
            item.virtual_edge
        else {
            anyhow::bail!("expected the sharp chamfer segment");
        };
        let chamfer_id = item.treatment_face_id;
        let corner = provenance
            .vertex_for_source_id(source.data_section, corner_id)
            .context("missing original sharp corner")?
            .raw();
        let terminal = provenance
            .face_for_source_id(source.data_section, terminal_id)
            .context("missing triangular terminal")?
            .raw();
        let chamfer = provenance
            .face_for_source_id(source.data_section, chamfer_id)
            .context("missing chamfer face")?
            .raw();
        let mut edited = kernel.edit_source_topology(&document, source, &[])?;
        let before = kernel.inspect_edited_source(&edited)?;
        let planned = plan_treatment_layer(&reduced, source.data_section, &evidence, provenance)?;
        let layer = apply_layer(&kernel, &mut edited, planned, Ok)?
            .context("terminal-consuming chamfer must commit as one inverse transaction")?;
        let [group] = layer.groups.as_slice() else {
            anyhow::bail!("expected one forward chamfer operation");
        };
        let mut expected = [terminal_id, chamfer_id];
        expected.sort_unstable();
        assert_eq!(group.face_ids, expected);
        assert_eq!(group.edges.len(), 1);
        let after = kernel.inspect_edited_source(&edited)?;
        assert_eq!(after.faces, before.faces - 2);
        assert_eq!(after.boundary_shells, 1);
        let native = kernel.edited_source_reduced_brep(&edited)?;
        assert!(native.validate_closed_topology().is_some());
        assert!(native.face(terminal).is_none());
        assert!(native.face(chamfer).is_none());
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

    fn assert_coupled_round_layers(layers: &[ReplayLayer]) -> Result<()> {
        use crate::cad_ir::{EdgeSelector, EdgeTreatmentProfile};

        let [outer, inner @ ..] = layers else {
            anyhow::bail!("missing perimeter round layer");
        };
        assert_eq!(outer.groups.len(), 3);
        for expected_radius in [0.18, 0.22, 0.3] {
            let group = outer
                .groups
                .iter()
                .find(|group| {
                    group
                        .edges
                        .iter()
                        .all(|edge| (edge.radius_mm - expected_radius).abs() < 1e-9)
                })
                .context("missing authored perimeter radius")?;
            assert_eq!(group.profile, EdgeTreatmentProfile::Round);
            assert_eq!(group.face_ids.len(), 8);
            assert_eq!(group.edges.len(), 8);
            assert_eq!(
                group
                    .edges
                    .iter()
                    .filter(|edge| matches!(edge.selector, EdgeSelector::CircleArc { .. }))
                    .count(),
                4
            );
            assert_eq!(
                group
                    .edges
                    .iter()
                    .filter(|edge| matches!(edge.selector, EdgeSelector::Segment { .. }))
                    .count(),
                4
            );
        }
        let inner_groups = inner
            .iter()
            .flat_map(|layer| &layer.groups)
            .collect::<Vec<_>>();
        assert_eq!(
            inner_groups
                .iter()
                .map(|group| group.face_ids.len())
                .sum::<usize>(),
            8
        );
        for radius in [0.65, 0.9] {
            let edges = inner_groups
                .iter()
                .flat_map(|group| &group.edges)
                .filter(|edge| (edge.radius_mm - radius).abs() < 1e-9)
                .collect::<Vec<_>>();
            assert_eq!(edges.len(), 4);
            assert!(
                edges
                    .iter()
                    .all(|edge| matches!(edge.selector, EdgeSelector::Segment { .. }))
            );
        }
        Ok(())
    }

    #[test]
    fn synthetic_treatment_layers_preserve_carriers_and_replay() -> Result<()> {
        let bytes = crate::inverse_edge_treatment::COUPLED_ROUNDS_FIXTURE;
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            anyhow::bail!("expected one authored solid");
        };
        let provenance = solid
            .topology_provenance
            .as_ref()
            .context("missing provenance")?;
        let source = solid.source;
        let result = peel(&kernel, &document, source, provenance)?;
        let summary = kernel.inspect_edited_source(&result.edited)?;
        let original = original_face_ids(provenance)?;
        let reduced = kernel.edited_source_reduced_brep(&result.edited)?;
        assert!(reduced.faces().all(|face| original.contains_key(&face.id)));
        assert!(reduced.validate_closed_topology().is_some());
        assert_eq!(summary.boundary_shells, 1);
        assert_eq!(summary.faces, 11);
        assert_coupled_round_layers(&result.layers)?;
        let mut edited = result.edited;
        kernel.normalize_edited_source(&mut edited)?;
        let entities = &document.as_ref().data[source.data_section].entities;
        let index = crate::step_graph::build_index(entities);
        let proof = crate::cad_recovery::SourceRecovery::from_physical(
            source.id, entities, &index, &kernel,
        )
        .context("authored original boundary proof")?;
        // A cheap host can be geometrically valid but unable to replay a
        // particular treatment history. Qualify the entire journal before
        // admitting a host, exactly as the production provider must.
        let mut journal = super::super::native_peels::Journal::default();
        journal.treatment(result.layers);
        let recovered = journal
            .finish(
                &kernel,
                &mut edited,
                &super::super::native_peels::ReplayTarget {
                    source,
                    proof: Some(&proof),
                    mode: crate::cad_kernel::ReplayMode::General,
                },
                provenance,
                super::super::native_peels::NextPeel::Boundary,
                result.stop,
            )?
            .context("no peeled host supports the complete authored treatment journal")?;
        let reconstructed = kernel.evaluate(&recovered.model, recovered.root)?;
        let summary = kernel.summarize(&reconstructed);
        assert!(summary.is_single_solid(), "{summary:?}");
        assert_eq!(summary.faces, 43);
        assert!(
            crate::cad_recovery::rebuilt_kernel_boundary_matches_source(
                &kernel,
                &reconstructed,
                source.id,
                &document.as_ref().data[source.data_section].entities,
            )?,
            "replay differs from original analytic boundary"
        );
        Ok(())
    }

    #[test]
    fn synthetic_spherical_round_network_reconstructs_and_proves_whole_body() -> Result<()> {
        let bytes = include_bytes!("../../validation/fixtures/synthetic_spherical_rounds.step");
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
            matches!(&fragment.source, crate::cad_recovery::CadFragmentSource::EdgeTreatmentComposite { treatment_face_ids, .. } if treatment_face_ids.len() == 20)
        );
        let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
        let summary = kernel.summarize(&evaluated);
        assert!(summary.is_single_solid(), "{summary:?}");
        assert_eq!(summary.faces, 26);
        let networks = fragment
            .model
            .nodes
            .iter()
            .filter_map(|node| match node {
                crate::cad_ir::CadNode::EdgeTreatment {
                    profile: crate::cad_ir::EdgeTreatmentProfile::Round,
                    edges,
                    ..
                } => Some(edges),
                _ => None,
            })
            .collect::<Vec<_>>();
        let [network] = networks.as_slice() else {
            anyhow::bail!("expected one connected spherical round network");
        };
        assert_eq!(network.len(), 12);
        assert!(network.iter().all(|edge| matches!(
            edge.selector,
            crate::cad_ir::EdgeSelector::Segment { .. }
        ) && (edge.radius_mm - 0.4).abs() < 1e-9));
        Ok(())
    }

    #[test]
    fn synthetic_coupled_rounds_are_admitted_and_editable() -> Result<()> {
        let bytes = crate::inverse_edge_treatment::COUPLED_ROUNDS_FIXTURE;
        let kernel = MonstertruckKernel::project_standard();
        let report = crate::complete_ir::recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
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
        assert_eq!(selected.source_solid, report.body_scan.solids[0].source);
        assert_eq!(
            report.source_boundary_verified_solids,
            [selected.source_solid]
        );
        let fragment = &selected.fragment;
        fragment.model.validate()?;
        let reconstructed = kernel.evaluate(&fragment.model, fragment.root)?;
        let summary = kernel.summarize(&reconstructed);
        assert!(summary.is_single_solid(), "{summary:?}");
        let original = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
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
