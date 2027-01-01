//! Dependency-ordered recovery across native boundary-feature and treatment
//! transactions. STEP projections are read-only analytic recognizer inputs;
//! every edit is applied to the same backend-owned solid.

use super::{
    CadFragment, CadFragmentSource, CadKernel, DeferredFeatureOverlap, FeatureOverlapReplay,
    RecoveredBoundaryFeatureFamily, compose_boundary_feature_fragment, native_host_tiers,
    prepare_native_boundary_pass, recognize_single_healed_host, treatment_layers,
};
use crate::{
    SourceEntity,
    brep::face_loops,
    cad_ir::{BooleanOp, CadModel},
    cad_kernel::{EvaluationSeed, ReplayMode},
    cad_recovery::{
        ConstructiveStep, RationalScrewGroove, SourceRecovery, compose_constructive_sequence_model,
    },
    kernel_source_load::{KernelTopologyId, KernelTopologyProvenance},
    kernel_topology::{KernelPatchEdgeRef, KernelPatchEdgeUse, SourceTopologyEditor},
    planar_features::apply_boundary_feature_peel_plan,
    reduced_brep::ReducedSolid,
};
use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::StepModelSpace;
use std::{
    cell::{Cell, RefCell},
    collections::BTreeSet,
};

enum ReplayStep {
    Boundary(Vec<RecoveredBoundaryFeatureFamily>),
    Treatment(Vec<treatment_layers::ReplayLayer>),
    Screw(Vec<RationalScrewGroove>),
}

#[derive(Default)]
pub(super) struct Journal {
    steps: Vec<ReplayStep>,
    treatment_policy: treatment_layers::TreatmentPolicy,
}

#[derive(Clone, Copy)]
pub(super) enum NextPeel {
    Boundary,
    Treatment,
    /// Normalization changed the geometry since both discovery passes.
    /// Retry treatments first, but still inspect boundary features if
    /// treatment inversion reaches a fixed point without progress.
    TreatmentThenBoundary,
}

/// The original unpeeled source, not the intermediate host, is the
/// final qualification boundary for a replayed constructive history.
pub(super) struct ReplayTarget<'a, 's, K: CadKernel> {
    pub(super) source: SourceEntity,
    pub(super) proof: Option<&'a SourceRecovery<'s, K>>,
    pub(super) mode: ReplayMode,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum HostSearch {
    Ordinary,
    PreferDirect,
    DeferredAnalytic,
}

impl Journal {
    pub(super) const fn with_treatment_policy(policy: treatment_layers::TreatmentPolicy) -> Self {
        Self {
            steps: Vec::new(),
            treatment_policy: policy,
        }
    }

    pub(super) fn boundary(&mut self, families: Vec<RecoveredBoundaryFeatureFamily>) {
        if !families.is_empty() {
            self.steps.push(ReplayStep::Boundary(families));
        }
    }

    pub(super) fn treatment(&mut self, layers: Vec<treatment_layers::ReplayLayer>) {
        if !layers.is_empty() {
            self.steps.push(ReplayStep::Treatment(layers));
        }
    }

    pub(super) fn screw(&mut self, grooves: Vec<RationalScrewGroove>) {
        if !grooves.is_empty() {
            self.steps.push(ReplayStep::Screw(grooves));
        }
    }

    fn next_boundary_pass(&self) -> usize {
        self.steps
            .iter()
            .filter_map(|step| match step {
                ReplayStep::Boundary(families) => Some(families.iter()),
                ReplayStep::Treatment(_) | ReplayStep::Screw(_) => None,
            })
            .flatten()
            .map(|family| family.pass_index)
            .max()
            .map_or(0, |last| last + 1)
    }

    fn replay(
        &self,
        mut host: CadFragment,
        solid_id: u64,
        allow_unverified: bool,
        prefer_direct: bool,
    ) -> Result<CadFragment> {
        let passes = self.next_boundary_pass();
        let mut feature_families = 0;
        let mut feature_instances = 0;
        let mut screw_faces = BTreeSet::new();
        host.model.provenance.clear();
        for step in self.steps.iter().rev() {
            match step {
                ReplayStep::Boundary(families) => {
                    feature_families += families.len();
                    feature_instances += families
                        .iter()
                        .map(|family| family.members.len())
                        .sum::<usize>();
                    host = compose_boundary_feature_fragment(
                        solid_id,
                        &host,
                        families,
                        match (allow_unverified, prefer_direct) {
                            (true, true) => FeatureOverlapReplay::SourceProofPreferDirect,
                            (false, true) => FeatureOverlapReplay::NativeStructuralPreferDirect,
                            (true, false) => FeatureOverlapReplay::SourceProof,
                            (false, false) => FeatureOverlapReplay::NativeStructural,
                        },
                    )?;
                }
                ReplayStep::Treatment(layers) => {
                    host = treatment_layers::replay(host, solid_id, layers.clone())?;
                }
                ReplayStep::Screw(grooves) => {
                    for groove in grooves.iter().rev() {
                        // Only the unobserved closure is extended. Intersect
                        // with the witnessed stock before cutting the host.
                        let (tool, tool_root) =
                            groove.clipped_tool_model(groove.mouth_radius_mm * 0.05)?;
                        let (model, root) = compose_constructive_sequence_model(&[
                            ConstructiveStep {
                                model: &host.model,
                                root: host.root,
                                operation: None,
                            },
                            ConstructiveStep {
                                model: &tool,
                                root: tool_root,
                                operation: Some(BooleanOp::Difference),
                            },
                        ])?;
                        host.model = model;
                        host.root = root;
                        screw_faces.extend(groove.strip_face_ids.iter().copied());
                    }
                }
            }
        }
        // A mixed composite is still a boundary-feature composite, even
        // when its outermost authored operation is an edge treatment.
        if !screw_faces.is_empty() {
            host.source = CadFragmentSource::ScrewGrooveComposite {
                solid_id,
                screw_face_ids: screw_faces.into_iter().collect(),
            };
        } else if feature_families != 0 {
            host.source = CadFragmentSource::BoundaryFeatureComposite {
                solid_id,
                passes,
                feature_families,
                feature_instances,
            };
        }
        Ok(host)
    }

    fn evaluate_replay<K: CadKernel>(
        &self,
        kernel: &K,
        host: CadFragment,
        target: &ReplayTarget<'_, '_, K>,
        seed: Option<EvaluationSeed<'_, K>>,
        search: HostSearch,
        deferred: &Cell<bool>,
    ) -> Result<CadFragment> {
        let fragment = match search {
            HostSearch::Ordinary => {
                self.replay(host, target.source.id, target.proof.is_some(), false)?
            }
            HostSearch::PreferDirect => {
                match self.replay(host, target.source.id, target.proof.is_some(), true) {
                    Ok(fragment) => fragment,
                    Err(error) => {
                        if error.is::<DeferredFeatureOverlap>() {
                            deferred.set(true);
                        }
                        return Err(error);
                    }
                }
            }
            HostSearch::DeferredAnalytic => {
                // Retry only those hypotheses whose cheap construction was
                // deferred, not already rejected direct-order candidates.
                match self.replay(host.clone(), target.source.id, target.proof.is_some(), true) {
                    Err(error) if error.is::<DeferredFeatureOverlap>() => {
                        self.replay(host, target.source.id, target.proof.is_some(), false)?
                    }
                    _ => anyhow::bail!("host was not deferred by the direct-order search"),
                }
            }
        };
        let evaluated =
            kernel.evaluate_replay(&fragment.model, fragment.root, seed, target.mode)?;
        ensure!(
            kernel.summarize(&evaluated).is_single_solid(),
            "native feature replay did not produce one solid"
        );
        if let Some(proof) = target.proof {
            ensure!(
                proof.matches_evaluated_boundary(&evaluated)?,
                "native feature replay does not match the original source boundary"
            );
        }
        Ok(fragment)
    }

    fn recognize_replay<K: CadKernel + SourceTopologyEditor>(
        &self,
        kernel: &K,
        edited: &K::EditedSource,
        target: &ReplayTarget<'_, '_, K>,
    ) -> Result<Option<CadFragment>> {
        let direct_pair = self.steps.iter().any(|step| {
            matches!(step, ReplayStep::Boundary(families) if families.iter().any(|f| f.overlap_order_proven))
        });
        let deferred = Cell::new(false);
        if !direct_pair {
            return self.recognize_replay_phase(
                kernel,
                edited,
                target,
                HostSearch::Ordinary,
                &deferred,
            );
        }
        let first = self.recognize_replay_phase(
            kernel,
            edited,
            target,
            HostSearch::PreferDirect,
            &deferred,
        );
        if matches!(&first, Ok(Some(_))) || !deferred.get() {
            return first;
        }
        // Every cheap candidate (native and independently source-proven
        // material proposals) has now had a chance. Keep deferred hypotheses
        // eligible for the finite analytic replay tier, which cannot invoke
        // the general Boolean fallback that made the earlier candidate stall.
        // Do not change the accuracy policy or waive the source proof.
        let fallback = ReplayTarget {
            source: target.source,
            proof: target.proof,
            mode: ReplayMode::AnalyticOnly,
        };
        match self.recognize_replay_phase(
            kernel,
            edited,
            &fallback,
            HostSearch::DeferredAnalytic,
            &deferred,
        ) {
            Ok(Some(fragment)) => Ok(Some(fragment)),
            Ok(None) => first,
            Err(error) => Err(error),
        }
    }

    fn recognize_replay_phase<K: CadKernel + SourceTopologyEditor>(
        &self,
        kernel: &K,
        edited: &K::EditedSource,
        target: &ReplayTarget<'_, '_, K>,
        search: HostSearch,
        deferred: &Cell<bool>,
    ) -> Result<Option<CadFragment>> {
        let mut native_error = None;
        for (_, candidates) in native_host_tiers(kernel, edited, target.proof.is_some()) {
            match candidates {
                Ok(hosts) => {
                    for host in hosts {
                        match self.evaluate_replay(kernel, host, target, None, search, deferred) {
                            Ok(fragment) => return Ok(Some(fragment)),
                            Err(error) => {
                                native_error.get_or_insert(error);
                            }
                        }
                    }
                }
                Err(error) => {
                    native_error.get_or_insert(error);
                }
            }
        }
        // Serialize the edited host once, only when native recognition is
        // insufficient. Each material candidate must prove this intermediate
        // boundary and pass the full forward replay before ranking.
        let snapshot = kernel.edited_source_to_step(edited)?;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(snapshot.as_bytes())?.exchange,
        )?;
        let replay_error = RefCell::new(native_error);
        let acceptance = |model: &CadModel, root, seed: Option<EvaluationSeed<'_, K>>| {
            let host = CadFragment {
                source: CadFragmentSource::SameDomainNormalized {
                    solid_id: target.source.id,
                },
                model: model.clone(),
                root,
            };
            match self.evaluate_replay(kernel, host, target, seed, search, deferred) {
                Ok(_) => true,
                Err(error) => {
                    replay_error.borrow_mut().get_or_insert(error);
                    false
                }
            }
        };
        if let Some(host) =
            recognize_single_healed_host(document.as_ref(), kernel, Some(&acceptance), target.mode)?
        {
            // Qualification already evaluated this exact DAG and journal.
            // Recompose only the IR to retain the actual host's source kind;
            // do not repeat kernel evaluation or the original boundary proof.
            return self
                .replay(
                    host,
                    target.source.id,
                    target.proof.is_some(),
                    search == HostSearch::PreferDirect,
                )
                .map(Some);
        }
        if let Some(error) = replay_error.into_inner() {
            return Err(error
                .context("no recognized host could replay the complete native feature journal"));
        }
        Ok(None)
    }

    /// Advance the inverse journal to the next changed native solid.
    ///
    /// Exhaustion belongs to a feature family at the current topology,
    /// not to the whole inverse process. Try both families before declaring
    /// a fixed point. Any committed reduction invalidates previous
    /// exhaustion evidence and makes the other family eligible again.
    fn advance<K: CadKernel + SourceTopologyEditor>(
        &mut self,
        kernel: &K,
        edited: &mut K::EditedSource,
        next: &mut NextPeel,
        stop: &mut Option<String>,
    ) -> Result<bool> {
        for _ in 0..2 {
            match *next {
                NextPeel::Boundary => {
                    let families =
                        peel_projected_features(kernel, edited, self.next_boundary_pass())?;
                    *next = NextPeel::Treatment;
                    if !families.is_empty() {
                        self.boundary(families);
                        *stop = None;
                        return Ok(true);
                    }
                }
                NextPeel::Treatment | NextPeel::TreatmentThenBoundary => {
                    let (layers, reason) =
                        treatment_layers::peel_native(kernel, edited, self.treatment_policy)?;
                    *next = NextPeel::Boundary;
                    if !layers.is_empty() {
                        self.treatment(layers);
                        if kernel.normalize_edited_source(edited)? > 0 {
                            *next = NextPeel::TreatmentThenBoundary;
                        }
                        *stop = reason;
                        return Ok(true);
                    }
                    *stop = reason.or_else(|| stop.take());
                }
            }
        }
        Ok(false)
    }

    pub(super) fn finish<K: CadKernel + SourceTopologyEditor>(
        mut self,
        kernel: &K,
        edited: &mut K::EditedSource,
        target: &ReplayTarget<'_, '_, K>,
        mut next: NextPeel,
        mut stop: Option<String>,
    ) -> Result<Option<CadFragment>> {
        let mut replay_error = None;
        loop {
            // Each successful inverse transaction strictly decreases native
            // face count. Try complete forward replay before peeling further.
            match self.recognize_replay(kernel, edited, target) {
                Ok(Some(fragment)) => return Ok(Some(fragment)),
                Ok(None) => (),
                Err(error) => replay_error = Some(error),
            }
            if !self.advance(kernel, edited, &mut next, &mut stop)? {
                break;
            }
        }
        if let Some(reason) = stop {
            anyhow::bail!("native inverse fixed point: {reason}");
        }
        if let Some(error) = replay_error {
            return Err(error
                .context("no recognized host could replay the complete native feature journal"));
        }
        Ok(None)
    }
}

/// Plan feature reductions against a *new* semantic projection after native
/// treatment inversion. The exporter supplies stable-ID correspondence for
/// new edges as well as the original retained faces.
fn peel_projected_features<K: CadKernel + SourceTopologyEditor>(
    kernel: &K,
    edited: &mut K::EditedSource,
    first_pass: usize,
) -> Result<Vec<RecoveredBoundaryFeatureFamily>> {
    let projection = kernel.edited_source_step_projection(edited)?;
    let source = projection.source;
    let mut entities = projection
        .exchange
        .data
        .into_iter()
        .next()
        .context("missing native projection DATA section")?
        .entities;
    let index = step_p21::graph::build_index(&entities);
    let units = monstertruck_io::step::load::units::SourceLengthUnits::new(&entities, &index);
    let space = units.model_space(source.id)?;
    let original = kernel.inspect_edited_source(edited)?;
    let mut families = Vec::new();
    let mut native = kernel.edited_source_reduced_brep(edited)?;
    let mut pass = first_pass;
    loop {
        let Some(mut prepared) = prepare_native_boundary_pass(
            source,
            &entities,
            &index,
            &projection.topology,
            pass,
            kernel,
        )?
        else {
            return Ok(families);
        };
        // STEP surface sense may be folded differently by export. Never use
        // it to reorient retained native coedges. Only the identity/shell
        // plan comes from the projection; the replacement wires are native.
        retain_native_wires(
            &mut prepared,
            &native,
            &entities,
            &index,
            &projection.topology,
            space,
        )?;
        let mut expected = native.faces().map(|face| face.id).collect::<BTreeSet<_>>();
        for id in &prepared.patch.remove_faces {
            ensure!(
                expected.remove(&id.raw()),
                "projected feature removes a missing native face"
            );
        }
        ensure!(
            expected.len() < native.faces().count(),
            "projected feature does not decrease face count"
        );
        for family in &mut prepared.families {
            for member in std::iter::once(&mut family.source_member).chain(&mut family.members) {
                member.face_ids = member
                    .face_ids
                    .iter()
                    .map(|id| {
                        let native = projection
                            .topology
                            .face_for_source_id(0, *id)
                            .context("projected feature member has no native identity")?;
                        original.authored_face_ids(native)
                    })
                    .collect::<Result<Vec<_>>>()?
                    .into_iter()
                    .flatten()
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .collect();
                // Snapshot bound IDs are private to its exchange.
                member.interface_bound_ids.clear();
            }
            family.original_source_ids = true;
        }
        kernel.apply_edited_source_patches(edited, &[prepared.patch])?;
        apply_boundary_feature_peel_plan(&mut entities, &index, &prepared.plan)?;
        native = kernel.edited_source_reduced_brep(edited)?;
        ensure!(
            native.faces().map(|face| face.id).collect::<BTreeSet<_>>() == expected,
            "projected feature transaction changed unexpected native face identities"
        );
        families.extend(prepared.families);
        pass += 1;
    }
}

fn retain_native_wires(
    prepared: &mut super::NativeBoundaryPass,
    native: &ReducedSolid,
    entities: &[step_p21::ast::EntityInstance],
    index: &std::collections::HashMap<u64, usize>,
    topology: &KernelTopologyProvenance,
    space: StepModelSpace,
) -> Result<()> {
    for edit in &prepared.plan.host_bound_removals {
        let id = topology
            .face_for_source_id(0, edit.host_face_id)
            .context("projected feature host has no native identity")?;
        let face = native
            .faces()
            .find(|face| face.id == id.raw())
            .context("projected feature host is missing from current topology")?;
        let snapshot_loops = face_loops(edit.host_face_id, entities, index, space)
            .context("projected feature host has unreadable bounds")?;
        ensure!(
            snapshot_loops.len() == face.loops.len(),
            "projected native wire count mismatch"
        );
        let mut boundaries = Vec::new();
        for (snapshot, wire) in snapshot_loops.iter().zip(&face.loops) {
            ensure!(
                snapshot.edges.len() == wire.edges.len(),
                "projected native coedge count mismatch"
            );
            for (a, b) in snapshot.edges.iter().zip(&wire.edges) {
                let mapped = topology.edge_for_source_id(0, a.edge_id);
                ensure!(
                    mapped.is_some_and(|id| id.raw() == b.edge_id)
                        && (a.parameter_forward == a.curve_same_sense)
                            == (b.parameter_forward == b.curve_same_sense),
                    "projected native coedge incidence mismatch"
                );
            }
            if !edit.bound_ids.contains(&snapshot.bound_id) {
                boundaries.push(
                    wire.edges
                        .iter()
                        .map(|edge| KernelPatchEdgeUse {
                            edge: KernelPatchEdgeRef::Existing(KernelTopologyId::from_raw(
                                edge.edge_id,
                            )),
                            orientation: edge.parameter_forward == edge.curve_same_sense,
                        })
                        .collect(),
                );
            }
        }
        ensure!(
            !boundaries.is_empty(),
            "projected feature removes all native host wires"
        );
        let replacement = prepared
            .patch
            .face_boundary_replacements
            .iter_mut()
            .find(|replacement| replacement.face == id)
            .context("projected feature has no native host replacement")?;
        replacement.boundaries = boundaries;
    }
    Ok(())
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        cad_ir::{
            BooleanOp, CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile,
            Profile2d, RigidTransform,
        },
        cad_kernel::monstertruck::MonstertruckKernel,
        cad_recovery::SourceRecovery,
        kernel_source_load::SourceStepLoadInspector,
    };

    fn peel_single_source<K: SourceTopologyEditor>(
        kernel: &K,
        document: &K::Document,
    ) -> Result<(
        SourceEntity,
        KernelTopologyProvenance,
        treatment_layers::PeelOutcome<K::EditedSource>,
    )> {
        let load = kernel
            .inspect_source_document(document, crate::kernel_source_load::SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            anyhow::bail!("expected one source body");
        };
        let source = solid.source;
        let provenance = solid
            .topology_provenance
            .clone()
            .context("missing original identity journal")?;
        let outcome = treatment_layers::peel(
            kernel,
            document,
            source,
            &provenance,
            treatment_layers::TreatmentPolicy::All,
        )?;
        Ok((source, provenance, outcome))
    }

    fn assert_authored_screw_chamfers(model: &CadModel) -> Result<()> {
        // A replayed treatment must describe an actual authored rim,
        // not an unrelated or zero-sized operation inserted into the DAG.
        let chamfer_edges = model
            .nodes
            .iter()
            .filter_map(|node| {
                let CadNode::EdgeTreatment {
                    profile: EdgeTreatmentProfile::Chamfer,
                    edges,
                    ..
                } = node
                else {
                    return None;
                };
                Some(edges)
            })
            .flatten();
        let mut count = 0;
        for edge in chamfer_edges {
            count += 1;
            let (EdgeSelector::Circle {
                center_mm,
                radius_mm,
                ..
            }
            | EdgeSelector::CircleArc {
                center_mm,
                radius_mm,
                ..
            }) = &edge.selector
            else {
                anyhow::bail!("expected a circular stock rim");
            };
            assert!((edge.radius_mm - 0.8).abs() < 1e-8);
            assert!((radius_mm - 3.5).abs() < 1e-8);
            assert!(center_mm[0].hypot(center_mm[1]) < 1e-8);
            assert!((center_mm[2] - 1.).abs() < 1e-8 || (center_mm[2] - 5.).abs() < 1e-8);
        }
        ensure!(count > 0, "expected an explicit replayed chamfer");
        Ok(())
    }

    #[test]
    fn authored_screw_and_chamfer_journal_preserves_source() -> Result<()> {
        // The chamfered stock has a valid direct revolved representation.
        // Independently exercise its alternative inverse treatment history:
        // restore the groove, remove the exposed chamfers, then replay
        // the two feature families in the reverse dependency order.
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(
                crate::test_fixtures::SCREW_GROOVE,
            )?
            .exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            anyhow::bail!("expected one authored screw stock");
        };
        let source = solid.source;
        let provenance = solid
            .topology_provenance
            .as_ref()
            .context("missing native provenance")?;
        let exchange = document.as_ref();
        let reduced = crate::kernel_topology::source_reduced_solid(exchange, source)?;
        let kernel = kernel.for_source_recovery(reduced.recovery_tolerance_mm());
        let entities = &exchange.data[source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let proof = SourceRecovery::from_physical(source.id, entities, &index, &kernel)
            .context("missing original screw boundary proof")?;
        let grooves = proof.screw_grooves();
        let [groove] = grooves.as_slice() else {
            anyhow::bail!("expected one certified screw groove");
        };
        groove.certify_local_trim(exchange, source)?;
        let patch = groove.restoration_patch(exchange, source, provenance)?;
        let mut edited = kernel.edit_source_topology(&document, source, &[patch])?;
        kernel.normalize_edited_source(&mut edited)?;
        let restored_faces = kernel.inspect_edited_source(&edited)?.faces;

        let mut journal = Journal::default();
        journal.screw(grooves);
        let (layers, stop) = treatment_layers::peel_native(
            &kernel,
            &mut edited,
            treatment_layers::TreatmentPolicy::All,
        )?;
        ensure!(
            !layers.is_empty(),
            "restored stock chamfers must peel: {stop:?}"
        );
        assert!(kernel.inspect_edited_source(&edited)?.faces < restored_faces);
        kernel.normalize_edited_source(&mut edited)?;
        journal.treatment(layers);
        let target = ReplayTarget {
            source,
            proof: Some(&proof),
            mode: ReplayMode::AnalyticOnly,
        };
        let replayed = journal
            .recognize_replay(&kernel, &edited, &target)?
            .context("mixed screw and chamfer replay must prove the original boundary")?;
        assert!(matches!(
            replayed.source,
            CadFragmentSource::ScrewGrooveComposite { .. }
        ));
        assert_authored_screw_chamfers(&replayed.model)?;
        let rebuilt = kernel.evaluate(&replayed.model, replayed.root)?;
        assert!(kernel.summarize(&rebuilt).is_single_solid());
        assert!(proof.matches_evaluated_boundary(&rebuilt)?);
        Ok(())
    }

    #[test]
    fn drafted_round_host_peels_nonconvex_planar_recesses() -> Result<()> {
        let bytes = crate::test_fixtures::DRAFTED_ROUND_RELIEFS;
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let (
            _,
            _provenance,
            treatment_layers::PeelOutcome {
                mut edited,
                layers,
                stop,
            },
        ) = peel_single_source(&kernel, &document)?;
        assert_eq!(layers.len(), 1);
        assert!(stop.is_none(), "{stop:?}");
        kernel.normalize_edited_source(&mut edited)?;
        assert_eq!(kernel.inspect_edited_source(&edited)?.faces, 41);
        // Independently prove the materialized tool witnesses against
        // evaluated CAD, without treating the unsupported source solid as
        // a successful recovery.
        let projection = kernel.edited_source_step_projection(&edited)?;
        let mut exchange = projection.exchange;
        let entities = &mut exchange.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        let report = crate::planar_features::diagnose_boundary_features(entities);
        let tools = crate::planar_features::materialize_boundary_feature_tools_from_report(
            entities, &index, &report, 1,
        )?;
        let index = step_p21::graph::build_index(entities);
        let ids = tools.iter().map(|tool| tool.solid_id).collect::<Vec<_>>();
        let units = monstertruck_io::step::load::units::SourceLengthUnits::new(entities, &index);
        let candidates = super::super::recover_constructive_fragments_with_units(
            entities, &index, &units, &ids,
        )?;
        let mut proven = BTreeSet::new();
        for candidate in &candidates {
            let id = super::super::source_solid_id(&candidate.source);
            if let Some(proof) = SourceRecovery::from_physical(id, entities, &index, &kernel)
                && proof.proves(&candidate.model, candidate.root, None)?
            {
                proven.insert(id);
            }
        }
        let families = peel_projected_features(&kernel, &mut edited, 0)?;
        let faces = kernel.inspect_edited_source(&edited)?.faces;
        eprintln!(
            "strict tool proofs={}, peeled families={}, remaining faces={faces}",
            proven.len(),
            families.len()
        );
        assert_eq!(proven.len(), 5, "all authored L-pocket tools must prove");
        assert_eq!(families.len(), 5, "five independent pocket depths");
        assert_eq!(faces, 6, "all original planar carrier faces survive");
        assert!(
            kernel
                .edited_source_reduced_brep(&edited)?
                .validate_closed_topology()
                .is_some()
        );
        // The remaining topology must still be exportable, even though
        // full-source reconstruction is not established.
        kernel.edited_source_step_projection(&edited)?;
        Ok(())
    }

    #[test]
    fn native_treatment_inversion_continues_after_empty_boundary_scan() -> Result<()> {
        use crate::cad_ir::Primitive;
        let kernel = MonstertruckKernel::project_standard();
        let mut model = CadModel::new();
        let base = model.add_node(CadNode::Primitive(Primitive::Box { size_mm: [5.0; 3] }));
        let root = model.add_node(CadNode::EdgeTreatment {
            child: base,
            profile: EdgeTreatmentProfile::Round,
            edges: vec![EdgeTreatmentEdge {
                selector: EdgeSelector::Segment {
                    start_mm: [0.0, 0.0, 0.0],
                    end_mm: [0.0, 0.0, 5.0],
                },
                radius_mm: 0.25,
            }],
        });
        model.add_root(root)?;
        let evaluated = kernel.evaluate(&model, root)?;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(
                kernel.to_step(&evaluated)?.as_bytes(),
            )?
            .exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            anyhow::bail!("expected a single rounded box");
        };
        let source = solid.source;
        let mut edited = kernel.edit_source_topology(&document, source, &[])?;
        assert!(kernel.inspect_edited_source(&edited)?.faces > 6);
        let mut journal = Journal::default();
        let mut next = NextPeel::Boundary;
        let mut stop = None;
        assert!(
            journal.advance(&kernel, &mut edited, &mut next, &mut stop,)?,
            "an exhausted boundary family must not suppress a round reduction: {stop:?}"
        );
        assert!(matches!(
            journal.steps.as_slice(),
            [ReplayStep::Treatment(_)]
        ));
        assert_eq!(kernel.inspect_edited_source(&edited)?.faces, 6);
        let host = super::super::recognize_native_edited_hosts(&kernel, &edited)?
            .into_iter()
            .next()
            .context("peeled rounded box was not recognized")?;
        let replayed = journal.replay(host, source.id, true, false)?;
        let section = &document.as_ref().data[source.data_section];
        let index = step_p21::graph::build_index(&section.entities);
        let proof = SourceRecovery::from_physical(source.id, &section.entities, &index, &kernel)
            .context("rounded box has no source proof")?;
        let rebuilt = kernel.evaluate(&replayed.model, replayed.root)?;
        assert!(proof.matches_evaluated_boundary(&rebuilt)?);
        Ok(())
    }

    fn treated_boss_model() -> Result<(CadModel, crate::cad_ir::NodeId)> {
        let mut model = CadModel::new();
        let base = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![[0., 0.], [10., 0.], [10., 8.], [0., 8.]])?,
            vector_mm: [0., 0., 2.],
        });
        let boss = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![[3., 3.], [5., 3.], [5., 5.], [3., 5.]])?,
            vector_mm: [0., 0., 2.],
        });
        let raised = model.add_node(CadNode::Transform {
            child: boss,
            transform: RigidTransform::translation_mm([0., 0., 2.]),
        });
        let joined = model.add_node(CadNode::Boolean {
            op: BooleanOp::Union,
            children: vec![base, raised],
        });
        let root = model.add_node(CadNode::EdgeTreatment {
            child: joined,
            profile: EdgeTreatmentProfile::Round,
            edges: vec![EdgeTreatmentEdge {
                selector: EdgeSelector::Segment {
                    start_mm: [3., 3., 4.],
                    end_mm: [5., 3., 4.],
                },
                radius_mm: 0.25,
            }],
        });
        model.add_root(root)?;
        Ok((model, root))
    }

    #[test]
    fn native_treatment_inversion_exposes_mapped_boundary_feature() -> Result<()> {
        let kernel = MonstertruckKernel::project_standard();
        let (model, root) = treated_boss_model()?;
        let evaluated = kernel.evaluate(&model, root)?;
        let text = kernel.to_step(&evaluated)?;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(text.as_bytes())?.exchange,
        )?;
        let (
            source,
            provenance,
            treatment_layers::PeelOutcome {
                mut edited,
                layers,
                stop,
            },
        ) = peel_single_source(&kernel, &document)?;
        assert!(!layers.is_empty(), "treatment inversion stop: {stop:?}");
        let projection = kernel.edited_source_step_projection(&edited)?;
        assert!(
            projection.topology.edges.iter().any(|entry| {
                !provenance
                    .edges
                    .iter()
                    .any(|original| original.topology_id == entry.topology_id)
            }),
            "inverse-created edges must receive their current native identities in the projection"
        );
        let expected_original = provenance
            .faces
            .iter()
            .filter_map(|entry| entry.shell_member.or(entry.source).map(|source| source.id))
            .collect::<BTreeSet<_>>();
        let mut journal = Journal::default();
        journal.treatment(layers);
        // Treatment peeling already reached its own fixed point. Starting
        // there again must still remove the boss exposed by that peeling.
        let mut next = NextPeel::Treatment;
        let mut stop = stop;
        assert!(
            journal.advance(&kernel, &mut edited, &mut next, &mut stop,)?,
            "an exhausted treatment family must not suppress a boundary reduction"
        );
        let Some(ReplayStep::Boundary(families)) = journal.steps.last() else {
            anyhow::bail!("the exposed boss was not recorded as a boundary operation");
        };
        assert_eq!(families.len(), 1, "expected a single restored boss family");
        assert!(families[0].members.iter().all(|member| {
            member.interface_bound_ids.is_empty()
                && !member.face_ids.is_empty()
                && member
                    .face_ids
                    .iter()
                    .all(|id| expected_original.contains(id))
        }));
        assert_eq!(kernel.inspect_edited_source(&edited)?.faces, 6);
        let host = super::super::recognize_native_edited_hosts(&kernel, &edited)?
            .into_iter()
            .next()
            .context("peeled box was not recognized")?;
        assert!(
            !journal.advance(&kernel, &mut edited, &mut next, &mut stop,)?,
            "both families are exhausted on the restored box"
        );
        assert_eq!(kernel.inspect_edited_source(&edited)?.faces, 6);
        let candidate = journal.replay(host, source.id, true, false)?;
        assert!(matches!(
            candidate.model.node(candidate.root)?,
            CadNode::EdgeTreatment { .. }
        ));
        let section = &document.as_ref().data[source.data_section];
        let index = step_p21::graph::build_index(&section.entities);
        let proof = SourceRecovery::from_physical(source.id, &section.entities, &index, &kernel)
            .context("treated boss has no source proof")?;
        let rebuilt = kernel.evaluate(&candidate.model, candidate.root)?;
        assert!(proof.matches_evaluated_boundary(&rebuilt)?);
        Ok(())
    }
}
