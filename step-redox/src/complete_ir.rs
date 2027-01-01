use crate::SourceEntity;
use crate::body_reuse::{BodyReuse, BodyReusePlan};
use crate::cad_ir::{
    BooleanOp, CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile, NodeId,
    ProofStatus, Provenance, RigidTransform,
};
use crate::cad_kernel::{CadKernel, ReplayMode};
use crate::cad_recovery::{
    CadFragment, CadFragmentSource, CandidateAcceptance, SourceRecovery,
    recover_proven_material_fragment, recover_solid_extrusion_fragment,
};
#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
use crate::cad_recovery::{
    rebuilt_kernel_boundary_matches_source, recover_auto_proven_extrusion_core_union_fragment,
};
use crate::kernel_source_load::{
    KernelSourceLoadEvidence, KernelTopologyProvenance, SourceScope, SourceStepLoadInspector,
};
#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
use crate::kernel_topology::plan_source_coplanar_normalization_patch;
use crate::kernel_topology::{
    SourceTopologyEditor, plan_source_boundary_feature_peel_from_entities,
};
use crate::patterns::InstancePattern;
use crate::planar_features::{
    BoundaryFeatureInstanceEvidence, BoundaryFeaturePeelPlan, FeaturePolarity,
};
use crate::solid_revolutions::SolidSurfaceSignature;
use anyhow::{Context, Result, bail};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use monstertruck_io::step::load::units::SourceLengthUnits;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::{borrow::Cow, cell::OnceCell};
use step_p21::ast::{EntityInstance, Exchange};
use step_p21::graph::{EntityOverlay, EntityRecords};

mod feature_overlap;
mod loft_reuse;
mod native_peels;
mod occurrence_reuse;
mod treatment_layers;

pub const COMPLETE_IR_SCHEMA: &str = "step-redox-complete-ir-v15";
pub const KERNEL_COMPLETE_IR_SCHEMA: &str = "step-redox-complete-ir-v25";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ReducedBrepMutationMode {
    ParserOwned,
    KernelOwned,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SurfaceSignatureSummary {
    pub source: SourceEntity,
    pub face_count: usize,
    pub support_counts: BTreeMap<String, usize>,
    pub unique_edge_count: usize,
    pub edge_use_count: usize,
    pub closed_two_manifold: bool,
}

impl SurfaceSignatureSummary {
    fn from_source(source: SourceEntity, value: &SolidSurfaceSignature) -> Self {
        Self {
            source,
            face_count: value.face_count,
            support_counts: value.support_counts.clone(),
            unique_edge_count: value.unique_edge_count,
            edge_use_count: value.edge_use_count,
            closed_two_manifold: value.closed_two_manifold,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SourceSolidSummary {
    pub source: SourceEntity,
    pub faces: usize,
    pub edges: usize,
    pub closure_entities: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct BodyScanSummary {
    pub solids: Vec<SourceSolidSummary>,
}

/// One recovered CAD fragment qualified by its document-global source solid.
///
/// Authored STEP entity IDs inside `fragment.source` and node provenance are
/// local to `source_solid.data_section`. `NativeConstructive` explicitly scopes
/// its nested primitive face IDs to the kernel topology instead.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SourceCadFragment {
    pub source_solid: SourceEntity,
    pub fragment: CadFragment,
}

/// Instance-pattern diagnostics qualified by the DATA section owning their raw STEP IDs.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SourceInstancePattern {
    pub data_section: usize,
    pub pattern: InstancePattern,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct KernelRecoveryFailure {
    pub source: SourceEntity,
    pub error: String,
}

/// A candidate verified against a source proof view in which only uniquely
/// contradictory, fully proven spline-strip face-sense flags were reversed.
///
/// This is deliberately distinct from verification of the authored source.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SourceOrientationReconciliation {
    pub source: SourceEntity,
    pub repairs: Vec<crate::boundary_proof::StripFaceSenseRepair>,
}

#[derive(Debug, Clone, Serialize)]
pub struct CompleteIr {
    pub schema: &'static str,
    pub surface_signature_summaries: Vec<SurfaceSignatureSummary>,
    pub instance_pattern_diagnostics: Vec<SourceInstancePattern>,
    pub solid_extrusions: Vec<SourceCadFragment>,
    pub solid_lofts: Vec<SourceCadFragment>,
    pub solid_revolutions: Vec<SourceCadFragment>,
    pub radial_slot_revolutions: Vec<SourceCadFragment>,
    pub solid_sweeps: Vec<SourceCadFragment>,
    pub periodic_chains: Vec<SourceCadFragment>,
    pub boundary_feature_composites: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub edge_treatment_composites: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub screw_groove_composites: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub same_domain_normalized_solids: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub native_constructive_solids: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub clipped_coaxial_solids: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub formed_sheet_patch_solids: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub extrusion_core_unions: Vec<SourceCadFragment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub kernel_recovery_failures: Vec<KernelRecoveryFailure>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub kernel_source_load: Option<KernelSourceLoadEvidence>,
    pub unrecovered_solids: Vec<SourceSolidSummary>,
    pub body_scan: BodyScanSummary,
    pub body_count: usize,
    /// Selected models independently compared with their original oriented
    /// analytic source boundaries, not merely structurally reconstructed.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub source_boundary_verified_solids: Vec<SourceEntity>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub source_orientation_reconciled_solids: Vec<SourceOrientationReconciliation>,
    pub constructively_recovered_solid_count: usize,
    pub semantically_recovered_solid_count: usize,
    pub unrecovered_solid_count: usize,
}

impl CompleteIr {
    /// All selected whole-solid fragments, regardless of semantic family.
    /// The source ID belongs to its original DATA section.
    pub fn selected_fragments(&self) -> impl Iterator<Item = &SourceCadFragment> {
        [
            self.solid_extrusions.as_slice(),
            self.solid_lofts.as_slice(),
            self.solid_revolutions.as_slice(),
            self.radial_slot_revolutions.as_slice(),
            self.solid_sweeps.as_slice(),
            self.periodic_chains.as_slice(),
            self.boundary_feature_composites.as_slice(),
            self.edge_treatment_composites.as_slice(),
            self.screw_groove_composites.as_slice(),
            self.same_domain_normalized_solids.as_slice(),
            self.native_constructive_solids.as_slice(),
            self.clipped_coaxial_solids.as_slice(),
            self.formed_sheet_patch_solids.as_slice(),
            self.extrusion_core_unions.as_slice(),
        ]
        .into_iter()
        .flatten()
    }
}

#[derive(Debug, Clone)]
struct RecoveredBoundaryFeatureFamily {
    pass_index: usize,
    polarity: FeaturePolarity,
    tool: CadFragment,
    source_member: BoundaryFeatureInstanceEvidence,
    members: Vec<BoundaryFeatureInstanceEvidence>,
    /// False when feature IDs came from a kernel-generated intermediate STEP.
    original_source_ids: bool,
    /// Both isolated net tool remainders and their input boundaries proved locally.
    overlap_qualified: bool,
    interface_plane: Option<feature_overlap::host_order::InterfacePlane>,
    overlap_order_proven: bool,
}

#[derive(Debug)]
struct RecoverySection<'a> {
    data_section: usize,
    entities: &'a [EntityInstance],
    // A session lends its cached index; standalone kernel recovery owns one.
    index: Cow<'a, HashMap<u64, usize>>,
}

impl RecoverySection<'_> {
    fn source_entity(&self, id: u64) -> Option<SourceEntity> {
        step_p21::source::StepSection::new(self.data_section, self.entities, &self.index)
            .entity(id)
            .map(step_p21::source::StepEntity::source)
    }

    fn local_target_ids(&self, targets: &BTreeSet<SourceEntity>) -> BTreeSet<u64> {
        targets
            .iter()
            .filter(|source| source.data_section == self.data_section)
            .map(|source| source.id)
            .collect()
    }

    fn qualify_fragment(&self, fragment: CadFragment) -> Result<SourceCadFragment> {
        let solid_id = source_solid_id(&fragment.source);
        let source = self.source_entity(solid_id).ok_or_else(|| {
            anyhow::anyhow!(
                "recovered CAD fragment refers to missing solid #{solid_id} in DATA section {}",
                self.data_section
            )
        })?;
        Ok(SourceCadFragment {
            source_solid: source,
            fragment,
        })
    }

    fn qualify_fragments<I>(&self, fragments: I) -> Result<Vec<SourceCadFragment>>
    where I: IntoIterator<Item = CadFragment> {
        fragments
            .into_iter()
            .map(|fragment| self.qualify_fragment(fragment))
            .collect()
    }
}

#[derive(Debug)]
struct LocalRecoveryTargets {
    solid_ids: BTreeSet<u64>,
    shell_to_solid: BTreeMap<u64, u64>,
}

impl LocalRecoveryTargets {
    fn from_solids(
        solid_ids: &BTreeSet<u64>,
        entities: &(impl EntityRecords + ?Sized),
        index: &HashMap<u64, usize>,
    ) -> Result<Self> {
        let mut shell_to_solid = BTreeMap::new();
        for &solid_id in solid_ids {
            let Some(shell_id) = crate::brep::manifold_shell(solid_id, entities, index) else {
                continue;
            };
            if let Some(previous) = shell_to_solid.insert(shell_id, solid_id)
                && previous != solid_id
            {
                bail!(
                    "local recovery shell #{shell_id} belongs to both solid #{previous} and #{solid_id}"
                );
            }
        }
        Ok(Self {
            solid_ids: solid_ids.clone(),
            shell_to_solid,
        })
    }

    const fn is_empty(&self) -> bool { self.solid_ids.is_empty() }

    fn shell_ids(&self) -> HashSet<u64> { self.shell_to_solid.keys().copied().collect() }

    fn solid_for_shell(&self, shell_id: u64) -> Option<u64> {
        self.shell_to_solid.get(&shell_id).copied()
    }

    fn retain_unrecovered(&mut self, recovered: &BTreeMap<u64, CadFragment>) {
        self.solid_ids
            .retain(|solid_id| !recovered.contains_key(solid_id));
        self.shell_to_solid
            .retain(|_, solid_id| self.solid_ids.contains(solid_id));
    }
}

#[derive(Debug, Clone)]
enum LocalReductionStep {
    BoundaryFeature(RecoveredBoundaryFeatureFamily),
}

/// Parser-only semantic replay journal. The corresponding entity overlay is
/// edited transactionally before replay is recorded; the authored DATA section
/// remains immutable.
#[derive(Debug, Default)]
struct ParserPeelJournal {
    replay: BTreeMap<u64, Vec<LocalReductionStep>>,
}

impl ParserPeelJournal {
    fn commit(
        &mut self,
        steps: Vec<(u64, LocalReductionStep)>,
        plan: &BoundaryFeaturePeelPlan,
        current: &mut (impl EntityRecords + std::ops::IndexMut<usize> + ?Sized),
        index: &HashMap<u64, usize>,
    ) -> Result<bool> {
        if steps.is_empty() {
            return Ok(false);
        }
        if steps.len() != plan.stats.families || plan.stats.families == 0 {
            bail!(
                "parser peel journal has {} replay steps but {} proven families",
                steps.len(),
                plan.stats.families
            );
        }
        plan.require_progress()?;
        crate::planar_features::apply_boundary_feature_peel_plan(current, index, plan)?;
        for (solid_id, step) in steps {
            self.replay.entry(solid_id).or_default().push(step);
        }
        Ok(true)
    }

    fn boundary_features(&self, solid_id: u64) -> Vec<RecoveredBoundaryFeatureFamily> {
        self.replay
            .get(&solid_id)
            .into_iter()
            .flatten()
            .map(|step| match step {
                LocalReductionStep::BoundaryFeature(feature) => feature.clone(),
            })
            .collect()
    }

    fn next_boundary_pass_index(&self) -> usize {
        self.replay
            .values()
            .flatten()
            .map(|step| match step {
                LocalReductionStep::BoundaryFeature(feature) => feature.pass_index,
            })
            .max()
            .map_or(0, |last| last + 1)
    }
}

#[derive(Debug)]
struct PreparedBoundaryReduction {
    steps: Vec<(u64, LocalReductionStep)>,
    family_indices: Vec<usize>,
}

/// Stronger evidence takes precedence over structural ranking. Original
/// proof is never reported for a metadata-reconciled source.
#[derive(Debug, Clone, PartialEq, Eq)]
enum BoundaryVerification {
    Structural,
    Reconciled(Vec<crate::boundary_proof::StripFaceSenseRepair>),
    Original,
}

impl BoundaryVerification {
    const fn rank(&self) -> u8 {
        match self {
            Self::Structural => 0,
            Self::Reconciled(_) => 1,
            Self::Original => 2,
        }
    }

    const fn is_certified(&self) -> bool { !matches!(self, Self::Structural) }
}

#[derive(Debug)]
struct SelectedWholeSolid {
    fragment: CadFragment,
    complexity: u64,
    /// This candidate passed the independent, oriented source-boundary check,
    /// not only a source-topology pattern recognizer.
    boundary_verification: BoundaryVerification,
}

impl SelectedWholeSolid {
    /// Share loft definitions only after re-certifying the complete source solid.
    /// A failed optional compaction cannot invalidate the already proven history.
    fn compact_certified_lofts<K: CadKernel>(
        &mut self,
        proof: &SourceRecovery<'_, K>,
        tolerance_mm: f64,
    ) {
        if !self.boundary_verification.is_certified() {
            return;
        }
        let Some(model) = loft_reuse::candidate(&self.fragment.model, tolerance_mm) else {
            return;
        };
        let root = self.fragment.root;
        let Ok(cost) = model.complexity_score(root) else {
            return;
        };
        if cost < self.complexity && proof.proves(&model, root, None).unwrap_or(false) {
            self.fragment.model = model;
            self.complexity = cost;
        }
    }
}

#[derive(Debug)]
struct WholeSolidRecoveryState {
    source_solids: BTreeSet<SourceEntity>,
    selected: BTreeMap<SourceEntity, SelectedWholeSolid>,
    revision: u64,
}

impl WholeSolidRecoveryState {
    fn source_boundary_verified_solids(&self) -> Vec<SourceEntity> {
        self.selected
            .iter()
            .filter_map(|(&source, selected)| {
                matches!(
                    selected.boundary_verification,
                    BoundaryVerification::Original
                )
                .then_some(source)
            })
            .collect()
    }

    fn source_orientation_reconciled_solids(&self) -> Vec<SourceOrientationReconciliation> {
        self.selected
            .iter()
            .filter_map(|(&source, selected)| {
                let BoundaryVerification::Reconciled(repairs) = &selected.boundary_verification
                else {
                    return None;
                };
                Some(SourceOrientationReconciliation {
                    source,
                    repairs: repairs.clone(),
                })
            })
            .collect()
    }

    fn new(body_scan: &[SourceSolidSummary]) -> Self {
        Self {
            source_solids: body_scan.iter().map(|solid| solid.source).collect(),
            selected: BTreeMap::new(),
            revision: 0,
        }
    }

    fn add_candidates<I>(&mut self, candidates: I) -> Result<usize>
    where I: IntoIterator<Item = SourceCadFragment> {
        self.add_candidates_with_proof(candidates, &BoundaryVerification::Structural)
    }

    fn add_candidates_with_proof<I>(
        &mut self,
        candidates: I,
        boundary_verification: &BoundaryVerification,
    ) -> Result<usize>
    where
        I: IntoIterator<Item = SourceCadFragment>,
    {
        let mut changes = 0;
        for candidate in candidates {
            let SourceCadFragment {
                source_solid: source,
                fragment,
            } = candidate;
            let local_solid_id = source_solid_id(&fragment.source);
            if local_solid_id != source.id {
                bail!(
                    "recovered CAD fragment for DATA section {} solid #{} carries local solid #{local_solid_id}",
                    source.data_section,
                    source.id,
                );
            }
            if !self.source_solids.contains(&source) {
                bail!(
                    "recovered CAD fragment refers to missing source solid {:?} #{}",
                    source.data_section,
                    source.id
                );
            }
            let complexity = fragment.model.complexity_score(fragment.root)?;
            let replace = self.selected.get(&source).is_none_or(|existing| {
                if boundary_verification.rank() == existing.boundary_verification.rank() {
                    whole_solid_candidate_is_preferred(
                        &existing.fragment.source,
                        existing.complexity,
                        &fragment.source,
                        complexity,
                    )
                } else {
                    boundary_verification.rank() > existing.boundary_verification.rank()
                }
            });
            if replace {
                self.selected.insert(
                    source,
                    SelectedWholeSolid {
                        fragment,
                        complexity,
                        boundary_verification: boundary_verification.clone(),
                    },
                );
                self.revision += 1;
                changes += 1;
            }
        }
        Ok(changes)
    }

    fn has_constructive_fragment(&self, source: SourceEntity) -> bool {
        self.has_constructive_recovery(source, false)
    }

    fn constructively_unresolved_sources(&self) -> BTreeSet<SourceEntity> {
        self.source_solids
            .iter()
            .copied()
            .filter(|&source| !self.has_constructive_fragment(source))
            .collect()
    }

    #[cfg(test)]
    fn semantically_unrecovered_sources(&self) -> BTreeSet<SourceEntity> {
        self.source_solids
            .iter()
            .copied()
            .filter(|source| !self.selected.contains_key(source))
            .collect()
    }

    fn selected_fragments(&self) -> BTreeMap<SourceEntity, &CadFragment> {
        self.selected
            .iter()
            .map(|(&source, selected)| (source, &selected.fragment))
            .collect()
    }
}

#[derive(Debug)]
struct CompleteIrBuildState {
    surface_signature_summaries: Vec<SurfaceSignatureSummary>,
    instance_pattern_diagnostics: Vec<SourceInstancePattern>,
    body_scan: Vec<SourceSolidSummary>,
    recovery: WholeSolidRecoveryState,
    direct_candidates: BTreeMap<SourceEntity, Vec<CadFragment>>,
}

impl CompleteIrBuildState {
    fn finish(
        self,
        schema: &'static str,
        kernel_recovery_failures: Vec<KernelRecoveryFailure>,
        kernel_source_load: Option<KernelSourceLoadEvidence>,
    ) -> CompleteIr {
        let selected = self.recovery.selected_fragments();
        let recovered_ids = selected.keys().copied().collect::<BTreeSet<_>>();
        let unrecovered_solids = self
            .body_scan
            .iter()
            .filter(|solid| !recovered_ids.contains(&solid.source))
            .cloned()
            .collect::<Vec<_>>();
        let constructively_recovered_solid_count = selected
            .values()
            .filter(|fragment| is_constructive_source(&fragment.source))
            .count();

        CompleteIr {
            schema,
            surface_signature_summaries: self.surface_signature_summaries,
            instance_pattern_diagnostics: self.instance_pattern_diagnostics,
            solid_extrusions: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::SolidExtrusion { .. })
            }),
            solid_lofts: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::SolidLoft { .. })
            }),
            solid_revolutions: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::SolidRevolution { .. })
            }),
            radial_slot_revolutions: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::RadialSlotRevolution { .. })
            }),
            solid_sweeps: selected_category(&selected, |source| {
                matches!(
                    source,
                    CadFragmentSource::SolidSweep { .. }
                        | CadFragmentSource::RevolvedRoundTail { .. }
                )
            }),
            periodic_chains: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::PeriodicChain { .. })
            }),
            boundary_feature_composites: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::BoundaryFeatureComposite { .. })
            }),
            edge_treatment_composites: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::EdgeTreatmentComposite { .. })
            }),
            screw_groove_composites: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::ScrewGrooveComposite { .. })
            }),
            same_domain_normalized_solids: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::SameDomainNormalized { .. })
            }),
            native_constructive_solids: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::NativeConstructive { .. })
            }),
            clipped_coaxial_solids: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::ClippedCoaxialExtrusion { .. })
            }),
            formed_sheet_patch_solids: selected_category(&selected, |source| {
                matches!(source, CadFragmentSource::FormedSheetPatchUnion { .. })
            }),
            extrusion_core_unions: selected_category(&selected, |source| {
                matches!(
                    source,
                    CadFragmentSource::ExtrusionCoreUnion { .. }
                        | CadFragmentSource::SectionalExtrusionUnion { .. }
                        | CadFragmentSource::SectionalExtrusionTransitions { .. }
                        | CadFragmentSource::SectionalLoftUnion { .. }
                        | CadFragmentSource::FormedSheetExtrusionUnion { .. }
                        | CadFragmentSource::SourceCapExtrusionUnion { .. }
                        | CadFragmentSource::SignedCapAssembly { .. }
                        | CadFragmentSource::ExtrusionCoreRuledEnds { .. }
                        | CadFragmentSource::CapExtrusionRuledEnds { .. }
                )
            }),
            kernel_recovery_failures,
            kernel_source_load,
            unrecovered_solid_count: unrecovered_solids.len(),
            body_count: self.body_scan.len(),
            source_boundary_verified_solids: self.recovery.source_boundary_verified_solids(),
            source_orientation_reconciled_solids: self
                .recovery
                .source_orientation_reconciled_solids(),
            constructively_recovered_solid_count,
            semantically_recovered_solid_count: selected.len(),
            body_scan: BodyScanSummary {
                solids: self.body_scan,
            },
            unrecovered_solids,
        }
    }
}

type WholeSolidCandidateProvider = for<'a> fn(
    &[RecoverySection<'a>],
    &BTreeMap<usize, BodyReusePlan>,
    &BTreeSet<SourceEntity>,
    ReducedBrepMutationMode,
) -> Result<Vec<SourceCadFragment>>;

const WHOLE_SOLID_CANDIDATE_PROVIDERS: [WholeSolidCandidateProvider; 2] = [
    recover_boundary_feature_candidates,
    recover_reduced_brep_candidates,
];

/// Build the compact complete semantic IR for a normalized STEP exchange.
///
/// This report deliberately separates compact canonical IR from source diagnostics.
/// Every recovered manifold solid is represented by the cheapest proven whole-solid
/// semantic fragment. Bodies without a proven constructive representation are listed
/// explicitly in `unrecovered_solids` and never enter `cad_ir`. Instance-pattern
/// evidence remains diagnostic until its repeated child can be linked to proven CAD IR.
///
/// # Errors
/// Returns an error if STEP parsing fails or a detector's proven result cannot be converted into valid CAD IR.
pub fn recover_complete_ir_bytes(input: &[u8]) -> Result<CompleteIr> {
    let session = crate::AnalysisSession::from_bytes(input)?;
    session.complete_ir()
}

/// Build Complete IR and opportunistically recover otherwise-unrecovered solids
/// through a supplied CAD kernel plus the independent analytic boundary proof.
///
/// The parser-only [`recover_complete_ir_bytes`] path reports schema v10 and never
/// invokes a CAD backend. This explicit kernel-backed path reports its versioned schema,
/// includes parser-neutral source-load evidence,
/// records admitted kernel-owned topology-normalized composites and extrusion-core unions separately, and leaves any unsupported
/// or unproven body in `unrecovered_solids`. Backend failures are diagnostic per
/// solid rather than aborting the rest of the report.
///
/// # Errors
/// Returns an error if STEP parsing/Complete IR construction fails or if the selected kernel cannot inspect the original STEP source.
/// Independently certify each source-derived constructive candidate against
/// the original closed, oriented analytic STEP boundary. Parser recognition is
/// a proposal, not proof of occupied material; rejected candidates do not
/// prevent another valid representation of the same source solid from winning.
fn recover_verified_direct_constructive_fragment<K: CadKernel>(
    proof: &SourceRecovery<'_, K>,
    candidates: Vec<CadFragment>,
    ceiling: Option<u64>,
) -> Result<Option<CadFragment>> {
    let mut candidates = candidates
        .into_iter()
        .map(|fragment| Ok((fragment.model.complexity_score(fragment.root)?, fragment)))
        .collect::<Result<Vec<_>>>()?;
    candidates.sort_by_key(|(complexity, _)| *complexity);
    for (cost, fragment) in candidates {
        if ceiling.is_some_and(|limit| cost >= limit) {
            break;
        }
        if proof
            .proves(&fragment.model, fragment.root, None)
            .unwrap_or(false)
        {
            return Ok(Some(fragment));
        }
    }
    Ok(None)
}

/// Recover the full source document using native kernel ownership, then
/// independently certify executable constructive candidates against STEP geometry
/// when the kernel supports exporting evaluated shapes.
///
/// # Errors
/// Returns an error if source STEP parsing, native inspection, candidate
/// construction, or kernel-backed recovery cannot be initialized. Individual
/// candidate failures remain attached to the returned recovery report.
pub fn recover_complete_ir_with_kernel_bytes<
    K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor,
>(
    input: &[u8],
    kernel: &K,
) -> Result<CompleteIr> {
    let exchange = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
    let document = kernel.resolve_source_exchange(exchange)?;
    recover_complete_ir_with_kernel_document(&document, kernel, SourceScope::Document)
}

/// Recover from a previously resolved physical STEP document.
///
/// Reuses typed tables and cached native solid imports. Explicit solid selections
/// omit unrelated body proposals, imports, proofs, and assembly pattern diagnostics.
///
/// # Errors
/// Returns the same recovery errors as [`recover_complete_ir_with_kernel_bytes`].
pub fn recover_complete_ir_with_kernel_document<
    K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor,
>(
    document: &K::Document,
    kernel: &K,
    scope: SourceScope<'_>,
) -> Result<CompleteIr> {
    let exchange = document.as_ref();
    // Borrow evidence on demand. A selected body never initializes unrelated
    // DATA-section indexes or units just because the exchange has them.
    let section_evidence = |section| {
        let (index, units) = kernel
            .section_evidence(document, section)
            .ok_or_else(|| anyhow::anyhow!("missing source evidence for DATA section {section}"))?;
        Ok(SectionEvidence {
            index,
            units,
            surface_signatures: None,
        })
    };
    let (mut build, reuse_plans) = recover_complete_ir_build_state_with_reuse(
        exchange,
        ReducedBrepMutationMode::KernelOwned,
        Some(&section_evidence),
        scope,
    )?;
    let source_load = kernel.inspect_source_document(document, scope)?;
    let mut failures = Vec::new();
    // Process representatives before their dependents, while retaining every
    // authored identity in the recovery report.
    let reuse_for =
        |source: SourceEntity| reuse_plans.get(&source.data_section)?.reuse_for(source.id);
    let mut ordered_sources = build
        .recovery
        .source_solids
        .iter()
        .copied()
        .collect::<Vec<_>>();
    ordered_sources.sort_by_key(|source| {
        (
            source.data_section,
            reuse_for(*source).map_or(source.id, |reuse| reuse.representative),
            source.id,
            source.ordinal,
        )
    });
    let timing = std::env::var_os("STEP_REDOX_RECOVERY_TIMING").is_some();
    for source in ordered_sources {
        let started = timing.then(std::time::Instant::now);
        if timing {
            eprintln!(
                "recovery-body-start section={} solid={} representative={}",
                source.data_section,
                source.id,
                reuse_for(source).map_or(source.id, |reuse| reuse.representative)
            );
        }
        let (body_failures, reused) = recover_native_body(
            &mut build,
            &source_load,
            document,
            kernel,
            source,
            reuse_for(source),
        )?;
        failures.extend(body_failures);
        if let Some(started) = started {
            eprintln!(
                "recovery-body section={} solid={} representative={} reused={} ms={}",
                source.data_section,
                source.id,
                reuse_for(source).map_or(source.id, |reuse| reuse.representative),
                reused,
                started.elapsed().as_millis(),
            );
        }
    }
    Ok(build.finish(KERNEL_COMPLETE_IR_SCHEMA, failures, Some(source_load)))
}

/// Recover one placed source, retaining independent source proof and diagnostics.
/// A reused history is admitted only after this occurrence's boundary check succeeds.
fn recover_native_body<K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor>(
    build: &mut CompleteIrBuildState,
    source_load: &KernelSourceLoadEvidence,
    document: &K::Document,
    kernel: &K,
    source: SourceEntity,
    reuse: Option<&BodyReuse>,
) -> Result<(Vec<KernelRecoveryFailure>, bool)> {
    let entities = &document.as_ref().data[source.data_section].entities;
    let (index, units) = kernel
        .section_evidence(document, source.data_section)
        .context("missing indexed native recovery section")?;
    let source_accuracy_mm = crate::source_accuracy::recovery_tolerance_for_units(units, source.id);
    let export = kernel.supports_step_export();
    let source_kernel = kernel.for_source_recovery(source_accuracy_mm);
    let kernel = &source_kernel;
    // Keep source proof local to this body; no assembly-wide retention of
    // spline signatures or source-specific metadata reconciliations.
    let proof = if export {
        SourceRecovery::from_units(source.id, entities, index, kernel, units).or_else(|| {
            let space = units.model_space(source.id).ok()?;
            SourceRecovery::reconcile_strip_senses(
                source.id,
                entities,
                index,
                kernel,
                source_accuracy_mm,
                space,
            )
        })
    } else {
        None
    };
    let candidates = if let Some(reuse) = reuse {
        let section = RecoverySection {
            data_section: source.data_section,
            entities,
            index: Cow::Borrowed(index),
        };
        if let Some(proof) = &proof
            && let Some(representative) = section.source_entity(reuse.representative)
            && source_load
                .solids
                .iter()
                .any(|entry| entry.source == source && entry.failure.is_none())
            && build
                .recovery
                .try_reuse_certified(source, representative, reuse, proof)
        {
            return Ok((Vec::new(), true));
        }
        // No representative success, unavailable provenance, or a failed
        // placed-boundary check: retain the complete original per-body path.
        let candidates = section_direct_candidates(&section, units, &[source.id])?;
        build.recovery.add_candidates(candidates.iter().cloned())?;
        candidates
            .into_iter()
            .filter_map(|candidate| {
                is_constructive_source(&candidate.fragment.source).then_some(candidate.fragment)
            })
            .collect()
    } else {
        build.direct_candidates.remove(&source).unwrap_or_default()
    };
    let mut failures = Vec::new();
    // Direct authored features have canonical priority on an equal score.
    // Certify them before deciding whether native inverse recovery is necessary.
    if let Some(proof) = &proof {
        let candidate = recover_verified_direct_constructive_fragment(
            proof,
            candidates,
            build.recovery.certified_ceiling(source),
        )
        .map(|candidate| {
            candidate.map(|fragment| KernelRecoveryCandidate::certified(fragment, proof))
        });
        failures.extend(build.recovery.admit_kernel_candidate(source, candidate));
    }
    failures.extend(recover_native_histories(
        &mut build.recovery,
        &native_peels::ReplayTarget {
            source,
            proof: proof.as_ref(),
            mode: ReplayMode::General,
        },
        source_load,
        document,
        kernel,
        index,
    ));
    if let Some(proof) = proof {
        let candidate =
            recover_proven_material_fragment(&proof, build.recovery.certified_ceiling(source)).map(
                |candidate| {
                    candidate.map(|fragment| KernelRecoveryCandidate::certified(fragment, &proof))
                },
            );
        failures.extend(build.recovery.admit_kernel_candidate(source, candidate));
        if let Some(selected) = build.recovery.selected.get_mut(&source) {
            selected.compact_certified_lofts(&proof, source_accuracy_mm);
        }
    }
    Ok((failures, false))
}

/// Prefer independently proven native histories before general solver replay.
fn recover_native_histories<K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor>(
    recovery: &mut WholeSolidRecoveryState,
    initial: &native_peels::ReplayTarget<'_, '_, K>,
    source_load: &KernelSourceLoadEvidence,
    document: &K::Document,
    kernel: &K,
    index: &HashMap<u64, usize>,
) -> Vec<KernelRecoveryFailure> {
    let source = initial.source;
    let mut failures = Vec::new();
    let authored = OnceCell::new();
    let modes = if initial.proof.is_some() && kernel.supports_analytic_replay() {
        &[ReplayMode::AnalyticOnly, ReplayMode::General][..]
    } else {
        &[ReplayMode::General][..]
    };
    for &mode in modes {
        if recovery.has_constructive_recovery(source, initial.proof.is_some()) {
            break;
        }
        let target = native_peels::ReplayTarget {
            source,
            proof: initial.proof,
            mode,
        };
        let candidate = recover_kernel_screw_fragment(&target, source_load, document, kernel);
        failures.extend(recovery.admit_replay_candidate(source, candidate, mode));
        if recovery.has_constructive_recovery(source, initial.proof.is_some()) {
            break;
        }
        let candidate =
            recover_kernel_boundary_feature_fragment(&target, source_load, document, kernel, index);
        failures.extend(recovery.admit_replay_candidate(source, candidate, mode));
        if !recovery.has_constructive_recovery(source, initial.proof.is_some()) {
            let candidate = recover_kernel_topology_normalized_fragment(
                document,
                &target,
                source_load,
                kernel,
                &authored,
            );
            failures.extend(recovery.admit_replay_candidate(source, candidate, mode));
        }
    }
    failures
}

/// Restore independently certified screw stock on the authoritative native
/// solid. A screw composite can only enter the report after replay matches
/// the complete original boundary, not just its groove or healed host.
fn recover_kernel_screw_fragment<K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor>(
    target: &native_peels::ReplayTarget<'_, '_, K>,
    source_load: &KernelSourceLoadEvidence,
    document: &K::Document,
    kernel: &K,
) -> Result<Option<KernelRecoveryCandidate>> {
    let Some(proof) = target.proof else {
        return Ok(None);
    };
    let source = target.source;
    let Some(load) = source_load.solids.iter().find(|item| item.source == source) else {
        return Ok(None);
    };
    if load.failure.is_some() {
        return Ok(None);
    }
    let Some(provenance) = load.topology_provenance.as_ref() else {
        return Ok(None);
    };
    let mut grooves = Vec::new();
    let mut patches = Vec::new();
    for groove in proof.screw_grooves() {
        if groove
            .certify_local_trim(document.as_ref(), source)
            .is_err()
        {
            continue;
        }
        patches.push(groove.restoration_patch(document.as_ref(), source, provenance)?);
        grooves.push(groove);
    }
    if grooves.is_empty() {
        return Ok(None);
    }
    let mut edited = kernel.edit_source_topology(document, source, &patches)?;
    kernel.normalize_edited_source(&mut edited)?;
    let mut journal = native_peels::Journal::default();
    journal.screw(grooves);
    let Some(fragment) = journal.finish(
        kernel,
        &mut edited,
        target,
        native_peels::NextPeel::Treatment,
        None,
    )?
    else {
        return Ok(None);
    };
    Ok(Some(KernelRecoveryCandidate::certified(fragment, proof)))
}

/// Peel fully proven boundary-feature leaves on kernel-owned topology. The parser
/// constructs tool/selection evidence, never a mutable recovery shape.
fn recover_kernel_boundary_feature_fragment<
    K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor,
>(
    target: &native_peels::ReplayTarget<'_, '_, K>,
    source_load: &KernelSourceLoadEvidence,
    source_document: &K::Document,
    kernel: &K,
    index: &HashMap<u64, usize>,
) -> Result<Option<KernelRecoveryCandidate>> {
    let source = target.source;
    let Some(load) = source_load.solids.iter().find(|item| item.source == source) else {
        return Ok(None);
    };
    if load.failure.is_some() {
        return Ok(None);
    }
    let Some(provenance) = load.topology_provenance.as_ref() else {
        return Ok(None);
    };
    let source_exchange = source_document.as_ref();
    let section = source_exchange
        .data
        .get(source.data_section)
        .ok_or_else(|| anyhow::anyhow!("kernel peel lost its source DATA section"))?;
    let mut projected_entities = EntityOverlay::new(&section.entities);
    // Only shell membership and host FACE_BOUND references are ever changed
    // in this semantic projection; the original entity index stays valid.
    let original_outer_faces =
        crate::brep::solid_face_ids(source.id, &projected_entities, index)
            .ok_or_else(|| anyhow::anyhow!("source solid has no readable outer-shell faces"))?;
    let mut edited = None::<K::EditedSource>;
    let mut replay = Vec::<RecoveredBoundaryFeatureFamily>::new();

    for pass in 0.. {
        let Some(native_pass) = prepare_native_boundary_pass(
            source,
            &projected_entities,
            index,
            provenance,
            pass,
            kernel,
        )?
        else {
            break;
        };
        let NativeBoundaryPass {
            patch,
            plan,
            families,
        } = native_pass;
        plan.require_progress()?;
        // The native geometry transaction commits first. Then update only
        // shell membership and FACE_BOUND references in the disposable source
        // projection. Its preflight is atomic, and we never clone/reimport a
        // second geometric source at any pass.
        if let Some(existing) = &mut edited {
            kernel.apply_edited_source_patches(existing, &[patch])?;
        } else {
            edited = Some(kernel.edit_source_topology(source_document, source, &[patch])?);
        }
        crate::planar_features::apply_boundary_feature_peel_plan(
            &mut projected_entities,
            index,
            &plan,
        )?;
        let current = edited
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("kernel peel dropped its edited source"))?;
        validate_native_peel_projection(
            source,
            &original_outer_faces,
            &projected_entities,
            index,
            provenance,
            load.boundaries.len(),
            &kernel.inspect_edited_source(current)?,
        )?;

        // Advance semantic replay only after the authoritative native
        // transaction has passed the source-identity consistency check.
        replay.extend(families.into_iter().map(|mut feature| {
            feature.original_source_ids = pass == 0;
            feature
        }));
    }
    let Some(edited) = edited else {
        return Ok(None);
    };
    finish_native_boundary_feature_replay(kernel, target, edited, replay)
}

struct NativeBoundaryPass {
    patch: crate::kernel_topology::KernelTopologyPatch,
    plan: BoundaryFeaturePeelPlan,
    families: Vec<RecoveredBoundaryFeatureFamily>,
}

fn prepare_native_boundary_pass<K: CadKernel>(
    source: SourceEntity,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    provenance: &KernelTopologyProvenance,
    pass_index: usize,
    kernel: &K,
) -> Result<Option<NativeBoundaryPass>> {
    // A planar feature always requires a host with multiple authored face
    // bounds. Prove the topological negative before scanning any unrelated
    // representation or constructing a full section unit map.
    if !crate::planar_features::may_have_boundary_feature_host(source.id, entities, index) {
        if std::env::var_os("STEP_REDOX_RECOVERY_TIMING").is_some() {
            eprintln!(
                "recovery-boundary-host-skip section={} solid={}",
                source.data_section, source.id
            );
        }
        return Ok(None);
    }
    let targets = LocalRecoveryTargets::from_solids(&BTreeSet::from([source.id]), entities, index)?;
    if targets.is_empty() {
        return Ok(None);
    }
    let shells = targets.shell_ids();
    let report = crate::planar_features::diagnose_boundary_features_for_shells_with_index(
        entities, index, &shells,
    );
    let selected = (0..report.families.len())
        .filter(|&i| {
            targets
                .solid_for_shell(report.families[i].shell_id)
                .is_some()
        })
        .collect::<Vec<_>>();
    if selected.is_empty() {
        return Ok(None);
    }
    let prepared = prepare_boundary_feature_reduction_with_verifier(
        entities,
        index,
        &targets,
        &report,
        &selected,
        pass_index,
        Some(&|entities, index, a, s| {
            feature_overlap::qualify_pair(kernel, entities, index, a, s).unwrap_or_default()
        }),
    )?;
    if prepared.family_indices.is_empty() {
        return Ok(None);
    }
    let (patch, plan) = plan_source_boundary_feature_peel_from_entities(
        source,
        entities,
        index,
        &report,
        &prepared.family_indices,
        provenance,
    )?;
    let families = prepared
        .steps
        .into_iter()
        .map(|(_, LocalReductionStep::BoundaryFeature(feature))| feature)
        .collect();
    Ok(Some(NativeBoundaryPass {
        patch,
        plan,
        families,
    }))
}

/// Ensure projected shell membership exactly matches the retained native
/// `StableIds` after every peel; a semantic-view drift must never be replayed.
fn validate_native_peel_projection(
    source: SourceEntity,
    original_outer_faces: &[u64],
    projected_entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    provenance: &KernelTopologyProvenance,
    boundary_shells: usize,
    native: &crate::kernel_topology::KernelEditedSourceEvidence,
) -> Result<()> {
    let projected_outer_faces =
        crate::brep::solid_face_ids(source.id, projected_entities, index)
            .ok_or_else(|| anyhow::anyhow!("projected source shell is not readable"))?;
    let native_face_ids = |faces: &[u64]| -> Result<BTreeSet<_>> {
        faces
            .iter()
            .map(|&face| {
                provenance
                    .face_for_source_id(source.data_section, face)
                    .ok_or_else(|| {
                        anyhow::anyhow!("source face #{face} has no original native identity")
                    })
            })
            .collect()
    };
    let original_outer_ids = native_face_ids(original_outer_faces)?;
    let projected_outer_ids = native_face_ids(&projected_outer_faces)?;
    if !projected_outer_ids.is_subset(&original_outer_ids) {
        bail!("kernel peel projection introduced source faces not in the original outer shell");
    }
    // Outer-shell faces removed by feature peeling disappear from the native
    // shape. Face identities from every other boundary shell (including voids)
    // must survive unchanged; they are not in the editable source projection.
    let removed_ids = original_outer_ids
        .difference(&projected_outer_ids)
        .copied()
        .collect::<BTreeSet<_>>();
    let expected_ids = provenance
        .faces
        .iter()
        .map(|face| face.topology_id)
        .filter(|id| !removed_ids.contains(id))
        .collect::<BTreeSet<_>>();
    let retained_ids = native
        .retained_source_topology
        .faces
        .iter()
        .map(|face| face.topology_id)
        .collect::<BTreeSet<_>>();
    if native.source != source
        || native.boundary_shells != boundary_shells
        || native.faces != expected_ids.len()
        || expected_ids != retained_ids
    {
        bail!(
            "kernel peel diverged from source face membership: projected_outer={} native_faces={} expected_retained={} actual_retained={}",
            projected_outer_faces.len(),
            native.faces,
            expected_ids.len(),
            retained_ids.len()
        );
    }
    Ok(())
}

fn finish_native_boundary_feature_replay<
    K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor,
>(
    kernel: &K,
    target: &native_peels::ReplayTarget<'_, '_, K>,
    mut edited: K::EditedSource,
    replay: Vec<RecoveredBoundaryFeatureFamily>,
) -> Result<Option<KernelRecoveryCandidate>> {
    let mut journal = native_peels::Journal::default();
    journal.boundary(replay);
    let Some(fragment) = journal.finish(
        kernel,
        &mut edited,
        target,
        native_peels::NextPeel::Treatment,
        None,
    )?
    else {
        return Ok(None);
    };
    // The journal has already qualified the complete replay against the
    // original supported boundary, before choosing a host representation.
    Ok(Some(match target.proof {
        Some(proof) => KernelRecoveryCandidate::certified(fragment, proof),
        None => KernelRecoveryCandidate::structural(fragment),
    }))
}

fn recover_kernel_topology_normalized_fragment<
    'a,
    K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor,
>(
    document: &K::Document,
    target: &native_peels::ReplayTarget<'a, '_, K>,
    source_load: &KernelSourceLoadEvidence,
    kernel: &K,
    shared: &OnceCell<Option<treatment_layers::AuthoredAnalysis<'a>>>,
) -> Result<Option<KernelRecoveryCandidate>> {
    use treatment_layers::TreatmentPolicy::{All, PreserveSheetBends};
    // A source proof and treatment discovery consume exactly the same
    // immutable authored reduced solid, with the same physical accuracy.
    let authored = shared
        .get_or_init(|| {
            let reduced = target.proof.map_or_else(
                || {
                    crate::kernel_topology::source_reduced_document(kernel, document, target.source)
                        .ok()
                        .map(Cow::Owned)
                },
                |proof| proof.reduced_solid().map(Cow::Borrowed),
            );
            reduced.map(treatment_layers::AuthoredAnalysis::new)
        })
        .as_ref();
    let ordinary = recover_kernel_topology_normalized_fragment_with_policy(
        document,
        target,
        source_load,
        kernel,
        authored,
        All,
    );
    // A bend and a fillet can share the same local surface geometry. Do not
    // remove the ordinary treatment history from the search: a formed-sheet
    // history is a distinct, proof-qualified alternative.
    if target.proof.is_none() || matches!(&ordinary, Ok(Some(_))) {
        return ordinary;
    }
    let has_bends = authored.map_or_else(
        || {
            let native = || {
                let edited = kernel.edit_source_topology(document, target.source, &[])?;
                let solid = kernel.edited_source_reduced_brep(&edited)?;
                Ok::<_, anyhow::Error>(!crate::formed_sheet::retained_bend_faces(&solid).is_empty())
            };
            native().unwrap_or(false)
        },
        |analysis| !analysis.bend_faces().is_empty(),
    );
    if !has_bends {
        return ordinary;
    }
    match recover_kernel_topology_normalized_fragment_with_policy(
        document,
        target,
        source_load,
        kernel,
        authored,
        PreserveSheetBends,
    ) {
        Ok(Some(candidate)) => Ok(Some(candidate)),
        Ok(None) => ordinary,
        Err(sheet_error) => match ordinary {
            Err(ordinary_error) => Err(sheet_error.context(format!(
                "ordinary treatment history also failed: {ordinary_error:#}"
            ))),
            Ok(None) => Err(sheet_error),
            Ok(Some(candidate)) => Ok(Some(candidate)),
        },
    }
}

fn recover_kernel_topology_normalized_fragment_with_policy<
    K: CadKernel + SourceStepLoadInspector + SourceTopologyEditor,
>(
    document: &K::Document,
    target: &native_peels::ReplayTarget<'_, '_, K>,
    source_load: &KernelSourceLoadEvidence,
    kernel: &K,
    authored: Option<&treatment_layers::AuthoredAnalysis<'_>>,
    policy: treatment_layers::TreatmentPolicy,
) -> Result<Option<KernelRecoveryCandidate>> {
    let source = target.source;
    let proof = target.proof;
    let Some(load) = source_load
        .solids
        .iter()
        .find(|solid| solid.source == source)
    else {
        return Ok(None);
    };
    if load.failure.is_some() {
        return Ok(None);
    }
    let Some(provenance) = load.topology_provenance.clone() else {
        return Ok(None);
    };

    let treatment_layers::PeelOutcome {
        mut edited,
        layers,
        stop,
    } = treatment_layers::peel_with_authored(
        kernel,
        document,
        source,
        &provenance,
        authored,
        policy,
    )
    .context("peel dependency-ordered native edge treatments")?;
    if kernel.inspect_edited_source(&edited)?.faces == 0 {
        return Ok(None);
    }
    let same_domain_merges = kernel
        .normalize_edited_source(&mut edited)
        .context("normalize native source faces after inverse treatments")?;
    let unchanged = layers.is_empty() && same_domain_merges == 0;
    // Even an unedited source can have a native constructive representation
    // that the parser-only path did not recognize (e.g. an exact U-directed
    // rational spline extrusion). Do not needlessly serialize that source or
    // mislabel direct recovery as a topology-normalization operation.
    if unchanged {
        let candidate = recover_unchanged_native_host(kernel, &edited, target)?;
        if candidate.is_none()
            && let Some(reason) = stop
        {
            bail!("inverse treatment fixed point: {reason}");
        }
        return Ok(candidate);
    }
    let mut journal = native_peels::Journal::with_treatment_policy(policy);
    journal.treatment(layers);
    let Some(mut fragment) = journal.finish(
        kernel,
        &mut edited,
        target,
        if same_domain_merges > 0 {
            native_peels::NextPeel::TreatmentThenBoundary
        } else {
            native_peels::NextPeel::Boundary
        },
        stop,
    )?
    else {
        return Ok(None);
    };
    let replayed_features = matches!(
        fragment.source,
        CadFragmentSource::EdgeTreatmentComposite { .. }
            | CadFragmentSource::BoundaryFeatureComposite { .. }
    );
    if !replayed_features {
        // The native host's face identities may be newly allocated by the
        // normalization. Keep the original solid identity, not its edited
        // face IDs. This changes provenance, not boundary qualification.
        fragment.source = CadFragmentSource::SameDomainNormalized {
            solid_id: source.id,
        };
    }
    // Journal::finish has qualified the complete replay against the original
    // boundary whenever that proof is available, even for an empty journal
    // following representation-only same-domain normalization.
    if let Some(proof) = proof {
        return Ok(Some(KernelRecoveryCandidate::certified(fragment, proof)));
    }
    if replayed_features && kernel.supports_step_export() {
        bail!("native edge-treatment replay lacks a supported source boundary proof");
    }
    Ok(Some(KernelRecoveryCandidate::structural(fragment)))
}

/// Recognize constructive hosts from the edited native B-rep, with no STEP
/// serialization. The same typed primitive collection serves direct STEP
/// recovery and native edits; a candidate is not an admission certificate.
#[cfg(test)]
pub(crate) fn recognize_native_edited_hosts<K: SourceTopologyEditor>(
    kernel: &K,
    edited: &K::EditedSource,
) -> Result<Vec<CadFragment>> {
    let reduced = kernel.edited_source_reduced_brep(edited)?;
    rank_constructive_candidates(recover_typed_solid_fragments(&reduced)?)
}

/// Try native primitive and material proposal families lazily, sharing one
/// immutable reduced B-rep per recognition pass. Boolean material proposals
/// require independent original-boundary evidence, never structural admission.
fn native_host_tiers<'a, K: SourceTopologyEditor>(
    kernel: &'a K,
    edited: &'a K::EditedSource,
    has_proof: bool,
) -> impl Iterator<Item = (bool, Result<Vec<CadFragment>>)> + 'a {
    type Proposer = fn(&crate::reduced_brep::ReducedSolid) -> Result<Vec<CadFragment>>;
    let tiers: [(bool, Proposer); 6] = [
        (true, |solid| {
            rank_constructive_candidates(recover_typed_solid_fragments(solid)?)
        }),
        (false, |solid| {
            Ok(crate::cad_recovery::sectional::propose(solid)?
                .into_iter()
                .map(|(_, fragment)| fragment)
                .collect())
        }),
        (false, crate::cad_recovery::clipped_coaxial::propose),
        (false, |solid| {
            crate::cad_recovery::multi_axis_sheet::proposals(solid).collect()
        }),
        (false, crate::cad_recovery::sheet_patch_assembly::propose),
        (false, |solid| {
            crate::cad_recovery::cap_cover::proposals(solid).collect()
        }),
    ];
    let mut reduced = None;
    tiers
        .into_iter()
        .take(if has_proof { tiers.len() } else { 1 })
        .map(move |(structural, propose)| {
            let result = (|| {
                let solid = match reduced {
                    Some(ref solid) => solid,
                    None => reduced.insert(kernel.edited_source_reduced_brep(edited)?),
                };
                propose(solid)
            })();
            (structural, result)
        })
}

/// Recover a native body even if no inverse edit was needed. Use the same
/// proposal tiers as feature replay and preserve authored face roles when
/// correspondence is unique.
fn recover_unchanged_native_host<K: CadKernel + SourceTopologyEditor>(
    kernel: &K,
    edited: &K::EditedSource,
    target: &native_peels::ReplayTarget<'_, '_, K>,
) -> Result<Option<KernelRecoveryCandidate>> {
    let retained = kernel
        .inspect_edited_source(edited)?
        .retained_source_topology;
    let authored = authored_native_face_ids(&retained, target.source.data_section);
    let mut structural = None;
    let mut evaluation_error = None;
    for (allow_structural, candidates) in native_host_tiers(kernel, edited, target.proof.is_some())
    {
        let hosts = match candidates {
            Ok(hosts) => hosts,
            Err(error) => {
                evaluation_error.get_or_insert(error);
                continue;
            }
        };
        for mut host in hosts {
            qualify_native_host_source(&mut host, &authored);
            let evaluated = match kernel.evaluate_replay(&host.model, host.root, None, target.mode)
            {
                Ok(evaluated) => evaluated,
                Err(error) => {
                    evaluation_error.get_or_insert(error);
                    continue;
                }
            };
            if !kernel.summarize(&evaluated).is_single_solid() {
                continue;
            }
            if let Some(proof) = target.proof {
                match proof.matches_evaluated_boundary(&evaluated) {
                    Ok(true) => return Ok(Some(KernelRecoveryCandidate::certified(host, proof))),
                    Ok(false) => {}
                    Err(error) => {
                        evaluation_error.get_or_insert(error);
                    }
                }
            }
            if allow_structural && target.mode == ReplayMode::General {
                structural.get_or_insert_with(|| KernelRecoveryCandidate::structural(host));
                if target.proof.is_none() {
                    return Ok(structural);
                }
            }
        }
    }
    if structural.is_none()
        && let Some(error) = evaluation_error
    {
        return Err(error);
    }
    Ok(structural)
}

/// Construct the bijective part of the retained source-face correspondence.
/// A split source face or merged native face has no unique inverse.
fn authored_native_face_ids(
    provenance: &KernelTopologyProvenance,
    data_section: usize,
) -> BTreeMap<u64, u64> {
    let mut by_native = BTreeMap::<u64, BTreeSet<u64>>::new();
    let mut by_authored = BTreeMap::<u64, BTreeSet<u64>>::new();
    for entry in &provenance.faces {
        let Some(source) = entry.shell_member.or(entry.source) else {
            continue;
        };
        if source.data_section != data_section {
            continue;
        }
        let native_id = entry.topology_id.raw();
        by_native.entry(native_id).or_default().insert(source.id);
        by_authored.entry(source.id).or_default().insert(native_id);
    }
    by_native
        .into_iter()
        .filter_map(|(native, sources)| {
            let &source = sources.first()?;
            (sources.len() == 1 && by_authored.get(&source)?.len() == 1).then_some((native, source))
        })
        .collect()
}

fn qualify_native_host_source(host: &mut CadFragment, authored_faces: &BTreeMap<u64, u64>) {
    // Primitive builders use their input topology IDs for node provenance as
    // well as face roles. Clear the mixed native entity provenance; only face
    // roles can currently be translated without losing identity information.
    host.model.provenance.clear();
    let mut translated = host.source.clone();
    if translate_native_face_roles(&mut translated, authored_faces).is_some() {
        host.source = translated;
    } else {
        let solid_id = source_solid_id(&host.source);
        host.source = CadFragmentSource::NativeConstructive {
            solid_id,
            native_source: Box::new(host.source.clone()),
        };
    }
}

fn translate_native_face_roles(
    source: &mut CadFragmentSource,
    authored: &BTreeMap<u64, u64>,
) -> Option<()> {
    let map = |ids: &mut [u64]| -> Option<()> {
        for id in ids {
            *id = *authored.get(id)?;
        }
        Some(())
    };
    match source {
        CadFragmentSource::SolidExtrusion {
            cap_face_ids,
            side_face_ids,
            ..
        } => {
            map(cap_face_ids)?;
            map(side_face_ids)?;
        }
        CadFragmentSource::SolidLoft {
            cap_face_groups,
            side_face_ids,
            ..
        } => {
            for group in cap_face_groups {
                map(group)?;
            }
            map(side_face_ids)?;
        }
        CadFragmentSource::SolidRevolution { face_ids, .. }
        | CadFragmentSource::SolidSweep { face_ids, .. }
        | CadFragmentSource::ClippedCoaxialExtrusion { face_ids, .. }
        | CadFragmentSource::SectionalLoftUnion { face_ids, .. }
        | CadFragmentSource::SectionalExtrusionUnion { face_ids, .. }
        | CadFragmentSource::SectionalExtrusionTransitions { face_ids, .. } => map(face_ids)?,
        CadFragmentSource::FormedSheetPatchUnion {
            face_ids,
            skin_face_pairs,
            ..
        } => {
            map(face_ids)?;
            for pair in skin_face_pairs {
                map(pair)?;
            }
        }
        CadFragmentSource::FormedSheetExtrusionUnion {
            face_ids,
            cap_face_ids,
            ..
        }
        | CadFragmentSource::SourceCapExtrusionUnion {
            face_ids,
            cap_face_ids,
            ..
        } => {
            map(face_ids)?;
            map(cap_face_ids)?;
        }
        CadFragmentSource::RadialSlotRevolution {
            base_face_ids,
            slot_face_ids,
            ..
        } => {
            map(base_face_ids)?;
            map(slot_face_ids)?;
        }
        CadFragmentSource::RevolvedRoundTail {
            head_face_ids,
            tail_face_ids,
            ..
        } => {
            map(head_face_ids)?;
            map(tail_face_ids)?;
        }
        _ => return None,
    }
    Some(())
}

fn rank_constructive_candidates(candidates: Vec<CadFragment>) -> Result<Vec<CadFragment>> {
    let mut ranked = candidates
        .into_iter()
        .map(|fragment| Ok((fragment.model.complexity_score(fragment.root)?, fragment)))
        .collect::<Result<Vec<_>>>()?;
    ranked.sort_by_key(|(cost, _)| *cost);
    Ok(ranked.into_iter().map(|(_, fragment)| fragment).collect())
}

fn recognize_single_healed_host<K: CadKernel>(
    healed: &Exchange,
    kernel: &K,
    acceptance: Option<&CandidateAcceptance<'_, K>>,
    mode: ReplayMode,
) -> Result<Option<CadFragment>> {
    let [section] = healed.data.as_slice() else {
        return Ok(None);
    };
    let index = step_p21::graph::build_index(&section.entities);
    let solid_ids = section
        .entities
        .iter()
        .filter_map(|entity| {
            let record = step_p21::graph::simple_record(entity)?;
            (record.name == "MANIFOLD_SOLID_BREP").then(|| step_p21::graph::entity_id(entity))
        })
        .collect::<Vec<_>>();
    let [solid_id] = solid_ids.as_slice() else {
        return Ok(None);
    };
    let candidates =
        recover_constructive_fragments_from_entities_with_index(&section.entities, &index)?;
    // Direct constructive candidates are tried in canonical complexity order,
    // not evaluated eagerly. A rejected candidate cannot suppress another
    // executable representation of the same host.
    let candidates = candidates
        .into_iter()
        .filter(|fragment| {
            source_solid_id(&fragment.source) == *solid_id
                && is_constructive_source(&fragment.source)
        })
        .collect();
    for fragment in rank_constructive_candidates(candidates)? {
        if acceptance.is_none_or(|accept| accept(&fragment.model, fragment.root, None)) {
            return Ok(Some(fragment));
        }
    }
    // Apply all independently certified material recognizers to this
    // immutable final native snapshot, not just the sectional family.
    let Some(proof) = SourceRecovery::from_physical(*solid_id, &section.entities, &index, kernel)
    else {
        return Ok(None);
    };
    let proof = if let Some(accept) = acceptance {
        proof.requiring(accept, mode)
    } else {
        proof
    };
    recover_proven_material_fragment(&proof, None)
}

#[cfg(test)]
fn kernel_replay_is_single_solid<K: CadKernel>(kernel: &K, fragment: &CadFragment) -> Result<bool> {
    let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
    Ok(kernel.summarize(&evaluated).is_single_solid())
}

/// Whole-solid evidence belongs to the individual candidate, not to the
/// provider: native topology recovery may prove a treatment composite with
/// an independent source-boundary comparison, or return a structural host.
struct KernelRecoveryCandidate {
    fragment: CadFragment,
    boundary_verification: BoundaryVerification,
}

impl KernelRecoveryCandidate {
    const fn structural(fragment: CadFragment) -> Self {
        Self {
            fragment,
            boundary_verification: BoundaryVerification::Structural,
        }
    }

    fn certified<K: CadKernel>(fragment: CadFragment, proof: &SourceRecovery<'_, K>) -> Self {
        let repairs = proof.strip_face_sense_repairs();
        let boundary_verification = if repairs.is_empty() {
            BoundaryVerification::Original
        } else {
            BoundaryVerification::Reconciled(repairs.to_vec())
        };
        Self {
            fragment,
            boundary_verification,
        }
    }
}

impl WholeSolidRecoveryState {
    /// Structural proposals may suppress further work only when independent
    /// source evidence is unavailable. Descriptive candidates never satisfy
    /// a constructive recovery search.
    fn has_constructive_recovery(&self, source: SourceEntity, require_certificate: bool) -> bool {
        self.selected.get(&source).is_some_and(|selected| {
            is_constructive_source(&selected.fragment.source)
                && (!require_certificate || selected.boundary_verification.is_certified())
        })
    }

    fn try_reuse_certified<K: CadKernel>(
        &mut self,
        source: SourceEntity,
        representative: SourceEntity,
        reuse: &BodyReuse,
        proof: &SourceRecovery<'_, K>,
    ) -> bool {
        let Some(selected) = self.selected.get(&representative) else {
            return false;
        };
        if !selected.boundary_verification.is_certified()
            || !is_constructive_source(&selected.fragment.source)
        {
            return false;
        }
        let Some(fragment) = occurrence_reuse::instantiate(&selected.fragment, reuse) else {
            return false;
        };
        if source_solid_id(&fragment.source) != source.id
            || !proof
                .proves(&fragment.model, fragment.root, None)
                .unwrap_or(false)
        {
            return false;
        }
        let local_complexity = selected.complexity;
        // Certification belongs to this occurrence's original boundary and
        // repair evidence. The representative's verification is not inherited.
        let candidate = KernelRecoveryCandidate::certified(fragment, proof);
        if self
            .admit_kernel_candidate(source, Ok(Some(candidate)))
            .is_some()
        {
            return false;
        }
        // Do not penalize the local constructive history for placing the part.
        self.selected.get_mut(&source).is_some_and(|selected| {
            selected.complexity = local_complexity;
            true
        })
    }

    fn certified_ceiling(&self, source: SourceEntity) -> Option<u64> {
        self.selected
            .get(&source)
            .filter(|selected| {
                selected.boundary_verification.is_certified()
                    && is_constructive_source(&selected.fragment.source)
            })
            .map(|selected| selected.complexity)
    }

    // Restricted replay is speculative: only independently certified
    // success may suppress the complete search. Structural candidates and
    // solver deferrals must still be handled by the general pass.
    fn admit_replay_candidate(
        &mut self,
        source: SourceEntity,
        candidate: Result<Option<KernelRecoveryCandidate>>,
        mode: ReplayMode,
    ) -> Option<KernelRecoveryFailure> {
        if mode == ReplayMode::General {
            return self.admit_kernel_candidate(source, candidate);
        }
        if let Ok(Some(candidate)) = candidate
            && candidate.boundary_verification.is_certified()
        {
            let _ = self.admit_kernel_candidate(source, Ok(Some(candidate)));
        }
        None
    }

    fn admit_kernel_candidate(
        &mut self,
        source: SourceEntity,
        candidate: Result<Option<KernelRecoveryCandidate>>,
    ) -> Option<KernelRecoveryFailure> {
        let result = match candidate {
            Ok(Some(KernelRecoveryCandidate {
                fragment,
                boundary_verification,
            })) if source_solid_id(&fragment.source) == source.id => self
                .add_candidates_with_proof(
                    [SourceCadFragment {
                        source_solid: source,
                        fragment,
                    }],
                    &boundary_verification,
                )
                .map(|_| ()),
            Ok(Some(KernelRecoveryCandidate { fragment, .. })) => Err(anyhow::anyhow!(
                "kernel recovery returned local solid #{} while recovering DATA section {:?} solid #{}",
                source_solid_id(&fragment.source),
                source.data_section,
                source.id
            )),
            Ok(None) => Ok(()),
            Err(error) => Err(error),
        };
        result.err().map(|error| KernelRecoveryFailure {
            source,
            error: format!("{error:#}"),
        })
    }
}

#[cfg(test)]
fn apply_kernel_recovery<F>(
    recovery: &mut WholeSolidRecoveryState,
    mut recover: F,
    all_sources: bool,
) -> Vec<KernelRecoveryFailure>
where
    F: FnMut(SourceEntity, Option<u64>) -> Result<Option<KernelRecoveryCandidate>>,
{
    let targets = if all_sources {
        recovery.source_solids.clone()
    } else {
        recovery.semantically_unrecovered_sources()
    };
    let mut failures = Vec::new();
    for source in targets {
        let candidate = recover(source, recovery.certified_ceiling(source));
        failures.extend(recovery.admit_kernel_candidate(source, candidate));
    }
    failures
}

/// Borrowed, per-DATA read-only evidence supplied by an `AnalysisSession`.
/// Never qualify signatures using a document-global raw entity ID.
pub(crate) struct SectionEvidence<'a> {
    pub index: &'a HashMap<u64, usize>,
    pub units: &'a SourceLengthUnits,
    pub surface_signatures: Option<&'a [SolidSurfaceSignature]>,
}

/// Borrow section-local evidence from the owning document without requiring
/// a second copy of either its records or the index.
pub(crate) fn recover_complete_ir_exchange_with_context<'a>(
    exchange: &'a Exchange,
    section_evidence: &dyn Fn(usize) -> Result<SectionEvidence<'a>>,
) -> Result<CompleteIr> {
    recover_complete_ir_exchange_inner(exchange, Some(section_evidence))
}

fn recover_complete_ir_exchange_inner<'a>(
    exchange: &'a Exchange,
    section_evidence: Option<&dyn Fn(usize) -> Result<SectionEvidence<'a>>>,
) -> Result<CompleteIr> {
    Ok(recover_complete_ir_build_state(
        exchange,
        ReducedBrepMutationMode::ParserOwned,
        section_evidence,
        SourceScope::Document,
    )?
    .finish(COMPLETE_IR_SCHEMA, Vec::new(), None))
}

fn recover_complete_ir_build_state<'a>(
    exchange: &'a Exchange,
    mutation_mode: ReducedBrepMutationMode,
    section_evidence: Option<&dyn Fn(usize) -> Result<SectionEvidence<'a>>>,
    scope: SourceScope<'_>,
) -> Result<CompleteIrBuildState> {
    recover_complete_ir_build_state_with_reuse(exchange, mutation_mode, section_evidence, scope)
        .map(|(build, _)| build)
}

fn recover_complete_ir_build_state_with_reuse<'a>(
    exchange: &'a Exchange,
    mutation_mode: ReducedBrepMutationMode,
    section_evidence: Option<&dyn Fn(usize) -> Result<SectionEvidence<'a>>>,
    scope: SourceScope<'_>,
) -> Result<(CompleteIrBuildState, BTreeMap<usize, BodyReusePlan>)> {
    let mut reuse_plans = BTreeMap::new();
    let mut signatures = Vec::new();
    let mut patterns = Vec::new();
    let mut body_scan = Vec::new();
    let mut direct_candidates = Vec::new();
    let mut recovery_sections = Vec::with_capacity(exchange.data.len());

    for (data_section, section) in exchange.data.iter().enumerate() {
        if !scope.includes_section(data_section) {
            continue;
        }
        let cached = section_evidence
            .map(|evidence| evidence(data_section))
            .transpose()?;
        let cached = cached.as_ref();
        let index = cached.map_or_else(
            || Cow::Owned(step_p21::graph::build_index(&section.entities)),
            |context| Cow::Borrowed(context.index),
        );
        let recovery_section = RecoverySection {
            data_section,
            entities: &section.entities,
            index,
        };

        let owned_units;
        let units = if let Some(context) = cached {
            context.units
        } else {
            owned_units =
                SourceLengthUnits::new(recovery_section.entities, &recovery_section.index);
            &owned_units
        };
        let solid_ids = crate::brep::manifold_solid_ids(recovery_section.entities)
            .into_iter()
            .filter(|&id| {
                recovery_section
                    .source_entity(id)
                    .is_some_and(|source| scope.includes(source))
            })
            .collect::<Vec<_>>();
        let (plan, direct) =
            plan_section_recovery(&recovery_section, units, &solid_ids, mutation_mode)?;
        signatures.extend(section_signature_summaries(
            &recovery_section,
            cached,
            units,
            &solid_ids,
            scope,
        )?);
        direct_candidates.extend(direct);
        reuse_plans.insert(data_section, plan);
        if matches!(scope, SourceScope::Document) {
            patterns.extend(
                crate::patterns::detect_instance_patterns_with_index(
                    recovery_section.entities,
                    &recovery_section.index,
                    DEFAULT_STEP_RECOVERY_TOLERANCES.pattern_geometry_mm,
                    4,
                )
                .into_iter()
                .map(|pattern| SourceInstancePattern {
                    data_section,
                    pattern,
                }),
            );
        }
        body_scan.extend(scan_source_solids(&recovery_section, &solid_ids));
        recovery_sections.push(recovery_section);
    }

    if let SourceScope::Solids(targets) = scope {
        let found = body_scan
            .iter()
            .map(|solid| solid.source)
            .collect::<BTreeSet<_>>();
        anyhow::ensure!(
            !targets.is_empty() && found == *targets,
            "selected source solids are empty or do not match authored manifold identities"
        );
    }
    body_scan.sort_by_key(|solid| solid.source);
    signatures.sort_by_key(|signature| signature.source);

    let surface_signature_summaries = signatures;
    let instance_pattern_diagnostics = patterns;
    let (recovery, direct_candidates) = recover_and_retain_direct_candidates(
        &recovery_sections,
        &reuse_plans,
        &body_scan,
        direct_candidates,
        mutation_mode,
    )?;

    Ok((
        CompleteIrBuildState {
            surface_signature_summaries,
            instance_pattern_diagnostics,
            body_scan,
            recovery,
            direct_candidates,
        },
        reuse_plans,
    ))
}

fn plan_section_recovery(
    section: &RecoverySection<'_>,
    units: &SourceLengthUnits,
    solid_ids: &[u64],
    mutation_mode: ReducedBrepMutationMode,
) -> Result<(BodyReusePlan, Vec<SourceCadFragment>)> {
    let timing = std::env::var_os("STEP_REDOX_RECOVERY_TIMING").is_some();
    let plan_started = timing.then(std::time::Instant::now);
    let plan = BodyReusePlan::new(section.entities, &section.index, units, solid_ids);
    if let Some(started) = plan_started {
        let mut classes = BTreeMap::<u64, usize>::new();
        for &id in solid_ids {
            let representative = plan.reuse_for(id).map_or(id, |reuse| reuse.representative);
            *classes.entry(representative).or_default() += 1;
        }
        eprintln!(
            "recovery-plan section={} bodies={} representatives={} ms={} classes={classes:?}",
            section.data_section,
            solid_ids.len(),
            plan.representatives().len(),
            started.elapsed().as_millis()
        );
    }
    let direct = if mutation_mode == ReducedBrepMutationMode::KernelOwned {
        // Defer follower proposals until native representative recovery
        // either certifies a placed reusable history or needs a fallback.
        section_direct_candidates(section, units, plan.representatives())?
    } else {
        let fragments = occurrence_reuse::recover_grouped(solid_ids, &plan, |ids| {
            section_direct_fragments(section, units, ids)
        })?;
        section.qualify_fragments(fragments)?
    };
    Ok((plan, direct))
}

fn section_signature_summaries(
    recovery_section: &RecoverySection<'_>,
    cached: Option<&SectionEvidence<'_>>,
    units: &SourceLengthUnits,
    solid_ids: &[u64],
    scope: SourceScope<'_>,
) -> Result<Vec<SurfaceSignatureSummary>> {
    let mut signatures = Vec::new();
    let section_signatures = cached
        .and_then(|context| context.surface_signatures)
        .map_or_else(
            || {
                Cow::Owned(
                    crate::solid_revolutions::detect_solid_surface_signatures_with_units(
                        recovery_section.entities,
                        &recovery_section.index,
                        units,
                        solid_ids,
                    ),
                )
            },
            Cow::Borrowed,
        );
    for signature in section_signatures.iter().filter(|signature| {
        matches!(scope, SourceScope::Document) || solid_ids.contains(&signature.solid_id)
    }) {
        let source = recovery_section
            .source_entity(signature.solid_id)
            .ok_or_else(|| {
                anyhow::anyhow!(
                    "surface signature refers to missing solid #{} in DATA section {}",
                    signature.solid_id,
                    recovery_section.data_section
                )
            })?;
        signatures.push(SurfaceSignatureSummary::from_source(source, signature));
    }

    Ok(signatures)
}

fn section_direct_candidates(
    recovery_section: &RecoverySection<'_>,
    units: &SourceLengthUnits,
    solid_ids: &[u64],
) -> Result<Vec<SourceCadFragment>> {
    recovery_section.qualify_fragments(section_direct_fragments(
        recovery_section,
        units,
        solid_ids,
    )?)
}

fn section_direct_fragments(
    recovery_section: &RecoverySection<'_>,
    units: &SourceLengthUnits,
    solid_ids: &[u64],
) -> Result<Vec<CadFragment>> {
    let mut section_candidates = Vec::new();
    for solid in crate::reduced_brep::physical_step_solids(
        recovery_section.entities,
        &recovery_section.index,
        units,
        solid_ids,
    ) {
        section_candidates.extend(recover_typed_solid_fragments(&solid)?);
        if let Some(chain) = crate::periodic_chains::detect_proven_from_reduced(&solid) {
            section_candidates.push(crate::cad_recovery::recover_periodic_chain_fragment(
                &chain,
            )?);
        }
    }
    for cone in crate::solid_revolutions::detect_point_apex_solid_revolutions(
        recovery_section.entities,
        &recovery_section.index,
        units,
        solid_ids,
    ) {
        section_candidates.push(crate::cad_recovery::recover_solid_revolution_fragment(
            &cone,
        )?);
    }
    Ok(section_candidates)
}

type DirectCandidatesBySource = BTreeMap<SourceEntity, Vec<CadFragment>>;

fn recover_and_retain_direct_candidates(
    recovery_sections: &[RecoverySection<'_>],
    reuse_plans: &BTreeMap<usize, BodyReusePlan>,
    body_scan: &[SourceSolidSummary],
    direct_candidates: Vec<SourceCadFragment>,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<(WholeSolidRecoveryState, DirectCandidatesBySource)> {
    let result = if mutation_mode == ReducedBrepMutationMode::KernelOwned {
        let recovery = recover_whole_solids(
            recovery_sections,
            reuse_plans,
            body_scan,
            direct_candidates.iter().cloned(),
            mutation_mode,
        )?;
        let mut by_source = BTreeMap::<SourceEntity, Vec<CadFragment>>::new();
        for candidate in direct_candidates {
            if is_constructive_source(&candidate.fragment.source) {
                by_source
                    .entry(candidate.source_solid)
                    .or_default()
                    .push(candidate.fragment);
            }
        }
        (recovery, by_source)
    } else {
        (
            recover_whole_solids(
                recovery_sections,
                reuse_plans,
                body_scan,
                direct_candidates,
                mutation_mode,
            )?,
            BTreeMap::new(),
        )
    };

    Ok(result)
}

fn recover_whole_solids(
    sections: &[RecoverySection<'_>],
    reuse_plans: &BTreeMap<usize, BodyReusePlan>,
    body_scan: &[SourceSolidSummary],
    direct_candidates: impl IntoIterator<Item = SourceCadFragment>,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<WholeSolidRecoveryState> {
    let mut recovery = WholeSolidRecoveryState::new(body_scan);
    recovery.add_candidates(direct_candidates)?;

    for provider in WHOLE_SOLID_CANDIDATE_PROVIDERS {
        let targets = recovery.constructively_unresolved_sources();
        if targets.is_empty() {
            break;
        }
        recovery.add_candidates(provider(sections, reuse_plans, &targets, mutation_mode)?)?;
    }
    Ok(recovery)
}

fn recover_boundary_feature_candidates(
    sections: &[RecoverySection<'_>],
    reuse_plans: &BTreeMap<usize, BodyReusePlan>,
    targets: &BTreeSet<SourceEntity>,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<Vec<SourceCadFragment>> {
    if mutation_mode == ReducedBrepMutationMode::KernelOwned {
        return Ok(Vec::new());
    }
    let mut candidates = Vec::new();
    for section in sections {
        let local_targets = section.local_target_ids(targets);
        if local_targets.is_empty() {
            continue;
        }
        candidates.extend(section.qualify_fragments(
            recover_boundary_feature_composites_grouped(
                section,
                &local_targets,
                &reuse_plans[&section.data_section],
                mutation_mode,
            )?,
        )?);
    }
    Ok(candidates)
}

fn recover_reduced_brep_candidates(
    sections: &[RecoverySection<'_>],
    reuse_plans: &BTreeMap<usize, BodyReusePlan>,
    targets: &BTreeSet<SourceEntity>,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<Vec<SourceCadFragment>> {
    if mutation_mode == ReducedBrepMutationMode::KernelOwned {
        return Ok(Vec::new());
    }
    let mut candidates = Vec::new();
    for section in sections {
        let local_targets = section.local_target_ids(targets);
        if local_targets.is_empty() {
            continue;
        }
        let ids = local_targets.into_iter().collect::<Vec<_>>();
        let grouped = occurrence_reuse::recover_grouped(
            &ids,
            &reuse_plans[&section.data_section],
            |targets| {
                recover_reduced_brep_fragments(
                    section.entities,
                    &section.index,
                    Some(&targets.iter().copied().collect()),
                    mutation_mode,
                )
            },
        )?;
        candidates.extend(section.qualify_fragments(grouped)?);
    }
    Ok(candidates)
}

#[cfg(test)]
fn recover_boundary_feature_composites_for_section(
    section: &RecoverySection<'_>,
    target_solid_ids: &BTreeSet<u64>,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<Vec<CadFragment>> {
    let units = SourceLengthUnits::new(section.entities, &section.index);
    let ids = target_solid_ids.iter().copied().collect::<Vec<_>>();
    let plan = BodyReusePlan::new(section.entities, &section.index, &units, &ids);
    recover_boundary_feature_composites_grouped(section, target_solid_ids, &plan, mutation_mode)
}

fn recover_boundary_feature_composites_grouped(
    section: &RecoverySection<'_>,
    target_solid_ids: &BTreeSet<u64>,
    plan: &BodyReusePlan,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<Vec<CadFragment>> {
    let ids = target_solid_ids.iter().copied().collect::<Vec<_>>();
    occurrence_reuse::recover_grouped(&ids, plan, |targets| {
        // The original boundary journal indexes its active work by shell ID.
        // Explicit aliases falling back independently need separate journals,
        // rather than allowing duplicate shell owners to abort this stage.
        let mut by_shell = BTreeMap::<u64, Vec<u64>>::new();
        for &id in targets {
            if let Some(shell) = crate::brep::manifold_shell(id, section.entities, &section.index) {
                by_shell.entry(shell).or_default().push(id);
            }
        }
        let rounds = by_shell.values().map(Vec::len).max().unwrap_or(0);
        let mut fragments = Vec::new();
        for round in 0..rounds {
            let ids = by_shell
                .values()
                .filter_map(|owners| owners.get(round).copied())
                .collect();
            let mut active_targets =
                LocalRecoveryTargets::from_solids(&ids, section.entities, &section.index)?;
            if active_targets.is_empty() {
                continue;
            }
            let mut journal = ParserPeelJournal::default();
            let recovered = recover_local_reductions_to_fixed_point(
                &mut journal,
                section.entities,
                &section.index,
                &mut active_targets,
                mutation_mode,
            )?;
            fragments.extend(recovered.into_values());
        }
        Ok(fragments)
    })
}

fn recover_local_reductions_to_fixed_point(
    journal: &mut ParserPeelJournal,
    source: &[EntityInstance],
    index: &HashMap<u64, usize>,
    active_targets: &mut LocalRecoveryTargets,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<BTreeMap<u64, CadFragment>> {
    let mut recovered = BTreeMap::new();
    let mut view = EntityOverlay::new(source);
    loop {
        if !recover_boundary_feature_pass(journal, &mut view, index, active_targets)? {
            return Ok(recovered);
        }
        for fragment in recover_replayed_boundary_hosts(
            journal,
            &view,
            index,
            &active_targets.solid_ids,
            mutation_mode,
        )? {
            recovered.insert(source_solid_id(&fragment.source), fragment);
        }
        active_targets.retain_unrecovered(&recovered);
        if active_targets.is_empty() {
            return Ok(recovered);
        }
    }
}

fn recover_replayed_boundary_hosts(
    journal: &ParserPeelJournal,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    target_solid_ids: &BTreeSet<u64>,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<Vec<CadFragment>> {
    if target_solid_ids.is_empty() {
        return Ok(Vec::new());
    }
    let mut host_candidates =
        recover_constructive_fragments_from_entities_with_index(entities, index)?;
    host_candidates.extend(recover_reduced_brep_fragments(
        entities,
        index,
        Some(target_solid_ids),
        mutation_mode,
    )?);
    let host_refs = host_candidates.iter().collect::<Vec<_>>();
    let selected_hosts = select_cheapest_whole_solid_fragments(&host_refs)?;
    let mut out = Vec::new();
    for &solid_id in target_solid_ids {
        let families = journal.boundary_features(solid_id);
        if families.is_empty() {
            continue;
        }
        let Some(host) = selected_hosts.get(&solid_id) else {
            continue;
        };
        if !is_constructive_source(&host.source) {
            continue;
        }
        match compose_boundary_feature_fragment(
            solid_id,
            host,
            &families,
            FeatureOverlapReplay::ParserProposal,
        ) {
            Ok(fragment) => out.push(fragment),
            Err(error) if error.is::<UnresolvedFeatureOverlap>() => (),
            Err(error) => return Err(error),
        }
    }
    Ok(out)
}

fn recover_boundary_feature_pass(
    journal: &mut ParserPeelJournal,
    current: &mut (impl EntityRecords + std::ops::IndexMut<usize> + ?Sized),
    index: &HashMap<u64, usize>,
    targets: &LocalRecoveryTargets,
) -> Result<bool> {
    let pass_index = journal.next_boundary_pass_index();
    let target_shell_ids = targets.shell_ids();
    let report = crate::planar_features::diagnose_boundary_features_for_shells_with_index(
        current,
        index,
        &target_shell_ids,
    );
    let target_family_indices = (0..report.families.len())
        .filter(|&candidate| {
            targets
                .shell_to_solid
                .contains_key(&report.families[candidate].shell_id)
        })
        .collect::<Vec<_>>();
    if target_family_indices.is_empty() {
        return Ok(false);
    }

    let prepared = prepare_boundary_feature_reduction(
        current,
        index,
        targets,
        &report,
        &target_family_indices,
        pass_index,
    )?;
    if prepared.family_indices.is_empty() {
        return Ok(false);
    }
    let plan = crate::planar_features::plan_boundary_feature_family_peel(
        current,
        index,
        &report,
        &prepared.family_indices,
    )?;
    journal.commit(prepared.steps, &plan, current, index)
}

type PairVerifier<'a> = dyn Fn(
        &[EntityInstance],
        &HashMap<u64, usize>,
        &RecoveredBoundaryFeatureFamily,
        &RecoveredBoundaryFeatureFamily,
    ) -> feature_overlap::PairQualification
    + 'a;

fn prepare_boundary_feature_reduction(
    source_entities: &(impl EntityRecords + ?Sized),
    source_index: &HashMap<u64, usize>,
    targets: &LocalRecoveryTargets,
    report: &crate::planar_features::BoundaryFeatureDiagnostics,
    target_family_indices: &[usize],
    pass_index: usize,
) -> Result<PreparedBoundaryReduction> {
    prepare_boundary_feature_reduction_with_verifier(
        source_entities,
        source_index,
        targets,
        report,
        target_family_indices,
        pass_index,
        None,
    )
}

fn prepare_boundary_feature_reduction_with_verifier(
    source_entities: &(impl EntityRecords + ?Sized),
    source_index: &HashMap<u64, usize>,
    targets: &LocalRecoveryTargets,
    report: &crate::planar_features::BoundaryFeatureDiagnostics,
    target_family_indices: &[usize],
    pass_index: usize,
    verifier: Option<&PairVerifier<'_>>,
) -> Result<PreparedBoundaryReduction> {
    // Borrow original geometry and own only generated tools and the amended
    // representation records. The projection is never a native topology owner.
    let mut tool_entities = EntityOverlay::new(source_entities);
    let materialized = crate::planar_features::materialize_boundary_feature_tools_from_report(
        &mut tool_entities,
        source_index,
        report,
        1,
    )?;
    let tool_ids = materialized
        .iter()
        .map(|tool| tool.solid_id)
        .collect::<Vec<_>>();
    let tool_index = step_p21::graph::build_index(&tool_entities);
    let units = SourceLengthUnits::new(&tool_entities, &tool_index);
    let tool_candidates =
        recover_constructive_fragments_with_units(&tool_entities, &tool_index, &units, &tool_ids)?;
    let tool_refs = tool_candidates.iter().collect::<Vec<_>>();
    let selected_tools = select_cheapest_whole_solid_fragments(&tool_refs)?;
    let mut peelable_family_indices = Vec::new();
    let mut pending_steps = Vec::new();

    for &family_index in target_family_indices {
        let family = &report.families[family_index];
        let Some(source_solid_id) = targets.solid_for_shell(family.shell_id) else {
            continue;
        };
        let Some(source_member) = family.members.first().cloned() else {
            continue;
        };
        let Some(materialization) = materialized
            .iter()
            .find(|tool| tool.family_index == family_index)
        else {
            continue;
        };
        let Some(tool) = selected_tools.get(&materialization.solid_id) else {
            continue;
        };
        if !is_constructive_source(&tool.source) {
            continue;
        }
        let tool = (*tool).clone();
        if !validate_boundary_feature_tool(
            &tool,
            family,
            source_solid_id,
            source_entities,
            source_index,
            &units,
        ) {
            continue;
        }
        pending_steps.push((
            source_solid_id,
            LocalReductionStep::BoundaryFeature(RecoveredBoundaryFeatureFamily {
                pass_index,
                polarity: family.polarity,
                tool,
                source_member,
                members: family.members.clone(),
                original_source_ids: true,
                overlap_qualified: false,
                interface_plane: feature_overlap::host_order::InterfacePlane::authored(
                    source_solid_id,
                    family,
                    source_entities,
                    source_index,
                    &units,
                ),
                overlap_order_proven: false,
            }),
        ));
        peelable_family_indices.push(family_index);
    }
    let selected = select_closed_feature_families(&report.families, &peelable_family_indices);
    let (family_indices, mut steps): (Vec<_>, Vec<_>) = peelable_family_indices
        .into_iter()
        .zip(pending_steps)
        .filter(|(index, _)| selected.contains(index))
        .unzip();
    if let Some(verify) = verifier {
        qualify_selected_overlap_pairs(&mut steps, &tool_entities, &tool_index, verify);
    }
    Ok(PreparedBoundaryReduction {
        steps,
        family_indices,
    })
}

fn qualify_selected_overlap_pairs(
    steps: &mut [(u64, LocalReductionStep)],
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    verify: &PairVerifier<'_>,
) {
    // Only a positively witnessed isolated pair needs the independent
    // materialized boundary check. Ordinary passes do not clone source entities.
    let mut by_solid = BTreeMap::<u64, Vec<usize>>::new();
    for (i, (solid_id, _)) in steps.iter().enumerate() {
        by_solid.entry(*solid_id).or_default().push(i);
    }
    let mut proof_entities = None;
    for indices in by_solid.values() {
        let refs = indices
            .iter()
            .map(|&i| {
                let LocalReductionStep::BoundaryFeature(family) = &steps[i].1;
                family
            })
            .collect::<Vec<_>>();
        if let feature_overlap::Interaction::Isolated(pair) = feature_overlap::interaction(&refs) {
            let actual =
                proof_entities.get_or_insert_with(|| entities.iter().cloned().collect::<Vec<_>>());
            let qualified = verify(actual, index, refs[pair.additive], refs[pair.subtractive]);
            for i in [indices[pair.additive], indices[pair.subtractive]] {
                let LocalReductionStep::BoundaryFeature(family) = &mut steps[i].1;
                family.overlap_qualified = qualified.net;
            }
            let LocalReductionStep::BoundaryFeature(additive) =
                &mut steps[indices[pair.additive]].1;
            additive.overlap_order_proven = qualified.direct;
        }
    }
}

/// Closed constructive tools can already account for nested feature hypotheses.
/// Only defer a parent if its dependent hypothesis extends outside its patch.
fn select_closed_feature_families(
    families: &[crate::planar_features::BoundaryFeatureFamilyEvidence],
    proven: &[usize],
) -> BTreeSet<usize> {
    let faces = families
        .iter()
        .map(|family| {
            family
                .members
                .iter()
                .flat_map(|member| member.face_ids.iter().copied())
                .collect::<BTreeSet<_>>()
        })
        .collect::<Vec<_>>();
    let hosts = families
        .iter()
        .map(|family| {
            family
                .host_face_ids
                .iter()
                .copied()
                .collect::<BTreeSet<_>>()
        })
        .collect::<Vec<_>>();
    let mut eligible = proven
        .iter()
        .copied()
        .filter(|&i| {
            families.iter().enumerate().all(|(j, _)| {
                i == j || faces[i].is_disjoint(&hosts[j]) || faces[j].is_subset(&faces[i])
            })
        })
        .collect::<Vec<_>>();
    eligible.sort_by_key(|&i| (std::cmp::Reverse(faces[i].len()), i));
    let mut selected = BTreeSet::new();
    let mut removed = BTreeSet::new();
    let mut retained = BTreeSet::new();
    for i in eligible {
        if faces[i].is_disjoint(&removed)
            && faces[i].is_disjoint(&retained)
            && hosts[i].is_disjoint(&removed)
        {
            removed.extend(&faces[i]);
            retained.extend(&hosts[i]);
            selected.insert(i);
        }
    }
    selected
}

fn validate_boundary_feature_tool(
    tool: &CadFragment,
    family: &crate::planar_features::BoundaryFeatureFamilyEvidence,
    source_solid_id: u64,
    source_entities: &(impl EntityRecords + ?Sized),
    source_index: &HashMap<u64, usize>,
    units: &SourceLengthUnits,
) -> bool {
    if !matches!(tool.source, CadFragmentSource::SolidExtrusion { .. }) {
        return true;
    }
    let Some(host_outwards) = crate::planar_features::host_outward_directions(
        source_solid_id,
        &family.host_face_ids,
        source_entities,
        source_index,
        units,
    ) else {
        return false;
    };
    validate_boundary_tool_for_boolean(tool, &host_outwards).is_ok()
}

fn recover_constructive_fragments_from_entities_with_index(
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Result<Vec<CadFragment>> {
    let units = SourceLengthUnits::new(entities, index);
    recover_constructive_fragments_with_units(
        entities,
        index,
        &units,
        &crate::brep::manifold_solid_ids(entities),
    )
}

/// Construct the principal solid families from one immutable typed B-rep.
/// No detector in this collection reopens the STEP entity table.
pub(crate) fn recover_typed_solid_fragments(
    solid: &crate::reduced_brep::ReducedSolid,
) -> Result<Vec<CadFragment>> {
    use crate::cad_recovery::{
        recover_open_rectangular_sweep_fragment, recover_radial_slot_revolution_fragment,
        recover_revolved_round_tail_fragment, recover_round_sweep_fragment,
        recover_solid_revolution_fragment,
    };
    use crate::{solid_extrusions, solid_lofts, solid_revolutions, solid_sweeps};

    let mut out = Vec::new();
    if let Some(extrusion) = solid_extrusions::detect_solid_extrusion_from_reduced(solid) {
        out.push(recover_solid_extrusion_fragment(&extrusion)?);
    }
    if let Some(revolution) = solid_revolutions::detect_solid_revolution_from_reduced(solid) {
        out.push(recover_solid_revolution_fragment(&revolution)?);
    }
    out.extend(solid_lofts::detect_sectioned_planar_loft(solid));
    if let Some(slot) = solid_revolutions::detect_radial_slot_from_reduced(solid) {
        out.push(recover_radial_slot_revolution_fragment(&slot)?);
    }
    if let Some(sweep) = solid_sweeps::round_path::detect(solid) {
        out.push(recover_round_sweep_fragment(&sweep)?);
    }
    if let Some(tail) = solid_sweeps::detect_one_revolved_round_tail(solid) {
        out.push(recover_revolved_round_tail_fragment(&tail)?);
    }
    if let Some(sheet) = solid_sweeps::sheet::detect_from_reduced(solid) {
        out.push(recover_open_rectangular_sweep_fragment(&sheet)?);
    }
    Ok(out)
}

fn recover_constructive_fragments_with_units(
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    units: &SourceLengthUnits,
    solid_ids: &[u64],
) -> Result<Vec<CadFragment>> {
    let mut out = Vec::new();
    for solid in crate::reduced_brep::physical_step_solids(entities, index, units, solid_ids) {
        out.extend(recover_typed_solid_fragments(&solid)?);
    }
    for cone in crate::solid_revolutions::detect_point_apex_solid_revolutions(
        entities, index, units, solid_ids,
    ) {
        out.push(crate::cad_recovery::recover_solid_revolution_fragment(
            &cone,
        )?);
    }
    Ok(out)
}

fn recover_reduced_brep_fragments(
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    target_solid_ids: Option<&BTreeSet<u64>>,
    mutation_mode: ReducedBrepMutationMode,
) -> Result<Vec<CadFragment>> {
    if mutation_mode == ReducedBrepMutationMode::KernelOwned {
        return Ok(Vec::new());
    }
    let candidate_solid_ids = entities
        .iter()
        .filter_map(|entity| {
            let record = step_p21::graph::simple_record(entity)?;
            (record.name == "MANIFOLD_SOLID_BREP").then(|| step_p21::graph::entity_id(entity))
        })
        .filter(|solid_id| target_solid_ids.is_none_or(|targets| targets.contains(solid_id)))
        .collect::<HashSet<_>>();
    if candidate_solid_ids.is_empty() {
        return Ok(Vec::new());
    }

    let units = SourceLengthUnits::new(entities, index);
    let mut candidate_solid_ids = candidate_solid_ids.into_iter().collect::<Vec<_>>();
    candidate_solid_ids.sort_unstable();
    let mut out = Vec::new();
    for mut reduced in
        crate::reduced_brep::physical_step_solids(entities, index, &units, &candidate_solid_ids)
    {
        let solid_id = reduced.solid_id();
        let mut evidence = select_replayable_treatments(
            crate::edge_treatments::detect_reduced_edge_treatments(&reduced),
        );
        evidence.sort_by_key(|item| item.treatment_face_id);
        let mut replay = Vec::new();
        for item in &evidence {
            let Some((profile, edge)) = replayable_edge_treatment(item) else {
                continue;
            };
            if reduced.remove_edge_treatment(item).is_some() {
                replay.push((item, profile, edge));
            }
        }
        let coalesced = reduced.coalesce_coplanar_faces();
        if replay.is_empty() && !coalesced {
            continue;
        }

        if let Some(extrusion) =
            crate::solid_extrusions::detect_solid_extrusion_from_reduced(&reduced)
        {
            let fragment = recover_solid_extrusion_fragment(&extrusion)?;
            out.push(replay_edge_treatments(fragment, solid_id, replay.clone())?);
        }
        if let Some(revolution) =
            crate::solid_revolutions::detect_solid_revolution_from_reduced(&reduced)
        {
            let fragment = crate::cad_recovery::recover_solid_revolution_fragment(&revolution)?;
            out.push(replay_edge_treatments(fragment, solid_id, replay)?);
        }
    }
    Ok(out)
}

type ReplayTreatment<'a> = (
    &'a crate::edge_treatments::EdgeTreatmentEvidence,
    EdgeTreatmentProfile,
    EdgeTreatmentEdge,
);

fn replay_edge_treatments(
    fragment: CadFragment,
    solid_id: u64,
    replay: Vec<ReplayTreatment<'_>>,
) -> Result<CadFragment> {
    replay_grouped_edge_treatments(fragment, solid_id, replay, Vec::new())
}

/// Owned forward operation. Geometry is captured in the inverse layer's
/// current coordinate space, while provenance is independently mapped back
/// to original STEP member identities.
#[derive(Clone)]
struct TreatmentReplayGroup {
    face_ids: Vec<u64>,
    profile: EdgeTreatmentProfile,
    edges: Vec<EdgeTreatmentEdge>,
    max_residual_mm: f64,
}

fn replay_grouped_edge_treatments(
    fragment: CadFragment,
    solid_id: u64,
    replay: Vec<ReplayTreatment<'_>>,
    coupled_groups: Vec<crate::kernel_topology::CoupledTreatmentReplay>,
) -> Result<CadFragment> {
    apply_treatment_replay_groups(
        fragment,
        solid_id,
        make_treatment_replay_groups(replay, coupled_groups)?,
    )
}

/// Every connected perimeter is one operation, not a sequence of
/// independently replayed rounds that would destroy their common junctions.
fn make_treatment_replay_groups(
    replay: Vec<ReplayTreatment<'_>>,
    coupled_groups: Vec<crate::kernel_topology::CoupledTreatmentReplay>,
) -> Result<Vec<TreatmentReplayGroup>> {
    let mut remaining = BTreeMap::new();
    for item in replay {
        anyhow::ensure!(
            remaining.insert(item.0.treatment_face_id, item).is_none(),
            "multiple forward treatment interpretations for the same face"
        );
    }
    let mut groups = Vec::<TreatmentReplayGroup>::new();
    for planned in coupled_groups {
        let mut group = planned
            .selectors
            .into_iter()
            .map(|(id, selector)| {
                let mut item = remaining
                    .remove(&id)
                    .with_context(|| format!("coupled replay has no source treatment #{id}"))?;
                item.2.selector = selector;
                Ok(item)
            })
            .collect::<Result<Vec<_>>>()?;
        anyhow::ensure!(!group.is_empty(), "empty coupled replay group");
        group.sort_by_key(|(item, _, _)| item.treatment_face_id);
        let mut prepared = prepare_treatment_replay_group(group)?;
        if !planned.junction_faces.is_empty() {
            prepared.max_residual_mm = prepared
                .max_residual_mm
                .max(crate::numeric::NUMERICAL_GEOMETRY_TOL_MM);
        }
        prepared.face_ids.extend(planned.junction_faces);
        prepared.face_ids.sort_unstable();
        anyhow::ensure!(
            prepared.face_ids.windows(2).all(|pair| pair[0] != pair[1]),
            "coupled treatment contains a duplicated junction"
        );
        groups.push(prepared);
    }
    for item in remaining.into_values() {
        groups.push(prepare_treatment_replay_group(vec![item])?);
    }
    groups.sort_by_key(|group| group.face_ids[0]);
    Ok(groups)
}

fn prepare_treatment_replay_group(group: Vec<ReplayTreatment<'_>>) -> Result<TreatmentReplayGroup> {
    let profile = group[0].1;
    anyhow::ensure!(
        group.iter().all(|(_, p, _)| *p == profile),
        "one coupled treatment perimeter has mixed forward profiles"
    );
    let mut face_ids = Vec::with_capacity(group.len());
    let mut max_residual_mm = 0.0_f64;
    let mut edges = Vec::<EdgeTreatmentEdge>::new();
    for (item, _, edge) in group {
        face_ids.push(item.treatment_face_id);
        max_residual_mm = max_residual_mm.max(item.max_boundary_residual_mm);
        if let Some(existing) = edges
            .iter()
            .find(|existing| existing.selector == edge.selector)
        {
            anyhow::ensure!(
                crate::numeric::near_imported_feature_mm(
                    (existing.radius_mm - edge.radius_mm).abs()
                ),
                "split treatment has conflicting forward dimensions"
            );
        } else {
            edges.push(edge);
        }
    }
    Ok(TreatmentReplayGroup {
        face_ids,
        profile,
        edges,
        max_residual_mm,
    })
}

fn apply_treatment_replay_groups(
    mut fragment: CadFragment,
    solid_id: u64,
    groups: impl IntoIterator<Item = TreatmentReplayGroup>,
) -> Result<CadFragment> {
    let mut treatment_face_ids = BTreeSet::new();
    fragment.model.roots.clear();
    let mut root = fragment.root;
    for group in groups {
        for &id in &group.face_ids {
            anyhow::ensure!(
                treatment_face_ids.insert(id),
                "source treatment replayed twice"
            );
        }
        root = fragment.model.add_node(CadNode::EdgeTreatment {
            child: root,
            profile: group.profile,
            edges: group.edges,
        });
        let mut source_entity_ids = vec![solid_id];
        source_entity_ids.extend(group.face_ids);
        fragment.model.set_provenance(
            root,
            Provenance {
                source_entity_ids,
                proof: ProofStatus::WithinTolerance,
                max_residual_mm: Some(group.max_residual_mm),
            },
        )?;
    }
    fragment.model.add_root(root)?;
    fragment.root = root;
    if !treatment_face_ids.is_empty() {
        fragment.source = CadFragmentSource::EdgeTreatmentComposite {
            solid_id,
            treatment_face_ids: treatment_face_ids.into_iter().collect(),
        };
    }
    fragment.model.validate()?;
    Ok(fragment)
}

/// Local analytic evidence is not proof that a face should be removed.
/// A symmetric ring of mutually interchangeable planar candidates is a host
/// profile, not a simultaneous batch of edge treatments. Keep its authored
/// profile intact, rather than choosing alternating chamfers by source ID.
fn select_replayable_treatments(
    mut evidence: Vec<crate::edge_treatments::EdgeTreatmentEvidence>,
) -> Vec<crate::edge_treatments::EdgeTreatmentEvidence> {
    evidence.retain(|item| replayable_edge_treatment(item).is_some());
    let profile_faces = crate::edge_treatments::reciprocal_planar_profile_faces(&evidence);
    evidence.retain(|item| !profile_faces.contains(&(item.solid_id, item.treatment_face_id)));
    let mut counts = HashMap::new();
    for item in &evidence {
        *counts
            .entry((item.solid_id, item.treatment_face_id))
            .or_insert(0_usize) += 1;
    }
    evidence.retain(|item| counts[&(item.solid_id, item.treatment_face_id)] == 1);
    evidence
}

fn replayable_edge_treatment(
    item: &crate::edge_treatments::EdgeTreatmentEvidence,
) -> Option<(EdgeTreatmentProfile, EdgeTreatmentEdge)> {
    if !item.carrier_pair_unique {
        return None;
    }
    let selector = match &item.virtual_edge {
        crate::edge_treatments::EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } => {
            EdgeSelector::Segment {
                start_mm: *start_mm,
                end_mm: *end_mm,
            }
        }
        crate::edge_treatments::EdgeTreatmentVirtualEdge::Circle {
            center_mm,
            normal,
            radius_mm,
        } => EdgeSelector::Circle {
            center_mm: *center_mm,
            normal: *normal,
            radius_mm: *radius_mm,
        },
    };
    let (profile, radius_mm) = match item.kind {
        crate::edge_treatments::EdgeTreatmentKind::PlanarChamfer => {
            let [first, second] = item.inferred_setbacks_mm?;
            if !first.is_finite()
                || !second.is_finite()
                || first <= 0.0
                || second <= 0.0
                || !crate::numeric::near_imported_feature_mm((first - second).abs())
            {
                return None;
            }
            // Numerical point tolerance is not a symmetry certificate:
            // a tiny setback difference over a short bevel can alter its
            // plane normal far beyond the direction quantum. Coalesce only
            // arithmetic roundoff, not measured geometric asymmetry.
            if (first - second).abs() <= f64::EPSILON * first.max(second) {
                (EdgeTreatmentProfile::Chamfer, first.midpoint(second))
            } else {
                // Preserve the source carrier position, rather than fitting a
                // nominal common size that moves later dependent selectors.
                (
                    EdgeTreatmentProfile::CarrierChamfer {
                        first_carrier_normal: item.first_setback_carrier_normal?,
                        second_setback_mm: second,
                    },
                    first,
                )
            }
        }
        crate::edge_treatments::EdgeTreatmentKind::CylindricalFillet
        | crate::edge_treatments::EdgeTreatmentKind::ToroidalFillet => {
            let radius = item.inferred_radius_mm?;
            if !radius.is_finite() || radius <= 0.0 {
                return None;
            }
            (EdgeTreatmentProfile::Round, radius)
        }
        crate::edge_treatments::EdgeTreatmentKind::ConicalChamfer => {
            // A cap/cylinder rim has orthogonal carriers. Bind the first
            // physical setback to the cap, not to the STEP face ordering.
            // Other cone carrier combinations still need a native operator.
            let [first, second] = item.inferred_setbacks_mm?;
            let [cap, side] = match item
                .carriers
                .each_ref()
                .map(|carrier| carrier.support.as_str())
            {
                ["plane", "cylinder"] => [first, second],
                ["cylinder", "plane"] => [second, first],
                _ => return None,
            };
            let crate::edge_treatments::EdgeTreatmentVirtualEdge::Circle {
                normal, radius_mm, ..
            } = item.virtual_edge
            else {
                return None;
            };
            if !cap.is_finite() || !side.is_finite() || cap <= 0.0 || side <= 0.0 {
                return None;
            }
            // Equal meridian setbacks computed from opposite parameterized
            // half-cones can differ by arithmetic roundoff. Do not collapse
            // actual asymmetric authored dimensions to the imported tolerance.
            let roundoff = 128.0 * f64::EPSILON * cap.max(side).max(radius_mm);
            if (cap - side).abs() <= roundoff {
                (EdgeTreatmentProfile::Chamfer, cap.midpoint(side))
            } else {
                (
                    EdgeTreatmentProfile::CarrierChamfer {
                        first_carrier_normal: normal,
                        second_setback_mm: side,
                    },
                    cap,
                )
            }
        }
    };
    Some((
        profile,
        EdgeTreatmentEdge {
            selector,
            radius_mm,
        },
    ))
}

/// The healed host and the exact closed tool already describe the occupied
/// material. Preserve both source cap stations; do not enlarge the tool just
/// to force volumetric overlap.
fn validate_boundary_tool_for_boolean(
    tool: &CadFragment,
    host_outwards: &[[f64; 3]],
) -> Result<()> {
    let CadNode::Transform { transform, child } = tool.model.node(tool.root)? else {
        bail!("boundary-feature extrusion tool root is not a rigid transform");
    };
    let z_axis = [
        transform.matrix[0][2],
        transform.matrix[1][2],
        transform.matrix[2][2],
    ];
    let norm = crate::math3::norm(z_axis);
    if !norm.is_finite()
        || (norm - 1.0).abs() > DEFAULT_STEP_RECOVERY_TOLERANCES.source_identity_axis_unit
    {
        bail!("boundary-feature extrusion tool axis is not unit length");
    }
    for &outward in host_outwards {
        let length = crate::math3::norm(outward);
        if !length.is_finite() || length <= 0.0 {
            bail!("boundary-feature host normal is invalid");
        }
        let alignment = crate::math3::dot(outward, z_axis) / length;
        if (alignment.abs() - 1.0).abs()
            > DEFAULT_STEP_RECOVERY_TOLERANCES.source_axis_direction_cosine
        {
            bail!("boundary-feature interface is not an extrusion end cap");
        }
    }
    let CadNode::Extrude { vector_mm, .. } = tool.model.node(*child)? else {
        bail!("boundary-feature tool transform does not wrap an extrusion");
    };
    if vector_mm[0].abs() > DEFAULT_STEP_RECOVERY_TOLERANCES.source_identity_transform
        || vector_mm[1].abs() > DEFAULT_STEP_RECOVERY_TOLERANCES.source_identity_transform
        || !vector_mm[2].is_finite()
        || vector_mm[2] <= 0.0
    {
        bail!("boundary-feature extrusion vector is not canonical +Z");
    }
    tool.model.validate()
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FeatureOverlapReplay {
    ParserProposal,
    NativeStructural,
    SourceProof,
    NativeStructuralPreferDirect,
    SourceProofPreferDirect,
}

impl FeatureOverlapReplay {
    const fn prefer_direct(self) -> bool {
        matches!(
            self,
            Self::NativeStructuralPreferDirect | Self::SourceProofPreferDirect
        )
    }

    const fn source_proof(self) -> bool {
        matches!(self, Self::SourceProof | Self::SourceProofPreferDirect)
    }
}

/// A host hypothesis requiring the expensive fallback despite a certified
/// direct-order tool pair. It is not a geometry failure; another host
/// representation may establish the missing occupancy proof cheaply.
#[derive(Debug)]
struct DeferredFeatureOverlap;

impl std::fmt::Display for DeferredFeatureOverlap {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("defer net replay until certified direct-order hosts are exhausted")
    }
}

impl std::error::Error for DeferredFeatureOverlap {}

#[derive(Debug)]
struct UnresolvedFeatureOverlap;

impl std::fmt::Display for UnresolvedFeatureOverlap {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(
            "positive same-pass opposite-polarity overlap lacks a certified local replay",
        )
    }
}

impl std::error::Error for UnresolvedFeatureOverlap {}

fn compose_boundary_feature_fragment(
    source_solid_id: u64,
    host: &CadFragment,
    families: &[RecoveredBoundaryFeatureFamily],
    mode: FeatureOverlapReplay,
) -> Result<CadFragment> {
    let mut model = CadModel::new();
    let host_offset = model.append_model(&host.model)?;
    let mut current = shifted_fragment_root(host.root, host_offset)?;

    for pass in families.chunk_by(|a, b| a.pass_index == b.pass_index).rev() {
        let (paired, order) =
            paired_overlap_tools(&mut model, current, source_solid_id, pass, mode)?;
        let mut batch = None::<FeatureReplayBatch>;
        for i in order {
            let family = &pass[i];
            let instance_roots = if let Some((root, _)) = paired.get(&i) {
                vec![*root]
            } else {
                append_feature_instances(&mut model, source_solid_id, family)?
            };

            let op = match family.polarity {
                FeaturePolarity::Additive => BooleanOp::Union,
                FeaturePolarity::Subtractive => BooleanOp::Difference,
            };
            if batch
                .as_ref()
                .is_some_and(|(pass, previous, _, _)| *pass != family.pass_index || *previous != op)
            {
                current = finish_feature_batch(&mut model, current, batch.take())?;
            }
            let (_, _, children, sources) = batch.get_or_insert_with(|| {
                (
                    family.pass_index,
                    op,
                    Vec::new(),
                    BTreeSet::from([source_solid_id]),
                )
            });
            children.extend(instance_roots);
            if let Some((_, pair_sources)) = paired.get(&i) {
                sources.extend(pair_sources);
            }
            if family.original_source_ids {
                for member in &family.members {
                    sources.extend(feature_member_source_ids(source_solid_id, member));
                }
            }
        }
        current = finish_feature_batch(&mut model, current, batch)?;
    }

    model.add_root(current)?;
    model.validate()?;
    let passes = families
        .iter()
        .map(|family| family.pass_index)
        .max()
        .map_or(0, |last| last + 1);
    Ok(CadFragment {
        source: CadFragmentSource::BoundaryFeatureComposite {
            solid_id: source_solid_id,
            passes,
            feature_families: families.len(),
            feature_instances: families.iter().map(|family| family.members.len()).sum(),
        },
        model,
        root: current,
    })
}

type PairedOverlapTools = BTreeMap<usize, (NodeId, BTreeSet<u64>)>;

fn paired_overlap_tools(
    model: &mut CadModel,
    host: NodeId,
    source_solid_id: u64,
    pass: &[RecoveredBoundaryFeatureFamily],
    mode: FeatureOverlapReplay,
) -> Result<(PairedOverlapTools, Vec<usize>)> {
    let mut paired = BTreeMap::<usize, (NodeId, BTreeSet<u64>)>::new();
    let mut order = (0..pass.len()).rev().collect::<Vec<_>>();
    let refs = pass.iter().collect::<Vec<_>>();
    match feature_overlap::interaction(&refs) {
        feature_overlap::Interaction::Isolated(pair) => {
            let a = &pass[pair.additive];
            let s = &pass[pair.subtractive];
            if feature_overlap::host_order::reorder_if_proven(a, model, host, pair, &mut order) {
                // Certified host exclusion makes the original two tools
                // sufficient. All other instances are independent of
                // this pair, so keep their original relative order.
                return Ok((paired, order));
            }
            if mode.prefer_direct() && a.overlap_order_proven {
                return Err(DeferredFeatureOverlap.into());
            }
            if !(a.overlap_qualified && s.overlap_qualified) {
                match mode {
                    FeatureOverlapReplay::NativeStructural
                    | FeatureOverlapReplay::NativeStructuralPreferDirect => {
                        return Err(UnresolvedFeatureOverlap.into());
                    }
                    // The caller independently proves the entire original
                    // boundary, so retain its prior candidate order if
                    // this local certificate could not qualify.
                    FeatureOverlapReplay::SourceProof
                    | FeatureOverlapReplay::SourceProofPreferDirect => {
                        return Ok((paired, order));
                    }
                    // A parser proposal cannot assert that native Boolean
                    // remainders evaluate; the signed net expression is
                    // still the material-aware hypothesis.
                    FeatureOverlapReplay::ParserProposal => (),
                }
            }
            let a_roots = append_feature_instances(model, source_solid_id, a)?;
            let s_roots = append_feature_instances(model, source_solid_id, s)?;
            let ([a_root], [s_root]) = (a_roots.as_slice(), s_roots.as_slice()) else {
                bail!("isolated tool pair needs two singleton instances")
            };
            // The two signed boundary contributions cancel in the
            // intersection. Apply only their disjoint net remainders,
            // preserving the healed host there, regardless of occupancy.
            let mut sources = BTreeSet::from([source_solid_id]);
            for family in [a, s] {
                if family.original_source_ids {
                    sources.extend(
                        family
                            .members
                            .iter()
                            .flat_map(|m| feature_member_source_ids(source_solid_id, m)),
                    );
                }
            }
            for (i, first, second) in [
                (pair.additive, *a_root, *s_root),
                (pair.subtractive, *s_root, *a_root),
            ] {
                let net = model.add_node(CadNode::Boolean {
                    op: BooleanOp::Difference,
                    children: vec![first, second],
                });
                model.set_provenance(
                    net,
                    Provenance {
                        source_entity_ids: sources.iter().copied().collect(),
                        proof: ProofStatus::StructurallyProven,
                        max_residual_mm: None,
                    },
                )?;
                paired.insert(i, (net, sources.clone()));
            }
        }
        feature_overlap::Interaction::Unresolved if !mode.source_proof() => {
            return Err(UnresolvedFeatureOverlap.into());
        }
        feature_overlap::Interaction::Unresolved | feature_overlap::Interaction::None => (),
    }

    Ok((paired, order))
}

fn append_feature_instances(
    model: &mut CadModel,
    source_solid_id: u64,
    family: &RecoveredBoundaryFeatureFamily,
) -> Result<Vec<NodeId>> {
    let tool_offset = model.append_model(&family.tool.model)?;
    let tool_root = shifted_fragment_root(family.tool.root, tool_offset)?;
    let exemplar_sources = if family.original_source_ids {
        feature_member_source_ids(source_solid_id, &family.source_member)
    } else {
        vec![source_solid_id]
    };
    for node_index in tool_offset..tool_offset + family.tool.model.nodes.len() {
        if let Some(provenance) = model.provenance.get_mut(&NodeId(node_index)) {
            provenance.source_entity_ids.clone_from(&exemplar_sources);
        }
    }

    let mut instance_roots = Vec::with_capacity(family.members.len());
    for member in &family.members {
        let quarter = (family.source_member.normalized_quarter + 4 - member.normalized_quarter) % 4;
        let translation = crate::planar_features::rigid_translation(
            family.source_member.center_mm,
            member.center_mm,
            quarter,
        );
        let root = if quarter == 0
            && translation.iter().all(|value| {
                value.abs() <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_identity_transform
            }) {
            tool_root
        } else {
            let transform = model.add_node(CadNode::Transform {
                transform: quarter_turn_transform(quarter, translation),
                child: tool_root,
            });
            model.set_provenance(
                transform,
                Provenance {
                    source_entity_ids: if family.original_source_ids {
                        feature_member_source_ids(source_solid_id, member)
                    } else {
                        vec![source_solid_id]
                    },
                    proof: ProofStatus::StructurallyProven,
                    max_residual_mm: None,
                },
            )?;
            transform
        };
        instance_roots.push(root);
    }

    Ok(instance_roots)
}

type FeatureReplayBatch = (usize, BooleanOp, Vec<NodeId>, BTreeSet<u64>);

fn finish_feature_batch(
    model: &mut CadModel,
    host: NodeId,
    batch: Option<FeatureReplayBatch>,
) -> Result<NodeId> {
    let Some((_, op, tools, sources)) = batch else {
        return Ok(host);
    };
    let children = std::iter::once(host).chain(tools).collect();
    let root = model.add_node(CadNode::Boolean { op, children });
    model.set_provenance(
        root,
        Provenance {
            source_entity_ids: sources.into_iter().collect(),
            proof: ProofStatus::StructurallyProven,
            max_residual_mm: None,
        },
    )?;
    Ok(root)
}

fn shifted_fragment_root(root: NodeId, offset: usize) -> Result<NodeId> {
    Ok(NodeId(root.0.checked_add(offset).ok_or_else(|| {
        anyhow::anyhow!("CAD root id overflow while composing fragments")
    })?))
}

fn feature_member_source_ids(
    source_solid_id: u64,
    member: &BoundaryFeatureInstanceEvidence,
) -> Vec<u64> {
    let mut out = Vec::with_capacity(member.face_ids.len() + member.interface_bound_ids.len() + 1);
    out.push(source_solid_id);
    out.extend(member.face_ids.iter().copied());
    out.extend(member.interface_bound_ids.iter().copied());
    out.sort_unstable();
    out.dedup();
    out
}

fn quarter_turn_transform(quarter: u8, translation: [f64; 3]) -> RigidTransform {
    let (xx, xy, yx, yy) = match quarter % 4 {
        0 => (1.0, 0.0, 0.0, 1.0),
        1 => (0.0, -1.0, 1.0, 0.0),
        2 => (-1.0, 0.0, 0.0, -1.0),
        3 => (0.0, 1.0, -1.0, 0.0),
        _ => unreachable!(),
    };
    RigidTransform {
        matrix: [
            [xx, xy, 0.0, translation[0]],
            [yx, yy, 0.0, translation[1]],
            [0.0, 0.0, 1.0, translation[2]],
            [0.0, 0.0, 0.0, 1.0],
        ],
    }
}

fn scan_source_solids(section: &RecoverySection<'_>, solid_ids: &[u64]) -> Vec<SourceSolidSummary> {
    let mut out = Vec::new();
    for &solid_id in solid_ids {
        let Some(source) = section.source_entity(solid_id) else {
            continue;
        };
        let closure = crate::shape_identity::semantic_solid_closure(
            solid_id,
            section.entities,
            &section.index,
        )
        .unwrap_or_else(|| {
            crate::step_entities::closure_from(solid_id, section.entities, &section.index)
        });
        let mut faces = 0usize;
        let mut edges = 0usize;
        for id in &closure {
            let Some(child) =
                step_p21::graph::indexed_entity(*id, section.entities, &section.index)
                    .and_then(step_p21::graph::simple_record)
            else {
                continue;
            };
            match child.name.as_str() {
                "ADVANCED_FACE" => faces += 1,
                "EDGE_CURVE" => edges += 1,
                _ => {}
            }
        }
        out.push(SourceSolidSummary {
            source,
            faces,
            edges,
            closure_entities: closure.len(),
        });
    }
    out
}

const fn source_solid_id(source: &CadFragmentSource) -> u64 {
    match source {
        CadFragmentSource::SolidExtrusion { solid_id, .. }
        | CadFragmentSource::SolidLoft { solid_id, .. }
        | CadFragmentSource::SolidRevolution { solid_id, .. }
        | CadFragmentSource::RadialSlotRevolution { solid_id, .. }
        | CadFragmentSource::SolidSweep { solid_id, .. }
        | CadFragmentSource::RevolvedRoundTail { solid_id, .. }
        | CadFragmentSource::PeriodicChain { solid_id, .. }
        | CadFragmentSource::ExtrusionCoreUnion { solid_id, .. }
        | CadFragmentSource::SectionalExtrusionUnion { solid_id, .. }
        | CadFragmentSource::SectionalExtrusionTransitions { solid_id, .. }
        | CadFragmentSource::ClippedCoaxialExtrusion { solid_id, .. }
        | CadFragmentSource::SectionalLoftUnion { solid_id, .. }
        | CadFragmentSource::FormedSheetPatchUnion { solid_id, .. }
        | CadFragmentSource::FormedSheetExtrusionUnion { solid_id, .. }
        | CadFragmentSource::SourceCapExtrusionUnion { solid_id, .. }
        | CadFragmentSource::SignedCapAssembly { solid_id, .. }
        | CadFragmentSource::ExtrusionCoreRuledEnds { solid_id, .. }
        | CadFragmentSource::CapExtrusionRuledEnds { solid_id, .. }
        | CadFragmentSource::RuledEndExtension { solid_id, .. }
        | CadFragmentSource::BoundaryFeatureComposite { solid_id, .. }
        | CadFragmentSource::EdgeTreatmentComposite { solid_id, .. }
        | CadFragmentSource::ScrewGrooveComposite { solid_id, .. }
        | CadFragmentSource::SameDomainNormalized { solid_id }
        | CadFragmentSource::NativeConstructive { solid_id, .. } => *solid_id,
    }
}

const fn is_constructive_source(source: &CadFragmentSource) -> bool {
    !matches!(
        source,
        CadFragmentSource::PeriodicChain { .. } | CadFragmentSource::RuledEndExtension { .. }
    )
}

const fn whole_solid_candidate_is_preferred(
    existing_source: &CadFragmentSource,
    existing_complexity: u64,
    candidate_source: &CadFragmentSource,
    candidate_complexity: u64,
) -> bool {
    match (
        is_constructive_source(existing_source),
        is_constructive_source(candidate_source),
    ) {
        (true, false) => false,
        (false, true) => true,
        _ => candidate_complexity < existing_complexity,
    }
}

fn select_cheapest_whole_solid_fragments<'a>(
    candidates: &[&'a CadFragment],
) -> Result<BTreeMap<u64, &'a CadFragment>> {
    let mut selected = BTreeMap::<u64, (&CadFragment, u64)>::new();
    for &fragment in candidates {
        let solid_id = source_solid_id(&fragment.source);
        let complexity = fragment.model.complexity_score(fragment.root)?;
        let replace =
            selected
                .get(&solid_id)
                .is_none_or(|(existing_fragment, existing_complexity)| {
                    whole_solid_candidate_is_preferred(
                        &existing_fragment.source,
                        *existing_complexity,
                        &fragment.source,
                        complexity,
                    )
                });
        if replace {
            selected.insert(solid_id, (fragment, complexity));
        }
    }
    Ok(selected
        .into_iter()
        .map(|(solid_id, (fragment, _))| (solid_id, fragment))
        .collect())
}

fn selected_category<F>(
    selected: &BTreeMap<SourceEntity, &CadFragment>,
    predicate: F,
) -> Vec<SourceCadFragment>
where
    F: Fn(&CadFragmentSource) -> bool,
{
    selected
        .iter()
        .filter(|(_, fragment)| predicate(&fragment.source))
        .map(|(&source, fragment)| SourceCadFragment {
            source_solid: source,
            fragment: (*fragment).clone(),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::AnalysisSession;
    use crate::cad_ir::{CadModel, CadNode, Primitive};

    /// Compare the canonical-identity cost with the proof-preserving
    /// boundary provider on real STEP models. A diagnostic, not a timing gate.
    #[test]
    #[ignore = "manual source-identity prefilter benchmark"]
    fn boundary_identity_prefilter_benchmark() -> Result<()> {
        use std::hint::black_box;
        use std::time::Instant;

        for (label, bytes, runs) in [
            (
                "radial_slot",
                include_bytes!("../validation/fixtures/synthetic_radial_slot.step").as_slice(),
                12_u32,
            ),
            (
                "large_stepped_reliefs",
                include_bytes!("../validation/fixtures/synthetic_large_stepped_reliefs.step")
                    .as_slice(),
                4_u32,
            ),
        ] {
            let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
            let [data] = exchange.data.as_slice() else {
                anyhow::bail!("fixture must contain exactly one DATA section");
            };
            let entities = &data.entities;
            let index = step_p21::graph::build_index(entities);
            let section = RecoverySection {
                data_section: 0,
                entities,
                index: Cow::Borrowed(&index),
            };
            let targets =
                scan_source_solids(&section, &crate::brep::manifold_solid_ids(section.entities))
                    .into_iter()
                    .map(|summary| summary.source.id)
                    .collect::<BTreeSet<_>>();
            let session = AnalysisSession::from_bytes(bytes)?;
            let measure = |task: &mut dyn FnMut() -> Result<()>| -> Result<f64> {
                let start = Instant::now();
                for _ in 0..runs {
                    task()?;
                }
                Ok(start.elapsed().as_secs_f64() * 1_000.0 / f64::from(runs))
            };
            let identity_ms = measure(&mut || {
                for &solid_id in &targets {
                    black_box(crate::shape_identity::solid_identity(
                        solid_id, entities, &index,
                    ));
                }
                Ok(())
            })?;
            let boundary_ms = measure(&mut || {
                black_box(recover_boundary_feature_composites_for_section(
                    &section,
                    &targets,
                    ReducedBrepMutationMode::ParserOwned,
                )?);
                Ok(())
            })?;
            let complete_ir_ms = measure(&mut || {
                black_box(session.complete_ir()?);
                Ok(())
            })?;
            let parsing_ms = measure(&mut || {
                black_box(AnalysisSession::from_bytes(bytes)?);
                Ok(())
            })?;
            println!(
                "boundary identity prefilter: {label}, entities={}, targets={}, runs={runs}, canonical_identity_ms={identity_ms:.3}, boundary_provider_ms={boundary_ms:.3}, parsed_complete_ir_ms={complete_ir_ms:.3}, parse_ms={parsing_ms:.3}",
                entities.len(),
                targets.len(),
            );
        }
        Ok(())
    }

    #[test]
    fn singleton_boundary_recovery_preserves_nested_peels_and_data_section_identity() -> Result<()>
    {
        let bytes = include_bytes!("../validation/fixtures/boundary_boss_nested.step");
        let original = recover_complete_ir_bytes(bytes)?;
        let [expected] = original.boundary_feature_composites.as_slice() else {
            anyhow::bail!("nested-boss fixture must recover exactly one boundary composite");
        };
        assert!(matches!(
            expected.fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                passes: 2,
                feature_families: 2,
                feature_instances: 2,
                ..
            }
        ));
        let mut exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let [source] = exchange.data.as_slice() else {
            anyhow::bail!("nested-boss fixture must contain one DATA section");
        };
        exchange.data.push(source.clone());
        let doubled = recover_complete_ir_build_state(
            &exchange,
            ReducedBrepMutationMode::ParserOwned,
            None,
            SourceScope::Document,
        )?
        .finish(COMPLETE_IR_SCHEMA, Vec::new(), None);
        assert_eq!(doubled.body_count, 2);
        assert_eq!(doubled.boundary_feature_composites.len(), 2);
        for (data_section, composite) in doubled.boundary_feature_composites.iter().enumerate() {
            assert_eq!(composite.source_solid.data_section, data_section);
            assert_eq!(composite.fragment, expected.fragment);
        }
        assert_eq!(doubled.unrecovered_solid_count, 0);
        Ok(())
    }

    /// Clone an independent source graph into the same DATA section while
    /// preserving its internal references. Used to exercise real multi-solid
    /// grouping, not the independent-index behavior of two DATA sections.
    fn append_disjoint_source_entities(
        into: &mut Vec<EntityInstance>,
        source: &[EntityInstance],
    ) -> Result<HashMap<u64, u64>> {
        let offset = into
            .iter()
            .map(step_p21::graph::entity_id)
            .max()
            .unwrap_or(0)
            .checked_add(1)
            .ok_or_else(|| anyhow::anyhow!("STEP test entity ID overflow"))?;
        let aliases = source
            .iter()
            .map(|entity| {
                let id = step_p21::graph::entity_id(entity);
                id.checked_add(offset)
                    .map(|replacement| (id, replacement))
                    .ok_or_else(|| anyhow::anyhow!("STEP test entity ID overflow"))
            })
            .collect::<Result<HashMap<_, _>>>()?;
        let mut cloned = source.to_vec();
        for entity in &mut cloned {
            step_p21::graph::rewrite_entity_refs(entity, &aliases);
            let id = match entity {
                EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => id,
            };
            *id = aliases[id];
        }
        into.extend(cloned);
        Ok(aliases)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn scoped_native_recovery_matches_document_with_repeated_and_disjoint_ids() -> Result<()> {
        use crate::cad_kernel::monstertruck::MonstertruckKernel;
        let bytes = include_bytes!("../validation/fixtures/native_body_corpus_box.step");
        let mut exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let original = exchange.data[0].clone();
        append_disjoint_source_entities(&mut exchange.data[0].entities, &original.entities)?;
        exchange.data.push(original);
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(exchange)?;
        let full =
            recover_complete_ir_with_kernel_document(&document, &kernel, SourceScope::Document)?;
        assert_eq!(full.body_count, 3);
        assert_eq!(full.selected_fragments().count(), 3);
        let target = full.body_scan.solids[2].source;
        let targets = BTreeSet::from([target]);
        let scoped = recover_complete_ir_with_kernel_document(
            &document,
            &kernel,
            SourceScope::Solids(&targets),
        )?;
        assert_eq!(scoped.body_count, 1);
        assert_eq!(scoped.body_scan.solids[0], full.body_scan.solids[2]);
        assert_eq!(scoped.surface_signature_summaries.len(), 1);
        assert_eq!(scoped.instance_pattern_diagnostics.len(), 0);
        assert_eq!(
            scoped
                .kernel_source_load
                .as_ref()
                .context("missing load evidence")?
                .solids
                .len(),
            1
        );
        assert_eq!(
            scoped.selected_fragments().collect::<Vec<_>>(),
            full.selected_fragments()
                .filter(|fragment| fragment.source_solid == target)
                .collect::<Vec<_>>()
        );
        assert_eq!(scoped.source_boundary_verified_solids, vec![target]);
        let same_section_target = full.body_scan.solids[1].source;
        let same_section_targets = BTreeSet::from([same_section_target, target]);
        let scoped = recover_complete_ir_with_kernel_document(
            &document,
            &kernel,
            SourceScope::Solids(&same_section_targets),
        )?;
        assert_eq!(scoped.body_count, 2);
        assert_eq!(
            scoped
                .kernel_source_load
                .as_ref()
                .context("missing load evidence")?
                .solids
                .len(),
            2
        );
        assert_eq!(
            scoped.selected_fragments().collect::<Vec<_>>(),
            full.selected_fragments()
                .filter(|fragment| same_section_targets.contains(&fragment.source_solid))
                .collect::<Vec<_>>()
        );
        let invalid = BTreeSet::from([SourceEntity {
            ordinal: usize::MAX,
            ..target
        }]);
        assert!(
            recover_complete_ir_with_kernel_document(
                &document,
                &kernel,
                SourceScope::Solids(&invalid)
            )
            .is_err()
        );
        Ok(())
    }

    #[test]
    fn boundary_identity_prefilter_preserves_multi_solid_equivalence_and_distinct_shapes()
    -> Result<()> {
        let boss_bytes = include_bytes!("../validation/fixtures/boundary_boss_nested.step");
        let conical_bytes = include_bytes!("../validation/fixtures/native_conical_frustum.step");
        let mut boss = monstertruck_io::step::load::ParsedStepSource::parse(boss_bytes)?.exchange;
        let conical = monstertruck_io::step::load::ParsedStepSource::parse(conical_bytes)?.exchange;
        let [boss_data] = boss.data.as_mut_slice() else {
            anyhow::bail!("expected exactly one boss DATA section");
        };
        let original = boss_data.entities.clone();
        let boss_id = original
            .iter()
            .filter(|entity| {
                step_p21::graph::simple_record(entity)
                    .is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
            })
            .map(step_p21::graph::entity_id)
            .next()
            .ok_or_else(|| anyhow::anyhow!("missing boss source solid"))?;
        let boss_aliases = append_disjoint_source_entities(&mut boss_data.entities, &original)?;
        let [conical_data] = conical.data.as_slice() else {
            anyhow::bail!("expected exactly one conical DATA section");
        };
        let conical_aliases =
            append_disjoint_source_entities(&mut boss_data.entities, &conical_data.entities)?;
        let conical_id = conical_data
            .entities
            .iter()
            .filter(|entity| {
                step_p21::graph::simple_record(entity)
                    .is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
            })
            .map(step_p21::graph::entity_id)
            .next()
            .ok_or_else(|| anyhow::anyhow!("missing conical source solid"))?;
        let index = step_p21::graph::build_index(&boss_data.entities);
        let boss_faces =
            crate::shape_identity::manifold_solid_face_ids(boss_id, &boss_data.entities, &index)
                .ok_or_else(|| anyhow::anyhow!("missing boss faces"))?;
        let conical_faces = crate::shape_identity::manifold_solid_face_ids(
            conical_aliases[&conical_id],
            &boss_data.entities,
            &index,
        )
        .ok_or_else(|| anyhow::anyhow!("missing conical faces"))?;
        assert_ne!(boss_faces.len(), conical_faces.len());

        let section = RecoverySection {
            data_section: 0,
            entities: &boss_data.entities,
            index: Cow::Borrowed(&index),
        };
        let targets = BTreeSet::from([
            boss_id,
            boss_aliases[&boss_id],
            conical_aliases[&conical_id],
        ]);
        let fragments = recover_boundary_feature_composites_for_section(
            &section,
            &targets,
            ReducedBrepMutationMode::ParserOwned,
        )?;
        let recovered_boss_ids = fragments
            .iter()
            .filter(|fragment| {
                matches!(
                    fragment.source,
                    CadFragmentSource::BoundaryFeatureComposite {
                        passes: 2,
                        feature_families: 2,
                        feature_instances: 2,
                        ..
                    }
                )
            })
            .map(|fragment| source_solid_id(&fragment.source))
            .collect::<BTreeSet<_>>();
        assert_eq!(
            recovered_boss_ids,
            BTreeSet::from([boss_id, boss_aliases[&boss_id]])
        );
        for fragment in &fragments {
            fragment.model.validate()?;
        }
        Ok(())
    }

    #[test]
    fn cached_session_complete_ir_matches_independent_section_indexes() -> Result<()> {
        for bytes in [
            include_bytes!("../validation/fixtures/native_conical_frustum.step").as_slice(),
            include_bytes!("../validation/fixtures/synthetic_radial_slot.step").as_slice(),
        ] {
            let session = AnalysisSession::from_bytes(bytes)?;
            let cached = session.complete_ir()?;
            let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
            let rebuilt = recover_complete_ir_build_state(
                &exchange,
                ReducedBrepMutationMode::ParserOwned,
                None,
                SourceScope::Document,
            )?
            .finish(COMPLETE_IR_SCHEMA, Vec::new(), None);
            assert_eq!(
                serde_json::to_value(&cached)?,
                serde_json::to_value(&rebuilt)?
            );
        }
        Ok(())
    }

    #[test]
    fn owned_analysis_session_outlives_its_step_input_and_omits_rewrite_diagnostics() -> Result<()>
    {
        let session = {
            let input =
                include_bytes!("../validation/fixtures/synthetic_radial_slot.step").to_vec();
            AnalysisSession::from_bytes(&input)?
        };
        let report = session.complete_ir()?;
        assert_eq!(report.schema, COMPLETE_IR_SCHEMA);
        assert_eq!(report.body_count, 1);
        let serialized = serde_json::to_value(&report)?;
        assert!(serialized.get("idempotent_compact_rewrite").is_none());
        assert!(serialized.get("compact_second_pass_stats").is_none());
        Ok(())
    }

    #[test]
    fn explicitly_scoped_tool_recognition_matches_full_section_candidates() -> Result<()> {
        // Include both authored and newly materialized bodies, preserving the
        // original representation contexts and every geometry reference.
        let bytes = crate::test_fixtures::SPHERICAL_RELIEFS;
        let parsed = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let entities = &parsed.data[0].entities;
        let original_index = step_p21::graph::build_index(entities);
        let original_ids = crate::brep::manifold_solid_ids(entities);
        let report = crate::planar_features::diagnose_boundary_features(entities);
        let mut overlay = EntityOverlay::new(entities);
        let tools = crate::planar_features::materialize_boundary_feature_tools_from_report(
            &mut overlay,
            &original_index,
            &report,
            1,
        )?;
        let tool_ids = tools.iter().map(|tool| tool.solid_id).collect::<Vec<_>>();
        assert_ne!(tool_ids.len(), 0);
        assert!(tool_ids.iter().all(|id| !original_ids.contains(id)));
        let mut materialized = entities.clone();
        crate::planar_features::materialize_boundary_feature_tools_from_report(
            &mut materialized,
            &original_index,
            &report,
            1,
        )?;
        // The sparse projection must match the dense emitter's actual records,
        // order, units and recognized solid candidates. Unedited original
        // records remain the original allocation, not equivalent copies.
        assert!(overlay.iter().eq(materialized.iter()));
        for (original, projected) in entities.iter().zip(overlay.iter()) {
            if original == projected {
                assert!(std::ptr::eq(original, projected));
            }
        }
        let index = step_p21::graph::build_index(&overlay);
        assert_eq!(index, step_p21::graph::build_index(&materialized));
        let units = SourceLengthUnits::new(&overlay, &index);
        let dense_units = SourceLengthUnits::new(&materialized, &index);
        let full = recover_constructive_fragments_with_units(
            &materialized,
            &index,
            &dense_units,
            &crate::brep::manifold_solid_ids(&materialized),
        )?;
        let scoped =
            recover_constructive_fragments_with_units(&overlay, &index, &units, &tool_ids)?;
        let expected = full
            .into_iter()
            .filter(|fragment| tool_ids.contains(&source_solid_id(&fragment.source)))
            .collect::<Vec<_>>();
        assert_ne!(expected.len(), 0);
        assert_eq!(scoped, expected);
        assert_eq!(
            recover_constructive_fragments_with_units(&overlay, &index, &units, &[])?.len(),
            0
        );
        Ok(())
    }

    const fn test_source_in(data_section: usize, solid_id: u64) -> SourceEntity {
        SourceEntity {
            data_section,
            ordinal: 0,
            id: solid_id,
        }
    }

    const fn test_source(solid_id: u64) -> SourceEntity { test_source_in(0, solid_id) }

    fn qualified_fragment_in(data_section: usize, fragment: CadFragment) -> SourceCadFragment {
        SourceCadFragment {
            source_solid: test_source_in(data_section, source_solid_id(&fragment.source)),
            fragment,
        }
    }

    fn qualified_fragment(fragment: CadFragment) -> SourceCadFragment {
        qualified_fragment_in(0, fragment)
    }

    fn report_with_unrecovered(solid_ids: &[u64]) -> CompleteIr {
        let solids = solid_ids
            .iter()
            .map(|&solid_id| SourceSolidSummary {
                source: test_source(solid_id),
                faces: 0,
                edges: 0,
                closure_entities: 0,
            })
            .collect::<Vec<_>>();
        CompleteIr {
            schema: COMPLETE_IR_SCHEMA,
            surface_signature_summaries: Vec::new(),
            instance_pattern_diagnostics: Vec::new(),
            solid_extrusions: Vec::new(),
            solid_lofts: Vec::new(),
            solid_revolutions: Vec::new(),
            radial_slot_revolutions: Vec::new(),
            solid_sweeps: Vec::new(),
            periodic_chains: Vec::new(),
            boundary_feature_composites: Vec::new(),
            edge_treatment_composites: Vec::new(),
            screw_groove_composites: Vec::new(),
            same_domain_normalized_solids: Vec::new(),
            native_constructive_solids: Vec::new(),
            clipped_coaxial_solids: Vec::new(),
            formed_sheet_patch_solids: Vec::new(),
            extrusion_core_unions: Vec::new(),
            kernel_recovery_failures: Vec::new(),
            kernel_source_load: None,
            unrecovered_solids: solids.clone(),
            body_scan: BodyScanSummary { solids },
            body_count: solid_ids.len(),
            source_boundary_verified_solids: Vec::new(),
            source_orientation_reconciled_solids: Vec::new(),
            constructively_recovered_solid_count: 0,
            semantically_recovered_solid_count: 0,
            unrecovered_solid_count: solid_ids.len(),
        }
    }

    fn build_state_with_unrecovered(solid_ids: &[u64]) -> CompleteIrBuildState {
        let report = report_with_unrecovered(solid_ids);
        let body_scan = report.body_scan.solids;
        let recovery = WholeSolidRecoveryState::new(&body_scan);
        CompleteIrBuildState {
            surface_signature_summaries: report.surface_signature_summaries,
            instance_pattern_diagnostics: report.instance_pattern_diagnostics,
            body_scan,
            recovery,
            direct_candidates: BTreeMap::new(),
        }
    }

    fn apply_test_kernel_recovery<F>(solid_ids: &[u64], mut recover: F) -> CompleteIr
    where F: FnMut(u64) -> Result<Option<CadFragment>> {
        let mut build = build_state_with_unrecovered(solid_ids);
        let failures = apply_kernel_recovery(
            &mut build.recovery,
            |source, _| {
                recover(source.id)
                    .map(|candidate| candidate.map(KernelRecoveryCandidate::structural))
            },
            false,
        );
        build.finish(KERNEL_COMPLETE_IR_SCHEMA, failures, None)
    }

    fn constructive_fragment(solid_id: u64, boxes: usize) -> Result<CadFragment> {
        if boxes == 0 {
            bail!("test fragment requires at least one box");
        }
        let mut model = CadModel::new();
        let children = (0..boxes)
            .map(|_| {
                model.add_node(CadNode::Primitive(Primitive::Box {
                    size_mm: [1.0, 1.0, 1.0],
                }))
            })
            .collect::<Vec<_>>();
        let root = if children.len() == 1 {
            children[0]
        } else {
            model.add_node(CadNode::Assembly { children })
        };
        model.add_root(root)?;
        Ok(CadFragment {
            source: CadFragmentSource::SolidExtrusion {
                solid_id,
                cap_face_ids: [1, 2],
                side_face_ids: Vec::new(),
            },
            model,
            root,
        })
    }

    struct SummaryOnlyKernel {
        summary: crate::cad_kernel::KernelSummary,
    }

    impl CadKernel for SummaryOnlyKernel {
        type Evaluated = crate::cad_kernel::KernelSummary;

        fn for_source_recovery(&self, _: f64) -> Self {
            Self {
                summary: self.summary,
            }
        }

        fn evaluate(&self, _: &CadModel, _: NodeId) -> Result<Self::Evaluated> { Ok(self.summary) }

        fn summarize(&self, evaluated: &Self::Evaluated) -> crate::cad_kernel::KernelSummary {
            *evaluated
        }

        fn supports_step_export(&self) -> bool { false }

        fn to_step(&self, _: &Self::Evaluated) -> Result<String> {
            bail!("kernel replay must not export and reparse a previously evaluated solid")
        }
    }

    #[test]
    fn kernel_replay_admits_single_native_solid_without_step_roundtrip() -> Result<()> {
        use crate::cad_kernel::KernelSummary;
        let fragment = constructive_fragment(12, 1)?;
        for (summary, expected) in [
            (
                KernelSummary {
                    geometrically_consistent: true,
                    shells: 1,
                    faces: 6,
                },
                true,
            ),
            (
                KernelSummary {
                    geometrically_consistent: true,
                    shells: 0,
                    faces: 0,
                },
                false,
            ),
            (
                KernelSummary {
                    geometrically_consistent: true,
                    shells: 1,
                    faces: 0,
                },
                false,
            ),
            (
                KernelSummary {
                    geometrically_consistent: true,
                    shells: 2,
                    faces: 12,
                },
                false,
            ),
            (
                KernelSummary {
                    geometrically_consistent: false,
                    shells: 1,
                    faces: 6,
                },
                false,
            ),
        ] {
            let kernel = SummaryOnlyKernel { summary };
            assert_eq!(kernel_replay_is_single_solid(&kernel, &fragment)?, expected);
        }
        Ok(())
    }

    fn test_treatment_evidence(
        solid_id: u64,
        treatment_face_id: u64,
    ) -> crate::edge_treatments::EdgeTreatmentEvidence {
        use crate::edge_treatments::{
            EdgeTreatmentCarrier, EdgeTreatmentEvidence, EdgeTreatmentEvidenceStrength,
            EdgeTreatmentKind, EdgeTreatmentVirtualEdge,
        };
        EdgeTreatmentEvidence {
            solid_id,
            treatment_face_id,
            kind: EdgeTreatmentKind::PlanarChamfer,
            strength: EdgeTreatmentEvidenceStrength::AnalyticTangency,
            carrier_pair_unique: true,
            treatment_support: "plane".to_owned(),
            carriers: [
                EdgeTreatmentCarrier {
                    face_id: treatment_face_id + 1,
                    support: "plane".to_owned(),
                    shared_edge_ids: vec![treatment_face_id + 10],
                },
                EdgeTreatmentCarrier {
                    face_id: treatment_face_id + 2,
                    support: "plane".to_owned(),
                    shared_edge_ids: vec![treatment_face_id + 11],
                },
            ],
            inferred_radius_mm: None,
            inferred_setbacks_mm: Some([0.5, 0.5]),
            first_setback_carrier_normal: Some([1.0, 0.0, 0.0]),
            inferred_angle_rad: Some(std::f64::consts::FRAC_PI_4),
            carrier_angle_rad: std::f64::consts::FRAC_PI_2,
            virtual_edge: EdgeTreatmentVirtualEdge::Segment {
                start_mm: [0.0, 0.0, 0.0],
                end_mm: [0.0, 0.0, 1.0],
            },
            max_boundary_residual_mm: 1.0e-8,
        }
    }

    fn reciprocal_chamfer_candidate_ring(
        solid_id: u64,
        count: u32,
    ) -> Vec<crate::edge_treatments::EdgeTreatmentEvidence> {
        use crate::edge_treatments::EdgeTreatmentVirtualEdge;
        (0..count)
            .map(|i| {
                let mut item = test_treatment_evidence(solid_id, u64::from(i));
                let previous = (i + count - 1) % count;
                let next = (i + 1) % count;
                item.carriers[0].face_id = u64::from(previous);
                item.carriers[0].shared_edge_ids = vec![100 + u64::from(previous)];
                item.carriers[1].face_id = u64::from(next);
                item.carriers[1].shared_edge_ids = vec![100 + u64::from(i)];
                let angle = std::f64::consts::TAU * f64::from(i) / f64::from(count);
                let (sine, cosine) = angle.sin_cos();
                item.virtual_edge = EdgeTreatmentVirtualEdge::Segment {
                    start_mm: [cosine, sine, 0.0],
                    end_mm: [cosine, sine, 1.0],
                };
                item
            })
            .collect()
    }

    #[test]
    fn reciprocal_planar_profile_ring_retains_all_host_faces_not_arbitrary_chamfers() {
        let mut candidates = reciprocal_chamfer_candidate_ring(42, 8);
        let ordinary = test_treatment_evidence(42, 99);
        candidates.push(ordinary.clone());
        // Reused raw entity numbers in a different solid do not connect rings.
        let other_solid = test_treatment_evidence(43, 2);
        candidates.push(other_solid.clone());
        assert_eq!(
            select_replayable_treatments(candidates),
            [ordinary, other_solid]
        );
    }

    #[test]
    fn reciprocal_planar_profile_ring_does_not_discard_nonuniform_or_open_chamfer_sets() {
        let ring = reciprocal_chamfer_candidate_ring(42, 8);
        let mut unequal = ring.clone();
        unequal[0].inferred_setbacks_mm = Some([0.2, 0.2]);
        assert_eq!(select_replayable_treatments(unequal.clone()), unequal);
        let mut open = ring.clone();
        open.pop();
        assert_eq!(select_replayable_treatments(open.clone()), open);
        let mut unrelated_edge = ring.clone();
        unrelated_edge[0].carriers[0].shared_edge_ids = vec![999];
        assert_eq!(
            select_replayable_treatments(unrelated_edge.clone()),
            unrelated_edge
        );
        let mut reverse = ring;
        if let crate::edge_treatments::EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } =
            &mut reverse[0].virtual_edge
        {
            std::mem::swap(start_mm, end_mm);
        }
        reverse.reverse();
        assert_eq!(select_replayable_treatments(reverse).len(), 0);
    }

    #[test]
    fn supplier_chamfer_micron_setback_drift_preserves_both_dimensions() -> Result<()> {
        let mut evidence = test_treatment_evidence(42, 77);
        evidence.inferred_setbacks_mm = Some([0.5, 0.506_7]);
        let (profile, edge) = replayable_edge_treatment(&evidence)
            .ok_or_else(|| anyhow::anyhow!("6.7 micrometre difference must replay"))?;
        assert_eq!(
            profile,
            EdgeTreatmentProfile::CarrierChamfer {
                first_carrier_normal: [1.0, 0.0, 0.0],
                second_setback_mm: 0.506_7,
            }
        );
        assert_eq!(edge.radius_mm, 0.5);
        evidence.inferred_setbacks_mm = Some([0.5, 0.500_000_01]);
        let (profile, edge) = replayable_edge_treatment(&evidence)
            .context("sub-tolerance setback asymmetry must be preserved")?;
        assert_eq!(
            profile,
            EdgeTreatmentProfile::CarrierChamfer {
                first_carrier_normal: [1.0, 0.0, 0.0],
                second_setback_mm: 0.500_000_01,
            }
        );
        assert_eq!(edge.radius_mm, 0.5);
        evidence.inferred_setbacks_mm = Some([0.5, 0.510_1]);
        assert!(replayable_edge_treatment(&evidence).is_none());
        evidence.inferred_setbacks_mm = Some([0.5, f64::NAN]);
        assert!(replayable_edge_treatment(&evidence).is_none());
        Ok(())
    }

    #[test]
    fn authored_conical_chamfers_are_forward_replayable() -> Result<()> {
        let input = crate::test_fixtures::MULTI_SPLIT_RINGS;
        let families = crate::test_fixtures::authored_ring_families(input, 2)?;
        let evidence = crate::detect_edge_treatment_evidence_bytes(input)?;
        let selected = select_replayable_treatments(evidence);
        for (face, setback) in families[0]
            .iter()
            .map(|item| (item.treatment_face_id, 0.25))
            .chain(
                families[2]
                    .iter()
                    .map(|item| (item.treatment_face_id, 0.35)),
            )
        {
            let item = selected
                .iter()
                .find(|item| item.treatment_face_id == face)
                .with_context(|| format!("authored chamfer #{face} was not selected"))?;
            let (profile, edge) = replayable_edge_treatment(item)
                .with_context(|| format!("no replay profile for #{face}"))?;
            assert_eq!(profile, EdgeTreatmentProfile::Chamfer);
            assert!((edge.radius_mm - setback).abs() <= 1.0e-9);
            assert!(matches!(edge.selector, EdgeSelector::Circle { .. }));
        }
        Ok(())
    }

    #[test]
    fn replayed_edge_treatments_are_first_class_composites() -> Result<()> {
        let solid_id = 42;
        let evidence = test_treatment_evidence(solid_id, 77);
        let fragment = replay_edge_treatments(
            constructive_fragment(solid_id, 1)?,
            solid_id,
            vec![(
                &evidence,
                EdgeTreatmentProfile::Chamfer,
                EdgeTreatmentEdge {
                    selector: EdgeSelector::Segment {
                        start_mm: [0.0, 0.0, 0.0],
                        end_mm: [0.0, 0.0, 1.0],
                    },
                    radius_mm: 0.5,
                },
            )],
        )?;
        assert_eq!(
            fragment.source,
            CadFragmentSource::EdgeTreatmentComposite {
                solid_id,
                treatment_face_ids: vec![77],
            }
        );
        assert!(matches!(
            fragment.model.node(fragment.root)?,
            CadNode::EdgeTreatment { .. }
        ));
        assert_eq!(
            fragment.model.provenance[&fragment.root].source_entity_ids,
            vec![solid_id, 77]
        );
        Ok(())
    }

    #[test]
    fn coupled_replay_retains_bounded_arcs_and_an_atomic_treatment_node() -> Result<()> {
        let mut first = test_treatment_evidence(42, 77);
        first.kind = crate::edge_treatments::EdgeTreatmentKind::ToroidalFillet;
        first.inferred_radius_mm = Some(0.2);
        first.virtual_edge = crate::edge_treatments::EdgeTreatmentVirtualEdge::Circle {
            center_mm: [0.0; 3],
            normal: [0.0, 0.0, 1.0],
            radius_mm: 2.0,
        };
        let mut second = test_treatment_evidence(42, 78);
        second.kind = crate::edge_treatments::EdgeTreatmentKind::CylindricalFillet;
        second.inferred_radius_mm = Some(0.2);
        let replay = [&first, &second]
            .into_iter()
            .map(|e| {
                let (profile, edge) =
                    replayable_edge_treatment(e).context("missing replayable treatment")?;
                Ok((e, profile, edge))
            })
            .collect::<Result<Vec<_>>>()?;
        let arc = EdgeSelector::CircleArc {
            center_mm: [0.0; 3],
            normal: [0.0, 0.0, 1.0],
            radius_mm: 2.0,
            start_mm: [2.0, 0.0, 0.0],
            sweep_rad: std::f64::consts::FRAC_PI_2,
        };
        let segment = EdgeSelector::Segment {
            start_mm: [0.0, 2.0, 0.0],
            end_mm: [-1.0, 2.0, 0.0],
        };
        let fragment = replay_grouped_edge_treatments(
            constructive_fragment(42, 1)?,
            42,
            replay,
            vec![crate::kernel_topology::CoupledTreatmentReplay {
                selectors: vec![(78, segment.clone()), (77, arc.clone())],
                junction_faces: Vec::new(),
            }],
        )?;
        let CadNode::EdgeTreatment { edges, profile, .. } = fragment.model.node(fragment.root)?
        else {
            bail!("missing atomic treatment node");
        };
        assert_eq!(*profile, EdgeTreatmentProfile::Round);
        assert_eq!(edges.len(), 2);
        assert_eq!(edges[0].selector, arc);
        assert_eq!(edges[1].selector, segment);
        assert_eq!(
            fragment.model.provenance[&fragment.root].source_entity_ids,
            vec![42, 77, 78]
        );
        Ok(())
    }

    fn boundary_reduction_step(solid_id: u64) -> Result<(u64, LocalReductionStep)> {
        let member = BoundaryFeatureInstanceEvidence {
            face_ids: vec![10],
            center_mm: [0.0; 3],
            normalized_quarter: 0,
            interface_bound_ids: vec![11],
        };
        Ok((
            solid_id,
            LocalReductionStep::BoundaryFeature(RecoveredBoundaryFeatureFamily {
                pass_index: 0,
                polarity: FeaturePolarity::Subtractive,
                tool: constructive_fragment(99, 1)?,
                source_member: member.clone(),
                members: vec![member],
                original_source_ids: true,
                overlap_qualified: false,
                interface_plane: None,
                overlap_order_proven: false,
            }),
        ))
    }

    fn descriptive_fragment(solid_id: u64, boxes: usize) -> Result<CadFragment> {
        if boxes == 0 {
            bail!("test fragment requires at least one box");
        }
        let mut model = CadModel::new();
        let children = (0..boxes)
            .map(|_| {
                model.add_node(CadNode::Primitive(Primitive::Box {
                    size_mm: [1.0, 1.0, 1.0],
                }))
            })
            .collect::<Vec<_>>();
        let root = if children.len() == 1 {
            children[0]
        } else {
            model.add_node(CadNode::Assembly { children })
        };
        model.add_root(root)?;
        Ok(CadFragment {
            source: CadFragmentSource::PeriodicChain { solid_id, sites: 2 },
            model,
            root,
        })
    }

    fn extrusion_core_union_fragment(solid_id: u64) -> Result<CadFragment> {
        let mut model = CadModel::new();
        let root = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [1.0, 1.0, 1.0],
        }));
        model.add_root(root)?;
        Ok(CadFragment {
            source: CadFragmentSource::ExtrusionCoreUnion {
                solid_id,
                cap_face_ids: vec![[1, 2], [3, 4]],
            },
            model,
            root,
        })
    }

    #[test]
    fn parser_only_boss_still_recovers_the_constructive_feature_composite() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/boundary_boss_extrusion.step");
        let report = recover_complete_ir_bytes(input)?;
        assert_eq!(report.schema, COMPLETE_IR_SCHEMA);
        assert_eq!(report.body_count, 1);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        assert_eq!(report.semantically_recovered_solid_count, 1);
        assert_eq!(report.unrecovered_solid_count, 0);
        let [composite] = report.boundary_feature_composites.as_slice() else {
            bail!("parser-only recovery lost its proven boss feature");
        };
        assert!(matches!(
            composite.fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                passes: 1,
                feature_families: 1,
                feature_instances: 1,
                ..
            }
        ));
        composite.fragment.model.validate()?;
        Ok(())
    }

    #[test]
    fn parser_only_nested_boss_preserves_two_proven_fixed_point_passes() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/boundary_boss_nested.step");
        let report = recover_complete_ir_bytes(input)?;
        assert_eq!(report.schema, COMPLETE_IR_SCHEMA);
        assert_eq!(report.body_count, 1);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        assert_eq!(report.unrecovered_solid_count, 0);
        let [composite] = report.boundary_feature_composites.as_slice() else {
            bail!("nested boss lost its parser-only boundary composite");
        };
        assert!(matches!(
            composite.fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                passes: 2,
                feature_families: 2,
                feature_instances: 2,
                ..
            }
        ));
        composite.fragment.model.validate()?;
        Ok(())
    }

    #[test]
    fn parser_peel_journal_is_atomic_and_keeps_original_step_immutable() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/boundary_boss_extrusion.step");
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let entities = &exchange.data[0].entities;
        let original = entities.clone();
        let index = step_p21::graph::build_index(entities);
        let report = crate::planar_features::diagnose_boundary_features(entities);
        let selected = crate::planar_features::leaf_feature_family_indices(&report.families);
        assert_eq!(selected.len(), 1);
        let plan = crate::planar_features::plan_boundary_feature_family_peel(
            entities, &index, &report, &selected,
        )?;
        assert_eq!(plan.stats.families, 1);
        assert_eq!(plan.stats.faces_removed_from_shells, 5);
        assert_eq!(plan.stats.interface_bounds_healed, 1);

        let mut journal = ParserPeelJournal::default();
        let mut projected = EntityOverlay::new(entities);
        assert!(!journal.commit(Vec::new(), &plan, &mut projected, &index)?);

        let mut invalid = plan.clone();
        invalid.host_bound_removals[0].bound_ids.push(u64::MAX);
        assert!(
            journal
                .commit(
                    vec![boundary_reduction_step(7)?],
                    &invalid,
                    &mut projected,
                    &index
                )
                .is_err()
        );
        assert!(
            projected
                .iter()
                .zip(entities)
                .all(|(a, b)| std::ptr::eq(a, b))
        );
        let mut stale_index = index.clone();
        stale_index.insert(
            plan.host_bound_removals[0].host_face_id,
            index[&plan.shell_face_removals[0].shell_id],
        );
        assert!(
            journal
                .commit(
                    vec![boundary_reduction_step(7)?],
                    &plan,
                    &mut projected,
                    &stale_index
                )
                .is_err()
        );
        assert!(
            projected
                .iter()
                .zip(entities)
                .all(|(a, b)| std::ptr::eq(a, b))
        );
        assert_eq!(journal.replay.len(), 0);

        assert!(journal.commit(
            vec![boundary_reduction_step(7)?],
            &plan,
            &mut projected,
            &index
        )?);
        assert_eq!(journal.boundary_features(7).len(), 1);
        assert_eq!(journal.next_boundary_pass_index(), 1);
        assert_eq!(entities, &original);
        let shell = plan.shell_face_removals[0].shell_id;
        let host = plan.host_bound_removals[0].host_face_id;
        let original_shell = crate::brep::ref_list_param(shell, 1, entities, &index)
            .ok_or_else(|| anyhow::anyhow!("source shell unreadable"))?;
        let projected_shell = crate::brep::ref_list_param(shell, 1, &projected, &index)
            .ok_or_else(|| anyhow::anyhow!("projected shell unreadable"))?;
        let original_host = crate::brep::ref_list_param(host, 1, entities, &index)
            .ok_or_else(|| anyhow::anyhow!("source host unreadable"))?;
        let projected_host = crate::brep::ref_list_param(host, 1, &projected, &index)
            .ok_or_else(|| anyhow::anyhow!("projected host unreadable"))?;
        assert_eq!(original_shell.len(), projected_shell.len() + 5);
        assert_eq!(original_host.len(), projected_host.len() + 1);
        assert!(
            journal
                .commit(
                    vec![boundary_reduction_step(7)?],
                    &plan,
                    &mut projected,
                    &index
                )
                .is_err()
        );

        assert_eq!(journal.boundary_features(7).len(), 1);
        Ok(())
    }

    #[test]
    fn recovery_state_unifies_selection_and_unresolved_tracking() -> Result<()> {
        let report = report_with_unrecovered(&[7, 8]);
        let mut state = WholeSolidRecoveryState::new(&report.body_scan.solids);
        assert_eq!(
            state.constructively_unresolved_sources(),
            BTreeSet::from([test_source(7), test_source(8)])
        );

        assert_eq!(
            state.add_candidates([qualified_fragment(descriptive_fragment(7, 1)?)])?,
            1
        );
        assert_eq!(
            state.constructively_unresolved_sources(),
            BTreeSet::from([test_source(7), test_source(8)])
        );
        assert_eq!(
            state.semantically_unrecovered_sources(),
            BTreeSet::from([test_source(8)])
        );

        assert_eq!(
            state.add_candidates([qualified_fragment(constructive_fragment(7, 4)?)])?,
            1
        );
        assert_eq!(
            state.constructively_unresolved_sources(),
            BTreeSet::from([test_source(8)])
        );
        let revision = state.revision;

        assert_eq!(
            state.add_candidates([qualified_fragment(constructive_fragment(7, 6)?)])?,
            0
        );
        assert_eq!(state.revision, revision);
        assert_eq!(
            state.add_candidates([qualified_fragment(constructive_fragment(7, 1)?)])?,
            1
        );
        assert!(state.revision > revision);
        assert_eq!(
            state.selected_fragments()[&test_source(7)]
                .model
                .complexity_score(state.selected_fragments()[&test_source(7)].root)?,
            1
        );
        Ok(())
    }

    #[test]
    fn source_boundary_verified_candidate_outranks_cheaper_structural_guess() -> Result<()> {
        let report = report_with_unrecovered(&[7]);
        let mut state = WholeSolidRecoveryState::new(&report.body_scan.solids);
        let verified = constructive_fragment(7, 5)?;
        let expected_complexity = verified.model.complexity_score(verified.root)?;
        state.add_candidates([qualified_fragment(constructive_fragment(7, 1)?)])?;
        let failures = apply_kernel_recovery(
            &mut state,
            |_, ceiling| {
                assert_eq!(
                    ceiling, None,
                    "structural guess cannot prune certified evidence"
                );
                Ok(Some(KernelRecoveryCandidate {
                    fragment: verified.clone(),
                    boundary_verification: BoundaryVerification::Original,
                }))
            },
            true,
        );
        assert!(failures.is_empty(), "{failures:?}");
        assert!(matches!(
            state.selected[&test_source(7)].boundary_verification,
            BoundaryVerification::Original
        ));
        assert_eq!(
            state.selected[&test_source(7)].complexity,
            expected_complexity
        );
        let failures = apply_kernel_recovery(
            &mut state,
            |_, ceiling| {
                assert_eq!(ceiling, Some(expected_complexity));
                Ok(None)
            },
            true,
        );
        assert!(failures.is_empty(), "{failures:?}");
        // A later unverified shortcut cannot displace an exact proven body.
        state.add_candidates([qualified_fragment(constructive_fragment(7, 1)?)])?;
        assert_eq!(
            state.selected[&test_source(7)].complexity,
            expected_complexity
        );
        Ok(())
    }

    #[test]
    fn recovery_state_keeps_same_local_id_from_distinct_data_sections() -> Result<()> {
        let body_scan = vec![
            SourceSolidSummary {
                source: test_source_in(0, 7),
                faces: 0,
                edges: 0,
                closure_entities: 0,
            },
            SourceSolidSummary {
                source: test_source_in(1, 7),
                faces: 0,
                edges: 0,
                closure_entities: 0,
            },
        ];
        let mut state = WholeSolidRecoveryState::new(&body_scan);
        assert_eq!(
            state.add_candidates([
                qualified_fragment_in(0, constructive_fragment(7, 1)?),
                qualified_fragment_in(1, constructive_fragment(7, 1)?),
            ])?,
            2
        );
        assert_eq!(state.selected_fragments().len(), 2);
        assert!(state.semantically_unrecovered_sources().is_empty());
        assert!(
            state
                .selected_fragments()
                .contains_key(&test_source_in(0, 7))
        );
        assert!(
            state
                .selected_fragments()
                .contains_key(&test_source_in(1, 7))
        );
        Ok(())
    }

    #[test]
    fn recovery_state_rejects_candidate_for_unknown_solid() -> Result<()> {
        let report = report_with_unrecovered(&[7]);
        let mut state = WholeSolidRecoveryState::new(&report.body_scan.solids);
        let result = state.add_candidates([qualified_fragment(constructive_fragment(8, 1)?)]);
        let Err(error) = result else {
            bail!("unknown source solid unexpectedly succeeded");
        };
        assert!(error.to_string().contains("missing source solid"));
        Ok(())
    }

    const DUPLICATE_SOLID_ID_MULTI_DATA: &[u8] = br"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('duplicate-id regression'),'1');
FILE_NAME('duplicate.step','2026-11-02T00:00:00',(''),(''),'step-redox','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=MANIFOLD_SOLID_BREP('',#2);
#2=CLOSED_SHELL('',());
ENDSEC;
DATA;
#1=MANIFOLD_SOLID_BREP('',#2);
#2=CLOSED_SHELL('',());
ENDSEC;
END-ISO-10303-21;
";

    #[test]
    fn duplicate_solid_ids_in_distinct_data_sections_remain_distinct_sources() -> Result<()> {
        let report = recover_complete_ir_bytes(DUPLICATE_SOLID_ID_MULTI_DATA)?;
        assert_eq!(report.schema, COMPLETE_IR_SCHEMA);
        assert_eq!(report.body_count, 2);
        assert_eq!(report.unrecovered_solid_count, 2);
        let sources = report
            .body_scan
            .solids
            .iter()
            .map(|solid| solid.source)
            .collect::<Vec<_>>();
        assert_eq!(
            sources,
            vec![
                SourceEntity {
                    data_section: 0,
                    ordinal: 0,
                    id: 1,
                },
                SourceEntity {
                    data_section: 1,
                    ordinal: 0,
                    id: 1,
                },
            ]
        );
        assert_eq!(
            report
                .unrecovered_solids
                .iter()
                .map(|solid| solid.source)
                .collect::<Vec<_>>(),
            sources
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn kernel_complete_ir_handles_duplicate_solid_ids_across_data_sections() -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let report = recover_complete_ir_with_kernel_bytes(DUPLICATE_SOLID_ID_MULTI_DATA, &kernel)?;
        assert_eq!(report.schema, KERNEL_COMPLETE_IR_SCHEMA);
        assert_eq!(report.body_count, 2);
        assert_eq!(report.unrecovered_solid_count, 2);
        let evidence = report
            .kernel_source_load
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("kernel v14 omitted source-load evidence"))?;
        assert_eq!(evidence.sections.len(), 2);
        assert_eq!(evidence.solids.len(), 2);
        assert_eq!(
            evidence
                .solids
                .iter()
                .map(|solid| (solid.source.data_section, solid.source.id))
                .collect::<Vec<_>>(),
            vec![(0, 1), (1, 1)]
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn kernel_reuses_qualified_direct_candidates_for_distinct_complete_data_sections() -> Result<()>
    {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let box_exchange = |size_mm, unit: &str| -> Result<Exchange> {
            let mut model = CadModel::new();
            let root = model.add_node(CadNode::Primitive(Primitive::Box { size_mm }));
            model.add_root(root)?;
            let step = kernel.to_step(&kernel.evaluate(&model, root)?)?;
            anyhow::ensure!(
                step.contains("SI_UNIT(.MILLI.,.METRE.)"),
                "export length unit"
            );
            let step = step.replace("SI_UNIT(.MILLI.,.METRE.)", unit);
            Ok(monstertruck_io::step::load::ParsedStepSource::parse(step.as_bytes())?.exchange)
        };
        let mut exchange = box_exchange([2.0, 3.0, 4.0], "SI_UNIT(.MILLI.,.METRE.)")?;
        exchange
            .data
            .extend(box_exchange([2.0, 3.0, 4.0], "SI_UNIT(.CENTI.,.METRE.)")?.data);
        let build = recover_complete_ir_build_state(
            &exchange,
            ReducedBrepMutationMode::KernelOwned,
            None,
            SourceScope::Document,
        )?;
        let sources = build
            .recovery
            .source_solids
            .iter()
            .copied()
            .collect::<Vec<_>>();
        let [first, second] = sources.as_slice() else {
            bail!("expected two source boxes")
        };
        assert_eq!(first.id, second.id);
        assert_ne!(first.data_section, second.data_section);
        for source in &sources {
            let entities = &exchange.data[source.data_section].entities;
            let index = step_p21::graph::build_index(entities);
            let direct = recover_constructive_fragments_from_entities_with_index(entities, &index)?;
            assert_eq!(build.direct_candidates[source], direct);
            assert_ne!(direct.len(), 0);
        }
        let report = recover_complete_ir_with_kernel_bytes(
            crate::write_exchange(&exchange)?.as_bytes(),
            &kernel,
        )?;
        assert_eq!(report.source_boundary_verified_solids, sources);
        assert_eq!(report.constructively_recovered_solid_count, 2);
        let fragments = report.selected_fragments().collect::<Vec<_>>();
        assert_eq!(fragments.len(), 2);
        for selected in fragments {
            let shape = kernel.evaluate(&selected.fragment.model, selected.fragment.root)?;
            let own = selected.source_solid;
            let other = if own == *first { *second } else { *first };
            assert!(rebuilt_kernel_boundary_matches_source(
                &kernel,
                &shape,
                own.id,
                &exchange.data[own.data_section].entities
            )?);
            assert!(!rebuilt_kernel_boundary_matches_source(
                &kernel,
                &shape,
                other.id,
                &exchange.data[other.data_section].entities
            )?);
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn assert_boss_native_edit(
        document: &monstertruck_io::step::load::ResolvedStepDocument,
        source: SourceEntity,
        provenance: &KernelTopologyProvenance,
        edited: &crate::kernel_topology::KernelEditedSourceEvidence,
    ) -> Result<()> {
        let original_face_count = document
            .import_solid(source.data_section, source.id)?
            .solid
            .boundaries
            .iter()
            .map(|shell| shell.faces.len())
            .sum::<usize>();
        assert_eq!(edited.source, source);
        assert_eq!(edited.boundary_shells, 1);
        assert_eq!(edited.faces + 5, original_face_count);
        assert_eq!(
            edited.retained_source_topology.faces.len() + 5,
            provenance.faces.len()
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn kernel_v15_square_boss_peel_has_complete_source_and_kernel_proofs() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/boundary_boss_extrusion.step");
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange,
        )?;
        let source_load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = source_load.solids.as_slice() else {
            bail!("single-boss fixture must import as exactly one source solid");
        };
        let provenance = loaded
            .topology_provenance
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("boss fixture did not retain kernel StableIds"))?;
        let exchange = document.as_ref();
        let section = &exchange.data[loaded.source.data_section];
        let index = step_p21::graph::build_index(&section.entities);
        let shell = crate::brep::manifold_shell(loaded.source.id, &section.entities, &index)
            .ok_or_else(|| anyhow::anyhow!("boss fixture has no solid shell"))?;
        let report = crate::planar_features::diagnose_boundary_features_for_shells_with_index(
            &section.entities,
            &index,
            &HashSet::from([shell]),
        );
        let selected = crate::planar_features::leaf_feature_family_indices(&report.families);
        assert_eq!(
            report
                .families
                .iter()
                .filter(|family| {
                    family.polarity == FeaturePolarity::Additive && family.faces_per_instance == 5
                })
                .count(),
            1,
            "unexpected boss families: {report:?}"
        );
        let targets = LocalRecoveryTargets::from_solids(
            &BTreeSet::from([loaded.source.id]),
            &section.entities,
            &index,
        )?;
        let prepared = prepare_boundary_feature_reduction(
            &section.entities,
            &index,
            &targets,
            &report,
            &selected,
            0,
        )?;
        assert_eq!(
            prepared.family_indices.len(),
            1,
            "boss evidence did not produce exactly one constructive tool: {report:?}"
        );
        let (patch, _) = plan_source_boundary_feature_peel_from_entities(
            loaded.source,
            &section.entities,
            &index,
            &report,
            &prepared.family_indices,
            provenance,
        )?;
        assert_eq!(patch.remove_faces.len(), 5);
        assert_eq!(patch.face_boundary_replacements.len(), 1);
        assert_eq!(patch.require_unused_edges.len(), 4);
        let mut edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        kernel.apply_edited_source_patches(&mut edited, std::slice::from_ref(&patch))?;
        let committed = kernel.inspect_edited_source(&edited)?;
        // Trying to remove the same faces twice must leave the first valid
        // native transaction intact, without export or re-import.
        assert!(
            kernel
                .apply_edited_source_patches(&mut edited, &[patch])
                .is_err()
        );
        assert_eq!(kernel.inspect_edited_source(&edited)?, committed);
        assert_boss_native_edit(
            &document,
            loaded.source,
            provenance,
            &kernel.inspect_edited_source(&edited)?,
        )?;
        let snapshot = kernel.edited_source_to_step(&edited)?;
        let healed_document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(snapshot.as_bytes())?.exchange,
        )?;
        let healed_report =
            kernel.inspect_source_document(&healed_document, SourceScope::Document)?;
        assert_eq!(healed_report.solids.len(), 1);
        let host = recognize_single_healed_host(
            healed_document.as_ref(),
            &kernel,
            None,
            ReplayMode::General,
        )?
        .ok_or_else(|| anyhow::anyhow!("boss peel did not expose an analytic box host"))?;
        assert!(matches!(
            host.source,
            CadFragmentSource::SolidExtrusion { .. }
        ));
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn assert_native_relief_peel(
        kernel: &crate::cad_kernel::monstertruck::MonstertruckKernel,
        bytes: &[u8],
        original_faces: usize,
        healed_faces: usize,
        nested: bool,
    ) -> Result<()> {
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            bail!("expected one native relief solid");
        };
        let provenance = loaded
            .topology_provenance
            .as_ref()
            .context("relief source lacks native identity")?;
        let section = &document.as_ref().data[loaded.source.data_section];
        let index = step_p21::graph::build_index(&section.entities);
        let original = crate::brep::solid_face_ids(loaded.source.id, &section.entities, &index)
            .context("relief source has no faces")?;
        assert_eq!(original.len(), original_faces);
        let targets = LocalRecoveryTargets::from_solids(
            &BTreeSet::from([loaded.source.id]),
            &section.entities,
            &index,
        )?;
        let shells = targets.shell_ids();
        let report = crate::planar_features::diagnose_boundary_features_for_shells_with_index(
            &section.entities,
            &index,
            &shells,
        );
        let prepared = prepare_boundary_feature_reduction(
            &section.entities,
            &index,
            &targets,
            &report,
            &(0..report.families.len()).collect::<Vec<_>>(),
            0,
        )?;
        if nested {
            assert!(
                prepared.steps.iter().any(|(_, step)| {
                    let LocalReductionStep::BoundaryFeature(feature) = step;
                    feature.polarity == FeaturePolarity::Subtractive
                        && feature.tool.model.nodes.iter().any(|node| {
                            matches!(node,
                        CadNode::Extrude { profile, .. } if profile.loops.len() == 2)
                        })
                }),
                "the closed cutter must own the complete inner wire"
            );
        }
        let (patch, plan) = plan_source_boundary_feature_peel_from_entities(
            loaded.source,
            &section.entities,
            &index,
            &report,
            &prepared.family_indices,
            provenance,
        )?;
        let edited = kernel.edit_source_topology(&document, loaded.source, &[patch])?;
        let native = kernel.inspect_edited_source(&edited)?;
        let mut projected = section.entities.clone();
        crate::planar_features::apply_boundary_feature_peel_plan(&mut projected, &index, &plan)?;
        validate_native_peel_projection(
            loaded.source,
            &original,
            &projected,
            &index,
            provenance,
            loaded.boundaries.len(),
            &native,
        )?;
        assert_eq!(native.faces, healed_faces);
        let reduced = kernel.edited_source_reduced_brep(&edited)?;
        assert!(reduced.validate_closed_topology().is_some());
        if healed_faces == 6 {
            assert_ne!(recognize_native_edited_hosts(kernel, &edited)?.len(), 0);
        }
        Ok(())
    }

    /// Closed relief tools with inner wires have hole boundaries that may also be
    /// recognized as subordinate feature hypotheses. A closed extrusion tool
    /// already accounts for these boundaries; do not strand the parent.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn shallow_relief_cohort_peels_complete_tools() -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let (corrupted, _) = crate::test_fixtures::contradictory_strip_senses(
            crate::test_fixtures::TAPERED_RELIEF_ARRAY,
            24,
            10,
        )?;
        let corrupted = crate::write_exchange(&corrupted)?;
        let fixtures: &[(&[u8], usize, usize, bool)] = &[
            (crate::test_fixtures::BATCHED_SPLINE_RELIEFS, 71, 6, false),
            (
                include_bytes!("../validation/fixtures/synthetic_nested_cubic_box.step"),
                16,
                6,
                true,
            ),
            (
                include_bytes!("../validation/fixtures/synthetic_nested_cubic_union.step"),
                29,
                14,
                true,
            ),
            (corrupted.as_bytes(), 130, 10, false),
        ];
        for &(bytes, original_faces, healed_faces, nested) in fixtures {
            assert_native_relief_peel(&kernel, bytes, original_faces, healed_faces, nested)
                .with_context(|| {
                    format!("authored relief peel {original_faces} -> {healed_faces} faces")
                })?;
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_batched_spline_relief_replays_all_instances() -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let bytes = crate::test_fixtures::BATCHED_SPLINE_RELIEFS;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [source] = load.solids.as_slice() else {
            bail!("expected one relief source")
        };
        let entities = &document.as_ref().data[source.source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let proof = SourceRecovery::from_physical(source.source.id, entities, &index, &kernel);
        let fragment = recover_kernel_boundary_feature_fragment(
            &native_peels::ReplayTarget {
                source: source.source,
                proof: proof.as_ref(),
                mode: ReplayMode::General,
            },
            &load,
            &document,
            &kernel,
            &index,
        )?
        .context("native relief did not reconstruct a whole body")?;
        assert!(
            matches!(
                fragment.boundary_verification,
                BoundaryVerification::Original
            ),
            "native source proof refused for {:?}",
            source.source
        );
        let fragment = fragment.fragment;
        assert!(matches!(
            fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                passes: 1,
                feature_families: 9,
                feature_instances: 13,
                ..
            }
        ));
        let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
        let summary = kernel.summarize(&evaluated);
        assert!(summary.is_single_solid(), "{summary:?}");
        assert_eq!(summary.faces, 71);
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(
            kernel.to_step(&evaluated)?.as_bytes(),
        )?
        .exchange;
        let reimported = kernel.resolve_source_exchange(exchange)?;
        let reloaded = kernel.inspect_source_document(&reimported, SourceScope::Document)?;
        assert_eq!(reloaded.solids.len(), 1);
        assert!(reloaded.solids[0].failure.is_none());
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn assert_source_verified_relief(bytes: &[u8]) -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let report = recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(
            report.constructively_recovered_solid_count,
            1,
            "selected: {:?}; failures: {:?}",
            report
                .selected_fragments()
                .map(|candidate| &candidate.fragment.source)
                .collect::<Vec<_>>(),
            report.kernel_recovery_failures
        );
        assert_eq!(report.unrecovered_solid_count, 0);
        assert_eq!(
            report.source_boundary_verified_solids,
            [report.body_scan.solids[0].source]
        );
        let fragments = report.selected_fragments().collect::<Vec<_>>();
        let [body] = fragments.as_slice() else {
            bail!("expected exactly one selected whole-source reconstruction");
        };
        assert!(kernel_replay_is_single_solid(&kernel, &body.fragment)?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_batched_spline_relief_is_admitted_by_complete_ir() -> Result<()> {
        assert_source_verified_relief(crate::test_fixtures::BATCHED_SPLINE_RELIEFS)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_round_at_terminal_shoulder_limit_recovers_exactly() -> Result<()> {
        use crate::cad_ir::{
            CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile, Profile2d,
            RigidTransform,
        };
        use crate::cad_kernel::{CadKernel, monstertruck::MonstertruckKernel};

        let mut model = CadModel::new();
        let section = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![
                [0., 0.],
                [1., 0.],
                [1., 4.9],
                [0.4, 5.5],
                [0., 5.5],
            ])?,
            vector_mm: [0., 0., 6.65],
        });
        let child = model.add_node(CadNode::Transform {
            child: section,
            transform: RigidTransform {
                matrix: [
                    [0., 0., 1., 0.],
                    [1., 0., 0., 0.],
                    [0., 1., 0., 0.],
                    [0., 0., 0., 1.],
                ],
            },
        });
        let root = model.add_node(CadNode::EdgeTreatment {
            child,
            profile: EdgeTreatmentProfile::Round,
            edges: vec![EdgeTreatmentEdge {
                selector: EdgeSelector::Segment {
                    start_mm: [6.65, 0., 5.5],
                    end_mm: [6.65, 0.4, 5.5],
                },
                radius_mm: 0.6,
            }],
        });
        model.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&model, root)?;
        let source = kernel.to_step(&evaluated)?;
        assert_source_verified_relief(source.as_bytes())
    }

    /// The authored oblique rails must be recovered as actual editable
    /// rounds on the peeled host, not merely a pre-rounded extrusion.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_boundary_feature_peel_exposes_treated_host() -> Result<()> {
        assert_authored_oblique_round_relief(1.)
    }

    // Every specimen needs the same independent recovery and replay proof.
    // Keep individual cases as separate tests so failures retain their fixture
    // names and the test runner can schedule them independently.
    #[cfg(feature = "cad-kernel-monstertruck")]
    macro_rules! source_verified_relief_cases {
        ($($name:ident => $fixture:literal),+ $(,)?) => {
            $(
                #[test]
                fn $name() -> Result<()> {
                    assert_source_verified_relief(include_bytes!(concat!("../validation/fixtures/", $fixture)))
                }
            )+
        };
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    source_verified_relief_cases! {
        synthetic_circular_reliefs_is_source_verified => "synthetic_circular_reliefs.step",
        synthetic_translated_circular_reliefs_is_source_verified => "synthetic_translated_circular_reliefs.step",
        synthetic_relief_is_source_verified => "synthetic_relief.step",
        authored_partitioned_cubic_is_source_verified => "synthetic_partitioned_cubic.step",
        authored_multispan_cubic_is_source_verified => "synthetic_multispan_cubic.step",
    }

    /// A through-slot crosses two host stations. A planar core must not
    /// be admitted as a replacement for the shallow polynomial features.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn authored_polynomial_crossings_and_core_exclusion_are_source_verified() -> Result<()> {
        use crate::cad_ir::Curve2d;
        use crate::profile_curves::RecoveredProfileCurve;
        let bytes =
            include_bytes!("../validation/fixtures/synthetic_polynomial_relief_crossings.step");
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let (report, entities, solid_id) =
            certified_single_source(bytes, &kernel, "shallow polynomial crossings")?;
        assert_eq!(report.body_scan.solids[0].faces, 28);
        let fragment = selected_unique_source_fragment(&report)?;
        assert!(matches!(
            fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                feature_families: 3,
                feature_instances: 3,
                ..
            }
        ));
        let features = crate::planar_features::diagnose_boundary_features(&entities);
        let index = step_p21::graph::build_index(&entities);
        let polynomial = |face| {
            crate::brep::face_surface(face, &entities, &index)
                .and_then(|surface| step_p21::graph::simple_record(&entities[index[&surface]]))
                .is_some_and(|record| record.name == "B_SPLINE_SURFACE_WITH_KNOTS")
        };
        let feature_count = |polarity| {
            features
                .families
                .iter()
                .filter(|family| family.polarity == polarity)
                .flat_map(|family| &family.members)
                .filter(|member| {
                    member
                        .face_ids
                        .iter()
                        .copied()
                        .filter(|&face| polynomial(face))
                        .count()
                        == 2
                })
                .count()
        };
        assert_eq!(feature_count(FeaturePolarity::Additive), 1);
        assert_eq!(feature_count(FeaturePolarity::Subtractive), 2);
        let mut polynomial_tools = 0;
        for node in &fragment.model.nodes {
            if let CadNode::Extrude { profile, vector_mm } = node {
                let splines = profile.loops.iter().flat_map(|ring| &ring.curves).filter(|curve| matches!(curve, Curve2d::BSpline { degree: 3, control_points_mm, weights: None, .. } if control_points_mm.len()==6)).count();
                if splines > 0 {
                    assert_eq!(splines, 2);
                    assert!((crate::math3::norm(*vector_mm) - 0.01).abs() <= 1e-10);
                    polynomial_tools += 1;
                }
            }
        }
        assert_eq!(polynomial_tools, 3);

        let analytic_pairs = crate::detect_extrusion_core_candidates_bytes(bytes)?
            .into_iter()
            .filter(|core| {
                core.profile_loops().flatten().all(|curve| {
                    matches!(
                        curve,
                        RecoveredProfileCurve::Line { .. }
                            | RecoveredProfileCurve::CircleArc { .. }
                    )
                })
            })
            .map(|core| core.cap_face_ids)
            .collect::<Vec<_>>();
        assert!(
            !analytic_pairs.is_empty(),
            "expected analytic core hypotheses for the stepped host"
        );
        assert!(
            crate::cad_recovery::recover_proven_extrusion_core_union_fragment(
                bytes,
                0,
                solid_id,
                &analytic_pairs,
                &kernel,
            )?
            .is_none(),
            "planar cores cannot explain polynomial relief carriers"
        );
        verify_fragment_replay(
            &kernel,
            fragment,
            solid_id,
            &entities,
            "shallow polynomial crossings",
        )
    }

    /// High-cardinality relief recovery with multiple host planes and
    /// both signed feature polarities, independent of any vendor housing.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn large_stepped_relief_array_is_source_verified() -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let bytes = include_bytes!("../validation/fixtures/synthetic_large_stepped_reliefs.step");
        let (report, entities, solid_id) =
            certified_single_source(bytes, &kernel, "large stepped relief array")?;
        assert_eq!(report.body_scan.solids[0].faces, 248);
        let fragment = selected_unique_source_fragment(&report)?;
        assert!(matches!(
            fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                feature_instances: 48,
                ..
            }
        ));
        verify_fragment_replay(
            &kernel,
            fragment,
            solid_id,
            &entities,
            "large stepped relief array",
        )
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_reliefs_recover_boolean_and_curved_hosts() -> Result<()> {
        use crate::cad_ir::{BooleanOp, Curve2d};
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        for (label, bytes, curved_host, turning) in [
            (
                "intersecting planar host",
                include_bytes!("../validation/fixtures/synthetic_boolean_host_reliefs.step")
                    .as_slice(),
                false,
                false,
            ),
            (
                "mixed planar and cylindrical stations",
                include_bytes!("../validation/fixtures/synthetic_mixed_section_relief.step")
                    .as_slice(),
                true,
                false,
            ),
            (
                "nested rounded stations",
                include_bytes!("../validation/fixtures/synthetic_layered_capsule_relief.step")
                    .as_slice(),
                true,
                false,
            ),
            (
                "turning polynomial relief",
                include_bytes!("../validation/fixtures/synthetic_turning_spline_relief.step")
                    .as_slice(),
                false,
                true,
            ),
        ] {
            let (report, entities, solid_id) = certified_single_source(bytes, &kernel, label)?;
            let fragment = selected_unique_source_fragment(&report)?;
            assert!(
                matches!(
                    fragment.source,
                    CadFragmentSource::BoundaryFeatureComposite { .. }
                ),
                "{label}"
            );
            let nodes = &fragment.model.nodes;
            assert!(
                nodes.iter().any(|node| matches!(
                    node,
                    CadNode::Boolean {
                        op: BooleanOp::Difference,
                        ..
                    }
                )),
                "{label}"
            );
            if label == "intersecting planar host" {
                assert!(
                    nodes.iter().any(|node| matches!(
                        node,
                        CadNode::Boolean {
                            op: BooleanOp::Union,
                            ..
                        }
                    )),
                    "{label}"
                );
            }
            let curves = nodes
                .iter()
                .filter_map(|node| {
                    if let CadNode::Extrude { profile, .. } = node {
                        Some(profile)
                    } else {
                        None
                    }
                })
                .flat_map(|profile| &profile.loops)
                .flat_map(|ring| &ring.curves)
                .collect::<Vec<_>>();
            assert_eq!(
                curves
                    .iter()
                    .any(|curve| matches!(curve, Curve2d::CircleArc { .. })),
                curved_host,
                "{label}"
            );
            if turning {
                assert!(curves.iter().any(|curve| matches!(curve, Curve2d::BSpline { degree: 3, control_points_mm, weights: None, .. } if control_points_mm.len() == 7)), "{label}: complete two-span polynomial profile");
            } else {
                assert!(curves.iter().any(|curve| matches!(curve, Curve2d::Bezier { control_points_mm } if control_points_mm.len() == 4)), "{label}");
            }
            verify_fragment_replay(&kernel, fragment, solid_id, &entities, label)?;
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn tapered_reliefs_preserve_editable_loft_hosts_and_tools() -> Result<()> {
        use crate::cad_ir::BooleanOp;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        for (bytes, families, instances, loft_count, positive) in [
            (
                include_bytes!("../validation/fixtures/synthetic_tapered_spline_reliefs.step")
                    .as_slice(),
                2,
                2,
                1,
                true,
            ),
            (
                include_bytes!("../validation/fixtures/synthetic_hollow_tapered_reliefs.step")
                    .as_slice(),
                3,
                3,
                2,
                true,
            ),
            (
                include_bytes!("../validation/fixtures/synthetic_batched_tapered_reliefs.step")
                    .as_slice(),
                9,
                13,
                1,
                false,
            ),
        ] {
            let report = recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
            assert_eq!(report.body_count, 1);
            assert_eq!(report.constructively_recovered_solid_count, 1);
            assert_eq!(report.unrecovered_solid_count, 0);
            assert_eq!(
                report.source_boundary_verified_solids,
                [report.body_scan.solids[0].source]
            );
            let [body] = report.boundary_feature_composites.as_slice() else {
                bail!("tapered host must recover a boundary feature composite");
            };
            assert!(matches!(body.fragment.source,
                CadFragmentSource::BoundaryFeatureComposite { passes: 1, feature_families, feature_instances, .. }
                    if feature_families == families && feature_instances == instances
            ));
            let nodes = &body.fragment.model.nodes;
            assert_eq!(
                nodes
                    .iter()
                    .filter(|node| matches!(node, CadNode::Loft { .. }))
                    .count(),
                loft_count
            );
            assert!(
                nodes
                    .iter()
                    .any(|node| matches!(node, CadNode::Loft { sections } if sections.len() == 4))
            );
            assert!(nodes.iter().any(|node| matches!(
                node,
                CadNode::Boolean {
                    op: BooleanOp::Difference,
                    ..
                }
            )));
            assert_eq!(
                nodes.iter().any(|node| matches!(
                    node,
                    CadNode::Boolean {
                        op: BooleanOp::Union,
                        ..
                    }
                )),
                positive
            );
            assert!(kernel_replay_is_single_solid(&kernel, &body.fragment)?);
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn limiting_hollow_loft_preserves_collapsed_corner_and_circular_bore() -> Result<()> {
        use crate::cad_ir::Curve2d;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let bytes = include_bytes!("../validation/fixtures/synthetic_limiting_hollow_loft.step");
        let report = recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        assert_eq!(report.unrecovered_solid_count, 0);
        assert_eq!(
            report.source_boundary_verified_solids,
            [report.body_scan.solids[0].source]
        );
        let fragments = report.selected_fragments().collect::<Vec<_>>();
        let [body] = fragments.as_slice() else {
            bail!("expected a single recovered hollow loft");
        };
        let lofts = body
            .fragment
            .model
            .nodes
            .iter()
            .filter_map(|node| {
                if let CadNode::Loft { sections } = node {
                    Some(sections)
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        let [sections] = lofts.as_slice() else {
            bail!("limiting hollow solid must contain one editable loft");
        };
        assert_eq!(sections.len(), 2);
        for section in *sections {
            assert_eq!(section.profile.loops.len(), 2);
            assert!(section.profile.loops.iter().any(|ring| matches!(ring.curves.as_slice(), [Curve2d::CircleArc { radius_mm, .. }] if (radius_mm - 0.3).abs() <= 1e-8)));
        }
        assert!(sections.iter().flat_map(|section| &section.profile.loops).flat_map(|ring| &ring.curves).any(|curve| matches!(curve, Curve2d::Line { start_mm, end_mm } if crate::math2::distance(*start_mm, *end_mm) <= 1e-9)));
        assert!(kernel_replay_is_single_solid(&kernel, &body.fragment)?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_spline_reliefs_preserve_local_contact_and_repeated_tools() -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        for (bytes, faces, families, instances) in [
            (
                include_bytes!("../validation/fixtures/synthetic_stepped_spline_relief.step")
                    .as_slice(),
                28,
                4,
                4,
            ),
            (
                include_bytes!("../validation/fixtures/synthetic_blind_spline_recesses.step")
                    .as_slice(),
                21,
                2,
                3,
            ),
        ] {
            let report = recover_complete_ir_with_kernel_bytes(bytes, &kernel)?;
            assert_eq!(report.body_count, 1);
            assert_eq!(report.constructively_recovered_solid_count, 1);
            assert_eq!(report.unrecovered_solid_count, 0);
            assert_eq!(
                report.source_boundary_verified_solids,
                [report.body_scan.solids[0].source]
            );
            let [body] = report.boundary_feature_composites.as_slice() else {
                bail!("spline relief must recover an executable boundary feature composite");
            };
            assert!(matches!(body.fragment.source,
                CadFragmentSource::BoundaryFeatureComposite { passes: 1, feature_families, feature_instances, .. }
                    if feature_families == families && feature_instances == instances
            ));
            let rebuilt = kernel.evaluate(&body.fragment.model, body.fragment.root)?;
            let summary = kernel.summarize(&rebuilt);
            assert!(summary.is_single_solid(), "{summary:?}");
            assert_eq!(summary.faces, faces);
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_blind_spline_recesses_reconcile_only_corrupted_flags() -> Result<()> {
        let (source, corrupted_faces) = crate::test_fixtures::contradictory_strip_senses(
            crate::test_fixtures::BATCHED_SPLINE_RELIEFS,
            13,
            4,
        )?;
        let bytes = crate::write_exchange(&source)?;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let report = recover_complete_ir_with_kernel_bytes(bytes.as_bytes(), &kernel)?;
        let [body] = report.boundary_feature_composites.as_slice() else {
            bail!("blind spline recesses must recover one editable feature composite");
        };
        assert_eq!(report.body_count, 1);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        assert_eq!(report.unrecovered_solid_count, 0);
        assert_eq!(report.source_boundary_verified_solids.len(), 0);
        let [reconciliation] = report.source_orientation_reconciled_solids.as_slice() else {
            bail!("expected an independently verified orientation reconciliation");
        };
        assert_eq!(reconciliation.source, report.body_scan.solids[0].source);
        assert_eq!(
            reconciliation
                .repairs
                .iter()
                .map(|r| r.face_id)
                .collect::<Vec<_>>(),
            corrupted_faces
        );
        assert!(
            reconciliation
                .repairs
                .iter()
                .all(|r| !r.original_same_sense && r.reconciled_same_sense)
        );
        assert!(kernel_replay_is_single_solid(&kernel, &body.fragment)?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn authored_spherical_bosses_and_blind_recesses_are_source_verified() -> Result<()> {
        let bytes = crate::test_fixtures::SPHERICAL_RELIEFS;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let (report, entities, solid_id) =
            certified_single_source(bytes, &kernel, "split spherical reliefs")?;
        let fragment = selected_unique_source_fragment(&report)?;
        assert!(matches!(
            fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                passes: 1,
                feature_families: 6,
                feature_instances: 9,
                ..
            }
        ));
        assert!(
            fragment
                .model
                .nodes
                .iter()
                .any(|node| matches!(node, CadNode::Revolve { .. }))
        );
        verify_fragment_replay(
            &kernel,
            fragment,
            solid_id,
            &entities,
            "split spherical reliefs",
        )
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn authored_tapered_housing_reconciles_only_certified_strip_face_senses() -> Result<()> {
        let (source, corrupted_faces) = crate::test_fixtures::contradictory_strip_senses(
            crate::test_fixtures::TAPERED_RELIEF_ARRAY,
            24,
            10,
        )?;
        let bytes = crate::write_exchange(&source)?;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let report = recover_complete_ir_with_kernel_bytes(bytes.as_bytes(), &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        assert_eq!(report.source_boundary_verified_solids.len(), 0);
        let [reconciliation] = report.source_orientation_reconciled_solids.as_slice() else {
            bail!("expected a distinct orientation-reconciled recovery certificate");
        };
        assert_eq!(reconciliation.source, report.body_scan.solids[0].source);
        assert_eq!(
            reconciliation
                .repairs
                .iter()
                .map(|r| r.face_id)
                .collect::<Vec<_>>(),
            corrupted_faces
        );
        assert!(
            reconciliation
                .repairs
                .iter()
                .all(|r| r.original_same_sense != r.reconciled_same_sense)
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn healed_host_can_use_independently_proven_sectional_recovery() -> Result<()> {
        let bytes = include_bytes!("../validation/fixtures/synthetic_sectional_five.step");
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let host = recognize_single_healed_host(&exchange, &kernel, None, ReplayMode::General)?
            .context("no constructive healed sectional host")?;
        let entities = &exchange.data[0].entities;
        let ids = crate::brep::manifold_solid_ids(entities);
        let &[id] = ids.as_slice() else {
            bail!("expected a single stepped source solid");
        };
        let index = step_p21::graph::build_index(entities);
        let source =
            crate::cad_recovery::SourceRecovery::from_physical(id, entities, &index, &kernel)
                .context("source boundary proof")?;
        let sectional = crate::cad_recovery::sectional::recover(&source, None)?
            .context("independently proven sectional candidate")?;
        assert!(matches!(
            sectional.source,
            CadFragmentSource::SectionalExtrusionUnion { slabs: 5, .. }
                | CadFragmentSource::SectionalExtrusionTransitions { slabs: 5, .. }
        ));
        assert!(
            host.model.complexity_score(host.root)?
                <= sectional.model.complexity_score(sectional.root)?
        );
        let evaluated = kernel.evaluate(&host.model, host.root)?;
        assert!(crate::cad_recovery::rebuilt_kernel_boundary_matches_source(
            &kernel,
            &evaluated,
            id,
            &exchange.data[0].entities
        )?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn verify_native_cap_assembly(
        kernel: &NoSourceSnapshotKernel,
        name: &str,
        bytes: &[u8],
        formed: bool,
        cap_count: usize,
    ) -> Result<()> {
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            bail!("{name}: expected one imported solid");
        };
        let entities = &document.as_ref().data[solid.source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let proof = SourceRecovery::from_physical(solid.source.id, entities, &index, kernel)
            .context("missing original cap-assembly boundary proof")?;
        let mut edited = kernel.edit_source_topology(&document, solid.source, &[])?;
        let mut certified = false;
        for (structural, candidates) in native_host_tiers(kernel, &edited, true) {
            for candidate in candidates? {
                let ids = match &candidate.source {
                    CadFragmentSource::FormedSheetExtrusionUnion { cap_face_ids, .. } if formed => {
                        cap_face_ids
                    }
                    CadFragmentSource::SourceCapExtrusionUnion { cap_face_ids, .. } if !formed => {
                        cap_face_ids
                    }
                    _ => continue,
                };
                assert!(!structural, "material proposals require original proof");
                if ids.len() != cap_count {
                    continue;
                }
                if proof
                    .proves(&candidate.model, candidate.root, None)
                    .unwrap_or(false)
                {
                    certified = true;
                    break;
                }
            }
            if certified {
                break;
            }
        }
        anyhow::ensure!(
            certified,
            "{name}: no native cap assembly reproduced the original boundary"
        );
        let target = native_peels::ReplayTarget {
            source: solid.source,
            proof: Some(&proof),
            mode: ReplayMode::General,
        };
        let direct = recover_unchanged_native_host(kernel, &edited, &target)?
            .with_context(|| format!("{name}: native-only direct recovery failed"))?;
        assert!(matches!(
            direct.boundary_verification,
            BoundaryVerification::Original
        ));
        let recovered = native_peels::Journal::default()
            .finish(
                kernel,
                &mut edited,
                &target,
                native_peels::NextPeel::Boundary,
                None,
            )?
            .with_context(|| format!("{name}: native-only journal recovery failed"))?;
        let evaluated = kernel.evaluate(&recovered.model, recovered.root)?;
        assert!(proof.matches_evaluated_boundary(&evaluated)?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_journal_certifies_cap_assemblies_without_intermediate_step() -> Result<()> {
        let kernel = NoSourceSnapshotKernel(
            crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard(),
            true,
        );
        let cases: &[(&str, &[u8], bool, usize)] = &[
            (
                "two-cap sheet",
                include_bytes!("../validation/fixtures/synthetic_double_bend.step"),
                false,
                2,
            ),
            (
                "centered three-cap sheet",
                include_bytes!("../validation/fixtures/synthetic_three_axis_bend.step"),
                false,
                3,
            ),
            (
                "multi-axis sheet A",
                include_bytes!("../validation/fixtures/synthetic_formed_sheet_tab.step"),
                true,
                3,
            ),
            (
                "multi-axis sheet B",
                include_bytes!("../validation/fixtures/synthetic_formed_sheet_wide_tab.step"),
                true,
                3,
            ),
        ];
        for &(name, bytes, formed, cap_count) in cases {
            verify_native_cap_assembly(&kernel, name, bytes, formed, cap_count)?;
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn assert_native_sectional_face_roles(
        name: &str,
        fragment: &CadFragment,
        original_faces: &[u64],
    ) -> Result<()> {
        match &fragment.source {
            CadFragmentSource::SectionalExtrusionUnion { face_ids, .. }
            | CadFragmentSource::SectionalExtrusionTransitions { face_ids, .. }
            | CadFragmentSource::SectionalLoftUnion { face_ids, .. } => {
                assert_eq!(
                    face_ids.iter().copied().collect::<BTreeSet<_>>(),
                    original_faces.iter().copied().collect::<BTreeSet<_>>()
                );
            }
            CadFragmentSource::SolidLoft {
                cap_face_groups,
                side_face_ids,
                ..
            } if name == "tapered" => {
                // The four authored stations may be one exact loft
                // instead of a Boolean union of sectional slabs.
                assert_eq!(
                    cap_face_groups
                        .iter()
                        .flatten()
                        .chain(side_face_ids)
                        .copied()
                        .collect::<BTreeSet<_>>(),
                    original_faces.iter().copied().collect::<BTreeSet<_>>()
                );
                assert!(fragment.model.nodes.iter().any(|node| matches!(
                    node, CadNode::Loft { sections } if sections.len() == 4
                )));
            }
            CadFragmentSource::NativeConstructive { native_source, .. } => {
                assert!(matches!(
                    native_source.as_ref(),
                    CadFragmentSource::SectionalExtrusionUnion { .. }
                        | CadFragmentSource::SectionalExtrusionTransitions { .. }
                        | CadFragmentSource::SectionalLoftUnion { .. }
                ));
            }
            other => bail!("{name}: unexpected native sectional source {other:?}"),
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_journal_certifies_sectional_hosts_without_intermediate_step() -> Result<()> {
        let kernel = NoSourceSnapshotKernel(
            crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard(),
            true,
        );
        for (name, bytes) in [
            (
                "stepped",
                include_bytes!("../validation/fixtures/synthetic_sectional_five.step").as_slice(),
            ),
            (
                "tapered",
                include_bytes!("../validation/fixtures/synthetic_multistation_taper.step")
                    .as_slice(),
            ),
        ] {
            let document = kernel.resolve_source_exchange(
                monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
            )?;
            let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
            let [solid] = load.solids.as_slice() else {
                bail!("{name}: expected one imported host");
            };
            solid
                .topology_provenance
                .as_ref()
                .context("missing native topology")?;
            let entities = &document.as_ref().data[solid.source.data_section].entities;
            let index = step_p21::graph::build_index(entities);
            let proof = SourceRecovery::from_physical(solid.source.id, entities, &index, &kernel)
                .context("missing independent source boundary proof")?;
            let mut edited = kernel.edit_source_topology(&document, solid.source, &[])?;
            let target = native_peels::ReplayTarget {
                source: solid.source,
                proof: Some(&proof),
                mode: ReplayMode::General,
            };
            let direct = recover_unchanged_native_host(&kernel, &edited, &target)?
                .with_context(|| format!("{name}: unmodified native sectional recovery failed"))?;
            assert!(matches!(
                direct.boundary_verification,
                BoundaryVerification::Original
            ));
            let original_faces = crate::brep::solid_face_ids(solid.source.id, entities, &index)
                .context("missing authored solid faces")?;
            assert_native_sectional_face_roles(name, &direct.fragment, &original_faces)?;
            let recovered = native_peels::Journal::default()
                .finish(
                    &kernel,
                    &mut edited,
                    &native_peels::ReplayTarget {
                        source: solid.source,
                        proof: Some(&proof),
                        mode: ReplayMode::General,
                    },
                    native_peels::NextPeel::Boundary,
                    None,
                )?
                .with_context(|| format!("{name}: native sectional replay failed"))?;
            assert!(
                matches!(
                    recovered.source,
                    CadFragmentSource::SectionalExtrusionUnion { .. }
                        | CadFragmentSource::SectionalExtrusionTransitions { .. }
                        | CadFragmentSource::SectionalLoftUnion { .. }
                ) || (name == "tapered"
                    && matches!(recovered.source, CadFragmentSource::SolidLoft { .. })
                    && recovered.model.nodes.iter().any(|node| matches!(
                        node, CadNode::Loft { sections } if sections.len() == 4
                    ))),
                "{name}: {:?}",
                recovered.source
            );
            let evaluated = kernel.evaluate(&recovered.model, recovered.root)?;
            assert!(kernel.summarize(&evaluated).is_single_solid());
            assert!(proof.matches_evaluated_boundary(&evaluated)?);
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn healed_host_can_use_proven_material_core_union() -> Result<()> {
        let bytes = crate::test_fixtures::HOOKED_TUBE;
        let (solid_id, _, _) = crate::test_fixtures::authored_hooked_tube_faces()?;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let host = recognize_single_healed_host(&exchange, &kernel, None, ReplayMode::General)?
            .context("no constructive healed union host")?;
        assert!(is_constructive_source(&host.source), "{:?}", host.source);
        assert_eq!(source_solid_id(&host.source), solid_id);
        let evaluated = kernel.evaluate(&host.model, host.root)?;
        assert!(crate::cad_recovery::rebuilt_kernel_boundary_matches_source(
            &kernel,
            &evaluated,
            solid_id,
            &exchange.data[0].entities
        )?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn prove_direct_fixture<K: CadKernel>(
        source: SourceEntity,
        exchange: &Exchange,
        kernel: &K,
    ) -> Result<Option<CadFragment>> {
        let entities = &exchange.data[source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let Some(proof) = SourceRecovery::from_physical(source.id, entities, &index, kernel) else {
            return Ok(None);
        };
        let mut build = recover_complete_ir_build_state(
            exchange,
            ReducedBrepMutationMode::KernelOwned,
            None,
            SourceScope::Document,
        )?;
        let candidates = build.direct_candidates.remove(&source).unwrap_or_default();
        recover_verified_direct_constructive_fragment(&proof, candidates, None)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn kernel_v15_replays_square_boss_through_complete_ir() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/boundary_boss_extrusion.step");
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert_eq!(report.schema, KERNEL_COMPLETE_IR_SCHEMA);
        assert_eq!(
            report.kernel_recovery_failures,
            Vec::<KernelRecoveryFailure>::new()
        );
        assert_eq!(report.unrecovered_solid_count, 0);
        let exact = recover_auto_proven_extrusion_core_union_fragment(input, 0, 16, &kernel)?
            .context("square boss has no exact simple material model")?;
        let chosen = selected_unique_source_fragment(&report)?;
        assert_eq!(
            report.source_boundary_verified_solids,
            [report.body_scan.solids[0].source]
        );
        assert!(
            chosen.model.complexity_score(chosen.root)?
                <= exact.model.complexity_score(exact.root)?
        );
        let source = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let shape = kernel.evaluate(&chosen.model, chosen.root)?;
        assert!(kernel.summarize(&shape).is_single_solid());
        assert!(rebuilt_kernel_boundary_matches_source(
            &kernel,
            &shape,
            16,
            &source.data[0].entities
        )?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_boss_replay_candidate_has_independent_original_boundary_proof() -> Result<()> {
        verified_native_boundary_feature_candidate(include_bytes!(
            "../validation/fixtures/boundary_boss_extrusion.step"
        ))?;
        Ok(())
    }

    /// Repeated features must be positioned in physical space; merely scaling
    /// the host and exemplar tool would leave the second boss in the wrong place.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_repeated_boss_replay_uses_physical_feature_translation() -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let mut model = CadModel::new();
        let base = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [20., 10., 2.],
        }));
        let boss = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [2., 2., 3.],
        }));
        let children = [[3., 3., 2.], [13., 3., 2.]]
            .into_iter()
            .map(|offset| {
                model.add_node(CadNode::Transform {
                    child: boss,
                    transform: RigidTransform::translation_mm(offset),
                })
            })
            .collect::<Vec<_>>();
        let root = model.add_node(CadNode::Boolean {
            op: BooleanOp::Union,
            children: std::iter::once(base).chain(children).collect(),
        });
        model.add_root(root)?;
        let original = kernel.to_step(&kernel.evaluate(&model, root)?)?;
        anyhow::ensure!(
            original.contains("SI_UNIT(.MILLI.,.METRE.)"),
            "export length unit"
        );
        let source = original.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT(.CENTI.,.METRE.)");
        let exchange =
            monstertruck_io::step::load::ParsedStepSource::parse(source.as_bytes())?.exchange;
        let entities = &exchange.data[0].entities;
        let report = crate::planar_features::diagnose_boundary_features(entities);
        let family = report
            .families
            .iter()
            .find(|f| f.polarity == FeaturePolarity::Additive && f.instances == 2)
            .context("missing repeated physical boss family")?;
        assert!(
            (crate::math3::distance(family.members[0].center_mm, family.members[1].center_mm)
                - 100.)
                .abs()
                <= 1e-8
        );
        let recovered = verified_native_boundary_feature_candidate(source.as_bytes())?;
        assert!(matches!(
            recovered.fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                feature_instances: 2,
                ..
            }
        ));
        let rebuilt = kernel.evaluate(&recovered.fragment.model, recovered.fragment.root)?;
        let ids = crate::brep::manifold_solid_ids(entities);
        let [id] = ids.as_slice() else {
            bail!("one source body expected");
        };
        assert!(rebuilt_kernel_boundary_matches_source(
            &kernel, &rebuilt, *id, entities
        )?);
        let original =
            monstertruck_io::step::load::ParsedStepSource::parse(original.as_bytes())?.exchange;
        assert!(!rebuilt_kernel_boundary_matches_source(
            &kernel,
            &rebuilt,
            *id,
            &original.data[0].entities
        )?);
        Ok(())
    }

    // Independently dimensioned polyhedral controls for opposite-host leaf overlap.
    // The test intentionally enters native structural replay without SourceRecovery
    // proof, as the real source has unsupported spline-boundary proof evidence.
    // It also checks the ordinary public native entrypoint so a proof-capable
    // fixture does not accidentally regress through its alternative route.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[derive(Debug, Clone, Copy)]
    enum OppositeHostFixture {
        Overlap,
        Disjoint,
        Inverse,
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn polygon_boundary_volume_mm3(solid: &monstertruck_modeling::Solid) -> Result<f64> {
        use monstertruck_modeling::Surface;
        let [shell] = solid.boundaries().as_slice() else {
            bail!("expected a single planar fixture shell");
        };
        // Closed, connected, manifold shell: every shared edge has exactly
        // two oppositely oriented occurrences. Geometric consistency checks
        // that the curve lies on each incident surface.
        shell.check_solid_boundary()?;
        anyhow::ensure!(
            solid.is_geometric_consistent(),
            "inconsistent fixture geometry"
        );
        let mut six_volume = 0.0;
        for face in solid.face_iter() {
            anyhow::ensure!(
                matches!(face.surface(), Surface::Plane(_)),
                "nonplanar fixture face"
            );
            // A noncoplanar edge lies on the intersection line of its two
            // planes. Coplanar curves (including solver wrappers) can use
            // their shared endpoint chord: the exchanged in-plane area
            // cancels on the two opposite occurrences. Oriented outer/inner
            // wires then give signed planar fan volume including holes.
            for wire in face.boundaries() {
                anyhow::ensure!(wire.is_closed(), "open fixture wire");
                let poly = wire
                    .vertex_iter()
                    .map(|vertex| vertex.point())
                    .collect::<Vec<_>>();
                let Some(a) = poly.first() else {
                    bail!("empty planar fixture wire");
                };
                for pair in poly[1..].windows(2) {
                    let [b, c] = pair else {
                        bail!("short planar fan edge");
                    };
                    // Keep the independently qualified multiply/subtract/add order.
                    let products = [
                        b.y * c.z,
                        b.z * c.y,
                        b.z * c.x,
                        b.x * c.z,
                        b.x * c.y,
                        b.y * c.x,
                    ];
                    let x_term = a.x * (products[0] - products[1]);
                    let y_term = a.y * (products[2] - products[3]);
                    let z_term = a.z * (products[4] - products[5]);
                    six_volume += x_term + y_term + z_term;
                }
            }
        }
        Ok(six_volume.abs() / 6.0)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn authored_opposite_host_fixture(fixture: OppositeHostFixture) -> Result<(String, f64)> {
        use crate::cad_ir::Profile2d;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let mut model = CadModel::new();
        let host = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [10., 10., 2.],
        }));
        // Octagonal boss is outside the lower host plane. Profile area is
        // 6*6 - 4*(2*2/2) = 28 mm^2; its depth is 4 mm.
        let tail = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![
                [4., 2.],
                [6., 2.],
                [8., 4.],
                [8., 6.],
                [6., 8.],
                [4., 8.],
                [2., 6.],
                [2., 4.],
            ])?,
            vector_mm: [0., 0., 4.],
        });
        let tail = model.add_node(CadNode::Transform {
            child: tail,
            transform: RigidTransform::translation_mm([0., 0., -4.]),
        });
        let stock = model.add_node(CadNode::Boolean {
            op: BooleanOp::Union,
            children: vec![host, tail],
        });
        let (origin, height) = match fixture {
            OppositeHostFixture::Overlap | OppositeHostFixture::Inverse => ([4., 4., -3.], 6.),
            OppositeHostFixture::Disjoint => ([0.25, 0.25, 0.5], 2.5),
        };
        let bore = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [2., 2., height],
        }));
        let bore = model.add_node(CadNode::Transform {
            child: bore,
            transform: RigidTransform::translation_mm(origin),
        });
        let cut = model.add_node(CadNode::Boolean {
            op: BooleanOp::Difference,
            children: vec![stock, bore],
        });
        let (root, expected_volume) = match fixture {
            // 200 + 112 - (4*5). Wrong replay subtracts from the 2 mm
            // host first and fills the 12 mm^3 deep portion on boss union.
            OppositeHostFixture::Overlap => (cut, 292.),
            // Both features are still independently capped leaves, but the
            // bore lies entirely within the host and outside the boss.
            OppositeHostFixture::Disjoint => (cut, 306.),
            OppositeHostFixture::Inverse => {
                // A surrounding block with the original part cut through a
                // side wall is a connected complement, not an enclosed void.
                // E: x -2..12, y -2..9, z -6..6. Original host reaches y=10,
                // all boss/bore geometry lies within E. The original additive
                // boss now becomes a subtractive cavity; bore becomes additive.
                // E volume = 1848; removed = 180+112-20 = 272.
                let envelope = model.add_node(CadNode::Primitive(Primitive::Box {
                    size_mm: [14., 11., 12.],
                }));
                let envelope = model.add_node(CadNode::Transform {
                    child: envelope,
                    transform: RigidTransform::translation_mm([-2., -2., -6.]),
                });
                let inverse = model.add_node(CadNode::Boolean {
                    op: BooleanOp::Difference,
                    children: vec![envelope, cut],
                });
                (inverse, 1576.)
            }
        };
        model.add_root(root)?;
        let authored = kernel.evaluate(&model, root)?;
        anyhow::ensure!(
            kernel.summarize(&authored).is_single_solid(),
            "authored source {fixture:?}"
        );
        let measured = polygon_boundary_volume_mm3(authored.solid())?;
        anyhow::ensure!(
            (measured - expected_volume).abs() <= 1e-7,
            "authoring failed {fixture:?}: {measured} vs {expected_volume}"
        );
        Ok((kernel.to_step(&authored)?, expected_volume))
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn assert_opposite_host_native_replay(fixture: OppositeHostFixture) -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let (bytes, expected_volume) = authored_opposite_host_fixture(fixture)?;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes.as_bytes())?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            bail!("expected a single authored source");
        };
        let source = solid.source;
        let entities = &document.as_ref().data[source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let provenance = solid
            .topology_provenance
            .as_ref()
            .context("missing native provenance")?;
        let first = prepare_native_boundary_pass(source, entities, &index, provenance, 0, &kernel)?
            .context("missing first boundary-feature pass")?;
        anyhow::ensure!(
            first
                .families
                .iter()
                .any(|f| f.polarity == FeaturePolarity::Additive)
                && first
                    .families
                    .iter()
                    .any(|f| f.polarity == FeaturePolarity::Subtractive),
            "fixture did not qualify opposite-polarity leaves in one pass: {fixture:?}"
        );
        let replay = recover_kernel_boundary_feature_fragment(
            &native_peels::ReplayTarget {
                source,
                proof: None,
                mode: ReplayMode::General,
            },
            &load,
            &document,
            &kernel,
            &index,
        )?
        .context("native structural boundary replay refused")?;
        let rebuilt = kernel.evaluate(&replay.fragment.model, replay.fragment.root)?;
        anyhow::ensure!(kernel.summarize(&rebuilt).is_single_solid());
        let volume = polygon_boundary_volume_mm3(rebuilt.solid())?;
        assert!(
            (volume - expected_volume).abs() <= 1e-7,
            "{fixture:?}: native structural replay volume {volume}, expected {expected_volume}"
        );

        let public_report = recover_complete_ir_with_kernel_bytes(bytes.as_bytes(), &kernel)?;
        let selected = selected_unique_source_fragment(&public_report)?;
        let public = kernel.evaluate(&selected.model, selected.root)?;
        let public_volume = polygon_boundary_volume_mm3(public.solid())?;
        assert!(
            (public_volume - expected_volume).abs() <= 1e-7,
            "{fixture:?}: native public replay volume {public_volume}, expected {expected_volume}"
        );
        assert!(rebuilt_kernel_boundary_matches_source(
            &kernel, &rebuilt, source.id, entities
        )?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_structural_boundary_replay_preserves_overlapping_blind_bore() -> Result<()> {
        assert_opposite_host_native_replay(OppositeHostFixture::Overlap)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_structural_boundary_replay_preserves_disjoint_polarities() -> Result<()> {
        assert_opposite_host_native_replay(OppositeHostFixture::Disjoint)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_structural_boundary_replay_preserves_inverse_cavity_boss() -> Result<()> {
        assert_opposite_host_native_replay(OppositeHostFixture::Inverse)
    }

    /// Changing the STEP unit changes the real inverse patch geometry,
    /// not just its report. Independently authored rails fix all endpoints
    /// and radii at both scales.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_scaled_fillet_replay_preserves_physical_treatments() -> Result<()> {
        assert_authored_oblique_round_relief(10.)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn assert_authored_oblique_round_relief(scale: f64) -> Result<()> {
        use crate::cad_ir::{EdgeSelector, EdgeTreatmentProfile};
        let source = include_str!("../validation/fixtures/synthetic_oblique_round_relief.step");
        let text = if scale > 1. {
            anyhow::ensure!(
                source.contains("SI_UNIT(.MILLI.,.METRE.)"),
                "fixture length unit"
            );
            source.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT(.CENTI.,.METRE.)")
        } else {
            source.to_owned()
        };
        let recovered = verified_native_boundary_feature_candidate(text.as_bytes())?;
        assert!(matches!(
            recovered.fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                passes: 1,
                feature_families: 1,
                feature_instances: 1,
                ..
            }
        ));
        let expected = [[0., 0.], [10., 0.], [9., 8.], [2., 8.]];
        let mut rails = Vec::new();
        for (i, [x, y]) in expected.into_iter().enumerate() {
            let [u, v] = expected[(i + 1) % expected.len()];
            let point = |a, b, z| [a * scale, b * scale, z * scale];
            rails.push((point(x, y, 0.), point(x, y, 3.)));
            for z in [0., 3.] {
                rails.push((point(x, y, z), point(u, v, z)));
            }
        }
        let close = |a, b| crate::math3::distance(a, b) <= 1e-8 * scale;
        for node in &recovered.fragment.model.nodes {
            if let CadNode::EdgeTreatment { profile, edges, .. } = node {
                assert_eq!(*profile, EdgeTreatmentProfile::Round);
                for edge in edges {
                    let EdgeSelector::Segment { start_mm, end_mm } = edge.selector else {
                        bail!("expected a straight authored virtual rail");
                    };
                    assert!(0.45_f64.mul_add(-scale, edge.radius_mm).abs() <= 1e-8 * scale);
                    let matched = rails
                        .iter()
                        .position(|&(a, b)| {
                            (close(a, start_mm) && close(b, end_mm))
                                || (close(a, end_mm) && close(b, start_mm))
                        })
                        .context("unexpected or repeated virtual rail")?;
                    rails.swap_remove(matched);
                }
            }
        }
        assert!(rails.is_empty(), "missing authored virtual rails {rails:?}");
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn verified_native_boundary_feature_candidate(input: &[u8]) -> Result<KernelRecoveryCandidate> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [solid] = load.solids.as_slice() else {
            bail!("expected exactly one source solid");
        };
        let entities = &document.as_ref().data[solid.source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let proof = SourceRecovery::from_physical(solid.source.id, entities, &index, &kernel);
        let recovered = recover_kernel_boundary_feature_fragment(
            &native_peels::ReplayTarget {
                source: solid.source,
                proof: proof.as_ref(),
                mode: ReplayMode::General,
            },
            &load,
            &document,
            &kernel,
            &index,
        )?
        .context("native boundary-feature recovery refused")?;
        assert!(matches!(
            recovered.boundary_verification,
            BoundaryVerification::Original
        ));
        Ok(recovered)
    }

    /// Exact kernel adapter for native-peeling tests: intermediate STEP
    /// serialization is always forbidden; final evaluation export is optional.
    #[cfg(feature = "cad-kernel-monstertruck")]
    struct NoSourceSnapshotKernel(crate::cad_kernel::monstertruck::MonstertruckKernel, bool);

    #[cfg(feature = "cad-kernel-monstertruck")]
    impl CadKernel for NoSourceSnapshotKernel {
        type Evaluated =
            <crate::cad_kernel::monstertruck::MonstertruckKernel as CadKernel>::Evaluated;

        fn for_source_recovery(&self, minimum_mm: f64) -> Self {
            Self(self.0.for_source_recovery(minimum_mm), self.1)
        }

        fn evaluate(&self, model: &CadModel, root: NodeId) -> Result<Self::Evaluated> {
            self.0.evaluate(model, root)
        }

        fn summarize(&self, evaluated: &Self::Evaluated) -> crate::cad_kernel::KernelSummary {
            self.0.summarize(evaluated)
        }

        fn supports_step_export(&self) -> bool { self.1 }

        fn to_step(&self, evaluated: &Self::Evaluated) -> Result<String> {
            anyhow::ensure!(
                self.1,
                "native feature peeling must not require CAD STEP serialization"
            );
            self.0.to_step(evaluated)
        }
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    impl SourceStepLoadInspector for NoSourceSnapshotKernel {
        type Document = <crate::cad_kernel::monstertruck::MonstertruckKernel as SourceStepLoadInspector>::Document;

        fn resolve_source_exchange(&self, exchange: Exchange) -> Result<Self::Document> {
            self.0.resolve_source_exchange(exchange)
        }

        fn section_evidence<'a>(
            &self,
            document: &'a Self::Document,
            section: usize,
        ) -> Option<(
            &'a std::collections::HashMap<u64, usize>,
            &'a SourceLengthUnits,
        )> {
            self.0.section_evidence(document, section)
        }

        fn inspect_source_document(
            &self,
            document: &Self::Document,
            scope: SourceScope<'_>,
        ) -> Result<KernelSourceLoadEvidence> {
            self.0.inspect_source_document(document, scope)
        }
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    impl SourceTopologyEditor for NoSourceSnapshotKernel {
        type EditedSource = <crate::cad_kernel::monstertruck::MonstertruckKernel as SourceTopologyEditor>::EditedSource;

        fn edit_source_topology(
            &self,
            document: &Self::Document,
            source: SourceEntity,
            patches: &[crate::kernel_topology::KernelTopologyPatch],
        ) -> Result<Self::EditedSource> {
            self.0.edit_source_topology(document, source, patches)
        }

        fn apply_edited_source_patches(
            &self,
            edited: &mut Self::EditedSource,
            patches: &[crate::kernel_topology::KernelTopologyPatch],
        ) -> Result<()> {
            self.0.apply_edited_source_patches(edited, patches)
        }

        fn normalize_edited_source(&self, edited: &mut Self::EditedSource) -> Result<usize> {
            self.0.normalize_edited_source(edited)
        }

        fn edited_source_reduced_brep(
            &self,
            edited: &Self::EditedSource,
        ) -> Result<crate::reduced_brep::ReducedSolid> {
            self.0.edited_source_reduced_brep(edited)
        }

        fn inspect_edited_source(
            &self,
            edited: &Self::EditedSource,
        ) -> Result<crate::kernel_topology::KernelEditedSourceEvidence> {
            self.0.inspect_edited_source(edited)
        }

        fn edited_source_step_projection(
            &self,
            _: &Self::EditedSource,
        ) -> Result<crate::kernel_topology::KernelEditedSourceProjection> {
            bail!("native feature peeling must not export an intermediate STEP projection")
        }

        fn edited_source_to_step(&self, _: &Self::EditedSource) -> Result<String> {
            bail!("native feature peeling must not export intermediate STEP")
        }
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn kernel_nested_boss_peels_two_passes_with_original_native_identity() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/boundary_boss_nested.step");
        let kernel = NoSourceSnapshotKernel(
            crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard(),
            false,
        );
        let report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert!(
            report.kernel_recovery_failures.is_empty(),
            "{:?}",
            report.kernel_recovery_failures
        );
        assert_eq!(report.unrecovered_solid_count, 0);
        let [composite] = report.boundary_feature_composites.as_slice() else {
            bail!("kernel-owned nested boss did not reconstruct the boundary composite");
        };
        assert!(matches!(
            composite.fragment.source,
            CadFragmentSource::BoundaryFeatureComposite {
                passes: 2,
                feature_families: 2,
                feature_instances: 2,
                ..
            }
        ));
        composite.fragment.model.validate()?;
        assert!(kernel_replay_is_single_solid(&kernel, &composite.fragment)?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn curved_extrusion_profiles() -> Vec<(&'static str, Vec<crate::cad_ir::Curve2d>)> {
        use crate::cad_ir::Curve2d;
        let rectangle_tail = |right: f64| {
            [
                Curve2d::Line {
                    start_mm: [right, 0.0],
                    end_mm: [right, -2.0],
                },
                Curve2d::Line {
                    start_mm: [right, -2.0],
                    end_mm: [0.0, -2.0],
                },
                Curve2d::Line {
                    start_mm: [0.0, -2.0],
                    end_mm: [0.0, 0.0],
                },
            ]
        };
        let mut profiles = Vec::new();
        profiles.push((
            "circular wall",
            vec![Curve2d::CircleArc {
                center_mm: [0.0, 0.0],
                radius_mm: 2.0,
                start_angle_rad: 0.0,
                end_angle_rad: std::f64::consts::TAU,
            }],
        ));
        let mut bezier = vec![Curve2d::Bezier {
            control_points_mm: vec![[0.0, 0.0], [1.0, 1.0], [2.0, 1.0], [3.0, 0.0]],
        }];
        bezier.extend(rectangle_tail(3.0));
        profiles.push(("Bezier wall", bezier));
        let mut rational = vec![Curve2d::BSpline {
            degree: 2,
            control_points_mm: vec![[0.0, 0.0], [1.0, 1.5], [2.0, 0.0]],
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            weights: Some(vec![1.0, 0.7, 1.0]),
        }];
        rational.extend(rectangle_tail(2.0));
        profiles.push(("rational spline wall", rational));

        profiles
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_curved_extrusions_reconstruct_executable_cad_from_real_step_exchange() -> Result<()> {
        use crate::brep::SurfaceSupport;
        use crate::cad_ir::{Profile2d, ProfileLoop};

        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        for (label, curves) in curved_extrusion_profiles() {
            let mut model = CadModel::new();
            let source_root = model.add_node(CadNode::Extrude {
                profile: Profile2d {
                    loops: vec![ProfileLoop { curves }],
                },
                vector_mm: [0.0, 0.0, 4.0],
            });
            model.add_root(source_root)?;
            let original = kernel.evaluate(&model, source_root)?;
            assert!(kernel.summarize(&original).is_single_solid(), "{label}");

            let step = kernel.to_step(&original)?;
            let mut recharted =
                monstertruck_io::step::load::ParsedStepSource::parse(step.as_bytes())?.exchange;
            let entities = &mut recharted.data[0].entities;
            let recovered = crate::surface_recovery::recover_v_extrusion_surfaces(entities);
            if recovered.surfaces_recovered > 0 {
                let candidates = crate::solid_extrusions::detect_solid_extrusions(entities);
                let [candidate] = candidates.as_slice() else {
                    bail!("{label}: expected one recovered literal native sweep body");
                };
                let fragment = crate::cad_recovery::recover_solid_extrusion_fragment(candidate)?;
                let result = kernel.evaluate(&fragment.model, fragment.root)?;
                let rebuilt = monstertruck_io::step::load::ParsedStepSource::parse(
                    kernel.to_step(&result)?.as_bytes(),
                )?
                .exchange;
                let id = *crate::brep::manifold_solid_ids(&rebuilt.data[0].entities)
                    .first()
                    .context("rebuilt solid")?;
                let comparison = crate::boundary_proof::compare_analytic_boundaries(
                    candidate.solid_id,
                    entities,
                    id,
                    &rebuilt.data[0].entities,
                );
                assert!(
                    comparison.equivalent,
                    "{label}: native sweep replay mismatch: {:?} {:?}",
                    comparison.first.reason, comparison.second.reason
                );
            }
            let document = kernel.resolve_source_exchange(
                monstertruck_io::step::load::ParsedStepSource::parse(step.as_bytes())?.exchange,
            )?;
            let inspected = kernel.inspect_source_document(&document, SourceScope::Document)?;
            let [load] = inspected.solids.as_slice() else {
                bail!("{label}: expected exactly one STEP source solid");
            };
            let native = kernel.edit_source_topology(&document, load.source, &[])?;
            let reduced = kernel.edited_source_reduced_brep(&native)?;
            assert!(
                reduced.faces().any(|face| matches!(
                    &face.surface,
                    SurfaceSupport::SplineExtrusion(_) | SurfaceSupport::Cylinder(_)
                )),
                "{label}: native side support was not recognized: {:?}",
                reduced
                    .faces()
                    .map(|face| &face.surface)
                    .collect::<Vec<_>>()
            );
            let host = recognize_native_edited_hosts(&kernel, &native)?
                .into_iter()
                .next()
                .ok_or_else(|| anyhow::anyhow!("{label}: native CAD reconstruction failed"))?;
            host.model.validate()?;
            let rebuilt = kernel.evaluate(&host.model, host.root)?;
            assert!(
                kernel.summarize(&rebuilt).is_single_solid(),
                "{label}: recovered CAD did not evaluate to a valid solid"
            );
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_refined_rational_prism_recovers_without_step_snapshot() -> Result<()> {
        // An independently generated solid whose caps use a three-pole rational quadratic
        // arc but whose exactly swept side describes the *same* arc with five
        // poles and a different knot basis. Planar B-spline support is tested
        // separately by the surface recovery tests.
        let input = include_bytes!("../validation/fixtures/synthetic_rational_prism.step");
        let kernel = NoSourceSnapshotKernel(
            crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard(),
            false,
        );
        let result = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert_eq!(result.body_count, 1);
        assert_eq!(
            result.constructively_recovered_solid_count, 1,
            "{:?}",
            result.kernel_recovery_failures
        );
        assert_eq!(result.unrecovered_solid_count, 0);
        let [recovered] = result.solid_extrusions.as_slice() else {
            bail!("synthetic rational prism must recover exactly one executable extrusion");
        };
        let fragment = &recovered.fragment;
        assert!(matches!(
            fragment.source,
            CadFragmentSource::SolidExtrusion { .. }
        ));
        fragment.model.validate()?;
        let rebuilt = kernel.evaluate(&fragment.model, fragment.root)?;
        assert!(
            kernel.summarize(&rebuilt).is_single_solid(),
            "synthetic rational prism CAD did not rebuild a single geometric solid"
        );
        Ok(())
    }

    /// Four rectangular stations: independent end bevels and a constant
    /// middle section. Recover the actual editable loft, with complete
    /// source-boundary certification and without importing a source snapshot.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_staged_loft_is_source_boundary_proven() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/synthetic_beveled_bar.step");
        let parser = recover_complete_ir_bytes(input)?;
        assert_eq!(parser.constructively_recovered_solid_count, 1);
        let kernel = NoSourceSnapshotKernel(
            crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard(),
            false,
        );
        let report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        assert_eq!(
            report.unrecovered_solid_count, 0,
            "{:?}",
            report.kernel_recovery_failures
        );
        let [loft] = report.solid_lofts.as_slice() else {
            bail!("expected one complete parametric loft");
        };
        let fragment = &loft.fragment;
        let [CadNode::Loft { sections }] = fragment.model.nodes.as_slice() else {
            bail!("expected one editable loft node");
        };
        assert_eq!(sections.len(), 4);
        fragment.model.validate()?;
        let rebuilt = kernel.evaluate(&fragment.model, fragment.root)?;
        assert!(kernel.summarize(&rebuilt).is_single_solid());
        let kernel = kernel.0;
        let source = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        assert!(
            prove_direct_fixture(report.body_scan.solids[0].source, &source, &kernel)?.is_some(),
            "generic source admission must independently certify the four-section loft"
        );
        assert!(
            rebuilt_kernel_boundary_matches_source(
                &kernel,
                &rebuilt,
                loft.source_solid.id,
                &source.data[0].entities
            )?,
            "recovered loft must match its complete oriented source boundary"
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn check_edited_round_sweep(
        input: &[u8],
        name: &str,
        kernel: &NoSourceSnapshotKernel,
    ) -> Result<()> {
        // The edited-native replay must reconstruct the same complete
        // swept host without going through a serialized STEP snapshot.
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            bail!("{name}: expected one imported solid");
        };
        loaded
            .topology_provenance
            .as_ref()
            .context("round sweep source topology unavailable")?;
        let mut edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        let native = native_peels::Journal::default()
            .finish(
                kernel,
                &mut edited,
                &native_peels::ReplayTarget {
                    source: loaded.source,
                    proof: None,
                    mode: ReplayMode::General,
                },
                native_peels::NextPeel::Boundary,
                None,
            )?
            .with_context(|| format!("{name}: no native swept host"))?;
        assert!(matches!(
            native.source,
            CadFragmentSource::SolidSweep { closed: false, .. }
        ));
        let rebuilt = kernel.evaluate(&native.model, native.root)?;
        assert!(kernel.summarize(&rebuilt).is_single_solid(), "{name}");
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_round_sweeps_recover_across_source_chart_partitions() -> Result<()> {
        let kernel = NoSourceSnapshotKernel(
            crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard(),
            false,
        );
        for (name, input, face_count) in [
            (
                "full-circle",
                include_bytes!("../validation/fixtures/synthetic_round_sweep.step").as_slice(),
                7,
            ),
            (
                "split and oblique",
                include_bytes!("../validation/fixtures/synthetic_split_round_sweep.step")
                    .as_slice(),
                12,
            ),
        ] {
            check_edited_round_sweep(input, name, &kernel)?;
            let report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
            assert_eq!(report.body_count, 1, "{name}");
            assert_eq!(
                report.constructively_recovered_solid_count, 1,
                "{name}: {:?}",
                report.kernel_recovery_failures
            );
            assert_eq!(report.unrecovered_solid_count, 0, "{name}");
            let [recovered] = report.solid_sweeps.as_slice() else {
                bail!("{name}: expected precisely one complete sweep");
            };
            let CadFragmentSource::SolidSweep {
                closed: false,
                ref face_ids,
                ..
            } = recovered.fragment.source
            else {
                bail!("{name}: expected an open sweep");
            };
            assert_eq!(face_ids.len(), face_count, "{name}");

            let fragment = &recovered.fragment;
            let [crate::cad_ir::CadNode::Sweep { path, .. }] = fragment.model.nodes.as_slice()
            else {
                bail!("{name}: expected one editable sweep node");
            };
            assert!(!path.closed, "{name}");
            assert_eq!(path.segments.len(), 5, "{name}");
            assert!(
                path.segments
                    .iter()
                    .enumerate()
                    .all(|(i, segment)| match segment {
                        crate::cad_ir::SweepSegment3d::Translation { .. } => i % 2 == 0,
                        crate::cad_ir::SweepSegment3d::Rotation { .. } => i % 2 == 1,
                        crate::cad_ir::SweepSegment3d::Screw { .. } => false,
                    }),
                "{name}: expected three straight legs and two elbows"
            );
            fragment.model.validate()?;
            let rebuilt = kernel.evaluate(&fragment.model, fragment.root)?;
            assert!(kernel.summarize(&rebuilt).is_single_solid(), "{name}");
            let source = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
            assert!(
                rebuilt_kernel_boundary_matches_source(
                    &kernel.0,
                    &rebuilt,
                    recovered.source_solid.id,
                    &source.data[0].entities
                )?,
                "{name}: source boundary differs"
            );
        }
        Ok(())
    }

    /// One actual OCCT-authored face per periodic carrier, rather than a
    /// particular exporter's split-cylinder/torus/sphere face multiplicity.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn unpartitioned_revolved_round_tail_is_automatically_complete_ir() -> Result<()> {
        const MAX_REPRODUCER_BYTES: usize = 128 * 1024;
        let input =
            include_bytes!("../validation/fixtures/native_minimal_revolved_round_tail.step");
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let recovered = crate::detect_revolved_round_tails_bytes(input)?;
        let [tail] = recovered.as_slice() else {
            bail!(
                "expected a recognized revolved head and round tail, found {}",
                recovered.len()
            );
        };
        assert_eq!(tail.source_face_ids.len(), 5);
        assert_eq!(tail.head.face_ids.len(), 2);
        let report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(
            report.constructively_recovered_solid_count, 1,
            "{:?}",
            report.kernel_recovery_failures
        );
        assert_eq!(report.unrecovered_solid_count, 0);
        let source = report.body_scan.solids[0].source;
        let fragment = selected_unique_source_fragment(&report)?;
        fragment.model.validate()?;
        let rebuilt = kernel.evaluate(&fragment.model, fragment.root)?;
        assert!(kernel.summarize(&rebuilt).is_single_solid());
        let parsed = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let entities = &parsed.data[source.data_section].entities;
        if !rebuilt_kernel_boundary_matches_source(&kernel, &rebuilt, source.id, entities)? {
            let output = kernel.to_step(&rebuilt)?;
            // This is the single independently authored calibration solid,
            // not arbitrary user input. The exact failed export is a small,
            // reproducible witness of the incomplete bounded edge proof.
            if output.len() <= MAX_REPRODUCER_BYTES {
                eprintln!(
                    "BEGIN authored-round-tail-rebuilt.step bytes={}\n{output}\nEND authored-round-tail-rebuilt.step",
                    output.len()
                );
            } else {
                eprintln!("authored-round-tail-rebuilt.step is {} bytes", output.len());
            }
            let exported =
                monstertruck_io::step::load::ParsedStepSource::parse(output.as_bytes())?.exchange;
            let [section] = exported.data.as_slice() else {
                bail!("round-tail replay did not export one DATA section");
            };
            let ids = crate::brep::manifold_solid_ids(&section.entities);
            let [id] = ids.as_slice() else {
                bail!("round-tail replay exported these solid IDs: {ids:?}");
            };
            let comparison = crate::boundary_proof::compare_analytic_boundaries(
                source.id,
                entities,
                *id,
                &section.entities,
            );
            bail!(
                "round-tail replay {:?}: original={:?}, rebuilt={:?}, original signature={:?}, rebuilt signature={:?}, equivalent={}",
                fragment.source,
                comparison.first.reason,
                comparison.second.reason,
                comparison.first.signature,
                comparison.second.signature,
                comparison.equivalent
            );
        }
        assert_eq!(
            report.source_boundary_verified_solids,
            vec![source],
            "public proof ledger omitted independently certified replay {:?}",
            fragment.source
        );
        Ok(())
    }

    /// The independently authored grooved stock must enter the public Complete IR report
    /// as one independently certified editable body, not merely a recognized
    /// helix, a local stock reconstruction or a diagnostic replay.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn authored_screw_groove_is_automatically_complete_ir() -> Result<()> {
        use crate::cad_ir::SweepSegment3d;
        let input = crate::test_fixtures::SCREW_GROOVE;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(
            report.constructively_recovered_solid_count, 1,
            "{:?}",
            report.kernel_recovery_failures
        );
        assert_eq!(report.unrecovered_solid_count, 0);
        let source = report.body_scan.solids[0].source;
        assert_eq!(report.source_boundary_verified_solids, vec![source]);
        let parsed = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let entities = &parsed.data[source.data_section].entities;
        assert_eq!(
            source.id,
            crate::test_fixtures::authored_solid_id(entities)?
        );
        let strips = crate::test_fixtures::authored_screw_strip_faces(entities)?;
        let chosen = selected_unique_source_fragment(&report)?;
        assert!(matches!(&chosen.source,
            CadFragmentSource::ScrewGrooveComposite {solid_id, screw_face_ids}
                if *solid_id == source.id && *screw_face_ids == strips));
        assert!(chosen.model.nodes.iter().any(|node| matches!(node,
            CadNode::Sweep{path,..}
                if path.segments.iter().any(|segment| matches!(segment,SweepSegment3d::Screw{..})))));
        // A turned stock can express both end chamfers exactly in its
        // meridian. Do not prescribe an equivalent operation DAG; the
        // mixed screw/treatment journal is qualified separately.
        chosen.model.validate()?;
        let rebuilt = kernel.evaluate(&chosen.model, chosen.root)?;
        assert!(kernel.summarize(&rebuilt).is_single_solid());
        assert!(rebuilt_kernel_boundary_matches_source(
            &kernel,
            &rebuilt,
            source.id,
            &parsed.data[source.data_section].entities
        )?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn authored_open_cap_and_hook_union_reconstructs_complete_editable_body() -> Result<()> {
        let input = crate::test_fixtures::HOOKED_TUBE;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let (report, entities, solid_id) = certified_single_source(input, &kernel, "hooked tube")?;
        let (_, mut caps, _) = crate::test_fixtures::authored_hooked_tube_faces()?;
        caps.sort_unstable();
        let union = selected_unique_source_fragment(&report)?;
        assert_eq!(
            union.source,
            CadFragmentSource::ExtrusionCoreUnion {
                solid_id,
                cap_face_ids: caps.to_vec()
            }
        );
        verify_fragment_replay(&kernel, union, solid_id, &entities, "hooked tube")
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn selected_unique_source_fragment(report: &CompleteIr) -> Result<&CadFragment> {
        let selected = report.selected_fragments().collect::<Vec<_>>();
        let [chosen] = selected.as_slice() else {
            bail!(
                "expected exactly one selected source CAD model, got {}",
                selected.len()
            );
        };
        Ok(&chosen.fragment)
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[derive(Clone, Copy)]
    enum TargetedFamily {
        Loft(usize),
        SourceCapUnion,
        CoreRuledEnds,
        BoredCapWithTips,
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    impl TargetedFamily {
        fn matches(self, fragment: &CadFragment, solid_id: u64) -> bool {
            if source_solid_id(&fragment.source) != solid_id {
                return false;
            }
            match (self, &fragment.source) {
                (Self::Loft(count), CadFragmentSource::SolidLoft { .. }) => {
                    matches!(fragment.model.nodes.as_slice(), [CadNode::Loft { sections }] if sections.len() == count)
                }
                (Self::SourceCapUnion, CadFragmentSource::SourceCapExtrusionUnion { cap_face_ids, .. }) => {
                    cap_face_ids.len() == 2 && fragment.model.nodes.iter().filter(|node| matches!(node, CadNode::Extrude { .. })).count() == 2
                }
                (Self::CoreRuledEnds, CadFragmentSource::ExtrusionCoreRuledEnds { cap_face_ids, tip_face_ids, .. }) => {
                    cap_face_ids.len() == 1 && tip_face_ids.len() == 2
                        && fragment.model.nodes.iter().filter(|node| matches!(node, CadNode::Loft { sections } if sections.len() == 2)).count() == 2
                }
                (Self::BoredCapWithTips, CadFragmentSource::CapExtrusionRuledEnds { tip_face_ids, .. }) => {
                    tip_face_ids.len() == 2
                        && fragment.model.nodes.iter().filter(|node| matches!(node, CadNode::Loft { sections } if sections.len() == 2)).count() == 2
                }
                (Self::BoredCapWithTips, CadFragmentSource::BoundaryFeatureComposite { feature_families, feature_instances, .. }) => {
                    *feature_families == 2 && *feature_instances == 2
                },
                _ => false,
            }
        }
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn verify_fragment_replay(
        kernel: &crate::cad_kernel::monstertruck::MonstertruckKernel,
        fragment: &CadFragment,
        solid_id: u64,
        entities: &[step_p21::ast::EntityInstance],
        label: &str,
    ) -> Result<()> {
        fragment.model.validate()?;
        let rebuilt = kernel.evaluate(&fragment.model, fragment.root)?;
        assert!(kernel.summarize(&rebuilt).is_single_solid(), "{label}");
        assert!(
            rebuilt_kernel_boundary_matches_source(kernel, &rebuilt, solid_id, entities)?,
            "{label}: source boundary differs"
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn certified_single_source(
        input: &[u8],
        kernel: &crate::cad_kernel::monstertruck::MonstertruckKernel,
        label: &str,
    ) -> Result<(CompleteIr, Vec<EntityInstance>, u64)> {
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let [section]: [_; 1] = exchange
            .data
            .try_into()
            .map_err(|_| anyhow::anyhow!("{label}: expected exactly one DATA section"))?;
        let ids = crate::brep::manifold_solid_ids(&section.entities);
        let &[solid_id] = ids.as_slice() else {
            bail!("{label}: expected exactly one source solid");
        };
        let report = recover_complete_ir_with_kernel_bytes(input, kernel)?;
        assert_eq!(report.body_count, 1, "{label}");
        assert_eq!(
            report.constructively_recovered_solid_count, 1,
            "{label}: {:?}",
            report.kernel_recovery_failures
        );
        assert_eq!(report.unrecovered_solid_count, 0, "{label}");
        assert_eq!(
            report.source_boundary_verified_solids,
            [report.body_scan.solids[0].source],
            "{label}"
        );
        Ok((report, section.entities, solid_id))
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn verify_targeted_analytic_sources(samples: &[(&str, &[u8], TargetedFamily)]) -> Result<()> {
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        for &(label, input, family) in samples {
            let (report, entities, solid_id) = certified_single_source(input, &kernel, label)?;
            let fragment = selected_unique_source_fragment(&report)?;
            assert!(
                family.matches(fragment, solid_id),
                "{label}: unexpected constructive family {:?}",
                fragment.source
            );
            verify_fragment_replay(&kernel, fragment, solid_id, &entities, label)?;
        }
        Ok(())
    }

    // Thin pins must select a whole certified loft before competing material
    // alternatives. The three cases distinguish taper station count, physical
    // placement, and axial orientation.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_pin_lofts_are_source_certified_before_candidate_ranking() -> Result<()> {
        verify_targeted_analytic_sources(&[
            (
                "slender double taper",
                include_bytes!("../validation/fixtures/synthetic_slender_pin.step"),
                TargetedFamily::Loft(4),
            ),
            (
                "remote reversed double taper",
                include_bytes!("../validation/fixtures/synthetic_remote_pin.step"),
                TargetedFamily::Loft(4),
            ),
            (
                "one-ended transverse taper",
                include_bytes!("../validation/fixtures/synthetic_one_end_pin.step"),
                TargetedFamily::Loft(3),
            ),
        ])
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_bent_material_sources_are_automatically_recovered() -> Result<()> {
        verify_targeted_analytic_sources(&[
            (
                "perpendicular curved strips",
                include_bytes!("../validation/fixtures/synthetic_double_bend.step"),
                TargetedFamily::SourceCapUnion,
            ),
            (
                "transverse rounded tab",
                include_bytes!("../validation/fixtures/synthetic_transverse_tab_bend.step"),
                TargetedFamily::SourceCapUnion,
            ),
            (
                "perpendicular tapered ends",
                include_bytes!("../validation/fixtures/synthetic_ruled_bend.step"),
                TargetedFamily::CoreRuledEnds,
            ),
            (
                "bored cap with ruled ends",
                crate::test_fixtures::PARTIAL_BORED_CAP,
                TargetedFamily::BoredCapWithTips,
            ),
        ])
    }

    /// Independently authored asymmetric and curved profiles. Certify the
    /// entire extrusion, including its source caps and all lateral carriers.
    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn synthetic_extrusions_are_source_boundary_proven() -> Result<()> {
        let samples: &[(&str, &[u8], usize, usize, f64)] = &[
            (
                "18-edge asymmetric profile",
                include_bytes!("../validation/fixtures/synthetic_asymmetric_prism.step"),
                18,
                0,
                2.4,
            ),
            (
                "nine-edge profile with three distinct circular arcs",
                include_bytes!("../validation/fixtures/synthetic_curved_prism.step"),
                9,
                3,
                1.7,
            ),
        ];
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        for &(label, source, side_count, arc_count, height) in samples {
            let (report, entities, solid_id) = certified_single_source(source, &kernel, label)?;
            let selected = selected_unique_source_fragment(&report)?;
            assert!(
                matches!(&selected.source, CadFragmentSource::SolidExtrusion { side_face_ids, .. } if side_face_ids.len() == side_count),
                "{label}: full source-side incidence"
            );
            crate::test_fixtures::assert_authored_prism(
                selected, &entities, solid_id, height, side_count, arc_count,
            )
            .with_context(|| label.to_owned())?;
            verify_fragment_replay(&kernel, selected, solid_id, &entities, label)?;
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn authored_offset_strap_prefers_simpler_union_over_four_source_cores() -> Result<()> {
        // Four independent material cores on three distinct extrusion axes
        // meet the full-width curved strap. Exercise SSI orientation without
        // depending on a manufacturer source or its entity numbering.
        use crate::cad_ir::Curve2d;
        use crate::test_fixtures::{OFFSET_STRAP_TIP, authored_offset_strap_caps};
        let (solid_id, pairs) = authored_offset_strap_caps()?;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let (report, entities, _) =
            certified_single_source(OFFSET_STRAP_TIP, &kernel, "authored S-bend and tip")?;
        assert_eq!(report.body_scan.solids[0].faces, 16);
        let explicit = crate::cad_recovery::recover_proven_extrusion_core_union_fragment(
            OFFSET_STRAP_TIP,
            0,
            solid_id,
            &pairs,
            &kernel,
        )?
        .context("four independently authored source cores stopped reproducing the source")?;
        let selected = selected_unique_source_fragment(&report)?;
        assert!(matches!(
            selected.source,
            CadFragmentSource::SourceCapExtrusionUnion { .. }
        ));
        assert!(
            selected.model.complexity_score(selected.root)?
                < explicit.model.complexity_score(explicit.root)?
        );
        let profiles = selected
            .model
            .nodes
            .iter()
            .filter_map(|node| match node {
                CadNode::Extrude { profile, .. } => Some(profile),
                _ => None,
            })
            .collect::<Vec<_>>();
        assert_eq!(profiles.len(), 2);
        assert_eq!(
            profiles
                .iter()
                .flat_map(|profile| &profile.loops)
                .flat_map(|ring| &ring.curves)
                .filter(|curve| matches!(curve, Curve2d::CircleArc { .. }))
                .count(),
            4
        );
        verify_fragment_replay(
            &kernel,
            selected,
            solid_id,
            &entities,
            "authored S-bend and tip",
        )
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    fn verify_native_coplanar_edit(
        kernel: &crate::cad_kernel::monstertruck::MonstertruckKernel,
        document: &<crate::cad_kernel::monstertruck::MonstertruckKernel as SourceStepLoadInspector>::Document,
        solid: &crate::kernel_source_load::KernelSourceSolidLoadEvidence,
    ) -> Result<()> {
        let provenance = solid
            .topology_provenance
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("coplanar fixture omitted topology provenance"))?;
        let patch =
            plan_source_coplanar_normalization_patch(document.as_ref(), solid.source, provenance)?
                .ok_or_else(|| {
                    anyhow::anyhow!("coplanar fixture did not produce a normalization patch")
                })?;
        assert_eq!(patch.remove_faces.len(), 1);
        assert_eq!(patch.face_boundary_replacements.len(), 1);
        assert_eq!(patch.require_unused_edges.len(), 1);
        assert_eq!(patch.new_vertices, Vec::<[f64; 3]>::new());
        assert_eq!(
            patch.new_edges,
            Vec::<crate::kernel_topology::KernelNewEdge>::new()
        );
        assert_eq!(
            patch.rewrite_edges,
            Vec::<crate::kernel_topology::KernelRetainedEdge>::new()
        );
        assert_eq!(
            patch.face_splices,
            Vec::<crate::kernel_topology::KernelFaceSplice>::new()
        );

        let mut native = kernel.edit_source_topology(document, solid.source, &[])?;
        let before = kernel.inspect_edited_source(&native)?;
        assert_eq!(kernel.normalize_edited_source(&mut native)?, 1);
        let after = kernel.inspect_edited_source(&native)?;
        assert_eq!(before.faces, after.faces + 1);
        assert_eq!(after.boundary_shells, before.boundary_shells);
        assert_eq!(
            after.retained_source_topology.faces.len() + 1,
            provenance.faces.len()
        );
        let merged_lineage = after
            .source_face_lineage
            .values()
            .find(|members| members.len() == 2)
            .context("missing two-member normalized face lineage")?;
        assert_eq!(
            merged_lineage
                .iter()
                .map(|member| member.id)
                .collect::<BTreeSet<_>>(),
            provenance
                .faces
                .iter()
                .filter(|entry| {
                    entry.topology_id == patch.remove_faces[0]
                        || entry.topology_id == patch.face_boundary_replacements[0].face
                })
                .filter_map(|entry| entry.shell_member.or(entry.source))
                .map(|member| member.id)
                .collect::<BTreeSet<_>>()
        );
        assert_eq!(kernel.normalize_edited_source(&mut native)?, 0);
        let direct = kernel.edited_source_reduced_brep(&native)?;
        let exact_host = crate::solid_extrusions::detect_solid_extrusion_from_reduced(&direct)
            .ok_or_else(|| anyhow::anyhow!("native planar extrusion recognition failed"))?;
        assert_eq!(exact_host.height_mm, 1.0);
        let native_fragment = recognize_native_edited_hosts(kernel, &native)?
            .into_iter()
            .next()
            .ok_or_else(|| {
                anyhow::anyhow!("native edited host was not constructively recovered")
            })?;
        native_fragment.model.validate()?;
        let legacy_snapshot = kernel.edited_source_to_step(&native)?;
        let legacy_document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(legacy_snapshot.as_bytes())?
                .exchange,
        )?;
        let legacy = recognize_single_healed_host(
            legacy_document.as_ref(),
            kernel,
            None,
            ReplayMode::General,
        )?
        .ok_or_else(|| anyhow::anyhow!("legacy STEP host was not constructively recovered"))?;
        assert!(kernel_replay_is_single_solid(kernel, &native_fragment)?);
        assert_eq!(
            kernel.summarize(&kernel.evaluate(&native_fragment.model, native_fragment.root)?),
            kernel.summarize(&kernel.evaluate(&legacy.model, legacy.root)?),
            "native and previously exported host must have equal evaluated topology"
        );

        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn kernel_v14_owns_coplanar_normalization_without_parser_topology_mutation() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/coplanar_partitioned_extrusion.step");
        let parser = recover_complete_ir_bytes(input)?;
        assert_eq!(parser.schema, COMPLETE_IR_SCHEMA);
        assert_eq!(parser.semantically_recovered_solid_count, 1);
        assert_eq!(parser.unrecovered_solid_count, 0);
        assert_eq!(parser.solid_extrusions.len(), 1);
        assert_eq!(
            parser.same_domain_normalized_solids,
            Vec::<SourceCadFragment>::new()
        );

        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange,
        )?;
        let source_load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [solid] = source_load.solids.as_slice() else {
            bail!("coplanar fixture should load as exactly one source solid");
        };
        assert!(solid.failure.is_none());
        verify_native_coplanar_edit(&kernel, &document, solid)?;

        let entities = &document.as_ref().data[solid.source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let proof = SourceRecovery::from_physical(solid.source.id, entities, &index, &kernel)
            .context("partitioned solid has no original boundary proof")?;
        let normalized = recover_kernel_topology_normalized_fragment(
            &document,
            &native_peels::ReplayTarget {
                source: solid.source,
                proof: Some(&proof),
                mode: ReplayMode::General,
            },
            &source_load,
            &kernel,
            &OnceCell::new(),
        )?
        .context("native normalization did not recover the partitioned solid")?;
        assert!(matches!(
            normalized.fragment.source,
            CadFragmentSource::SameDomainNormalized { solid_id } if solid_id == solid.source.id
        ));
        assert_eq!(
            normalized.boundary_verification,
            BoundaryVerification::Original
        );
        let rebuilt = kernel.evaluate(&normalized.fragment.model, normalized.fragment.root)?;
        assert!(proof.matches_evaluated_boundary(&rebuilt)?);

        let report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert_eq!(report.schema, KERNEL_COMPLETE_IR_SCHEMA);
        assert_eq!(report.semantically_recovered_solid_count, 1);
        assert_eq!(report.unrecovered_solid_count, 0);
        assert_eq!(report.source_boundary_verified_solids, [solid.source]);
        let material =
            recover_auto_proven_extrusion_core_union_fragment(input, 0, solid.source.id, &kernel)?
                .context("partitioned solid has no independently proven material alternative")?;
        let chosen = selected_unique_source_fragment(&report)?;
        // A material recognizer can now produce the same minimal
        // extrusion as native seam removal, without replaying that edit.
        // Neither certified candidate may beat the automatically chosen IR.
        let chosen_cost = chosen.model.complexity_score(chosen.root)?;
        let normalized_cost = normalized
            .fragment
            .model
            .complexity_score(normalized.fragment.root)?;
        let material_cost = material.model.complexity_score(material.root)?;
        assert!(
            chosen_cost <= normalized_cost && chosen_cost <= material_cost,
            "chosen {chosen_cost}, normalized {normalized_cost}, material {material_cost}"
        );
        let rebuilt = kernel.evaluate(&chosen.model, chosen.root)?;
        assert!(proof.matches_evaluated_boundary(&rebuilt)?);
        assert_eq!(
            report.kernel_recovery_failures,
            Vec::<KernelRecoveryFailure>::new()
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_coplanar_normalization_replaces_uncertified_constructive_guess() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/coplanar_partitioned_extrusion.step");
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange,
        )?;
        let source_load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [solid] = source_load.solids.as_slice() else {
            bail!("expected a single source solid");
        };
        let source = solid.source;
        let entities = &document.as_ref().data[source.data_section].entities;
        let index = step_p21::graph::build_index(entities);
        let proof = SourceRecovery::from_physical(source.id, entities, &index, &kernel)
            .context("partitioned solid has no original boundary proof")?;
        let guess = constructive_fragment(source.id, 1)?;
        let evaluated = kernel.evaluate(&guess.model, guess.root)?;
        assert!(!proof.matches_evaluated_boundary(&evaluated)?);
        let mut recovery = WholeSolidRecoveryState::new(&[SourceSolidSummary {
            source,
            faces: 0,
            edges: 0,
            closure_entities: 0,
        }]);
        recovery.add_candidates([SourceCadFragment {
            source_solid: source,
            fragment: guess,
        }])?;
        let failures = recover_native_histories(
            &mut recovery,
            &native_peels::ReplayTarget {
                source,
                proof: Some(&proof),
                mode: ReplayMode::General,
            },
            &source_load,
            &document,
            &kernel,
            &index,
        );
        assert!(failures.is_empty(), "{failures:?}");
        let selected = &recovery.selected[&source];
        assert_eq!(
            selected.boundary_verification,
            BoundaryVerification::Original
        );
        let evaluated = kernel.evaluate(&selected.fragment.model, selected.fragment.root)?;
        assert!(proof.matches_evaluated_boundary(&evaluated)?);
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_turning_hosts_recover_from_edited_analytic_brep() -> Result<()> {
        use crate::brep::SurfaceSupport;
        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        for (name, input) in [
            (
                "conical frustum",
                include_bytes!("../validation/fixtures/native_conical_frustum.step").as_slice(),
            ),
            (
                "line-generated revolution",
                include_bytes!(
                    "../validation/fixtures/native_line_surface_of_revolution_frustum.step"
                )
                .as_slice(),
            ),
            (
                "hollow conical frustum",
                include_bytes!("../validation/fixtures/native_hollow_conical_frustum.step")
                    .as_slice(),
            ),
            (
                "ring torus",
                include_bytes!("../validation/fixtures/native_torus.step").as_slice(),
            ),
            (
                "spherical cap",
                include_bytes!("../validation/fixtures/native_spherical_cap.step").as_slice(),
            ),
        ] {
            let document = kernel.resolve_source_exchange(
                monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange,
            )?;
            let source_load = kernel.inspect_source_document(&document, SourceScope::Document)?;
            let [loaded] = source_load.solids.as_slice() else {
                bail!("{name} should load exactly one solid");
            };
            if let Some(failure) = &loaded.failure {
                bail!("{name} native STEP import failed: {failure:?}");
            }
            let edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
            let native = kernel.edited_source_reduced_brep(&edited)?;
            let analytic = native
                .faces()
                .filter(|face| {
                    matches!(
                        face.surface,
                        SurfaceSupport::Cone(_)
                            | SurfaceSupport::Cylinder(_)
                            | SurfaceSupport::Sphere(_)
                            | SurfaceSupport::Torus(_)
                    )
                })
                .count();
            assert!(analytic > 0, "{name} lost native analytic surfaces");
            let host = recognize_native_edited_hosts(&kernel, &edited)?
                .into_iter()
                .next()
                .ok_or_else(|| anyhow::anyhow!("{name} was not reconstructed from native B-rep"))?;
            let retained = kernel
                .inspect_edited_source(&edited)?
                .retained_source_topology;
            let authored_faces = authored_native_face_ids(&retained, loaded.source.data_section);
            let mut qualified = host.clone();
            qualify_native_host_source(&mut qualified, &authored_faces);
            let section = &document.as_ref().data[loaded.source.data_section];
            let index = step_p21::graph::build_index(&section.entities);
            let authored = crate::brep::solid_face_ids(loaded.source.id, &section.entities, &index)
                .context("turning fixture has no authored faces")?
                .into_iter()
                .collect::<BTreeSet<_>>();
            let CadFragmentSource::SolidRevolution { face_ids, .. } = &qualified.source else {
                bail!(
                    "{name}: expected uniquely qualified authored revolution faces, got {:?}",
                    qualified.source
                );
            };
            assert_eq!(
                face_ids.iter().copied().collect::<BTreeSet<_>>(),
                authored,
                "{name}"
            );
            assert!(qualified.model.provenance.is_empty());

            // A missing retained correspondence cannot leak native IDs into
            // the authored identity namespace, even if numeric IDs coincide.
            let mut unmapped = host.clone();
            qualify_native_host_source(&mut unmapped, &BTreeMap::new());
            assert!(matches!(
                unmapped.source,
                CadFragmentSource::NativeConstructive { solid_id, native_source }
                    if solid_id == loaded.source.id && *native_source == host.source
            ));
            assert!(unmapped.model.provenance.is_empty());
            host.model.validate()?;
            let evaluated = kernel.evaluate(&host.model, host.root)?;
            let summary = kernel.summarize(&evaluated);
            assert!(summary.is_single_solid(), "{name} produced {summary:?}");
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn kernel_complete_ir_v14_attaches_parser_neutral_topology_provenance() -> Result<()> {
        let input = include_bytes!("../validation/fixtures/synthetic_radial_slot.step");
        let parser_only = recover_complete_ir_bytes(input)?;
        assert_eq!(parser_only.schema, COMPLETE_IR_SCHEMA);
        assert!(parser_only.kernel_source_load.is_none());
        assert!(
            serde_json::to_value(&parser_only)?
                .get("kernel_source_load")
                .is_none()
        );

        let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
        let kernel_report = recover_complete_ir_with_kernel_bytes(input, &kernel)?;
        assert_eq!(kernel_report.schema, KERNEL_COMPLETE_IR_SCHEMA);
        let evidence = kernel_report
            .kernel_source_load
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("kernel v14 omitted source-load evidence"))?;
        assert_eq!(evidence.sections.len(), 1);
        let solid = evidence
            .solids
            .iter()
            .find(|solid| solid.source.id == parser_only.body_scan.solids[0].source.id)
            .context("missing source-load evidence for authored radial slot")?;
        assert_eq!(solid.source.data_section, 0);
        assert!(solid.failure.is_none());
        assert_eq!(
            solid.boundaries.first().map(|boundary| boundary.role),
            Some(crate::kernel_source_load::KernelBoundaryRole::Outer)
        );
        let provenance = solid
            .topology_provenance
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("kernel v14 omitted topology provenance"))?;
        assert_ne!(provenance.vertices.len(), 0);
        assert_ne!(provenance.edges.len(), 0);
        assert_ne!(provenance.faces.len(), 0);
        assert!(
            provenance
                .vertices
                .iter()
                .all(|entry| { entry.source.data_section == 0 && entry.topology_id.raw() != 0 })
        );
        assert!(
            provenance
                .edges
                .iter()
                .all(|entry| { entry.source.data_section == 0 && entry.topology_id.raw() != 0 })
        );
        assert!(provenance.faces.iter().all(|entry| {
            entry.topology_id.raw() != 0
                && entry.source.is_none_or(|source| source.data_section == 0)
                && entry
                    .shell_member
                    .is_none_or(|source| source.data_section == 0)
        }));
        assert!(
            serde_json::to_value(&kernel_report)?
                .get("kernel_source_load")
                .is_some()
        );
        Ok(())
    }

    #[test]
    fn kernel_augmentation_skips_recovery_when_nothing_is_unrecovered() {
        let mut calls = 0usize;
        let report = apply_test_kernel_recovery(&[], |_| {
            calls += 1;
            Ok(None)
        });
        assert_eq!(calls, 0);
        assert_eq!(report.schema, KERNEL_COMPLETE_IR_SCHEMA);
        assert_eq!(report.kernel_recovery_failures, Vec::new());
    }

    #[test]
    fn kernel_augmentation_rejects_fragment_for_another_solid() -> Result<()> {
        let mut fragment = Some(extrusion_core_union_fragment(8)?);
        let report = apply_test_kernel_recovery(&[7], |_| Ok(fragment.take()));
        assert_eq!(report.unrecovered_solid_count, 1);
        assert_eq!(report.semantically_recovered_solid_count, 0);
        assert_eq!(report.extrusion_core_unions, Vec::new());
        assert_eq!(report.kernel_recovery_failures.len(), 1);
        assert_eq!(report.kernel_recovery_failures[0].source.id, 7);
        Ok(())
    }

    #[test]
    fn kernel_augmentation_records_backend_failure_per_solid() {
        let report = apply_test_kernel_recovery(&[7], |solid_id| {
            Err(anyhow::anyhow!("kernel refused solid #{solid_id}"))
        });
        assert_eq!(report.unrecovered_solid_count, 1);
        assert_eq!(report.semantically_recovered_solid_count, 0);
        assert_eq!(report.kernel_recovery_failures.len(), 1);
        assert_eq!(report.kernel_recovery_failures[0].source.id, 7);
    }

    #[test]
    fn kernel_augmentation_moves_admitted_union_out_of_unrecovered() -> Result<()> {
        let mut fragment = Some(extrusion_core_union_fragment(7)?);
        let report = apply_test_kernel_recovery(&[7], |_| Ok(fragment.take()));
        assert_eq!(report.unrecovered_solid_count, 0);
        assert_eq!(report.constructively_recovered_solid_count, 1);
        assert_eq!(report.semantically_recovered_solid_count, 1);
        assert_eq!(report.extrusion_core_unions.len(), 1);
        assert_eq!(report.kernel_recovery_failures, Vec::new());
        Ok(())
    }

    #[test]
    fn cheapest_whole_solid_candidate_wins() -> Result<()> {
        let expensive = constructive_fragment(7, 4)?;
        let cheap = constructive_fragment(7, 1)?;
        let selected = select_cheapest_whole_solid_fragments(&[&expensive, &cheap])?;
        assert_eq!(selected.len(), 1);
        assert!(std::ptr::eq(selected[&7], std::ptr::from_ref(&cheap)));
        Ok(())
    }

    #[test]
    fn constructive_candidate_beats_cheaper_descriptive_chain() -> Result<()> {
        let constructive = constructive_fragment(7, 3)?;
        let mut model = CadModel::new();
        let root = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [1.0, 1.0, 1.0],
        }));
        model.add_root(root)?;
        let descriptive = CadFragment {
            source: CadFragmentSource::PeriodicChain {
                solid_id: 7,
                sites: 2,
            },
            model,
            root,
        };
        let selected = select_cheapest_whole_solid_fragments(&[&descriptive, &constructive])?;
        assert_eq!(selected[&7], &constructive);
        Ok(())
    }
}
