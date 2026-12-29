//! Interactive, provenance-bearing recovery inspection. This layer composes the
//! existing kernels without changing their geometric acceptance policy.
use anyhow::{Context, Result, ensure};
use monstertruck_core::tolerance::{KERNEL_EPSILON, native_step_recovery_mm};
use monstertruck_io::step::load::{
    ParsedStepSource, ResolvedStepDocument, ShellLoadReport, StepCoordinateSpace, StepFaceSource,
};
use monstertruck_mesh::{Point3, PolygonMesh};
use monstertruck_meshing::{
    analyzers::{SampledSurfaceDistance, TriangleSurfaceIndex},
    tessellation::{
        MeshStitchError, MeshableShape, StitchedShell, TriangulatedCompressedShell,
        classify_face_drop, stitch_compressed_shell_with_provenance,
    },
};
use monstertruck_modeling::{
    Shell,
    mesh_recovery::{
        AnalyticRecoveryOptions, EvidenceOptions, NativeComponentReport, NativeRecoveryOptions,
        RecoveredAnalyticMesh, ScrewRegionOptions, SharedTrimGeometry, SurfaceCarrier,
        discover_contact_screw_regions, recover_native_mesh,
    },
};
use serde::Serialize;
use std::{
    collections::{BTreeSet, HashMap},
    num::NonZeroU32,
};
use step_p21::source::StepValue;
use step_redox::{
    SourceEntity,
    boundary_proof::{OrientedSupportKey, compare_analytic_boundaries},
    cad_ir::{CadModel, CadNode, NodeId, Primitive},
    cad_kernel::{
        CadKernel,
        monstertruck::{EvaluatedShape, MonstertruckKernel},
    },
    complete_ir::{CompleteIr, recover_complete_ir_with_kernel_document},
    kernel_source_load::SourceScope,
};
use web_time::Instant;

mod assembly;
mod occurrence;
mod sketch;
pub use monstertruck_inspection_model::assembly::{AssemblySection, Product, Usage};
pub use sketch::ProfileSketch;

#[cfg(target_arch = "wasm32")]
mod wasm;

/// STEP IDs remain strings on the wire, avoiding JavaScript's integer rounding.
fn key(section: usize, id: u64) -> String { format!("{section}:#{id}") }

#[derive(Debug, Serialize)]
pub struct SourceEntry {
    pub key: String,
    pub section: usize,
    pub id: String,
    pub kinds: Vec<String>,
    pub label: Option<String>,
    pub references: Vec<String>,
}

#[derive(Debug, Serialize)]
pub struct Body {
    pub key: String,
    pub section: usize,
    pub id: String,
    pub uncertainty_mm: Option<f64>,
    pub units_mm: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct DocumentSummary {
    pub bytes: usize,
    pub encoding: &'static str,
    pub entities: Vec<SourceEntry>,
    pub bodies: Vec<Body>,
    pub assemblies: Vec<AssemblySection>,
    pub parse_ms: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct SelectionGroup {
    pub id: u32,
    pub label: String,
    pub kind: String,
    /// Authored entity references, not geometric nearest-neighbor guesses.
    pub sources: Vec<String>,
    pub polygons: usize,
    pub surface_area_mm2: f64,
    pub faces: usize,
    pub diagnostic: Option<String>,
    pub parameters: Option<serde_json::Value>,
    pub input_polygons: Option<usize>,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Frame {
    pub center_mm: [f64; 3],
    pub span_mm: f64,
}

impl Frame {
    fn from_shells(shells: &[TriangulatedCompressedShell]) -> Result<Self> {
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for point in shells
            .iter()
            .flat_map(|shell| shell.faces.iter())
            .filter_map(|face| face.surface.as_ref())
            .flat_map(PolygonMesh::positions)
            .chain(shells.iter().flat_map(|shell| shell.vertices.iter()))
        {
            for axis in 0..3 {
                ensure!(point[axis].is_finite(), "nonfinite source geometry");
                min[axis] = min[axis].min(point[axis]);
                max[axis] = max[axis].max(point[axis]);
            }
        }
        let span_mm = (0..3).map(|i| max[i] - min[i]).fold(0.0, f64::max);
        ensure!(
            span_mm.is_finite() && span_mm > 0.0,
            "source has no finite spatial extent"
        );
        Ok(Self {
            center_mm: std::array::from_fn(|i| f64::midpoint(min[i], max[i])),
            span_mm,
        })
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "center in f64 before converting normalized render geometry to f32"
    )]
    fn point(self, point: Point3) -> [f32; 3] {
        std::array::from_fn(|i| ((point[i] - self.center_mm[i]) / self.span_mm) as f32)
    }
}

#[derive(Debug, Serialize)]
pub struct ConstructiveNode {
    pub id: usize,
    pub label: String,
    pub children: Vec<usize>,
    pub sources: Vec<String>,
    pub proof: Option<String>,
    pub residual_mm: Option<f64>,
    pub parameters: CadNode,
    pub sketches: Vec<ProfileSketch>,
}

/// Directed area-stratified distances between displayed triangle surfaces.
#[derive(Debug, Serialize)]
pub struct DirectedDeviation {
    pub samples: u32,
    pub rms_mm: f64,
    pub sampled_max_mm: f64,
}

impl From<SampledSurfaceDistance> for DirectedDeviation {
    fn from(value: SampledSurfaceDistance) -> Self {
        Self {
            samples: value.samples.get(),
            rms_mm: value.rms,
            sampled_max_mm: value.maximum,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct SurfaceDeviation {
    pub source_to_result: DirectedDeviation,
    pub result_to_source: DirectedDeviation,
    pub elapsed_ms: f64,
}

#[derive(Debug)]
struct DistanceReference {
    index: TriangleSurfaceIndex,
    samples: NonZeroU32,
}

use monstertruck_inspection_model::diagnostics::{RegionDiagnostic, StageDiagnostics};
pub use monstertruck_inspection_model::diagnostics::{ScrewCandidateReport, StageStatus};

#[derive(Debug, Serialize)]
pub struct StageInfo {
    pub status: StageStatus,
    pub body: String,
    pub elapsed_ms: f64,
    pub triangles: usize,
    pub surface_area_mm2: f64,
    pub degenerate_triangles: usize,
    pub surface_deviation: Option<SurfaceDeviation>,
    pub deviation_reference_ms: Option<f64>,
    pub topology_faces: usize,
    pub groups: Vec<SelectionGroup>,
    pub notes: Vec<String>,
    pub screw_candidates: Vec<ScrewCandidateReport>,
    pub nodes: Vec<ConstructiveNode>,
    pub root: Option<usize>,
    /// Intermediate replay node; absent for a full-body comparison.
    pub preview_node: Option<usize>,
    /// Root-to-node occurrence path, distinguishing shared definitions.
    pub preview_path: Option<Vec<usize>>,
    pub frame: Frame,
    pub input_polygons: Option<usize>,
    pub covered_polygons: Option<usize>,
    pub native_boundary_verified: Option<bool>,
    /// Number of displayed native topology faces with certified source correspondence.
    pub native_correspondence_faces: Option<usize>,
}

impl StageInfo {
    /// Diagnostic-only projection shared with native and browser inspectors.
    #[must_use = "Use the projected diagnostic evidence"]
    pub fn diagnostics(&self) -> StageDiagnostics {
        StageDiagnostics {
            status: self.status,
            triangles: self.triangles,
            notes: self.notes.clone(),
            regions: self
                .groups
                .iter()
                .filter_map(|group| {
                    let message = group.diagnostic.as_ref()?;
                    Some(RegionDiagnostic {
                        id: group.id,
                        label: group.label.clone(),
                        sources: group.sources.clone(),
                        message: message.clone(),
                        input_polygons: group.input_polygons,
                    })
                })
                .collect(),
            screw_candidates: self.screw_candidates.clone(),
        }
    }
}

/// Triangle stream: 3 vertices per group ID; 6 f32 values per vertex.
/// Positions share one body-centered physical frame across all stages.
#[derive(Debug)]
pub struct Stage {
    pub info: StageInfo,
    pub vertices: Vec<f32>,
    pub triangle_groups: Vec<u32>,
    // Only allocated for explicitly requested deviation measurements.
    measurement_triangles: Option<Vec<[Point3; 3]>>,
}

impl Stage {
    const fn new(body: String, frame: Frame) -> Self {
        Self {
            info: StageInfo {
                status: StageStatus::Complete,
                body,
                elapsed_ms: 0.0,
                triangles: 0,
                surface_area_mm2: 0.0,
                degenerate_triangles: 0,
                surface_deviation: None,
                deviation_reference_ms: None,
                topology_faces: 0,
                groups: Vec::new(),
                notes: Vec::new(),
                screw_candidates: Vec::new(),
                nodes: Vec::new(),
                root: None,
                preview_node: None,
                preview_path: None,
                frame,
                input_polygons: None,
                covered_polygons: None,
                native_boundary_verified: None,
                native_correspondence_faces: None,
            },
            vertices: Vec::new(),
            triangle_groups: Vec::new(),
            measurement_triangles: None,
        }
    }

    fn add_group(
        &mut self,
        label: String,
        kind: String,
        sources: Vec<String>,
        faces: usize,
        diagnostic: Option<String>,
    ) -> Result<u32> {
        let id = u32::try_from(self.info.groups.len() + 1)?;
        self.info.groups.push(SelectionGroup {
            id,
            label,
            kind,
            sources,
            polygons: 0,
            surface_area_mm2: 0.0,
            faces,
            diagnostic,
            parameters: None,
            input_polygons: None,
        });
        Ok(id)
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "unit surface normals are narrowed only for the GPU presentation stream"
    )]
    fn add_mesh(&mut self, mesh: &PolygonMesh, oriented: bool, group: u32) -> Result<()> {
        let before = self.triangle_groups.len();
        let mut area = 0.0;
        for mut tri in mesh.faces().triangle_iter() {
            if !oriented {
                tri.swap(1, 2);
            }
            let points = tri.map(|v| mesh.positions()[v.pos]);
            let cross = (points[1] - points[0]).cross(&(points[2] - points[0]));
            let length = cross.norm();
            ensure!(length.is_finite(), "nonfinite triangle area");
            if length == 0.0 {
                self.info.degenerate_triangles += 1;
                continue;
            }
            area = length.mul_add(0.5, area);
            if let Some(triangles) = &mut self.measurement_triangles {
                let [x, y, z] = self.info.frame.center_mm;
                // Translate in f64 before either indexing or GPU narrowing.
                triangles
                    .push(points.map(|point| Point3::new(point.x - x, point.y - y, point.z - z)));
            }
            let flat = cross / length;
            for (vertex, point) in tri.into_iter().zip(points) {
                let normal = vertex
                    .nor
                    .and_then(|i| mesh.normals().get(i))
                    .copied()
                    .filter(|n| n.norm_squared().is_finite() && n.norm_squared() > 0.0)
                    .map_or(flat, |n| {
                        if oriented {
                            n.normalize()
                        } else {
                            -n.normalize()
                        }
                    });
                let pos = self.info.frame.point(point);
                let normal = [normal.x as f32, normal.y as f32, normal.z as f32];
                ensure!(
                    pos.into_iter().chain(normal).all(f32::is_finite),
                    "nonfinite render vertex"
                );
                self.vertices.extend(pos);
                self.vertices.extend(normal);
            }
            self.triangle_groups.push(group);
        }
        let group = &mut self.info.groups[usize::try_from(group)? - 1];
        group.polygons += mesh.faces().len();
        group.surface_area_mm2 += area;
        self.info.surface_area_mm2 += area;
        ensure!(
            self.info.surface_area_mm2.is_finite(),
            "nonfinite total surface area"
        );
        self.info.triangles += self.triangle_groups.len() - before;
        Ok(())
    }

    fn enable_measurement(&mut self, enabled: bool) {
        self.measurement_triangles = enabled.then(Vec::new);
    }

    fn measure_against(&mut self, reference: Option<&DistanceReference>) {
        let Some(reference) = reference else {
            return;
        };
        let Some(triangles) = self.measurement_triangles.take() else {
            return;
        };
        // Distances over incomplete surfaces would conflate holes with fitting
        // error. Keep coverage and recovery failures separate from this metric.
        if self.info.status != StageStatus::Complete {
            return;
        }
        let start = Instant::now();
        let Some(target) = TriangleSurfaceIndex::new(triangles) else {
            return;
        };
        let Some(source_to_result) = reference
            .index
            .sampled_distance_to(&target, reference.samples)
        else {
            return;
        };
        let Some(result_to_source) =
            target.sampled_distance_to(&reference.index, reference.samples)
        else {
            return;
        };
        self.info.surface_deviation = Some(SurfaceDeviation {
            source_to_result: source_to_result.into(),
            result_to_source: result_to_source.into(),
            elapsed_ms: start.elapsed().as_secs_f64() * 1000.0,
        });
    }

    fn finish(mut self, started: Instant) -> Self {
        self.info.elapsed_ms = started.elapsed().as_secs_f64() * 1000.0;
        self
    }

    fn partial(&mut self, reason: impl Into<String>) {
        self.info.status = StageStatus::Partial;
        self.info.notes.push(reason.into());
    }
}

#[derive(Debug)]
struct SourceTessellation {
    section: usize,
    id: u64,
    tolerance_mm: f64,
    shells: Vec<TriangulatedCompressedShell>,
    face_sources: Vec<StepFaceSource>,
    frame: Frame,
    partial: bool,
    distance_reference: Option<DistanceReference>,
}

impl SourceTessellation {
    fn group_sources(&self, face: usize) -> Vec<String> {
        self.face_sources
            .get(face)
            .into_iter()
            .flat_map(|source| [source.face_surface_id, source.shell_member_id])
            .flatten()
            .map(|id| key(self.section, id))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    }

    fn report_stitch_failure(
        &self,
        stage: &mut Stage,
        shell_index: usize,
        offset: usize,
        error: MeshStitchError,
    ) -> Result<()> {
        let message = format!("Shell {shell_index}: {error}");
        let face = match error {
            MeshStitchError::MissingFace(face)
            | MeshStitchError::BoundaryMismatch(face)
            | MeshStitchError::UnmatchedBoundary { face, .. } => Some(face),
            MeshStitchError::InvalidSource | MeshStitchError::InvalidShell => None,
        };
        if let Some(face) = face {
            // A refused face has no recovered geometry. Keep its actual
            // authored identity available for source navigation regardless.
            let sources = self.group_sources(offset + face);
            let label = sources
                .first()
                .cloned()
                .unwrap_or_else(|| format!("Shell {shell_index} face {face}"));
            stage.info.status = StageStatus::Partial;
            stage.add_group(
                label,
                "Shell stitching failure".into(),
                sources,
                0,
                Some(message),
            )?;
        } else {
            stage.partial(message);
        }
        Ok(())
    }
}

/// One document owns its typed STEP resolver and cached source tessellation.
/// The native constructive report does not consume any tessellated geometry.
pub struct PreviewSession {
    document: ResolvedStepDocument,
    summary: DocumentSummary,
    source: Option<SourceTessellation>,
    native: Option<(SourceEntity, CompleteIr)>,
}

impl PreviewSession {
    /// Decode and index a document; no geometry recovery runs during opening.
    ///
    /// # Errors
    /// Returns an error when the STEP source cannot be parsed or indexed.
    pub fn open(bytes: &[u8]) -> Result<Self> {
        let start = Instant::now();
        let parsed = ParsedStepSource::parse(bytes)?;
        let encoding = parsed.input_encoding;
        let document = parsed.resolve(StepCoordinateSpace::Millimetres);
        let mut entities = Vec::new();
        let mut bodies = Vec::new();
        for section in 0..document.exchange().data.len() {
            let section_view = document
                .source_section(section)
                .context("missing indexed source section")?;
            for entity in section_view.iter() {
                let source = entity.source();
                let mut references = Vec::new();
                let mut kinds = Vec::new();
                let mut label = None;
                for record in entity.records() {
                    kinds.push(record.name().to_owned());
                    if label.is_none() {
                        label = record
                            .value()
                            .list()
                            .and_then(|values| values.get(0))
                            .and_then(StepValue::string)
                            .filter(|value| !value.is_empty())
                            .map(str::to_owned);
                    }
                    record.visit_entity_refs(|id| references.push(key(section, id)));
                }
                entities.push(SourceEntry {
                    key: key(section, source.id),
                    section,
                    id: source.id.to_string(),
                    kinds,
                    label,
                    references,
                });
            }
            if let Some(table) = document.table(section) {
                let mut ids = table
                    .manifold_solid_brep
                    .keys()
                    .copied()
                    .collect::<Vec<_>>();
                ids.sort_unstable();
                for id in ids {
                    bodies.push(Body {
                        key: key(section, id),
                        section,
                        id: id.to_string(),
                        uncertainty_mm: document.source_uncertainty_mm(section, id),
                        units_mm: document.source_length_scale_mm(section, id).ok(),
                    });
                }
            }
        }
        let assemblies = assembly::all(&document);
        let summary = DocumentSummary {
            bytes: bytes.len(),
            encoding,
            entities,
            bodies,
            assemblies,
            parse_ms: start.elapsed().as_secs_f64() * 1000.0,
        };
        Ok(Self {
            document,
            summary,
            source: None,
            native: None,
        })
    }

    #[must_use = "The document summary contains the source reference graph."]
    pub const fn summary(&self) -> &DocumentSummary { &self.summary }

    /// Return the canonical authored Part 21 record for one selected entity.
    ///
    /// # Errors
    /// The source section or entity does not exist.
    pub fn source_text(&self, section: usize, id: u64) -> Result<String> {
        let record = self
            .document
            .source_section(section)
            .context("missing DATA section")?
            .entity(id)
            .context("missing source entity")?;
        Ok(record.source_text()?)
    }

    /// Tessellate a physical source solid.
    ///
    /// Missing authored faces remain visible as diagnostics.
    ///
    /// # Errors
    /// Returns an error for invalid tolerances, import failures, inconsistent
    /// provenance, or non-finite render geometry.
    pub fn tessellate(
        &mut self,
        section: usize,
        id: u64,
        tolerance_mm: f64,
        deviation_samples: Option<NonZeroU32>,
    ) -> Result<Stage> {
        self.source = None;
        ensure!(
            tolerance_mm.is_finite() && tolerance_mm >= KERNEL_EPSILON,
            "tessellation tolerance must be finite and at least {KERNEL_EPSILON:e} mm"
        );
        let start = Instant::now();
        let import = self.document.import_solid(section, id)?;
        let meshed = import.solid.triangulation(tolerance_mm);
        let frame = Frame::from_shells(&meshed.boundaries)?;
        let mut source = SourceTessellation {
            section,
            id,
            tolerance_mm,
            shells: meshed.boundaries,
            frame,
            face_sources: import.provenance.faces.iter().map(|f| f.source).collect(),
            partial: false,
            distance_reference: None,
        };
        ensure!(
            source.face_sources.len() == source.shells.iter().map(|s| s.faces.len()).sum::<usize>(),
            "face provenance is not aligned with tessellation"
        );
        let mut stage = Stage::new(key(section, id), frame);
        stage.enable_measurement(deviation_samples.is_some());
        let lost: usize = import
            .shell_reports
            .iter()
            .map(ShellLoadReport::total_lost)
            .sum();
        if lost > 0 {
            stage.partial(format!(
                "{lost} source topology items were lost during import"
            ));
        }
        for (index, face) in source.shells.iter().flat_map(|s| &s.faces).enumerate() {
            let sources = source.group_sources(index);
            let label = sources
                .first()
                .cloned()
                .unwrap_or_else(|| format!("Imported face {index}"));
            let drop = classify_face_drop(
                face.surface.as_ref(),
                face.boundaries.iter().all(Vec::is_empty),
            );
            let group = stage.add_group(
                label,
                "STEP face".into(),
                sources,
                1,
                drop.map(|reason| format!("Face tessellation refused: {reason}")),
            )?;
            if let Some(mesh) = &face.surface {
                stage.add_mesh(mesh, face.orientation, group)?;
            }
            if let Some(reason) = drop {
                stage.partial(format!("Face {index} produced no usable mesh: {reason}"));
            }
            stage.info.topology_faces += 1;
        }
        source.partial = stage.info.status != StageStatus::Complete;
        let mut stage = stage.finish(start);
        if let Some(samples) = deviation_samples
            && let Some(triangles) = stage.measurement_triangles.take()
            && !source.partial
        {
            let started = Instant::now();
            source.distance_reference = TriangleSurfaceIndex::new(triangles)
                .map(|index| DistanceReference { index, samples });
            stage.info.deviation_reference_ms = source
                .distance_reference
                .as_ref()
                .map(|_| started.elapsed().as_secs_f64() * 1000.0);
        }
        self.source = Some(source);
        Ok(stage)
    }

    /// Recover analytic surfaces strictly from stitched source polygons.
    ///
    /// The caller supplies a chord allowance. Source IDs are attached afterward
    /// using polygon provenance; no STEP surfaces enter recognition.
    ///
    /// # Errors
    /// Returns an error for invalid allowances, missing tessellation, or
    /// inconsistent provenance or render geometry.
    pub fn recover_mesh(&self, chord_budget_mm: f64) -> Result<Stage> {
        ensure!(
            chord_budget_mm.is_finite() && chord_budget_mm > 0.0,
            "invalid mesh chord allowance"
        );
        let start = Instant::now();
        let source = self.source.as_ref().context("tessellate a body first")?;
        let mut stage = Stage::new(key(source.section, source.id), source.frame);
        stage.enable_measurement(source.distance_reference.is_some());
        if source.partial {
            stage.partial("Source import or tessellation is incomplete; coverage applies only to admitted input polygons");
        }
        stage.info.input_polygons = Some(0);
        stage.info.covered_polygons = Some(0);
        let options = NativeRecoveryOptions {
            analytic: AnalyticRecoveryOptions {
                source_chord_budget: Some(chord_budget_mm),
                evidence: EvidenceOptions {
                    source_position_uncertainty: self
                        .document
                        .source_uncertainty_mm(source.section, source.id)
                        .unwrap_or(0.0),
                    ..EvidenceOptions::default()
                },
                ..AnalyticRecoveryOptions::default()
            },
            hybrid: None,
        };
        let mut face_offset = 0;
        for (shell_index, shell) in source.shells.iter().enumerate() {
            let offset = face_offset;
            face_offset += shell.faces.len();
            let stitched = match stitch_compressed_shell_with_provenance(shell, KERNEL_EPSILON) {
                Ok(value) => value,
                Err(error) => {
                    source.report_stitch_failure(&mut stage, shell_index, offset, error)?;
                    continue;
                }
            };
            let mut observed = Ok(());
            if let Some(count) = &mut stage.info.input_polygons {
                *count += stitched.polygon_sources.len();
            }
            let result = recover_native_mesh(&stitched.mesh, &options, |component| {
                if observed.is_err() {
                    return;
                }
                observed = add_mesh_component(&mut stage, source, &stitched, offset, &component);
            });
            observed?;
            match result {
                Ok(recovery) if recovery.shell.is_some() => {}
                Ok(_) => stage.partial(format!(
                    "Shell {shell_index}: incomplete closed native reconstruction"
                )),
                Err(error) => stage.partial(format!("Shell {shell_index}: {error}")),
            }
        }
        let mut stage = stage.finish(start);
        stage.measure_against(source.distance_reference.as_ref());
        Ok(stage)
    }

    /// Recover the selected solid through the native STEP constructive path.
    ///
    /// Recovery uses the resolved source document, never the source polygon mesh.
    ///
    /// # Errors
    /// Returns an error if no body is selected, source recovery cannot run,
    /// or the admitted fragment produces invalid render geometry.
    pub fn recover_native(&mut self) -> Result<Stage> {
        let start = Instant::now();
        let source = self.source.as_ref().context("select a body first")?;
        let kernel = MonstertruckKernel::project_standard();
        let source_entity = self
            .document
            .source_section(source.section)
            .context("missing indexed source section")?
            .entity(source.id)
            .context("missing selected solid")?
            .source();
        if self
            .native
            .as_ref()
            .is_none_or(|(cached, _)| *cached != source_entity)
        {
            let targets = BTreeSet::from([source_entity]);
            let report = recover_complete_ir_with_kernel_document(
                &self.document,
                &kernel,
                SourceScope::Solids(&targets),
            )?;
            self.native = Some((source_entity, report));
        }
        let (_, report) = self.native.as_ref().context("missing native report")?;
        let mut stage = Stage::new(key(source.section, source.id), source.frame);
        let Some(selected) = report.selected_fragments().find(|f| {
            f.source_solid.data_section == source.section && f.source_solid.id == source.id
        }) else {
            stage.info.status = StageStatus::Unrecovered;
            stage
                .info
                .notes
                .push("No admitted constructive recovery for this body".into());
            for failure in report
                .kernel_recovery_failures
                .iter()
                .filter(|f| f.source.data_section == source.section && f.source.id == source.id)
            {
                stage.info.notes.push(failure.error.clone());
            }
            return Ok(stage.finish(start));
        };
        let fragment = &selected.fragment;
        stage.info.root = Some(fragment.root.0);
        stage.info.nodes = fragment
            .model
            .nodes
            .iter()
            .enumerate()
            .map(|(index, node)| {
                let provenance = fragment.model.provenance.get(&NodeId(index));
                ConstructiveNode {
                    id: index,
                    label: node_label(node).into(),
                    children: node.children().into_iter().map(|child| child.0).collect(),
                    sources: provenance
                        .into_iter()
                        .flat_map(|p| &p.source_entity_ids)
                        .map(|&id| key(source.section, id))
                        .collect(),
                    proof: provenance.map(|p| format!("{:?}", p.proof)),
                    residual_mm: provenance.and_then(|p| p.max_residual_mm),
                    parameters: node.clone(),
                    sketches: sketch::sketches(node),
                }
            })
            .collect();
        let verified = report
            .source_boundary_verified_solids
            .contains(&selected.source_solid);
        stage.info.native_boundary_verified = Some(verified);
        if !verified {
            stage.partial(
                "Constructive fragment not independently verified against the authored boundary",
            );
        }
        stage.enable_measurement(source.distance_reference.is_some());
        self.replay_native_shape(source, &fragment.model, fragment.root, &mut stage)?;
        let mut stage = stage.finish(start);
        stage.measure_against(source.distance_reference.as_ref());
        Ok(stage)
    }

    /// Replay one root-to-node occurrence of the recovered constructive graph, in the
    /// same body-local physical frame. Intermediate operations are not claimed
    /// to be independently equivalent to the finished source boundary.
    ///
    /// # Errors
    /// Returns an error when recovery is unavailable, belongs to another body,
    /// or the requested occurrence path is invalid.
    pub fn preview_native_node(&self, path: &[usize]) -> Result<Stage> {
        let start = Instant::now();
        let source = self.source.as_ref().context("select a body first")?;
        let (identity, report) = self.native.as_ref().context("recover this body first")?;
        ensure!(
            (identity.data_section, identity.id) == (source.section, source.id),
            "native recovery belongs to another body"
        );
        let selected = report
            .selected_fragments()
            .find(|f| f.source_solid == *identity)
            .context("no admitted constructive fragment")?;
        let fragment = &selected.fragment;
        let (model, evaluation_root) =
            occurrence::replay_occurrence(&fragment.model, fragment.root, path)?;
        let mut stage = Stage::new(key(source.section, source.id), source.frame);
        stage.info.preview_node = path.last().copied();
        stage.info.preview_path = Some(path.to_vec());
        stage.info.notes.push(
            "Intermediate constructive replay; final-body boundary proof does not apply".into(),
        );
        self.replay_native_shape(source, &model, evaluation_root, &mut stage)?;
        Ok(stage.finish(start))
    }

    fn replay_native_shape(
        &self,
        source: &SourceTessellation,
        model: &CadModel,
        evaluation_root: NodeId,
        stage: &mut Stage,
    ) -> Result<()> {
        let policy = MonstertruckKernel::standard_mm(native_step_recovery_mm(
            self.document
                .source_uncertainty_mm(source.section, source.id),
        ));
        match policy.evaluate(model, evaluation_root) {
            Ok(shape) => {
                let tessellated = shape.solid().compress().triangulation(source.tolerance_mm);
                let mut groups = if let Some(node) = stage.info.preview_node {
                    let node = NodeId(node);
                    let cad_node = model.node(node)?;
                    let sources = model
                        .provenance
                        .get(&node)
                        .into_iter()
                        .flat_map(|provenance| &provenance.source_entity_ids)
                        .map(|&id| key(source.section, id))
                        .collect();
                    let group = stage.add_group(
                        format!("{} · node {}", node_label(cad_node), node.0),
                        "Constructive intermediate".into(),
                        sources,
                        tessellated
                            .boundaries
                            .iter()
                            .map(|shell| shell.faces.len())
                            .sum(),
                        None,
                    )?;
                    vec![group; stage.info.groups[0].faces].into_iter()
                } else {
                    self.native_face_groups(source, &policy, &shape, stage)?
                        .into_iter()
                };
                for face in tessellated.boundaries.iter().flat_map(|shell| &shell.faces) {
                    let group = groups
                        .next()
                        .context("missing native face selection group")?;
                    if let Some(mesh) = &face.surface {
                        stage.add_mesh(mesh, face.orientation, group)?;
                    }
                    if let Some(reason) = classify_face_drop(
                        face.surface.as_ref(),
                        face.boundaries.iter().all(Vec::is_empty),
                    ) {
                        stage.partial(format!(
                            "Recovered solid face tessellation refused: {reason}"
                        ));
                    }
                    stage.info.topology_faces += 1;
                }
                ensure!(groups.next().is_none(), "unused native face groups");
            }
            Err(error) => stage.partial(format!("Constructive replay: {error:#}")),
        }
        Ok(())
    }

    /// Preserve complete certified carrier correspondence when available.
    ///
    /// Without proof, select connected, same-oriented analytic patches
    /// without inventing authored face identities.
    fn native_face_groups(
        &self,
        source: &SourceTessellation,
        policy: &MonstertruckKernel,
        shape: &EvaluatedShape,
        stage: &mut Stage,
    ) -> Result<Vec<u32>> {
        let faces = shape
            .solid()
            .boundaries()
            .iter()
            .map(|shell| shell.len())
            .sum();
        let correspondence = if stage.info.native_boundary_verified == Some(true) {
            self.certified_face_groups(source, policy, shape)
        } else {
            Err(anyhow::anyhow!("No verified final-body boundary"))
        };
        match correspondence {
            Ok(plan) => {
                let mut ids = Vec::with_capacity(plan.groups.len());
                for group in plan.groups {
                    let kind = support_kind(&group.support);
                    let label = format!(
                        "{kind} · {} source / {} native faces",
                        group.sources.len(),
                        group.faces
                    );
                    ids.push(stage.add_group(
                        label,
                        "Certified native carrier group".into(),
                        group.sources,
                        group.faces,
                        None,
                    )?);
                }
                stage.info.native_correspondence_faces = Some(faces);
                Ok(plan
                    .occurrences
                    .into_iter()
                    .map(|index| ids[index])
                    .collect())
            }
            Err(error) => {
                stage.info.native_correspondence_faces = Some(0);
                stage.info.notes.push(format!(
                    "Native face cross-selection unavailable: {error:#}"
                ));
                local_native_face_groups(shape.solid().boundaries(), stage)
            }
        }
    }

    fn certified_face_groups(
        &self,
        source: &SourceTessellation,
        policy: &MonstertruckKernel,
        shape: &EvaluatedShape,
    ) -> Result<NativeSelectionPlan> {
        let (step, layout) = policy.step_with_topology(shape)?;
        let rebuilt = ParsedStepSource::parse(step.as_bytes())?.exchange;
        let [section] = rebuilt.data.as_slice() else {
            anyhow::bail!("Native STEP projection must have one DATA section");
        };
        let authored = self
            .document
            .exchange()
            .data
            .get(source.section)
            .context("missing source DATA section")?;
        let proof = compare_analytic_boundaries(
            source.id,
            &authored.entities,
            u64::try_from(layout.root)?,
            &section.entities,
        );
        ensure!(
            proof.equivalent,
            "Authored and replayed boundary correspondence is not certified"
        );
        NativeSelectionPlan::new(source.section, layout, proof.face_groups)
    }
}

// Local topology grouping is intentionally independent of the authored
// carrier bijection. A proof may cover several disconnected components;
// its source IDs must never be copied onto each component individually.
fn local_native_face_groups(shells: &[Shell], stage: &mut Stage) -> Result<Vec<u32>> {
    let mut ids = Vec::new();
    for shell in shells {
        let offset = ids.len();
        ids.resize(offset + shell.len(), 0);
        for component in monstertruck_modeling::analytic_face_components(shell) {
            let count = component.len();
            let group = stage.add_group(
                format!("Native carrier · {count} faces"),
                "Native carrier · local only".into(),
                Vec::new(),
                count,
                None,
            )?;
            for face in component {
                ids[offset + face] = group;
            }
        }
    }
    ensure!(
        ids.iter().all(|&id| id != 0),
        "native face omitted from selection partition"
    );
    Ok(ids)
}

struct NativeSelectionGroup {
    support: OrientedSupportKey,
    sources: Vec<String>,
    faces: usize,
}

struct NativeSelectionPlan {
    groups: Vec<NativeSelectionGroup>,
    occurrences: Vec<usize>,
}

impl NativeSelectionPlan {
    fn new(
        section: usize,
        layout: monstertruck_io::step::save::StepModelEntityIds,
        proof: Vec<step_redox::boundary_proof::BoundaryFaceGroup>,
    ) -> Result<Self> {
        let mut group_by_face = HashMap::new();
        let mut groups = Vec::with_capacity(proof.len());
        for group in proof {
            let index = groups.len();
            for &face in &group.second_faces {
                ensure!(
                    group_by_face.insert(face, index).is_none(),
                    "native face appears in multiple proof groups"
                );
            }
            groups.push(NativeSelectionGroup {
                support: group.support,
                sources: group
                    .first_faces
                    .into_iter()
                    .map(|id| key(section, id))
                    .collect(),
                faces: group.second_faces.len(),
            });
        }
        let occurrences = layout
            .shells
            .into_iter()
            .flat_map(|shell| shell.faces)
            .map(|face| {
                group_by_face
                    .remove(&u64::try_from(face)?)
                    .context("exported face omitted from certified correspondence")
            })
            .collect::<Result<Vec<_>>>()?;
        ensure!(
            group_by_face.is_empty(),
            "proof contains a face outside the export layout"
        );
        Ok(Self {
            groups,
            occurrences,
        })
    }
}

const fn support_kind(support: &OrientedSupportKey) -> &'static str {
    match support {
        OrientedSupportKey::Plane { .. } => "Plane",
        OrientedSupportKey::Cylinder { .. } => "Cylinder",
        OrientedSupportKey::Cone { .. } => "Cone",
        OrientedSupportKey::Sphere { .. } => "Sphere",
        OrientedSupportKey::Torus { .. } => "Torus",
        OrientedSupportKey::SplineStrip { .. } => "Spline strip",
        OrientedSupportKey::ScrewStrip { .. } => "Screw strip",
    }
}

#[derive(Default)]
struct RegionEvidence {
    sources: BTreeSet<String>,
    polygons: BTreeSet<usize>,
}

fn region_evidence(
    source: &SourceTessellation,
    stitched: &StitchedShell,
    offset: usize,
    component_polygons: &[usize],
    region_by_polygon: &[usize],
    original_polygon_ids: &[usize],
) -> Result<HashMap<usize, RegionEvidence>> {
    let mut regions = HashMap::<usize, RegionEvidence>::new();
    ensure!(
        region_by_polygon.len() == original_polygon_ids.len(),
        "region provenance length mismatch"
    );
    for (&region, &local_polygon) in region_by_polygon.iter().zip(original_polygon_ids) {
        let polygon = *component_polygons
            .get(local_polygon)
            .context("missing component provenance")?;
        let face = *stitched
            .polygon_sources
            .get(polygon)
            .context("missing stitched provenance")?;
        let evidence = regions.entry(region).or_default();
        evidence.polygons.insert(polygon);
        evidence.sources.extend(source.group_sources(offset + face));
    }
    Ok(regions)
}

/// Keep local failure evidence proportional to the failed contact graph,
/// not the Cartesian product of regions and shared trims. Region IDs and
/// original vertex IDs are component-local.
fn failed_contact_evidence(
    recovery: &RecoveredAnalyticMesh,
) -> HashMap<usize, Vec<serde_json::Value>> {
    use serde_json::json;
    let partition = &recovery.reconciled.partition;
    let mut by_region = HashMap::<usize, Vec<serde_json::Value>>::new();
    for (trim_id, (trim, native)) in recovery
        .trims
        .trims
        .iter()
        .zip(&recovery.native.trims)
        .enumerate()
    {
        let Err(error) = native else { continue };
        let incident = std::iter::once(trim.regions.0).chain(trim.regions.1);
        let geometry = match trim.geometry {
            SharedTrimGeometry::Line(_) => "line",
            SharedTrimGeometry::Circle(_) => "circle",
            SharedTrimGeometry::Conic(_) => "conic",
            SharedTrimGeometry::ToroidalSection(_) => "toroidal section",
            SharedTrimGeometry::LinearSection(_) => "linear section",
            SharedTrimGeometry::Unresolved => "unresolved",
        };
        let ids = trim
            .source_edges
            .iter()
            .flat_map(|edge| edge.vertices)
            .collect::<BTreeSet<_>>();
        let mut sides = Vec::new();
        for region in incident.clone() {
            let carrier = partition.carriers.get(region).copied().flatten();
            let (kind, parameters) = carrier_description(carrier);
            let residual = |positions: &[Point3]| -> Option<f64> {
                let carrier = carrier?;
                ids.iter().try_fold(0.0_f64, |maximum, &id| {
                    let point = *positions.get(id)?;
                    Some(maximum.max(carrier.measure_segment(point, point)?.witnessed_max))
                })
            };
            sides.push(json!({
                "region": region,
                "kind": kind,
                "carrier": parameters,
                "source_vertex_residual_mm": residual(&recovery.evidence.source.positions),
                "reconciled_vertex_residual_mm": residual(&recovery.reconciled.positions)
            }));
        }
        let endpoints = trim
            .source_edges
            .first()
            .zip(trim.source_edges.last())
            .map(|(first, last)| [first.vertices[0], last.vertices[1]]);
        let points = endpoints.and_then(|ids| {
            let a = recovery.evidence.source.positions.get(ids[0])?;
            let b = recovery.evidence.source.positions.get(ids[1])?;
            Some([[a.x, a.y, a.z], [b.x, b.y, b.z]])
        });
        let record = json!({
            "trim": trim_id,
            "contact_path": trim.contact_path,
            "geometry": geometry,
            "error": error.to_string(),
            "source_edges": trim.source_edges.len(),
            "endpoint_vertices": endpoints,
            "source_endpoints_mm": points,
            "incident_carriers": sides
        });
        for region in incident {
            by_region.entry(region).or_default().push(record.clone());
        }
    }
    by_region
}

fn report_screw_candidates(
    stage: &mut Stage,
    source: &SourceTessellation,
    stitched: &StitchedShell,
    offset: usize,
    component: &NativeComponentReport<'_>,
    recovery: &RecoveredAnalyticMesh,
) -> Result<()> {
    let Some(chord_budget) = recovery.trims.source_chord_budget else {
        return Ok(());
    };
    // Separate fit from discretization: reserve most of the known filled
    // facet allowance for chord curvature, not displacement of vertices.
    let options = ScrewRegionOptions {
        vertex_tolerance: 0.1 * chord_budget,
        chord_budget: 0.99 * chord_budget,
        max_seed_trials: 32,
        max_subdivision_depth: 6,
    };
    let found = discover_contact_screw_regions(recovery, options);
    if found.limited {
        stage.info.notes.push(format!(
            "Screw carrier discovery reached its seed budget after {} trials (largest probe: {} supports; largest growth: {} supports)",
            found.seed_trials, found.largest_probe_supports, found.largest_trial_supports
        ));
    }
    for region in found.regions {
        let strip = region.bounded_strip(chord_budget, 4096);
        let mut sources = BTreeSet::new();
        let mut polygons = BTreeSet::new();
        for support in region.supports {
            for &local in &recovery.evidence.planar_supports[support].source_face_indices {
                let original = recovery.evidence.source.provenance.original_polygon_ids[local];
                let polygon = *component
                    .original_polygons
                    .get(original)
                    .context("missing screw component provenance")?;
                let face = *stitched
                    .polygon_sources
                    .get(polygon)
                    .context("missing screw stitched provenance")?;
                polygons.insert(polygon);
                sources.extend(source.group_sources(offset + face));
            }
        }
        let carrier = region.carrier;
        let (lo_theta, hi_theta, lo_r, hi_r) = region.vertex_chart.iter().fold(
            (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ),
            |(lo, hi, rmin, rmax), &(_, [theta, r])| {
                (lo.min(theta), hi.max(theta), rmin.min(r), rmax.max(r))
            },
        );
        stage.info.screw_candidates.push(ScrewCandidateReport {
            sources: sources.into_iter().collect(),
            input_polygons: polygons.len(),
            parameters: serde_json::json!({
                "axis_origin_mm": [carrier.origin.x, carrier.origin.y, carrier.origin.z],
                "axis": [carrier.axis.x, carrier.axis.y, carrier.axis.z],
                "reference_direction": [carrier.reference.x, carrier.reference.y, carrier.reference.z],
                "advance_per_radian_mm": carrier.advance,
                "pitch_per_turn_mm": carrier.advance * std::f64::consts::TAU,
                "radial_slope": carrier.radial_slope,
                "axial_intercept_mm": carrier.intercept,
                "unwrapped_angle_range_rad": [lo_theta, hi_theta],
                "radius_range_mm": [lo_r, hi_r],
                "vertex_residual_mm": region.max_vertex_residual,
                "vertex_budget_mm": options.vertex_tolerance,
                "filled_facet_bound_mm": region.max_facet_bound,
                "chord_budget_mm": chord_budget,
                "enclosing_angle_range_rad": region.domain.angle_range,
                "enclosing_radius_range_mm": region.domain.radius_range,
                "rational_segments": strip.as_ref().map(monstertruck_modeling::mesh_recovery::ScrewStripApproximation::segment_count),
                "rational_axial_bound_mm": strip.as_ref().map(|strip| strip.max_axial_error),
                "combined_filled_facet_bound_mm": strip.as_ref().map(|strip| region.max_facet_bound + strip.max_axial_error),
                "pinched_boundary_vertices": region.pinched_vertices,
            }),
        });
    }
    Ok(())
}

fn add_mesh_component(
    stage: &mut Stage,
    source: &SourceTessellation,
    stitched: &StitchedShell,
    offset: usize,
    component: &NativeComponentReport<'_>,
) -> Result<()> {
    let recovery = match component.analytic {
        Ok(value) => value,
        Err(error) => {
            stage.partial(format!("Mesh component recognition: {error}"));
            return Ok(());
        }
    };
    report_screw_candidates(stage, source, stitched, offset, component, recovery)?;
    let partition = &recovery.reconciled.partition;
    let mut regions = region_evidence(
        source,
        stitched,
        offset,
        component.original_polygons,
        &partition.region_by_polygon,
        &recovery.evidence.source.provenance.original_polygon_ids,
    )?;
    let mut failed_contacts = failed_contact_evidence(recovery);
    for region in &recovery.native.regions {
        let carrier = partition.carriers.get(region.region).copied().flatten();
        let (kind, mut parameters) = carrier_description(carrier);
        let evidence = regions.remove(&region.region).unwrap_or_default();
        let input_polygons = evidence.polygons.len();
        let sources = evidence.sources.into_iter().collect();
        let faces = region.faces.as_ref().map_or(0, Vec::len);
        let diagnostic = region.faces.as_ref().err().map(ToString::to_string);
        if diagnostic.is_some() {
            stage.info.status = StageStatus::Partial;
            let contacts = failed_contacts.remove(&region.region).unwrap_or_default();
            if let Some(object) = parameters
                .as_mut()
                .and_then(serde_json::Value::as_object_mut)
            {
                object.insert("failed_contacts".into(), serde_json::Value::Array(contacts));
                object.insert(
                    "chart_obstacles".into(),
                    serde_json::json!(
                        region
                            .chart_obstacles
                            .iter()
                            .map(|obstacle| format!("{obstacle:?}"))
                            .collect::<Vec<_>>()
                    ),
                );
                object.insert(
                    "face_obstacles".into(),
                    serde_json::json!(
                        region
                            .face_obstacles
                            .iter()
                            .map(|obstacle| format!("{obstacle:?}"))
                            .collect::<Vec<_>>()
                    ),
                );
            }
        }
        let group = stage.add_group(
            format!("{kind} · region {}", region.region),
            kind.into(),
            sources,
            faces,
            diagnostic,
        )?;
        if let Some(group_info) = stage.info.groups.last_mut() {
            group_info.parameters = parameters;
            group_info.input_polygons = Some(input_polygons);
        }
        if let Ok(faces) = &region.faces {
            let mut refused_faces = Vec::new();
            let region_shell: Shell = faces.iter().cloned().collect();
            let tessellated = region_shell.compress().triangulation(source.tolerance_mm);
            for face in &tessellated.faces {
                if let Some(mesh) = &face.surface {
                    stage.add_mesh(mesh, face.orientation, group)?;
                }
                if let Some(reason) = classify_face_drop(
                    face.surface.as_ref(),
                    face.boundaries.iter().all(Vec::is_empty),
                ) {
                    refused_faces.push(reason.to_string());
                }
            }
            if !refused_faces.is_empty() {
                let reason = format!(
                    "{} recovered faces refused tessellation: {}",
                    refused_faces.len(),
                    refused_faces.join(", ")
                );
                stage.partial(reason.clone());
                if let Some(group_info) = stage.info.groups.last_mut() {
                    group_info.diagnostic = Some(reason);
                }
            }
            stage.info.topology_faces += faces.len();
            if let Some(covered) = &mut stage.info.covered_polygons {
                *covered += input_polygons;
            }
        }
    }
    Ok(())
}

fn carrier_description(
    carrier: Option<SurfaceCarrier>,
) -> (&'static str, Option<serde_json::Value>) {
    use serde_json::json;
    match carrier {
        Some(SurfaceCarrier::Plane { origin, normal }) => (
            "Plane",
            Some(json!({
                "origin_mm": [origin.x,origin.y,origin.z],
                "normal": [normal.x,normal.y,normal.z]
            })),
        ),
        Some(SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            radius_at_origin,
            slope,
        }) => (
            if slope == 0.0 { "Cylinder" } else { "Cone" },
            Some(json!({
                "axis_origin_mm":[origin.x,origin.y,origin.z],
                "axis":[axis.x,axis.y,axis.z],
                "radius_at_origin_mm":radius_at_origin,
                "slope":slope
            })),
        ),
        Some(SurfaceCarrier::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            profile_radius,
        }) => (
            if radial_center == 0.0 {
                "Sphere"
            } else {
                "Toroidal carrier"
            },
            Some(json!({
                "axial_center_mm":[axial_center.x,axial_center.y,axial_center.z],
                "axis":[axis.x,axis.y,axis.z],
                "radial_center_mm":radial_center,
                "profile_radius_mm":profile_radius
            })),
        ),
        None => ("Unresolved", None),
    }
}

const fn node_label(node: &CadNode) -> &'static str {
    match node {
        CadNode::Primitive(Primitive::Box { .. }) => "Box",
        CadNode::Primitive(Primitive::Cylinder { .. }) => "Cylinder",
        CadNode::Primitive(Primitive::Sphere { .. }) => "Sphere",
        CadNode::Extrude { .. } => "Extrusion",
        CadNode::Revolve { .. } => "Revolution",
        CadNode::Sweep { .. } => "Sweep",
        CadNode::Loft { .. } => "Loft",
        CadNode::Boolean { .. } => "Boolean",
        CadNode::EdgeTreatment { .. } => "Edge treatment",
        CadNode::Transform { .. } => "Transform",
        CadNode::SolverTolerance { .. } => "Solver tolerance",
        CadNode::Pattern { .. } => "Pattern",
        CadNode::Assembly { .. } => "Assembly",
        CadNode::PeriodicChain(_) => "Periodic chain",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn stitch_failure_retains_the_authored_face_for_inspection() -> Result<()> {
        let bytes = include_bytes!("../../../validation/fixtures/native_body_corpus_box.step");
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        let source = session.tessellate(body.section, body.id.parse()?, 0.01, None)?;
        let expected = source
            .info
            .groups
            .first()
            .context("source face")?
            .sources
            .clone();
        ensure!(
            !expected.is_empty(),
            "source face must have an authored identity"
        );
        // Fault injection: a shell missing an emitted face is not admitted
        // into mesh recognition, but that authored face is inspectable.
        session
            .source
            .as_mut()
            .context("source tessellation")?
            .shells[0]
            .faces[0]
            .surface = None;
        let result = session.recover_mesh(0.01)?;
        assert_eq!(result.info.status, StageStatus::Partial);
        assert_eq!(result.info.triangles, 0);
        let diagnostic = result
            .info
            .groups
            .iter()
            .find(|group| group.diagnostic.is_some())
            .context("source-linked failure")?;
        assert_eq!(diagnostic.sources, expected);
        assert_eq!(diagnostic.polygons, 0);
        assert_eq!(diagnostic.faces, 0);
        Ok(())
    }

    #[test]
    fn local_native_selection_joins_chart_halves_without_claiming_source_ids() -> Result<()> {
        use monstertruck_modeling::{Vector3, Wire, builder};

        // Same cylinder carrier in two disconnected patches. Each half-turn
        // is a topology face, but the paired chart halves are one selection.
        let make_band = |y: f64| -> Result<Shell> {
            let first = builder::vertex(Point3::new(2.0, y, 0.0));
            let last = builder::vertex(Point3::new(2.0, y + 1.0, 0.0));
            let wire: Wire = vec![builder::line(&first, &last)].into();
            Ok(builder::revolve(
                &wire,
                Point3::new(0.0, 0.0, 0.0),
                Vector3::y(),
                builder::SweepAngle::Closed,
                2,
            )?)
        };
        let shell: Shell = make_band(0.0)?.into_iter().chain(make_band(3.0)?).collect();
        let mut stage = Stage::new(
            "local-replay".into(),
            Frame {
                center_mm: [0.0; 3],
                span_mm: 4.0,
            },
        );
        let ids = local_native_face_groups(&[shell], &mut stage)?;
        assert_eq!(ids.len(), 4);
        assert_eq!(ids[0], ids[1]);
        assert_eq!(ids[2], ids[3]);
        assert_ne!(ids[0], ids[2]);
        assert_eq!(stage.info.groups.len(), 2);
        for group in &stage.info.groups {
            assert_eq!(group.faces, 2);
            assert_eq!(group.sources, Vec::<String>::new());
        }
        Ok(())
    }

    #[test]
    fn synthetic_frustum_mesh_recovery_preserves_source_groups() -> Result<()> {
        let bytes = include_bytes!("../../../validation/fixtures/native_conical_frustum.step");
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        let source = session.tessellate(body.section, body.id.parse()?, 0.01, None)?;
        assert_eq!(source.info.status, StageStatus::Complete);
        assert!(source.info.triangles > 0);
        let mesh = session.recover_mesh(0.01)?;
        assert_eq!(mesh.info.input_polygons, Some(source.info.triangles));
        assert!(mesh.info.triangles > 0, "{:?}", mesh.info.notes);
        let covered = mesh.info.covered_polygons.context("mesh coverage")?;
        assert!(covered > 0 && covered <= source.info.triangles);
        assert!(
            mesh.info
                .groups
                .iter()
                .any(|group| group.polygons > 0 && !group.sources.is_empty())
        );
        Ok(())
    }

    #[test]
    fn authored_screw_groove_displays_complete_certified_native_replay() -> Result<()> {
        let bytes = include_bytes!("../../../validation/fixtures/synthetic_screw_groove.step");
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        let source = session.tessellate(body.section, body.id.parse()?, 0.01, None)?;
        assert_eq!(
            source.info.status,
            StageStatus::Complete,
            "{:?}",
            source.info.notes
        );
        assert!(source.info.triangles > 0);
        let native = session.recover_native()?;
        assert_eq!(
            native.info.status,
            StageStatus::Complete,
            "{:?}",
            native.info.notes
        );
        assert_eq!(native.info.native_boundary_verified, Some(true));
        assert!(native.info.triangles > 0);
        assert_eq!(
            native.info.native_correspondence_faces,
            Some(native.info.topology_faces)
        );
        let authored_faces = source
            .info
            .groups
            .iter()
            .flat_map(|group| &group.sources)
            .collect::<BTreeSet<_>>();
        let recovered_faces = native
            .info
            .groups
            .iter()
            .flat_map(|group| &group.sources)
            .collect::<BTreeSet<_>>();
        assert_eq!(recovered_faces, authored_faces);
        assert!(
            native
                .info
                .groups
                .iter()
                .any(|group| group.label.starts_with("Screw strip") && group.polygons > 0)
        );
        assert_eq!(native.vertices.len(), native.info.triangles * 18);
        assert_eq!(native.triangle_groups.len(), native.info.triangles);
        // Keep the large source regression on the optimized native kernel;
        // the browser separately exercises the same transfer/provenance
        // contract on an authored frustum.
        let mesh = session.recover_mesh(0.01)?;
        assert_eq!(mesh.info.input_polygons, Some(source.info.triangles));
        assert!(mesh.info.triangles > 0, "{:?}", mesh.info.notes);
        let covered = mesh.info.covered_polygons.context("mesh coverage")?;
        assert!(covered > 0 && covered <= source.info.triangles);
        assert!(
            mesh.info
                .groups
                .iter()
                .any(|group| group.polygons > 0 && !group.sources.is_empty())
        );
        assert_eq!(mesh.triangle_groups.len(), mesh.info.triangles);
        Ok(())
    }

    #[test]
    fn authored_radial_slot_selects_native_carriers() -> Result<()> {
        let bytes = include_bytes!("../../../validation/fixtures/synthetic_radial_slot.step");
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        session.tessellate(body.section, body.id.parse()?, 0.01, None)?;
        let native = session.recover_native()?;
        assert!(native.info.triangles > 0);
        assert!(native.info.groups.len() < native.info.topology_faces);
        assert_eq!(
            native
                .info
                .groups
                .iter()
                .map(|group| group.faces)
                .sum::<usize>(),
            native.info.topology_faces
        );
        assert!(
            native
                .info
                .groups
                .iter()
                .any(|group| group.faces > 1 && group.polygons > 0)
        );
        if native.info.native_boundary_verified != Some(true) {
            assert_eq!(native.info.native_correspondence_faces, Some(0));
            assert!(
                native
                    .info
                    .groups
                    .iter()
                    .all(|group| group.sources.is_empty())
            );
        }
        Ok(())
    }

    #[test]
    fn nested_constructive_graph_replays_intermediate_solid() -> Result<()> {
        let bytes = include_bytes!("../../../validation/fixtures/boundary_boss_nested.step");
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        let section = body.section;
        let id = body.id.parse()?;
        let source = session.tessellate(section, id, 0.01, None)?;
        assert!(source.info.triangles > 0);
        let native = session.recover_native()?;
        let root = native.info.root.context("missing recovered root")?;
        let children = &native.info.nodes[root].children;
        assert!(
            !children.is_empty(),
            "expected a multi-node constructive fixture"
        );
        let child = children[0];
        let replay = session.preview_native_node(&[root, child])?;
        assert_eq!(replay.info.preview_node, Some(child));
        assert!(replay.info.triangles > 0);
        assert!(replay.info.native_boundary_verified.is_none());
        assert_eq!(replay.info.frame.center_mm, source.info.frame.center_mm);
        assert_ne!(
            replay.vertices, native.vertices,
            "intermediate must not substitute final solid"
        );
        Ok(())
    }

    #[test]
    fn recovered_frustum_sketch_and_placed_revolution_match_full_body() -> Result<()> {
        let bytes = include_bytes!("../../../validation/fixtures/native_conical_frustum.step");
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        let section = body.section;
        let id = body.id.parse()?;
        session.tessellate(section, id, 0.01, None)?;
        let native = session.recover_native()?;
        let root = native.info.root.context("missing recovered root")?;
        let mut path = vec![root];
        loop {
            let node = &native.info.nodes[*path.last().context("empty occurrence")?];
            if matches!(&node.parameters, CadNode::Revolve { .. }) {
                let sketch = node.sketches.first().context("missing base sketch")?;
                assert!(sketch.error.is_none());
                assert!(sketch.axis.is_some());
                assert_eq!(sketch.loops.len(), 1);
                assert!(sketch.loops[0].len() >= 4);
                break;
            }
            ensure!(
                node.children.len() == 1,
                "expected placed frustum revolution"
            );
            path.push(node.children[0]);
        }
        let replay = session.preview_native_node(&path)?;
        assert_eq!(replay.info.preview_path.as_deref(), Some(path.as_slice()));
        assert!(replay.info.triangles > 0);
        // Selecting an underlying revolution removes no geometric operation
        // from this fixture; therefore its vertex stream is unchanged.
        assert_eq!(replay.vertices, native.vertices);
        Ok(())
    }

    #[test]
    fn spherical_cap_source_preview_has_a_complete_dome_and_disk() -> Result<()> {
        let bytes = include_bytes!(
            "../../../../monstertruck-io/tests/fixtures/occt-spherical-cap-seam.step"
        );
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        let section = body.section;
        let id = body.id.parse()?;
        let source = session.tessellate(section, id, 0.001, None)?;
        assert_eq!(
            source.info.status,
            StageStatus::Complete,
            "{:?}",
            source.info.notes
        );
        assert_eq!(source.info.topology_faces, 2);
        let dome = source
            .info
            .groups
            .iter()
            .find(|group| group.sources.iter().any(|id| id == "0:#17"))
            .context("authored spherical face")?;
        assert!(dome.diagnostic.is_none());
        let exact_area = 2.0 * std::f64::consts::PI * 0.13 * 0.057;
        assert!((dome.surface_area_mm2 - exact_area).abs() < 0.001);
        let native = session.recover_native()?;
        assert_eq!(
            native.info.status,
            StageStatus::Complete,
            "{:?}",
            native.info.notes
        );
        assert_eq!(native.info.native_boundary_verified, Some(true));
        assert!((source.info.surface_area_mm2 - native.info.surface_area_mm2).abs() < 0.002);
        Ok(())
    }

    fn group_bounds(stage: &Stage, group: u32) -> ([f32; 3], [f32; 3]) {
        let mut minimum = [f32::INFINITY; 3];
        let mut maximum = [f32::NEG_INFINITY; 3];
        for (triangle, &id) in stage
            .vertices
            .as_chunks::<18>()
            .0
            .iter()
            .zip(&stage.triangle_groups)
        {
            if id == group {
                for vertex in triangle.as_chunks::<6>().0 {
                    for axis in 0..3 {
                        minimum[axis] = minimum[axis].min(vertex[axis]);
                        maximum[axis] = maximum[axis].max(vertex[axis]);
                    }
                }
            }
        }
        (minimum, maximum)
    }

    #[test]
    fn actual_step_box_through_three_paths() -> Result<()> {
        let bytes = include_bytes!("../../../validation/fixtures/native_body_corpus_box.step");
        let mut session = PreviewSession::open(bytes)?;
        let body = session.summary().bodies.first().context("fixture body")?;
        let section = body.section;
        let id = body.id.parse()?;
        let record = session.source_text(section, id)?;
        assert!(record.starts_with(&format!("#{id}=MANIFOLD_SOLID_BREP(")));
        assert!(session.source_text(usize::MAX, id).is_err());
        let source = session.tessellate(section, id, 0.01, NonZeroU32::new(2048))?;
        assert!(source.info.triangles > 0);
        assert!(source.info.surface_area_mm2 > 0.0);
        assert_eq!(source.vertices.len(), source.triangle_groups.len() * 18);
        assert!(
            source
                .info
                .groups
                .iter()
                .all(|group| !group.sources.is_empty())
        );
        let native = session.recover_native()?;
        assert!(!native.info.nodes.is_empty());
        assert!(native.info.triangles > 0);
        assert_eq!(native.info.native_correspondence_faces, Some(6));
        assert_eq!(native.info.groups.len(), 6);
        for group in &native.info.groups {
            assert_eq!(group.faces, 1);
            assert_eq!(group.sources.len(), 1);
            let original = source
                .info
                .groups
                .iter()
                .find(|original| original.sources == group.sources)
                .context("native carrier lost its authored face")?;
            let (native_min, native_max) = group_bounds(&native, group.id);
            let (source_min, source_max) = group_bounds(&source, original.id);
            for (actual, expected) in native_min
                .into_iter()
                .chain(native_max)
                .zip(source_min.into_iter().chain(source_max))
            {
                assert!(
                    (actual - expected).abs() <= f32::EPSILON,
                    "native face is not on its authored carrier"
                );
            }
        }
        let native_distance = native
            .info
            .surface_deviation
            .as_ref()
            .context("native deviation")?;
        assert!(native_distance.source_to_result.sampled_max_mm < 1e-8);
        assert!(native_distance.result_to_source.sampled_max_mm < 1e-8);
        assert!((native.info.surface_area_mm2 - source.info.surface_area_mm2).abs() < 1e-8);
        let root = native.info.root.context("missing root")?;
        let preview = session.preview_native_node(&[root])?;
        assert_eq!(preview.info.preview_node, Some(root));
        assert!(preview.info.native_boundary_verified.is_none());
        assert_eq!(preview.vertices, native.vertices);
        assert!(session.preview_native_node(&[usize::MAX]).is_err());
        let mesh = session.recover_mesh(0.01)?;
        assert!(mesh.info.triangles > 0);
        let mesh_distance = mesh
            .info
            .surface_deviation
            .as_ref()
            .context("mesh deviation")?;
        assert!(mesh_distance.source_to_result.sampled_max_mm < 1e-8);
        assert!(mesh_distance.result_to_source.sampled_max_mm < 1e-8);
        assert!(
            mesh.info
                .groups
                .iter()
                .all(|group| !group.sources.is_empty())
        );
        assert_eq!(source.info.frame.center_mm, native.info.frame.center_mm);
        assert_eq!(source.info.frame.center_mm, mesh.info.frame.center_mm);
        assert!(
            session
                .tessellate(section, id, KERNEL_EPSILON / 2.0, None)
                .is_err()
        );
        assert!(session.recover_mesh(0.01).is_err());
        assert!(session.recover_native().is_err());
        Ok(())
    }
}

#[cfg(target_arch = "wasm32")]
pub mod browser;
