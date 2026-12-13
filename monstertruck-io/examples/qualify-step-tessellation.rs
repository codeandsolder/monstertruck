//! Corpus qualification of the native STEP importer and tessellator.
//! Emits one JSON record per solid and settings combination.

use anyhow::{Context, Result, ensure};
use clap::{Parser, ValueEnum};
use monstertruck_io::step::load::{
    ParsedStepSource, ShellLoadReport, StepCoordinateSpace, StepFaceProvenance, StepSolidImport,
    convert::StepCompressedTrimmedSolid, step_geometry::Surface,
};
use monstertruck_meshing::prelude::*;
use monstertruck_topology::shell::ShellCondition;
use serde_json::{Value, json};
use std::{
    path::{Path, PathBuf},
    process::{Command, Stdio},
    thread,
    time::{Duration, Instant},
};

#[path = "qualification/deflection.rs"]
mod deflection;

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Primitive {
    Triangles,
    PreferQuads,
    AllQuads,
    IsoQuads,
}

impl From<Primitive> for TessellationPrimitiveMode {
    fn from(value: Primitive) -> Self {
        match value {
            Primitive::Triangles => Self::Triangles,
            Primitive::PreferQuads => Self::PreferQuads,
            Primitive::AllQuads => Self::AllQuads,
            Primitive::IsoQuads => Self::IsoQuads,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Search {
    Exact,
    Robust,
}

#[derive(Clone, Copy)]
struct Settings {
    tolerance: f64,
    search: Search,
    primitive: Primitive,
    diagnose_boundary: bool,
    audit_deflection: bool,
}

#[derive(Parser)]
struct Args {
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
    /// Absolute chord tolerances in millimetres; repeat for a matrix.
    #[arg(long = "tolerance", default_value = "0.01")]
    tolerances: Vec<f64>,
    /// Projection strategy; repeat to compare exact and nearest-point search.
    #[arg(long, value_enum, default_value = "exact")]
    search: Vec<Search>,
    /// Primitive preference; repeat to compare multiple modes.
    #[arg(long, value_enum, default_value = "triangles")]
    primitive: Vec<Primitive>,
    /// Include the implicated source edge samples and mesh for stitching refusals.
    #[arg(long)]
    diagnose_boundary: bool,
    /// Audit filled facets against analytic carriers and tensor spline UV patches.
    #[arg(long)]
    audit_deflection: bool,
    /// Qualify only these source solid IDs; repeat to select multiple solids.
    #[arg(long = "body")]
    bodies: Vec<u64>,
    #[arg(long)]
    section: Option<usize>,
    /// Isolate each file/settings case in a subprocess with this time budget.
    #[arg(long, value_parser = clap::value_parser!(u64).range(1..))]
    case_timeout_seconds: Option<u64>,
}

#[derive(Default)]
struct MeshMetrics {
    area: f64,
    triangles: usize,
    triangle_faces: usize,
    quad_faces: usize,
    collapsed_quad_faces: usize,
    other_faces: usize,
    degenerate: usize,
    invalid: bool,
}

impl MeshMetrics {
    fn from_mesh(mesh: &PolygonMesh) -> Self {
        let mut metrics = Self {
            invalid: mesh
                .positions()
                .iter()
                .any(|p| ![p.x, p.y, p.z].into_iter().all(f64::is_finite)),
            triangle_faces: mesh.tri_faces().len(),
            quad_faces: mesh.quad_faces().len(),
            collapsed_quad_faces: mesh
                .quad_faces()
                .iter()
                .filter(|quad| {
                    quad.iter().enumerate().any(|(index, vertex)| {
                        quad[..index]
                            .iter()
                            .any(|previous| previous.pos == vertex.pos)
                    })
                })
                .count(),
            other_faces: mesh.other_faces().len(),
            ..Self::default()
        };
        for triangle in mesh.faces().triangle_iter() {
            let [Some(a), Some(b), Some(c)] =
                triangle.map(|vertex| mesh.positions().get(vertex.pos).copied())
            else {
                metrics.invalid = true;
                continue;
            };
            let area = (b - a).cross(c - a).magnitude() * 0.5;
            if !area.is_finite() {
                metrics.invalid = true;
            } else if area == 0.0 {
                metrics.degenerate += 1;
            } else {
                metrics.area += area;
                metrics.triangles += 1;
            }
        }
        metrics.invalid |= !metrics.area.is_finite();
        metrics
    }

    fn accumulate(&mut self, other: &Self) {
        self.area += other.area;
        self.triangles += other.triangles;
        self.triangle_faces += other.triangle_faces;
        self.quad_faces += other.quad_faces;
        self.collapsed_quad_faces += other.collapsed_quad_faces;
        self.other_faces += other.other_faces;
        self.degenerate += other.degenerate;
        self.invalid |= other.invalid;
    }

    const fn failure(&self) -> Option<&'static str> {
        if self.invalid {
            Some("invalid-geometry")
        } else if self.triangles == 0 {
            Some("zero-area")
        } else {
            None
        }
    }
}

fn stitch_failure(
    error: MeshStitchError,
    meshed: &TriangulatedCompressedShell,
    face_provenance: &[StepFaceProvenance],
    diagnose: bool,
) -> Value {
    let face = match error {
        MeshStitchError::MissingFace(face)
        | MeshStitchError::BoundaryMismatch(face)
        | MeshStitchError::UnmatchedBoundary { face, .. } => Some(face),
        _ => None,
    };
    let source = face
        .and_then(|index| face_provenance.get(index))
        .and_then(|provenance| provenance.source.face_surface_id);
    let mut result = json!({"closed":false,"error":error.to_string(),"face":face,"source":source});
    if diagnose && let Some(face) = face.and_then(|index| meshed.faces.get(index)) {
        let edges = face.boundaries.iter().map(|wire| wire.iter().map(|usage| {
            let edge = &meshed.edges[usage.index];
            json!({"edge":usage.index,"orientation":usage.orientation,"vertices":edge.vertices,
                "samples":edge.curve.iter().map(|point| [point.x,point.y,point.z]).collect::<Vec<_>>()})
        }).collect::<Vec<_>>()).collect::<Vec<_>>();
        let mesh = face.surface.as_ref().map(|mesh| json!({
            "positions":mesh.positions().iter().map(|point| [point.x,point.y,point.z]).collect::<Vec<_>>(),
            "uv":mesh.uv_coords().iter().map(|point| [point.x,point.y]).collect::<Vec<_>>(),
            "polygons":mesh.face_iter().map(|polygon| polygon.iter().map(|vertex| vertex.pos).collect::<Vec<_>>()).collect::<Vec<_>>(),
        }));
        result["boundary_diagnostics"] =
            json!({"orientation":face.orientation,"wires":edges,"mesh":mesh});
    }
    result
}

fn project(
    surface: &Surface,
    point: Point3,
    hint: Option<(f64, f64)>,
    trials: usize,
    search: Search,
) -> Option<(f64, f64)> {
    surface
        .search_parameter(point, hint, trials)
        .or_else(|| surface.search_parameter(point, None, trials))
        .or_else(|| {
            if matches!(search, Search::Robust) {
                surface
                    .search_nearest_parameter(point, hint, trials)
                    .or_else(|| surface.search_nearest_parameter(point, None, trials))
            } else {
                None
            }
        })
}

fn qualify(
    import: &StepSolidImport<StepCompressedTrimmedSolid>,
    settings: Settings,
) -> Result<Value> {
    let start = Instant::now();
    let _ = reset_unresolved_facet_face_count();
    let options = TessellationOptions {
        tolerance: settings.tolerance,
        primitive: TessellationPrimitiveOptions {
            mode: settings.primitive.into(),
            ..Default::default()
        },
        ..Default::default()
    };
    let search = |surface: &Surface, point, hint| {
        project(surface, point, hint, options.search_trials, settings.search)
    };
    let mut deflection = settings.audit_deflection.then(deflection::Audit::default);
    let mut missing = Vec::new();
    let mut shells = Vec::new();
    let mut faces = 0;
    let mut totals = MeshMetrics::default();
    let mut tessellation_time = Duration::ZERO;
    let mut stitch_time = Duration::ZERO;
    for (shell_index, shell) in import.solid.boundaries.iter().enumerate() {
        let phase_start = Instant::now();
        let meshed = trimmed_cshell_triangulation_with(shell, options, search);
        tessellation_time += phase_start.elapsed();
        let face_start = faces;
        for (face_index, face) in meshed.faces.iter().enumerate() {
            let provenance = import
                .provenance
                .faces
                .get(faces)
                .context("face provenance is not aligned")?;
            faces += 1;
            let metrics = face.surface.as_ref().map(MeshMetrics::from_mesh);
            let failure = classify_face_drop(
                face.surface.as_ref(),
                face.boundaries.iter().all(Vec::is_empty),
            )
            .map(FaceDropReason::tag)
            .or_else(|| metrics.as_ref().and_then(MeshMetrics::failure));
            if let Some(reason) = failure {
                missing.push(json!({"shell":shell_index,"face":face_index,"source":provenance.source.face_surface_id,"reason":reason}));
            }
            if let Some(metrics) = metrics {
                totals.accumulate(&metrics);
            }
        }
        if let Some(audit) = &mut deflection {
            audit.observe_shell(
                shell,
                &meshed,
                &import.provenance.faces[face_start..faces],
                shell_index,
                settings.tolerance,
            )?;
        }
        let phase_start = Instant::now();
        let stitched = stitch_compressed_shell(&meshed, KERNEL_EPSILON);
        stitch_time += phase_start.elapsed();
        let topology = match stitched {
            Ok(mesh) => {
                let condition = mesh.shell_condition();
                let closed = condition == ShellCondition::Closed;
                json!({"closed":closed,"condition":format!("{condition:?}"),"volume":closed.then(|| mesh.volume())})
            }
            Err(error) => stitch_failure(
                error,
                &meshed,
                &import.provenance.faces[face_start..faces],
                settings.diagnose_boundary,
            ),
        };
        shells.push(topology);
    }
    let (import_lost, losses) = import_losses(import);
    ensure!(
        faces == import.provenance.faces.len(),
        "face provenance is not aligned"
    );
    let mut result = json!({
        "unresolved_analytic_faces":unresolved_facet_face_count(),
        "faces":faces,"triangles":totals.triangles,"triangle_faces":totals.triangle_faces,
        "quad_faces":totals.quad_faces,"collapsed_quad_faces":totals.collapsed_quad_faces,
        "other_faces":totals.other_faces,"degenerate":totals.degenerate,"area":totals.area,
        "missing":missing,"import_lost":import_lost,"import_losses":losses,"shells":shells,
        "tessellation_ms":tessellation_time.as_secs_f64()*1000.0,"stitch_ms":stitch_time.as_secs_f64()*1000.0,
        "elapsed_ms":start.elapsed().as_secs_f64()*1000.0
    });
    if let Some(audit) = deflection {
        result["deflection"] = audit.finish();
    }
    Ok(result)
}

fn import_losses(import: &StepSolidImport<StepCompressedTrimmedSolid>) -> (usize, Vec<Value>) {
    let import_lost: usize = import
        .shell_reports
        .iter()
        .map(ShellLoadReport::total_lost)
        .sum();
    let losses = import.shell_reports.iter().flat_map(ShellLoadReport::losses).map(|(category,reason,tally)| {
        json!({"category":format!("{category:?}"),"reason":format!("{reason:?}"),"count":tally.count,"first_id":tally.first_id,"detail":tally.first_detail})
    }).collect::<Vec<_>>();
    (import_lost, losses)
}

fn qualify_file(input: &Path, args: &Args, settings: &[Settings]) -> Result<()> {
    let bytes = std::fs::read(input)?;
    let document = ParsedStepSource::parse(&bytes)?.resolve(StepCoordinateSpace::Millimetres);
    let mut count = 0;
    for section in 0..document.len() {
        if args.section.is_some_and(|wanted| wanted != section) {
            continue;
        }
        let table = document.table(section).context("missing DATA section")?;
        let mut ids = table
            .manifold_solid_brep
            .keys()
            .copied()
            .collect::<Vec<_>>();
        ids.sort_unstable();
        for id in ids
            .into_iter()
            .filter(|id| args.bodies.is_empty() || args.bodies.contains(id))
        {
            count += 1;
            let import = document.import_solid(section, id);
            let source_uncertainty_mm = document.source_uncertainty_mm(section, id);
            for &setting in settings {
                let result = import
                    .as_ref()
                    .map_err(|error| anyhow::anyhow!("{error:#}"))
                    .and_then(|import| qualify(import, setting));
                let (status, metrics) = match result {
                    Ok(metrics) => ("evaluated", metrics),
                    Err(error) => ("error", json!({"error":format!("{error:#}")})),
                };
                println!(
                    "{}",
                    json!({"path":input,"section":section,"body":id.to_string(),"source_uncertainty_mm":source_uncertainty_mm,"tol":setting.tolerance,"search":format!("{:?}",setting.search),"primitive":format!("{:?}",setting.primitive),"status":status,"metrics":metrics})
                );
            }
        }
    }
    if count == 0 {
        for setting in settings {
            println!(
                "{}",
                json!({"path":input,"tol":setting.tolerance,"search":format!("{:?}",setting.search),"primitive":format!("{:?}",setting.primitive),"status":"no-solid"})
            );
        }
    }
    Ok(())
}

fn report_process_failure(input: &Path, setting: Settings, status: &str, detail: &str) {
    println!(
        "{}",
        json!({"path":input,"tol":setting.tolerance,"search":format!("{:?}",setting.search),
            "primitive":format!("{:?}",setting.primitive),"status":status,"error":detail})
    );
}

fn run_isolated_case(
    input: &Path,
    args: &Args,
    setting: Settings,
    timeout: Duration,
) -> Result<()> {
    let executable = std::env::current_exe()?;
    let search = setting
        .search
        .to_possible_value()
        .context("missing search argument")?;
    let primitive = setting
        .primitive
        .to_possible_value()
        .context("missing primitive argument")?;
    let mut command = Command::new(executable);
    command
        .arg("--tolerance")
        .arg(setting.tolerance.to_string())
        .arg("--search")
        .arg(search.get_name())
        .arg("--primitive")
        .arg(primitive.get_name())
        .stdin(Stdio::null());
    if let Some(section) = args.section {
        command.arg("--section").arg(section.to_string());
    }
    for body in &args.bodies {
        command.arg("--body").arg(body.to_string());
    }
    if setting.diagnose_boundary {
        command.arg("--diagnose-boundary");
    }
    if setting.audit_deflection {
        command.arg("--audit-deflection");
    }
    let mut child = command.arg("--").arg(input).spawn()?;
    let start = Instant::now();
    loop {
        if let Some(status) = child.try_wait()? {
            if !status.success() {
                report_process_failure(input, setting, "process-error", &status.to_string());
            }
            break;
        }
        let remaining = timeout.saturating_sub(start.elapsed());
        if remaining.is_zero() {
            if let Err(error) = child.kill() {
                // A process may have exited between the status check and kill.
                if child.try_wait()?.is_none() {
                    return Err(error.into());
                }
            }
            child.wait()?;
            report_process_failure(
                input,
                setting,
                "timeout",
                &format!("{timeout:?} case budget exceeded"),
            );
            break;
        }
        thread::sleep(remaining.min(Duration::from_millis(25)));
    }
    Ok(())
}

fn main() -> Result<()> {
    let args = Args::parse();
    ensure!(
        args.tolerances
            .iter()
            .all(|tol| tol.is_finite() && *tol >= KERNEL_EPSILON),
        "invalid world-space tolerance"
    );
    let primitives = &args.primitive;
    let diagnose_boundary = args.diagnose_boundary;
    let audit_deflection = args.audit_deflection;
    let settings = args
        .tolerances
        .iter()
        .flat_map(|&tolerance| {
            args.search.iter().flat_map(move |&search| {
                primitives.iter().map(move |&primitive| Settings {
                    tolerance,
                    search,
                    primitive,
                    diagnose_boundary,
                    audit_deflection,
                })
            })
        })
        .collect::<Vec<_>>();
    for input in &args.inputs {
        if let Some(seconds) = args.case_timeout_seconds {
            for &setting in &settings {
                if let Err(error) =
                    run_isolated_case(input, &args, setting, Duration::from_secs(seconds))
                {
                    report_process_failure(input, setting, "process-error", &format!("{error:#}"));
                }
            }
        } else if let Err(error) = qualify_file(input, &args, &settings) {
            for setting in &settings {
                println!(
                    "{}",
                    json!({"path": input, "tol": setting.tolerance, "search":format!("{:?}",setting.search),"primitive":format!("{:?}",setting.primitive),"status": "error", "error": format!("{error:#}")})
                );
            }
        }
    }
    Ok(())
}
