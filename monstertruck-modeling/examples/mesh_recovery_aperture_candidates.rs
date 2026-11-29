//! Enumerate explicit source-only topology hypotheses for collapsed apertures.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, AperturePolygonOrigin, CollapsedApertureCandidate,
    NativeComponentReport, NativeHybridOptions, NativeRecoveryOptions, SurfaceRegionBudget,
    collapsed_aperture_candidates,
};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

#[derive(Default)]
struct RecoveryBounds {
    components: Vec<Value>,
    hybrid: bool,
    deviation: f64,
    displacement: f64,
    seam_deviation: f64,
}

impl RecoveryBounds {
    fn observe(&mut self, part: &NativeComponentReport<'_>) {
        let native = match part.hybrid {
            Some(Ok(search)) => {
                self.hybrid = true;
                for patch in &search.refined.recovery.patches {
                    self.deviation = self.deviation.max(patch.deviation_upper_bound);
                    self.displacement = self.displacement.max(patch.vertex_displacement);
                    self.seam_deviation = self.seam_deviation.max(patch.seam_deviation_upper_bound);
                }
                Some(&search.refined.recovery.native)
            }
            _ => part.analytic.ok().map(|recovery| &recovery.native),
        };
        if let Some(native) = native {
            self.displacement = self.displacement.max(native.max_vertex_displacement);
        }
        self.components.push(json!({
            "candidate_polygon_ids": part.original_polygons,
            "independently_closed_source": part.independently_closed_source,
            "native_faces": part.shell.map(|shell| shell.len()),
            "analytic_error": part.analytic.err().map(ToString::to_string),
            "hybrid_error": part.hybrid.and_then(Result::err).map(ToString::to_string),
            "analytic_seconds": part.analytic_duration.as_secs_f64(),
            "hybrid_seconds": part.hybrid_duration.as_secs_f64(),
        }));
    }
}

fn recover_candidate(
    candidate: &CollapsedApertureCandidate,
    options: &NativeRecoveryOptions,
    shell_path: &Path,
    report: &mut Value,
) -> Result<()> {
    let remaining = candidate.remaining_recovery_options(options)?;
    report["remaining_chord_budget"] = json!(remaining.analytic.source_chord_budget);
    report["remaining_vertex_budget"] = json!(remaining.hybrid.map(|h| h.budget.vertex));
    let mut bounds = RecoveryBounds::default();
    let start = std::time::Instant::now();
    let native = candidate.recover_native(options, |part| bounds.observe(&part))?;
    report["native_seconds"] = json!(start.elapsed().as_secs_f64());
    report["native_faces"] = json!(native.shell.as_ref().map(|s| s.len()));
    report["native_components"] = json!(native.component_count);
    let condition = native
        .shell
        .as_ref()
        .map(|s| format!("{:?}", s.shell_condition()));
    let exported = if let Some(shell) = native.shell {
        let mut writer = BufWriter::new(File::create_new(shell_path)?);
        serde_json::to_writer(&mut writer, &shell.compress())?;
        writer.flush()?;
        true
    } else {
        false
    };
    report["hybrid"] = json!({
        "recovery_kind": if bounds.hybrid { "hybrid" } else { "analytic" },
        "native_faces": report["native_faces"],
        "shell_condition": condition,
        "shell_exported": exported,
        "component_count": native.component_count,
        "released_polygons": native.released_polygons,
        "max_deviation": bounds.deviation,
        "max_native_vertex_displacement": bounds.displacement,
        "max_seam_deviation": bounds.seam_deviation,
        "component_reports": bounds.components,
    });
    if exported {
        report["native_shell"] = json!(shell_path);
    }
    Ok(())
}

fn read_positive_usize(arg: Option<std::ffi::OsString>) -> Result<usize> {
    let value = arg
        .context("expected positive work limit")?
        .to_str()
        .context("non-UTF8 work limit")?
        .parse::<usize>()?;
    ensure!(value > 0, "work limits must be positive");
    Ok(value)
}

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let source = PathBuf::from(args.next().context("source OBJ")?);
    let budget = args
        .next()
        .context("source chord budget")?
        .into_string()
        .map_err(|_| anyhow::anyhow!("invalid budget"))?
        .parse::<f64>()?;
    let out = PathBuf::from(args.next().context("output directory")?);
    let options = match args.next() {
        None => None,
        Some(flag) if flag == "--recover" => Some(None),
        Some(flag) if flag == "--recover-hybrid" => Some(Some(NativeHybridOptions {
            budget: SurfaceRegionBudget {
                vertex: budget,
                chord: budget,
            },
            max_released_polygons: read_positive_usize(args.next())?,
            max_states_per_component: read_positive_usize(args.next())?,
            max_trials_per_component: read_positive_usize(args.next())?,
            simplify_planar_fans: true,
        })),
        Some(_) => anyhow::bail!("unknown option"),
    };
    ensure!(
        args.next().is_none(),
        "usage: mesh_recovery_aperture_candidates input.obj budget output_directory [--recover | --recover-hybrid MAX_POLYGONS MAX_STATES MAX_TRIALS]"
    );
    let options = options.map(|hybrid| NativeRecoveryOptions {
        analytic: AnalyticRecoveryOptions {
            source_chord_budget: Some(budget),
            ..Default::default()
        },
        hybrid,
    });
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let candidates = collapsed_aperture_candidates(&mesh, budget)?;
    fs::create_dir_all(&out)?;
    let mut reports = Vec::new();
    for (i, candidate) in candidates.into_iter().enumerate() {
        let path = out.join(format!("candidate-{i}.obj"));
        obj::write(candidate.mesh(), BufWriter::new(File::create(&path)?))?;
        let e = candidate.evidence();
        let provenance = candidate
            .polygon_origins()
            .iter()
            .map(|origin| match origin {
                AperturePolygonOrigin::Source(id) => json!({"source":id}),
                AperturePolygonOrigin::ReconstructedCap => json!("cap"),
                AperturePolygonOrigin::ReconstructedWall => json!("wall"),
            })
            .collect::<Vec<_>>();
        let mut report = json!({"path":path,"depth":e.depth,"deviation_upper_bound":e.deviation_upper_bound,
            "cap_polygons":e.cap_polygons,"wall_polygons":e.wall_polygons,"floor_polygons":e.floor_polygons,
            "floor_ring":e.floor_ring,"contact_edges":e.contact_edges,"polygon_origins":provenance});
        if let Some(options) = &options {
            let shell_path = out.join(format!("candidate-{i}.shell.json"));
            recover_candidate(&candidate, options, &shell_path, &mut report)?;
        }
        reports.push(report);
    }
    println!(
        "{}",
        json!({"source":source,"source_chord_budget":budget,"candidates":reports})
    );
    Ok(())
}
