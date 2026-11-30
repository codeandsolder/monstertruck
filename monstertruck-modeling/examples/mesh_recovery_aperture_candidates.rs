//! Enumerate explicit source-only topology hypotheses for collapsed apertures.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, AperturePolygonOrigin, NativeHybridOptions, NativeRecoveryOptions,
    SurfaceRegionBudget, collapsed_aperture_candidates,
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter},
    path::PathBuf,
};

#[path = "common/candidate_recovery.rs"]
mod candidate_recovery;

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
            let remaining = candidate.remaining_recovery_options(options)?;
            candidate_recovery::recover_candidate(
                &remaining,
                |observe| candidate.recover_native(options, observe),
                &shell_path,
                &mut report,
            )?;
        }
        reports.push(report);
    }
    println!(
        "{}",
        json!({"source":source,"source_chord_budget":budget,"candidates":reports})
    );
    Ok(())
}
