//! Enumerate explicit source-only topology hypotheses for collapsed apertures.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, AperturePolygonOrigin, NativeRecoveryOptions,
    collapsed_aperture_candidates,
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter},
    path::PathBuf,
};

#[path = "common/candidate_recovery.rs"]
mod candidate_recovery;

#[path = "common/recovery_policy.rs"]
mod recovery_policy;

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
        Some(flag) if flag == "--recover-hybrid" => {
            Some(Some(recovery_policy::hybrid_options(budget, &mut args)?))
        }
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
