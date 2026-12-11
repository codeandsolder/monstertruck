//! Explicit source uncertainty seam normalization, with original provenance.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, NativeRecoveryOptions, recover_native_mesh, source_sliver_candidate,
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
    let uncertainty: f64 = args
        .next()
        .context("source position uncertainty")?
        .to_str()
        .context("numeric uncertainty")?
        .parse()?;
    let budget: f64 = args
        .next()
        .context("source chord budget")?
        .to_str()
        .context("numeric budget")?
        .parse()?;
    ensure!(
        budget.is_finite() && budget > 0.0,
        "positive finite source budget required"
    );
    let out = PathBuf::from(args.next().context("output directory")?);
    let options = match args.next() {
        None => None,
        Some(flag) if flag == "--recover-hybrid" => Some(NativeRecoveryOptions {
            analytic: AnalyticRecoveryOptions {
                source_chord_budget: Some(budget),
                ..Default::default()
            },
            hybrid: Some(recovery_policy::hybrid_options(budget, &mut args)?),
        }),
        Some(_) => anyhow::bail!(
            "usage: mesh_recovery_sliver_candidate INPUT.obj SOURCE_POSITION_UNCERTAINTY SOURCE_CHORD_BUDGET OUTPUT_DIR [--recover-hybrid MAX_POLYGONS MAX_STATES MAX_TRIALS]"
        ),
    };
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let candidate = source_sliver_candidate(&mesh, uncertainty)?;
    let mut rows = Vec::new();
    if let Some(candidate) = candidate {
        fs::create_dir_all(&out)?;
        let path = out.join("candidate-0.obj");
        obj::write(candidate.mesh(), BufWriter::new(File::create_new(&path)?))?;
        let repairs=candidate.repairs().iter().map(|r|json!({
            "round":r.round,"removed_polygon":r.removed_polygon,"subdivided_polygon":r.subdivided_polygon,
            "long_edge":r.long_edge,"inserted_vertex":r.inserted_vertex,"deviation":r.deviation,
        })).collect::<Vec<_>>();
        let mut row = json!({"path":path,"polygon_origins":candidate.polygon_origins(),
            "repairs":repairs,"deviation":candidate.deviation()});
        if let Some(options) = &options {
            let remaining = candidate.remaining_recovery_options(options)?;
            candidate_recovery::recover_candidate(
                &remaining,
                |observe| recover_native_mesh(candidate.mesh(), &remaining, observe),
                &out.join("candidate-0.shell.json"),
                &mut row,
            )?;
        }
        rows.push(row);
    }
    println!(
        "{}",
        json!({"source":source,"source_position_uncertainty":uncertainty,"source_chord_budget":budget,"candidates":rows})
    );
    Ok(())
}
