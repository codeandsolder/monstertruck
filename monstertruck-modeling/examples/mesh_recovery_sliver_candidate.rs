//! Explicit source uncertainty seam normalization, with original provenance.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, NativeHybridOptions, NativeRecoveryOptions, SurfaceRegionBudget,
    recover_native_mesh, source_sliver_candidate,
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter},
    path::PathBuf,
};
#[path = "common/candidate_recovery.rs"]
mod candidate_recovery;

fn main() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    ensure!(
        args.len() == 4 || args.len() == 5 && args[4] == "--recover",
        "usage: mesh_recovery_sliver_candidate INPUT.obj SOURCE_POSITION_UNCERTAINTY SOURCE_CHORD_BUDGET OUTPUT_DIR [--recover]"
    );
    let source = PathBuf::from(&args[0]);
    let uncertainty: f64 = args[1].to_str().context("numeric uncertainty")?.parse()?;
    let budget: f64 = args[2].to_str().context("numeric budget")?.parse()?;
    ensure!(
        budget.is_finite() && budget > 0.0,
        "positive finite source budget required"
    );
    let out = PathBuf::from(&args[3]);
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let candidate = source_sliver_candidate(&mesh, uncertainty)?;
    let mut rows = Vec::new();
    if let Some(candidate) = candidate {
        fs::create_dir_all(&out)?;
        let path = out.join("candidate-0.obj");
        obj::write(candidate.mesh(), BufWriter::new(File::create_new(&path)?))?;
        let options = NativeRecoveryOptions {
            analytic: AnalyticRecoveryOptions {
                source_chord_budget: Some(budget),
                ..Default::default()
            },
            hybrid: Some(NativeHybridOptions {
                budget: SurfaceRegionBudget {
                    vertex: budget,
                    chord: budget,
                },
                max_released_polygons: 768,
                max_states_per_component: 16384,
                max_trials_per_component: 16,
                simplify_planar_fans: true,
            }),
        };
        let repairs=candidate.repairs().iter().map(|r|json!({
            "round":r.round,"removed_polygon":r.removed_polygon,"subdivided_polygon":r.subdivided_polygon,
            "long_edge":r.long_edge,"inserted_vertex":r.inserted_vertex,"deviation":r.deviation,
        })).collect::<Vec<_>>();
        let mut row = json!({"path":path,"polygon_origins":candidate.polygon_origins(),
            "repairs":repairs,"deviation":candidate.deviation()});
        if args.len() == 5 {
            let remaining = candidate.remaining_recovery_options(&options)?;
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
