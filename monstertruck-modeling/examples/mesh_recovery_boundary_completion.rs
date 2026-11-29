//! Enumerate source-supported open-boundary hypotheses without source CAD.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, BoundaryCompletionOptions, BoundaryPolygonOrigin, NativeHybridOptions,
    NativeRecoveryOptions, SurfaceRegionBudget, recover_analytic_mesh,
    source_boundary_completion_candidates,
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
        args.len() == 3 || args.len() == 4 && args[3] == "--recover",
        "usage: mesh_recovery_boundary_completion INPUT.obj SOURCE_CHORD_BUDGET OUTPUT_DIR [--recover]"
    );
    let source = PathBuf::from(&args[0]);
    let budget: f64 = args[1].to_str().context("numeric budget")?.parse()?;
    ensure!(
        budget.is_finite() && budget > 0.0,
        "positive finite source budget required"
    );
    let out = PathBuf::from(&args[2]);
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let analytic = AnalyticRecoveryOptions {
        source_chord_budget: Some(budget),
        ..Default::default()
    };
    let recovery = recover_analytic_mesh(&mesh, &analytic)?;
    let trim = analytic.trim_options(&recovery.evidence);
    let report = source_boundary_completion_candidates(
        &recovery,
        BoundaryCompletionOptions {
            fit_tolerance: trim.absolute_tolerance,
            max_facet_displacement: budget,
            chord_budget: budget,
            max_boundary_vertices: 128,
            max_trials: 8192,
            max_candidates: 16,
        },
    )?;
    fs::create_dir_all(&out)?;
    let options = NativeRecoveryOptions {
        analytic,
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
    let mut rows = Vec::new();
    for (i, candidate) in report.candidates.iter().enumerate() {
        let path = out.join(format!("candidate-{i}.obj"));
        obj::write(candidate.mesh(), BufWriter::new(File::create_new(&path)?))?;
        let e = candidate.evidence();
        let provenance = candidate
            .polygon_origins()
            .iter()
            .map(|p| match p {
                BoundaryPolygonOrigin::Source(id) => json!({"source":id}),
                BoundaryPolygonOrigin::Completion => json!("completion"),
            })
            .collect::<Vec<_>>();
        let mut row = json!({"path":path,"boundary":e.boundary,"supporting_region":e.supporting_region,
            "carrier":format!("{:?}",e.carrier),"insertion":e.insertion,"subdivided_polygon":e.subdivided_polygon,
            "observed_facet_deviation":e.observed_facet_deviation,"inferred_carrier_deviation":e.inferred_carrier_deviation,
            "remaining_boundary_edges":e.remaining_boundary_edges,"polygon_origins":provenance});
        if args.len() == 4 && e.remaining_boundary_edges == 0 {
            let remaining = candidate.remaining_recovery_options(&options)?;
            let shell_path = out.join(format!("candidate-{i}.shell.json"));
            candidate_recovery::recover_candidate(
                &remaining,
                |observe| candidate.recover_native(&options, observe),
                &shell_path,
                &mut row,
            )?;
        }
        rows.push(row);
    }
    println!(
        "{}",
        json!({"source":source,"source_chord_budget":budget,"trials":report.trials,"limited":report.limited,"candidates":rows})
    );
    Ok(())
}
