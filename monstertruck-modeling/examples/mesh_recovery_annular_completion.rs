//! Enumerate explicit incomplete annulus hypotheses without reference CAD.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, BoundaryCompletionOptions, BoundaryPolygonOrigin, NativeHybridOptions,
    NativeRecoveryOptions, SurfaceRegionBudget, recover_analytic_mesh, recover_native_mesh,
    source_annular_completion_candidates,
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
        "usage: mesh_recovery_annular_completion INPUT.obj SOURCE_CHORD_BUDGET OUTPUT_DIR [--recover]"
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
    let report = source_annular_completion_candidates(
        &recovery,
        BoundaryCompletionOptions {
            fit_tolerance: trim.absolute_tolerance,
            max_facet_displacement: budget,
            chord_budget: budget,
            max_boundary_vertices: 512,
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
        let provenance = candidate
            .polygon_origins()
            .iter()
            .map(|p| match p {
                BoundaryPolygonOrigin::Source(id) => json!({"source":id}),
                BoundaryPolygonOrigin::Completion => json!("completion"),
            })
            .collect::<Vec<_>>();
        let mut row = json!({"path":path,"replaced_planar_polygons":candidate.replaced_planar_polygons(),
            "rims":candidate.rims().map(|r|json!({"center":r.center,"normal":r.normal,"radius":r.radius,"max_vertex_radial_residual":r.max_vertex_radial_residual,"max_chord_radial_residual":r.max_chord_radial_residual})),
            "subdivision_deviation":candidate.subdivision_deviation(),"observed_planar_deviation":candidate.observed_planar_deviation(),
            "remaining_boundary_edges":candidate.remaining_boundary_edges(),"polygon_origins":provenance});
        if args.len() == 4 && candidate.remaining_boundary_edges() == 0 {
            let remaining = candidate.remaining_recovery_options(&options)?;
            candidate_recovery::recover_candidate(
                &remaining,
                |observe| recover_native_mesh(candidate.mesh(), &remaining, observe),
                &out.join(format!("candidate-{i}.shell.json")),
                &mut row,
            )?;
        }
        rows.push(row);
    }
    println!(
        "{}",
        json!({"source":source,"source_chord_budget":budget,"limited":report.limited,"candidates":rows})
    );
    Ok(())
}
