//! Replay source-only partial planar strip completion, with explicit provenance.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, BoundaryCompletionOptions, BoundaryPolygonOrigin, NativeHybridOptions,
    NativeRecoveryOptions, StripCompletionOptions, SurfaceRegionBudget, recover_analytic_mesh,
    recover_native_mesh, source_strip_completion_candidate,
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
        "usage: mesh_recovery_strip_completion INPUT.obj SOURCE_CHORD_BUDGET MAX_STRIP_WIDTH OUTPUT_DIR [--recover]"
    );
    let source = PathBuf::from(&args[0]);
    let budget: f64 = args[1].to_str().context("numeric chord budget")?.parse()?;
    let width: f64 = args[2].to_str().context("numeric strip width")?.parse()?;
    ensure!(
        budget.is_finite() && budget > 0.0 && width.is_finite() && width > 0.0,
        "positive finite physical limits required"
    );
    let out = PathBuf::from(&args[3]);
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let analytic = AnalyticRecoveryOptions {
        source_chord_budget: Some(budget),
        ..Default::default()
    };
    let recovery = recover_analytic_mesh(&mesh, &analytic)?;
    let trim = analytic.trim_options(&recovery.evidence);
    let result = source_strip_completion_candidate(
        &recovery,
        StripCompletionOptions {
            boundary: BoundaryCompletionOptions {
                fit_tolerance: trim.absolute_tolerance,
                max_facet_displacement: budget,
                chord_budget: budget,
                max_boundary_vertices: 512,
                max_trials: 8192,
                max_candidates: 512,
            },
            max_strip_width: width,
        },
    )?;
    let Some(candidate) = result else {
        println!("{}", json!({"source":source,"candidate":null}));
        return Ok(());
    };
    fs::create_dir_all(&out)?;
    let path = out.join("candidate.obj");
    obj::write(&candidate.mesh, BufWriter::new(File::create_new(&path)?))?;
    let provenance = candidate
        .polygon_origins
        .iter()
        .map(|p| match p {
            BoundaryPolygonOrigin::Source(id) => json!({"source":id}),
            BoundaryPolygonOrigin::Completion => json!("completion"),
        })
        .collect::<Vec<_>>();
    let strips = candidate
        .strips
        .iter()
        .map(|s| {
            json!({
                "replaced_planar_polygons":s.replaced_polygons,"carrier_regions":s.carrier_regions,
                "stations":s.stations,"max_width":s.max_width,
                "observed_planar_deviation":s.observed_planar_deviation,
                "subdivision_deviation":s.subdivision_deviation,
            })
        })
        .collect::<Vec<_>>();
    let mut row = json!({
        "source":source,"candidate":path,"source_chord_budget":budget,"max_strip_width":width,
        "strips":strips,"remaining_boundary_edges":candidate.remaining_boundary_edges,
        "limited":candidate.limited,"polygon_origins":provenance,
    });
    if args.len() == 5 && candidate.remaining_boundary_edges == 0 {
        let options = NativeRecoveryOptions {
            analytic,
            hybrid: Some(NativeHybridOptions {
                budget: SurfaceRegionBudget {
                    vertex: budget,
                    chord: budget,
                },
                max_released_polygons: 4096,
                max_states_per_component: 16384,
                max_trials_per_component: 16,
                simplify_planar_fans: true,
            }),
        };
        let remaining = candidate.remaining_recovery_options(&options)?;
        candidate_recovery::recover_candidate(
            &remaining,
            |observe| recover_native_mesh(&candidate.mesh, &remaining, observe),
            &out.join("candidate.shell.json"),
            &mut row,
        )?;
    }
    println!("{}", row);
    Ok(())
}
