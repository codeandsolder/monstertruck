//! Replay source-only planar strip and pinched rim completion with provenance.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::{PolygonMesh, obj};
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, BoundaryCompletionOptions, BoundaryPolygonOrigin, NativeHybridOptions,
    NativeRecoveryOptions, PinchedRimOptions, RecoveredAnalyticMesh, StripCompletionOptions,
    SurfaceRegionBudget, recover_analytic_mesh, recover_native_mesh, source_pinched_rim_completion,
    source_strip_completion_candidate,
};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter},
    path::PathBuf,
};
#[path = "common/candidate_recovery.rs"]
mod candidate_recovery;

struct Args {
    source: PathBuf,
    output: PathBuf,
    budget: f64,
    width: f64,
    repair_budget: Option<f64>,
    pinched: bool,
    recover: bool,
}

impl Args {
    fn parse() -> Result<Self> {
        let args = std::env::args_os().skip(1).collect::<Vec<_>>();
        ensure!(
            args.len() >= 4,
            "usage: mesh_recovery_strip_completion INPUT.obj SOURCE_CHORD_BUDGET MAX_STRIP_WIDTH OUTPUT_DIR [--pinched REPAIR_BUDGET | --repair-budget REPAIR_BUDGET] [--recover]"
        );
        let budget: f64 = args[1].to_str().context("numeric chord budget")?.parse()?;
        let width: f64 = args[2].to_str().context("numeric strip width")?.parse()?;
        ensure!(
            budget.is_finite() && budget > 0.0 && width.is_finite() && width > 0.0,
            "positive finite physical limits required"
        );
        let mut flags = args[4..].iter();
        let mut repair_budget = None;
        let mut pinched = false;
        let mut recover = false;
        while let Some(flag) = flags.next() {
            if flag == "--recover" && !recover {
                recover = true;
            } else if (flag == "--pinched" || flag == "--repair-budget") && repair_budget.is_none()
            {
                let cap: f64 = flags
                    .next()
                    .and_then(|x| x.to_str())
                    .context("numeric repair budget")?
                    .parse()?;
                ensure!(
                    cap.is_finite() && cap > 0.0 && cap < budget,
                    "repair budget must be positive and smaller than source allowance"
                );
                repair_budget = Some(cap);
                pinched = flag == "--pinched";
            } else {
                anyhow::bail!("unknown or duplicate completion option: {flag:?}");
            }
        }
        Ok(Self {
            source: PathBuf::from(&args[0]),
            output: PathBuf::from(&args[3]),
            budget,
            width,
            repair_budget,
            pinched,
            recover,
        })
    }
}

struct Candidate {
    mesh: PolygonMesh,
    origins: Vec<BoundaryPolygonOrigin>,
    remaining: NativeRecoveryOptions,
    open_edges: usize,
    evidence: Value,
}

fn ordinary(
    recovery: &RecoveredAnalyticMesh,
    policy: StripCompletionOptions,
    options: &NativeRecoveryOptions,
) -> Result<Option<Candidate>> {
    let Some(c) = source_strip_completion_candidate(recovery, policy)? else {
        return Ok(None);
    };
    let remaining = c.remaining_recovery_options(options)?;
    let strips = c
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
    Ok(Some(Candidate {
        remaining,
        mesh: c.mesh,
        origins: c.polygon_origins,
        open_edges: c.remaining_boundary_edges,
        evidence: json!({"strips":strips,"limited":c.limited}),
    }))
}

fn pinched(
    recovery: &RecoveredAnalyticMesh,
    policy: StripCompletionOptions,
    options: &NativeRecoveryOptions,
) -> Result<Option<Candidate>> {
    let Some(c) = source_pinched_rim_completion(
        recovery,
        PinchedRimOptions {
            strip: policy,
            max_coverage_cells: 1_000_000,
        },
    )?
    else {
        return Ok(None);
    };
    let remaining = c.remaining_recovery_options(options)?;
    let paths = c
        .paths
        .iter()
        .map(|p| {
            json!({"reference_region":p.reference_region,
        "source_paths":p.source_paths,"stations":p.stations,"max_width":p.max_width})
        })
        .collect::<Vec<_>>();
    Ok(Some(Candidate {
        remaining,
        mesh: c.mesh,
        origins: c.polygon_origins,
        open_edges: c.remaining_boundary_edges,
        evidence: json!({"paths":paths,"replaced_planar_polygons":c.replaced_polygons,
            "observed_planar_deviation":c.observed_planar_deviation,"subdivision_deviation":c.subdivision_deviation,
            "coverage_cells":c.coverage_cells,"repair_budget":policy.boundary.max_facet_displacement}),
    }))
}

fn main() -> Result<()> {
    let args = Args::parse()?;
    let mesh = obj::read(BufReader::new(File::open(&args.source)?))?;
    let analytic = AnalyticRecoveryOptions {
        source_chord_budget: Some(args.budget),
        ..Default::default()
    };
    let recovery = recover_analytic_mesh(&mesh, &analytic)?;
    let trim = analytic.trim_options(&recovery.evidence);
    let policy = StripCompletionOptions {
        boundary: BoundaryCompletionOptions {
            fit_tolerance: trim.absolute_tolerance,
            max_facet_displacement: args.repair_budget.unwrap_or(args.budget),
            chord_budget: args.budget,
            max_boundary_vertices: 512,
            max_trials: 8192,
            max_candidates: 512,
        },
        max_strip_width: args.width,
    };
    let options = NativeRecoveryOptions {
        analytic,
        hybrid: Some(NativeHybridOptions {
            budget: SurfaceRegionBudget {
                vertex: args.budget,
                chord: args.budget,
            },
            max_released_polygons: 4096,
            max_states_per_component: 16384,
            max_trials_per_component: 16,
            simplify_planar_fans: true,
        }),
    };
    let result = if args.pinched {
        pinched(&recovery, policy, &options)?
    } else {
        ordinary(&recovery, policy, &options)?
    };
    let Some(candidate) = result else {
        println!("{}", json!({"source":args.source,"candidate":null}));
        return Ok(());
    };
    fs::create_dir_all(&args.output)?;
    let path = args.output.join("candidate.obj");
    obj::write(&candidate.mesh, BufWriter::new(File::create_new(&path)?))?;
    let provenance = candidate
        .origins
        .iter()
        .map(|p| match p {
            BoundaryPolygonOrigin::Source(id) => json!({"source":id}),
            BoundaryPolygonOrigin::Completion => json!("completion"),
        })
        .collect::<Vec<_>>();
    let mut row = json!({"source":args.source,"candidate":path,"source_chord_budget":args.budget,
        "max_strip_width":args.width,"remaining_boundary_edges":candidate.open_edges,"polygon_origins":provenance});
    let evidence = candidate
        .evidence
        .as_object()
        .context("candidate evidence object")?;
    for (key, value) in evidence {
        row[key] = value.clone();
    }
    if args.recover && candidate.open_edges == 0 {
        candidate_recovery::recover_candidate(
            &candidate.remaining,
            |observe| recover_native_mesh(&candidate.mesh, &candidate.remaining, observe),
            &args.output.join("candidate.shell.json"),
            &mut row,
        )?;
    }
    println!("{row}");
    Ok(())
}
