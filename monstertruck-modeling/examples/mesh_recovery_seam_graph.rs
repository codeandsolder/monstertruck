//! Replay native multi-chart seam constraints and coupled trim recovery.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{
        CoupledSeamOptions, GraphOptions, GraphParameterization, Station, recover_seam_graph,
        recover_seam_graph_stations,
    },
};
use monstertruck_topology::compress::CompressedShell;
use serde_json::json;
use std::{
    fs::File,
    io::{BufReader, BufWriter},
    path::PathBuf,
    time::Instant,
};

fn main() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    ensure!(
        args.len() >= 5,
        "usage: mesh_recovery_seam_graph INPUT OUTPUT MAX_DEVIATION MAX_SEAM_RESIDUAL MAX_TRIALS [--chord-length|--feasible-chord] [FACE:AXIS:STATION ...]"
    );
    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    ensure!(
        input != output && !output.exists(),
        "output must be a new path"
    );
    let options = GraphOptions {
        geometry: CoupledSeamOptions {
            max_deviation: args[2].to_str().context("max deviation")?.parse()?,
            max_seam_residual: args[3].to_str().context("max seam residual")?.parse()?,
            max_depth: 24,
            cell_budget: 65_536,
            max_segments: 256,
            max_trials: 128,
        },
        parameterization: if args[5..].iter().any(|a| a == "--feasible-chord") {
            GraphParameterization::FeasibleChordLength
        } else if args[5..].iter().any(|a| a == "--chord-length") {
            GraphParameterization::CoordinatedChordLength
        } else {
            GraphParameterization::Original
        },
        max_trials: args[4].to_str().context("max trials")?.parse()?,
        max_passes: 2,
        max_trial_faces: 128,
        max_vertex_handles: 128,
        solver_iterations: 128,
        max_control_points: 16_384,
    };
    let requested = args[5..]
        .iter()
        .filter(|a| *a != "--chord-length" && *a != "--feasible-chord")
        .map(|arg| {
            let parts = arg
                .to_str()
                .context("station")?
                .split(':')
                .map(str::parse::<usize>)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let [face, axis, index] = parts.as_slice() else {
                anyhow::bail!("station must be FACE:AXIS:STATION");
            };
            Ok(Station {
                face: *face,
                axis: *axis,
                index: *index,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&input)?))?;
    let shell = Shell::extract(compressed)?;
    let start = Instant::now();
    let recovery = if requested.is_empty() {
        recover_seam_graph(&shell, options)
    } else {
        recover_seam_graph_stations(&shell, options, &requested)
    }
    .context("seam graph shell transaction rejected")?;
    if !recovery.selected.is_empty() {
        let writer = BufWriter::new(File::options().write(true).create_new(true).open(&output)?);
        serde_json::to_writer(writer, &recovery.shell.compress())?;
    }
    println!(
        "{}",
        json!({
            "original_faces":shell.len(),"recovered_faces":recovery.shell.len(),
            "shell_condition":format!("{:?}",recovery.shell.shell_condition()),
            "eligible_charts":recovery.eligible_charts,"eligible_stations":recovery.eligible_stations,
            "max_deviation":options.geometry.max_deviation,"max_seam_residual":options.geometry.max_seam_residual,
            "max_depth":options.geometry.max_depth,"max_cells":options.geometry.cell_budget,
            "parameterization":format!("{:?}",options.parameterization),"max_trials":options.max_trials,"max_passes":options.max_passes,"max_trial_faces":options.max_trial_faces,
            "max_vertex_handles":options.max_vertex_handles,"solver_iterations":options.solver_iterations,"max_control_points":options.max_control_points,
            "trials":recovery.trials,"proposals":recovery.proposals,"rejected":recovery.rejected,"seconds":start.elapsed().as_secs_f64(),
            "selected":recovery.selected.iter().map(|s|json!([s.face,s.axis,s.index])).collect::<Vec<_>>(),
            "charts":recovery.charts.iter().map(|c|json!({"face":c.face,"smooth_stations":c.smooth_stations,"reparameterized_axes":c.reparameterized_axes,
                "deviation":c.deviation,"seam_residual":c.seam_residual,"projection_axis":c.projection_axis,"positive":c.positive})).collect::<Vec<_>>(),
            "planes":recovery.planes.iter().map(|p|json!({"face":p.face,"deviation":p.deviation,"plane_residual":p.plane_residual})).collect::<Vec<_>>(),
            "edges":recovery.edges,
        })
    );
    Ok(())
}
