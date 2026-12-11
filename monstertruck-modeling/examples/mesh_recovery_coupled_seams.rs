//! Replay atomic cubic ruled-strip and planar-trim recovery.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{CoupledSeamOptions, recover_coupled_planar_seams},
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
        args.len() == 4,
        "usage: mesh_recovery_coupled_seams INPUT OUTPUT MAX_DEVIATION MAX_SEAM_RESIDUAL"
    );
    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    ensure!(
        input != output && !output.exists(),
        "output must be a new path"
    );
    let options = CoupledSeamOptions {
        max_deviation: args[2].to_str().context("max deviation")?.parse()?,
        max_seam_residual: args[3].to_str().context("max seam residual")?.parse()?,
        max_depth: 24,
        cell_budget: 65_536,
        max_segments: 256,
        max_trials: 128,
    };
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&input)?))?;
    let shell = Shell::extract(compressed)?;
    let start = Instant::now();
    let recovery = recover_coupled_planar_seams(&shell, options)
        .context("coupled native shell transaction rejected")?;
    if !recovery.transactions.is_empty() {
        let writer = BufWriter::new(File::options().write(true).create_new(true).open(&output)?);
        serde_json::to_writer(writer, &recovery.shell.compress())?;
    }
    println!(
        "{}",
        json!({
            "original_faces":shell.len(),"recovered_faces":recovery.shell.len(),
            "shell_condition":format!("{:?}",recovery.shell.shell_condition()),
            "eligible_strips":recovery.eligible_strips,"rejected":recovery.rejected,
            "max_deviation":options.max_deviation,"max_seam_residual":options.max_seam_residual,
            "max_depth":options.max_depth,"max_cells":options.cell_budget,
            "seconds":start.elapsed().as_secs_f64(),
            "max_trials":options.max_trials,
            "transactions":recovery.transactions.iter().map(|t|json!({
                "face":t.face,"edges":t.edges,"planar_faces":t.planar_faces,
                "strip_deviation":t.strip_deviation,"planar_deviation":t.planar_deviation,
                "seam_residual":t.seam_residual,"plane_residual":t.plane_residual,
                "projection_axis":t.projection_axis,"positive":t.positive,"segments":t.segments,"smooth_stations":t.smooth_stations,"trials":t.trials,
            })).collect::<Vec<_>>(),
        })
    );
    Ok(())
}
