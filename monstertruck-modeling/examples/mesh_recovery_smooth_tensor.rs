//! Replay bounded higher-continuity fitting and unchanged-rim qualification.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{SmoothTensorCandidate, SmoothTensorOptions, recover_smooth_tensor_patches},
};
use monstertruck_topology::compress::CompressedShell;
use serde_json::{Value, json};
use std::{
    fs::File,
    io::{BufReader, BufWriter},
    path::PathBuf,
    time::Instant,
};

fn candidate(c: &SmoothTensorCandidate) -> Value {
    json!({
        "surface":c.surface,"control_points":c.control_points,
        "degrees":c.surface.degrees(),"smoothed_axes":c.smoothed_axes,
        "deviation_upper_bound":c.deviation.upper_bound,
        "deviation_cells":c.deviation.visited_cells,
        "chart_cells":c.chart.visited_cells,
        "projection_axis":c.projection_axis,"positive":c.positive,
        "rim_upper_bounds":c.rim.side_upper_bounds,
        "rim_cells":c.rim.visited_cells,
        "preserves_rim":c.preserves_rim,
    })
}

fn main() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    ensure!(
        args.len() == 6,
        "usage: mesh_recovery_smooth_tensor INPUT OUTPUT MAX_DEVIATION MAX_SEAM_DEVIATION MAX_CONTROL_POINTS MAX_CANDIDATES"
    );
    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    let options = SmoothTensorOptions {
        max_deviation: args[2].to_str().context("max deviation")?.parse()?,
        max_seam_deviation: args[3].to_str().context("max seam deviation")?.parse()?,
        max_control_points: args[4].to_str().context("max control points")?.parse()?,
        max_candidates: args[5].to_str().context("max candidates")?.parse()?,
        max_depth: 24,
        cell_budget: 65536,
    };
    ensure!(
        input != output && !output.exists(),
        "output must be a new path"
    );
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&input)?))?;
    let shell = Shell::extract(compressed)?;
    let start = Instant::now();
    let recovery = recover_smooth_tensor_patches(&shell, options)
        .context("smooth tensor shell transaction rejected")?;
    let count = recovery.transactions.len();
    if count > 0 {
        let writer = BufWriter::new(File::options().write(true).create_new(true).open(&output)?);
        serde_json::to_writer(writer, &recovery.shell.compress())?;
    }
    println!(
        "{}",
        json!({
            "original_faces":shell.len(),"recovered_faces":recovery.shell.len(),
            "shell_condition":format!("{:?}",recovery.shell.shell_condition()),
            "max_deviation":options.max_deviation,"max_seam_deviation":options.max_seam_deviation,
            "max_control_points":options.max_control_points,"max_candidates":options.max_candidates,
            "max_depth":options.max_depth,"max_cells":options.cell_budget,
            "installed":count,"seconds":start.elapsed().as_secs_f64(),
            "reports":recovery.reports.iter().map(|r|json!({
                "face":r.face,"original_control_points":r.original_control_points,
                "attempted_bases":r.search.attempted_bases,"installed":r.installed,
                "best_surface":r.search.best_surface.as_ref().map(candidate),
                "best_unchanged_rim":r.search.best_unchanged_rim.as_ref().map(candidate)
            })).collect::<Vec<_>>(),
        })
    );
    Ok(())
}
