//! Replay an explicit bounded compression transaction on a native shell.
//! This diagnostic never changes the original shell or its recovery evidence.

use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{FacetedCompressionOptions, compress_faceted_shell},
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
        "usage: mesh_recovery_facet_compression INPUT OUTPUT TOTAL_ADDITIONAL_DEVIATION PASSES"
    );
    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    let budget: f64 = args[2].to_str().context("numeric budget")?.parse()?;
    let passes: usize = args[3].to_str().context("numeric passes")?.parse()?;
    ensure!(
        budget.is_finite() && budget > 0.0 && passes > 0,
        "positive finite budget and pass count required"
    );
    ensure!(
        input != output && !output.exists(),
        "output must be a new path"
    );
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&input)?))?;
    let shell = Shell::extract(compressed)?;
    let start = Instant::now();
    let result = compress_faceted_shell(
        &shell,
        FacetedCompressionOptions {
            max_additional_deviation: budget,
            max_passes: passes,
        },
    )
    .context("compression transaction rejected")?;
    let reports = result
        .passes
        .iter()
        .map(|pass| {
            json!({
                "before":pass.original_to_compressed.len(),
                "after":pass.original_to_compressed.iter().map(|r|r.end).max().unwrap_or(0),
                "removed_vertices":pass.removed_vertices,
                "local_deviation_upper_bound":pass.local_deviation_upper_bound,
                "accumulated_deviation_upper_bound":pass.accumulated_deviation_upper_bound,
                "transactions":pass.transactions.iter().map(|t|json!({
                    "input_faces":t.input_faces,
                    "output_faces":[t.output_faces.start,t.output_faces.end],
                    "projection_axis":t.projection_axis,
                    "triangles":t.triangles,
                    "local_deviation_upper_bound":t.local_deviation_upper_bound,
                    "accumulated_deviation_upper_bound":t.accumulated_deviation_upper_bound,
                })).collect::<Vec<_>>(),
            })
        })
        .collect::<Vec<_>>();
    let out = File::options().write(true).create_new(true).open(&output)?;
    serde_json::to_writer(BufWriter::new(out), &result.shell.compress())?;
    println!(
        "{}",
        json!({
            "original_faces": shell.len(), "compressed_faces": result.shell.len(),
            "passes": reports,
            "additional_deviation_upper_bound": result.deviation_upper_bound,
            "additional_deviation_budget": budget, "seconds": start.elapsed().as_secs_f64(),
            "shell_condition": format!("{:?}", result.shell.shell_condition()),
        })
    );
    Ok(())
}
