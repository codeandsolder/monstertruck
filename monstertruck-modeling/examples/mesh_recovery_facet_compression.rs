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
    let passes: u32 = args[3].to_str().context("numeric passes")?.parse()?;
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
    let mut shell = Shell::extract(compressed)?;
    let original = shell.len();
    let start = Instant::now();
    let mut bound = 0.0_f64;
    let mut reports = Vec::new();
    for pass in 0..passes {
        let remaining = (budget - bound).next_down();
        if remaining <= 0.0 {
            break;
        }
        let result = compress_faceted_shell(
            &shell,
            FacetedCompressionOptions {
                max_additional_deviation: remaining / f64::from(passes - pass),
            },
        )
        .context("compression transaction rejected")?;
        if result.removed_vertices == 0 {
            break;
        }
        bound = (bound + result.deviation_upper_bound).next_up();
        ensure!(bound <= budget, "composed error exceeds total allowance");
        reports.push(json!({
            "before": shell.len(), "after": result.shell.len(),
            "removed_vertices": result.removed_vertices,
            "additional_deviation_upper_bound": result.deviation_upper_bound,
        }));
        shell = result.shell;
    }
    let out = File::options().write(true).create_new(true).open(&output)?;
    serde_json::to_writer(BufWriter::new(out), &shell.compress())?;
    println!(
        "{}",
        json!({
            "original_faces": original, "compressed_faces": shell.len(),
            "passes": reports, "additional_deviation_upper_bound": bound,
            "additional_deviation_budget": budget, "seconds": start.elapsed().as_secs_f64(),
            "shell_condition": format!("{:?}", shell.shell_condition()),
        })
    );
    Ok(())
}
