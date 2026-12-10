//! Validate and replay native narrow-strip trim synchronization independently.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{StripTrimOptions, synchronize_planar_strip_trims},
};
use monstertruck_topology::compress::CompressedShell;
use serde_json::json;
use std::{
    fs::File,
    io::{BufReader, BufWriter, Write},
    path::PathBuf,
};

fn main() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    ensure!(
        args.len() == 5,
        "usage: mesh_recovery_strip_trims INPUT.json OUTPUT.json MAX_WIDTH MAX_CURVE_DISPLACEMENT MAX_ADDED_EDGES"
    );
    let source = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    let options = StripTrimOptions {
        max_strip_width: args[2].to_str().context("numeric width")?.parse()?,
        max_curve_displacement: args[3].to_str().context("numeric displacement")?.parse()?,
        max_added_edges: args[4].to_str().context("numeric edge limit")?.parse()?,
    };
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&source)?))?;
    let shell = Shell::extract(compressed)?;
    let start = std::time::Instant::now();
    let result = synchronize_planar_strip_trims(&shell, options);
    if let Some(result) = result {
        let mut writer = BufWriter::new(File::create_new(&output)?);
        serde_json::to_writer(&mut writer, &result.shell.compress())?;
        writer.flush()?;
        println!(
            "{}",
            json!({
                "source":source,"output":output,"faces":result.faces,
                "original_faces":shell.len(),"native_faces":result.shell.len(),
                "split_edges":result.split_edges,"added_edges":result.added_edges,
                "curve_deviation_upper_bound":result.deviation_upper_bound,
                "seconds":start.elapsed().as_secs_f64()
            })
        );
    } else {
        println!(
            "{}",
            json!({"source":source,"output":null,"seconds":start.elapsed().as_secs_f64()})
        );
    }
    Ok(())
}
