//! Replay an explicit, independently bounded native planar edge contraction.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{MicroscopicEdgeOptions, contract_microscopic_planar_edge},
};
use monstertruck_topology::compress::CompressedShell;
use serde_json::json;
use std::{
    fs::File,
    io::{BufReader, BufWriter, Write},
    path::PathBuf,
};

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let source = PathBuf::from(args.next().context("input shell JSON")?);
    let output = PathBuf::from(args.next().context("output shell JSON")?);
    let length = args
        .next()
        .context("maximum edge length")?
        .to_str()
        .context("numeric length")?
        .parse::<f64>()?;
    let budget = args
        .next()
        .context("additional deviation budget")?
        .to_str()
        .context("numeric budget")?
        .parse::<f64>()?;
    ensure!(
        args.next().is_none(),
        "usage: mesh_recovery_microedge INPUT OUTPUT MAX_EDGE_LENGTH MAX_ADDITIONAL_DEVIATION"
    );
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&source)?))?;
    let shell = Shell::extract(compressed)?;
    let result = contract_microscopic_planar_edge(
        &shell,
        MicroscopicEdgeOptions {
            max_edge_length: length,
            max_additional_deviation: budget,
        },
    )
    .context("no certified contraction")?;
    let mut writer = BufWriter::new(File::create_new(&output)?);
    serde_json::to_writer(&mut writer, &result.shell.compress())?;
    writer.flush()?;
    println!(
        "{}",
        json!({
            "source":source,"output":output,"removed_edge":result.removed_edge,
            "retained_vertex":result.retained_vertex,"removed_vertex":result.removed_vertex,
            "rewritten_edges":result.rewritten_edges,"affected_faces":result.affected_faces,
            "displacement_upper_bound":result.displacement_upper_bound,
            "deviation_upper_bound":result.deviation_upper_bound,
            "max_edge_length":length,"max_additional_deviation":budget,
        })
    );
    Ok(())
}
