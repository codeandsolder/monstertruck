//! Replay an explicit, independently bounded native narrow host hole closure.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{Curve, Point3, Shell, Surface, mesh_recovery::close_narrow_host_hole};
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
    let budget = args
        .next()
        .context("additional deviation budget")?
        .to_str()
        .context("numeric budget")?
        .parse::<f64>()?;
    ensure!(
        args.next().is_none(),
        "usage: mesh_recovery_narrow_hole INPUT OUTPUT MAX_ADDITIONAL_DEVIATION"
    );
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&source)?))?;
    let shell = Shell::extract(compressed)?;
    let result = close_narrow_host_hole(&shell, budget).context("no certified narrow hole")?;
    let mut writer = BufWriter::new(File::create_new(&output)?);
    serde_json::to_writer(&mut writer, &result.shell.compress())?;
    writer.flush()?;
    println!(
        "{}",
        json!({
            "source":source,"output":output,"cap_face":result.cap_face,
            "host_face":result.host_face,"host_wire":result.host_wire,"removed_edges":result.removed_edges,
            "cap_bound":result.cap_bound,"host_bound":result.host_bound,
            "deviation_upper_bound":result.deviation_upper_bound,"max_additional_deviation":budget,

        })
    );
    Ok(())
}
