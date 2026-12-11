//! Replay exact bilinear tensor-product lattice stitching.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{BilinearGridOptions, stitch_bilinear_grid_patches},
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
        args.len() == 3,
        "usage: mesh_recovery_bilinear_grid INPUT OUTPUT MAX_CELLS"
    );
    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    let options = BilinearGridOptions {
        max_cells: args[2].to_str().context("numeric cell limit")?.parse()?,
    };
    ensure!(
        input != output && !output.exists(),
        "output must be a new path"
    );
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&input)?))?;
    let shell = Shell::extract(compressed)?;
    let start = Instant::now();
    let result = stitch_bilinear_grid_patches(&shell, options)
        .context("bilinear lattice transaction rejected")?;
    let out = File::options().write(true).create_new(true).open(&output)?;
    serde_json::to_writer(BufWriter::new(out), &result.shell.compress())?;
    println!(
        "{}",
        json!({
            "original_faces":shell.len(),"recovered_faces":result.shell.len(),
            "max_cells":options.max_cells,
            "transactions":result.transactions.iter().map(|t|json!({
                "cell_faces":t.cell_faces,"output_face":t.output_face,"projection_axis":t.projection_axis,
            })).collect::<Vec<_>>(),
            "seconds":start.elapsed().as_secs_f64(),
            "shell_condition":format!("{:?}",result.shell.shell_condition()),
        })
    );
    Ok(())
}
