//! Replay certified continuous quadrilateral recovery over a native shell.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{QuadrilateralPatchOptions, recover_quadrilateral_patches},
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
        args.len() == 5,
        "usage: mesh_recovery_quadrilateral_patches INPUT OUTPUT MAX_ADDITIONAL_DEVIATION MAX_SUBDIVISION_DEPTH MAX_CELLS_PER_TRIANGLE"
    );
    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    let options = QuadrilateralPatchOptions {
        max_additional_deviation: args[2].to_str().context("numeric deviation")?.parse()?,
        max_subdivision_depth: args[3].to_str().context("numeric depth")?.parse()?,
        cell_budget_per_triangle: args[4].to_str().context("numeric work limit")?.parse()?,
    };
    ensure!(
        input != output && !output.exists(),
        "output must be a new path"
    );
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(&input)?))?;
    let shell = Shell::extract(compressed)?;
    let start = Instant::now();
    let result = recover_quadrilateral_patches(&shell, options)
        .context("quadrilateral patch transaction rejected")?;
    let out = File::options().write(true).create_new(true).open(&output)?;
    serde_json::to_writer(BufWriter::new(out), &result.shell.compress())?;
    println!(
        "{}",
        json!({
            "original_faces":shell.len(),"recovered_faces":result.shell.len(),
            "max_additional_deviation":options.max_additional_deviation,
            "max_subdivision_depth":options.max_subdivision_depth,
            "max_cells_per_triangle":options.cell_budget_per_triangle,
            "deviation_upper_bound":result.deviation_upper_bound,
            "transactions":result.transactions.iter().map(|t|json!({
                "input_faces":t.input_faces,"output_face":t.output_face,
                "corners":t.corners,"projection_axis":t.projection_axis,
                "deviation_upper_bound":t.deviation_upper_bound,
            })).collect::<Vec<_>>(),
            "seconds":start.elapsed().as_secs_f64(),
            "shell_condition":format!("{:?}",result.shell.shell_condition()),
        })
    );
    Ok(())
}
