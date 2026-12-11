//! Replay the complete face-local detail recovery pipeline on a native shell.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::{
    Curve, Point3, Shell, Surface,
    mesh_recovery::{
        BilinearGridOptions, CoupledSeamOptions, FacetedCompressionOptions, GraphOptions,
        GraphParameterization, QuadrilateralPatchOptions, ShellDetailOptions, ShellDetailStage,
        recover_shell_detail,
    },
};
use monstertruck_topology::compress::CompressedShell;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter},
    path::{Path, PathBuf},
    time::Instant,
};

fn save_shell(directory: &Path, name: &str, shell: &Shell) -> Result<()> {
    let path = directory.join(name);
    let file = File::options().write(true).create_new(true).open(path)?;
    serde_json::to_writer(BufWriter::new(file), &shell.compress())?;
    Ok(())
}

fn parse_args() -> Result<(PathBuf, PathBuf, ShellDetailOptions)> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    ensure!(
        args.len() == 7,
        "usage: mesh_recovery_shell_detail INPUT OUTPUT_DIR TOTAL COMPRESSION_CAP QUAD_CAP GRID_CELLS SEAM_CAP (off disables a stage)"
    );
    let input = PathBuf::from(&args[0]);
    let directory = PathBuf::from(&args[1]);
    let number = |i: usize| -> Result<Option<f64>> {
        let value = args[i].to_str().context("numeric cap")?;
        if value == "off" {
            Ok(None)
        } else {
            Ok(Some(value.parse()?))
        }
    };
    let max_additional_deviation = number(2)?.context("total budget required")?;
    let compression = number(3)?.map(|max_additional_deviation| FacetedCompressionOptions {
        max_additional_deviation,
        max_passes: 8,
    });
    let quadrilaterals = number(4)?.map(|max_additional_deviation| QuadrilateralPatchOptions {
        max_additional_deviation,
        max_subdivision_depth: 8,
        cell_budget_per_triangle: 4096,
    });
    let grid_value = args[5].to_str().context("grid limit")?;
    let grids = if grid_value == "off" {
        None
    } else {
        Some(BilinearGridOptions {
            max_cells: grid_value.parse()?,
        })
    };
    let seams = number(6)?.map(|max_deviation| GraphOptions {
        geometry: CoupledSeamOptions {
            max_deviation,
            max_seam_residual: 1e-8,
            max_depth: 24,
            cell_budget: 65_536,
            max_segments: 256,
            max_trials: 128,
        },
        parameterization: GraphParameterization::FeasibleChordLength,
        max_trials: 20_000,
        max_passes: 2,
        max_trial_faces: 128,
        max_vertex_handles: 128,
        solver_iterations: 128,
        max_control_points: 16_384,
    });
    let options = ShellDetailOptions {
        max_additional_deviation,
        compression,
        quadrilaterals,
        grids,
        seams,
    };
    Ok((input, directory, options))
}

fn main() -> Result<()> {
    let (input, directory, options) = parse_args()?;
    let ShellDetailOptions {
        max_additional_deviation,
        compression,
        quadrilaterals,
        grids,
        seams,
    } = options;
    let compressed: CompressedShell<Point3, Curve, Surface> =
        serde_json::from_reader(BufReader::new(File::open(input)?))?;
    let shell = Shell::extract(compressed)?;
    fs::create_dir(&directory)?;
    let start = Instant::now();
    let mut snapshot_result = Ok(());
    let result = recover_shell_detail(&shell, options, |stage, partial| {
        let name = match stage {
            ShellDetailStage::Compression => "compression-shell.json",
            ShellDetailStage::Quadrilaterals => "quadrilateral-shell.json",
            ShellDetailStage::Grids => "grid-shell.json",
            ShellDetailStage::Seams => "seam-shell.json",
        };
        if snapshot_result.is_ok() {
            snapshot_result = save_shell(&directory, name, partial);
        }
    })?;
    snapshot_result?;
    save_shell(&directory, "shell.json", &result.shell)?;
    let report = json!({
        "original_faces":shell.len(),
        "recovered_faces":result.shell.len(),
        "shell_condition":format!("{:?}",result.shell.shell_condition()),
        "budget":max_additional_deviation,
        "compression_cap":compression.map(|x|x.max_additional_deviation),
        "compression_pass_limit":compression.map(|x|x.max_passes),
        "quad_cap":quadrilaterals.map(|x|x.max_additional_deviation),
        "quad_depth":quadrilaterals.map(|x|x.max_subdivision_depth),
        "quad_cells":quadrilaterals.map(|x|x.cell_budget_per_triangle),
        "grid_cells":grids.map(|x|x.max_cells),
        "seam_cap":seams.map(|x|x.geometry.max_deviation),
        "seam_residual":seams.map(|x|x.geometry.max_seam_residual),
        "seam_depth":seams.map(|x|x.geometry.max_depth),
        "seam_cells":seams.map(|x|x.geometry.cell_budget),
        "seam_parameterization":seams.map(|x|format!("{:?}",x.parameterization)),
        "seam_trials":seams.map(|x|x.max_trials),
        "seam_control_points":seams.map(|x|x.max_control_points),
        "compression":result.compression,
        "quadrilaterals":result.quadrilaterals,
        "grids":result.grids,
        "seams":result.seams,
        "face_deviation_upper_bounds":result.face_deviation_upper_bounds,
        "deviation_upper_bound":result.deviation_upper_bound,
        "seconds":start.elapsed().as_secs_f64(),
    });
    serde_json::to_writer(
        BufWriter::new(
            File::options()
                .write(true)
                .create_new(true)
                .open(directory.join("report.json"))?,
        ),
        &report,
    )?;
    println!(
        "{}",
        json!({"original_faces":shell.len(),"recovered_faces":result.shell.len(),
        "deviation_upper_bound":result.deviation_upper_bound,"seconds":start.elapsed().as_secs_f64()})
    );
    Ok(())
}
