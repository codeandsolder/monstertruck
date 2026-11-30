//! Generate a displacement-certified source triangulation hypothesis.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    DiagonalPolygonOrigin, SourceDiagonalRepairOptions, repair_source_diagonals,
};
use serde_json::json;
use std::{
    fs::File,
    io::{BufReader, BufWriter},
    path::PathBuf,
};

fn main() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    ensure!(
        args.len() == 4,
        "usage: mesh_recovery_diagonal_repair INPUT.obj MAX_DEVIATION OUTPUT.obj MAX_PAIR_TRIALS"
    );
    let source = PathBuf::from(&args[0]);
    let budget = args[1].to_str().context("numeric budget")?.parse()?;
    let out = PathBuf::from(&args[2]);
    let trials = args[3].to_str().context("numeric trial limit")?.parse()?;
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let Some(repair) = repair_source_diagonals(
        &mesh,
        SourceDiagonalRepairOptions {
            max_deviation: budget,
            max_pair_trials: trials,
        },
    )?
    else {
        println!("{}", json!({"source":source,"candidate":null}));
        return Ok(());
    };
    obj::write(&repair.mesh, BufWriter::new(File::create_new(&out)?))?;
    let flips = repair
        .flips
        .iter()
        .map(|f| {
            json!({
                "old_edge":f.old_edge,"new_edge":f.new_edge,"polygons":f.polygons,
                "deviation_upper_bound":f.deviation_upper_bound,
            })
        })
        .collect::<Vec<_>>();
    let origins = repair
        .polygon_origins
        .iter()
        .map(|origin| match origin {
            DiagonalPolygonOrigin::Source(id) => json!({"source":id}),
            DiagonalPolygonOrigin::Flipped(ids) => json!({"flipped":ids}),
        })
        .collect::<Vec<_>>();
    println!(
        "{}",
        json!({
            "source":source,"candidate":out,"initial_ambiguous_edges":repair.initial_ambiguous_edges,
            "remaining_ambiguous_edges":repair.remaining_ambiguous_edges,
        "preserved_component_contacts":repair.preserved_component_contacts,
            "deviation_upper_bound":repair.deviation_upper_bound,"trials":repair.trials,
            "limited":repair.limited,"flips":flips,"polygon_origins":origins,
        })
    );
    Ok(())
}
