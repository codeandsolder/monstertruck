//! Replay an explicit source-coincident sheet separation with affine provenance.
use anyhow::{Context, Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::{
    CoincidentSheetOptions, SheetPolygonOrigin, separate_coincident_source_sheets,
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
        args.len() == 5,
        "usage: mesh_recovery_coincident_sheet INPUT.obj OUTPUT.obj POSITIONAL_UNCERTAINTY MAX_DEVIATION MAX_GROUP_POLYGONS"
    );
    let source = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    let options = CoincidentSheetOptions {
        positional_uncertainty: args[2].to_str().context("numeric uncertainty")?.parse()?,
        max_deviation: args[3].to_str().context("numeric budget")?.parse()?,
        max_group_polygons: args[4].to_str().context("numeric group limit")?.parse()?,
    };
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let repair = separate_coincident_source_sheets(&mesh, options)?
        .context("no certified source separation")?;
    obj::write(&repair.mesh, BufWriter::new(File::create_new(&output)?))?;
    let origins = repair
        .polygon_origins
        .iter()
        .map(|origin| match origin {
            SheetPolygonOrigin::Source(id) => json!({"source":id}),
            SheetPolygonOrigin::Subdivision { source, weights } => {
                json!({"source":source,"weights":weights})
            }
        })
        .collect::<Vec<_>>();
    let groups = repair
        .separations
        .iter()
        .map(|g| {
            json!({
                "pairs":g.pairs,"scaffold":g.scaffold,"contacts":g.contacts,
                "axis":g.axis,"thickness_witness":g.thickness_witness,
                "deviation_upper_bound":g.deviation_upper_bound,
            })
        })
        .collect::<Vec<_>>();
    println!(
        "{}",
        json!({
            "source":source,"candidate":output,"positional_uncertainty":options.positional_uncertainty,
            "max_deviation":options.max_deviation,"max_group_polygons":options.max_group_polygons,
            "polygon_origins":origins,"groups":groups,"deviation_upper_bound":repair.deviation_upper_bound,
        })
    );
    Ok(())
}
