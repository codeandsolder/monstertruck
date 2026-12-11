//! Inspect and replay the exact source-winding normalization independently.
use anyhow::{Result, ensure};
use monstertruck_mesh::obj;
use monstertruck_modeling::mesh_recovery::repair_source_winding;
use serde_json::json;
use std::{fs::File, io::BufReader, path::PathBuf};

fn main() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    ensure!(
        args.len() == 1 || args.len() == 2,
        "usage: mesh_recovery_winding_repair INPUT.obj [OUTPUT.obj]"
    );
    let source = PathBuf::from(&args[0]);
    let mesh = obj::read(BufReader::new(File::open(&source)?))?;
    let repair = repair_source_winding(&mesh)?;
    let candidate = args.get(1).map(PathBuf::from);
    if let Some(path) = &candidate {
        obj::write(&repair.mesh, File::create_new(path)?)?;
    }
    println!(
        "{}",
        json!({
            "source":source,
            "candidate":candidate,
            "source_polygons":mesh.face_iter().count(),
            "reversed_source_polygons":repair.reversed_polygons,
            "unresolved_source_winding":repair.unresolved_polygons,
        })
    );
    Ok(())
}
