//! Inspect local LOD assets directly using the native shared engine.
use anyhow::{Context, Result, ensure};
use monstertruck_lod_preview::{AssetValidation, validate_asset};
use serde::Serialize;
use std::path::PathBuf;

#[derive(Serialize)]
struct Report {
    asset: String,
    #[serde(flatten)]
    validation: AssetValidation,
}

fn main() -> Result<()> {
    let paths: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    ensure!(
        !paths.is_empty(),
        "Usage: validate-lod-assets ASSET.lod.json ..."
    );
    let reports = paths
        .iter()
        .map(|path| {
            let asset = path
                .file_name()
                .context("missing asset filename")?
                .to_string_lossy()
                .into_owned();
            let data = std::fs::read(path).with_context(|| format!("read {}", path.display()))?;
            let validation =
                validate_asset(&data).with_context(|| format!("validate {}", path.display()))?;
            Ok(Report { asset, validation })
        })
        .collect::<Result<Vec<_>>>()?;
    serde_json::to_writer_pretty(std::io::stdout().lock(), &reports)?;
    println!();
    Ok(())
}
