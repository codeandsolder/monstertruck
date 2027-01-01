#![cfg(feature = "cad-kernel-monstertruck")]

use anyhow::{Context, Result, ensure};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};
use step_redox::cad_kernel::monstertruck::CORPUS_STEP_HEADER_TIMESTAMP;

fn rebuild(input: &Path, output: &Path, corpus_mode: bool) -> Result<Output> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_step-cad-rebuild"));
    if corpus_mode {
        command.arg("--corpus-deterministic-header");
    }
    Ok(command.arg(input).arg(output).output()?)
}

#[test]
fn corpus_header_cli_preserves_data_and_emits_exact_receipt() -> Result<()> {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("validation/fixtures/native_body_corpus_box.step");
    let input = fs::read(&fixture)?;
    let dir = tempfile::tempdir()?;
    let default = dir.path().join("default.step");
    let normal = rebuild(&fixture, &default, false)?;
    ensure!(
        normal.status.success(),
        "ordinary export: {}",
        String::from_utf8_lossy(&normal.stderr)
    );
    let ordinary = fs::read_to_string(default)?;
    let (ordinary_header, ordinary_data) = ordinary
        .split_once("\nDATA;")
        .context("missing ordinary STEP DATA")?;
    assert!(!ordinary_header.contains(CORPUS_STEP_HEADER_TIMESTAMP));

    let names = ["first.step", "second.step"].map(|name| dir.path().join(name));
    let exports = names
        .iter()
        .map(|path| -> Result<_> {
            let result = rebuild(&fixture, path, true)?;
            ensure!(
                result.status.success(),
                "corpus export: {}",
                String::from_utf8_lossy(&result.stderr)
            );
            let bytes = fs::read_to_string(path)?;
            let receipt: Value = serde_json::from_slice(&result.stdout)?;
            assert_eq!(receipt["schema"], "monstertruck-corpus-step-export.v1");
            assert_eq!(receipt["input_sha256"], hex::encode(Sha256::digest(&input)));
            assert_eq!(receipt["input_bytes"], input.len());
            assert_eq!(
                receipt["output_sha256"],
                hex::encode(Sha256::digest(bytes.as_bytes()))
            );
            assert_eq!(receipt["output_bytes"], bytes.len());
            assert_eq!(
                receipt["embedded_header_timestamp"],
                CORPUS_STEP_HEADER_TIMESTAMP
            );
            assert_ne!(receipt["generated_at_utc"], CORPUS_STEP_HEADER_TIMESTAMP);
            let (_, data) = bytes
                .split_once("\nDATA;")
                .context("missing corpus STEP DATA")?;
            assert_eq!(data, ordinary_data);
            Ok(bytes)
        })
        .collect::<Result<Vec<_>>>()?;
    assert_eq!(exports[0], exports[1]);
    // Never replace an existing corpus artifact or emit a positive receipt for it.
    let rejected = rebuild(&fixture, &names[0], true)?;
    assert!(!rejected.status.success());
    assert_eq!(rejected.stdout, [] as [u8; 0]);
    assert_eq!(fs::read_to_string(&names[0])?, exports[0]);
    assert_eq!(fs::read(&fixture)?, input);
    Ok(())
}
