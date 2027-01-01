//! Reuse compiled machine code across jobs, not geometry or guest state.

use anyhow::{Context, Result, ensure};
use occt_wasm::{OcctKernel, wasmtime::Engine};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{self, BufRead, Read, Write},
    path::PathBuf,
    process::ExitCode,
    time::Instant,
};

use crate::{Analysis, analyze_import};

const MAX_REQUEST: u64 = 16_384;
const MAX_REQUESTS: u64 = 128;

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    id: u64,
    input: PathBuf,
    input_bytes: usize,
    input_sha256: String,
    mesh: bool,
}

#[derive(Serialize)]
struct Ready {
    ready: &'static str,
    engine_us: u128,
    compile_us: u128,
    max_requests: u64,
}

#[derive(Serialize)]
struct Success<'a> {
    id: u64,
    ok: bool,
    input_sha256: &'a str,
    input_bytes: usize,
    mesh: bool,
    elapsed_us: u128,
    report: Analysis,
}

#[derive(Serialize)]
struct Failure<'a> {
    id: u64,
    ok: bool,
    input_sha256: &'a str,
    input_bytes: usize,
    mesh: bool,
    elapsed_us: u128,
    error: String,
}

fn request(input: &mut impl BufRead, scratch: &mut Vec<u8>) -> Result<Option<Request>> {
    scratch.clear();
    let n = input.take(MAX_REQUEST + 1).read_until(b'\n', scratch)?;
    if n == 0 {
        return Ok(None);
    }
    ensure!(
        n as u64 <= MAX_REQUEST && scratch.last() == Some(&b'\n'),
        "incomplete or overlong request"
    );
    let req: Request = serde_json::from_slice(scratch).context("invalid request")?;
    ensure!(
        req.input.is_absolute()
            && req.input_sha256.len() == 64
            && req
                .input_sha256
                .bytes()
                .all(|value| value.is_ascii_digit() || (b'a'..=b'f').contains(&value))
            && req.input_bytes < usize::MAX,
        "invalid request identity"
    );
    Ok(Some(req))
}

fn checked_input(req: &Request) -> Result<Vec<u8>> {
    let source = File::open(&req.input)?;
    let metadata = source.metadata()?;
    ensure!(
        metadata.is_file() && metadata.len() == req.input_bytes as u64,
        "input size or type changed"
    );
    let mut bytes = Vec::new();
    source
        .take(req.input_bytes as u64 + 1)
        .read_to_end(&mut bytes)?;
    ensure!(
        bytes.len() == req.input_bytes && hex::encode(Sha256::digest(&bytes)) == req.input_sha256,
        "input bytes differ from dispatched identity"
    );
    Ok(bytes)
}

fn emit(out: &mut impl Write, value: &impl Serialize) -> Result<()> {
    serde_json::to_writer(&mut *out, value)?;
    out.write_all(b"\n")?;
    out.flush()?;
    Ok(())
}

pub(super) fn run() -> Result<ExitCode> {
    let start = Instant::now();
    let engine = Engine::new(&OcctKernel::engine_config())?;
    let engine_us = start.elapsed().as_micros();
    let compile = Instant::now();
    let module = OcctKernel::compile(&engine)?;
    let mut out = io::stdout().lock();
    emit(
        &mut out,
        &Ready {
            ready: "occt-analyze-stream.v2",
            engine_us,
            compile_us: compile.elapsed().as_micros(),
            max_requests: MAX_REQUESTS,
        },
    )?;
    let mut input = io::stdin().lock();
    let mut scratch = Vec::new();
    for expected in 0..MAX_REQUESTS {
        let Some(req) = request(&mut input, &mut scratch)? else {
            return Ok(ExitCode::SUCCESS);
        };
        ensure!(req.id == expected, "nonsequential request id");
        let start = Instant::now();
        let result = (|| -> Result<Analysis> {
            // Validate the exact bytes that are passed to OCCT.
            let bytes = checked_input(&req)?;
            let mut kernel = OcctKernel::from_module(&module)?;
            let import = kernel
                .import_step_bytes(&bytes)
                .with_context(|| format!("import {}", req.input.display()))?;
            analyze_import(&mut kernel, &req.input, import, bytes.len(), req.mesh)
        })();
        match result {
            Ok(report) => {
                emit(
                    &mut out,
                    &Success {
                        id: req.id,
                        ok: true,
                        input_sha256: &req.input_sha256,
                        input_bytes: req.input_bytes,
                        mesh: req.mesh,
                        elapsed_us: start.elapsed().as_micros(),
                        report,
                    },
                )?;
            }
            Err(err) => {
                emit(
                    &mut out,
                    &Failure {
                        id: req.id,
                        ok: false,
                        input_sha256: &req.input_sha256,
                        input_bytes: req.input_bytes,
                        mesh: req.mesh,
                        elapsed_us: start.elapsed().as_micros(),
                        error: format!("{err:#}"),
                    },
                )?;
                // Retire the transport after an error, even though its guest Store is gone.
                return Ok(ExitCode::SUCCESS);
            }
        }
    }
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn framing_rejects_truncation_oversize_unknown_fields_and_concatenation() -> Result<()> {
        let mut scratch = Vec::new();
        assert!(request(&mut &b""[..], &mut scratch)?.is_none());
        for v in [
            b"{}".as_slice(),
            b"{}{}\n",
            br#"{"id":0,"input":"/x","mesh":false,"unknown":0}"#,
        ] {
            assert!(request(&mut &v[..], &mut scratch).is_err());
        }
        let oversized = vec![b'a'; MAX_REQUEST as usize + 2];
        assert!(request(&mut oversized.as_slice(), &mut scratch).is_err());
        let hash = "0".repeat(64);
        let one=serde_json::json!({"id":0,"input":"/x","input_sha256":hash,"input_bytes":0,"mesh":false}).to_string();
        let two=serde_json::json!({"id":1,"input":"/y","input_sha256":hash,"input_bytes":0,"mesh":true}).to_string();
        let sequence = format!("{one}\n{two}\n");
        let mut stream = sequence.as_bytes();
        assert_eq!(
            request(&mut stream, &mut scratch)?
                .context("missing request")?
                .id,
            0
        );
        assert!(
            request(&mut stream, &mut scratch)?
                .context("missing request")?
                .mesh
        );
        let relative = one.replace("/x", "x") + "\n";
        assert!(request(&mut relative.as_bytes(), &mut scratch).is_err());
        Ok(())
    }

    #[test]
    fn verify_dispatched_bytes_before_import() -> Result<()> {
        let f = tempfile::NamedTempFile::new()?;
        std::fs::write(f.path(), b"abc")?;
        let mut req = Request {
            id: 0,
            input: f.path().to_path_buf(),
            input_bytes: 3,
            input_sha256: hex::encode(Sha256::digest(b"abc")),
            mesh: false,
        };
        assert_eq!(checked_input(&req)?, b"abc");
        req.input_sha256 = "0".repeat(64);
        assert!(checked_input(&req).is_err());
        req.input_bytes = 4;
        assert!(checked_input(&req).is_err());
        Ok(())
    }
}
