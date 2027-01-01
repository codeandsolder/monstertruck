use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    fs,
    io::{BufRead, BufReader, Write},
    path::Path,
    process::{Command, Stdio},
};

fn response(out: &mut impl BufRead) -> Result<Value> {
    let mut line = String::new();
    ensure!(out.read_line(&mut line)? > 0, "missing stream response");
    Ok(serde_json::from_str(&line)?)
}

#[test]
fn worker_stream_fresh_guest_and_identity_contract() -> Result<()> {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../validation/fixtures");
    let paths = [
        fixtures.join("native_body_corpus_box.step"),
        fixtures.join("native_repeated_box_assembly.step"),
    ];
    let identities = paths
        .iter()
        .map(|p| {
            let bytes = fs::read(p)?;
            Ok((bytes.len(), hex::encode(Sha256::digest(&bytes))))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut child = Command::new(env!("CARGO_BIN_EXE_step-redox-occt-wasm-validator"))
        .arg("analyze-stream")
        .env("RAYON_NUM_THREADS", "1")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()?;
    let result = (|| -> Result<()> {
        let mut input = child.stdin.take().context("missing stdin")?;
        let mut out = BufReader::new(child.stdout.take().context("missing stdout")?);
        let ready = response(&mut out)?;
        assert_eq!(ready["ready"], "occt-analyze-stream.v2");
        assert_eq!(ready["max_requests"], 128);
        let reports = [0,1,0].into_iter().enumerate().map(|(id,index)| -> Result<Value> {
            let (len,hash)=&identities[index];
            writeln!(input,"{}",json!({"id":id,"input":paths[index],"input_bytes":len,"input_sha256":hash,"mesh":true}))?;
            input.flush()?;
            let frame=response(&mut out)?;
            assert_eq!(frame["ok"],true);
            assert_eq!(frame["input_sha256"],*hash);
            assert_eq!(frame["input_bytes"],*len);
            assert_eq!(frame["id"],id);
            Ok(frame["report"].clone())
        }).collect::<Result<Vec<_>>>()?;
        assert_eq!(reports[0], reports[2]);
        assert_eq!(reports[0]["volume"], 6.0);
        assert_eq!(reports[1]["volume"], 24.0);
        assert_eq!(reports[0]["mesh"]["triangles"], 12);
        assert_eq!(reports[1]["mesh"]["triangles"], 48);
        writeln!(
            input,
            "{}",
            json!({"id":3,"input":paths[0],"input_bytes":identities[0].0,"input_sha256":"0".repeat(64),"mesh":false})
        )?;
        input.flush()?;
        let error = response(&mut out)?;
        assert_eq!(error["id"], 3);
        assert_eq!(error["ok"], false);
        assert!(error.get("report").is_none());
        let mut tail = String::new();
        assert_eq!(out.read_line(&mut tail)?, 0);
        Ok(())
    })();
    if result.is_err() {
        let _ = child.kill();
    }
    assert!(child.wait()?.success() || result.is_err());
    result
}
