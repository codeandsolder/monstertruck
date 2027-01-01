#[cfg(feature = "cad-kernel-monstertruck")]
use anyhow::Context;
use anyhow::{Result, bail};
#[cfg(feature = "cad-kernel-monstertruck")]
use std::{
    fs::OpenOptions,
    io::Write,
    path::{Path, PathBuf},
};

#[cfg(feature = "cad-kernel-monstertruck")]
const USAGE: &str =
    "usage: step-cad-rebuild [--corpus-deterministic-header] INPUT.step OUTPUT.step";

#[cfg(feature = "cad-kernel-monstertruck")]
fn parse_args(mut args: impl Iterator<Item = PathBuf>) -> Result<(PathBuf, PathBuf, bool)> {
    let first = args.next().context(USAGE)?;
    let (input, corpus_mode) = if first.as_os_str() == "--corpus-deterministic-header" {
        (args.next().context(USAGE)?, true)
    } else {
        (first, false)
    };
    let output = args.next().context(USAGE)?;
    if args.next().is_some() {
        bail!(USAGE);
    }
    Ok((input, output, corpus_mode))
}

#[cfg(feature = "cad-kernel-monstertruck")]
fn write_corpus_candidate(
    input: &Path,
    output: &Path,
    bytes: &[u8],
    generated: &step_redox::cad_kernel::monstertruck::CorpusStepExport,
) -> Result<()> {
    use sha2::{Digest, Sha256};
    use step_redox::cad_kernel::monstertruck::CORPUS_STEP_HEADER_TIMESTAMP;
    let receipt = serde_json::json!({
        "schema": "monstertruck-corpus-step-export.v1",
        "input": input.to_str().context("corpus input path is not UTF-8")?,
        "input_sha256": hex::encode(Sha256::digest(bytes)),
        "input_bytes": bytes.len(),
        "output": output.to_str().context("corpus output path is not UTF-8")?,
        "output_sha256": hex::encode(Sha256::digest(generated.text.as_bytes())),
        "output_bytes": generated.text.len(),
        "embedded_header_timestamp": CORPUS_STEP_HEADER_TIMESTAMP,
        "generated_at_utc": generated.generated_at_utc,
    });
    let text = serde_json::to_vec(&receipt)?;
    // Corpus generation is opt-in and may not overwrite any existing input or receipt artifact.
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .with_context(|| format!("create fresh corpus candidate {}", output.display()))?;
    file.write_all(generated.text.as_bytes())
        .with_context(|| format!("write {}", output.display()))?;
    drop(file);
    let mut stdout = std::io::stdout().lock();
    stdout.write_all(&text)?;
    stdout.write_all(b"\n")?;
    stdout.flush()?;
    Ok(())
}

#[cfg(feature = "cad-kernel-monstertruck")]
fn main() -> Result<()> {
    use step_redox::cad_kernel::{CadKernel, monstertruck::MonstertruckKernel};

    let (input, output, corpus_mode) = parse_args(std::env::args_os().skip(1).map(PathBuf::from))?;
    let bytes = std::fs::read(&input).with_context(|| format!("read {}", input.display()))?;
    let kernel = MonstertruckKernel::project_standard();
    let report = step_redox::complete_ir::recover_complete_ir_with_kernel_bytes(&bytes, &kernel)?;
    if report.body_count != 1 || report.constructively_recovered_solid_count != 1 {
        bail!(
            "expected exactly one constructively recovered body, got bodies={} constructive={}",
            report.body_count,
            report.constructively_recovered_solid_count
        );
    }

    let fragments = report.selected_fragments().collect::<Vec<_>>();
    let [selected] = fragments.as_slice() else {
        bail!(
            "expected exactly one selected constructive fragment, got {}",
            fragments.len()
        );
    };
    let fragment = &selected.fragment;
    let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
    let summary = kernel.summarize(&evaluated);
    if !summary.geometrically_consistent || summary.shells != 1 {
        bail!("Monstertruck did not rebuild one geometrically consistent solid: {summary:?}");
    }
    if corpus_mode {
        let generated = kernel.export_corpus_step(&evaluated)?;
        write_corpus_candidate(&input, &output, &bytes, &generated)
    } else {
        std::fs::write(&output, kernel.to_step(&evaluated)?)
            .with_context(|| format!("write {}", output.display()))?;
        Ok(())
    }
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;

    #[test]
    fn corpus_header_is_opt_in() -> Result<()> {
        let args = ["input.step", "output.step"].map(PathBuf::from);
        assert!(!parse_args(args.into_iter())?.2);
        let args =
            ["--corpus-deterministic-header", "input.step", "output.step"].map(PathBuf::from);
        assert!(parse_args(args.into_iter())?.2);
        let args = [
            "--corpus-deterministic-header",
            "input.step",
            "output.step",
            "unexpected",
        ]
        .map(PathBuf::from);
        assert!(parse_args(args.into_iter()).is_err());
        let args = ["input.step", "output.step", "--other-mode"].map(PathBuf::from);
        assert!(parse_args(args.into_iter()).is_err());
        Ok(())
    }
}

#[cfg(not(feature = "cad-kernel-monstertruck"))]
fn main() -> Result<()> { bail!("step-cad-rebuild requires --features cad-kernel-monstertruck") }
