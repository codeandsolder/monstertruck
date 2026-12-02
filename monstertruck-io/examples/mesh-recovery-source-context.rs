//! Extract only declared physical source precision for mesh-recovery policy.
//! Never construct or inspect the original B-rep geometry.
use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::{ParsedStepSource, StepCoordinateSpace};
use serde_json::json;
use std::path::PathBuf;

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let path = PathBuf::from(args.next().context("expected source STEP path")?);
    ensure!(
        args.next().is_none(),
        "usage: mesh-recovery-source-context SOURCE.step"
    );
    let source =
        ParsedStepSource::parse(&std::fs::read(&path)?)?.resolve(StepCoordinateSpace::Millimetres);
    let mut contexts = Vec::new();
    let mut uniform: Option<f64> = None;
    let mut complete = true;
    for section in 0..source.exchange().data.len() {
        let table = source
            .table(section)
            .context("missing typed DATA section")?;
        let mut ids = table
            .manifold_solid_brep
            .keys()
            .copied()
            .collect::<Vec<_>>();
        ids.sort_unstable();
        for solid in ids {
            let scale = source.source_length_scale_mm(section, solid).ok();
            let uncertainty = source.source_uncertainty_mm(section, solid);
            if let Some(value) = uncertainty.filter(|u| u.is_finite() && *u > 0.0) {
                if uniform.is_some_and(|old| old.to_bits() != value.to_bits()) {
                    complete = false;
                }
                uniform = Some(value);
            } else {
                complete = false;
            }
            if !scale.is_some_and(|s| s.is_finite() && s > 0.0) {
                complete = false;
            }
            contexts.push(json!({"data_section":section,"solid":solid,"length_scale_mm":scale,"uncertainty_mm":uncertainty}));
        }
    }
    println!(
        "{}",
        json!({"source":path,"solid_contexts":contexts,"uniform_uncertainty_mm":if complete{uniform}else{None}})
    );
    Ok(())
}
