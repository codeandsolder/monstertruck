//! Manual Part 21 load profiler; filesystem I/O is outside measured sections.
//!
//! cargo +1.100.0 run -p monstertruck-io --example profile-step-parse --release --offline
//! cargo +1.100.0 run -p monstertruck-io --example profile-step-parse --release --offline -- --fingerprint-corpus
//!
//! Add --hydrate to profile section indexing, units and typed table hydration
//! separately on the same fixtures. No timing assertion depends on host load.

use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::{ParsedStepSource, Table, units::SourceLengthUnits};
use std::hint::black_box;
use std::time::{Duration, Instant};
use step_p21::{encoding::decode_legacy_cad_input, graph::build_index};

fn median_duration(runs: usize, mut measure: impl FnMut() -> Result<()>) -> Result<Duration> {
    ensure!(runs > 0, "benchmark needs at least one run");
    for _ in 0..3 {
        measure()?;
    }
    let mut samples = Vec::with_capacity(runs);
    for _ in 0..runs {
        let start = Instant::now();
        measure()?;
        samples.push(start.elapsed());
    }
    samples.sort_unstable();
    Ok(samples[runs / 2])
}

fn profile(name: &str, bytes: &[u8], runs: usize) -> Result<()> {
    let (decoded, encoding) = decode_legacy_cad_input(bytes);
    let exchange = step_p21::parser::parse(&decoded)?;
    let section_counts = exchange
        .data
        .iter()
        .map(|section| section.entities.len())
        .collect::<Vec<_>>();
    let cold = ParsedStepSource::parse(bytes)?;
    ensure!(
        cold.exchange == exchange,
        "full loader changed the parsed AST"
    );
    ensure!(cold.input_encoding == encoding, "input encoding changed");

    let decode = median_duration(runs, || {
        black_box(decode_legacy_cad_input(black_box(bytes)));
        Ok(())
    })?;
    let parse = median_duration(runs, || {
        black_box(step_p21::parser::parse(black_box(&decoded))?);
        Ok(())
    })?;
    let wrapper = median_duration(runs, || {
        black_box(ParsedStepSource::parse(black_box(bytes))?);
        Ok(())
    })?;
    let input_bytes = bytes.len();
    let sections = section_counts.len();
    let decode_median_us = decode.as_micros();
    let step_p21_median_us = parse.as_micros();
    let wrapper_median_us = wrapper.as_micros();
    println!(
        "{name}: input_bytes={input_bytes}, sections={sections}, entities={section_counts:?}, encoding={encoding}, runs={runs}, decode_median_us={decode_median_us}, step_p21_median_us={step_p21_median_us}, wrapper_median_us={wrapper_median_us}"
    );
    Ok(())
}

// Keep the parsed AST alive throughout. These measurements include destruction
// of the newly allocated index, unit map or holder table, but never parsing.
fn profile_hydration(name: &str, bytes: &[u8], runs: usize) -> Result<()> {
    let source = ParsedStepSource::parse(bytes)?;
    for (ordinal, section) in source.exchange.data.iter().enumerate() {
        let index = build_index(&section.entities);
        let table = Table::from_data_section(section);
        let index_time = median_duration(runs, || {
            black_box(build_index(black_box(&section.entities)));
            Ok(())
        })?;
        let units_time = median_duration(runs, || {
            black_box(SourceLengthUnits::new(
                black_box(&section.entities),
                black_box(&index),
            ));
            Ok(())
        })?;
        let table_time = median_duration(runs, || {
            black_box(Table::from_data_section(black_box(section)));
            Ok(())
        })?;
        println!(
            "{name}: section={ordinal}, entities={}, opaque={}, refused={}, unexpected_shape={}, solids={}, runs={runs}, index_median_us={}, units_median_us={}, table_median_us={}",
            section.entities.len(),
            table.opaque.len(),
            table.entity_report.total_refused(),
            table.entity_report.total_shape_unexpected(),
            table.manifold_solid_brep.len(),
            index_time.as_micros(),
            units_time.as_micros(),
            table_time.as_micros(),
        );
    }
    Ok(())
}

/// Compare complete parsed ASTs across dependency versions. These Debug hashes
/// are comparable only with the same Rust toolchain and fixture content; they
/// are not a stable interchange format or a cryptographic integrity check.
fn fingerprint_corpus() -> Result<()> {
    use std::hash::{Hash, Hasher};

    let directory =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../step-redox/validation/fixtures");
    let mut files = std::fs::read_dir(directory)?
        .map(|entry| entry.map(|item| item.path()))
        .collect::<std::io::Result<Vec<_>>>()?;
    files.retain(|path| path.extension().is_some_and(|ext| ext == "step"));
    files.sort_unstable();
    for path in files {
        let filename = path
            .file_name()
            .context("STEP fixture path has no file name")?
            .to_string_lossy();
        let bytes = std::fs::read(&path)?;
        match ParsedStepSource::parse(&bytes) {
            Ok(document) => {
                let mut hash = std::collections::hash_map::DefaultHasher::new();
                format!("{:?}", document.exchange).hash(&mut hash);
                let count = document
                    .exchange
                    .data
                    .iter()
                    .map(|section| section.entities.len())
                    .sum::<usize>();
                println!(
                    "{filename}\tOK\t{}\t{}\t{count}\t{:016x}",
                    bytes.len(),
                    document.exchange.data.len(),
                    hash.finish(),
                );
            }
            Err(_) => println!("{filename}\tERROR\t{}", bytes.len()),
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    if std::env::args().any(|arg| arg == "--fingerprint-corpus") {
        return fingerprint_corpus();
    }
    let runs = if cfg!(debug_assertions) { 10 } else { 64 };
    let measure = if std::env::args().any(|arg| arg == "--hydrate") {
        profile_hydration
    } else {
        profile
    };
    measure(
        "production_radial_slot",
        include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../step-redox/validation/fixtures/production_radial_slot.step"
        )),
        runs,
    )?;
    measure(
        "native_split_ring_hollow_cylinder",
        include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../step-redox/validation/fixtures/native_split_ring_hollow_cylinder.step"
        )),
        runs,
    )?;
    measure(
        "nested_boundary_boss",
        include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../step-redox/validation/fixtures/boundary_boss_nested.step"
        )),
        runs,
    )?;
    Ok(())
}
