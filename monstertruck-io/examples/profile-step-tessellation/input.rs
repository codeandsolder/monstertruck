//! File reader shared by the tessellation profiler and its integration regression.

use anyhow::{Context, Result};
use monstertruck_io::step::load::Table;
use std::path::Path;

/// Read geometry even when product metadata contains legacy non-UTF-8 bytes.
pub fn load_step_table(input_step_file: &Path) -> Result<Table> {
    let step_file = std::fs::read(input_step_file)
        .with_context(|| format!("failed to read {}", input_step_file.display()))?;
    Table::from_step_bytes(&step_file).context("failed to parse STEP")
}
