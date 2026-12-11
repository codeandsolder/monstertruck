//! Shared setup for independently authored, single-solid recovery witnesses.
use super::SourceRecovery;
use crate::{
    cad_kernel::CadKernel,
    kernel_source_load::{KernelSourceSolidLoadEvidence, SourceScope},
    kernel_topology::SourceTopologyEditor,
    step_graph::build_index,
};
use anyhow::{Context, Result};
use monstertruck_io::step::load::ParsedStepSource;
use std::collections::HashMap;

/// Own the authored exchange and its index independently of the edited B-rep.
/// Constructive tests can compare either native or STEP-derived proposals
/// against exactly the same original proof.
pub(crate) struct SourceFixture<K: SourceTopologyEditor> {
    pub(crate) document: K::Document,
    pub(crate) loaded: KernelSourceSolidLoadEvidence,
    index: HashMap<u64, usize>,
}

impl<K: CadKernel + SourceTopologyEditor> SourceFixture<K> {
    pub(crate) fn from_bytes(kernel: &K, bytes: &[u8]) -> Result<Self> {
        let document = kernel.resolve_source_exchange(ParsedStepSource::parse(bytes)?.exchange)?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let Ok([loaded]) = <[_; 1]>::try_from(load.solids) else {
            anyhow::bail!("fixture must emit exactly one authored solid");
        };
        let index = build_index(&document.as_ref().data[loaded.source.data_section].entities);
        Ok(Self {
            document,
            loaded,
            index,
        })
    }

    pub(crate) fn from_evaluated(kernel: &K, evaluated: &K::Evaluated) -> Result<Self> {
        Self::from_bytes(kernel, kernel.to_step(evaluated)?.as_bytes())
    }

    pub(crate) fn proof<'a>(&'a self, kernel: &'a K) -> Result<SourceRecovery<'a, K>> {
        SourceRecovery::from_physical(
            self.loaded.source.id,
            &self.document.as_ref().data[self.loaded.source.data_section].entities,
            &self.index,
            kernel,
        )
        .context("fixture lacks original boundary proof")
    }

    pub(crate) fn edited(&self, kernel: &K) -> Result<K::EditedSource> {
        kernel.edit_source_topology(&self.document, self.loaded.source, &[])
    }
}
