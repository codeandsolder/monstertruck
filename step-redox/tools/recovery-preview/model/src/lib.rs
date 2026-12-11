//! Lightweight CPU inspection state, shared by native hosts and WASM.
//! This crate deliberately does not depend on the CAD recovery engine.

pub mod assembly;
pub mod diagnostics;

#[cfg(target_arch = "wasm32")]
mod wasm;
