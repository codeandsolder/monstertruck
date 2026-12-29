//! Typed Rust host for the local STEP recovery and editing application.
#![forbid(unsafe_code)]

#[cfg(target_arch = "wasm32")]
mod browser;
#[cfg(any(test, target_arch = "wasm32"))]
mod document;

#[cfg(target_arch = "wasm32")]
#[cfg_attr(not(test), wasm_bindgen::prelude::wasm_bindgen(start))]
pub fn start() -> Result<(), wasm_bindgen::JsValue> { browser::start() }
