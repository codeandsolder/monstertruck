use super::{PreviewSession, Stage};
use wasm_bindgen::prelude::*;

fn error(error: impl std::fmt::Display) -> JsValue { JsValue::from_str(&error.to_string()) }

/// Worker-owned CAD document. Geometry remains in WASM until transferred.
#[wasm_bindgen]
pub struct RecoveryDocument(PreviewSession);

#[wasm_bindgen]
impl RecoveryDocument {
    #[wasm_bindgen(constructor)]
    pub fn open(bytes: &[u8]) -> Result<RecoveryDocument, JsValue> {
        console_error_panic_hook::set_once();
        PreviewSession::open(bytes).map(Self).map_err(error)
    }

    pub fn summary(&self) -> Result<String, JsValue> {
        serde_json::to_string(self.0.summary()).map_err(error)
    }

    pub fn source_text(&self, section: usize, id: &str) -> Result<String, JsValue> {
        self.0
            .source_text(section, id.parse().map_err(error)?)
            .map_err(error)
    }

    pub fn tessellate(
        &mut self,
        section: usize,
        id: &str,
        tolerance_mm: f64,
        deviation_samples: u32,
    ) -> Result<RecoveryStage, JsValue> {
        self.0
            .tessellate(
                section,
                id.parse().map_err(error)?,
                tolerance_mm,
                std::num::NonZeroU32::new(deviation_samples),
            )
            .map(RecoveryStage)
            .map_err(error)
    }

    pub fn recover_native(&mut self) -> Result<RecoveryStage, JsValue> {
        self.0.recover_native().map(RecoveryStage).map_err(error)
    }

    pub fn preview_native_node(&self, path: &[u32]) -> Result<RecoveryStage, JsValue> {
        self.0
            .preview_native_node(&path.iter().map(|&id| id as usize).collect::<Vec<_>>())
            .map(RecoveryStage)
            .map_err(error)
    }

    pub fn recover_mesh(&self, chord_budget_mm: f64) -> Result<RecoveryStage, JsValue> {
        self.0
            .recover_mesh(chord_budget_mm)
            .map(RecoveryStage)
            .map_err(error)
    }
}

#[wasm_bindgen]
pub struct RecoveryStage(Stage);

#[wasm_bindgen]
impl RecoveryStage {
    pub fn info(&self) -> Result<String, JsValue> {
        serde_json::to_string(&self.0.info).map_err(error)
    }

    pub fn take_vertices(&mut self) -> Vec<f32> { std::mem::take(&mut self.0.vertices) }
    pub fn take_triangle_groups(&mut self) -> Vec<u32> {
        std::mem::take(&mut self.0.triangle_groups)
    }
}
