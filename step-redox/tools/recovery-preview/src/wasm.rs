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

    pub fn preview_native_node(&self, node: usize) -> Result<RecoveryStage, JsValue> {
        self.0
            .preview_native_node(node)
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

/// Worker-owned indexed mesh catalogue for LOD comparisons.
#[wasm_bindgen]
pub struct LodDocument(super::lod::LodSession);

#[wasm_bindgen]
impl LodDocument {
    #[wasm_bindgen(constructor)]
    pub fn open(bytes: &[u8]) -> Result<LodDocument, JsValue> {
        console_error_panic_hook::set_once();
        super::lod::LodSession::open(bytes).map(Self).map_err(error)
    }

    pub fn bake(&mut self, planar: bool) -> Result<String, JsValue> {
        self.0.bake(planar).map_err(error)?;
        self.0.summary().map_err(error)
    }

    pub fn stage(
        &self,
        panel: u32,
        extent_px: f64,
        budget_px: f64,
        samples: u32,
        ordinal: Option<u32>,
    ) -> Result<LodPreviewStage, JsValue> {
        self.0
            .stage(
                panel,
                super::lod::Cut {
                    extent_px,
                    budget_px,
                    ordinal: ordinal.map(|v| v as usize),
                },
                std::num::NonZeroU32::new(samples),
            )
            .map(LodPreviewStage)
            .map_err(error)
    }
}

#[wasm_bindgen]
pub struct LodPreviewStage(super::lod::LodStage);

#[wasm_bindgen]
impl LodPreviewStage {
    pub fn info(&self) -> Result<String, JsValue> {
        serde_json::to_string(&self.0.info).map_err(error)
    }
    pub fn take_vertices(&mut self) -> Vec<f32> { std::mem::take(&mut self.0.vertices) }
    pub fn take_triangle_groups(&mut self) -> Vec<u32> { std::mem::take(&mut self.0.groups) }
}
