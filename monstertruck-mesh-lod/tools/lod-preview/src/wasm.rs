use wasm_bindgen::prelude::*;

fn error(error: impl std::fmt::Display) -> JsValue { JsValue::from_str(&error.to_string()) }

/// Worker-owned indexed mesh catalogue for LOD comparisons.
#[wasm_bindgen]
pub struct LodDocument(super::LodSession);

#[wasm_bindgen]
impl LodDocument {
    #[wasm_bindgen(constructor)]
    pub fn open(bytes: &[u8]) -> Result<LodDocument, JsValue> {
        console_error_panic_hook::set_once();
        super::LodSession::open(bytes).map(Self).map_err(error)
    }

    pub fn default_config(&self) -> Result<String, JsValue> {
        serde_json::to_string(&self.0.default_config()).map_err(error)
    }

    pub fn bake(&mut self, config: &str) -> Result<String, JsValue> {
        let config = serde_json::from_str(config).map_err(error)?;
        self.0
            .bake(config)
            .map_err(|cause| error(format!("{cause:#}")))?;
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
                super::Cut {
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
pub struct LodPreviewStage(super::LodStage);

#[wasm_bindgen]
impl LodPreviewStage {
    pub fn info(&self) -> Result<String, JsValue> {
        serde_json::to_string(&self.0.info).map_err(error)
    }
    pub fn take_vertices(&mut self) -> Vec<f32> { std::mem::take(&mut self.0.vertices) }
    pub fn take_triangle_groups(&mut self) -> Vec<u32> { std::mem::take(&mut self.0.groups) }
}
