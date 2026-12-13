mod budget_plot;
mod policy_editor;
pub use budget_plot::BudgetPlot;
pub use policy_editor::PolicyEditor;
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

fn catalogue_panel(panel: u32) -> Result<super::CataloguePanel, JsValue> {
    match panel {
        1 => Ok(super::CataloguePanel::Current),
        2 => Ok(super::CataloguePanel::External),
        _ => Err(error("unknown LOD catalogue")),
    }
}

/// Retain the normalized catalogue on the UI thread across scale changes.
#[wasm_bindgen]
pub struct LodBudgetCatalogue(super::BudgetCatalogue);

#[wasm_bindgen]
impl LodBudgetCatalogue {
    #[wasm_bindgen(constructor)]
    pub fn new(summary: &str) -> Result<Self, JsValue> {
        super::BudgetCatalogue::from_summary(summary)
            .map(Self)
            .map_err(error)
    }

    pub fn curve(&self, scale: f64, scope: u32) -> Result<LodBudgetCurve, JsValue> {
        self.0
            .curve(scale, std::num::NonZeroU32::new(scope))
            .map(LodBudgetCurve)
            .map_err(error)
    }
    /// Return only the new errors if the selected instance/tier identities
    /// remain unchanged. The UI retains the original buffers and measurements.
    pub fn reproject(
        &self,
        panel: u32,
        scale: f64,
        budget: f64,
        selected: &str,
    ) -> Result<String, JsValue> {
        let selected: Vec<super::SelectedTier> = serde_json::from_str(selected).map_err(error)?;
        let result = self
            .0
            .reproject(catalogue_panel(panel)?, scale, budget, &selected)
            .map_err(error)?;
        serde_json::to_string(&result).map_err(error)
    }
}

#[wasm_bindgen]
pub struct LodBudgetCurve(super::BudgetCurve);

#[wasm_bindgen]
impl LodBudgetCurve {
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> usize { self.0.source() }

    pub fn points(&self) -> Result<String, JsValue> {
        serde_json::to_string(self.0.points()).map_err(error)
    }

    pub fn cut_at(&self, error_px: f64) -> Result<String, JsValue> {
        serde_json::to_string(&self.0.cut_at(error_px)).map_err(error)
    }

    pub fn budget_for(&self, panel: u32, triangles: usize) -> Result<String, JsValue> {
        let panel = catalogue_panel(panel)?;
        serde_json::to_string(&self.0.budget_for(panel, triangles)).map_err(error)
    }
}

#[wasm_bindgen]
pub fn demo_asset() -> Result<String, JsValue> { super::demo_asset().map_err(error) }

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;
    use wasm_bindgen_test::{wasm_bindgen_test, wasm_bindgen_test_configure};

    wasm_bindgen_test_configure!(run_in_browser);

    #[wasm_bindgen_test]
    fn procedural_asset_and_budget_use_the_baked_browser_catalogue() -> Result<(), JsValue> {
        let asset = demo_asset()?;
        let mut document = LodDocument::open(asset.as_bytes())?;
        let config = document.default_config()?;
        let summary = document.bake(&config)?;
        let metadata: Value = serde_json::from_str(&summary).map_err(error)?;
        let span = metadata["frame"]["span_m"]
            .as_f64()
            .ok_or_else(|| error("missing frame span"))?;
        let extent = 512.0;
        let catalogue = LodBudgetCatalogue::new(&summary)?;
        let curve = catalogue.curve(extent / span, 0)?;
        assert_eq!(curve.source(), 2048);
        let points: Vec<Value> = serde_json::from_str(&curve.points()?).map_err(error)?;
        for point in points {
            let budget = point["error"]
                .as_f64()
                .ok_or_else(|| error("missing projected error"))?;
            for (panel, key) in [(1, "current"), (2, "external")] {
                let stage = document.stage(panel, extent, budget, 0, None)?;
                let info: Value = serde_json::from_str(&stage.info()?).map_err(error)?;
                let counts = info["selected"]
                    .as_array()
                    .ok_or_else(|| error("missing selected tiers"))?;
                let count = counts
                    .iter()
                    .map(|value| {
                        value["triangles"]
                            .as_u64()
                            .ok_or_else(|| error("missing triangle count"))
                    })
                    .sum::<Result<u64, JsValue>>()?;
                assert_eq!(point[key], count);
                let retained: Value = serde_json::from_str(&catalogue.reproject(
                    panel,
                    extent / span,
                    budget,
                    &info["selected"].to_string(),
                )?)
                .map_err(error)?;
                assert_eq!(retained["max_error_px"], info["max_error_px"]);
                assert_eq!(
                    retained["errors"],
                    Value::Array(counts.iter().map(|tier| tier["error_px"].clone()).collect())
                );
            }
            assert_eq!(
                serde_json::from_str::<Value>(&curve.cut_at(budget)?).map_err(error)?,
                point
            );
        }
        let selected = catalogue.curve(extent / span, 1)?;
        assert_eq!(selected.source(), 512);
        assert!(catalogue.curve(extent / span, 4).is_err());
        assert!(curve.budget_for(3, 100).is_err());
        Ok(())
    }
}
