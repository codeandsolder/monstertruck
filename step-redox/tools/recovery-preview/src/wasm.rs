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

    pub fn diagnostics(&self) -> Result<String, JsValue> {
        serde_json::to_string(&self.0.info.diagnostics()).map_err(error)
    }

    pub fn take_vertices(&mut self) -> Vec<f32> { std::mem::take(&mut self.0.vertices) }
    pub fn take_triangle_groups(&mut self) -> Vec<u32> {
        std::mem::take(&mut self.0.triangle_groups)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;
    use wasm_bindgen_test::{wasm_bindgen_test, wasm_bindgen_test_configure};

    wasm_bindgen_test_configure!(run_in_browser);

    #[wasm_bindgen_test]
    fn authored_frustum_crosses_the_complete_shared_recovery_boundary() -> Result<(), JsValue> {
        let bytes = include_bytes!("../../../validation/fixtures/native_conical_frustum.step");
        let mut document = RecoveryDocument::open(bytes)?;
        let summary: Value = serde_json::from_str(&document.summary()?).map_err(error)?;
        let body = &summary["bodies"][0];
        let section = body["section"]
            .as_u64()
            .ok_or_else(|| error("missing source section"))?;
        let id = body["id"]
            .as_str()
            .ok_or_else(|| error("missing body ID"))?;
        let mut source =
            document.tessellate(usize::try_from(section).map_err(error)?, id, 0.01, 0)?;
        let source_info: Value = serde_json::from_str(&source.info()?).map_err(error)?;
        assert_eq!(source_info["status"], "complete", "{source_info}");
        let source_triangles = source_info["triangles"]
            .as_u64()
            .ok_or_else(|| error("missing source count"))?;
        assert!(source_triangles > 0);
        let source_groups = source.take_triangle_groups();
        assert_eq!(
            u64::try_from(source_groups.len()).map_err(error)?,
            source_triangles
        );
        assert!(!source.take_vertices().is_empty());
        assert!(
            source.take_triangle_groups().is_empty(),
            "stage transfers must drain ownership"
        );
        let mut mesh = document.recover_mesh(0.01)?;
        let info: Value = serde_json::from_str(&mesh.info()?).map_err(error)?;
        assert_eq!(
            info["input_polygons"], source_triangles,
            "complete source shell must reach mesh recovery"
        );
        let triangles = info["triangles"]
            .as_u64()
            .ok_or_else(|| error("missing mesh count"))?;
        assert!(triangles > 0, "{info}");
        let covered = info["covered_polygons"]
            .as_u64()
            .ok_or_else(|| error("missing mesh coverage"))?;
        assert!(covered > 0 && covered <= source_triangles);
        assert!(
            info["groups"]
                .as_array()
                .is_some_and(|groups| groups.iter().any(|group| group["polygons"]
                    .as_u64()
                    .is_some_and(|count| count > 0)
                    && group["sources"]
                        .as_array()
                        .is_some_and(|sources| !sources.is_empty()))),
            "no recovered regions retain source provenance"
        );
        assert_eq!(
            u64::try_from(mesh.take_triangle_groups().len()).map_err(error)?,
            triangles
        );
        assert!(!mesh.take_vertices().is_empty());
        Ok(())
    }
}
