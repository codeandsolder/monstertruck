use std::collections::HashSet;

use wasm_bindgen::prelude::*;

use crate::assembly::AssemblyIndex;

fn error(error: impl std::fmt::Display) -> JsValue { JsValue::from_str(&error.to_string()) }

/// Browser binding for the same retained assembly model used by native hosts.
/// JSON is the existing worker metadata boundary, not a second model.
#[wasm_bindgen]
pub struct AssemblyModel(AssemblyIndex);

#[wasm_bindgen]
impl AssemblyModel {
    #[wasm_bindgen(constructor)]
    pub fn new(sections: &str) -> Result<Self, JsValue> {
        AssemblyIndex::new(serde_json::from_str(sections).map_err(error)?)
            .map(Self)
            .map_err(error)
    }

    pub fn metadata(&self) -> Result<String, JsValue> {
        serde_json::to_string(&self.0.metadata()).map_err(error)
    }

    pub fn rows(&self, expanded: &str, query: &str, limit: usize) -> Result<String, JsValue> {
        let expanded: HashSet<String> = serde_json::from_str(expanded).map_err(error)?;
        serde_json::to_string(&self.0.rows(&expanded, query, limit)).map_err(error)
    }

    pub fn occurrence(&self, path: &str, body: Option<String>) -> Result<String, JsValue> {
        let path: Vec<String> = serde_json::from_str(path).map_err(error)?;
        serde_json::to_string(&self.0.occurrence(&path, body.as_deref())).map_err(error)
    }

    pub fn center_in_root(
        &self,
        path: &str,
        body: Option<String>,
        center: &[f64],
    ) -> Result<String, JsValue> {
        let path: Vec<String> = serde_json::from_str(path).map_err(error)?;
        let center = <[f64; 3]>::try_from(center).map_err(error)?;
        let point = self
            .0
            .occurrence(&path, body.as_deref())
            .and_then(|occurrence| occurrence.center_in_root_mm(center));
        serde_json::to_string(&point).map_err(error)
    }
}

use crate::diagnostics::{DiagnosticRow, Diagnostics, RunContext, Snapshot, StageDiagnostics};

#[wasm_bindgen]
pub struct DiagnosticsModel {
    model: Diagnostics,
    snapshot: Option<Snapshot>,
}

#[wasm_bindgen]
impl DiagnosticsModel {
    #[wasm_bindgen(constructor)]
    pub fn new() -> Self {
        Self {
            model: Diagnostics::default(),
            snapshot: None,
        }
    }

    pub fn clear(&mut self) {
        self.model.clear();
        self.snapshot = None;
    }

    pub fn set_stage(&mut self, panel: usize, stage: &str) -> Result<(), JsValue> {
        self.model
            .set_stage(panel, serde_json::from_str(stage).map_err(error)?)
            .map_err(error)
    }

    pub fn set_failure(&mut self, panel: usize, message: String) -> Result<(), JsValue> {
        self.model
            .set_stage(panel, StageDiagnostics::failed(message))
            .map_err(error)
    }

    pub fn set_replay(&mut self, replay: &str) -> Result<(), JsValue> {
        self.model
            .set_replay(serde_json::from_str(replay).map_err(error)?);
        Ok(())
    }

    pub fn execution(&self, context: &str) -> Result<String, JsValue> {
        let context: RunContext = serde_json::from_str(context).map_err(error)?;
        serde_json::to_string(&self.model.execution(&context)).map_err(error)
    }

    pub fn update(&mut self, context: &str) -> Result<String, JsValue> {
        let context: RunContext = serde_json::from_str(context).map_err(error)?;
        let snapshot = self.model.snapshot(&context);
        let wire = serde_json::to_string(&snapshot).map_err(error)?;
        self.snapshot = Some(snapshot);
        Ok(wire)
    }

    pub fn filter(&self, panel: Option<usize>, query: &str) -> Vec<usize> {
        self.snapshot
            .as_ref()
            .map_or_else(Vec::new, |snapshot| snapshot.filtered_indices(panel, query))
    }

    pub fn find_row(&self, row: &str) -> Result<Option<usize>, JsValue> {
        let row: DiagnosticRow = serde_json::from_str(row).map_err(error)?;
        Ok(self
            .snapshot
            .as_ref()
            .and_then(|snapshot| snapshot.find_row(&row)))
    }

    pub fn copy_filtered(&self, panel: Option<usize>, query: &str) -> String {
        self.snapshot
            .as_ref()
            .map_or_else(String::new, |snapshot| snapshot.copy_filtered(panel, query))
    }
}

impl Default for DiagnosticsModel {
    fn default() -> Self { Self::new() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};
    use wasm_bindgen_test::{wasm_bindgen_test, wasm_bindgen_test_configure};
    wasm_bindgen_test_configure!(run_in_browser);

    #[wasm_bindgen_test]
    fn compact_rows_and_occurrence_placement_cross_wasm_boundary() -> Result<(), JsValue> {
        let sections = json!([{
            "section":0, "roots":["root"], "notes":[], "products":[
                {"key":"root","name":"Root","identifier":"","representation":"r","bodies":[],
                 "usages":[{"key":"use","child":"part","name":"placed","transform_mm":[[1,0,0,10],[0,1,0,20],[0,0,1,30],[0,0,0,1]],"diagnostic":null}]},
                {"key":"part","name":"Part","identifier":"","representation":"p","bodies":["solid"],"usages":[]}
            ]
        }]);
        let model = AssemblyModel::new(&sections.to_string())?;
        let rows: Value =
            serde_json::from_str(&model.rows(r#"["root","root/use"]"#, "", 4)?).map_err(error)?;
        assert_eq!(
            rows["rows"][2]["path_key"], "root/use/solid",
            "exact authored body occurrence"
        );
        assert_eq!(
            rows["rows"][2]["select_body"], "solid",
            "body selection identity"
        );
        assert_eq!(rows["more"], false, "small result complete");
        let occurrence: Value =
            serde_json::from_str(&model.occurrence(r#"["root","use"]"#, Some("solid".to_owned()))?)
                .map_err(error)?;
        assert_eq!(
            occurrence["label"], "Root / placed",
            "occurrence names compose"
        );
        let point: Value = serde_json::from_str(&model.center_in_root(
            r#"["root","use"]"#,
            Some("solid".to_owned()),
            &[1., 2., 3.],
        )?)
        .map_err(error)?;
        assert_eq!(
            point,
            json!([11., 22., 33.]),
            "actual root-space center crosses binding"
        );
        Ok(())
    }
    #[wasm_bindgen_test]
    fn retained_diagnostics_survive_filter_and_stage_updates() -> Result<(), JsValue> {
        let mut model = DiagnosticsModel::new();
        let stage = json!({
            "status":"partial", "triangles":2, "notes":["Open shell"],
            "regions":[{"id":7,"label":"Carrier","sources":["#42"],"message":"Missing trim","input_polygons":19}],
            "screw_candidates":[]
        });
        let context = json!({"phase":"finished","active_panel":null,"render_errors":[null,null,null],
            "error":null,"replay_issue":null,"viewport_failure":null});
        model.set_stage(1, &stage.to_string())?;
        let snapshot: Value =
            serde_json::from_str(&model.update(&context.to_string())?).map_err(error)?;
        assert_eq!(snapshot["execution"]["stages"][1], "partial");
        let filtered = model.filter(Some(1), "#42");
        assert_eq!(filtered.len(), 1);
        let row = &snapshot["rows"][filtered[0]];
        assert_eq!(row["group"], 7);
        assert_eq!(model.find_row(&row.to_string())?, Some(filtered[0]));
        assert!(model.copy_filtered(Some(1), "#42").contains("Missing trim"));
        model.clear();
        model.update(&context.to_string())?;
        assert!(model.filter(None, "#42").is_empty());
        assert_eq!(model.find_row(&row.to_string())?, None);
        Ok(())
    }
}
