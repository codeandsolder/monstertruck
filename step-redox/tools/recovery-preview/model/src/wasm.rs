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
}
