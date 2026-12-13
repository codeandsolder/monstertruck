//! Typed request envelope shared by the LOD worker and its qualification tests.
use crate::BakeConfig;
use serde::Deserialize;

#[derive(Clone, Copy, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Operation {
    Open,
    Bake,
    Cut,
}

#[derive(Deserialize)]
pub struct Request {
    #[serde(rename = "request")]
    pub id: u64,
    pub extent: f64,
    pub budget: f64,
    pub samples: u32,
    pub ordinal: Option<usize>,
    pub panels: Vec<u32>,
    #[serde(rename = "type")]
    pub operation: Operation,
    // These are direct fields so serde_json decodes the numeric mesh IDs
    // in the override map with its JSON object-key deserializer.
    pub config: Option<BakeConfig>,
    pub planar: Option<bool>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{LodSession, TargetSize, demo_asset};
    use serde_json::{Value, json};

    #[test]
    fn wire_policy_rebakes_only_changed_definition() -> anyhow::Result<()> {
        let mut session = LodSession::open(demo_asset()?.as_bytes())?;
        let mut config = session.default_config();
        session.bake(config.clone())?;
        let mut selected = config.default.clone();
        selected.planar = !selected.planar;
        selected.targets[0].size = TargetSize::Triangles(200);
        config.overrides.insert(0, selected);
        config.overrides.insert(1, config.default.clone());
        let message = json!({
            "request": 12, "type": "bake", "config": config,
            "extent": 512.0, "budget": 1.0, "samples": 0, "ordinal": 1,
            "panels": [1, 2]
        });
        let request: Request = serde_json::from_str(&message.to_string())?;
        assert!(matches!(request.operation, Operation::Bake));
        let decoded = request
            .config
            .ok_or_else(|| anyhow::anyhow!("Missing bake config"))?;
        assert_eq!(decoded, config);
        session.bake(decoded)?;
        let summary: Value = serde_json::from_str(&session.summary()?)?;
        assert_eq!(summary["rebaked_meshes"], 1);
        Ok(())
    }
}
