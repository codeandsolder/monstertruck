//! Shared profile sketch metadata, independent of the CAD kernel.
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SketchAxis {
    pub origin_mm: [f64; 3],
    pub direction: [f64; 3],
}

#[derive(Debug, Serialize, Deserialize)]
pub struct ProfileSketch {
    pub label: String,
    pub loops: Vec<Vec<Vec<[f64; 2]>>>,
    pub axis: Option<SketchAxis>,
    pub error: Option<String>,
}

/// The part of a constructive node needed to locate its authored sketch.
#[derive(Debug, Deserialize)]
pub struct SketchNode {
    pub children: Vec<usize>,
    pub parameters: serde_json::Value,
    #[serde(default)]
    pub sketches: Vec<ProfileSketch>,
}

/// Placement and tolerance wrappers retain their operand's sketch. Composites
/// do not invent one. Cycles or missing nodes yield no profile.
#[must_use = "Use the resolved authored profile in the inspection view."]
pub fn profile_sketches(nodes: &[SketchNode], mut id: Option<usize>) -> &[ProfileSketch] {
    let mut seen = HashSet::new();
    while let Some(index) = id.filter(|index| seen.insert(*index)) {
        let Some(node) = nodes.get(index) else { break };
        if !node.sketches.is_empty() {
            return &node.sketches;
        }
        if !["Transform", "SolverTolerance", "Pattern"]
            .iter()
            .any(|key| node.parameters.get(key).is_some())
        {
            break;
        }
        id = node.children.first().copied();
    }
    &[]
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn wrappers_retain_profiles_but_composites_and_cycles_do_not() -> anyhow::Result<()> {
        let nodes: Vec<SketchNode> = serde_json::from_value(json!([
            {"children": [], "parameters": {"Extrude": {}}, "sketches": [{"label": "Base sketch", "loops": [], "axis": null, "error": null}]},
            {"children": [0], "parameters": {"Transform": {}}},
            {"children": [1], "parameters": {"Pattern": {}}},
            {"children": [2,0], "parameters": {"Boolean": {}}},
            {"children": [5], "parameters": {"SolverTolerance": {}}},
            {"children": [4], "parameters": {"Transform": {}}}
        ]))?;
        assert_eq!(profile_sketches(&nodes, Some(2))[0].label, "Base sketch");
        for id in [Some(3), Some(4), Some(6), None] {
            assert!(profile_sketches(&nodes, id).is_empty());
        }
        Ok(())
    }
}
