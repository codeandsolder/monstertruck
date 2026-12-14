//! CAD-specific authored representation access.

use step_p21::{
    ast::{EntityInstance, Parameter},
    graph::{entity_ref_value, simple_record},
};

/// Read the item IDs and context of a simple representation record.
#[must_use = "The returned source value carries the requested information."]
pub fn representation_items_and_context(entity: &EntityInstance) -> Option<(Vec<u64>, u64)> {
    let record = simple_record(entity)?;
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    if params.len() != 3 {
        return None;
    }
    let Parameter::List(items) = &params[1] else {
        return None;
    };
    let item_ids: Option<Vec<u64>> = items.iter().map(entity_ref_value).collect();
    Some((item_ids?, entity_ref_value(&params[2])?))
}
