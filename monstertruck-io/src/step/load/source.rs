//! CAD-specific authored representation access.
use step_p21::{
    ast::{EntityInstance, Parameter},
    graph::entity_ref_value,
};
use step_schema_cad::{CAD_WIRE, ap214e3::automotive_design::attributes::representation};

/// Return owned representation item IDs and their context, preserving the public
/// collection API. Use [`representation_items_and_context_iter`] for allocation-free traversal.
#[must_use = "The returned source value carries the requested information."]
pub fn representation_items_and_context(entity: &EntityInstance) -> Option<(Vec<u64>, u64)> {
    representation_items_and_context_iter(entity).map(|(items, context)| (items.collect(), context))
}

/// Read the item IDs and context of a structurally identified representation,
/// including inherited attributes and externally mapped representation facets.
///
/// The validated item iterator borrows the authored list; clone it to traverse
/// the same items again without materializing another collection.
#[must_use = "The returned source value carries the requested information."]
pub fn representation_items_and_context_iter(
    entity: &EntityInstance,
) -> Option<(impl Iterator<Item = u64> + Clone + '_, u64)> {
    let Parameter::List(items) = CAD_WIRE.attribute(entity, representation::ITEMS)? else {
        return None;
    };
    let context = entity_ref_value(CAD_WIRE.attribute(entity, representation::CONTEXT_OF_ITEMS)?)?;
    // Validate the entire list before exposing any item. The borrowed,
    // immutable list can then be traversed repeatedly without allocation.
    if items.iter().any(|item| entity_ref_value(item).is_none()) {
        return None;
    }
    Some((items.iter().filter_map(entity_ref_value), context))
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::Result;

    #[test]
    fn representations_use_schema_identity_and_inherited_slots() -> Result<()> {
        for source in [
            "#1=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#2,#3),#4);",
            "#1=(ADVANCED_BREP_SHAPE_REPRESENTATION() REPRESENTATION('',(#2,#3),#4) SHAPE_REPRESENTATION());",
        ] {
            let entity: EntityInstance = source.parse()?;
            let owned: Option<(Vec<u64>, u64)> = representation_items_and_context(&entity);
            assert_eq!(owned, Some((vec![2, 3], 4)));
            assert_eq!(
                representation_items_and_context_iter(&entity)
                    .map(|(items, context)| (items.collect::<Vec<_>>(), context)),
                Some((vec![2, 3], 4))
            );
        }
        for source in [
            "#1=UNKNOWN_REPRESENTATION('',(#2,#3),#4);",
            "#1=REPRESENTATION('',(#2,#3),#4,$);",
            "#1=(REPRESENTATION('',(#2,#3),#4) REPRESENTATION('',(#5),#6));",
            "#1=REPRESENTATION('',(4),#5);",
        ] {
            let entity: EntityInstance = source.parse()?;
            assert!(
                representation_items_and_context_iter(&entity).is_none(),
                "{source}"
            );
        }
        Ok(())
    }
}
