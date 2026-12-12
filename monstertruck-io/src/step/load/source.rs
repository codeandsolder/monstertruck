//! Located STEP records and read-only views over the authored exchange.

use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use step_p21::ast::{EntityInstance, Name, Parameter, Record};

/// Parser-neutral read-only view over one located STEP DATA section.
///
/// The current frontend is `step-p21`, but consumers of this module do not see
/// its AST types. This is the migration seam for replacing or reshaping the
/// parser later without dragging semantic-recovery code through that change.
#[derive(Clone, Copy)]
pub struct StepSection<'a> {
    data_section: usize,
    view: StepSectionView<'a>,
}

impl<'a> StepSection<'a> {
    /// Create a read-only source view using the supplied section-local index.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn new(
        data_section: usize,
        entities: &'a [EntityInstance],
        index: &'a HashMap<u64, usize>,
    ) -> Self {
        Self {
            data_section,
            view: StepSectionView::new(entities, index),
        }
    }

    /// Return the unlocated view of this DATA section.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn view(self) -> StepSectionView<'a> { self.view }

    /// Resolve an entity in this section by its authored ID.
    #[must_use = "The returned source value carries the requested information."]
    pub fn entity(&self, id: u64) -> Option<StepEntity<'a>> {
        let (ordinal, entity) = indexed_entry(id, self.view.entities, self.view.index)?;
        Some(StepEntity {
            source: SourceEntity {
                data_section: self.data_section,
                ordinal,
                id,
            },
            entity,
        })
    }

    /// Iterate the source records in their original order.
    #[must_use = "The returned source value carries the requested information."]
    pub fn iter(&self) -> impl Iterator<Item = StepEntity<'a>> + '_ {
        self.view
            .entities
            .iter()
            .enumerate()
            .map(|(ordinal, entity)| StepEntity {
                source: SourceEntity {
                    data_section: self.data_section,
                    ordinal,
                    id: entity_id(entity),
                },
                entity,
            })
    }
}

/// Parser-neutral entity lookup for callers that have one DATA section's
/// contents but no document-level section index. This view deliberately cannot
/// manufacture [`SourceEntity`] provenance.
#[derive(Clone, Copy)]
pub struct StepSectionView<'a> {
    entities: &'a [EntityInstance],
    index: &'a HashMap<u64, usize>,
}

impl<'a> StepSectionView<'a> {
    /// Create a read-only source view using the supplied section-local index.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn new(entities: &'a [EntityInstance], index: &'a HashMap<u64, usize>) -> Self {
        Self { entities, index }
    }

    /// Resolve an entity in this section by its authored ID.
    #[must_use = "The returned source value carries the requested information."]
    pub fn entity(&self, id: u64) -> Option<StepEntityView<'a>> {
        Some(StepEntityView {
            entity: indexed_entity(id, self.entities, self.index)?,
        })
    }
}

/// Stable document-global source identity for provenance journals built above the parser.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct SourceEntity {
    /// Zero-based DATA section index.
    pub data_section: usize,
    /// Zero-based original record position.
    pub ordinal: usize,
    /// Authored STEP entity ID.
    pub id: u64,
}

/// One located record in a DATA section.
#[derive(Clone, Copy)]
pub struct StepEntity<'a> {
    source: SourceEntity,
    entity: &'a EntityInstance,
}

impl<'a> StepEntity<'a> {
    /// Return the original document-global source location.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn source(self) -> SourceEntity { self.source }

    /// Reconstruct the authored record in canonical Part 21 text.
    ///
    /// Preserves parameter values, nested lists, typed values and references,
    /// but not the original whitespace or numeric literal spelling.
    #[must_use = "The rendered source record is returned for inspection."]
    pub fn source_text(self) -> String {
        let mut text = String::new();
        crate::step::save::source_text::write_entity(self.entity, &mut text);
        text
    }

    /// Iterate the authored record components without flattening complex entities.
    pub fn records(self) -> impl Iterator<Item = StepRecord<'a>> {
        entity_records(self.entity).iter().map(StepRecord)
    }

    /// Find a named simple record or component of a complex entity.
    #[must_use = "The returned source value carries the requested information."]
    pub fn record_named(self, name: &str) -> Option<StepRecord<'a>> {
        entity_record_named(self.entity, name)
    }
}

/// An unlocated entity view.
#[derive(Clone, Copy)]
pub struct StepEntityView<'a> {
    entity: &'a EntityInstance,
}

impl<'a> StepEntityView<'a> {
    /// Find a named simple record or component of a complex entity.
    #[must_use = "The returned source value carries the requested information."]
    pub fn record_named(self, name: &str) -> Option<StepRecord<'a>> {
        entity_record_named(self.entity, name)
    }
}

fn entity_record_named<'a>(entity: &'a EntityInstance, name: &str) -> Option<StepRecord<'a>> {
    entity_records(entity)
        .iter()
        .find(|record| record.name == name)
        .map(StepRecord)
}

/// Read-only view of a STEP record.
#[derive(Clone, Copy)]
pub struct StepRecord<'a>(&'a Record);

impl<'a> StepRecord<'a> {
    /// The authored record type name.
    #[must_use = "The returned source value carries the requested information."]
    pub fn name(self) -> &'a str { &self.0.name }

    /// Visit every local entity reference, including nested and typed parameters,
    /// in authored parameter order. Repeated references remain observable.
    pub fn visit_entity_refs(self, mut visit: impl FnMut(u64)) {
        visit_parameter_refs(&self.0.parameter, &mut visit);
    }

    /// Return the record parameter value.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn value(self) -> StepValue<'a> { StepValue(&self.0.parameter) }
}

/// Read-only view of a STEP parameter.
#[derive(Clone, Copy)]
pub struct StepValue<'a>(&'a Parameter);

impl<'a> StepValue<'a> {
    /// Read a parameter as a list, without coercion.
    #[must_use = "The returned source value carries the requested information."]
    pub fn list(self) -> Option<StepList<'a>> {
        match self.0 {
            Parameter::List(items) => Some(StepList(items)),
            _ => None,
        }
    }

    /// Read a string-valued parameter.
    #[must_use = "The returned source value carries the requested information."]
    pub fn string(self) -> Option<&'a str> {
        match self.0 {
            Parameter::String(value) => Some(value),
            _ => None,
        }
    }

    /// Read the enumeration token without surrounding dots.
    #[must_use = "The returned source value carries the requested information."]
    pub fn enumeration(self) -> Option<&'a str> {
        match self.0 {
            Parameter::Enumeration(value) => Some(value),
            _ => None,
        }
    }

    /// Read a reference to a DATA entity.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn entity_ref(self) -> Option<u64> { entity_ref_value(self.0) }

    /// Read a typed parameter and its inner value.
    #[must_use = "The returned source value carries the requested information."]
    pub fn typed(self) -> Option<(&'a str, Self)> {
        match self.0 {
            Parameter::Typed { keyword, parameter } => Some((keyword, Self(parameter.as_ref()))),
            _ => None,
        }
    }

    /// Read a real or exactly representable integer value.
    #[must_use = "The returned source value carries the requested information."]
    pub fn number(self) -> Option<f64> { number(self.0) }

    /// Check whether the parameter is explicitly omitted.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn is_not_provided(self) -> bool { matches!(self.0, Parameter::NotProvided) }
}

/// Read-only view of a STEP parameter list.
#[derive(Clone, Copy)]
pub struct StepList<'a>(&'a [Parameter]);

impl<'a> StepList<'a> {
    /// Return the number of list elements.
    #[must_use = "The returned source value carries the requested information."]
    pub const fn len(self) -> usize { self.0.len() }

    /// Whether this parameter list has no elements.
    #[must_use = "Inspect the list emptiness result."]
    pub const fn is_empty(self) -> bool { self.0.is_empty() }

    /// Read the indexed list element.
    #[must_use = "The returned source value carries the requested information."]
    pub fn get(self, index: usize) -> Option<StepValue<'a>> { self.0.get(index).map(StepValue) }

    /// Iterate the source records in their original order.
    #[must_use = "The returned source value carries the requested information."]
    pub fn iter(self) -> impl Iterator<Item = StepValue<'a>> { self.0.iter().map(StepValue) }
}

fn entity_records(entity: &EntityInstance) -> &[Record] {
    match entity {
        EntityInstance::Simple { record, .. } => std::slice::from_ref(record),
        EntityInstance::Complex { subsuper, .. } => &subsuper.0,
    }
}

fn entity_records_mut(entity: &mut EntityInstance) -> &mut [Record] {
    match entity {
        EntityInstance::Simple { record, .. } => std::slice::from_mut(record),
        EntityInstance::Complex { subsuper, .. } => &mut subsuper.0,
    }
}

// A depth-first traversal shared by borrowed and mutable parameters. Flat
// records need no worklist allocation; only suspended sibling iterators do.
fn walk_parameters<I: ExactSizeIterator>(
    mut current: I,
    mut descend: impl FnMut(I::Item) -> Option<I>,
) {
    let mut pending = Vec::new();
    loop {
        if let Some(parameter) = current.next() {
            if let Some(children) = descend(parameter) {
                if current.len() != 0 {
                    pending.push(current);
                }
                current = children;
            }
        } else if let Some(parent) = pending.pop() {
            current = parent;
        } else {
            break;
        }
    }
}

fn visit_parameter_refs(parameter: &Parameter, visit: &mut impl FnMut(u64)) {
    walk_parameters(
        std::slice::from_ref(parameter).iter(),
        |value| match value {
            Parameter::List(values) => Some(values.iter()),
            Parameter::Typed { parameter, .. } => {
                Some(std::slice::from_ref(parameter.as_ref()).iter())
            }
            _ => {
                if let Some(id) = entity_ref_value(value) {
                    visit(id);
                }
                None
            }
        },
    );
}

/// Visit local entity references in authored order, including repeated
/// references in lists, typed parameters and complex record components.
pub fn visit_entity_refs(entity: &EntityInstance, visit: &mut impl FnMut(u64)) {
    for record in entity_records(entity) {
        visit_parameter_refs(&record.parameter, visit);
    }
}

/// Replace each local entity reference once according to the supplied mapping.
/// Non-entity references, unmapped IDs and record order are preserved.
pub fn rewrite_entity_refs<S: std::hash::BuildHasher>(
    entity: &mut EntityInstance,
    aliases: &HashMap<u64, u64, S>,
) {
    for record in entity_records_mut(entity) {
        walk_parameters(
            std::slice::from_mut(&mut record.parameter).iter_mut(),
            |value| match value {
                Parameter::List(values) => Some(values.iter_mut()),
                Parameter::Typed { parameter, .. } => {
                    Some(std::slice::from_mut(parameter.as_mut()).iter_mut())
                }
                Parameter::Ref(Name::Entity(id)) => {
                    if let Some(&replacement) = aliases.get(id) {
                        *id = replacement;
                    }
                    None
                }
                _ => None,
            },
        );
    }
}

/// Set an entity's own ID without rewriting its references.
pub const fn set_entity_id(entity: &mut EntityInstance, new_id: u64) {
    match entity {
        EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => *id = new_id,
    }
}

/// Borrow a mutable simple record without flattening complex entities.
#[must_use = "Use the mutable record to edit a simple entity."]
pub const fn simple_record_mut(entity: &mut EntityInstance) -> Option<&mut Record> {
    match entity {
        EntityInstance::Simple { record, .. } => Some(record),
        EntityInstance::Complex { .. } => None,
    }
}

/// Read a real or exactly representable integer without implicit coercion.
#[must_use = "Inspect the numeric parameter result."]
pub fn number(parameter: &Parameter) -> Option<f64> {
    match parameter {
        Parameter::Real(value) => Some(*value),
        Parameter::Integer(value) => monstertruck_core::scalar::exact_i64_to_f64(*value),
        _ => None,
    }
}

/// Index the original records by entity ID, retaining the last duplicate record.
#[must_use = "The returned source value carries the requested information."]
pub fn build_index(entities: &[EntityInstance]) -> HashMap<u64, usize> {
    entities
        .iter()
        .enumerate()
        .map(|(index, entity)| (entity_id(entity), index))
        .collect()
}

fn indexed_entry<'a>(
    id: u64,
    entities: &'a [EntityInstance],
    index: &HashMap<u64, usize, impl std::hash::BuildHasher>,
) -> Option<(usize, &'a EntityInstance)> {
    let ordinal = *index.get(&id)?;
    let entity = entities.get(ordinal)?;
    (entity_id(entity) == id).then_some((ordinal, entity))
}

/// Resolve an authored ID only when the index names the correct existing entity.
#[must_use = "A missing or stale entity must not be used as source evidence."]
pub fn indexed_entity<'a>(
    id: u64,
    entities: &'a [EntityInstance],
    index: &HashMap<u64, usize, impl std::hash::BuildHasher>,
) -> Option<&'a EntityInstance> {
    indexed_entry(id, entities, index).map(|(_, entity)| entity)
}

/// Resolve the checked ordinal of an authored entity for an in-place edit.
#[must_use = "Use only a validated source ordinal."]
pub fn indexed_entity_ordinal(
    id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize, impl std::hash::BuildHasher>,
) -> Option<usize> {
    indexed_entry(id, entities, index).map(|(ordinal, _)| ordinal)
}

/// Resolve an authored entity for mutation, rejecting missing or stale indices.
#[must_use = "Use the checked mutable source entity."]
pub fn indexed_entity_mut<'a>(
    id: u64,
    entities: &'a mut [EntityInstance],
    index: &HashMap<u64, usize, impl std::hash::BuildHasher>,
) -> Option<&'a mut EntityInstance> {
    let ordinal = indexed_entity_ordinal(id, entities, index)?;
    entities.get_mut(ordinal)
}

/// Return a simple entity record without flattening complex entities.
#[must_use = "The returned source value carries the requested information."]
pub const fn simple_record(entity: &EntityInstance) -> Option<&Record> {
    match entity {
        EntityInstance::Simple { record, .. } => Some(record),
        EntityInstance::Complex { .. } => None,
    }
}

/// Return the authored entity ID.
#[must_use = "The returned source value carries the requested information."]
pub const fn entity_id(entity: &EntityInstance) -> u64 {
    match entity {
        EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => *id,
    }
}

/// Read the ID of an entity reference.
#[must_use = "The returned source value carries the requested information."]
pub const fn entity_ref_value(parameter: &Parameter) -> Option<u64> {
    match parameter {
        Parameter::Ref(step_p21::ast::Name::Entity(id)) => Some(*id),
        _ => None,
    }
}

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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indexed_source_access_rejects_stale_out_of_bounds_and_missing_ids() -> anyhow::Result<()> {
        let mut entities = [
            "#10=FIRST(#11);".parse::<EntityInstance>()?,
            "#11=SECOND(#10);".parse::<EntityInstance>()?,
        ];
        let index = HashMap::from([(10, 1), (11, 99), (12, 0)]);
        for id in [10, 11, 12, 13] {
            assert!(indexed_entity(id, &entities, &index).is_none());
            assert!(StepSection::new(0, &entities, &index).entity(id).is_none());
            assert!(StepSectionView::new(&entities, &index).entity(id).is_none());
            assert!(indexed_entity_mut(id, &mut entities, &index).is_none());
        }
        let index = build_index(&entities);
        let source = indexed_entity_mut(10, &mut entities, &index)
            .ok_or_else(|| anyhow::anyhow!("valid entity not found"))?;
        set_entity_id(source, 20);
        assert!(indexed_entity(10, &entities, &index).is_none());
        let index = build_index(&entities);
        assert_eq!(indexed_entity_ordinal(20, &entities, &index), Some(0));
        assert_eq!(
            indexed_entity(11, &entities, &index).map(entity_id),
            Some(11)
        );
        Ok(())
    }

    #[test]
    fn reference_rewrite_preserves_order_multiplicity_and_other_parameter_kinds()
    -> anyhow::Result<()> {
        let mut entity: EntityInstance =
            "#10=(FIRST(#1,(#2,TYPE_NAME(#1),@1),#3)SECOND((#2),#4));".parse()?;
        let mut before = Vec::new();
        visit_entity_refs(&entity, &mut |id| before.push(id));
        assert_eq!(before, [1, 2, 1, 3, 2, 4]);

        rewrite_entity_refs(&mut entity, &HashMap::from([(1, 2), (2, 5), (4, 6)]));
        set_entity_id(&mut entity, 20);
        let expected: EntityInstance =
            "#20=(FIRST(#2,(#5,TYPE_NAME(#2),@1),#3)SECOND((#5),#6));".parse()?;
        assert_eq!(entity, expected);

        let entities = [entity];
        let index = build_index(&entities);
        let section = StepSection::new(0, &entities, &index);
        let located = section
            .entity(20)
            .ok_or_else(|| anyhow::anyhow!("missing rewritten entity"))?;
        let mut after = Vec::new();
        for record in located.records() {
            record.visit_entity_refs(|id| after.push(id));
        }
        assert_eq!(after, [2, 5, 2, 3, 5, 6]);
        Ok(())
    }

    #[test]
    fn reference_traversal_handles_nested_sibling_lists() {
        let mut value = Parameter::Ref(Name::Entity(1));
        for _ in 0..1024 {
            value = Parameter::List(vec![value, Parameter::Ref(Name::Entity(2))]);
        }
        let mut entity = EntityInstance::Simple {
            id: 8,
            record: Record {
                name: "TEST".to_owned(),
                parameter: value,
            },
        };
        rewrite_entity_refs(&mut entity, &HashMap::from([(1, 7), (2, 9)]));
        let mut visited = Vec::new();
        visit_entity_refs(&entity, &mut |id| visited.push(id));
        assert_eq!(visited.first(), Some(&7));
        assert_eq!(visited.len(), 1025);
        assert!(visited[1..].iter().all(|&id| id == 9));
    }

    #[test]
    fn hides_parser_ast_behind_source_stable_views() -> anyhow::Result<()> {
        let exchange = step_p21::parser::parse(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('x'),'1');\nFILE_NAME('a','b',(''),(''),'x','y','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n#10=(NAMED_UNIT(#1)LENGTH_UNIT()SI_UNIT(.MILLI.,.METRE.));\nENDSEC;\nEND-ISO-10303-21;\n",
        )?;
        let section = exchange
            .data
            .first()
            .ok_or_else(|| anyhow::anyhow!("missing DATA section"))?;
        let index = build_index(&section.entities);
        let document = StepSection::new(3, &section.entities, &index);
        let entity = document
            .entity(10)
            .ok_or_else(|| anyhow::anyhow!("missing entity #10"))?;

        assert_eq!(
            entity.source(),
            SourceEntity {
                data_section: 3,
                ordinal: 0,
                id: 10,
            }
        );
        let si = entity
            .record_named("SI_UNIT")
            .ok_or_else(|| anyhow::anyhow!("missing SI_UNIT record"))?;
        let params = si
            .value()
            .list()
            .ok_or_else(|| anyhow::anyhow!("SI_UNIT parameters are not a list"))?;
        assert_eq!(params.len(), 2);
        assert_eq!(
            params.get(0).and_then(StepValue::enumeration),
            Some("MILLI")
        );
        assert_eq!(
            params.get(1).and_then(StepValue::enumeration),
            Some("METRE")
        );
        Ok(())
    }
}
