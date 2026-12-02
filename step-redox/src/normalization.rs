use crate::step_graph::visit_entity_refs;
use crate::step_identity::{
    IndexBucket, hash_parameter_with_alias, parameters_equivalent_with_alias, resolve_alias,
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::hash::{Hash, Hasher};
use step_p21::ast::{EntityInstance, Name, Parameter, Record};

#[derive(Default)]
pub struct ConsolidateStats {
    pub(super) total: usize,
    pub(super) by_type: BTreeMap<String, usize>,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum PresentationKind {
    Geometry,
    Layer,
}

impl PresentationKind {
    fn from_name(name: &str) -> Option<Self> {
        match name {
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION" => Some(Self::Geometry),
            "PRESENTATION_LAYER_ASSIGNMENT" => Some(Self::Layer),
            _ => None,
        }
    }

    const fn name(self) -> &'static str {
        match self {
            Self::Geometry => "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
            Self::Layer => "PRESENTATION_LAYER_ASSIGNMENT",
        }
    }

    const fn item_slot(self) -> usize {
        match self {
            Self::Geometry => 1,
            Self::Layer => 2,
        }
    }

    const fn key_slots(self) -> [usize; 2] {
        match self {
            Self::Geometry => [0, 2],
            Self::Layer => [0, 1],
        }
    }
}

struct PresentationRoot<'a> {
    kind: PresentationKind,
    keys: [&'a Parameter; 2],
}

impl<'a> PresentationRoot<'a> {
    fn read(entity: &'a EntityInstance) -> Option<Self> {
        let EntityInstance::Simple { record, .. } = entity else {
            return None;
        };
        let kind = PresentationKind::from_name(&record.name)?;
        let Parameter::List(params) = &record.parameter else {
            return None;
        };
        if params.len() != 3 || !matches!(&params[kind.item_slot()], Parameter::List(_)) {
            return None;
        }
        let keys = kind.key_slots().map(|slot| &params[slot]);
        Some(Self { kind, keys })
    }

    fn key_hash(&self) -> u64 {
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        self.kind.hash(&mut hasher);
        for key in self.keys {
            crate::step_identity::hash_parameter(key, &mut hasher);
        }
        hasher.finish()
    }

    fn equivalent(&self, other: &Self) -> bool {
        self.kind == other.kind
            && self
                .keys
                .iter()
                .zip(other.keys)
                .all(|(left, right)| crate::step_identity::parameters_equivalent(left, right))
    }
}

struct PresentationMerge {
    into: usize,
    from: usize,
    kind: PresentationKind,
}

fn plan_presentation_merges(entities: &[EntityInstance]) -> Vec<PresentationMerge> {
    // Only track references to potential presentation roots. No geometry
    // reference-count table is needed just to decide whether roots are live.
    let mut roots = entities
        .iter()
        .filter_map(|entity| PresentationRoot::read(entity).map(|_| entity_id(entity)))
        .collect::<HashSet<_>>();
    if roots.is_empty() {
        return Vec::new();
    }
    for entity in entities {
        visit_entity_refs(entity, &mut |id| {
            roots.remove(&id);
        });
    }
    let mut groups = HashMap::<u64, IndexBucket>::new();
    let mut merges = Vec::new();
    for (index, entity) in entities.iter().enumerate() {
        if !roots.contains(&entity_id(entity)) {
            continue;
        }
        let Some(root) = PresentationRoot::read(entity) else {
            continue;
        };
        let key = root.key_hash();
        let matching = groups.get(&key).and_then(|candidates| {
            candidates.find(|candidate| {
                PresentationRoot::read(&entities[candidate])
                    .is_some_and(|other| root.equivalent(&other))
            })
        });
        if let Some(into) = matching {
            merges.push(PresentationMerge {
                into,
                from: index,
                kind: root.kind,
            });
        } else {
            match groups.entry(key) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(IndexBucket::one(index));
                }
                std::collections::hash_map::Entry::Occupied(mut entry) => {
                    entry.get_mut().push(index);
                }
            }
        }
    }
    merges
}

fn presentation_items_mut(
    entity: &mut EntityInstance,
    kind: PresentationKind,
) -> Option<&mut Vec<Parameter>> {
    let EntityInstance::Simple { record, .. } = entity else {
        return None;
    };
    if record.name != kind.name() {
        return None;
    }
    let Parameter::List(params) = &mut record.parameter else {
        return None;
    };
    let Parameter::List(items) = params.get_mut(kind.item_slot())? else {
        return None;
    };
    Some(items)
}

impl PresentationMerge {
    fn apply(&self, entities: &mut [EntityInstance]) -> bool {
        // The representative is the first matching source record. This
        // provides disjoint mutable access and preserves source item order.
        if self.into >= self.from || self.from >= entities.len() {
            return false;
        }
        let (before, after) = entities.split_at_mut(self.from);
        let Some(target) = presentation_items_mut(&mut before[self.into], self.kind) else {
            return false;
        };
        let Some(source) = presentation_items_mut(&mut after[0], self.kind) else {
            return false;
        };
        target.append(source);
        true
    }
}

pub fn consolidate_presentation(entities: &mut Vec<EntityInstance>) -> ConsolidateStats {
    let merges = plan_presentation_merges(entities);
    let mut stats = ConsolidateStats::default();
    if merges.is_empty() {
        return stats;
    }
    let mut remove = vec![false; entities.len()];
    for merge in merges {
        if merge.apply(entities) {
            remove[merge.from] = true;
            stats.total += 1;
            *stats
                .by_type
                .entry(merge.kind.name().to_string())
                .or_insert(0) += 1;
        }
    }
    let mut positions = remove.into_iter();
    entities.retain(|_| !positions.next().unwrap_or(false));
    stats
}

#[derive(Default)]
pub struct InternStats {
    pub(super) total: usize,
    pub(super) by_type: BTreeMap<String, usize>,
}

pub fn intern_section(entities: &mut Vec<EntityInstance>) -> InternStats {
    let internable = internable_entities(entities);
    let alias = acyclic_aliases(entities, &internable)
        .unwrap_or_else(|| cyclic_aliases(entities, &internable));
    let mut stats = InternStats::default();
    if alias.is_empty() {
        return stats;
    }
    entities.retain_mut(|entity| {
        if alias.contains_key(&entity_id(entity)) {
            stats.total += 1;
            *stats.by_type.entry(entity_type_label(entity)).or_insert(0) += 1;
            false
        } else {
            rewrite_entity_refs(entity, &alias);
            true
        }
    });
    stats
}

/// Hash-cons a value DAG from its leaves upward. Each reference to an
/// eligible value is canonical before its parent is hashed. References to
/// topology and all other identity entities remain opaque IDs.
///
/// Level order makes the representative the earliest source entity at
/// each structural depth. Equal acyclic values have equal depth. The
/// reverse adjacency uses flat links, avoiding one heap allocation per
/// referenced value. Cyclic value graphs are handled separately.
fn acyclic_aliases(entities: &[EntityInstance], internable: &[bool]) -> Option<HashMap<u64, u64>> {
    let indices = entities
        .iter()
        .enumerate()
        .filter(|(i, _)| internable[*i])
        .map(|(i, e)| (entity_id(e), i))
        .collect::<HashMap<_, _>>();
    let mut remaining = vec![0usize; entities.len()];
    let mut heads = vec![usize::MAX; entities.len()];
    let mut links = Vec::<(usize, usize)>::new();
    let mut level = Vec::new();
    for (index, entity) in entities.iter().enumerate() {
        if !internable[index] {
            continue;
        }
        visit_entity_refs(entity, &mut |id| {
            if let Some(&child) = indices.get(&id) {
                links.push((index, heads[child]));
                heads[child] = links.len() - 1;
                remaining[index] += 1;
            }
        });
        if remaining[index] == 0 {
            level.push(index);
        }
    }
    let mut alias = HashMap::new();
    let mut seen = HashMap::<u64, IndexBucket>::new();
    let mut next = Vec::new();
    let mut processed = 0usize;
    while !level.is_empty() {
        seen.clear();
        for &index in &level {
            let entity = &entities[index];
            let hash = entity_structural_hash(entity, &alias);
            match seen.entry(hash) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(IndexBucket::one(index));
                }
                std::collections::hash_map::Entry::Occupied(mut entry) => {
                    if let Some(canonical) = entry
                        .get()
                        .find(|i| entities_equivalent(entity, &entities[i], &alias))
                    {
                        alias.insert(entity_id(entity), entity_id(&entities[canonical]));
                    } else {
                        entry.get_mut().push(index);
                    }
                }
            }
            processed += 1;
            let mut link = heads[index];
            while let Some(&(parent, tail)) = links.get(link) {
                remaining[parent] -= 1;
                if remaining[parent] == 0 {
                    next.push(parent);
                }
                link = tail;
            }
        }
        next.sort_unstable();
        level.clear();
        std::mem::swap(&mut level, &mut next);
    }
    (processed == indices.len()).then_some(alias)
}

/// Cyclic value references cannot be evaluated leaf-first. Preserve the
/// conservative direct-reference fixed-point semantics for those graphs.
fn cyclic_aliases(entities: &[EntityInstance], internable: &[bool]) -> HashMap<u64, u64> {
    // Store redirects only. An identity map for a million-entity STEP file is
    // a surprisingly expensive way of spelling "most things survive".
    let mut alias: HashMap<u64, u64> = HashMap::new();

    // Cache structural hashes and invalidate only internable parents whose direct
    // STEP references acquire a new canonical alias. The old implementation
    // rebuilt every internable key on every fixed-point round even though a key
    // can change only when one of its referenced IDs changes.
    let mut parents_by_ref = HashMap::<u64, Vec<usize>>::new();
    for (index, entity) in entities.iter().enumerate() {
        if !internable[index] {
            continue;
        }
        visit_entity_refs(entity, &mut |child| {
            parents_by_ref.entry(child).or_default().push(index);
        });
    }
    for parents in parents_by_ref.values_mut() {
        parents.sort_unstable();
        parents.dedup();
    }

    let mut hashes = entities
        .iter()
        .zip(internable)
        .map(|(entity, &enabled)| enabled.then(|| entity_structural_hash(entity, &alias)))
        .collect::<Vec<_>>();
    let mut dirty = Vec::<usize>::new();
    let mut dirty_flags = vec![false; entities.len()];

    // Value DAGs in the EasyEDA/SolidWorks corpus settle in a handful of
    // rounds (units -> uncertainty/context, colour -> style chains, geometry
    // primitives -> placements/surfaces). Keep the defensive hard cap, but do
    // expensive key construction only for nodes affected by the prior round.
    for _ in 0..16 {
        for index in std::mem::take(&mut dirty) {
            dirty_flags[index] = false;
            let id = entity_id(&entities[index]);
            if internable[index] && !alias.contains_key(&id) {
                hashes[index] = Some(entity_structural_hash(&entities[index], &alias));
            }
        }

        let mut seen = HashMap::<u64, IndexBucket>::new();
        let mut pending = Vec::<(u64, u64)>::new();
        for (index, entity) in entities.iter().enumerate() {
            if !internable[index] {
                continue;
            }
            let id = entity_id(entity);
            if alias.contains_key(&id) {
                continue;
            }
            let hash = hashes[index].unwrap_or_else(|| entity_structural_hash(entity, &alias));
            match seen.entry(hash) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(IndexBucket::one(index));
                }
                std::collections::hash_map::Entry::Occupied(mut entry) => {
                    if let Some(canonical_index) = entry.get().find(|candidate_index| {
                        entities_equivalent(entity, &entities[candidate_index], &alias)
                    }) {
                        let canonical =
                            resolve_alias(&alias, entity_id(&entities[canonical_index]));
                        if canonical != id {
                            pending.push((id, canonical));
                        }
                    } else {
                        entry.get_mut().push(index);
                    }
                }
            }
        }

        if pending.is_empty() {
            break;
        }

        let mut changed_aliases = Vec::with_capacity(pending.len());
        for (id, canonical) in pending {
            alias.insert(id, canonical);
            changed_aliases.push(id);
        }
        changed_aliases.extend(compress_aliases(&mut alias));
        changed_aliases.sort_unstable();
        changed_aliases.dedup();

        for id in changed_aliases {
            for &parent_index in parents_by_ref.get(&id).into_iter().flatten() {
                let parent_id = entity_id(&entities[parent_index]);
                if internable[parent_index]
                    && !alias.contains_key(&parent_id)
                    && !dirty_flags[parent_index]
                {
                    dirty_flags[parent_index] = true;
                    dirty.push(parent_index);
                }
            }
        }

        // If no surviving internable node references any newly aliased ID, all
        // cached keys are still current and another grouping round is redundant.
        if dirty.is_empty() {
            break;
        }
    }
    let _ = compress_aliases(&mut alias);

    alias
}

fn compress_aliases(alias: &mut HashMap<u64, u64>) -> Vec<u64> {
    let keys = alias.keys().copied().collect::<Vec<_>>();
    let mut changed = Vec::new();
    for id in keys {
        let old = alias[&id];
        let root = resolve_alias(alias, id);
        if root != old {
            alias.insert(id, root);
            changed.push(id);
        }
    }
    changed
}

fn entity_structural_hash(entity: &EntityInstance, alias: &HashMap<u64, u64>) -> u64 {
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    match entity {
        EntityInstance::Simple { record, .. } => {
            0u8.hash(&mut hasher);
            hash_record(record, alias, &mut hasher);
        }
        EntityInstance::Complex { subsuper, .. } => {
            1u8.hash(&mut hasher);
            subsuper.0.len().hash(&mut hasher);
            for record in &subsuper.0 {
                hash_record(record, alias, &mut hasher);
            }
        }
    }
    hasher.finish()
}

fn hash_record(record: &Record, alias: &HashMap<u64, u64>, hasher: &mut impl Hasher) {
    record.name.hash(hasher);
    hash_parameter_with_alias(&record.parameter, alias, hasher);
}

fn entities_equivalent(
    left: &EntityInstance,
    right: &EntityInstance,
    alias: &HashMap<u64, u64>,
) -> bool {
    match (left, right) {
        (
            EntityInstance::Simple { record: left, .. },
            EntityInstance::Simple { record: right, .. },
        ) => records_equivalent(left, right, alias),
        (
            EntityInstance::Complex { subsuper: left, .. },
            EntityInstance::Complex {
                subsuper: right, ..
            },
        ) => {
            left.0.len() == right.0.len()
                && left
                    .0
                    .iter()
                    .zip(&right.0)
                    .all(|(left, right)| records_equivalent(left, right, alias))
        }
        _ => false,
    }
}

fn records_equivalent(left: &Record, right: &Record, alias: &HashMap<u64, u64>) -> bool {
    left.name == right.name
        && parameters_equivalent_with_alias(&left.parameter, &right.parameter, alias)
}

pub fn dense_renumber(entities: &mut [EntityInstance]) {
    let id_map: HashMap<u64, u64> = entities
        .iter()
        .enumerate()
        .map(|(idx, e)| (entity_id(e), idx as u64 + 1))
        .collect();

    for entity in entities.iter_mut() {
        let old = entity_id(entity);
        let new = id_map[&old];
        set_entity_id(entity, new);
        rewrite_entity_refs(entity, &id_map);
    }
}

const fn entity_id(entity: &EntityInstance) -> u64 {
    match entity {
        EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => *id,
    }
}

const fn set_entity_id(entity: &mut EntityInstance, new_id: u64) {
    match entity {
        EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => *id = new_id,
    }
}

fn entity_type_label(entity: &EntityInstance) -> String {
    match entity {
        EntityInstance::Simple { record, .. } => record.name.clone(),
        EntityInstance::Complex { subsuper, .. } => subsuper
            .0
            .iter()
            .map(|r| r.name.as_str())
            .collect::<Vec<_>>()
            .join("+"),
    }
}

fn rewrite_entity_refs(entity: &mut EntityInstance, map: &HashMap<u64, u64>) {
    match entity {
        EntityInstance::Simple { record, .. } => rewrite_param_refs(&mut record.parameter, map),
        EntityInstance::Complex { subsuper, .. } => {
            for record in &mut subsuper.0 {
                rewrite_param_refs(&mut record.parameter, map);
            }
        }
    }
}

fn rewrite_param_refs(param: &mut Parameter, map: &HashMap<u64, u64>) {
    match param {
        Parameter::Ref(Name::Entity(id)) => {
            if let Some(&new) = map.get(id) {
                *id = new;
            }
        }
        Parameter::List(items) => {
            for item in items {
                rewrite_param_refs(item, map);
            }
        }
        Parameter::Typed { parameter, .. } => rewrite_param_refs(parameter, map),
        _ => {}
    }
}

fn internable_entities(entities: &[EntityInstance]) -> Vec<bool> {
    // A definitional representation is a geometry value when it is used
    // solely as the parameter-space curve of a PCURVE. Other uses may give
    // the representation an independent identity (e.g. relationships).
    let mut curve_definitions = HashSet::new();
    let mut other_references = HashSet::new();
    let has_definitions = entities.iter().any(|entity| {
        matches!(entity, EntityInstance::Simple { record, .. }
            if record.name == "DEFINITIONAL_REPRESENTATION")
    });
    if has_definitions {
        let definitions = entities
            .iter()
            .filter_map(|entity| match entity {
                EntityInstance::Simple { id, record }
                    if record.name == "DEFINITIONAL_REPRESENTATION" =>
                {
                    Some(*id)
                }
                _ => None,
            })
            .collect::<HashSet<_>>();
        for entity in entities {
            let curve_definition = match entity {
                EntityInstance::Simple { record, .. } if record.name == "PCURVE" => {
                    match &record.parameter {
                        Parameter::List(params) if params.len() == 3 => {
                            match (&params[0], &params[1], &params[2]) {
                                (
                                    Parameter::String(_),
                                    Parameter::Ref(Name::Entity(support)),
                                    Parameter::Ref(Name::Entity(id)),
                                ) if support != id => Some(*id),
                                _ => None,
                            }
                        }
                        _ => None,
                    }
                }
                _ => None,
            };
            if let Some(id) = curve_definition {
                curve_definitions.insert(id);
            }
            visit_entity_refs(entity, &mut |id| {
                if definitions.contains(&id) && Some(id) != curve_definition {
                    other_references.insert(id);
                }
            });
        }
    }
    entities
        .iter()
        .map(|entity| {
            if matches!(entity, EntityInstance::Simple { record, .. }
            if record.name == "DEFINITIONAL_REPRESENTATION")
            {
                let id = entity_id(entity);
                curve_definitions.contains(&id) && !other_references.contains(&id)
            } else {
                is_internable(entity)
            }
        })
        .collect()
}

fn is_internable(entity: &EntityInstance) -> bool {
    match entity {
        EntityInstance::Simple { record, .. } => internable_record(&record.name),
        EntityInstance::Complex { subsuper, .. } => {
            // External mapping exposes the inherited abstract geometry
            // records of rational B-splines. Accept these only together with
            // a concrete allowlisted geometry type; never intern arbitrary
            // representation items or an unknown/topological subtype.
            let records = &subsuper.0;
            let spline = records.iter().any(|record| {
                matches!(
                    record.name.as_str(),
                    "B_SPLINE_CURVE"
                        | "B_SPLINE_CURVE_WITH_KNOTS"
                        | "RATIONAL_B_SPLINE_CURVE"
                        | "B_SPLINE_SURFACE"
                        | "B_SPLINE_SURFACE_WITH_KNOTS"
                        | "RATIONAL_B_SPLINE_SURFACE"
                )
            });
            !records.is_empty()
                && records.iter().all(|record| {
                    internable_record(&record.name)
                        || (spline
                            && matches!(
                                record.name.as_str(),
                                "BOUNDED_CURVE"
                                    | "CURVE"
                                    | "BOUNDED_SURFACE"
                                    | "SURFACE"
                                    | "GEOMETRIC_REPRESENTATION_ITEM"
                                    | "REPRESENTATION_ITEM"
                            ))
                })
        }
    }
}

// Deliberately excludes topological identity objects: VERTEX_POINT, EDGE_CURVE,
// ORIENTED_EDGE, EDGE_LOOP, FACE_*, ADVANCED_FACE, shells, and solids.
//
// Sharing these value/geometry-support objects does not merge topology. It only
// makes multiple topological objects point at the same equal geometry/style/unit
// value, which is the redundancy SolidWorks explodes in these EasyEDA files.
fn internable_record(name: &str) -> bool {
    matches!(
        name,
        // Geometry values / support geometry
        "CARTESIAN_POINT"
            | "DIRECTION"
            | "VECTOR"
            | "AXIS1_PLACEMENT"
            | "AXIS2_PLACEMENT_2D"
            | "AXIS2_PLACEMENT_3D"
            | "LINE"
            | "CIRCLE"
            | "ELLIPSE"
            | "PLANE"
            | "CYLINDRICAL_SURFACE"
            | "CONICAL_SURFACE"
            | "SPHERICAL_SURFACE"
            | "TOROIDAL_SURFACE"
            | "SURFACE_OF_LINEAR_EXTRUSION"
            | "SURFACE_OF_REVOLUTION"
            | "B_SPLINE_CURVE"
            | "B_SPLINE_CURVE_WITH_KNOTS"
            | "RATIONAL_B_SPLINE_CURVE"
            | "B_SPLINE_SURFACE"
            | "B_SPLINE_SURFACE_WITH_KNOTS"
            | "RATIONAL_B_SPLINE_SURFACE"
            | "PCURVE"
            // Presentation/style values
            | "COLOUR_RGB"
            | "DRAUGHTING_PRE_DEFINED_COLOUR"
            | "DRAUGHTING_PRE_DEFINED_CURVE_FONT"
            | "CURVE_STYLE"
            | "POINT_STYLE"
            | "FILL_AREA_STYLE_COLOUR"
            | "FILL_AREA_STYLE"
            | "SURFACE_STYLE_FILL_AREA"
            | "SURFACE_SIDE_STYLE"
            | "SURFACE_STYLE_USAGE"
            | "PRESENTATION_STYLE_ASSIGNMENT"
            // Units / contexts / uncertainty values
            | "NAMED_UNIT"
            | "SI_UNIT"
            | "LENGTH_UNIT"
            | "PLANE_ANGLE_UNIT"
            | "SOLID_ANGLE_UNIT"
            | "CONVERSION_BASED_UNIT"
            | "MEASURE_WITH_UNIT"
            | "UNCERTAINTY_MEASURE_WITH_UNIT"
            | "REPRESENTATION_CONTEXT"
            | "GEOMETRIC_REPRESENTATION_CONTEXT"
            | "PARAMETRIC_REPRESENTATION_CONTEXT"
            | "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"
            | "GLOBAL_UNIT_ASSIGNED_CONTEXT"
    )
}

const PLACEHOLDER_NAME_TYPES: &[&str] = &[
    "ADVANCED_FACE",
    "AXIS2_PLACEMENT_3D",
    "B_SPLINE_CURVE_WITH_KNOTS",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "CARTESIAN_POINT",
    "CIRCLE",
    "CLOSED_SHELL",
    "CONICAL_SURFACE",
    "CYLINDRICAL_SURFACE",
    "DIRECTION",
    "EDGE_CURVE",
    "EDGE_LOOP",
    "FACE_BOUND",
    "FACE_OUTER_BOUND",
    "LINE",
    "MANIFOLD_SOLID_BREP",
    "ORIENTED_EDGE",
    "PLANE",
    "SPHERICAL_SURFACE",
    "STYLED_ITEM",
    "TOROIDAL_SURFACE",
    "VECTOR",
    "VERTEX_POINT",
];

pub fn minify_placeholder_names(entities: &mut [EntityInstance]) -> usize {
    let mut changed = 0usize;
    for entity in entities {
        match entity {
            EntityInstance::Simple { record, .. } => {
                changed += minify_placeholder_record_name(record);
            }
            EntityInstance::Complex { subsuper, .. } => {
                for record in &mut subsuper.0 {
                    changed += minify_placeholder_record_name(record);
                }
            }
        }
    }
    changed
}

fn minify_placeholder_record_name(record: &mut Record) -> usize {
    if !PLACEHOLDER_NAME_TYPES.contains(&record.name.as_str()) {
        return 0;
    }
    let Parameter::List(params) = &mut record.parameter else {
        return 0;
    };
    let Some(Parameter::String(name)) = params.first_mut() else {
        return 0;
    };
    if name != "NONE" {
        return 0;
    }
    name.clear();
    1
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layer(id: u64, name: &str, description: &str, item: u64) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "PRESENTATION_LAYER_ASSIGNMENT".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(name.to_string()),
                    Parameter::String(description.to_string()),
                    Parameter::List(vec![Parameter::Ref(Name::Entity(item))]),
                ]),
            },
        }
    }

    fn direction_value(id: u64, parameter: Parameter) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "DIRECTION".into(),
                parameter,
            },
        }
    }

    #[test]
    fn acyclic_interning_has_no_fixed_point_depth_limit() {
        let mut entities = Vec::new();
        // Reverse dependency order and repeated child references. Distinct
        // leaves must never merge merely because their parents have the
        // same parameter shape.
        for i in (1..=40_u64).rev() {
            for offset in [0, 100] {
                let parameter = if i == 1 {
                    Parameter::Integer(17)
                } else {
                    let child = Parameter::Ref(Name::Entity(i - 1 + offset));
                    Parameter::List(vec![child.clone(), child])
                };
                entities.push(direction_value(i + offset, parameter));
            }
        }
        entities.push(direction_value(201, Parameter::Integer(18)));
        let stats = intern_section(&mut entities);
        assert_eq!(stats.total, 40);
        assert_eq!(entities.len(), 41);
        assert_eq!(intern_section(&mut entities).total, 0);
    }

    #[test]
    fn cyclic_value_graph_uses_direct_reference_equivalence() {
        let mut entities = vec![
            direction_value(1, Parameter::Ref(Name::Entity(2))),
            direction_value(2, Parameter::Ref(Name::Entity(1))),
            direction_value(3, Parameter::Ref(Name::Entity(1))),
        ];
        let allowed = internable_entities(&entities);
        assert!(acyclic_aliases(&entities, &allowed).is_none());
        assert_eq!(intern_section(&mut entities).total, 1);
        assert_eq!(entities.len(), 2);
        assert_eq!(intern_section(&mut entities).total, 0);
    }

    #[test]
    fn presentation_consolidation_merges_structurally_equal_roots() {
        let mut entities = vec![
            layer(10, "top", "copper", 100),
            layer(20, "top", "copper", 200),
        ];
        let stats = consolidate_presentation(&mut entities);
        assert_eq!(stats.total, 1);
        assert_eq!(entities.len(), 1);
        let EntityInstance::Simple { record, .. } = &entities[0] else {
            unreachable!();
        };
        let Parameter::List(params) = &record.parameter else {
            unreachable!();
        };
        let Parameter::List(items) = &params[2] else {
            unreachable!();
        };
        assert_eq!(items.len(), 2);
    }

    #[test]
    fn presentation_consolidation_preserves_referenced_roots_and_source_order() {
        let mut entities = vec![
            layer(10, "top", "copper", 100),
            layer(20, "top", "copper", 200),
            layer(30, "top", "copper", 300),
            layer(40, "top", "copper", 400),
            direction_value(50, Parameter::Ref(Name::Entity(20))),
        ];
        let stats = consolidate_presentation(&mut entities);
        assert_eq!(stats.total, 2);
        assert_eq!(
            entities.iter().map(entity_id).collect::<Vec<_>>(),
            vec![10, 20, 50]
        );
        let index = crate::step_graph::build_index(&entities);
        assert_eq!(
            crate::brep::ref_list_param(10, 2, &entities, &index),
            Some(vec![100, 300, 400])
        );
        assert_eq!(
            crate::brep::ref_list_param(20, 2, &entities, &index),
            Some(vec![200])
        );
        assert_eq!(consolidate_presentation(&mut entities).total, 0);
    }

    #[test]
    fn presentation_consolidation_keeps_distinct_structural_keys() {
        let mut entities = vec![
            layer(10, "top", "copper", 100),
            layer(20, "bottom", "copper", 200),
        ];
        let stats = consolidate_presentation(&mut entities);
        assert_eq!(stats.total, 0);
        assert_eq!(entities.len(), 2);
    }
}
