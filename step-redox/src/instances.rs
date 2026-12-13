use crate::math2::rotate_quarter_xy as rotate_xy;
use crate::shape_identity::{
    ShapeKey, normalized_points, solid_identity, solid_topology_signature,
};
use crate::step_entities::{
    entity_ref, patch_presentation_lists, push_point, push_simple, representation_items_and_context,
};
pub use crate::step_graph::visit_entity_refs;
use crate::step_graph::{
    ReferenceGraph, build_index, entity_id, entity_ref_value, indexed_entity,
    indexed_entity_ordinal, simple_record, simple_record_mut,
};
use std::collections::{HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter, Record, SubSuperRecord};

#[derive(Debug, Default, Clone)]
pub struct InstanceStats {
    pub groups: usize,
    pub solids_replaced: usize,
    pub entities_removed: usize,
    pub styles_replaced: usize,
}

#[derive(Debug, Clone)]
struct SolidInfo {
    root: u64,
    closure: HashSet<u64>,
    center: [f64; 3],
    vertex_points: Vec<[f64; 3]>,
    key: ShapeKey,
    face_style: Vec<u64>,
}

/// Geometric proof is independent of STEP mutation and assembly emission.
struct Z90InstancePlan {
    initial_index: HashMap<u64, usize>,
    styles_by_target: HashMap<u64, Vec<StyleRef>>,
    representations: Vec<Z90RepresentationPlan>,
}

struct Z90RepresentationPlan {
    representation_id: u64,
    context_id: u64,
    groups: Vec<Z90GroupPlan>,
}

struct Z90GroupPlan {
    face_style: Vec<u64>,
    // The original large shape keys and vertex arrays are discarded after proof.
    members: Vec<Z90Occurrence>,
}

struct Z90Occurrence {
    root: u64,
    closure: HashSet<u64>,
    center: [f64; 3],
    quarter: u8,
}

impl Z90Occurrence {
    fn from_proven(info: SolidInfo, quarter: u8) -> Self {
        Self {
            root: info.root,
            closure: info.closure,
            center: info.center,
            quarter,
        }
    }
}

impl Z90InstancePlan {
    const fn is_empty(&self) -> bool { self.representations.is_empty() }
}

fn plan_z90_instances(entities: &[EntityInstance]) -> Z90InstancePlan {
    if entities.is_empty() {
        return Z90InstancePlan {
            initial_index: HashMap::new(),
            styles_by_target: HashMap::new(),
            representations: Vec::new(),
        };
    }
    let initial_index = build_index(entities);
    let styles_by_target = collect_styles_by_target(entities);
    let representations = entities
        .iter()
        .filter_map(|entity| match entity {
            EntityInstance::Simple { id, record }
                if record.name == "ADVANCED_BREP_SHAPE_REPRESENTATION" =>
            {
                Some(*id)
            }
            _ => None,
        })
        .filter_map(|representation_id| {
            plan_z90_representation(
                representation_id,
                entities,
                &initial_index,
                &styles_by_target,
            )
        })
        .collect();

    Z90InstancePlan {
        initial_index,
        styles_by_target,
        representations,
    }
}

fn plan_z90_representation(
    representation_id: u64,
    entities: &[EntityInstance],
    initial_index: &HashMap<u64, usize>,
    styles_by_target: &HashMap<u64, Vec<StyleRef>>,
) -> Option<Z90RepresentationPlan> {
    let (item_ids, context_id) = representation_items_and_context(indexed_entity(
        representation_id,
        entities,
        initial_index,
    )?)?;

    let solid_ids: Vec<u64> = item_ids
        .iter()
        .copied()
        .filter(|id| {
            indexed_entity(*id, entities, initial_index)
                .and_then(simple_record)
                .is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
        })
        .collect();

    if solid_ids.len() < 3 {
        return None;
    }

    let mut infos = Vec::new();
    for root in solid_ids.iter().copied() {
        if let Some(info) = analyze_solid(root, entities, initial_index, styles_by_target) {
            infos.push(info);
        }
    }

    if std::env::var_os("STEP_REDOX_DEBUG_INSTANCES").is_some() {
        trace_z90_candidates(representation_id, solid_ids.len(), &infos);
    }
    let groups = group_z90_candidates(infos);
    let mut selected_groups = Vec::new();
    for group in groups {
        if group.len() < 2 || group[0].face_style.is_empty() {
            continue;
        }
        let mut group = group.into_iter();
        let Some(canonical) = group.next() else {
            continue;
        };
        let mut selected = vec![(canonical, 0u8)];
        for target in group {
            if let Some(quarter) =
                unique_relative_quarter(&selected[0].0, &target, entities, initial_index)
            {
                selected.push((target, quarter));
            }
        }
        if selected.len() >= 2 {
            let face_style = std::mem::take(&mut selected[0].0.face_style);
            let members = selected
                .into_iter()
                .map(|(info, quarter)| Z90Occurrence::from_proven(info, quarter))
                .collect();
            selected_groups.push(Z90GroupPlan {
                face_style,
                members,
            });
        }
    }
    (!selected_groups.is_empty()).then_some(Z90RepresentationPlan {
        representation_id,
        context_id,
        groups: selected_groups,
    })
}

fn group_z90_candidates(mut infos: Vec<SolidInfo>) -> Vec<Vec<SolidInfo>> {
    // Group owned analysis records directly. The old HashMap path cloned each
    // potentially large ShapeKey and style vector just to form a grouping key.
    infos.sort_by(|a, b| {
        a.key
            .cmp(&b.key)
            .then_with(|| a.face_style.cmp(&b.face_style))
            .then_with(|| a.root.cmp(&b.root))
    });
    let mut groups: Vec<Vec<SolidInfo>> = Vec::new();
    for info in infos {
        if let Some(group) = groups.last_mut()
            && group[0].key == info.key
            && group[0].face_style == info.face_style
        {
            group.push(info);
        } else {
            groups.push(vec![info]);
        }
    }
    // Preserve the previous deterministic emission order.
    groups.sort_by_key(|group| group.first().map_or(u64::MAX, |info| info.root));

    groups
}

fn trace_z90_candidates(representation_id: u64, solid_count: usize, infos: &[SolidInfo]) {
    use std::collections::hash_map::DefaultHasher;
    use std::hash::{Hash, Hasher};

    fn h<T: Hash>(value: &T) -> u64 {
        let mut hasher = DefaultHasher::new();
        value.hash(&mut hasher);
        hasher.finish()
    }

    eprintln!(
        "instance grouping representation={representation_id} solids={solid_count} analyzed={}",
        infos.len()
    );
    for info in infos {
        eprintln!(
            "instance key root={} center={:?} basic=({},{},{},{}) points={:016x} edge_geom={:016x} face_geom={:016x} topo={:016x} style={:016x}",
            info.root,
            info.center,
            info.key.vertices,
            info.key.edges,
            info.key.oriented_edges,
            info.key.faces,
            h(&info.key.points),
            h(&info.key.edge_geometry),
            h(&info.key.face_geometry),
            h(&info.key.topology),
            h(&info.face_style),
        );
    }
}

pub fn instance_z90_solids(entities: &mut Vec<EntityInstance>) -> InstanceStats {
    let plan = plan_z90_instances(entities);
    apply_z90_instances(entities, plan)
}

/// STEP mapping entities shared by every occurrence of a proven shape.
struct InstanceMap {
    source_rep: u64,
    rep_map: u64,
    z_dir: u64,
    x_dirs: [u64; 4],
}

impl InstanceMap {
    fn emit(
        entities: &mut Vec<EntityInstance>,
        next_id: &mut u64,
        canonical: u64,
        context_id: u64,
    ) -> Self {
        let direction = |entities: &mut Vec<EntityInstance>, next_id: &mut u64, xyz: [f64; 3]| {
            push_simple(
                entities,
                next_id,
                "DIRECTION",
                vec![
                    Parameter::String(String::new()),
                    Parameter::List(xyz.into_iter().map(Parameter::Real).collect()),
                ],
            )
        };
        let z_dir = direction(entities, next_id, [0.0, 0.0, 1.0]);
        let x_dirs = [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
        ]
        .map(|xyz| direction(entities, next_id, xyz));

        // The map uses the representation origin, so the target expresses
        // p' = R*p + d directly rather than an offset from the solid center.
        let origin_point = push_point(entities, next_id, [0.0, 0.0, 0.0]);
        let origin_axis = push_simple(
            entities,
            next_id,
            "AXIS2_PLACEMENT_3D",
            vec![
                Parameter::String(String::new()),
                entity_ref(origin_point),
                entity_ref(z_dir),
                entity_ref(x_dirs[0]),
            ],
        );
        let source_rep = push_simple(
            entities,
            next_id,
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
            vec![
                Parameter::String("step-redox instance source".to_string()),
                Parameter::List(vec![entity_ref(canonical), entity_ref(origin_axis)]),
                entity_ref(context_id),
            ],
        );
        let rep_map = push_simple(
            entities,
            next_id,
            "REPRESENTATION_MAP",
            vec![entity_ref(origin_axis), entity_ref(source_rep)],
        );
        Self {
            source_rep,
            rep_map,
            z_dir,
            x_dirs,
        }
    }

    fn emit_occurrence(
        &self,
        entities: &mut Vec<EntityInstance>,
        next_id: &mut u64,
        translation: [f64; 3],
        quarter: u8,
        face_style: &[u64],
    ) -> (u64, u64) {
        let point = push_point(entities, next_id, translation);
        let axis = push_simple(
            entities,
            next_id,
            "AXIS2_PLACEMENT_3D",
            vec![
                Parameter::String(String::new()),
                entity_ref(point),
                entity_ref(self.z_dir),
                entity_ref(self.x_dirs[usize::from(quarter)]),
            ],
        );
        let mapped = push_simple(
            entities,
            next_id,
            "MAPPED_ITEM",
            vec![
                Parameter::String(String::new()),
                entity_ref(self.rep_map),
                entity_ref(axis),
            ],
        );
        let styled = push_simple(
            entities,
            next_id,
            "STYLED_ITEM",
            vec![
                Parameter::String("NONE".to_string()),
                Parameter::List(face_style.iter().copied().map(entity_ref).collect()),
                entity_ref(mapped),
            ],
        );
        (mapped, styled)
    }
}

/// All edits accumulated during mapping, committed to representation and
/// presentation references before reachability-limited garbage collection.
struct InstanceEmission {
    next_id: u64,
    geometry_candidates: HashSet<u64>,
    duplicate_roots: HashSet<u64>,
    new_style_ids: Vec<u64>,
    shape_rep_replacements: HashMap<u64, u64>,
    source_representations: HashSet<u64>,
    stats: InstanceStats,
}

impl InstanceEmission {
    fn new(entities: &[EntityInstance]) -> Option<Self> {
        let next_id = entities
            .iter()
            .map(entity_id)
            .max()
            .unwrap_or(0)
            .checked_add(1)?;
        Some(Self {
            next_id,
            geometry_candidates: HashSet::new(),
            duplicate_roots: HashSet::new(),
            new_style_ids: Vec::new(),
            shape_rep_replacements: HashMap::new(),
            source_representations: HashSet::new(),
            stats: InstanceStats::default(),
        })
    }

    fn emit_group(
        &mut self,
        entities: &mut Vec<EntityInstance>,
        context_id: u64,
        group: Z90GroupPlan,
    ) -> Option<HashMap<u64, u64>> {
        let Z90GroupPlan {
            members,
            face_style,
        } = group;
        let canonical = members.first()?;
        let root = canonical.root;

        // Reserve the entire group's IDs before emission. The shared map
        // needs nine entities, and each occurrence needs four. Reject a
        // nonfinite transform or exhausted ID space without partial records.
        let required = u64::try_from(members.len())
            .ok()?
            .checked_mul(4)?
            .checked_add(9)?;
        self.next_id.checked_add(required)?;
        let translations = members
            .iter()
            .map(|target| {
                if target.quarter >= 4 {
                    return None;
                }
                let translation =
                    rigid_translation(canonical.center, target.center, target.quarter);
                translation
                    .iter()
                    .all(|value| value.is_finite())
                    .then_some(translation)
            })
            .collect::<Option<Vec<_>>>()?;

        let source = InstanceMap::emit(entities, &mut self.next_id, root, context_id);
        self.source_representations.insert(source.source_rep);
        let mut replacements = HashMap::with_capacity(members.len());
        let debug = std::env::var_os("STEP_REDOX_DEBUG_INSTANCES").is_some();
        let member_count = members.len();
        for (index, (target, translation)) in members.into_iter().zip(translations).enumerate() {
            if debug {
                eprintln!(
                    "emit instance source={root} target={} quarter={} translation={translation:?}",
                    target.root, target.quarter
                );
            }
            // Every visible occurrence, including the canonical one, uses a
            // MAPPED_ITEM. Only expanded noncanonical B-reps are deletion roots.
            let (mapped, styled) = source.emit_occurrence(
                entities,
                &mut self.next_id,
                translation,
                target.quarter,
                &face_style,
            );
            replacements.insert(target.root, mapped);
            self.shape_rep_replacements.insert(target.root, mapped);
            self.new_style_ids.push(styled);
            if index != 0 {
                self.duplicate_roots.insert(target.root);
                self.geometry_candidates.extend(target.closure);
            }
        }
        self.stats.groups += 1;
        self.stats.solids_replaced += member_count;
        Some(replacements)
    }

    fn finish(
        mut self,
        entities: &mut Vec<EntityInstance>,
        styles_by_target: &HashMap<u64, Vec<StyleRef>>,
    ) -> InstanceStats {
        if self.stats.groups == 0 {
            return self.stats;
        }

        // Retarget auxiliary SHAPE_REPRESENTATION item lists too, otherwise
        // exporters' validation/property data can retain expanded duplicates.
        // Never rewrite arbitrary references.
        retarget_shape_representation_items(
            entities,
            &self.shape_rep_replacements,
            &self.source_representations,
        );
        let old_styles_to_remove = styles_by_target
            .iter()
            .filter_map(|(target, styles)| {
                self.geometry_candidates.contains(target).then_some(styles)
            })
            .flatten()
            .map(|style| style.id)
            .collect::<HashSet<_>>();
        patch_presentation_lists(entities, &old_styles_to_remove, &self.new_style_ids);

        // Only duplicate B-rep closures and their original presentation
        // roots are eligible; a shared support with a live parent survives.
        self.geometry_candidates
            .extend(old_styles_to_remove.iter().copied());
        self.duplicate_roots
            .extend(old_styles_to_remove.iter().copied());
        let delete = ReferenceGraph::new(entities)
            .collect_detached_from_roots(&self.geometry_candidates, &self.duplicate_roots);

        self.stats.styles_replaced = old_styles_to_remove.intersection(&delete).count();
        self.stats.entities_removed = delete.len();
        entities.retain(|entity| !delete.contains(&entity_id(entity)));
        self.stats
    }
}

/// Emit proven mappings and prune only now-detached duplicate B-rep closures.
fn apply_z90_instances(entities: &mut Vec<EntityInstance>, plan: Z90InstancePlan) -> InstanceStats {
    if plan.is_empty() {
        return InstanceStats::default();
    }
    let Some(mut emission) = InstanceEmission::new(entities) else {
        return InstanceStats::default();
    };
    let Z90InstancePlan {
        initial_index,
        styles_by_target,
        representations,
    } = plan;
    for Z90RepresentationPlan {
        representation_id,
        context_id,
        groups,
    } in representations
    {
        let Some(rep_idx) = indexed_entity_ordinal(representation_id, entities, &initial_index)
        else {
            continue;
        };
        for group in groups {
            if let Some(replacements) = emission.emit_group(entities, context_id, group) {
                replace_representation_items(&mut entities[rep_idx], &replacements);
            }
        }
    }
    emission.finish(entities, &styles_by_target)
}

fn has_z90_candidate_representation(entities: &[EntityInstance]) -> bool {
    let solid_ids = entities
        .iter()
        .filter_map(|entity| {
            let record = simple_record(entity)?;
            (record.name == "MANIFOLD_SOLID_BREP").then_some(entity_id(entity))
        })
        .collect::<HashSet<_>>();
    if solid_ids.len() < 3 {
        return false;
    }

    entities.iter().any(|entity| {
        let Some(record) = simple_record(entity) else {
            return false;
        };
        if record.name != "ADVANCED_BREP_SHAPE_REPRESENTATION" {
            return false;
        }
        representation_items_and_context(entity).is_some_and(|(items, _)| {
            items
                .into_iter()
                .filter(|id| solid_ids.contains(id))
                .take(3)
                .count()
                == 3
        })
    })
}

pub fn instance_z90_solids_assembly(entities: &mut Vec<EntityInstance>) -> InstanceStats {
    if !has_z90_candidate_representation(entities) {
        return InstanceStats::default();
    }

    // Prove the geometric groups before paying for a transactional copy.
    // Assembly admission is deliberately narrower than mapped-item instancing:
    // an unsupported or ambiguous product tree must not mutate the source.
    let plan = plan_z90_instances(entities);
    if plan.is_empty() {
        return InstanceStats::default();
    }
    let mut candidate = entities.clone();
    let stats = apply_z90_instances(&mut candidate, plan);
    if stats.groups > 0 && convert_z90_mapped_items_to_assembly(&mut candidate) {
        *entities = candidate;
        stats
    } else {
        InstanceStats::default()
    }
}

struct AssemblyPlan {
    tops: Vec<AssemblyTopPlan>,
    mapped_style_ids: HashSet<u64>,
    mapped_ids: HashSet<u64>,
    used_maps: HashSet<u64>,
}

struct AssemblyTopPlan {
    top_rep: u64,
    top_rep_index: usize,
    context_id: u64,
    residual_items: Vec<u64>,
    root_axes: Vec<u64>,
    product: AssemblyProductContext,
    families: Vec<AssemblyFamilyPlan>,
}

#[derive(Clone, Copy)]
struct AssemblyProductContext {
    root_sdr_index: usize,
    parent_pd: u64,
    pd_context: u64,
    product_context: u64,
}

struct AssemblyFamilyPlan {
    map: u64,
    source_rep: u64,
    source_origin: u64,
    canonical_solid: u64,
    inherited_style: Vec<u64>,
    canonical_style_indices: Vec<usize>,
    occurrences: Vec<(u64, u64)>,
}

impl AssemblyPlan {
    fn discover(entities: &[EntityInstance]) -> Option<Self> {
        let index = build_index(entities);
        let references = ReferenceGraph::new(entities);
        let styles_by_target = collect_styles_by_target(entities);

        let source_reps = discover_instance_source_representations(entities);
        if source_reps.is_empty() {
            return None;
        }
        let representation_maps = discover_instance_representation_maps(entities, &source_reps);
        if representation_maps.is_empty() {
            return None;
        }
        let mapped_info = discover_instance_mapped_items(entities, &representation_maps);
        if mapped_info.is_empty() {
            return None;
        }
        let mapped_ids = mapped_info.keys().copied().collect::<HashSet<_>>();
        let top_reps = discover_instance_top_representations(entities, &source_reps, &mapped_ids);
        if top_reps.is_empty()
            || !mapped_items_have_unique_top_owner(entities, &index, &top_reps, &mapped_ids)
        {
            return None;
        }

        let mapped_style_ids = mapped_ids
            .iter()
            .flat_map(|mapped| {
                styles_by_target
                    .get(mapped)
                    .into_iter()
                    .flatten()
                    .map(|style| style.id)
            })
            .collect::<HashSet<_>>();

        let discovery = AssemblyDiscovery {
            entities,
            index: &index,
            inbound: references.inbound(),
            styles_by_target: &styles_by_target,
            mapped_info: &mapped_info,
            representation_maps: &representation_maps,
        };
        let mut tops = Vec::with_capacity(top_reps.len());
        let mut used_maps = HashSet::new();
        for top_rep in top_reps {
            let top = discovery.top_plan(top_rep)?;
            used_maps.extend(top.families.iter().map(|family| family.map));
            tops.push(top);
        }

        Some(Self {
            tops,
            mapped_style_ids,
            mapped_ids,
            used_maps,
        })
    }
}

fn discover_instance_source_representations(entities: &[EntityInstance]) -> HashSet<u64> {
    entities
        .iter()
        .filter_map(|entity| {
            let id = entity_id(entity);
            let record = simple_record(entity)?;
            if record.name != "ADVANCED_BREP_SHAPE_REPRESENTATION" {
                return None;
            }
            let Parameter::List(params) = &record.parameter else {
                return None;
            };
            matches!(
                params.first(),
                Some(Parameter::String(name)) if name == "step-redox instance source"
            )
            .then_some(id)
        })
        .collect()
}

#[derive(Clone, Copy)]
struct RepresentationMap {
    source: u64,
    origin: u64,
}

fn discover_instance_representation_maps(
    entities: &[EntityInstance],
    source_reps: &HashSet<u64>,
) -> HashMap<u64, RepresentationMap> {
    let mut maps = HashMap::new();
    for entity in entities {
        let id = entity_id(entity);
        let Some(record) = simple_record(entity) else {
            continue;
        };
        if record.name != "REPRESENTATION_MAP" {
            continue;
        }
        let Parameter::List(params) = &record.parameter else {
            continue;
        };
        let [origin_param, source_param] = params.as_slice() else {
            continue;
        };
        let Some(origin) = entity_ref_value(origin_param) else {
            continue;
        };
        let Some(source) = entity_ref_value(source_param) else {
            continue;
        };
        if source_reps.contains(&source) {
            maps.insert(id, RepresentationMap { source, origin });
        }
    }
    maps
}

fn discover_instance_mapped_items(
    entities: &[EntityInstance],
    maps: &HashMap<u64, RepresentationMap>,
) -> HashMap<u64, (u64, u64)> {
    let mut mapped_info = HashMap::new();
    for entity in entities {
        let id = entity_id(entity);
        let Some(record) = simple_record(entity) else {
            continue;
        };
        if record.name != "MAPPED_ITEM" {
            continue;
        }
        let Parameter::List(params) = &record.parameter else {
            continue;
        };
        let [_, map_param, axis_param] = params.as_slice() else {
            continue;
        };
        let Some(map) = entity_ref_value(map_param) else {
            continue;
        };
        let Some(axis) = entity_ref_value(axis_param) else {
            continue;
        };
        if maps.contains_key(&map) {
            mapped_info.insert(id, (map, axis));
        }
    }
    mapped_info
}

fn discover_instance_top_representations(
    entities: &[EntityInstance],
    source_reps: &HashSet<u64>,
    mapped_ids: &HashSet<u64>,
) -> Vec<u64> {
    entities
        .iter()
        .filter_map(|entity| {
            let id = entity_id(entity);
            if source_reps.contains(&id) {
                return None;
            }
            let record = simple_record(entity)?;
            if record.name != "ADVANCED_BREP_SHAPE_REPRESENTATION" {
                return None;
            }
            let (items, _) = representation_items_and_context(entity)?;
            items
                .iter()
                .any(|item| mapped_ids.contains(item))
                .then_some(id)
        })
        .collect()
}

fn mapped_items_have_unique_top_owner(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    top_reps: &[u64],
    mapped_ids: &HashSet<u64>,
) -> bool {
    let mut ownership = HashMap::<u64, usize>::new();
    for &rep in top_reps {
        let Some((items, _)) =
            indexed_entity(rep, entities, index).and_then(representation_items_and_context)
        else {
            return false;
        };
        for item in items {
            if mapped_ids.contains(&item) {
                *ownership.entry(item).or_insert(0) += 1;
            }
        }
    }
    mapped_ids
        .iter()
        .all(|id| ownership.get(id).copied() == Some(1))
}

/// The indexes describe one immutable source graph and are reused by every
/// top-level representation and its mapped families.
struct AssemblyDiscovery<'a> {
    entities: &'a [EntityInstance],
    index: &'a HashMap<u64, usize>,
    inbound: &'a HashMap<u64, Vec<u64>>,
    styles_by_target: &'a HashMap<u64, Vec<StyleRef>>,
    mapped_info: &'a HashMap<u64, (u64, u64)>,
    representation_maps: &'a HashMap<u64, RepresentationMap>,
}

impl AssemblyDiscovery<'_> {
    fn top_plan(&self, top_rep: u64) -> Option<AssemblyTopPlan> {
        let entities = self.entities;
        let index = self.index;
        let top_rep_index = indexed_entity_ordinal(top_rep, entities, index)?;
        let (top_items, context_id) = representation_items_and_context(&entities[top_rep_index])?;
        let local_mapped = top_items
            .iter()
            .copied()
            .filter(|item| self.mapped_info.contains_key(item))
            .collect::<Vec<_>>();
        if local_mapped.is_empty() {
            return None;
        }

        let product = discover_assembly_product_context(top_rep, entities, index, self.inbound)?;
        let residual_items = top_items
            .iter()
            .copied()
            .filter(|item| !self.mapped_info.contains_key(item))
            .collect::<Vec<_>>();

        let mut root_axes = Vec::new();
        let mut seen_axes = HashSet::new();
        let mut local_by_map = HashMap::<u64, Vec<(u64, u64)>>::new();
        for mapped in local_mapped {
            let &(map, axis) = self.mapped_info.get(&mapped)?;
            if seen_axes.insert(axis) {
                root_axes.push(axis);
            }
            local_by_map.entry(map).or_default().push((mapped, axis));
        }

        let mut local_by_map = local_by_map.into_iter().collect::<Vec<_>>();
        local_by_map.sort_by_key(|(map, _)| *map);
        let mut families = Vec::with_capacity(local_by_map.len());
        for (map, mut occurrences) in local_by_map {
            occurrences.sort_by_key(|(mapped, _)| *mapped);
            families.push(self.family_plan(map, occurrences)?);
        }

        Some(AssemblyTopPlan {
            top_rep,
            top_rep_index,
            context_id,
            residual_items,
            root_axes,
            product,
            families,
        })
    }
}

fn discover_assembly_product_context(
    top_rep: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    inbound: &HashMap<u64, Vec<u64>>,
) -> Option<AssemblyProductContext> {
    let sdr_candidates = inbound
        .get(&top_rep)
        .into_iter()
        .flatten()
        .copied()
        .filter(|id| {
            indexed_entity(*id, entities, index)
                .and_then(simple_record)
                .is_some_and(|record| record.name == "SHAPE_DEFINITION_REPRESENTATION")
        })
        .collect::<Vec<_>>();
    let [root_sdr] = sdr_candidates.as_slice() else {
        return None;
    };
    let root_sdr_index = indexed_entity_ordinal(*root_sdr, entities, index)?;
    let root_sdr_record = simple_record(&entities[root_sdr_index])?;
    let Parameter::List(root_sdr_params) = &root_sdr_record.parameter else {
        return None;
    };
    if !root_sdr_params
        .iter()
        .any(|param| entity_ref_value(param) == Some(top_rep))
    {
        return None;
    }

    let root_pds = referenced_of_type(*root_sdr, entities, index, &["PRODUCT_DEFINITION_SHAPE"])?;
    let parent_pd = referenced_of_type(root_pds, entities, index, &["PRODUCT_DEFINITION"])?;
    let pd_context = referenced_of_type(
        parent_pd,
        entities,
        index,
        &["PRODUCT_DEFINITION_CONTEXT", "DESIGN_CONTEXT"],
    )?;
    let formation = referenced_of_type(
        parent_pd,
        entities,
        index,
        &[
            "PRODUCT_DEFINITION_FORMATION",
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
        ],
    )?;
    let parent_product = referenced_of_type(formation, entities, index, &["PRODUCT"])?;
    let product_context = referenced_of_type(
        parent_product,
        entities,
        index,
        &["PRODUCT_CONTEXT", "MECHANICAL_CONTEXT"],
    )?;

    Some(AssemblyProductContext {
        root_sdr_index,
        parent_pd,
        pd_context,
        product_context,
    })
}

impl AssemblyDiscovery<'_> {
    fn family_plan(&self, map: u64, occurrences: Vec<(u64, u64)>) -> Option<AssemblyFamilyPlan> {
        let RepresentationMap {
            source: source_rep,
            origin: source_origin,
        } = *self.representation_maps.get(&map)?;
        let entities = self.entities;
        let index = self.index;
        let styles_by_target = self.styles_by_target;
        let (source_items, _) =
            representation_items_and_context(indexed_entity(source_rep, entities, index)?)?;
        let source_solids = source_items
            .iter()
            .copied()
            .filter(|id| {
                indexed_entity(*id, entities, index)
                    .and_then(simple_record)
                    .is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
            })
            .collect::<Vec<_>>();
        let [canonical_solid] = source_solids.as_slice() else {
            return None;
        };

        let first_mapped = occurrences.first()?.0;
        let mapped_styles = styles_by_target.get(&first_mapped)?;
        if mapped_styles.len() != 1 || mapped_styles[0].assignments.is_empty() {
            return None;
        }
        let inherited_style = mapped_styles[0].assignments.clone();
        if occurrences.iter().any(|(mapped, _)| {
            styles_by_target
                .get(mapped)
                .is_none_or(|styles| styles.len() != 1 || styles[0].assignments != inherited_style)
        }) {
            return None;
        }

        let mut canonical_style_indices = Vec::new();
        if let Some(root_styles) = styles_by_target.get(canonical_solid) {
            canonical_style_indices.reserve(root_styles.len());
            for style in root_styles {
                let style_index = indexed_entity_ordinal(style.id, entities, index)?;
                let record = simple_record(&entities[style_index])?;
                let Parameter::List(params) = &record.parameter else {
                    return None;
                };
                if record.name != "STYLED_ITEM" || params.len() != 3 {
                    return None;
                }
                canonical_style_indices.push(style_index);
            }
        }

        Some(AssemblyFamilyPlan {
            map,
            source_rep,
            source_origin,
            canonical_solid: *canonical_solid,
            inherited_style,
            canonical_style_indices,
            occurrences,
        })
    }
}

impl AssemblyTopPlan {
    fn emitted_entity_count(&self) -> Option<usize> {
        // Six origin-support entities and a new root representation.
        let fixed: usize = if self.residual_items.is_empty() {
            7
        } else {
            17
        };
        self.families.iter().try_fold(fixed, |count, family| {
            let child =
                5_usize.checked_add(usize::from(family.canonical_style_indices.is_empty()))?;
            let occurrences = family.occurrences.len().checked_mul(5)?;
            count.checked_add(child)?.checked_add(occurrences)
        })
    }
}

struct AssemblyEmitter<'a> {
    entities: &'a mut Vec<EntityInstance>,
    next_id: u64,
    new_style_ids: Vec<u64>,
}

#[derive(Clone, Copy)]
struct AssemblyEmissionContext {
    parent_pd: u64,
    pd_context: u64,
    product_context: u64,
    root_rep: u64,
}

impl<'a> AssemblyEmitter<'a> {
    fn new(entities: &'a mut Vec<EntityInstance>, tops: &[AssemblyTopPlan]) -> Option<Self> {
        let count = tops.iter().try_fold(0_usize, |count, top| {
            count.checked_add(top.emitted_entity_count()?)
        })?;
        let next_id = entities
            .iter()
            .map(entity_id)
            .max()
            .unwrap_or(0)
            .checked_add(1)?;
        next_id.checked_add(u64::try_from(count).ok()?)?;
        entities.try_reserve(count).ok()?;
        Some(Self {
            entities,
            next_id,
            new_style_ids: Vec::new(),
        })
    }

    fn emit_top(&mut self, rep_ordinal: usize, top: AssemblyTopPlan) -> bool {
        let AssemblyTopPlan {
            top_rep,
            top_rep_index,
            context_id,
            mut residual_items,
            root_axes,
            product,
            families,
        } = top;
        let AssemblyProductContext {
            root_sdr_index,
            parent_pd,
            pd_context,
            product_context,
        } = product;

        let (root_origin, residual_origin) = self.emit_top_origins();
        let has_residual_items = !residual_items.is_empty();
        residual_items.push(residual_origin);
        set_representation_items(&mut self.entities[top_rep_index], &residual_items);

        let mut root_items =
            Vec::with_capacity(1 + usize::from(has_residual_items) + root_axes.len());
        root_items.push(root_origin);
        if has_residual_items {
            root_items.push(residual_origin);
        }
        root_items.extend(root_axes);
        let root_rep = push_simple(
            self.entities,
            &mut self.next_id,
            "SHAPE_REPRESENTATION",
            vec![
                Parameter::String(format!("step-redox assembly {rep_ordinal}")),
                Parameter::List(root_items.into_iter().map(entity_ref).collect()),
                entity_ref(context_id),
            ],
        );
        if !replace_direct_ref_in_simple(&mut self.entities[root_sdr_index], top_rep, root_rep) {
            return false;
        }

        let context = AssemblyEmissionContext {
            parent_pd,
            pd_context,
            product_context,
            root_rep,
        };
        if has_residual_items {
            self.emit_residual_child(rep_ordinal, top_rep, residual_origin, root_origin, context);
        }

        for (family_ordinal, family) in families.iter().enumerate() {
            if !self.emit_family(rep_ordinal, family_ordinal, context, family) {
                return false;
            }
        }
        true
    }

    fn emit_top_origins(&mut self) -> (u64, u64) {
        let z_dir = push_simple(
            self.entities,
            &mut self.next_id,
            "DIRECTION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![
                    Parameter::Real(0.0),
                    Parameter::Real(0.0),
                    Parameter::Real(1.0),
                ]),
            ],
        );
        let x_dir = push_simple(
            self.entities,
            &mut self.next_id,
            "DIRECTION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![
                    Parameter::Real(1.0),
                    Parameter::Real(0.0),
                    Parameter::Real(0.0),
                ]),
            ],
        );
        let root_point = push_point(self.entities, &mut self.next_id, [0.0, 0.0, 0.0]);
        let root_origin = push_simple(
            self.entities,
            &mut self.next_id,
            "AXIS2_PLACEMENT_3D",
            vec![
                Parameter::String(String::new()),
                entity_ref(root_point),
                entity_ref(z_dir),
                entity_ref(x_dir),
            ],
        );
        let residual_point = push_point(self.entities, &mut self.next_id, [0.0, 0.0, 0.0]);
        let residual_origin = push_simple(
            self.entities,
            &mut self.next_id,
            "AXIS2_PLACEMENT_3D",
            vec![
                Parameter::String(String::new()),
                entity_ref(residual_point),
                entity_ref(z_dir),
                entity_ref(x_dir),
            ],
        );
        (root_origin, residual_origin)
    }

    fn emit_residual_child(
        &mut self,
        rep_ordinal: usize,
        top_rep: u64,
        residual_origin: u64,
        root_origin: u64,
        context: AssemblyEmissionContext,
    ) {
        let residual_pd = push_child_product(
            self.entities,
            &mut self.next_id,
            &format!("step-redox residual {rep_ordinal}"),
            context.product_context,
            context.pd_context,
            top_rep,
        );
        push_assembly_occurrence(
            self.entities,
            &mut self.next_id,
            AssemblyEndpoint {
                product_definition: context.parent_pd,
                representation: context.root_rep,
                axis: root_origin,
            },
            AssemblyEndpoint {
                product_definition: residual_pd,
                representation: top_rep,
                axis: residual_origin,
            },
            &format!("residual-{rep_ordinal}"),
        );
    }

    fn emit_family(
        &mut self,
        rep_ordinal: usize,
        family_ordinal: usize,
        context: AssemblyEmissionContext,
        family: &AssemblyFamilyPlan,
    ) -> bool {
        for style_index in family.canonical_style_indices.iter().copied() {
            if !set_styled_item_assignments(
                &mut self.entities[style_index],
                &family.inherited_style,
            ) {
                return false;
            }
        }
        if family.canonical_style_indices.is_empty() {
            let styled = push_simple(
                self.entities,
                &mut self.next_id,
                "STYLED_ITEM",
                vec![
                    Parameter::String("NONE".to_string()),
                    Parameter::List(
                        family
                            .inherited_style
                            .iter()
                            .copied()
                            .map(entity_ref)
                            .collect(),
                    ),
                    entity_ref(family.canonical_solid),
                ],
            );
            self.new_style_ids.push(styled);
        }

        let child_pd = push_child_product(
            self.entities,
            &mut self.next_id,
            &format!("step-redox repeated solid {rep_ordinal}-{family_ordinal}"),
            context.product_context,
            context.pd_context,
            family.source_rep,
        );
        for (occurrence_ordinal, (_, axis)) in family.occurrences.iter().enumerate() {
            push_assembly_occurrence(
                self.entities,
                &mut self.next_id,
                AssemblyEndpoint {
                    product_definition: context.parent_pd,
                    representation: context.root_rep,
                    axis: *axis,
                },
                AssemblyEndpoint {
                    product_definition: child_pd,
                    representation: family.source_rep,
                    axis: family.source_origin,
                },
                &format!("instance-{rep_ordinal}-{family_ordinal}-{occurrence_ordinal}"),
            );
        }
        true
    }
}

fn convert_z90_mapped_items_to_assembly(entities: &mut Vec<EntityInstance>) -> bool {
    let Some(plan) = AssemblyPlan::discover(entities) else {
        return false;
    };
    let AssemblyPlan {
        tops,
        mapped_style_ids,
        mapped_ids,
        used_maps,
    } = plan;

    let new_style_ids = {
        let Some(mut emitter) = AssemblyEmitter::new(entities, &tops) else {
            return false;
        };
        for (rep_ordinal, top) in tops.into_iter().enumerate() {
            if !emitter.emit_top(rep_ordinal, top) {
                return false;
            }
        }
        emitter.new_style_ids
    };

    patch_presentation_lists(entities, &mapped_style_ids, &new_style_ids);

    let mut delete = mapped_style_ids;
    delete.extend(mapped_ids);
    delete.extend(used_maps);
    entities.retain(|entity| !delete.contains(&entity_id(entity)));
    true
}

fn referenced_of_type(
    id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    names: &[&str],
) -> Option<u64> {
    let entity = indexed_entity(id, entities, index)?;
    let mut found = Vec::new();
    visit_entity_refs(entity, &mut |child| {
        if let Some(record) = indexed_entity(child, entities, index).and_then(simple_record)
            && names.iter().any(|name| *name == record.name)
        {
            found.push(child);
        }
    });
    found.sort_unstable();
    found.dedup();
    if found.len() == 1 {
        found.first().copied()
    } else {
        None
    }
}

fn set_representation_items(entity: &mut EntityInstance, items: &[u64]) {
    let Some(record) = simple_record_mut(entity) else {
        return;
    };
    let Parameter::List(params) = &mut record.parameter else {
        return;
    };
    if let Some(slot) = params.get_mut(1) {
        *slot = Parameter::List(items.iter().copied().map(entity_ref).collect());
    }
}

fn replace_direct_ref_in_simple(entity: &mut EntityInstance, old: u64, new: u64) -> bool {
    let Some(record) = simple_record_mut(entity) else {
        return false;
    };
    let Parameter::List(params) = &mut record.parameter else {
        return false;
    };
    let mut changed = false;
    for param in params {
        if entity_ref_value(param) == Some(old) {
            *param = entity_ref(new);
            changed = true;
        }
    }
    changed
}

fn set_styled_item_assignments(entity: &mut EntityInstance, assignments: &[u64]) -> bool {
    let Some(record) = simple_record_mut(entity) else {
        return false;
    };
    if record.name != "STYLED_ITEM" {
        return false;
    }
    let Parameter::List(params) = &mut record.parameter else {
        return false;
    };
    if params.len() != 3 {
        return false;
    }
    params[1] = Parameter::List(assignments.iter().copied().map(entity_ref).collect());
    true
}

fn push_child_product(
    entities: &mut Vec<EntityInstance>,
    next_id: &mut u64,
    name: &str,
    product_context: u64,
    pd_context: u64,
    representation: u64,
) -> u64 {
    let product = push_simple(
        entities,
        next_id,
        "PRODUCT",
        vec![
            Parameter::String(name.to_string()),
            Parameter::String(name.to_string()),
            Parameter::String(String::new()),
            Parameter::List(vec![entity_ref(product_context)]),
        ],
    );
    let formation = push_simple(
        entities,
        next_id,
        "PRODUCT_DEFINITION_FORMATION",
        vec![
            Parameter::String(String::new()),
            Parameter::String(String::new()),
            entity_ref(product),
        ],
    );
    let pd = push_simple(
        entities,
        next_id,
        "PRODUCT_DEFINITION",
        vec![
            Parameter::String("design".to_string()),
            Parameter::String(String::new()),
            entity_ref(formation),
            entity_ref(pd_context),
        ],
    );
    let pds = push_simple(
        entities,
        next_id,
        "PRODUCT_DEFINITION_SHAPE",
        vec![
            Parameter::String(String::new()),
            Parameter::String(String::new()),
            entity_ref(pd),
        ],
    );
    push_simple(
        entities,
        next_id,
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![entity_ref(pds), entity_ref(representation)],
    );
    pd
}

#[derive(Clone, Copy)]
struct AssemblyEndpoint {
    product_definition: u64,
    representation: u64,
    axis: u64,
}

fn push_assembly_occurrence(
    entities: &mut Vec<EntityInstance>,
    next_id: &mut u64,
    parent: AssemblyEndpoint,
    child: AssemblyEndpoint,
    name: &str,
) {
    let transform = push_simple(
        entities,
        next_id,
        "ITEM_DEFINED_TRANSFORMATION",
        vec![
            Parameter::String(String::new()),
            Parameter::String(String::new()),
            entity_ref(child.axis),
            entity_ref(parent.axis),
        ],
    );

    let relationship_id = *next_id;
    *next_id += 1;
    entities.push(EntityInstance::Complex {
        id: relationship_id,
        subsuper: SubSuperRecord(vec![
            Record {
                name: "REPRESENTATION_RELATIONSHIP".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    Parameter::String(String::new()),
                    entity_ref(child.representation),
                    entity_ref(parent.representation),
                ]),
            },
            Record {
                name: "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION".to_string(),
                parameter: Parameter::List(vec![entity_ref(transform)]),
            },
            Record {
                name: "SHAPE_REPRESENTATION_RELATIONSHIP".to_string(),
                parameter: Parameter::List(Vec::new()),
            },
        ]),
    });

    let nauo = push_simple(
        entities,
        next_id,
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
        vec![
            Parameter::String(name.to_string()),
            Parameter::String(name.to_string()),
            Parameter::String(String::new()),
            entity_ref(parent.product_definition),
            entity_ref(child.product_definition),
            Parameter::NotProvided,
        ],
    );
    let placement = push_simple(
        entities,
        next_id,
        "PRODUCT_DEFINITION_SHAPE",
        vec![
            Parameter::String("Placement".to_string()),
            Parameter::String("Placement of an item".to_string()),
            entity_ref(nauo),
        ],
    );
    push_simple(
        entities,
        next_id,
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        vec![entity_ref(relationship_id), entity_ref(placement)],
    );
}

#[derive(Debug, Clone)]
pub struct StyleRef {
    pub(crate) id: u64,
    pub(crate) assignments: Vec<u64>,
}

pub fn collect_styles_by_target(entities: &[EntityInstance]) -> HashMap<u64, Vec<StyleRef>> {
    let mut out: HashMap<u64, Vec<StyleRef>> = HashMap::new();
    for entity in entities {
        let EntityInstance::Simple { id, record } = entity else {
            continue;
        };
        if record.name != "STYLED_ITEM" {
            continue;
        }
        let Parameter::List(params) = &record.parameter else {
            continue;
        };
        if params.len() != 3 {
            continue;
        }
        let Parameter::List(styles) = &params[1] else {
            continue;
        };
        let Some(target) = entity_ref_value(&params[2]) else {
            continue;
        };
        let assignments: Vec<u64> = styles.iter().filter_map(entity_ref_value).collect();
        if assignments.len() != styles.len() || assignments.is_empty() {
            continue;
        }
        out.entry(target).or_default().push(StyleRef {
            id: *id,
            assignments,
        });
    }
    out
}

fn analyze_solid(
    root: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    styles_by_target: &HashMap<u64, Vec<StyleRef>>,
) -> Option<SolidInfo> {
    let identity = solid_identity(root, entities, index)?;
    if identity.vertex_points.len() < 4 {
        return None;
    }

    // Geometric identity is policy-free. Instancing permission adds the
    // presentation invariant that every semantic shell face has one identical
    // explicit style assignment.
    let mut face_style: Option<Vec<u64>> = None;
    for &face in &identity.face_ids {
        let styles = styles_by_target.get(&face)?;
        if styles.len() != 1 {
            return None;
        }
        let assignments = &styles[0].assignments;
        if let Some(existing) = &face_style {
            if existing != assignments {
                return None;
            }
        } else {
            face_style = Some(assignments.clone());
        }
    }

    Some(SolidInfo {
        root: identity.root,
        closure: identity.closure,
        center: identity.center,
        vertex_points: identity.vertex_points,
        key: identity.key,
        face_style: face_style?,
    })
}

fn rigid_translation(source_center: [f64; 3], target_center: [f64; 3], quarter: u8) -> [f64; 3] {
    let (rcx, rcy) = rotate_xy(source_center[0], source_center[1], quarter);
    [
        target_center[0] - rcx,
        target_center[1] - rcy,
        target_center[2] - source_center[2],
    ]
}

fn unique_relative_quarter(
    source: &SolidInfo,
    target: &SolidInfo,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<u8> {
    let target_points = normalized_points(&target.vertex_points, target.center, 0)?;
    let target_topology = solid_topology_signature(target.root, entities, index, target.center, 0)?;

    let mut matches = Vec::new();
    for quarter in 0..4u8 {
        if normalized_points(&source.vertex_points, source.center, quarter)? != target_points {
            continue;
        }
        let source_topology =
            solid_topology_signature(source.root, entities, index, source.center, quarter)?;
        if source_topology == target_topology {
            matches.push(quarter);
        }
    }

    if std::env::var_os("STEP_REDOX_DEBUG_INSTANCES").is_some() {
        eprintln!(
            "instance transform source={} target={} candidates={matches:?} source_center={:?} target_center={:?}",
            source.root, target.root, source.center, target.center
        );
    }

    if matches.len() == 1 {
        Some(matches[0])
    } else {
        None
    }
}

fn replace_representation_items(entity: &mut EntityInstance, replacements: &HashMap<u64, u64>) {
    let Some(record) = simple_record_mut(entity) else {
        return;
    };
    let Parameter::List(params) = &mut record.parameter else {
        return;
    };
    let Some(Parameter::List(items)) = params.get_mut(1) else {
        return;
    };

    for item in items.iter_mut() {
        if let Some(old) = entity_ref_value(item)
            && let Some(&new) = replacements.get(&old)
        {
            *item = entity_ref(new);
        }
    }
}

fn retarget_shape_representation_items(
    entities: &mut [EntityInstance],
    replacements: &HashMap<u64, u64>,
    source_representations: &HashSet<u64>,
) {
    for entity in entities {
        if source_representations.contains(&entity_id(entity)) {
            continue;
        }
        let is_shape_representation = simple_record(entity)
            .is_some_and(|record| record.name.ends_with("SHAPE_REPRESENTATION"));
        if is_shape_representation {
            replace_representation_items(entity, replacements);
        }
    }
}

#[cfg(test)]
mod tests;
