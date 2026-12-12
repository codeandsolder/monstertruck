use crate::math3::{canonical_direction, canonical_unit_direction, dot, normalize as normalize3};
use crate::numeric::{quantize_vec3, rounded_f64_to_i64};
use crate::step_entities::{
    cartesian_point, direction_components, edge_vertices, entity_ref, entity_ref_list,
    enumeration_bool as logical_bool, named_entity_parameters, number as numeric_value,
    oriented_edge_element, oriented_edge_orientation, push_simple,
    styled_items_by_target as styles_by_target, vertex_point,
};
use crate::step_graph::{
    ReferenceGraph, build_index, entity_id, entity_ref_value, indexed_entity, indexed_entity_mut,
    simple_record, simple_record_mut, undirected_components, visit_entity_refs,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter, Record};

const POINT_Q: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.partition_point_quant_mm;
const NORMAL_Q: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.partition_normal_quant;
const OPPOSITE_DOT: f64 = -1.0 + DEFAULT_STEP_RECOVERY_TOLERANCES.source_axis_direction_cosine;

#[derive(Debug, Default, Clone)]
pub struct PartitionRecoveryStats {
    pub components: usize,
    pub solids_merged: usize,
    pub interfaces_removed: usize,
    pub styles_retargeted: usize,
    pub entities_removed: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum EdgeKey {
    Line {
        ends: [[i64; 3]; 2],
    },
    Circle {
        center: [i64; 3],
        axis: [i64; 3],
        radius: i64,
        ends: [[i64; 3]; 2],
    },
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct BoundKey {
    kind: u8,
    edges: Vec<EdgeKey>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct FaceKey {
    plane_axis: [i64; 3],
    plane_d: i64,
    bounds: Vec<BoundKey>,
}

#[derive(Debug, Clone)]
struct FaceCandidate {
    solid: u64,
    face: u64,
    outward: [f64; 3],
}

#[derive(Debug, Clone)]
struct Interface {
    a_solid: u64,
    b_solid: u64,
    a_face: u64,
    b_face: u64,
}

#[derive(Debug, Clone)]
struct ComponentPlan {
    solids: Vec<u64>,
    interfaces: Vec<Interface>,
    retained_faces: Vec<u64>,
    rep: u64,
    style_assignment: Vec<u64>,
    old_styles: Vec<u64>,
}

#[derive(Debug, Default)]
struct UnionFind {
    parent: HashMap<u64, u64>,
}

impl UnionFind {
    fn find(&mut self, id: u64) -> u64 {
        // Follow parents iteratively: descending union order can produce a
        // long chain before its first lookup. Compress that chain in place.
        let mut root = id;
        while let Some(&parent) = self.parent.get(&root) {
            if parent == root {
                break;
            }
            root = parent;
        }
        let mut current = id;
        while current != root {
            let parent = self.parent.insert(current, root).unwrap_or(root);
            current = parent;
        }
        root
    }

    fn union(&mut self, a: u64, b: u64) {
        let mut a = self.find(a);
        let mut b = self.find(b);
        if a == b {
            return;
        }
        if b < a {
            std::mem::swap(&mut a, &mut b);
        }
        self.parent.insert(b, a);
    }

    fn mapped(&mut self, id: u64) -> u64 {
        if self.parent.contains_key(&id) {
            self.find(id)
        } else {
            id
        }
    }
}

/// Construct a transaction only when unambiguous, presentation-neutral
/// partition interfaces can be merged. Most STEP inputs have no partitions,
/// so planning borrows the input rather than cloning every entity.
pub fn recover_partitioned_bodies(entities: &mut Vec<EntityInstance>) -> PartitionRecoveryStats {
    let Some(plans) = plan_partition_recovery(entities) else {
        return PartitionRecoveryStats::default();
    };

    // Apply on a detached copy: malformed topology must not leave partial
    // edge/vertex rewrites in the caller. Commit only on full success.
    let mut candidate = entities.clone();
    let Some(stats) = apply_partition_recovery(&mut candidate, &plans) else {
        return PartitionRecoveryStats::default();
    };
    *entities = candidate;
    stats
}

fn plan_partition_recovery(entities: &[EntityInstance]) -> Option<Vec<ComponentPlan>> {
    if entities.is_empty() {
        return None;
    }

    let index = build_index(entities);
    let styles_by_target = styles_by_target(entities);

    let mut solid_shell = HashMap::new();
    for entity in entities {
        let id = entity_id(entity);
        let Some(record) = simple_record(entity) else {
            continue;
        };
        if record.name != "MANIFOLD_SOLID_BREP" {
            continue;
        }
        let shell = direct_refs_of_type(entity, entities, &index, "CLOSED_SHELL");
        if shell.len() == 1 {
            solid_shell.insert(id, shell[0]);
        }
    }
    if solid_shell.len() < 2 {
        return None;
    }

    let interfaces = find_partition_interfaces(entities, &index, &solid_shell, &styles_by_target)?;
    let rep_items = representation_items(entities);
    let plans: Vec<ComponentPlan> = connected_components(&interfaces)
        .into_iter()
        .filter_map(|solids| {
            build_component_plan(
                solids,
                &interfaces,
                &styles_by_target,
                &rep_items,
                &solid_shell,
                entities,
                &index,
            )
        })
        .collect();

    (!plans.is_empty()).then_some(plans)
}

/// Each accepted interface must pair exactly two unstyled, oppositely oriented
/// planar faces belonging to different solids.
fn find_partition_interfaces(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    solid_shell: &HashMap<u64, u64>,
    styles_by_target: &HashMap<u64, Vec<(u64, Vec<u64>)>>,
) -> Option<Vec<Interface>> {
    // Partition interfaces must be presentation-neutral planar faces. A direct
    // face style is evidence that the face may be authored/visible semantics.
    let mut buckets: BTreeMap<FaceKey, Vec<FaceCandidate>> = BTreeMap::new();
    for (&solid, &shell) in solid_shell {
        let shell_entity = indexed_entity(shell, entities, index)?;
        for face in direct_refs_of_type(shell_entity, entities, index, "ADVANCED_FACE") {
            if styles_by_target.contains_key(&face) {
                continue;
            }
            let Some((key, outward)) = face_signature(face, entities, index) else {
                continue;
            };
            buckets.entry(key).or_default().push(FaceCandidate {
                solid,
                face,
                outward,
            });
        }
    }

    let mut interfaces = Vec::new();
    for candidates in buckets.values() {
        // Ambiguous coincident stacks are skipped deliberately.
        if candidates.len() != 2 {
            continue;
        }
        let a = &candidates[0];
        let b = &candidates[1];
        if a.solid == b.solid || dot(a.outward, b.outward) > OPPOSITE_DOT {
            continue;
        }
        interfaces.push(Interface {
            a_solid: a.solid,
            b_solid: b.solid,
            a_face: a.face,
            b_face: b.face,
        });
    }
    if interfaces.is_empty() {
        return None;
    }
    Some(interfaces)
}

/// Connected components of unambiguous cross-solid interfaces, in stable order.
fn connected_components(interfaces: &[Interface]) -> Vec<Vec<u64>> {
    let mut adjacency: HashMap<u64, BTreeSet<u64>> = HashMap::new();
    for interface in interfaces {
        adjacency
            .entry(interface.a_solid)
            .or_default()
            .insert(interface.b_solid);
        adjacency
            .entry(interface.b_solid)
            .or_default()
            .insert(interface.a_solid);
    }

    undirected_components(&adjacency)
        .into_iter()
        .map(|group| group.into_iter().collect())
        .collect()
}

/// Validate that all component solids share one representation and style,
/// and that removing the paired interface faces leaves nonempty exterior topology.
fn build_component_plan(
    solids: Vec<u64>,
    interfaces: &[Interface],
    styles_by_target: &HashMap<u64, Vec<(u64, Vec<u64>)>>,
    rep_items: &HashMap<u64, Vec<u64>>,
    solid_shell: &HashMap<u64, u64>,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<ComponentPlan> {
    let solid_set: HashSet<u64> = solids.iter().copied().collect();
    let component_interfaces: Vec<Interface> = interfaces
        .iter()
        .filter(|it| solid_set.contains(&it.a_solid) && solid_set.contains(&it.b_solid))
        .cloned()
        .collect();
    if component_interfaces.is_empty() {
        return None;
    }

    let mut assignment: Option<Vec<u64>> = None;
    let mut old_styles = Vec::new();
    let mut style_ok = true;
    for solid in &solids {
        let Some(styles) = styles_by_target.get(solid) else {
            style_ok = false;
            break;
        };
        if styles.len() != 1 {
            style_ok = false;
            break;
        }
        let (style_id, current) = &styles[0];
        match &assignment {
            None => assignment = Some(current.clone()),
            Some(expected) if expected == current => {}
            Some(_) => {
                style_ok = false;
                break;
            }
        }
        old_styles.push(*style_id);
    }
    if !style_ok {
        return None;
    }
    let style_assignment = assignment?;

    let owners: Vec<u64> = rep_items
        .iter()
        .filter_map(|(&rep, items)| solids.iter().all(|s| items.contains(s)).then_some(rep))
        .collect();
    if owners.len() != 1 {
        return None;
    }

    let drop_faces: HashSet<u64> = component_interfaces
        .iter()
        .flat_map(|it| [it.a_face, it.b_face])
        .collect();
    let mut retained_faces = Vec::new();
    let mut retained_seen = HashSet::new();
    let mut topology_ok = true;
    for solid in &solids {
        let Some(&shell) = solid_shell.get(solid) else {
            topology_ok = false;
            break;
        };
        let Some(shell_entity) = indexed_entity(shell, entities, index) else {
            topology_ok = false;
            break;
        };
        for face in direct_refs_of_type(shell_entity, entities, index, "ADVANCED_FACE") {
            if !drop_faces.contains(&face) && retained_seen.insert(face) {
                retained_faces.push(face);
            }
        }
    }
    if !topology_ok || retained_faces.is_empty() {
        return None;
    }

    Some(ComponentPlan {
        solids,
        interfaces: component_interfaces,
        retained_faces,
        rep: owners[0],
        style_assignment,
        old_styles,
    })
}

/// Compute seam unions without mutating the source topology.
fn interface_unions(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    plans: &[ComponentPlan],
) -> Option<(UnionFind, UnionFind)> {
    // Union only topology proven equivalent by matched interface faces.
    let mut vertex_uf = UnionFind::default();
    let mut edge_uf = UnionFind::default();
    for plan in plans {
        for interface in &plan.interfaces {
            let a_edges = keyed_face_edges(interface.a_face, entities, index)?;
            let b_edges = keyed_face_edges(interface.b_face, entities, index)?;
            if a_edges.len() != b_edges.len() {
                return None;
            }

            for (key, &(_, a_edge)) in &a_edges {
                let &(_, b_edge) = b_edges.get(key)?;
                edge_uf.union(a_edge, b_edge);

                let left = keyed_edge_vertices(a_edge, entities, index)?;
                let right = keyed_edge_vertices(b_edge, entities, index)?;
                let correspondence = left.correspondence(right)?;
                // Identical endpoint and circle keys do not distinguish
                // complementary arcs. The signed travel directions must also
                // agree after accounting for the matched endpoint ordering.
                if matches!(key, EdgeKey::Circle { .. }) {
                    let same = circle_direction_agreement(a_edge, b_edge, entities, index)?;
                    if correspondence != EndpointMatch::Closed
                        && same != (correspondence == EndpointMatch::Direct)
                    {
                        return None;
                    }
                } else if correspondence == EndpointMatch::Closed {
                    return None;
                }
                let right_ids = if correspondence == EndpointMatch::Reversed {
                    [right.ids[1], right.ids[0]]
                } else {
                    right.ids
                };
                for (source, target) in left.ids.into_iter().zip(right_ids) {
                    vertex_uf.union(source, target);
                }
            }
        }
    }

    Some((vertex_uf, edge_uf))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum EndpointMatch {
    Direct,
    Reversed,
    Closed,
}

#[derive(Clone, Copy)]
struct KeyedEndpoints {
    ids: [u64; 2],
    keys: [[i64; 3]; 2],
}

impl KeyedEndpoints {
    fn correspondence(self, other: Self) -> Option<EndpointMatch> {
        match (self.ids[0] == self.ids[1], other.ids[0] == other.ids[1]) {
            (true, true) if self.keys == other.keys => Some(EndpointMatch::Closed),
            (false, false) if self.keys == other.keys => Some(EndpointMatch::Direct),
            (false, false) if self.keys == [other.keys[1], other.keys[0]] => {
                Some(EndpointMatch::Reversed)
            }
            _ => None,
        }
    }
}

/// Closed edges may reference the same vertex twice, but distinct vertices
/// in one quantization cell cannot be welded unambiguously.
fn keyed_edge_vertices(
    edge: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<KeyedEndpoints> {
    let ids = edge_vertices(edge, entities, index)?;
    let keys = [
        point_key(vertex_point(ids[0], entities, index)?)?,
        point_key(vertex_point(ids[1], entities, index)?)?,
    ];
    if keys[0] == keys[1] && ids[0] != ids[1] {
        return None;
    }
    Some(KeyedEndpoints { ids, keys })
}

/// A circle's parameter grows around its placement axis. `EDGE_CURVE`'s
/// `same_sense` flag specifies whether the topological traversal agrees.
fn circle_travel_axis(
    edge: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    let params = named_entity_parameters(edge, "EDGE_CURVE", entities, index)?;
    let geometry = entity_ref_value(params.get(3)?)?;
    let same_sense = logical_bool(params.get(4)?)?;
    let circle = named_entity_parameters(geometry, "CIRCLE", entities, index)?;
    let radius = numeric_value(circle.get(2)?)?;
    if !radius.is_finite() || radius <= 0.0 {
        return None;
    }
    let placement = entity_ref_value(circle.get(1)?)?;
    let (_, axis) = axis_location_and_axis(placement, entities, index)?;
    let normal = normalize(axis)?;
    Some(if same_sense {
        normal
    } else {
        normal.map(|value| -value)
    })
}

fn circle_direction_agreement(
    source: u64,
    target: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<bool> {
    let alignment = dot(
        circle_travel_axis(source, entities, index)?,
        circle_travel_axis(target, entities, index)?,
    );
    if alignment >= -OPPOSITE_DOT {
        Some(true)
    } else if alignment <= OPPOSITE_DOT {
        Some(false)
    } else {
        None
    }
}

fn oriented_edge_updates(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    plans: &[ComponentPlan],
    vertex_uf: &mut UnionFind,
    edge_uf: &mut UnionFind,
) -> Option<HashMap<u64, (u64, bool)>> {
    // Only live exterior loops need seam edge substitution. Rewriting the
    // soon-to-be-deleted interface loops would orphan their duplicate edges
    // before reachability GC and needlessly preserve dead support geometry.
    let mut retained_oes = HashSet::new();
    for plan in plans {
        for &face in &plan.retained_faces {
            retained_oes.extend(face_oriented_edges(face, entities, index)?);
        }
    }

    // Work out ORIENTED_EDGE replacements against the old edge endpoints.
    let mut oe_updates = HashMap::<u64, (u64, bool)>::new();
    for entity in entities {
        let id = entity_id(entity);
        if !retained_oes.contains(&id) {
            continue;
        }
        let Some(record) = simple_record(entity) else {
            continue;
        };
        if record.name != "ORIENTED_EDGE" {
            continue;
        }
        let edge = oriented_edge_element(record)?;
        let canonical = edge_uf.mapped(edge);
        if canonical == edge {
            continue;
        }

        let [v0, v1] = edge_vertices(edge, entities, index)?;
        let forward = oriented_edge_orientation(record)?;
        let (start, end) = if forward { (v0, v1) } else { (v1, v0) };
        let want = (vertex_uf.mapped(start), vertex_uf.mapped(end));

        let [c0, c1] = edge_vertices(canonical, entities, index)?;
        let got = (vertex_uf.mapped(c0), vertex_uf.mapped(c1));
        let orientation = if want == got && want.0 == want.1 {
            // Endpoints cannot distinguish the two traversal directions on a
            // closed edge. A transitive union must not turn an open edge
            // into a closed one, and only proven circular supports qualify.
            if v0 != v1 || c0 != c1 {
                return None;
            }
            forward == circle_direction_agreement(edge, canonical, entities, index)?
        } else if want == got {
            true
        } else if want == (got.1, got.0) {
            false
        } else {
            return None;
        };
        oe_updates.insert(id, (canonical, orientation));
    }

    Some(oe_updates)
}

fn rewrite_partition_edges(
    entities: &mut [EntityInstance],
    vertex_uf: &mut UnionFind,
    oe_updates: &HashMap<u64, (u64, bool)>,
) -> Option<()> {
    for entity in entities.iter_mut() {
        let id = entity_id(entity);
        let Some(record) = simple_record_mut(entity) else {
            continue;
        };
        match record.name.as_str() {
            "EDGE_CURVE" => rewrite_edge_vertices(record, vertex_uf)?,
            "ORIENTED_EDGE" => {
                if let Some(&(edge, orientation)) = oe_updates.get(&id) {
                    rewrite_oriented_edge(record, edge, orientation)?;
                }
            }
            _ => {}
        }
    }

    Some(())
}

#[derive(Default)]
struct PartitionEmission {
    old_style_to_new: HashMap<u64, u64>,
    old_solids: HashSet<u64>,
    old_styles: HashSet<u64>,
    rep_replacements: HashMap<u64, HashMap<u64, u64>>,
    stats: PartitionRecoveryStats,
}

impl PartitionEmission {
    fn emit(
        entities: &mut Vec<EntityInstance>,
        next_id: &mut u64,
        plans: &[ComponentPlan],
    ) -> Self {
        let mut result = Self::default();

        for plan in plans {
            let shell = push_simple(
                entities,
                next_id,
                "CLOSED_SHELL",
                vec![
                    Parameter::String("step-redox welded partition".to_string()),
                    Parameter::List(
                        plan.retained_faces
                            .iter()
                            .copied()
                            .map(entity_ref)
                            .collect(),
                    ),
                ],
            );
            let solid = push_simple(
                entities,
                next_id,
                "MANIFOLD_SOLID_BREP",
                vec![
                    Parameter::String("step-redox welded partition".to_string()),
                    entity_ref(shell),
                ],
            );
            let style = push_simple(
                entities,
                next_id,
                "STYLED_ITEM",
                vec![
                    Parameter::String(String::new()),
                    Parameter::List(
                        plan.style_assignment
                            .iter()
                            .copied()
                            .map(entity_ref)
                            .collect(),
                    ),
                    entity_ref(solid),
                ],
            );

            let map = result.rep_replacements.entry(plan.rep).or_default();
            for old in &plan.solids {
                map.insert(*old, solid);
                result.old_solids.insert(*old);
            }
            for old_style in &plan.old_styles {
                result.old_style_to_new.insert(*old_style, style);
                result.old_styles.insert(*old_style);
            }
            result.stats.components += 1;
            result.stats.solids_merged += plan.solids.len();
            result.stats.interfaces_removed += plan.interfaces.len();
        }

        result
    }

    fn retarget(&self, entities: &mut [EntityInstance]) -> Option<()> {
        let current_index = build_index(entities);
        for (rep, mapping) in &self.rep_replacements {
            replace_representation_items(
                indexed_entity_mut(*rep, entities, &current_index)?,
                mapping,
            )?;
        }

        for entity in entities.iter_mut() {
            let Some(record) = simple_record_mut(entity) else {
                continue;
            };
            if matches!(
                record.name.as_str(),
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION"
                    | "PRESENTATION_LAYER_ASSIGNMENT"
            ) {
                replace_and_dedup_direct_ref_lists(&mut record.parameter, &self.old_style_to_new);
            }
        }

        Some(())
    }

    fn finish(
        mut self,
        entities: &mut Vec<EntityInstance>,
        index_before: &HashMap<u64, usize>,
        refs_before: &ReferenceGraph,
    ) -> PartitionRecoveryStats {
        // Old solid descendants detached by seam welding may already be
        // orphans before the new solid roots are removed. Only those
        // descendants and obsolete style roots are eligible.
        let mut candidates = refs_before.descendant_closure(index_before, &self.old_solids);
        candidates.extend(self.old_styles.iter().copied());
        let delete =
            ReferenceGraph::new(entities).collect_detached_candidates(&candidates, HashSet::new());
        self.stats.styles_retargeted = self.old_styles.len();
        self.stats.entities_removed = delete.len();
        entities.retain(|entity| !delete.contains(&entity_id(entity)));
        self.stats
    }
}

fn apply_partition_recovery(
    entities: &mut Vec<EntityInstance>,
    plans: &[ComponentPlan],
) -> Option<PartitionRecoveryStats> {
    let index = build_index(entities);
    let refs_before = ReferenceGraph::new(entities);
    let mut next_id = entities
        .iter()
        .map(entity_id)
        .max()
        .unwrap_or(0)
        .checked_add(1)?;
    let required = u64::try_from(plans.len()).ok()?.checked_mul(3)?;
    next_id.checked_add(required)?;
    let (mut vertex_uf, mut edge_uf) = interface_unions(entities, &index, plans)?;
    let updates = oriented_edge_updates(entities, &index, plans, &mut vertex_uf, &mut edge_uf)?;
    rewrite_partition_edges(entities, &mut vertex_uf, &updates)?;
    let emission = PartitionEmission::emit(entities, &mut next_id, plans);
    emission.retarget(entities)?;
    Some(emission.finish(entities, &index, &refs_before))
}

fn face_signature(
    face: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<(FaceKey, [f64; 3])> {
    let record = simple_record(indexed_entity(face, entities, index)?)?;
    if record.name != "ADVANCED_FACE" {
        return None;
    }
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    if params.len() < 4 {
        return None;
    }

    let bounds = entity_ref_list(params.get(1)?)?;
    let plane = entity_ref_value(params.get(2)?)?;
    let same_sense = logical_bool(params.get(3)?)?;
    let (plane_axis, plane_d, raw_normal) = plane_key(plane, entities, index)?;
    let outward = if same_sense {
        raw_normal
    } else {
        raw_normal.map(|x| -x)
    };

    let mut bound_keys = Vec::new();
    for bound in bounds {
        bound_keys.push(bound_key(bound, entities, index)?);
    }
    bound_keys.sort();

    Some((
        FaceKey {
            plane_axis,
            plane_d,
            bounds: bound_keys,
        },
        outward,
    ))
}

fn bound_key(
    bound: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<BoundKey> {
    let entity = indexed_entity(bound, entities, index)?;
    let record = simple_record(entity)?;
    let kind = match record.name.as_str() {
        "FACE_OUTER_BOUND" => 0,
        "FACE_BOUND" => 1,
        _ => return None,
    };
    let loops = direct_refs_of_type(entity, entities, index, "EDGE_LOOP");
    if loops.len() != 1 {
        return None;
    }
    let loop_record = simple_record(indexed_entity(loops[0], entities, index)?)?;
    let Parameter::List(params) = &loop_record.parameter else {
        return None;
    };
    let oes = entity_ref_list(params.get(1)?)?;

    let mut edges = Vec::new();
    for oe in oes {
        let oe_record = simple_record(indexed_entity(oe, entities, index)?)?;
        let edge = oriented_edge_element(oe_record)?;
        edges.push(edge_key(edge, entities, index)?);
    }
    edges.sort();
    Some(BoundKey { kind, edges })
}

fn face_oriented_edges(
    face: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<Vec<u64>> {
    let face_record = simple_record(indexed_entity(face, entities, index)?)?;
    let Parameter::List(params) = &face_record.parameter else {
        return None;
    };
    let bounds = entity_ref_list(params.get(1)?)?;
    let mut out = Vec::new();
    for bound in bounds {
        let bound_entity = indexed_entity(bound, entities, index)?;
        let loops = direct_refs_of_type(bound_entity, entities, index, "EDGE_LOOP");
        if loops.len() != 1 {
            return None;
        }
        let loop_record = simple_record(indexed_entity(loops[0], entities, index)?)?;
        let Parameter::List(loop_params) = &loop_record.parameter else {
            return None;
        };
        out.extend(entity_ref_list(loop_params.get(1)?)?);
    }
    Some(out)
}

fn keyed_face_edges(
    face: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<BTreeMap<EdgeKey, (u64, u64)>> {
    let face_record = simple_record(indexed_entity(face, entities, index)?)?;
    let Parameter::List(params) = &face_record.parameter else {
        return None;
    };
    let bounds = entity_ref_list(params.get(1)?)?;
    let mut out = BTreeMap::new();

    for bound in bounds {
        let bound_entity = indexed_entity(bound, entities, index)?;
        let loops = direct_refs_of_type(bound_entity, entities, index, "EDGE_LOOP");
        if loops.len() != 1 {
            return None;
        }
        let loop_record = simple_record(indexed_entity(loops[0], entities, index)?)?;
        let Parameter::List(loop_params) = &loop_record.parameter else {
            return None;
        };
        let oes = entity_ref_list(loop_params.get(1)?)?;
        for oe in oes {
            let oe_record = simple_record(indexed_entity(oe, entities, index)?)?;
            let edge = oriented_edge_element(oe_record)?;
            let key = edge_key(edge, entities, index)?;
            // Repeated identical edge geometry inside one face would make the
            // seam correspondence ambiguous; skip rather than guess.
            if out.insert(key, (oe, edge)).is_some() {
                return None;
            }
        }
    }
    Some(out)
}

fn edge_key(
    edge: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<EdgeKey> {
    let [v0, v1] = edge_vertices(edge, entities, index)?;
    let mut ends = [
        point_key(vertex_point(v0, entities, index)?)?,
        point_key(vertex_point(v1, entities, index)?)?,
    ];
    if ends[1] < ends[0] {
        ends.swap(0, 1);
    }

    let edge_record = simple_record(indexed_entity(edge, entities, index)?)?;
    let Parameter::List(params) = &edge_record.parameter else {
        return None;
    };
    let geom = entity_ref_value(params.get(3)?)?;
    let geom_record = simple_record(indexed_entity(geom, entities, index)?)?;

    match geom_record.name.as_str() {
        "LINE" if v0 != v1 => Some(EdgeKey::Line { ends }),
        "CIRCLE" => {
            let Parameter::List(circle_params) = &geom_record.parameter else {
                return None;
            };
            let placement = entity_ref_value(circle_params.get(1)?)?;
            let radius = numeric_value(circle_params.get(2)?)?;
            if !radius.is_finite() || radius <= 0.0 {
                return None;
            }
            let (center, axis) = axis_location_and_axis(placement, entities, index)?;
            Some(EdgeKey::Circle {
                center: point_key(center)?,
                axis: direction_key(canonical_unit_direction(
                    axis,
                    DEFAULT_STEP_RECOVERY_TOLERANCES.source_brep_direction,
                )?)?,
                radius: rounded_f64_to_i64(radius / POINT_Q)?,
                ends,
            })
        }
        _ => None,
    }
}

fn plane_key(
    plane: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<([i64; 3], i64, [f64; 3])> {
    let record = simple_record(indexed_entity(plane, entities, index)?)?;
    if record.name != "PLANE" {
        return None;
    }
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    let placement = entity_ref_value(params.get(1)?)?;
    let (point, normal) = axis_location_and_axis(placement, entities, index)?;
    let raw = normalize(normal)?;
    let canonical = canonical_direction(raw);
    Some((
        direction_key(canonical)?,
        rounded_f64_to_i64(dot(canonical, point) / POINT_Q)?,
        raw,
    ))
}

fn axis_location_and_axis(
    placement: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<([f64; 3], [f64; 3])> {
    let record = simple_record(indexed_entity(placement, entities, index)?)?;
    if record.name != "AXIS2_PLACEMENT_3D" {
        return None;
    }
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    let point = cartesian_point(entity_ref_value(params.get(1)?)?, entities, index)?;
    let axis = direction_components(entity_ref_value(params.get(2)?)?, entities, index)?;
    Some((point, axis))
}

fn rewrite_edge_vertices(record: &mut Record, uf: &mut UnionFind) -> Option<()> {
    let Parameter::List(params) = &mut record.parameter else {
        return None;
    };
    if params.len() < 5 {
        return None;
    }
    let v0 = entity_ref_value(&params[1])?;
    let v1 = entity_ref_value(&params[2])?;
    params[1] = entity_ref(uf.mapped(v0));
    params[2] = entity_ref(uf.mapped(v1));
    Some(())
}

fn rewrite_oriented_edge(record: &mut Record, edge: u64, orientation: bool) -> Option<()> {
    let Parameter::List(params) = &mut record.parameter else {
        return None;
    };
    if params.len() < 5 {
        return None;
    }
    params[3] = entity_ref(edge);
    params[4] = Parameter::Enumeration(if orientation { "T" } else { "F" }.to_string());
    Some(())
}

fn representation_items(entities: &[EntityInstance]) -> HashMap<u64, Vec<u64>> {
    let mut out = HashMap::new();
    for entity in entities {
        let id = entity_id(entity);
        let Some(record) = simple_record(entity) else {
            continue;
        };
        if !record.name.contains("SHAPE_REPRESENTATION") {
            continue;
        }
        let Parameter::List(params) = &record.parameter else {
            continue;
        };
        let Some(items) = params.get(1).and_then(entity_ref_list) else {
            continue;
        };
        out.insert(id, items);
    }
    out
}

fn replace_representation_items(
    entity: &mut EntityInstance,
    mapping: &HashMap<u64, u64>,
) -> Option<()> {
    let record = simple_record_mut(entity)?;
    let Parameter::List(params) = &mut record.parameter else {
        return None;
    };
    let Parameter::List(items) = params.get_mut(1)? else {
        return None;
    };
    let mut out = Vec::new();
    let mut emitted = HashSet::new();
    for item in items.iter() {
        let old = entity_ref_value(item)?;
        if let Some(&new) = mapping.get(&old) {
            if emitted.insert(new) {
                out.push(entity_ref(new));
            }
        } else {
            out.push(entity_ref(old));
        }
    }
    *items = out;
    Some(())
}

fn replace_and_dedup_direct_ref_lists(param: &mut Parameter, mapping: &HashMap<u64, u64>) {
    match param {
        Parameter::List(items) => {
            let all_refs = !items.is_empty() && items.iter().all(|p| entity_ref_value(p).is_some());
            if all_refs {
                let mut seen = HashSet::new();
                let mut out = Vec::new();
                for old in items.iter().filter_map(entity_ref_value) {
                    let new = mapping.get(&old).copied().unwrap_or(old);
                    if seen.insert(new) {
                        out.push(entity_ref(new));
                    }
                }
                *items = out;
            } else {
                for item in items {
                    replace_and_dedup_direct_ref_lists(item, mapping);
                }
            }
        }
        Parameter::Typed { parameter, .. } => {
            replace_and_dedup_direct_ref_lists(parameter, mapping);
        }
        _ => {}
    }
}

fn direct_refs_of_type(
    entity: &EntityInstance,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    wanted: &str,
) -> Vec<u64> {
    let mut refs = Vec::new();
    visit_entity_refs(entity, &mut |id| {
        if indexed_entity(id, entities, index)
            .and_then(simple_record)
            .is_some_and(|record| record.name == wanted)
        {
            refs.push(id);
        }
    });
    refs
}

fn point_key(point: [f64; 3]) -> Option<[i64; 3]> { quantize_vec3(point, POINT_Q) }

fn direction_key(direction: [f64; 3]) -> Option<[i64; 3]> { quantize_vec3(direction, NORMAL_Q) }

fn normalize(v: [f64; 3]) -> Option<[f64; 3]> {
    normalize3(v, DEFAULT_STEP_RECOVERY_TOLERANCES.source_brep_direction)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn partition_keys_reject_out_of_range_geometry() {
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1.0e30, -1.0e30] {
            assert!(point_key([value, 0.0, 0.0]).is_none());
        }
    }

    #[test]
    fn canonical_axis_ignores_sign() -> anyhow::Result<()> {
        assert_eq!(
            direction_key(
                canonical_unit_direction([1.0, 0.0, 0.0], 1.0e-15)
                    .ok_or_else(|| anyhow::anyhow!("expected test value"))?
            ),
            direction_key(
                canonical_unit_direction([-1.0, 0.0, 0.0], 1.0e-15)
                    .ok_or_else(|| anyhow::anyhow!("expected test value"))?
            )
        );
        Ok(())
    }

    #[test]
    fn partition_welding_rejects_colliding_distinct_vertices() {
        let mut entities = Vec::new();
        let mut next = 1;
        let point = crate::step_entities::push_point(&mut entities, &mut next, [0.0; 3]);
        let make_vertex = |entities: &mut Vec<EntityInstance>, next: &mut u64| {
            push_simple(
                entities,
                next,
                "VERTEX_POINT",
                vec![Parameter::String(String::new()), entity_ref(point)],
            )
        };
        let first = make_vertex(&mut entities, &mut next);
        let second = make_vertex(&mut entities, &mut next);
        let make_edge = |entities: &mut Vec<EntityInstance>, next: &mut u64, end| {
            push_simple(
                entities,
                next,
                "EDGE_CURVE",
                vec![
                    Parameter::String(String::new()),
                    entity_ref(first),
                    entity_ref(end),
                    entity_ref(point),
                    Parameter::Enumeration("T".to_string()),
                ],
            )
        };
        let ambiguous = make_edge(&mut entities, &mut next, second);
        let closed = make_edge(&mut entities, &mut next, first);
        let index = build_index(&entities);
        assert!(keyed_edge_vertices(ambiguous, &entities, &index).is_none());
        assert_eq!(
            keyed_edge_vertices(closed, &entities, &index).map(|endpoints| endpoints.ids),
            Some([first, first])
        );
    }

    /// Minimal seam graph isolates the application transaction from recognition:
    /// each original solid owns an interface face and an exterior face. The
    /// second edge traverses the same endpoints in the opposite order.
    struct SeamSide {
        solid: u64,
        interface: u64,
        exterior: u64,
        exterior_use: u64,
        edge: u64,
        vertices: [u64; 2],
    }

    fn emit_seam_side(
        entities: &mut Vec<EntityInstance>,
        next: &mut u64,
        reverse: bool,
    ) -> SeamSide {
        let start = crate::step_entities::push_point(entities, next, [0.0; 3]);
        let end = crate::step_entities::push_point(entities, next, [1.0, 0.0, 0.0]);
        let vertices = [start, end].map(|point| {
            push_simple(
                entities,
                next,
                "VERTEX_POINT",
                vec![Parameter::String(String::new()), entity_ref(point)],
            )
        });
        let line = push_simple(
            entities,
            next,
            "LINE",
            vec![Parameter::String(String::new()), entity_ref(start)],
        );
        let ordered = if reverse {
            [vertices[1], vertices[0]]
        } else {
            vertices
        };
        let edge = push_simple(
            entities,
            next,
            "EDGE_CURVE",
            vec![
                Parameter::String(String::new()),
                entity_ref(ordered[0]),
                entity_ref(ordered[1]),
                entity_ref(line),
                Parameter::Enumeration("T".to_string()),
            ],
        );
        emit_seam_faces(entities, next, edge, vertices)
    }

    fn emit_seam_faces(
        entities: &mut Vec<EntityInstance>,
        next: &mut u64,
        edge: u64,
        vertices: [u64; 2],
    ) -> SeamSide {
        let make_face = |entities: &mut Vec<EntityInstance>, next: &mut u64| {
            let oriented = push_simple(
                entities,
                next,
                "ORIENTED_EDGE",
                vec![
                    Parameter::String(String::new()),
                    Parameter::Omitted,
                    Parameter::Omitted,
                    entity_ref(edge),
                    Parameter::Enumeration("T".to_string()),
                ],
            );
            let loop_id = push_simple(
                entities,
                next,
                "EDGE_LOOP",
                vec![
                    Parameter::String(String::new()),
                    Parameter::List(vec![entity_ref(oriented)]),
                ],
            );
            let bound = push_simple(
                entities,
                next,
                "FACE_OUTER_BOUND",
                vec![
                    Parameter::String(String::new()),
                    entity_ref(loop_id),
                    Parameter::Enumeration("T".to_string()),
                ],
            );
            let face = push_simple(
                entities,
                next,
                "ADVANCED_FACE",
                vec![
                    Parameter::String(String::new()),
                    Parameter::List(vec![entity_ref(bound)]),
                ],
            );
            (face, oriented)
        };
        let (interface, _) = make_face(entities, next);
        let (exterior, exterior_use) = make_face(entities, next);
        let shell = push_simple(
            entities,
            next,
            "CLOSED_SHELL",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![entity_ref(interface), entity_ref(exterior)]),
            ],
        );
        let solid = push_simple(
            entities,
            next,
            "MANIFOLD_SOLID_BREP",
            vec![Parameter::String(String::new()), entity_ref(shell)],
        );
        SeamSide {
            solid,
            interface,
            exterior,
            exterior_use,
            edge,
            vertices,
        }
    }

    #[test]
    fn partition_application_preserves_exterior_orientation_and_shared_references()
    -> anyhow::Result<()> {
        let mut entities = Vec::new();
        let mut next = 1;
        let left = emit_seam_side(&mut entities, &mut next, false);
        let right = emit_seam_side(&mut entities, &mut next, true);
        let rep = push_simple(
            &mut entities,
            &mut next,
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![entity_ref(left.solid), entity_ref(right.solid)]),
            ],
        );
        // An unrelated live consumer protects the duplicate vertex even after
        // all of its old edge uses have been welded.
        let protected = push_simple(
            &mut entities,
            &mut next,
            "PRESENTATION_LAYER_ASSIGNMENT",
            vec![
                Parameter::String(String::new()),
                entity_ref(right.vertices[0]),
            ],
        );
        let plan = ComponentPlan {
            solids: vec![left.solid, right.solid],
            interfaces: vec![Interface {
                a_solid: left.solid,
                b_solid: right.solid,
                a_face: left.interface,
                b_face: right.interface,
            }],
            retained_faces: vec![left.exterior, right.exterior],
            rep,
            style_assignment: Vec::new(),
            old_styles: Vec::new(),
        };
        // Failure on ID exhaustion must occur before any topology changes.
        let mut exhausted = entities.clone();
        let mut last_id = u64::MAX - 1;
        push_simple(&mut exhausted, &mut last_id, "DIRECTION", Vec::new());
        let original = exhausted.clone();
        assert!(apply_partition_recovery(&mut exhausted, std::slice::from_ref(&plan)).is_none());
        assert_eq!(exhausted, original);

        let stats = apply_partition_recovery(&mut entities, &[plan])
            .ok_or_else(|| anyhow::anyhow!("valid partition application rejected"))?;
        assert_eq!(stats.solids_merged, 2);
        assert_eq!(stats.interfaces_removed, 1);
        let index = build_index(&entities);
        for id in [
            left.solid,
            right.solid,
            left.interface,
            right.interface,
            right.edge,
            right.vertices[1],
        ] {
            assert!(!index.contains_key(&id), "obsolete entity {id} survived");
        }
        for id in [
            left.exterior,
            right.exterior,
            left.edge,
            right.vertices[0],
            protected,
        ] {
            assert!(index.contains_key(&id), "live entity {id} removed");
        }
        let oriented = simple_record(&entities[index[&right.exterior_use]])
            .ok_or_else(|| anyhow::anyhow!("exterior oriented edge missing"))?;
        assert_eq!(oriented_edge_element(oriented), Some(left.edge));
        assert_eq!(oriented_edge_orientation(oriented), Some(false));
        assert_eq!(representation_items(&entities)[&rep].len(), 1);
        for entity in &entities {
            visit_entity_refs(entity, &mut |id| {
                assert!(index.contains_key(&id), "dangling reference {id}");
            });
        }
        Ok(())
    }

    fn emit_circular_seam(
        entities: &mut Vec<EntityInstance>,
        next: &mut u64,
        axis: [f64; 3],
        sense: bool,
        closed: bool,
        reverse: bool,
    ) -> SeamSide {
        let center = crate::step_entities::push_point(entities, next, [0.0; 3]);
        let direction = push_simple(
            entities,
            next,
            "DIRECTION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(axis.into_iter().map(Parameter::Real).collect()),
            ],
        );
        let placement = push_simple(
            entities,
            next,
            "AXIS2_PLACEMENT_3D",
            vec![
                Parameter::String(String::new()),
                entity_ref(center),
                entity_ref(direction),
            ],
        );
        let circle = push_simple(
            entities,
            next,
            "CIRCLE",
            vec![
                Parameter::String(String::new()),
                entity_ref(placement),
                Parameter::Real(1.0),
            ],
        );
        let make_vertex = |entities: &mut Vec<EntityInstance>, next: &mut u64, coordinates| {
            let point = crate::step_entities::push_point(entities, next, coordinates);
            push_simple(
                entities,
                next,
                "VERTEX_POINT",
                vec![Parameter::String(String::new()), entity_ref(point)],
            )
        };
        let first = make_vertex(entities, next, [1.0, 0.0, 0.0]);
        let last = if closed {
            first
        } else {
            make_vertex(entities, next, [0.0, 1.0, 0.0])
        };
        let vertices = if reverse {
            [last, first]
        } else {
            [first, last]
        };
        let edge = push_simple(
            entities,
            next,
            "EDGE_CURVE",
            vec![
                Parameter::String(String::new()),
                entity_ref(vertices[0]),
                entity_ref(vertices[1]),
                entity_ref(circle),
                Parameter::Enumeration(if sense { "T" } else { "F" }.to_string()),
            ],
        );
        emit_seam_faces(entities, next, edge, vertices)
    }

    /// The signed travel direction matters for closed circles, and must
    /// agree with endpoint correspondence on an open arc.
    #[test]
    fn circular_partition_seams_require_matching_arcs_and_preserve_traversal() -> anyhow::Result<()>
    {
        for (closed, reverse, axis, sense, expected) in [
            (true, false, [0.0, 0.0, 1.0], true, Some(true)),
            (true, false, [0.0, 0.0, -1.0], true, Some(false)),
            (true, false, [0.0, 0.0, 1.0], false, Some(false)),
            (true, false, [0.0, 0.0, -1.0], false, Some(true)),
            (false, false, [0.0, 0.0, 1.0], true, Some(true)),
            (false, false, [0.0, 0.0, -1.0], true, None),
            (false, true, [0.0, 0.0, 1.0], true, None),
            (false, true, [0.0, 0.0, -1.0], true, Some(false)),
        ] {
            let mut entities = Vec::new();
            let mut next = 1;
            let source = emit_circular_seam(
                &mut entities,
                &mut next,
                [0.0, 0.0, 1.0],
                true,
                closed,
                false,
            );
            let target = emit_circular_seam(&mut entities, &mut next, axis, sense, closed, reverse);
            let plans = [ComponentPlan {
                solids: vec![source.solid, target.solid],
                interfaces: vec![Interface {
                    a_solid: source.solid,
                    b_solid: target.solid,
                    a_face: source.interface,
                    b_face: target.interface,
                }],
                retained_faces: vec![source.exterior, target.exterior],
                rep: 0,
                style_assignment: Vec::new(),
                old_styles: Vec::new(),
            }];
            let index = build_index(&entities);
            let unions = interface_unions(&entities, &index, &plans);
            if let Some(expected_orientation) = expected {
                let (mut vertex_uf, mut edge_uf) =
                    unions.ok_or_else(|| anyhow::anyhow!("matching circular seam rejected"))?;
                let updates =
                    oriented_edge_updates(&entities, &index, &plans, &mut vertex_uf, &mut edge_uf)
                        .ok_or_else(|| anyhow::anyhow!("circular seam orientation rejected"))?;
                assert_eq!(
                    updates.get(&target.exterior_use),
                    Some(&(source.edge, expected_orientation))
                );
            } else {
                assert!(unions.is_none(), "complementary arc accepted");
            }
        }
        Ok(())
    }

    #[test]
    fn union_find_handles_deep_descending_unions_iteratively() {
        let mut uf = UnionFind::default();
        for id in (1..=100_000).rev() {
            uf.union(id, id - 1);
        }
        assert_eq!(uf.find(100_000), 0);
        assert_eq!(uf.mapped(50_000), 0);
    }

    #[test]
    fn union_find_uses_stable_smallest_root() {
        let mut uf = UnionFind::default();
        uf.union(20, 10);
        uf.union(30, 20);
        assert_eq!(uf.find(30), 10);
        assert_eq!(uf.find(20), 10);
    }
}
