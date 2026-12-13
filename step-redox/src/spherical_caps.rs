use crate::brep::{
    append_refs_to_list_param, face_edge_curves, face_sense, face_surface, manifold_shell,
    matching_plane_bound, ref_list_param, remove_refs_from_list_param, toggle_tf,
};
use crate::instances::collect_styles_by_target;
use crate::shape_identity::face_topology_signature;
use crate::step_entities::{
    cartesian_point, entity_ref, number, patch_presentation_lists, push_point, push_simple,
    representation_items_and_context,
};
use crate::step_graph::{
    ReferenceGraph, build_index, entity_id, entity_ref_value, indexed_entity,
    indexed_entity_ordinal, simple_record,
};
use monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
use std::collections::{BTreeMap, HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter};

#[derive(Debug, Default, Clone)]
pub struct SphericalCapStats {
    pub arrays: usize,
    pub instances: usize,
    pub entities_removed: usize,
    pub styles_replaced: usize,
}

#[derive(Debug, Clone)]
struct CapFeature {
    faces: [u64; 2],
    interface_bound: u64,
    interface_loop: u64,
    center: [f64; 3],
    topology_key: String,
    style_assignments: Vec<u64>,
    bound_orientation: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FaceSurfaceKind {
    Plane,
    Sphere,
    Other,
}

#[derive(Debug, Clone, Copy)]
struct CapSourceFrame {
    z_dir: u64,
    x_dir: u64,
    origin_axis: u64,
    rep_map: u64,
}

#[derive(Default)]
struct CapRewriteState {
    next_id: u64,
    candidate_roots: HashSet<u64>,
    old_styles_to_remove: HashSet<u64>,
    new_style_ids: Vec<u64>,
    stats: SphericalCapStats,
}

pub fn instance_planar_spherical_caps(entities: &mut Vec<EntityInstance>) -> SphericalCapStats {
    if entities.is_empty() {
        return SphericalCapStats::default();
    }

    let index = build_index(entities);
    let styles_by_target = collect_styles_by_target(entities);
    let representation_ids = entities
        .iter()
        .filter_map(|entity| match entity {
            EntityInstance::Simple { id, record }
                if record.name == "ADVANCED_BREP_SHAPE_REPRESENTATION" =>
            {
                Some(*id)
            }
            _ => None,
        })
        .collect::<Vec<_>>();

    let Some(next_id) = entities
        .iter()
        .map(entity_id)
        .max()
        .and_then(|id| id.checked_add(1))
    else {
        return SphericalCapStats::default();
    };
    let mut state = CapRewriteState {
        next_id,
        ..CapRewriteState::default()
    };

    for representation_id in representation_ids {
        let Some(rep_idx) = indexed_entity_ordinal(representation_id, entities, &index) else {
            continue;
        };
        let Some((item_ids, context_id)) = representation_items_and_context(&entities[rep_idx])
        else {
            continue;
        };

        let solid_ids = item_ids
            .into_iter()
            .filter(|id| is_manifold_solid(*id, entities, &index))
            .collect::<Vec<_>>();
        for solid_id in solid_ids {
            let Some(shell_id) = manifold_shell(solid_id, entities, &index) else {
                continue;
            };
            let Some(shell_faces) = ref_list_param(shell_id, 1, entities, &index) else {
                continue;
            };
            if shell_faces.len() < 16 {
                continue;
            }

            let families = discover_cap_families(&shell_faces, entities, &index, &styles_by_target);
            for (plane_face, mut features) in families {
                if state.prepare_cap_family(
                    plane_face,
                    &mut features,
                    CapFamilyTarget {
                        shell_id,
                        rep_idx,
                        context_id,
                    },
                    entities,
                    &index,
                    &styles_by_target,
                ) {
                    state.stats.arrays += 1;
                    state.stats.instances += features.len();
                }
            }
        }
    }

    if state.stats.arrays == 0 {
        return state.stats;
    }

    patch_presentation_lists(entities, &state.old_styles_to_remove, &state.new_style_ids);
    collect_replaced_cap_geometry(entities, &mut state);
    state.stats
}

fn is_manifold_solid(id: u64, entities: &[EntityInstance], index: &HashMap<u64, usize>) -> bool {
    indexed_entity(id, entities, index)
        .and_then(simple_record)
        .is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
}

fn shell_face_surface_kinds(
    shell_faces: &[u64],
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> HashMap<u64, FaceSurfaceKind> {
    shell_faces
        .iter()
        .copied()
        .map(|face| {
            let kind = face_surface(face, entities, index)
                .and_then(|surface| indexed_entity(surface, entities, index))
                .and_then(simple_record)
                .map_or(FaceSurfaceKind::Other, |record| {
                    match record.name.as_str() {
                        "PLANE" => FaceSurfaceKind::Plane,
                        "SPHERICAL_SURFACE" => FaceSurfaceKind::Sphere,
                        _ => FaceSurfaceKind::Other,
                    }
                });
            (face, kind)
        })
        .collect()
}

struct CapInterface {
    faces: [u64; 2],
    plane: u64,
    edges: HashSet<u64>,
}

struct CapTopology {
    surface_kinds: HashMap<u64, FaceSurfaceKind>,
    face_edges: HashMap<u64, HashSet<u64>>,
    edge_faces: HashMap<u64, Vec<u64>>,
}

impl CapTopology {
    fn new(shell_faces: &[u64], entities: &[EntityInstance], index: &HashMap<u64, usize>) -> Self {
        let surface_kinds = shell_face_surface_kinds(shell_faces, entities, index);
        let mut face_edges = HashMap::with_capacity(shell_faces.len());
        let mut edge_faces = HashMap::<u64, Vec<u64>>::new();
        for &face in shell_faces {
            let Some(edges) = face_edge_curves(face, entities, index) else {
                continue;
            };
            for &edge in &edges {
                edge_faces.entry(edge).or_default().push(face);
            }
            face_edges.insert(face, edges);
        }
        Self {
            surface_kinds,
            face_edges,
            edge_faces,
        }
    }

    fn cap_interface(&self, face: u64, seen: &HashSet<u64>) -> Option<CapInterface> {
        let edges = self
            .face_edges
            .get(&face)
            .filter(|edges| edges.len() == 3)?;
        let neighbors = neighbors_of_kind(
            face,
            edges,
            &self.edge_faces,
            &self.surface_kinds,
            FaceSurfaceKind::Sphere,
        );
        let [sibling] = neighbors.as_slice() else {
            return None;
        };
        let sibling = *sibling;
        if seen.contains(&sibling) {
            return None;
        }
        let sibling_edges = self
            .face_edges
            .get(&sibling)
            .filter(|edges| edges.len() == 3)?;
        if edges.intersection(sibling_edges).count() != 2 {
            return None;
        }
        let interface = edges
            .symmetric_difference(sibling_edges)
            .copied()
            .collect::<HashSet<_>>();
        let mut plane_neighbors = HashSet::new();
        for edge in &interface {
            for &neighbor in self.edge_faces.get(edge).into_iter().flatten() {
                if neighbor != face
                    && neighbor != sibling
                    && self.surface_kinds.get(&neighbor) == Some(&FaceSurfaceKind::Plane)
                {
                    plane_neighbors.insert(neighbor);
                }
            }
        }
        let &plane = plane_neighbors
            .iter()
            .next()
            .filter(|_| plane_neighbors.len() == 1)?;
        Some(CapInterface {
            faces: [face, sibling],
            plane,
            edges: interface,
        })
    }
}

fn discover_cap_families(
    shell_faces: &[u64],
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    styles_by_target: &HashMap<u64, Vec<crate::instances::StyleRef>>,
) -> BTreeMap<u64, Vec<CapFeature>> {
    let topology = CapTopology::new(shell_faces, entities, index);
    let mut sphere_faces = shell_faces
        .iter()
        .copied()
        .filter(|face| topology.surface_kinds.get(face) == Some(&FaceSurfaceKind::Sphere))
        .collect::<Vec<_>>();
    if sphere_faces.len() < 16 {
        return BTreeMap::new();
    }
    sphere_faces.sort_unstable();
    let mut seen_spheres = HashSet::new();
    let mut by_plane = BTreeMap::<u64, Vec<CapFeature>>::new();
    for face in sphere_faces {
        if seen_spheres.contains(&face) {
            continue;
        }
        let Some(interface) = topology.cap_interface(face, &seen_spheres) else {
            continue;
        };
        let Some(feature) = prove_cap_feature(&interface, entities, index, styles_by_target) else {
            continue;
        };
        seen_spheres.extend(feature.faces);
        by_plane.entry(interface.plane).or_default().push(feature);
    }
    by_plane
}

fn prove_cap_feature(
    interface: &CapInterface,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    styles_by_target: &HashMap<u64, Vec<crate::instances::StyleRef>>,
) -> Option<CapFeature> {
    let mut faces = interface.faces;
    let (interface_bound, interface_loop, bound_orientation) =
        matching_plane_bound(interface.plane, &interface.edges, entities, index)?;
    let center = spherical_face_center(faces[0], entities, index)?;
    let other_center = spherical_face_center(faces[1], entities, index)?;
    if !same_point(center, other_center) {
        return None;
    }
    let [first, second] = faces.map(|id| face_topology_signature(id, entities, index, center, 0));
    // Keep the canonical signature order independent of the source face order.
    let mut signatures = [first?, second?];
    signatures.sort();
    let style_assignments = single_face_style(faces[0], styles_by_target)?;
    if style_assignments != single_face_style(faces[1], styles_by_target)? {
        return None;
    }
    faces.sort_unstable();
    Some(CapFeature {
        faces,
        interface_bound,
        interface_loop,
        center,
        topology_key: signatures.join("||"),
        style_assignments,
        bound_orientation,
    })
}

fn neighbors_of_kind(
    face: u64,
    edges: &HashSet<u64>,
    edge_faces: &HashMap<u64, Vec<u64>>,
    surface_kinds: &HashMap<u64, FaceSurfaceKind>,
    kind: FaceSurfaceKind,
) -> Vec<u64> {
    let mut neighbors = HashSet::new();
    for edge in edges {
        for &neighbor in edge_faces.get(edge).into_iter().flatten() {
            if neighbor != face && surface_kinds.get(&neighbor) == Some(&kind) {
                neighbors.insert(neighbor);
            }
        }
    }
    let mut neighbors = neighbors.into_iter().collect::<Vec<_>>();
    neighbors.sort_unstable();
    neighbors
}

#[derive(Clone, Copy)]
struct CapFamilyTarget {
    shell_id: u64,
    rep_idx: usize,
    context_id: u64,
}

struct CapFamilyEdit {
    shell_index: usize,
    plane_index: usize,
    rep_index: usize,
    shell: EntityInstance,
    plane: EntityInstance,
    representation: EntityInstance,
    plane_surface: u64,
    plane_sense: String,
}

impl CapFamilyEdit {
    fn prove(
        plane_face: u64,
        features: &[CapFeature],
        target: CapFamilyTarget,
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
    ) -> Option<Self> {
        let canonical = features.first()?;
        if features.len() < 8
            || features.iter().any(|feature| {
                feature.topology_key != canonical.topology_key
                    || feature.style_assignments != canonical.style_assignments
                    || feature.bound_orientation != canonical.bound_orientation
            })
        {
            return None;
        }
        let bound_ids = features
            .iter()
            .map(|feature| feature.interface_bound)
            .collect::<HashSet<_>>();
        let sphere_ids = features
            .iter()
            .flat_map(|feature| feature.faces)
            .collect::<HashSet<_>>();
        if bound_ids.len() != features.len()
            || features.len().checked_mul(2) != Some(sphere_ids.len())
        {
            return None;
        }
        let plane_surface = face_surface(plane_face, entities, index)?;
        if simple_record(indexed_entity(plane_surface, entities, index)?)?.name != "PLANE" {
            return None;
        }
        let plane_sense = face_sense(plane_face, entities, index)?;
        if !matches!(plane_sense.as_str(), "T" | "F")
            || !matches!(canonical.bound_orientation.as_str(), "T" | "F")
        {
            return None;
        }
        let plane_bounds = ref_list_param(plane_face, 1, entities, index)?;
        let shell_faces = ref_list_param(target.shell_id, 1, entities, index)?;
        if !bound_ids.iter().all(|bound| plane_bounds.contains(bound))
            || !sphere_ids.iter().all(|face| shell_faces.contains(face))
        {
            return None;
        }
        let shell_index = indexed_entity_ordinal(target.shell_id, entities, index)?;
        let plane_index = indexed_entity_ordinal(plane_face, entities, index)?;
        let rep_index = target.rep_idx;
        if shell_index == plane_index || shell_index == rep_index || plane_index == rep_index {
            return None;
        }
        let mut shell = entities.get(shell_index)?.clone();
        let mut plane = entities.get(plane_index)?.clone();
        let representation = entities.get(rep_index)?.clone();
        if !remove_refs_from_list_param(&mut shell, 1, &sphere_ids)
            || !remove_refs_from_list_param(&mut plane, 1, &bound_ids)
        {
            return None;
        }
        Some(Self {
            shell_index,
            plane_index,
            rep_index,
            shell,
            plane,
            representation,
            plane_surface,
            plane_sense,
        })
    }

    fn commit(self, entities: &mut Vec<EntityInstance>, staged: Vec<EntityInstance>) {
        entities[self.shell_index] = self.shell;
        entities[self.plane_index] = self.plane;
        entities[self.rep_index] = self.representation;
        entities.extend(staged);
    }
}

impl CapRewriteState {
    fn prepare_cap_family(
        &mut self,
        plane_face: u64,
        features: &mut [CapFeature],
        target: CapFamilyTarget,
        entities: &mut Vec<EntityInstance>,
        index: &HashMap<u64, usize>,
        styles_by_target: &HashMap<u64, Vec<crate::instances::StyleRef>>,
    ) -> bool {
        features.sort_by_key(|feature| feature.faces);
        let Some(mut edit) = CapFamilyEdit::prove(plane_face, features, target, entities, index)
        else {
            return false;
        };
        let canonical = &features[0];
        // All geometry and list changes are prepared on detached records. An
        // invalid translation, exhausted ID range, or incompatible list must
        // leave the original shell and representation completely intact.
        let Some(count) = cap_emission_count(features.len()) else {
            return false;
        };
        if u64::try_from(count)
            .ok()
            .and_then(|count| self.next_id.checked_add(count))
            .is_none()
            || features.iter().any(|feature| {
                crate::math3::sub(feature.center, canonical.center)
                    .iter()
                    .any(|value| !value.is_finite())
            })
        {
            return false;
        }
        let mut staged = Vec::new();
        if staged.try_reserve_exact(count).is_err() || entities.try_reserve(count).is_err() {
            return false;
        }
        let mut next_id = self.next_id;
        let source = emit_cap_source(
            canonical,
            edit.plane_surface,
            &edit.plane_sense,
            target.context_id,
            &mut staged,
            &mut next_id,
        );
        let (mapped_ids, group_style_ids) =
            emit_cap_instances(features, canonical, source, &mut staged, &mut next_id);
        if !append_refs_to_list_param(&mut edit.representation, 1, &mapped_ids) {
            return false;
        }
        edit.commit(entities, staged);
        self.next_id = next_id;
        register_replaced_cap_roots(features, styles_by_target, self);
        self.new_style_ids.extend(group_style_ids);
        true
    }
}

/// Ten source entities, two entities for the canonical occurrence and
/// four for every translated occurrence.
fn cap_emission_count(features: usize) -> Option<usize> {
    features.checked_sub(1)?.checked_mul(4)?.checked_add(12)
}

fn emit_cap_source(
    canonical: &CapFeature,
    plane_surface: u64,
    plane_sense: &str,
    context_id: u64,
    entities: &mut Vec<EntityInstance>,
    next_id: &mut u64,
) -> CapSourceFrame {
    let z_dir = push_simple(
        entities,
        next_id,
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
        entities,
        next_id,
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
    let origin_point = push_point(entities, next_id, [0.0, 0.0, 0.0]);
    let origin_axis = push_simple(
        entities,
        next_id,
        "AXIS2_PLACEMENT_3D",
        vec![
            Parameter::String(String::new()),
            entity_ref(origin_point),
            entity_ref(z_dir),
            entity_ref(x_dir),
        ],
    );

    let ball_solid = emit_cap_solid(canonical, plane_surface, plane_sense, entities, next_id);
    let source_rep = push_simple(
        entities,
        next_id,
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
        vec![
            Parameter::String("step-redox spherical-cap source".to_string()),
            Parameter::List(vec![entity_ref(ball_solid), entity_ref(origin_axis)]),
            entity_ref(context_id),
        ],
    );
    let rep_map = push_simple(
        entities,
        next_id,
        "REPRESENTATION_MAP",
        vec![entity_ref(origin_axis), entity_ref(source_rep)],
    );
    CapSourceFrame {
        z_dir,
        x_dir,
        origin_axis,
        rep_map,
    }
}

fn emit_cap_solid(
    canonical: &CapFeature,
    plane_surface: u64,
    plane_sense: &str,
    entities: &mut Vec<EntityInstance>,
    next_id: &mut u64,
) -> u64 {
    let disk_bound = push_simple(
        entities,
        next_id,
        "FACE_OUTER_BOUND",
        vec![
            Parameter::String("NONE".to_string()),
            entity_ref(canonical.interface_loop),
            Parameter::Enumeration(toggle_tf(&canonical.bound_orientation)),
        ],
    );
    let disk_face = push_simple(
        entities,
        next_id,
        "ADVANCED_FACE",
        vec![
            Parameter::String("NONE".to_string()),
            Parameter::List(vec![entity_ref(disk_bound)]),
            entity_ref(plane_surface),
            Parameter::Enumeration(toggle_tf(plane_sense)),
        ],
    );
    let ball_shell = push_simple(
        entities,
        next_id,
        "CLOSED_SHELL",
        vec![
            Parameter::String("NONE".to_string()),
            Parameter::List(vec![
                entity_ref(canonical.faces[0]),
                entity_ref(canonical.faces[1]),
                entity_ref(disk_face),
            ]),
        ],
    );
    push_simple(
        entities,
        next_id,
        "MANIFOLD_SOLID_BREP",
        vec![
            Parameter::String("step-redox canonical spherical cap".to_string()),
            entity_ref(ball_shell),
        ],
    )
}

fn emit_cap_instances(
    features: &[CapFeature],
    canonical: &CapFeature,
    source: CapSourceFrame,
    entities: &mut Vec<EntityInstance>,
    next_id: &mut u64,
) -> (Vec<u64>, Vec<u64>) {
    let mut mapped_ids = Vec::with_capacity(features.len());
    let mut style_ids = Vec::with_capacity(features.len());
    for (feature_index, feature) in features.iter().enumerate() {
        let axis = if feature_index == 0 {
            source.origin_axis
        } else {
            let translation = [
                feature.center[0] - canonical.center[0],
                feature.center[1] - canonical.center[1],
                feature.center[2] - canonical.center[2],
            ];
            let point = push_point(entities, next_id, translation);
            push_simple(
                entities,
                next_id,
                "AXIS2_PLACEMENT_3D",
                vec![
                    Parameter::String(String::new()),
                    entity_ref(point),
                    entity_ref(source.z_dir),
                    entity_ref(source.x_dir),
                ],
            )
        };
        let mapped = push_simple(
            entities,
            next_id,
            "MAPPED_ITEM",
            vec![
                Parameter::String(String::new()),
                entity_ref(source.rep_map),
                entity_ref(axis),
            ],
        );
        let styled = push_simple(
            entities,
            next_id,
            "STYLED_ITEM",
            vec![
                Parameter::String("NONE".to_string()),
                Parameter::List(
                    canonical
                        .style_assignments
                        .iter()
                        .copied()
                        .map(entity_ref)
                        .collect(),
                ),
                entity_ref(mapped),
            ],
        );
        mapped_ids.push(mapped);
        style_ids.push(styled);
    }
    (mapped_ids, style_ids)
}

fn register_replaced_cap_roots(
    features: &[CapFeature],
    styles_by_target: &HashMap<u64, Vec<crate::instances::StyleRef>>,
    state: &mut CapRewriteState,
) {
    for feature in features {
        for face in feature.faces {
            state.candidate_roots.insert(face);
            for style in styles_by_target.get(&face).into_iter().flatten() {
                state.old_styles_to_remove.insert(style.id);
                state.candidate_roots.insert(style.id);
            }
        }
        state.candidate_roots.insert(feature.interface_bound);
    }
}

fn collect_replaced_cap_geometry(entities: &mut Vec<EntityInstance>, state: &mut CapRewriteState) {
    let index = build_index(entities);
    // The new source representation protects its canonical faces, and any
    // other surviving reference must protect its original entity as well.
    let delete =
        ReferenceGraph::new(entities).prunable_descendant_closure(&index, &state.candidate_roots);

    state.stats.styles_replaced = state
        .old_styles_to_remove
        .iter()
        .filter(|id| delete.contains(id))
        .count();
    state.stats.entities_removed = delete.len();
    entities.retain(|entity| !delete.contains(&entity_id(entity)));
}

fn spherical_face_center(
    face_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    let surface = face_surface(face_id, entities, index)?;
    let surface_record = simple_record(indexed_entity(surface, entities, index)?)?;
    if surface_record.name != "SPHERICAL_SURFACE" {
        return None;
    }
    let Parameter::List(surface_params) = &surface_record.parameter else {
        return None;
    };
    // Require a finite positive radius.
    let radius = number(surface_params.get(2)?)?;
    if !radius.is_finite() || radius <= 0.0 {
        return None;
    }
    let axis_id = entity_ref_value(surface_params.get(1)?)?;
    let axis_record = simple_record(indexed_entity(axis_id, entities, index)?)?;
    if axis_record.name != "AXIS2_PLACEMENT_3D" {
        return None;
    }
    let Parameter::List(axis_params) = &axis_record.parameter else {
        return None;
    };
    let point_id = entity_ref_value(axis_params.get(1)?)?;
    cartesian_point(point_id, entities, index)
}

fn single_face_style(
    face_id: u64,
    styles_by_target: &HashMap<u64, Vec<crate::instances::StyleRef>>,
) -> Option<Vec<u64>> {
    let styles = styles_by_target.get(&face_id)?;
    if styles.len() != 1 || styles[0].assignments.is_empty() {
        return None;
    }
    Some(styles[0].assignments.clone())
}

fn same_point(a: [f64; 3], b: [f64; 3]) -> bool {
    crate::math3::distance(a, b) <= NATIVE_STEP_RECOVERY_MM
}

#[cfg(test)]
mod tests {
    use super::*;

    struct CapFixture {
        entities: Vec<EntityInstance>,
        features: Vec<CapFeature>,
        target: CapFamilyTarget,
        plane: u64,
        next: u64,
    }

    fn cap_features_fixture(
        entities: &mut Vec<EntityInstance>,
        next: &mut u64,
        style: u64,
    ) -> Vec<CapFeature> {
        (0_u32..8)
            .map(|station| {
                let loop_id = push_simple(entities, next, "EDGE_LOOP", Vec::new());
                let bound = push_simple(
                    entities,
                    next,
                    "FACE_BOUND",
                    vec![
                        Parameter::String(String::new()),
                        entity_ref(loop_id),
                        Parameter::Enumeration("T".to_string()),
                    ],
                );
                let faces = std::array::from_fn(|_| {
                    push_simple(entities, next, "ADVANCED_FACE", Vec::new())
                });
                CapFeature {
                    faces,
                    interface_bound: bound,
                    interface_loop: loop_id,
                    center: [f64::from(station), 0.0, 0.0],
                    topology_key: "same topology".to_string(),
                    style_assignments: vec![style],
                    bound_orientation: "T".to_string(),
                }
            })
            .collect()
    }

    /// The geometry recognizer is tested independently. These records exercise
    /// the transactional emission stage using an already proven cap family.
    fn cap_fixture() -> CapFixture {
        let mut entities = Vec::new();
        let mut next = 1;
        let style = push_simple(
            &mut entities,
            &mut next,
            "PRESENTATION_STYLE_ASSIGNMENT",
            Vec::new(),
        );
        let surface = push_simple(&mut entities, &mut next, "PLANE", Vec::new());
        let context_id = push_simple(
            &mut entities,
            &mut next,
            "GEOMETRIC_REPRESENTATION_CONTEXT",
            Vec::new(),
        );
        let features = cap_features_fixture(&mut entities, &mut next, style);
        let plane = push_simple(
            &mut entities,
            &mut next,
            "ADVANCED_FACE",
            vec![
                Parameter::String(String::new()),
                Parameter::List(
                    features
                        .iter()
                        .map(|feature| entity_ref(feature.interface_bound))
                        .collect(),
                ),
                entity_ref(surface),
                Parameter::Enumeration("T".to_string()),
            ],
        );
        let shell_id = push_simple(
            &mut entities,
            &mut next,
            "CLOSED_SHELL",
            vec![
                Parameter::String(String::new()),
                Parameter::List(
                    features
                        .iter()
                        .flat_map(|feature| feature.faces)
                        .chain([plane])
                        .map(entity_ref)
                        .collect(),
                ),
            ],
        );
        let solid = push_simple(
            &mut entities,
            &mut next,
            "MANIFOLD_SOLID_BREP",
            vec![Parameter::String(String::new()), entity_ref(shell_id)],
        );
        let rep_idx = entities.len();
        push_simple(
            &mut entities,
            &mut next,
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![entity_ref(solid)]),
                entity_ref(context_id),
            ],
        );
        CapFixture {
            entities,
            features,
            target: CapFamilyTarget {
                shell_id,
                rep_idx,
                context_id,
            },
            plane,
            next,
        }
    }

    #[test]
    fn cap_family_emission_is_atomic_and_budget_matches_actual_entities() -> anyhow::Result<()> {
        let CapFixture {
            mut entities,
            mut features,
            target,
            plane,
            next,
        } = cap_fixture();
        let count =
            cap_emission_count(features.len()).ok_or_else(|| anyhow::anyhow!("invalid count"))?;
        let original = entities.clone();
        let index = build_index(&entities);
        let styles = HashMap::new();
        let mut state = CapRewriteState {
            next_id: u64::MAX - u64::try_from(count)? + 1,
            ..CapRewriteState::default()
        };
        assert!(!state.prepare_cap_family(
            plane,
            &mut features,
            target,
            &mut entities,
            &index,
            &styles
        ));
        assert_eq!(entities, original);
        assert!(state.candidate_roots.is_empty());

        state.next_id = next;
        let center = features[1].center;
        features[1].center = [f64::INFINITY, 0.0, 0.0];
        assert!(!state.prepare_cap_family(
            plane,
            &mut features,
            target,
            &mut entities,
            &index,
            &styles
        ));
        assert_eq!(entities, original);
        features[1].center = center;
        assert!(state.prepare_cap_family(
            plane,
            &mut features,
            target,
            &mut entities,
            &index,
            &styles
        ));
        assert_eq!(entities.len(), original.len() + count);
        assert_eq!(state.next_id, next + u64::try_from(count)?);
        assert_eq!(
            ref_list_param(target.shell_id, 1, &entities, &index),
            Some(vec![plane])
        );
        assert_eq!(
            ref_list_param(plane, 1, &entities, &index),
            Some(Vec::new())
        );

        // A live foreign consumer of a noncanonical face must not become a
        // dangling reference during replacement geometry garbage collection.
        let protected = features[1].faces[0];
        push_simple(
            &mut entities,
            &mut state.next_id,
            "PRESENTATION_LAYER_ASSIGNMENT",
            vec![entity_ref(protected)],
        );
        collect_replaced_cap_geometry(&mut entities, &mut state);
        let retained = build_index(&entities);
        assert!(retained.contains_key(&protected));
        assert!(!retained.contains_key(&features[1].faces[1]));
        for entity in &entities {
            crate::step_graph::visit_entity_refs(entity, &mut |id| {
                assert!(retained.contains_key(&id), "dangling reference {id}");
            });
        }
        Ok(())
    }

    #[test]
    fn common_cap_center_uses_native_recovery_accuracy() {
        assert!(same_point(
            [1.0, 2.0, 3.0],
            [1.0, 2.0, 0.5f64.mul_add(NATIVE_STEP_RECOVERY_MM, 3.0)]
        ));
        assert!(!same_point(
            [1.0, 2.0, 3.0],
            [1.0, 2.0, 2.0f64.mul_add(NATIVE_STEP_RECOVERY_MM, 3.0)]
        ));
    }
}
