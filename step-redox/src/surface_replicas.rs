use crate::math3::{add, distance, norm, sub};
use crate::step_entities::{
    cartesian_point, direction_components, named_entity_parameters, number,
};
use crate::step_graph::{ReferenceGraph, build_index, entity_ref_value};
use crate::translated_replicas::{ReplicaEdits, ReplicaKind, TranslationCache};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::collections::{HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter};

const TRANSFORM_TOLERANCE_MM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.surface_replica_transform_mm;

#[derive(Debug, Default, Clone)]
pub struct SurfaceReplicaStats {
    pub families: usize,
    pub replicas: usize,
    pub plane_replicas: usize,
    pub cylinder_replicas: usize,
    pub transforms: usize,
    pub entities_removed: usize,
    pub max_transform_residual_mm: f64,
}

#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
enum SurfaceKind {
    Plane,
    Cylinder,
}

#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
struct SurfaceKey {
    kind: SurfaceKind,
    axis: [u64; 3],
    ref_direction: [u64; 3],
    scalar: Option<u64>,
}

#[derive(Debug)]
struct SurfaceInfo {
    id: u64,
    name: Parameter,
    placement_id: u64,
    origin: [f64; 3],
    key: SurfaceKey,
}

/// Factor translated analytic supports while leaving the fused B-rep topology
/// untouched. The first occurrence remains explicit; later occurrences become
/// `SURFACE_REPLICA` entities under translation-only operators.
///
/// Initial scope is intentionally narrow: `PLANE/CYLINDRICAL_SURFACE` only,
/// explicit `AXIS2_PLACEMENT_3D` axis/ref-direction, identical parameterization,
/// and face-only consumers. Anything ambiguous fails closed.
pub fn instance_translated_analytic_surfaces(
    entities: &mut Vec<EntityInstance>,
) -> SurfaceReplicaStats {
    let index = build_index(entities);
    let references = ReferenceGraph::new(entities);
    let mut groups = HashMap::<SurfaceKey, Vec<SurfaceInfo>>::new();
    for entity in entities.iter() {
        let Some(info) = parse_surface(entity, entities, &index, &references) else {
            continue;
        };
        groups.entry(info.key).or_default().push(info);
    }

    let mut groups = groups.into_values().collect::<Vec<_>>();
    for group in &mut groups {
        group.sort_by_key(|surface| surface.id);
    }
    groups.sort_by_key(|group| group.first().map_or(u64::MAX, |surface| surface.id));

    let mut stats = SurfaceReplicaStats::default();
    let mut transforms = TranslationCache::new(entities, TRANSFORM_TOLERANCE_MM);
    let mut edits = ReplicaEdits::default();
    let mut placement_roots = HashSet::new();
    for group in groups {
        instance_surface_group(
            group,
            entities,
            &mut transforms,
            &mut edits,
            &mut placement_roots,
            &mut stats,
        );
    }
    // Discover eligible old placement descendants from the pre-edit graph.
    edits.consider(references.descendant_closure(&index, &placement_roots));
    stats.transforms = transforms.emitted_count();
    stats.entities_removed = edits.apply(entities);
    stats
}

fn instance_surface_group(
    group: Vec<SurfaceInfo>,
    entities: &mut Vec<EntityInstance>,
    transforms: &mut TranslationCache,
    edits: &mut ReplicaEdits,
    placement_roots: &mut HashSet<u64>,
    stats: &mut SurfaceReplicaStats,
) {
    let mut group = group.into_iter();
    let Some(canonical) = group.next() else {
        return;
    };
    let mut accepted = false;
    for target in group {
        let delta = sub(target.origin, canonical.origin);
        if norm(delta) <= TRANSFORM_TOLERANCE_MM {
            continue;
        }
        let Some((transform, residual)) =
            transforms.resolve(entities, &target.name, delta, |actual| {
                let deviation = distance(actual, delta);
                let placement_error = distance(add(canonical.origin, actual), target.origin);
                (deviation <= TRANSFORM_TOLERANCE_MM && placement_error <= TRANSFORM_TOLERANCE_MM)
                    .then_some(deviation.max(placement_error))
            })
        else {
            continue;
        };
        stats.max_transform_residual_mm = stats.max_transform_residual_mm.max(residual);
        placement_roots.insert(target.placement_id);
        edits.replace(
            ReplicaKind::Surface,
            target.id,
            target.name,
            canonical.id,
            transform,
        );
        stats.replicas += 1;
        match target.key.kind {
            SurfaceKind::Plane => stats.plane_replicas += 1,
            SurfaceKind::Cylinder => stats.cylinder_replicas += 1,
        }
        accepted = true;
    }
    stats.families += usize::from(accepted);
}

fn parse_surface(
    entity: &EntityInstance,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    references: &ReferenceGraph,
) -> Option<SurfaceInfo> {
    let EntityInstance::Simple { id, record } = entity else {
        return None;
    };

    let kind = match record.name.as_str() {
        "PLANE" => SurfaceKind::Plane,
        "CYLINDRICAL_SURFACE" => SurfaceKind::Cylinder,
        _ => return None,
    };

    if !references.references_only_in_slot(
        *id,
        entities,
        index,
        &["ADVANCED_FACE", "FACE_SURFACE"],
        2,
    ) {
        return None;
    }

    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    let name = params.first()?.clone();
    let placement_id = entity_ref_value(params.get(1)?)?;
    let place_params =
        named_entity_parameters(placement_id, "AXIS2_PLACEMENT_3D", entities, index)?;
    let origin_id = entity_ref_value(place_params.get(1)?)?;
    let axis_id = entity_ref_value(place_params.get(2)?)?;
    let ref_id = entity_ref_value(place_params.get(3)?)?;
    let origin = cartesian_point(origin_id, entities, index)?;
    if !origin.iter().all(|value| value.is_finite()) {
        return None;
    }
    let axis = direction(axis_id, entities, index)?;
    let ref_direction = direction(ref_id, entities, index)?;

    let scalar = match kind {
        SurfaceKind::Plane => None,
        SurfaceKind::Cylinder => {
            let radius = number(params.get(2)?)?;
            if !radius.is_finite() || radius <= 0.0 {
                return None;
            }
            Some(canonical_bits(radius))
        }
    };

    Some(SurfaceInfo {
        id: *id,
        name,
        placement_id,
        origin,
        key: SurfaceKey {
            kind,
            axis: axis.map(canonical_bits),
            ref_direction: ref_direction.map(canonical_bits),
            scalar,
        },
    })
}

fn direction(
    id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    let values = direction_components(id, entities, index)?;
    values
        .iter()
        .all(|value| value.is_finite())
        .then_some(values)
}

fn canonical_bits(value: f64) -> u64 { if value == 0.0 { 0 } else { value.to_bits() } }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step_graph::simple_record;
    use step_p21::ast::{Name, Record};

    fn reference(id: u64) -> Parameter { Parameter::Ref(Name::Entity(id)) }

    fn simple(id: u64, name: &str, params: Vec<Parameter>) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: name.to_string(),
                parameter: Parameter::List(params),
            },
        }
    }

    fn point(id: u64, xyz: [f64; 3]) -> EntityInstance {
        simple(
            id,
            "CARTESIAN_POINT",
            vec![
                Parameter::String(String::new()),
                Parameter::List(xyz.into_iter().map(Parameter::Real).collect()),
            ],
        )
    }

    fn direction_entity(id: u64, xyz: [f64; 3]) -> EntityInstance {
        simple(
            id,
            "DIRECTION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(xyz.into_iter().map(Parameter::Real).collect()),
            ],
        )
    }

    fn placement(id: u64, point: u64, axis: u64, ref_direction: u64) -> EntityInstance {
        simple(
            id,
            "AXIS2_PLACEMENT_3D",
            vec![
                Parameter::String(String::new()),
                reference(point),
                reference(axis),
                reference(ref_direction),
            ],
        )
    }

    fn cylinder(id: u64, placement: u64, radius: f64) -> EntityInstance {
        simple(
            id,
            "CYLINDRICAL_SURFACE",
            vec![
                Parameter::String(String::new()),
                reference(placement),
                Parameter::Real(radius),
            ],
        )
    }

    fn face(id: u64, support: u64) -> EntityInstance {
        simple(
            id,
            "ADVANCED_FACE",
            vec![
                Parameter::String(String::new()),
                Parameter::List(Vec::new()),
                reference(support),
                Parameter::Enumeration("T".to_string()),
            ],
        )
    }

    #[test]
    fn translated_cylinders_become_surface_replicas() -> anyhow::Result<()> {
        let mut entities = vec![
            direction_entity(1, [0.0, 0.0, 1.0]),
            direction_entity(2, [1.0, 0.0, 0.0]),
            point(3, [0.0, 0.0, 0.0]),
            point(4, [2.54, 0.0, 0.0]),
            placement(5, 3, 1, 2),
            placement(6, 4, 1, 2),
            cylinder(7, 5, 0.7),
            cylinder(8, 6, 0.7),
            face(9, 7),
            face(10, 8),
        ];
        let stats = instance_translated_analytic_surfaces(&mut entities);
        assert_eq!(stats.families, 1);
        assert_eq!(stats.replicas, 1);
        assert_eq!(stats.cylinder_replicas, 1);
        assert_eq!(stats.transforms, 1);
        let index = build_index(&entities);
        let replica = simple_record(&entities[index[&8]])
            .ok_or_else(|| anyhow::anyhow!("expected replica record"))?;
        assert_eq!(replica.name, "SURFACE_REPLICA");
        let Parameter::List(params) = &replica.parameter else {
            anyhow::bail!("expected replica params");
        };
        assert_eq!(entity_ref_value(&params[1]), Some(7));
        Ok(())
    }

    #[test]
    fn differing_parameterization_is_not_grouped() {
        let mut entities = vec![
            direction_entity(1, [0.0, 0.0, 1.0]),
            direction_entity(2, [1.0, 0.0, 0.0]),
            direction_entity(11, [0.0, 1.0, 0.0]),
            point(3, [0.0, 0.0, 0.0]),
            point(4, [2.54, 0.0, 0.0]),
            placement(5, 3, 1, 2),
            placement(6, 4, 1, 11),
            cylinder(7, 5, 0.7),
            cylinder(8, 6, 0.7),
            face(9, 7),
            face(10, 8),
        ];
        let stats = instance_translated_analytic_surfaces(&mut entities);
        assert_eq!(stats.replicas, 0);
    }

    #[test]
    fn face_support_in_the_wrong_parameter_slot_is_not_replaced() {
        let mut entities = vec![
            direction_entity(1, [0.0, 0.0, 1.0]),
            direction_entity(2, [1.0, 0.0, 0.0]),
            point(3, [0.0, 0.0, 0.0]),
            point(4, [2.54, 0.0, 0.0]),
            placement(5, 3, 1, 2),
            placement(6, 4, 1, 2),
            cylinder(7, 5, 0.7),
            cylinder(8, 6, 0.7),
            face(9, 7),
            face(10, 8),
            simple(
                11,
                "ADVANCED_FACE",
                vec![
                    Parameter::String(String::new()),
                    Parameter::List(vec![reference(8)]),
                    reference(7),
                    Parameter::Enumeration("T".to_owned()),
                ],
            ),
        ];
        let stats = instance_translated_analytic_surfaces(&mut entities);
        assert_eq!(stats.replicas, 0);
    }

    #[test]
    fn non_face_consumer_fails_closed() {
        let mut entities = vec![
            direction_entity(1, [0.0, 0.0, 1.0]),
            direction_entity(2, [1.0, 0.0, 0.0]),
            point(3, [0.0, 0.0, 0.0]),
            point(4, [2.54, 0.0, 0.0]),
            placement(5, 3, 1, 2),
            placement(6, 4, 1, 2),
            cylinder(7, 5, 0.7),
            cylinder(8, 6, 0.7),
            face(9, 7),
            face(10, 8),
            simple(
                11,
                "PCURVE",
                vec![Parameter::String(String::new()), reference(8), reference(7)],
            ),
        ];
        let stats = instance_translated_analytic_surfaces(&mut entities);
        assert_eq!(stats.replicas, 0);
    }
}
