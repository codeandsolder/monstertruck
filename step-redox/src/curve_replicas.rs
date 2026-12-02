use crate::math3::{add, distance, norm, sub};
use crate::numeric::quantize_vec3;
use crate::step_entities::cartesian_point;
use crate::step_graph::{build_index, entity_ref_value, simple_record};
use crate::step_identity::{IndexBucket, hash_parameter, parameters_equivalent};
use crate::translated_replicas::{ReplicaEdits, ReplicaKind, TranslationCache};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use step_p21::ast::{EntityInstance, Parameter};

const GEOMETRY_TOLERANCE_MM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.curve_replica_geometry_mm;
// Translation values are part of the actual replica transform. They must not
// be coalesced at the looser geometry-equivalence tolerance: doing so can move
// edge supports enough to break B-rep vertex/edge consistency.
const TRANSFORM_TOLERANCE_MM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.curve_replica_transform_mm;

#[derive(Debug, Default, Clone)]
pub struct CurveReplicaStats {
    pub families: usize,
    pub replicas: usize,
    pub direct_aliases: usize,
    pub transforms: usize,
    pub entities_removed: usize,
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone, Copy)]
struct CurvePole {
    id: u64,
    xyz: [f64; 3],
}

#[derive(Debug)]
struct CurveInfo {
    id: u64,
    name: Parameter,
    poles: Vec<CurvePole>,
}

/// Factor 3-D `B_SPLINE_CURVE_WITH_KNOTS` entities that differ only by one
/// translation.  Degree/knots/multiplicities/flags stay exact, so the curve
/// parameterization is unchanged.  Pole geometry is compared at 1e-5 mm.
pub fn instance_translated_bspline_curves(entities: &mut Vec<EntityInstance>) -> CurveReplicaStats {
    let groups = group_curves(entities);
    let mut stats = CurveReplicaStats::default();
    let mut transforms = TranslationCache::new(entities, TRANSFORM_TOLERANCE_MM);
    let mut edits = ReplicaEdits::default();
    for group in groups {
        instance_curve_group(group, entities, &mut transforms, &mut edits, &mut stats);
    }
    stats.transforms = transforms.emitted_count();
    stats.entities_removed = edits.apply(entities);
    stats
}

fn group_curves(entities: &[EntityInstance]) -> Vec<Vec<CurveInfo>> {
    let index = build_index(entities);
    let mut groups = Vec::<Vec<CurveInfo>>::new();
    let mut groups_by_hash = HashMap::<u64, IndexBucket>::new();

    for entity in entities {
        let Some((key_hash, info)) = parse_curve(entity, entities, &index) else {
            continue;
        };
        let matching_group = groups_by_hash.get(&key_hash).and_then(|candidates| {
            candidates.find(|group_index| {
                curve_keys_equal(&info, &groups[group_index][0], entities, &index)
            })
        });
        if let Some(group_index) = matching_group {
            groups[group_index].push(info);
        } else {
            let group_index = groups.len();
            match groups_by_hash.entry(key_hash) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(IndexBucket::one(group_index));
                }
                std::collections::hash_map::Entry::Occupied(mut entry) => {
                    entry.get_mut().push(group_index);
                }
            }
            groups.push(vec![info]);
        }
    }

    for group in &mut groups {
        group.sort_by_key(|curve| curve.id);
    }
    groups.sort_by_key(|group| group.first().map_or(u64::MAX, |curve| curve.id));
    groups
}

fn translation_residual(canonical: &CurveInfo, target: &CurveInfo, delta: [f64; 3]) -> Option<f64> {
    if target.poles.len() != canonical.poles.len() {
        return None;
    }
    let mut residual = 0.0_f64;
    for (source, destination) in canonical.poles.iter().zip(&target.poles) {
        let deviation = distance(add(source.xyz, delta), destination.xyz);
        if !deviation.is_finite() || deviation > GEOMETRY_TOLERANCE_MM {
            return None;
        }
        residual = residual.max(deviation);
    }
    Some(residual)
}

fn instance_curve_group(
    group: Vec<CurveInfo>,
    entities: &mut Vec<EntityInstance>,
    transforms: &mut TranslationCache,
    edits: &mut ReplicaEdits,
    stats: &mut CurveReplicaStats,
) {
    let mut group = group.into_iter();
    let Some(canonical) = group.next() else {
        return;
    };
    let mut accepted = false;
    for target in group {
        let delta = sub(target.poles[0].xyz, canonical.poles[0].xyz);
        // An approximate translation bucket never substitutes for proof of
        // the actual curve being emitted, including a zero-translation alias.
        let residual = if norm(delta) <= TRANSFORM_TOLERANCE_MM
            && let Some(residual) = translation_residual(&canonical, &target, [0.0; 3])
        {
            edits.alias(target.id, canonical.id);
            stats.direct_aliases += 1;
            residual
        } else {
            let Some((transform, residual)) =
                transforms.resolve(entities, &target.name, delta, |actual| {
                    translation_residual(&canonical, &target, actual)
                })
            else {
                continue;
            };
            edits.replace(
                ReplicaKind::Curve,
                target.id,
                target.name,
                canonical.id,
                transform,
            );
            stats.replicas += 1;
            residual
        };
        edits.consider(target.poles.iter().map(|pole| pole.id));
        stats.max_residual_mm = stats.max_residual_mm.max(residual);
        accepted = true;
    }
    stats.families += usize::from(accepted);
}

fn parse_curve(
    entity: &EntityInstance,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<(u64, CurveInfo)> {
    let EntityInstance::Simple { id, record } = entity else {
        return None;
    };
    if record.name != "B_SPLINE_CURVE_WITH_KNOTS" {
        return None;
    }
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    if params.len() != 9 {
        return None;
    }
    let Parameter::List(point_params) = params.get(2)? else {
        return None;
    };
    let poles: Option<Vec<CurvePole>> = point_params
        .iter()
        .map(|param| {
            let id = entity_ref_value(param)?;
            let xyz = cartesian_point(id, entities, index)?;
            Some(CurvePole { id, xyz })
        })
        .collect();
    let poles = poles?;
    if poles.len() < 2 {
        return None;
    }
    // Geometry class = exact non-pole parameters + relative pole positions
    // quantized to the global 1e-5 mm equivalence floor. Hash structurally and
    // verify equality inside each hash bucket, avoiding a serialized String key.
    let key_hash = curve_key_hash(params, &poles)?;

    Some((
        key_hash,
        CurveInfo {
            id: *id,
            name: params[0].clone(),
            poles,
        },
    ))
}

fn curve_key_hash(params: &[Parameter], poles: &[CurvePole]) -> Option<u64> {
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    for (index, param) in params.iter().enumerate() {
        if index == 0 || index == 2 {
            continue;
        }
        index.hash(&mut hasher);
        hash_parameter(param, &mut hasher);
    }
    poles.len().hash(&mut hasher);
    let origin = poles[0].xyz;
    for pole in poles {
        let relative = sub(pole.xyz, origin);
        quantize_vec3(relative, GEOMETRY_TOLERANCE_MM)?.hash(&mut hasher);
    }
    Some(hasher.finish())
}

fn curve_keys_equal(
    left: &CurveInfo,
    right: &CurveInfo,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> bool {
    if left.poles.len() != right.poles.len() {
        return false;
    }
    let Some(left_params) = curve_params(left.id, entities, index) else {
        return false;
    };
    let Some(right_params) = curve_params(right.id, entities, index) else {
        return false;
    };
    if left_params.len() != right_params.len()
        || left_params
            .iter()
            .zip(right_params)
            .enumerate()
            .any(|(index, (left, right))| {
                index != 0 && index != 2 && !parameters_equivalent(left, right)
            })
    {
        return false;
    }

    let left_origin = left.poles[0].xyz;
    let right_origin = right.poles[0].xyz;
    left.poles.iter().zip(&right.poles).all(|(left, right)| {
        let left = sub(left.xyz, left_origin);
        let right = sub(right.xyz, right_origin);
        quantize_vec3(left, GEOMETRY_TOLERANCE_MM)
            .is_some_and(|key| quantize_vec3(right, GEOMETRY_TOLERANCE_MM) == Some(key))
    })
}

fn curve_params<'a>(
    id: u64,
    entities: &'a [EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<&'a [Parameter]> {
    let record = simple_record(&entities[*index.get(&id)?])?;
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    Some(params)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step_entities::entity_ref;
    use step_p21::ast::Record;

    fn point(id: u64, xyz: [f64; 3]) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "CARTESIAN_POINT".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    Parameter::List(xyz.into_iter().map(Parameter::Real).collect()),
                ]),
            },
        }
    }

    fn curve(id: u64, points: [u64; 2]) -> EntityInstance { curve_with_degree(id, points, 1) }

    fn curve_with_degree(id: u64, points: [u64; 2], degree: i64) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "B_SPLINE_CURVE_WITH_KNOTS".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    Parameter::Integer(degree),
                    Parameter::List(points.into_iter().map(entity_ref).collect()),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::List(vec![Parameter::Integer(2), Parameter::Integer(2)]),
                    Parameter::List(vec![Parameter::Real(0.0), Parameter::Real(1.0)]),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                ]),
            },
        }
    }

    fn replica_origin(entities: &[EntityInstance], curve_id: u64) -> anyhow::Result<[f64; 3]> {
        let index = build_index(entities);
        let curve_index = index
            .get(&curve_id)
            .copied()
            .ok_or_else(|| anyhow::anyhow!("missing curve replica #{curve_id}"))?;
        let record = simple_record(&entities[curve_index])
            .ok_or_else(|| anyhow::anyhow!("curve replica #{curve_id} is not a simple record"))?;
        assert_eq!(record.name, "CURVE_REPLICA");
        let Parameter::List(params) = &record.parameter else {
            anyhow::bail!("replica parameters are not a list");
        };
        let transform_id = entity_ref_value(&params[2])
            .ok_or_else(|| anyhow::anyhow!("replica has no transformation reference"))?;
        let transform_index = index
            .get(&transform_id)
            .copied()
            .ok_or_else(|| anyhow::anyhow!("missing transform #{transform_id}"))?;
        let transform = simple_record(&entities[transform_index])
            .ok_or_else(|| anyhow::anyhow!("transform #{transform_id} is not a simple record"))?;
        assert_eq!(transform.name, "CARTESIAN_TRANSFORMATION_OPERATOR_3D");
        let Parameter::List(tparams) = &transform.parameter else {
            anyhow::bail!("transform parameters are not a list");
        };
        let origin_id = entity_ref_value(&tparams[5])
            .ok_or_else(|| anyhow::anyhow!("transform has no origin reference"))?;
        cartesian_point(origin_id, entities, &index)
            .ok_or_else(|| anyhow::anyhow!("missing transform origin point #{origin_id}"))
    }

    #[test]
    fn nonfinite_or_unrepresentable_pole_keys_are_not_interned() {
        for value in [f64::NAN, f64::INFINITY, 1e30] {
            let mut entities = vec![
                point(1, [0.0, 0.0, 0.0]),
                point(2, [value, 0.0, 0.0]),
                point(3, [0.0, 1.0, 0.0]),
                point(4, [value, 1.0, 0.0]),
                curve(10, [1, 2]),
                curve(20, [3, 4]),
            ];
            let stats = instance_translated_bspline_curves(&mut entities);
            assert_eq!(stats.replicas, 0);
            assert_eq!(stats.direct_aliases, 0);
        }
    }

    #[test]
    fn replica_transform_uses_parent_to_target_translation() -> anyhow::Result<()> {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [3.0, -2.0, 1.0]),
            point(4, [4.0, -2.0, 1.0]),
            curve(10, [1, 2]),
            curve(20, [3, 4]),
        ];
        let stats = instance_translated_bspline_curves(&mut entities);
        assert_eq!(stats.replicas, 1);
        assert_eq!(stats.direct_aliases, 0);
        assert_eq!(replica_origin(&entities, 20)?, [3.0, -2.0, 1.0]);
        Ok(())
    }

    #[test]
    fn translated_curves_with_different_parameters_do_not_share_a_family() {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [3.0, -2.0, 1.0]),
            point(4, [4.0, -2.0, 1.0]),
            curve_with_degree(10, [1, 2], 1),
            curve_with_degree(20, [3, 4], 2),
        ];
        let stats = instance_translated_bspline_curves(&mut entities);
        assert_eq!(stats.replicas, 0);
        assert_eq!(stats.direct_aliases, 0);
        assert_eq!(stats.families, 0);
    }

    #[test]
    fn sub_geometry_tolerance_translation_is_not_discarded() -> anyhow::Result<()> {
        let delta = 1.0e-8;
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [delta, 0.0, 0.0]),
            point(4, [1.0 + delta, 0.0, 0.0]),
            curve(10, [1, 2]),
            curve(20, [3, 4]),
        ];
        let stats = instance_translated_bspline_curves(&mut entities);
        assert_eq!(stats.direct_aliases, 0);
        assert_eq!(stats.replicas, 1);
        let got = replica_origin(&entities, 20)?;
        assert!((got[0] - delta).abs() <= 1.0e-15, "{got:?}");
        Ok(())
    }
}
