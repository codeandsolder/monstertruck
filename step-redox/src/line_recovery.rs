use crate::math3::{add, dot, norm, scale, sub};
use crate::numeric::quantize_vec3;
use crate::step_entities::{
    cartesian_point, entity_ref, entity_ref_list, integer_list, integer_value, numeric_list,
    push_simple, vertex_point,
};
use crate::step_graph::{ReferenceGraph, build_index, entity_id, entity_ref_value, simple_record};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::collections::{BTreeMap, HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter, Record};

const COLLINEAR_TOL: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.line_collinear;
const MONOTONIC_TOL: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.line_monotonic;
const DIRECTION_QUANTUM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.line_direction_quant;
const DIRECTION_ENDPOINT_TOL: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.line_endpoint_direction;
const DEGENERATE_CHORD2: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.line_degenerate_chord_squared;

#[derive(Debug, Default, Clone)]
pub struct LineRecoveryStats {
    pub curves_recovered: usize,
    pub direction_groups: usize,
    pub orphan_points_removed: usize,
}

#[derive(Debug)]
struct Candidate {
    id: u64,
    name: String,
    poles: Vec<u64>,
    endpoints: [[f64; 3]; 2],
    unit: [f64; 3],
    direction_key: [i64; 3],
}

#[derive(Debug)]
struct DirectionGroup {
    unit: [f64; 3],
    candidates: Vec<Candidate>,
}

pub fn recover_straight_bspline_lines(entities: &mut Vec<EntityInstance>) -> LineRecoveryStats {
    if !entities.iter().any(|entity| {
        simple_record(entity).is_some_and(|record| record.name == "B_SPLINE_CURVE_WITH_KNOTS")
    }) {
        return LineRecoveryStats::default();
    }
    let index = build_index(entities);
    let references = ReferenceGraph::new(entities);
    let groups = collect_direction_groups(entities, &index, &references);
    if groups.is_empty() {
        return LineRecoveryStats::default();
    }
    let Some(mut next_id) = entities
        .iter()
        .map(entity_id)
        .max()
        .and_then(|id| id.checked_add(1))
    else {
        return LineRecoveryStats::default();
    };
    if u64::try_from(groups.len())
        .ok()
        .and_then(|count| count.checked_mul(2))
        .and_then(|count| next_id.checked_add(count))
        .is_none()
    {
        return LineRecoveryStats::default();
    }

    let mut old_poles = HashSet::new();
    let mut retained_origins = HashSet::new();
    let mut rewritten = HashSet::new();
    let mut stats = LineRecoveryStats {
        direction_groups: groups.len(),
        ..LineRecoveryStats::default()
    };
    for group in groups {
        let vector = emit_direction_vector(entities, &mut next_id, group.unit);
        for candidate in group.candidates {
            let Some(EntityInstance::Simple { record, .. }) = index
                .get(&candidate.id)
                .and_then(|&position| entities.get_mut(position))
            else {
                continue;
            };
            record.name = "LINE".to_string();
            record.parameter = Parameter::List(vec![
                Parameter::String(candidate.name),
                entity_ref(candidate.poles[0]),
                entity_ref(vector),
            ]);
            retained_origins.insert(candidate.poles[0]);
            rewritten.insert(candidate.id);
            old_poles.extend(candidate.poles);
            stats.curves_recovered += 1;
        }
    }

    // The deletion domain contains only former Cartesian control points.
    // The new vectors reference only their new directions, and each rewritten
    // curve retains exactly its first pole. The original graph is sufficient
    // to prove orphanhood without a second full graph construction.
    old_poles.retain(|id| {
        !retained_origins.contains(id)
            && references
                .inbound()
                .get(id)
                .is_none_or(|parents| parents.iter().all(|parent| rewritten.contains(parent)))
            && index
                .get(id)
                .and_then(|&position| simple_record(&entities[position]))
                .is_some_and(|record| record.name == "CARTESIAN_POINT")
    });
    stats.orphan_points_removed = old_poles.len();
    entities.retain(|entity| !old_poles.contains(&entity_id(entity)));
    stats
}

fn collect_direction_groups(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    references: &ReferenceGraph,
) -> Vec<DirectionGroup> {
    let mut buckets = BTreeMap::<[i64; 3], Vec<Candidate>>::new();
    for entity in entities {
        let EntityInstance::Simple { id, record } = entity else {
            continue;
        };
        if record.name != "B_SPLINE_CURVE_WITH_KNOTS" {
            continue;
        }
        // Exactly one consumer, in the EDGE_CURVE geometry slot only.
        // Parameter-space consumers would invalidate a LINE replacement.
        let Some(parents) = references.inbound().get(id) else {
            continue;
        };
        if parents.len() != 1
            || !references.references_only_in_slot(*id, entities, index, &["EDGE_CURVE"], 3)
        {
            continue;
        }
        if let Some(candidate) = analyze_candidate(*id, parents[0], record, entities, index) {
            buckets
                .entry(candidate.direction_key)
                .or_default()
                .push(candidate);
        }
    }
    let mut groups = Vec::new();
    for mut bucket in buckets.into_values() {
        bucket.sort_by_key(|candidate| candidate.id);
        let mut bucket_groups = Vec::<DirectionGroup>::new();
        for candidate in bucket {
            if let Some(group) = bucket_groups
                .iter_mut()
                .find(|group| direction_group_accepts(group.unit, &candidate))
            {
                group.candidates.push(candidate);
            } else {
                bucket_groups.push(DirectionGroup {
                    unit: candidate.unit,
                    candidates: vec![candidate],
                });
            }
        }
        groups.extend(bucket_groups);
    }
    groups
}

fn emit_direction_vector(
    entities: &mut Vec<EntityInstance>,
    next_id: &mut u64,
    unit: [f64; 3],
) -> u64 {
    let direction = push_simple(
        entities,
        next_id,
        "DIRECTION",
        vec![
            Parameter::String(String::new()),
            Parameter::List(unit.into_iter().map(Parameter::Real).collect()),
        ],
    );
    push_simple(
        entities,
        next_id,
        "VECTOR",
        vec![
            Parameter::String(String::new()),
            entity_ref(direction),
            Parameter::Real(1.0),
        ],
    )
}

fn clamped_poles(params: &[Parameter]) -> Option<Vec<u64>> {
    if params.len() != 9 || !is_false_logical(&params[4]) || !is_false_logical(&params[5]) {
        return None;
    }
    let degree = integer_value(&params[1])?;
    if degree < 1 {
        return None;
    }
    let poles = entity_ref_list(&params[2])?;
    let degree_count = usize::try_from(degree).ok()?;
    if poles.len() < degree_count.checked_add(1)? {
        return None;
    }
    let multiplicities = integer_list(&params[6])?;
    let knots = numeric_list(&params[7])?;
    if multiplicities.len() != knots.len() || knots.len() < 2 {
        return None;
    }
    let end_multiplicity = degree.checked_add(1)?;
    if multiplicities.first().copied()? != end_multiplicity
        || multiplicities.last().copied()? != end_multiplicity
        || multiplicities.iter().any(|&value| value <= 0)
        || multiplicities[1..multiplicities.len() - 1]
            .iter()
            .any(|&value| value > degree)
        || knots.iter().any(|value| !value.is_finite())
        || knots.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return None;
    }
    let expected_sum = poles.len().checked_add(degree_count)?.checked_add(1)?;
    let actual_sum = multiplicities.into_iter().try_fold(0_usize, |sum, value| {
        sum.checked_add(usize::try_from(value).ok()?)
    })?;
    (actual_sum == expected_sum).then_some(poles)
}

fn straight_control_polygon(points: &[[f64; 3]]) -> Option<[f64; 3]> {
    if points.iter().flatten().any(|value| !value.is_finite()) {
        return None;
    }
    let first = *points.first()?;
    let last = *points.last()?;
    let chord = sub(last, first);
    let chord2 = dot(chord, chord);
    if !chord2.is_finite() || chord2 < DEGENERATE_CHORD2 {
        return None;
    }
    let mut previous = None;
    for &point in points {
        let offset = sub(point, first);
        let t = dot(offset, chord) / chord2;
        if !t.is_finite()
            || !(-MONOTONIC_TOL..=1.0 + MONOTONIC_TOL).contains(&t)
            || previous.is_some_and(|prev| t + MONOTONIC_TOL < prev)
        {
            return None;
        }
        let residual = norm(sub(point, add(first, scale(chord, t))));
        if !residual.is_finite() || residual > COLLINEAR_TOL {
            return None;
        }
        previous = Some(t);
    }
    let chord_len = chord2.sqrt();
    Some(chord.map(|value| value / chord_len))
}

fn analyze_candidate(
    id: u64,
    edge_id: u64,
    record: &Record,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<Candidate> {
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    let poles = clamped_poles(params)?;
    let Parameter::String(name) = &params[0] else {
        return None;
    };
    let points = poles
        .iter()
        .map(|id| cartesian_point(*id, entities, index))
        .collect::<Option<Vec<_>>>()?;
    let unit = straight_control_polygon(&points)?;
    let endpoints = [*points.first()?, *points.last()?];
    // Topological trimming must coincide with the clamped spline endpoints.
    if !edge_vertices_match_endpoints(edge_id, endpoints[0], endpoints[1], entities, index) {
        return None;
    }
    Some(Candidate {
        id,
        name: name.clone(),
        poles,
        endpoints,
        unit,
        direction_key: quantize_vec3(unit, DIRECTION_QUANTUM)?,
    })
}

fn direction_group_accepts(representative: [f64; 3], candidate: &Candidate) -> bool {
    if dot(representative, candidate.unit) <= 0.0 {
        return false;
    }

    let [first, last] = candidate.endpoints;
    let chord = sub(last, first);
    let projection = dot(chord, representative);
    let projected = add(first, scale(representative, projection));
    norm(sub(last, projected)) <= DIRECTION_ENDPOINT_TOL
}

fn edge_vertices_match_endpoints(
    edge_id: u64,
    first: [f64; 3],
    last: [f64; 3],
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> bool {
    let Some(&idx) = index.get(&edge_id) else {
        return false;
    };
    let Some(record) = simple_record(&entities[idx]) else {
        return false;
    };
    let Parameter::List(params) = &record.parameter else {
        return false;
    };
    if record.name != "EDGE_CURVE" || params.len() != 5 {
        return false;
    }
    let (Some(start), Some(end)) = (entity_ref_value(&params[1]), entity_ref_value(&params[2]))
    else {
        return false;
    };
    let (Some(start), Some(end)) = (
        vertex_point(start, entities, index),
        vertex_point(end, entities, index),
    ) else {
        return false;
    };

    let direct = norm(sub(start, first)) <= COLLINEAR_TOL && norm(sub(end, last)) <= COLLINEAR_TOL;
    let reverse = norm(sub(start, last)) <= COLLINEAR_TOL && norm(sub(end, first)) <= COLLINEAR_TOL;
    direct || reverse
}

fn is_false_logical(param: &Parameter) -> bool {
    matches!(param, Parameter::Enumeration(value) if value == "F")
}

#[cfg(test)]
mod tests {
    use super::*;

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

    fn vertex(id: u64, point: u64) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "VERTEX_POINT".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    entity_ref(point),
                ]),
            },
        }
    }

    fn spline(id: u64, poles: &[u64]) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "B_SPLINE_CURVE_WITH_KNOTS".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    Parameter::Integer(3),
                    Parameter::List(poles.iter().copied().map(entity_ref).collect()),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::List(vec![Parameter::Integer(4), Parameter::Integer(4)]),
                    Parameter::List(vec![Parameter::Real(0.0), Parameter::Real(1.0)]),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                ]),
            },
        }
    }

    fn edge(id: u64, a: u64, b: u64, curve: u64) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "EDGE_CURVE".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    entity_ref(a),
                    entity_ref(b),
                    entity_ref(curve),
                    Parameter::Enumeration("T".to_string()),
                ]),
            },
        }
    }

    #[test]
    fn recovers_strict_straight_clamped_spline_and_only_orphan_poles() -> anyhow::Result<()> {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [2.0, 0.0, 0.0]),
            point(4, [3.0, 0.0, 0.0]),
            vertex(5, 1),
            vertex(6, 4),
            spline(7, &[1, 2, 3, 4]),
            edge(8, 5, 6, 7),
        ];

        let stats = recover_straight_bspline_lines(&mut entities);
        assert_eq!(stats.curves_recovered, 1);
        assert_eq!(stats.direction_groups, 1);
        assert_eq!(stats.orphan_points_removed, 2);

        let index = build_index(&entities);
        let record = simple_record(&entities[index[&7]])
            .ok_or_else(|| anyhow::anyhow!("expected test value"))?;
        assert_eq!(record.name, "LINE");
        assert!(index.contains_key(&1));
        assert!(index.contains_key(&4));
        assert!(!index.contains_key(&2));
        assert!(!index.contains_key(&3));
        Ok(())
    }

    #[test]
    fn does_not_recover_curved_or_multiply_referenced_splines() {
        let mut curved = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.1, 0.0]),
            point(3, [2.0, 0.0, 0.0]),
            point(4, [3.0, 0.0, 0.0]),
            vertex(5, 1),
            vertex(6, 4),
            spline(7, &[1, 2, 3, 4]),
            edge(8, 5, 6, 7),
        ];
        assert_eq!(
            recover_straight_bspline_lines(&mut curved).curves_recovered,
            0
        );

        let mut shared = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [2.0, 0.0, 0.0]),
            point(4, [3.0, 0.0, 0.0]),
            vertex(5, 1),
            vertex(6, 4),
            spline(7, &[1, 2, 3, 4]),
            edge(8, 5, 6, 7),
            edge(9, 5, 6, 7),
        ];
        assert_eq!(
            recover_straight_bspline_lines(&mut shared).curves_recovered,
            0
        );
    }

    #[test]
    fn rejects_straight_support_when_edge_vertices_trim_different_endpoints() -> anyhow::Result<()>
    {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [2.0, 0.0, 0.0]),
            point(4, [3.0, 0.0, 0.0]),
            point(9, [0.25, 0.0, 0.0]),
            point(10, [2.75, 0.0, 0.0]),
            vertex(5, 9),
            vertex(6, 10),
            spline(7, &[1, 2, 3, 4]),
            edge(8, 5, 6, 7),
        ];

        let stats = recover_straight_bspline_lines(&mut entities);
        assert_eq!(stats.curves_recovered, 0);
        let index = build_index(&entities);
        let record = simple_record(&entities[index[&7]])
            .ok_or_else(|| anyhow::anyhow!("expected test value"))?;
        assert_eq!(record.name, "B_SPLINE_CURVE_WITH_KNOTS");
        Ok(())
    }

    #[test]
    fn line_recovery_rejects_overflowing_chords_and_id_exhaustion() {
        assert!(straight_control_polygon(&[[-1.0e308, 0.0, 0.0], [1.0e308, 0.0, 0.0]]).is_none());
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [2.0, 0.0, 0.0]),
            point(4, [3.0, 0.0, 0.0]),
            vertex(5, 1),
            vertex(6, 4),
            spline(7, &[1, 2, 3, 4]),
            edge(8, 5, 6, 7),
            point(u64::MAX - 1, [0.0; 3]),
        ];
        let original = entities.clone();
        assert_eq!(
            recover_straight_bspline_lines(&mut entities).curves_recovered,
            0
        );
        assert_eq!(entities, original);
    }

    #[test]
    fn line_recovery_preserves_live_shared_poles_and_other_origins() {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [2.0, 0.0, 0.0]),
            point(4, [3.0, 0.0, 0.0]),
            point(11, [4.0, 0.0, 0.0]),
            point(12, [5.0, 0.0, 0.0]),
            vertex(5, 1),
            vertex(6, 4),
            vertex(15, 2),
            vertex(16, 12),
            spline(7, &[1, 2, 3, 4]),
            edge(8, 5, 6, 7),
            spline(17, &[2, 3, 11, 12]),
            edge(18, 15, 16, 17),
            vertex(20, 3),
        ];
        let stats = recover_straight_bspline_lines(&mut entities);
        assert_eq!(stats.curves_recovered, 2);
        assert_eq!(stats.orphan_points_removed, 1);
        let index = build_index(&entities);
        assert!(index.contains_key(&2));
        assert!(index.contains_key(&3));
        assert!(!index.contains_key(&11));
    }

    #[test]
    fn shares_proven_parallel_direction_support() {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [1.0, 0.0, 0.0]),
            point(3, [2.0, 0.0, 0.0]),
            point(4, [3.0, 0.0, 0.0]),
            point(11, [0.0, 2.0, 0.0]),
            point(12, [1.0, 2.0, 0.0]),
            point(13, [2.0, 2.0, 0.0]),
            point(14, [3.0, 2.0, 0.0]),
            vertex(5, 1),
            vertex(6, 4),
            vertex(15, 11),
            vertex(16, 14),
            spline(7, &[1, 2, 3, 4]),
            spline(17, &[11, 12, 13, 14]),
            edge(8, 5, 6, 7),
            edge(18, 15, 16, 17),
        ];

        let stats = recover_straight_bspline_lines(&mut entities);
        assert_eq!(stats.curves_recovered, 2);
        assert_eq!(stats.direction_groups, 1);
        assert_eq!(
            entities
                .iter()
                .filter(|entity| simple_record(entity).is_some_and(|r| r.name == "VECTOR"))
                .count(),
            1
        );
    }
}
