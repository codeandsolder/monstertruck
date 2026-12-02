use crate::step_entities::{entity_ref_list, finite_numeric_list, integer_list, integer_value};
use crate::step_graph::{ReferenceGraph, build_index, simple_record, simple_record_mut};
use std::collections::HashMap;
use step_p21::ast::{EntityInstance, Parameter, Record};

#[derive(Debug, Default, Clone, Copy)]
pub struct BezierRecoveryStats {
    pub curves_recovered: usize,
}

pub fn recover_exact_bezier_curves(entities: &mut [EntityInstance]) -> BezierRecoveryStats {
    let candidates = entities
        .iter()
        .enumerate()
        .filter_map(|(position, entity)| {
            let EntityInstance::Simple { id, record } = entity else {
                return None;
            };
            (record.name == "B_SPLINE_CURVE_WITH_KNOTS" && is_single_span_bezier(record))
                .then_some((position, *id))
        })
        .collect::<Vec<_>>();
    if candidates.is_empty() {
        return BezierRecoveryStats::default();
    }
    let index = build_index(entities);
    let graph = ReferenceGraph::new(entities);
    let accepted = candidates
        .into_iter()
        .filter_map(|(position, id)| {
            parameter_usage_is_safe(id, entities, &index, &graph).then_some(position)
        })
        .collect::<Vec<_>>();
    let mut stats = BezierRecoveryStats::default();
    for position in accepted {
        let Some(record) = simple_record_mut(&mut entities[position]) else {
            continue;
        };
        let Parameter::List(params) = &mut record.parameter else {
            continue;
        };
        // BEZIER_CURVE inherits the six B_SPLINE_CURVE attributes.
        params.truncate(6);
        record.name = "BEZIER_CURVE".to_string();
        stats.curves_recovered += 1;
    }
    stats
}

fn is_single_span_bezier(record: &Record) -> bool {
    let Parameter::List(params) = &record.parameter else {
        return false;
    };
    if params.len() != 9 {
        return false;
    }

    let Some(degree) = integer_value(&params[1]).and_then(|x| usize::try_from(x).ok()) else {
        return false;
    };
    if degree < 1 {
        return false;
    }
    let Some(poles) = entity_ref_list(&params[2]) else {
        return false;
    };
    let Some(pole_count) = degree.checked_add(1) else {
        return false;
    };
    if poles.len() != pole_count {
        return false;
    }

    let Some(mult) = integer_list(&params[6]) else {
        return false;
    };
    let Ok(end_multiplicity) = i64::try_from(pole_count) else {
        return false;
    };
    if mult != [end_multiplicity, end_multiplicity] {
        return false;
    }

    let Some(knots) = finite_numeric_list(&params[7]) else {
        return false;
    };
    let [start, end] = knots.as_slice() else {
        return false;
    };
    end > start && (end - start).is_finite()
}

fn parameter_usage_is_safe(
    curve: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    graph: &ReferenceGraph,
) -> bool {
    if !graph.references_only_in_slots(curve, entities, index, |name| match name {
        // Topological trimming uses endpoint vertices, not stored parameters.
        "EDGE_CURVE" => Some(3),
        "SURFACE_OF_LINEAR_EXTRUSION" => Some(1),
        _ => None,
    }) {
        return false;
    }
    // Changing the extrusion's U parameter is safe only when every consumer
    // uses the surface in its actual topological face carrier slot.
    graph.inbound().get(&curve).is_some_and(|parents| {
        parents.iter().all(|parent| {
            index
                .get(parent)
                .and_then(|&position| simple_record(&entities[position]))
                .is_some_and(|record| {
                    record.name == "EDGE_CURVE"
                        || graph.references_only_in_slot(
                            *parent,
                            entities,
                            index,
                            &["ADVANCED_FACE"],
                            2,
                        )
                })
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use step_p21::ast::Name;

    fn r(id: u64) -> Parameter { Parameter::Ref(Name::Entity(id)) }

    fn simple(id: u64, name: &str, params: Vec<Parameter>) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: name.to_string(),
                parameter: Parameter::List(params),
            },
        }
    }

    fn spline(id: u64, mult: Vec<i64>, knots: Vec<f64>) -> EntityInstance {
        simple(
            id,
            "B_SPLINE_CURVE_WITH_KNOTS",
            vec![
                Parameter::String(String::new()),
                Parameter::Integer(3),
                Parameter::List(vec![r(10), r(11), r(12), r(13)]),
                Parameter::Enumeration("UNSPECIFIED".to_string()),
                Parameter::Enumeration("F".to_string()),
                Parameter::Enumeration("F".to_string()),
                Parameter::List(mult.into_iter().map(Parameter::Integer).collect()),
                Parameter::List(knots.into_iter().map(Parameter::Real).collect()),
                Parameter::Enumeration("UNSPECIFIED".to_string()),
            ],
        )
    }

    #[test]
    fn recovers_exact_clamped_single_span() -> anyhow::Result<()> {
        let mut e = vec![
            spline(1, vec![4, 4], vec![3.0, 4.0]),
            simple(
                2,
                "EDGE_CURVE",
                vec![
                    Parameter::String(String::new()),
                    r(20),
                    r(21),
                    r(1),
                    Parameter::Enumeration("T".to_string()),
                ],
            ),
        ];
        let s = recover_exact_bezier_curves(&mut e);
        assert_eq!(s.curves_recovered, 1);
        let EntityInstance::Simple { record, .. } = &e[0] else {
            anyhow::bail!("unexpected test variant");
        };
        assert_eq!(record.name, "BEZIER_CURVE");
        let Parameter::List(p) = &record.parameter else {
            anyhow::bail!("unexpected test variant");
        };
        assert_eq!(p.len(), 6);
        Ok(())
    }

    #[test]
    fn rejects_multispan_curve() {
        let mut e = vec![
            spline(1, vec![4, 1, 4], vec![0.0, 0.5, 1.0]),
            simple(
                2,
                "EDGE_CURVE",
                vec![
                    Parameter::String(String::new()),
                    r(20),
                    r(21),
                    r(1),
                    Parameter::Enumeration("T".to_string()),
                ],
            ),
        ];
        assert_eq!(recover_exact_bezier_curves(&mut e).curves_recovered, 0);
    }

    #[test]
    fn rejects_parameter_trimmed_curve_usage() {
        let mut e = vec![
            spline(1, vec![4, 4], vec![0.0, 1.0]),
            simple(
                2,
                "TRIMMED_CURVE",
                vec![Parameter::String(String::new()), r(1)],
            ),
        ];
        assert_eq!(recover_exact_bezier_curves(&mut e).curves_recovered, 0);
    }

    #[test]
    fn accepts_topological_only_extrusion_usage() {
        let mut e = vec![
            spline(1, vec![4, 4], vec![0.0, 1.0]),
            simple(
                2,
                "SURFACE_OF_LINEAR_EXTRUSION",
                vec![Parameter::String(String::new()), r(1), r(30)],
            ),
            simple(
                3,
                "ADVANCED_FACE",
                vec![
                    Parameter::String(String::new()),
                    Parameter::List(Vec::new()),
                    r(2),
                    Parameter::Enumeration("T".to_string()),
                ],
            ),
        ];
        assert_eq!(recover_exact_bezier_curves(&mut e).curves_recovered, 1);
    }

    #[test]
    fn rejects_invalid_single_span_domains_and_misplaced_references() {
        for knots in [
            [1.0, 0.0],
            [0.0, -0.0],
            [0.0, f64::INFINITY],
            [-f64::MAX, f64::MAX],
        ] {
            let mut entities = vec![
                spline(1, vec![4, 4], knots.to_vec()),
                simple(
                    2,
                    "EDGE_CURVE",
                    vec![
                        Parameter::String(String::new()),
                        r(20),
                        r(21),
                        r(1),
                        Parameter::Enumeration("T".to_string()),
                    ],
                ),
            ];
            assert_eq!(
                recover_exact_bezier_curves(&mut entities).curves_recovered,
                0
            );
        }
        let mut entities = vec![
            spline(1, vec![4, 4], vec![0.0, 1.0]),
            simple(
                2,
                "EDGE_CURVE",
                vec![
                    Parameter::String(String::new()),
                    r(1),
                    r(21),
                    r(1),
                    Parameter::Enumeration("T".to_string()),
                ],
            ),
        ];
        assert_eq!(
            recover_exact_bezier_curves(&mut entities).curves_recovered,
            0
        );
        entities[1] = simple(
            2,
            "SURFACE_OF_LINEAR_EXTRUSION",
            vec![Parameter::String(String::new()), r(1), r(30)],
        );
        entities.push(simple(
            3,
            "ADVANCED_FACE",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![r(2)]),
                r(40),
                Parameter::Enumeration("T".to_string()),
            ],
        ));
        assert_eq!(
            recover_exact_bezier_curves(&mut entities).curves_recovered,
            0
        );
    }

    #[test]
    fn rejects_parameterized_surface_consumer() {
        let mut e = vec![
            spline(1, vec![4, 4], vec![0.0, 1.0]),
            simple(
                2,
                "SURFACE_OF_LINEAR_EXTRUSION",
                vec![Parameter::String(String::new()), r(1), r(30)],
            ),
            simple(
                3,
                "RECTANGULAR_TRIMMED_SURFACE",
                vec![Parameter::String(String::new()), r(2)],
            ),
        ];
        assert_eq!(recover_exact_bezier_curves(&mut e).curves_recovered, 0);
    }
}
