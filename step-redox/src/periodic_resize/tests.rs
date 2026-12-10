#![expect(
    clippy::unreadable_literal,
    reason = "legacy numeric fixtures prioritize explicit expected geometry over style-only rewrites"
)]
use super::graph_editor::GraphEditor;
use super::{
    COORD_TOL_MM, VertexLookup, collect_style_container_parents, entity_ref, list_params,
    prune_detached_vertex_points, require_face_only_direct_styles,
};
use crate::instances::collect_styles_by_target;
use crate::step_graph::{build_index, entity_id, simple_record};
use anyhow::{anyhow, bail};
use monstertruck_io::step::load::StepModelSpace;
use std::collections::{HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter, Record};

#[test]
fn face_style_clone_and_remove_updates_presentation_containers() -> anyhow::Result<()> {
    let simple = |id, name: &str, params: Vec<Parameter>| EntityInstance::Simple {
        id,
        record: Record {
            name: name.to_string(),
            parameter: Parameter::List(params),
        },
    };
    let mut entities = vec![
        simple(
            1,
            "ADVANCED_FACE",
            vec![
                Parameter::String(String::new()),
                Parameter::List(Vec::new()),
                entity_ref(99),
                Parameter::Enumeration("T".to_string()),
            ],
        ),
        simple(
            2,
            "ADVANCED_FACE",
            vec![
                Parameter::String(String::new()),
                Parameter::List(Vec::new()),
                entity_ref(99),
                Parameter::Enumeration("T".to_string()),
            ],
        ),
        simple(
            10,
            "STYLED_ITEM",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![entity_ref(20)]),
                entity_ref(1),
            ],
        ),
        simple(
            30,
            "PRESENTATION_LAYER_ASSIGNMENT",
            vec![
                Parameter::String(String::new()),
                Parameter::String(String::new()),
                Parameter::List(vec![entity_ref(10)]),
            ],
        ),
        simple(
            31,
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![entity_ref(10)]),
                Parameter::NotProvided,
            ],
        ),
    ];

    let styles = collect_styles_by_target(&entities);
    let relevant = HashSet::from([1]);
    let index = build_index(&entities);
    let parents = collect_style_container_parents(&entities, &index, &styles, &relevant)?;
    require_face_only_direct_styles(&entities, &index, &relevant, &styles)?;

    {
        let mut graph = GraphEditor::new(&mut entities, StepModelSpace::AUTHORED)?;
        assert_eq!(
            graph.clone_face_styles(&styles, &parents, &HashMap::from([(1, 2)]))?,
            1
        );
        assert_eq!(
            graph.remove_face_styles(&styles, &parents, &HashSet::from([1]))?,
            1
        );
    }

    let styles_after = collect_styles_by_target(&entities);
    assert!(!styles_after.contains_key(&1));
    assert_eq!(styles_after.get(&2).map(Vec::len), Some(1));
    let cloned_style = styles_after[&2][0].id;

    let index = build_index(&entities);
    assert!(!index.contains_key(&10));
    for parent in [30, 31] {
        let parent_index = *index
            .get(&parent)
            .ok_or_else(|| anyhow!("missing presentation parent #{parent}"))?;
        let record = simple_record(&entities[parent_index])
            .ok_or_else(|| anyhow!("presentation parent #{parent} is complex"))?;
        let params = list_params(record)
            .ok_or_else(|| anyhow!("presentation parent #{parent} params invalid"))?;
        let members = match record.name.as_str() {
            "PRESENTATION_LAYER_ASSIGNMENT" => &params[2],
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION" => &params[1],
            other => bail!("unexpected presentation parent type {other}"),
        };
        let Parameter::List(members) = members else {
            bail!("presentation member aggregate is not a list");
        };
        assert_eq!(members, &[entity_ref(cloned_style)]);
    }
    Ok(())
}

#[test]
fn clone_descendants_preserves_replica_relative_translation() -> anyhow::Result<()> {
    let simple = |id, name: &str, params: Vec<Parameter>| EntityInstance::Simple {
        id,
        record: Record {
            name: name.to_string(),
            parameter: Parameter::List(params),
        },
    };
    let point = |id, xyz: [f64; 3]| {
        simple(
            id,
            "CARTESIAN_POINT",
            vec![
                Parameter::String(String::new()),
                Parameter::List(xyz.into_iter().map(Parameter::Real).collect()),
            ],
        )
    };
    let mut entities = vec![
        point(1, [0.0, 0.0, 0.0]),
        point(2, [2.54, 0.0, 0.0]),
        simple(3, "CURVE_SOURCE", vec![entity_ref(1)]),
        simple(
            4,
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
            vec![
                Parameter::String(String::new()),
                Parameter::String(String::new()),
                Parameter::String(String::new()),
                Parameter::NotProvided,
                Parameter::NotProvided,
                entity_ref(2),
                Parameter::NotProvided,
                Parameter::NotProvided,
            ],
        ),
        simple(
            5,
            "CURVE_REPLICA",
            vec![
                Parameter::String(String::new()),
                entity_ref(3),
                entity_ref(4),
            ],
        ),
    ];

    let mut graph = GraphEditor::new(&mut entities, StepModelSpace::AUTHORED)?;
    let mapping = graph.clone_descendants(&HashSet::from([5]), [10.0, 0.0, 0.0])?;
    assert_eq!(graph.cartesian_point(mapping[&1])?, [10.0, 0.0, 0.0]);
    assert_eq!(graph.cartesian_point(mapping[&2])?, [2.54, 0.0, 0.0]);
    Ok(())
}

#[test]
fn continuous_vertex_lookup_crosses_cell_boundaries_and_rejects_ambiguity() -> anyhow::Result<()> {
    let t = COORD_TOL_MM;
    let lookup = VertexLookup::new(vec![([0.49 * t, 0., 0.], 1), ([0., 2. * t, 0.], 2)]);
    assert_eq!(lookup.find([0.51 * t, 0., 0.])?, 1);
    assert!(lookup.find([0., 0., 2. * t]).is_err());
    let ambiguous = VertexLookup::new(vec![([0., 0., 0.], 1), ([0.9 * t, 0., 0.], 2)]);
    assert!(ambiguous.find([0.1 * t, 0., 0.]).is_err());
    let diagonal = VertexLookup::new(vec![([0.9 * t; 3], 1)]);
    assert!(diagonal.find([0.; 3]).is_err());
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(lookup.find([value, 0., 0.]).is_err());
    }
    Ok(())
}

fn rational_seam_curve(id: u64, knot0: f64, knot1: f64, inner_weight: f64) -> EntityInstance {
    EntityInstance::Complex {
        id,
        subsuper: step_p21::ast::SubSuperRecord(vec![
            Record {
                name: "BOUNDED_CURVE".to_string(),
                parameter: Parameter::List(Vec::new()),
            },
            Record {
                name: "B_SPLINE_CURVE".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::Integer(3),
                    Parameter::List(vec![
                        entity_ref(1),
                        entity_ref(2),
                        entity_ref(3),
                        entity_ref(4),
                    ]),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::Enumeration("F".to_string()),
                ]),
            },
            Record {
                name: "B_SPLINE_CURVE_WITH_KNOTS".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::List(vec![Parameter::Integer(4), Parameter::Integer(4)]),
                    Parameter::List(vec![Parameter::Real(knot0), Parameter::Real(knot1)]),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                ]),
            },
            Record {
                name: "CURVE".to_string(),
                parameter: Parameter::List(Vec::new()),
            },
            Record {
                name: "GEOMETRIC_REPRESENTATION_ITEM".to_string(),
                parameter: Parameter::List(Vec::new()),
            },
            Record {
                name: "RATIONAL_B_SPLINE_CURVE".to_string(),
                parameter: Parameter::List(vec![Parameter::List(vec![
                    Parameter::Real(1.0),
                    Parameter::Real(inner_weight),
                    Parameter::Real(inner_weight),
                    Parameter::Real(1.0),
                ])]),
            },
            Record {
                name: "REPRESENTATION_ITEM".to_string(),
                parameter: Parameter::List(vec![Parameter::String(String::new())]),
            },
        ]),
    }
}

fn rational_seam_fixture() -> Vec<EntityInstance> {
    let simple = |id, name: &str, params: Vec<Parameter>| EntityInstance::Simple {
        id,
        record: Record {
            name: name.to_string(),
            parameter: Parameter::List(params),
        },
    };
    let point = |id, xyz: [f64; 3]| {
        simple(
            id,
            "CARTESIAN_POINT",
            vec![
                Parameter::String(String::new()),
                Parameter::List(xyz.into_iter().map(Parameter::Real).collect()),
            ],
        )
    };
    let edge = |id, curve| {
        simple(
            id,
            "EDGE_CURVE",
            vec![
                Parameter::String(String::new()),
                entity_ref(5),
                entity_ref(6),
                entity_ref(curve),
                Parameter::Enumeration("T".to_string()),
            ],
        )
    };

    vec![
        point(1, [0.0, 0.0, 0.0]),
        point(2, [0.0, 0.2, 0.0]),
        point(3, [0.0, 0.4, 0.1]),
        point(4, [0.0, 0.5, 0.2]),
        simple(
            5,
            "VERTEX_POINT",
            vec![Parameter::String(String::new()), entity_ref(1)],
        ),
        simple(
            6,
            "VERTEX_POINT",
            vec![Parameter::String(String::new()), entity_ref(4)],
        ),
        rational_seam_curve(10, 6.28318530714962, 7.8539816339151, 0.804737854131298),
        rational_seam_curve(11, 6.28318530715069, 7.8539816339173, 0.8047378541310309),
        rational_seam_curve(12, 6.28318530714962, 7.8539816339151, 0.805),
        rational_seam_curve(14, 7.0, 6.0, 0.8),
        edge(20, 10),
        edge(21, 11),
        edge(22, 12),
        edge(24, 14),
    ]
}

#[test]
fn rational_seam_correspondence_bounds_entire_curve() -> anyhow::Result<()> {
    let mut entities = rational_seam_fixture();
    let graph = GraphEditor::new(&mut entities, StepModelSpace::AUTHORED)?;
    let a = graph.bounded_edge(20)?;
    let b = graph.bounded_edge(21)?;
    let c = graph.bounded_edge(22)?;
    assert_eq!(
        super::chain_weld::seam_orientation(&a, &graph.bounded_edge(24)?),
        None
    );
    assert_eq!(super::chain_weld::seam_orientation(&a, &b), Some(false));
    assert_eq!(super::chain_weld::seam_orientation(&a, &c), None);
    let mut reversed = b;
    std::mem::swap(&mut reversed.start_vertex, &mut reversed.end_vertex);
    std::mem::swap(&mut reversed.start_mm, &mut reversed.end_mm);
    reversed.parameter_forward = !reversed.parameter_forward;
    assert_eq!(
        super::chain_weld::seam_orientation(&a, &reversed),
        Some(true)
    );
    Ok(())
}

#[test]
fn prunes_only_detached_vertex_closure() {
    let simple = |id, name: &str, params: Vec<Parameter>| EntityInstance::Simple {
        id,
        record: Record {
            name: name.to_string(),
            parameter: Parameter::List(params),
        },
    };
    let mut entities = vec![
        simple(
            1,
            "CARTESIAN_POINT",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![
                    Parameter::Real(0.0),
                    Parameter::Real(0.0),
                    Parameter::Real(0.0),
                ]),
            ],
        ),
        simple(
            2,
            "VERTEX_POINT",
            vec![Parameter::String(String::new()), entity_ref(1)],
        ),
        simple(
            3,
            "CARTESIAN_POINT",
            vec![
                Parameter::String(String::new()),
                Parameter::List(vec![
                    Parameter::Real(1.0),
                    Parameter::Real(0.0),
                    Parameter::Real(0.0),
                ]),
            ],
        ),
        simple(
            4,
            "VERTEX_POINT",
            vec![Parameter::String(String::new()), entity_ref(3)],
        ),
    ];
    // A surviving non-topological parent keeps vertex #4 and its point.
    entities.push(simple(5, "KEEP", vec![entity_ref(4)]));

    assert_eq!(prune_detached_vertex_points(&mut entities), 2);
    let ids = entities.iter().map(entity_id).collect::<HashSet<_>>();
    assert_eq!(ids, HashSet::from([3, 4, 5]));
}

#[test]
fn periodic_lattice_distances_are_checked() -> anyhow::Result<()> {
    assert_eq!(super::lattice_distance(3, 2.5)?, 7.5);
    for pitch in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        assert!(super::lattice_distance(1, pitch).is_err());
    }
    assert!(super::lattice_distance(2, f64::MAX).is_err());
    if let Ok(count) = usize::try_from(9_007_199_254_740_993_u64) {
        assert!(super::lattice_distance(count, 1.0).is_err());
    }
    Ok(())
}

#[test]
fn graph_clone_failure_preserves_entities_and_id_allocator() -> anyhow::Result<()> {
    let source = u64::MAX - 2;
    let mut entities = vec![EntityInstance::Simple {
        id: source,
        record: Record {
            name: "CARTESIAN_POINT".to_string(),
            parameter: Parameter::List(vec![
                Parameter::String(String::new()),
                Parameter::List(vec![
                    Parameter::Real(f64::MAX),
                    Parameter::Real(0.0),
                    Parameter::Real(0.0),
                ]),
            ]),
        },
    }];
    let mut graph = GraphEditor::new(&mut entities, StepModelSpace::AUTHORED)?;
    let seeds = HashSet::from([source]);
    assert!(
        graph
            .clone_descendants(&seeds, [f64::MAX, 0.0, 0.0])
            .is_err()
    );
    assert!(
        graph
            .clone_descendants(&seeds, [f64::NAN, 0.0, 0.0])
            .is_err()
    );
    assert_eq!(graph.added_entities(), 0);
    let mapping = graph.clone_descendants(&seeds, [0.0; 3])?;
    assert_eq!(mapping[&source], u64::MAX - 1);
    assert_eq!(graph.cartesian_point(source)?, [f64::MAX, 0.0, 0.0]);
    assert_eq!(
        graph.cartesian_point(mapping[&source])?,
        [f64::MAX, 0.0, 0.0]
    );
    assert!(graph.clone_descendants(&seeds, [0.0; 3]).is_err());
    assert!(graph.push_simple("TEST", Vec::new()).is_err());
    assert_eq!(graph.added_entities(), 1);
    Ok(())
}
