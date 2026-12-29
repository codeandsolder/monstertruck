#[cfg(feature = "cad-kernel-monstertruck")]
use anyhow::{Result, anyhow, bail};
pub use monstertruck_io::step::load::source::representation_items_and_context_iter as representation_items_and_context;
use std::collections::{HashMap, HashSet};
#[cfg(feature = "cad-kernel-monstertruck")]
use step_p21::ast::DataSection;
use step_p21::ast::{EntityInstance, Name, Parameter, Record};
use step_p21::graph::{AppendEntityRecords, EntityRecords};
use step_p21::graph::{
    entity_ref_value, indexed_entity, simple_record, simple_record_mut, visit_entity_refs,
};
use step_p21::schema::WireAttribute;
pub use step_p21::source::number;
use step_schema_cad::{
    CAD_WIRE,
    ap214e3::automotive_design::attributes::{cartesian_point, direction, edge, vertex_point},
};

/// Fetch the positional parameters of a simple STEP entity of the requested type.
/// Complex entities, malformed parameter lists, and stale IDs fail closed.
pub fn named_entity_parameters<'a>(
    id: u64,
    expected_name: &str,
    entities: &'a (impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<&'a [Parameter]> {
    let record = simple_record(indexed_entity(id, entities, index)?)?;
    if record.name != expected_name {
        return None;
    }
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    Some(params)
}

/// Mutably resolve the same checked, simple-entity positional parameter list.
#[cfg(feature = "cad-kernel-monstertruck")]
pub fn simple_parameters_mut<'a>(
    section: &'a mut DataSection,
    index: &HashMap<u64, usize>,
    id: u64,
    expected: &str,
) -> Result<&'a mut [Parameter]> {
    let entity = step_p21::graph::indexed_entity_mut(id, &mut section.entities, index)
        .ok_or_else(|| anyhow!("missing or stale source entity #{id}"))?;
    let EntityInstance::Simple { record, .. } = entity else {
        bail!("source entity #{id} is complex, expected simple {expected}");
    };
    if record.name != expected {
        bail!("source entity #{id} has unexpected type or stale ID");
    }
    let Parameter::List(parameters) = &mut record.parameter else {
        bail!("source entity #{id} lacks a parameter list");
    };
    Ok(parameters)
}

/// Read an exactly three-component STEP coordinate tuple of the required entity kind.
fn coordinate_components(
    id: u64,
    slot: WireAttribute,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    let entity = indexed_entity(id, entities, index)?;
    let Parameter::List(components) = CAD_WIRE.attribute(entity, slot)? else {
        return None;
    };
    let [x, y, z] = components.as_slice() else {
        return None;
    };
    Some([number(x)?, number(y)?, number(z)?])
}

pub fn cartesian_point(
    id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    coordinate_components(id, cartesian_point::COORDINATES, entities, index)
}

pub fn direction_components(
    id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    coordinate_components(id, direction::DIRECTION_RATIOS, entities, index)
}

pub fn vertex_point(
    vertex_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    let entity = indexed_entity(vertex_id, entities, index)?;
    let geometry = CAD_WIRE.attribute(entity, vertex_point::VERTEX_GEOMETRY)?;
    cartesian_point(entity_ref_value(geometry)?, entities, index)
}

pub fn enumeration_bool(parameter: &Parameter) -> Option<bool> {
    match parameter {
        Parameter::Enumeration(value) if value == "T" => Some(true),
        Parameter::Enumeration(value) if value == "F" => Some(false),
        _ => None,
    }
}

pub fn nth_entity_ref(parameter: &Parameter, idx: usize) -> Option<u64> {
    let Parameter::List(params) = parameter else {
        return None;
    };
    entity_ref_value(params.get(idx)?)
}

pub fn closure_from(
    root: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> HashSet<u64> {
    let mut seen = HashSet::new();
    let mut stack = vec![root];
    while let Some(id) = stack.pop() {
        if !seen.insert(id) {
            continue;
        }
        let Some(entity) = indexed_entity(id, entities, index) else {
            continue;
        };
        visit_entity_refs(entity, &mut |child| {
            if indexed_entity(child, entities, index).is_some() && !seen.contains(&child) {
                stack.push(child);
            }
        });
    }
    seen
}

pub fn entity_ref_list(parameter: &Parameter) -> Option<Vec<u64>> {
    let Parameter::List(items) = parameter else {
        return None;
    };
    items.iter().map(entity_ref_value).collect()
}

pub const fn integer_value(parameter: &Parameter) -> Option<i64> {
    match parameter {
        Parameter::Integer(value) => Some(*value),
        _ => None,
    }
}

/// Parse a STEP list of strictly positive integers without truncation.
pub fn positive_integer_list(parameter: &Parameter) -> Option<Vec<usize>> {
    let Parameter::List(items) = parameter else {
        return None;
    };
    items
        .iter()
        .map(|item| {
            usize::try_from(integer_value(item)?)
                .ok()
                .filter(|&value| value > 0)
        })
        .collect()
}

/// Validated clamped spline layout in the authored parameter domain.
pub struct ClampedKnotLayout<'a> {
    multiplicities: &'a [usize],
    values: &'a [f64],
    start: f64,
    span: f64,
    count: usize,
}

impl<'a> ClampedKnotLayout<'a> {
    pub(crate) fn new(
        degree: usize,
        controls: usize,
        multiplicities: &'a [usize],
        values: &'a [f64],
    ) -> Option<Self> {
        let order = degree.checked_add(1)?;
        let count = controls.checked_add(order)?;
        if degree == 0
            || controls < order
            || multiplicities.len() != values.len()
            || values.len() < 2
            || multiplicities.first().copied()? != order
            || multiplicities.last().copied()? != order
            || multiplicities
                .iter()
                .any(|&value| value == 0 || value > order)
            || multiplicities
                .iter()
                .try_fold(0usize, |sum, &value| sum.checked_add(value))?
                != count
            || values.iter().any(|value| !value.is_finite())
            || values.windows(2).any(|pair| pair[0] >= pair[1])
        {
            return None;
        }
        let start = *values.first()?;
        let span = *values.last()? - start;
        Some(Self {
            multiplicities,
            values,
            start,
            span,
            count,
        })
    }

    /// Whether the authored domain can be represented as a finite positive span.
    pub(crate) const fn has_finite_span(&self) -> bool { self.span.is_finite() && self.span > 0.0 }

    /// Whether adjacent spline spans share at least one control point.
    pub(crate) fn has_continuous_spans(&self) -> bool {
        let order = self.multiplicities[0];
        self.multiplicities[1..self.multiplicities.len() - 1]
            .iter()
            .all(|&multiplicity| multiplicity < order)
    }

    /// Expand into the unit domain, rejecting a normalization that collapses
    /// distinct authored knots into the same representable parameter.
    pub(crate) fn normalized(self) -> Option<Vec<f64>> {
        let (start, span) = (self.start, self.span);
        self.expand(|value| (value - start) / span)
    }

    /// Keep each literal parameter as stored; no floating affine transform.
    pub(crate) fn authored(self) -> Option<Vec<f64>> { self.expand(|value| value) }

    fn expand(self, map: impl Fn(f64) -> f64) -> Option<Vec<f64>> {
        if !self.has_finite_span() {
            return None;
        }
        let mut knots = Vec::new();
        knots.try_reserve_exact(self.count).ok()?;
        let mut previous = f64::NEG_INFINITY;
        for (&value, &multiplicity) in self.values.iter().zip(self.multiplicities) {
            let knot = map(value);
            if !knot.is_finite() || knot <= previous {
                return None;
            }
            knots.extend(std::iter::repeat_n(knot, multiplicity));
            previous = knot;
        }
        Some(knots)
    }
}

pub fn normalized_expanded_knots(
    degree: usize,
    controls: usize,
    multiplicities: &[usize],
    values: &[f64],
) -> Option<Vec<f64>> {
    ClampedKnotLayout::new(degree, controls, multiplicities, values)?.normalized()
}

pub fn finite_numeric_list(parameter: &Parameter) -> Option<Vec<f64>> {
    let Parameter::List(items) = parameter else {
        return None;
    };
    items
        .iter()
        .map(|item| number(item).filter(|value| value.is_finite()))
        .collect()
}

pub fn edge_vertices(
    edge: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<[u64; 2]> {
    let entity = indexed_entity(edge, entities, index)?;
    CAD_WIRE.component(entity, "EDGE_CURVE")?;
    Some([
        entity_ref_value(CAD_WIRE.attribute(entity, edge::EDGE_START)?)?,
        entity_ref_value(CAD_WIRE.attribute(entity, edge::EDGE_END)?)?,
    ])
}

pub fn oriented_edge_element(record: &Record) -> Option<u64> {
    if record.name != "ORIENTED_EDGE" {
        return None;
    }
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    entity_ref_value(params.get(3)?)
}

pub fn oriented_edge_orientation(record: &Record) -> Option<bool> {
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    enumeration_bool(params.get(4)?)
}

pub fn styled_items_by_target(entities: &[EntityInstance]) -> HashMap<u64, Vec<(u64, Vec<u64>)>> {
    let mut out: HashMap<u64, Vec<(u64, Vec<u64>)>> = HashMap::new();
    for entity in entities {
        let id = step_p21::graph::entity_id(entity);
        let Some(record) = simple_record(entity) else {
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
        let Some(target) = entity_ref_value(&params[2]) else {
            continue;
        };
        let Some(assignments) = entity_ref_list(&params[1]) else {
            continue;
        };
        out.entry(target).or_default().push((id, assignments));
    }
    out
}

pub fn patch_presentation_lists(
    entities: &mut [EntityInstance],
    remove: &HashSet<u64>,
    add: &[u64],
) {
    for entity in entities {
        let Some(record) = simple_record_mut(entity) else {
            continue;
        };
        let target_index = match record.name.as_str() {
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION" => 1,
            "PRESENTATION_LAYER_ASSIGNMENT" => 2,
            _ => continue,
        };
        let Parameter::List(params) = &mut record.parameter else {
            continue;
        };
        let Some(Parameter::List(items)) = params.get_mut(target_index) else {
            continue;
        };
        let had_removed = items
            .iter()
            .filter_map(entity_ref_value)
            .any(|id| remove.contains(&id));
        if !had_removed {
            continue;
        }
        items.retain(|item| entity_ref_value(item).is_none_or(|id| !remove.contains(&id)));
        items.extend(add.iter().copied().map(entity_ref));
    }
}

pub fn push_point(entities: &mut Vec<EntityInstance>, next_id: &mut u64, point: [f64; 3]) -> u64 {
    push_simple(
        entities,
        next_id,
        "CARTESIAN_POINT",
        vec![
            Parameter::String(String::new()),
            Parameter::List(point.into_iter().map(Parameter::Real).collect()),
        ],
    )
}

pub fn push_simple(
    entities: &mut impl AppendEntityRecords,
    next_id: &mut u64,
    name: &str,
    params: Vec<Parameter>,
) -> u64 {
    let id = *next_id;
    *next_id += 1;
    entities.push(EntityInstance::Simple {
        id,
        record: Record {
            name: name.to_string(),
            parameter: Parameter::List(params),
        },
    });
    id
}

pub const fn entity_ref(id: u64) -> Parameter { Parameter::Ref(Name::Entity(id)) }

#[cfg(test)]
mod coordinate_lookup_tests {
    use super::*;

    fn entity(id: u64, kind: &str, values: Vec<Parameter>) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: kind.to_owned(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    Parameter::List(values),
                ]),
            },
        }
    }

    #[test]
    fn shared_coordinate_accessors_preserve_point_and_direction_types() {
        let entities = vec![
            entity(
                1,
                "CARTESIAN_POINT",
                vec![
                    Parameter::Integer(3),
                    Parameter::Real(-2.5),
                    Parameter::Real(0.0),
                ],
            ),
            entity(
                2,
                "DIRECTION",
                vec![
                    Parameter::Real(0.0),
                    Parameter::Integer(0),
                    Parameter::Real(1.0),
                ],
            ),
        ];
        let index = HashMap::from([(1, 0), (2, 1)]);
        assert_eq!(
            cartesian_point(1, &entities, &index),
            Some([3.0, -2.5, 0.0])
        );
        assert_eq!(
            direction_components(2, &entities, &index),
            Some([0.0, 0.0, 1.0])
        );
        assert_eq!(cartesian_point(2, &entities, &index), None);
        assert_eq!(direction_components(1, &entities, &index), None);
    }

    #[test]
    fn shared_coordinate_accessors_reject_incomplete_or_stale_references() {
        let entities = vec![
            entity(1, "CARTESIAN_POINT", vec![Parameter::Real(1.0)]),
            entity(
                2,
                "DIRECTION",
                vec![
                    Parameter::Real(1.0),
                    Parameter::String("bad".to_owned()),
                    Parameter::Real(3.0),
                ],
            ),
        ];
        let index = HashMap::from([(1, 0), (2, 1), (3, 100)]);
        assert_eq!(cartesian_point(1, &entities, &index), None);
        assert_eq!(direction_components(2, &entities, &index), None);
        assert_eq!(cartesian_point(3, &entities, &index), None);
        assert_eq!(direction_components(3, &entities, &index), None);
        assert_eq!(cartesian_point(4, &entities, &index), None);
    }

    #[test]
    fn generated_geometry_slots_resolve_complex_records_and_reject_wrong_arity()
    -> anyhow::Result<()> {
        let entities = [
            "#1=(CARTESIAN_POINT((1.,2.,3.)) GEOMETRIC_REPRESENTATION_ITEM() POINT() REPRESENTATION_ITEM(''));",
            "#2=(DIRECTION((0.,0.,1.)) GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM(''));",
            "#3=(GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') TOPOLOGICAL_REPRESENTATION_ITEM() VERTEX() VERTEX_POINT(#1));",
            "#4=(EDGE(#3,#3) EDGE_CURVE(#9,.T.) GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') TOPOLOGICAL_REPRESENTATION_ITEM());",
            "#5=CARTESIAN_POINT('',(1.,2.,3.),$);",
            "#6=EDGE_CURVE('',#3,#3);",
            "#7=ORIENTED_EDGE('',*,*,#4,.T.);",
        ].into_iter().map(str::parse::<EntityInstance>).collect::<Result<Vec<_>, _>>()?;
        let index = step_p21::graph::build_index(&entities);
        assert_eq!(cartesian_point(1, &entities, &index), Some([1.0, 2.0, 3.0]));
        assert_eq!(
            direction_components(2, &entities, &index),
            Some([0.0, 0.0, 1.0])
        );
        assert_eq!(vertex_point(3, &entities, &index), Some([1.0, 2.0, 3.0]));
        assert_eq!(edge_vertices(4, &entities, &index), Some([3, 3]));
        assert_eq!(cartesian_point(5, &entities, &index), None);
        assert_eq!(edge_vertices(6, &entities, &index), None);
        assert_eq!(edge_vertices(7, &entities, &index), None);
        Ok(())
    }

    #[test]
    fn in_bounds_stale_indices_cannot_substitute_other_entities() {
        let entities = vec![
            entity(
                1,
                "CARTESIAN_POINT",
                vec![
                    Parameter::Real(1.0),
                    Parameter::Real(2.0),
                    Parameter::Real(3.0),
                ],
            ),
            entity(
                2,
                "CARTESIAN_POINT",
                vec![
                    Parameter::Real(4.0),
                    Parameter::Real(5.0),
                    Parameter::Real(6.0),
                ],
            ),
            EntityInstance::Simple {
                id: 10,
                record: Record {
                    name: "VERTEX_POINT".to_owned(),
                    parameter: Parameter::List(vec![
                        Parameter::String(String::new()),
                        entity_ref(1),
                    ]),
                },
            },
            EntityInstance::Simple {
                id: 20,
                record: Record {
                    name: "EDGE_CURVE".to_owned(),
                    parameter: Parameter::List(vec![
                        Parameter::String(String::new()),
                        entity_ref(10),
                        entity_ref(10),
                        entity_ref(30),
                        Parameter::Enumeration("T".into()),
                    ]),
                },
            },
        ];
        let mut index = HashMap::from([
            (1, 0),
            (2, 1),
            (10, 2),
            (20, 3),
            (99, 0),
            (110, 2),
            (120, 3),
        ]);
        assert_eq!(cartesian_point(99, &entities, &index), None);
        assert_eq!(vertex_point(110, &entities, &index), None);
        assert_eq!(edge_vertices(120, &entities, &index), None);
        assert_eq!(vertex_point(10, &entities, &index), Some([1.0, 2.0, 3.0]));
        assert_eq!(edge_vertices(20, &entities, &index), Some([10, 10]));
        assert_eq!(
            closure_from(20, &entities, &index),
            HashSet::from([1, 10, 20])
        );

        // A stale index that points at a different, but equally typed, point
        // must fail closed rather than quietly supplying the wrong coordinates.
        index.insert(1, 1);
        assert_eq!(cartesian_point(1, &entities, &index), None);
        assert_eq!(vertex_point(10, &entities, &index), None);
        assert_eq!(closure_from(20, &entities, &index), HashSet::from([10, 20]));
    }
}

#[cfg(test)]
mod spline_layout_tests {
    use super::*;

    #[test]
    fn clamped_layout_validates_authored_knots_and_normalizes_without_merging_spans() {
        assert_eq!(
            normalized_expanded_knots(2, 4, &[3, 1, 3], &[10.0, 12.0, 18.0]),
            Some(vec![0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0])
        );
        for (degree, controls, multiplicities, knots) in [
            (0, 2, [1, 1, 1], [0.0, 0.5, 1.0]),
            (2, 3, [3, 0, 3], [0.0, 0.5, 1.0]),
            (2, 4, [3, 1, 3], [0.0, f64::NAN, 1.0]),
            (2, 4, [3, 1, 3], [0.0, 0.0, 1.0]),
            (2, 7, [3, 4, 3], [0.0, 0.5, 1.0]),
            (2, 5, [3, 1, 3], [0.0, 0.5, 1.0]),
            (2, 4, [3, 1, 3], [0.0, f64::MIN_POSITIVE, f64::MAX]),
        ] {
            assert!(normalized_expanded_knots(degree, controls, &multiplicities, &knots).is_none());
        }
        assert!(ClampedKnotLayout::new(usize::MAX, usize::MAX, &[1, 1], &[0.0, 1.0]).is_none());
    }

    #[test]
    fn layout_separates_authored_validity_from_normalized_and_continuous_proofs() {
        let multiplicities = [2, 2, 2];
        let knots = [0.0, 1.0, 2.0];
        let layout = ClampedKnotLayout::new(1, 4, &multiplicities, &knots);
        assert!(layout.is_some_and(|layout| !layout.has_continuous_spans()));
        let wide_knots = [-f64::MAX, f64::MAX];
        let layout = ClampedKnotLayout::new(1, 2, &[2, 2], &wide_knots);
        assert!(
            layout.is_some_and(|layout| layout.has_continuous_spans() && !layout.has_finite_span())
        );
        assert!(normalized_expanded_knots(1, 2, &[2, 2], &wide_knots).is_none());
    }
}
