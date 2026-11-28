#[cfg(feature = "cad-kernel-monstertruck")]
mod precision_rechart;
use crate::math3::{cross, distance, dot, norm, normalize as normalize3, scale, sub};
use crate::step_entities::{
    cartesian_point, entity_ref, finite_numeric_list as numeric_parameter_list,
    integer_value as integer, number, push_simple,
};
use crate::step_graph::{
    build_index, entity_id, entity_ref_value, simple_record, visit_entity_refs,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
#[cfg(feature = "cad-kernel-monstertruck")]
pub use precision_rechart::{
    SourceCapPrecisionPatch, SourceCapRechartManifest, SourceCapRechartProposal,
    propose_source_cap_rechart,
};
use std::collections::{HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter, Record, SubSuperRecord};

// Geometry below 10 nm is exporter noise for the ECAD/display corpus.  Do not
// let sub-1e-5 mm differences prevent semantic recovery; parameter/weight
// checks remain stricter where they affect the actual STEP parameterization.
const GEOMETRY_TOLERANCE: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.surface_geometry_mm;
const PARAMETER_TOLERANCE: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.surface_parameter;

#[derive(Debug, Default, Clone)]
pub struct VExtrusionStats {
    pub surfaces_recovered: usize,
    pub rational_surfaces_recovered: usize,
    pub profile_curves_created: usize,
    pub orphan_points_removed: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct VExtrusionEvidence {
    pub surface_id: u64,
    pub degree: usize,
    pub control_points_mm: Vec<[f64; 3]>,
    pub knots: Vec<f64>,
    pub weights: Option<Vec<f64>>,
    pub extrusion_mm: [f64; 3],
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlanarSurfaceEvidence {
    pub origin_mm: [f64; 3],
    pub normal: [f64; 3],
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone)]
struct ParsedSurface {
    name: Parameter,
    u_degree: usize,
    v_degree: usize,
    control_points: Vec<Vec<u64>>,
    u_closed: Parameter,
    v_closed: Parameter,
    self_intersect: Parameter,
    u_multiplicities: Parameter,
    v_multiplicities: Parameter,
    u_knots: Parameter,
    v_knots: Parameter,
    knot_spec: Parameter,
    weights: Option<Vec<Vec<Parameter>>>,
}

#[derive(Debug, Clone)]
struct Candidate {
    surface_id: u64,
    name: Parameter,
    u_degree: usize,
    profile_points: Vec<u64>,
    profile_weights: Option<Vec<Parameter>>,
    u_closed: Parameter,
    self_intersect: Parameter,
    u_multiplicities: Parameter,
    u_knots: Parameter,
    knot_spec: Parameter,
    extrusion: [f64; 3],
    max_residual_mm: f64,
    old_points: Vec<u64>,
}

#[expect(
    clippy::too_many_lines,
    reason = "topology recovery keeps sequential fail-closed proof stages explicit for auditability"
)]
pub fn recover_v_extrusion_surfaces(entities: &mut Vec<EntityInstance>) -> VExtrusionStats {
    let mut stats = VExtrusionStats::default();
    if entities.is_empty() {
        return stats;
    }

    let index = build_index(entities);
    let candidate_ids: HashSet<u64> = entities
        .iter()
        .filter_map(|entity| match entity {
            EntityInstance::Complex { id, subsuper } => subsuper
                .0
                .iter()
                .any(|record| record.name == "RATIONAL_B_SPLINE_SURFACE")
                .then_some(*id),
            EntityInstance::Simple { id, record } => {
                (record.name == "B_SPLINE_SURFACE_WITH_KNOTS").then_some(*id)
            }
        })
        .collect();
    if candidate_ids.is_empty() {
        return stats;
    }

    let parents = targeted_inbound_parents(entities, &candidate_ids);
    let mut candidates = Vec::new();

    for &surface_id in &candidate_ids {
        if !surface_is_face_support_only(surface_id, entities, &index, &parents) {
            continue;
        }
        let Some(parsed) = parse_surface(surface_id, entities, &index) else {
            continue;
        };
        let Some(candidate) =
            detect_v_extrusion(surface_id, &parsed, entities, &index, GEOMETRY_TOLERANCE)
        else {
            continue;
        };
        candidates.push(candidate);
    }
    candidates.sort_by_key(|candidate| candidate.surface_id);
    if candidates.is_empty() {
        return stats;
    }

    let mut next_id = entities.iter().map(entity_id).max().unwrap_or(0) + 1;
    let mut old_points = HashSet::new();

    for candidate in candidates {
        let length = norm(candidate.extrusion);
        if !length.is_finite() || length <= GEOMETRY_TOLERANCE {
            continue;
        }
        let direction = [
            candidate.extrusion[0] / length,
            candidate.extrusion[1] / length,
            candidate.extrusion[2] / length,
        ];

        let profile_curve_id = next_id;
        next_id += 1;
        let profile_curve = if let Some(weights) = &candidate.profile_weights {
            stats.rational_surfaces_recovered += 1;
            rational_bspline_curve(
                profile_curve_id,
                candidate.u_degree,
                &candidate.profile_points,
                weights,
                candidate.u_closed.clone(),
                candidate.self_intersect.clone(),
                candidate.u_multiplicities.clone(),
                candidate.u_knots.clone(),
                candidate.knot_spec.clone(),
                candidate.name.clone(),
            )
        } else {
            bspline_curve_with_knots(
                profile_curve_id,
                candidate.u_degree,
                &candidate.profile_points,
                candidate.u_closed.clone(),
                candidate.self_intersect.clone(),
                candidate.u_multiplicities.clone(),
                candidate.u_knots.clone(),
                candidate.knot_spec.clone(),
                candidate.name.clone(),
            )
        };
        entities.push(profile_curve);

        let direction_id = push_simple(
            entities,
            &mut next_id,
            "DIRECTION",
            vec![
                Parameter::String(String::new()),
                Parameter::List(direction.into_iter().map(Parameter::Real).collect()),
            ],
        );
        let vector_id = push_simple(
            entities,
            &mut next_id,
            "VECTOR",
            vec![
                Parameter::String(String::new()),
                entity_ref(direction_id),
                Parameter::Real(length),
            ],
        );

        let Some(surface_idx) = entities
            .iter()
            .position(|entity| entity_id(entity) == candidate.surface_id)
        else {
            continue;
        };
        entities[surface_idx] = EntityInstance::Simple {
            id: candidate.surface_id,
            record: Record {
                name: "SURFACE_OF_LINEAR_EXTRUSION".to_string(),
                parameter: Parameter::List(vec![
                    candidate.name,
                    entity_ref(profile_curve_id),
                    entity_ref(vector_id),
                ]),
            },
        };

        old_points.extend(candidate.old_points);
        stats.surfaces_recovered += 1;
        stats.profile_curves_created += 1;
    }

    if stats.surfaces_recovered == 0 {
        return stats;
    }

    let live_counts = targeted_inbound_counts(entities, &old_points);
    let remove: HashSet<u64> = old_points
        .into_iter()
        .filter(|id| live_counts.get(id).copied().unwrap_or(0) == 0)
        .collect();
    stats.orphan_points_removed = remove.len();
    entities.retain(|entity| !remove.contains(&entity_id(entity)));
    stats
}

fn parse_surface(
    id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<ParsedSurface> {
    match &entities[*index.get(&id)?] {
        EntityInstance::Simple { record, .. } if record.name == "B_SPLINE_SURFACE_WITH_KNOTS" => {
            parse_simple_bspline_surface(record)
        }
        EntityInstance::Complex { subsuper, .. } => parse_complex_rational_surface(subsuper),
        EntityInstance::Simple { .. } => None,
    }
}

fn parse_simple_bspline_surface(record: &Record) -> Option<ParsedSurface> {
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    // Flattened B_SPLINE_SURFACE_WITH_KNOTS:
    // name, u_degree, v_degree, poles, form, u_closed, v_closed,
    // self_intersect, u_mults, v_mults, u_knots, v_knots, knot_spec.
    if params.len() != 13 {
        return None;
    }
    let u_degree = positive_degree(params.get(1)?)?;
    let v_degree = positive_degree(params.get(2)?)?;
    let control_points = parse_control_points(params.get(3)?)?;
    Some(ParsedSurface {
        name: params.first()?.clone(),
        u_degree,
        v_degree,
        control_points,
        u_closed: params.get(5)?.clone(),
        v_closed: params.get(6)?.clone(),
        self_intersect: params.get(7)?.clone(),
        u_multiplicities: params.get(8)?.clone(),
        v_multiplicities: params.get(9)?.clone(),
        u_knots: params.get(10)?.clone(),
        v_knots: params.get(11)?.clone(),
        knot_spec: params.get(12)?.clone(),
        weights: None,
    })
}

fn parse_complex_rational_surface(subsuper: &SubSuperRecord) -> Option<ParsedSurface> {
    let bspline = record_by_name(subsuper, "B_SPLINE_SURFACE")?;
    let knots = record_by_name(subsuper, "B_SPLINE_SURFACE_WITH_KNOTS")?;
    let rational = record_by_name(subsuper, "RATIONAL_B_SPLINE_SURFACE")?;
    let repr = record_by_name(subsuper, "REPRESENTATION_ITEM")?;

    let Parameter::List(bspline_params) = &bspline.parameter else {
        return None;
    };
    if bspline_params.len() != 7 {
        return None;
    }
    let u_degree = positive_degree(bspline_params.first()?)?;
    let v_degree = positive_degree(bspline_params.get(1)?)?;
    let control_points = parse_control_points(bspline_params.get(2)?)?;

    let Parameter::List(knot_params) = &knots.parameter else {
        return None;
    };
    if knot_params.len() != 5 {
        return None;
    }

    let Parameter::List(rational_params) = &rational.parameter else {
        return None;
    };
    let Parameter::List(weight_rows) = rational_params.first()? else {
        return None;
    };
    let mut weights = Vec::with_capacity(weight_rows.len());
    for row in weight_rows {
        let Parameter::List(items) = row else {
            return None;
        };
        weights.push(items.clone());
    }
    if weights.len() != control_points.len()
        || weights
            .iter()
            .zip(control_points.iter())
            .any(|(weights, points)| weights.len() != points.len())
    {
        return None;
    }

    let Parameter::List(repr_params) = &repr.parameter else {
        return None;
    };
    let name = repr_params
        .first()
        .cloned()
        .unwrap_or(Parameter::String(String::new()));

    Some(ParsedSurface {
        name,
        u_degree,
        v_degree,
        control_points,
        u_closed: bspline_params.get(4)?.clone(),
        v_closed: bspline_params.get(5)?.clone(),
        self_intersect: bspline_params.get(6)?.clone(),
        u_multiplicities: knot_params.first()?.clone(),
        v_multiplicities: knot_params.get(1)?.clone(),
        u_knots: knot_params.get(2)?.clone(),
        v_knots: knot_params.get(3)?.clone(),
        knot_spec: knot_params.get(4)?.clone(),
        weights: Some(weights),
    })
}

fn parse_control_points(parameter: &Parameter) -> Option<Vec<Vec<u64>>> {
    let Parameter::List(rows) = parameter else {
        return None;
    };
    let mut control_points = Vec::with_capacity(rows.len());
    for row in rows {
        let Parameter::List(items) = row else {
            return None;
        };
        let ids: Option<Vec<u64>> = items.iter().map(entity_ref_value).collect();
        control_points.push(ids?);
    }
    if control_points.is_empty()
        || control_points[0].is_empty()
        || control_points
            .iter()
            .any(|row| row.len() != control_points[0].len())
    {
        return None;
    }
    Some(control_points)
}

fn positive_degree(parameter: &Parameter) -> Option<usize> {
    match integer(parameter)? {
        degree if degree > 0 => usize::try_from(degree).ok(),
        _ => None,
    }
}

fn is_not_true(parameter: &Parameter) -> bool {
    matches!(parameter, Parameter::Enumeration(value) if value == "F" || value == "U")
}

fn detect_v_extrusion(
    surface_id: u64,
    surface: &ParsedSurface,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    geometry_tolerance_mm: f64,
) -> Option<Candidate> {
    // Deliberately only recover the parameter-order-preserving case:
    // S(u,v) = profile(u) + v*D. U-sweep recovery would swap the
    // surface parameters and was observed to change how OCCT rebuilds
    // trims/pcurves even when the surface locus itself is exact.
    if !is_not_true(&surface.v_closed)
        || surface.control_points.len() < 2
        || !geometry_tolerance_mm.is_finite()
        || geometry_tolerance_mm < 0.0
    {
        return None;
    }

    let columns = surface.control_points.first()?.len();
    let coordinates = unit_affine_v_coordinates(surface, columns)?;
    // Validate the profile as well: the tensor-product identity assumes
    // valid nonnegative partition-of-unity basis functions in both axes.
    normalized_expanded_knots(
        surface.u_degree,
        surface.control_points.len(),
        &integer_parameter_list(&surface.u_multiplicities)?,
        &numeric_parameter_list(&surface.u_knots)?,
    )?;

    let pole = |row: usize, column: usize| {
        let point = cartesian_point(surface.control_points[row][column], entities, index)?;
        let weight = match &surface.weights {
            Some(weights) => number(&weights[row][column])?,
            None => 1.0,
        };
        Some((point, weight))
    };
    let (extrusion, max_residual_mm) = certify_affine_sweep(
        surface.control_points.len(),
        &coordinates,
        pole,
        geometry_tolerance_mm,
    )?;
    let profile_points = surface.control_points.iter().map(|row| row[0]).collect();
    let profile_weights = surface
        .weights
        .as_ref()
        .map(|rows| rows.iter().map(|row| row[0].clone()).collect());

    let old_points = surface.control_points.iter().flatten().copied().collect();
    Some(Candidate {
        surface_id,
        name: surface.name.clone(),
        u_degree: surface.u_degree,
        profile_points,
        profile_weights,
        u_closed: surface.u_closed.clone(),
        self_intersect: surface.self_intersect.clone(),
        u_multiplicities: surface.u_multiplicities.clone(),
        u_knots: surface.u_knots.clone(),
        knot_spec: surface.knot_spec.clone(),
        extrusion,
        max_residual_mm,
        old_points,
    })
}

/// Recover the parameter-oriented normal of a planar B-spline control net.
///
/// STEP's control grid is indexed [u][v]. Its surface normal is
/// `derivative_u` × `derivative_v`, not the reverse. Finding two arbitrary
/// noncollinear control points in flattened storage reverses that order when
/// the first neighboring point varies in v (the common case).
///
/// The normal must also have consistent sense on every nondegenerate control
/// cell; a planar but folded net does not establish a globally oriented face.
fn oriented_planar_control_net_normal(grid: &[Vec<[f64; 3]>]) -> Option<[f64; 3]> {
    let columns = grid.first()?.len();
    if grid.len() < 2 || columns < 2 || grid.iter().any(|row| row.len() != columns) {
        return None;
    }

    let mut reference = None;
    for pair in grid.windows(2) {
        for column in 0..columns - 1 {
            let [p00, p01, p10, p11] = [
                pair[0][column],
                pair[0][column + 1],
                pair[1][column],
                pair[1][column + 1],
            ];
            // Four corner-wise directional derivatives, each with the
            // positive u and v coordinate directions (not traversal order).
            for (u, v) in [
                (sub(p10, p00), sub(p01, p00)),
                (sub(p10, p00), sub(p11, p10)),
                (sub(p11, p01), sub(p01, p00)),
                (sub(p11, p01), sub(p11, p10)),
            ] {
                let cross_uv = cross(u, v);
                let length = norm(cross_uv);
                let scale = norm(u) * norm(v);
                if !length.is_finite() || !scale.is_finite() {
                    return None;
                }
                if length <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_straightness_length_mm * scale
                {
                    continue;
                }
                let normal = normalize(cross_uv)?;
                if let Some(previous) = reference {
                    if dot(normal, previous)
                        < 1.0 - DEFAULT_STEP_RECOVERY_TOLERANCES.source_axis_direction_cosine
                    {
                        return None;
                    }
                } else {
                    reference = Some(normal);
                }
            }
        }
    }
    reference
}

pub fn analyze_planar_surface(
    surface_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    geometry_tolerance_mm: f64,
) -> Option<PlanarSurfaceEvidence> {
    if !geometry_tolerance_mm.is_finite() || geometry_tolerance_mm < 0.0 {
        return None;
    }
    let parsed = parse_surface(surface_id, entities, index)?;

    if let Some(weight_rows) = &parsed.weights {
        for row in weight_rows {
            for weight in row {
                let value = number(weight)?;
                if !value.is_finite() || value <= 0.0 {
                    return None;
                }
            }
        }
    }

    let grid = parsed
        .control_points
        .iter()
        .map(|row| {
            row.iter()
                .map(|&id| cartesian_point(id, entities, index))
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    let origin_mm = *grid.first()?.first()?;
    let normal = oriented_planar_control_net_normal(&grid)?;
    let max_residual_mm = grid
        .iter()
        .flatten()
        .map(|&point| dot(normal, sub(point, origin_mm)).abs())
        .fold(0.0_f64, f64::max);
    (max_residual_mm <= geometry_tolerance_mm).then_some(PlanarSurfaceEvidence {
        origin_mm,
        normal,
        max_residual_mm,
    })
}

/// Extract the authored rational tensor, without changing its surface chart.
pub fn analyze_toroidal_surface(
    surface_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    tolerance: f64,
) -> Option<crate::brep::TorusSupport> {
    use monstertruck_geometry::{analytic_torus_tensor::certified_toroidal_tensor, prelude::*};
    let parsed = parse_surface(surface_id, entities, index)?;
    if parsed.u_degree < 2 || parsed.v_degree < 2 {
        return None;
    }
    let weights = parsed.weights?;
    let u_knots = normalized_expanded_knots(
        parsed.u_degree,
        parsed.control_points.len(),
        &integer_parameter_list(&parsed.u_multiplicities)?,
        &numeric_parameter_list(&parsed.u_knots)?,
    )?;
    let v_knots = normalized_expanded_knots(
        parsed.v_degree,
        parsed.control_points.first()?.len(),
        &integer_parameter_list(&parsed.v_multiplicities)?,
        &numeric_parameter_list(&parsed.v_knots)?,
    )?;
    let scale = weights
        .iter()
        .flatten()
        .map(number)
        .collect::<Option<Vec<_>>>()?
        .into_iter()
        .try_fold(0.0_f64, |max, w| {
            (w.is_finite() && w > 0.0).then_some(max.max(w))
        })?;
    let controls = parsed
        .control_points
        .iter()
        .zip(weights)
        .map(|(row, weights)| {
            row.iter()
                .zip(weights)
                .map(|(&id, w)| {
                    let [x, y, z] = cartesian_point(id, entities, index)?;
                    let w = number(&w)? / scale;
                    (w > 0.0).then_some(Vector4::new(x * w, y * w, z * w, w))
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    let net = BsplineSurface::new(
        (
            KnotVector::try_from(u_knots).ok()?,
            KnotVector::try_from(v_knots).ok()?,
        ),
        controls,
    )
    .ok()?;
    let chart = certified_toroidal_tensor(&net, tolerance)?;
    Some(crate::brep::TorusSupport {
        center_mm: [chart.center.x, chart.center.y, chart.center.z],
        axis: [chart.axis.x, chart.axis.y, chart.axis.z],
        x_direction: [chart.radial.x, chart.radial.y, chart.radial.z],
        major_radius_mm: chart.major_radius,
        minor_radius_mm: chart.minor_radius,
        chart_outward: chart.outward,
    })
}

pub fn analyze_v_extrusion_surface(
    surface_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    geometry_tolerance_mm: f64,
) -> Option<VExtrusionEvidence> {
    let parsed = parse_surface(surface_id, entities, index)?;
    let candidate =
        detect_v_extrusion(surface_id, &parsed, entities, index, geometry_tolerance_mm)?;
    let control_points_mm = candidate
        .profile_points
        .iter()
        .map(|&id| cartesian_point(id, entities, index))
        .collect::<Option<Vec<_>>>()?;
    let multiplicities = integer_parameter_list(&candidate.u_multiplicities)?;
    let knot_values = numeric_parameter_list(&candidate.u_knots)?;
    let knots = normalized_expanded_knots(
        candidate.u_degree,
        control_points_mm.len(),
        &multiplicities,
        &knot_values,
    )?;
    let weights = match candidate.profile_weights.as_ref() {
        Some(items) => Some(
            items
                .iter()
                .map(|item| number(item).filter(|value| value.is_finite() && *value > 0.0))
                .collect::<Option<Vec<_>>>()?,
        ),
        None => None,
    };

    Some(VExtrusionEvidence {
        surface_id,
        degree: candidate.u_degree,
        control_points_mm,
        knots,
        weights,
        extrusion_mm: candidate.extrusion,
        max_residual_mm: candidate.max_residual_mm,
    })
}

/// Return both actual boundary control polygons of a linear tensor-product
/// strip. Proof may normalize knot intervals because it checks the original
/// full trim; a swapped U/V chart reverses the surface normal.
pub fn boundary_strip_profiles(
    surface_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<([crate::brep::BSplineSupport; 2], bool)> {
    use crate::brep::BSplineSupport;
    let surface = parse_surface(surface_id, entities, index)?;
    if !is_not_true(&surface.u_closed)
        || !is_not_true(&surface.v_closed)
        || !is_not_true(&surface.self_intersect)
    {
        return None;
    }
    let rows = surface.control_points.len();
    let columns = surface.control_points.first()?.len();
    let (swapped, degree, multiplicities, values, sweep_multiplicities, sweep_values) =
        if surface.v_degree == 1 && columns == 2 {
            (
                false,
                surface.u_degree,
                &surface.u_multiplicities,
                &surface.u_knots,
                &surface.v_multiplicities,
                &surface.v_knots,
            )
        } else if surface.u_degree == 1 && rows == 2 {
            (
                true,
                surface.v_degree,
                &surface.v_multiplicities,
                &surface.v_knots,
                &surface.u_multiplicities,
                &surface.u_knots,
            )
        } else {
            return None;
        };
    if surface
        .control_points
        .iter()
        .any(|row| row.len() != columns)
    {
        return None;
    }
    normalized_expanded_knots(
        1,
        2,
        &integer_parameter_list(sweep_multiplicities)?,
        &numeric_parameter_list(sweep_values)?,
    )?;
    let count = if swapped { columns } else { rows };
    let knots = normalized_expanded_knots(
        degree,
        count,
        &integer_parameter_list(multiplicities)?,
        &numeric_parameter_list(values)?,
    )?;
    let profile = |side: usize| -> Option<BSplineSupport> {
        let ij = |i: usize| if swapped { (side, i) } else { (i, side) };
        let control_points_mm = (0..count)
            .map(|i| {
                let (row, col) = ij(i);
                cartesian_point(surface.control_points[row][col], entities, index)
            })
            .collect::<Option<Vec<_>>>()?;
        let weights = if let Some(weights) = &surface.weights {
            Some(
                (0..count)
                    .map(|i| {
                        let (row, col) = ij(i);
                        number(weights.get(row)?.get(col)?).filter(|w| w.is_finite() && *w > 0.)
                    })
                    .collect::<Option<Vec<_>>>()?,
            )
        } else {
            None
        };
        Some(BSplineSupport {
            degree,
            control_points_mm,
            knots: knots.clone(),
            weights,
        })
    };
    Some(([profile(0)?, profile(1)?], swapped))
}

fn integer_parameter_list(parameter: &Parameter) -> Option<Vec<usize>> {
    let Parameter::List(items) = parameter else {
        return None;
    };
    items
        .iter()
        .map(|item| {
            usize::try_from(integer(item)?)
                .ok()
                .filter(|value| *value > 0)
        })
        .collect()
}

fn normalized_expanded_knots(
    degree: usize,
    control_points: usize,
    multiplicities: &[usize],
    knot_values: &[f64],
) -> Option<Vec<f64>> {
    let order = degree.checked_add(1)?;
    let expected_knots = control_points.checked_add(order)?;
    let total_multiplicity = multiplicities
        .iter()
        .try_fold(0usize, |sum, &value| sum.checked_add(value))?;
    if degree == 0
        || control_points < order
        || multiplicities.len() != knot_values.len()
        || multiplicities.len() < 2
        || multiplicities.first().copied()? != order
        || multiplicities.last().copied()? != order
        || total_multiplicity != expected_knots
        || multiplicities[1..multiplicities.len() - 1]
            .iter()
            .any(|&multiplicity| multiplicity > degree)
        || knot_values.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return None;
    }
    let start = *knot_values.first()?;
    let end = *knot_values.last()?;
    let span = end - start;
    if !span.is_finite() || span <= 0.0 {
        return None;
    }
    let mut expanded = Vec::with_capacity(expected_knots);
    for (&value, &multiplicity) in knot_values.iter().zip(multiplicities) {
        let normalized = (value - start) / span;
        expanded.extend(std::iter::repeat_n(normalized, multiplicity));
    }
    Some(expanded)
}

#[expect(
    clippy::too_many_arguments,
    reason = "STEP B-spline entity construction mirrors the schema fields directly"
)]
fn bspline_curve_with_knots(
    id: u64,
    degree: usize,
    points: &[u64],
    closed: Parameter,
    self_intersect: Parameter,
    multiplicities: Parameter,
    knots: Parameter,
    knot_spec: Parameter,
    name: Parameter,
) -> EntityInstance {
    EntityInstance::Simple {
        id,
        record: Record {
            name: "B_SPLINE_CURVE_WITH_KNOTS".to_string(),
            parameter: Parameter::List(vec![
                name,
                Parameter::Integer(i64::try_from(degree).unwrap_or(i64::MAX)),
                Parameter::List(points.iter().copied().map(entity_ref).collect()),
                Parameter::Enumeration("UNSPECIFIED".to_string()),
                closed,
                self_intersect,
                multiplicities,
                knots,
                knot_spec,
            ]),
        },
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "STEP B-spline entity construction mirrors the schema fields directly"
)]
fn rational_bspline_curve(
    id: u64,
    degree: usize,
    points: &[u64],
    weights: &[Parameter],
    closed: Parameter,
    self_intersect: Parameter,
    multiplicities: Parameter,
    knots: Parameter,
    knot_spec: Parameter,
    name: Parameter,
) -> EntityInstance {
    EntityInstance::Complex {
        id,
        subsuper: SubSuperRecord(vec![
            empty_record("BOUNDED_CURVE"),
            Record {
                name: "B_SPLINE_CURVE".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::Integer(i64::try_from(degree).unwrap_or(i64::MAX)),
                    Parameter::List(points.iter().copied().map(entity_ref).collect()),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                    closed,
                    self_intersect,
                ]),
            },
            Record {
                name: "B_SPLINE_CURVE_WITH_KNOTS".to_string(),
                parameter: Parameter::List(vec![multiplicities, knots, knot_spec]),
            },
            empty_record("CURVE"),
            empty_record("GEOMETRIC_REPRESENTATION_ITEM"),
            Record {
                name: "RATIONAL_B_SPLINE_CURVE".to_string(),
                parameter: Parameter::List(vec![Parameter::List(weights.to_vec())]),
            },
            Record {
                name: "REPRESENTATION_ITEM".to_string(),
                parameter: Parameter::List(vec![name]),
            },
        ]),
    }
}

fn empty_record(name: &str) -> Record {
    Record {
        name: name.to_string(),
        parameter: Parameter::List(Vec::new()),
    }
}

fn record_by_name<'a>(subsuper: &'a SubSuperRecord, name: &str) -> Option<&'a Record> {
    subsuper.0.iter().find(|record| record.name == name)
}

fn surface_is_face_support_only(
    surface_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    parents: &HashMap<u64, Vec<u64>>,
) -> bool {
    let Some(parent_ids) = parents.get(&surface_id) else {
        return false;
    };
    !parent_ids.is_empty()
        && parent_ids.iter().all(|parent_id| {
            let Some(&parent_index) = index.get(parent_id) else {
                return false;
            };
            let Some(record) = simple_record(&entities[parent_index]) else {
                return false;
            };
            if record.name != "ADVANCED_FACE" {
                return false;
            }
            let Parameter::List(params) = &record.parameter else {
                return false;
            };
            params.get(2).and_then(entity_ref_value) == Some(surface_id)
        })
}

fn targeted_inbound_parents(
    entities: &[EntityInstance],
    targets: &HashSet<u64>,
) -> HashMap<u64, Vec<u64>> {
    let mut out = HashMap::<u64, Vec<u64>>::new();
    for entity in entities {
        let parent = entity_id(entity);
        visit_entity_refs(entity, &mut |child| {
            if targets.contains(&child) {
                out.entry(child).or_default().push(parent);
            }
        });
    }
    out
}

fn targeted_inbound_counts(
    entities: &[EntityInstance],
    targets: &HashSet<u64>,
) -> HashMap<u64, usize> {
    let mut out = HashMap::<u64, usize>::new();
    for entity in entities {
        visit_entity_refs(entity, &mut |child| {
            if targets.contains(&child) {
                *out.entry(child).or_default() += 1;
            }
        });
    }
    out
}

/// Greville abscissae are the unique B-spline coefficients of the
/// identity function on a clamped, nondegenerate knot interval. Retain the
/// unit chart so the native STEP extrusion has the same parameter order.
fn unit_affine_v_coordinates(surface: &ParsedSurface, columns: usize) -> Option<Vec<f64>> {
    let multiplicities = integer_parameter_list(&surface.v_multiplicities)?;
    let knots = numeric_parameter_list(&surface.v_knots)?;
    let start = *knots.first()?;
    let end = *knots.last()?;
    if start.abs() > PARAMETER_TOLERANCE || (end - 1.0).abs() > PARAMETER_TOLERANCE {
        return None;
    }
    let expanded = normalized_expanded_knots(surface.v_degree, columns, &multiplicities, &knots)?;
    Some(
        affine_sweep_coordinates(surface.v_degree, columns, &expanded)?
            .into_iter()
            .map(|coordinate| coordinate.mul_add(end - start, start))
            .collect(),
    )
}

/// The normalized Greville abscissae are the coefficients of the affine
/// sweep parameter on a clamped, nondegenerate knot vector. No evaluation
/// or tessellation of the represented surface is needed.
pub fn affine_sweep_coordinates(degree: usize, count: usize, knots: &[f64]) -> Option<Vec<f64>> {
    let order = degree.checked_add(1)?;
    if degree == 0
        || count < order
        || knots.len() != count.checked_add(order)?
        || knots.iter().any(|knot| !knot.is_finite())
        || knots.windows(2).any(|pair| pair[0] > pair[1])
    {
        return None;
    }
    let start = knots[0];
    let end = knots[count];
    let span = end - start;
    if !span.is_finite()
        || span <= 0.0
        || knots[..order]
            .iter()
            .any(|knot| knot.to_bits() != start.to_bits())
        || knots[count..]
            .iter()
            .any(|knot| knot.to_bits() != end.to_bits())
        || knots[order..count]
            .iter()
            .any(|knot| *knot <= start || *knot >= end)
        || knots[order..count]
            .windows(order)
            .any(|run| run[0].to_bits() == run[degree].to_bits())
    {
        return None;
    }
    let degree_f64 = f64::from(u32::try_from(degree).ok()?);
    Some(
        (0..count)
            .map(|i| {
                knots[i + 1..=i + degree]
                    .iter()
                    .map(|knot| (knot - start) / span)
                    .sum::<f64>()
                    / degree_f64
            })
            .collect(),
    )
}

/// Certify the complete affine sweep control net for both parsed STEP and
/// imported native surfaces. Positive weights constant along the sweep
/// cancel its basis in the rational denominator. By partition of unity,
/// the largest Euclidean control residual bounds the entire surface error.
pub fn certify_affine_sweep(
    rows: usize,
    coordinates: &[f64],
    pole: impl Fn(usize, usize) -> Option<([f64; 3], f64)>,
    tolerance: f64,
) -> Option<([f64; 3], f64)> {
    if rows < 2 || coordinates.len() < 2 || !tolerance.is_finite() || tolerance < 0.0 {
        return None;
    }
    let last = coordinates.len() - 1;
    let (first_point, _) = pole(0, 0)?;
    let (last_point, _) = pole(0, last)?;
    let extrusion = sub(last_point, first_point);
    let length = norm(extrusion);
    if !length.is_finite() || length <= tolerance {
        return None;
    }
    let mut max_residual = 0.0_f64;
    for row in 0..rows {
        let (origin, weight) = pole(row, 0)?;
        if !weight.is_finite() || weight <= 0.0 {
            return None;
        }
        for (column, &coordinate) in coordinates.iter().enumerate() {
            let (point, current_weight) = pole(row, column)?;
            if current_weight.to_bits() != weight.to_bits() {
                return None;
            }
            let residual = distance(sub(point, origin), scale(extrusion, coordinate));
            if !residual.is_finite() || residual > tolerance {
                return None;
            }
            max_residual = max_residual.max(residual);
        }
    }
    Some((extrusion, max_residual))
}

fn normalize(vector: [f64; 3]) -> Option<[f64; 3]> { normalize3(vector, 0.0) }

#[cfg(test)]
mod affine_tests;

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

    fn rational_surface(id: u64, rows: [[u64; 2]; 3], weights: [[f64; 2]; 3]) -> EntityInstance {
        EntityInstance::Complex {
            id,
            subsuper: SubSuperRecord(vec![
                empty_record("BOUNDED_SURFACE"),
                Record {
                    name: "B_SPLINE_SURFACE".to_string(),
                    parameter: Parameter::List(vec![
                        Parameter::Integer(2),
                        Parameter::Integer(1),
                        Parameter::List(
                            rows.into_iter()
                                .map(|row| {
                                    Parameter::List(row.into_iter().map(entity_ref).collect())
                                })
                                .collect(),
                        ),
                        Parameter::Enumeration("UNSPECIFIED".to_string()),
                        Parameter::Enumeration("F".to_string()),
                        Parameter::Enumeration("F".to_string()),
                        Parameter::Enumeration("F".to_string()),
                    ]),
                },
                Record {
                    name: "B_SPLINE_SURFACE_WITH_KNOTS".to_string(),
                    parameter: Parameter::List(vec![
                        Parameter::List(vec![Parameter::Integer(3), Parameter::Integer(3)]),
                        Parameter::List(vec![Parameter::Integer(2), Parameter::Integer(2)]),
                        Parameter::List(vec![Parameter::Real(0.0), Parameter::Real(1.0)]),
                        Parameter::List(vec![Parameter::Real(0.0), Parameter::Real(1.0)]),
                        Parameter::Enumeration("UNSPECIFIED".to_string()),
                    ]),
                },
                empty_record("GEOMETRIC_REPRESENTATION_ITEM"),
                Record {
                    name: "RATIONAL_B_SPLINE_SURFACE".to_string(),
                    parameter: Parameter::List(vec![Parameter::List(
                        weights
                            .into_iter()
                            .map(|row| {
                                Parameter::List(row.into_iter().map(Parameter::Real).collect())
                            })
                            .collect(),
                    )]),
                },
                Record {
                    name: "REPRESENTATION_ITEM".to_string(),
                    parameter: Parameter::List(vec![Parameter::String(String::new())]),
                },
                empty_record("SURFACE"),
            ]),
        }
    }

    fn bspline_surface(id: u64, rows: [[u64; 2]; 3]) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "B_SPLINE_SURFACE_WITH_KNOTS".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    Parameter::Integer(2),
                    Parameter::Integer(1),
                    Parameter::List(
                        rows.into_iter()
                            .map(|row| Parameter::List(row.into_iter().map(entity_ref).collect()))
                            .collect(),
                    ),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::Enumeration("F".to_string()),
                    Parameter::List(vec![Parameter::Integer(3), Parameter::Integer(3)]),
                    Parameter::List(vec![Parameter::Integer(2), Parameter::Integer(2)]),
                    Parameter::List(vec![Parameter::Real(0.0), Parameter::Real(1.0)]),
                    Parameter::List(vec![Parameter::Real(0.0), Parameter::Real(1.0)]),
                    Parameter::Enumeration("UNSPECIFIED".to_string()),
                ]),
            },
        }
    }

    fn face(id: u64, surface: u64) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "ADVANCED_FACE".to_string(),
                parameter: Parameter::List(vec![
                    Parameter::String(String::new()),
                    Parameter::List(Vec::new()),
                    entity_ref(surface),
                    Parameter::Enumeration("T".to_string()),
                ]),
            },
        }
    }

    #[test]
    fn proves_planar_bspline_control_nets() -> anyhow::Result<()> {
        let entities = vec![
            point(1, [0.0, 0.0, 3.0]),
            point(2, [0.0, 2.0, 3.0]),
            point(3, [1.0, 0.0, 3.0]),
            point(4, [1.0, 2.0, 3.0]),
            point(5, [2.0, 0.0, 3.0]),
            point(6, [2.0, 2.0, 3.0]),
            bspline_surface(10, [[1, 2], [3, 4], [5, 6]]),
        ];
        let index = build_index(&entities);
        let evidence = analyze_planar_surface(10, &entities, &index, 1.0e-7)
            .ok_or_else(|| anyhow::anyhow!("planar control net should prove a plane"))?;
        assert!(evidence.max_residual_mm <= 1.0e-12);
        assert!((evidence.origin_mm[2] - 3.0).abs() <= 1.0e-12);
        assert!((evidence.normal[2] - 1.0).abs() <= 1.0e-12);

        let rational = vec![
            point(1, [0.0, 0.0, 3.0]),
            point(2, [0.0, 2.0, 3.0]),
            point(3, [1.0, 0.0, 3.0]),
            point(4, [1.0, 2.0, 3.0]),
            point(5, [2.0, 0.0, 3.0]),
            point(6, [2.0, 2.0, 3.0]),
            rational_surface(
                10,
                [[1, 2], [3, 4], [5, 6]],
                [[1.0, 1.0], [0.8, 0.8], [1.0, 1.0]],
            ),
        ];
        let index = build_index(&rational);
        let evidence = analyze_planar_surface(10, &rational, &index, 1.0e-7).ok_or_else(|| {
            anyhow::anyhow!("positive rational planar control net should prove a plane")
        })?;
        assert!(evidence.max_residual_mm <= 1.0e-12);
        Ok(())
    }

    #[test]
    fn planar_control_net_respects_parameter_order_and_refuses_folded_normals() {
        let rectangular = vec![
            vec![[0.0, 0.0, 3.0], [0.0, 1.0, 3.0]],
            vec![[2.0, 0.0, 3.0], [2.0, 1.0, 3.0]],
        ];
        let forward = oriented_planar_control_net_normal(&rectangular);
        assert_eq!(forward, Some([0.0, 0.0, 1.0]));
        let reversed_u = rectangular.into_iter().rev().collect::<Vec<_>>();
        assert_eq!(
            oriented_planar_control_net_normal(&reversed_u),
            Some([0.0, 0.0, -1.0])
        );

        // A tilted plane also needs the native u x v orientation; the
        // normal is not restricted to an axis-aligned unit vector.
        let tilted = [
            [[1.0, 0.0, 1.0], [1.0, 1.0, 2.0]],
            [[3.0, 0.0, 1.0], [3.0, 1.0, 2.0]],
        ]
        .map(Vec::from);
        let unit = 1.0 / 2.0_f64.sqrt();
        let oriented = oriented_planar_control_net_normal(&tilted);
        assert_eq!(oriented, Some([0.0, -unit, unit]));

        // All points lie on z=3, but u folds back on itself. It has no
        // single globally valid oriented normal, even at zero planarity error.
        let folded = vec![
            vec![[0.0, 0.0, 3.0], [0.0, 1.0, 3.0]],
            vec![[2.0, 0.0, 3.0], [2.0, 1.0, 3.0]],
            vec![[1.0, 0.0, 3.0], [1.0, 1.0, 3.0]],
        ];
        assert_eq!(oriented_planar_control_net_normal(&folded), None);
    }

    #[test]
    fn rejects_nonplanar_bspline_control_net() {
        let entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [0.0, 2.0, 0.0]),
            point(3, [1.0, 0.0, 0.0]),
            point(4, [1.0, 2.0, 0.0]),
            point(5, [2.0, 0.0, 0.0]),
            point(6, [2.0, 2.0, 0.01]),
            bspline_surface(10, [[1, 2], [3, 4], [5, 6]]),
        ];
        let index = build_index(&entities);
        assert!(analyze_planar_surface(10, &entities, &index, 1.0e-7).is_none());
    }

    #[test]
    fn recovers_parameter_order_preserving_non_rational_v_extrusion() -> anyhow::Result<()> {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [0.0, 2.0, 0.0]),
            point(3, [1.0, 0.0, 0.0]),
            point(4, [1.0, 2.0, 0.0]),
            point(5, [2.0, 0.0, 0.0]),
            point(6, [2.0, 2.0, 0.0]),
            bspline_surface(10, [[1, 2], [3, 4], [5, 6]]),
            face(11, 10),
        ];
        let stats = recover_v_extrusion_surfaces(&mut entities);
        assert_eq!(stats.surfaces_recovered, 1);
        assert_eq!(stats.rational_surfaces_recovered, 0);
        assert_eq!(stats.profile_curves_created, 1);

        let index = build_index(&entities);
        let surface = simple_record(&entities[index[&10]])
            .ok_or_else(|| anyhow::anyhow!("expected test value"))?;
        assert_eq!(surface.name, "SURFACE_OF_LINEAR_EXTRUSION");
        assert!(entities.iter().any(|entity| matches!(
            entity,
            EntityInstance::Simple { record, .. }
                if record.name == "B_SPLINE_CURVE_WITH_KNOTS"
        )));

        // V-extrusion recovery creates the profile after the normal first
        // Bezier pass. The generated non-rational profile is immediately
        // eligible for exact Bezier canonicalization because its only surface
        // consumer is the recovered extrusion and that surface is used only
        // topologically by ADVANCED_FACE.
        let bezier = crate::bezier_recovery::recover_exact_bezier_curves(&mut entities);
        assert_eq!(bezier.curves_recovered, 1);
        assert!(entities.iter().any(|entity| matches!(
            entity,
            EntityInstance::Simple { record, .. } if record.name == "BEZIER_CURVE"
        )));
        Ok(())
    }

    #[test]
    fn recovers_parameter_order_preserving_rational_v_extrusion() -> anyhow::Result<()> {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [0.0, 2.0, 0.0]),
            point(3, [1.0, 0.0, 0.0]),
            point(4, [1.0, 2.0, 0.0]),
            point(5, [2.0, 0.0, 0.0]),
            point(6, [2.0, 2.0, 0.0]),
            rational_surface(
                10,
                [[1, 2], [3, 4], [5, 6]],
                [[1.0, 1.0], [0.8, 0.8], [1.0, 1.0]],
            ),
            face(11, 10),
        ];
        let stats = recover_v_extrusion_surfaces(&mut entities);
        assert_eq!(stats.surfaces_recovered, 1);
        assert_eq!(stats.rational_surfaces_recovered, 1);
        assert_eq!(stats.profile_curves_created, 1);
        let index = build_index(&entities);
        let surface = simple_record(&entities[index[&10]])
            .ok_or_else(|| anyhow::anyhow!("expected test value"))?;
        assert_eq!(surface.name, "SURFACE_OF_LINEAR_EXTRUSION");
        assert!(entities.iter().any(|entity| matches!(
            entity,
            EntityInstance::Complex { subsuper, .. }
                if subsuper.0.iter().any(|r| r.name == "RATIONAL_B_SPLINE_CURVE")
        )));
        Ok(())
    }

    #[test]
    fn rejects_weight_change_across_sweep() {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [0.0, 2.0, 0.0]),
            point(3, [1.0, 0.0, 0.0]),
            point(4, [1.0, 2.0, 0.0]),
            point(5, [2.0, 0.0, 0.0]),
            point(6, [2.0, 2.0, 0.0]),
            rational_surface(
                10,
                [[1, 2], [3, 4], [5, 6]],
                [[1.0, 1.0], [0.8, 0.7], [1.0, 1.0]],
            ),
            face(11, 10),
        ];
        assert_eq!(
            recover_v_extrusion_surfaces(&mut entities).surfaces_recovered,
            0
        );
    }

    #[test]
    fn rejects_non_unit_v_parameterization() {
        let mut surface = rational_surface(
            10,
            [[1, 2], [3, 4], [5, 6]],
            [[1.0, 1.0], [0.8, 0.8], [1.0, 1.0]],
        );
        let EntityInstance::Complex { subsuper, .. } = &mut surface else {
            unreachable!();
        };
        let Parameter::List(knot_params) = &mut subsuper.0[2].parameter else {
            unreachable!();
        };
        knot_params[3] = Parameter::List(vec![Parameter::Real(2.0), Parameter::Real(4.0)]);

        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [0.0, 2.0, 0.0]),
            point(3, [1.0, 0.0, 0.0]),
            point(4, [1.0, 2.0, 0.0]),
            point(5, [2.0, 0.0, 0.0]),
            point(6, [2.0, 2.0, 0.0]),
            surface,
            face(11, 10),
        ];
        assert_eq!(
            recover_v_extrusion_surfaces(&mut entities).surfaces_recovered,
            0
        );
    }

    #[test]
    fn rejects_v_closed_surface() {
        let mut surface = rational_surface(
            10,
            [[1, 2], [3, 4], [5, 6]],
            [[1.0, 1.0], [0.8, 0.8], [1.0, 1.0]],
        );
        let EntityInstance::Complex { subsuper, .. } = &mut surface else {
            unreachable!();
        };
        let Parameter::List(bspline_params) = &mut subsuper.0[1].parameter else {
            unreachable!();
        };
        bspline_params[5] = Parameter::Enumeration("T".to_string());

        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [0.0, 2.0, 0.0]),
            point(3, [1.0, 0.0, 0.0]),
            point(4, [1.0, 2.0, 0.0]),
            point(5, [2.0, 0.0, 0.0]),
            point(6, [2.0, 2.0, 0.0]),
            surface,
            face(11, 10),
        ];
        assert_eq!(
            recover_v_extrusion_surfaces(&mut entities).surfaces_recovered,
            0
        );
    }
}
