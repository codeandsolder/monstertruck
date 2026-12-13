use monstertruck_io::step::load::StepModelSpace;
use monstertruck_io::step::load::source::EntityRecords;
#[cfg(feature = "cad-kernel-monstertruck")]
mod precision_rechart;
#[cfg(test)]
use crate::math3::distance;
use crate::math3::{cross, dot, norm, normalize as normalize3, sub};
use crate::step_entities::{
    ClampedKnotLayout, cartesian_point, entity_ref, finite_numeric_list as numeric_parameter_list,
    integer_value as integer, normalized_expanded_knots, number, positive_integer_list,
};
use crate::step_graph::{
    build_index, entity_id, entity_ref_value, indexed_entity, simple_record, visit_entity_refs,
};
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use monstertruck_geometry::analytic_affine_sweep::{
    affine_sweep_coordinates, certify_affine_sweep,
};
#[cfg(feature = "cad-kernel-monstertruck")]
pub use precision_rechart::{
    SourceCapPrecisionPatch, SourceCapRechartManifest, SourceCapRechartProposal,
    propose_source_cap_rechart,
};
use std::collections::{HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter, Record, SubSuperRecord};

// Use the original source's physical precision for recovery. Parameter
// identity remains a separate requirement for changing an authored chart.
const GEOMETRY_TOLERANCE: f64 = NATIVE_STEP_RECOVERY_MM;
const PARAMETER_TOLERANCE: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.surface_parameter;

#[derive(Debug, Default, Clone)]
pub struct VExtrusionStats {
    pub surfaces_recovered: usize,
    pub rational_surfaces_recovered: usize,
    pub profile_curves_created: usize,
    pub orphan_points_removed: usize,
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
struct SplineProfile {
    name: Parameter,
    degree: usize,
    points: Vec<u64>,
    weights: Option<Vec<Parameter>>,
    closed: Parameter,
    self_intersect: Parameter,
    multiplicities: Parameter,
    knots: Parameter,
    knot_spec: Parameter,
}

#[derive(Debug, Clone)]
struct Candidate {
    surface_id: u64,
    profile: SplineProfile,
    extrusion: [f64; 3],
    old_points: Vec<u64>,
}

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
        let Some(candidate) = detect_v_extrusion(
            surface_id,
            &parsed,
            entities,
            &index,
            GEOMETRY_TOLERANCE,
            StepModelSpace::AUTHORED,
        ) else {
            continue;
        };
        candidates.push(candidate);
    }
    candidates.sort_by_key(|candidate| candidate.surface_id);
    if candidates.is_empty() {
        return stats;
    }

    let mut last_id = entities.iter().map(entity_id).max().unwrap_or(0);
    let mut old_points = HashSet::new();
    for candidate in candidates {
        let Some(surface_idx) =
            crate::step_graph::indexed_entity_ordinal(candidate.surface_id, entities, &index)
        else {
            continue;
        };
        let Some([replacement, profile, direction, vector]) =
            plan_extrusion_edit(&candidate, last_id)
        else {
            continue;
        };
        if entities.try_reserve(3).is_err() {
            break;
        }
        last_id = entity_id(&vector);
        entities[surface_idx] = replacement;
        entities.extend([profile, direction, vector]);
        old_points.extend(candidate.old_points);
        stats.surfaces_recovered += 1;
        stats.profile_curves_created += 1;
        if candidate.profile.weights.is_some() {
            stats.rational_surfaces_recovered += 1;
        }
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

/// Prepare the replacement and all referenced entities before editing the graph.
fn plan_extrusion_edit(candidate: &Candidate, last_id: u64) -> Option<[EntityInstance; 4]> {
    let length = norm(candidate.extrusion);
    if !length.is_finite() || length <= DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm {
        return None;
    }
    let direction = candidate.extrusion.map(|component| component / length);
    let profile_curve_id = last_id.checked_add(1)?;
    let direction_id = last_id.checked_add(2)?;
    let vector_id = last_id.checked_add(3)?;
    let profile = candidate.profile.entity(profile_curve_id)?;
    let direction = EntityInstance::Simple {
        id: direction_id,
        record: Record {
            name: "DIRECTION".to_string(),
            parameter: Parameter::List(vec![
                Parameter::String(String::new()),
                Parameter::List(direction.into_iter().map(Parameter::Real).collect()),
            ]),
        },
    };
    let vector = EntityInstance::Simple {
        id: vector_id,
        record: Record {
            name: "VECTOR".to_string(),
            parameter: Parameter::List(vec![
                Parameter::String(String::new()),
                entity_ref(direction_id),
                Parameter::Real(length),
            ]),
        },
    };
    let replacement = EntityInstance::Simple {
        id: candidate.surface_id,
        record: Record {
            name: "SURFACE_OF_LINEAR_EXTRUSION".to_string(),
            parameter: Parameter::List(vec![
                candidate.profile.name.clone(),
                entity_ref(profile_curve_id),
                entity_ref(vector_id),
            ]),
        },
    };
    Some([replacement, profile, direction, vector])
}

fn parse_surface(
    id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<ParsedSurface> {
    match indexed_entity(id, entities, index)? {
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
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    geometry_tolerance_mm: f64,
    space: StepModelSpace,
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
    continuous_expanded_knots(
        surface.u_degree,
        surface.control_points.len(),
        &positive_integer_list(&surface.u_multiplicities)?,
        &numeric_parameter_list(&surface.u_knots)?,
    )?;

    let pole = |row: usize, column: usize| {
        let point = space.position(cartesian_point(
            surface.control_points[row][column],
            entities,
            index,
        )?)?;
        let weight = match &surface.weights {
            Some(weights) => number(&weights[row][column])?,
            None => 1.0,
        };
        Some((point, weight))
    };
    let (extrusion, _) = certify_affine_sweep(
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
        profile: SplineProfile {
            name: surface.name.clone(),
            degree: surface.u_degree,
            points: profile_points,
            weights: profile_weights,
            closed: surface.u_closed.clone(),
            self_intersect: surface.self_intersect.clone(),
            multiplicities: surface.u_multiplicities.clone(),
            knots: surface.u_knots.clone(),
            knot_spec: surface.knot_spec.clone(),
        },
        extrusion,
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
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    geometry_tolerance_mm: f64,
    space: StepModelSpace,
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
                .map(|&id| space.position(cartesian_point(id, entities, index)?))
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
fn rational_surface_net(
    parsed: ParsedSurface,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Option<monstertruck_geometry::prelude::BsplineSurface<monstertruck_geometry::prelude::Vector4>>
{
    use monstertruck_geometry::prelude::*;
    let weights = parsed.weights?;
    let u_knots = normalized_expanded_knots(
        parsed.u_degree,
        parsed.control_points.len(),
        &positive_integer_list(&parsed.u_multiplicities)?,
        &numeric_parameter_list(&parsed.u_knots)?,
    )?;
    let v_knots = normalized_expanded_knots(
        parsed.v_degree,
        parsed.control_points.first()?.len(),
        &positive_integer_list(&parsed.v_multiplicities)?,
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
                    let [x, y, z] = space.position(cartesian_point(id, entities, index)?)?;
                    let w = number(&w)? / scale;
                    (w > 0.0).then_some(Vector4::new(x * w, y * w, z * w, w))
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    BsplineSurface::new(
        (
            KnotVector::try_from(u_knots).ok()?,
            KnotVector::try_from(v_knots).ok()?,
        ),
        controls,
    )
    .ok()
}

pub fn analyze_toroidal_surface(
    surface_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    tolerance: f64,
    space: StepModelSpace,
) -> Option<crate::brep::TorusSupport> {
    use monstertruck_geometry::analytic_torus_tensor::certified_toroidal_tensor;
    let parsed = parse_surface(surface_id, entities, index)?;
    if parsed.u_degree < 2 || parsed.v_degree < 2 {
        return None;
    }
    let net = rational_surface_net(parsed, entities, index, space)?;
    let chart = certified_toroidal_tensor(&net, tolerance)?;
    Some(crate::brep::TorusSupport {
        center_mm: [chart.center.x, chart.center.y, chart.center.z],
        axis: [chart.axis.x, chart.axis.y, chart.axis.z],
        x_direction: [chart.radial.x, chart.radial.y, chart.radial.z],
        major_radius_mm: chart.major_radius,
        minor_radius_mm: chart.minor_radius,
        chart_outward: chart.outward,
        max_residual_mm: chart.max_deviation_mm,
    })
}

/// Identify a reconstructible screw-swept ruled surface, preserving the
/// exporter's actual rational path rather than approximating it by an ideal
/// mathematical helix. The continuous chart certificate is not a trim or
/// occupied-solid certificate.
pub fn analyze_rational_screw_strip(
    surface_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
    space: StepModelSpace,
) -> Option<monstertruck_geometry::rational_screw::RationalScrewStrip> {
    use monstertruck_geometry::rational_screw::certify_rational_screw_strip;
    let parsed = parse_surface(surface_id, entities, index)?;
    if !matches!((parsed.u_degree, parsed.v_degree), (1, 2) | (2, 1)) {
        return None;
    }
    let net = rational_surface_net(parsed, entities, index, space)?;
    certify_rational_screw_strip(&net, tolerance_mm)
}

/// Recognize the affine carrier without rewriting its authored UV chart.
pub fn analyze_affine_extrusion_surface(
    surface_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
    space: StepModelSpace,
) -> Option<crate::brep::SplineExtrusionSupport> {
    use monstertruck_geometry::prelude::*;
    let parsed = parse_surface(surface_id, entities, index)?;
    let rows = parsed.control_points.len();
    let columns = parsed.control_points.first()?.len();
    let u_knots = continuous_expanded_knots(
        parsed.u_degree,
        rows,
        &positive_integer_list(&parsed.u_multiplicities)?,
        &numeric_parameter_list(&parsed.u_knots)?,
    )?;
    let v_knots = continuous_expanded_knots(
        parsed.v_degree,
        columns,
        &positive_integer_list(&parsed.v_multiplicities)?,
        &numeric_parameter_list(&parsed.v_knots)?,
    )?;
    let controls = parsed
        .control_points
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, &id)| {
                    let [x, y, z] = space.position(cartesian_point(id, entities, index)?)?;
                    let weight = match &parsed.weights {
                        Some(weights) => number(&weights[i][j])?,
                        None => 1.0,
                    };
                    (weight.is_finite() && weight > 0.0).then_some(Vector4::new(
                        x * weight,
                        y * weight,
                        z * weight,
                        weight,
                    ))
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
    crate::brep::SplineExtrusionSupport::from_affine_net(&net, tolerance_mm)
}

/// Return both actual boundary control polygons of a linear tensor-product
/// strip. Proof may normalize knot intervals because it checks the original
/// full trim; a swapped U/V chart reverses the surface normal.
pub fn boundary_strip_profiles(
    surface_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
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
        &positive_integer_list(sweep_multiplicities)?,
        &numeric_parameter_list(sweep_values)?,
    )?;
    let count = if swapped { columns } else { rows };
    let knots = normalized_expanded_knots(
        degree,
        count,
        &positive_integer_list(multiplicities)?,
        &numeric_parameter_list(values)?,
    )?;
    let profile = |side: usize| -> Option<BSplineSupport> {
        let ij = |i: usize| if swapped { (side, i) } else { (i, side) };
        let control_points_mm = (0..count)
            .map(|i| {
                let (row, col) = ij(i);
                space.position(cartesian_point(
                    surface.control_points[row][col],
                    entities,
                    index,
                )?)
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

fn continuous_expanded_knots(
    degree: usize,
    control_points: usize,
    multiplicities: &[usize],
    knot_values: &[f64],
) -> Option<Vec<f64>> {
    let layout = ClampedKnotLayout::new(degree, control_points, multiplicities, knot_values)?;
    if !layout.has_continuous_spans() {
        return None;
    }
    layout.normalized()
}

impl SplineProfile {
    /// Encode the identical profile fields in the appropriate STEP entity form.
    fn entity(&self, id: u64) -> Option<EntityInstance> {
        let spline = vec![
            Parameter::Integer(i64::try_from(self.degree).ok()?),
            Parameter::List(self.points.iter().copied().map(entity_ref).collect()),
            Parameter::Enumeration("UNSPECIFIED".to_string()),
            self.closed.clone(),
            self.self_intersect.clone(),
        ];
        let knots = [
            self.multiplicities.clone(),
            self.knots.clone(),
            self.knot_spec.clone(),
        ];
        Some(if let Some(weights) = &self.weights {
            EntityInstance::Complex {
                id,
                subsuper: SubSuperRecord(vec![
                    empty_record("BOUNDED_CURVE"),
                    Record {
                        name: "B_SPLINE_CURVE".to_string(),
                        parameter: Parameter::List(spline),
                    },
                    Record {
                        name: "B_SPLINE_CURVE_WITH_KNOTS".to_string(),
                        parameter: Parameter::List(knots.into()),
                    },
                    empty_record("CURVE"),
                    empty_record("GEOMETRIC_REPRESENTATION_ITEM"),
                    Record {
                        name: "RATIONAL_B_SPLINE_CURVE".to_string(),
                        parameter: Parameter::List(vec![Parameter::List(weights.clone())]),
                    },
                    Record {
                        name: "REPRESENTATION_ITEM".to_string(),
                        parameter: Parameter::List(vec![self.name.clone()]),
                    },
                ]),
            }
        } else {
            EntityInstance::Simple {
                id,
                record: Record {
                    name: "B_SPLINE_CURVE_WITH_KNOTS".to_string(),
                    parameter: Parameter::List(
                        std::iter::once(self.name.clone())
                            .chain(spline)
                            .chain(knots)
                            .collect(),
                    ),
                },
            }
        })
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
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    parents: &HashMap<u64, Vec<u64>>,
) -> bool {
    let Some(parent_ids) = parents.get(&surface_id) else {
        return false;
    };
    !parent_ids.is_empty()
        && parent_ids.iter().all(|parent_id| {
            let Some(record) = indexed_entity(*parent_id, entities, index).and_then(simple_record)
            else {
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
    entities: &(impl EntityRecords + ?Sized),
    targets: &HashSet<u64>,
) -> HashMap<u64, Vec<u64>> {
    let mut out = HashMap::<u64, Vec<u64>>::new();
    for entity in entities.iter() {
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
    entities: &(impl EntityRecords + ?Sized),
    targets: &HashSet<u64>,
) -> HashMap<u64, usize> {
    let mut out = HashMap::<u64, usize>::new();
    for entity in entities.iter() {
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
    let multiplicities = positive_integer_list(&surface.v_multiplicities)?;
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
        let evidence =
            analyze_planar_surface(10, &entities, &index, 1.0e-7, StepModelSpace::AUTHORED)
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
        let evidence =
            analyze_planar_surface(10, &rational, &index, 1.0e-7, StepModelSpace::AUTHORED)
                .ok_or_else(|| {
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
        assert!(
            analyze_planar_surface(10, &entities, &index, 1.0e-7, StepModelSpace::AUTHORED)
                .is_none()
        );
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
    fn extrusion_edit_reserves_all_referenced_ids_before_mutation() {
        let mut entities = vec![
            point(1, [0.0, 0.0, 0.0]),
            point(2, [0.0, 2.0, 0.0]),
            point(3, [1.0, 0.0, 0.0]),
            point(4, [1.0, 2.0, 0.0]),
            point(5, [2.0, 0.0, 0.0]),
            point(6, [2.0, 2.0, 0.0]),
            bspline_surface(10, [[1, 2], [3, 4], [5, 6]]),
            face(11, 10),
            point(u64::MAX - 2, [0.0; 3]),
        ];
        let original = entities.clone();
        let stats = recover_v_extrusion_surfaces(&mut entities);
        assert_eq!(stats.surfaces_recovered, 0);
        assert_eq!(stats.profile_curves_created, 0);
        assert_eq!(entities, original);
        entities.pop();
        entities.push(point(u64::MAX - 3, [0.0; 3]));
        assert_eq!(
            recover_v_extrusion_surfaces(&mut entities).surfaces_recovered,
            1
        );
        assert!(entities.iter().any(|entity| entity_id(entity) == u64::MAX));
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
    fn independently_authored_screw_strips_share_exact_motion() -> anyhow::Result<()> {
        use monstertruck_geometry::prelude::*;
        let bytes = include_bytes!("../validation/fixtures/synthetic_screw_tool.step");
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let entities = &exchange.data[0].entities;
        let index = build_index(entities);
        let id = crate::test_fixtures::authored_solid_id(entities)?;
        let faces = crate::brep::solid_face_ids(id, entities, &index)
            .ok_or_else(|| anyhow::anyhow!("authored screw tool shell"))?;
        assert_eq!(faces.len(), 8);
        let mut charts = Vec::new();
        for face in faces {
            let surface = crate::brep::face_surface(face, entities, &index)
                .ok_or_else(|| anyhow::anyhow!("authored screw carrier"))?;
            if let Some(chart) = analyze_rational_screw_strip(
                surface,
                entities,
                &index,
                1.0e-8,
                StepModelSpace::AUTHORED,
            ) {
                assert_eq!(chart.motion.spans(), 18);
                assert!(
                    (chart.motion.angle_rad().abs() / std::f64::consts::TAU - 2.25).abs() < 1e-10
                );
                assert!((chart.motion.pitch_mm() - 1.).abs() < 1e-10);
                assert!(chart.max_deviation_mm <= 1e-8);
                charts.push(chart);
            }
        }
        assert_eq!(charts.len(), 6);
        // Verify each physical strip against one of the six independently
        // sketched meridian segments, at either end of the sweep.
        let profile = [
            [3.5, 5.2],
            [2.8, 5.4],
            [2.8, 5.6],
            [3.5, 5.8],
            [3.65, 5.8],
            [3.65, 5.2],
        ];
        let mut remaining = (0..profile.len()).collect::<Vec<_>>();
        let reference = charts[0].motion;
        for chart in charts {
            assert!(chart.motion.axis().dot(reference.axis()).abs() > 1. - 1e-12);
            assert!(
                (chart.motion.origin() - reference.origin())
                    .cross(reference.axis())
                    .magnitude()
                    < 1e-8
            );
            let close = |a: Point3, b: [f64; 2], travel: f64| {
                (a.x.hypot(a.y) - b[0]).abs() < 1e-8 && (a.z - b[1] - travel).abs() < 1e-8
            };
            let [a, b] = chart.section;
            let position = remaining
                .iter()
                .position(|&i| {
                    let first = profile[i];
                    let last = profile[(i + 1) % profile.len()];
                    [0., -2.25].into_iter().any(|travel| {
                        (close(a, first, travel) && close(b, last, travel))
                            || (close(a, last, travel) && close(b, first, travel))
                    })
                })
                .ok_or_else(|| {
                    anyhow::anyhow!("unrecognized or repeated authored strip {a:?} {b:?}")
                })?;
            remaining.swap_remove(position);
        }
        assert_eq!(remaining, [] as [usize; 0]);
        Ok(())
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
