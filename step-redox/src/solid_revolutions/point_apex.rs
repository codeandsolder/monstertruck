//! A two-face solid cone with an authored singular point bound.
//! This is an independent direct source proposal. It never mutates the
//! original topology or relaxes the runtime edge constructor.

use super::{
    RecoveredSolidRevolution,
    meridian::{MeridianLine, MeridianProfile},
    radial_basis,
};
use crate::brep::{self, OrientedEdgeUse, SurfaceSupport};
use crate::math3::{
    add, canonical_direction, closest_point_on_unit_line_to_origin, cross, distance, dot, mul,
    norm, normalize, sub,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES as TOL;
use monstertruck_io::step::load::{StepModelSpace, units::SourceLengthUnits};
use std::collections::{HashMap, HashSet};
use step_p21::ast::Parameter;
use step_p21::graph::{EntityRecords, indexed_entity, simple_record};
use step_schema_cad::{CAD_WIRE, ap214e3::automotive_design::attributes::connected_face_set};

pub(crate) fn detect_point_apex_solid_revolutions(
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    units: &SourceLengthUnits,
    solid_ids: &[u64],
) -> Vec<RecoveredSolidRevolution> {
    solid_ids
        .iter()
        .filter_map(|&solid_id| {
            let space = units.model_space(solid_id).ok()?;
            let tolerance = crate::source_accuracy::recovery_tolerance_for_units(units, solid_id);
            detect(solid_id, entities, index, space, tolerance)
        })
        .collect()
}

/// Only a closed shell consisting of one complete conical rim and its
/// oppositely traversed planar cap is admitted. The source boundary proof
/// subsequently and independently evaluates the actual reconstructed solid.
fn detect(
    solid_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
    tolerance_mm: f64,
) -> Option<RecoveredSolidRevolution> {
    // Reject non-two-face shells before allocating and decoding all faces.
    let shell = indexed_entity(
        brep::manifold_shell(solid_id, entities, index)?,
        entities,
        index,
    )?;
    let Parameter::List(faces) = CAD_WIRE.attribute(shell, connected_face_set::CFS_FACES)? else {
        return None;
    };
    if faces.len() != 2 {
        return None;
    }
    let ids = brep::strict_closed_shell_faces(solid_id, entities, index).ok()?;
    let [first, second] = ids.as_slice() else {
        return None;
    };
    let (cone_face, cap_face, witness) = if let Some(witness) =
        brep::point_apex_cone_face(*first, entities, index, space, tolerance_mm)
    {
        (*first, *second, witness)
    } else {
        (
            *second,
            *first,
            brep::point_apex_cone_face(*second, entities, index, space, tolerance_mm)?,
        )
    };
    if brep::face_sense(cone_face, entities, index)? != "T" {
        return None;
    }
    let cap_surface = brep::face_surface(cap_face, entities, index)?;
    if simple_record(indexed_entity(cap_surface, entities, index)?)?.name != "PLANE" {
        return None;
    }
    let SurfaceSupport::Plane(plane) =
        brep::surface_support(cap_surface, entities, index, tolerance_mm, space)
    else {
        return None;
    };
    let cap_loops = brep::face_loops(cap_face, entities, index, space)?;
    let [cap] = cap_loops.as_slice() else {
        return None;
    };
    if !cap.outer || !opposite_rim_uses(&witness.rim, cap) {
        return None;
    }
    let cone_axis = normalize(witness.cone.axis, 0.0)?;
    let cap_normal = normalize(plane.normal, 0.0)?;
    let cap_outward = match brep::face_sense(cap_face, entities, index)?.as_str() {
        "T" => cap_normal,
        "F" => mul(cap_normal, -1.0),
        _ => return None,
    };
    if dot(cap_outward, cone_axis) <= 0.0 {
        return None;
    }
    let cap_residual = dot(sub(witness.circle.center_mm, plane.origin_mm), cap_normal)
        .abs()
        .max(norm(cross(cone_axis, cap_normal)) * witness.circle.radius_mm)
        .max(plane.max_residual_mm);
    let axis_direction = canonical_direction(cone_axis);
    let axis_origin_mm =
        closest_point_on_unit_line_to_origin(witness.cone.reference_origin_mm, axis_direction);
    let cap_station = dot(
        sub(witness.circle.center_mm, axis_origin_mm),
        axis_direction,
    );
    // Preserve the literal cone slope and rim radius, then check the implied
    // apex against the independently authored vertex before promotion.
    let apex_station = cap_station
        - dot(cone_axis, axis_direction).signum() * witness.circle.radius_mm
            / witness.cone.semi_angle_rad.tan();
    let implied_apex = add(axis_origin_mm, mul(axis_direction, apex_station));
    let max_residual_mm = witness
        .max_residual_mm
        .max(cap_residual)
        .max(distance(implied_apex, witness.apex_mm));
    if !max_residual_mm.is_finite() || max_residual_mm > tolerance_mm.min(TOL.numerical_geometry_mm)
    {
        return None;
    }
    let profile_curves = triangular_meridian(
        apex_station,
        cap_station,
        witness.circle.radius_mm,
        tolerance_mm,
    )?
    .into_recovered();
    Some(RecoveredSolidRevolution {
        solid_id,
        face_ids: ids,
        profile_curves,
        axis_origin_mm,
        axis_direction,
        radial_direction: radial_basis(axis_direction)?,
        max_residual_mm,
        source_tolerance_mm: tolerance_mm,
    })
}

fn triangular_meridian(
    apex_station: f64,
    cap_station: f64,
    radius_mm: f64,
    tolerance_mm: f64,
) -> Option<MeridianProfile> {
    let apex = [0.0, apex_station];
    let rim = [radius_mm, cap_station];
    let cap_center = [0.0, cap_station];
    MeridianProfile::from_lines(
        [
            MeridianLine {
                start: apex,
                end: rim,
            },
            MeridianLine {
                start: rim,
                end: cap_center,
            },
            MeridianLine {
                start: cap_center,
                end: apex,
            },
        ],
        tolerance_mm,
    )
}

const fn effective_forward(edge: &OrientedEdgeUse, bound_orientation: bool) -> bool {
    (edge.parameter_forward == edge.curve_same_sense) == bound_orientation
}

fn opposite_rim_uses(side: &brep::FaceLoop, cap: &brep::FaceLoop) -> bool {
    if side.edges.len() != cap.edges.len() || cap.edges.is_empty() {
        return false;
    }
    let side_edges = side
        .edges
        .iter()
        .map(|edge| (edge.edge_id, edge))
        .collect::<HashMap<_, _>>();
    let mut matched = HashSet::new();
    cap.edges.iter().enumerate().all(|(i, edge)| {
        let Some(other) = side_edges.get(&edge.edge_id) else {
            return false;
        };
        edge.end_vertex == cap.edges[(i + 1) % cap.edges.len()].start_vertex
            && matched.insert(edge.edge_id)
            && edge.oriented_edge_id != other.oriented_edge_id
            && effective_forward(edge, cap.orientation)
                != effective_forward(other, side.orientation)
    })
}

#[cfg(test)]
mod tests;
