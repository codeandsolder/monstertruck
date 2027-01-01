//! Evidence for the degenerate point boundary of a literal conical face.
//! A point-bound singularity is not a zero-length edge. Keep it separate
//! from the ordered edge loop and never admit arbitrary unsupported bounds.

use super::{CircleSupport, ConeSupport, CurveSupport, FaceLoop, SurfaceSupport};
use crate::circular_edges::{circle_edge_sweep, prove_complete_circle};
use crate::math3::{cross, distance, dot, mul, norm, normalize, sub};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES as TOL;
use monstertruck_io::step::load::StepModelSpace;
use std::collections::{HashMap, HashSet};
use step_p21::ast::Parameter;
use step_p21::graph::{EntityRecords, entity_ref_value, indexed_entity, simple_record};
use step_schema_cad::{
    CAD_WIRE,
    ap214e3::automotive_design::attributes::{face, face_bound, vertex_loop},
};

/// A complete circular rim and an independently authored point bound at its
/// cone's singularity. Both are proved from the original STEP entities.
pub(crate) struct PointApexConeFace {
    pub(crate) rim: FaceLoop,
    pub(crate) apex_mm: [f64; 3],
    pub(crate) cone: ConeSupport,
    pub(crate) circle: CircleSupport,
    pub(crate) max_residual_mm: f64,
}

/// Decode only a literal conical face with exactly one outer edge loop and
/// one non-outer vertex loop. No empty edge uses or synthetic vertices are
/// introduced; all other bound types remain unsupported.
pub(crate) fn point_apex_cone_face(
    face_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
    tolerance_mm: f64,
) -> Option<PointApexConeFace> {
    let budget = tolerance_mm.min(TOL.numerical_geometry_mm);
    if !tolerance_mm.is_finite() || budget <= 0.0 {
        return None;
    }
    let entity = indexed_entity(face_id, entities, index)?;
    if !matches!(
        simple_record(entity)?.name.as_str(),
        "ADVANCED_FACE" | "FACE_SURFACE"
    ) {
        return None;
    }
    let surface_id = super::face_surface(face_id, entities, index)?;
    if simple_record(indexed_entity(surface_id, entities, index)?)?.name != "CONICAL_SURFACE" {
        return None;
    }
    let SurfaceSupport::Cone(cone) =
        super::surface_support(surface_id, entities, index, tolerance_mm, space)
    else {
        return None;
    };
    let Parameter::List(bounds) = CAD_WIRE.attribute(entity, face::BOUNDS)? else {
        return None;
    };
    let [first, second] = bounds.as_slice() else {
        return None;
    };
    let first_id = entity_ref_value(first)?;
    let second_id = entity_ref_value(second)?;
    if first_id == second_id {
        return None;
    }
    let (outer_id, point_id) =
        if simple_record(indexed_entity(first_id, entities, index)?)?.name == "FACE_OUTER_BOUND" {
            (first_id, second_id)
        } else {
            (second_id, first_id)
        };
    let rim = super::ordered_bound_loop(outer_id, entities, index, space)?;
    if !rim.outer {
        return None;
    }
    let point_bound = indexed_entity(point_id, entities, index)?;
    if simple_record(point_bound)?.name != "FACE_BOUND"
        || !super::enumeration_bool(CAD_WIRE.attribute(point_bound, face_bound::ORIENTATION)?)?
    {
        return None;
    }
    let loop_id = entity_ref_value(CAD_WIRE.attribute(point_bound, face_bound::BOUND)?)?;
    let point_loop = indexed_entity(loop_id, entities, index)?;
    if simple_record(point_loop)?.name != "VERTEX_LOOP" {
        return None;
    }
    let vertex_id = entity_ref_value(CAD_WIRE.attribute(point_loop, vertex_loop::LOOP_VERTEX)?)?;
    let apex_mm = space.position(super::vertex_point(vertex_id, entities, index)?)?;
    let (circle, ring_fit) = literal_circle_rim(&rim, entities, index, budget)?;
    if rim
        .edges
        .iter()
        .any(|edge| edge.start_vertex == vertex_id || edge.end_vertex == vertex_id)
    {
        return None;
    }

    let axis = normalize(cone.axis, 0.0)?;
    let slope = cone.semi_angle_rad.tan();
    if !slope.is_finite() || slope <= 0.0 {
        return None;
    }
    let support_apex = sub(
        cone.reference_origin_mm,
        mul(axis, cone.reference_radius_mm / slope),
    );
    let offset = sub(circle.center_mm, support_apex);
    let height = dot(offset, axis);
    let max_residual_mm = distance(apex_mm, support_apex)
        .max(norm(sub(offset, mul(axis, height))))
        .max(norm(cross(circle.normal, axis)) * circle.radius_mm)
        .max((circle.radius_mm - height * slope).abs())
        .max(ring_fit);
    (height > budget && max_residual_mm.is_finite() && max_residual_mm <= budget).then_some(
        PointApexConeFace {
            rim,
            apex_mm,
            cone,
            circle,
            max_residual_mm,
        },
    )
}

/// Prove one traversal of a literal circular rim. In particular, do not
/// interpret a wrapped or trimmed curve as a whole period from endpoint
/// identity alone. The topology must close with uniquely authored edge uses.
fn literal_circle_rim(
    rim: &FaceLoop,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
) -> Option<(CircleSupport, f64)> {
    let first = rim.edges.first()?;
    let CurveSupport::Circle(circle) = first.support else {
        return None;
    };
    if circle.radius_mm <= tolerance_mm || !circle.radius_mm.is_finite() {
        return None;
    }
    let mut ids = HashSet::new();
    let mut uses = HashSet::new();
    let mut direction = None;
    let mut residual = 0.0_f64;
    for (i, edge) in rim.edges.iter().enumerate() {
        let CurveSupport::Circle(carrier) = edge.support else {
            return None;
        };
        // Multiple semicircles must refer to the same literal circle. This
        // initial representation does not infer a common carrier from near
        // but distinct authored circles.
        if edge.curve_id != first.curve_id
            || simple_record(indexed_entity(edge.curve_id, entities, index)?)?.name != "CIRCLE"
            || !ids.insert(edge.edge_id)
            || !uses.insert(edge.oriented_edge_id)
            || edge.end_vertex != rim.edges[(i + 1) % rim.edges.len()].start_vertex
        {
            return None;
        }
        let sweep = circle_edge_sweep(edge, carrier, tolerance_mm)?
            * dot(carrier.normal, circle.normal).signum();
        let sign = sweep.is_sign_positive();
        if direction.replace(sign).is_some_and(|last| last != sign)
            || !sweep.is_finite()
            || sweep.abs() <= TOL.source_sweep_curve_parameter
        {
            return None;
        }
        for endpoint in [edge.start_mm, edge.end_mm] {
            let offset = sub(endpoint, carrier.center_mm);
            residual = residual
                .max(dot(offset, carrier.normal).abs())
                .max((norm(offset) - carrier.radius_mm).abs());
        }
    }
    prove_complete_circle(circle, &rim.edges, tolerance_mm)?;
    // The global interval-coverage certificate also checks for overlap.
    (residual <= tolerance_mm).then_some((circle, residual))
}
