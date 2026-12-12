//! Source-distinct repair of spline extrusion/cylinder intersections.
//!
//! The generating profile and both original faces survive unchanged; only
//! the selected EDGE_CURVE geometry is replaced.

use super::{
    SourceFaceEdgeUse,
    finite_document::{repair_finite_document, replace_finite_edge, serialize_intersection},
    opposing_source_coedges, point3, require_source_displacement_budget,
    require_source_repair_scope, source_edge_topology,
};
use crate::{
    brep::{self, BSplineSupport, CurveSupport, SurfaceSupport},
    source_edge_locus::{StepEdge, directed_spline_trim_residual},
    step_entities::named_entity_parameters,
    step_graph::{build_index, entity_id},
};
use anyhow::{Context, Result, bail};
use monstertruck_core::interval::Interval;
use monstertruck_geometry::{
    analytic_curve_locus::{bound_cartesian_spline_roundtrip, bound_curve_loci},
    analytic_extrusion_cylinder::{
        ExtrusionCylinderLeader, ExtrusionCylinderOptions, lift_extrusion_cylinder,
    },
    prelude::*,
};
use monstertruck_io::step::load::{StepModelSpace, units::source_solid_length_scale_mm};
use serde::Serialize;
use std::collections::HashMap;
use step_p21::ast::DataSection;

/// Explicit extrusion-cylinder repair and serialization budgets.
///
/// These are independent of source uncertainty and tessellation tolerance.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct FullSourceExtrusionCylinderRepair {
    pub data_section: usize,
    pub solid_id: u64,
    pub edge_id: u64,
    pub extrusion_face_id: u64,
    pub cylinder_face_id: u64,
    pub endpoint_tolerance_mm: f64,
    pub target_gap_mm: f64,
    pub max_source_displacement_mm: f64,
    pub leader_tolerance_mm: f64,
    pub max_leader_segments: usize,
}

/// Complete physical and topological evidence for an explicitly repaired edge.
#[derive(Clone, Debug, Serialize)]
pub struct ExtrusionCylinderRepairEvidence {
    pub data_section: usize,
    pub original_solid_id: u64,
    pub original_edge_id: u64,
    pub original_basis_curve_id: u64,
    pub source_vertex_ids: [u64; 2],
    pub source_curve_same_sense: bool,
    pub original_face_ids: [u64; 2],
    pub original_coedges: [SourceFaceEdgeUse; 2],
    pub original_surface_ids: [u64; 2],
    pub original_profile_id: u64,
    pub source_coordinate_scale_mm: f64,
    pub source_representation_tolerance_mm: f64,
    pub source_endpoint_residual_mm: f64,
    pub healed_endpoint_residual_upper_mm: [f64; 2],
    pub profile_parameter_trim: [f64; 2],
    pub leader_segments: usize,
    pub leader_degree: usize,
    pub leader_control_count: usize,
    pub minimum_transverse_root_mm: f64,
    pub minimum_axis_sine: f64,
    pub profile_storage_error_upper_mm: f64,
    pub profile_conversion_error_upper_mm: f64,
    pub profile_conversion_lift_error_upper_mm: f64,
    pub analytical_leader_error_upper_mm: f64,
    pub serialized_control_error_upper_mm: f64,
    pub serialized_leader_error_upper_mm: f64,
    pub source_to_leader_separation_mm: [f64; 2],
    pub source_chord_error_mm: f64,
    pub target_chord_error_mm: f64,
    pub max_source_displacement_mm: f64,
    pub intersection_curve_id: u64,
    pub leader_curve_id: u64,
    pub new_geometry_entity_ids: Vec<u64>,
}

#[derive(Clone, Debug)]
pub struct FullSourceExtrusionCylinderHealing {
    pub step: String,
    pub repairs: Vec<ExtrusionCylinderRepairEvidence>,
}

struct Carriers {
    surfaces: [u64; 2],
    coedges: [SourceFaceEdgeUse; 2],
    profile_id: u64,
    profile: BSplineSupport,
    direction: Vector3,
    cylinder: brep::CylinderSupport,
}

fn carriers(
    source: StepEdge<'_>,
    request: FullSourceExtrusionCylinderRepair,
    index: &HashMap<u64, usize>,
) -> Result<Carriers> {
    let faces = [request.extrusion_face_id, request.cylinder_face_id];
    let solid = brep::solid_face_ids(request.solid_id, source.entities, index)
        .context("source solid face set unavailable")?;
    if faces[0] == faces[1] || !faces.iter().all(|face| solid.contains(face)) {
        bail!("specified distinct carriers must belong to the same original solid");
    }
    require_source_repair_scope(source.entities, index, request.solid_id, source.id, faces)?;
    let coedges = opposing_source_coedges(source, faces[0], faces[1], index)?.into();
    let surface = |face| {
        brep::face_surface(face, source.entities, index).context("original face has no carrier")
    };
    let surfaces = [surface(faces[0])?, surface(faces[1])?];
    let authored = |id, kind| named_entity_parameters(id, kind, source.entities, index).is_some();
    if !authored(surfaces[0], "SURFACE_OF_LINEAR_EXTRUSION")
        || !authored(surfaces[1], "CYLINDRICAL_SURFACE")
    {
        bail!("repair requires literal authored extrusion and cylinder carriers");
    }
    let read = |id| {
        brep::surface_support(
            id,
            source.entities,
            index,
            monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM,
            StepModelSpace::AUTHORED,
        )
    };
    let SurfaceSupport::LinearExtrusion(extrusion) = read(surfaces[0]) else {
        bail!("unsupported spline extrusion carrier");
    };
    let CurveSupport::BSpline(profile) = extrusion.profile else {
        bail!("extrusion profile is not a supported rational spline");
    };
    let SurfaceSupport::Cylinder(cylinder) = read(surfaces[1]) else {
        bail!("unsupported cylinder carrier");
    };
    Ok(Carriers {
        surfaces,
        coedges,
        profile_id: extrusion.swept_curve_id,
        profile,
        direction: Vector3::from(extrusion.vector_mm),
        cylinder,
    })
}

fn physical_spline(spline: &BSplineSupport, scale: f64) -> Result<(NurbsCurve<Vector4>, f64)> {
    let mut curve = spline
        .rational_curve()
        .context("invalid positive rational spline")?;
    curve.transform_by(Matrix4::from_scale(scale));
    let bound = cartesian_conversion_error(&curve, spline, scale)?;
    Ok((curve, bound))
}

fn cartesian_conversion_error(
    curve: &NurbsCurve<Vector4>,
    spline: &BSplineSupport,
    scale: f64,
) -> Result<f64> {
    bound_cartesian_spline_roundtrip(
        curve,
        &spline.knots,
        &spline.control_points_mm,
        spline.weights.as_deref(),
        scale,
    )
    .context("unable to bound physical rational control conversion")
}

struct Prepared {
    evidence: ExtrusionCylinderRepairEvidence,
    source_curve: NurbsCurve<Vector4>,
    source_conversion_error: f64,
    leader: ExtrusionCylinderLeader,
}

// Perturbing the profile by e can change both radial coordinates by e.
// On the common regular branch, |d sqrt(R²-y²)/dy| <= R/min_root.
// Charge the corresponding generator correction as well as the profile motion.
fn profile_conversion_lift_error(
    error: f64,
    radius: f64,
    leader: &ExtrusionCylinderLeader,
) -> Option<f64> {
    let e = Interval::point(error);
    let root = Interval::point(leader.minimum_root)
        .square()
        .sub_outward(Interval::point(radius).scale(2.0).mul_outward(e))
        .sub_outward(e.square());
    if root.lo <= 0.0 {
        return None;
    }
    let gradient = Interval::point(radius).checked_div(root.sqrt()?)?;
    let correction = Interval::point(1.0)
        .add_outward(gradient)
        .checked_div(Interval::point(leader.minimum_axis_sine))?;
    Some(
        e.mul_outward(Interval::point(1.0).add_outward(correction))
            .hi,
    )
}

fn prepare(source: &DataSection, request: FullSourceExtrusionCylinderRepair) -> Result<Prepared> {
    let edge = StepEdge {
        id: request.edge_id,
        entities: &source.entities,
    };
    let index = build_index(edge.entities);
    let scale = source_solid_length_scale_mm(request.solid_id, edge.entities)?;
    let uncertainty = crate::source_accuracy::declared_source_uncertainty_by_representation_item(
        edge.entities,
        &index,
    )
    .get(&request.solid_id)
    .copied()
    .context("source solid has no authored uncertainty")?;
    let topology = source_edge_topology(edge, &index)?;
    let carriers = carriers(edge, request, &index)?;
    let CurveSupport::BSpline(original) = brep::curve_support(
        topology.basis_curve_id,
        edge.entities,
        &index,
        StepModelSpace::AUTHORED,
    ) else {
        bail!("source edge has no supported full spline basis");
    };
    let endpoint_residual = directed_spline_trim_residual(
        &original,
        [topology.start, topology.end],
        topology.curve_same_sense,
        request.endpoint_tolerance_mm / scale,
    )
    .context("source spline lacks complete directed endpoint coverage")?
        * scale;
    let (source_curve, source_conversion_error) = physical_spline(&original, scale)?;
    let (profile, profile_conversion) = physical_spline(&carriers.profile, scale)?;
    let mut endpoints = [point3(topology.start, scale), point3(topology.end, scale)];
    if !topology.curve_same_sense {
        endpoints.reverse();
    }
    let cylinder = carriers.cylinder;
    let radius = cylinder.radius_mm * scale;
    let leader = lift_extrusion_cylinder(
        &profile,
        carriers.direction,
        point3(cylinder.axis_origin_mm, scale),
        Vector3::from(cylinder.axis),
        radius,
        endpoints,
        ExtrusionCylinderOptions {
            endpoint_tolerance: request.endpoint_tolerance_mm,
            leader_tolerance: request.leader_tolerance_mm * 0.9,
            max_segments: request.max_leader_segments,
        },
    )
    .context("cannot construct a regular bounded spline-extrusion intersection")?;
    let profile_lift_error = profile_conversion_lift_error(profile_conversion, radius, &leader)
        .context("authored profile conversion cannot retain the separated root")?;
    let analytical_error = (leader.maximum_error + profile_lift_error).next_up();
    Ok(Prepared {
        source_curve,
        source_conversion_error,
        evidence: ExtrusionCylinderRepairEvidence {
            data_section: request.data_section,
            original_solid_id: request.solid_id,
            original_edge_id: request.edge_id,
            original_basis_curve_id: topology.basis_curve_id,
            source_vertex_ids: [topology.start_vertex_id, topology.end_vertex_id],
            source_curve_same_sense: topology.curve_same_sense,
            original_face_ids: [request.extrusion_face_id, request.cylinder_face_id],
            original_coedges: carriers.coedges,
            original_surface_ids: carriers.surfaces,
            original_profile_id: carriers.profile_id,
            source_coordinate_scale_mm: scale,
            source_representation_tolerance_mm: uncertainty,
            source_endpoint_residual_mm: endpoint_residual,
            healed_endpoint_residual_upper_mm: leader.endpoint_errors,
            profile_parameter_trim: leader.profile_trim,
            leader_segments: leader.segments,
            leader_degree: leader.curve.degree(),
            leader_control_count: leader.curve.control_points().len(),
            minimum_transverse_root_mm: leader.minimum_root,
            minimum_axis_sine: leader.minimum_axis_sine,
            profile_storage_error_upper_mm: leader.profile_error,
            profile_conversion_error_upper_mm: profile_conversion,
            profile_conversion_lift_error_upper_mm: profile_lift_error,
            analytical_leader_error_upper_mm: analytical_error,
            serialized_control_error_upper_mm: 0.0,
            serialized_leader_error_upper_mm: 0.0,
            source_to_leader_separation_mm: [0.0; 2],
            source_chord_error_mm: 0.0,
            target_chord_error_mm: 0.0,
            max_source_displacement_mm: request.max_source_displacement_mm,
            intersection_curve_id: 0,
            leader_curve_id: 0,
            new_geometry_entity_ids: Vec::new(),
        },
        leader,
    })
}

fn apply(
    destination: &mut DataSection,
    request: FullSourceExtrusionCylinderRepair,
    prepared: Prepared,
) -> Result<ExtrusionCylinderRepairEvidence> {
    let Prepared {
        mut evidence,
        source_curve,
        source_conversion_error,
        leader,
    } = prepared;
    let scale = evidence.source_coordinate_scale_mm;
    let mut source_units = leader.curve.clone();
    source_units.transform_by(Matrix4::from_scale(scale.recip()));
    let native = serialize_intersection(destination, evidence.original_surface_ids, &source_units)?;
    let index = build_index(&native.entities);
    let CurveSupport::BSpline(serialized) = brep::curve_support(
        native.leader,
        &native.entities,
        &index,
        StepModelSpace::AUTHORED,
    ) else {
        bail!("serialized extrusion intersection lost its rational spline leader");
    };
    let serialization_error = cartesian_conversion_error(&leader.curve, &serialized, scale)?;
    let maximum_error = (evidence.analytical_leader_error_upper_mm + serialization_error).next_up();
    if maximum_error > request.leader_tolerance_mm {
        bail!("serialized leader exceeds the analytical intersection error budget");
    }
    for residual in &mut evidence.healed_endpoint_residual_upper_mm {
        *residual = (*residual + serialization_error).next_up();
        if *residual > request.endpoint_tolerance_mm {
            bail!("serialized leader exceeds its original vertex budget");
        }
    }
    let locus = bound_curve_loci(&source_curve, &leader.curve, request.target_gap_mm)
        .context("complete source-to-repaired locus bound unavailable")?;
    let padding = (source_conversion_error + serialization_error).next_up();
    let separation = [
        (locus.lower - padding).next_down().max(0.0),
        (locus.upper + padding).next_up(),
    ];
    require_source_displacement_budget(
        request.edge_id,
        separation[1],
        request.max_source_displacement_mm,
    )?;
    // Unlike the two-cylinder case, the exporter uncertainty may exceed the
    // requested chord tolerance. Report that value unchanged; the explicit
    // repair is a different representation, not an invalid-source verdict.
    if separation[0] <= maximum_error {
        bail!("no independently resolved source-to-intersection departure");
    }
    replace_finite_edge(
        destination,
        request.edge_id,
        evidence.source_vertex_ids,
        evidence.original_basis_curve_id,
        evidence.source_curve_same_sense,
        native.intersection,
    )?;
    evidence.serialized_control_error_upper_mm = serialization_error;
    evidence.serialized_leader_error_upper_mm = maximum_error;
    evidence.source_to_leader_separation_mm = separation;
    evidence.source_chord_error_mm = locus.source_chord_error;
    evidence.target_chord_error_mm = locus.target_chord_error;
    evidence.intersection_curve_id = native.intersection;
    evidence.leader_curve_id = native.leader;
    evidence.new_geometry_entity_ids = native.entities.iter().map(entity_id).collect();
    destination.entities.extend(native.entities);
    Ok(evidence)
}

/// Construct a separate STEP document for explicitly selected regular
/// extrusion-cylinder intersection replacements.
///
/// All proofs are against the
/// unmodified source. No source carrier, vertex, coedge or uncertainty is
/// rewritten, and publication is atomic across the supplied repairs.
/// # Errors
/// Refuses unsupported geometry, nonincident topology, unresolved whole-locus
/// separation, or any exceeded physical repair/serialization budget.
pub fn heal_extrusion_cylinder_step_document(
    bytes: &[u8],
    requests: &[FullSourceExtrusionCylinderRepair],
) -> Result<FullSourceExtrusionCylinderHealing> {
    let (step, repairs) = repair_finite_document(
        bytes,
        requests,
        |r| (r.data_section, r.edge_id),
        |source, destination, request| apply(destination, request, prepare(source, request)?),
    )?;
    Ok(FullSourceExtrusionCylinderHealing { step, repairs })
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_io::step::load::{ParsedStepSource, StepCoordinateSpace};
    const SOURCE: &[u8] =
        include_bytes!("../../validation/fixtures/native_split_ring_hollow_cylinder.step");

    fn requests() -> [FullSourceExtrusionCylinderRepair; 16] {
        [
            (5466, 7429, 5608),
            (4059, 7429, 4082),
            (4043, 7197, 4082),
            (3504, 7197, 3588),
            (3744, 4915, 3748),
            (3526, 4915, 3588),
            (3847, 5697, 3853),
            (5506, 5811, 5608),
            (5462, 7370, 5608),
            (4063, 7370, 4082),
            (4047, 7602, 4082),
            (3872, 5992, 3876),
            (5520, 5992, 5608),
            (5524, 6055, 5608),
            (3740, 4975, 3748),
            (3530, 4975, 3588),
        ]
        .map(|(edge_id, extrusion_face_id, cylinder_face_id)| {
            FullSourceExtrusionCylinderRepair {
                data_section: 0,
                solid_id: 7849,
                edge_id,
                extrusion_face_id,
                cylinder_face_id,
                endpoint_tolerance_mm: 1e-7,
                target_gap_mm: 5e-6,
                max_source_displacement_mm: 0.000_5,
                leader_tolerance_mm: 1e-8,
                max_leader_segments: 8192,
            }
        })
    }

    #[test]
    fn original_split_ring_profile_and_topology_survive_bounded_intersections() -> Result<()> {
        let requests = requests();
        let repaired = heal_extrusion_cylinder_step_document(SOURCE, &requests)?;
        let original = ParsedStepSource::parse(SOURCE)?.resolve(StepCoordinateSpace::Millimetres);
        let target = ParsedStepSource::parse(repaired.step.as_bytes())?
            .resolve(StepCoordinateSpace::Millimetres);
        let old = &original.exchange().data[0].entities;
        let new = &target.exchange().data[0].entities;
        let index = build_index(new);
        for entity in old {
            let id = entity_id(entity);
            if !requests.iter().any(|r| r.edge_id == id) {
                assert_eq!(entity, &new[index[&id]], "source entity #{id} was altered");
            }
        }
        assert_eq!(repaired.repairs.len(), requests.len());
        for (request, evidence) in requests.iter().zip(&repaired.repairs) {
            assert_eq!(evidence.original_edge_id, request.edge_id);
            assert!(evidence.source_to_leader_separation_mm[0] > 0.000_1);
            assert!(
                evidence.source_to_leader_separation_mm[1] <= request.max_source_displacement_mm
            );
            assert!(evidence.serialized_leader_error_upper_mm <= request.leader_tolerance_mm);
            assert!(
                evidence
                    .healed_endpoint_residual_upper_mm
                    .iter()
                    .all(|&x| x <= request.endpoint_tolerance_mm)
            );
        }
        let old = original.import_solid(0, 7849)?;
        let new = target.import_solid(0, 7849)?;
        assert_eq!(old.provenance, new.provenance);
        assert_eq!(old.shell_reports, new.shell_reports);
        super::super::tessellation_tests::assert_repaired_shell(
            SOURCE,
            repaired.step.as_bytes(),
            7849,
            178,
            238.956,
            212.537,
        )
    }

    #[test]
    fn repairs_respect_independent_vertex_and_whole_locus_budgets() {
        let mut request = requests()[0];
        // This fixture has a genuine ~32.6 pm analytical endpoint mismatch.
        request.endpoint_tolerance_mm = 1e-8;
        let error = heal_extrusion_cylinder_step_document(SOURCE, &[request]).unwrap_err();
        assert!(matches!(error.downcast_ref::<monstertruck_geometry::analytic_extrusion_cylinder::ExtrusionCylinderError>(), Some(monstertruck_geometry::analytic_extrusion_cylinder::ExtrusionCylinderError::EndpointMismatch(_))));
        request.endpoint_tolerance_mm = 1e-7;
        request.max_source_displacement_mm = 1e-4;
        let error = heal_extrusion_cylinder_step_document(SOURCE, &[request]).unwrap_err();
        assert!(format!("{error:#}").contains("exceeds or lacks a valid explicit repair budget"));
    }
}
