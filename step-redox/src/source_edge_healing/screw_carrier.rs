//! Finite edge repair using an authored screw strip and literal coaxial carrier.
//!
//! The fitted stock envelope is deliberately not used: even when adequate
//! for native feature recovery, it may differ from the actual STEP carrier.

use super::{
    SourceFaceEdgeUse,
    finite_document::{
        cartesian_conversion_error, endpoint_residual_upper, physical_spline,
        repair_finite_document, replace_finite_edge, serialize_intersection,
    },
    opposing_source_coedges, point3, require_source_displacement_budget,
    require_source_repair_scope, source_edge_topology,
};
use crate::{
    boundary_proof::certified_rational_curve_restriction,
    brep::{self, CurveSupport, SurfaceSupport},
    source_edge_locus::StepEdge,
    step_entities::named_entity_parameters,
};
use anyhow::{Context, Result, bail, ensure};
use monstertruck_geometry::{
    analytic_curve_locus::bound_curve_loci,
    analytic_radial_deviation::bound_nurbs_radial_deviation,
    prelude::*,
    rational_screw::{
        RationalScrewStrip, ScrewMeridianCarrier, bound_screw_strip_curve_incidence,
        intersect_screw_meridian_carrier, register_screw_curve_parameter,
    },
    restrict_rational_curve,
};
use monstertruck_io::step::load::{StepModelSpace, units::SourceLengthUnits};
use serde::Serialize;
use step_p21::ast::DataSection;
use step_p21::graph::{build_index, entity_id};

/// Explicit source identities and independent physical budgets for a repair.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct FullSourceScrewCarrierRepair {
    pub data_section: usize,
    pub solid_id: u64,
    pub edge_id: u64,
    pub strip_face_id: u64,
    pub carrier_face_id: u64,
    pub endpoint_tolerance_mm: f64,
    pub target_gap_mm: f64,
    pub max_source_displacement_mm: f64,
    pub carrier_tolerance_mm: f64,
}

/// Complete finite replacement evidence, retaining original STEP identity.
#[derive(Clone, Debug, Serialize)]
pub struct ScrewCarrierRepairEvidence {
    pub data_section: usize,
    pub original_solid_id: u64,
    pub original_edge_id: u64,
    pub original_basis_curve_id: u64,
    pub source_vertex_ids: [u64; 2],
    pub source_curve_same_sense: bool,
    pub original_face_ids: [u64; 2],
    pub original_coedges: [SourceFaceEdgeUse; 2],
    pub original_surface_ids: [u64; 2],
    pub source_coordinate_scale_mm: f64,
    pub source_representation_tolerance_mm: f64,
    pub motion_parameter_trim: [f64; 2],
    pub source_endpoint_residual_mm: f64,
    pub healed_endpoint_residual_upper_mm: f64,
    pub ordered_source_correspondence_mm: f64,
    pub strip_chart_error_mm: f64,
    pub strip_incidence_error_mm: f64,
    pub meridian_projection_error_mm: f64,
    pub restriction_error_mm: f64,
    pub serialized_control_error_mm: f64,
    pub analytic_carrier_residual_upper_mm: f64,
    pub strip_carrier_residual_upper_mm: f64,
    pub source_to_leader_separation_mm: [f64; 2],
    pub max_source_displacement_mm: f64,
    pub intersection_curve_id: u64,
    pub leader_curve_id: u64,
    pub new_geometry_entity_ids: Vec<u64>,
}

#[derive(Clone, Debug)]
pub struct FullSourceScrewCarrierHealing {
    pub step: String,
    pub repairs: Vec<ScrewCarrierRepairEvidence>,
}

#[derive(Clone, Copy)]
struct Carrier {
    origin: Point3,
    axis: Vector3,
    radius: f64,
    slope: f64,
}

impl Carrier {
    fn from_support(support: &SurfaceSupport) -> Result<Self> {
        Ok(match support {
            SurfaceSupport::Cylinder(c) => Self {
                origin: Point3::from(c.axis_origin_mm),
                axis: Vector3::from(c.axis),
                radius: c.radius_mm,
                slope: 0.0,
            },
            SurfaceSupport::Cone(c) => Self {
                origin: Point3::from(c.reference_origin_mm),
                axis: Vector3::from(c.axis),
                radius: c.reference_radius_mm,
                slope: c.semi_angle_rad.tan(),
            },
            _ => bail!("unsupported literal rotational carrier"),
        })
    }

    // Express the actual source generatrix in the recovered screw frame.
    // Clip only to an interval containing every possible finite strip point.
    fn meridian(
        self,
        strip: RationalScrewStrip,
        section: [[f64; 2]; 2],
        tolerance: f64,
    ) -> Result<ScrewMeridianCarrier> {
        let motion = strip.motion;
        let delta = self.origin - motion.origin();
        let alignment = self.axis.dot(&motion.axis());
        let slope = self.slope * alignment.signum();
        let intercept = slope.mul_add(-delta.dot(&motion.axis()), self.radius);
        let [a, b] = section;
        let travel = motion.axial_travel_mm();
        let mut lo = a[1].min(b[1]) + travel.min(0.0);
        let mut hi = a[1].max(b[1]) + travel.max(0.0);
        let span = hi - lo;
        ensure!(
            span.is_finite() && span > 0.0,
            "degenerate screw strip domain"
        );
        let scale = span.max(a[0]).max(b[0]).max(delta.norm()).max(1.0);
        ensure!(
            self.axis
                .cross(&motion.axis())
                .norm()
                .mul_add(scale, delta.cross(&motion.axis()).norm())
                <= tolerance,
            "source carrier is not coaxial with screw strip within repair budget"
        );
        // If a cone apex is in the extended axial domain, its nonpositive
        // branch cannot meet the positive-radius strip. Use half its minimum
        // radius to leave the entire admissible crossing inside the interval.
        let floor = a[0].min(b[0]) * 0.5;
        if slope > 0.0 {
            lo = lo.max((floor - intercept) / slope);
        }
        if slope < 0.0 {
            hi = hi.min((floor - intercept) / slope);
        }
        ensure!(lo < hi, "positive cone branch misses screw strip");
        Ok(ScrewMeridianCarrier {
            start: [slope.mul_add(lo, intercept), lo],
            end: [slope.mul_add(hi, intercept), hi],
        })
    }
}

struct StripIntersection {
    curve: NurbsCurve<Vector4>,
    motion_range: [f64; 2],
    strip_error: f64,
    projection_error: f64,
    restriction_error: f64,
    correspondence: f64,
}

fn construct_intersection(
    strip: RationalScrewStrip,
    carrier: Carrier,
    endpoints: [Point3; 2],
    original: &brep::BSplineSupport,
    request: FullSourceScrewCarrierRepair,
) -> Result<StripIntersection> {
    let motion = strip.motion;
    let axis = motion.axis();
    let initial = strip.section[0] - motion.origin();
    let radial = initial - axis * initial.dot(&axis);
    ensure!(
        radial.norm() > request.carrier_tolerance_mm,
        "degenerate screw meridian radius"
    );
    let radial = radial.normalize();
    let section = strip.section.map(|p| {
        let d = p - motion.origin();
        [d.dot(&radial), d.dot(&axis)]
    });
    ensure!(
        section.iter().all(|p| p[0] > 0.0),
        "nonpositive screw meridian section"
    );
    let projection_error = strip
        .section
        .iter()
        .zip(section)
        .map(|(p, [r, z])| p.distance(motion.origin() + radial * r + axis * z))
        .fold(0.0_f64, f64::max);
    let band = carrier.meridian(strip, section, request.carrier_tolerance_mm)?;
    let parent = intersect_screw_meridian_carrier(motion, radial, section, band)
        .context("no regular finite screw-strip/rotational intersection")?;
    let register = |p| {
        register_screw_curve_parameter(
            motion,
            radial,
            &parent.curve,
            parent.motion_range,
            p,
            request.endpoint_tolerance_mm,
        )
        .context("original vertex has no unique finite screw intersection parameter")
    };
    let [a, b] = [register(endpoints[0])?, register(endpoints[1])?];
    ensure!((a - b).abs() > 0.0, "zero-width screw trim");
    let range = [a.min(b), a.max(b)];
    let correspondence = certified_rational_curve_restriction(
        &parent.curve,
        range,
        original,
        a < b,
        request.max_source_displacement_mm,
        Some(axis.into()),
    )
    .context("source spline lacks complete ordered screw intersection correspondence")?;
    let trimmed = restrict_rational_curve(parent.curve.non_rationalized(), range, a < b)
        .context("finite screw intersection restriction could not be certified")?;
    let strip_error = bound_screw_strip_curve_incidence(strip, &parent.curve, range)
        .context("complete finite screw strip incidence unavailable")?;
    Ok(StripIntersection {
        curve: trimmed.curve,
        motion_range: [a, b],
        strip_error,
        projection_error,
        restriction_error: trimmed.maximum_error,
        correspondence,
    })
}

#[expect(
    clippy::too_many_lines,
    reason = "Keep complete source topology and both independent carrier certificates together in the atomic repair transaction."
)]
fn apply(
    source: &DataSection,
    destination: &mut DataSection,
    request: FullSourceScrewCarrierRepair,
) -> Result<ScrewCarrierRepairEvidence> {
    ensure!(
        [
            request.endpoint_tolerance_mm,
            request.target_gap_mm,
            request.max_source_displacement_mm,
            request.carrier_tolerance_mm
        ]
        .into_iter()
        .all(|v| v.is_finite() && v > 0.0),
        "invalid explicit screw repair budget"
    );
    let entities = &source.entities;
    let index = build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let space = units.model_space(request.solid_id)?;
    let scale = space.scale();
    let uncertainty = crate::source_accuracy::declared_source_uncertainty_by_representation_item(
        entities, &index,
    )
    .get(&request.solid_id)
    .copied()
    .context("source solid has no authored uncertainty")?;
    let edge = StepEdge {
        id: request.edge_id,
        entities,
    };
    let faces = [request.strip_face_id, request.carrier_face_id];
    let solid = brep::solid_face_ids(request.solid_id, entities, &index)
        .context("source solid face set unavailable")?;
    ensure!(
        faces[0] != faces[1] && faces.iter().all(|face| solid.contains(face)),
        "specified distinct carriers must belong to the same original solid"
    );
    require_source_repair_scope(entities, &index, request.solid_id, edge.id, faces)?;
    let coedges = opposing_source_coedges(edge, faces[0], faces[1], &index)?.into();
    let topology = source_edge_topology(edge, &index)?;
    let surface =
        |face| brep::face_surface(face, entities, &index).context("original face has no carrier");
    let surfaces = [surface(faces[0])?, surface(faces[1])?];
    ensure!(
        ["CONICAL_SURFACE", "CYLINDRICAL_SURFACE"]
            .iter()
            .any(|kind| named_entity_parameters(surfaces[1], kind, entities, &index).is_some()),
        "repair requires a literal authored cone or cylinder"
    );
    let strip = crate::surface_recovery::analyze_rational_screw_strip(
        surfaces[0],
        entities,
        &index,
        request.carrier_tolerance_mm,
        space,
    )
    .context("no bounded rational screw chart for original strip")?;
    let carrier = Carrier::from_support(&brep::surface_support(
        surfaces[1],
        entities,
        &index,
        request.carrier_tolerance_mm,
        space,
    ))?;
    let CurveSupport::BSpline(original) = brep::curve_geometry_for_incidence_proof(
        topology.basis_curve_id,
        entities,
        &index,
        StepModelSpace::AUTHORED,
    ) else {
        bail!("source edge has no supported rational spline basis");
    };
    let (source_curve, source_conversion) = physical_spline(&original, scale)?;
    let mut authored_endpoints = [topology.start, topology.end];
    if !topology.curve_same_sense {
        authored_endpoints.reverse();
    }
    let endpoints = authored_endpoints.map(|p| point3(p, scale));
    let source_endpoint_residual =
        (endpoint_residual_upper(&source_curve, authored_endpoints, scale)? + source_conversion)
            .next_up();
    ensure!(
        source_endpoint_residual <= request.endpoint_tolerance_mm,
        "source spline does not cover its directed original endpoints: {source_endpoint_residual:.9e} mm"
    );
    let CurveSupport::BSpline(physical_original) =
        brep::curve_geometry_for_incidence_proof(topology.basis_curve_id, entities, &index, space)
    else {
        bail!("source spline physical conversion failed");
    };
    let intersection =
        construct_intersection(strip, carrier, endpoints, &physical_original, request)?;
    let leader = &intersection.curve;
    let mut source_units = leader.clone();
    source_units.transform_by(Matrix4::new_scaling(scale.recip()));
    let native = serialize_intersection(destination, surfaces, &source_units)?;
    let native_index = build_index(&native.entities);
    let CurveSupport::BSpline(serialized) = brep::curve_support(
        native.leader,
        &native.entities,
        &native_index,
        StepModelSpace::AUTHORED,
    ) else {
        bail!("serialized screw intersection lost its rational spline leader");
    };
    let serialization = cartesian_conversion_error(leader, &serialized, scale)?;
    let healed_endpoint_residual =
        (endpoint_residual_upper(leader, authored_endpoints, scale)? + serialization).next_up();
    ensure!(
        healed_endpoint_residual <= request.endpoint_tolerance_mm,
        "serialized intersection misses original vertex: {healed_endpoint_residual:.9e} mm"
    );
    let analytic_residual = bound_nurbs_radial_deviation(
        leader,
        carrier.origin,
        carrier.axis,
        carrier.radius,
        carrier.slope,
        request.carrier_tolerance_mm * 0.1,
    )
    .context("complete authored rotational-carrier residual unavailable")?;
    let analytic_residual = (analytic_residual.upper + serialization).next_up();
    let strip_residual =
        (intersection.strip_error + intersection.restriction_error + serialization).next_up();
    ensure!(
        analytic_residual <= request.carrier_tolerance_mm
            && strip_residual <= request.carrier_tolerance_mm,
        "intersection carrier residual exceeds budget (rotational {analytic_residual:.9e}, strip {strip_residual:.9e} mm)"
    );
    let locus = bound_curve_loci(&source_curve, leader, request.target_gap_mm)
        .context("complete source-to-repaired locus bound unavailable")?;
    let padding = (source_conversion + serialization).next_up();
    let separation = [
        (locus.lower - padding).next_down().max(0.0),
        (locus.upper + padding).next_up(),
    ];
    require_source_displacement_budget(
        request.edge_id,
        separation[1],
        request.max_source_displacement_mm,
    )?;
    ensure!(
        separation[0] > analytic_residual.max(strip_residual),
        "no independently resolved departure from the repaired carrier"
    );
    let vertices = [topology.start_vertex_id, topology.end_vertex_id];
    replace_finite_edge(
        destination,
        edge.id,
        vertices,
        topology.basis_curve_id,
        topology.curve_same_sense,
        native.intersection,
    )?;
    let evidence = ScrewCarrierRepairEvidence {
        data_section: request.data_section,
        original_solid_id: request.solid_id,
        original_edge_id: edge.id,
        original_basis_curve_id: topology.basis_curve_id,
        source_vertex_ids: vertices,
        source_curve_same_sense: topology.curve_same_sense,
        original_face_ids: faces,
        original_coedges: coedges,
        original_surface_ids: surfaces,
        source_coordinate_scale_mm: scale,
        source_representation_tolerance_mm: uncertainty,
        motion_parameter_trim: intersection.motion_range,
        source_endpoint_residual_mm: source_endpoint_residual,
        healed_endpoint_residual_upper_mm: healed_endpoint_residual,
        ordered_source_correspondence_mm: intersection.correspondence,
        strip_chart_error_mm: strip.max_deviation_mm,
        strip_incidence_error_mm: intersection.strip_error,
        meridian_projection_error_mm: intersection.projection_error,
        restriction_error_mm: intersection.restriction_error,
        serialized_control_error_mm: serialization,
        analytic_carrier_residual_upper_mm: analytic_residual,
        strip_carrier_residual_upper_mm: strip_residual,
        source_to_leader_separation_mm: separation,
        max_source_displacement_mm: request.max_source_displacement_mm,
        intersection_curve_id: native.intersection,
        leader_curve_id: native.leader,
        new_geometry_entity_ids: native.entities.iter().map(entity_id).collect(),
    };
    destination.entities.extend(native.entities);
    Ok(evidence)
}

/// Construct a separate STEP document for explicitly selected screw trim edges.
///
/// # Errors
/// Refuses unresolved geometry, changed topology, ambiguity, or exceeded budgets.
pub fn heal_screw_carrier_step_document(
    bytes: &[u8],
    requests: &[FullSourceScrewCarrierRepair],
) -> Result<FullSourceScrewCarrierHealing> {
    let (step, repairs) = repair_finite_document(
        bytes,
        requests,
        |request| (request.data_section, request.edge_id),
        apply,
    )?;
    Ok(FullSourceScrewCarrierHealing { step, repairs })
}

#[cfg(test)]
mod tests {
    use super::*;
    // The checked-in authored groove has three independent rational screw
    // strips. Choose two edges on each, distributed over both cone shoulders.
    // These are authored incidence identities, not repair-candidate discovery.
    fn requests() -> [FullSourceScrewCarrierRepair; 6] {
        [
            (438, 338, 18),
            (443, 381, 25),
            (450, 372, 45),
            (538, 381, 254),
            (549, 338, 283),
            (554, 372, 290),
        ]
        .map(
            |(edge_id, strip_face_id, carrier_face_id)| FullSourceScrewCarrierRepair {
                data_section: 0,
                solid_id: 16,
                edge_id,
                strip_face_id,
                carrier_face_id,
                endpoint_tolerance_mm: 1e-7,
                target_gap_mm: 5e-6,
                max_source_displacement_mm: 0.001,
                carrier_tolerance_mm: 1e-8,
            },
        )
    }

    use std::collections::{BTreeMap, HashMap};
    use step_p21::ast::{EntityInstance, Parameter};
    use step_p21::graph::{entity_ref_value, simple_record_mut};
    use step_schema_cad::{
        CAD_WIRE,
        ap214e3::automotive_design::attributes::{b_spline_curve, surface_curve, vertex_point},
    };

    fn authored_poles<'a>(
        edge: StepEdge<'a>,
        index: &HashMap<u64, usize>,
    ) -> Result<(&'a [Parameter], super::super::SourceEdgeTopology)> {
        let topology = source_edge_topology(edge, index)?;
        let wrapper = &edge.entities[index[&topology.basis_curve_id]];
        let curve = CAD_WIRE
            .attribute(wrapper, surface_curve::CURVE_3D)
            .and_then(entity_ref_value)
            .context("authored three-dimensional screw curve")?;
        let controls = CAD_WIRE
            .attribute(
                &edge.entities[index[&curve]],
                b_spline_curve::CONTROL_POINTS_LIST,
            )
            .context("authored rational screw controls")?;
        let Parameter::List(poles) = controls else {
            bail!("authored screw control list")
        };
        ensure!(matches!(poles.len(), 5 | 9), "authored quartic span count");
        Ok((poles, topology))
    }

    fn move_shared_junction(
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
        moves: &mut BTreeMap<u64, f64>,
    ) -> Result<()> {
        // The negative control moves one fixed multi-use vertex and BOTH
        // corresponding curve endpoints identically: neither curve merely
        // ends short of its own vertex. The two 45-degree cones then miss
        // the point by 10 microns in radius (10/sqrt(2) microns normally).
        let junction = 590;
        let junction_point = crate::step_entities::vertex_point(junction, entities, index)
            .context("authored common screw junction")?;
        for (id, at_start) in [(465, false), (468, true)] {
            let (poles, topology) = authored_poles(StepEdge { id, entities }, index)?;
            let endpoint = if at_start {
                topology.start_vertex_id
            } else {
                topology.end_vertex_id
            };
            ensure!(
                topology.curve_same_sense && endpoint == junction,
                "authored shared endpoint changed"
            );
            let pole = if at_start {
                poles.first()
            } else {
                poles.last()
            };
            let pole_id = pole
                .and_then(entity_ref_value)
                .context("authored common endpoint pole")?;
            let xyz = crate::step_entities::cartesian_point(pole_id, entities, index)
                .context("authored endpoint coordinates")?;
            ensure!(
                crate::math3::sub(xyz, junction_point)
                    .iter()
                    .all(|d| d.abs() < 1e-12),
                "curve end and its vertex differ"
            );
            ensure!(
                moves.insert(pole_id, 0.01).is_none(),
                "unexpected shared endpoint pole"
            );
        }
        let vertex = CAD_WIRE
            .attribute(&entities[index[&junction]], vertex_point::VERTEX_GEOMETRY)
            .and_then(entity_ref_value)
            .context("authored junction representation")?;
        ensure!(
            moves.insert(vertex, 0.01).is_none(),
            "unexpected source control alias"
        );
        Ok(())
    }

    fn translated_source() -> Result<String> {
        let mut source = monstertruck_io::step::load::ParsedStepSource::parse(
            crate::test_fixtures::SCREW_GROOVE,
        )?;
        let entities = &mut source.exchange.data[0].entities;
        let index = build_index(entities);
        let mut moves = BTreeMap::new();
        // These private poles are neither endpoints nor carrier poles.
        // Positive rational weights bound the full displacement by 400 nm.
        for req in requests() {
            let (poles, _) = authored_poles(
                StepEdge {
                    id: req.edge_id,
                    entities,
                },
                &index,
            )?;
            for pole in &poles[1..poles.len() - 1] {
                let id = entity_ref_value(pole).context("authored private pole ID")?;
                ensure!(
                    moves.insert(id, 0.0004).is_none(),
                    "shared authored control pole"
                );
            }
        }
        move_shared_junction(entities, &index, &mut moves)?;
        for (id, dz) in moves {
            let r = simple_record_mut(&mut entities[index[&id]]).context("authored point")?;
            ensure!(r.name == "CARTESIAN_POINT", "expected an authored point");
            let Parameter::List(p) = &mut r.parameter else {
                bail!("point fields")
            };
            let Some(Parameter::List(xyz)) = p.get_mut(1) else {
                bail!("point coordinates")
            };
            let z = xyz.get_mut(2).context("third Cartesian coordinate")?;
            *z = Parameter::Real(crate::step_entities::number(z).context("numeric z")? + dz);
        }
        crate::write_exchange(&source.exchange)
    }

    #[test]
    fn authored_screw_cone_intersections_have_bounded_direct_repairs() -> Result<()> {
        let source = translated_source()?;
        let source = source.as_bytes();
        let requests = requests();
        // Both edges terminate at the shared authored vertex #590, which is outside the admissible
        // intersection of the original screw strip and cone. The other
        // incident seam also needs repair; a fixed-vertex operation must refuse.
        for (edge_id, carrier_face_id) in [(465, 81), (468, 88)] {
            let request = FullSourceScrewCarrierRepair {
                edge_id,
                strip_face_id: 338,
                carrier_face_id,
                ..requests[0]
            };
            let refusal = heal_screw_carrier_step_document(source, &[request])
                .expect_err("off-carrier shared vertex cannot be retained");
            assert!(
                format!("{refusal:#}")
                    .contains("original vertex has no unique finite screw intersection parameter"),
                "unexpected refusal: {refusal:#}"
            );
        }
        let result = heal_screw_carrier_step_document(source, &requests)?;
        let original = monstertruck_io::step::load::ParsedStepSource::parse(source)?;
        let repaired =
            monstertruck_io::step::load::ParsedStepSource::parse(result.step.as_bytes())?;
        let new = &repaired.exchange.data[0].entities;
        let index = build_index(new);
        for entity in &original.exchange.data[0].entities {
            let id = entity_id(entity);
            if !requests.iter().any(|r| r.edge_id == id) {
                assert_eq!(entity, &new[index[&id]], "original entity #{id} changed");
            }
        }
        for (request, repair) in requests.iter().zip(&result.repairs) {
            eprintln!(
                "edge #{}: displacement {:?}, endpoint {}, carrier {} / {}",
                repair.original_edge_id,
                repair.source_to_leader_separation_mm,
                repair.healed_endpoint_residual_upper_mm,
                repair.analytic_carrier_residual_upper_mm,
                repair.strip_carrier_residual_upper_mm
            );
            assert!(repair.source_to_leader_separation_mm[1] <= request.max_source_displacement_mm);
            assert!(repair.source_to_leader_separation_mm[0] > 0.0);
            assert!(repair.healed_endpoint_residual_upper_mm <= request.endpoint_tolerance_mm);
            assert!(repair.analytic_carrier_residual_upper_mm <= request.carrier_tolerance_mm);
            assert!(repair.strip_carrier_residual_upper_mm <= request.carrier_tolerance_mm);
        }
        Ok(())
    }
}
