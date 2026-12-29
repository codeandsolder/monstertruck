//! Separate source-document repairs for regular two-cylinder intersections.
//!
//! The existing face carriers, topology, coedge orientation and vertices
//! are retained. The new finite STEP leader is a bounded approximation of
//! the analytical branch, associated with both original cylinder surfaces.
//! The original spline records remain available for comparison and the
//! returned document is not a certificate of original-source equivalence.

use monstertruck_io::step::load::StepModelSpace;

use crate::{
    brep,
    source_edge_healing::{
        CylinderHealingEvidence, CylinderHealingRequest,
        finite_document::{
            SerializedIntersection, physical_spline, repair_finite_document, replace_finite_edge,
            serialize_intersection,
        },
        propose_cylinder_intersection_healing, require_source_displacement_budget,
        require_source_repair_scope,
    },
    source_edge_locus::StepEdge,
};
use anyhow::{Context, Result, bail};
use monstertruck_geometry::{
    analytic_curve_locus::bound_curve_loci,
    prelude::{Matrix4, Point3, Transformed},
};
#[cfg(test)]
use monstertruck_io::step::load::ParsedStepSource;
use serde::Serialize;
use std::collections::HashMap;
use step_p21::ast::{DataSection, EntityInstance};
use step_p21::graph::{build_index, entity_id};

/// Explicit request to heal a particular source edge in its own solid.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct FullSourceCylinderRepair {
    pub data_section: usize,
    pub solid_id: u64,
    pub edge_id: u64,
    pub endpoint_tolerance_mm: f64,
    pub target_gap_mm: f64,
    /// Maximum admitted symmetric displacement including serialized leader error.
    pub max_source_displacement_mm: f64,
    pub leader_tolerance_mm: f64,
    pub max_leader_segments: u32,
}

/// Source-distinct geometry and topology provenance for one replacement.
#[derive(Clone, Debug, Serialize)]
pub struct FullSourceCylinderRepairEvidence {
    pub data_section: usize,
    pub original: CylinderHealingEvidence,
    pub original_surface_ids: [u64; 2],
    pub intersection_curve_id: u64,
    pub leader_curve_id: u64,
    pub new_geometry_entity_ids: Vec<u64>,
    pub leader_segments: u32,
    pub leader_degree: usize,
    pub leader_control_count: usize,
    pub leader_error_upper_mm: f64,
    pub leader_arithmetic_margin_mm: f64,
    pub serialized_control_error_upper_mm: f64,
    pub source_to_leader_separation_mm: [f64; 2],
    pub max_source_displacement_mm: f64,
}

/// Separately serialized document with its explicit repair manifest.
#[derive(Clone, Debug)]
pub struct FullSourceCylinderHealing {
    pub step: String,
    pub repairs: Vec<FullSourceCylinderRepairEvidence>,
}

struct PreparedRepair {
    evidence: CylinderHealingEvidence,
    surfaces: [u64; 2],
    leader: monstertruck_geometry::analytic_cylinder_intersection::IntersectionLeader,
}

fn prepare(source: &DataSection, request: FullSourceCylinderRepair) -> Result<PreparedRepair> {
    let candidate = propose_cylinder_intersection_healing(CylinderHealingRequest {
        solid_id: request.solid_id,
        source: StepEdge {
            id: request.edge_id,
            entities: &source.entities,
        },
        endpoint_tolerance_mm: request.endpoint_tolerance_mm,
        target_gap_mm: request.target_gap_mm,
    })?;
    let index = build_index(&source.entities);
    require_source_repair_scope(
        &source.entities,
        &index,
        request.solid_id,
        request.edge_id,
        [
            candidate.evidence.primary_face_id,
            candidate.evidence.secondary_face_id,
        ],
    )?;
    let surface = |face| {
        brep::face_surface(face, &source.entities, &index)
            .context("original cylinder surface disappeared")
    };
    let surfaces = [
        surface(candidate.evidence.primary_face_id)?,
        surface(candidate.evidence.secondary_face_id)?,
    ];
    let leader = candidate
        .arc
        .bounded_leader(
            request.leader_tolerance_mm * 0.95,
            request.max_leader_segments,
        )
        .context("analytical intersection cannot meet the requested finite STEP leader budget")?;
    if candidate.evidence.locus_separation_mm[0] - leader.maximum_error
        <= candidate.evidence.source_representation_tolerance_mm
    {
        bail!("finite leader would not retain the independently proven source separation");
    }
    Ok(PreparedRepair {
        evidence: candidate.evidence,
        surfaces,
        leader,
    })
}

fn serialized_control_error(
    prepared: &PreparedRepair,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    leader: u64,
) -> Result<f64> {
    let brep::CurveSupport::BSpline(spline) =
        brep::curve_support(leader, entities, index, StepModelSpace::AUTHORED)
    else {
        bail!("serialized leader does not resolve to its polynomial spline");
    };
    let physical = &prepared.leader.curve;
    if spline.weights.is_some()
        || spline.degree != physical.degree()
        || spline.control_points_mm.len() != physical.control_points().len()
        || !spline
            .knots
            .iter()
            .zip(physical.knot_vector().iter())
            .all(|(a, b)| a.total_cmp(b).is_eq())
        || spline.knots.len() != physical.knot_vector().len()
    {
        bail!("serialized leader changed its parameterization");
    }
    let scale = prepared.evidence.source_coordinate_scale_mm;
    let mut error = 0.0_f64;
    for (&point, &expected) in spline
        .control_points_mm
        .iter()
        .zip(physical.control_points())
    {
        let actual = Point3::new(point[0] * scale, point[1] * scale, point[2] * scale);
        let coordinate_scale = [
            actual.x.abs(),
            actual.y.abs(),
            actual.z.abs(),
            expected.x.abs(),
            expected.y.abs(),
            expected.z.abs(),
            1.0_f64,
        ]
        .into_iter()
        .fold(1.0_f64, f64::max);
        let deviation = (64.0 * f64::EPSILON).mul_add(coordinate_scale, (actual - expected).norm());
        if !deviation.is_finite() {
            bail!("nonfinite serialized leader coordinates");
        }
        error = error.max(deviation);
    }
    Ok(error)
}

fn native_entities(
    section: &DataSection,
    prepared: &PreparedRepair,
) -> Result<(SerializedIntersection, f64)> {
    let mut leader = prepared.leader.curve.clone();
    let inverse_scale = prepared.evidence.source_coordinate_scale_mm.recip();
    if !inverse_scale.is_finite() || inverse_scale <= 0.0 {
        bail!("invalid coordinate conversion for finite STEP leader");
    }
    leader.transform_by(Matrix4::new_scaling(inverse_scale));
    let native = serialize_intersection(section, prepared.surfaces, &leader)?;
    let index = build_index(&native.entities);
    let control_error =
        serialized_control_error(prepared, &native.entities, &index, native.leader)?;
    Ok((native, control_error))
}

/// Independent symmetric bound against the serialized finite curve, including
/// the two physical-unit conversions. A work limit may return a loose bound
/// or no proof; neither outcome admits an otherwise over-budget repair.
fn direct_serialized_locus_upper(
    source: &DataSection,
    evidence: &CylinderHealingEvidence,
    extra: &[EntityInstance],
    leader: u64,
    gap_mm: f64,
) -> Option<f64> {
    let curve = |id, entities: &[EntityInstance]| {
        let index = build_index(entities);
        let spline = brep::authored_spline(id, entities, &index)?;
        physical_spline(&spline, evidence.source_coordinate_scale_mm).ok()
    };
    let (a, a_error) = curve(evidence.original_basis_curve_id, &source.entities)?;
    let (b, b_error) = curve(leader, extra)?;
    let locus = bound_curve_loci(&a, &b, gap_mm)?;
    Some((locus.upper + (a_error + b_error).next_up()).next_up())
}

fn apply(
    source: &DataSection,
    section: &mut DataSection,
    request: FullSourceCylinderRepair,
    prepared: PreparedRepair,
) -> Result<FullSourceCylinderRepairEvidence> {
    let (
        SerializedIntersection {
            entities: extra,
            intersection,
            leader,
        },
        control_error_mm,
    ) = native_entities(section, &prepared)?;
    let maximum_error = (prepared.leader.maximum_error + control_error_mm).next_up();
    let original = &prepared.evidence;
    let lower = (original.locus_separation_mm[0] - maximum_error)
        .next_down()
        .max(0.0);
    if !maximum_error.is_finite()
        || maximum_error > request.leader_tolerance_mm
        || lower <= original.source_representation_tolerance_mm
    {
        bail!("serialized leader exceeds its physical error or separation budget");
    }
    let upper = (original.locus_separation_mm[1] + maximum_error).next_up();
    let mut source_to_leader_separation_mm = [lower, upper];
    // Independent carrier extrema can overestimate displacement. Only refine
    // an unresolved admission: the signed branch, endpoint, and minimum
    // separation proofs above remain mandatory. Gap controls proof effort,
    // never the physical acceptance threshold.
    let budget = request.max_source_displacement_mm;
    if budget.is_finite()
        && lower < budget
        && budget < upper
        && let Some(direct) =
            direct_serialized_locus_upper(source, original, &extra, leader, (budget - lower) / 16.0)
        && lower <= direct
    {
        source_to_leader_separation_mm[1] = upper.min(direct);
    }
    require_source_displacement_budget(
        request.edge_id,
        source_to_leader_separation_mm[1],
        request.max_source_displacement_mm,
    )?;
    replace_finite_edge(
        section,
        request.edge_id,
        [
            original.source_start_vertex_id,
            original.source_end_vertex_id,
        ],
        original.original_basis_curve_id,
        original.source_curve_same_sense,
        intersection,
    )?;
    let ids = extra.iter().map(entity_id).collect();
    section.entities.extend(extra);
    Ok(FullSourceCylinderRepairEvidence {
        data_section: request.data_section,
        original_surface_ids: prepared.surfaces,
        intersection_curve_id: intersection,
        leader_curve_id: leader,
        new_geometry_entity_ids: ids,
        leader_segments: prepared.leader.segments,
        leader_degree: prepared.leader.curve.degree(),
        leader_control_count: prepared.leader.curve.control_points().len(),
        leader_error_upper_mm: maximum_error,
        leader_arithmetic_margin_mm: prepared.leader.arithmetic_margin,
        serialized_control_error_upper_mm: control_error_mm,
        source_to_leader_separation_mm,
        max_source_displacement_mm: request.max_source_displacement_mm,
        original: prepared.evidence,
    })
}

/// Construct a new source document from explicitly requested edge repairs.
///
/// Every candidate is established from the unmodified source, and all
/// existing entity records except the nominated `EDGE_CURVE` geometry
/// references remain intact. No new body is automatically admitted.
///
/// # Errors
/// Rejects malformed source geometry/topology, duplicate repairs, ambiguous
/// shared topology, insufficient separation, and unachievable STEP error budgets.
pub fn heal_cylinder_step_document(
    bytes: &[u8],
    requests: &[FullSourceCylinderRepair],
) -> Result<FullSourceCylinderHealing> {
    let (step, repairs) = repair_finite_document(
        bytes,
        requests,
        |r| (r.data_section, r.edge_id),
        |source, destination, request| {
            apply(source, destination, request, prepare(source, request)?)
        },
    )?;
    Ok(FullSourceCylinderHealing { step, repairs })
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_geometry::prelude::{BoundedCurve, ParametricCurve};
    use monstertruck_io::step::load::EdgeCurveHolder;
    use step_p21::tables::EntityTable;

    fn request(solid_id: u64, edge_id: u64) -> FullSourceCylinderRepair {
        FullSourceCylinderRepair {
            data_section: 0,
            solid_id,
            edge_id,
            endpoint_tolerance_mm: 1e-8,
            target_gap_mm: 1e-9,
            max_source_displacement_mm: 0.000_4,
            leader_tolerance_mm: 2e-10,
            max_leader_segments: 8192,
        }
    }

    #[test]
    fn explicit_displacement_budget_rejects_excessive_or_invalid_repair() -> Result<()> {
        let authored = crate::test_fixtures::authored_cylinder_disagreement()?;
        // Negative control: the tilted and radially distorted intersection
        // does not satisfy a 100 nm budget; 400 nm is tested separately.
        for budget in [0.000_1, 0.0, f64::NAN, f64::INFINITY] {
            let request = FullSourceCylinderRepair {
                max_source_displacement_mm: budget,
                ..request(authored.solid_id, authored.edges[0])
            };
            let result = heal_cylinder_step_document(authored.source.as_bytes(), &[request]);
            let Err(error) = result else {
                bail!("invalid displacement budget admitted")
            };
            assert!(format!("{error:#}").contains("displacement upper bound"));
        }
        Ok(())
    }

    #[test]
    fn original_cylinder_faces_and_directed_topology_survive_repaired_step() -> Result<()> {
        let authored = crate::test_fixtures::authored_cylinder_disagreement()?;
        let solid_id = authored.solid_id;
        let bytes = authored.source.as_bytes();
        let original = ParsedStepSource::parse(bytes)?
            .resolve(monstertruck_io::step::load::StepCoordinateSpace::Authored);
        let revised = heal_cylinder_step_document(
            bytes,
            &authored.edges.map(|edge| request(solid_id, edge)),
        )?;
        let parsed = ParsedStepSource::parse(revised.step.as_bytes())?
            .resolve(monstertruck_io::step::load::StepCoordinateSpace::Authored);
        let source = &original.exchange().data[0].entities;
        let target = &parsed.exchange().data[0].entities;
        let index = build_index(target);
        for entity in source {
            let id = entity_id(entity);
            let other = &target[index[&id]];
            if !authored.edges.contains(&id) {
                assert_eq!(entity, other, "source entity #{id} was altered");
            }
        }
        let table = parsed.table(0).context("typed DATA section missing")?;
        assert!(table.entity_report.is_empty());
        for repair in revised.repairs {
            let edge = repair.original.original_edge_id;
            let accuracy = crate::source_accuracy::source_recovery_tolerance_mm(
                repair.original.original_solid_id,
                source,
                &build_index(source),
            );
            assert!(
                repair.source_to_leader_separation_mm[0]
                    > repair.original.source_representation_tolerance_mm
            );
            assert!(repair.source_to_leader_separation_mm[1] <= accuracy);
            assert!(repair.source_to_leader_separation_mm[1] <= repair.max_source_displacement_mm);
            let holder =
                <monstertruck_io::step::load::Table as EntityTable<EdgeCurveHolder>>::get_owned(
                    table, edge,
                )?;
            assert_eq!(holder.same_sense, repair.original.source_curve_same_sense);
            let request = request(solid_id, edge);
            let candidate = propose_cylinder_intersection_healing(CylinderHealingRequest {
                solid_id: request.solid_id,
                source: StepEdge {
                    id: edge,
                    entities: source,
                },
                endpoint_tolerance_mm: request.endpoint_tolerance_mm,
                target_gap_mm: request.target_gap_mm,
            })?;
            let curve = brep::curve_support(
                repair.leader_curve_id,
                target,
                &index,
                StepModelSpace::AUTHORED,
            );
            let brep::CurveSupport::BSpline(spline) = curve else {
                bail!("finite leader did not survive serialization");
            };
            let leader = spline.rational_curve().context("invalid imported leader")?;
            let (lo, hi) = leader.range_tuple();
            for i in 0..=512 {
                let t = f64::from(i) / 512.0;
                let reference = candidate
                    .arc
                    .evaluate(candidate.arc.sweep() * t)
                    .context("bad analytical reference")?;
                assert!(
                    (leader.evaluate((hi - lo).mul_add(t, lo)) - reference).norm()
                        <= repair.leader_error_upper_mm
                );
            }
            assert_eq!(repair.leader_degree, spline.degree);
            assert_eq!(repair.leader_control_count, spline.control_points_mm.len());
            eprintln!(
                "edge #{edge}: degree {}, {} segments, {} controls, bounded error {} mm",
                repair.leader_degree,
                repair.leader_segments,
                repair.leader_control_count,
                repair.leader_error_upper_mm
            );
        }
        let proof =
            crate::boundary_proof::compare_analytic_boundaries(solid_id, target, solid_id, target);
        assert!(
            proof.equivalent,
            "healed self proof: {:?}",
            proof.first.reason
        );
        let original_proof =
            crate::boundary_proof::compare_analytic_boundaries(solid_id, source, solid_id, target);
        // The independently bounded source-to-leader deviations above exceed
        // the exporter declaration but are below the engineering recovery
        // allowance. They do not constitute a different physical boundary.
        assert!(original_proof.equivalent);
        assert!(original_proof.first.supported);
        let initial = original.import_solid(0, solid_id)?;
        let healed = parsed.import_solid(0, solid_id)?;
        assert_eq!(initial.provenance, healed.provenance);
        assert_eq!(initial.shell_reports, healed.shell_reports);
        Ok(())
    }
}
