//! Shared transactional publication of finite, two-carrier intersection curves.

use crate::{
    brep::BSplineSupport,
    step_entities::{enumeration_bool, simple_parameters_mut},
    step_io::write_exchange,
};
use anyhow::{Context, Result, bail};
use monstertruck_geometry::{analytic_curve_locus::bound_cartesian_spline_roundtrip, prelude::*};
use monstertruck_io::step::{
    load::ParsedStepSource,
    save::{StepDisplay, StepFormat},
};
use std::collections::HashSet;
use step_p21::ast::{DataSection, EntityInstance, Name, Parameter};
use step_p21::graph::{build_index, entity_id, entity_ref_value, visit_entity_refs};

pub struct SerializedIntersection {
    pub entities: Vec<EntityInstance>,
    pub intersection: u64,
    pub leader: u64,
}

/// Serialize a finite source-unit leader for both original carrier IDs.
///
/// The new entity namespace cannot collide with source entities.
pub fn serialize_intersection(
    section: &DataSection,
    surfaces: [u64; 2],
    curve: impl StepFormat,
) -> Result<SerializedIntersection> {
    let high = section.entities.iter().map(entity_id).max().unwrap_or(0);
    let intersection = high
        .checked_add(1)
        .context("STEP entity namespace exhausted")?;
    let leader = intersection
        .checked_add(1)
        .context("STEP entity namespace exhausted")?;
    let [first, second] = surfaces;
    let fragment = format!(
        "#{intersection}=INTERSECTION_CURVE('',#{leader},(#{first},#{second}),.CURVE_3D.);\n{}",
        StepDisplay::new(curve, usize::try_from(leader)?)
    );
    let document = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('bounded analytical intersection'),'2;1');\nFILE_NAME('geometry','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{fragment}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    let mut exchange = step_p21::parser::parse(&document)?;
    let local = exchange
        .data
        .pop()
        .context("generated STEP leader has no DATA section")?;
    let index = build_index(&local.entities);
    if index.len() != local.entities.len()
        || !index.contains_key(&intersection)
        || !index.contains_key(&leader)
        || index.keys().any(|&id| id <= high)
    {
        bail!("generated intersection has invalid local entity IDs");
    }
    for entity in &local.entities {
        let mut valid = true;
        visit_entity_refs(entity, &mut |id| {
            valid &= index.contains_key(&id) || surfaces.contains(&id);
        });
        if !valid {
            bail!("generated intersection contains dangling references");
        }
    }
    Ok(SerializedIntersection {
        entities: local.entities,
        intersection,
        leader,
    })
}

/// Replace only the explicitly nominated geometric reference.
///
/// Directed topology and original basis curve records remain unchanged.
pub fn replace_finite_edge(
    section: &mut DataSection,
    edge_id: u64,
    vertices: [u64; 2],
    basis: u64,
    same_sense: bool,
    intersection: u64,
) -> Result<()> {
    let index = build_index(&section.entities);
    let edge = simple_parameters_mut(section, &index, edge_id, "EDGE_CURVE")?;
    if edge.len() != 5
        || entity_ref_value(&edge[1]) != Some(vertices[0])
        || entity_ref_value(&edge[2]) != Some(vertices[1])
        || entity_ref_value(&edge[3]) != Some(basis)
        || enumeration_bool(&edge[4]) != Some(same_sense)
    {
        bail!("source edge topology changed during repair");
    }
    edge[3] = Parameter::Ref(Name::Entity(intersection));
    Ok(())
}

/// Derive every candidate from the immutable original.
///
/// Publication occurs only after every request and the serialized DATA
/// round trip have succeeded.
pub fn repair_finite_document<R: Copy, E>(
    bytes: &[u8],
    requests: &[R],
    identity: impl Fn(R) -> (usize, u64),
    repair: impl Fn(&DataSection, &mut DataSection, R) -> Result<E>,
) -> Result<(String, Vec<E>)> {
    if requests.is_empty() {
        bail!("no requested finite intersection repairs");
    }
    let original = ParsedStepSource::parse(bytes)?.exchange;
    crate::step_io::require_supported_sections(&original)?;
    let mut revised = original.clone();
    let mut seen = HashSet::new();
    let mut manifest = Vec::with_capacity(requests.len());
    for &request in requests {
        let (section, edge) = identity(request);
        if !seen.insert((section, edge)) {
            bail!("duplicate intersection repair");
        }
        let source = original
            .data
            .get(section)
            .context("source DATA section absent")?;
        let destination = revised
            .data
            .get_mut(section)
            .context("destination DATA section absent")?;
        manifest.push(
            repair(source, destination, request)
                .with_context(|| format!("DATA section {section}, edge #{edge}"))?,
        );
    }
    let step = write_exchange(&revised)?;
    let roundtrip = ParsedStepSource::parse(step.as_bytes())?.exchange;
    if roundtrip.data != revised.data {
        bail!("serialized repaired source changed DATA entity values");
    }
    Ok((step, manifest))
}

pub fn physical_spline(spline: &BSplineSupport, scale: f64) -> Result<(NurbsCurve<Vector4>, f64)> {
    let mut curve = spline
        .rational_curve()
        .context("invalid positive rational spline")?;
    curve.transform_by(Matrix4::new_scaling(scale));
    let bound = cartesian_conversion_error(&curve, spline, scale)?;
    Ok((curve, bound))
}

pub fn cartesian_conversion_error(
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

/// Bound both directed endpoints against original source-coordinate vertices.
/// Exact interval span extraction also handles nonclamped rational bases.
pub fn endpoint_residual_upper(
    curve: &NurbsCurve<Vector4>,
    vertices: [[f64; 3]; 2],
    scale: f64,
) -> Result<f64> {
    use monstertruck_core::interval::Interval;
    use monstertruck_geometry::proof_interval_bezier_spans;
    let spans = proof_interval_bezier_spans(curve.non_rationalized())
        .context("cannot enclose rational endpoint coefficients")?;
    let first = spans
        .first()
        .and_then(|span| span.values.first())
        .context("missing first endpoint")?;
    let last = spans
        .last()
        .and_then(|span| span.values.last())
        .context("missing last endpoint")?;
    let error = |p: &[Interval; 4], vertex: [f64; 3]| -> Option<f64> {
        let mut squared = Interval::point(0.0);
        for (coordinate, authored) in p[..3].iter().zip(vertex) {
            let delta = coordinate
                .checked_div(p[3])?
                .sub_outward(Interval::point(authored).scale(scale));
            squared = squared.add_outward(delta.square());
        }
        Some(squared.sqrt()?.hi)
    };
    Ok(error(first, vertices[0])
        .context("cannot bound first source vertex")?
        .max(error(last, vertices[1]).context("cannot bound last source vertex")?))
}
