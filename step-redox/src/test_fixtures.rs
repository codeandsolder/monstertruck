//! Shared authored specimens and explicit source corruptions for regression tests.
use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::ParsedStepSource;
use step_p21::ast::{Exchange, Parameter};

pub const BATCHED_SPLINE_RELIEFS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_batched_spline_reliefs.step");

/// Flip only the selected strip's face sense, leaving its complete oriented
/// trim, carrier geometry and topology unchanged.
pub fn contradictory_strip_senses(count: usize) -> Result<(Exchange, Vec<u64>)> {
    let mut source = ParsedStepSource::parse(BATCHED_SPLINE_RELIEFS)?.exchange;
    let [section] = source.data.as_mut_slice() else {
        anyhow::bail!("expected one authored DATA section");
    };
    let entities = &mut section.entities;
    let ids = crate::brep::manifold_solid_ids(entities);
    let &[solid] = ids.as_slice() else {
        anyhow::bail!("expected one authored solid");
    };
    let index = crate::step_graph::build_index(entities);
    let mut strips = crate::brep::strict_closed_shell_faces(solid, entities, &index)
        .map_err(anyhow::Error::msg)?
        .into_iter()
        .filter(|&face| {
            crate::brep::face_surface(face, entities, &index)
                .and_then(|surface| crate::step_graph::simple_record(&entities[index[&surface]]))
                .is_some_and(|record| record.name == "B_SPLINE_SURFACE_WITH_KNOTS")
        })
        .collect::<Vec<_>>();
    strips.sort_unstable();
    ensure!(
        count > 0 && strips.len() == 13 && count <= strips.len(),
        "invalid strip corruption count"
    );
    strips.truncate(count);
    for &face in &strips {
        let record = crate::step_graph::simple_record_mut(&mut entities[index[&face]])
            .context("authored strip face")?;
        let Parameter::List(params) = &mut record.parameter else {
            anyhow::bail!("face parameter list");
        };
        let Some(Parameter::Enumeration(sense)) = params.get_mut(3) else {
            anyhow::bail!("face sense");
        };
        ensure!(
            sense == "T",
            "authored strip starts with positive face sense"
        );
        "F".clone_into(sense);
    }
    Ok((source, strips))
}

#[cfg(feature = "cad-kernel-monstertruck")]
fn authored_prism_caps(
    section: &[step_p21::ast::EntityInstance],
    solid_id: u64,
    height: f64,
) -> Result<std::collections::BTreeSet<u64>> {
    let index = crate::step_graph::build_index(section);
    let reduced = crate::reduced_brep::ReducedSolid::from_step(
        solid_id,
        section,
        &index,
        monstertruck_io::step::load::StepModelSpace::AUTHORED,
        crate::source_accuracy::source_recovery_tolerance_mm(solid_id, section, &index),
    )
    .context("synthetic prism lacks a reduced source")?;
    // Identify the authored cap planes geometrically rather than
    // assuming particular STEP serialization entity numbers.
    let expected_caps = reduced
        .faces()
        .filter_map(|face| {
            let crate::brep::SurfaceSupport::Plane(plane) = &face.surface else {
                return None;
            };
            ((plane.normal[2].abs() - 1.).abs() < 1e-10
                && (plane.origin_mm[2].abs() < 1e-10
                    || (plane.origin_mm[2] - height).abs() < 1e-10))
                .then_some(face.id)
        })
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(expected_caps.len(), 2, "authored prism caps");
    Ok(expected_caps)
}

/// Check authored geometry rather than STEP serialization order or a
/// particular recovery algorithm's internal node layout.
#[cfg(feature = "cad-kernel-monstertruck")]
pub fn assert_authored_prism(
    fragment: &crate::cad_recovery::CadFragment,
    entities: &[step_p21::ast::EntityInstance],
    solid_id: u64,
    height: f64,
    side_count: usize,
    arc_count: usize,
) -> Result<()> {
    use crate::cad_ir::{CadNode, Curve2d};
    use crate::cad_recovery::CadFragmentSource;
    let expected_caps = authored_prism_caps(entities, solid_id, height)?;
    let CadFragmentSource::SolidExtrusion {
        solid_id: actual_id,
        cap_face_ids,
        side_face_ids,
    } = &fragment.source
    else {
        anyhow::bail!("expected an editable extrusion, got {:?}", fragment.source);
    };
    assert_eq!(*actual_id, solid_id);
    assert_eq!(
        cap_face_ids
            .iter()
            .copied()
            .collect::<std::collections::BTreeSet<_>>(),
        expected_caps
    );
    assert_eq!(side_face_ids.len(), side_count);
    let extrusions = fragment
        .model
        .nodes
        .iter()
        .filter_map(|node| {
            if let CadNode::Extrude { profile, vector_mm } = node {
                Some((profile, vector_mm))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let [(profile, vector_mm)] = extrusions.as_slice() else {
        anyhow::bail!("expected one editable extrusion");
    };
    assert_eq!(profile.loops.len(), 1);
    assert_eq!(profile.loops[0].curves.len(), side_count);
    assert_eq!(
        profile.loops[0]
            .curves
            .iter()
            .filter(|curve| matches!(curve, Curve2d::CircleArc { .. }))
            .count(),
        arc_count
    );
    assert!((crate::math3::norm(**vector_mm) - height).abs() <= 1e-8);
    fragment.model.validate()
}
