//! End-to-end source healing, native STEP re-import, and strict mesh topology.

use crate::{
    full_source_cylinder_healing::{FullSourceCylinderRepair, heal_cylinder_step_document},
    full_source_hyperbola_healing::{FullSourceHyperbolaRepair, heal_step_document},
};
use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::{
    ParsedStepSource, StepCoordinateSpace, convert::StepCompressedTrimmedShell,
    step_geometry::Surface,
};
use monstertruck_meshing::prelude::*;
use monstertruck_topology::shell::ShellCondition;

pub(super) fn assert_repaired_shell(
    original_bytes: &[u8],
    repaired_bytes: &[u8],
    solid_id: u64,
    face_count: usize,
    expected_area: f64,
    expected_volume: f64,
) -> Result<()> {
    let source = ParsedStepSource::parse(original_bytes)?.resolve(StepCoordinateSpace::Millimetres);
    let revised =
        ParsedStepSource::parse(repaired_bytes)?.resolve(StepCoordinateSpace::Millimetres);
    let original = source.import_solid(0, solid_id)?;
    let healed = revised.import_solid(0, solid_id)?;
    // All imported source topology IDs and multiplicities survive, not merely
    // the total count or the newly repaired edge IDs.
    let source_ids = |p: &monstertruck_io::step::load::StepTopologyProvenance| {
        (
            p.vertices.iter().map(|x| x.source_id).collect::<Vec<_>>(),
            p.edges.iter().map(|x| x.source_id).collect::<Vec<_>>(),
            p.faces.iter().map(|x| x.source).collect::<Vec<_>>(),
        )
    };
    assert_eq!(
        source_ids(&original.provenance),
        source_ids(&healed.provenance)
    );
    assert_eq!(healed.provenance.faces.len(), face_count);
    assert!(
        healed
            .shell_reports
            .iter()
            .all(|report| report.total_lost() == 0)
    );
    let [original_shell] = original.solid.boundaries.as_slice() else {
        anyhow::bail!("original shell count changed")
    };
    let [healed_shell] = healed.solid.boundaries.as_slice() else {
        anyhow::bail!("healed shell count changed")
    };
    let options = TessellationOptions {
        tolerance: 0.000_1,
        ..Default::default()
    };
    let tessellate = |shell: &StepCompressedTrimmedShell| {
        trimmed_cshell_triangulation_with(shell, options, |surface: &Surface, point, hint| {
            surface
                .search_parameter(point, hint, options.search_trials)
                .or_else(|| surface.search_parameter(point, None, options.search_trials))
        })
    };
    // The authored geometry is not silently healed by strict tessellation.
    let original_mesh = tessellate(original_shell);
    assert!(stitch_compressed_shell(&original_mesh, KERNEL_EPSILON).is_err());
    drop(original_mesh);
    let healed_mesh = tessellate(healed_shell);
    assert_eq!(healed_mesh.faces.len(), face_count);
    let mut area = 0.0;
    for face in &healed_mesh.faces {
        let mesh = face
            .surface
            .as_ref()
            .context("missing repaired-source face mesh")?;
        let mut count = 0;
        for tri in mesh.faces().triangle_iter() {
            let [a, b, c] = tri.map(|v| mesh.positions()[v.pos]);
            let triangle_area = 0.5 * (b - a).cross(c - a).magnitude();
            ensure!(
                triangle_area.is_finite() && triangle_area > 0.0,
                "degenerate triangle in repaired source"
            );
            area += triangle_area;
            count += 1;
        }
        assert!(count > 0);
    }
    let stitched = stitch_compressed_shell(&healed_mesh, KERNEL_EPSILON)?;
    assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
    assert!((stitched.volume() - expected_volume).abs() < 0.02);
    assert!((area - expected_area).abs() < 0.1);
    Ok(())
}

#[test]
fn healed_radial_slot_closes_at_the_original_refusal_tolerance() -> Result<()> {
    let source = include_bytes!("../../validation/fixtures/production_radial_slot.step");
    let requests = [(93_481, 125_603, 58_899), (120_654, 75_450, 36_791)].map(
        |(edge_id, plane_face_id, cone_face_id)| FullSourceHyperbolaRepair {
            data_section: 0,
            solid_id: 15_385,
            edge_id,
            plane_face_id,
            cone_face_id,
            endpoint_tolerance_mm: 1e-8,
            target_gap_mm: 1e-9,
            max_source_displacement_mm: 0.000_3,
        },
    );
    let repaired = heal_step_document(source, &requests)?;
    assert_repaired_shell(source, repaired.step.as_bytes(), 15_385, 66, 76.838, 7.603)
}

#[test]
fn healed_mixed_treatment_closes_at_the_original_refusal_tolerance() -> Result<()> {
    let source = include_bytes!("../../validation/fixtures/native_mixed_treatment_4a6356.step");
    let requests = [1049, 1063].map(|edge_id| FullSourceCylinderRepair {
        data_section: 0,
        solid_id: 171,
        edge_id,
        endpoint_tolerance_mm: 1e-8,
        target_gap_mm: 1e-9,
        max_source_displacement_mm: 0.000_4,
        leader_tolerance_mm: 2e-10,
        max_leader_segments: 8192,
    });
    let repaired = heal_cylinder_step_document(source, &requests)?;
    assert_repaired_shell(source, repaired.step.as_bytes(), 171, 46, 56.985, 7.368)
}
