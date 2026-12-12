//! End-to-end source healing, native STEP re-import, and strict mesh topology.

use super::heal_step_document;
use super::tests::{fixture, request};
use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::{
    ParsedStepSource, StepCoordinateSpace, convert::StepCompressedTrimmedShell,
    step_geometry::Surface,
};
use monstertruck_meshing::prelude::*;
use monstertruck_topology::shell::ShellCondition;

#[test]
fn healed_radial_slot_closes_at_the_original_refusal_tolerance() -> Result<()> {
    let source = ParsedStepSource::parse(fixture())?.resolve(StepCoordinateSpace::Millimetres);
    let repaired = heal_step_document(fixture(), &[request(93_481), request(120_654)])?;
    let revised = ParsedStepSource::parse(repaired.step.as_bytes())?
        .resolve(StepCoordinateSpace::Millimetres);
    let original = source.import_solid(0, 15_385)?;
    let healed = revised.import_solid(0, 15_385)?;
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
    assert_eq!(healed.provenance.faces.len(), 66);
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
    assert_eq!(healed_mesh.faces.len(), 66);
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
    assert!((stitched.volume().abs() - 7.603).abs() < 0.02);
    assert!((area - 76.838).abs() < 0.1);
    Ok(())
}
