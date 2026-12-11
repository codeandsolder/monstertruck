//! An explicitly trimmed periodic carrier must retain its interior geometry.

use anyhow::Context;
use monstertruck_io::step::load::{ParsedStepSource, StepCoordinateSpace};
use monstertruck_meshing::prelude::*;
use monstertruck_topology::shell::ShellCondition;

#[test]
fn explicit_torus_seams_preserve_a_closed_nonplanar_mesh() -> anyhow::Result<()> {
    let source = include_bytes!("../../step-redox/validation/fixtures/native_torus.step");
    let document = ParsedStepSource::parse(source)?.resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 15)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing torus shell")?;
    let expected_volume = 2.0 * std::f64::consts::PI.powi(2) * 1.2 * 0.09_f64.powi(2);
    for tolerance in [0.1, 0.01, 0.001] {
        for mode in [
            TessellationPrimitiveMode::Triangles,
            TessellationPrimitiveMode::PreferQuads,
            TessellationPrimitiveMode::AllQuads,
            TessellationPrimitiveMode::IsoQuads,
        ] {
            let options = TessellationOptions {
                tolerance,
                primitive: TessellationPrimitiveOptions {
                    mode,
                    ..Default::default()
                },
                ..Default::default()
            };
            let mesh = trimmed_cshell_triangulation_with(shell, options, |surface, point, hint| {
                surface
                    .search_parameter(point, hint, options.search_trials)
                    .or_else(|| surface.search_parameter(point, None, options.search_trials))
            });
            let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)
                .with_context(|| format!("{mode:?}, tolerance={tolerance}"))?;
            assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
            let volume = stitched.volume().abs();
            assert!(
                volume > 0.0 && volume.is_finite(),
                "{mode:?}, tolerance={tolerance}"
            );
            if tolerance <= 0.001 {
                assert!(
                    (volume / expected_volume - 1.0).abs() <= 0.1,
                    "volume {volume}"
                );
            }
            // The minor-circle seam at x>0 and outer major circle do not
            // contain any off-equator sample on the opposite half of the torus.
            // That geometry must be generated from the carrier itself.
            assert!(
                stitched
                    .positions()
                    .iter()
                    .any(|point| { point.x < -0.5 && point.z.abs() > 0.01 }),
                "interior carrier samples missing: {mode:?}, tolerance={tolerance}"
            );
        }
    }
    Ok(())
}
