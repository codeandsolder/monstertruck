//! Complete periodic carriers must have closed mesh topology without proximity welding.

use anyhow::Context;
use monstertruck_geometry::prelude::*;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::{Curve, Surface};
use monstertruck_topology::{
    compress::{CompressedFace, CompressedShell},
    shell::ShellCondition,
};
use std::f64::consts::PI;

#[test]
fn periodic_carriers_are_closed_in_every_primitive_mode() -> anyhow::Result<()> {
    let surfaces = [
        (
            Surface::Sphere(Processor::new(Sphere::new(Point3::origin(), 1.0))),
            4.0 * PI / 3.0,
        ),
        (
            Surface::Torus(Processor::new(Torus::new_unchecked(
                Point3::origin(),
                3.0,
                1.0,
            ))),
            6.0 * PI * PI,
        ),
    ];
    for (surface, expected_volume) in surfaces {
        let shell: CompressedShell<Point3, Curve, Surface> = CompressedShell {
            vertices: vec![],
            edges: vec![],
            faces: vec![CompressedFace {
                boundaries: vec![],
                orientation: true,
                surface,
            }],
            vertex_stable_ids: None,
            edge_stable_ids: None,
            face_stable_ids: None,
        };
        let trimmed = shell.with_exact_face_trims();
        for tolerance in [0.1, 0.01] {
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
                let meshes = [
                    cshell_triangulation_with(&shell, options),
                    trimmed_cshell_triangulation_with(&trimmed, options, |surface, point, hint| {
                        surface.search_parameter(point, hint, options.search_trials)
                    }),
                ];
                for mesh in meshes {
                    let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)
                        .with_context(|| format!("{mode:?}, tolerance={tolerance}"))?;
                    assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
                    let relative_error = (stitched.volume().abs() / expected_volume - 1.0).abs();
                    assert!(
                        relative_error <= tolerance * 3.0,
                        "{mode:?}: relative volume error {relative_error}"
                    );
                    if mode == TessellationPrimitiveMode::AllQuads {
                        assert!(
                            mesh.faces
                                .iter()
                                .filter_map(|face| face.surface.as_ref())
                                .all(|mesh| mesh.tri_faces().is_empty())
                        );
                    }
                }
            }
        }
    }
    Ok(())
}
