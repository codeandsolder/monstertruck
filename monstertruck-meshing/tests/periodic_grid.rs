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
            false,
        ),
        (
            Surface::Torus(Processor::new(Torus::new_unchecked(
                Point3::origin(),
                3.0,
                1.0,
            ))),
            6.0 * PI * PI,
            true,
        ),
    ];
    for (surface, expected_volume, toroidal) in surfaces {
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
                    // Probe actual triangle interiors, not merely on-carrier vertices.
                    for tri in stitched.faces().triangle_iter() {
                        let [a, b, c] = tri.map(|v| stitched.positions()[v.pos]);
                        for i in 0..=4 {
                            for j in 0..=4 - i {
                                let point = a
                                    + (b - a) * (f64::from(i) / 4.0)
                                    + (c - a) * (f64::from(j) / 4.0);
                                let rho = point.x.hypot(point.y);
                                let distance = if toroidal {
                                    ((rho - 3.0).hypot(point.z) - 1.0).abs()
                                } else {
                                    (rho.hypot(point.z) - 1.0).abs()
                                };
                                assert!(
                                    distance <= tolerance + 1.0e-12,
                                    "{mode:?}, torus={toroidal}, tolerance={tolerance}: filled facet deviation {distance}"
                                );
                            }
                        }
                    }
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

#[test]
fn affine_sphere_uses_world_space_tolerance() -> anyhow::Result<()> {
    // An anisotropically scaled, sheared and translated sphere cannot be
    // certified using an unchanged spherical radius in world coordinates.
    let embedding = Matrix4::from_cols(
        Vector4::new(2.0, 0.3, 0.0, 0.0),
        Vector4::new(0.7, 0.8, 0.0, 0.0),
        Vector4::new(0.1, 0.2, 0.4, 0.0),
        Vector4::new(3.0, -4.0, 1.0, 1.0),
    );
    let inverse = embedding.invert().context("singular test embedding")?;
    let sphere = Processor::new(Sphere::new(Point3::origin(), 1.0)).transformed(embedding);
    let shell: CompressedShell<Point3, Curve, Surface> = CompressedShell {
        vertices: vec![],
        edges: vec![],
        faces: vec![CompressedFace {
            boundaries: vec![],
            orientation: true,
            surface: Surface::Sphere(sphere),
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };
    for tolerance in [0.05, 0.01] {
        let options = TessellationOptions {
            tolerance,
            ..Default::default()
        };
        let mesh = cshell_triangulation_with(&shell, options);
        let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)?;
        assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
        for triangle in stitched.faces().triangle_iter() {
            let [a, b, c] = triangle.map(|v| stitched.positions()[v.pos]);
            for i in 0..=4 {
                for j in 0..=4 - i {
                    let point = a + (b - a) * (f64::from(i) / 4.0) + (c - a) * (f64::from(j) / 4.0);
                    let local = inverse.transform_point(point).to_vec();
                    let on_surface = embedding.transform_point(Point3::from_vec(local.normalize()));
                    // This is a concrete witness on the transformed sphere,
                    // not a call to the production residual bound.
                    let error = point.distance(on_surface);
                    assert!(
                        error <= tolerance + 1.0e-12,
                        "world error {error}, tolerance {tolerance}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn rational_cylinder_patch_meets_physical_deflection() -> anyhow::Result<()> {
    // Exact rational quarter cylinder with a nonuniform axial weight:
    // this is not an elementary surface enum variant or a sampled fit.
    let weight = 0.5_f64.sqrt();
    let controls = [
        Vector4::new(2.0, 0.0, 0.0, 1.0),
        Vector4::new(2.0 * weight, 2.0 * weight, 0.0, weight),
        Vector4::new(0.0, 2.0, 0.0, 1.0),
    ]
    .into_iter()
    .map(|point| vec![point, (point + Vector4::new(0.0, 0.0, point.w, 0.0)) * 3.0])
    .collect();
    let surface = NurbsSurface::new(BsplineSurface::new_unchecked(
        (KnotVector::bezier_knot(2), KnotVector::bezier_knot(1)),
        controls,
    ));
    let shell: CompressedShell<Point3, Curve, Surface> = CompressedShell {
        vertices: vec![],
        edges: vec![],
        faces: vec![CompressedFace {
            boundaries: vec![],
            orientation: true,
            surface: Surface::NurbsSurface(surface),
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };
    for tolerance in [0.01, 0.001] {
        let options = TessellationOptions {
            tolerance,
            ..Default::default()
        };
        let meshed = cshell_triangulation_with(&shell, options);
        let mesh = meshed.faces[0]
            .surface
            .as_ref()
            .context("missing cylinder patch")?;
        assert!(!mesh.faces().is_empty());
        for tri in mesh.faces().triangle_iter() {
            let [a, b, c] = tri.map(|v| mesh.positions()[v.pos]);
            for i in 0..=4 {
                for j in 0..=4 - i {
                    let point = a + (b - a) * (f64::from(i) / 4.0) + (c - a) * (f64::from(j) / 4.0);
                    assert!((point.x.hypot(point.y) - 2.0).abs() <= tolerance + 1.0e-12);
                }
            }
        }
        let area: f64 = mesh
            .faces()
            .triangle_iter()
            .map(|tri| {
                let [a, b, c] = tri.map(|v| mesh.positions()[v.pos]);
                0.5 * (b - a).cross(c - a).magnitude()
            })
            .sum();
        assert!((area - PI).abs() < 0.02);
    }
    Ok(())
}
