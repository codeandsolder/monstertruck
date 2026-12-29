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

#[test]
fn spherical_relief_patches_preserve_native_chains_and_curved_area() -> anyhow::Result<()> {
    let source =
        include_bytes!("../../step-redox/validation/fixtures/synthetic_major_cap_relief.step");
    let document = ParsedStepSource::parse(source)?.resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 15)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing relief shell")?;
    for (source_face, tolerances) in [
        (1256, &[0.1, 0.01, 0.001][..]),
        (1304, &[0.1, 0.01, 0.001][..]),
        (1310, &[0.001, 0.0001][..]),
    ] {
        let face_index = imported
            .provenance
            .faces
            .iter()
            .position(|face| face.source.face_surface_id == Some(source_face))
            .context("missing spherical patch")?;
        for &tolerance in tolerances {
            let options = TessellationOptions {
                tolerance,
                ..Default::default()
            };
            let mut mesh =
                trimmed_cshell_triangulation_with(shell, options, |surface, point, hint| {
                    surface
                        .search_parameter(point, hint, options.search_trials)
                        .or_else(|| surface.search_parameter(point, None, options.search_trials))
                });
            // Keep the original shared edge table; only select the patch.
            mesh.faces = vec![mesh.faces.remove(face_index)];
            let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON).with_context(|| {
                format!("spherical patch #{source_face} at tolerance {tolerance}")
            })?;
            assert_eq!(stitched.shell_condition(), ShellCondition::Oriented);
            let area: f64 = stitched
                .faces()
                .triangle_iter()
                .map(|tri| {
                    let [a, b, c] = tri.map(|v| stitched.positions()[v.pos]);
                    0.5 * (b - a).cross(&(c - a)).norm()
                })
                .sum();
            assert!(area.is_finite() && area > 0.0);
            if matches!(source_face, 1256 | 1304) {
                // Distinct halves of an authored major cap, radius 0.125 mm,
                // height 0.2 mm. Their shared 3-D meridians do not move.
                // Its native wire encloses the parameter pole. A seam
                // chord that replaces the material patch misses this area.
                let expected = std::f64::consts::PI * 0.125 * 0.2;
                let relative_error = (area / expected - 1.0).abs();
                let bound = if tolerance >= 0.1 {
                    0.65
                } else if tolerance >= 0.01 {
                    0.25
                } else {
                    0.05
                };
                assert!(
                    relative_error <= bound,
                    "patch #{source_face} at {tolerance}: area={area}, expected={expected}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn round_treatment_preserves_closed_shell_through_quad_conversion() -> anyhow::Result<()> {
    let source =
        include_bytes!("../../step-redox/validation/fixtures/synthetic_spherical_rounds.step");
    let document = ParsedStepSource::parse(source)?.resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 15)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing round-treatment shell")?;
    for tolerance in [0.1, 0.001, 0.0001] {
        let mut volume = None;
        for mode in [
            TessellationPrimitiveMode::Triangles,
            TessellationPrimitiveMode::PreferQuads,
            TessellationPrimitiveMode::AllQuads,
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
            let actual = stitched.volume().abs();
            assert!(actual.is_finite() && actual > 0.0);
            let expected = *volume.get_or_insert(actual);
            assert!(
                (actual - expected).abs() <= 1.0e-9,
                "{mode:?} at {tolerance}: changed triangle approximation volume from {expected} to {actual}"
            );
        }
    }
    Ok(())
}

#[test]
fn fitted_cylinder_wire_closes_once_at_its_native_vertex() -> anyhow::Result<()> {
    // The two fitted edges meeting at the lid's step have a small
    // endpoint residual. Their common topological vertex is not an
    // extra segment of the winding wire.
    let source = include_bytes!("../../resources/step/abc-0008.step");
    let document = ParsedStepSource::parse(source)?.resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 88)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing lid shell")?;
    let face_index = imported
        .provenance
        .faces
        .iter()
        .position(|face| face.source.face_surface_id == Some(77))
        .context("missing winding cylinder")?;
    for tolerance in [0.1, 0.01] {
        let options = TessellationOptions {
            tolerance,
            ..Default::default()
        };
        let mut mesh = trimmed_cshell_triangulation_with(shell, options, |surface, point, hint| {
            surface
                .search_parameter(point, hint, options.search_trials)
                .or_else(|| surface.search_parameter(point, None, options.search_trials))
        });
        mesh.faces = vec![mesh.faces.remove(face_index)];
        let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)
            .with_context(|| format!("winding cylinder at tolerance {tolerance}"))?;
        assert_eq!(stitched.shell_condition(), ShellCondition::Oriented);
        assert_eq!(stitched.extract_boundaries().len(), 2);
    }
    Ok(())
}

#[test]
fn reversed_toroidal_faces_select_the_native_material_band() -> anyhow::Result<()> {
    let source = include_bytes!("../../resources/step/abc-0000.step");
    let document = ParsedStepSource::parse(source)?.resolve(StepCoordinateSpace::Millimetres);
    for (body, source_face) in [(125, 92), (129, 86), (133, 112)] {
        let imported = document.import_solid(0, body)?;
        let shell = imported
            .solid
            .boundaries
            .first()
            .context("missing toroidal-band shell")?;
        let face_index = imported
            .provenance
            .faces
            .iter()
            .position(|face| face.source.face_surface_id == Some(source_face))
            .context("missing toroidal band")?;
        let options = TessellationOptions {
            tolerance: 0.1,
            ..Default::default()
        };
        let mut mesh = trimmed_cshell_triangulation_with(shell, options, |surface, point, hint| {
            surface
                .search_parameter(point, hint, options.search_trials)
                .or_else(|| surface.search_parameter(point, None, options.search_trials))
        });
        mesh.faces = vec![mesh.faces.remove(face_index)];
        let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)
            .with_context(|| format!("toroidal band #{source_face}"))?;
        assert_eq!(stitched.shell_condition(), ShellCondition::Oriented);
        assert_eq!(stitched.extract_boundaries().len(), 2);
    }
    Ok(())
}

#[test]
fn stepped_cylinder_winding_cut_preserves_axial_native_edge() -> anyhow::Result<()> {
    let source = include_bytes!("../../resources/step/abc-0035.step");
    let document = ParsedStepSource::parse(source)?.resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 271)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing stepped cylinder shell")?;
    let face_index = imported
        .provenance
        .faces
        .iter()
        .position(|face| face.source.face_surface_id == Some(268))
        .context("missing stepped cylindrical band")?;
    let options = TessellationOptions {
        tolerance: 0.1,
        ..Default::default()
    };
    let mut mesh = trimmed_cshell_triangulation_with(shell, options, |surface, point, hint| {
        surface
            .search_parameter(point, hint, options.search_trials)
            .or_else(|| surface.search_parameter(point, None, options.search_trials))
    });
    mesh.faces = vec![mesh.faces.remove(face_index)];
    let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)
        .context("stepped winding band must preserve both authored chains")?;
    assert_eq!(stitched.shell_condition(), ShellCondition::Oriented);
    assert_eq!(stitched.extract_boundaries().len(), 2);
    Ok(())
}

#[test]
fn radial_slot_half_cone_preserves_authored_rim_and_closes_shell() -> anyhow::Result<()> {
    let source =
        include_bytes!("../../step-redox/validation/fixtures/synthetic_remote_half_cones.step");
    let document = ParsedStepSource::parse(source)?.resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 15)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing radial-slot shell")?;
    // Circular barrel plus its two cones; independent of the import/mesh.
    let cone_factor = 0.35_f64.powi(2).mul_add(0.21, 0.5_f64.powi(2) * 0.3) / 3.0;
    let expected_volume = std::f64::consts::PI * 0.5_f64.powi(2).mul_add(9.5, cone_factor);
    // Both authored half-cones have an apex outside the nominal generator
    // interval and a negative-X rim. Test actual facet geometry, not merely
    // whether the seam and apex positions happen to stitch.
    let caps = [(3088, 0.5_f64, 0.3_f64), (3123, 0.35_f64, 0.21_f64)]
        .into_iter()
        .map(|(source_face, radius, height)| {
            let index = imported
                .provenance
                .faces
                .iter()
                .position(|face| face.source.face_surface_id == Some(source_face))
                .context("missing half-conical cap")?;
            Ok((source_face, index, radius, height))
        })
        .collect::<anyhow::Result<Vec<_>>>()?;
    for tolerance in [0.1, 0.01, 0.001] {
        for mode in [
            TessellationPrimitiveMode::Triangles,
            TessellationPrimitiveMode::PreferQuads,
            TessellationPrimitiveMode::AllQuads,
            TessellationPrimitiveMode::IsoQuads,
        ] {
            for robust in [false, true] {
                let options = TessellationOptions {
                    tolerance,
                    primitive: TessellationPrimitiveOptions {
                        mode,
                        ..Default::default()
                    },
                    ..Default::default()
                };
                let mesh =
                    trimmed_cshell_triangulation_with(shell, options, |surface, point, hint| {
                        surface
                            .search_parameter(point, hint, options.search_trials)
                            .or_else(|| {
                                surface.search_parameter(point, None, options.search_trials)
                            })
                            .or_else(|| {
                                if robust {
                                    surface
                                        .search_nearest_parameter(
                                            point,
                                            hint,
                                            options.search_trials,
                                        )
                                        .or_else(|| {
                                            surface.search_nearest_parameter(
                                                point,
                                                None,
                                                options.search_trials,
                                            )
                                        })
                                } else {
                                    None
                                }
                            })
                    });
                let settings = || format!("radial slot at {tolerance}, {mode:?}, robust={robust}");
                let stitched =
                    stitch_compressed_shell(&mesh, KERNEL_EPSILON).with_context(settings)?;
                assert_eq!(
                    stitched.shell_condition(),
                    ShellCondition::Closed,
                    "{}",
                    settings()
                );
                assert!(
                    (stitched.volume().abs() - expected_volume).abs() < 0.8,
                    "{}",
                    settings()
                );
                for &(source_face, index, radius, height) in &caps {
                    let cap = mesh.faces[index]
                        .surface
                        .as_ref()
                        .context("missing cap mesh")?;
                    assert_half_cone_geometry(
                        cap,
                        source_face,
                        radius,
                        height,
                        tolerance,
                        &settings(),
                    );
                }
            }
        }
    }
    Ok(())
}

fn assert_half_cone_geometry(
    cap: &PolygonMesh,
    source_face: u64,
    radius: f64,
    height: f64,
    tolerance: f64,
    settings: &str,
) {
    let area: f64 = cap
        .faces()
        .triangle_iter()
        .map(|tri| {
            let [a, b, c] = tri.map(|v| cap.positions()[v.pos]);
            assert!(
                [a, b, c].into_iter().all(|p| p.x <= KERNEL_EPSILON),
                "opposite half-cone #{source_face}: {settings}"
            );
            0.5 * (b - a).cross(&(c - a)).norm()
        })
        .sum();
    // An inscribed conical fan with the largest allowed chord angle
    // minimizes its lateral area. For a chord of half-angle alpha its
    // area ratio is sinc(alpha) times the facet/cone slant-height ratio.
    let alpha = (1.0 - tolerance / radius).acos();
    let minimum_ratio =
        alpha.sin() / alpha * height.hypot(radius * alpha.cos()) / height.hypot(radius);
    let expected_area = 0.5 * std::f64::consts::PI * radius * radius.hypot(height);
    assert!(
        area >= expected_area.mul_add(minimum_ratio, -KERNEL_EPSILON)
            && area <= expected_area + KERNEL_EPSILON,
        "cap #{source_face} area {area}, expected {expected_area}, minimum ratio {minimum_ratio}: {settings}"
    );
}

#[test]
fn spherical_cap_meets_filled_facet_tolerance_in_every_mode() -> anyhow::Result<()> {
    use monstertruck_meshing::analyzers::TriangleSurfaceIndex;
    let document =
        ParsedStepSource::parse(include_bytes!("fixtures/occt-spherical-cap-seam.step"))?
            .resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 15)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing cap shell")?;
    let face_index = imported
        .provenance
        .faces
        .iter()
        .position(|face| face.source.face_surface_id == Some(17))
        .context("missing spherical cap")?;
    let radius = 0.13;
    for tolerance in [0.01, 0.005, 0.001, 0.0001] {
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
            let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)?;
            assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
            let dome = mesh.faces[face_index]
                .surface
                .as_ref()
                .context("missing cap mesh")?;
            let triangles = || {
                dome.faces()
                    .triangle_iter()
                    .map(|tri| tri.map(|v| dome.positions()[v.pos]))
            };
            let index = TriangleSurfaceIndex::new(triangles()).context("empty cap mesh")?;
            let center = Point3::new(0.0, 0.0, 0.0);
            let minimum = index
                .distance2(center)
                .context("missing nearest facet")?
                .sqrt();
            let maximum = triangles()
                .flatten()
                .map(|point| (point - center).norm())
                .fold(0.0, f64::max);
            let deviation = (radius - minimum).max(maximum - radius);
            assert!(
                deviation <= tolerance + 1.0e-12,
                "{mode:?} at {tolerance}: filled facet deviation {deviation}"
            );
        }
    }
    Ok(())
}

#[test]
fn spherical_cap_recovers_from_mesh_at_requested_deflection() -> anyhow::Result<()> {
    use monstertruck_modeling::{
        Surface,
        mesh_recovery::{AnalyticRecoveryOptions, NativeRecoveryOptions, recover_native_mesh},
    };
    let document =
        ParsedStepSource::parse(include_bytes!("fixtures/occt-spherical-cap-seam.step"))?
            .resolve(StepCoordinateSpace::Millimetres);
    let imported = document.import_solid(0, 15)?;
    let shell = imported
        .solid
        .boundaries
        .first()
        .context("missing cap shell")?;
    for tolerance in [0.001, 0.0001] {
        let options = TessellationOptions {
            tolerance,
            ..Default::default()
        };
        let mesh = trimmed_cshell_triangulation_with(shell, options, |surface, point, hint| {
            surface
                .search_parameter(point, hint, options.search_trials)
                .or_else(|| surface.search_parameter(point, None, options.search_trials))
        });
        let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)?;
        // Recover from the polygon mesh alone, at exactly the tessellator's
        // physical chord budget. No original STEP faces or labels are supplied.
        let recovery = recover_native_mesh(
            &stitched,
            &NativeRecoveryOptions {
                analytic: AnalyticRecoveryOptions {
                    source_chord_budget: Some(tolerance),
                    ..Default::default()
                },
                hybrid: None,
            },
            |_| {},
        )?;
        let native = recovery
            .shell
            .with_context(|| format!("incomplete cap recovery at {tolerance}"))?;
        assert_eq!(native.shell_condition(), ShellCondition::Closed);
        let mut sphere_count = 0;
        let mut plane_count = 0;
        for face in &native {
            match face.surface() {
                Surface::Sphere(_) => sphere_count += 1,
                Surface::Plane(_) => plane_count += 1,
                other => anyhow::bail!("unexpected recovered carrier {other:?}"),
            }
        }
        assert!(sphere_count > 0 && plane_count > 0);
    }
    Ok(())
}
