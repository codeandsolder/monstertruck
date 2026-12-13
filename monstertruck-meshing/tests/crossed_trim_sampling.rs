//! An error bound on individual chords must not change trim connectivity.

use monstertruck_geometry::prelude::*;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::{Curve, Curve2D, Surface, builder};
use monstertruck_topology::{Edge, Face, Solid, Vertex, Wire, shell::ShellCondition};

fn boundary(points: &[Point3], bulge: Option<Point3>) -> Wire<Point3, Curve> {
    let vertices = Vertex::from_points(points);
    (0..points.len())
        .map(|index| {
            let next = (index + 1) % points.len();
            let from = points[index];
            let to = points[next];
            let curve = if index == 1
                && let Some(control) = bulge
            {
                Curve::BsplineCurve(BsplineCurve::new_unchecked(
                    KnotVector::bezier_knot(2),
                    vec![from, control, to],
                ))
            } else {
                Curve::Line(Line(from, to))
            };
            Edge::new_unchecked(&vertices[index], &vertices[next], curve)
        })
        .collect()
}

fn pierced_prism(hole_min: f64) -> Solid<Point3, Curve, Surface> {
    let outer = boundary(
        &[
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        Some(Point3::new(1.16, 0.5, 0.0)),
    );
    let hole = boundary(
        &[
            Point3::new(hole_min, 0.4, 0.0),
            Point3::new(hole_min, 0.6, 0.0),
            Point3::new(1.04, 0.6, 0.0),
            Point3::new(1.04, 0.4, 0.0),
        ],
        None,
    );
    let face = Face::new_unchecked(vec![outer, hole], Surface::Plane(Plane::xy()));
    builder::extrude(&face, Vector3::unit_z())
}

#[test]
fn coarse_chords_preserve_the_hole_and_shared_edge_chains() -> anyhow::Result<()> {
    for hole_min in [0.98, 1.02] {
        let solid = pierced_prism(hole_min);
        let shell = &solid.boundaries()[0];
        let compressed = shell.compress();
        let untrimmed =
            compressed.with_face_trims(|_, _| None::<ParameterCurve<Curve2D, Box<Surface>>>);
        let trimmed = compressed.with_exact_face_trims();
        for mode in [
            TessellationPrimitiveMode::Triangles,
            TessellationPrimitiveMode::PreferQuads,
            TessellationPrimitiveMode::AllQuads,
            TessellationPrimitiveMode::IsoQuads,
        ] {
            let options = TessellationOptions {
                tolerance: 0.1,
                primitive: TessellationPrimitiveOptions {
                    mode,
                    ..Default::default()
                },
                ..Default::default()
            };
            let search = |surface: &Surface, point, hint| {
                surface
                    .search_parameter(point, hint, options.search_trials)
                    .or_else(|| surface.search_parameter(point, None, options.search_trials))
            };
            for mesh in [
                triangulation_with(shell, options).compress(),
                cshell_triangulation_with(&compressed, options),
                trimmed_cshell_triangulation_with(&untrimmed, options, search),
                trimmed_cshell_triangulation_with(&trimmed, options, search),
            ] {
                let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)?;
                assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
                let expected = f64::mul_add(1.04 - hole_min, -0.2, 1.0 + 0.16 / 3.0);
                assert!((stitched.volume().abs() - expected).abs() <= 0.02);
            }
        }
    }
    Ok(())
}

#[test]
fn irreconcilable_trim_does_not_replace_shared_samples_with_failed_refinement() {
    // The entire hole is outside the actual curved exterior, even at
    // infinite sampling resolution. More samples cannot make it a hole.
    let outer = boundary(
        &[
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        Some(Point3::new(1.16, 0.5, 0.0)),
    );
    let hole = boundary(
        &[
            Point3::new(1.12, 0.4, 0.0),
            Point3::new(1.12, 0.6, 0.0),
            Point3::new(1.14, 0.6, 0.0),
            Point3::new(1.14, 0.4, 0.0),
        ],
        None,
    );
    let shell: monstertruck_topology::Shell<_, _, _> = vec![Face::new_unchecked(
        vec![outer, hole],
        Surface::Plane(Plane::xy()),
    )]
    .into_iter()
    .collect();
    let options = TessellationOptions {
        tolerance: 0.1,
        ..Default::default()
    };
    let source = shell.compress();
    let meshed = cshell_triangulation_with(&source, options);
    for (original, sampled) in source.edges.iter().zip(&meshed.edges) {
        let expected = PolylineCurve::from_curve(
            &original.curve,
            original.curve.range_tuple(),
            options.tolerance,
        );
        assert_eq!(
            sampled.curve, expected,
            "unsuccessful refinement changed the shared edge"
        );
    }
}
