//! Coarse chord tolerances must not erase a valid boundary loop.

use monstertruck_geometry::prelude::*;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::{Curve, Curve2D, Surface, builder};
use monstertruck_topology::{Edge, Face, Solid, Vertex, shell::ShellCondition};

fn lens_prism() -> Solid<Point3, Curve, Surface> {
    let left = Point3::new(0.0, 0.0, 0.0);
    let right = Point3::new(1.0, 0.0, 0.0);
    let vertices = Vertex::from_points([left, right]);
    let arc = |from, control, to| {
        Curve::BsplineCurve(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(2),
            vec![from, control, to],
        ))
    };
    let wire = [
        Edge::new_unchecked(
            &vertices[0],
            &vertices[1],
            arc(left, Point3::new(0.5, -0.02, 0.0), right),
        ),
        Edge::new_unchecked(
            &vertices[1],
            &vertices[0],
            arc(right, Point3::new(0.5, 0.02, 0.0), left),
        ),
    ]
    .into_iter()
    .collect();
    let face = Face::new_unchecked(vec![wire], Surface::Plane(Plane::xy()));
    builder::extrude(&face, Vector3::unit_z())
}

#[test]
fn coarse_mesh_retains_lens_and_shared_edges() {
    let solid = lens_prism();
    let shell = &solid.boundaries()[0];
    let compressed = shell.compress();
    let no_authored_trims =
        compressed.with_face_trims(|_, _| None::<ParameterCurve<Curve2D, Box<Surface>>>);
    let exact_trims = compressed.with_exact_face_trims();
    for tolerance in [0.1, 0.01, 0.001] {
        let meshes = [
            ("live", shell.triangulation(tolerance).compress()),
            ("compressed", compressed.triangulation(tolerance)),
            ("untrimmed", no_authored_trims.triangulation(tolerance)),
            ("exact-trim", exact_trims.triangulation(tolerance)),
        ];
        for (representation, mesh) in meshes {
            assert_eq!(mesh.faces.len(), compressed.faces.len());
            for (index, face) in mesh.faces.iter().enumerate() {
                assert!(
                    face.surface
                        .as_ref()
                        .is_some_and(|mesh| !mesh.faces().is_empty()),
                    "{representation} tol={tolerance} face {index}"
                );
            }
            let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON).unwrap_or_else(|error| {
                panic!(
                    "{representation} tol={tolerance}: {error:?}; source samples: {:?}; mesh: {:?}",
                    mesh.edges
                        .iter()
                        .map(|edge| &edge.curve)
                        .collect::<Vec<_>>(),
                    mesh.faces
                        .iter()
                        .map(|face| (
                            &face.boundaries,
                            face.surface
                                .as_ref()
                                .map(|p| (p.positions(), p.tri_faces()))
                        ))
                        .collect::<Vec<_>>()
                );
            });
            assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
        }
    }
}

fn triangular_prism() -> Solid<Point3, Curve, Surface> {
    let points = [
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let vertices = Vertex::from_points(points);
    let wire = (0..points.len())
        .map(|index| {
            let next = (index + 1) % points.len();
            Edge::new_unchecked(
                &vertices[index],
                &vertices[next],
                Curve::Line(Line(points[index], points[next])),
            )
        })
        .collect();
    let face = Face::new_unchecked(vec![wire], Surface::Plane(Plane::xy()));
    builder::extrude(&face, Vector3::unit_z())
}

#[test]
fn primitive_modes_preserve_a_closed_triangular_prism() {
    let solid = triangular_prism();
    let shell = &solid.boundaries()[0];
    let compressed = shell.compress();
    let trimmed = compressed.with_exact_face_trims();
    for mode in [
        TessellationPrimitiveMode::Triangles,
        TessellationPrimitiveMode::PreferQuads,
        TessellationPrimitiveMode::AllQuads,
        TessellationPrimitiveMode::IsoQuads,
    ] {
        let options = TessellationOptions {
            tolerance: 0.01,
            primitive: TessellationPrimitiveOptions {
                mode,
                ..Default::default()
            },
            ..Default::default()
        };
        let meshes = [
            ("live", triangulation_with(shell, options).compress()),
            (
                "compressed",
                cshell_triangulation_with(&compressed, options),
            ),
            (
                "trimmed",
                trimmed_cshell_triangulation_with(&trimmed, options, |surface, point, hint| {
                    surface
                        .search_parameter(point, hint, options.search_trials)
                        .or_else(|| surface.search_parameter(point, None, options.search_trials))
                }),
            ),
        ];
        for (representation, mesh) in meshes {
            let stitched = stitch_compressed_shell(&mesh, KERNEL_EPSILON)
                .unwrap_or_else(|error| panic!("{representation} {mode:?}: {error}"));
            assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
            assert!(
                (stitched.volume().abs() - 0.5).abs() <= KERNEL_EPSILON,
                "{representation} {mode:?}"
            );
            if mode == TessellationPrimitiveMode::AllQuads {
                assert!(
                    mesh.faces
                        .iter()
                        .filter_map(|face| face.surface.as_ref())
                        .all(|mesh| mesh.tri_faces().is_empty())
                );
            }
            if mode == TessellationPrimitiveMode::IsoQuads {
                assert!(
                    stitched.quad_faces().len() > 5,
                    "iso-grid interior should retain quads"
                );
            }
        }
    }
}
