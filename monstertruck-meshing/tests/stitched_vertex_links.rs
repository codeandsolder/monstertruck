//! Strict stitching must preserve manifold vertex links, independently of
//! the number and type of incident polygons.
#![cfg(feature = "tessellation")]
use monstertruck_mesh::{Faces, Point3, PolygonMesh, StandardAttributes};
use monstertruck_meshing::tessellation::{
    MeshStitchError, TriangulatedCompressedShell, stitch_compressed_shell,
};
use monstertruck_topology::compress::{CompressedFace, CompressedShell};

fn closed_chart(
    positions: Vec<Point3>,
    faces: Faces,
) -> anyhow::Result<TriangulatedCompressedShell> {
    Ok(CompressedShell {
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: vec![CompressedFace {
            boundaries: Vec::new(),
            orientation: true,
            surface: Some(PolygonMesh::new(
                StandardAttributes {
                    positions,
                    ..Default::default()
                },
                faces,
            )?),
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    })
}

#[test]
fn closed_high_valence_vertex_links_are_accepted() -> anyhow::Result<()> {
    const SIDES: u32 = 257;
    let mut positions = vec![Point3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, -1.0)];
    positions.extend((0..SIDES).map(|i| {
        let angle = std::f64::consts::TAU * f64::from(i) / f64::from(SIDES);
        Point3::new(angle.cos(), angle.sin(), 0.0)
    }));
    let sides = usize::try_from(SIDES)?;
    let faces = (0..sides)
        .flat_map(|i| {
            let a = 2 + i;
            let b = 2 + (i + 1) % sides;
            [[0, a, b], [1, b, a]]
        })
        .collect();
    let shell = closed_chart(positions, faces)?;
    let stitched = stitch_compressed_shell(&shell, 1e-9)?;
    assert_eq!(stitched.positions().len(), sides + 2);
    assert_eq!(stitched.faces().len(), sides * 2);
    Ok(())
}

#[test]
fn two_closed_cycles_touching_at_one_vertex_are_not_manifold() -> anyhow::Result<()> {
    // Two tetrahedral surfaces meeting at their common origin. Every edge
    // is incident to two opposite uses, but the origin has two disjoint links.
    let positions = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(0.0, 0.0, -1.0),
    ];
    let faces = [
        [0, 2, 1],
        [0, 1, 3],
        [0, 3, 2],
        [1, 2, 3],
        [0, 4, 5],
        [0, 6, 4],
        [0, 5, 6],
        [4, 6, 5],
    ]
    .into_iter()
    .collect();
    let shell = closed_chart(positions, faces)?;
    assert_eq!(
        stitch_compressed_shell(&shell, 1e-9),
        Err(MeshStitchError::InvalidShell)
    );
    Ok(())
}

#[test]
fn shared_source_vertices_cannot_create_a_duplicate_interior_diagonal() -> anyhow::Result<()> {
    use monstertruck_mesh::PolylineCurve;
    use monstertruck_topology::compress::{CompressedEdge, CompressedEdgeIndex};
    let vertices = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let edges = (0..4)
        .map(|a| {
            let b = (a + 1) % 4;
            CompressedEdge {
                vertices: (a, b),
                curve: PolylineCurve(vec![vertices[a], vertices[b]]),
            }
        })
        .collect();
    let face = |orientation| -> anyhow::Result<_> {
        Ok(CompressedFace {
            boundaries: vec![
                (0..4)
                    .map(|index| CompressedEdgeIndex {
                        index,
                        orientation: true,
                    })
                    .collect(),
            ],
            orientation,
            surface: Some(PolygonMesh::new(
                StandardAttributes {
                    positions: vertices.clone(),
                    ..Default::default()
                },
                Faces::from_iter([[0, 1, 2], [0, 2, 3]]),
            )?),
        })
    };
    // Opposite faces consume every native edge exactly once in each direction,
    // but their independently triangulated interiors share the same diagonal.
    let shell = CompressedShell {
        vertices: vertices.clone(),
        edges,
        faces: vec![face(true)?, face(false)?],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };
    assert_eq!(
        stitch_compressed_shell(&shell, 1e-9),
        Err(MeshStitchError::InvalidShell)
    );
    Ok(())
}

#[test]
fn balanced_duplicate_private_edges_are_not_manifold() -> anyhow::Result<()> {
    let positions = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let faces = Faces::from_iter([[0, 1, 2], [0, 2, 1], [0, 1, 2], [0, 2, 1]]);
    let shell = closed_chart(positions, faces)?;
    assert_eq!(
        stitch_compressed_shell(&shell, 1e-9),
        Err(MeshStitchError::BoundaryMismatch(0))
    );
    Ok(())
}
