//! A spatial lookup must distinguish source identity from proximity, even
//! when all authored samples have the same coordinate along one axis.
#![cfg(feature = "tessellation")]
use monstertruck_mesh::{Faces, Point3, PolygonMesh, PolylineCurve, StandardAttributes};
use monstertruck_meshing::tessellation::{
    MeshStitchError, TriangulatedCompressedShell, stitch_compressed_shell,
};
use monstertruck_topology::compress::{
    CompressedEdge, CompressedEdgeIndex, CompressedFace, CompressedShell,
};

const TOLERANCE: f64 = 1.0e-3;

const fn point(normal_axis: usize, u: f64, v: f64) -> Point3 {
    let mut coordinates = [0.0; 3];
    coordinates[(normal_axis + 1) % 3] = u;
    coordinates[(normal_axis + 2) % 3] = v;
    Point3::new(coordinates[0], coordinates[1], coordinates[2])
}

fn sampled_face<const N: usize>(
    vertices: Vec<Point3>,
    chains: [Vec<Point3>; N],
    positions: Vec<Point3>,
    faces: Faces,
) -> anyhow::Result<TriangulatedCompressedShell> {
    let edges = chains
        .into_iter()
        .enumerate()
        .map(|(i, chain)| CompressedEdge {
            vertices: (i, (i + 1) % N),
            curve: PolylineCurve(chain),
        })
        .collect();
    Ok(CompressedShell {
        vertices,
        edges,
        faces: vec![CompressedFace {
            boundaries: vec![
                (0..N)
                    .map(|index| CompressedEdgeIndex {
                        index,
                        orientation: true,
                    })
                    .collect(),
            ],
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

fn triangle(
    normal_axis: usize,
    first_u: f64,
    third_v: f64,
) -> anyhow::Result<TriangulatedCompressedShell> {
    let vertices = vec![
        point(normal_axis, 0.0, 0.0),
        point(normal_axis, TOLERANCE * 0.5, 0.0),
        point(normal_axis, 0.0, 1.0),
    ];
    let chains = std::array::from_fn::<_, 3, _>(|a| vec![vertices[a], vertices[(a + 1) % 3]]);
    let mut positions = vertices.clone();
    positions[0] = point(normal_axis, first_u, 0.0);
    positions[2] = point(normal_axis, 0.0, third_v);
    sampled_face(vertices, chains, positions, Faces::from_iter([[0, 1, 2]]))
}

#[test]
fn exact_identity_wins_over_nearby_distinct_source_identity() -> anyhow::Result<()> {
    for normal_axis in 0..3 {
        // The first two vertices are closer than the matching tolerance.
        // Exact identities must win; the third has a unique in-budget
        // residual and must snap to its original source position.
        let shell = triangle(normal_axis, 0.0, TOLERANCE.mul_add(0.25, 1.0))?;
        let mesh = stitch_compressed_shell(&shell, TOLERANCE)?;
        assert_eq!(mesh.positions(), shell.vertices);
        assert_eq!(mesh.faces().len(), 1);
    }
    Ok(())
}

#[test]
fn ambiguous_near_identity_refuses_instead_of_welding() -> anyhow::Result<()> {
    for normal_axis in 0..3 {
        let shell = triangle(normal_axis, TOLERANCE * 0.25, 1.0)?;
        assert_eq!(
            stitch_compressed_shell(&shell, TOLERANCE),
            Err(MeshStitchError::UnmatchedBoundary {
                face: 0,
                position: 0
            })
        );
    }
    Ok(())
}

#[test]
fn unique_but_out_of_budget_boundary_refuses() -> anyhow::Result<()> {
    for normal_axis in 0..3 {
        let shell = triangle(normal_axis, 0.0, TOLERANCE.mul_add(1.5, 1.0))?;
        assert_eq!(
            stitch_compressed_shell(&shell, TOLERANCE),
            Err(MeshStitchError::UnmatchedBoundary {
                face: 0,
                position: 2
            })
        );
    }
    Ok(())
}

fn sampled_rectangle(
    normal_axis: usize,
    first_u: f64,
) -> anyhow::Result<TriangulatedCompressedShell> {
    const SIDE: u32 = 24;
    let side = f64::from(SIDE);
    let p = |u, v| point(normal_axis, u, v);
    let vertices = vec![p(0.0, 0.0), p(side, 0.0), p(side, side), p(0.0, side)];
    let bottom = [vertices[0], p(TOLERANCE * 0.5, 0.0)]
        .into_iter()
        .chain((1..=SIDE).map(|i| p(f64::from(i), 0.0)))
        .collect::<Vec<_>>();
    let chains = [
        bottom,
        (0..=SIDE).map(|i| p(side, f64::from(i))).collect(),
        (0..=SIDE).rev().map(|i| p(f64::from(i), side)).collect(),
        (0..=SIDE).rev().map(|i| p(0.0, f64::from(i))).collect(),
    ];
    let mut positions = chains
        .iter()
        .flat_map(|chain| chain[..chain.len() - 1].iter().copied())
        .collect::<Vec<_>>();
    positions[0] = p(first_u, 0.0);
    let count = positions.len();
    positions.push(p(side * 0.5, side * 0.5));
    let faces = (0..count).map(|i| [i, (i + 1) % count, count]).collect();
    sampled_face(vertices, chains, positions, faces)
}

#[test]
fn densely_sampled_boundary_keeps_identity_and_ambiguity_in_every_orientation() -> anyhow::Result<()>
{
    for normal_axis in 0..3 {
        let shell = sampled_rectangle(normal_axis, 0.0)?;
        let mesh = stitch_compressed_shell(&shell, TOLERANCE)?;
        let expected = 4 * 24 + 1;
        assert_eq!(mesh.faces().len(), expected);
        assert_eq!(mesh.positions().len(), expected + 1);
        assert!(
            mesh.positions()
                .contains(&point(normal_axis, TOLERANCE * 0.5, 0.0))
        );
        let ambiguous = sampled_rectangle(normal_axis, TOLERANCE * 0.25)?;
        assert_eq!(
            stitch_compressed_shell(&ambiguous, TOLERANCE),
            Err(MeshStitchError::UnmatchedBoundary {
                face: 0,
                position: 0
            })
        );
    }
    Ok(())
}

#[test]
fn collapsed_source_corner_and_reversed_chart_preserve_oriented_face() -> anyhow::Result<()> {
    let vertices = vec![point(2, 0.0, 0.0), point(2, 1.0, 0.0), point(2, 0.0, 1.0)];
    let chains = std::array::from_fn::<_, 3, _>(|a| vec![vertices[a], vertices[(a + 1) % 3]]);
    // Deliberately scramble the face's local position indices relative to
    // source indices. Two adjacent chart corners represent the same native
    // vertex, but use distinct local positions.
    let positions = vec![vertices[2], vertices[0], vertices[1], vertices[0]];
    let mut shell = sampled_face(
        vertices,
        chains,
        positions,
        Faces::from_iter([[1, 3, 2, 0]]),
    )?;
    for orientation in [true, false] {
        shell.faces[0].orientation = orientation;
        let stitched = monstertruck_meshing::tessellation::stitch_compressed_shell_with_provenance(
            &shell, TOLERANCE,
        )?;
        assert_eq!(stitched.mesh.positions(), shell.vertices);
        assert_eq!(stitched.mesh.tri_faces().len(), 1);
        assert_eq!(stitched.polygon_sources, [0]);
        let expected = if orientation { [0, 1, 2] } else { [2, 1, 0] };
        assert_eq!(stitched.mesh.tri_faces()[0].map(|v| v.pos), expected);
    }
    Ok(())
}

#[test]
fn discarded_degenerate_polygons_do_not_duplicate_retained_edges() -> anyhow::Result<()> {
    let vertices = vec![point(2, 0.0, 0.0), point(2, 1.0, 0.0), point(2, 0.0, 1.0)];
    let chains = std::array::from_fn::<_, 3, _>(|a| vec![vertices[a], vertices[(a + 1) % 3]]);
    let mut positions = vertices.clone();
    positions.push(point(2, 0.25, 0.25));
    // The first three triangles form a valid fan. The collapsed polygons
    // repeat one authored edge and one private-to-source edge. Their raw
    // directed uses must not count against the retained mesh.
    let faces = Faces::from_iter([[0, 1, 3], [1, 2, 3], [2, 0, 3], [0, 1, 0], [0, 3, 0]]);
    let shell = sampled_face(vertices, chains, positions, faces)?;
    let stitched = monstertruck_meshing::tessellation::stitch_compressed_shell_with_provenance(
        &shell, TOLERANCE,
    )?;
    assert_eq!(stitched.mesh.tri_faces().len(), 3);
    assert_eq!(stitched.mesh.positions().len(), 4);
    assert_eq!(stitched.polygon_sources, [0, 0, 0]);
    Ok(())
}

#[test]
fn aliases_cannot_create_duplicate_edges_to_a_private_vertex() -> anyhow::Result<()> {
    let vertices = vec![
        point(2, 0.0, 0.0),
        point(2, 2.0, 0.0),
        point(2, 0.0, 2.0),
        point(2, -2.0, 0.0),
        point(2, 0.0, -2.0),
    ];
    let edges = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]
        .into_iter()
        .map(|(a, b)| CompressedEdge {
            vertices: (a, b),
            curve: PolylineCurve(vec![vertices[a], vertices[b]]),
        })
        .collect();
    let mut positions = vertices.clone();
    positions.extend([vertices[0], point(2, 0.25, 0.25)]);
    // Two disks use separate local copies of native vertex 0, and a single
    // private position 6. Each raw radial edge has opposite uses, but
    // merging the native copies would give the edge 0--6 four incidences.
    let faces = Faces::from_iter([
        [0, 1, 6],
        [1, 2, 6],
        [2, 0, 6],
        [5, 3, 6],
        [3, 4, 6],
        [4, 5, 6],
    ]);
    let boundaries = [0..3, 3..6]
        .into_iter()
        .map(|indices| {
            indices
                .map(|index| CompressedEdgeIndex {
                    index,
                    orientation: true,
                })
                .collect()
        })
        .collect();
    let shell = CompressedShell {
        vertices,
        edges,
        faces: vec![CompressedFace {
            boundaries,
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
    };
    assert_eq!(
        stitch_compressed_shell(&shell, TOLERANCE),
        Err(MeshStitchError::BoundaryMismatch(0))
    );
    Ok(())
}

#[test]
fn a_closed_link_and_open_path_cannot_share_one_native_vertex() -> anyhow::Result<()> {
    let vertices = vec![point(2, 0.0, 0.0), point(2, 1.0, 0.0), point(2, 0.0, 1.0)];
    let chains = std::array::from_fn::<_, 3, _>(|a| vec![vertices[a], vertices[(a + 1) % 3]]);
    let mut positions = vertices.clone();
    positions.extend([
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(0.0, 0.0, -1.0),
    ]);
    // One authored open triangle and a closed tetrahedron share only the
    // native origin. Every oriented edge is regular, but the origin has
    // two link components (one path, one cycle).
    let faces = Faces::from_iter([[0, 1, 2], [0, 4, 3], [0, 3, 5], [0, 5, 4], [3, 4, 5]]);
    let shell = sampled_face(vertices, chains, positions, faces)?;
    assert_eq!(
        stitch_compressed_shell(&shell, TOLERANCE),
        Err(MeshStitchError::InvalidShell)
    );
    Ok(())
}
