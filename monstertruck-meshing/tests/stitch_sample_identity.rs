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
