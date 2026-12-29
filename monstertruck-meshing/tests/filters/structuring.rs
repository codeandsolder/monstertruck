use monstertruck_mesh::*;
use monstertruck_meshing::filters::*;

#[test]
fn triangulate_test() {
    // cube consisting quad faces
    let positions = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 0.0, 1.0),
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(0.0, 1.0, 1.0),
    ];
    let tri_faces = Faces::from_iter(&[
        &[3, 2, 1],
        &[3, 1, 0],
        &[0, 1, 5],
        &[0, 5, 4],
        &[1, 2, 6],
        &[1, 6, 5],
        &[2, 3, 7],
        &[2, 7, 6],
        &[3, 0, 4],
        &[3, 4, 7],
        &[4, 5, 6],
        &[4, 6, 7],
    ]);
    let quad_faces = Faces::from_iter(&[
        &[3, 2, 1, 0],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
        &[4, 5, 6, 7],
    ]);
    let tri_mesh = PolygonMesh::new(
        StandardAttributes {
            positions: positions.clone(),
            ..Default::default()
        },
        tri_faces,
    )
    .expect("fixture mesh is valid");
    let mut quad_mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        quad_faces,
    )
    .expect("fixture mesh is valid");
    quad_mesh.triangulate();
    assert_eq!(tri_mesh.faces(), quad_mesh.faces());
}

#[test]
fn quadrangulate_test() {
    // cube consisting quad faces
    let positions = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 0.0, 1.0),
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(0.0, 1.0, 1.0),
    ];
    let tri_faces = Faces::from_iter(&[
        &[3, 2, 0],
        &[1, 0, 2],
        &[0, 1, 4],
        &[5, 4, 1],
        &[1, 2, 5],
        &[6, 5, 2],
        &[2, 3, 6],
        &[7, 6, 3],
        &[3, 0, 7],
        &[4, 7, 0],
        &[4, 5, 7],
        &[6, 7, 5],
    ]);
    let quad_faces = Faces::from_iter(&[
        &[3, 2, 1, 0],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
        &[4, 5, 6, 7],
    ]);
    let mut tri_mesh = PolygonMesh::new(
        StandardAttributes {
            positions: positions.clone(),
            ..Default::default()
        },
        tri_faces,
    )
    .expect("fixture mesh is valid");
    let quad_mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        quad_faces,
    )
    .expect("fixture mesh is valid");
    tri_mesh.quadrangulate(KERNEL_EPSILON, KERNEL_EPSILON);
    let cycles = |mesh: &PolygonMesh| {
        let mut cycles = mesh
            .faces()
            .quad_faces()
            .iter()
            .map(|quad| {
                let mut ids = quad.map(|vertex| vertex.pos);
                let start = (0..4)
                    .min_by_key(|&i| ids[i])
                    .expect("quad has four vertices");
                ids.rotate_left(start);
                ids
            })
            .collect::<Vec<_>>();
        cycles.sort_unstable();
        cycles
    };
    assert_eq!(cycles(&tri_mesh), cycles(&quad_mesh));
}

#[test]
fn quadrangulation_preserves_folded_patch_boundary_and_original_diagonal()
-> Result<(), Box<dyn std::error::Error>> {
    // A nonplanar convex pair must retain its original diagonal as well as
    // its oriented boundary when converted back into triangles.
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.1),
            ],
            ..Default::default()
        },
        Faces::from_iter([[0, 1, 2], [0, 2, 3]]),
    )?;
    let canonical = |mesh: &PolygonMesh| {
        let mut triangles = mesh
            .faces()
            .triangle_iter()
            .map(|tri| {
                let mut ids = tri.map(|v| v.pos);
                let first = (0..3).min_by_key(|&i| ids[i]).expect("three vertices");
                ids.rotate_left(first);
                ids
            })
            .collect::<Vec<_>>();
        triangles.sort_unstable();
        triangles
    };
    let original = canonical(&mesh);
    mesh.quadrangulate(0.2, 1.0);
    assert_eq!(mesh.faces().quad_faces().len(), 1);
    assert_eq!(canonical(&mesh), original);
    Ok(())
}

#[test]
fn quadrangulation_rejects_a_fold_even_when_projection_suggests_another_edge()
-> Result<(), Box<dyn std::error::Error>> {
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.9, 0.9, -0.01),
            ],
            ..Default::default()
        },
        Faces::from_iter([[0, 1, 2], [1, 0, 3]]),
    )?;
    let original = mesh.faces().clone();
    mesh.quadrangulate(0.2, 4.1);
    assert_eq!(mesh.faces(), &original);
    Ok(())
}

#[test]
fn quadrangulation_keeps_existing_polygons_and_discontinuous_attributes()
-> Result<(), Box<dyn std::error::Error>> {
    let attributes = StandardAttributes {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(2.5, 1.5, 0.0),
        ],
        uv_coords: vec![Vector2::new(0.0, 0.0), Vector2::new(1.0, 1.0)],
        ..Default::default()
    };
    let vertex = |pos, uv| StandardVertex { pos, uv, nor: None };
    let faces = Faces::from_iter([
        vec![vertex(0, Some(0)), vertex(1, None), vertex(2, None)],
        vec![vertex(0, Some(1)), vertex(2, None), vertex(3, None)],
        vec![
            vertex(4, None),
            vertex(5, None),
            vertex(6, None),
            vertex(8, None),
            vertex(7, None),
        ],
    ]);
    let mut mesh = PolygonMesh::new(attributes, faces)?;
    let original = mesh.faces().clone();
    mesh.quadrangulate(0.01, 1.0);
    assert_eq!(mesh.faces(), &original);
    Ok(())
}
