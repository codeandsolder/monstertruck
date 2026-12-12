use monstertruck_mesh::*;
use monstertruck_meshing::filters::*;
#[path = "../common/mod.rs"]
mod common;

#[test]
fn normalize_normals_test() {
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions: vec![Point3::new(0.0, 0.0, 0.0)],
            normals: vec![
                Vector3::new(100.0, 20.0, 56.0),
                Vector3::new(1.0e-12, 3.536e10, f64::NAN),
                Vector3::new(0.0, 0.0, 0.0),
                Vector3::new(0.0, 1.0, 0.0),
            ],
            ..Default::default()
        },
        Faces::from_iter(&[
            [(0, None, Some(0)), (0, None, Some(1)), (0, None, Some(2))].as_ref(),
            &[
                (0, None, Some(0)),
                (0, None, Some(1)),
                (0, None, Some(2)),
                (0, None, Some(3)),
            ],
            &[
                (0, None, Some(0)),
                (0, None, Some(1)),
                (0, None, Some(2)),
                (0, None, Some(3)),
                (0, None, Some(3)),
            ],
        ]),
    )
    .expect("fixture mesh is valid");
    mesh.normalize_normals();

    assert!(mesh.normals()[0].magnitude().near(&1.0));
    assert!(!mesh.normals()[1].magnitude().near(&1.0));
    assert!(!mesh.normals()[2].magnitude().near(&1.0));
    assert!(mesh.normals()[3].magnitude().near(&1.0));

    let mut iter = mesh.face_iter();
    let face = iter.next().unwrap();
    assert_eq!(face[0].nor, Some(0));
    assert_eq!(face[1].nor, None);
    assert_eq!(face[2].nor, None);
    let face = iter.next().unwrap();
    assert_eq!(face[0].nor, Some(0));
    assert_eq!(face[1].nor, None);
    assert_eq!(face[2].nor, None);
    assert_eq!(face[3].nor, Some(3));
    let face = iter.next().unwrap();
    assert_eq!(face[0].nor, Some(0));
    assert_eq!(face[1].nor, None);
    assert_eq!(face[2].nor, None);
    assert_eq!(face[3].nor, Some(3));
    assert_eq!(face[4].nor, Some(3));
}

#[test]
fn add_naive_normals_test() {
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::new(-5.0, 0.0, -2.0),
                Point3::new(-5.0, 0.0, 0.0),
                Point3::new(0.0, 2.0, -2.0),
                Point3::new(0.0, 2.0, 0.0),
                Point3::new(0.0, 2.0, 2.0),
                Point3::new(5.0, 0.0, 0.0),
                Point3::new(5.0, 0.0, 2.0),
            ],
            ..Default::default()
        },
        Faces::from_iter(&[[0, 1, 3, 2].as_ref(), &[1, 4, 3], &[2, 3, 5], &[3, 4, 6, 5]]),
    )
    .expect("fixture mesh is valid");

    // test of overwrite flag
    mesh.add_smooth_normals(1.0, true);
    let normals = mesh.normals().to_vec();
    mesh.add_naive_normals(false);
    assert_eq!(&normals, mesh.normals());

    // overwrite!
    mesh.add_naive_normals(true);

    let tri_faces = mesh.faces().tri_faces();
    let quad_faces = mesh.faces().quad_faces();
    for (i, v) in tri_faces.iter().flatten().enumerate() {
        if i < 3 {
            assert!(mesh.normals()[v.nor.unwrap()].near(&Vector3::new(-2.0, 5.0, 0.0).normalize()));
        } else {
            assert!(mesh.normals()[v.nor.unwrap()].near(&Vector3::new(2.0, 5.0, 0.0).normalize()));
        }
    }
    for (i, v) in quad_faces.iter().flatten().enumerate() {
        if i < 4 {
            assert!(mesh.normals()[v.nor.unwrap()].near(&Vector3::new(-2.0, 5.0, 0.0).normalize()));
        } else {
            assert!(mesh.normals()[v.nor.unwrap()].near(&Vector3::new(2.0, 5.0, 0.0).normalize()));
        }
    }
}

#[test]
fn naive_normals_append_and_overwrite_mixed_polygons() -> anyhow::Result<()> {
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            normals: vec![Vector3::unit_x()],
            uv_coords: vec![Vector2::new(0.25, 0.75)],
        },
        Faces::from_iter([
            vec![(0, Some(0), Some(0)), (1, None, None), (2, None, None)],
            vec![
                (0, None, Some(0)),
                (4, None, Some(0)),
                (3, None, Some(0)),
                (2, None, Some(0)),
            ],
            (0..5).map(|pos| (pos, None, None)).collect(),
            vec![(0, None, None); 3],
        ]),
    )?;
    let original = mesh.clone();
    mesh.add_naive_normals(false);
    assert_eq!(
        mesh.normals(),
        &[Vector3::unit_x(), Vector3::unit_z(), Vector3::unit_z()]
    );
    assert_eq!(
        mesh.tri_faces()[0].map(|v| v.nor),
        [Some(0), Some(1), Some(1)]
    );
    assert_eq!(mesh.tri_faces()[1].map(|v| v.nor), [None; 3]);
    assert_eq!(mesh.quad_faces()[0].map(|v| v.nor), [Some(0); 4]);
    assert!(mesh.other_faces()[0].iter().all(|v| v.nor == Some(2)));
    mesh.add_naive_normals(true);
    assert_eq!(
        mesh.normals(),
        &[Vector3::unit_z(), -Vector3::unit_z(), Vector3::unit_z()]
    );
    assert_eq!(mesh.tri_faces()[0].map(|v| v.nor), [Some(0); 3]);
    assert_eq!(mesh.tri_faces()[1].map(|v| v.nor), [None; 3]);
    assert_eq!(mesh.quad_faces()[0].map(|v| v.nor), [Some(1); 4]);
    assert!(mesh.other_faces()[0].iter().all(|v| v.nor == Some(2)));
    assert_eq!(mesh.positions(), original.positions());
    assert_eq!(mesh.uv_coords(), original.uv_coords());
    for (actual, original) in mesh
        .face_iter()
        .flatten()
        .zip(original.face_iter().flatten())
    {
        assert_eq!((actual.pos, actual.uv), (original.pos, original.uv));
    }
    Ok(())
}

#[test]
fn naive_normals_overwrite_is_atomic_with_retained_invalid_reference() -> anyhow::Result<()> {
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::origin(),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            normals: vec![Vector3::unit_x(), Vector3::unit_y()],
            ..Default::default()
        },
        Faces::from_iter([
            [(0, None, None), (1, None, None), (2, None, None)],
            [(0, None, Some(1)); 3],
        ]),
    )?;
    let before = mesh.clone();
    mesh.add_naive_normals(true);
    assert_eq!(mesh, before);
    mesh.add_naive_normals(false);
    assert_eq!(
        mesh.normals(),
        &[Vector3::unit_x(), Vector3::unit_y(), Vector3::unit_z()]
    );
    assert_eq!(mesh.tri_faces()[0].map(|v| v.nor), [Some(2); 3]);
    assert_eq!(mesh.tri_faces()[1].map(|v| v.nor), [Some(1); 3]);
    Ok(())
}

#[test]
fn add_smooth_normals() -> anyhow::Result<()> {
    let mut sphere = common::shapes::sphere(Point3::origin(), 1.0, 20, 10)?;
    sphere
        .put_together_same_attrs(KERNEL_EPSILON)
        .remove_degenerate_faces()
        .remove_unused_attrs();

    let mut naive_sphere = sphere.clone();
    naive_sphere.add_naive_normals(true);
    let naive_normals = naive_sphere.normals().to_vec();

    // variable overwrite
    naive_sphere.add_smooth_normals(1.0, false);
    // strict equals
    assert_eq!(&naive_normals, naive_sphere.normals());

    sphere.add_smooth_normals(1.0, true);

    let iter0 = naive_sphere.faces().face_iter().flatten();
    let iter1 = sphere.faces().face_iter().flatten();
    for (v0, v1) in iter0.zip(iter1) {
        let p0 = naive_sphere.positions()[v0.pos].to_vec();
        let n0 = naive_sphere.normals()[v0.nor.unwrap()];
        let p1 = sphere.positions()[v1.pos].to_vec();
        let n1 = sphere.normals()[v1.nor.unwrap()];
        assert_eq!(v0.pos, v1.pos);
        assert_eq!(p0, p1);
        // Smooth normal must be nearer truth normal than naive normal.
        assert!(p0.distance(n0) > p1.distance(n1));
    }
    Ok(())
}
