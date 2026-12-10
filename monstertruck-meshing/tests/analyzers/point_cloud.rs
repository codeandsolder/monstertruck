use super::*;

#[test]
fn sphere_distance() -> anyhow::Result<()> {
    let sphere0 = common::shapes::sphere(Point3::origin(), 10.0, 50, 50)?;
    let sphere1 = common::shapes::sphere(Point3::origin(), 11.0, 50, 50)?;
    assert!(sphere0.is_clung_to_by(sphere1.positions(), 1.01));
    assert!(sphere1.is_clung_to_by(sphere0.positions(), 1.01));
    assert!(!sphere0.is_clung_to_by(sphere1.positions(), 0.99));
    assert!(!sphere1.is_clung_to_by(sphere0.positions(), 0.99));
    Ok(())
}

#[test]
fn in_sphere() -> anyhow::Result<()> {
    let sphere = common::shapes::sphere(Point3::origin(), 100.0, 500, 500)?;
    let polygon = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(99.0, 0.0, 0.0),
                Point3::new(99.0, 2.0, 0.0),
                Point3::new(101.0, 0.0, 0.0),
            ],
            ..Default::default()
        },
        Faces::from_iter(vec![[0, 1, 2], [3, 4, 5]]),
    )
    .expect("fixture mesh is valid");
    assert!(!polygon.is_clung_to_by(sphere.positions(), 0.1));
    Ok(())
}

#[test]
fn tetrahedron_distance() {
    let tri_faces = vec![[0, 2, 1], [0, 3, 2], [0, 1, 3], [1, 2, 3]];
    let mesh0 = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, -1.0, 1.0),
                Point3::new(1.0, -1.0, 0.0),
                Point3::new(-1.0, -1.0, 0.0),
            ],
            ..Default::default()
        },
        Faces::from_iter(tri_faces),
    )
    .expect("fixture mesh is valid");
    let tri_faces = vec![[0, 2, 1], [0, 3, 2], [0, 1, 3], [1, 2, 3]];
    let mesh1 = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 1.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(-1.0, 0.0, 0.0),
            ],
            ..Default::default()
        },
        Faces::from_iter(tri_faces),
    )
    .expect("fixture mesh is valid");
    assert!(mesh0.is_clung_to_by(mesh1.positions(), 1.0 + KERNEL_EPSILON));
    assert!(!mesh0.is_clung_to_by(mesh1.positions(), 1.0 - KERNEL_EPSILON));
}
