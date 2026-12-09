use monstertruck_mesh::*;
use monstertruck_meshing::filters::*;

#[test]
fn remove_unused_attrs_test() {
    const N: usize = 100;
    let positions: Vec<_> = (0..N)
        .map(|i| {
            let mut p = Point3::origin();
            p[i % 3] = monstertruck_core::scalar::exact_usize_to_f64(i)
                .expect("fixture integer is exactly representable");
            p
        })
        .collect();
    let uv_coords: Vec<_> = (0..N)
        .map(|i| {
            let mut uv = Vector2::zero();
            uv[i % 2] = monstertruck_core::scalar::exact_usize_to_f64(i)
                .expect("fixture integer is exactly representable")
                / monstertruck_core::scalar::exact_usize_to_f64(N)
                    .expect("fixture integer is exactly representable");
            uv
        })
        .collect();
    let normals: Vec<_> = (0..N)
        .map(|i| {
            let mut n = Vector3::zero();
            n[(i + 1) % 3] = monstertruck_core::scalar::exact_usize_to_f64(i)
                .expect("fixture integer is exactly representable")
                / monstertruck_core::scalar::exact_usize_to_f64(N)
                    .expect("fixture integer is exactly representable");
            n
        })
        .collect();
    let faces = Faces::from_iter(&[
        [[0, 1, 2], [1, 2, 3], [2, 3, 4]].as_ref(),
        &[[1, 2, 3], [2, 3, 4], [3, 4, 5], [4, 5, 6]],
        &[[2, 3, 4], [3, 4, 5], [4, 5, 6], [5, 6, 7], [6, 7, 8]],
    ]);
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            uv_coords,
            normals,
        },
        faces,
    )
    .expect("fixture mesh is valid");
    mesh.remove_unused_attrs();
    assert_eq!(mesh.positions().len(), 7);
    assert_eq!(mesh.uv_coords().len(), 7);
    assert_eq!(mesh.normals().len(), 7);
    assert_eq!(mesh.faces().len(), 3);
}

#[test]
fn remove_degenerate_faces_test() {
    const N: usize = 100;
    let positions: Vec<_> = (0..N)
        .map(|i| {
            let mut p = Point3::origin();
            p[i % 3] = monstertruck_core::scalar::exact_usize_to_f64(i)
                .expect("fixture integer is exactly representable");
            p
        })
        .collect();
    let faces = Faces::from_iter(&[
        [0, 1, 2].as_ref(),     // survive
        &[0, 0, 0],             // death
        &[1, 0, 0],             // death
        &[0, 1, 0],             // death
        &[0, 0, 1],             // death
        &[0, 1, 2, 3],          // survive
        &[0, 0, 0, 0],          // death
        &[1, 0, 0, 0],          // death
        &[0, 1, 0, 0],          // death
        &[0, 0, 1, 0],          // death
        &[0, 0, 0, 1],          // death
        &[1, 1, 0, 0],          // death
        &[1, 0, 0, 1],          // death
        &[0, 1, 0, 1],          // death
        &[0, 0, 1, 2],          // triangle
        &[0, 1, 2, 0],          // triangle
        &[1, 2, 0, 0],          // triangle
        &[0, 1, 0, 2],          // death
        &[0, 1, 2, 3, 4],       //  survive
        &[0, 1, 2, 3, 0, 1, 2], // quadrangle + triangle
        &[0, 1, 2, 0, 3, 4],    // two triangles
        &[0, 1, 0, 2, 0, 3],    // death
    ]);
    let mut mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        faces,
    )
    .expect("fixture mesh is valid");
    mesh.remove_degenerate_faces();
    assert_eq!(
        mesh.faces().tri_faces().len(),
        7,
        "{:?}",
        mesh.faces().tri_faces()
    );
    assert_eq!(mesh.faces().quad_faces().len(), 2);
    assert_eq!(mesh.faces().other_faces().len(), 1);
}

fn duplicate_attrs_fixture() -> anyhow::Result<PolygonMesh> {
    const N_POS: u16 = 12 * 19;
    const N_UV: u16 = 13 * 18;
    const N_NOR: u16 = 14 * 17; // <- Largest!

    let positions = (0..N_POS)
        .map(|i| Point3::new(f64::from(i * 12 % 19), 0.0, 0.0))
        .collect::<Vec<_>>();
    let uv_coords = (0..N_UV)
        .map(|i| Vector2::new(f64::from(i * 13 % 18), 0.0))
        .collect::<Vec<_>>();
    let normals = (0..N_NOR)
        .map(|i| Vector3::new(f64::from(i * 14 % 17), 0.0, 0.0))
        .collect::<Vec<_>>();
    let (n_pos, n_uv, n_nor) = (usize::from(N_POS), usize::from(N_UV), usize::from(N_NOR));
    let mut faces = Faces::default();
    for i in 0..n_nor {
        match i % 4 {
            0 => faces.push([
                [i % n_pos, (i + 15) % n_uv, (i * 24) % n_nor],
                [(i + 1) % n_pos, (i + 16) % n_uv, (i * 24 + 1) % n_nor],
                [(i + 2) % n_pos, (i + 17) % n_uv, (i * 24 + 2) % n_nor],
            ]),
            1 => faces.push([
                [i % n_pos, (i + 15) % n_uv, (i * 24) % n_nor],
                [(i + 1) % n_pos, (i + 16) % n_uv, (i * 24 + 1) % n_nor],
                [(i + 2) % n_pos, (i + 17) % n_uv, (i * 24 + 2) % n_nor],
                [(i + 3) % n_pos, (i + 18) % n_uv, (i * 24 + 3) % n_nor],
            ]),
            2 => faces.push([
                [i % n_pos, (i + 15) % n_uv, (i * 24) % n_nor],
                [(i + 1) % n_pos, (i + 16) % n_uv, (i * 24 + 1) % n_nor],
                [(i + 2) % n_pos, (i + 17) % n_uv, (i * 24 + 2) % n_nor],
                [(i + 3) % n_pos, (i + 18) % n_uv, (i * 24 + 3) % n_nor],
                [(i + 4) % n_pos, (i + 19) % n_uv, (i * 24 + 4) % n_nor],
            ]),
            3 => faces.push([
                [i % n_pos, (i + 15) % n_uv, (i * 24) % n_nor],
                [(i + 1) % n_pos, (i + 16) % n_uv, (i * 24 + 1) % n_nor],
                [(i + 2) % n_pos, (i + 17) % n_uv, (i * 24 + 2) % n_nor],
                [(i + 3) % n_pos, (i + 18) % n_uv, (i * 24 + 3) % n_nor],
                [(i + 4) % n_pos, (i + 19) % n_uv, (i * 24 + 4) % n_nor],
                [(i + 5) % n_pos, (i + 20) % n_uv, (i * 24 + 5) % n_nor],
            ]),
            _ => {}
        }
    }
    Ok(PolygonMesh::new(
        StandardAttributes {
            positions,
            uv_coords,
            normals,
        },
        faces,
    )?)
}

#[test]
fn put_together_same_attrs_test() -> anyhow::Result<()> {
    let mut mesh = duplicate_attrs_fixture()?;
    let attrs: Vec<_> = mesh
        .faces()
        .face_iter()
        .flatten()
        .map(|v| {
            (
                mesh.positions()[v.pos],
                mesh.uv_coords()[v.uv.unwrap()],
                mesh.normals()[v.nor.unwrap()],
            )
        })
        .collect();

    mesh.put_together_same_attrs(KERNEL_EPSILON);
    mesh.faces()
        .face_iter()
        .flatten()
        .zip(&attrs)
        .for_each(|(v, attr)| {
            assert!(mesh.positions()[v.pos].near(&attr.0));
            assert!(mesh.uv_coords()[v.uv.unwrap()].near(&attr.1));
            assert!(mesh.normals()[v.nor.unwrap()].near(&attr.2));
        });

    mesh.remove_unused_attrs();
    mesh.faces()
        .face_iter()
        .flatten()
        .zip(&attrs)
        .for_each(|(v, attr)| {
            assert!(mesh.positions()[v.pos].near(&attr.0));
            assert!(mesh.uv_coords()[v.uv.unwrap()].near(&attr.1));
            assert!(mesh.normals()[v.nor.unwrap()].near(&attr.2));
        });
    assert_eq!(mesh.positions().len(), 19);
    assert_eq!(mesh.uv_coords().len(), 18);
    assert_eq!(mesh.normals().len(), 17);
    Ok(())
}
