use monstertruck_mesh::*;

// A small closed pentagonal prism, authored directly as OBJ text. Each
// face encoding and every attribute index is chosen independently of the
// reader and writer, including mixed optional attributes within a face.
const PRISM_OBJ: &[u8] = b"# authored pentagonal prism
v -0.25 -0.5 0
v 1.75 -0.5 0
v 2.25 0.5 0
v 0.75 1.5 0
v -0.25 0.5 0
v -0.25 -0.5 1.25
v 1.75 -0.5 1.25
v 2.25 0.5 1.25
v 0.75 1.5 1.25
v -0.25 0.5 1.25
vt 0 0
vt 1 0
vt 1 1
vt 0.5 1
vt 0 1
vn 0 0 1
vn 0.8944271909999159 -0.4472135954999579 0
vn 0.5547001962252291 0.8320502943378437 0
g bottom
f 5 4 3 2 1
g top
f 6/1/1 7/2/1 8/3/1 9/4/1 10/5/1
g sides
f 1/1 2/2 7/3 6/5
f 2//2 3//2 8//2 7//2
f 3/2/3 4//3 9/4 8
f 4 5 10 9
f 5 1 6 # split side
f 5 6 10
";

#[test]
fn authored_obj_prism_preserves_all_face_and_attribute_encodings() -> anyhow::Result<()> {
    let attributes = StandardAttributes {
        positions: vec![
            Point3::new(-0.25, -0.5, 0.),
            Point3::new(1.75, -0.5, 0.),
            Point3::new(2.25, 0.5, 0.),
            Point3::new(0.75, 1.5, 0.),
            Point3::new(-0.25, 0.5, 0.),
            Point3::new(-0.25, -0.5, 1.25),
            Point3::new(1.75, -0.5, 1.25),
            Point3::new(2.25, 0.5, 1.25),
            Point3::new(0.75, 1.5, 1.25),
            Point3::new(-0.25, 0.5, 1.25),
        ],
        uv_coords: vec![
            Vector2::new(0., 0.),
            Vector2::new(1., 0.),
            Vector2::new(1., 1.),
            Vector2::new(0.5, 1.),
            Vector2::new(0., 1.),
        ],
        normals: vec![
            Vector3::new(0., 0., 1.),
            Vector3::new(0.894_427_190_999_915_9, -0.447_213_595_499_957_9, 0.),
            Vector3::new(0.554_700_196_225_229_1, 0.832_050_294_337_843_7, 0.),
        ],
    };
    let faces = Faces::from_iter([
        [
            (4, None, None),
            (3, None, None),
            (2, None, None),
            (1, None, None),
            (0, None, None),
        ]
        .as_slice(),
        &[
            (5, Some(0), Some(0)),
            (6, Some(1), Some(0)),
            (7, Some(2), Some(0)),
            (8, Some(3), Some(0)),
            (9, Some(4), Some(0)),
        ],
        &[
            (0, Some(0), None),
            (1, Some(1), None),
            (6, Some(2), None),
            (5, Some(4), None),
        ],
        &[
            (1, None, Some(1)),
            (2, None, Some(1)),
            (7, None, Some(1)),
            (6, None, Some(1)),
        ],
        &[
            (2, Some(1), Some(2)),
            (3, None, Some(2)),
            (8, Some(3), None),
            (7, None, None),
        ],
        &[
            (3, None, None),
            (4, None, None),
            (9, None, None),
            (8, None, None),
        ],
        &[(4, None, None), (0, None, None), (5, None, None)],
        &[(4, None, None), (5, None, None), (9, None, None)],
    ]);
    let expected = PolygonMesh::new(attributes, faces)?;
    let source = obj::read(PRISM_OBJ)?;
    assert_eq!(source, expected);

    let mut serialized = Vec::new();
    obj::write(&expected, &mut serialized)?;
    assert_eq!(obj::read(serialized.as_slice())?, expected);
    Ok(())
}

#[test]
fn zero_face_index_is_rejected() {
    let obj = b"v 0 0 0\nv 1 0 0\nv 0 1 0\nf 0 2 3\n";
    assert!(obj::read(obj.as_slice()).is_err());
}

#[test]
fn negative_position_indices_are_relative_to_values_defined_so_far() {
    let obj = b"v 0 0 0\nv 1 0 0\nv 0 1 0\nf -3 -2 -1\n";
    let mesh = obj::read(obj.as_slice()).unwrap();
    assert_eq!(
        mesh.tri_faces(),
        &[[
            StandardVertex {
                pos: 0,
                uv: None,
                nor: None
            },
            StandardVertex {
                pos: 1,
                uv: None,
                nor: None
            },
            StandardVertex {
                pos: 2,
                uv: None,
                nor: None
            },
        ]]
    );
}

#[test]
fn negative_uv_and_normal_indices_resolve_independently() {
    let obj = b"v 0 0 0\nv 1 0 0\nv 0 1 0\n\
vt 0 0\nvt 1 0\nvt 0 1\n\
vn 0 0 1\n\
f -3/-3/-1 -2/-2/-1 -1/-1/-1\n";
    let mesh = obj::read(obj.as_slice()).unwrap();
    assert_eq!(
        mesh.tri_faces(),
        &[[
            StandardVertex {
                pos: 0,
                uv: Some(0),
                nor: Some(0)
            },
            StandardVertex {
                pos: 1,
                uv: Some(1),
                nor: Some(0)
            },
            StandardVertex {
                pos: 2,
                uv: Some(2),
                nor: Some(0)
            },
        ]]
    );
}

#[test]
fn malformed_nonempty_face_index_is_rejected() {
    let obj = b"v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 nope 3\n";
    assert!(obj::read(obj.as_slice()).is_err());
}

#[test]
fn obj_preserves_full_f64_coordinates_and_attributes() -> Result<(), Box<dyn std::error::Error>> {
    // Nearby exact source positions must not collapse on serialization.
    // Include extreme finite magnitudes and subnormals as well as ordinary
    // coordinates whose meaningful bits exceed eleven decimal digits.
    let values = [
        1.0_f64,
        1.0_f64.next_up(),
        -28.009_999_999_999_998,
        f64::MIN_POSITIVE,
        f64::from_bits(1),
        f64::MAX,
        -0.0,
        std::f64::consts::PI,
        1.0e-200,
    ];
    let mesh = PolygonMesh::new(
        StandardAttributes {
            positions: values
                .as_chunks::<3>()
                .0
                .iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect(),
            uv_coords: vec![Vector2::new(values[1], values[4])],
            normals: vec![Vector3::new(values[7], values[2], values[8])],
        },
        Faces::from_iter([[
            (0, Some(0), Some(0)),
            (1, Some(0), Some(0)),
            (2, Some(0), Some(0)),
        ]]),
    )?;
    let mut bytes = Vec::new();
    obj::write(&mesh, &mut bytes)?;
    let result = obj::read(bytes.as_slice())?;
    for (a, b) in mesh.positions().iter().zip(result.positions()) {
        for i in 0..3 {
            assert_eq!(a[i].to_bits(), b[i].to_bits());
        }
    }
    for (a, b) in mesh.uv_coords().iter().zip(result.uv_coords()) {
        for i in 0..2 {
            assert_eq!(a[i].to_bits(), b[i].to_bits());
        }
    }
    for (a, b) in mesh.normals().iter().zip(result.normals()) {
        for i in 0..3 {
            assert_eq!(a[i].to_bits(), b[i].to_bits());
        }
    }
    assert_eq!(mesh.faces(), result.faces());
    Ok(())
}
