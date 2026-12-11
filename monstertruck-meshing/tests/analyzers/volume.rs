use super::*;
use array_macro::array;
use monstertruck_modeling::*;
use proptest::prelude::*;
use std::f64::consts::PI;

/// create uniform unit vector from [0.0f64..1.0f64; 2]
fn dir_from_array(arr: [f64; 2]) -> Vector3 {
    let z = 2.0f64.mul_add(arr[1], -1.0);
    let theta = 2.0 * PI * arr[0];
    let r = f64::sqrt(f64::max(z.mul_add(-z, 1.0), 0.0));
    Vector3::new(r * f64::cos(theta), r * f64::sin(theta), z)
}

proptest! {
    #[test]
    fn triangle_prism(
        p in prop::array::uniform3(prop::array::uniform2(-100.0f64..100.0f64)),
        h in 0.1f64..100.0f64,
        dir_array in prop::array::uniform2(0.0f64..1.0f64),
        angle in 0.0..PI * 2.0,
        vec in prop::array::uniform3(-100.0f64..100.0f64),
    ) {
        let p = array![i => Point3::new(p[i][0], p[i][1], -h / 2.0); 3];
        let (a, b) = (p[1] - p[0], p[2] - p[0]);
        let volume = f64::mul_add(a.y, -b.x, a.x * b.y) * h * 0.5;
        let mut grav = p[0] + a / 3.0 + b / 3.0;
        grav.z = 0.0;

        prop_assume!(!volume.is_zero());

        let v = Vertex::from_points(p);
        let edge = array![i => builder::line(&v[i], &v[(i + 1) % 3]); 3];
        let face = builder::try_attach_plane(&[edge.to_vec().into()]).unwrap();
        let base_solid: Solid = builder::extrude(&face, h * Vector3::z());
        let axis = dir_from_array(dir_array);
        let trans = Matrix4::new_translation(&vec.into()) * Matrix4::from_axis_angle(&Unit::new_unchecked(axis), angle);
        let solid = builder::transformed(&base_solid, trans);
        let msolid = solid.triangulation(0.05).collect_option().unwrap();

        prop_assert_near!(msolid.volume(), volume);
        prop_assert_near!(msolid.center_of_gravity().to_point(), trans.apply_point(grav));
    }
}

#[test]
fn translated_thin_triangle_prism_centroid() {
    let p = [
        Point3::new(14.312_221_632_287_216, -16.566_792_291_698_775, -0.05),
        Point3::new(36.444_933_367_347_19, -28.610_611_536_655_092, -0.05),
        Point3::new(-99.972_063_191_439_64, 45.623_631_436_639_286, -0.05),
    ];
    let v = Vertex::from_points(p);
    let edge = array![i => builder::line(&v[i], &v[(i + 1) % 3]); 3];
    let face = builder::try_attach_plane(&[edge.to_vec().into()]).unwrap();
    let solid: Solid = builder::extrude(&face, 0.1 * Vector3::z());
    let solid = builder::transformed(
        &solid,
        Matrix4::new_translation(&Vector3::new(0., 0., 4.414_880_353_919_416)),
    );
    let msolid = solid.triangulation(0.05).collect_option().unwrap();
    assert!(
        msolid
            .face_iter()
            .all(|face| face.surface().faces().triangle_iter().next().is_some())
    );
    assert_near!(
        msolid.center_of_gravity().to_point(),
        Point3::new(
            -16.404_969_397_268_417,
            0.148_742_536_095_138_43,
            4.414_880_353_919_416
        )
    );
}
