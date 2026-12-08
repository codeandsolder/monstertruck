use super::*;
use std::f64::consts::PI;

pub fn sphere(center: Point3, radius: f64, udiv: usize, vdiv: usize) -> PolygonMesh {
    let positions = (0..udiv)
        .flat_map(move |i| {
            (0..vdiv).map(move |j| {
                let u = 2.0
                    * PI
                    * monstertruck_core::scalar::exact_usize_to_f64(i)
                        .expect("fixture integer is exactly representable")
                    / monstertruck_core::scalar::exact_usize_to_f64(udiv)
                        .expect("fixture integer is exactly representable");
                let v = PI
                    * monstertruck_core::scalar::exact_usize_to_f64(j)
                        .expect("fixture integer is exactly representable")
                    / monstertruck_core::scalar::exact_usize_to_f64(vdiv - 1)
                        .expect("fixture integer is exactly representable");
                center + radius * Vector3::new(u.cos() * v.sin(), u.sin() * v.sin(), v.cos())
            })
        })
        .collect::<Vec<_>>();
    let faces = Faces::from_iter((0..udiv).flat_map(move |i| {
        (0..vdiv - 1).map(move |j| {
            [
                i * vdiv + j,
                i * vdiv + (j + 1) % vdiv,
                (i + 1) % udiv * vdiv + (j + 1) % vdiv,
                (i + 1) % udiv * vdiv + j,
            ]
        })
    }));
    PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        faces,
    )
    .expect("fixture mesh is valid")
}
