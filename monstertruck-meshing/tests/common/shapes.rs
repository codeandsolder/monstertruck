use super::*;
use std::f64::consts::PI;

pub fn sphere(center: Point3, radius: f64, udiv: u16, vdiv: u16) -> anyhow::Result<PolygonMesh> {
    anyhow::ensure!(
        udiv >= 3 && vdiv >= 2,
        "sphere fixture requires at least three longitudes and two latitudes"
    );
    let positions = (0..udiv)
        .flat_map(move |i| {
            (0..vdiv).map(move |j| {
                let u = 2.0 * PI * f64::from(i) / f64::from(udiv);
                let v = PI * f64::from(j) / f64::from(vdiv - 1);
                center + radius * Vector3::new(u.cos() * v.sin(), u.sin() * v.sin(), v.cos())
            })
        })
        .collect::<Vec<_>>();
    let (udiv, vdiv) = (usize::from(udiv), usize::from(vdiv));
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
    Ok(PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        faces,
    )?)
}
