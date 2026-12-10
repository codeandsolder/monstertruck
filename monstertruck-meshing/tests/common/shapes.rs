use super::*;
use std::f64::consts::PI;

pub fn sphere(
    center: Point3,
    radius: f64,
    longitude_count: u16,
    latitude_count: u16,
) -> anyhow::Result<PolygonMesh> {
    anyhow::ensure!(
        longitude_count >= 3 && latitude_count >= 2,
        "sphere fixture requires at least three longitudes and two latitudes"
    );
    let positions = (0..longitude_count)
        .flat_map(move |i| {
            (0..latitude_count).map(move |j| {
                let u = 2.0 * PI * f64::from(i) / f64::from(longitude_count);
                let v = PI * f64::from(j) / f64::from(latitude_count - 1);
                center + radius * Vector3::new(u.cos() * v.sin(), u.sin() * v.sin(), v.cos())
            })
        })
        .collect::<Vec<_>>();
    let (longitude_count, latitude_count) =
        (usize::from(longitude_count), usize::from(latitude_count));
    let faces = Faces::from_iter((0..longitude_count).flat_map(move |i| {
        (0..latitude_count - 1).map(move |j| {
            [
                i * latitude_count + j,
                i * latitude_count + (j + 1) % latitude_count,
                (i + 1) % longitude_count * latitude_count + (j + 1) % latitude_count,
                (i + 1) % longitude_count * latitude_count + j,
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
