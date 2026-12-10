#[test]
fn into_bspline() {
    use monstertruck_geometry::prelude::*;
    const N: u32 = 100;
    let pt0 = Point3::new(0.0, 1.0, 2.0);
    let pt1 = Point3::new(1.0, 1.0, 3.0);
    let pt2 = Point3::new(0.0, 2.0, 3.0);
    let plane: Plane = Plane::new(pt0, pt1, pt2);
    let surface: BsplineSurface<Point3> = plane.into();
    assert_eq!(surface.range_tuple(), ((0.0, 1.0), (0.0, 1.0)));

    for i in 0..=N {
        for j in 0..=N {
            let u = f64::from(i) / f64::from(N);
            let v = f64::from(j) / f64::from(N);
            let res = surface.evaluate(u, v);
            let ans = plane.evaluate(u, v);
            assert_near!(ans, res);
        }
    }
}
