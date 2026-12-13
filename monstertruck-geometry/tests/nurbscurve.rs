use monstertruck_geometry::prelude::*;
use proptest::prelude::*;

#[test]
fn nurbs_circle() {
    const N: u32 = 10;
    let knot_vec = KnotVector::bezier_knot(2);
    let control_points = vec![
        Vector3::new(1.0, 0.0, 1.0),
        Vector3::new(1.0, 1.0, 1.0),
        Vector3::new(0.0, 2.0, 2.0),
    ];
    let curve = NurbsCurve::new(BsplineCurve::new_unchecked(knot_vec, control_points));

    for i in 0..=N {
        let t = f64::from(i) / f64::from(N);
        let p = curve.evaluate(t).to_vec();
        assert_near!(p.magnitude(), 1.0);
        let der = curve.derivative(t);
        assert!(p.dot(der).so_small());
    }
}

proptest! {
    #[test]
    fn test_der_n(
        t in 0f64..=1.0,
        n in 0usize..=4,
        degree in 2usize..=6,
        div in 1usize..=10,
        pts in prop::array::uniform16(prop::array::uniform3(-10f64..=10.0)),
        weights in prop::array::uniform16(0.5f64..=10.0),
    ) {
        const EPS: f64 = 1.0e-4;
        prop_assume!(degree > n + 1);
        let knot_vec = KnotVector::uniform_knot(degree, div);
        let control_points = pts[0..degree + div]
            .iter()
            .zip(weights)
            .map(|(&p, w)| Vector4::new(p[0], p[1], p[2], w))
            .collect::<Vec<_>>();
        let bsp = NurbsCurve::new(BsplineCurve::new_unchecked(knot_vec, control_points));

        let der0 = bsp.derivative_n(n + 1, t);
        let der1 = (bsp.derivative_n(n, t + EPS) - bsp.derivative_n(n, t - EPS)) / (2.0 * EPS);
        prop_assert!((der0 - der1).magnitude() <= 0.01 * der0.magnitude());
    }

    #[test]
    fn test_ders(
        t in 0f64..=1.0,
        n in 0usize..=6,
        degree in 2usize..=6,
        div in 1usize..=10,
        pts in prop::array::uniform16(prop::array::uniform3(-10f64..=10.0)),
        weights in prop::array::uniform16(0.5f64..=10.0),
    ) {
        prop_assume!(degree > n + 1);
        let knot_vec = KnotVector::uniform_knot(degree, div);
        let control_points = pts[0..degree + div]
            .iter()
            .zip(weights)
            .map(|(&p, w)| Vector4::new(p[0], p[1], p[2], w))
            .collect::<Vec<_>>();
        let bsp = NurbsCurve::new(BsplineCurve::new_unchecked(knot_vec, control_points));

        let ders0 = (0..=n).map(|i| bsp.derivative_n(i, t)).collect::<Vec<_>>();

        let ders1 =  bsp.derivatives(n, t);

        prop_assert_eq!(ders0.len(), ders1.len());

        let mut iter = ders0.into_iter().zip(&*ders1);
        iter.try_for_each(|(v0, v1)| {
            prop_assert_near!(v0, v1);
            Ok(())
        })?;
    }
}

fn exec_concat_positive_test(
    v0: [[f64; 3]; 8],
    v1: [f64; 8],
    t: f64,
    w: f64,
) -> std::result::Result<(), TestCaseError> {
    let mut part0 = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::uniform_knot(4, 4),
        v0.into_iter()
            .zip(v1)
            .map(|(v0, v1)| Vector3::from(v0).extend(v1))
            .collect(),
    ));
    let mut part1 = part0.cut(t);
    part1.transform_control_points(|vec| *vec *= w);
    prop_assert_near!(part0.back(), part1.front());
    concat_random_test(&part0, &part1, 10)
        .map_err(|error| TestCaseError::fail(format!("curves concatenate: {error:?}")))
}

proptest! {
    #[test]
    fn concat_positive_test(
        v0 in prop::array::uniform8(prop::array::uniform3(-10f64..10f64)),
        v1 in prop::array::uniform8(0.5f64..=10f64),
        // Strictly INTERIOR. `cut` at a domain end leaves one piece empty, and
        // the test's premise -- that the two pieces still meet, `part0.back()`
        // against `part1.front()` -- has no meaning when one of them has no
        // back. proptest shrank to exactly `t = 0.0`.
        t in 1e-3f64..=1.0f64 - 1e-3f64,
        w in -10f64..=10f64,
    ) {
        exec_concat_positive_test(v0, v1, t, w)?;
    }
}

#[test]
fn test_parameter_division() {
    let knot_vec = KnotVector::uniform_knot(2, 3);
    let control_points = vec![
        Vector4::new(0.0, 0.0, 0.0, 1.0),
        Vector4::new(2.0, 0.0, 0.0, 2.0),
        Vector4::new(0.0, 3.0, 0.0, 3.0),
        Vector4::new(0.0, 0.0, 2.0, 2.0),
        Vector4::new(1.0, 1.0, 1.0, 1.0),
    ];
    let curve = NurbsCurve::new(BsplineCurve::new_unchecked(knot_vec, control_points));
    let tol = 0.01;
    let (div, pts) = curve.parameter_division(curve.range_tuple(), tol * 0.5);
    let knot_vec = curve.knot_vector();
    assert_eq!(knot_vec[0], div[0]);
    assert_eq!(knot_vec.range_length(), div.last().unwrap() - div[0]);
    for i in 1..div.len() {
        let pt0 = curve.evaluate(div[i - 1]);
        assert_eq!(pt0, pts[i - 1]);
        let pt1 = curve.evaluate(div[i]);
        assert_eq!(pt1, pts[i]);
        let value_middle = pt0.midpoint(pt1);
        let param_middle = curve.evaluate(f64::midpoint(div[i - 1], div[i]));
        let dist = value_middle.distance(param_middle);
        assert!(dist < tol, "large distance: {dist}");
    }
}

#[test]
fn rational_linear_bezier_derivatives_match_closed_form_above_polynomial_degree() {
    // x(t) = 2t/(1+t), y(t) = 4t/(1+t).
    let curve = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(1),
        vec![Vector3::new(0.0, 0.0, 1.0), Vector3::new(2.0, 4.0, 2.0)],
    ));
    for t in [0.0_f64, 0.125, 0.5, 0.875, 1.0] {
        let derivatives = curve.derivatives(7, t);
        let (point, tangent) = curve.evaluate_with_first_derivative(t);
        let (point2, tangent2, curvature) = curve.evaluate_with_second_derivatives(t);
        let x = 2.0 * t / (1.0 + t);
        assert_near!(curve.evaluate(t), Point2::new(x, 2.0 * x));
        assert_near!(point, Point2::new(x, 2.0 * x));
        assert_near!(point2, Point2::new(x, 2.0 * x));
        assert_near!(derivatives[0], Vector2::new(x, 2.0 * x));
        let mut factorial = 1.0;
        for n in 1..=7_i32 {
            factorial *= f64::from(n);
            let dx = 2.0 * factorial * (-1.0_f64).powi(n + 1) / (1.0 + t).powi(n + 1);
            let expected = Vector2::new(dx, 2.0 * dx);
            assert!(
                (derivatives[usize::try_from(n).expect("positive rank")] - expected).magnitude()
                    < 1e-10 * expected.magnitude().max(1.0)
            );
            if n == 1 {
                assert_near!(curve.derivative(t), expected);
                assert_near!(tangent, expected);
                assert_near!(tangent2, expected);
            }
            if n == 2 {
                assert_near!(curve.derivative_2(t), expected);
                assert_near!(curvature, expected);
            }
        }
    }
}
