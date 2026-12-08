use monstertruck_geometry::prelude::*;
use proptest::prelude::*;
type PResult = std::result::Result<(), TestCaseError>;

fn exec_compatible_with_bspcurve(ycoords: [f64; 7], mat: [f64; 9]) -> PResult {
    const N: u32 = 100;
    let knot_vec = KnotVector::uniform_knot(3, 4);
    let control_points: Vec<Point3> = ycoords
        .into_iter()
        .enumerate()
        .map(|(i, y)| {
            Point3::new(
                f64::from(u32::try_from(i).expect("fixture index fits u32")),
                y,
                0.0,
            )
        })
        .collect();
    let mut curve = BsplineCurve::new_unchecked(knot_vec, control_points);
    let mut processor = Processor::new(curve.clone());
    let mat = *<&Matrix3>::from(&mat);
    prop_assume!(!mat.determinant().so_small(), "omitted: {:?}", mat);

    curve.transform_by(mat);
    processor.transform_by(mat);
    prop_assert_eq!(curve.parameter_range(), processor.parameter_range());

    for i in 0..=N {
        let t = f64::from(i) / f64::from(N);
        prop_assert_near!(ParametricCurve::evaluate(&curve, t), processor.evaluate(t));
        prop_assert_near!(
            ParametricCurve::derivative(&curve, t),
            processor.derivative(t)
        );
        prop_assert_near!(
            ParametricCurve::derivative_2(&curve, t),
            processor.derivative_2(t)
        );
    }

    curve.invert();
    processor.invert();
    prop_assert_eq!(curve.parameter_range(), processor.parameter_range());
    for i in 0..=N {
        let t = f64::from(i) / f64::from(N);
        prop_assert_near!(ParametricCurve::evaluate(&curve, t), processor.evaluate(t));
        prop_assert_near!(
            ParametricCurve::derivative(&curve, t),
            processor.derivative(t)
        );
        prop_assert_near!(
            ParametricCurve::derivative_2(&curve, t),
            processor.derivative_2(t)
        );
    }
    Ok(())
}

proptest! {
    #[test]
    fn compatible_with_bspcurve(
        ycoords in prop::array::uniform7(-10f64..10f64),
        mat in prop::array::uniform9(-2f64..2f64),
    ) {
        exec_compatible_with_bspcurve(ycoords, mat)?;
    }
}

fn exec_compatible_with_bspsurface(
    ycoords: &[[f64; 7]; 7],
    mat: [f64; 9],
    (u, v): (f64, f64),
) -> PResult {
    let knot_vec = KnotVector::uniform_knot(3, 4);
    let knot_vecs = (knot_vec.clone(), knot_vec);
    let control_points: Vec<Vec<Point3>> = ycoords
        .iter()
        .enumerate()
        .map(|(i, arr)| {
            arr.iter()
                .copied()
                .enumerate()
                .map(|(j, y)| {
                    Point3::new(
                        f64::from(u32::try_from(i).expect("fixture index fits u32")),
                        f64::from(u32::try_from(j).expect("fixture index fits u32")),
                        y,
                    )
                })
                .collect()
        })
        .collect();

    let mut surface = BsplineSurface::new_unchecked(knot_vecs, control_points);
    let mut processor = Processor::new(surface.clone());
    let mat = *<&Matrix3>::from(&mat);
    prop_assume!(!mat.determinant().so_small(), "omitted: {:?}", mat);

    surface.transform_by(mat);
    processor.transform_by(mat);
    assert_eq!(surface.range_tuple(), processor.range_tuple());

    for invert in [false, true] {
        if invert {
            surface.swap_axes();
            processor.invert();
            prop_assert_eq!(surface.range_tuple(), processor.range_tuple());
        }
        prop_assert_near!(
            ParametricSurface::evaluate(&surface, u, v),
            processor.evaluate(u, v)
        );
        prop_assert_near!(surface.derivative_u(u, v), processor.derivative_u(u, v));
        prop_assert_near!(surface.derivative_v(u, v), processor.derivative_v(u, v));
        prop_assert_near!(surface.derivative_uu(u, v), processor.derivative_uu(u, v));
        prop_assert_near!(surface.derivative_uv(u, v), processor.derivative_uv(u, v));
        prop_assert_near!(surface.derivative_vv(u, v), processor.derivative_vv(u, v));
        prop_assert_near!(surface.normal(u, v), processor.normal(u, v));
    }
    Ok(())
}

proptest! {
    #[test]
    fn compatible_with_bspsurface(
        ycoords in prop::array::uniform7(prop::array::uniform7(-10f64..10f64)),
        mat in prop::array::uniform9(-2f64..2f64),
        (u, v) in (0f64..=1f64, 0f64..=1f64),
    ) {
        exec_compatible_with_bspsurface(&ycoords, mat, (u, v))?;
    }
}
