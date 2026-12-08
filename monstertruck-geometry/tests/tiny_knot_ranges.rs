use monstertruck_geometry::prelude::*;

fn tiny_curve() -> std::result::Result<BsplineCurve<Point3>, Error> {
    let a = 0.006_289_815_176_407_898;
    let b = 0.006_290_495_768_656_085;
    BsplineCurve::new(
        KnotVector::from(vec![a, a, a, a, b, b, b, b]),
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.5, 0.0),
            Point3::new(2.0, -0.5, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ],
    )
}

#[test]
fn sub_tolerance_knot_range_is_not_zero_range() -> std::result::Result<(), Error> {
    let curve = tiny_curve()?;
    let (a, b) = curve.range_tuple();
    assert!(b - a < KERNEL_EPSILON);
    for fraction in [0.0, 0.17, 0.5, 0.83, 1.0] {
        let point = curve.evaluate(f64::mul_add(b - a, fraction, a));
        assert!(point.x.is_finite() && point.y.is_finite() && point.z.is_finite());
    }
    Ok(())
}

#[test]
fn knot_normalization_preserves_tiny_range_curve_geometry() -> std::result::Result<(), Error> {
    let curve = tiny_curve()?;
    let (a, b) = curve.range_tuple();
    let mut normalized = curve.clone();
    normalized.knot_normalize();
    for fraction in [0.0, 0.13, 0.37, 0.71, 1.0] {
        let before = curve.evaluate(f64::mul_add(b - a, fraction, a));
        let after = normalized.evaluate(fraction);
        assert!(
            before.distance(after) <= 1.0e-10,
            "{fraction}: {before:?} != {after:?}"
        );
    }
    Ok(())
}

#[test]
fn sub_tolerance_surface_knot_ranges_are_valid() {
    let ua = 3.0;
    let ub = 3.0 + 4.0e-7;
    let va = -2.0;
    let vb = -2.0 + 7.0e-7;
    let surface = BsplineSurface::new(
        (
            KnotVector::from(vec![ua, ua, ub, ub]),
            KnotVector::from(vec![va, va, vb, vb]),
        ),
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
    )
    .expect("finite nonzero surface parameter intervals are valid");
    let point = surface.evaluate(f64::midpoint(ua, ub), f64::midpoint(va, vb));
    assert!(point.distance(Point3::new(0.5, 0.5, 0.0)) <= 1.0e-8);
}

#[test]
fn exactly_zero_knot_range_is_still_rejected() {
    let knots = KnotVector::from(vec![1.0, 1.0, 1.0, 1.0]);
    let points = vec![Point3::origin(), Point3::new(1.0, 0.0, 0.0)];
    assert!(matches!(
        BsplineCurve::new(knots, points),
        Err(Error::ZeroRange)
    ));
}

#[test]
fn exact_multiplicity_and_compression_preserve_close_distinct_knots() {
    let a = 0.25_f64;
    let b = a + 1.0e-12;
    let c = b + 1.0e-12;
    let original = vec![a, a, a, b, c, 0.75, 1.0, 1.0, 1.0];
    let knots = KnotVector::from(original.clone());
    assert_eq!(knots.multiplicity(0), 3);
    assert_eq!(knots.multiplicity(3), 1);
    assert_eq!(knots.multiplicity(4), 1);
    let (distinct, counts) = knots.to_single_multi();
    assert_eq!(counts, vec![3, 1, 1, 1, 3]);
    let restored = KnotVector::from_single_multi(distinct, counts).unwrap();
    assert!(
        restored
            .iter()
            .map(|knot| knot.to_bits())
            .eq(original.iter().map(|knot| knot.to_bits()))
    );
    let zero = KnotVector::from(vec![-0.0, 0.0, 1.0]);
    assert_eq!(zero.multiplicity(0), 2);
    assert_eq!(zero.to_single_multi().1, vec![2, 1]);
}

#[test]
fn short_parameter_span_knot_insertion_and_cut_preserve_geometry() -> std::result::Result<(), Error>
{
    let curve = tiny_curve()?;
    let (a, b) = curve.range_tuple();
    let first = f64::mul_add(b - a, 0.25, a);
    let second = f64::mul_add(b - a, 0.5, a);
    let mut left = curve.clone();
    left.add_knot(first);
    left.add_knot(second);
    let right = left.cut(second);
    assert_eq!(left.range_tuple().1.to_bits(), second.to_bits());
    assert_eq!(right.range_tuple().0.to_bits(), second.to_bits());
    for i in 0..=32 {
        let t = a + (b - a) * f64::from(i) / 32.0;
        let split = if t <= second { &left } else { &right };
        assert!(
            curve.evaluate(t).distance(split.evaluate(t)) < 1.0e-8,
            "{t:?}"
        );
    }
    Ok(())
}

#[test]
fn checked_knot_domains_reject_empty_bases_and_invalid_values() {
    let knots = KnotVector::bezier_knot(2);
    for degree in [knots.len() - 1, usize::MAX] {
        assert_eq!(
            knots.try_bspline_basis_functions(degree, 0, 0.5),
            Err(Error::TooLargeDegree(knots.len(), degree))
        );
        assert_eq!(
            knots.maximum_points(degree),
            Err(Error::TooLargeDegree(knots.len(), degree))
        );
    }
    assert_eq!(
        knots.try_bspline_basis_functions(2, 0, f64::NAN),
        Err(Error::NonFiniteParameter)
    );
    assert_eq!(
        KnotVector::try_from(vec![0.0, f64::NAN]),
        Err(Error::NonFiniteKnotDomain)
    );
    assert_eq!(
        KnotVector::try_from(vec![1.0, 0.0]),
        Err(Error::NotSortedVector)
    );
    let huge = KnotVector::from(vec![-f64::MAX, f64::MAX]);
    assert_eq!(
        huge.try_bspline_basis_functions(0, 0, 0.0),
        Err(Error::NonFiniteKnotDomain)
    );
    for multiplicities in [vec![2], vec![2, 0], vec![usize::MAX, 1]] {
        assert_eq!(
            KnotVector::from_single_multi(vec![0.0, 1.0], multiplicities),
            Err(Error::InvalidKnotMultiplicities)
        );
    }
}

#[test]
fn subnormal_nonzero_interval_has_finite_basis_and_normalization() -> std::result::Result<(), Error>
{
    let unit = f64::from_bits(1);
    let mut knots = KnotVector::try_from(vec![0.0, 0.0, 4.0 * unit, 4.0 * unit])?;
    let basis = knots.try_bspline_basis_functions(1, 0, 2.0 * unit)?;
    assert_eq!(basis.to_full_values(), vec![0.5, 0.5]);
    knots.try_normalize()?;
    assert_eq!(knots, KnotVector::bezier_knot(1));
    Ok(())
}

#[test]
fn checked_constructors_and_fits_reject_nonfinite_knots() {
    let invalid = KnotVector::from(vec![0.0, 0.0, 1.0, f64::INFINITY]);
    let points = vec![Point3::origin(), Point3::new(1.0, 0.0, 0.0)];
    assert!(matches!(
        BsplineCurve::new(invalid.clone(), points.clone()),
        Err(Error::NonFiniteKnotDomain)
    ));
    let samples = [(0.0, points[0]), (1.0, points[1])];
    assert!(matches!(
        BsplineCurve::least_square(invalid.clone(), 1, &samples),
        Err(Error::NonFiniteKnotDomain)
    ));
    let net = vec![points.clone(), points];
    assert!(matches!(
        BsplineSurface::new((invalid, KnotVector::bezier_knot(1)), net),
        Err(Error::NonFiniteKnotDomain)
    ));
}
