#![expect(
    clippy::too_many_arguments,
    reason = "STEP fixture constructors mirror schema entities with many independent fields"
)]

use monstertruck_geometry::prelude as truck;
use monstertruck_io::step::{
    load::{step_geometry::*, *},
    save::*,
};
use proptest::{
    test_runner::{TestCaseError, TestCaseResult},
    *,
};
use std::{f64::consts::PI, str::FromStr};
use step_p21::{ast::DataSection, tables::*};

fn float_to_str(x: f64) -> String {
    if f64::abs(x) < 1.0e-6 {
        "0.0".to_string()
    } else if f64::abs(x) < 1.0e-2 && x != 0.0 {
        format!("{x:.7E}")
    } else {
        format!("{x:?}")
    }
}

/// create uniform unit vector from [0.0f64..1.0f64; 2]
fn dir_from_array(arr: [f64; 2]) -> Vector3 {
    let z = 2.0f64.mul_add(arr[1], -1.0);
    let theta = 2.0 * PI * arr[0];
    let r = f64::sqrt(f64::max(z.mul_add(-z, 1.0), 0.0));
    Vector3::new(r * f64::cos(theta), r * f64::sin(theta), z)
}

fn step_to_entity<THolder>(step_str: &str) -> std::result::Result<THolder::Owned, TestCaseError>
where
    THolder: Holder<Table = Table>,
    Table: EntityTable<THolder>, {
    let data_section = DataSection::from_str(step_str)
        .map_err(|error| TestCaseError::fail(format!("STEP fixture parse: {error:?}")))?;
    let table = Table::from_data_section(&data_section);
    EntityTable::<THolder>::get_owned(&table, 1)
        .map_err(|error| TestCaseError::fail(format!("STEP fixture entity: {error:?}")))
}

fn exec_test_near<THolder, T>(ans: T, step_str: &str) -> TestCaseResult
where
    THolder: Holder<Table = Table>,
    Table: EntityTable<THolder>,
    T: for<'a> From<&'a THolder::Owned> + std::fmt::Debug + Tolerance, {
    let entity = step_to_entity(step_str)?;
    let res = T::from(&entity);
    assert_near!(res, ans);
    Ok(())
}

fn exec_cartesian_point(coord: [f64; 3]) -> TestCaseResult {
    let pt = Point2::new(coord[0], coord[1]);
    exec_test_near::<CartesianPointHolder, Point2>(
        pt,
        &format!(
            "DATA;{}ENDSEC;",
            monstertruck_io::step::save::StepDisplay::new(pt, 1)
        ),
    );
    let pt = Point3::from(coord);
    exec_test_near::<CartesianPointHolder, Point3>(
        pt,
        &format!(
            "DATA;{}ENDSEC;",
            monstertruck_io::step::save::StepDisplay::new(pt, 1)
        ),
    );
    Ok(())
}

proptest! {
    #[test]
    fn cartesian_point(coord in array::uniform3(-100.0f64..100.0f64)) {
        exec_cartesian_point(coord)?;
    }
}

fn exec_direction(dir_array: [f64; 2]) -> TestCaseResult {
    let theta = 2.0 * PI * dir_array[0];
    let vec = Vector2::new(f64::cos(theta), f64::sin(theta));
    exec_test_near::<DirectionHolder, Vector2>(
        vec,
        &format!(
            "DATA;#1 = DIRECTION('', ({}, {}));ENDSEC;",
            float_to_str(vec[0]),
            float_to_str(vec[1])
        ),
    );
    let vec = dir_from_array(dir_array);
    exec_test_near::<DirectionHolder, Vector3>(
        vec,
        &format!(
            "DATA;#1 = DIRECTION('', ({}, {}, {}));ENDSEC;",
            float_to_str(vec[0]),
            float_to_str(vec[1]),
            float_to_str(vec[2])
        ),
    );
    Ok(())
}

proptest! {
    #[test]
    fn direction(dir_array in array::uniform2(0.0f64..1.0)) {
        exec_direction(dir_array)?;
    }
}

fn exec_vector(elem: [f64; 3]) -> TestCaseResult {
    let vec = Vector2::new(elem[0], elem[1]);
    exec_test_near::<VectorHolder, Vector2>(
        vec,
        &format!("DATA;{}ENDSEC;", StepDisplay::new(vec, 1)),
    );
    let vec = Vector3::from(elem);
    exec_test_near::<VectorHolder, Vector3>(
        vec,
        &format!("DATA;{}ENDSEC;", StepDisplay::new(vec, 1)),
    );
    Ok(())
}

proptest! {
    #[test]
    fn vector(elem in array::uniform3(-100.0f64..100.0f64)) {
        exec_vector(elem)?;
    }
}

fn exec_placement(org_coord: [f64; 3]) -> TestCaseResult {
    let org = Point2::new(org_coord[0], org_coord[1]);
    exec_test_near::<PlacementHolder, Point2>(
        org,
        &format!(
            "DATA;#1 = PLACEMENT('', #2);{}ENDSEC;",
            StepDisplay::new(org, 2)
        ),
    );
    let org = Point3::from(org_coord);
    exec_test_near::<PlacementHolder, Point3>(
        org,
        &format!(
            "DATA;#1 = PLACEMENT('', #2);{}ENDSEC;",
            StepDisplay::new(org, 2)
        ),
    );
    Ok(())
}

proptest! {
    #[test]
    fn placement(org_coord in array::uniform3(-100.0f64..100.0f64)) {
        exec_placement(org_coord)?;
    }
}

fn exec_axis1_placement(org_coord: [f64; 3], dir_array: [f64; 2]) -> TestCaseResult {
    let p = Point2::new(org_coord[0], org_coord[1]);
    let theta = 2.0 * PI * dir_array[0];
    let dir = Vector2::new(f64::cos(theta), f64::sin(theta));
    let step_str = format!(
        "DATA;#1 = AXIS1_PLACEMENT('', #2, #3);{}{}ENDSEC;",
        StepDisplay::new(p, 2),
        StepDisplay::new(VectorAsDirection(dir), 3)
    );
    let placement = step_to_entity::<Axis1PlacementHolder>(&step_str)?;
    assert_near!(p, Point2::from(&placement.location));
    assert_near!(dir, placement.direction().truncate());

    let p = Point3::from(org_coord);
    let dir = dir_from_array(dir_array);
    let step_str = format!(
        "DATA;#1 = AXIS1_PLACEMENT('', #2, #3);{}{}ENDSEC;",
        StepDisplay::new(p, 2),
        StepDisplay::new(VectorAsDirection(dir), 3)
    );
    let placement = step_to_entity::<Axis1PlacementHolder>(&step_str)?;
    assert_near!(p, Point3::from(&placement.location));
    assert_near!(dir, placement.direction());
    Ok(())
}

proptest! {
    #[test]
    fn axis1_placement(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0),
    ) {
        exec_axis1_placement(org_coord, dir_array)?;
    }
}

fn exec_axis2_placement2d(org_coord: [f64; 2], theta: f64) -> TestCaseResult {
    let origin = Point2::from(org_coord);
    let dir = Vector2::new(f64::cos(theta), f64::sin(theta));
    let step_str = format!(
        "DATA;#1 = AXIS2_PLACEMENT_2D('', #2, #3);{}{}ENDSEC;",
        StepDisplay::new(origin, 2),
        StepDisplay::new(VectorAsDirection(dir), 3),
    );
    let placement = step_to_entity::<Axis2Placement2dHolder>(&step_str)?;
    let res: Matrix3 = (&placement).into();
    let n = Vector2::new(-dir.y, dir.x);
    let ans = Matrix3::from_cols(dir.extend(0.0), n.extend(0.0), origin.to_vec().extend(1.0));
    assert_near!(res, ans);
    Ok(())
}

proptest! {
    #[test]
    fn axis2_placement_2d(
        org_coord in array::uniform2(-100.0f64..100.0f64),
        theta in 0.0f64..2.0 * PI,
    ) {
        exec_axis2_placement2d(org_coord, theta)?;
    }
}

fn exec_axis2_placement3d(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let step_str = format!(
        "DATA;#1 = AXIS2_PLACEMENT_3D('', #2, #3, #4);{}{}{}ENDSEC;",
        StepDisplay::new(origin, 2),
        StepDisplay::new(VectorAsDirection(axis), 3),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 4),
    );
    let placement = step_to_entity::<Axis2Placement3dHolder>(&step_str)?;
    let res: Matrix4 = (&placement).into();
    let ans = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    assert_near!(res, ans);
    Ok(())
}

proptest! {
    #[test]
    fn axis2_placement_3d(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0f64),
        ref_dir_array in array::uniform2(0.0f64..1.0f64),
    ) {
        exec_axis2_placement3d(org_coord, dir_array, ref_dir_array)?;
    }
}

fn exec_line(org_coord: [f64; 3], vec_elem: [f64; 3]) -> TestCaseResult {
    let p = Point3::from(org_coord);
    let v = Vector3::from(vec_elem);
    let q = p + v;
    let step_str = format!(
        "DATA;#1 = LINE('', #2, #3);{}{}ENDSEC;",
        StepDisplay::new(p, 2),
        StepDisplay::new(v, 3),
    );
    let line = step_to_entity::<LineHolder>(&step_str)?;
    let res: truck::Line<Point3> = (&line).into();
    let ans = truck::Line(p, q);
    assert_near!(res.0, ans.0);
    assert_near!(res.1, ans.1);
    Ok(())
}

proptest! {
    #[test]
    fn line(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        vec_elem in array::uniform3(-100.0f64..100.0f64),
    ) {
        exec_line(org_coord, vec_elem)?;
    }
}

fn exec_polyline(length: usize, coords: Vec<[f64; 3]>) -> TestCaseResult {
    let p = coords
        .into_iter()
        .take(length)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let point_displays = p
        .iter()
        .enumerate()
        .map(|(idx, p)| StepDisplay::new(p, 2 + idx).to_string())
        .collect::<Vec<_>>()
        .concat();
    let index_slice = (0..length).map(|idx| 2 + idx);
    let step_str = format!(
        "DATA;#1 = POLYLINE('', {});{}ENDSEC;",
        IndexSliceDisplay(index_slice),
        point_displays
    );
    let polyline = step_to_entity::<PolylineHolder>(&step_str)?;
    let tpoly: PolylineCurve<Point3> = (&polyline).into();
    let res = tpoly.0;
    let ans = p;
    assert_eq!(res.len(), ans.len());
    res.into_iter()
        .zip(ans)
        .for_each(|(p, q)| assert_near!(p, q));
    Ok(())
}

proptest! {
    #[test]
    fn polyline(
        length in 2usize..100,
        coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 100)
    ) {
        exec_polyline(length, coords)?;
    }
}

/// Compare the complete underlying spline representation, not merely the
/// shape it evaluates to. Both polynomial and weighted NURBS STEP loaders
/// must preserve knot placement and each homogeneous control point.
fn assert_bspline_curve_data_near<P: Tolerance>(
    decoded: &BsplineCurve<P>,
    expected: &BsplineCurve<P>,
) {
    assert_eq!(decoded.knot_vector().len(), expected.knot_vector().len());
    assert_eq!(
        decoded.control_points().len(),
        expected.control_points().len()
    );
    decoded
        .knot_vector()
        .iter()
        .zip(expected.knot_vector())
        .for_each(|(a, b)| assert_near!(a, b));
    decoded
        .control_points()
        .iter()
        .zip(expected.control_points())
        .for_each(|(a, b)| assert_near!(a, b));
}

/// Decode a rational STEP curve and assert that every homogeneous control
/// point and knot survives its subtype's representation unchanged.
fn assert_nurbs_curve_step_data_near(
    step_str: &str,
    expected: &NurbsCurve<Vector4>,
) -> TestCaseResult {
    let parsed = step_to_entity::<RationalBsplineCurveHolder>(step_str)?;
    let decoded: NurbsCurve<Vector4> = (&parsed)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    assert_bspline_curve_data_near(decoded.non_rationalized(), expected.non_rationalized());
    Ok(())
}

fn exec_b_spline_curve_with_knots(
    knot_len: usize,
    knot_incrs: Vec<f64>,
    knot_mults: Vec<usize>,
    degree: usize,
    ctrlpt_coords: Vec<[f64; 3]>,
) -> TestCaseResult {
    let mut s = 0.0;
    let vec = knot_mults
        .into_iter()
        .take(knot_len)
        .zip(knot_incrs)
        .flat_map(|(m, x)| {
            s += x;
            std::iter::repeat_n(s, m)
        })
        .collect::<Vec<f64>>();
    let knots = KnotVector::from(vec);
    let cps = ctrlpt_coords
        .into_iter()
        .take(knots.len() - degree - 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let bsp = BsplineCurve::new_unchecked(knots, cps);
    let step_str = format!("DATA;{}ENDSEC;", StepDisplay::new(&bsp, 1));
    let bsp_step = step_to_entity::<BsplineCurveWithKnotsHolder>(&step_str)?;
    let res: BsplineCurve<Point3> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    assert_bspline_curve_data_near(&res, &bsp);
    Ok(())
}

proptest! {
    #[test]
    fn b_spline_curve_with_knots(
        knot_len in 7usize..20,
        knot_incrs in collection::vec(1.0e-3f64..100.0f64, 20),
        knot_mults in collection::vec(1usize..4usize, 20),
        degree in 2usize..6,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 80),
    ) {
        exec_b_spline_curve_with_knots(knot_len, knot_incrs, knot_mults, degree, ctrlpt_coords)?;
    }
}

fn fixture_scalar(value: usize) -> std::result::Result<f64, TestCaseError> {
    monstertruck_core::scalar::exact_usize_to_f64(value)
        .ok_or_else(|| TestCaseError::fail("fixture integer is not exactly representable"))
}

fn uniform_fixture_knots(
    count: usize,
    degree: usize,
) -> std::result::Result<KnotVector, TestCaseError> {
    let degree = fixture_scalar(degree)?;
    let values = (0..count)
        .map(|index| Ok(fixture_scalar(index)? - degree))
        .collect::<std::result::Result<Vec<_>, TestCaseError>>()?;
    Ok(KnotVector::from(values))
}

fn step_bsp_curve_ctrls(points: &[Point3]) -> (String, String) {
    (
        IndexSliceDisplay((0..points.len()).map(|i| 2 + i)).to_string(),
        points
            .iter()
            .enumerate()
            .map(|(i, p)| StepDisplay::new(*p, i + 2).to_string())
            .collect::<Vec<_>>()
            .concat(),
    )
}

/// Materialize the shared STEP control-point and weight fields while
/// preserving each rational subtype's distinct entity components/order.
fn step_rational_curve_ctrls(
    points: &[Point3],
    weights: &mut Vec<f64>,
) -> (String, String, String) {
    weights.truncate(points.len());
    let (indices, points) = step_bsp_curve_ctrls(points);
    (indices, points, SliceDisplay(&*weights).to_string())
}

fn exec_bezier_curve(degree: usize, ctrlpt_coords: Vec<[f64; 3]>) -> TestCaseResult {
    let points = ctrlpt_coords
        .into_iter()
        .take(degree + 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let (step_cps_indices, step_cps) = step_bsp_curve_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = BEZIER_CURVE('', {degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U.);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<BezierCurveHolder>(&step_str)?;
    let res: BsplineCurve<Point3> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let ans = BsplineCurve::new_unchecked(KnotVector::bezier_knot(degree), points);
    assert_bspline_curve_data_near(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn bezier_curve(
        degree in 1usize..6,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 6),
    ) {
        exec_bezier_curve(degree, ctrlpt_coords)?;
    }
}

fn exec_quasi_uniform_curve(
    degree: usize,
    division: usize,
    ctrlpt_coords: Vec<[f64; 3]>,
) -> TestCaseResult {
    let mut knots = KnotVector::uniform_knot(degree, division);
    knots.transform(fixture_scalar(division)?, 0.0);
    let points = ctrlpt_coords
        .into_iter()
        .take(knots.len() - degree - 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let (step_cps_indices, step_cps) = step_bsp_curve_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = QUASI_UNIFORM_CURVE('', {degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U.);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<QuasiUniformCurveHolder>(&step_str)?;
    let res: BsplineCurve<Point3> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let ans = BsplineCurve::new_unchecked(knots, points);
    assert_bspline_curve_data_near(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn quasi_uniform_curve(
        degree in 1usize..4,
        division in 3usize..5,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 20),
    ) {
        exec_quasi_uniform_curve(degree, division, ctrlpt_coords)?;
    }
}

fn exec_uniform_curve(
    degree: usize,
    knot_len: usize,
    ctrlpt_coords: Vec<[f64; 3]>,
) -> TestCaseResult {
    let knots = uniform_fixture_knots(knot_len, degree)?;
    let points = ctrlpt_coords
        .into_iter()
        .take(knot_len - degree - 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let (step_cps_indices, step_cps) = step_bsp_curve_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = UNIFORM_CURVE('', {degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U.);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<UniformCurveHolder>(&step_str)?;
    let res: BsplineCurve<Point3> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let ans = BsplineCurve::new_unchecked(knots, points);
    assert_bspline_curve_data_near(&res, &ans);
    Ok(())
}

proptest! {
   #[test]
    fn uniform_curve(
        degree in 1usize..4,
        knot_len in 6usize..10,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 40),
    ) {
        exec_uniform_curve(degree, knot_len, ctrlpt_coords)?;
    }
}

fn exec_nurbs_curve_b_spline_with_knots(
    knot_len: usize,
    knot_incrs: Vec<f64>,
    knot_mults: Vec<usize>,
    mut weights: Vec<f64>,
    degree: usize,
    ctrlpt_coords: Vec<[f64; 3]>,
) -> TestCaseResult {
    let mut s = 0.0;
    let vec = knot_mults
        .into_iter()
        .take(knot_len)
        .zip(knot_incrs)
        .flat_map(|(m, x)| {
            s += x;
            std::iter::repeat_n(s, m)
        })
        .collect::<Vec<f64>>();
    let knots = KnotVector::from(vec);
    let cps = ctrlpt_coords
        .into_iter()
        .take(knots.len() - degree - 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    weights.truncate(cps.len());
    let bsp = BsplineCurve::new_unchecked(knots, cps);
    let nurbs = NurbsCurve::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    let step_str = format!("DATA;{}ENDSEC;", StepDisplay::new(&nurbs, 1));
    assert_nurbs_curve_step_data_near(&step_str, &nurbs)?;
    Ok(())
}

proptest! {
    #[test]
    fn nurbs_curve_b_spline_curve_with_knots(
        knot_len in 7usize..20,
        knot_incrs in collection::vec(1.0e-3f64..100.0f64, 20),
        knot_mults in collection::vec(1usize..4usize, 20),
        weights in collection::vec(0.01f64..100.0, 80),
        degree in 2usize..6,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 80),
    ) {
        exec_nurbs_curve_b_spline_with_knots(knot_len, knot_incrs, knot_mults, weights, degree, ctrlpt_coords)?;
    }
}

fn exec_nurbs_curve_bezier_curve(
    degree: usize,
    ctrlpt_coords: Vec<[f64; 3]>,
    mut weights: Vec<f64>,
) -> TestCaseResult {
    let points = ctrlpt_coords
        .into_iter()
        .take(degree + 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let (step_cps_indices, step_cps, weights_display) =
        step_rational_curve_ctrls(&points, &mut weights);
    let step_str = format!(
        "DATA;
#1 = (
    BEZIER_CURVE()
    BOUNDED_CURVE()
    B_SPLINE_CURVE({degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U.)
    CURVE()
    GEOMETRIC_REPRESENTATION_ITEM()
    RATIONAL_B_SPLINE_CURVE({weights_display})
    REPRESENTATION_ITEM('')
);
{step_cps}ENDSEC;"
    );
    let bsp = BsplineCurve::new_unchecked(KnotVector::bezier_knot(degree), points);
    let ans = NurbsCurve::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    assert_nurbs_curve_step_data_near(&step_str, &ans)?;
    Ok(())
}

proptest! {
    #[test]
    fn nurbs_curve_bezier_curve(
        degree in 1usize..6,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 6),
        weights in collection::vec(0.01f64..100.0, 6),
    ) {
        exec_nurbs_curve_bezier_curve(degree, ctrlpt_coords, weights)?;
    }
}

fn exec_nurbs_curve_quasi_uniform_curve(
    degree: usize,
    division: usize,
    ctrlpt_coords: Vec<[f64; 3]>,
    mut weights: Vec<f64>,
) -> TestCaseResult {
    let mut knots = KnotVector::uniform_knot(degree, division);
    knots.transform(fixture_scalar(division)?, 0.0);
    let points = ctrlpt_coords
        .into_iter()
        .take(knots.len() - degree - 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let (step_cps_indices, step_cps, weights_display) =
        step_rational_curve_ctrls(&points, &mut weights);
    let step_str = format!(
        "DATA;
#1 = (
    BOUNDED_CURVE()
    B_SPLINE_CURVE({degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U.)
    CURVE()
    GEOMETRIC_REPRESENTATION_ITEM()
    QUASI_UNIFORM_CURVE()
    RATIONAL_B_SPLINE_CURVE({weights_display})
    REPRESENTATION_ITEM('')
);
{step_cps}ENDSEC;"
    );
    let bsp = BsplineCurve::new_unchecked(knots, points);
    let ans = NurbsCurve::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    assert_nurbs_curve_step_data_near(&step_str, &ans)?;
    Ok(())
}

proptest! {
    #[test]
    fn nurbs_curve_quasi_uniform_curve(
        degree in 1usize..4,
        division in 3usize..5,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 20),
        weights in collection::vec(0.01f64..100.0, 20),
    ) {
        exec_nurbs_curve_quasi_uniform_curve(degree, division, ctrlpt_coords, weights)?;
    }
}

fn exec_nurbs_curve_uniform_curve(
    degree: usize,
    knot_len: usize,
    ctrlpt_coords: Vec<[f64; 3]>,
    mut weights: Vec<f64>,
) -> TestCaseResult {
    let knots = uniform_fixture_knots(knot_len, degree)?;
    let points = ctrlpt_coords
        .into_iter()
        .take(knot_len - degree - 1)
        .map(Point3::from)
        .collect::<Vec<_>>();
    let (step_cps_indices, step_cps, weights_display) =
        step_rational_curve_ctrls(&points, &mut weights);
    let step_str = format!(
        "DATA;
#1 = (
    BOUNDED_CURVE()
    B_SPLINE_CURVE({degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U.)
    CURVE()
    GEOMETRIC_REPRESENTATION_ITEM()
    RATIONAL_B_SPLINE_CURVE({weights_display})
    REPRESENTATION_ITEM('')
    UNIFORM_CURVE()
);
{step_cps}ENDSEC;"
    );
    let bsp = BsplineCurve::new_unchecked(knots, points);
    let ans = NurbsCurve::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    assert_nurbs_curve_step_data_near(&step_str, &ans)?;
    Ok(())
}

proptest! {
   #[test]
    fn nurbs_curve_uniform_curve(
        degree in 1usize..4,
        knot_len in 6usize..10,
        ctrlpt_coords in collection::vec(array::uniform3(-100.0f64..100.0f64), 40),
        weights in collection::vec(0.01f64..100.0, 40),
    ) {
        exec_nurbs_curve_uniform_curve(degree, knot_len, ctrlpt_coords, weights)?;
    }
}

fn exec_circle(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    radius: f64,
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let step_str = format!(
        "DATA; #1 = CIRCLE('', #2, {radius}); #2 = AXIS2_PLACEMENT_3D('', #3, #4, #5); {}{}{}ENDSEC;",
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_circle = step_to_entity::<CircleHolder>(&step_str)?;
    let ellipse: step_geometry::Ellipse<Point3, Matrix4> = (&step_circle)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let mat = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    (0..10).for_each(|i| {
        let t = 2.0 * PI * f64::from(i) / 10.0;
        let p = Point3::new(radius * f64::cos(t), radius * f64::sin(t), 0.0);
        assert_near!(ellipse.evaluate(t), mat.transform_point(p));
    });
    Ok(())
}

proptest! {
    #[test]
    fn circle(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0),
        ref_dir_array in array::uniform2(0.0f64..1.0),
        radius in 1.0e-2f64..100.0,
    ) {
        exec_circle(org_coord, dir_array, ref_dir_array, radius)?;
    }
}

fn exec_ellipse(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    radius: [f64; 2],
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let step_str = format!(
        "DATA; #1 = ELLIPSE('', #2, {}, {}); #2 = AXIS2_PLACEMENT_3D('', #3, #4, #5); {}{}{}ENDSEC;",
        FloatDisplay(radius[0]),
        FloatDisplay(radius[1]),
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_ellipse = step_to_entity::<EllipseHolder>(&step_str)?;
    let ellipse: step_geometry::Ellipse<Point3, Matrix4> = (&step_ellipse)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let mat = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    (0..10).for_each(|i| {
        let t = 2.0 * PI * f64::from(i) / 10.0;
        let p = Point3::new(radius[0] * f64::cos(t), radius[1] * f64::sin(t), 0.0);
        assert_near!(ellipse.evaluate(t), mat.transform_point(p));
    });
    Ok(())
}

proptest! {
    #[test]
    fn ellipse(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0),
        ref_dir_array in array::uniform2(0.0f64..1.0),
        radius in array::uniform2(1.0e-2f64..100.0),
    ) {
        exec_ellipse(org_coord, dir_array, ref_dir_array, radius)?;
    }
}

fn exec_hyperbola(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    radius: [f64; 2],
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let step_str = format!(
        "DATA; #1 = HYPERBOLA('', #2, {}, {}); #2 = AXIS2_PLACEMENT_3D('', #3, #4, #5); {}{}{}ENDSEC;",
        FloatDisplay(radius[0]),
        FloatDisplay(radius[1]),
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_hyperbola = step_to_entity::<HyperbolaHolder>(&step_str)?;
    let hyperbola: step_geometry::Hyperbola<Point3, Matrix4> = (&step_hyperbola)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let mat = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    (0..10).for_each(|i| {
        let t = 2.0 * f64::from(i) / 10.0 - 1.0;
        let p = Point3::new(radius[0] * f64::cosh(t), radius[1] * f64::sinh(t), 0.0);
        assert_near!(hyperbola.evaluate(t), mat.transform_point(p));
    });
    Ok(())
}

proptest! {
    #[test]
    fn hyperbola(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0),
        ref_dir_array in array::uniform2(0.0f64..1.0),
        radius in array::uniform2(1.0e-2f64..100.0),
    ) {
        exec_hyperbola(org_coord, dir_array, ref_dir_array, radius)?;
    }
}

fn exec_parabola(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    focal_dist: f64,
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let step_str = format!(
        "DATA; #1 = PARABOLA('', #2, {}); #2 = AXIS2_PLACEMENT_3D('', #3, #4, #5); {}{}{}ENDSEC;",
        FloatDisplay(focal_dist),
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_parabola = step_to_entity::<ParabolaHolder>(&step_str)?;
    let parabola: step_geometry::Parabola<Point3, Matrix4> = (&step_parabola)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let mat = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    (0..10).for_each(|i| {
        let t = 2.0 * f64::from(i) / 10.0 - 1.0;
        let p = Point3::new(focal_dist * t * t, focal_dist * 2.0 * t, 0.0);
        assert_near!(parabola.evaluate(t), mat.transform_point(p));
    });
    Ok(())
}

proptest! {
    #[test]
    fn parabola(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0),
        ref_dir_array in array::uniform2(0.0f64..1.0),
        focal_dist in 0.01f64..100.0,
    ) {
        exec_parabola(org_coord, dir_array, ref_dir_array, focal_dist)?;
    }
}

fn exec_plane(org_coord: [f64; 3], dir_array: [f64; 2], ref_dir_array: [f64; 2]) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let z = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let v = z.cross(ref_dir);
    prop_assume!(!v.so_small(), "degenerate generated frame");
    let y = v.normalize();
    let x = y.cross(z).normalize();
    let step_str = format!(
        "DATA;
#1 = PLANE('', #2);
#2 = AXIS2_PLACEMENT_3D('', #3, #4, #5);
{}{}{}ENDSEC;",
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(z), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_plane = step_to_entity::<PlaneHolder>(&step_str)?;
    let plane = truck::Plane::from(&step_plane);
    assert_near!(plane.origin(), origin);
    assert_near!(plane.axis_u(), x);
    assert_near!(plane.axis_v(), y);
    Ok(())
}

proptest! {
    #[test]
    fn plane(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0f64),
        ref_dir_array in array::uniform2(0.0f64..1.0f64),
    ) {
        exec_plane(org_coord, dir_array, ref_dir_array)?;
    }
}

fn exec_spherical_surface(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    radius: f64,
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let step_str = format!(
        "DATA;
#1 = SPHERICAL_SURFACE('', #2, {radius});
#2 = AXIS2_PLACEMENT_3D('', #3, #4, #5);
{}{}{}ENDSEC;",
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_sphere = step_to_entity::<ElementarySurfaceAnyHolder>(&step_str)?;
    let sphere: step_geometry::ElementarySurface = (&step_sphere)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let mat = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    (0..=10)
        .flat_map(move |i| (0..=10).map(move |j| (i, j)))
        .for_each(|(i, j)| {
            let u = 2.0 * PI * f64::from(i) / 10.0;
            let v = PI * f64::from(j) / 10.0 - PI / 2.0;
            let res = sphere.evaluate(u, v);
            let ans = mat.transform_point(Point3::new(
                radius * f64::cos(u) * f64::cos(v),
                radius * f64::sin(u) * f64::cos(v),
                radius * f64::sin(v),
            ));
            assert_near!(res, ans);
        });
    Ok(())
}

proptest! {
    #[test]
    fn spherical_surface(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0f64),
        ref_dir_array in array::uniform2(0.0f64..1.0f64),
        radius in 1.0e-2f64..100.0f64
    ) {
        exec_spherical_surface(org_coord, dir_array, ref_dir_array, radius)?;
    }
}

fn exec_cylindrical_surface(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    radius: f64,
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let step_str0 = format!(
        "DATA;
#1 = CYLINDRICAL_SURFACE('', #2, {radius});
#2 = AXIS2_PLACEMENT_3D('', #3, #4, #5);
{}{}{}ENDSEC;",
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_cylinder0 = step_to_entity::<ElementarySurfaceAnyHolder>(&step_str0)?;
    let cylinder0: step_geometry::ElementarySurface = (&step_cylinder0)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;

    // It has its own output, so test it accordingly.
    let step_str1 = format!("DATA;\n{}ENDSEC;", StepDisplay::new(&cylinder0, 1));
    let step_cylinder1 = step_to_entity::<ElementarySurfaceAnyHolder>(&step_str1)?;
    let cylinder1: step_geometry::ElementarySurface = (&step_cylinder1)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;

    let mat = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    (0..=10)
        .flat_map(move |i| (0..=10).map(move |j| (i, j)))
        .for_each(|(i, j)| {
            let u = 2.0 * PI * f64::from(i) / 10.0;
            let v = f64::from(j);
            let res0 = cylinder0.evaluate(u, v);
            let res1 = cylinder1.evaluate(u, v);
            let ans =
                mat.transform_point(Point3::new(radius * f64::cos(u), radius * f64::sin(u), v));
            assert_near!(res0, ans, "u:{u} v:{v} res:{res0:?} ans:{ans:?}");
            assert_near!(res1, ans, "u:{u} v:{v} res:{res1:?} ans:{ans:?}");
        });
    Ok(())
}

#[test]
fn cylindrical_surface_translated_meridian_roundoff() -> TestCaseResult {
    exec_cylindrical_surface(
        [
            97.125_224_185_772_74,
            82.233_784_444_763_03,
            72.190_655_554_304_81,
        ],
        [0.380_929_977_533_812_36, 0.619_737_848_929_528_1],
        [0.128_969_266_340_198, 0.650_919_062_022_871_1],
        70.047_454_618_814_84,
    )?;
    Ok(())
}

proptest! {
    #[test]
    fn cylindrical_surface(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0f64),
        ref_dir_array in array::uniform2(0.0f64..1.0f64),
        radius in 1.0e-2f64..100.0f64
    ) {
        exec_cylindrical_surface(org_coord, dir_array, ref_dir_array, radius)?;
    }
}

fn exec_toroidal_surface(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    radii: [f64; 2],
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    let cross = axis.cross(ref_dir);
    prop_assume!(!cross.so_small(), "degenerate generated frame");
    let basis_y = cross.normalize();
    let basis_x = basis_y.cross(axis).normalize();
    let major_radius = f64::max(radii[0], radii[1]);
    let minor_radius = (f64::min(radii[0], radii[1])) / 2.0;
    let step_str = format!(
        "DATA;
#1 = TOROIDAL_SURFACE('', #2, {major_radius}, {minor_radius});
#2 = AXIS2_PLACEMENT_3D('', #3, #4, #5);
{}{}{}ENDSEC;",
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_toroidal = step_to_entity::<ElementarySurfaceAnyHolder>(&step_str)?;
    let toroidal: step_geometry::ElementarySurface = (&step_toroidal)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let mat = Matrix4::from_cols(
        basis_x.extend(0.0),
        basis_y.extend(0.0),
        axis.extend(0.0),
        origin.to_vec().extend(1.0),
    );
    (0..=10)
        .flat_map(move |i| (0..=10).map(move |j| (i, j)))
        .for_each(|(i, j)| {
            let u = 2.0 * PI * f64::from(i) / 10.0;
            let v = 2.0 * PI * f64::from(j) / 10.0;
            let res = toroidal.evaluate(u, v);
            let ans = mat.transform_point(Point3::new(
                minor_radius.mul_add(f64::cos(v), major_radius) * f64::cos(u),
                minor_radius.mul_add(f64::cos(v), major_radius) * f64::sin(u),
                minor_radius * f64::sin(v),
            ));
            assert_near!(res, ans, "u:{u} v:{v} res:{res:?} ans:{ans:?}");
        });
    Ok(())
}

proptest! {
    #[test]
    fn toroidal_surface(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0f64),
        ref_dir_array in array::uniform2(0.0f64..1.0f64),
        radii in array::uniform2(1.0e-2f64..100.0f64),
    ) {
        exec_toroidal_surface(org_coord, dir_array, ref_dir_array, radii)?;
    }
}

fn exec_conical_surface(
    org_coord: [f64; 3],
    dir_array: [f64; 2],
    ref_dir_array: [f64; 2],
    radius: f64,
    semi_angle: f64,
) -> TestCaseResult {
    let origin = Point3::from(org_coord);
    let axis = dir_from_array(dir_array);
    let ref_dir = dir_from_array(ref_dir_array);
    // Near-parallel reference directions do not define a stable angular
    // origin. The STEP placement may choose an arbitrary fallback frame;
    // still verify the cone's intrinsic geometry in this case.
    let projected = ref_dir - ref_dir.dot(axis) * axis;
    let frame = if projected.magnitude2().so_small() {
        None
    } else {
        let basis_y = axis.cross(ref_dir).normalize();
        let basis_x = basis_y.cross(axis).normalize();
        Some(Matrix4::from_cols(
            basis_x.extend(0.0),
            basis_y.extend(0.0),
            axis.extend(0.0),
            origin.to_vec().extend(1.0),
        ))
    };
    let step_str = format!(
        "DATA;
#1 = CONICAL_SURFACE('', #2, {radius}, {semi_angle});
#2 = AXIS2_PLACEMENT_3D('', #3, #4, #5);
{}{}{}ENDSEC;",
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(axis), 4),
        StepDisplay::new(VectorAsDirection(ref_dir.normalize()), 5),
    );
    let step_conical = step_to_entity::<ElementarySurfaceAnyHolder>(&step_str)?;
    let conical: step_geometry::ElementarySurface = (&step_conical)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;

    // It has its own output, so test it accordingly.
    let step_str1 = format!("DATA;\n{}ENDSEC;", StepDisplay::new(conical, 1));
    let step_cylinder1 = step_to_entity::<ElementarySurfaceAnyHolder>(&step_str1)?;
    let conical1: step_geometry::ElementarySurface = (&step_cylinder1)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;

    (0..=10)
        .flat_map(move |i| (0..=10).map(move |j| (i, j)))
        .for_each(|(i, j)| {
            let u = 2.0 * PI * f64::from(i) / 10.0;
            let v = f64::from(j) / 10.0;
            let res = conical.evaluate(u, v);
            let res1 = conical1.evaluate(u, v);
            assert_near!(res, res1, "roundtrip at u:{u} v:{v}");
            if let Some(mat) = frame.as_ref() {
                let ans = mat.transform_point(Point3::new(
                    v.mul_add(f64::tan(semi_angle), radius) * f64::cos(u),
                    v.mul_add(f64::tan(semi_angle), radius) * f64::sin(u),
                    v,
                ));
                assert_near!(res, ans, "u:{u} v:{v} res:{res:?} ans:{ans:?}");
            } else {
                // Fallback fixes no seam angle, only axis and radial distance.
                let from_origin = res - origin;
                let axial = from_origin.dot(axis);
                let radial = from_origin - axial * axis;
                assert_near!(axial, v, "cone axial distance at u:{u} v:{v}");
                assert_near!(
                    radial.magnitude(),
                    v.mul_add(f64::tan(semi_angle), radius),
                    "cone radius at u:{u} v:{v}",
                );
            }
        });
    Ok(())
}

proptest! {
    #[test]
    fn conical_surface(
        org_coord in array::uniform3(-100.0f64..100.0f64),
        dir_array in array::uniform2(0.0f64..1.0f64),
        ref_dir_array in array::uniform2(0.0f64..1.0f64),
        radius in 0.01f64..100.0f64,
        semi_angle in f64::EPSILON..PI / 2.0,
    ) {
        exec_conical_surface(org_coord, dir_array, ref_dir_array, radius, semi_angle)?;
    }
}

#[test]
fn conical_surface_near_antiparallel_reference_uses_valid_fallback_frame() -> TestCaseResult {
    exec_conical_surface(
        [0.0, 0.0, 0.0],
        [0.787_664_809_641_511_1, 0.813_581_899_995_283_4],
        [0.287_655_220_589_030_8, 0.186_800_335_747_429_38],
        0.01,
        PI / 6.0,
    )?;
    Ok(())
}

#[test]
fn conical_surface_rejects_degenerate_semi_angles() -> TestCaseResult {
    for angle in [0.0, PI / 2.0, -PI / 2.0, PI] {
        let source = format!(
            "DATA;
#1 = CONICAL_SURFACE('', #2, 1.0, {angle});
#2 = AXIS2_PLACEMENT_3D('', #3, #4, #5);
#3 = CARTESIAN_POINT('', (0.,0.,0.));
#4 = DIRECTION('', (0.,0.,1.));
#5 = DIRECTION('', (1.,0.,0.));
ENDSEC;"
        );
        let holder = step_to_entity::<ElementarySurfaceAnyHolder>(&source)?;
        assert!(step_geometry::ElementarySurface::try_from(&holder).is_err());
    }
    Ok(())
}

fn coords_to_points(
    row_count: usize,
    column_count: usize,
    coords: Vec<Vec<[f64; 3]>>,
) -> Vec<Vec<Point3>> {
    coords
        .into_iter()
        .take(row_count)
        .map(move |vec: Vec<[f64; 3]>| {
            vec.into_iter()
                .take(column_count)
                .map(Point3::from)
                .collect()
        })
        .collect()
}

/// Compare the complete two-dimensional control grid and both knot axes.
/// In addition to point values, verify *each* row length: flattening two
/// ragged grids can otherwise make distinct control meshes appear identical.
fn assert_bspline_surface_data_near<P: Tolerance>(
    decoded: &BsplineSurface<P>,
    expected: &BsplineSurface<P>,
) {
    assert_eq!(
        decoded.knot_vector_u().len(),
        expected.knot_vector_u().len()
    );
    assert_eq!(
        decoded.knot_vector_v().len(),
        expected.knot_vector_v().len()
    );
    assert_eq!(
        decoded.control_points().len(),
        expected.control_points().len()
    );
    decoded
        .knot_vector_u()
        .iter()
        .zip(expected.knot_vector_u())
        .for_each(|(a, b)| assert_near!(a, b));
    decoded
        .knot_vector_v()
        .iter()
        .zip(expected.knot_vector_v())
        .for_each(|(a, b)| assert_near!(a, b));
    for (decoded_row, expected_row) in decoded
        .control_points()
        .iter()
        .zip(expected.control_points())
    {
        assert_eq!(decoded_row.len(), expected_row.len());
        decoded_row
            .iter()
            .zip(expected_row)
            .for_each(|(a, b)| assert_near!(a, b));
    }
}

fn compare_bsp_surfaces(decoded: &BsplineSurface<Point3>, expected: &BsplineSurface<Point3>) {
    assert_bspline_surface_data_near(decoded, expected);
}

fn compare_nurbs_surfaces(decoded: &NurbsSurface<Vector4>, expected: &NurbsSurface<Vector4>) {
    assert_bspline_surface_data_near(decoded.non_rationalized(), expected.non_rationalized());
}

#[test]
#[should_panic(expected = "assertion `left == right` failed")]
fn surface_control_grid_comparison_rejects_ragged_row_mismatch() {
    let knots = KnotVector::bezier_knot(1);
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ];
    let regular = BsplineSurface::new_unchecked(
        (knots.clone(), knots.clone()),
        vec![vec![points[0], points[1]], vec![points[2], points[3]]],
    );
    // Same outer row count, total points, and flattened values, but a
    // different 2D control mesh: older tests silently accepted this.
    let ragged = BsplineSurface::new_unchecked(
        (knots.clone(), knots),
        vec![vec![points[0]], vec![points[1], points[2], points[3]]],
    );
    assert_bspline_surface_data_near(&regular, &ragged);
}

fn exec_b_spline_surface_with_knots(
    row_knot_count: usize,
    row_multiplicities: Vec<usize>,
    row_intervals: Vec<f64>,
    row_degree: usize,
    column_knot_count: usize,
    column_multiplicities: Vec<usize>,
    column_intervals: Vec<f64>,
    column_degree: usize,
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
) -> TestCaseResult {
    let mut s = 0.0;
    let row_values = row_multiplicities
        .into_iter()
        .take(row_knot_count)
        .zip(row_intervals)
        .flat_map(|(m, x)| {
            s += x;
            std::iter::repeat_n(s, m)
        })
        .collect::<Vec<f64>>();
    let row_knots = KnotVector::from(row_values);
    let mut s = 0.0;
    let column_values = column_multiplicities
        .into_iter()
        .take(column_knot_count)
        .zip(column_intervals)
        .flat_map(|(m, x)| {
            s += x;
            std::iter::repeat_n(s, m)
        })
        .collect::<Vec<f64>>();
    let column_knots = KnotVector::from(column_values);
    let cps = coords_to_points(
        row_knots.len() - row_degree - 1,
        column_knots.len() - column_degree - 1,
        ctrlpt_coords,
    );
    let bsp = BsplineSurface::new_unchecked((row_knots, column_knots), cps);
    let step_str = format!("DATA;{}ENDSEC;", StepDisplay::new(&bsp, 1));
    let bsp_step = step_to_entity::<BsplineSurfaceWithKnotsHolder>(&step_str)?;
    let res: BsplineSurface<Point3> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    compare_bsp_surfaces(&res, &bsp);
    Ok(())
}

proptest! {
    #[test]
    fn b_spline_surface_with_knots(
        row_knot_count in 7usize..10,
        row_multiplicities in collection::vec(1usize..4usize, 10),
        row_intervals in collection::vec(1.0e-3f64..100.0f64, 10),
        row_degree in 2usize..6,
        column_knot_count in 7usize..10,
        column_multiplicities in collection::vec(1usize..4usize, 10),
        column_intervals in collection::vec(1.0e-3f64..100.0f64, 10),
        column_degree in 2usize..6,
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 40), 40),
    ) {
        exec_b_spline_surface_with_knots(
            row_knot_count,
            row_multiplicities,
            row_intervals,
            row_degree,
            column_knot_count,
            column_multiplicities,
            column_intervals,
            column_degree,
            ctrlpt_coords,
        )?;
    }
}

fn step_bsp_surface_ctrls(points: &[Vec<Point3>]) -> (String, String) {
    let indices = (0..points.len())
        .map(|i| {
            IndexSliceDisplay(
                (0..points[0].len())
                    .map(|j| 2 + i * points[0].len() + j)
                    .collect::<Vec<usize>>(),
            )
        })
        .collect::<Vec<_>>();
    let step_cps_indices = SliceDisplay(&indices).to_string();
    let step_cps = points
        .iter()
        .flatten()
        .enumerate()
        .fold(String::new(), |string, (i, p)| {
            let display: StepDisplay<Point3> = StepDisplay::new(*p, 2 + i);
            string + &display.to_string()
        });
    (step_cps_indices, step_cps)
}

fn exec_bezier_surface(
    [row_degree, column_degree]: [usize; 2],
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
) -> TestCaseResult {
    let points = coords_to_points(row_degree + 1, column_degree + 1, ctrlpt_coords);
    let (step_cps_indices, step_cps) = step_bsp_surface_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = BEZIER_SURFACE('', {row_degree}, {column_degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U., .U.);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<BezierSurfaceHolder>(&step_str)?;
    let res = BsplineSurface::<Point3>::try_from(&bsp_step)
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let ans = BsplineSurface::new_unchecked(
        (
            KnotVector::bezier_knot(row_degree),
            KnotVector::bezier_knot(column_degree),
        ),
        points,
    );
    compare_bsp_surfaces(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn bezier_surface(
        degrees in array::uniform2(1usize..6),
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 6), 6),
    ) {
        exec_bezier_surface(degrees, ctrlpt_coords)?;
    }
}

fn exec_quasi_uniform_surface(
    [row_degree, column_degree]: [usize; 2],
    [row_divisions, column_divisions]: [usize; 2],
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
) -> TestCaseResult {
    let mut row_knots = KnotVector::uniform_knot(row_degree, row_divisions);
    row_knots.transform(fixture_scalar(row_divisions)?, 0.0);
    let mut column_knots = KnotVector::uniform_knot(column_degree, column_divisions);
    column_knots.transform(fixture_scalar(column_divisions)?, 0.0);
    let points = coords_to_points(
        row_knots.len() - row_degree - 1,
        column_knots.len() - column_degree - 1,
        ctrlpt_coords,
    );
    let (step_cps_indices, step_cps) = step_bsp_surface_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = QUASI_UNIFORM_SURFACE('', {row_degree}, {column_degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U., .U.);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<QuasiUniformSurfaceHolder>(&step_str)?;
    let res: BsplineSurface<Point3> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let ans = BsplineSurface::new_unchecked((row_knots, column_knots), points);
    compare_bsp_surfaces(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn quasi_uniform_surface(
        degrees in array::uniform2(1usize..6),
        divisions in array::uniform2(2usize..5),
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 30), 30),
    ) {
        exec_quasi_uniform_surface(degrees, divisions, ctrlpt_coords)?;
    }
}

fn exec_uniform_surface(
    [row_degree, column_degree]: [usize; 2],
    [row_knot_count, column_knot_count]: [usize; 2],
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
) -> TestCaseResult {
    let row_knots = uniform_fixture_knots(row_knot_count, row_degree)?;
    let column_knots = uniform_fixture_knots(column_knot_count, column_degree)?;
    let points = coords_to_points(
        row_knots.len() - row_degree - 1,
        column_knots.len() - column_degree - 1,
        ctrlpt_coords,
    );
    let (step_cps_indices, step_cps) = step_bsp_surface_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = UNIFORM_SURFACE('', {row_degree}, {column_degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U., .U.);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<UniformSurfaceHolder>(&step_str)?;
    let res: BsplineSurface<Point3> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let ans = BsplineSurface::new_unchecked((row_knots, column_knots), points);
    compare_bsp_surfaces(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn uniform_surface(
        degrees in array::uniform2(1usize..6),
        knot_lens in array::uniform2(7usize..30),
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 30), 30),
    ) {
        exec_uniform_surface(degrees, knot_lens, ctrlpt_coords)?;
    }
}

fn exec_nurbs_surface_b_spline_surface_with_knots(
    row_knot_count: usize,
    row_multiplicities: Vec<usize>,
    row_intervals: Vec<f64>,
    row_degree: usize,
    column_knot_count: usize,
    column_multiplicities: Vec<usize>,
    column_intervals: Vec<f64>,
    column_degree: usize,
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
    mut weights: Vec<Vec<f64>>,
) -> TestCaseResult {
    let mut s = 0.0;
    let row_values = row_multiplicities
        .into_iter()
        .take(row_knot_count)
        .zip(row_intervals)
        .flat_map(|(m, x)| {
            s += x;
            std::iter::repeat_n(s, m)
        })
        .collect::<Vec<f64>>();
    let row_knots = KnotVector::from(row_values);
    let mut s = 0.0;
    let column_values = column_multiplicities
        .into_iter()
        .take(column_knot_count)
        .zip(column_intervals)
        .flat_map(|(m, x)| {
            s += x;
            std::iter::repeat_n(s, m)
        })
        .collect::<Vec<f64>>();
    let column_knots = KnotVector::from(column_values);
    let cps = coords_to_points(
        row_knots.len() - row_degree - 1,
        column_knots.len() - column_degree - 1,
        ctrlpt_coords,
    );
    weights.truncate(cps.len());
    weights
        .iter_mut()
        .zip(&cps)
        .for_each(|(vec, vec0)| vec.truncate(vec0.len()));
    let bsp = BsplineSurface::new_unchecked((row_knots, column_knots), cps);
    let ans = NurbsSurface::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    let step_str = format!("DATA;{}ENDSEC;", StepDisplay::new(&ans, 1));
    let bsp_step = step_to_entity::<RationalBsplineSurfaceHolder>(&step_str)?;
    let res: NurbsSurface<Vector4> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    compare_nurbs_surfaces(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn nurbs_surface_b_spline_surface_with_knots(
        row_knot_count in 7usize..10,
        row_multiplicities in collection::vec(1usize..4usize, 10),
        row_intervals in collection::vec(1.0e-3f64..100.0f64, 10),
        row_degree in 2usize..6,
        column_knot_count in 7usize..10,
        column_multiplicities in collection::vec(1usize..4usize, 10),
        column_intervals in collection::vec(1.0e-3f64..100.0f64, 10),
        column_degree in 2usize..6,
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 40), 40),
        weights in collection::vec(collection::vec(0.01f64..100.0f64, 40), 40),
    ) {
        exec_nurbs_surface_b_spline_surface_with_knots(
            row_knot_count,
            row_multiplicities,
            row_intervals,
            row_degree,
            column_knot_count,
            column_multiplicities,
            column_intervals,
            column_degree,
            ctrlpt_coords,
            weights,
        )?;
    }
}

fn exec_nurbs_surface_bezier_surface(
    [row_degree, column_degree]: [usize; 2],
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
    mut weights: Vec<Vec<f64>>,
) -> TestCaseResult {
    let points = coords_to_points(row_degree + 1, column_degree + 1, ctrlpt_coords);
    weights.truncate(points.len());
    weights
        .iter_mut()
        .zip(&points)
        .for_each(|(vec, vec0)| vec.truncate(vec0.len()));
    let weights_displays = weights
        .iter()
        .map(|vec| SliceDisplay(vec))
        .collect::<Vec<_>>();
    let weights_display = SliceDisplay(&weights_displays);
    let (step_cps_indices, step_cps) = step_bsp_surface_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = (
    BEZIER_SURFACE()
    BOUNDED_SURFACE()
    B_SPLINE_SURFACE({row_degree}, {column_degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U., .U.)
    GEOMETRIC_REPRESENTATION_ITEM()
    RATIONAL_B_SPLINE_SURFACE({weights_display})
    REPRESENTATION_ITEM('')
    SURFACE()
);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<RationalBsplineSurfaceHolder>(&step_str)?;
    let res: NurbsSurface<Vector4> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let bsp = BsplineSurface::new_unchecked(
        (
            KnotVector::bezier_knot(row_degree),
            KnotVector::bezier_knot(column_degree),
        ),
        points,
    );
    let ans = NurbsSurface::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    compare_nurbs_surfaces(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn nurbs_surface_bezier_surface(
        degrees in array::uniform2(1usize..6),
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 6), 6),
        weights in collection::vec(collection::vec(0.01f64..100.0f64, 6), 6),
    ) {
        exec_nurbs_surface_bezier_surface(degrees, ctrlpt_coords, weights)?;
    }
}

fn exec_nurbs_surface_quasi_uniform_surface(
    [row_degree, column_degree]: [usize; 2],
    [row_divisions, column_divisions]: [usize; 2],
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
    mut weights: Vec<Vec<f64>>,
) -> TestCaseResult {
    let mut row_knots = KnotVector::uniform_knot(row_degree, row_divisions);
    row_knots.transform(fixture_scalar(row_divisions)?, 0.0);
    let mut column_knots = KnotVector::uniform_knot(column_degree, column_divisions);
    column_knots.transform(fixture_scalar(column_divisions)?, 0.0);
    let points = coords_to_points(
        row_knots.len() - row_degree - 1,
        column_knots.len() - column_degree - 1,
        ctrlpt_coords,
    );
    weights.truncate(points.len());
    weights
        .iter_mut()
        .zip(&points)
        .for_each(|(vec, vec0)| vec.truncate(vec0.len()));
    let weights_displays = weights
        .iter()
        .map(|vec| SliceDisplay(vec))
        .collect::<Vec<_>>();
    let weights_display = SliceDisplay(&weights_displays);
    let (step_cps_indices, step_cps) = step_bsp_surface_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = (
    BOUNDED_SURFACE()
    B_SPLINE_SURFACE({row_degree}, {column_degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U., .U.)
    GEOMETRIC_REPRESENTATION_ITEM()
    QUASI_UNIFORM_SURFACE()
    RATIONAL_B_SPLINE_SURFACE({weights_display})
    REPRESENTATION_ITEM('')
    SURFACE()
);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<RationalBsplineSurfaceHolder>(&step_str)?;
    let res: NurbsSurface<Vector4> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let bsp = BsplineSurface::new_unchecked((row_knots, column_knots), points);
    let ans = NurbsSurface::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    compare_nurbs_surfaces(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn nurbs_surface_quasi_uniform_surface(
        degrees in array::uniform2(1usize..6),
        divisions in array::uniform2(2usize..5),
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 30), 30),
        weights in collection::vec(collection::vec(0.01f64..100.0f64, 30), 30),
    ) {
        exec_nurbs_surface_quasi_uniform_surface(degrees, divisions, ctrlpt_coords, weights)?;
    }
}

fn exec_nurbs_surface_uniform_surface(
    [row_degree, column_degree]: [usize; 2],
    [row_knot_count, column_knot_count]: [usize; 2],
    ctrlpt_coords: Vec<Vec<[f64; 3]>>,
    mut weights: Vec<Vec<f64>>,
) -> TestCaseResult {
    let row_knots = uniform_fixture_knots(row_knot_count, row_degree)?;
    let column_knots = uniform_fixture_knots(column_knot_count, column_degree)?;
    let points = coords_to_points(
        row_knots.len() - row_degree - 1,
        column_knots.len() - column_degree - 1,
        ctrlpt_coords,
    );
    println!("{} {}", row_knots.len(), points.len());
    weights.truncate(points.len());
    weights
        .iter_mut()
        .zip(&points)
        .for_each(|(vec, vec0)| vec.truncate(vec0.len()));
    let weights_displays = weights
        .iter()
        .map(|vec| SliceDisplay(vec))
        .collect::<Vec<_>>();
    let weights_display = SliceDisplay(&weights_displays);
    let (step_cps_indices, step_cps) = step_bsp_surface_ctrls(&points);
    let step_str = format!(
        "DATA;
#1 = (
    BOUNDED_SURFACE()
    B_SPLINE_SURFACE({row_degree}, {column_degree}, {step_cps_indices}, .UNSPECIFIED., .U., .U., .U.)
    GEOMETRIC_REPRESENTATION_ITEM()
    RATIONAL_B_SPLINE_SURFACE({weights_display})
    REPRESENTATION_ITEM('')
    SURFACE()
    UNIFORM_SURFACE()
);
{step_cps}ENDSEC;"
    );
    let bsp_step = step_to_entity::<RationalBsplineSurfaceHolder>(&step_str)?;
    let res: NurbsSurface<Vector4> = (&bsp_step)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    let bsp = BsplineSurface::new_unchecked((row_knots, column_knots), points);
    let ans = NurbsSurface::<Vector4>::try_from_bspline_and_weights(bsp, weights)?;
    compare_nurbs_surfaces(&res, &ans);
    Ok(())
}

proptest! {
    #[test]
    fn nurbs_surface_uniform_surface(
        degrees in array::uniform2(1usize..6),
        knot_lens in array::uniform2(7usize..30),
        ctrlpt_coords in collection::vec(collection::vec(array::uniform3(-100.0f64..100.0f64), 30), 30),
        weights in collection::vec(collection::vec(0.01f64..100.0f64, 30), 30),
    ) {
        exec_nurbs_surface_uniform_surface(degrees, knot_lens, ctrlpt_coords, weights)?;
    }
}

fn exec_surface_of_linear_extrusion(
    point0_coord: [f64; 3],
    point1_coord: [f64; 3],
    axis_elem: [f64; 3],
) -> TestCaseResult {
    let line = Line(Point3::from(point0_coord), Point3::from(point1_coord));
    prop_assume!(!line.0.near(&line.1), "degenerate generated line");
    let axis = Vector3::from(axis_elem);
    let step_str = format!(
        "DATA;#1 = SURFACE_OF_LINEAR_EXTRUSION('', #4, #2);{}{}ENDSEC;",
        StepDisplay::new(axis, 2),
        StepDisplay::new(&line, 4),
    );
    let step_surface = step_to_entity::<SurfaceOfLinearExtrusionHolder>(&step_str)?;
    let surface: StepExtrusionSurface = (&step_surface)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    (0..=100)
        .flat_map(move |i| (0..=100).map(move |j| (i, j)))
        .for_each(|(i, j)| {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            assert_near!(surface.evaluate(u, v), line.evaluate(u) + axis * v);
        });
    Ok(())
}

proptest! {
    #[test]
    fn surface_of_linear_extrusion(
        point0_coord in array::uniform3(-100.0f64..100.0f64),
        point1_coord in array::uniform3(-100.0f64..100.0f64),
        axis_elem in array::uniform3(-100.0f64..100.0f64),
    ) {
        exec_surface_of_linear_extrusion(point0_coord, point1_coord, axis_elem)?;
    }
}

fn exec_surface_of_revolution(
    point0_coord: [f64; 3],
    point1_coord: [f64; 3],
    org_coord: [f64; 3],
    axis_array: [f64; 2],
) -> TestCaseResult {
    let line = Line(Point3::from(point0_coord), Point3::from(point1_coord));
    prop_assume!(!line.0.near(&line.1), "degenerate generated line");
    let origin = Point3::from(org_coord);
    let dir = dir_from_array(axis_array);
    let step_str = format!(
        "DATA;
#1 = SURFACE_OF_REVOLUTION('', #5, #2);
#2 = AXIS1_PLACEMENT('', #3, #4);
{}{}{}ENDSEC;",
        StepDisplay::new(origin, 3),
        StepDisplay::new(VectorAsDirection(dir), 4),
        StepDisplay::new(&line, 5),
    );
    let step_surface = step_to_entity::<SurfaceOfRevolutionHolder>(&step_str)?;
    let surface: StepRevolutionSurface = (&step_surface)
        .try_into()
        .map_err(|error| TestCaseError::fail(format!("{error:?}")))?;
    (0..=100)
        .flat_map(move |i| (0..=100).map(move |j| (i, j)))
        .for_each(|(i, j)| {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let lc = line.evaluate(v) - origin;
            let ans = origin
                + lc * f64::cos(u)
                + dir * lc.dot(dir) * (1.0 - f64::cos(u))
                + dir.cross(lc) * f64::sin(u);
            assert_near!(surface.evaluate(u, v), ans);
        });
    Ok(())
}

proptest! {
    #[test]
    fn surface_of_revolution(
        point0_coord in array::uniform3(-100f64..100.0),
        point1_coord in array::uniform3(-100f64..100.0),
        org_coord in array::uniform3(-100f64..100.0),
        axis_array in array::uniform2(0.0f64..1.0),
    ) {
        exec_surface_of_revolution(point0_coord, point1_coord, org_coord, axis_array)?;
    }
}
