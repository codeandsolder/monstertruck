use monstertruck_geometry::prelude as truck;
use monstertruck_io::step::{load::*, save::*};
use monstertruck_mesh::PolylineCurve;
use std::{
    f64::consts::PI,
    fmt::{Debug, Display},
    str::FromStr,
};
use step_p21::{
    ast::DataSection,
    tables::{EntityTable, Holder},
};
use truck::*;

fn read_fixture<StepHolder>(step: &str) -> anyhow::Result<StepHolder::Owned>
where
    StepHolder: Holder<Table = Table>,
    Table: EntityTable<StepHolder>, {
    let data_section = DataSection::from_str(step)
        .map_err(|error| anyhow::anyhow!("invalid STEP fixture: {error:?}"))?;
    let table = Table::from_data_section(&data_section);
    EntityTable::get_owned(&table, 1)
        .map_err(|error| anyhow::anyhow!("missing fixture entity: {error:?}"))
}

fn roundtrip_fixture<Truck>(geometry: &Truck) -> String
where for<'a> StepDisplay<&'a Truck>: Display {
    let step = format!("DATA;\n{}ENDSEC;", StepDisplay::new(geometry, 1));
    println!("{step}");
    step
}

fn oitest<Truck, StepHolder>(geometry: &Truck) -> anyhow::Result<()>
where
    StepHolder: Holder<Table = Table>,
    Truck: for<'a> From<&'a StepHolder::Owned> + Debug + PartialEq,
    for<'a> StepDisplay<&'a Truck>: Display,
    Table: EntityTable<StepHolder>, {
    let step_data = read_fixture::<StepHolder>(&roundtrip_fixture(geometry))?;
    assert_eq!(*geometry, Truck::from(&step_data));
    Ok(())
}

fn oitest_tryfrom<Truck, StepHolder>(geometry: &Truck) -> anyhow::Result<()>
where
    StepHolder: Holder<Table = Table>,
    Truck: for<'a> TryFrom<&'a StepHolder::Owned> + Debug + PartialEq,
    for<'a> <Truck as TryFrom<&'a StepHolder::Owned>>::Error: Debug,
    for<'a> StepDisplay<&'a Truck>: Display,
    Table: EntityTable<StepHolder>, {
    itest_tryfrom::<Truck, StepHolder>(geometry, &roundtrip_fixture(geometry))
}

fn itest_tryfrom<Truck, StepHolder>(geometry: &Truck, step: &str) -> anyhow::Result<()>
where
    Truck: for<'a> TryFrom<&'a StepHolder::Owned> + Debug + PartialEq,
    for<'a> <Truck as TryFrom<&'a StepHolder::Owned>>::Error: Debug,
    StepHolder: Holder<Table = Table>,
    Table: EntityTable<StepHolder>, {
    let step_data = read_fixture::<StepHolder>(step)?;
    let got = Truck::try_from(&step_data)
        .map_err(|error| anyhow::anyhow!("STEP fixture conversion failed: {error:?}"))?;
    assert_eq!(*geometry, got);
    Ok(())
}

#[test]
fn points_vectors_and_linear_curves() -> anyhow::Result<()> {
    oitest::<Point2, CartesianPointHolder>(&Point2::new(1.0, 2.0))?;
    oitest::<Point3, CartesianPointHolder>(&Point3::new(1.0, 2.0, 3.0))?;
    oitest::<Vector2, VectorHolder>(&Vector2::new(1.0, 2.0))?;
    oitest::<Vector3, VectorHolder>(&Vector3::new(1.0, 2.0, 3.0))?;
    oitest::<truck::Line<Point2>, LineHolder>(&truck::Line(
        Point2::new(0.0, 1.0),
        Point2::new(2.0, 3.0),
    ))?;
    oitest::<PolylineCurve<Point2>, PolylineHolder>(&PolylineCurve(vec![
        Point2::origin(),
        Point2::new(1.0, 2.0),
        Point2::new(3.0, 4.0),
    ]))?;
    Ok(())
}

#[test]
fn spline_curves() -> anyhow::Result<()> {
    oitest_tryfrom::<BsplineCurve<Point2>, BsplineCurveWithKnotsHolder>(
        &BsplineCurve::new_unchecked(
            KnotVector::uniform_knot(3, 4),
            vec![
                Point2::new(1.0, 2.0),
                Point2::new(3.0, 4.0),
                Point2::new(5.0, 6.0),
                Point2::new(7.0, 8.0),
                Point2::new(9.0, 10.0),
                Point2::new(11.0, 12.0),
                Point2::new(13.0, 14.0),
                Point2::new(15.0, 16.0),
            ],
        ),
    )?;
    itest_tryfrom::<BsplineCurve<Point2>, BezierCurveHolder>(
        &BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(2),
            vec![
                Point2::new(0.0, 1.0),
                Point2::new(2.0, 3.0),
                Point2::new(4.0, 5.0),
            ],
        ),
        "DATA; #1 = BEZIER_CURVE('', 2, (#2, #3, #4), .UNSPECIFIED., .U., .U.);
#2 = CARTESIAN_POINT('', (0.0, 1.0)); #3 = CARTESIAN_POINT('', (2.0, 3.0));
#4 = CARTESIAN_POINT('', (4.0, 5.0)); ENDSEC;",
    )?;
    itest_tryfrom::<BsplineCurve<Point2>, QuasiUniformCurveHolder>(
        &BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]),
            vec![
                Point2::new(0.0, 1.0),
                Point2::new(2.0, 3.0),
                Point2::new(4.0, 5.0),
                Point2::new(6.0, 7.0),
            ],
        ),
        "DATA; #1 = QUASI_UNIFORM_CURVE('', 2, (#2, #3, #4, #5), .UNSPECIFIED., .U., .U.);
#2 = CARTESIAN_POINT('', (0.0, 1.0)); #3 = CARTESIAN_POINT('', (2.0, 3.0));
#4 = CARTESIAN_POINT('', (4.0, 5.0)); #5 = CARTESIAN_POINT('', (6.0, 7.0)); ENDSEC;",
    )?;
    oitest_tryfrom::<NurbsCurve<Vector3>, RationalBsplineCurveHolder>(&NurbsCurve::new(
        BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(3),
            vec![
                Vector3::new(0.0, 1.0, 2.0),
                Vector3::new(3.0, 4.0, 5.0),
                Vector3::new(6.0, 7.0, 8.0),
            ],
        ),
    ))?;
    Ok(())
}

#[test]
fn elliptic_curves() -> anyhow::Result<()> {
    oitest_tryfrom::<step_geometry::Ellipse<Point2, Matrix3>, CircleHolder>(
        &Processor::new(TrimmedCurve::new(UnitCircle::new(), (0.0, 2.0 * PI))).transformed(
            Matrix3::from_columns(&[
                Vector3::new(0.0, 3.0, 0.0),
                Vector3::new(-3.0, 0.0, 0.0),
                Vector3::new(1.0, 2.0, 1.0),
            ]),
        ),
    )?;
    oitest_tryfrom::<step_geometry::Ellipse<Point2, Matrix3>, EllipseHolder>(
        &Processor::new(TrimmedCurve::new(UnitCircle::new(), (0.0, 2.0 * PI))).transformed(
            Matrix3::from_columns(&[
                Vector3::new(0.0, 3.0, 0.0),
                Vector3::new(-8.0, 0.0, 0.0),
                Vector3::new(1.0, 2.0, 1.0),
            ]),
        ),
    )?;
    oitest_tryfrom::<step_geometry::Ellipse<Point3, Matrix4>, CircleHolder>(
        &Processor::new(TrimmedCurve::new(UnitCircle::new(), (0.0, 2.0 * PI))).transformed(
            Matrix4::from_columns(&[
                Vector4::new(0.0, 3.0, 0.0, 0.0),
                Vector4::new(0.0, 0.0, 3.0, 0.0),
                Vector4::new(3.0, 0.0, 0.0, 0.0),
                Vector4::new(1.0, 2.0, 3.0, 1.0),
            ]),
        ),
    )?;
    oitest_tryfrom::<step_geometry::Ellipse<Point3, Matrix4>, EllipseHolder>(
        &Processor::new(TrimmedCurve::new(UnitCircle::new(), (0.0, 2.0 * PI))).transformed(
            Matrix4::from_columns(&[
                Vector4::new(0.0, 3.0, 0.0, 0.0),
                Vector4::new(0.0, 0.0, 8.0, 0.0),
                Vector4::new(3.0, 0.0, 0.0, 0.0),
                Vector4::new(1.0, 2.0, 3.0, 1.0),
            ]),
        ),
    )?;
    Ok(())
}

#[test]
fn hyperbolic_and_parabolic_curves() -> anyhow::Result<()> {
    oitest_tryfrom::<step_geometry::Hyperbola<Point2, Matrix3>, HyperbolaHolder>(
        &Processor::new(TrimmedCurve::new(UnitHyperbola::new(), (-1.0, 1.0))).transformed(
            Matrix3::from_columns(&[
                Vector3::new(0.0, 3.0, 0.0),
                Vector3::new(-8.0, 0.0, 0.0),
                Vector3::new(1.0, 2.0, 1.0),
            ]),
        ),
    )?;
    oitest_tryfrom::<step_geometry::Hyperbola<Point3, Matrix4>, HyperbolaHolder>(
        &Processor::new(TrimmedCurve::new(UnitHyperbola::new(), (-1.0, 1.0))).transformed(
            Matrix4::from_columns(&[
                Vector4::new(0.0, 3.0, 0.0, 0.0),
                Vector4::new(0.0, 0.0, 8.0, 0.0),
                Vector4::new(3.0, 0.0, 0.0, 0.0),
                Vector4::new(1.0, 2.0, 3.0, 1.0),
            ]),
        ),
    )?;
    oitest_tryfrom::<step_geometry::Parabola<Point2, Matrix3>, ParabolaHolder>(
        &Processor::new(TrimmedCurve::new(UnitParabola::new(), (-1.0, 1.0))).transformed(
            Matrix3::from_columns(&[
                Vector3::new(0.0, 2.0, 0.0),
                Vector3::new(-2.0, 0.0, 0.0),
                Vector3::new(1.0, 2.0, 1.0),
            ]),
        ),
    )?;
    oitest_tryfrom::<step_geometry::Parabola<Point3, Matrix4>, ParabolaHolder>(
        &Processor::new(TrimmedCurve::new(UnitParabola::new(), (-1.0, 1.0))).transformed(
            Matrix4::from_columns(&[
                Vector4::new(0.0, 3.0, 0.0, 0.0),
                Vector4::new(0.0, 0.0, 3.0, 0.0),
                Vector4::new(3.0, 0.0, 0.0, 0.0),
                Vector4::new(1.0, 2.0, 3.0, 1.0),
            ]),
        ),
    )?;
    Ok(())
}

#[test]
fn elementary_surfaces() -> anyhow::Result<()> {
    oitest::<truck::Plane, PlaneHolder>(&truck::Plane::new(
        Point3::new(1.0, 2.0, 3.0),
        // The ISO regulations require that the coordinate axes of the Plane must be vertical;
        // on the truck side, the axes do not have to be vertical,
        // so the results will not necessarily match.
        Point3::new(2.0, 2.0, 3.0),
        Point3::new(1.0, 3.0, 3.0),
    ))?;
    oitest::<Processor<step_geometry::Sphere, Matrix4>, SphericalSurfaceHolder>(
        &Processor::new(step_geometry::Sphere(truck::Sphere::new(
            Point3::new(0.0, 0.0, 0.0),
            15.0,
        )))
        .transformed(Matrix4::from_columns(&[
            Vector4::new(0.0, 1.0, 0.0, 0.0),
            Vector4::new(-1.0, 0.0, 0.0, 0.0),
            Vector4::new(0.0, 0.0, 1.0, 0.0),
            Vector4::new(1.0, 2.0, 3.0, 1.0),
        ])),
    )?;
    // `TryFrom` since spec 011 T1: the STEP -> geometry torus conversion refuses
    // the degenerate self-intersecting regime instead of panicking in
    // `Torus::new`. A ring torus (15 > 9) round-trips exactly as before.
    oitest_tryfrom::<Processor<Torus, Matrix4>, ToroidalSurfaceHolder>(
        &Processor::new(Torus::new_unchecked(Point3::new(0.0, 0.0, 0.0), 15.0, 9.0)).transformed(
            Matrix4::from_columns(&[
                Vector4::new(0.0, 1.0, 0.0, 0.0),
                Vector4::new(-1.0, 0.0, 0.0, 0.0),
                Vector4::new(0.0, 0.0, 1.0, 0.0),
                Vector4::new(1.0, 2.0, 3.0, 1.0),
            ]),
        ),
    )?;
    Ok(())
}

#[test]
fn parameter_curves_and_spline_surfaces() -> anyhow::Result<()> {
    oitest_tryfrom::<
        ParameterCurve<Box<step_geometry::Curve2D>, Box<step_geometry::Surface>>,
        PcurveHolder,
    >(&ParameterCurve::new(
        Box::new(step_geometry::Curve2D::Line(Line(
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
        ))),
        Box::new(step_geometry::Surface::Elementary(
            step_geometry::ElementarySurface::Plane(truck::Plane::new(
                Point3::new(1.0, 2.0, 3.0),
                Point3::new(1.0, 2.0, 4.0),
                Point3::new(1.0, 1.0, 3.0),
            )),
        )),
    ))?;
    oitest_tryfrom::<BsplineSurface<Point3>, BsplineSurfaceWithKnotsHolder>(
        &BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(3), KnotVector::bezier_knot(2)),
            vec![
                vec![
                    Point3::new(0.0, 1.0, 2.0),
                    Point3::new(3.0, 4.0, 5.0),
                    Point3::new(6.0, 7.0, 8.0),
                ],
                vec![
                    Point3::new(0.0, 1.0, 2.0),
                    Point3::new(3.0, 4.0, 5.0),
                    Point3::new(6.0, 7.0, 8.0),
                ],
                vec![
                    Point3::new(0.0, 1.0, 2.0),
                    Point3::new(3.0, 4.0, 5.0),
                    Point3::new(6.0, 7.0, 8.0),
                ],
                vec![
                    Point3::new(0.0, 1.0, 2.0),
                    Point3::new(3.0, 4.0, 5.0),
                    Point3::new(6.0, 7.0, 8.0),
                ],
            ],
        ),
    )?;
    Ok(())
}
