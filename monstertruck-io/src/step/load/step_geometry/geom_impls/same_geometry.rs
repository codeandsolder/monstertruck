//! Lifting a concrete `monstertruck-geometry` carrier back INTO the STEP
//! enums, and the enum-level predicates that ride along with it.

use super::{
    BsplineCurve, Conic2D, Conic3D, Curve2D, Curve3D, ElementarySurface, ExtrusionSurface,
    IncludeCurve, Invertible, Line, Matrix3, Matrix4, Origin, Plane, Point2, Point3, Processor,
    RevolutionSurface, SearchParameter, Surface, SweepSurface, ToSameGeometry, TrimmedCurve,
    UnitCircle, Vector3,
};

#[cfg(test)]
use monstertruck_core::assert_near;
#[cfg(test)]
use monstertruck_geometry::prelude::{KnotVector, Vector2};
#[cfg(test)]
use std::f64::consts::TAU;

impl ToSameGeometry<Curve2D> for Line<Point2> {
    #[inline]
    fn to_same_geometry(&self) -> Curve2D { Curve2D::Line(*self) }
}

impl ToSameGeometry<Curve2D> for Processor<TrimmedCurve<UnitCircle<Point2>>, Matrix3> {
    #[inline]
    fn to_same_geometry(&self) -> Curve2D { Curve2D::Conic(Conic2D::Ellipse(*self)) }
}

impl ToSameGeometry<Curve2D> for BsplineCurve<Point2> {
    #[inline]
    fn to_same_geometry(&self) -> Curve2D { Curve2D::BsplineCurve(self.clone()) }
}

impl ToSameGeometry<Curve3D> for Line<Point3> {
    #[inline]
    fn to_same_geometry(&self) -> Curve3D { Curve3D::Line(*self) }
}

impl ToSameGeometry<Curve3D> for Processor<TrimmedCurve<UnitCircle<Point3>>, Matrix4> {
    #[inline]
    fn to_same_geometry(&self) -> Curve3D { Curve3D::Conic(Conic3D::Ellipse(*self)) }
}

impl ToSameGeometry<Curve3D> for BsplineCurve<Point3> {
    #[inline]
    fn to_same_geometry(&self) -> Curve3D { Curve3D::BsplineCurve(self.clone()) }
}

impl Conic3D {
    #[must_use = "The geometry posture matrix is returned for coordinate transformation."]
    pub const fn posture(&self) -> Matrix4 {
        match self {
            Self::Ellipse(processor) => *processor.transform(),
            Self::Hyperbola(processor) => *processor.transform(),
            Self::Parabola(processor) => *processor.transform(),
        }
    }
}

impl IncludeCurve<Curve3D> for Plane {
    fn include(&self, curve: &Curve3D) -> bool {
        match curve {
            Curve3D::Line(line) => self.include(line),
            Curve3D::BsplineCurve(bsp) => self.include(bsp),
            Curve3D::NurbsCurve(bsp) => self.include(bsp),
            Curve3D::Conic(conic) => {
                let mat = conic.posture();
                let axis = mat.fixed_view::<3, 1>(0, 2).into_owned();
                axis.cross(&self.normal()).so_small()
            }
            Curve3D::Polyline(poly) => poly
                .iter()
                .all(|p| self.search_parameter(*p, None, 1).is_some()),
            Curve3D::ParameterCurve(curve) => matches!(
                curve.surface().as_ref(),
                Surface::Elementary(ElementarySurface::Plane(surface)) if self == surface
            ),
            Curve3D::SurfaceCurve(curve) => self.include(curve.leader()),
            Curve3D::IntersectionCurve(curve) => self.include(curve.leader().as_ref()),
        }
    }
}

impl ToSameGeometry<Surface> for Plane {
    #[inline]
    fn to_same_geometry(&self) -> Surface { Surface::Elementary(ElementarySurface::Plane(*self)) }
}

impl ToSameGeometry<Surface> for ExtrusionSurface<Curve3D, Vector3> {
    #[inline]
    fn to_same_geometry(&self) -> Surface {
        Surface::Sweep(SweepSurface::ExtrusionSurface(self.clone()))
    }
}

impl ToSameGeometry<Surface> for RevolutionSurface<Curve3D> {
    #[inline]
    fn to_same_geometry(&self) -> Surface {
        let default = || {
            let (curve, origin, axis) = (self.entity_curve().inverse(), self.origin(), self.axis());
            let processor = Processor::new(Self::by_revolution(curve, origin, axis));
            Surface::Sweep(SweepSurface::RevolutionSurface(processor))
        };
        match self.entity_curve() {
            Curve3D::Line(line) => {
                let &Line(p, q) = line;
                let v = q - p;
                let axis = self.axis();
                if v.cross(&axis).so_small() {
                    let o = self.origin();
                    let origin = o + (p - o).dot(&axis) * axis;
                    let revo = RevolutionSurface::by_revolution(*line, origin, axis);
                    let processor = Processor::new(revo);
                    Surface::Elementary(ElementarySurface::CylindricalSurface(processor))
                } else {
                    default()
                }
            }
            _ => default(),
        }
    }
}

#[test]
fn to_same_geometry_revolution_of_axis_parallel_line_is_uninverted_cylinder() {
    let axis = Vector3::z();
    let center = Point3::new(0.5, -0.5, 0.0);
    let radius = 2.0;
    let p = center + radius * Vector3::x();
    let line = Line(p, p + axis);
    let revolution = RevolutionSurface::by_revolution(Curve3D::Line(line), center, axis);

    let surface = revolution.to_same_geometry();

    match surface {
        Surface::Elementary(ElementarySurface::CylindricalSurface(processor)) => {
            assert!(
                processor.orientation(),
                "cylinder from axis-parallel line must not be inverted.",
            );

            let entity = processor.entity();
            assert_eq!(entity.axis(), axis, "cylinder axis must match.");

            let origin = entity.origin();
            assert_near!(origin.z, 0.0);
            let in_plane = origin - center;
            assert_near!(in_plane.dot(&axis), 0.0);

            let profile_distance = (line.0 - origin).norm();
            assert_near!(profile_distance, radius);
        }
        other => panic!("expected cylindrical surface, got {other:?}"),
    }
}

#[test]
fn to_same_geometry_2d_line_round_trip() {
    let line = Line(Point2::new(0.0, 0.0), Point2::new(2.0, 1.0));
    let curve: Curve2D = line.to_same_geometry();
    match curve {
        Curve2D::Line(rebuilt) => assert_eq!(rebuilt, line),
        other => panic!("expected Curve2D::Line, got {other:?}"),
    }
}

#[test]
fn to_same_geometry_2d_ellipse_wraps_in_conic() {
    let scale = Matrix3::new_nonuniform_scaling(&Vector2::new(2.0, 3.0));
    let arc = Processor::with_transform(
        TrimmedCurve::new(UnitCircle::<Point2>::new(), (0.0, TAU)),
        scale,
    );
    let curve: Curve2D = arc.to_same_geometry();
    match curve {
        Curve2D::Conic(Conic2D::Ellipse(rebuilt)) => assert_eq!(rebuilt, arc),
        other => panic!("expected Curve2D::Conic(Conic2D::Ellipse), got {other:?}"),
    }
}

#[test]
fn to_same_geometry_2d_bspline_curve_round_trip() {
    let knots = KnotVector::uniform_knot(2, 2);
    let control = vec![
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(2.0, 0.0),
        Point2::new(3.0, 1.0),
    ];
    let spline = BsplineCurve::new_unchecked(knots, control);
    let curve: Curve2D = spline.to_same_geometry();
    match curve {
        Curve2D::BsplineCurve(rebuilt) => assert_eq!(rebuilt, spline),
        other => panic!("expected Curve2D::BsplineCurve, got {other:?}"),
    }
}

#[test]
fn builder() -> std::result::Result<(), Box<dyn std::error::Error>> {
    use monstertruck_meshing::prelude::*;
    use monstertruck_modeling::builder;
    monstertruck_topology::prelude!(Point3, Curve3D, Surface);

    // cube
    let vertices = builder::vertices([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let edge = builder::line(&vertices[0], &vertices[1]);
    let face = builder::extrude(&edge, Vector3::y());
    let cube: Solid = builder::extrude(&face, Vector3::z());
    let mut poly = cube.triangulation(0.1).to_polygon();
    poly.put_together_same_attrs(1.0e-3).remove_unused_attrs();
    assert_eq!(poly.shell_condition(), ShellCondition::Closed);

    // cylinder
    let vertices = builder::vertices([[1.0, 0.0, 1.0], [1.0, 0.0, 0.0]]);
    let edge = builder::line(&vertices[0], &vertices[1]);
    let mut shell = builder::revolve(
        &edge,
        Point3::origin(),
        Vector3::z(),
        builder::SweepAngle::Closed,
        2,
    )?;
    let boundaries = shell.extract_boundaries();
    assert_eq!(boundaries.len(), 2);
    shell.push(builder::try_attach_plane([boundaries[0].inverse()])?);
    shell.push(builder::try_attach_plane([boundaries[1].inverse()])?);
    let cylinder = Solid::new_unchecked(vec![shell]);
    let mut poly = cylinder.triangulation(0.1).to_polygon();
    poly.put_together_same_attrs(1.0e-3).remove_unused_attrs();
    assert_eq!(poly.shell_condition(), ShellCondition::Closed);

    // torus
    let vertices = builder::vertex([1.5, 0.0, 0.0]);
    let wire = builder::revolve(
        &vertices,
        Point3::new(1.0, 0.0, 0.0),
        Vector3::y(),
        builder::SweepAngle::Closed,
        2,
    )?;
    let face = builder::try_attach_plane([wire])?;
    let torus: Solid = builder::revolve(
        &face,
        Point3::origin(),
        Vector3::z(),
        builder::SweepAngle::Closed,
        2,
    )?;
    let mut poly = torus.triangulation(0.1).to_polygon();
    poly.put_together_same_attrs(1.0e-3).remove_unused_attrs();
    assert_eq!(poly.shell_condition(), ShellCondition::Closed);

    // cylinder hole
    let vertices = builder::vertex([-1.0, -1.0, -1.0]);
    let edge = builder::extrude(&vertices, 2.0 * Vector3::x());
    let face = builder::extrude(&edge, 2.0 * Vector3::y());
    let body: Solid = builder::extrude(&face, 2.0 * Vector3::z());
    let mut shell = body.into_boundaries().pop().unwrap();
    let line = builder::line(
        &builder::vertex(Point3::new(0.5, 0.0, 1.0)),
        &builder::vertex(Point3::new(0.5, 0.0, -1.0)),
    );
    let hole = builder::revolve(
        &line,
        Point3::origin(),
        -Vector3::z(),
        builder::SweepAngle::Closed,
        2,
    )?;
    let boundary = hole.extract_boundaries();
    assert_eq!(boundary.len(), 2);
    if boundary[0][0].front().point().z < 0.0 {
        let _ = shell[0].add_boundary(boundary[0].inverse());
        let _ = shell[5].add_boundary(boundary[1].inverse());
    } else {
        let _ = shell[0].add_boundary(boundary[1].inverse());
        let _ = shell[5].add_boundary(boundary[0].inverse());
    }
    shell.extend(hole);
    let solid = Solid::new_unchecked(vec![shell]);
    let mut poly = solid.triangulation(0.1).to_polygon();
    poly.put_together_same_attrs(1.0e-3).remove_unused_attrs();
    assert_eq!(poly.shell_condition(), ShellCondition::Closed);
    Ok(())
}
