//! Modeling adapter for shared certified piecewise cubic sections.
use crate::{Curve, Point3};
pub(super) use monstertruck_geometry::analytic_section_spline::anchored_hermite;

pub(super) fn section_curve(
    start: f64,
    end: f64,
    endpoints: [Point3; 2],
    cubic: impl Fn(f64, f64, [Option<Point3>; 2]) -> Option<[Point3; 4]>,
) -> Option<Curve> {
    monstertruck_geometry::analytic_section_spline::section_curve(start, end, endpoints, cubic)
        .map(Curve::BsplineCurve)
}
