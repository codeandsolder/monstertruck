//! Finite source-locus evidence, independent of analytic carrier incidence.
//! A sparse trim can agree exactly at both endpoints yet make a large
//! excursion along an oblique intersection. Test each original chord.

use super::{ContactCircleEvidence, ContactLineEvidence, SharedTrimGeometry};
use crate::{Curve, InnerSpace, NurbsCurve, Point3};
use monstertruck_geometry::{
    analytic_line_segment::bound_nurbs_segment_locus, prelude::TryIntoHomogeneousBsplineCurve,
};

fn line_bound(line: ContactLineEvidence, source: &[Point3], ids: &[usize]) -> f64 {
    let [start, end] = line.endpoints;
    // The source polyline is continuous. Its projection covers the finite
    // target line except for endpoint displacement; the convex distance
    // to the finite segment attains its maximum at source vertices.
    let endpoints = (source[ids[0]] - start)
        .magnitude()
        .max((source[ids[ids.len() - 1]] - end).magnitude());
    ids.iter().fold(endpoints, |bound, &id| {
        let p = source[id] - start;
        let along = p.dot(line.direction).clamp(0.0, line.chord_length);
        bound.max((p - line.direction * along).magnitude())
    })
}

fn circle_bound(
    circle: ContactCircleEvidence,
    fitted: [Point3; 2],
    source: [Point3; 2],
) -> Option<f64> {
    let project = |p: Point3| {
        let delta = p - circle.center;
        let radial = delta - circle.normal * delta.dot(circle.normal);
        let norm = radial.magnitude();
        (norm > 0.0 && norm.is_finite()).then(|| radial / norm)
    };
    let a = project(fitted[0])?;
    let b = project(fitted[1])?;
    let step = circle.normal.dot(a.cross(b)).atan2(a.dot(b)).abs();
    let endpoint_displacement = (circle.center + a * circle.radius - source[0])
        .magnitude()
        .max((circle.center + b * circle.radius - source[1]).magnitude());
    // Sagitta of the minor circular arc, plus the Hausdorff displacement
    // of the endpoint-aligned chord. Stable for small angles.
    Some(endpoint_displacement + 2.0 * circle.radius * (step * 0.25).sin().powi(2))
}

fn section_curve(
    geometry: SharedTrimGeometry,
    [a, b]: [Point3; 2],
    tolerance: f64,
) -> Option<Curve> {
    match geometry {
        SharedTrimGeometry::Conic(section) => section.native_curve(
            section.projected(a)?,
            section.projected(b)?,
            section.angular_step(a, b)?,
            tolerance,
        ),
        SharedTrimGeometry::ToroidalSection(section) => section.native_curve(
            section.projected(a)?,
            section.projected(b)?,
            section.angular_step(a, b)?,
            tolerance,
        ),
        SharedTrimGeometry::LinearSection(section) => section.native_curve(
            section.projected(a)?,
            section.projected(b)?,
            section.angular_step(a, b)?,
            tolerance,
        ),
        _ => None,
    }
}

pub(super) fn within_source_locus(
    geometry: SharedTrimGeometry,
    fitted: &[Point3],
    source: &[Point3],
    ids: &[usize],
    tolerance: f64,
    budget: f64,
) -> bool {
    if let SharedTrimGeometry::Line(line) = geometry {
        return line_bound(line, source, ids) <= budget;
    }
    ids.windows(2).all(|pair| {
        let chord = [source[pair[0]], source[pair[1]]];
        let endpoints = [fitted[pair[0]], fitted[pair[1]]];
        if let SharedTrimGeometry::Circle(circle) = geometry {
            return circle_bound(circle, endpoints, chord).is_some_and(|bound| bound <= budget);
        }
        section_curve(geometry, endpoints, tolerance)
            .and_then(|curve| curve.try_into_homogeneous_bspline_curve())
            .and_then(|curve| {
                bound_nurbs_segment_locus(&NurbsCurve::new(curve), chord[0], chord[1], budget)
            })
            .is_some_and(|bound| bound <= budget)
    })
}
