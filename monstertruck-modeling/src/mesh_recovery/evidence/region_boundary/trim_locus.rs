//! Finite source-locus evidence, independent of analytic carrier incidence.
//! A sparse trim can agree exactly at both endpoints yet make a large
//! excursion along an oblique intersection. Test each original chord.

use super::{ContactCircleEvidence, RegionBoundaryEdge, SharedTrimGeometry};
use crate::{Curve, Edge, InnerSpace, NurbsCurve, Point3};
use monstertruck_geometry::{
    analytic_line_segment::bound_nurbs_segment_locus, prelude::TryIntoHomogeneousBsplineCurve,
};
use monstertruck_topology::GeometryAccess;

fn line_bound(
    [start, end]: [Point3; 2],
    source: impl IntoIterator<Item = Point3>,
    endpoints: [Point3; 2],
) -> f64 {
    let length = (end - start).magnitude();
    if !length.is_finite() || length <= 0.0 {
        return f64::INFINITY;
    }
    let direction = (end - start) / length;
    // The source polyline is continuous. Its projection covers the finite
    // target line except for endpoint displacement; the convex distance
    // to the finite segment attains its maximum at source vertices.
    let endpoints = (endpoints[0] - start)
        .magnitude()
        .max((endpoints[1] - end).magnitude());
    source.into_iter().fold(endpoints, |bound, point| {
        let p = point - start;
        let along = p.dot(direction).clamp(0.0, length);
        bound.max((p - direction * along).magnitude())
    })
}

fn circle_bound(
    circle: ContactCircleEvidence,
    fitted: [Point3; 2],
    source: [Point3; 2],
) -> Option<(f64, f64)> {
    let project = |p: Point3| {
        let delta = p - circle.center;
        let radial = delta - circle.normal * delta.dot(circle.normal);
        let norm = radial.magnitude();
        (norm > 0.0 && norm.is_finite()).then(|| radial / norm)
    };
    let a = project(fitted[0])?;
    let b = project(fitted[1])?;
    let step = circle.normal.dot(a.cross(b)).atan2(a.dot(b));
    let endpoint_displacement = (circle.center + a * circle.radius - source[0])
        .magnitude()
        .max((circle.center + b * circle.radius - source[1]).magnitude());
    // Sagitta of the minor circular arc, plus the Hausdorff displacement
    // of the endpoint-aligned chord. Stable for small angles.
    Some((
        (2.0 * circle.radius).mul_add((step * 0.25).sin().powi(2), endpoint_displacement),
        step,
    ))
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
        return line_bound(
            line.endpoints,
            ids.iter().map(|&id| source[id]),
            [source[ids[0]], source[ids[ids.len() - 1]]],
        ) <= budget;
    }
    ids.windows(2).all(|pair| {
        let chord = [source[pair[0]], source[pair[1]]];
        let endpoints = [fitted[pair[0]], fitted[pair[1]]];
        if let SharedTrimGeometry::Circle(circle) = geometry {
            return circle_bound(circle, endpoints, chord)
                .is_some_and(|(bound, _)| bound <= budget);
        }
        section_curve(geometry, endpoints, tolerance)
            .is_some_and(|curve| curve_within_chord(&curve, chord, budget))
    })
}

fn curve_within_chord(curve: &Curve, chord: [Point3; 2], budget: f64) -> bool {
    curve
        .try_into_homogeneous_bspline_curve()
        .and_then(|curve| {
            bound_nurbs_segment_locus(&NurbsCurve::new(curve), chord[0], chord[1], budget)
        })
        .is_some_and(|bound| bound <= budget)
}

/// The same finite-source allowance for the actual constructed edge, not
/// merely the fitted hypothesis. Recheck after every junction transaction.
#[derive(Clone, Copy)]
pub(super) struct NativeSourceLocus<'a> {
    pub source: &'a [Point3],
    pub fitted: &'a [Point3],
    pub budget: f64,
}

impl NativeSourceLocus<'_> {
    pub(super) fn contains(
        self,
        geometry: SharedTrimGeometry,
        native: &Edge,
        path: &[RegionBoundaryEdge],
    ) -> bool {
        let Some(first) = path.first() else {
            return false;
        };
        let Some(last) = path.last() else {
            return false;
        };
        if !self.budget.is_finite()
            || self.budget <= 0.0
            || path
                .iter()
                .flat_map(|edge| edge.vertices)
                .any(|id| id >= self.source.len() || id >= self.fitted.len())
            || path
                .windows(2)
                .any(|edges| edges[0].vertices[1] != edges[1].vertices[0])
        {
            return false;
        }
        let endpoints = [native.front().point(), native.back().point()];
        let source_endpoints = [
            self.source[first.vertices[0]],
            self.source[last.vertices[1]],
        ];
        match geometry {
            SharedTrimGeometry::Line(_) => {
                line_bound(
                    endpoints,
                    path.iter()
                        .map(|edge| self.source[edge.vertices[0]])
                        .chain([source_endpoints[1]]),
                    source_endpoints,
                ) <= self.budget
            }
            SharedTrimGeometry::Circle(circle) => {
                // Native circles can combine several original chords. Use
                // their actual reconciled endpoints and the ordered interior
                // projected samples to partition that same directed arc.
                let mut sweep = 0.0;
                path.iter().enumerate().all(|(index, edge)| {
                    let [a, b] = edge.vertices;
                    let start = if index == 0 {
                        endpoints[0]
                    } else {
                        self.fitted[a]
                    };
                    let end = if index + 1 == path.len() {
                        endpoints[1]
                    } else {
                        self.fitted[b]
                    };
                    let Some((bound, step)) =
                        circle_bound(circle, [start, end], [self.source[a], self.source[b]])
                    else {
                        return false;
                    };
                    let directed = step * circle.signed_sweep_radians.signum();
                    sweep += directed;
                    bound <= self.budget && directed > 0.0 && sweep < std::f64::consts::TAU
                })
            }
            // Every noncircular angular interval is one original chord.
            SharedTrimGeometry::Conic(_)
            | SharedTrimGeometry::ToroidalSection(_)
            | SharedTrimGeometry::LinearSection(_) => {
                path.len() == 1
                    && native.with_geometry(|curve| {
                        curve_within_chord(curve, source_endpoints, self.budget)
                    })
            }
            SharedTrimGeometry::Unresolved => false,
        }
    }
}
