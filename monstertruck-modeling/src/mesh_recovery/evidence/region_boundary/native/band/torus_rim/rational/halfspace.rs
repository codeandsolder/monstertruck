//! Continuous halfspace proof for actual positive-weight rational curves.
use super::{Control, Controls, Interval, MAX_DEPTH, MAX_PIECES, proof_interval_bezier_spans};
use crate::{Edge, Point3, Vector3};
use monstertruck_geometry::prelude::TryIntoHomogeneousBsplineCurve;

#[derive(Clone, Copy)]
struct Halfspace {
    center: Point3,
    direction: Vector3,
    margin: f64,
}

impl Halfspace {
    fn signed(self, point: Control) -> Interval {
        let w = point[3];
        (0..3).fold(w.scale(-self.margin), |sum, i| {
            sum.add_outward(
                point[i]
                    .sub_outward(w.scale(self.center[i]))
                    .scale(self.direction[i]),
            )
        })
    }

    fn span(self, controls: &Controls, depth: usize, work: &mut usize) -> bool {
        if *work == 0 {
            return false;
        }
        *work -= 1;
        if controls
            .values
            .iter()
            .all(|&p| p[3].lo > 0.0 && self.signed(p).lo > 0.0)
        {
            return true;
        }
        let Some((first, last)) = controls.values.first().zip(controls.values.last()) else {
            return false;
        };
        if depth == 0 || self.signed(*first).hi <= 0.0 || self.signed(*last).hi <= 0.0 {
            return false;
        }
        controls
            .split()
            .is_some_and(|spans| spans.iter().all(|span| self.span(span, depth - 1, work)))
    }

    fn vertex(self, point: Point3) -> bool {
        self.signed([point.x, point.y, point.z, 1.0].map(Interval::point))
            .lo
            > 0.0
    }
}

pub(in super::super::super::super) fn curve_inside_halfspace(
    edge: &Edge,
    center: Point3,
    direction: Vector3,
    margin: f64,
) -> bool {
    let halfspace = Halfspace {
        center,
        direction,
        margin,
    };
    if !halfspace.vertex(edge.front().point()) || !halfspace.vertex(edge.back().point()) {
        return false;
    }
    let Some(curve) = edge.curve().try_into_homogeneous_bspline_curve() else {
        return false;
    };
    let Some(spans) = proof_interval_bezier_spans(&curve) else {
        return false;
    };
    let mut work = MAX_PIECES;
    spans
        .iter()
        .all(|span| halfspace.span(span, MAX_DEPTH, &mut work))
}

pub(in super::super::super::super) fn point_inside_halfspace(
    point: Point3,
    center: Point3,
    direction: Vector3,
    margin: f64,
) -> bool {
    Halfspace {
        center,
        direction,
        margin,
    }
    .vertex(point)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn full_curve_not_just_endpoints_or_control_hull() {
        let halfspace = Halfspace {
            center: Point3::new(0.0, 0.0, 0.0),
            direction: Vector3::new(1.0, 0.0, 0.0),
            margin: 0.1,
        };
        let controls = |middle: f64| Controls {
            values: [
                [1.0, 0.0, 0.0, 1.0],
                [middle, 0.5, 0.0, 1.0],
                [1.0, 1.0, 0.0, 1.0],
            ]
            .map(|p| p.map(Interval::point))
            .to_vec(),
            parameter: [0.0, 1.0],
        };
        // Negative control coordinate, but the actual quadratic minimum
        // is 0.4. Subdivision proves the complete span is in the halfspace.
        let mut work = MAX_PIECES;
        assert!(halfspace.span(&controls(-0.2), MAX_DEPTH, &mut work));
        // Both endpoints are positive, but the curve crosses the plane.
        let mut work = MAX_PIECES;
        assert!(!halfspace.span(&controls(-3.0), MAX_DEPTH, &mut work));
    }
}
