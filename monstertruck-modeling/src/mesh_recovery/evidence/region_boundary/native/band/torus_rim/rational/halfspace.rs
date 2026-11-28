//! Continuous halfspace proof for actual positive-weight rational curves.
use super::{Control, Controls, Interval, MAX_DEPTH, MAX_PIECES, controls};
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
            sum.add(
                point[i]
                    .sub(w.scale(self.center[i]))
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
            .iter()
            .all(|span| self.span(span, depth - 1, work))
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
    let Some(spans) = controls::spans(&curve) else {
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
