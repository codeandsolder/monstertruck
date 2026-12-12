//! Area measurements for planar line and circular-arc boundaries.

use crate::domain::turn;

/// A directed analytic boundary segment in a planar chart.
#[derive(Clone, Copy, Debug)]
pub enum AnalyticEdge {
    /// Straight chord, including a collapsed correspondence slot.
    Line {
        /// Starting point.
        start: [f64; 2],
        /// Ending point.
        end: [f64; 2],
    },
    /// Circular arc with a signed, unwrapped angular interval.
    Circle {
        /// Center of the supporting circle.
        center: [f64; 2],
        /// Positive radius.
        radius: f64,
        /// Starting angle in radians.
        start_angle: f64,
        /// Ending angle in radians.
        end_angle: f64,
    },
}

fn circle_point(center: [f64; 2], radius: f64, angle: f64) -> [f64; 2] {
    let (sin, cos) = angle.sin_cos();
    [
        radius.mul_add(cos, center[0]),
        radius.mul_add(sin, center[1]),
    ]
}

// The direct difference loses essentially all significant bits for small
// sweeps. On |x| <= 1/8 the omitted x^13/13! term is below floating-point
// roundoff relative to the leading x^3/6 term.
fn sweep_minus_sine(sweep: f64) -> f64 {
    if sweep.abs() > 0.125 {
        return sweep - sweep.sin();
    }
    let square = sweep * sweep;
    let coefficient = (-1.0_f64 / 39_916_800.0).mul_add(square, 1.0 / 362_880.0);
    // Alternating expansion: x^3/3! - x^5/5! + ... + x^11/11!
    let coefficient = (-coefficient).mul_add(square, 1.0 / 5040.0);
    let coefficient = (-coefficient).mul_add(square, 1.0 / 120.0);
    let coefficient = (-coefficient).mul_add(square, 1.0 / 6.0);
    sweep * square * coefficient
}

impl AnalyticEdge {
    /// The start point in the supplied chart.
    #[must_use = "Use the starting point of the analytic edge."]
    pub fn start_point(self) -> [f64; 2] {
        match self {
            Self::Line { start, .. } => start,
            Self::Circle {
                center,
                radius,
                start_angle,
                ..
            } => circle_point(center, radius, start_angle),
        }
    }

    fn area_twice_about(self, origin: [f64; 2]) -> Option<f64> {
        let local = |point: [f64; 2]| [point[0] - origin[0], point[1] - origin[1]];
        let (start, end, correction) = match self {
            Self::Line { start, end } => (local(start), local(end), 0.0),
            Self::Circle {
                center,
                radius,
                start_angle,
                end_angle,
            } => {
                if !radius.is_finite() || radius <= 0.0 {
                    return None;
                }
                let center = local(center);
                let sweep = end_angle - start_angle;
                let start = circle_point(center, radius, start_angle);
                let end = circle_point(center, radius, end_angle);
                let correction = radius * (radius * sweep_minus_sine(sweep));
                (start, end, correction)
            }
        };
        if !start
            .into_iter()
            .chain(end)
            .chain([correction])
            .all(f64::is_finite)
        {
            return None;
        }
        let area = turn([0.0, 0.0], start, end) + correction;
        area.is_finite().then_some(area)
    }
}

/// Twice the signed area of a closed analytic boundary.
///
/// Integrates each directed chord about a local origin and adds the
/// exact circular segment correction. Missing or unsupported edges,
/// empty boundaries and nonfinite arithmetic return no measurement.
/// The caller is responsible for topology and continuity certification.
#[must_use = "Use only a complete analytic area measurement."]
pub fn analytic_area_twice(edges: impl IntoIterator<Item = Option<AnalyticEdge>>) -> Option<f64> {
    let mut edges = edges.into_iter();
    let first = edges.next()??;
    let origin = first.start_point();
    if !origin.into_iter().all(f64::is_finite) {
        return None;
    }
    let sum = edges.try_fold(first.area_twice_about(origin)?, |area, edge| {
        let sum = area + edge?.area_twice_about(origin)?;
        sum.is_finite().then_some(sum)
    })?;
    Some(sum)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{PI, TAU};

    #[test]
    fn translated_semicircle_and_reverse_have_exact_signed_area() {
        for center in [[0.0, 0.0], [1.0e12, -1.0e12]] {
            let start = [center[0] - 2.0, center[1]];
            let end = [center[0] + 2.0, center[1]];
            let line = AnalyticEdge::Line { start, end };
            let arc = AnalyticEdge::Circle {
                center,
                radius: 2.0,
                start_angle: 0.0,
                end_angle: PI,
            };
            let area = analytic_area_twice([Some(line), Some(arc)]);
            assert!(area.is_some_and(|area| (-4.0_f64).mul_add(PI, area).abs() < 1.0e-12));
            let reversed = [
                Some(AnalyticEdge::Circle {
                    center,
                    radius: 2.0,
                    start_angle: PI,
                    end_angle: 0.0,
                }),
                Some(AnalyticEdge::Line {
                    start: end,
                    end: start,
                }),
            ];
            assert!(
                analytic_area_twice(reversed)
                    .is_some_and(|area| 4.0_f64.mul_add(PI, area).abs() < 1.0e-12)
            );
        }
    }

    #[test]
    fn shallow_circular_segment_retains_area_and_full_circle_is_not_a_chord() {
        let angle = 1.0e-8_f64;
        let arc = AnalyticEdge::Circle {
            center: [0.0, 0.0],
            radius: 1.0,
            start_angle: 0.0,
            end_angle: angle,
        };
        let chord = AnalyticEdge::Line {
            start: circle_point([0.0, 0.0], 1.0, angle),
            end: [1.0, 0.0],
        };
        let expected = 1.0e-24 / 6.0;
        assert!(
            analytic_area_twice([Some(arc), Some(chord)])
                .is_some_and(|area| (area / expected - 1.0).abs() < 1.0e-12)
        );
        let full = AnalyticEdge::Circle {
            center: [1.0e12, -1.0e12],
            radius: 2.0,
            start_angle: 0.0,
            end_angle: TAU,
        };
        assert!(
            analytic_area_twice([Some(full)])
                .is_some_and(|area| (-4.0_f64).mul_add(TAU, area).abs() < 1.0e-12)
        );
    }

    #[test]
    fn unavailable_or_invalid_edges_cannot_supply_a_partial_area() {
        let line = AnalyticEdge::Line {
            start: [0.0, 0.0],
            end: [1.0, 0.0],
        };
        assert!(analytic_area_twice([Some(line), None]).is_none());
        assert!(analytic_area_twice([]).is_none());
        assert!(
            analytic_area_twice([Some(AnalyticEdge::Circle {
                center: [0.0, 0.0],
                radius: -1.0,
                start_angle: 0.0,
                end_angle: PI
            })])
            .is_none()
        );
        assert!(
            analytic_area_twice([Some(AnalyticEdge::Line {
                start: [0.0, 0.0],
                end: [f64::NAN, 1.0]
            })])
            .is_none()
        );
    }
}
