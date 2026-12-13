//! Analytic area and containment for planar line and circular-arc boundaries.

use crate::domain::{edge_winding, turn};
use monstertruck_core::{Point2, point_segment_distance_squared, scalar::angle_on_arc};
use std::f64::consts::{PI, TAU};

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

    /// The end point in the supplied chart.
    #[must_use = "Use the ending point of the analytic edge."]
    pub fn end_point(self) -> [f64; 2] {
        match self {
            Self::Line { end, .. } => end,
            Self::Circle {
                center,
                radius,
                end_angle,
                ..
            } => circle_point(center, radius, end_angle),
        }
    }

    fn translated(self, origin: [f64; 2]) -> Self {
        let local = |p: [f64; 2]| [p[0] - origin[0], p[1] - origin[1]];
        match self {
            Self::Line { start, end } => Self::Line {
                start: local(start),
                end: local(end),
            },
            Self::Circle {
                center,
                radius,
                start_angle,
                end_angle,
            } => Self::Circle {
                center: local(center),
                radius,
                start_angle,
                end_angle,
            },
        }
    }

    fn rotated(self, angle: f64, sin: f64, cos: f64) -> Self {
        let rotate = |[x, y]: [f64; 2]| [x.mul_add(cos, y * sin), y.mul_add(cos, -x * sin)];
        match self {
            Self::Line { start, end } => Self::Line {
                start: rotate(start),
                end: rotate(end),
            },
            Self::Circle {
                center,
                radius,
                start_angle,
                end_angle,
            } => Self::Circle {
                center: rotate(center),
                radius,
                start_angle: start_angle - angle,
                end_angle: end_angle - angle,
            },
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

/// Independent physical and angular tolerances for analytic ray containment.
#[derive(Clone, Copy, Debug)]
pub struct ContainmentTolerance {
    /// Physical boundary exclusion and endpoint closure distance.
    pub margin: f64,
    /// Minimum resolvable line length or circle radius.
    pub minimum_length: f64,
    /// Minimum resolvable arc sweep and full-revolution roundoff allowance.
    pub angular: f64,
}

impl ContainmentTolerance {
    fn valid(self) -> bool {
        [self.margin, self.minimum_length, self.angular]
            .into_iter()
            .all(|v| v.is_finite() && v >= 0.0)
            && self.angular < PI
    }
}

fn distance(a: [f64; 2], b: [f64; 2]) -> f64 { (a[0] - b[0]).hypot(a[1] - b[1]) }

fn validate_edge(edge: AnalyticEdge, tolerance: ContainmentTolerance) -> Option<[[f64; 2]; 2]> {
    match edge {
        AnalyticEdge::Line { start, end } => {
            let length = distance(start, end);
            if !length.is_finite() || length <= tolerance.minimum_length {
                return None;
            }
        }
        AnalyticEdge::Circle {
            center,
            radius,
            start_angle,
            end_angle,
        } => {
            let sweep = (end_angle - start_angle).abs();
            if !center
                .into_iter()
                .chain([radius, sweep])
                .all(f64::is_finite)
                || radius <= tolerance.minimum_length
                || sweep <= tolerance.angular
                || sweep > TAU + tolerance.angular
            {
                return None;
            }
        }
    }
    let endpoints = [edge.start_point(), edge.end_point()];
    endpoints
        .into_iter()
        .flatten()
        .all(f64::is_finite)
        .then_some(endpoints)
}

fn line_crossings(start: [f64; 2], end: [f64; 2], margin: f64) -> Option<bool> {
    let squared = point_segment_distance_squared(
        Point2::new(0.0, 0.0),
        Point2::from(start),
        Point2::from(end),
    );
    if !squared.is_finite()
        || squared.sqrt() <= margin
        || start[1].abs() <= margin
        || end[1].abs() <= margin
    {
        return None;
    }
    let result = edge_winding(start, end, [0.0; 2])?;
    (!result.on_boundary).then_some(result.crossings != 0)
}

fn circle_crossings(edge: AnalyticEdge, tolerance: ContainmentTolerance) -> Option<bool> {
    let AnalyticEdge::Circle {
        center,
        radius,
        start_angle,
        end_angle,
    } = edge
    else {
        return None;
    };
    let full = (end_angle - start_angle).abs() >= TAU - tolerance.angular;
    let relative = center.map(|v| -v);
    let radial = relative[0].hypot(relative[1]);
    let angle = relative[1].atan2(relative[0]);
    let margin = tolerance.margin;
    if !radial.is_finite()
        || ((radial - radius).abs() <= margin
            && (full || angle_on_arc(angle, start_angle, end_angle, 0.0)))
    {
        return None;
    }
    if !full {
        for p in [edge.start_point(), edge.end_point()] {
            if p[0].hypot(p[1]) <= margin || p[1].abs() <= margin {
                return None;
            }
        }
    }
    let dy = relative[1];
    if dy.abs() >= radius - margin {
        return ((dy.abs() - radius).abs() > margin).then_some(false);
    }
    let y = dy / radius;
    let dx = radius * ((1.0 - y.abs()) * (1.0 + y.abs())).sqrt();
    if !dx.is_finite() {
        return None;
    }
    let crossings = [dx, -dx]
        .into_iter()
        .filter(|&x| {
            center[0] + x > 0.0 && (full || angle_on_arc(dy.atan2(x), start_angle, end_angle, 0.0))
        })
        .count();
    Some(crossings == 1)
}

/// Odd-even inclusion for a complete closed analytic ring.
///
/// Selects a ray separated from all endpoints and circle tangencies, then
/// evaluates analytic crossings in a chart translated to the query. No
/// polygonal approximation, perturbed query or provenance allocation is
/// needed. Open rings, unresolved boundary contacts and invalid edges
/// return `None`. This measures a ring, not its simplicity or solid validity.
#[must_use = "Only a resolved analytic inclusion result classifies a point."]
pub fn analytic_contains(
    edges: impl Iterator<Item = Option<AnalyticEdge>> + Clone,
    point: [f64; 2],
    tolerance: ContainmentTolerance,
) -> Option<bool> {
    if !tolerance.valid() || !point.into_iter().all(f64::is_finite) {
        return None;
    }
    let mut local = edges.map(|edge| Some(edge?.translated(point)));
    let mut scan = local.clone();
    let first = scan.next()??;
    let [first_start, first_end] = validate_edge(first, tolerance)?;
    // A single closed circle needs no ray, endpoint angle sorting or
    // tangent calculation. Still verify its authored angular closure.
    if scan.next().is_none()
        && let AnalyticEdge::Circle {
            center,
            radius,
            start_angle,
            end_angle,
        } = first
        && (end_angle - start_angle).abs() >= TAU - tolerance.angular
        && distance(first_start, first_end) <= tolerance.margin
    {
        let radial = center[0].hypot(center[1]);
        return (radial.is_finite() && (radial - radius).abs() > tolerance.margin)
            .then_some(radial < radius);
    }
    let mut forbidden = Vec::new();
    let mut previous = first_end;
    for (index, edge) in local.clone().enumerate() {
        let edge = edge?;
        let [start, end] = validate_edge(edge, tolerance)?;
        if index != 0 && distance(previous, start) > tolerance.margin {
            return None;
        }
        previous = end;
        for vertex in [start, end] {
            if vertex[0].hypot(vertex[1]) <= tolerance.margin {
                return None;
            }
            forbidden.push(vertex[1].atan2(vertex[0]).rem_euclid(PI));
        }
        if let AnalyticEdge::Circle { center, radius, .. } = edge {
            let radial = center[0].hypot(center[1]);
            if !radial.is_finite() {
                return None;
            }
            if radial >= radius {
                let bearing = center[1].atan2(center[0]);
                let tangent = (radius / radial).asin();
                forbidden.extend([
                    (bearing - tangent).rem_euclid(PI),
                    (bearing + tangent).rem_euclid(PI),
                ]);
            }
        }
    }
    if distance(previous, first_start) > tolerance.margin {
        return None;
    }
    forbidden.sort_by(f64::total_cmp);
    forbidden.push(*forbidden.first()? + PI);
    let interval = forbidden
        .windows(2)
        .max_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))?;
    let angle = interval[0].midpoint(interval[1]);
    let (sin, cos) = angle.sin_cos();
    local.try_fold(false, |inside, edge| {
        let edge = edge?.rotated(angle, sin, cos);
        let crosses = match edge {
            AnalyticEdge::Line { start, end } => line_crossings(start, end, tolerance.margin)?,
            AnalyticEdge::Circle { .. } => circle_crossings(edge, tolerance)?,
        };
        Some(inside ^ crosses)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{PI, TAU};

    #[test]
    fn analytic_containment_handles_translated_curves_both_directions_and_boundary_contacts() {
        let tolerance = ContainmentTolerance {
            margin: 1.0e-7,
            minimum_length: 1.0e-12,
            angular: 1.0e-10,
        };
        for center in [[0.0, 0.0], [1.0e12, -1.0e12]] {
            let left = [center[0] - 2.0, center[1]];
            let right = [center[0] + 2.0, center[1]];
            for reversed in [false, true] {
                let edges = [
                    Some(AnalyticEdge::Line {
                        start: if reversed { right } else { left },
                        end: if reversed { left } else { right },
                    }),
                    Some(AnalyticEdge::Circle {
                        center,
                        radius: 2.0,
                        start_angle: if reversed { PI } else { 0.0 },
                        end_angle: if reversed { 0.0 } else { PI },
                    }),
                ];
                assert_eq!(
                    analytic_contains(edges.into_iter(), [center[0], center[1] + 1.0], tolerance),
                    Some(true)
                );
                assert_eq!(
                    analytic_contains(edges.into_iter(), [center[0], center[1] - 1.0], tolerance),
                    Some(false)
                );
                assert_eq!(
                    analytic_contains(edges.into_iter(), [center[0], center[1] + 2.0], tolerance),
                    None
                );
                assert_eq!(
                    analytic_contains(edges.into_iter(), center, tolerance),
                    None
                );
                assert_eq!(
                    analytic_contains(edges.into_iter().take(1), center, tolerance),
                    None
                );
            }
            let full = Some(AnalyticEdge::Circle {
                center,
                radius: 2.0,
                start_angle: 0.0,
                end_angle: TAU,
            });
            assert_eq!(
                analytic_contains([full].into_iter(), center, tolerance),
                Some(true)
            );
            assert_eq!(
                analytic_contains([full, None].into_iter(), center, tolerance),
                None
            );
            let invalid = Some(AnalyticEdge::Circle {
                center,
                radius: 2.0,
                start_angle: 0.0,
                end_angle: 2.0 * TAU,
            });
            assert_eq!(
                analytic_contains([invalid].into_iter(), center, tolerance),
                None
            );
        }
    }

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
