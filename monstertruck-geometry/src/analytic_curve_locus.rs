//! Parameter-independent symmetric distance bounds for finite rational curves.
//!
//! Positive-weight interval Bernstein hulls certify each curve against a union
//! of finite chords. Directed distances of the two chord unions are bounded
//! using convex distance to individual target segments and adaptive subdivision.
//! No nearest-parameter solver or equal parameter speed is assumed.

use crate::{IntervalBezierSpan, IntervalControl, prelude::*, proof_interval_bezier_spans};
use monstertruck_core::interval::Interval;

const MAX_SEGMENTS: usize = 16_384;
const MAX_DISTANCE_WORK: usize = 64_000_000;
const MAX_DEPTH: u8 = 40;
type Point = [f64; 3];

#[derive(Clone, Copy)]
struct Segment {
    start: Point,
    end: Point,
}

fn difference(a: Point, b: Point) -> [Interval; 3] {
    std::array::from_fn(|i| Interval::point(a[i]).sub_outward(Interval::point(b[i])))
}

fn norm(v: [Interval; 3]) -> Option<Interval> {
    v.into_iter()
        .fold(Interval::point(0.0), |sum, x| sum.add_outward(x.square()))
        .sqrt()
}

fn dot(a: [Interval; 3], b: [Interval; 3]) -> Interval {
    (0..3).fold(Interval::point(0.0), |sum, i| {
        sum.add_outward(a[i].mul_outward(b[i]))
    })
}

impl Segment {
    fn distance(self, p: Point) -> Option<Interval> {
        let d = difference(self.end, self.start);
        let q = difference(p, self.start);
        let denominator = d
            .into_iter()
            .fold(Interval::point(0.0), |sum, x| sum.add_outward(x.square()));
        if denominator.lo <= 0.0 {
            // A zero or numerically unresolved chord is still a valid set.
            let distance = norm(q)?;
            let length = norm(d)?.hi;
            return Some(Interval::range(
                (distance.lo - length).next_down().max(0.0),
                distance.hi,
            ));
        }
        let t = dot(q, d).checked_div(denominator)?;
        let t = Interval::range(t.lo.clamp(0.0, 1.0), t.hi.clamp(0.0, 1.0));
        norm(std::array::from_fn(|i| {
            q[i].sub_outward(d[i].mul_outward(t))
        }))
    }

    fn bbox_can_improve(self, p: Point, best: f64) -> bool {
        (0..3).all(|i| {
            let lo = self.start[i].min(self.end[i]);
            let hi = self.start[i].max(self.end[i]);
            (lo - p[i]).next_down().max((p[i] - hi).next_down()) <= best
        })
    }
}

fn cartesian(control: &IntervalControl) -> Option<[Interval; 3]> {
    Some([
        control[0].checked_div(control[3])?,
        control[1].checked_div(control[3])?,
        control[2].checked_div(control[3])?,
    ])
}

fn chord_enclosure(span: &IntervalBezierSpan) -> Option<(Segment, f64)> {
    let midpoint = |p: &IntervalControl| Some(cartesian(p)?.map(Interval::mid));
    let chord = Segment {
        start: midpoint(span.values.first()?)?,
        end: midpoint(span.values.last()?)?,
    };
    let upper = span.values.iter().try_fold(0.0_f64, |upper, control| {
        let position = cartesian(control)?;
        let center = position.map(Interval::mid);
        let error = norm(std::array::from_fn(|i| {
            position[i].sub_outward(Interval::point(center[i]))
        }))?
        .hi;
        Some(upper.max((chord.distance(center)?.hi + error).next_up()))
    })?;
    // Distance to a convex segment is convex, hence the hull bounds the
    // entire span. Projection of the continuous span covers the interval
    // between its endpoint projections; the remaining chord ends lie within
    // the same bound of the respective actual endpoints (their interval boxes
    // are included above, with an explicit endpoint distance below).
    let endpoint_error = [
        (span.values.first()?, chord.start),
        (span.values.last()?, chord.end),
    ]
    .into_iter()
    .try_fold(0.0_f64, |upper, (p, q)| {
        let position = cartesian(p)?;
        let error = norm(std::array::from_fn(|i| {
            position[i].sub_outward(Interval::point(q[i]))
        }))?
        .hi;
        Some(upper.max(error))
    })?;
    Some((chord, upper.max(endpoint_error)))
}

struct ChordUnion {
    segments: Vec<Segment>,
    error: f64,
}

impl ChordUnion {
    fn new(curve: &NurbsCurve<Vector4>, tolerance: f64) -> Option<Self> {
        let mut pending = proof_interval_bezier_spans(curve.non_rationalized())?
            .into_iter()
            .rev()
            .map(|s| (s, 0_u8))
            .collect::<Vec<_>>();
        let mut segments = Vec::new();
        let mut error = 0.0_f64;
        while let Some((span, depth)) = pending.pop() {
            let (chord, bound) = chord_enclosure(&span)?;
            if !bound.is_finite() {
                return None;
            }
            if bound <= tolerance
                || depth >= MAX_DEPTH
                || segments.len() + pending.len() + 2 > MAX_SEGMENTS
            {
                error = error.max(bound);
                segments.push(chord);
            } else {
                let [left, right] = span.split()?;
                pending.push((right, depth + 1));
                pending.push((left, depth + 1));
            }
        }
        (!segments.is_empty()).then_some(Self { segments, error })
    }
}

#[derive(Clone, Copy)]
struct Nearest {
    distance: Interval,
    target: Segment,
}

fn nearest(p: Point, targets: &[Segment], work: &mut usize) -> Option<Nearest> {
    *work = work.checked_add(targets.len())?;
    if *work > MAX_DISTANCE_WORK {
        return None;
    }
    let mut target = *targets.first()?;
    let mut best = target.distance(p)?;
    for &segment in &targets[1..] {
        if !segment.bbox_can_improve(p, best.hi) {
            continue;
        }
        let distance = segment.distance(p)?;
        if distance.hi < best.hi {
            target = segment;
        }
        best = Interval {
            lo: best.lo.min(distance.lo),
            hi: best.hi.min(distance.hi),
        };
    }
    Some(Nearest {
        distance: best,
        target,
    })
}

#[derive(Clone, Copy)]
struct DirectedSpan {
    start: Point,
    end: Point,
    a: Nearest,
    b: Nearest,
    depth: u8,
    rounding: f64,
}

impl DirectedSpan {
    fn upper(self) -> Option<f64> {
        // Both endpoint distances to a fixed target segment bound every
        // convex combination of the endpoints, even if the nearest segment
        // changes somewhere inside this source segment.
        Some(
            self.a
                .distance
                .hi
                .max(self.a.target.distance(self.end)?.hi)
                .min(
                    self.b
                        .distance
                        .hi
                        .max(self.b.target.distance(self.start)?.hi),
                ),
        )
    }
}

fn directed(
    source: &[Segment],
    target: &[Segment],
    gap: f64,
    work: &mut usize,
) -> Option<Interval> {
    let mut spans = Vec::with_capacity(source.len());
    let mut lower = 0.0_f64;
    for &Segment { start, end } in source {
        let a = nearest(start, target, work)?;
        let b = nearest(end, target, work)?;
        lower = lower.max(a.distance.lo).max(b.distance.lo);
        spans.push(DirectedSpan {
            start,
            end,
            a,
            b,
            depth: 0,
            rounding: 0.0,
        });
    }
    let mut upper = 0.0_f64;
    while let Some(span) = spans.pop() {
        let bound = (span.upper()? + span.rounding).next_up();
        if bound <= lower + gap
            || span.depth >= MAX_DEPTH
            || work.saturating_add(target.len()) > MAX_DISTANCE_WORK
        {
            upper = upper.max(bound);
            continue;
        }
        let middle = std::array::from_fn(|i| span.start[i].midpoint(span.end[i]));
        // A rounded midpoint need not be exactly on the segment. Charge its
        // distance to the mathematical midpoint to both directed bounds.
        let error = norm(std::array::from_fn(|i| {
            Interval::point(span.start[i])
                .add_outward(Interval::point(span.end[i]))
                .scale(0.5)
                .sub_outward(Interval::point(middle[i]))
        }))?
        .hi;
        if middle == span.start || middle == span.end || error >= gap * 0.25 {
            upper = upper.max(bound);
            continue;
        }
        let m = nearest(middle, target, work)?;
        let rounding = (span.rounding + error).next_up();
        lower = lower.max((m.distance.lo - rounding).next_down().max(0.0));
        let left = DirectedSpan {
            end: middle,
            b: m,
            depth: span.depth + 1,
            rounding,
            ..span
        };
        let right = DirectedSpan {
            start: middle,
            a: m,
            depth: span.depth + 1,
            rounding,
            ..span
        };
        spans.push(right);
        spans.push(left);
    }
    Some(Interval::range(lower, upper.max(lower)))
}

fn normalized_curve_controls(curve: &NurbsCurve<Vector4>) -> Option<Vec<IntervalControl>> {
    if !crate::analytic_curve_incidence::valid(curve.non_rationalized()) {
        return None;
    }
    let points = curve.non_rationalized().control_points();
    let max_weight = points.iter().map(|p| p.w).fold(0.0_f64, f64::max);
    if max_weight <= 0.0 || !max_weight.is_finite() {
        return None;
    }
    points
        .iter()
        .map(|p| {
            let q = [p.x, p.y, p.z, p.w];
            let denominator = Interval::point(max_weight);
            Some([
                Interval::point(q[0]).checked_div(denominator)?,
                Interval::point(q[1]).checked_div(denominator)?,
                Interval::point(q[2]).checked_div(denominator)?,
                Interval::point(q[3]).checked_div(denominator)?,
            ])
        })
        .collect()
}

/// Bound the complete same-parameter displacement between positive rational
/// curves with the same knot basis. A uniform positive homogeneous scaling
/// of either curve is immaterial. Used for serialization round-trip proofs;
/// for unrelated parameterizations use [`bound_curve_loci`] instead.
#[must_use = "a serialized curve needs a whole-domain round-trip bound"]
pub fn bound_same_basis_curve_displacement(
    a: &NurbsCurve<Vector4>,
    b: &NurbsCurve<Vector4>,
) -> Option<f64> {
    use crate::analytic_bezier_partition::{rational_control_difference, same_algebraic_knot};
    if a.degree() != b.degree()
        || a.knot_vector().len() != b.knot_vector().len()
        || !a
            .knot_vector()
            .iter()
            .zip(b.knot_vector().iter())
            .all(|(&x, &y)| same_algebraic_knot(x, y))
    {
        return None;
    }
    rational_control_difference(
        &normalized_curve_controls(a)?,
        &normalized_curve_controls(b)?,
    )
}

/// Bound the complete displacement from exact Cartesian STEP control
/// coordinates and weights to an in-memory homogeneous curve in the same
/// knot basis. Enclose the unit conversion, weight normalization and
/// homogeneous multiplication rather than trusting their rounded results.
#[must_use = "serialization and input conversion need complete control bounds"]
pub fn bound_cartesian_spline_roundtrip(
    curve: &NurbsCurve<Vector4>,
    knots: &[f64],
    cartesian: &[[f64; 3]],
    weights: Option<&[f64]>,
    coordinate_scale: f64,
) -> Option<f64> {
    use crate::analytic_bezier_partition::{rational_control_difference, same_algebraic_knot};
    if !coordinate_scale.is_finite()
        || coordinate_scale <= 0.0
        || knots.len() != curve.knot_vector().len()
        || !curve
            .knot_vector()
            .iter()
            .zip(knots)
            .all(|(&a, &b)| same_algebraic_knot(a, b))
        || weights.is_some_and(|w| {
            w.len() != cartesian.len() || w.iter().any(|&v| !v.is_finite() || v <= 0.0)
        })
    {
        return None;
    }
    let max_weight = weights.map_or(1.0, |w| w.iter().copied().fold(0.0_f64, f64::max));
    let actual = cartesian
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let w = Interval::point(weights.map_or(1.0, |w| w[i]))
                .checked_div(Interval::point(max_weight))?;
            let coordinates = p.map(|x| Interval::point(x).scale(coordinate_scale).mul_outward(w));
            Some([coordinates[0], coordinates[1], coordinates[2], w])
        })
        .collect::<Option<Vec<_>>>()?;
    rational_control_difference(&normalized_curve_controls(curve)?, &actual)
}

/// Symmetric Hausdorff-distance bracket for the full finite curve loci.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveLocusBounds {
    pub lower: f64,
    pub upper: f64,
    pub source_chord_error: f64,
    pub target_chord_error: f64,
}

/// Bound two positive rational spline loci with unrelated parametrizations.
/// The result is a geometric set-distance bracket, not an orientation or
/// endpoint/topology certificate. A larger bracket may be returned when
/// subdivision reaches its explicit work limit.
#[must_use = "use the complete-locus bracket before admitting a repair"]
pub fn bound_curve_loci(
    source: &NurbsCurve<Vector4>,
    target: &NurbsCurve<Vector4>,
    gap: f64,
) -> Option<CurveLocusBounds> {
    if !gap.is_finite() || gap <= 0.0 {
        return None;
    }
    let a = ChordUnion::new(source, gap / 8.0)?;
    let b = ChordUnion::new(target, gap / 8.0)?;
    let mut work = 0;
    let forward = directed(&a.segments, &b.segments, gap / 2.0, &mut work)?;
    let reverse = directed(&b.segments, &a.segments, gap / 2.0, &mut work)?;
    let padding = (a.error + b.error).next_up();
    let lower = (forward.lo.max(reverse.lo) - padding).next_down().max(0.0);
    let upper = (forward.hi.max(reverse.hi) + padding).next_up();
    (upper.is_finite() && lower <= upper).then_some(CurveLocusBounds {
        lower,
        upper,
        source_chord_error: a.error,
        target_chord_error: b.error,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bezier(points: &[[f64; 3]]) -> NurbsCurve<Vector4> {
        NurbsCurve::from(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(points.len() - 1),
            points.iter().copied().map(Point3::from).collect(),
        ))
    }

    #[test]
    fn different_parameter_speed_and_direction_do_not_change_locus() {
        let a = bezier(&[[0., 0., 0.], [1., 0., 0.]]);
        let b = bezier(&[[1., 0., 0.], [0.99, 0., 0.], [0.9, 0., 0.], [0., 0., 0.]]);
        let bounds = bound_curve_loci(&a, &b, 1e-7).unwrap();
        assert!(bounds.upper < 1e-7, "{bounds:?}");
    }

    #[test]
    fn interior_departure_and_reverse_coverage_are_measured() {
        let a = bezier(&[[0., 0., 0.], [0.5, 0.2, 0.], [1., 0., 0.]]);
        let b = bezier(&[[0., 0., 0.], [1., 0., 0.]]);
        let bounds = bound_curve_loci(&a, &b, 1e-5).unwrap();
        assert!(
            bounds.lower <= 0.1 && bounds.upper >= 0.1 && bounds.upper - bounds.lower < 1e-5,
            "{bounds:?}"
        );
        let short = bezier(&[[0.2, 0., 0.], [0.8, 0., 0.]]);
        let bounds = bound_curve_loci(&short, &b, 1e-5).unwrap();
        assert!(
            bounds.lower <= 0.2 && bounds.upper >= 0.2 && bounds.upper - bounds.lower < 1e-5,
            "{bounds:?}"
        );
    }

    #[test]
    fn closed_and_degenerate_chords_do_not_hide_an_excursion() {
        let a = bezier(&[[0., 0., 0.], [1., 0., 0.], [0., 0., 0.]]);
        let b = bezier(&[[0., 0., 0.], [0., 0., 0.]]);
        let bounds = bound_curve_loci(&a, &b, 1e-5).unwrap();
        assert!(
            bounds.lower <= 0.5 && bounds.upper >= 0.5 && bounds.upper - bounds.lower < 1e-5,
            "{bounds:?}"
        );
    }
}
