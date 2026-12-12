//! Directed correspondence of independently partitioned rational curves.
//!
//! Walk the two original parameter domains in order. Each local pair has
//! a common strictly monotone coordinate, a complete convex-hull residual
//! bound, and exact shared restriction positions in its own chart. Turning
//! curves can therefore use different projection coordinates on successive
//! subintervals without a point-cloud or unrestricted proximity match.

use super::{MAX_COMPARISONS, Span, cartesian, certify_aligned_spans};
use crate::boundary_proof::spline_strip::restriction::{
    monotone_coordinate_parameter, restrict_span, restricted_span_error, span_direction,
};
use crate::math3::{add, distance, dot, mul, norm, normalize, sub};
use monstertruck_geometry::prelude::Vector4;
use std::collections::VecDeque;

type Point = [f64; 3];

#[derive(Clone, Copy)]
enum Projection {
    Spatial,
    Transverse(Point),
}

impl Projection {
    fn vector(self, vector: Point) -> Point {
        match self {
            Self::Spatial => vector,
            Self::Transverse(axis) => sub(vector, mul(axis, dot(vector, axis))),
        }
    }

    fn direction(self, vector: Point) -> Option<Point> { normalize(self.vector(vector), 0.) }

    fn controls(self, controls: &[Vector4]) -> Vec<Vector4> {
        controls
            .iter()
            .map(|p| {
                let [x, y, z] = self.vector([p.x, p.y, p.z]);
                Vector4::new(x, y, z, p.w)
            })
            .collect()
    }
}

fn controls(span: &Span) -> Vec<Vector4> {
    span.controls
        .iter()
        .map(|p| Vector4::new(p[0], p[1], p[2], p[3]))
        .collect()
}

fn rechart(span: &Span, axis: Point) -> Option<Span> {
    Span::new(
        span.controls.clone(),
        axis,
        span.depth,
        span.extraction_error_mm,
    )
}

fn split_at(span: &Span, fraction: f64) -> Option<[Span; 2]> {
    if !(0. < fraction && fraction < 1.) {
        return None;
    }
    let controls = controls(span);
    let restrict = |lo, hi| {
        let controls = restrict_span(&controls, lo, hi)
            .into_iter()
            .map(|p| [p.x, p.y, p.z, p.w])
            .collect();
        Span::new(controls, [0.; 3], span.depth + 1, span.extraction_error_mm)
    };
    Some([restrict(0., fraction)?, restrict(fraction, 1.)?])
}

fn increments(span: &Span) -> Option<Vec<Point>> {
    span.controls
        .windows(2)
        .map(|p| Some(sub(cartesian(&p[1])?, cartesian(&p[0])?)))
        .collect()
}

/// Search the joint cone of progress directions. Candidate selection is
/// not a proof: both complete positive-weight control nets must be ordered
/// on the chosen coordinate, with strictly separated endpoint values.
/// Subdivision handles turns and narrow cones not resolved by these seeds.
fn common_direction(a: &Span, b: &Span, projection: Projection) -> Option<Point> {
    let aa = increments(a)?;
    let bb = increments(b)?;
    let chord_a = sub(a.end(false)?, a.end(true)?);
    let chord_b = sub(b.end(false)?, b.end(true)?);
    let unit_a = projection.direction(chord_a)?;
    let unit_b = projection.direction(chord_b)?;
    let score = |axis| dot(unit_a, axis).min(dot(unit_b, axis));
    [
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        chord_a,
        chord_b,
        add(unit_a, unit_b),
    ]
    .into_iter()
    .chain(aa.iter().copied())
    .chain(bb.iter().copied())
    .filter_map(|axis| projection.direction(axis))
    .flat_map(|axis| [axis, mul(axis, -1.)])
    .filter(|&axis| {
        dot(chord_a, axis) > a.floor
            && dot(chord_b, axis) > b.floor
            && aa.iter().chain(&bb).all(|&d| dot(d, axis) >= 0.)
    })
    .max_by(|&a, &b| score(a).total_cmp(&score(b)))
}

fn ordered_spans(pieces: &[Vec<Vector4>], extraction: f64) -> Option<VecDeque<Span>> {
    let spans = pieces
        .iter()
        .map(|controls| {
            Span::new(
                controls.iter().map(|p| [p.x, p.y, p.z, p.w]).collect(),
                [0.; 3],
                0,
                extraction,
            )
        })
        .collect::<Option<VecDeque<_>>>()?;
    let mut spans = spans;
    for pair in spans.make_contiguous().windows(2) {
        if distance(pair[0].end(false)?, pair[1].end(true)?) > pair[0].floor + pair[1].floor {
            return None;
        }
    }
    Some(spans)
}

fn length_bound(span: &Span) -> Option<f64> { Some(increments(span)?.into_iter().map(norm).sum()) }

fn subdivide_front(queue: &mut VecDeque<Span>, span: &Span) -> Option<()> {
    let [first, second] = span.split([0.; 3])?;
    queue.push_front(second);
    queue.push_front(first);
    Some(())
}

fn pair_fit(
    a: &Span,
    b: &Span,
    axis: Point,
    tolerance: f64,
    work: &mut usize,
    projection: Projection,
) -> Option<f64> {
    if distance(a.end(true)?, b.end(true)?) > tolerance
        || distance(a.end(false)?, b.end(false)?) > tolerance
    {
        return None;
    }
    if matches!(projection, Projection::Spatial)
        && let Some(fit) = restricted_span_error(&controls(a), &controls(b), a.floor + b.floor)
        && fit <= tolerance
    {
        return Some(fit);
    }
    certify_aligned_spans(
        vec![rechart(a, axis)?],
        vec![rechart(b, axis)?],
        axis,
        tolerance,
        work,
    )
}

fn globally_directed(spans: &VecDeque<Span>, axis: Point) -> Option<Vec<Span>> {
    spans
        .iter()
        .map(|span| {
            let span = rechart(span, axis)?;
            if dot(sub(span.end(false)?, span.end(true)?), axis) <= span.floor
                || increments(&span)?.into_iter().any(|d| dot(d, axis) < 0.)
            {
                return None;
            }
            Some(span)
        })
        .collect()
}

fn global_fit(parent: &[Vec<Vector4>], walk: &mut OrderedWalk) -> Option<f64> {
    let flattened = parent.iter().flatten().copied().collect::<Vec<_>>();
    let axis = walk
        .projection
        .direction(span_direction(&walk.projection.controls(&flattened))?)?;
    let parent = globally_directed(&walk.parent, axis)?;
    let child = globally_directed(&walk.child, axis)?;
    certify_aligned_spans(parent, child, axis, walk.tolerance, &mut walk.work)
}

struct OrderedWalk {
    parent: VecDeque<Span>,
    child: VecDeque<Span>,
    tolerance: f64,
    work: usize,
    maximum: f64,
    projection: Projection,
}

impl OrderedWalk {
    const fn record(&mut self, fit: f64) { self.maximum = self.maximum.max(fit); }

    fn step(&mut self) -> Option<()> {
        self.work = self.work.checked_sub(1)?;
        let a = self.parent.pop_front()?;
        let b = self.child.pop_front()?;
        if distance(a.end(true)?, b.end(true)?) > self.tolerance {
            return None;
        }
        let Some(axis) = common_direction(&a, &b, self.projection) else {
            // A turning interval may need a finer local chart. Preserve
            // both complete parameter domains, including the deferred half.
            if length_bound(&a)? >= length_bound(&b)? {
                subdivide_front(&mut self.parent, &a)?;
                self.child.push_front(b);
            } else {
                subdivide_front(&mut self.child, &b)?;
                self.parent.push_front(a);
            }
            return Some(());
        };

        // A whole-pair certificate avoids needless subdivision at coincident
        // knot vertices. Otherwise consume the earlier projected end and
        // restrict the longer span at that same coordinate. Neither curve
        // can jump ahead, omit an interval, or retrace its own parameter.
        let za = dot(a.end(false)?, axis);
        let zb = dot(b.end(false)?, axis);
        let progress_a = za - dot(a.end(true)?, axis);
        let progress_b = zb - dot(b.end(true)?, axis);
        let near_joint = (za - zb).abs() <= 0.125 * progress_a.min(progress_b)
            || (self.parent.is_empty() && self.child.is_empty());
        if near_joint
            && let Some(fit) = pair_fit(
                &a,
                &b,
                axis,
                self.tolerance,
                &mut self.work,
                self.projection,
            )
        {
            self.record(fit);
            return Some(());
        }
        let (short, long, long_queue) = if za < zb {
            (&a, &b, &mut self.child)
        } else {
            (&b, &a, &mut self.parent)
        };
        let value = za.min(zb);
        let restricted = (|| {
            let fraction = monotone_coordinate_parameter(&controls(long), axis, value)?;
            let [first, remaining] = split_at(long, fraction)?;
            let fit = pair_fit(
                short,
                &first,
                axis,
                self.tolerance,
                &mut self.work,
                self.projection,
            )?;
            Some((remaining, fit))
        })();
        let fit = if let Some((remaining, fit)) = restricted {
            long_queue.push_front(remaining);
            fit
        } else if !near_joint {
            pair_fit(
                &a,
                &b,
                axis,
                self.tolerance,
                &mut self.work,
                self.projection,
            )?
        } else {
            return None;
        };
        self.record(fit);
        Some(())
    }
}

/// Use a known common physical direction when both complete control nets
/// prove strictly monotone progress in that direction. This is especially
/// useful for multi-turn screw curves, whose endpoint chord may be almost
/// transverse to their globally monotone axial coordinate.
pub(in crate::boundary_proof::spline_strip) fn certified_directed_span_loci(
    parent: &[Vec<Vector4>],
    child: &[Vec<Vector4>],
    parent_error: f64,
    child_error: f64,
    tolerance: f64,
    direction: Point,
) -> Option<f64> {
    let parent = ordered_spans(parent, parent_error)?;
    let child = ordered_spans(child, child_error)?;
    let direction = normalize(direction, 0.)?;
    let chord = sub(parent.back()?.end(false)?, parent.front()?.end(true)?);
    let direction = if dot(chord, direction) < 0. {
        mul(direction, -1.)
    } else {
        direction
    };
    let mut work = MAX_COMPARISONS;
    certify_aligned_spans(
        globally_directed(&parent, direction)?,
        globally_directed(&child, direction)?,
        direction,
        tolerance,
        &mut work,
    )
}

/// Certify a continuous ordered correspondence over both complete parameter
/// domains. Every admitted local pair is a whole-domain graph proof in a
/// common strictly monotone coordinate, with bounded endpoint extensions.
/// The finite work budget includes subdivision and all overlap comparisons.
pub(in crate::boundary_proof::spline_strip) fn certified_ordered_span_loci(
    parent: &[Vec<Vector4>],
    child: &[Vec<Vector4>],
    parent_error: f64,
    child_error: f64,
    tolerance: f64,
    transverse_axis: Option<Point>,
) -> Option<f64> {
    if !tolerance.is_finite() || 16. * (parent_error + child_error) >= tolerance {
        return None;
    }
    let mut walk = OrderedWalk {
        parent: ordered_spans(parent, parent_error)?,
        child: ordered_spans(child, child_error)?,
        tolerance,
        work: MAX_COMPARISONS,
        maximum: 0.,
        projection: match transverse_axis {
            Some(axis) => Projection::Transverse(normalize(axis, 0.)?),
            None => Projection::Spatial,
        },
    };
    if walk.parent.is_empty() || walk.child.is_empty() {
        return None;
    }
    if let Some(fit) = global_fit(parent, &mut walk) {
        return Some(fit);
    }
    while !walk.parent.is_empty() && !walk.child.is_empty() {
        walk.step()?;
    }
    (walk.parent.is_empty() && walk.child.is_empty()).then_some(walk.maximum)
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::{Context, Result};

    fn quadratic(points: [[f64; 3]; 3]) -> Vec<Vector4> {
        points
            .into_iter()
            .map(|[x, y, z]| Vector4::new(x, y, z, 1.))
            .collect()
    }

    #[test]
    fn turning_curve_with_independent_partitions_has_complete_ordered_cover() -> Result<()> {
        // A U-shaped curve, then another turn: no common global monotone
        // projection, even though all pieces are embedded and directed.
        let parent = vec![
            quadratic([[0., 0., 0.], [2., -1., 0.], [3., 1., 0.]]),
            quadratic([[3., 1., 0.], [4., 3., 0.], [1., 4., 0.]]),
            quadratic([[1., 4., 0.], [-1., 5., 0.], [-2., 3., 0.]]),
        ];
        let child = parent
            .iter()
            .flat_map(|span| {
                [(0., 0.21), (0.21, 0.68), (0.68, 1.)].map(|(a, b)| restrict_span(span, a, b))
            })
            .collect::<Vec<_>>();
        let bound = certified_ordered_span_loci(&parent, &child, 0., 0., 1e-4, None)
            .context("complete turning curve")?;
        assert!(bound <= 1e-4);
        let mut incomplete = child.clone();
        incomplete.remove(4);
        assert!(certified_ordered_span_loci(&parent, &incomplete, 0., 0., 1e-4, None).is_none());
        let mut retraced = child.clone();
        let mut backward = retraced[3].clone();
        backward.reverse();
        retraced.splice(4..4, [backward, retraced[3].clone()]);
        assert!(certified_ordered_span_loci(&parent, &retraced, 0., 0., 1e-4, None).is_none());
        let mut displaced = child;
        displaced[4][1].z += 0.1;
        assert!(certified_ordered_span_loci(&parent, &displaced, 0., 0., 1e-4, None).is_none());
        Ok(())
    }
}
