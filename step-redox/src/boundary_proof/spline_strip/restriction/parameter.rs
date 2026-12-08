//! Bounded parameter proposals on complete positive rational Bernstein spans.
//!
//! The control hull only excludes impossible positions. A returned parameter
//! is a geometric witness proposal; callers still prove directed coverage and
//! the whole retained interval. This also handles turning span sequences.
use super::super::POINT_Q_MM;
use super::{blossom, monotone_coordinate_parameter, projected, restrict_span, span_direction};
use crate::math3::{distance, dot};
use monstertruck_geometry::prelude::Vector4;

pub(in crate::boundary_proof::spline_strip) const MAX_PARAMETER_SUBDIVISIONS: usize = 32_768;
const MAX_PARAMETER_DEPTH: usize = 48;

#[derive(Clone, Copy)]
pub(in crate::boundary_proof::spline_strip) struct Position {
    pub(in crate::boundary_proof::spline_strip) span: usize,
    pub(in crate::boundary_proof::spline_strip) fraction: f64,
    pub(in crate::boundary_proof::spline_strip) residual_mm: f64,
}

impl Position {
    const fn new(span: usize, fraction: f64, residual_mm: f64, count: usize) -> Self {
        if fraction.to_bits() == 1.0_f64.to_bits() && span + 1 < count {
            Self {
                span: span + 1,
                fraction: 0.,
                residual_mm,
            }
        } else {
            Self {
                span,
                fraction,
                residual_mm,
            }
        }
    }

    pub(in crate::boundary_proof::spline_strip) const fn first() -> Self {
        Self {
            span: 0,
            fraction: 0.,
            residual_mm: 0.,
        }
    }

    pub(in crate::boundary_proof::spline_strip) fn last(count: usize) -> Option<Self> {
        Some(Self {
            span: count.checked_sub(1)?,
            fraction: 1.,
            residual_mm: 0.,
        })
    }

    pub(in crate::boundary_proof::spline_strip) fn cmp(self, other: Self) -> std::cmp::Ordering {
        self.span
            .cmp(&other.span)
            .then(self.fraction.total_cmp(&other.fraction))
    }
}

fn hull_contains(controls: &[Vector4], target: [f64; 3], tolerance: f64) -> bool {
    (0..3).all(|i| {
        let (lo, hi) = controls
            .iter()
            .map(|&p| projected(p)[i])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), value| {
                (lo.min(value), hi.max(value))
            });
        target[i] >= lo - tolerance && target[i] <= hi + tolerance
    })
}

struct ParameterSearch {
    target: [f64; 3],
    tolerance: f64,
    span: usize,
    span_count: usize,
    work: usize,
    positions: Vec<Position>,
}

impl ParameterSearch {
    fn record(&mut self, controls: &[Vector4], fraction: f64, interval: [f64; 2]) {
        let residual_mm = distance(
            projected(blossom(controls, fraction, fraction, 0)),
            self.target,
        );
        if residual_mm.is_finite() && residual_mm <= self.tolerance {
            let t = (interval[1] - interval[0]).mul_add(fraction, interval[0]);
            self.positions
                .push(Position::new(self.span, t, residual_mm, self.span_count));
        }
    }

    /// A projected control hull prunes impossible subintervals. Monotone
    /// spans yield one coordinate inverse; turning spans are subdivided.
    /// No sampled polyline defines the retained geometric restriction.
    fn search(&mut self, controls: &[Vector4], interval: [f64; 2], depth: usize) -> Option<()> {
        self.work = self.work.checked_sub(1)?;
        if !hull_contains(controls, self.target, self.tolerance) {
            return Some(());
        }
        // Keep exact original knot positions as separate proposals.
        self.record(controls, 0., interval);
        self.record(controls, 1., interval);
        if let Some(direction) = span_direction(controls) {
            let value = dot(self.target, direction);
            let t = monotone_coordinate_parameter(controls, direction, value)?;
            self.record(controls, t, interval);
            return Some(());
        }
        if depth >= MAX_PARAMETER_DEPTH {
            return Some(());
        }
        let first = projected(*controls.first()?);
        if controls
            .iter()
            .all(|&point| distance(projected(point), first) <= POINT_Q_MM)
        {
            // A collapsed transverse interval cannot establish a unique
            // generator position. Its endpoints are only proposals.
            return Some(());
        }
        let midpoint = f64::midpoint(interval[0], interval[1]);
        self.search(
            &restrict_span(controls, 0., 0.5),
            [interval[0], midpoint],
            depth + 1,
        )?;
        self.search(
            &restrict_span(controls, 0.5, 1.),
            [midpoint, interval[1]],
            depth + 1,
        )
    }
}

pub(in crate::boundary_proof::spline_strip) fn parameter_positions(
    spans: &[Vec<Vector4>],
    target: [f64; 3],
    tolerance: f64,
) -> Option<Vec<Position>> {
    let mut search = ParameterSearch {
        target,
        tolerance,
        span: 0,
        span_count: spans.len(),
        work: MAX_PARAMETER_SUBDIVISIONS,
        positions: Vec::new(),
    };
    for (i, span) in spans.iter().enumerate() {
        search.span = i;
        search.search(span, [0., 1.], 0)?;
    }
    let positions = &mut search.positions;
    positions.sort_by(|a, b| a.cmp(*b).then(a.residual_mm.total_cmp(&b.residual_mm)));
    positions.dedup_by(|a, b| a.cmp(*b).is_eq());
    // An exact numerical match supersedes approximate alternatives, while
    // multiple geometrically distinct exact positions remain candidates.
    if positions.iter().any(|p| p.residual_mm <= POINT_Q_MM / 4.) {
        positions.retain(|p| p.residual_mm <= POINT_Q_MM / 4.);
    }
    (!positions.is_empty()).then_some(search.positions)
}

pub(in crate::boundary_proof::spline_strip) fn restriction_controls(
    spans: &[Vec<Vector4>],
    first: Position,
    last: Position,
) -> Option<Vec<Vec<Vector4>>> {
    if !first.cmp(last).is_lt() {
        return None;
    }
    let pieces = spans
        .get(first.span..=last.span)?
        .iter()
        .enumerate()
        .filter_map(|(i, span)| {
            let index = first.span + i;
            let lo = if index == first.span {
                first.fraction
            } else {
                0.
            };
            let hi = if index == last.span {
                last.fraction
            } else {
                1.
            };
            (lo < hi).then(|| restrict_span(span, lo, hi))
        })
        .collect::<Vec<_>>();
    (!pieces.is_empty()).then_some(pieces)
}
