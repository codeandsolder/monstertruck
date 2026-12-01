//! Restrict a native swept curve to the actual generators of its face.
//!
//! The generating curve may extend arbitrarily beyond the trim. Work in its
//! transverse chart, locate candidate parameter positions on positive
//! Bernstein spans, and construct exact homogeneous restrictions. The caller
//! must still prove the complete, directed cap and generator coverage.

use super::{BSplineSupport, CurveSupport, FaceLoop, OrientedEdgeUse, POINT_Q_MM};
use crate::boundary_proof::spline_strip::{
    certified_bspline_extraction_error_mm,
    restriction::{
        blossom, monotone_coordinate_parameter, projected, restrict_span, span_direction,
    },
};
use crate::math3::{cross, distance, dot, mul, norm, normalize, sub};
use monstertruck_geometry::{prelude::Vector4, proof_bezier_spans};
use num_traits::ToPrimitive;

const MAX_PARAMETER_SUBDIVISIONS: usize = 32_768;
const MAX_PARAMETER_DEPTH: usize = 48;

pub(super) struct CroppedProfile {
    pub(super) profile: BSplineSupport,
    pub(super) fit_mm: f64,
}

#[derive(Clone, Copy)]
struct Position {
    span: usize,
    fraction: f64,
    residual_mm: f64,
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

    fn cmp(self, other: Self) -> std::cmp::Ordering {
        self.span
            .cmp(&other.span)
            .then(self.fraction.total_cmp(&other.fraction))
    }
}

/// Propose generator edges from actual line support, not just endpoint
/// proximity. The complete bounded proof separately checks line incidence.
fn generator_edge(edge: &OrientedEdgeUse, axis: [f64; 3], tolerance: f64) -> bool {
    let line = match &edge.support {
        CurveSupport::Line(line) => *line,
        CurveSupport::BSpline(spline) => {
            let Some(line) = crate::source_edge_locus::certified_straight_spline(
                spline,
                edge.start_mm,
                edge.end_mm,
                tolerance.min(POINT_Q_MM),
            ) else {
                return false;
            };
            line
        }
        _ => return false,
    };
    let Some(direction) = normalize(line.direction, 0.) else {
        return false;
    };
    let delta = sub(edge.end_mm, edge.start_mm);
    norm(delta) > POINT_Q_MM
        && norm(cross(direction, axis)) <= 4. * super::super::DIRECTION_Q
        && norm(cross(delta, axis)) <= tolerance
}

/// Two maximal cyclic generator runs delimit the cap graphs. Their source
/// vertices, not a proximity-clustered point cloud, provide the targets.
fn generator_targets(boundary: &FaceLoop, axis: [f64; 3], tolerance: f64) -> Option<[[f64; 3]; 2]> {
    let edges = &boundary.edges;
    if edges.len() < 4
        || edges
            .iter()
            .enumerate()
            .any(|(i, edge)| edge.end_vertex != edges[(i + 1) % edges.len()].start_vertex)
    {
        return None;
    }
    let axial = edges
        .iter()
        .map(|edge| generator_edge(edge, axis, tolerance))
        .collect::<Vec<_>>();
    let targets = axial
        .iter()
        .enumerate()
        .filter_map(|(i, &is_axial)| {
            (is_axial && !axial[(i + edges.len() - 1) % edges.len()]).then_some(edges[i].start_mm)
        })
        .collect::<Vec<_>>();
    targets.try_into().ok()
}

fn transverse(point: [f64; 3], anchor: [f64; 3], axis: [f64; 3]) -> [f64; 3] {
    let local = sub(point, anchor);
    sub(local, mul(axis, dot(local, axis)))
}

fn transverse_controls(controls: &[Vector4], anchor: [f64; 3], axis: [f64; 3]) -> Vec<Vector4> {
    controls
        .iter()
        .map(|&p| {
            let [x, y, z] = transverse(projected(p), anchor, axis);
            Vector4::new(x * p.w, y * p.w, z * p.w, p.w)
        })
        .collect()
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

fn parameter_positions(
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

fn restriction_controls(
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

/// Join positive rational Bernstein pieces at their original knot vertices.
/// A common homogeneous weight scaling does not change a span's locus.
fn reassemble(
    source: &BSplineSupport,
    pieces: Vec<Vec<Vector4>>,
    extraction: f64,
) -> Option<CroppedProfile> {
    let order = source.degree.checked_add(1)?;
    let count = pieces.len();
    let mut controls = Vec::<Vector4>::new();
    let mut junction_fit = 0.0_f64;
    let mut weight_min = f64::INFINITY;
    let mut weight_max = 0.0_f64;
    let mut scale = 1.0_f64;
    for mut piece in pieces {
        if piece.len() != order {
            return None;
        }
        if let Some(&prior) = controls.last() {
            let first = *piece.first()?;
            let residual = distance(projected(prior), projected(first));
            if !residual.is_finite() || residual > POINT_Q_MM {
                return None;
            }
            junction_fit = junction_fit.max(residual);
            let factor = prior.w / first.w;
            if !factor.is_finite() || factor <= 0. {
                return None;
            }
            for point in &mut piece {
                *point *= factor;
            }
            piece.remove(0);
        }
        for &point in &piece {
            let cartesian = projected(point);
            if point.w <= 0. || !point.w.is_finite() || !cartesian.iter().all(|v| v.is_finite()) {
                return None;
            }
            weight_min = weight_min.min(point.w);
            weight_max = weight_max.max(point.w);
            scale = scale.max(norm(cartesian));
        }
        controls.extend(piece);
    }
    // Reserve homogeneous restriction and rescaling arithmetic in addition
    // to the original full-domain extraction error and observed joins.
    let order_f64 = order.to_f64()?;
    let arithmetic =
        64. * order_f64.powi(2) * f64::EPSILON * scale / (weight_min / weight_max).powi(2);
    let fit_mm = extraction + junction_fit + arithmetic;
    if !fit_mm.is_finite() || fit_mm > POINT_Q_MM {
        return None;
    }
    let mut knots = vec![0.; order];
    for i in 1..count {
        knots.extend(std::iter::repeat_n(i.to_f64()?, source.degree));
    }
    knots.extend(std::iter::repeat_n(count.to_f64()?, order));
    let profile = BSplineSupport {
        degree: source.degree,
        control_points_mm: controls.iter().copied().map(projected).collect(),
        knots,
        weights: source
            .weights
            .as_ref()
            .map(|_| controls.iter().map(|p| p.w).collect()),
    };
    certified_bspline_extraction_error_mm(&profile)?;
    Some(CroppedProfile { profile, fit_mm })
}

/// Candidate finite generating curves, retaining every original knot span
/// between the two observed axial generators.
pub(super) fn profiles(
    source: &BSplineSupport,
    boundary: &FaceLoop,
    axis: [f64; 3],
    tolerance: f64,
) -> Option<Vec<CroppedProfile>> {
    let extraction = certified_bspline_extraction_error_mm(source)?;
    let targets = generator_targets(boundary, axis, tolerance)?;
    let curve = source.rational_curve()?;
    let spans = proof_bezier_spans(curve.non_rationalized())?
        .into_iter()
        .map(|span| {
            span.controls
                .into_iter()
                .map(|p| Vector4::new(p[0], p[1], p[2], p[3]))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let anchor = *source.control_points_mm.first()?;
    let projected_spans = spans
        .iter()
        .map(|span| transverse_controls(span, anchor, axis))
        .collect::<Vec<_>>();
    let [a, b] = targets.map(|point| {
        parameter_positions(&projected_spans, transverse(point, anchor, axis), tolerance)
    });
    let (a, b) = (a?, b?);
    // Proof effort is finite even for a source curve that repeatedly visits
    // the same generator. Whole trim coverage selects the actual interval.
    if a.len().checked_mul(b.len())? > MAX_PARAMETER_SUBDIVISIONS {
        return None;
    }
    let mut candidates = Vec::new();
    for &first in &a {
        for &last in &b {
            let (first, last) = if first.cmp(last).is_gt() {
                (last, first)
            } else {
                (first, last)
            };
            if first.span == 0
                && first.fraction.to_bits() == 0
                && last.span + 1 == spans.len()
                && last.fraction.to_bits() == 1.0_f64.to_bits()
            {
                // Already proposed in the original authored basis.
                continue;
            }
            if let Some(profile) = restriction_controls(&spans, first, last)
                .and_then(|pieces| reassemble(source, pieces, extraction))
            {
                candidates.push(profile);
            }
        }
    }
    Some(candidates)
}
