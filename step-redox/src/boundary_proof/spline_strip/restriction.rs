//! Whole-span restriction of certified rational Bernstein cap profiles.
//! Partition vertices are parameter proposals; complete homogeneous
//! coefficient comparison and ordered coverage are the geometric evidence.
use super::{
    BernsteinSpanKey, CurveEvidence, POINT_Q_MM, PointKey, SplineCurveKey, TrimEndpoint, decode,
    point_key,
};
use crate::math3::{distance, dot, mul, normalize, sub};
use monstertruck_geometry::prelude::Vector4;
use num_traits::ToPrimitive;
use std::collections::BTreeMap;

pub(super) mod parameter;

/// A position on the canonical parent, with its actual topological point.
/// A knot belongs to the following span at fraction zero; this makes a
/// parent knot and an edge subdivision join identically.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(in crate::boundary_proof) struct ProfilePosition {
    span: usize,
    fraction: u64,
    pub(super) point: PointKey,
}

impl ProfilePosition {
    const fn new(span: usize, fraction: f64, point: PointKey) -> Self {
        if fraction.to_bits() == 1.0_f64.to_bits() {
            Self {
                span: span + 1,
                fraction: 0,
                point,
            }
        } else {
            Self {
                span,
                fraction: fraction.to_bits(),
                point,
            }
        }
    }
}

pub(super) fn blossom(controls: &[Vector4], lo: f64, hi: f64, right: usize) -> Vector4 {
    let degree = controls.len() - 1;
    let mut work = controls.to_vec();
    for round in 0..degree {
        let t = if round < degree - right { lo } else { hi };
        for i in 0..degree - round {
            work[i] = work[i] * (1. - t) + work[i + 1] * t;
        }
    }
    work[0]
}

/// Every coefficient of a restricted rational Bernstein span comes from
/// blossom evaluation with left/right-repeated interval parameters.
pub(super) fn restrict_span(controls: &[Vector4], lo: f64, hi: f64) -> Vec<Vector4> {
    (0..controls.len())
        .map(|right| blossom(controls, lo, hi, right))
        .collect()
}

fn span_controls(span: &BernsteinSpanKey) -> Option<Vec<Vector4>> {
    span.points_mm
        .iter()
        .zip(&span.weights)
        .map(|(&point, &weight)| {
            let [x, y, z] = decode(point)?;
            let w = f64::from_bits(weight);
            Some(Vector4::new(x * w, y * w, z * w, w))
        })
        .collect()
}

pub(super) fn projected(p: Vector4) -> [f64; 3] { [p.x / p.w, p.y / p.w, p.z / p.w] }

/// Locate endpoints on a monotone Bernstein span. The coordinate is only a
/// parameter proposal; full restricted coefficient equality below is the
/// certificate. Identical endpoint keys always obtain the same parameter.
fn span_parameter(
    controls: &[Vector4],
    direction: [f64; 3],
    target: PointKey,
    tolerance_mm: f64,
) -> Option<f64> {
    let start = dot(projected(*controls.first()?), direction);
    let end = dot(projected(*controls.last()?), direction);
    let value = dot(decode(target)?, direction);
    if value < start - tolerance_mm || value > end + tolerance_mm {
        return None;
    }
    if target == point_key(projected(*controls.first()?))? {
        return Some(0.);
    }
    if target == point_key(projected(*controls.last()?))? {
        return Some(1.);
    }
    if value <= start || value >= end {
        return None;
    }
    monotone_coordinate_parameter(controls, direction, value)
}

/// Invert a monotone Bernstein coordinate over its complete local interval.
/// The caller independently checks the recovered three-dimensional point.
pub(super) fn monotone_coordinate_parameter(
    controls: &[Vector4],
    direction: [f64; 3],
    value: f64,
) -> Option<f64> {
    let start = dot(projected(*controls.first()?), direction);
    let end = dot(projected(*controls.last()?), direction);
    if !value.is_finite() || !start.is_finite() || !end.is_finite() || start >= end {
        return None;
    }
    if value <= start {
        return Some(0.);
    }
    if value >= end {
        return Some(1.);
    }
    let (mut lo, mut hi) = (0., 1.);
    for _ in 0..48 {
        let t = f64::midpoint(lo, hi);
        let point = blossom(controls, t, t, 0);
        if dot(projected(point), direction) < value {
            lo = t;
        } else {
            hi = t;
        }
    }
    Some(f64::midpoint(lo, hi))
}

/// Elevate the homogeneous Bernstein net, not its Cartesian poles.
fn elevated_controls(controls: &[Vector4], order: usize) -> Option<Vec<Vector4>> {
    let mut result = controls.to_vec();
    while result.len() < order {
        let n = result.len().to_f64()?;
        let mut next = Vec::with_capacity(result.len() + 1);
        next.push(*result.first()?);
        for (i, pair) in result.windows(2).enumerate() {
            let alpha = (i + 1).to_f64()? / n;
            next.push(pair[0] * alpha + pair[1] * (1. - alpha));
        }
        next.push(*result.last()?);
        result = next;
    }
    Some(result)
}

/// Convex-hull error between rational Bernstein nets under a common affine chart.
///
/// Homogeneous degree elevation first makes the two orders identical. Both nets have positive weights. Remove their
/// independent homogeneous scales, then bound the change in the normalized
/// basis using the minimum relative weight and the control-hull radius.
/// The actual (unrounded) child net is compared with the canonical parent.
/// Reserve its extraction and subdivision arithmetic error budgets.
pub(super) fn restricted_span_error(
    a: &[Vector4],
    b: &[Vector4],
    extraction_mm: f64,
) -> Option<f64> {
    if a.is_empty()
        || b.is_empty()
        || a.iter()
            .chain(b)
            .any(|p| p.w <= 0.0 || ![p.x, p.y, p.z, p.w].into_iter().all(f64::is_finite))
    {
        return None;
    }
    let order = a.len().max(b.len());
    let a = elevated_controls(a, order)?;
    let b = elevated_controls(b, order)?;
    let (a, b) = (a.as_slice(), b.as_slice());
    let scale = |c: &[Vector4]| c.iter().map(|p| p.w).fold(0., f64::max);
    let (sa, sb) = (scale(a), scale(b));
    let mut weight_min = 1.0_f64;
    let mut weight_error = 0.0_f64;
    let mut point_error = 0.0_f64;
    let mut radius = 0.0_f64;
    let origin = projected(b[0]);
    for (&p, &q) in a.iter().zip(b) {
        let (w, v) = (p.w / sa, q.w / sb);
        weight_min = weight_min.min(w).min(v);
        weight_error = weight_error.max((w - v).abs());
        let separation = distance(projected(p), projected(q));
        let extent = distance(projected(q), origin);
        if !separation.is_finite() || !extent.is_finite() || w <= 0.0 || v <= 0.0 {
            return None;
        }
        point_error = point_error.max(separation);
        radius = radius.max(extent);
    }
    let order = a.len().to_f64()?;
    let coordinate_scale = a
        .iter()
        .chain(b)
        .map(|&p| crate::math3::norm(projected(p)))
        .fold(1., f64::max);
    let subdivision_error =
        32. * order * order * f64::EPSILON * coordinate_scale / weight_min.powi(2);
    let input_error = extraction_mm;
    let total =
        point_error + 2. * radius * weight_error / weight_min + subdivision_error + input_error;
    (weight_min > 0. && total.is_finite()).then_some(total)
}

/// Pick one deterministic monotone coordinate for the parent span, never
/// a different parameter estimator for each incident piece. The largest
/// chord projection avoids poorly conditioned nearly-stationary axes.
pub(super) fn span_direction(controls: &[Vector4]) -> Option<[f64; 3]> {
    let chord = sub(projected(*controls.last()?), projected(*controls.first()?));
    [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], chord]
        .into_iter()
        .filter_map(|d| normalize(d, POINT_Q_MM))
        .map(|axis| {
            if dot(chord, axis) < 0. {
                mul(axis, -1.)
            } else {
                axis
            }
        })
        .filter(|&d| {
            dot(chord, d) > POINT_Q_MM
                && controls
                    .windows(2)
                    .all(|p| dot(sub(projected(p[1]), projected(p[0])), d) >= 0.)
        })
        .max_by(|&a, &b| dot(chord, a).total_cmp(&dot(chord, b)))
}

fn restricted_span(
    parent: &BernsteinSpanKey,
    piece: &BernsteinSpanKey,
    actual: &[Vector4],
    tolerance_mm: f64,
    extraction_mm: f64,
    endpoint_parameters: [Option<f64>; 2],
) -> Option<([f64; 2], f64)> {
    if parent == piece {
        let error = restricted_span_error(&span_controls(parent)?, actual, extraction_mm)?;
        return (error <= tolerance_mm).then_some(([0., 1.], error));
    }
    for axis in 0..3 {
        let minimum = parent.points_mm.iter().map(|p| p[axis]).min()?;
        let maximum = parent.points_mm.iter().map(|p| p[axis]).max()?;
        if [piece.points_mm.first()?, piece.points_mm.last()?]
            .into_iter()
            .any(|p| {
                let delta = p[axis].abs_diff(p[axis].clamp(minimum, maximum));
                delta
                    .to_f64()
                    .is_none_or(|distance| distance * POINT_Q_MM > tolerance_mm)
            })
        {
            return None;
        }
    }
    let controls = span_controls(parent)?;
    let direction = span_direction(&controls)?;
    let lo = endpoint_parameters[0].or_else(|| {
        span_parameter(
            &controls,
            direction,
            *piece.points_mm.first()?,
            tolerance_mm,
        )
    })?;
    let hi = endpoint_parameters[1]
        .or_else(|| span_parameter(&controls, direction, *piece.points_mm.last()?, tolerance_mm))?;
    if lo >= hi {
        return None;
    }
    let error = restricted_span_error(&restrict_span(&controls, lo, hi), actual, extraction_mm)?;
    (error <= tolerance_mm).then_some(([lo, hi], error))
}

/// Bound incidence on the canonical parent using the actual authored point.
/// Unlike a decoded topological key, it has no half-cell uncertainty.
fn endpoint_fit(controls: &[Vector4], t: f64, endpoint: TrimEndpoint) -> Option<f64> {
    let weight_max = controls.iter().map(|p| p.w).reduce(f64::max)?;
    let weight_min = controls.iter().map(|p| p.w / weight_max).fold(1., f64::min);
    let order = controls.len().to_f64()?;
    let coordinate_scale = controls
        .iter()
        .map(|&p| crate::math3::norm(projected(p)))
        .fold(1., f64::max);
    let arithmetic = 32. * order * order * f64::EPSILON * coordinate_scale / weight_min.powi(2);
    let error = distance(projected(blossom(controls, t, t, 0)), endpoint.mm) + arithmetic;
    (weight_min > 0. && error.is_finite()).then_some(error)
}

/// A directed restriction and its measured physical deviation from the
/// canonical parent. Coverage and error are deliberately separate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct ProfileRestriction {
    pub(super) interval: [ProfilePosition; 2],
    pub(super) fit_mm: f64,
}

/// A restriction may subdivide any individual original knot span. Its
/// own span boundaries must join at identical parent coordinates, not
/// merely happen to have nearby endpoints in world space.
fn restriction_in_order(
    parent: &SplineCurveKey,
    piece: &CurveEvidence,
    ends: [TrimEndpoint; 2],
    tolerance_mm: f64,
) -> Option<ProfileRestriction> {
    let mut interval: Option<[ProfilePosition; 2]> = None;
    let mut fit_mm = 0.0_f64;
    for (j, (span, actual)) in piece.key.spans.iter().zip(&piece.controls).enumerate() {
        let points = [
            if j == 0 {
                ends[0]
            } else {
                TrimEndpoint::new(projected(*actual.first()?))?
            },
            if j + 1 == piece.key.spans.len() {
                ends[1]
            } else {
                TrimEndpoint::new(projected(*actual.last()?))?
            },
        ];
        let mut matches = parent
            .spans
            .iter()
            .enumerate()
            // Subsequent spans must begin exactly at the preceding
            // normalized parent position, so only one span can qualify.
            .filter(|(i, _)| interval.is_none_or(|prior| prior[1].span == *i))
            .filter_map(|(i, candidate)| {
                let [start, end] = parent.ends();
                let endpoint_parameters = [
                    (i == 0 && points[0].key == start).then_some(0.),
                    (i + 1 == parent.spans.len() && points[1].key == end).then_some(1.),
                ];
                let ([lo, hi], mut error) = restricted_span(
                    candidate,
                    span,
                    actual,
                    tolerance_mm,
                    piece.extraction_mm,
                    endpoint_parameters,
                )?;
                // Topological vertices may differ slightly from the spline
                // trim's evaluated endpoints, but must still be on the
                // parent at their certified parameter position.
                let controls = span_controls(candidate)?;
                for (t, point) in [lo, hi].into_iter().zip(points) {
                    let endpoint_error = endpoint_fit(&controls, t, point)?;
                    if endpoint_error > tolerance_mm {
                        return None;
                    }
                    error = error.max(endpoint_error);
                }
                Some((
                    [
                        ProfilePosition::new(i, lo, points[0].key),
                        ProfilePosition::new(i, hi, points[1].key),
                    ],
                    error,
                ))
            });
        let (range, error) = matches.next()?;
        fit_mm = fit_mm.max(error);
        if matches.next().is_some() {
            return None;
        }
        if let Some(accumulated) = &mut interval {
            if accumulated[1] != range[0] {
                return None;
            }
            accumulated[1] = range[1];
        } else {
            interval = Some(range);
        }
    }
    Some(ProfileRestriction {
        interval: interval?,
        fit_mm,
    })
}

const fn full_profile_interval(parent: &SplineCurveKey) -> [ProfilePosition; 2] {
    let [start, end] = parent.ends();
    [
        ProfilePosition::new(0, 0., start),
        ProfilePosition::new(parent.spans.len(), 0., end),
    ]
}

fn ordered_graph_restriction(
    parent: &SplineCurveKey,
    piece: &CurveEvidence,
    ends: [TrimEndpoint; 2],
    tolerance: f64,
) -> Option<ProfileRestriction> {
    let controls = parent
        .spans
        .iter()
        .map(span_controls)
        .collect::<Option<Vec<_>>>()?;
    let locate = |point| {
        // Registered endpoints and original knot vertices have exact
        // parameter identity even when the carrier and trim differ.
        if point == parent.ends()[0] {
            return Some((0, 0.));
        }
        if point == parent.ends()[1] {
            return Some((controls.len() - 1, 1.));
        }
        let mut knots =
            parent.spans.iter().enumerate().filter_map(|(i, span)| {
                (span.points_mm.first().copied()? == point).then_some((i, 0.))
            });
        if let Some(position) = knots.next() {
            return knots.next().is_none().then_some(position);
        }
        let positions = parameter::parameter_positions(&controls, decode(point)?, tolerance)?;
        let [position] = positions.as_slice() else {
            return None;
        };
        Some((position.span, position.fraction))
    };
    let (first, lo) = locate(ends[0].key)?;
    let (last, hi) = locate(ends[1].key)?;
    let incidence = endpoint_fit(controls.get(first)?, lo, ends[0])?.max(endpoint_fit(
        controls.get(last)?,
        hi,
        ends[1],
    )?);
    if incidence > tolerance {
        return None;
    }
    if first > last || (first == last && lo >= hi) {
        return None;
    }
    let restricted = controls[first..=last]
        .iter()
        .enumerate()
        .filter_map(|(i, span)| {
            let index = first + i;
            let begin = if index == first { lo } else { 0. };
            let end = if index == last { hi } else { 1. };
            (begin < end).then(|| restrict_span(span, begin, end))
        })
        .collect::<Vec<_>>();
    // Original quantized parent poles have at most half a cell diagonal
    // of error; the overlap routine also includes its arithmetic margin.
    let parent_error = POINT_Q_MM * 3.0_f64.sqrt() / 2.;
    let fit = super::coincidence::certified_ordered_span_loci(
        &restricted,
        &piece.controls,
        parent_error,
        piece.extraction_mm,
        tolerance,
        None,
    )?;
    Some(ProfileRestriction {
        interval: [
            ProfilePosition::new(first, lo, ends[0].key),
            ProfilePosition::new(last, hi, ends[1].key),
        ],
        fit_mm: fit.max(incidence),
    })
}

pub(super) fn profile_piece(
    parent: &SplineCurveKey,
    piece: &CurveEvidence,
    mut ends: [TrimEndpoint; 2],
    tolerance_mm: f64,
) -> Option<ProfileRestriction> {
    if *parent == piece.key && parent.ends() == ends.map(|point| point.key) {
        let fit_mm = parent.spans.iter().zip(&piece.controls).try_fold(
            0.0_f64,
            |bound, (span, actual)| {
                let error =
                    restricted_span_error(&span_controls(span)?, actual, piece.extraction_mm)?;
                Some(bound.max(error))
            },
        )?;
        let incidence = endpoint_fit(&span_controls(parent.spans.first()?)?, 0., ends[0])?.max(
            endpoint_fit(&span_controls(parent.spans.last()?)?, 1., ends[1])?,
        );
        let fit_mm = fit_mm.max(incidence);
        return (fit_mm <= tolerance_mm).then_some(ProfileRestriction {
            interval: full_profile_interval(parent),
            fit_mm,
        });
    }
    if let Some(interval) = restriction_in_order(parent, piece, ends, tolerance_mm)
        .or_else(|| ordered_graph_restriction(parent, piece, ends, tolerance_mm))
    {
        return Some(interval);
    }
    let mut reversed = piece.clone();
    reversed.key.reverse();
    reversed.controls.reverse();
    for controls in &mut reversed.controls {
        controls.reverse();
    }
    ends.reverse();
    restriction_in_order(parent, &reversed, ends, tolerance_mm)
        .or_else(|| ordered_graph_restriction(parent, &reversed, ends, tolerance_mm))
}

/// Exact, ordered coverage of the complete canonical parent. Each
/// adjacent pair must agree on both parameter and topological endpoint.
/// Overlaps, skipped knot intervals and duplicate traversals refuse.
pub(in crate::boundary_proof) fn complete_profile_cover(
    parent: &SplineCurveKey,
    pieces: &[[ProfilePosition; 2]],
) -> Option<()> {
    if pieces.iter().any(|[a, b]| a >= b) {
        return None;
    }
    complete_directed_cover(full_profile_interval(parent), pieces)
}

/// Each directed piece has an already certified geometric locus. Establish
/// connected, exactly-once topological coverage of the two parent endpoints.
pub(super) fn complete_directed_cover<T: Copy + Ord>(
    ends: [T; 2],
    pieces: &[[T; 2]],
) -> Option<()> {
    let [mut point, end] = ends;
    let mut outgoing = BTreeMap::new();
    for &[a, b] in pieces {
        if a == b || outgoing.insert(a, b).is_some() {
            return None;
        }
    }
    for _ in 0..pieces.len() {
        if point == end {
            return None;
        }
        point = outgoing.remove(&point)?;
    }
    (point == end && outgoing.is_empty()).then_some(())
}

#[cfg(test)]
mod tests {
    use super::super::curve_evidence;
    use super::*;
    use crate::brep::BSplineSupport;
    use anyhow::{Context, Result};

    fn restricted(controls: &[Vector4], lo: f64, hi: f64) -> BSplineSupport {
        let controls = restrict_span(controls, lo, hi);
        let order = controls.len();
        BSplineSupport {
            degree: order - 1,
            control_points_mm: controls.iter().copied().map(projected).collect(),
            knots: std::iter::repeat_n(-2., order)
                .chain(std::iter::repeat_n(7., order))
                .collect(),
            weights: Some(controls.iter().map(|p| p.w).collect()),
        }
    }

    fn trim_endpoints(evidence: &CurveEvidence) -> Result<[TrimEndpoint; 2]> {
        Ok([
            TrimEndpoint::new(projected(
                *evidence
                    .controls
                    .first()
                    .context("first span")?
                    .first()
                    .context("first point")?,
            ))
            .context("start")?,
            TrimEndpoint::new(projected(
                *evidence
                    .controls
                    .last()
                    .context("last span")?
                    .last()
                    .context("last point")?,
            ))
            .context("end")?,
        ])
    }

    #[test]
    fn raw_trim_incidence_preserves_the_physical_tolerance() -> Result<()> {
        let original = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [0.5, 0.5, 0.], [1., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: None,
        };
        let parent = curve_evidence(&original).context("parent")?;
        let child = curve_evidence(&restricted(&parent.controls[0], 0., 0.5)).context("child")?;
        let [start, end] = trim_endpoints(&child)?;
        let tolerance = 2. * POINT_Q_MM;
        let mut point = end.mm;
        point[2] = 0.9_f64.mul_add(tolerance, point[2]);
        let within = TrimEndpoint::new(point).context("within")?;
        let fit = profile_piece(&parent.key, &child, [start, within], tolerance)
            .context("raw endpoint within tolerance")?;
        assert!(fit.fit_mm >= 0.9 * tolerance && fit.fit_mm <= tolerance);
        point[2] = 1.05 * tolerance;
        let outside = TrimEndpoint::new(point).context("outside")?;
        assert!(profile_piece(&parent.key, &child, [start, outside], tolerance).is_none());
        Ok(())
    }

    #[test]
    fn independent_degree_and_knot_layout_preserve_directed_restriction() -> Result<()> {
        let parent = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [0.5, 0.5, 0.], [1., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1., 2., 1.]),
        };
        let original = curve_evidence(&parent).context("parent")?;
        let controls = span_controls(&original.key.spans[0]).context("controls")?;
        let elevated = elevated_controls(&controls, 4).context("elevated")?;
        let child = curve_evidence(&restricted(&elevated, 0., 1.)).context("child")?;
        let ends = trim_endpoints(&child)?;
        let fit =
            profile_piece(&original.key, &child, ends, 1e-5).context("elevated restriction")?;
        assert_eq!(fit.interval, full_profile_interval(&original.key));

        let line = |weights| BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [0.4, 0., 0.], [1., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(weights),
        };
        let original = curve_evidence(&line(vec![1., 1., 1.])).context("line parent")?;
        let child = curve_evidence(&line(vec![1., 3., 1.])).context("different rational speed")?;
        let ends = trim_endpoints(&child)?;
        let fit = profile_piece(&original.key, &child, ends, 1e-5).context("non-affine speed")?;
        assert_eq!(fit.interval, full_profile_interval(&original.key));
        let mut backtrack = line(vec![1., 3., 1.]);
        backtrack.control_points_mm[1][0] = 2.;
        let bad = curve_evidence(&backtrack).context("backtracking")?;
        assert!(profile_piece(&original.key, &bad, ends, 1e-5).is_none());
        Ok(())
    }

    #[test]
    fn child_span_can_cross_parent_partition_and_stop_at_shared_knot() -> Result<()> {
        let single = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [0.5, 0.5, 0.], [1., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: None,
        };
        let single_evidence = curve_evidence(&single).context("single")?;
        let controls = span_controls(&single_evidence.key.spans[0]).context("net")?;
        let left = restrict_span(&controls, 0., 0.5);
        let right = restrict_span(&controls, 0.5, 1.);
        let split = BSplineSupport {
            degree: 2,
            control_points_mm: left
                .iter()
                .chain(right.iter().skip(1))
                .copied()
                .map(projected)
                .collect(),
            knots: vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.],
            weights: None,
        };
        let parent = curve_evidence(&split).context("partitioned parent")?;
        let ends = trim_endpoints(&single_evidence)?;
        let whole = profile_piece(&parent.key, &single_evidence, ends, 1e-4)
            .context("cross-partition restriction")?;
        assert_eq!(whole.interval, full_profile_interval(&parent.key));
        let left = curve_evidence(&restricted(&controls, 0., 0.5)).context("left")?;
        let right = curve_evidence(&restricted(&controls, 0.5, 1.)).context("right")?;
        let a = profile_piece(&parent.key, &left, trim_endpoints(&left)?, 1e-4)
            .context("left restriction")?;
        let b = profile_piece(&parent.key, &right, trim_endpoints(&right)?, 1e-4)
            .context("right restriction")?;
        assert!(complete_profile_cover(&parent.key, &[a.interval, b.interval]).is_some());
        Ok(())
    }

    #[test]
    fn equal_canonical_keys_preserve_actual_restriction_error() -> Result<()> {
        let parent = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [0.5, 0.5, 0.], [1., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1., 2., 1.]),
        };
        let original = curve_evidence(&parent).context("parent")?;
        let mut changed = parent;
        let delta = POINT_Q_MM * 0.2;
        changed.control_points_mm[1][1] += delta;
        let child = curve_evidence(&changed).context("child")?;
        assert_eq!(original.key, child.key);
        let ends = trim_endpoints(&child)?;
        let fit = profile_piece(&original.key, &child, ends, POINT_Q_MM).context("fit")?;
        assert!(fit.fit_mm >= delta * 0.99);
        assert!(profile_piece(&original.key, &child, ends, delta * 0.5).is_none());
        Ok(())
    }

    #[test]
    fn rational_multi_span_partitions_cover_once_and_refuse_wrong_interior() -> Result<()> {
        let original = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [0.25, 0.5, 0.], [0.75, 0.5, 0.], [1., 0., 0.]],
            knots: vec![0., 0., 0., 0.5, 1., 1., 1.],
            weights: Some(vec![1., 2., 2., 1.]),
        };
        let parent = curve_evidence(&original).context("rational parent")?;
        let children = parent
            .controls
            .iter()
            .flat_map(|span| [(0., 0.375), (0.375, 1.)].map(|(lo, hi)| restricted(span, lo, hi)))
            .collect::<Vec<_>>();
        let interval = |curve: &BSplineSupport| {
            let piece = curve_evidence(curve)?;
            profile_piece(
                &parent.key,
                &piece,
                trim_endpoints(&piece).ok()?,
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
            )
            .map(|restriction| restriction.interval)
        };
        let pieces = children
            .iter()
            .map(interval)
            .collect::<Option<Vec<_>>>()
            .context("all restrictions")?;
        assert_eq!(pieces.len(), 4);
        assert!(complete_profile_cover(&parent.key, &pieces).is_some());
        assert!(
            complete_profile_cover(&parent.key, &[pieces[3], pieces[1], pieces[0], pieces[2]])
                .is_some()
        );
        assert!(complete_profile_cover(&parent.key, &pieces[..3]).is_none());
        assert!(
            complete_profile_cover(
                &parent.key,
                &[pieces[0], pieces[1], pieces[1], pieces[2], pieces[3]]
            )
            .is_none()
        );
        let mut gap = pieces.clone();
        gap[1][0].fraction += 1;
        assert!(complete_profile_cover(&parent.key, &gap).is_none());
        let mut wrong = children[0].clone();
        wrong.control_points_mm[1][1] += 1e-4;
        assert!(interval(&wrong).is_none());
        let mut wrong = children[0].clone();
        wrong.weights.as_mut().context("rational weights")?[1] *= 1.1;
        assert!(interval(&wrong).is_none());
        let mut reversed = children[2].clone();
        reversed.control_points_mm.reverse();
        reversed
            .weights
            .as_mut()
            .context("rational weights")?
            .reverse();
        assert_eq!(interval(&reversed), Some(pieces[2]));
        Ok(())
    }
}
