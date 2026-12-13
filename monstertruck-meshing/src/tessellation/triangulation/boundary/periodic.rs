#![expect(
    clippy::similar_names,
    reason = "periodic surface algorithms intentionally use canonical paired parameter range names"
)]

//! Periodic parameter domains: wraparound normalisation, seam opening and
//! alignment, and the singular-axis (pole) closures that make a periodic loop
//! usable in 2D.
//!
//! Split out of the module file so the source stays readable; the module path
//! is unchanged.

use super::{
    HashMap, InnerSpace, MetricSpace, Point2, Point3, PolyBoundaryPiece, PreMeshableSurface,
    SurfacePoint, Tolerance, UvKey, connect_edges, polyline_on_surface,
};
use monstertruck_core::scalar::lift_periodic_parameter;
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;

// Select the nearest equivalent periodic coordinate without assuming that
// the solver's original branch is within two periods of the current chart.
pub(super) fn periodic_min_difference(u: f64, u0: f64, up: f64) -> f64 {
    let delta = u - u0;
    if delta.abs() <= up * 0.5 {
        u
    } else {
        lift_periodic_parameter(u, u0, up)
    }
}

/// Native parameter-space slack that scales with the actual finite domain.
pub(super) fn native_boundary_slack((lo, hi): (f64, f64), relative: f64) -> Option<f64> {
    let span = hi - lo;
    if !lo.is_finite()
        || !hi.is_finite()
        || !span.is_finite()
        || span <= 0.0
        || !relative.is_finite()
        || relative < 0.0
    {
        return None;
    }
    parameter_slack(span, lo.abs().max(hi.abs()), relative)
}

/// Period-relative parameter slack plus the representational ulps of its
/// native coordinates. Period and UV values are never world-space lengths.
fn periodic_parameter_slack(period: f64, coordinates: &[f64], relative: f64) -> Option<f64> {
    if !period.is_finite()
        || period <= 0.0
        || !relative.is_finite()
        || relative < 0.0
        || coordinates.iter().any(|coordinate| !coordinate.is_finite())
    {
        return None;
    }
    let coordinate_scale = coordinates
        .iter()
        .fold(period, |maximum, coordinate| maximum.max(coordinate.abs()));
    parameter_slack(period, coordinate_scale, relative)
}

fn parameter_slack(span: f64, coordinate_scale: f64, relative: f64) -> Option<f64> {
    let slack = (DEFAULT_NUMERICAL_TOLERANCES.mesh_boundary_roundoff_ulps * f64::EPSILON)
        .mul_add(coordinate_scale, relative * span);
    slack.is_finite().then_some(slack)
}

pub(super) fn normalize_range(curve: &mut Vec<SurfacePoint>, compidx: usize, (u0, u1): (f64, f64)) {
    let Some(slack) = native_boundary_slack(
        (u0, u1),
        DEFAULT_NUMERICAL_TOLERANCES.mesh_boundary_wrap_relative,
    ) else {
        return;
    };
    let p = curve[0];
    let q = curve[curve.len() - 1];
    let tmp = f64::min(p[compidx], q[compidx]) + slack;
    let del = f64::floor((tmp - u0) / (u1 - u0)) * (u1 - u0);
    for point in curve.iter_mut() {
        point[compidx] -= del;
    }
    let Some(i) = curve
        .iter()
        .position(|p| (curve[0][compidx] - u1) * (p[compidx] - u1) < 0.0)
    else {
        return;
    };
    let mut curve1 = curve.split_off(i + 1);
    curve1.pop();
    curve1.insert(0, curve[i]);
    if curve[0][compidx] < curve[curve.len() - 1][compidx] {
        curve1.iter_mut()
    } else {
        curve.iter_mut()
    }
    .for_each(|p| p[compidx] -= u1 - u0);
    curve1.append(curve);
    *curve = curve1;
}

/// Determine whether the sampled contour lies on one geometric section,
/// using world-coordinate evidence rather than assuming the nonperiodic UV
/// coordinate has the same units as model length.
fn sampled_constant_periodic_section(
    curve: &[SurfacePoint],
    surface: &impl PreMeshableSurface,
    periodic_axis: usize,
) -> bool {
    let Some(reference) = curve.first().map(|point| point.uv) else {
        return false;
    };
    let expected = surface.evaluate(reference.x, reference.y);
    curve.iter().all(|point| {
        let mut section_uv = reference;
        section_uv[1 - periodic_axis] = point[1 - periodic_axis];
        expected.distance(surface.evaluate(section_uv.x, section_uv.y))
            <= DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_section_spatial_residual
    })
}

pub(super) fn periodic_axis_full_span(
    curve: &[SurfacePoint],
    surface: &impl PreMeshableSurface,
) -> Option<(usize, f64)> {
    let closed = curve
        .first()
        .zip(curve.last())
        .is_some_and(|(front, back)| front.uv.near(&back.uv));
    if curve.len() < 4 || !closed {
        return None;
    }
    periodic_open_axis_full_span(curve, surface)
}

fn curve_axis_span(curve: &[SurfacePoint], axis: usize) -> Option<(f64, f64)> {
    let mut values = curve.iter().map(|point| point[axis]);
    let first = values.next().filter(|value| value.is_finite())?;
    values.try_fold((first, first), |(min, max), value| {
        value
            .is_finite()
            .then_some((min.min(value), max.max(value)))
    })
}

fn surface_axis_range(
    surface: &impl PreMeshableSurface,
    axis: usize,
) -> (Option<f64>, Option<(f64, f64)>) {
    let (urange, vrange) = surface.try_range_tuple();
    match axis {
        0 => (surface.period_u(), urange),
        _ => (surface.period_v(), vrange),
    }
}

fn normalized_periodic_candidate(
    curve: &[SurfacePoint],
    axis: usize,
    period: f64,
    range: Option<(f64, f64)>,
    start: usize,
    closed_len: usize,
) -> Option<(f64, Vec<SurfacePoint>)> {
    let mut previous = None;
    let candidate = curve
        .iter()
        .take(closed_len)
        .cycle()
        .skip(start)
        .take(closed_len)
        .copied()
        .map(|mut point| {
            point[axis] =
                PolyBoundaryPiece::normalize_axis(point[axis], previous, Some(period), range)?;
            previous = Some(point[axis]);
            Some(point)
        })
        .collect::<Option<Vec<_>>>()?;
    let span = curve_axis_span(&candidate, axis).map(|(min, max)| max - min)?;
    Some((span, candidate))
}

pub(super) fn compact_periodic_closed_loop(
    curve: &mut Vec<SurfacePoint>,
    surface: &impl PreMeshableSurface,
) {
    let closed = curve
        .first()
        .zip(curve.last())
        .is_some_and(|(front, back)| front.uv.near(&back.uv));
    if curve.len() < 4 || !closed {
        return;
    }
    if periodic_axis_full_span(curve, surface).is_some() {
        return;
    }
    for axis in 0..=1 {
        let (Some(period), range) = surface_axis_range(surface, axis) else {
            continue;
        };
        let Some((min, max)) = curve_axis_span(curve, axis) else {
            continue;
        };
        let has_periodic_jump = curve.windows(2).any(|points| {
            let [front, back] = [points[0], points[1]];
            (back[axis] - front[axis]).abs() > period * 0.5
                // Distinct UV endpoints at a pole are intentional chart
                // boundaries, not an accidental jump across a periodic seam.
                && !(front[1 - axis].near(&back[1 - axis])
                    && front.point.near(&back.point)
                    && sampled_periodic_collapse(surface, axis, front.uv, period)
                    && sampled_periodic_collapse(surface, axis, back.uv, period))
        });
        let Some(slack) = periodic_parameter_slack(
            period,
            &[min, max],
            DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_span_relative,
        ) else {
            continue;
        };
        if max - min <= period + slack && !has_periodic_jump {
            continue;
        }
        let closed_len = curve.len() - 1;
        let best = (0..closed_len)
            .filter_map(|start| {
                normalized_periodic_candidate(curve, axis, period, range, start, closed_len)
            })
            .min_by(|lhs, rhs| lhs.0.total_cmp(&rhs.0));
        if let Some((span, mut candidate)) = best
            && span <= period + slack
        {
            candidate.push(candidate[0]);
            *curve = candidate;
        }
    }
}

fn unwrap_periodic_open_curve(curve: &mut [SurfacePoint], axis: usize, period: f64) {
    let mut previous = None;
    for point in curve.iter_mut() {
        if let Some(value) =
            PolyBoundaryPiece::normalize_axis(point[axis], previous, Some(period), None)
        {
            point[axis] = value;
        }
        previous = Some(point[axis]);
    }
}

fn shift_curve_axis(curve: &mut [SurfacePoint], axis: usize, shift: f64) {
    for point in curve.iter_mut() {
        point[axis] += shift;
    }
}

/// Minimise the width of the union of two parameter intervals over every
/// integral-period translation. The continuous minimum is attained exactly
/// when one interval contains the other. The nearest grid points on either
/// side of that set therefore contain a discrete optimum, without scanning
/// an arbitrary number of laps or repeatedly visiting the curve samples.
fn optimal_periodic_shift(fixed: (f64, f64), moving: (f64, f64), period: f64) -> Option<f64> {
    if !period.is_finite() || period <= 0.0 {
        return None;
    }
    let lower_offset = fixed.0 - moving.0;
    let upper_offset = fixed.1 - moving.1;
    let lower = lower_offset.min(upper_offset);
    let upper = lower_offset.max(upper_offset);
    if !lower_offset.is_finite() || !upper_offset.is_finite() {
        return None;
    }
    // Prefer no shift when it already attains the continuous minimum.
    let nearest = 0.0_f64.clamp(lower, upper) / period;
    [0.0, nearest.floor() * period, nearest.ceil() * period]
        .into_iter()
        .filter_map(|shift| {
            let shifted_min = moving.0 + shift;
            let shifted_max = moving.1 + shift;
            let width = fixed.1.max(shifted_max) - fixed.0.min(shifted_min);
            (shift.is_finite()
                && shifted_min.is_finite()
                && shifted_max.is_finite()
                && width.is_finite())
            .then_some((width, shift))
        })
        .min_by(|left, right| {
            left.0
                .total_cmp(&right.0)
                .then_with(|| left.1.abs().total_cmp(&right.1.abs()))
        })
        .map(|(_, shift)| shift)
}

pub(super) fn align_periodic_open_pair(
    fixed: &[SurfacePoint],
    moving: &mut [SurfacePoint],
    axis: usize,
    period: f64,
) {
    if let Some(shift) = curve_axis_span(fixed, axis)
        .zip(curve_axis_span(moving, axis))
        .and_then(|(fixed, moving)| optimal_periodic_shift(fixed, moving, period))
    {
        shift_curve_axis(moving, axis, shift);
    }
}

fn periodic_seam_bounds(
    lower: f64,
    upper: f64,
    period: f64,
    range: Option<(f64, f64)>,
) -> (f64, f64) {
    if !period.is_finite() || period <= 0.0 {
        return (lower, upper);
    }
    let origin = range.map_or(0.0, |(min, _)| min);
    let mut seam_lower = ((lower - origin) / period).floor().mul_add(period, origin);
    let Some(slack) = periodic_parameter_slack(
        period,
        &[lower, upper, seam_lower],
        DEFAULT_NUMERICAL_TOLERANCES.mesh_boundary_wrap_relative,
    ) else {
        return (lower, upper);
    };
    let excess = upper - (seam_lower + period + slack);
    if excess > 0.0 {
        seam_lower = (excess / period).ceil().mul_add(period, seam_lower);
    }
    (seam_lower, seam_lower + period)
}

fn seam_surface_point(
    surface: &impl PreMeshableSurface,
    mut template: SurfacePoint,
    axis: usize,
    value: f64,
) -> SurfacePoint {
    template[axis] = value;
    template.point = surface.evaluate(template.x, template.y);
    template
}

pub(super) fn open_periodic_closed_loop(
    mut curve: Vec<SurfacePoint>,
    surface: &impl PreMeshableSurface,
    axis: usize,
    period: f64,
) -> Vec<SurfacePoint> {
    curve.pop();
    let jump = curve
        .windows(2)
        .enumerate()
        .map(|(index, points)| (index, points[1][axis] - points[0][axis]))
        .filter(|(_, delta)| delta.abs() > period * 0.5)
        .max_by(|lhs, rhs| lhs.1.abs().total_cmp(&rhs.1.abs()));
    if let Some((index, delta)) = jump {
        let lower = f64::min(curve[index][axis], curve[index + 1][axis]);
        let upper = f64::max(curve[index][axis], curve[index + 1][axis]);
        let (_, range) = surface_axis_range(surface, axis);
        let (seam_lower, seam_upper) = periodic_seam_bounds(lower, upper, period, range);
        let mut opened = Vec::with_capacity(curve.len() + 2);
        if delta > 0.0 {
            opened.push(seam_surface_point(
                surface,
                curve[index + 1],
                axis,
                seam_upper,
            ));
            opened.extend_from_slice(&curve[index + 1..]);
            opened.extend_from_slice(&curve[..=index]);
            opened.push(seam_surface_point(surface, curve[index], axis, seam_lower));
        } else {
            opened.push(seam_surface_point(
                surface,
                curve[index + 1],
                axis,
                seam_lower,
            ));
            opened.extend_from_slice(&curve[index + 1..]);
            opened.extend_from_slice(&curve[..=index]);
            opened.push(seam_surface_point(surface, curve[index], axis, seam_upper));
        }
        opened
    } else {
        unwrap_periodic_open_curve(&mut curve, axis, period);
        if let (Some(front), Some(back)) = (curve.first().copied(), curve.last().copied()) {
            let delta = back[axis] - front[axis];
            if periodic_parameter_slack(
                period,
                &[front[axis], back[axis]],
                DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_span_relative,
            )
            .is_some_and(|slack| delta.abs() + slack < period)
            {
                let target = front[axis] + if delta < 0.0 { -period } else { period };
                curve.push(seam_surface_point(surface, front, axis, target));
            }
        }
        curve
    }
}

pub(super) fn periodic_open_axis_full_span(
    curve: &[SurfacePoint],
    surface: &impl PreMeshableSurface,
) -> Option<(usize, f64)> {
    if curve.len() < 2 {
        None
    } else {
        [(0usize, surface.period_u()), (1usize, surface.period_v())]
            .into_iter()
            .filter_map(|(axis, period)| Some((axis, period?)))
            .find(|(axis, period)| match curve_axis_span(curve, *axis) {
                Some((min, max)) => periodic_parameter_slack(
                    *period,
                    &[min, max],
                    DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_span_relative,
                )
                .is_some_and(|slack| {
                    (max - min).is_finite()
                        && max - min + slack >= period * 0.75
                        && sampled_constant_periodic_section(curve, surface, *axis)
                }),
                None => false,
            })
    }
}

fn full_period_curve_direction(curve: &[SurfacePoint], axis: usize) -> Option<f64> {
    curve
        .first()
        .zip(curve.last())
        .map(|(front, back)| if back[axis] < front[axis] { -1.0 } else { 1.0 })
}

fn periodic_axis_value(value: f64, target_start: f64, period: f64, direction: f64) -> f64 {
    if direction < 0.0 {
        target_start - (target_start - value).rem_euclid(period)
    } else {
        target_start + (value - target_start).rem_euclid(period)
    }
}

fn align_full_period_curve_to_axis(
    curve: &mut Vec<SurfacePoint>,
    surface: &impl PreMeshableSurface,
    axis: usize,
    period: f64,
    target_start: f64,
    direction: f64,
) -> bool {
    if curve.len() < 2 {
        false
    } else {
        if full_period_curve_direction(curve, axis)
            .is_some_and(|current| current.is_sign_positive() != direction.is_sign_positive())
        {
            curve.reverse();
        }
        let Some(template) = curve.first().copied() else {
            return false;
        };
        let target_end = direction.mul_add(period, target_start);
        let open_len = curve.len().saturating_sub(1);
        let mut aligned = curve
            .iter()
            .take(open_len)
            .copied()
            .map(|mut point| {
                point[axis] = periodic_axis_value(point[axis], target_start, period, direction);
                point
            })
            .collect::<Vec<_>>();
        aligned.sort_by(|lhs, rhs| {
            if direction < 0.0 {
                rhs[axis].total_cmp(&lhs[axis])
            } else {
                lhs[axis].total_cmp(&rhs[axis])
            }
        });
        let mut with_seams = Vec::with_capacity(aligned.len() + 2);
        with_seams.push(seam_surface_point(surface, template, axis, target_start));
        let Some(slack) = periodic_parameter_slack(
            period,
            &[target_start, target_end],
            DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_seam_endpoint_relative,
        ) else {
            return false;
        };
        aligned
            .into_iter()
            .filter(|point| {
                (point[axis] - target_start).abs() > slack
                    && (point[axis] - target_end).abs() > slack
            })
            .for_each(|point| with_seams.push(point));
        with_seams.push(seam_surface_point(surface, template, axis, target_end));
        *curve = with_seams;
        true
    }
}

pub(super) fn align_full_period_open_pair(
    curve0: &mut Vec<SurfacePoint>,
    curve1: &mut Vec<SurfacePoint>,
    surface: &impl PreMeshableSurface,
) -> bool {
    let Some((axis0, period0)) = periodic_open_axis_full_span(curve0, surface) else {
        return false;
    };
    let Some((axis1, period1)) = periodic_open_axis_full_span(curve1, surface) else {
        return false;
    };
    let matching_period = periodic_parameter_slack(
        period0.max(period1),
        &[period0, period1],
        DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_period_match_relative,
    )
    .is_some_and(|slack| (period0 - period1).abs() <= slack);
    if axis0 != axis1 || !matching_period {
        false
    } else {
        let Some(direction) = full_period_curve_direction(curve0, axis0) else {
            return false;
        };
        let Some(start0) = curve0.first().map(|point| point[axis0]) else {
            return false;
        };
        let aligned0 =
            align_full_period_curve_to_axis(curve0, surface, axis0, period0, start0, direction);
        let Some(start1) = curve0.last().map(|point| point[axis0]) else {
            return false;
        };
        let aligned1 =
            align_full_period_curve_to_axis(curve1, surface, axis0, period0, start1, -direction);
        aligned0 && aligned1
    }
}

fn axis_derivative_norm(surface: &impl PreMeshableSurface, axis: usize, uv: Point2) -> Option<f64> {
    let norm = match axis {
        0 => surface.derivative_u(uv.x, uv.y).magnitude(),
        _ => surface.derivative_v(uv.x, uv.y).magnitude(),
    };
    norm.is_finite().then_some(norm)
}

fn uv_with_axis_values(
    template: SurfacePoint,
    axis: usize,
    axis_value: f64,
    other_value: f64,
) -> Point2 {
    let mut uv = template.uv;
    uv[axis] = axis_value;
    uv[1 - axis] = other_value;
    uv
}

/// The norm of a periodic derivative has units of world-length/native-UV.
/// Convert it to world-length/radian using the full native parameter period;
/// this is invariant under a positive affine reparameterization of the turn.
fn periodic_tangent_length_per_radian(
    surface: &impl PreMeshableSurface,
    axis: usize,
    uv: Point2,
    period: f64,
) -> Option<f64> {
    if !period.is_finite() || period <= 0.0 {
        return None;
    }
    let tangent = axis_derivative_norm(surface, axis, uv)? * (period / std::f64::consts::TAU);
    (tangent.is_finite() && tangent >= 0.0).then_some(tangent)
}

/// Check physical collapse of a sampled periodic cross-section. A vanishing
/// derivative at one parameter alone does not prove that an entire ring
/// collapses to a point (a periodic chart can have an isolated stationary
/// parameter without a singular point).
pub(in super::super) fn sampled_periodic_collapse(
    surface: &impl PreMeshableSurface,
    axis: usize,
    uv: Point2,
    period: f64,
) -> bool {
    if !period.is_finite() || period <= 0.0 || !uv.x.is_finite() || !uv.y.is_finite() {
        return false;
    }
    let origin = surface.evaluate(uv.x, uv.y);
    [0.25_f64, 0.5, 0.75, 1.0].into_iter().all(|fraction| {
        let mut sample = uv;
        sample[axis] = fraction.mul_add(period, uv[axis]);
        let point = surface.evaluate(sample.x, sample.y);
        origin.distance(point)
            <= DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_section_spatial_residual
    })
}

/// Certify that an authored sample represents a collapsed periodic orbit at
/// its actual chart parameter. Analytic carriers can extend outside nominal
/// ranges, so range endpoints are not an exhaustive catalogue of their poles.
pub(super) fn authored_periodic_pole(
    surface: &impl PreMeshableSurface,
    point: SurfacePoint,
    axis: usize,
    period: f64,
    tolerance: f64,
) -> bool {
    surface.evaluate(point.x, point.y).distance(point.point) <= tolerance
        && sampled_periodic_collapse(surface, axis, point.uv, period)
}

fn singular_periodic_other_parameter(
    curve: &[SurfacePoint],
    surface: &impl PreMeshableSurface,
    periodic_axis: usize,
) -> Option<f64> {
    let (other_axis, period) = match periodic_axis {
        0 => (1, surface.period_u()?),
        1 => (0, surface.period_v()?),
        _ => return None,
    };
    let reference = *curve.first()?;
    let other =
        curve.iter().map(|point| point[other_axis]).sum::<f64>() / crate::count_as_f64(curve.len());
    let periodic = reference[periodic_axis];
    let uv = uv_with_axis_values(reference, periodic_axis, periodic, other);
    let tangent = periodic_tangent_length_per_radian(surface, periodic_axis, uv, period)?;
    let policy = DEFAULT_NUMERICAL_TOLERANCES;
    let length_tol = policy.mesh_periodic_singularity_tangent_length;
    if tangent <= length_tol && sampled_periodic_collapse(surface, periodic_axis, uv, period) {
        return Some(other);
    }

    // A parameter interval is meaningful in native UV units, irrespective
    // of its size in millimetres. An additional physical probe travels a
    // tangent-length world-distance along the transverse tangent, avoiding an
    // arbitrary "1 UV unit" fallback on unbounded/placeholder ranges.
    let (_, range) = surface_axis_range(surface, other_axis);
    let domain_step = range
        .map(|(min, max)| max - min)
        .filter(|step| step.is_finite() && *step > 0.0);
    let transverse_speed = axis_derivative_norm(surface, other_axis, uv)?;
    let physical_step = tangent / transverse_speed;
    let physical_step = (physical_step.is_finite() && physical_step > 0.0).then_some(physical_step);

    [domain_step, physical_step]
        .into_iter()
        .flatten()
        .flat_map(|step| [-step, step])
        .filter_map(|delta| {
            let sample_uv = uv_with_axis_values(reference, periodic_axis, periodic, other + delta);
            let sample_tangent =
                periodic_tangent_length_per_radian(surface, periodic_axis, sample_uv, period)?;
            let tangent_change = sample_tangent - tangent;
            // Compare model-space tangent change to a model-space threshold.
            // The former slope threshold (length/UV² vs length) depended on
            // arbitrary native chart scaling.
            if !tangent_change.is_finite() || tangent_change.abs() <= length_tol {
                return None;
            }
            let candidate = other - tangent * delta / tangent_change;
            if !candidate.is_finite() {
                return None;
            }
            let candidate_uv = uv_with_axis_values(reference, periodic_axis, periodic, candidate);
            let candidate_tangent =
                periodic_tangent_length_per_radian(surface, periodic_axis, candidate_uv, period)?;
            (candidate_tangent
                <= length_tol.max(tangent * policy.mesh_periodic_singularity_tangent_relative)
                && sampled_periodic_collapse(surface, periodic_axis, candidate_uv, period))
            .then_some((candidate_tangent, (candidate - other).abs(), candidate))
        })
        .min_by(|lhs, rhs| lhs.0.total_cmp(&rhs.0).then(lhs.1.total_cmp(&rhs.1)))
        .map(|(_, _, candidate)| candidate)
}

fn singular_surface_point(
    surface: &impl PreMeshableSurface,
    mut template: SurfacePoint,
    axis: usize,
    other_value: f64,
) -> SurfacePoint {
    let other_axis = 1 - axis;
    template[other_axis] = other_value;
    template.point = surface.evaluate(template.x, template.y);
    template
}

pub(super) fn close_open_periodic_curve_to_singular(
    curve: Vec<SurfacePoint>,
    surface: &impl PreMeshableSurface,
    axis: usize,
    tolerance: f64,
    point_cache: &mut HashMap<UvKey, Point3>,
) -> Option<Vec<SurfacePoint>> {
    let singular_other = singular_periodic_other_parameter(&curve, surface, axis)?;
    let (p, q) = (*curve.first()?, *curve.last()?);
    let singular_p = singular_surface_point(surface, p, axis, singular_other);
    let singular_q = singular_surface_point(surface, q, axis, singular_other);
    let vec0 = polyline_on_surface(surface, q, singular_q, tolerance, point_cache);
    let vec1 = polyline_on_surface(surface, singular_q, singular_p, tolerance, point_cache);
    let vec2 = polyline_on_surface(surface, singular_p, p, tolerance, point_cache);
    Some(connect_edges([curve, vec0, vec1, vec2]))
}

#[cfg(test)]
mod numerical_period_tests {
    use super::*;

    #[test]
    fn periodic_pair_alignment_is_unbounded_and_retains_optimal_branch() {
        for period in [1.0e-9, 1.0, 1.0e9] {
            for turns in [-1000, -17, 0, 17, 1000] {
                let offset = f64::from(turns) * period;
                let shift = optimal_periodic_shift(
                    (0.0, period * 0.5),
                    (offset, f64::mul_add(period, 0.5, offset)),
                    period,
                )
                .expect("finite representable shift");
                assert!((shift + offset).abs() <= period * 1.0e-9);
            }
            assert_eq!(
                optimal_periodic_shift((0.0, 10.0 * period), (2.0 * period, 3.0 * period), period,),
                Some(0.0)
            );
        }
        assert_eq!(optimal_periodic_shift((0.0, 1.0), (0.0, 1.0), 0.0), None);
    }

    #[test]
    fn periodic_pair_alignment_matches_exhaustive_discrete_minimum() {
        for fixed_width in [0.25, 0.5, 1.0, 3.5] {
            for moving_width in [0.25, 0.5, 1.0, 3.5] {
                for quarter in -31..=31 {
                    let fixed: (f64, f64) = (0.0, fixed_width);
                    let start = f64::from(quarter) / 4.0;
                    let moving = (start, start + moving_width);
                    let width =
                        |shift: f64| fixed.1.max(moving.1 + shift) - fixed.0.min(moving.0 + shift);
                    let selected =
                        optimal_periodic_shift(fixed, moving, 1.0).expect("valid intervals");
                    let expected = (-16..=16)
                        .map(|turns| width(f64::from(turns)))
                        .min_by(f64::total_cmp)
                        .expect("nonempty search");
                    assert_eq!(width(selected), expected);
                }
            }
        }
    }

    #[test]
    fn singular_cone_root_recovers_same_world_apex_under_axial_reparameterization() {
        use monstertruck_geometry::prelude::{
            Invertible, Line, Matrix4, ParametricSurface, Processor, RevolutionSurface, Vector3,
        };
        use std::f64::consts::TAU;

        // The unbounded analytic support is always radius = 2.5 + z;
        // changing the native profile step only rescales the other UV axis.
        for parameter_scale in [1.0e-9, 1.0e-4, 1.0, 1.0e3] {
            let profile = Line(
                Point3::new(2.5, 0.0, 0.0),
                Point3::new(2.5 + parameter_scale, 0.0, parameter_scale),
            );
            let mut surface: Processor<_, Matrix4> =
                Processor::new(RevolutionSurface::by_revolution(
                    profile,
                    Point3::new(0.0, 0.0, 0.0),
                    Vector3::unit_z(),
                ));
            surface.invert();
            let ring = (0..=16)
                .map(|index| {
                    let uv = Point2::new(TAU * f64::from(index) / 16.0, 0.0);
                    SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y)))
                })
                .collect::<Vec<_>>();
            let candidate = singular_periodic_other_parameter(&ring, &surface, 0)
                .unwrap_or_else(|| panic!("must recover cone apex at scale {parameter_scale}"));
            let at_apex = surface.evaluate(0.0, candidate);
            let opposite = surface.evaluate(std::f64::consts::PI, candidate);
            assert!(
                (at_apex.z + 2.5).abs() <= 1.0e-6,
                "native scale {parameter_scale} found wrong apex height: {at_apex:?}",
            );
            assert!(
                at_apex.distance(opposite) <= 1.0e-6,
                "native scale {parameter_scale} did not collapse in 3D",
            );
        }
    }

    #[test]
    fn constant_radius_cylinder_does_not_invent_a_singular_pole() {
        use monstertruck_geometry::prelude::{
            Invertible, Line, Matrix4, ParametricSurface, Processor, RevolutionSurface, Vector3,
        };
        use std::f64::consts::TAU;

        let profile = Line(Point3::new(2.5, 0.0, 0.0), Point3::new(2.5, 0.0, 1.0));
        let mut surface: Processor<_, Matrix4> = Processor::new(RevolutionSurface::by_revolution(
            profile,
            Point3::new(0.0, 0.0, 0.0),
            Vector3::unit_z(),
        ));
        surface.invert();
        let ring = (0..=16)
            .map(|index| {
                let uv = Point2::new(TAU * f64::from(index) / 16.0, 0.0);
                SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y)))
            })
            .collect::<Vec<_>>();
        assert_eq!(singular_periodic_other_parameter(&ring, &surface, 0), None);
        assert!(!sampled_periodic_collapse(&surface, 0, ring[0].uv, TAU));
        assert_eq!(singular_periodic_other_parameter(&[], &surface, 0), None);
        assert_eq!(singular_periodic_other_parameter(&ring, &surface, 2), None);
    }

    #[test]
    fn constant_section_test_rejects_world_deviation_independent_of_axial_parameter_scale() {
        use monstertruck_geometry::prelude::{
            Invertible, Line, Matrix4, ParametricSurface, Processor, RevolutionSurface, Vector3,
        };
        use std::f64::consts::TAU;

        for length in [0.01, 1.0, 1_000.0] {
            let profile = Line(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, length));
            let mut surface: Processor<_, Matrix4> =
                Processor::new(RevolutionSurface::by_revolution(
                    profile,
                    Point3::new(0.0, 0.0, 0.0),
                    Vector3::unit_z(),
                ));
            surface.invert();
            let ring = |world_delta: f64| {
                (0..=16)
                    .map(|i| {
                        let u = TAU * f64::from(i) / 16.0;
                        let v = if i == 8 { world_delta / length } else { 0.0 };
                        let uv = Point2::new(u, v);
                        SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y)))
                    })
                    .collect::<Vec<_>>()
            };
            assert!(
                periodic_open_axis_full_span(&ring(0.25e-6), &surface).is_some(),
                "world-close ring must qualify irrespective of axial parameter scale {length}",
            );
            assert!(
                periodic_open_axis_full_span(&ring(4.0e-6), &surface).is_none(),
                "world-separated ring must not qualify irrespective of scale {length}",
            );
        }
    }

    #[test]
    fn period_relative_slack_is_independent_of_native_parameter_scale() {
        let policy = DEFAULT_NUMERICAL_TOLERANCES;
        for scale in [1.0e-9, 1.0, 1.0e9] {
            let slack =
                periodic_parameter_slack(scale, &[0.0, scale], policy.mesh_periodic_span_relative)
                    .expect("finite positive period");
            assert!(slack >= scale * policy.mesh_periodic_span_relative);
            assert!(slack < scale * (policy.mesh_periodic_span_relative * 1.000_001));
            assert!(0.5f64.mul_add(-slack, scale * 0.75) + slack >= scale * 0.75);
            assert!(2.0f64.mul_add(-slack, scale * 0.75) + slack < scale * 0.75);
        }
        assert!(
            periodic_parameter_slack(0.0, &[0.0], policy.mesh_periodic_span_relative).is_none()
        );
        assert!(
            periodic_parameter_slack(f64::INFINITY, &[0.0], policy.mesh_periodic_span_relative)
                .is_none()
        );
        assert!(
            periodic_parameter_slack(1.0, &[f64::NAN], policy.mesh_periodic_span_relative)
                .is_none()
        );
    }

    #[test]
    fn small_period_seam_shift_is_not_swallowed_by_global_spatial_epsilon() {
        let tiny_period = 1.0e-9;
        let (lo, hi) = periodic_seam_bounds(
            0.4 * tiny_period,
            1.75 * tiny_period,
            tiny_period,
            Some((0.0, tiny_period)),
        );
        assert!((lo - tiny_period).abs() < tiny_period * 1.0e-9);
        assert!(2.0f64.mul_add(-tiny_period, hi).abs() < tiny_period * 1.0e-9);
    }

    #[test]
    fn large_native_offset_includes_representation_roundoff() {
        let policy = DEFAULT_NUMERICAL_TOLERANCES;
        let shifted = periodic_parameter_slack(
            1.0,
            &[1.0e9, 1.0e9 + 1.0],
            policy.mesh_periodic_span_relative,
        )
        .expect("finite shifted coordinates");
        let origin = periodic_parameter_slack(1.0, &[0.0, 1.0], policy.mesh_periodic_span_relative)
            .expect("finite origin coordinates");
        assert!(shifted > origin);
    }
}
