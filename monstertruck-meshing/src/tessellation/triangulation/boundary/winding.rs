//! Noncontractible wires winding along a periodic chart axis.
//! Cut the chart at an existing native sample and identify only the two
//! generated representatives of the cut. Native edge samples stay intact.

use super::{
    HashMap, MetricSpace, Point2, Point3, PreMeshableSurface, SurfacePoint, UvKey, connect_edges,
    index::BoundaryIndex,
    periodic::{native_boundary_slack, periodic_min_difference, sampled_periodic_collapse},
    polyline_on_surface,
};
use monstertruck_geometry::prelude::KERNEL_EPSILON;

#[derive(Clone, Copy)]
struct WindingAxes {
    periodic: usize,
    period: f64,
    transverse: Option<(f64, f64)>,
    transverse_period: Option<f64>,
}

impl WindingAxes {
    fn new(surface: &impl PreMeshableSurface, periodic: usize) -> Option<Self> {
        let (u, v) = surface.try_range_tuple();
        let periods = [surface.period_u(), surface.period_v()];
        let period = periods[periodic]?;
        let transverse_axis = 1 - periodic;
        (period.is_finite() && period > 0.0).then_some(Self {
            periodic,
            period,
            transverse: <[_; 2]>::from((u, v))[transverse_axis],
            transverse_period: periods[transverse_axis],
        })
    }

    fn for_curve(surface: &impl PreMeshableSurface, curve: &[SurfacePoint]) -> Option<(Self, f64)> {
        (0..2).find_map(|axis| {
            let axes = Self::new(surface, axis)?;
            Some((axes, axes.direction(curve)?))
        })
    }

    fn direction(self, curve: &[SurfacePoint]) -> Option<f64> {
        let (first, last) = (curve.first()?, curve.last()?);
        let delta = last[self.periodic] - first[self.periodic];
        let slack = native_boundary_slack(
            (
                first[self.periodic].min(last[self.periodic]),
                first[self.periodic].max(last[self.periodic]),
            ),
            0.0,
        )?;
        let transverse_axis = 1 - self.periodic;
        let (lo, hi) = curve
            .iter()
            .map(|point| point[transverse_axis])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), value| {
                (lo.min(value), hi.max(value))
            });
        let transverse_slack = native_boundary_slack((lo, hi), 0.0).unwrap_or(0.0);
        ((delta.abs() - self.period).abs() <= slack
            && (first[1 - self.periodic] - last[1 - self.periodic]).abs() <= transverse_slack
            && first.point.distance(last.point) <= KERNEL_EPSILON)
            .then_some(delta.signum())
    }

    fn singular_side(
        self,
        surface: &impl PreMeshableSurface,
        curve: &[SurfacePoint],
        direction: f64,
    ) -> Option<f64> {
        if self.transverse_period.is_some() {
            return None;
        }
        let first = *curve.first()?;
        // The material lies to the left of the oriented native boundary.
        // For U increasing that is +V; for V increasing it is -U.
        let upper = (self.periodic == 0) == (direction > 0.0);
        let bounds = self.transverse?;
        let singular = if upper { bounds.1 } else { bounds.0 };
        let mut pole = first.uv;
        pole[1 - self.periodic] = singular;
        if !sampled_periodic_collapse(surface, self.periodic, pole, self.period) {
            return None;
        }
        (!self.has_authored_pole(surface, curve)).then_some(singular)
    }

    fn has_authored_pole(self, surface: &impl PreMeshableSurface, curve: &[SurfacePoint]) -> bool {
        let Some(bounds) = self.transverse else {
            return false;
        };
        let Some(slack) = native_boundary_slack(bounds, 0.0) else {
            return false;
        };
        let Some(first) = curve.first() else {
            return false;
        };
        // An authored pole on the boundary already has a chart cut. Do
        // not reinterpret its deliberately distinct UV representatives.
        for bound in <[f64; 2]>::from(bounds) {
            let mut probe = first.uv;
            probe[1 - self.periodic] = bound;
            if curve
                .iter()
                .any(|point| (point[1 - self.periodic] - bound).abs() <= slack)
                && sampled_periodic_collapse(surface, self.periodic, probe, self.period)
            {
                return true;
            }
        }
        false
    }
}

/// Pick an existing sample at which the whole lifted boundary fits one
/// period. Prefix and suffix extrema avoid an O(n²) cyclic search.
fn single_cut(
    curve: &[SurfacePoint],
    axes: WindingAxes,
    direction: f64,
    preferred: Option<f64>,
) -> Option<usize> {
    let count = curve.len().checked_sub(1)?;
    let value = |point: &SurfacePoint| direction * point[axes.periodic];
    let mut suffix = vec![(f64::INFINITY, f64::NEG_INFINITY); count + 1];
    for index in (0..count).rev() {
        let coordinate = value(&curve[index]);
        let (lo, hi) = suffix[index + 1];
        suffix[index] = (lo.min(coordinate), hi.max(coordinate));
    }
    let mut prefix = (f64::INFINITY, f64::NEG_INFINITY);
    let mut best: Option<(bool, f64, usize)> = None;
    for (index, point) in curve[..count].iter().enumerate() {
        let start = value(point);
        let end = start + axes.period;
        let slack = native_boundary_slack((start, end), 0.0)?;
        let lo = suffix[index].0.min(prefix.0 + axes.period);
        let hi = suffix[index].1.max(prefix.1 + axes.period);
        if lo >= start - slack && hi <= end + slack {
            // A cut coincident with an axial native run may overlap a
            // source edge. Prefer a sample with both incident segments
            // strictly inside the lifted period.
            let previous = if index == 0 {
                value(&curve[count - 1]) - axes.period
            } else {
                value(&curve[index - 1])
            };
            let next = value(&curve[index + 1]);
            let axial_run = start - previous <= slack || next - start <= slack;
            let distance = preferred.map_or(0.0, |target| {
                (periodic_min_difference(point[axes.periodic], target, axes.period) - target).abs()
            });
            if best.is_none_or(|(axial, score, _)| {
                (axial && !axial_run) || (axial == axial_run && distance < score)
            }) {
                best = Some((axial_run, distance, index));
            }
            if preferred.is_none() && !axial_run {
                return Some(index);
            }
        }
        prefix = (prefix.0.min(start), prefix.1.max(start));
    }
    best.map(|(_, _, index)| index)
}

fn rotate_winding(
    curve: &[SurfacePoint],
    axes: WindingAxes,
    direction: f64,
    preferred: Option<f64>,
) -> Option<Vec<SurfacePoint>> {
    let start = single_cut(curve, axes, direction, preferred)?;
    let shift = direction * axes.period;
    let native = &curve[..curve.len() - 1];
    let mut result = native[start..].to_vec();
    result.extend(native[..start].iter().map(|&point| {
        let mut translated = point;
        translated[axes.periodic] += shift;
        translated
    }));
    let mut last = *result.first()?;
    last[axes.periodic] += shift;
    result.push(last);
    Some(result)
}

/// Lift one full turn without replacing any authored 3-D boundary sample.
/// Contractible loops and wires with an authored pole remain on the usual
/// path. A single cut must fit the lifted wire without crossing it.
pub(super) fn lift_periodic_winding(
    curve: &[SurfacePoint],
    surface: &impl PreMeshableSurface,
) -> Option<Vec<SurfacePoint>> {
    let first = *curve.first()?;
    if curve.len() < 4 || first.point.distance(curve.last()?.point) > KERNEL_EPSILON {
        return None;
    }
    let periods = [surface.period_u(), surface.period_v()];
    if periods.iter().all(Option::is_none)
        || periods
            .iter()
            .flatten()
            .any(|period| !period.is_finite() || *period <= 0.0)
    {
        return None;
    }
    let mut lifted = vec![first];
    for &source in &curve[1..] {
        let previous = lifted.last()?;
        let mut point = source;
        for (axis, period) in periods.into_iter().enumerate() {
            if let Some(period) = period {
                point[axis] = periodic_min_difference(point[axis], previous[axis], period);
            }
        }
        lifted.push(point);
    }
    // A one-axis homology class has exactly one full-turn endpoint
    // displacement and zero net displacement in the other coordinate.
    let (axes, direction) = WindingAxes::for_curve(surface, &lifted)?;
    if axes.has_authored_pole(surface, &lifted) {
        return None;
    }
    rotate_winding(&lifted, axes, direction, None)
}

pub(super) struct WindingClosure {
    pub(super) wire: Vec<SurfacePoint>,
    pub(super) identifications: Vec<(Point2, Point2)>,
}

/// Close a winding wire through its oriented singular side. Both sides
/// of the artificial meridian use the very same sampled curve, not two
/// independent parameter divisions. Their position equivalence is explicit.
pub(super) fn close_singular_winding(
    curve: &[SurfacePoint],
    surface: &impl PreMeshableSurface,
    tolerance: f64,
    point_cache: &mut HashMap<UvKey, Point3>,
) -> Option<WindingClosure> {
    let (axes, direction) = WindingAxes::for_curve(surface, curve)?;
    let singular = axes.singular_side(surface, curve, direction)?;
    let (front, back) = (*curve.first()?, *curve.last()?);
    let mut pole = back.uv;
    pole[1 - axes.periodic] = singular;
    let pole = SurfacePoint::from((pole, surface.evaluate(pole.x, pole.y)));
    let mut seam = polyline_on_surface(surface, back, pole, tolerance, point_cache);
    if seam.len() < 2 {
        return None;
    }
    seam[0] = back;
    *seam.last_mut()? = pole;
    let shift = direction * axes.period;
    let mut opposite = seam
        .iter()
        .map(|&point| {
            let mut translated = point;
            translated[axes.periodic] -= shift;
            translated
        })
        .collect::<Vec<_>>();
    opposite[0] = front;
    let identifications = seam
        .iter()
        .zip(&opposite)
        .map(|(a, b)| (a.uv, b.uv))
        .collect();
    let mut wire = curve.to_vec();
    wire.extend(seam.into_iter().skip(1));
    let count = opposite.len() - 1;
    wire.extend(opposite.into_iter().rev().take(count));
    let index = BoundaryIndex::new(std::slice::from_ref(&wire))?;
    if index.crosses(&wire) {
        return None;
    }
    Some(WindingClosure {
        wire,
        identifications,
    })
}

/// The oriented UV area of a winding band changes by exactly one chart
/// fundamental area when its second contour is translated transversely by
/// a period. Select the unique lift with area in (0, fundamental area);
/// choosing the nearest ring instead could select the complementary band.
fn align_transverse_period(
    first: &[SurfacePoint],
    second: &mut [SurfacePoint],
    axes: WindingAxes,
    direction: f64,
) -> Option<()> {
    let Some(period) = axes.transverse_period else {
        return Some(());
    };
    let origin = first.first()?.uv;
    let points = first
        .iter()
        .chain(second.iter())
        .map(|point| point.uv - origin);
    let area = 0.5
        * points
            .clone()
            .zip(points.cycle().skip(1))
            .map(|(a, b)| a.x.mul_add(b.y, -a.y * b.x))
            .sum::<f64>();
    let fundamental = axes.period * period;
    if !area.is_finite() || !fundamental.is_finite() || fundamental <= 0.0 {
        return None;
    }
    let reduced = area.rem_euclid(fundamental);
    if reduced <= 0.0 || reduced >= fundamental {
        return None;
    }
    let transverse_direction = if axes.periodic == 0 {
        direction
    } else {
        -direction
    };
    let shift = ((reduced - area) / fundamental).round() * period * transverse_direction;
    for point in second {
        point[1 - axes.periodic] += shift;
    }
    Some(())
}

/// Join two oppositely winding contours by a single periodic connector.
/// The seam is sampled once; its translated copy has identical 3-D
/// positions. In particular neither native wire is resampled at the cut.
pub(super) fn close_winding_pair(
    first: &[SurfacePoint],
    second: &[SurfacePoint],
    surface: &impl PreMeshableSurface,
    tolerance: f64,
    point_cache: &mut HashMap<UvKey, Point3>,
) -> Option<WindingClosure> {
    let (axes, direction) = WindingAxes::for_curve(surface, first)?;
    if axes.direction(second)?.is_sign_positive() == direction.is_sign_positive() {
        return None;
    }
    let shift = direction * axes.period;
    let (front, back) = (*first.first()?, *first.last()?);
    let second = rotate_winding(second, axes, -direction, Some(back[axes.periodic]))?;
    let offset = periodic_min_difference(
        second.first()?[axes.periodic],
        back[axes.periodic],
        axes.period,
    ) - second.first()?[axes.periodic];
    let mut second = second
        .iter()
        .map(|&point| {
            let mut translated = point;
            translated[axes.periodic] += offset;
            translated
        })
        .collect::<Vec<_>>();
    align_transverse_period(first, &mut second, axes, direction)?;
    let (next, end) = (*second.first()?, *second.last()?);
    let mut seam = polyline_on_surface(surface, back, next, tolerance, point_cache);
    if seam.len() < 2 {
        return None;
    }
    seam[0] = back;
    *seam.last_mut()? = next;
    let mut opposite = seam
        .iter()
        .map(|&point| {
            let mut translated = point;
            translated[axes.periodic] -= shift;
            translated
        })
        .collect::<Vec<_>>();
    opposite[0] = front;
    *opposite.last_mut()? = end;
    let identifications = seam
        .iter()
        .zip(&opposite)
        .map(|(a, b)| (a.uv, b.uv))
        .collect();
    opposite.reverse();
    let wire = connect_edges([first.to_vec(), seam, second, opposite]);
    let index = BoundaryIndex::new(std::slice::from_ref(&wire))?;
    if index.crosses(&wire) {
        return None;
    }
    Some(WindingClosure {
        wire,
        identifications,
    })
}
