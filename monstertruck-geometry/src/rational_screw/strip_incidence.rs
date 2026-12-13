//! Complete finite curve-to-ruled-strip incidence witness.
//!
//! The proposed curve and the two reconstructed screw rails are partitioned
//! at every exact knot. On each interval, an independently chosen positive
//! rational segment fraction defines a witness on the finite strip. Interval
//! Bernstein products compare that entire quartic witness to the stored curve;
//! samples only propose coefficients and do not establish the bound.

use super::RationalScrewStrip;
use crate::{
    analytic_bezier_partition::{
        IntervalControl, active_knot_partition, interval_bezier_spans_on_partition,
        product_weights, rational_control_difference,
    },
    prelude::*,
};
use monstertruck_core::interval::Interval;

fn controls(curve: &NurbsCurve<Vector4>) -> Vec<IntervalControl> {
    curve
        .control_points()
        .iter()
        .map(|p| [p.x, p.y, p.z, p.w].map(Interval::point))
        .collect()
}

fn stations(curve: &NurbsCurve<Vector4>) -> Option<Vec<f64>> {
    active_knot_partition(curve.knot_vector().as_ref(), curve.control_points().len())
}

fn merge_stations(mut a: Vec<f64>, b: &[f64]) -> Vec<f64> {
    a.extend_from_slice(b);
    a.sort_by(f64::total_cmp);
    a.dedup_by(|a, b| crate::analytic_bezier_partition::same_algebraic_knot(*a, *b));
    a
}

fn project(p: Vector4) -> Option<Point3> {
    (p.w > 0.0 && p.w.is_finite()).then(|| Point3::new(p.x / p.w, p.y / p.w, p.z / p.w))
}

fn midpoint_pole(controls: &[IntervalControl]) -> Option<Point3> {
    let mut work = controls
        .iter()
        .map(|p| Vector4::from(p.map(Interval::mid)))
        .collect::<Vec<_>>();
    for count in (1..work.len()).rev() {
        for i in 0..count {
            work[i] = (work[i] + work[i + 1]) * 0.5;
        }
    }
    project(*work.first()?)
}

fn fraction(start: Point3, end: Point3, point: Point3) -> Option<f64> {
    let direction = end - start;
    let length2 = direction.magnitude2();
    if !(length2.is_finite() && length2 > 0.0) {
        return None;
    }
    let fraction = (point - start).dot(direction) / length2;
    fraction.is_finite().then(|| fraction.clamp(0.0, 1.0))
}

fn fractions(
    a: &[IntervalControl],
    b: &[IntervalControl],
    candidate: &[IntervalControl],
) -> Option<[f64; 3]> {
    let start = fraction(
        project(Vector4::from(a.first()?.map(Interval::mid)))?,
        project(Vector4::from(b.first()?.map(Interval::mid)))?,
        project(Vector4::from(candidate.first()?.map(Interval::mid)))?,
    )?;
    let end = fraction(
        project(Vector4::from(a.last()?.map(Interval::mid)))?,
        project(Vector4::from(b.last()?.map(Interval::mid)))?,
        project(Vector4::from(candidate.last()?.map(Interval::mid)))?,
    )?;
    let mid = fraction(
        midpoint_pole(a)?,
        midpoint_pole(b)?,
        midpoint_pole(candidate)?,
    )?;
    let [w0, w1, w2] = [a[0][3].mid(), a[1][3].mid(), a[2][3].mid()];
    let f1 = w2.mul_add(-end, mid.mul_add(2.0_f64.mul_add(w1, w0) + w2, -w0 * start)) / (2.0 * w1);
    f1.is_finite().then_some([start, f1.clamp(0.0, 1.0), end])
}

fn witness(
    a: &[IntervalControl],
    b: &[IntervalControl],
    candidate: &[IntervalControl],
) -> Option<f64> {
    if a.len() != 3 || b.len() != 3 || candidate.len() != 5 {
        return None;
    }
    let fraction = fractions(a, b, candidate)?;
    let weights = product_weights(2, 2)?;
    let mut result = vec![[Interval::point(0.0); 4]; 5];
    for (i, (left, right)) in a.iter().zip(b).enumerate() {
        for (j, &f) in fraction.iter().enumerate() {
            let w = a[j][3];
            // W(t) is exactly the same for both rails, since the motion's
            // weights depend only on angular index. f_j in [0,1] makes the
            // witness's scalar section fraction a positive weighted average.
            let s = w.scale(f);
            let rest = w.mul_outward(Interval::point(1.0).sub_outward(Interval::point(f)));
            for k in 0..3 {
                let term = left[k]
                    .mul_outward(rest)
                    .add_outward(right[k].mul_outward(s))
                    .mul_outward(weights[i][j]);
                result[i + j][k] = result[i + j][k].add_outward(term);
            }
            result[i + j][3] =
                result[i + j][3].add_outward(left[3].mul_outward(w).mul_outward(weights[i][j]));
        }
    }
    rational_control_difference(&result, candidate)
}

/// Bound a stored quartic screw intersection against the complete recovered strip.
///
/// The curve follows the normalized motion parameter, over any finite subrange.
/// The witness is on the finite segment between the two rails, not their infinite
/// supporting line. The returned bound covers construction arithmetic as well
/// as the source strip's independently certified control-net deviation.
#[must_use = "a whole-span strip incidence bound is required for edge repair"]
pub fn bound_screw_strip_curve_incidence(
    strip: RationalScrewStrip,
    curve: &NurbsCurve<Vector4>,
    range: [f64; 2],
) -> Option<f64> {
    if curve.degree() != 4
        || !strip.max_deviation_mm.is_finite()
        || strip.max_deviation_mm < 0.0
        || !strip
            .section_weights
            .iter()
            .all(|w| w.is_finite() && *w > 0.0)
    {
        return None;
    }
    let motion = strip.motion;
    let rows = [
        motion.curve(strip.section[0])?,
        motion.curve(strip.section[1])?,
    ];
    let curve_stations = stations(curve)?;
    let [lo, hi] = [*curve_stations.first()?, *curve_stations.last()?];
    if lo < 0.0 || hi > 1.0 || !(lo <= range[0] && range[0] < range[1] && range[1] <= hi) {
        return None;
    }
    let all = merge_stations(merge_stations(stations(&rows[0])?, &curve_stations), &range);
    let selected = all
        .iter()
        .copied()
        .filter(|t| lo <= *t && *t <= hi)
        .collect::<Vec<_>>();
    let target = interval_bezier_spans_on_partition(
        &controls(curve),
        curve.knot_vector().as_ref(),
        &selected,
    )?
    .into_iter()
    .filter(|span| span.parameter[0] >= range[0] && span.parameter[1] <= range[1])
    .collect::<Vec<_>>();
    let row_spans = |row: &NurbsCurve<Vector4>, start: Point3| -> Option<Vec<_>> {
        // Enclose exact homogeneous products of the recovered Euclidean
        // poles and relative weights, rather than treating rounded products
        // as the expected original chart.
        let count = motion.spans().checked_mul(2)?.checked_add(1)?;
        let exact = (0..count)
            .map(|i| {
                let (p, w) = motion.control(start, i)?;
                let w = Interval::point(w);
                Some([
                    Interval::point(p.x).mul_outward(w),
                    Interval::point(p.y).mul_outward(w),
                    Interval::point(p.z).mul_outward(w),
                    w,
                ])
            })
            .collect::<Option<Vec<_>>>()?;
        Some(
            interval_bezier_spans_on_partition(&exact, row.knot_vector().as_ref(), &all)?
                .into_iter()
                .filter(|span| span.parameter[0] >= range[0] && span.parameter[1] <= range[1])
                .collect(),
        )
    };
    let a = row_spans(&rows[0], strip.section[0])?;
    let b = row_spans(&rows[1], strip.section[1])?;
    if a.len() != target.len() || b.len() != target.len() {
        return None;
    }
    let bound = a
        .iter()
        .zip(&b)
        .zip(&target)
        .try_fold(0.0_f64, |max, ((a, b), c)| {
            Some(max.max(witness(&a.values, &b.values, &c.values)?))
        })?;
    Some((bound + strip.max_deviation_mm).next_up())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rational_screw::{
        RationalScrewMotion, ScrewMeridianCarrier, intersect_screw_meridian_carrier,
    };
    #[test]
    fn finite_strip_witness_measures_complete_intersection_and_displacement() {
        let origin = Point3::new(1.0, 2.0, -3.0);
        let axis = Vector3::unit_z();
        let radial = Vector3::unit_x();
        let motion =
            RationalScrewMotion::new(origin, axis, 3.0 * std::f64::consts::TAU, 2.0, 24).unwrap();
        let section = [[2.0, 0.0], [3.0, 0.5]];
        let strip = RationalScrewStrip {
            motion,
            section: section.map(|[r, z]| origin + axis * z + radial * r),
            section_weights: [1.0, 1.0],
            sweep_along_u: false,
            max_deviation_mm: 0.0,
        };
        let intersection = intersect_screw_meridian_carrier(
            motion,
            radial,
            section,
            ScrewMeridianCarrier {
                start: [2.0, 0.0],
                end: [3.0, 2.5],
            },
        )
        .unwrap();
        let bound = bound_screw_strip_curve_incidence(
            strip,
            &intersection.curve,
            intersection.motion_range,
        )
        .unwrap();
        assert!(bound < 1e-10, "exact intersection strip error {bound}");
        let mut shifted = intersection.curve.clone();
        shifted.transform_by(Matrix4::from_translation(Vector3::unit_z() * 0.1));
        assert!(
            bound_screw_strip_curve_incidence(strip, &shifted, intersection.motion_range).unwrap()
                > 0.01
        );
    }
}
