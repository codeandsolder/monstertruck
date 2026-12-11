//! Complete rational curve correspondence under a proposed affine mapping.
//! Unlike control point/weight equality, the cross-product residual also
//! covers distinct rational representations of the very same curve.

use super::restriction::{projected, restrict_span};
use crate::math3::{add, mul, norm, sub};
use monstertruck_geometry::{ProofBezierSpan, prelude::Vector4};
use num_traits::ToPrimitive;

struct Span {
    start: f64,
    end: f64,
    poles: Vec<Vector4>,
}

#[expect(
    clippy::float_cmp,
    reason = "Exact normalized knot partition coverage is required; approximate equality would erase spans."
)]
fn normalized(spans: Vec<ProofBezierSpan>, range: [f64; 2], forward: bool) -> Option<Vec<Span>> {
    let [lo, hi] = range;
    if lo >= hi || lo < spans.first()?.start || hi > spans.last()?.end {
        return None;
    }
    let mut result = Vec::new();
    for span in spans {
        let start = span.start.max(lo);
        let end = span.end.min(hi);
        if start >= end {
            continue;
        }
        let width = span.end - span.start;
        let poles = span
            .controls
            .into_iter()
            .map(Vector4::from)
            .collect::<Vec<_>>();
        let poles = restrict_span(
            &poles,
            (start - span.start) / width,
            (end - span.start) / width,
        );
        let a = (start - lo) / (hi - lo);
        let b = (end - lo) / (hi - lo);
        result.push(Span {
            start: a,
            end: b,
            poles,
        });
    }
    if !forward {
        result.reverse();
        for span in &mut result {
            (span.start, span.end) = (1.0 - span.end, 1.0 - span.start);
            span.poles.reverse();
        }
    }
    if result.first()?.start != 0.0
        || result.last()?.end != 1.0
        || result.iter().any(|s| s.start >= s.end)
        || result.windows(2).any(|p| p[0].end != p[1].start)
    {
        return None;
    }
    Some(result)
}

fn binomials(degree: usize) -> Option<Vec<f64>> {
    // The extractor already limits the input degree. Keep the product
    // coefficients comfortably within the representable range as well.
    if degree > 64 {
        return None;
    }
    let mut result = vec![1.0];
    for i in 1..=degree {
        result.push(result[i - 1] * (degree + 1 - i).to_f64()? / i.to_f64()?);
    }
    Some(result)
}

/// For Bernstein curves P=A/a and Q=B/b, the rational curve
/// (A*b-B*a)/(a*b) has positive product weights. Its dehomogenized
/// coefficients are weighted averages of the Cartesian pole differences
/// with i+j=k, so their convex hull bounds the entire residual.
/// Common degree, common weights and identical knots are not required.
fn residual(a: &[Vector4], b: &[Vector4], error: f64) -> Option<f64> {
    let ca = binomials(a.len().checked_sub(1)?)?;
    let cb = binomials(b.len().checked_sub(1)?)?;
    let scales = [a, b].map(|p| p.iter().map(|p| p.w).fold(0.0_f64, f64::max));
    let prepare = |p: &[Vector4], c: &[f64], scale: f64| -> Option<Vec<([f64; 3], f64)>> {
        p.iter()
            .zip(c)
            .map(|(&pole, &coefficient)| {
                let position = projected(pole);
                let weight = coefficient * (pole.w / scale);
                (weight.is_finite() && weight > 0.0 && position.iter().all(|v| v.is_finite()))
                    .then_some((position, weight))
            })
            .collect()
    };
    let aa = prepare(a, &ca, scales[0])?;
    let bb = prepare(b, &cb, scales[1])?;
    let mut sums = vec![([0.0; 3], 0.0); a.len() + b.len() - 1];
    let mut coordinate_scale = 1.0_f64;
    for (i, &(p, w)) in aa.iter().enumerate() {
        for (j, &(q, v)) in bb.iter().enumerate() {
            let weight = w * v;
            if !weight.is_normal() {
                return None;
            }
            let (numerator, denominator) = &mut sums[i + j];
            *numerator = add(*numerator, mul(sub(p, q), weight));
            *denominator += weight;
            coordinate_scale = coordinate_scale.max(norm(p)).max(norm(q));
        }
    }
    let mut fit = 0.0_f64;
    for (p, w) in sums {
        if w <= 0.0 || !w.is_finite() {
            return None;
        }
        let value = norm(mul(p, 1.0 / w));
        if !value.is_finite() {
            return None;
        }
        fit = fit.max(value);
    }
    // Positive denominator accumulation is well conditioned. Charge the
    // pole dehomogenization, coefficient products, sums and restrictions.
    let arithmetic =
        4096.0 * f64::EPSILON * coordinate_scale * (a.len() + b.len()).to_f64()?.powi(2);
    let result = fit + arithmetic + error;
    result.is_finite().then_some(result)
}

fn continuous(spans: &[Span], error: f64) -> bool {
    spans.windows(2).all(|p| {
        let Some(a) = p[0].poles.last() else {
            return false;
        };
        let Some(b) = p[1].poles.first() else {
            return false;
        };
        norm(sub(projected(*a), projected(*b))) <= error
    })
}

/// Cover both entire finite parameter domains with a single continuous
/// increasing piecewise-affine correspondence. The union of normalized
/// original knot partitions determines the local maps. All positive spans
/// are included, even if an endpoint is only a few ulps from a knot.
pub(super) fn certify(
    parent: Vec<ProofBezierSpan>,
    range: [f64; 2],
    child: Vec<ProofBezierSpan>,
    forward: bool,
    input_error: f64,
    tolerance: f64,
) -> Option<f64> {
    let child_range = [child.first()?.start, child.last()?.end];
    certify_ranges(
        (parent, range, true),
        (child, child_range, forward),
        input_error,
        tolerance,
    )
}

/// The same complete correspondence for two finite restrictions.
#[expect(
    clippy::float_cmp,
    reason = "The next knot is selected from the exact endpoints, and each original positive span must be visited."
)]
pub(super) fn certify_ranges(
    parent: (Vec<ProofBezierSpan>, [f64; 2], bool),
    child: (Vec<ProofBezierSpan>, [f64; 2], bool),
    input_error: f64,
    tolerance: f64,
) -> Option<f64> {
    let parent_spans = normalized(parent.0, parent.1, parent.2)?;
    let child_spans = normalized(child.0, child.1, child.2)?;
    if !continuous(&parent_spans, input_error) || !continuous(&child_spans, input_error) {
        return None;
    }
    let (mut parent_index, mut child_index) = (0, 0);
    let mut cursor = 0.0_f64;
    let mut maximum = 0.0_f64;
    while parent_index < parent_spans.len() && child_index < child_spans.len() {
        let (p, q) = (&parent_spans[parent_index], &child_spans[child_index]);
        let next = p.end.min(q.end);
        if next <= cursor {
            return None;
        }
        let restrict = |s: &Span| {
            let width = s.end - s.start;
            restrict_span(
                &s.poles,
                (cursor - s.start) / width,
                (next - s.start) / width,
            )
        };
        let fit = residual(&restrict(p), &restrict(q), input_error)?;
        if fit > tolerance {
            return None;
        }
        maximum = maximum.max(fit);
        cursor = next;
        if p.end == next {
            parent_index += 1;
        }
        if q.end == next {
            child_index += 1;
        }
    }
    (parent_index == parent_spans.len() && child_index == child_spans.len() && cursor == 1.0)
        .then_some(maximum)
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_geometry::{
        prelude::{Point3, Vector3},
        proof_bezier_spans,
        rational_screw::{
            RationalScrewMotion, ScrewMeridianCarrier, intersect_screw_meridian_carrier,
        },
    };

    #[test]
    fn rational_product_curve_and_quadratic_rail_match_with_distinct_partitions()
    -> anyhow::Result<()> {
        let motion = RationalScrewMotion::new(
            Point3::new(0.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            std::f64::consts::TAU * 2.0,
            2.0,
            16,
        )
        .ok_or_else(|| anyhow::anyhow!("screw"))?;
        let rail = motion
            .curve(Point3::new(3.0, 0.0, 0.0))
            .ok_or_else(|| anyhow::anyhow!("rail"))?;
        let intersection = intersect_screw_meridian_carrier(
            motion,
            Vector3::new(1.0, 0.0, 0.0),
            [[2.0, 0.0], [3.0, 0.0]],
            ScrewMeridianCarrier {
                start: [3.0, 0.0],
                end: [3.0, 2.0],
            },
        )
        .ok_or_else(|| anyhow::anyhow!("cylinder intersection"))?;
        let extract = |curve: &monstertruck_geometry::prelude::NurbsCurve<Vector4>| {
            proof_bezier_spans(curve.non_rationalized()).ok_or_else(|| anyhow::anyhow!("spans"))
        };
        let bound = certify(
            extract(&intersection.curve)?,
            [0.0, 1.0],
            extract(&rail)?,
            true,
            1e-10,
            1e-6,
        );
        assert!(bound.is_some_and(|b| b < 1e-6));
        let bound = certify(
            extract(&intersection.curve)?,
            [1e-9, 1.0 - 2e-9],
            extract(&rail)?,
            true,
            1e-10,
            1e-6,
        );
        assert!(bound.is_some_and(|b| b < 1e-6));
        let mut deformed = extract(&rail)?;
        deformed[5].controls[1][2] += 0.1;
        assert!(
            certify(
                extract(&intersection.curve)?,
                [0.0, 1.0],
                deformed,
                true,
                1e-10,
                1e-6
            )
            .is_none()
        );
        Ok(())
    }
}
