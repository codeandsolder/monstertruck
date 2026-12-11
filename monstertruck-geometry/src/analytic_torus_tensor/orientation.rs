//! Certify the sign of the actual rational tensor's oriented normal on
//! every positive knot rectangle. Positional closeness alone cannot rule
//! out an arbitrarily narrow fold.
use super::ToroidalTensorChart;
use crate::{
    IntervalBezierSpan, IntervalControl, RationalControlBounds,
    analytic_bezier_partition::{interval_bezier_spans, same_algebraic_knot},
    prelude::*,
};
use monstertruck_core::interval::Interval;

// Budgets bound proof work, not the geometry admitted by a successful proof.
const MAX_PATCHES: usize = 1 << 20;
const MAX_DEPTH: usize = 24;
const MAX_CONTROL_COEFFICIENTS: usize = 1 << 20;
type Net = Vec<Vec<IntervalControl>>;

// A full-multiplicity interior knot may still be continuous: concatenated
// Bézier representations (including degree elevation) duplicate the seam
// controls. Check the actual homogeneous boundary curves, rather than
// excluding that representation solely from the knot multiplicity.
fn clamped_continuous(
    knots: &[f64],
    degree: usize,
    seam_equal: impl Fn(usize, usize) -> bool,
) -> bool {
    let Some((&first, &last)) = knots.first().zip(knots.last()) else {
        return false;
    };
    if knots.len() <= 2 * degree + 1
        || first >= last
        || !knots[..=degree]
            .iter()
            .all(|&x| same_algebraic_knot(x, first))
        || !knots[knots.len() - degree - 1..]
            .iter()
            .all(|&x| same_algebraic_knot(x, last))
    {
        return false;
    }
    let count = knots.len() - degree - 1;
    if knots[degree + 1] <= first || knots[count - 1] >= last {
        return false;
    }
    let mut start = degree + 1;
    while start < count {
        let mut end = start + 1;
        while end < count && same_algebraic_knot(knots[start], knots[end]) {
            end += 1;
        }
        let multiplicity = end - start;
        if multiplicity > degree + 1
            || (multiplicity == degree + 1 && !seam_equal(start - 1, start))
        {
            return false;
        }
        start = end;
    }
    true
}

// Finite binary64 products have at most 106 significand bits. Compare
// their exact dyadic values without rounding, overflow or underflow.
// A single common weight ratio is sufficient for equality of rational
// boundary curves in the same knot basis, including independently scaled
// Bézier patches at a fully repeated knot.
fn dyadic_product(a: f64, b: f64) -> Option<(u128, i32, i16)> {
    if !a.is_finite() || !b.is_finite() {
        return None;
    }
    let (a_mantissa, a_exp, a_sign) = num_traits::Float::integer_decode(a);
    let (b_mantissa, b_exp, b_sign) = num_traits::Float::integer_decode(b);
    let product = u128::from(a_mantissa) * u128::from(b_mantissa);
    if product == 0 {
        return Some((0, 0, 0));
    }
    let zeros = product.trailing_zeros();
    let exponent = i32::from(a_exp) + i32::from(b_exp) + i32::try_from(zeros).ok()?;
    Some((
        product >> zeros,
        exponent,
        i16::from(a_sign) * i16::from(b_sign),
    ))
}

fn same_boundary<'a>(mut pairs: impl Iterator<Item = (&'a Vector4, &'a Vector4)>) -> bool {
    let Some((first, second)) = pairs.next() else {
        return false;
    };
    let weights = (first.w, second.w);
    if weights.0 <= 0.0 || weights.1 <= 0.0 || !weights.0.is_finite() || !weights.1.is_finite() {
        return false;
    }
    std::iter::once((first, second))
        .chain(pairs)
        .all(|(left, right)| {
            left.w > 0.0
                && right.w > 0.0
                && (0..4).all(|i| {
                    let product = dyadic_product(left[i], weights.1);
                    product.is_some() && product == dyadic_product(right[i], weights.0)
                })
        })
}

fn local_controls(net: &BsplineSurface<Vector4>, chart: ToroidalTensorChart) -> Option<Net> {
    let scale = net
        .control_points()
        .iter()
        .flatten()
        .map(|p| p.w)
        .reduce(f64::max)?;
    if !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    let basis = [chart.radial, chart.axis.cross(&chart.radial), chart.axis];
    let local = |p: &Vector4| -> Option<IntervalControl> {
        let weight = Interval::point(p.w).checked_div(Interval::point(scale))?;
        let xyz = [p.x, p.y, p.z];
        let offset: [Interval; 3] = std::array::from_fn(|i| {
            Interval::point(xyz[i]).sub_outward(Interval::point(p.w).scale(chart.center[i]))
        });
        let coordinate = |i: usize| {
            (0..3)
                .map(|j| offset[j].scale(basis[i][j]))
                .fold(Interval::point(0.0), Interval::add_outward)
                .checked_div(Interval::point(scale))
        };
        Some([coordinate(0)?, coordinate(1)?, coordinate(2)?, weight])
    };
    net.control_points()
        .iter()
        .map(|row| row.iter().map(local).collect())
        .collect()
}

// Extract the tensor product of the same one-dimensional interval blossom
// used by the rational rim proof. Neither axis is sampled or knot-snapped.
fn spans_along_rows(net: &[Vec<IntervalControl>], knots: &[f64]) -> Option<Vec<Net>> {
    let mut spans = Vec::<Net>::new();
    let mut coefficients = 0_usize;
    for row in net {
        let extracted = interval_bezier_spans(row, knots)?;
        if spans.is_empty() {
            spans.resize_with(extracted.len(), Vec::new);
        }
        if spans.len() != extracted.len() {
            return None;
        }
        for (span, piece) in spans.iter_mut().zip(extracted) {
            coefficients = coefficients.checked_add(piece.values.len())?;
            if coefficients > MAX_CONTROL_COEFFICIENTS {
                return None;
            }
            span.push(piece.values);
        }
    }
    Some(spans)
}

fn transpose(net: &[Vec<IntervalControl>]) -> Option<Net> {
    let count = net.first()?.len();
    if net.iter().any(|row| row.len() != count) {
        return None;
    }
    Some(
        (0..count)
            .map(|i| net.iter().map(|row| row[i]).collect())
            .collect(),
    )
}

fn split_rows(net: &[Vec<IntervalControl>]) -> Option<[Net; 2]> {
    let mut first = Vec::with_capacity(net.len());
    let mut last = Vec::with_capacity(net.len());
    for row in net {
        let [a, b] = IntervalBezierSpan {
            values: row.clone(),
            parameter: [0.0, 1.0],
        }
        .split()?;
        first.push(a.values);
        last.push(b.values);
    }
    Some([first, last])
}

fn split(net: &[Vec<IntervalControl>], along_u: bool) -> Option<[Net; 2]> {
    if !along_u {
        return split_rows(net);
    }
    let [a, b] = split_rows(&transpose(net)?)?;
    Some([transpose(&a)?, transpose(&b)?])
}

fn oriented_normal(net: &[Vec<IntervalControl>], major: f64) -> Option<Interval> {
    let bounds = RationalControlBounds::from_controls(net.iter().flatten())?;
    let [x, y, z] = bounds.position;
    let rho = x.square().add_outward(y.square()).sqrt()?;
    if rho.lo <= 0.0 {
        return None;
    }
    let du = bounds.derivative(
        net.windows(2).flat_map(|rows| rows[0].iter().zip(&rows[1])),
        net.len() - 1,
    )?;
    let dv = bounds.derivative(
        net.iter()
            .flat_map(|row| row.windows(2).map(|p| (&p[0], &p[1]))),
        net.first()?.len() - 1,
    )?;
    // Outward torus normal field multiplied by the positive cylindrical
    // radius. Its dot with du × dv has the sign of the chart Jacobian.
    let radial = rho.sub_outward(Interval::point(major));
    let normal = [
        x.mul_outward(radial),
        y.mul_outward(radial),
        z.mul_outward(rho),
    ];
    let determinant = (0..3)
        .map(|i| {
            let second_axis = (i + 1) % 3;
            let third_axis = (i + 2) % 3;
            normal[i].mul_outward(
                du[second_axis]
                    .mul_outward(dv[third_axis])
                    .sub_outward(du[third_axis].mul_outward(dv[second_axis])),
            )
        })
        .fold(Interval::point(0.0), Interval::add_outward);
    determinant.finite().then_some(determinant)
}

fn certify_patch(
    net: &[Vec<IntervalControl>],
    chart: ToroidalTensorChart,
    depth: usize,
    remaining: &mut usize,
) -> Option<()> {
    *remaining = remaining.checked_sub(1)?;
    if let Some(sign) = oriented_normal(net, chart.major_radius)
        && sign.directed()
    {
        return ((sign.lo > 0.0) == chart.outward).then_some(());
    }
    if depth == MAX_DEPTH {
        return None;
    }
    let [first, last] = split(net, depth.is_multiple_of(2))?;
    certify_patch(&first, chart, depth + 1, remaining)?;
    certify_patch(&last, chart, depth + 1, remaining)
}

pub(super) fn certify_orientation(
    net: &BsplineSurface<Vector4>,
    chart: ToroidalTensorChart,
) -> Option<()> {
    let u = net.knot_vector_u().as_ref();
    let v = net.knot_vector_v().as_ref();
    let controls = net.control_points();
    if !clamped_continuous(u, net.udegree(), |left, right| {
        controls
            .get(left)
            .zip(controls.get(right))
            .is_some_and(|(a, b)| a.len() == b.len() && same_boundary(a.iter().zip(b)))
    }) || !clamped_continuous(v, net.vdegree(), |left, right| {
        controls
            .iter()
            .all(|row| row.get(left).zip(row.get(right)).is_some())
            && same_boundary(
                controls
                    .iter()
                    .filter_map(|row| row.get(left).zip(row.get(right))),
            )
    }) {
        return None;
    }
    let local = local_controls(net, chart)?;
    let mut remaining = MAX_PATCHES;
    for u_span in spans_along_rows(&transpose(&local)?, u)? {
        for patch in spans_along_rows(&transpose(&u_span)?, v)? {
            certify_patch(&patch, chart, 0, &mut remaining)?;
        }
    }
    Some(())
}
