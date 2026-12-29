//! Proof-specific rational B-spline knot-span extraction.
//!
//! Algebraic geometry certificates visit EVERY positive input knot interval,
//! even one narrower than the kernel modeling tolerance.
//! Bernstein coefficients are obtained by the symmetric B-spline blossom,
//! without tolerant knot grouping, snapping, or a generic Cut operation.

use crate::prelude::{BsplineCurve, Vector4};

const MAX_PROOF_DEGREE: usize = 64;
const MAX_PROOF_SPANS: usize = 8192;
const MAX_BLOSSOM_STEPS: usize = 32_000_000;

/// Original positive-length knot span and its homogeneous Bernstein controls.
pub struct ProofBezierSpan {
    /// Inclusive start parameter of this positive-length span.
    pub start: f64,
    /// Inclusive end parameter of this positive-length span.
    pub end: f64,
    /// Homogeneous Bernstein control coefficients in parameter order.
    pub controls: Vec<[f64; 4]>,
}

fn finite_homogeneous(point: Vector4) -> bool {
    [point.x, point.y, point.z, point.w]
        .iter()
        .all(|value| value.is_finite())
        && point.w > 0.0
}

/// `total_cmp` is useful for sorting IEEE-754 inputs but treats -0.0
// and +0.0 as different. They are the same mathematical knot value, while
// any two distinct finite nonzero floats must remain different spans.
pub fn same_algebraic_knot(left: f64, right: f64) -> bool {
    left.total_cmp(&right).is_eq() || (left.abs().to_bits() == 0 && right.abs().to_bits() == 0)
}

// A single validated layout and blossom recurrence for ordinary and
// outward-rounded coefficient arithmetic. A surface uses the same recurrence
// successively along both axes, including every positive knot interval.
fn span_layout(knots: &[f64], count: usize) -> Option<(usize, Vec<usize>)> {
    if count < 2 || knots.len() <= count + 1 {
        return None;
    }
    let degree = knots.len().checked_sub(count + 1)?;
    if degree == 0
        || degree >= count
        || degree > MAX_PROOF_DEGREE
        || !knots.iter().all(|knot| knot.is_finite())
        || !knots.windows(2).all(|pair| pair[0] <= pair[1])
        || knots[degree] >= knots[count]
    {
        return None;
    }
    let mut multiplicity = 1_usize;
    for pair in knots.windows(2) {
        if same_algebraic_knot(pair[0], pair[1]) {
            multiplicity += 1;
            if multiplicity > degree + 1 {
                return None;
            }
        } else {
            multiplicity = 1;
        }
    }
    let indices: Vec<_> = (degree..count)
        .filter(|&i| knots[i] < knots[i + 1])
        .collect();
    let steps_per_span = degree
        .checked_mul(degree + 1)?
        .checked_mul(degree + 1)?
        .checked_div(2)?;
    if indices.is_empty()
        || indices.len() > MAX_PROOF_SPANS
        || indices.len().checked_mul(steps_per_span)? > MAX_BLOSSOM_STEPS
        || !same_algebraic_knot(knots[*indices.first()?], knots[degree])
        || !same_algebraic_knot(knots[*indices.last()? + 1], knots[count])
        || indices
            .windows(2)
            .any(|pair| !same_algebraic_knot(knots[pair[0] + 1], knots[pair[1]]))
    {
        return None;
    }
    Some((degree, indices))
}

fn blossom<T: Copy>(
    points: &[T],
    knots: &[f64],
    index: usize,
    degree: usize,
    [start, end]: [f64; 2],
    blend: impl Fn(T, T, f64, f64, f64) -> Option<T>,
) -> Option<Vec<T>> {
    if !(knots[index] <= start && start < end && end <= knots[index + 1]) {
        return None;
    }
    let source = &points[index - degree..=index];
    // A clamped Bézier chain already has the desired coefficients. This also
    // preserves their exact floating representation in interval proofs.
    if (0..degree).all(|i| {
        same_algebraic_knot(knots[index - i], start)
            && same_algebraic_knot(knots[index + 1 + i], end)
    }) {
        return Some(source.to_vec());
    }
    let mut controls = Vec::with_capacity(degree + 1);
    for right_repeats in 0..=degree {
        let mut values = source.to_vec();
        for round in 1..=degree {
            let parameter = if round <= degree - right_repeats {
                start
            } else {
                end
            };
            for local in (round..=degree).rev() {
                let left = knots[index - degree + local];
                let right = knots[index + 1 + local - round];
                values[local] = blend(values[local - 1], values[local], parameter, left, right)?;
            }
        }
        controls.push(values[degree]);
    }
    Some(controls)
}

/// Extract the full active domain into exactly partitioned Bernstein pieces.
///
/// None indicates invalid knot/control layout, impossible multiplicity,
/// arithmetic overflow/underflow, or exceeded explicit proof-work budget.
/// This numerical step requires a separate arithmetic error bound when used
/// to certify geometric tolerances.
#[must_use = "all active spans must be available before a whole-domain proof"]
pub fn proof_bezier_spans(curve: &BsplineCurve<Vector4>) -> Option<Vec<ProofBezierSpan>> {
    proof_bezier_spans_for_controls(curve.control_points(), curve.knot_vector().as_ref())
}

/// The same exact knot-span layout and blossom for caller-transformed
/// homogeneous controls. A linear homogeneous chart can be applied before
/// extraction, without constructing another curve or copying the knots.
#[must_use = "all active spans must be available before a whole-domain proof"]
pub fn proof_bezier_spans_for_controls(
    points: &[Vector4],
    knots: &[f64],
) -> Option<Vec<ProofBezierSpan>> {
    if !points.iter().copied().all(finite_homogeneous) {
        return None;
    }
    let (degree, indices) = span_layout(knots, points.len())?;
    indices
        .into_iter()
        .map(|index| {
            let controls = blossom(
                points,
                knots,
                index,
                degree,
                [knots[index], knots[index + 1]],
                |a, b, parameter, left, right| {
                    let width = right - left;
                    let numerator = parameter - left;
                    if !width.is_finite() || width <= 0.0 || !numerator.is_finite() {
                        return None;
                    }
                    let alpha = numerator / width;
                    if !alpha.is_finite() || !(0.0..=1.0).contains(&alpha) {
                        return None;
                    }
                    let value = a * (1.0 - alpha) + b * alpha;
                    finite_homogeneous(value).then_some(value)
                },
            )?;
            Some(ProofBezierSpan {
                start: knots[index],
                end: knots[index + 1],
                controls: controls.into_iter().map(|v| [v.x, v.y, v.z, v.w]).collect(),
            })
        })
        .collect()
}

use monstertruck_core::interval::Interval;

fn binomials(degree: usize) -> Option<Vec<Interval>> {
    let degree = u32::try_from(degree).ok()?;
    let mut result = vec![Interval::point(1.0)];
    for i in 0..degree {
        let next = result
            .last()?
            .scale(f64::from(degree - i))
            .checked_div(Interval::point(f64::from(i + 1)))?;
        result.push(next);
    }
    Some(result)
}

pub fn product_weights(a: usize, b: usize) -> Option<Vec<Vec<Interval>>> {
    let left = binomials(a)?;
    let right = binomials(b)?;
    let combined = binomials(a.checked_add(b)?)?;
    left.iter()
        .enumerate()
        .map(|(i, x)| {
            right
                .iter()
                .enumerate()
                .map(|(j, y)| {
                    x.mul_outward(*y)
                        .checked_div(combined[i + j])?
                        .intersection(Interval::range(0.0, 1.0))
                })
                .collect()
        })
        .collect()
}

/// Multiply two scalar Bernstein polynomials with the supplied product weights.
pub fn interval_product(
    a: &[Interval],
    b: &[Interval],
    weights: &[Vec<Interval>],
) -> Option<Vec<Interval>> {
    if a.is_empty()
        || b.is_empty()
        || weights.len() != a.len()
        || weights.iter().any(|row| row.len() != b.len())
    {
        return None;
    }
    let mut result = vec![Interval::point(0.0); a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            result[i + j] = result[i + j].add_outward(x.mul_outward(y).mul_outward(weights[i][j]));
        }
    }
    result.iter().all(|v| v.finite()).then_some(result)
}

/// Four outward-rounded homogeneous Cartesian coefficients (X, Y, Z, W).
pub type IntervalControl = [Interval; 4];

/// Bernstein coefficient enclosures on one positive original knot interval.
#[derive(Clone, Debug)]
pub struct IntervalBezierSpan {
    /// Bernstein controls in parameter order.
    pub values: Vec<IntervalControl>,
    /// Original parameter interval.
    pub parameter: [f64; 2],
}

impl IntervalBezierSpan {
    /// Subdivide at the exact local midpoint by outward-rounded de Casteljau.
    #[must_use = "both subspans together enclose the complete original span"]
    pub fn split(&self) -> Option<[Self; 2]> {
        let [first, last] = subdivide_controls(&self.values, |a, b| {
            Some(std::array::from_fn(|k| a[k].add_outward(b[k]).scale(0.5)))
        })?;
        let middle = self.parameter[0].midpoint(self.parameter[1]);
        Some([
            Self {
                values: first,
                parameter: [self.parameter[0], middle],
            },
            Self {
                values: last,
                parameter: [middle, self.parameter[1]],
            },
        ])
    }
}

fn subdivide_controls(
    values: &[IntervalControl],
    blend: impl Fn(IntervalControl, IntervalControl) -> Option<IntervalControl>,
) -> Option<[Vec<IntervalControl>; 2]> {
    let mut work = values.to_vec();
    let mut first = vec![*work.first()?];
    let mut last = vec![*work.last()?];
    for count in (1..work.len()).rev() {
        for i in 0..count {
            work[i] = blend(work[i], work[i + 1])?;
        }
        first.push(work[0]);
        last.push(work[count - 1]);
    }
    last.reverse();
    Some([first, last])
}

fn subdivide_at(
    values: &[IntervalControl],
    [left, right]: [f64; 2],
    cut: f64,
) -> Option<[Vec<IntervalControl>; 2]> {
    if same_algebraic_knot(cut, left) {
        return Some([vec![*values.first()?; values.len()], values.to_vec()]);
    }
    if same_algebraic_knot(cut, right) {
        return Some([values.to_vec(), vec![*values.last()?; values.len()]]);
    }
    let alpha = interval_alpha(cut, left, right)?;
    subdivide_controls(values, |a, b| Some(interval_affine_blend(a, b, alpha)))
}

/// Restrict an already enclosed Bernstein span to an exact input subinterval.
/// A zero-width subinterval is its constant one-sided boundary value.
pub fn restrict_controls(
    values: &[IntervalControl],
    source: [f64; 2],
    target: [f64; 2],
) -> Option<Vec<IntervalControl>> {
    if !([source[0], source[1], target[0], target[1]]
        .into_iter()
        .all(f64::is_finite)
        && source[0] <= target[0]
        && target[0] <= target[1]
        && target[1] <= source[1]
        && source[0] < source[1])
    {
        return None;
    }
    if source
        .into_iter()
        .zip(target)
        .all(|(a, b)| same_algebraic_knot(a, b))
    {
        return Some(values.to_vec());
    }
    if same_algebraic_knot(target[0], source[1]) {
        return Some(vec![*values.last()?; values.len()]);
    }
    let [_, right] = subdivide_at(values, source, target[0])?;
    let [restricted, _] = subdivide_at(&right, [target[0], source[1]], target[1])?;
    Some(restricted)
}

/// Exact active partition of a validated B-spline axis.
pub fn active_knot_partition(knots: &[f64], count: usize) -> Option<Vec<f64>> {
    let (_, indices) = span_layout(knots, count)?;
    Some(
        std::iter::once(knots[*indices.first()?])
            .chain(indices.into_iter().map(|index| knots[index + 1]))
            .collect(),
    )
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

pub fn same_rational_boundary<'a>(
    mut pairs: impl Iterator<Item = (&'a Vector4, &'a Vector4)>,
) -> bool {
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

/// Certify continuity at every full-multiplicity interior knot. Ordinary
/// lower multiplicities already imply continuity of the homogeneous spline.
pub fn continuous_axis_partition(
    knots: &[f64],
    count: usize,
    seam_equal: impl Fn(usize, usize) -> bool,
) -> Option<Vec<f64>> {
    let (degree, indices) = span_layout(knots, count)?;
    for pair in indices.windows(2) {
        if pair[1] - pair[0] == degree + 1 && !seam_equal(pair[0], pair[1] - degree) {
            return None;
        }
    }
    active_knot_partition(knots, count)
}

/// Extract interval coefficient enclosures along one validated knot axis.
#[must_use = "all active spans must be present for a whole-domain proof"]
pub fn interval_bezier_spans(
    points: &[IntervalControl],
    knots: &[f64],
) -> Option<Vec<IntervalBezierSpan>> {
    interval_bezier_spans_on_partition(points, knots, &active_knot_partition(knots, points.len())?)
}

/// Refine the original partition by additional exact parameter stations.
/// The original blossom is evaluated directly on each restricted interval;
/// no rounded knot insertion or approximate equality is used.
pub fn interval_bezier_spans_on_partition(
    points: &[IntervalControl],
    knots: &[f64],
    cuts: &[f64],
) -> Option<Vec<IntervalBezierSpan>> {
    if !points
        .iter()
        .all(|p| p.iter().all(|v| v.finite()) && p[3].lo > 0.0)
    {
        return None;
    }
    let (degree, indices) = span_layout(knots, points.len())?;
    let count = cuts.len().checked_sub(1)?;
    if count == 0
        || count > MAX_PROOF_SPANS
        || count
            .checked_mul(degree)?
            .checked_mul(degree + 1)?
            .checked_mul(degree + 1)?
            / 2
            > MAX_BLOSSOM_STEPS
        || !same_algebraic_knot(*cuts.first()?, knots[*indices.first()?])
        || !same_algebraic_knot(*cuts.last()?, knots[*indices.last()? + 1])
        || !cuts.iter().all(|knot| knot.is_finite())
        || !cuts.windows(2).all(|pair| pair[0] < pair[1])
    {
        return None;
    }
    let mut span = 0;
    let mut result = Vec::with_capacity(count);
    for pair in cuts.windows(2) {
        let parameter = [pair[0], pair[1]];
        span += indices
            .get(span..)?
            .partition_point(|&index| knots[index + 1] <= parameter[0]);
        let index = *indices.get(span)?;
        // A missing original knot would make this subinterval cross a span.
        if parameter[0] < knots[index] || parameter[1] > knots[index + 1] {
            return None;
        }
        let values = blossom(points, knots, index, degree, parameter, interval_blend)?;
        result.push(IntervalBezierSpan { values, parameter });
    }
    Some(result)
}

fn interval_blend(
    a: IntervalControl,
    b: IntervalControl,
    parameter: f64,
    left: f64,
    right: f64,
) -> Option<IntervalControl> {
    Some(interval_affine_blend(
        a,
        b,
        interval_alpha(parameter, left, right)?,
    ))
}

fn interval_alpha(parameter: f64, left: f64, right: f64) -> Option<Interval> {
    let left = Interval::point(left);
    Interval::point(parameter)
        .sub_outward(left)
        .checked_div(Interval::point(right).sub_outward(left))?
        .intersection(Interval::range(0.0, 1.0))
}

fn interval_affine_blend(
    a: IntervalControl,
    b: IntervalControl,
    alpha: Interval,
) -> IntervalControl {
    std::array::from_fn(|i| {
        let hull = a[i].union(b[i]);
        a[i].add_outward(b[i].sub_outward(a[i]).mul_outward(alpha))
            .intersection(hull)
            .unwrap_or(hull)
    })
}

/// Enclose every active Bézier span of the actual homogeneous curve.
#[must_use = "the interval proof requires all active spans"]
pub fn proof_interval_bezier_spans(
    curve: &BsplineCurve<Vector4>,
) -> Option<Vec<IntervalBezierSpan>> {
    let points: Vec<_> = curve
        .control_points()
        .iter()
        .map(|v| [v.x, v.y, v.z, v.w].map(Interval::point))
        .collect();
    interval_bezier_spans(&points, curve.knot_vector().as_ref())
}

/// Bound the two-sided locus change from splitting an authored positive-weight
/// rational B-spline into an ordered, complete partition of its original
/// parameter domain.
///
/// Child knots must refine, rather than remove, every
/// original positive knot interval, with the original degree retained.
/// The certificate compares exact interval-enclosed Bernstein coefficients
/// on each child span; no sampled curve equality or tolerance-based knot
/// grouping is used. It also checks that no parameter interval was lost.
/// Returns None for unresolved arithmetic or unsupported partitions.
#[must_use = "subdivision must retain its complete original curve locus"]
pub fn certify_rational_curve_subdivision<'a>(
    source: &BsplineCurve<Vector4>,
    pieces: impl IntoIterator<Item = &'a BsplineCurve<Vector4>>,
) -> Option<f64> {
    let knots = source.knot_vector().as_ref();
    let points = source
        .control_points()
        .iter()
        .map(|p| [p.x, p.y, p.z, p.w].map(Interval::point))
        .collect::<Vec<_>>();
    if !points
        .iter()
        .all(|p| p.iter().all(|v| v.finite()) && p[3].lo > 0.0)
    {
        return None;
    }
    let (degree, indices) = span_layout(knots, points.len())?;
    // A cut at a discontinuity need not have a single shared vertex.
    if indices.windows(2).any(|pair| pair[1] - pair[0] > degree) {
        return None;
    }
    let mut parent = 0;
    let mut cursor = knots[*indices.first()?];
    let end = knots[*indices.last()? + 1];
    let mut maximum = 0.0_f64;
    let mut work = 0usize;
    for piece in pieces {
        let spans = proof_interval_bezier_spans(piece)?;
        for child in spans {
            work = work.checked_add(child.values.len().checked_pow(3)?)?;
            if work > MAX_BLOSSOM_STEPS {
                return None;
            }
            let [a, b] = child.parameter;
            if !same_algebraic_knot(a, cursor) || child.values.len() != degree + 1 {
                return None;
            }
            while indices.get(parent).is_some_and(|&i| knots[i + 1] <= a) {
                parent += 1;
            }
            let index = *indices.get(parent)?;
            let original = blossom(&points, knots, index, degree, [a, b], interval_blend)?;
            maximum = maximum.max(rational_control_difference(&original, &child.values)?);
            cursor = b;
        }
    }
    (same_algebraic_knot(cursor, end) && maximum.is_finite()).then_some(maximum)
}

/// A stored finite restriction of a positive rational spline.
///
/// Every original knot interval in the restriction is represented, with an
/// independent affine parameter map. The error bounds the complete ordered
/// locus, including coefficient rounding and shared endpoints.
pub struct RationalCurveRestriction {
    pub curve: crate::prelude::NurbsCurve<Vector4>,
    pub maximum_error: f64,
}

/// Restrict a continuous homogeneous rational curve without tolerant cuts.
///
/// The result has integer Bezier knot stations and can follow either direction.
/// A discontinuous homogeneous interior join is not a single continuous trim.
#[must_use = "the stored curve and its complete restriction error must be checked"]
pub fn restrict_rational_curve(
    source: &BsplineCurve<Vector4>,
    [lo, hi]: [f64; 2],
    forward: bool,
) -> Option<RationalCurveRestriction> {
    use crate::prelude::{KnotVector, NurbsCurve};
    let knots = source.knot_vector().as_ref();
    let points = source
        .control_points()
        .iter()
        .map(|p| [p.x, p.y, p.z, p.w].map(Interval::point))
        .collect::<Vec<_>>();
    if !(lo.is_finite()
        && hi.is_finite()
        && lo < hi
        && points
            .iter()
            .all(|p| p.iter().all(|v| v.finite()) && p[3].lo > 0.0))
    {
        return None;
    }
    let (degree, indices) = span_layout(knots, points.len())?;
    if lo < knots[*indices.first()?] || hi > knots[*indices.last()? + 1] {
        return None;
    }
    let mut spans = Vec::new();
    if indices
        .windows(2)
        .any(|pair| pair[1] - pair[0] > degree && lo < knots[pair[1]] && knots[pair[1]] < hi)
    {
        return None;
    }
    for index in indices {
        let a = lo.max(knots[index]);
        let b = hi.min(knots[index + 1]);
        if a < b {
            spans.push(blossom(
                &points,
                knots,
                index,
                degree,
                [a, b],
                interval_blend,
            )?);
        }
        if b >= hi {
            break;
        }
    }
    if !forward {
        spans.reverse();
        for span in &mut spans {
            span.reverse();
        }
    }
    let count = spans.len();
    if count == 0 {
        return None;
    }
    let mut controls = Vec::new();
    let mut output_knots = vec![0.0; degree + 1];
    let mut maximum_error = 0.0_f64;
    for (i, span) in spans.iter().enumerate() {
        let mut stored = span
            .iter()
            .map(|p| Vector4::from(p.map(Interval::mid)))
            .collect::<Vec<_>>();
        if let Some(last) = controls.last() {
            stored[0] = *last;
        }
        let exact = stored
            .iter()
            .map(|p| [p.x, p.y, p.z, p.w].map(Interval::point))
            .collect::<Vec<_>>();
        maximum_error = maximum_error.max(rational_control_difference(span, &exact)?);
        controls.extend(stored.into_iter().skip(usize::from(i != 0)));
        let end = f64::from(u32::try_from(i + 1).ok()?);
        output_knots.extend(std::iter::repeat_n(
            end,
            degree + usize::from(i + 1 == count),
        ));
    }
    let curve = NurbsCurve::new(
        BsplineCurve::new(KnotVector::try_from(output_knots).ok()?, controls).ok()?,
    );
    Some(RationalCurveRestriction {
        curve,
        maximum_error,
    })
}

/// Bound the pointwise displacement of two positive rational control nets in
/// the same basis (Bernstein or B-spline). All control coefficients may be
/// interval-enclosed, so this also covers extraction and storage arithmetic.
pub fn rational_control_difference(
    original: &[IntervalControl],
    replacement: &[IntervalControl],
) -> Option<f64> {
    if original.len() != replacement.len() {
        return None;
    }
    let old = RationalControlBounds::from_controls(original.iter())?;
    RationalControlBounds::from_controls(replacement.iter())?;
    // Write the displacement as a convex combination with the replacement's
    // positive rational basis weights. Keep each control's numerator and
    // denominator paired; a global minimum weight would needlessly magnify
    // uniform Cartesian translations of nonuniformly weighted curves.
    original
        .iter()
        .zip(replacement)
        .try_fold(0.0_f64, |maximum, (p, q)| {
            let weight_delta = q[3].sub_outward(p[3]);
            let mut squared = Interval::point(0.0);
            for k in 0..3 {
                let error = q[k]
                    .sub_outward(p[k])
                    .sub_outward(old.position[k].mul_outward(weight_delta))
                    .checked_div(q[3])?;
                squared = squared.add_outward(error.square());
            }
            Some(maximum.max(squared.sqrt()?.hi))
        })
}

/// Positive rational control-hull bounds shared by curve and surface proofs.
#[derive(Clone, Copy, Debug)]
pub struct RationalControlBounds {
    weight: Interval,
    /// Cartesian coordinate hull of the complete Bernstein domain.
    pub position: [Interval; 3],
}

impl RationalControlBounds {
    /// Bound a positive rational control net without evaluating samples.
    #[must_use = "unresolved rational bounds cannot certify a chart"]
    pub fn from_controls<'a>(
        controls: impl IntoIterator<Item = &'a IntervalControl>,
    ) -> Option<Self> {
        let mut controls = controls.into_iter();
        let first = controls.next()?;
        if !first.iter().all(|v| v.finite()) || first[3].lo <= 0.0 {
            return None;
        }
        let mut weight = first[3];
        let mut position = [
            first[0].checked_div(weight)?,
            first[1].checked_div(weight)?,
            first[2].checked_div(weight)?,
        ];
        for p in controls {
            if !p.iter().all(|v| v.finite()) || p[3].lo <= 0.0 {
                return None;
            }
            weight = weight.union(p[3]);
            for i in 0..3 {
                position[i] = position[i].union(p[i].checked_div(p[3])?);
            }
        }
        (weight.lo > 0.0 && weight.finite()).then_some(Self { weight, position })
    }

    /// Bound a Cartesian derivative from adjacent homogeneous coefficients.
    ///
    /// The derivative uses the local unit Bernstein parameter. A positive
    /// original knot-span width changes the scale, never its orientation.
    #[must_use = "the entire derivative enclosure is needed for orientation proofs"]
    pub fn derivative<'a>(
        self,
        pairs: impl IntoIterator<Item = (&'a IntervalControl, &'a IntervalControl)>,
        degree: usize,
    ) -> Option<[Interval; 3]> {
        let degree = f64::from(u32::try_from(degree).ok()?);
        let mut derivative = pairs
            .into_iter()
            .map(|(a, b)| std::array::from_fn::<_, 4, _>(|i| b[i].sub_outward(a[i]).scale(degree)));
        let mut bounds = derivative.next()?;
        for p in derivative {
            for i in 0..4 {
                bounds[i] = bounds[i].union(p[i]);
            }
        }
        let rate = |i: usize| {
            bounds[i]
                .sub_outward(self.position[i].mul_outward(bounds[3]))
                .checked_div(self.weight)
        };
        Some([rate(0)?, rate(1)?, rate(2)?])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::{KnotVector, NurbsCurve, ParametricCurve};

    fn p(x: f64, y: f64, z: f64, w: f64) -> Vector4 { Vector4::new(x, y, z, w) }

    #[test]
    fn restricted_rational_curve_keeps_narrow_spans_and_reversed_order() {
        let source = BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.0, 0.4, 0.4 + 1e-9, 1.0, 1.0, 1.0]),
            vec![
                p(0.0, 0.0, 0.0, 1.0),
                p(1.0, 2.0, 0.0, 2.0),
                p(2.0, -1.0, 0.0, 1.0),
                p(3.0, 1.0, 0.0, 1.5),
                p(4.0, 0.0, 0.0, 1.0),
            ],
        );
        let original = NurbsCurve::new(source.clone());
        let stations: [f64; 4] = [0.2, 0.4, 0.4 + 1e-9, 0.7];
        for forward in [true, false] {
            let trim =
                restrict_rational_curve(&source, [0.2, 0.7], forward).expect("valid restriction");
            assert!(trim.maximum_error < 1e-10);
            for i in 0..3 {
                for j in 0..=10 {
                    let t = f64::from(j) / 10.0;
                    let a =
                        original.evaluate((stations[i + 1] - stations[i]).mul_add(t, stations[i]));
                    let u = f64::from(u32::try_from(i).unwrap()) + t;
                    let b = trim.curve.evaluate(if forward { u } else { 3.0 - u });
                    // At very narrow spans binary64 parameter evaluation has
                    // limited resolution, independent of the exact basis proof.
                    assert!((a - b).norm() < 1e-6);
                }
            }
        }
        assert!(restrict_rational_curve(&source, [-0.1, 0.5], true).is_none());
        assert!(restrict_rational_curve(&source, [0.5, 0.5], true).is_none());
    }

    #[test]
    fn subdivision_certificate_covers_rational_knots_and_rejects_lost_domain() {
        use crate::prelude::Cut;
        let original = BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.0, 0.4, 0.4 + 1.0e-9, 1.0, 1.0, 1.0]),
            vec![
                p(0.0, 0.0, 0.0, 1.0),
                p(1.0, 2.0, 0.0, 2.0),
                p(2.0, -1.0, 0.0, 1.0),
                p(3.0, 1.0, 0.0, 1.5),
                p(4.0, 0.0, 0.0, 1.0),
            ],
        );
        let mut left = original.clone();
        let mut middle = left.cut(0.2);
        let right = middle.cut(0.7);
        let bound = certify_rational_curve_subdivision(&original, [&left, &middle, &right])
            .expect("complete rational partition");
        assert!(bound < 1.0e-10);
        assert!(certify_rational_curve_subdivision(&original, [&left, &right]).is_none());
        let mut controls = middle.control_points().clone();
        controls[1].y += 0.01;
        let displaced = BsplineCurve::new_unchecked(middle.knot_vector().clone(), controls);
        let bound = certify_rational_curve_subdivision(&original, [&left, &displaced, &right])
            .expect("same parameter partition");
        assert!(bound > 0.001);
    }

    #[test]
    fn single_bezier_preserves_homogeneous_controls() {
        let source = vec![
            p(0.0, 0.0, 0.0, 1.0),
            p(2.0, 1.0, 0.0, 2.0),
            p(3.0, 0.0, 0.0, 1.0),
        ];
        let curve = BsplineCurve::new_unchecked(KnotVector::bezier_knot(2), source.clone());
        let spans = proof_bezier_spans(&curve).expect("valid span");
        assert_eq!(spans.len(), 1);
        for (actual, expected) in spans[0].controls.iter().zip(source.iter()) {
            assert_eq!(*actual, [expected.x, expected.y, expected.z, expected.w]);
        }
    }

    #[test]
    fn near_distinct_knots_are_not_grouped() {
        let narrow = 1.0e-9;
        let curve = BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.5, 0.5 + narrow, 1.0, 1.0]),
            vec![
                p(0.0, 0.0, 0.0, 1.0),
                p(0.25, 0.0, 0.0, 1.0),
                p(0.75, 0.0, 0.0, 1.0),
                p(1.0, 0.0, 0.0, 1.0),
            ],
        );
        let spans = proof_bezier_spans(&curve).expect("short interval retained");
        assert_eq!(spans.len(), 3);
        assert_eq!(spans[1].start.total_cmp(&0.5), std::cmp::Ordering::Equal);
        assert_eq!(
            spans[1].end.total_cmp(&(0.5 + narrow)),
            std::cmp::Ordering::Equal
        );
    }

    #[test]
    fn nonclamped_quadratic_matches_original_at_interior_parameters() {
        let source = BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.1, 0.2, 0.5, 0.75, 1.0, 1.1]),
            vec![
                p(0.0, 0.0, 0.0, 1.0),
                p(1.0, 2.0, 0.0, 1.0),
                p(2.0, -1.0, 0.0, 1.0),
                p(3.0, 0.0, 0.0, 1.0),
            ],
        );
        let original = NurbsCurve::new(source.clone());
        let spans = proof_bezier_spans(&source).expect("valid nonclamped");
        assert_eq!(spans.len(), 2);
        for span in spans {
            let bezier = NurbsCurve::new(BsplineCurve::new_unchecked(
                KnotVector::from(
                    vec![span.start; 3]
                        .into_iter()
                        .chain(vec![span.end; 3])
                        .collect::<Vec<_>>(),
                ),
                span.controls
                    .into_iter()
                    .map(|[x, y, z, w]| p(x, y, z, w))
                    .collect(),
            ));
            for index in 1..10 {
                let t = span.start + (span.end - span.start) * f64::from(index) / 10.0;
                assert!((original.evaluate(t) - bezier.evaluate(t)).norm() < 1.0e-9);
            }
        }
    }

    // Independent exact-knot de Boor evaluator, for differential tests only.
    // Proof code itself never compares sampled evaluations.
    fn reference_homogeneous(curve: &BsplineCurve<Vector4>, parameter: f64) -> Vector4 {
        let knots = curve.knot_vector();
        let count = curve.control_points().len();
        let degree = knots.len() - count - 1;
        let index = (degree..count)
            .find(|&index| knots[index] <= parameter && parameter < knots[index + 1])
            .expect("test value lies in positive active knot span");
        let mut controls = curve.control_points()[index - degree..=index].to_vec();
        for round in 1..=degree {
            for local in (round..=degree).rev() {
                let left = knots[index - degree + local];
                let right = knots[index + 1 + local - round];
                let alpha = (parameter - left) / (right - left);
                controls[local] = controls[local - 1] * (1.0 - alpha) + controls[local] * alpha;
            }
        }
        controls[degree]
    }

    #[test]
    fn narrow_spans_and_repeated_knots_match_independent_de_boor() {
        let curves = [
            BsplineCurve::new_unchecked(
                KnotVector::from(vec![0.0, 0.0, 0.5, 0.5 + 1.0e-9, 1.0, 1.0]),
                (0..4)
                    .map(|i| p(f64::from(i), 1.0, 0.1, 0.1f64.mul_add(f64::from(i), 1.0)))
                    .collect(),
            ),
            BsplineCurve::new_unchecked(
                KnotVector::from(vec![
                    0.0,
                    0.0,
                    0.0,
                    0.3,
                    0.3,
                    0.3 + 1.0e-9,
                    0.6,
                    1.0,
                    1.0,
                    1.0,
                ]),
                (0..7)
                    .map(|i| {
                        p(
                            0.2 * f64::from(i),
                            (f64::from(i) - 3.0).powi(2),
                            0.03 * f64::from(i),
                            0.2f64.mul_add(f64::from(i), 1.0),
                        )
                    })
                    .collect(),
            ),
        ];
        for curve in curves {
            let pieces = proof_bezier_spans(&curve).expect("all positive knot spans retained");
            for span in pieces {
                let degree = span.controls.len() - 1;
                let bezier = BsplineCurve::new_unchecked(
                    KnotVector::from(
                        vec![span.start; degree + 1]
                            .into_iter()
                            .chain(vec![span.end; degree + 1])
                            .collect::<Vec<_>>(),
                    ),
                    span.controls
                        .into_iter()
                        .map(|[x, y, z, w]| p(x, y, z, w))
                        .collect(),
                );
                for fraction in [0.125, 0.375, 0.625, 0.875] {
                    let t = (span.end - span.start).mul_add(fraction, span.start);
                    let reference = reference_homogeneous(&curve, t);
                    let extracted = reference_homogeneous(&bezier, t);
                    let error = (reference - extracted).norm();
                    assert!(
                        error <= 5.0e-9 * reference.norm().max(1.0),
                        "failed for t={t}, difference={error}"
                    );
                }
            }
        }
    }

    #[test]
    fn signed_zero_is_one_algebraic_knot_for_multiplicity() {
        // Degree one permits at most two repetitions of any knot value.
        // -0.0 and +0.0 are algebraically the same parameter, despite
        // total_cmp distinguishing their IEEE encodings for sorting.
        let invalid = BsplineCurve::new_unchecked(
            KnotVector::from(vec![-0.0, -0.0, 0.0, 0.0, 1.0, 1.0]),
            vec![p(0.0, 0.0, 0.0, 1.0); 4],
        );
        assert!(proof_bezier_spans(&invalid).is_none());
    }

    #[test]
    fn algebraically_equal_signed_zero_knots_preserve_both_real_spans() {
        // A valid degree-one curve with exactly two interior knots at zero;
        // the mixed signs are a harmless floating-point representation.
        let curve = BsplineCurve::new_unchecked(
            KnotVector::from(vec![-1.0, -1.0, -0.0, 0.0, 1.0, 1.0]),
            vec![
                p(0.0, 0.0, 0.0, 1.0),
                p(0.25, 0.0, 0.0, 1.0),
                p(0.75, 0.0, 0.0, 1.0),
                p(1.0, 0.0, 0.0, 1.0),
            ],
        );
        let spans = proof_bezier_spans(&curve).expect("valid -0/+0 join must be covered");
        assert_eq!(spans.len(), 2);
        assert_eq!(spans[0].start.total_cmp(&-1.0), std::cmp::Ordering::Equal);
        assert_eq!(spans[1].end.total_cmp(&1.0), std::cmp::Ordering::Equal);
    }

    #[test]
    fn invalid_multiplicity_and_weight_refuse() {
        let invalid = BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0]),
            vec![p(0.0, 0.0, 0.0, 1.0); 5],
        );
        assert!(proof_bezier_spans(&invalid).is_none());
        let bad_weight = BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(1),
            vec![p(0.0, 0.0, 0.0, 0.0), p(1.0, 0.0, 0.0, 1.0)],
        );
        assert!(proof_bezier_spans(&bad_weight).is_none());
    }
}
