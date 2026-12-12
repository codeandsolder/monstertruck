//! Shared exact knot-rectangle partition, homogeneous normalization and
//! interval Bernstein tensor operations used by continuous geometry proofs.
use crate::{
    IntervalBezierSpan, IntervalControl,
    analytic_bezier_partition::{
        active_knot_partition, interval_bezier_spans_on_partition, restrict_controls,
        same_algebraic_knot,
    },
    prelude::{BsplineSurface, Point3, Vector4},
};
use monstertruck_core::interval::Interval;
use std::borrow::Cow;

const MAX_COEFFICIENTS: usize = 1 << 20;
const MAX_EXTRACTION_STEPS: usize = 1 << 25;
pub type Net = Vec<Vec<IntervalControl>>;
pub type Arc = Vec<IntervalControl>;

pub fn common_partition(left: &[f64], lc: usize, right: &[f64], rc: usize) -> Option<Vec<f64>> {
    let mut cuts = active_knot_partition(left, lc)?;
    let other = active_knot_partition(right, rc)?;
    if !same_algebraic_knot(*cuts.first()?, *other.first()?)
        || !same_algebraic_knot(*cuts.last()?, *other.last()?)
    {
        return None;
    }
    cuts.extend(other);
    cuts.sort_unstable_by(f64::total_cmp);
    cuts.dedup_by(|a, b| same_algebraic_knot(*a, *b));
    Some(cuts)
}

fn transpose(net: &[Vec<IntervalControl>]) -> Option<Net> {
    let count = net.first()?.len();
    if count == 0 || net.iter().any(|row| row.len() != count) {
        return None;
    }
    Some(
        (0..count)
            .map(|i| net.iter().map(|row| row[i]).collect())
            .collect(),
    )
}

fn extract_rows(
    net: &[Vec<IntervalControl>],
    knots: &[f64],
    cuts: &[f64],
    work: &mut usize,
) -> Option<Vec<Net>> {
    let count = net.first()?.len();
    let degree = knots.len().checked_sub(count.checked_add(1)?)?;
    let spans = cuts.len().checked_sub(1)?;
    let coefficients = net
        .len()
        .checked_mul(spans)?
        .checked_mul(degree.checked_add(1)?)?;
    let steps = coefficients.checked_mul(degree)?.checked_mul(degree + 1)? / 2;
    if coefficients > MAX_COEFFICIENTS {
        return None;
    }
    *work = work.checked_sub(steps)?;
    let mut patches = vec![Vec::new(); cuts.len().checked_sub(1)?];
    let mut coefficients = 0_usize;
    for row in net {
        let spans = interval_bezier_spans_on_partition(row, knots, cuts)?;
        if spans.len() != patches.len() {
            return None;
        }
        for (patch, span) in patches.iter_mut().zip(spans) {
            coefficients = coefficients.checked_add(span.values.len())?;
            if coefficients > MAX_COEFFICIENTS {
                return None;
            }
            patch.push(span.values);
        }
    }
    Some(patches)
}

// A common finite translation cancels algebraically in the rational difference.
// Normalize homogeneous scales independently before forming weight products.
fn normalized_controls(surface: &BsplineSurface<Vector4>, origin: [f64; 3]) -> Option<Net> {
    let controls = surface.control_points();
    let width = controls.first()?.len();
    if controls.len().checked_mul(width)? > MAX_COEFFICIENTS
        || controls.iter().any(|r| r.len() != width)
    {
        return None;
    }
    let scale = controls
        .iter()
        .flatten()
        .try_fold(f64::MIN_POSITIVE, |scale, p| {
            (p.w.is_finite() && p.w > 0.0 && [p.x, p.y, p.z].iter().all(|x| x.is_finite()))
                .then_some(scale.max(p.w))
        })?;
    let scaled = |x: f64| {
        if scale.to_bits() == 1.0_f64.to_bits() {
            Some(Interval::point(x))
        } else {
            Interval::point(x).checked_div(Interval::point(scale))
        }
    };
    controls
        .iter()
        .map(|row| {
            row.iter()
                .map(|p| {
                    let w = scaled(p.w)?;
                    let translated = |i: usize| {
                        let translation = if w.lo.to_bits() == 1.0_f64.to_bits()
                            && w.hi.to_bits() == 1.0_f64.to_bits()
                        {
                            Interval::point(origin[i])
                        } else {
                            w.scale(origin[i])
                        };
                        let value = scaled(p[i])?.sub_outward(translation);
                        value.finite().then_some(value)
                    };
                    (w.lo > 0.0).then_some([translated(0)?, translated(1)?, translated(2)?, w])
                })
                .collect()
        })
        .collect()
}

pub fn extract(
    surface: &BsplineSurface<Vector4>,
    u: &[f64],
    v: &[f64],
    origin: [f64; 3],
) -> Option<Vec<Net>> {
    let net = normalized_controls(surface, origin)?;
    extract_net(
        &net,
        [
            surface.knot_vector_u().as_ref(),
            surface.knot_vector_v().as_ref(),
        ],
        u,
        v,
    )
}

/// Extract polynomial controls directly with unit homogeneous weights,
/// without first cloning and rationalizing the original B-spline surface.
pub(crate) fn extract_polynomial(
    surface: &BsplineSurface<Point3>,
    u: &[f64],
    v: &[f64],
    origin: [f64; 3],
) -> Option<Vec<Net>> {
    let controls = surface.control_points();
    let width = controls.first()?.len();
    if controls.len().checked_mul(width)? > MAX_COEFFICIENTS
        || controls.iter().any(|row| row.len() != width)
    {
        return None;
    }
    let net = controls
        .iter()
        .map(|row| {
            row.iter()
                .map(|point| {
                    let coords = std::array::from_fn::<_, 3, _>(|axis| {
                        Interval::point(point[axis]).sub_outward(Interval::point(origin[axis]))
                    });
                    coords
                        .iter()
                        .all(|coordinate| coordinate.finite())
                        .then_some([coords[0], coords[1], coords[2], Interval::point(1.0)])
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Net>>()?;
    extract_net(
        &net,
        [
            surface.knot_vector_u().as_ref(),
            surface.knot_vector_v().as_ref(),
        ],
        u,
        v,
    )
}

fn extract_net(net: &Net, knots: [&[f64]; 2], u: &[f64], v: &[f64]) -> Option<Vec<Net>> {
    let mut result = Vec::new();
    let mut coefficients = 0_usize;
    let mut work = MAX_EXTRACTION_STEPS;
    for strip in extract_rows(&transpose(net)?, knots[0], u, &mut work)? {
        for patch in extract_rows(&transpose(&strip)?, knots[1], v, &mut work)? {
            coefficients =
                coefficients.checked_add(patch.len().checked_mul(patch.first()?.len())?)?;
            if coefficients > MAX_COEFFICIENTS {
                return None;
            }
            result.push(patch);
        }
    }
    Some(result)
}

fn split_rows(net: &Net) -> Option<[Net; 2]> {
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

pub fn split(net: &Net, along_u: bool) -> Option<[Net; 2]> {
    if !along_u {
        return split_rows(net);
    }
    let [a, b] = split_rows(&transpose(net)?)?;
    Some([transpose(&a)?, transpose(&b)?])
}

/// Restrict a tensor Bernstein patch without knot snapping or re-extracting
/// the whole original surface. An unchanged rectangle retains its borrow.
pub(crate) fn restrict<'a>(
    net: &'a Net,
    source: [[f64; 2]; 2],
    target: [[f64; 2]; 2],
    work: &mut usize,
) -> Option<Cow<'a, Net>> {
    let unchanged = |axis: usize| {
        source[axis]
            .into_iter()
            .zip(target[axis])
            .all(|(a, b)| same_algebraic_knot(a, b))
    };
    if unchanged(0) && unchanged(1) {
        return Some(Cow::Borrowed(net));
    }
    let nu = net.len();
    let nv = net.first()?.len();
    // Two de Casteljau splits per restricted axis. Charge the same proof
    // work pool for all restriction arithmetic, including transpositions.
    let count = nu.checked_mul(nv)?;
    let operations = count.checked_mul(nu.checked_add(nv)?)?.checked_mul(2)?;
    *work = work.checked_sub(operations)?;
    let restrict_rows = |rows: &Net, axis: usize| {
        rows.iter()
            .map(|row| restrict_controls(row, source[axis], target[axis]))
            .collect::<Option<Net>>()
    };
    let v = if unchanged(1) {
        Cow::Borrowed(net)
    } else {
        Cow::Owned(restrict_rows(net, 1)?)
    };
    if unchanged(0) {
        Some(v)
    } else {
        Some(Cow::Owned(transpose(&restrict_rows(&transpose(&v)?, 0)?)?))
    }
}

pub fn boundary_spans(patches: &[Net], nu: usize, nv: usize) -> Option<[Vec<Arc>; 4]> {
    let patch = |i: usize, j: usize| patches.get(i.checked_mul(nv)?.checked_add(j)?);
    let mut result: [Vec<Arc>; 4] = std::array::from_fn(|_| Vec::new());
    for i in 0..nu {
        result[0].push(
            patch(i, 0)?
                .iter()
                .map(|row| row.first().copied())
                .collect::<Option<Arc>>()?,
        );
    }
    for j in 0..nv {
        result[1].push(patch(nu - 1, j)?.last()?.clone());
    }
    for i in (0..nu).rev() {
        result[2].push(
            patch(i, nv - 1)?
                .iter()
                .rev()
                .map(|row| row.last().copied())
                .collect::<Option<Arc>>()?,
        );
    }
    for j in (0..nv).rev() {
        result[3].push(patch(0, j)?.first()?.iter().rev().copied().collect());
    }
    Some(result)
}
