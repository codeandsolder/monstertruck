//! Endpoint-constrained, separable L2 projection between polynomial tensor bases.
//!
//! The target basis is explicit: arbitrary clamped knot partitions and degrees
//! are supported within finite numerical work limits. Integrals of source and
//! target basis products are computed over the common positive knot partition
//! using Gauss-Legendre quadrature of sufficient polynomial order. Fitting is
//! numerical; use the independent tensor deviation certificate for admission.
use crate::{
    analytic_bezier_partition::same_algebraic_knot,
    analytic_tensor_partition::common_partition,
    prelude::{BsplineSurface, KnotVector, Point3, Vector3},
};

const MAX_CONTROLS_PER_AXIS: usize = 512;
const MAX_DEGREE: usize = 32;
const MAX_WORK: usize = 1 << 26;

/// Requested clamped, continuous polynomial spline basis on one axis.
#[derive(Clone, Debug)]
pub struct TensorFitAxis {
    /// Polynomial degree (positive).
    pub degree: usize,
    /// Full knot vector, including endpoint multiplicities.
    pub knots: KnotVector,
}

impl TensorFitAxis {
    fn count(&self) -> Option<usize> {
        let n = self.knots.len().checked_sub(self.degree.checked_add(1)?)?;
        (self.degree > 0
            && self.degree <= MAX_DEGREE
            && n > self.degree
            && n <= MAX_CONTROLS_PER_AXIS)
            .then_some(n)
    }

    fn clamped_continuous(&self) -> Option<usize> {
        let n = self.count()?;
        let knots = self.knots.as_ref();
        let start = knots[0];
        let end = knots[knots.len() - 1];
        if !knots.iter().all(|x| x.is_finite())
            || start >= end
            || !knots.windows(2).all(|p| p[0] <= p[1])
            || !knots[..=self.degree]
                .iter()
                .all(|&x| same_algebraic_knot(x, start))
            || !knots[n..].iter().all(|&x| same_algebraic_knot(x, end))
            || knots[self.degree + 1] <= start
            || knots[n - 1] >= end
        {
            return None;
        }
        let mut multiplicity = 1;
        for pair in knots[self.degree..=n].windows(2) {
            multiplicity = if same_algebraic_knot(pair[0], pair[1]) {
                multiplicity + 1
            } else {
                1
            };
            if multiplicity > self.degree {
                return None;
            }
        }
        Some(n)
    }
}

fn legendre(order: u32, x: f64) -> (f64, f64) {
    let (mut previous, mut value) = (1.0, x);
    for n in 2..=order {
        let next =
            f64::from(n - 1).mul_add(-previous, f64::from(2 * n - 1) * x * value) / f64::from(n);
        previous = value;
        value = next;
    }
    (value, previous)
}

fn quadrature(order: usize) -> Option<Vec<(f64, f64)>> {
    let order = u32::try_from(order).ok()?;
    if order == 0 || order > u32::try_from(MAX_DEGREE).ok()? + 1 {
        return None;
    }
    let mut nodes = Vec::with_capacity(order as usize);
    for i in 0..order.div_ceil(2) {
        let mut x = (std::f64::consts::PI * (f64::from(i) + 0.75) / (f64::from(order) + 0.5)).cos();
        let mut converged = false;
        for _ in 0..32 {
            let (value, previous) = legendre(order, x);
            let slope = f64::from(order) * x.mul_add(-value, previous) / x.mul_add(-x, 1.0);
            let next = x - value / slope;
            if !next.is_finite() || next.abs() >= 1.0 {
                return None;
            }
            converged = (next - x).abs() <= 4.0 * f64::EPSILON;
            x = next;
            if converged {
                break;
            }
        }
        if !converged {
            return None;
        }
        let (value, previous) = legendre(order, x);
        let slope = f64::from(order) * x.mul_add(-value, previous) / x.mul_add(-x, 1.0);
        // Change variables from [-1,1] to [0,1].
        let weight = 1.0 / (x.mul_add(-x, 1.0) * slope * slope);
        if !weight.is_finite() || weight <= 0.0 {
            return None;
        }
        nodes.push(((1.0 - x) * 0.5, weight));
        if 2 * i + 1 < order {
            nodes.push((1.0_f64.midpoint(x), weight));
        }
    }
    Some(nodes)
}

type Matrix = Vec<Vec<f64>>;

fn inner_products(
    source: &TensorFitAxis,
    target: &TensorFitAxis,
    source_count: usize,
    target_count: usize,
) -> Option<(Matrix, Matrix)> {
    let cuts = common_partition(
        source.knots.as_ref(),
        source_count,
        target.knots.as_ref(),
        target_count,
    )?;
    let order = source.degree.max(target.degree) + 1;
    let nodes = quadrature(order)?;
    let local = target.degree.checked_add(1)?;
    let source_local = source.degree.checked_add(1)?;
    if (cuts.len() - 1)
        .checked_mul(order)?
        .checked_mul(local)?
        .checked_mul(local.checked_add(source_local)?)?
        > MAX_WORK
    {
        return None;
    }
    let domain = cuts.last()? - cuts.first()?;
    if !domain.is_finite() || domain <= 0.0 {
        return None;
    }
    let mut gram = vec![vec![0.0; target_count]; target_count];
    let mut cross = vec![vec![0.0; source_count]; target_count];
    for pair in cuts.windows(2) {
        let width = pair[1] - pair[0];
        for &(station, weight) in &nodes {
            let parameter = width.mul_add(station, pair[0]);
            // Do not sample the wrong side of an unrepresentably narrow span.
            if parameter <= pair[0] || parameter >= pair[1] {
                return None;
            }
            let weight = weight * (width / domain);
            let sb = source
                .knots
                .bspline_basis_functions_unchecked(source.degree, 0, parameter);
            let tb = target
                .knots
                .bspline_basis_functions_unchecked(target.degree, 0, parameter);
            for (ti, &tv) in tb.values().iter().enumerate() {
                let i = tb.start_index() + ti;
                let weighted = weight * tv;
                for (tj, &other) in tb.values().iter().enumerate() {
                    let j = tb.start_index() + tj;
                    gram[i][j] = weighted.mul_add(other, gram[i][j]);
                }
                for (sj, &other) in sb.values().iter().enumerate() {
                    let j = sb.start_index() + sj;
                    cross[i][j] = weighted.mul_add(other, cross[i][j]);
                }
            }
        }
    }
    Some((gram, cross))
}

// Solve the positive-definite interior Gram system, with both endpoint
// coefficient rows fixed to the corresponding source endpoint.
fn constrained_projection(gram: &Matrix, cross: &Matrix) -> Option<Matrix> {
    let m = gram.len();
    let n = cross.first()?.len();
    let k = m.checked_sub(2)?;
    if k.checked_mul(k)?.checked_mul(k.checked_add(n)?)? > MAX_WORK {
        return None;
    }
    let mut result = vec![vec![0.0; n]; m];
    result[0][0] = 1.0;
    result[m - 1][n - 1] = 1.0;
    if k == 0 {
        return Some(result);
    }
    let mut lower: Matrix = vec![vec![0.0; k]; k];
    for i in 0..k {
        for j in 0..=i {
            let sum = (0..j).fold(gram[i + 1][j + 1], |sum, l| {
                (-lower[i][l]).mul_add(lower[j][l], sum)
            });
            if i == j {
                if !sum.is_finite() || sum <= 0.0 {
                    return None;
                }
                lower[i][j] = sum.sqrt();
            } else {
                lower[i][j] = sum / lower[j][j];
            }
        }
    }
    for source in 0..n {
        for i in 0..k {
            let mut rhs = cross[i + 1][source];
            if source == 0 {
                rhs -= gram[i + 1][0];
            }
            if source == n - 1 {
                rhs -= gram[i + 1][m - 1];
            }
            let value = (0..i).fold(rhs, |sum, j| {
                (-lower[i][j]).mul_add(result[j + 1][source], sum)
            });
            result[i + 1][source] = value / lower[i][i];
        }
        for i in (0..k).rev() {
            let value = (i + 1..k).fold(result[i + 1][source], |sum, j| {
                (-lower[j][i]).mul_add(result[j + 1][source], sum)
            });
            result[i + 1][source] = value / lower[i][i];
        }
    }
    result
        .iter()
        .flatten()
        .all(|x| x.is_finite())
        .then_some(result)
}

fn projection(source: &TensorFitAxis, target: &TensorFitAxis) -> Option<Matrix> {
    let n = source.clamped_continuous()?;
    let m = target.clamped_continuous()?;
    if source.degree == target.degree
        && source.knots.len() == target.knots.len()
        && source
            .knots
            .iter()
            .zip(target.knots.iter())
            .all(|(&a, &b)| same_algebraic_knot(a, b))
    {
        return Some(
            (0..m)
                .map(|i| (0..n).map(|j| f64::from(i == j)).collect())
                .collect(),
        );
    }
    let (gram, cross) = inner_products(source, target, n, m)?;
    constrained_projection(&gram, &cross)
}

fn combine(weights: &[f64], points: &[Point3]) -> Option<Point3> {
    if weights.len() != points.len() {
        return None;
    }
    // An exact one-hot row (fixed endpoints or unchanged axis) retains
    // the original floating representation rather than re-evaluating it.
    if let Some(i) = weights
        .iter()
        .position(|x| x.to_bits() == 1.0_f64.to_bits())
        && weights
            .iter()
            .enumerate()
            .all(|(j, x)| i == j || x.abs().to_bits() == 0)
    {
        return points.get(i).copied();
    }
    let origin = *points.first()?;
    let offset = weights
        .iter()
        .zip(points)
        .fold(Vector3::new(0.0, 0.0, 0.0), |sum, (&w, &point)| {
            sum + (point - origin) * w
        });
    let point = origin + offset;
    [point.x, point.y, point.z]
        .iter()
        .all(|x| x.is_finite())
        .then_some(point)
}

/// Fit a clamped polynomial source tensor surface onto a specified clamped
/// continuous polynomial basis with the same active parameter domain.
///
/// Separable endpoint-constrained L2 projections preserve all four corners
/// exactly, and an unchanged axis basis is passed through exactly. Other
/// boundary curves are approximated, **not** guaranteed to match the original
/// rim; topology users must reconcile them separately. The resulting smoothness
/// follows the supplied degrees and knot multiplicities. This numerical fit
/// alone does not establish error, regularity, or surface-locus equivalence.
#[must_use = "the returned approximation requires a geometric certificate"]
pub fn fit_polynomial_tensor(
    source: &BsplineSurface<Point3>,
    u: TensorFitAxis,
    v: TensorFitAxis,
) -> Option<BsplineSurface<Point3>> {
    let controls = source.control_points();
    let ns = controls.len();
    let ms = controls.first()?.len();
    if controls.iter().any(|r| r.len() != ms)
        || controls
            .iter()
            .flatten()
            .any(|p| ![p.x, p.y, p.z].iter().all(|x| x.is_finite()))
    {
        return None;
    }
    let source_u = TensorFitAxis {
        degree: source
            .knot_vector_u()
            .len()
            .checked_sub(ns.checked_add(1)?)?,
        knots: source.knot_vector_u().clone(),
    };
    let source_v = TensorFitAxis {
        degree: source
            .knot_vector_v()
            .len()
            .checked_sub(ms.checked_add(1)?)?,
        knots: source.knot_vector_v().clone(),
    };
    let up = projection(&source_u, &u)?;
    let vp = projection(&source_v, &v)?;
    if up
        .len()
        .checked_mul(ms)?
        .checked_mul(ns.checked_add(vp.len())?)?
        > MAX_WORK
    {
        return None;
    }
    let columns = (0..ms)
        .map(|j| controls.iter().map(|r| r[j]).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let intermediate = up
        .iter()
        .map(|weights| {
            columns
                .iter()
                .map(|p| combine(weights, p))
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    let result = intermediate
        .iter()
        .map(|row| {
            vp.iter()
                .map(|w| combine(w, row))
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    BsplineSurface::new((u.knots, v.knots), result).ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        analytic_tensor_deviation::{TensorDeviationOptions, certify_tensor_deviation},
        prelude::{NurbsSurface, Vector4},
    };

    fn axis(degree: usize, spans: u32) -> TensorFitAxis {
        TensorFitAxis {
            degree,
            knots: KnotVector::from(
                std::iter::repeat_n(0.0, degree + 1)
                    .chain((1..spans).map(f64::from))
                    .chain(std::iter::repeat_n(f64::from(spans), degree + 1))
                    .collect::<Vec<_>>(),
            ),
        }
    }

    #[test]
    fn fit_recovers_smooth_parabolic_chart_with_fewer_controls() -> anyhow::Result<()> {
        let source = BsplineSurface::new(
            (axis(1, 8).knots, axis(1, 4).knots),
            (0..=8)
                .map(|i| {
                    (0..=4)
                        .map(|j| {
                            let x = f64::from(i) / 8.0;
                            let y = f64::from(j) / 4.0;
                            Point3::new(x, y, (0.2 * y).mul_add(y, 0.3 * x * x))
                        })
                        .collect()
                })
                .collect(),
        )?;
        let bezier = |degree: usize, end: f64| TensorFitAxis {
            degree,
            knots: KnotVector::from(
                std::iter::repeat_n(0., degree + 1)
                    .chain(std::iter::repeat_n(end, degree + 1))
                    .collect::<Vec<_>>(),
            ),
        };
        let candidate = fit_polynomial_tensor(&source, bezier(2, 8.), bezier(2, 4.))
            .ok_or_else(|| anyhow::anyhow!("fit"))?;
        assert_eq!(candidate.degrees(), (2, 2));
        assert_eq!(candidate.control_points().len(), 3);
        assert_eq!(candidate.control_points()[0].len(), 3);
        for (i, k) in [(0, 0), (2, 8)] {
            for (j, l) in [(0, 0), (2, 4)] {
                assert_eq!(candidate.control_point(i, j), source.control_point(k, l));
            }
        }
        let a = NurbsSurface::<Vector4>::from(source);
        let b = NurbsSurface::<Vector4>::from(candidate);
        let proof = certify_tensor_deviation(
            a.non_rationalized(),
            b.non_rationalized(),
            TensorDeviationOptions {
                max_deviation: 0.004,
                max_depth: 24,
                cell_budget: 65536,
            },
        )
        .ok_or_else(|| anyhow::anyhow!("continuous fit"))?;
        assert!(proof.upper_bound < 0.004);
        Ok(())
    }

    #[test]
    fn same_basis_is_exact_and_domain_mismatch_rejected() -> anyhow::Result<()> {
        let u = axis(1, 3);
        let v = axis(1, 1);
        let source = BsplineSurface::new(
            (u.knots.clone(), v.knots.clone()),
            (0..=3)
                .map(|i| {
                    (0..=1)
                        .map(|j| {
                            Point3::new(f64::from(i) + 1e9, f64::from(j), f64::from(i * j) * 0.2)
                        })
                        .collect()
                })
                .collect(),
        )?;
        let same = fit_polynomial_tensor(&source, u, v.clone())
            .ok_or_else(|| anyhow::anyhow!("identity fit"))?;
        assert_eq!(same.control_points(), source.control_points());
        assert!(fit_polynomial_tensor(&source, axis(1, 4), v).is_none());
        Ok(())
    }
}
