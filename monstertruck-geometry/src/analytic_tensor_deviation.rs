//! Whole-domain Cartesian displacement between positive rational tensor splines.
//!
//! The common parameter domain is partitioned at every distinct original knot.
//! On each rectangle the difference of the two rational surfaces is itself a
//! rational Bernstein patch with numerator A_xyz B_w - B_xyz A_w and positive
//! denominator A_w B_w. The rational control hull bounds its Euclidean norm.
//! Outward-rounded subdivision refines that bound without sampling assumptions.
use crate::{
    IntervalControl,
    analytic_tensor_partition::{Net, boundary_spans, common_partition, extract, split},
    prelude::{BsplineSurface, Vector4},
};
use monstertruck_core::interval::Interval;

const MAX_PRODUCT_TERMS: usize = 1 << 24;
const MAX_PROOF_CELLS: usize = 1 << 20;
const MAX_REFINEMENT_STEPS: usize = 1 << 26;

/// Resource bounds and required maximum displacement.
#[derive(Clone, Copy, Debug)]
pub struct TensorDeviationOptions {
    /// Maximum allowed Euclidean displacement over the whole common domain.
    pub max_deviation: f64,
    /// Maximum midpoint subdivision depth per original knot rectangle.
    pub max_depth: usize,
    /// Maximum number of visited proof cells, including initial rectangles.
    pub max_cells: usize,
}

/// Successful full-domain, same-parameter displacement certificate.
#[derive(Clone, Copy, Debug)]
pub struct TensorDeviationCertificate {
    /// Outward-rounded upper bound on the Euclidean displacement.
    pub upper_bound: f64,
    /// Count of original common knot rectangles.
    pub knot_rectangles: usize,
    /// Total visited proof cells.
    pub visited_cells: usize,
}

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

fn product_weights(a: usize, b: usize) -> Option<Vec<Vec<Interval>>> {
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

fn difference_net(a: &Net, b: &Net, remaining: &mut usize) -> Option<Net> {
    let [au, av, bu, bv] = [a.len(), a.first()?.len(), b.len(), b.first()?.len()];
    *remaining = remaining.checked_sub(au.checked_mul(av)?.checked_mul(bu)?.checked_mul(bv)?)?;
    let u_weights = product_weights(au - 1, bu - 1)?;
    let v_weights = product_weights(av - 1, bv - 1)?;
    let zero = Interval::point(0.0);
    let mut result = vec![vec![[zero; 4]; av + bv - 1]; au + bu - 1];
    for (i, row) in a.iter().enumerate() {
        for (j, p) in row.iter().enumerate() {
            if !p.iter().all(|x| x.finite()) || p[3].lo <= 0.0 {
                return None;
            }
            for (k, brow) in b.iter().enumerate() {
                for (l, q) in brow.iter().enumerate() {
                    if !q.iter().all(|x| x.finite()) || q[3].lo <= 0.0 {
                        return None;
                    }
                    let weight = u_weights[i][k].mul_outward(v_weights[j][l]);
                    let dest = &mut result[i + k][j + l];
                    for axis in 0..3 {
                        let cross = p[axis]
                            .mul_outward(q[3])
                            .sub_outward(q[axis].mul_outward(p[3]));
                        dest[axis] = dest[axis].add_outward(cross.mul_outward(weight));
                    }
                    dest[3] = dest[3].add_outward(p[3].mul_outward(q[3]).mul_outward(weight));
                }
            }
        }
    }
    Some(result)
}

fn norm(control: &IntervalControl) -> Option<Interval> {
    if !control.iter().all(|x| x.finite()) || control[3].lo <= 0.0 {
        return None;
    }
    let mut squared = Interval::point(0.0);
    for &coordinate in &control[..3] {
        squared = squared.add_outward(coordinate.checked_div(control[3])?.square());
    }
    squared.sqrt()
}

struct Proof {
    options: TensorDeviationOptions,
    visited: usize,
    upper: f64,
    work: usize,
}

impl Proof {
    fn visit(&mut self, net: &Net, depth: usize) -> Option<()> {
        let width = net.first()?.len();
        let count = net.len().checked_mul(width)?;
        self.work = self.work.checked_sub(count)?;
        self.visited = self.visited.checked_add(1)?;
        if self.visited > self.options.max_cells {
            return None;
        }
        let upper = net
            .iter()
            .flatten()
            .map(norm)
            .try_fold(0.0_f64, |acc, value| Some(acc.max(value?.hi)))?;
        if upper <= self.options.max_deviation {
            self.upper = self.upper.max(upper);
            return Some(());
        }
        // Corner coefficients are actual values at the one-sided limits of
        // this rectangle. A witnessed violation cannot be removed by splitting.
        for row in [net.first()?, net.last()?] {
            for corner in [row.first()?, row.last()?] {
                if norm(corner)?.lo > self.options.max_deviation {
                    return None;
                }
            }
        }
        if depth >= self.options.max_depth {
            return None;
        }
        let along_u = width == 1 || (net.len() > 1 && depth.is_multiple_of(2));
        self.work =
            self.work
                .checked_sub(count.checked_mul(if along_u { net.len() } else { width })?)?;
        for child in split(net, along_u)? {
            self.visit(&child, depth + 1)?;
        }
        Some(())
    }
}

fn validate_options(options: TensorDeviationOptions) -> Option<()> {
    (options.max_deviation.is_finite()
        && options.max_deviation >= 0.0
        && options.max_depth <= 64
        && (1..=MAX_PROOF_CELLS).contains(&options.max_cells))
    .then_some(())
}

/// Certify Cartesian displacement between two rational Bernstein spans,
/// with their respective parameter intervals mapped affinely onto [0, 1].
///
/// The caller may reverse either control sequence to compare opposite senses.
#[must_use = "a sampled coincidence is not a continuous curve certificate"]
pub fn certify_bernstein_curve_deviation(
    a: &[IntervalControl],
    b: &[IntervalControl],
    options: TensorDeviationOptions,
) -> Option<f64> {
    validate_options(options)?;
    if a.len() < 2 || b.len() < 2 || a.len() > 65 || b.len() > 65 {
        return None;
    }
    let mut origin = [0.0; 3];
    for (axis, coordinate) in origin.iter_mut().enumerate() {
        let value = a[0][axis].checked_div(a[0][3])?;
        *coordinate = value.lo.midpoint(value.hi);
    }
    let translated = |controls: &[IntervalControl]| {
        controls
            .iter()
            .map(|p| {
                let mut q = *p;
                for (axis, coordinate) in origin.iter().enumerate() {
                    q[axis] = p[axis].sub_outward(p[3].scale(*coordinate));
                }
                q
            })
            .collect::<Vec<_>>()
    };
    let mut remaining = MAX_PRODUCT_TERMS;
    let net = difference_net(&vec![translated(a)], &vec![translated(b)], &mut remaining)?;
    let mut proof = Proof {
        options,
        visited: 0,
        upper: 0.0,
        work: MAX_REFINEMENT_STEPS,
    };
    proof.visit(&net, 0)?;
    Some(proof.upper)
}

fn common_nets(
    a: &BsplineSurface<Vector4>,
    b: &BsplineSurface<Vector4>,
    max_cells: usize,
) -> Option<(Vec<Net>, Vec<Net>, [usize; 2])> {
    let u = common_partition(
        a.knot_vector_u().as_ref(),
        a.control_points().len(),
        b.knot_vector_u().as_ref(),
        b.control_points().len(),
    )?;
    let v = common_partition(
        a.knot_vector_v().as_ref(),
        a.control_points().first()?.len(),
        b.knot_vector_v().as_ref(),
        b.control_points().first()?.len(),
    )?;
    let nu = u.len() - 1;
    let nv = v.len() - 1;
    let rectangles = nu.checked_mul(nv)?;
    if rectangles > max_cells {
        return None;
    }
    let reference = a.control_points().first()?.first()?;
    let origin = [
        reference.x / reference.w,
        reference.y / reference.w,
        reference.z / reference.w,
    ];
    if !origin.iter().all(|x| x.is_finite()) {
        return None;
    }
    let left = extract(a, &u, &v, origin)?;
    let right = extract(b, &u, &v, origin)?;
    if left.len() != rectangles || right.len() != rectangles {
        return None;
    }
    Some((left, right, [nu, nv]))
}

/// Whole-boundary same-parameter displacement certificate.
#[derive(Clone, Copy, Debug)]
pub struct TensorRimDeviationCertificate {
    /// Bounds for v-minimum, u-maximum, v-maximum, u-minimum respectively.
    pub side_upper_bounds: [f64; 4],
    /// Count of original common positive boundary knot intervals.
    pub knot_intervals: usize,
    /// Total visited proof cells.
    pub visited_cells: usize,
}

/// Certify the four complete boundary traces against a separate seam budget.
///
/// Uses the same rational product certificate as the full-surface comparison;
/// the maximum may be far smaller than the interior approximation error.
/// This only certifies geometric displacement, not shared edge incidence.
#[must_use = "the rim displacement is needed for seam qualification"]
pub fn certify_tensor_rim_deviation(
    a: &BsplineSurface<Vector4>,
    b: &BsplineSurface<Vector4>,
    options: TensorDeviationOptions,
) -> Option<TensorRimDeviationCertificate> {
    validate_options(options)?;
    let (left, right, [nu, nv]) = common_nets(a, b, options.max_cells)?;
    let mut proof = Proof {
        options,
        visited: 0,
        upper: 0.0,
        work: MAX_REFINEMENT_STEPS,
    };
    let mut terms = MAX_PRODUCT_TERMS;
    let mut side_upper_bounds = [0.0; 4];
    let mut knot_intervals = 0_usize;
    for ((a, b), upper) in boundary_spans(&left, nu, nv)?
        .into_iter()
        .zip(boundary_spans(&right, nu, nv)?)
        .zip(&mut side_upper_bounds)
    {
        if a.len() != b.len() {
            return None;
        }
        knot_intervals = knot_intervals.checked_add(a.len())?;
        proof.upper = 0.0;
        for (arc_a, arc_b) in a.into_iter().zip(b) {
            proof.visit(&difference_net(&vec![arc_a], &vec![arc_b], &mut terms)?, 0)?;
        }
        *upper = proof.upper;
    }
    Some(TensorRimDeviationCertificate {
        side_upper_bounds,
        knot_intervals,
        visited_cells: proof.visited,
    })
}

/// Certify the displacement between two positive-weight rational B-spline
/// surfaces with identical active parameter domains.
///
/// Inputs may have different degrees, knot multiplicities, and arbitrarily
/// close but distinct knots. The bound covers every one-sided knot rectangle,
/// not just sample locations. The common parameter correspondence bounds both
/// directed surface-locus distances. This is not a regularity, injectivity, or
/// topological-seam certificate; callers must establish those independently.
/// Returns None if the budget cannot be proved, including invalid input,
/// numerical conditioning failure, or exhausted proof resources.
#[must_use = "the surface replacement requires the whole-domain proof"]
pub fn certify_tensor_deviation(
    a: &BsplineSurface<Vector4>,
    b: &BsplineSurface<Vector4>,
    options: TensorDeviationOptions,
) -> Option<TensorDeviationCertificate> {
    validate_options(options)?;
    let (left, right, [nu, nv]) = common_nets(a, b, options.max_cells)?;
    let rectangles = nu.checked_mul(nv)?;
    let mut terms = MAX_PRODUCT_TERMS;
    let mut proof = Proof {
        options,
        visited: 0,
        upper: 0.0,
        work: MAX_REFINEMENT_STEPS,
    };
    for (a, b) in left.iter().zip(&right) {
        proof.visit(&difference_net(a, b, &mut terms)?, 0)?;
    }
    Some(TensorDeviationCertificate {
        upper_bound: proof.upper,
        knot_rectangles: rectangles,
        visited_cells: proof.visited,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::*;

    fn options(max_deviation: f64) -> TensorDeviationOptions {
        TensorDeviationOptions {
            max_deviation,
            max_depth: 24,
            max_cells: 65_536,
        }
    }

    fn affine(
        knots: Vec<f64>,
        coords: &[f64],
        offset: f64,
        weight: f64,
    ) -> BsplineSurface<Vector4> {
        BsplineSurface::new_unchecked(
            (KnotVector::from(knots), KnotVector::bezier_knot(1)),
            coords
                .iter()
                .map(|&x| {
                    [0., 1.]
                        .map(|y| Vector4::new(x * weight, y * weight, offset * weight, weight))
                        .to_vec()
                })
                .collect(),
        )
    }

    #[test]
    fn exact_common_partition_keeps_distinct_sub_epsilon_knots() -> anyhow::Result<()> {
        let t = 0.5 + 1e-10;
        let a = affine(vec![0., 0., 0.5, 1., 1.], &[0., 0.5, 1.], 0., 1.);
        let b = affine(vec![0., 0., t, 1., 1.], &[0., t, 1.], 0., 2.);
        let proof = certify_tensor_deviation(&a, &b, options(1e-8))
            .ok_or_else(|| anyhow::anyhow!("same geometry"))?;
        assert_eq!(proof.knot_rectangles, 3);
        assert!(proof.upper_bound < 1e-8);
        Ok(())
    }

    #[test]
    fn cartesian_translation_is_bounded_and_excess_rejected() -> anyhow::Result<()> {
        let a = affine(vec![0., 0., 1., 1.], &[0., 1.], 0., 1.);
        let b = affine(vec![0., 0., 1., 1.], &[0., 1.], 0.125, 4.);
        let proof = certify_tensor_deviation(&a, &b, options(0.125_000_001))
            .ok_or_else(|| anyhow::anyhow!("translation"))?;
        assert!(proof.upper_bound >= 0.125 && proof.upper_bound < 0.125_000_001);
        assert!(certify_tensor_deviation(&a, &b, options(0.124)).is_none());
        Ok(())
    }

    #[test]
    fn degree_mismatch_and_interior_bump_require_full_domain_proof() -> anyhow::Result<()> {
        let flat = affine(vec![0., 0., 1., 1.], &[0., 1.], 0., 1.);
        let bump = BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(2), KnotVector::bezier_knot(2)),
            (0..3)
                .map(|i| {
                    (0..3)
                        .map(|j| {
                            Vector4::new(
                                f64::from(i) * 0.5,
                                f64::from(j) * 0.5,
                                if i == 1 && j == 1 { 0.4 } else { 0. },
                                1.,
                            )
                        })
                        .collect()
                })
                .collect(),
        );
        let proof = certify_tensor_deviation(&flat, &bump, options(0.100_001))
            .ok_or_else(|| anyhow::anyhow!("interior maximum"))?;
        assert!(proof.upper_bound >= 0.1 && proof.upper_bound <= 0.100_001);
        assert!(proof.visited_cells > 1);
        assert!(certify_tensor_deviation(&flat, &bump, options(0.099)).is_none());
        assert!(
            certify_tensor_deviation(
                &flat,
                &bump,
                TensorDeviationOptions {
                    max_cells: 1,
                    ..options(0.100_001)
                }
            )
            .is_none()
        );
        Ok(())
    }

    #[test]
    fn large_global_homogeneous_scale_does_not_change_bound() -> anyhow::Result<()> {
        let a = affine(vec![0., 0., 1., 1.], &[0., 1.], 3., 1e150);
        let b = affine(vec![0., 0., 1., 1.], &[0., 1.], 3.125, 1e-150);
        let proof = certify_tensor_deviation(&a, &b, options(0.125_000_001))
            .ok_or_else(|| anyhow::anyhow!("scaled translation"))?;
        assert!(proof.upper_bound >= 0.125 && proof.upper_bound < 0.125_000_001);
        Ok(())
    }

    #[test]
    fn rim_certificate_does_not_spend_interior_error() -> anyhow::Result<()> {
        let flat = affine(vec![0., 0., 1., 1.], &[0., 1.], 0., 1.);
        let bump = BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(2), KnotVector::bezier_knot(2)),
            (0..3)
                .map(|i| {
                    (0..3)
                        .map(|j| {
                            Vector4::new(
                                f64::from(i) * 0.5,
                                f64::from(j) * 0.5,
                                if i == 1 && j == 1 { 0.4 } else { 0. },
                                1.,
                            )
                        })
                        .collect()
                })
                .collect(),
        );
        let rim = certify_tensor_rim_deviation(&flat, &bump, options(1e-10))
            .ok_or_else(|| anyhow::anyhow!("fixed rim"))?;
        assert!(rim.side_upper_bounds.iter().all(|&x| x <= 1e-10));
        assert!(certify_tensor_deviation(&flat, &bump, options(1e-10)).is_none());
        Ok(())
    }

    #[test]
    fn nonpositive_weights_and_mismatched_domains_rejected() {
        let a = affine(vec![0., 0., 1., 1.], &[0., 1.], 0., 1.);
        let b = affine(vec![0., 0., 2., 2.], &[0., 1.], 0., 1.);
        let c = affine(vec![0., 0., 1., 1.], &[0., 1.], 0., -1.);
        assert!(certify_tensor_deviation(&a, &b, options(10.)).is_none());
        assert!(certify_tensor_deviation(&a, &c, options(10.)).is_none());
    }
}
