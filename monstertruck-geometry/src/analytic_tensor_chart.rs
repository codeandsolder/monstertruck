//! Global injectivity of a continuous rational tensor's Cartesian projection.
//!
//! Certify every positive knot rectangle's oriented Jacobian, and prove that
//! the complete projected boundary is a simple closed curve. In two
//! dimensions this gives degree one on the bounded image and zero outside;
//! the nonzero oriented local Jacobians preclude folds or multiple coverage.
//! At a C0 knot line the shared regular trace has opposite incident sides;
//! the four positively oriented sectors at a knot crossing have winding one.
//! This is not restricted to convex charts or one global monotone direction.
use crate::{
    IntervalBezierSpan, RationalControlBounds,
    analytic_bezier_partition::{continuous_axis_partition, same_rational_boundary},
    analytic_tensor_partition::{Arc, Net, boundary_spans, extract, split},
    prelude::{BsplineSurface, Vector4},
};
use monstertruck_core::interval::Interval;

mod loop_motion;
pub use loop_motion::{
    PlanarLoopMotionCertificate, PolynomialArcMotion, certify_planar_loop_motion,
};

const MAX_CELLS: usize = 1 << 20;
const MAX_WORK: usize = 1 << 26;

/// Explicit work policy for complete chart and boundary certification.
#[derive(Clone, Copy, Debug)]
pub struct TensorChartOptions {
    /// Cartesian coordinate omitted by the projection (0, 1 or 2).
    pub projection_axis: usize,
    /// Expected sign of the projected Jacobian in cyclic coordinate order.
    pub positive: bool,
    /// Maximum subdivision depth.
    pub max_depth: usize,
    /// Maximum visited surface, boundary and boundary-pair proof cells.
    pub max_cells: usize,
}

/// Full-domain regular and injective projection certificate.
#[derive(Clone, Copy, Debug)]
pub struct TensorChartCertificate {
    /// Count of original positive knot rectangles.
    pub knot_rectangles: usize,
    /// Number of individually injective boundary pieces.
    pub boundary_pieces: usize,
    /// Total visited proof cells.
    pub visited_cells: usize,
}

struct Budget {
    options: TensorChartOptions,
    visited: usize,
    work: usize,
}

impl Budget {
    fn visit(&mut self, work: usize) -> Option<()> {
        self.visited = self.visited.checked_add(1)?;
        self.work = self.work.checked_sub(work)?;
        (self.visited <= self.options.max_cells).then_some(())
    }
}

const fn coordinates(axis: usize) -> [usize; 2] { [(axis + 1) % 3, (axis + 2) % 3] }

fn certify_jacobian(net: &Net, depth: usize, budget: &mut Budget) -> Option<()> {
    let nu = net.len();
    let nv = net.first()?.len();
    budget.visit(nu.checked_mul(nv)?)?;
    let bounds = RationalControlBounds::from_controls(net.iter().flatten())?;
    let du = bounds.derivative(net.windows(2).flat_map(|p| p[0].iter().zip(&p[1])), nu - 1)?;
    let dv = bounds.derivative(
        net.iter()
            .flat_map(|p| p.windows(2).map(|p| (&p[0], &p[1]))),
        nv - 1,
    )?;
    let [x, y] = coordinates(budget.options.projection_axis);
    let jacobian = du[x]
        .mul_outward(dv[y])
        .sub_outward(du[y].mul_outward(dv[x]));
    if jacobian.directed() && jacobian.finite() {
        return ((jacobian.lo > 0.0) == budget.options.positive).then_some(());
    }
    if depth >= budget.options.max_depth {
        return None;
    }
    let along_u = depth.is_multiple_of(2);
    budget.work = budget
        .work
        .checked_sub(
            nu.checked_mul(nv)?
                .checked_mul(if along_u { nu } else { nv })?,
        )?;
    for child in split(net, along_u)? {
        certify_jacobian(&child, depth + 1, budget)?;
    }
    Some(())
}

fn derivative(arc: &Arc, axis: usize) -> Option<[Interval; 2]> {
    let bounds = RationalControlBounds::from_controls(arc)?;
    let rate = bounds.derivative(
        arc.windows(2).map(|p| (&p[0], &p[1])),
        arc.len().checked_sub(1)?,
    )?;
    Some(coordinates(axis).map(|i| rate[i]))
}

fn box2(arc: &Arc, axis: usize) -> Option<[Interval; 2]> {
    let bounds = RationalControlBounds::from_controls(arc)?;
    Some(coordinates(axis).map(|i| bounds.position[i]))
}

fn split_arc(arc: &Arc, budget: &mut Budget) -> Option<[Arc; 2]> {
    budget.work = budget.work.checked_sub(arc.len().checked_mul(arc.len())?)?;
    let [a, b] = IntervalBezierSpan {
        values: arc.clone(),
        parameter: [0.0, 1.0],
    }
    .split()?;
    Some([a.values, b.values])
}

fn normalize(v: [f64; 2]) -> Option<[f64; 2]> {
    let length = v[0].hypot(v[1]);
    (length.is_finite() && length > 0.0).then_some([v[0] / length, v[1] / length])
}

fn dot(v: [Interval; 2], direction: [f64; 2]) -> Interval {
    v[0].scale(direction[0])
        .add_outward(v[1].scale(direction[1]))
}

fn same_direction(a: [Interval; 2], b: [Interval; 2]) -> bool {
    // At a regular join the two tangents admit a common directed separating
    // linear functional unless they are exactly antiparallel. Its value need
    // not be exact: we certify the actual chosen binary64 functional.
    let candidate = normalize(a.map(Interval::mid))
        .zip(normalize(b.map(Interval::mid)))
        .map(|(a, b)| [a[0] + b[0], a[1] + b[1]]);
    [[1., 0.], [0., 1.], [1., 1.], [1., -1.]]
        .into_iter()
        .chain(candidate)
        .any(|direction| {
            let first = dot(a, direction);
            let last = dot(b, direction);
            first.finite()
                && last.finite()
                && ((first.lo > 0.0 && last.lo > 0.0) || (first.hi < 0.0 && last.hi < 0.0))
        })
}

fn monotone_pieces(arc: Arc, depth: usize, budget: &mut Budget, out: &mut Vec<Arc>) -> Option<()> {
    budget.visit(arc.len())?;
    let rate = derivative(&arc, budget.options.projection_axis)?;
    if rate.iter().any(|r| r.finite() && r.directed()) || same_direction(rate, rate) {
        out.push(arc);
        return Some(());
    }
    if depth >= budget.options.max_depth {
        return None;
    }
    for child in split_arc(&arc, budget)? {
        monotone_pieces(child, depth + 1, budget, out)?;
    }
    Some(())
}

fn separated(a: [Interval; 2], b: [Interval; 2]) -> bool {
    (0..2).any(|i| a[i].hi < b[i].lo || b[i].hi < a[i].lo)
}

// A pair shares at most the trailing endpoint of its first member and
// the leading endpoint of its second. Refinement must preserve adjacency
// only in the subpair containing that endpoint, for static and moving arcs.
fn refine_pair<T>(
    [a, b]: [&T; 2],
    widths: [f64; 2],
    adjacent: bool,
    depth: usize,
    budget: &mut Budget,
    split: impl Fn(&T, &mut Budget) -> Option<[T; 2]>,
    visit: impl Fn(&T, &T, bool, usize, &mut Budget) -> Option<()>,
) -> Option<()> {
    if depth >= budget.options.max_depth {
        return None;
    }
    let depth = depth + 1;
    if widths[0] >= widths[1] {
        let [first, last] = split(a, budget)?;
        visit(&first, b, false, depth, budget)?;
        visit(&last, b, adjacent, depth, budget)
    } else {
        let [first, last] = split(b, budget)?;
        visit(a, &first, adjacent, depth, budget)?;
        visit(a, &last, false, depth, budget)
    }
}

fn disjoint_arcs(
    a: &Arc,
    b: &Arc,
    adjacent: bool,
    depth: usize,
    budget: &mut Budget,
) -> Option<()> {
    budget.visit(a.len().checked_add(b.len())?)?;
    let axis = budget.options.projection_axis;
    let abox = box2(a, axis)?;
    let bbox = box2(b, axis)?;
    if !adjacent && separated(abox, bbox) {
        return Some(());
    }
    if adjacent && same_direction(derivative(a, axis)?, derivative(b, axis)?) {
        // The end of a and the start of b are the same algebraic point,
        // by construction. Strict monotonicity in a common direction
        // places their open arcs on opposite sides of its level line.
        return Some(());
    }
    let widths = [abox, bbox].map(|bounds| bounds.iter().map(|x| x.width()).fold(0.0, f64::max));
    refine_pair(
        [a, b],
        widths,
        adjacent,
        depth,
        budget,
        split_arc,
        disjoint_arcs,
    )
}

/// Prove a finite projected open curve is regular and one-to-one. The caller
/// must establish exact shared endpoints of consecutive source spans before
/// projecting them into a common frame. Their first two homogeneous spatial
/// coordinates describe that projection; the third coordinate is ignored.
pub(crate) fn certify_open_projected_arcs(
    arcs: Vec<Arc>,
    max_depth: usize,
    max_cells: usize,
) -> Option<usize> {
    if arcs.is_empty() || max_depth > 64 || !(1..=MAX_CELLS).contains(&max_cells) {
        return None;
    }
    let mut budget = Budget {
        options: TensorChartOptions {
            projection_axis: 2,
            positive: true,
            max_depth,
            max_cells,
        },
        visited: 0,
        work: MAX_WORK,
    };
    let mut pieces = Vec::new();
    for arc in arcs {
        monotone_pieces(arc, 0, &mut budget, &mut pieces)?;
    }
    let count = pieces.len();
    if count.checked_mul(count.checked_sub(1)?)? / 2 > max_cells.checked_sub(budget.visited)? {
        return None;
    }
    for i in 0..count {
        for j in i + 1..count {
            disjoint_arcs(&pieces[i], &pieces[j], j == i + 1, 0, &mut budget)?;
        }
    }
    Some(count)
}

fn partitions(surface: &BsplineSurface<Vector4>) -> Option<[Vec<f64>; 2]> {
    let controls = surface.control_points();
    let nv = controls.first()?.len();
    if controls.iter().any(|r| r.len() != nv) {
        return None;
    }
    let u = continuous_axis_partition(surface.knot_vector_u().as_ref(), controls.len(), |i, j| {
        controls
            .get(i)
            .zip(controls.get(j))
            .is_some_and(|(a, b)| same_rational_boundary(a.iter().zip(b)))
    })?;
    let v = continuous_axis_partition(surface.knot_vector_v().as_ref(), nv, |i, j| {
        controls.iter().all(|r| r.get(i).zip(r.get(j)).is_some())
            && same_rational_boundary(controls.iter().filter_map(|r| r.get(i).zip(r.get(j))))
    })?;
    Some([u, v])
}

/// Prove a continuous, regular and globally injective Cartesian graph over
/// the entire active rectangular parameter domain.
///
/// Supports nonconvex
/// projected boundaries, differing interior knot multiplicities and rational
/// weights. A fully repeated interior seam is accepted only with exactly
/// equal homogeneous boundary curves up to one common positive scale.
///
/// The proof uses outward-rounded Jacobian bounds and pairwise separation of
/// adaptively subdivided, individually monotone projected boundary curves.
/// None indicates failed or unresolved geometry, or a work limit.
#[must_use = "surface replacement requires a regular one-to-one chart"]
pub fn certify_tensor_chart(
    surface: &BsplineSurface<Vector4>,
    options: TensorChartOptions,
) -> Option<TensorChartCertificate> {
    if options.projection_axis >= 3
        || options.max_depth > 64
        || !(1..=MAX_CELLS).contains(&options.max_cells)
    {
        return None;
    }
    let [u, v] = partitions(surface)?;
    let nu = u.len() - 1;
    let nv = v.len() - 1;
    let rectangles = nu.checked_mul(nv)?;
    if rectangles > options.max_cells {
        return None;
    }
    let first = surface.control_points().first()?.first()?;
    let origin = [first.x / first.w, first.y / first.w, first.z / first.w];
    if !origin.iter().all(|x| x.is_finite()) {
        return None;
    }
    let patches = extract(surface, &u, &v, origin)?;
    if patches.len() != rectangles {
        return None;
    }
    let mut budget = Budget {
        options,
        visited: 0,
        work: MAX_WORK,
    };
    for patch in &patches {
        certify_jacobian(patch, 0, &mut budget)?;
    }
    let mut pieces = Vec::new();
    for arc in boundary_spans(&patches, nu, nv)?.into_iter().flatten() {
        monotone_pieces(arc, 0, &mut budget, &mut pieces)?;
    }
    let count = pieces.len();
    if count < 4
        || count.checked_mul(count - 1)? / 2 > options.max_cells.checked_sub(budget.visited)?
    {
        return None;
    }
    for i in 0..count {
        for j in i + 1..count {
            if i == 0 && j == count - 1 {
                disjoint_arcs(&pieces[j], &pieces[i], true, 0, &mut budget)?;
            } else {
                disjoint_arcs(&pieces[i], &pieces[j], j == i + 1, 0, &mut budget)?;
            }
        }
    }
    Some(TensorChartCertificate {
        knot_rectangles: rectangles,
        boundary_pieces: count,
        visited_cells: budget.visited,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::KnotVector;

    fn options() -> TensorChartOptions {
        TensorChartOptions {
            projection_axis: 2,
            positive: true,
            max_depth: 24,
            max_cells: 65536,
        }
    }

    fn ring(steps: u32) -> BsplineSurface<Vector4> {
        let knots = KnotVector::from(
            std::iter::once(0.0)
                .chain((0..=steps).map(f64::from))
                .chain(std::iter::once(f64::from(steps)))
                .collect::<Vec<_>>(),
        );
        BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(1), knots),
            [1.0, 2.0]
                .into_iter()
                .map(|r| {
                    (0..=steps)
                        .map(|i| {
                            let t = f64::from(i) * std::f64::consts::FRAC_PI_3;
                            Vector4::new(r * t.cos(), r * t.sin(), 0.0, 1.0)
                        })
                        .collect()
                })
                .collect(),
        )
    }

    #[test]
    fn nonconvex_chart_with_no_global_monotone_direction_is_injective() -> anyhow::Result<()> {
        let proof = certify_tensor_chart(&ring(4), options())
            .ok_or_else(|| anyhow::anyhow!("240 degree chart"))?;
        assert_eq!(proof.knot_rectangles, 4);
        assert!(proof.boundary_pieces >= 10);
        Ok(())
    }

    #[test]
    fn locally_positive_overlapping_chart_is_rejected() {
        assert!(certify_tensor_chart(&ring(7), options()).is_none());
    }

    #[test]
    fn narrow_fold_is_rejected_despite_simple_corners() {
        let t = 0.5 + 1e-10;
        let s = BsplineSurface::new_unchecked(
            (
                KnotVector::from(vec![0., 0., 0.5, t, 1., 1.]),
                KnotVector::bezier_knot(1),
            ),
            [0., 0.6, 0.5, 1.]
                .into_iter()
                .map(|x| [0., 1.].map(|y| Vector4::new(x, y, 0., 1.)).to_vec())
                .collect(),
        );
        assert!(certify_tensor_chart(&s, options()).is_none());
    }

    #[test]
    fn full_multiplicity_continuous_scaled_seam_is_supported() {
        let make = |shift: f64| {
            BsplineSurface::new_unchecked(
                (
                    KnotVector::from(vec![0., 0., 0.5, 0.5, 1., 1.]),
                    KnotVector::bezier_knot(1),
                ),
                [(0., 1.), (0.5, 1.), (0.5 + shift, 2.), (1., 2.)]
                    .into_iter()
                    .map(|(x, w)| [0., 1.].map(|y| Vector4::new(x * w, y * w, 0., w)).to_vec())
                    .collect(),
            )
        };
        assert!(certify_tensor_chart(&make(0.), options()).is_some());
        assert!(certify_tensor_chart(&make(0.01), options()).is_none());
    }
}
