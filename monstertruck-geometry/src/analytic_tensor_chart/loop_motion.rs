//! Interval proof of an entire fixed-endpoint polynomial boundary homotopy.
use super::{
    Arc, Budget, MAX_CELLS, MAX_WORK, TensorChartOptions, box2, coordinates, dot, normalize,
    separated, split_arc,
};
use crate::prelude::{Plane, Point3};
use monstertruck_core::interval::Interval;

/// Bernstein control polygons for the two endpoints of a straight-line
/// homotopy, with a common normalized Bézier parameter.
#[derive(Clone, Debug)]
pub struct PolynomialArcMotion {
    /// Original polynomial Bernstein coefficients, in traversal order.
    pub original: Vec<Point3>,
    /// Replacement polynomial Bernstein coefficients, in traversal order.
    pub replacement: Vec<Point3>,
}

/// Bounds for the complete projected planar trim homotopy.
#[derive(Clone, Copy, Debug)]
pub struct PlanarLoopMotionCertificate {
    /// Maximum absolute distance of any control from the supporting plane.
    pub plane_residual: f64,
    /// Number of visited proof cells.
    pub visited_cells: usize,
}

#[derive(Clone)]
struct Motion {
    original: Arc,
    replacement: Arc,
}

type Projected = [Interval; 2];

fn projected(arc: &Arc, axis: usize) -> Vec<Projected> {
    arc.iter()
        .map(|p| coordinates(axis).map(|i| p[i]))
        .collect()
}

fn differences(arc: &Arc, axis: usize) -> Vec<Projected> {
    arc.windows(2)
        .map(|p| coordinates(axis).map(|i| p[1][i].sub_outward(p[0][i])))
        .collect()
}

fn try_directions(
    vectors: &[Projected],
    derivative: bool,
    work: &mut usize,
    mut predicate: impl FnMut([f64; 2]) -> bool,
) -> Option<bool> {
    let count = vectors.len();
    let mut test = |direction: [f64; 2]| -> Option<bool> {
        *work = work.checked_sub(count.max(1))?;
        Some(direction.iter().all(|x| x.is_finite()) && predicate(direction))
    };
    for d in [[1., 0.], [0., 1.], [1., 1.], [1., -1.]] {
        if test(d)? {
            return Some(true);
        }
    }
    let centers = vectors
        .iter()
        .map(|v| v.map(Interval::mid))
        .collect::<Vec<_>>();
    for (i, &a) in centers.iter().enumerate() {
        if derivative && test(a)? {
            return Some(true);
        }
        for &b in centers.iter().skip(i + 1) {
            let direction = if derivative {
                let Some((a, b)) = normalize(a).zip(normalize(b)) else {
                    continue;
                };
                [a[0] + b[0], a[1] + b[1]]
            } else {
                [a[1] - b[1], b[0] - a[0]]
            };
            if test(direction)? {
                return Some(true);
            }
        }
    }
    Some(false)
}

fn monotone(a: &Motion, b: &Motion, axis: usize, budget: &mut Budget) -> Option<bool> {
    // All curves are polynomial: the derivative Bernstein controls are
    // proportional to consecutive point differences. Positive degree
    // factors do not affect a common strict directional sign.
    let controls = [&a.original, &a.replacement, &b.original, &b.replacement]
        .into_iter()
        .flat_map(|arc| differences(arc, axis))
        .collect::<Vec<_>>();
    try_directions(&controls, true, &mut budget.work, |direction| {
        let bounds = controls
            .iter()
            .map(|&v| dot(v, direction))
            .reduce(Interval::union);
        bounds.is_some_and(|x| x.finite() && x.directed())
    })
}

fn support(points: &[Projected], direction: [f64; 2]) -> Option<Interval> {
    points
        .iter()
        .map(|&p| dot(p, direction))
        .reduce(Interval::union)
        .filter(|x| x.finite())
}

fn correlated_separation(a: &Motion, b: &Motion, axis: usize, budget: &mut Budget) -> Option<bool> {
    let a = [
        projected(&a.original, axis),
        projected(&a.replacement, axis),
    ];
    let b = [
        projected(&b.original, axis),
        projected(&b.replacement, axis),
    ];
    let controls = a.iter().chain(&b).flatten().copied().collect::<Vec<_>>();
    // Compare both hull pairs at the SAME homotopy time. A common strict
    // separating functional at t=0 and t=1 remains separating for all
    // intermediate times, even when unrelated swept boxes overlap.
    try_directions(&controls, false, &mut budget.work, |direction| {
        let Some((a0, a1)) = support(&a[0], direction).zip(support(&a[1], direction)) else {
            return false;
        };
        let Some((b0, b1)) = support(&b[0], direction).zip(support(&b[1], direction)) else {
            return false;
        };
        (a0.hi < b0.lo && a1.hi < b1.lo) || (b0.hi < a0.lo && b1.hi < a1.lo)
    })
}

fn hull(m: &Motion, axis: usize) -> Option<[Interval; 2]> {
    let a = box2(&m.original, axis)?;
    let b = box2(&m.replacement, axis)?;
    Some(std::array::from_fn(|i| a[i].union(b[i])))
}

fn width(m: &Motion, axis: usize) -> Option<f64> {
    Some(
        [box2(&m.original, axis)?, box2(&m.replacement, axis)?]
            .into_iter()
            .flatten()
            .map(Interval::width)
            .fold(0.0, f64::max),
    )
}

fn bisect(m: &Motion, budget: &mut Budget) -> Option<[Motion; 2]> {
    let [original_first, original_last] = split_arc(&m.original, budget)?;
    let [replacement_first, replacement_last] = split_arc(&m.replacement, budget)?;
    Some([
        Motion {
            original: original_first,
            replacement: replacement_first,
        },
        Motion {
            original: original_last,
            replacement: replacement_last,
        },
    ])
}

fn pieces(m: Motion, depth: usize, budget: &mut Budget, out: &mut Vec<Motion>) -> Option<()> {
    budget.visit(m.original.len().checked_add(m.replacement.len())?)?;
    if monotone(&m, &m, budget.options.projection_axis, budget)? {
        out.push(m);
        return Some(());
    }
    if depth >= budget.options.max_depth {
        return None;
    }
    for child in bisect(&m, budget)? {
        pieces(child, depth + 1, budget, out)?;
    }
    Some(())
}

fn pair(a: &Motion, b: &Motion, adjacent: bool, depth: usize, budget: &mut Budget) -> Option<()> {
    budget.visit(
        a.original
            .len()
            .checked_add(a.replacement.len())?
            .checked_add(b.original.len())?
            .checked_add(b.replacement.len())?,
    )?;
    let axis = budget.options.projection_axis;
    let ah = hull(a, axis)?;
    let bh = hull(b, axis)?;
    if !adjacent && (separated(ah, bh) || correlated_separation(a, b, axis, budget)?) {
        return Some(());
    }
    if adjacent && monotone(a, b, axis, budget)? {
        return Some(());
    }
    if depth >= budget.options.max_depth {
        return None;
    }
    let aw = width(a, axis)?;
    let bw = width(b, axis)?;
    if aw >= bw {
        let [first, last] = bisect(a, budget)?;
        pair(&first, b, false, depth + 1, budget)?;
        pair(&last, b, adjacent, depth + 1, budget)
    } else {
        let [first, last] = bisect(b, budget)?;
        pair(a, &first, adjacent, depth + 1, budget)?;
        pair(a, &last, false, depth + 1, budget)
    }
}

type Interval3 = [Interval; 3];

fn dot3(a: Interval3, b: Interval3) -> Interval {
    a.into_iter()
        .zip(b)
        .fold(Interval::point(0.0), |acc, (x, y)| {
            acc.add_outward(x.mul_outward(y))
        })
}

struct PlaneProjection {
    origin: Point3,
    basis: [Interval3; 2],
    normal: Interval3,
    length: Interval,
}

impl PlaneProjection {
    fn new(plane: &Plane) -> Option<Self> {
        let [origin, first, second] = plane.defining_points();
        let difference = |p: Point3| {
            std::array::from_fn(|i| Interval::point(p[i]).sub_outward(Interval::point(origin[i])))
        };
        let first_axis: Interval3 = difference(first);
        let second_axis: Interval3 = difference(second);
        let normal = std::array::from_fn(|i| {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            first_axis[j]
                .mul_outward(second_axis[k])
                .sub_outward(first_axis[k].mul_outward(second_axis[j]))
        });
        let length = normal
            .iter()
            .fold(Interval::point(0.0), |acc, x| acc.add_outward(x.square()))
            .sqrt()?;
        (length.lo > 0.0).then_some(Self {
            origin,
            basis: [first_axis, second_axis],
            normal,
            length,
        })
    }

    fn controls(
        &self,
        points: &[Point3],
        max_plane_residual: f64,
        residual: &mut f64,
    ) -> Option<Arc> {
        points
            .iter()
            .map(|p| {
                let xyz: Interval3 = std::array::from_fn(|i| {
                    Interval::point(p[i]).sub_outward(Interval::point(self.origin[i]))
                });
                if !xyz.iter().all(|x| x.finite()) {
                    return None;
                }
                let distance = dot3(xyz, self.normal).checked_div(self.length)?.magnitude();
                if distance > max_plane_residual {
                    return None;
                }
                *residual = residual.max(distance);
                // Dot products with the two exact plane axes are invariant under
                // orthogonal projection onto that plane. This certifies the real
                // trimmed plane, not a Cartesian drop of near-planar 3D curves.
                let [u, v] = self.basis.map(|axis| dot3(xyz, axis));
                (u.finite() && v.finite()).then_some([
                    u,
                    v,
                    Interval::point(0.0),
                    Interval::point(1.0),
                ])
            })
            .collect()
    }
}

fn prepare_loops(
    loops: &[Vec<PolynomialArcMotion>],
    projection: &PlaneProjection,
    max_plane_residual: f64,
    residual: &mut f64,
    budget: &mut Budget,
) -> Option<Vec<Vec<Motion>>> {
    let mut all = Vec::new();
    for wire in loops {
        if wire.len() < 2 {
            return None;
        }
        let mut out = Vec::new();
        for (i, m) in wire.iter().enumerate() {
            if m.original.len() < 2
                || m.replacement.len() < 2
                || m.original.len() > 33
                || m.replacement.len() > 33
                || m.original.first() != m.replacement.first()
                || m.original.last() != m.replacement.last()
                || m.original.last() != wire[(i + 1) % wire.len()].original.first()
            {
                return None;
            }
            let m = Motion {
                original: projection.controls(&m.original, max_plane_residual, residual)?,
                replacement: projection.controls(&m.replacement, max_plane_residual, residual)?,
            };
            pieces(m, 0, budget, &mut out)?;
        }
        if out.len() < 3 {
            return None;
        }
        all.push(out);
    }
    Some(all)
}

fn certify_pairs(all: &[Vec<Motion>], budget: &mut Budget) -> Option<()> {
    if all.is_empty() {
        return None;
    }
    for (i, wire) in all.iter().enumerate() {
        for (j, a) in wire.iter().enumerate() {
            for (k, b) in wire.iter().enumerate().skip(j + 1) {
                if j == 0 && k == wire.len() - 1 {
                    pair(b, a, true, 0, budget)?;
                } else {
                    pair(a, b, k == j + 1, 0, budget)?;
                }
            }
            for other in all.iter().skip(i + 1) {
                for b in other {
                    pair(a, b, false, 0, budget)?;
                }
            }
        }
    }
    Some(())
}

/// Certify a continuous isotopy of all closed planar trim loops.
///
/// Each edge moves linearly between polynomial curves in a common normalized
/// parameter; every original vertex is fixed. The exact in-plane dot-product
/// chart is one-to-one on the supporting plane. Swept hull separation and common directed
/// derivatives at joins preclude crossings throughout the deformation.
/// Nesting, orientation and connectivity of the original valid loops cannot
/// change. Plane incidence is bounded separately.
#[must_use = "a planar trim update requires the whole homotopy proof"]
pub fn certify_planar_loop_motion(
    plane: &Plane,
    loops: &[Vec<PolynomialArcMotion>],
    max_plane_residual: f64,
    max_depth: usize,
    max_cells: usize,
) -> Option<PlanarLoopMotionCertificate> {
    if !max_plane_residual.is_finite()
        || max_plane_residual < 0.0
        || max_depth > 64
        || !(1..=MAX_CELLS).contains(&max_cells)
    {
        return None;
    }
    let projection = PlaneProjection::new(plane)?;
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
    let mut residual = 0.0_f64;
    let all = prepare_loops(
        loops,
        &projection,
        max_plane_residual,
        &mut residual,
        &mut budget,
    )?;
    certify_pairs(&all, &mut budget)?;
    Some(PlanarLoopMotionCertificate {
        plane_residual: residual,
        visited_cells: budget.visited,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn p(x: f64, y: f64) -> Point3 { Point3::new(x, y, 0.0) }
    #[test]
    fn curved_boundary_and_crossing_homotopy() {
        let pts = [p(0., 0.), p(1., 0.), p(1., 1.), p(0., 1.)];
        let mut wire = (0..4)
            .map(|i| PolynomialArcMotion {
                original: vec![pts[i], pts[(i + 1) % 4]],
                replacement: vec![pts[i], pts[(i + 1) % 4]],
            })
            .collect::<Vec<_>>();
        wire[0].replacement = vec![pts[0], p(0.3, -0.1), p(0.7, -0.1), pts[1]];
        assert!(
            certify_planar_loop_motion(&Plane::xy(), &[wire.clone()], 1e-10, 24, 65_536).is_some()
        );
        wire[0].replacement = vec![pts[0], p(0.3, 2.), p(0.7, 2.), pts[1]];
        assert!(certify_planar_loop_motion(&Plane::xy(), &[wire], 1e-10, 24, 65_536).is_none());
    }
}
