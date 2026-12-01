//! Two-sided graph distance over a common triangulated planar domain.
//!
//! The difference of the two continuous piecewise-affine height fields is
//! affine on each intersection of an old and a new triangle. Its extrema
//! occur at overlay vertices. For a complete interior vertex star and a
//! triangulation of its unchanged perimeter, those are boundary vertices
//! (equal heights), the removed center and spoke/diagonal intersections.
use super::{Interval, planar};
use std::collections::BTreeSet;

type P = [f64; 2];
type V = [Interval; 2];

fn difference(a: P, b: P) -> V {
    std::array::from_fn(|i| Interval::point(a[i]).sub_outward(Interval::point(b[i])))
}

fn det(a: V, b: V) -> Interval { a[0].mul_outward(b[1]).sub_outward(a[1].mul_outward(b[0])) }

fn center_error(points: &[P], heights: &[f64], center: usize, tri: [usize; 3]) -> Option<f64> {
    let [origin, second, third] = tri.map(|i| points[i]);
    let center_point = points[center];
    let first_direction = difference(second, origin);
    let second_direction = difference(third, origin);
    let offset = difference(center_point, origin);
    let determinant = det(first_direction, second_direction);
    let unit = Interval::range(0.0, 1.0);
    let first_weight = det(offset, second_direction)
        .checked_div(determinant)?
        .intersection(unit)?;
    let second_weight = det(first_direction, offset)
        .checked_div(determinant)?
        .intersection(unit)?;
    let [ha, hb, hc] = tri.map(|i| Interval::point(heights[i]));
    let delta = ha
        .sub_outward(Interval::point(heights[center]))
        .add_outward(hb.sub_outward(ha).mul_outward(first_weight))
        .add_outward(hc.sub_outward(ha).mul_outward(second_weight));
    delta.finite().then_some(delta.magnitude())
}

// A proper crossing has both parameters strictly between zero and one.
// Use exact orientation for classification and outward-rounded interval
// arithmetic for both interpolation parameters.
fn crossing_error(
    points: &[P],
    heights: &[f64],
    left: [usize; 2],
    right: [usize; 2],
) -> Option<f64> {
    let [left_start, left_end] = left.map(|i| points[i]);
    let [right_start, right_end] = right.map(|i| points[i]);
    let [ac, ad, ca, cb] = [
        planar::turn(left_start, left_end, right_start),
        planar::turn(left_start, left_end, right_end),
        planar::turn(right_start, right_end, left_start),
        planar::turn(right_start, right_end, left_end),
    ];
    if ![ac, ad, ca, cb].into_iter().all(f64::is_finite) {
        return None;
    }
    let opposite = |x: f64, y: f64| (x < 0.0 && y > 0.0) || (x > 0.0 && y < 0.0);
    if !opposite(ac, ad) || !opposite(ca, cb) {
        return Some(0.0);
    }
    let left_vector = difference(left_end, left_start);
    let right_vector = difference(right_end, right_start);
    let offset = difference(right_start, left_start);
    let denominator = det(left_vector, right_vector);
    let unit = Interval::range(0.0, 1.0);
    let left_parameter = det(offset, right_vector)
        .checked_div(denominator)?
        .intersection(unit)?;
    let right_parameter = det(offset, left_vector)
        .checked_div(denominator)?
        .intersection(unit)?;
    let [ha, hb] = left.map(|i| Interval::point(heights[i]));
    let [hc, hd] = right.map(|i| Interval::point(heights[i]));
    let delta = ha
        .sub_outward(hc)
        .add_outward(hb.sub_outward(ha).mul_outward(left_parameter))
        .sub_outward(hd.sub_outward(hc).mul_outward(right_parameter));
    delta.finite().then_some(delta.magnitude())
}

fn contains_center(points: &[P], center: usize, tri: [usize; 3]) -> Option<bool> {
    let mut inside = true;
    for (a, b) in planar::edges(&tri) {
        let turn = planar::turn(points[a], points[b], points[center]);
        if !turn.is_finite() {
            return None;
        }
        inside &= turn >= 0.0;
    }
    Some(inside)
}

const fn boundary_edge(a: usize, b: usize, count: usize) -> bool {
    (a + 1) % count == b || (b + 1) % count == a
}

fn diagonal_error(points: &[P], heights: &[f64], center: usize, edge: [usize; 2]) -> Option<f64> {
    let [a, b] = edge;
    if boundary_edge(a, b, center) {
        return Some(0.0);
    }
    let mut bound = 0.0_f64;
    for i in 0..center {
        if i == a || i == b {
            continue;
        }
        // Collinear overlap or endpoint-only contact cannot create an
        // additional overlay vertex: every endpoint is either the
        // center (evaluated by the containing triangle) or an unchanged
        // boundary vertex of the common positively oriented disk.
        bound = bound.max(crossing_error(points, heights, [center, i], edge)?);
    }
    Some(bound)
}

/// Both triangulations must have the same simple projected boundary, and
/// every old fan triangle and new triangle must be positively oriented.
/// The interior center is the last point; other points are in boundary order.
/// No near-incidence classification is used.
pub(super) fn height_error(points: &[P], heights: &[f64], triangles: &[[usize; 3]]) -> Option<f64> {
    let center = points.len().checked_sub(1)?;
    if center < 3 || heights.len() != points.len() {
        return None;
    }
    let mut bound = 0.0_f64;
    let mut found = false;
    let mut diagonals = BTreeSet::new();
    for &tri in triangles {
        // Center on a new diagonal belongs to both incident triangles;
        // both interpolate the same height along the common edge.
        if contains_center(points, center, tri)? {
            bound = bound.max(center_error(points, heights, center, tri)?);
            found = true;
        }
        for (a, b) in planar::edges(&tri) {
            if !boundary_edge(a, b, center) {
                diagonals.insert([a.min(b), a.max(b)]);
            }
        }
    }
    if !found {
        return None;
    }
    for edge in diagonals {
        bound = bound.max(diagonal_error(points, heights, center, edge)?);
    }
    Some(bound)
}

// Work bound, not a geometric threshold. The cubic dynamic program is
// attempted only when the initial constrained triangulation fails its
// budget. Ordinary large vertex stars retain the direct triangulation path.
const MAX_SEARCH_STATES: usize = 262_144;

#[derive(Clone, Copy)]
struct State {
    error: f64,
    split: usize,
}

// Minimax triangulation of the unchanged simple oriented boundary. A
// combinatorial triangulation with all projected triangles strictly
// positive and the original directed boundary has multiplicity one by
// winding, including for nonconvex boundaries. No arbitrary geometric
// diagonal heuristic is needed. Each subproblem charges its closing edge;
// each triangle charges the removed center if it contains that point.
pub(super) fn bounded_triangulation(
    points: &[P],
    heights: &[f64],
    limit: f64,
) -> Option<(Vec<[usize; 3]>, f64)> {
    let n = points.len().checked_sub(1)?;
    if n < 3 || heights.len() != points.len() || n.checked_pow(3)? > MAX_SEARCH_STATES {
        return None;
    }
    let mut edge_costs = vec![None; n * n];
    let mut states = vec![None::<State>; n * n];
    for a in 0..n - 1 {
        states[a * n + a + 1] = Some(State {
            error: 0.0,
            split: a,
        });
        for b in a + 1..n {
            edge_costs[a * n + b] =
                diagonal_error(points, heights, n, [a, b]).filter(|&e| e <= limit);
        }
    }
    for width in 2..n {
        for a in 0..n - width {
            let b = a + width;
            let Some(edge) = edge_costs[a * n + b] else {
                continue;
            };
            for k in a + 1..b {
                let (Some(left), Some(right)) = (states[a * n + k], states[k * n + b]) else {
                    continue;
                };
                let turn = planar::turn(points[a], points[k], points[b]);
                if !turn.is_finite() || turn <= 0.0 {
                    continue;
                }
                let tri = [a, k, b];
                let center = if contains_center(points, n, tri)? {
                    let Some(error) = center_error(points, heights, n, tri) else {
                        continue;
                    };
                    error
                } else {
                    0.0
                };
                let error = edge.max(left.error).max(right.error).max(center);
                if error <= limit && states[a * n + b].is_none_or(|old| error < old.error) {
                    states[a * n + b] = Some(State { error, split: k });
                }
            }
        }
    }
    let root = states[n - 1]?;
    let mut work = vec![(0, n - 1)];
    let mut triangles = Vec::with_capacity(n - 2);
    while let Some((a, b)) = work.pop() {
        if b == a + 1 {
            continue;
        }
        let k = states[a * n + b]?.split;
        triangles.push([a, k, b]);
        work.extend([(a, k), (k, b)]);
    }
    // The full overlay proof is shared with the direct triangulation.
    // Recheck the constructed domain's error before returning the candidate.
    let bound = height_error(points, heights, &triangles)?;
    (triangles.len() == n - 2 && bound <= limit && bound <= root.error)
        .then_some((triangles, bound))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn saddle_crossing_can_dominate_center_error() -> Result<(), Box<dyn std::error::Error>> {
        let points = [
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [0.5, 0.0],
        ];
        // The center lies exactly on the new triangle's affine plane, but
        // a spoke crosses the new diagonal and disagrees away from center.
        let heights = [1.0, -1.0, 1.0, -1.0, 0.5];
        let triangles = [[0, 1, 2], [0, 2, 3]];
        let error = height_error(&points, &heights, &triangles).ok_or("overlay bound")?;
        assert!((0.8..0.8 + 1e-12).contains(&error), "{error}");
        Ok(())
    }

    #[test]
    fn coplanar_tilt_and_collinear_diagonal_are_handled() -> Result<(), Box<dyn std::error::Error>>
    {
        let points = [
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [0.0, 0.0],
        ];
        let heights = [1.0, 3.0, 5.0, 3.0, 3.0];
        let triangles = [[0, 1, 2], [0, 2, 3]];
        let error = height_error(&points, &heights, &triangles).ok_or("overlay bound")?;
        assert!(error < 1e-12);
        Ok(())
    }
}
