//! Shared exact-orientation predicates for polygonal planar source evidence.
//!
//! Use robust predicates for the actual projected coordinates; no geometric
//! tolerance is hidden in winding, crossing or orientation decisions.
use crate::spatial::{Bounds, Entry, Tree};
use robust::{Coord, orient2d};

type Point = Coord<f64>;

/// Test the closed axis-aligned bounds of a segment.
#[must_use = "Use the result when certifying planar geometry"]
pub fn in_bounds(a: Point, b: Point, p: Point) -> bool {
    p.x >= a.x.min(b.x) && p.x <= a.x.max(b.x) && p.y >= a.y.min(b.y) && p.y <= a.y.max(b.y)
}

/// Test exact collinearity and membership in the closed segment.
#[must_use = "Use the result when certifying planar geometry"]
pub fn on_segment(a: Point, b: Point, p: Point) -> bool {
    orient2d(a, b, p) == 0.0 && in_bounds(a, b, p)
}

fn opposite(a: f64, b: f64) -> bool { (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0) }

fn turns(a: Point, b: Point, c: Point, d: Point) -> [f64; 4] {
    [
        orient2d(a, b, c),
        orient2d(a, b, d),
        orient2d(c, d, a),
        orient2d(c, d, b),
    ]
}

/// Detect a transverse segment crossing or nonfinite orientation.
#[must_use = "Use the result when certifying planar geometry"]
pub fn proper_crossing(a: Point, b: Point, c: Point, d: Point) -> bool {
    let orientation = turns(a, b, c, d);
    orientation.iter().any(|v| !v.is_finite())
        || (opposite(orientation[0], orientation[1]) && opposite(orientation[2], orientation[3]))
}

/// Detect any segment contact, including endpoint and collinear contact.
#[must_use = "Use the result when certifying planar geometry"]
pub fn intersects(a: Point, b: Point, c: Point, d: Point) -> bool {
    let orientation = turns(a, b, c, d);
    orientation.iter().any(|v| !v.is_finite())
        || (opposite(orientation[0], orientation[1]) && opposite(orientation[2], orientation[3]))
        || (orientation[0] == 0.0 && in_bounds(a, b, c))
        || (orientation[1] == 0.0 && in_bounds(a, b, d))
        || (orientation[2] == 0.0 && in_bounds(c, d, a))
        || (orientation[3] == 0.0 && in_bounds(c, d, b))
}

/// Positive-area overlap of two projected triangles.
///
/// Shared edges or vertices alone do not overlap. Reject nonfinite
/// arithmetic.
#[must_use = "Use the result when certifying planar geometry"]
pub fn triangle_interiors_overlap(a: [Point; 3], b: [Point; 3]) -> bool {
    let sign_a = orient2d(a[0], a[1], a[2]);
    let sign_b = orient2d(b[0], b[1], b[2]);
    if !sign_a.is_finite() || !sign_b.is_finite() {
        return true;
    }
    if sign_a == 0.0 || sign_b == 0.0 {
        return false;
    }
    let separated = |a: [Point; 3], b: [Point; 3], sign: f64| {
        (0..3).any(|i| {
            b.iter().all(|&p| {
                let turn = orient2d(a[i], a[(i + 1) % 3], p);
                turn.is_finite() && if sign > 0.0 { turn <= 0.0 } else { turn >= 0.0 }
            })
        })
    };
    !separated(a, b, sign_a) && !separated(b, a, sign_b)
}

fn edge_entry(index: usize, points: &[Point]) -> Option<Entry<usize>> {
    let a = points[index];
    let b = points[(index + 1) % points.len()];
    Some(Entry {
        value: index,
        bounds: Bounds::from_points([[a.x, a.y], [b.x, b.y]])?,
    })
}

fn edges_of(points: &[Point]) -> Option<Vec<Entry<usize>>> {
    (0..points.len())
        .map(|index| edge_entry(index, points))
        .collect()
}

fn contact(a: &[Point], i: usize, b: &[Point], j: usize) -> bool {
    intersects(a[i], a[(i + 1) % a.len()], b[j], b[(j + 1) % b.len()])
}

fn simple_boundary(points: &[Point]) -> Option<()> {
    let entries = edges_of(points)?;
    let tree = Tree::build(entries.clone())?;
    let count = points.len();
    let mut work = usize::MAX;
    for entry in entries {
        let i = entry.value;
        tree.visit(entry.bounds, &mut work, &mut |j| {
            // Each unordered, nonadjacent pair is checked exactly once.
            if j <= i + 1 || (i == 0 && j + 1 == count) {
                return Some(());
            }
            (!contact(points, i, points, j)).then_some(())
        })?;
    }
    Some(())
}

/// Test whether two polygonal boundaries have no contact.
///
/// Uses a spatial broad phase; exact orientation still decides every
/// overlapping candidate, including collinear overlap and touching.
#[must_use = "Use the result when certifying planar geometry"]
pub fn disjoint_boundaries(a: &[Point], b: &[Point]) -> bool {
    if a.len() < 3 || b.len() < 3 {
        return false;
    }
    let Some(entries) = edges_of(a) else {
        return false;
    };
    let Some(tree) = edges_of(b).and_then(Tree::build) else {
        return false;
    };
    let mut work = usize::MAX;
    entries.into_iter().all(|entry| {
        tree.visit(entry.bounds, &mut work, &mut |j| {
            (!contact(a, entry.value, b, j)).then_some(())
        })
        .is_some()
    })
}

/// Exact signed orientation at a lexicographic extreme vertex of a simple
/// polygon.
///
/// Straight-through edges survive; retracing and intersections do not. The
/// caller supplies the coordinate projection; projected coordinates are
/// prepared once for the exact tests and spatial broad phase.
#[must_use = "Use the result when certifying planar geometry"]
pub fn polygon_sign<T: Copy>(points: &[T], project: impl Fn(T) -> Point) -> Option<bool> {
    let count = points.len();
    if count < 3 {
        return None;
    }
    let projected: Vec<_> = points.iter().copied().map(project).collect();
    for i in 0..count {
        let a = projected[i];
        let b = projected[(i + 1) % count];
        let c = projected[(i + 2) % count];
        let t = orient2d(a, b, c);
        if ![a.x, a.y, b.x, b.y, c.x, c.y, t]
            .into_iter()
            .all(f64::is_finite)
            || ((a.x - b.x).abs() == 0.0 && (a.y - b.y).abs() == 0.0)
            || (t == 0.0 && (in_bounds(a, b, c) || in_bounds(b, c, a)))
        {
            return None;
        }
    }
    simple_boundary(&projected)?;
    let extreme = projected
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            a.x.partial_cmp(&b.x)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.y.partial_cmp(&b.y).unwrap_or(std::cmp::Ordering::Equal))
        })?
        .0;
    let t = orient2d(
        projected[(extreme + count - 1) % count],
        projected[extreme],
        projected[(extreme + 1) % count],
    );
    (t.is_finite() && t != 0.0).then_some(t > 0.0)
}

/// Test exact affine dependence of f32 samples over a planar chart.
///
/// The first three points must define a nondegenerate projected triangle.
/// Conversion to f64 is exact; products in the adaptive 3-D orientation
/// predicate are within the f64 exponent range for finite f32 inputs.
#[must_use = "Use the affine certificate before changing interpolation topology"]
pub fn affine_samples(reference: [[f32; 3]; 3], sample: [f32; 3]) -> bool {
    use robust::{Coord3D, orient3d};
    let lift = |[x, y, z]: [f32; 3]| Coord3D {
        x: f64::from(x),
        y: f64::from(y),
        z: f64::from(z),
    };
    if !reference
        .iter()
        .flatten()
        .copied()
        .chain(sample)
        .all(f32::is_finite)
    {
        return false;
    }
    let [a, b, c] = reference.map(lift);
    orient3d(a, b, c, lift(sample)).abs() == 0.0
}

#[cfg(test)]
mod tests {
    use super::*;
    fn point(x: f64, y: f64) -> Point { Point { x, y } }

    #[test]
    fn large_ring_certifies_all_nonadjacent_contacts() {
        let count = 1024_u32;
        let mut ring: Vec<_> = (0..count)
            .map(|i| {
                let angle = f64::from(i) * std::f64::consts::TAU / f64::from(count);
                point(angle.cos(), angle.sin())
            })
            .collect();
        assert_eq!(
            polygon_sign(&ring, std::convert::identity),
            Some(true),
            "simple dense circle"
        );
        ring.swap(12, 513);
        assert!(
            polygon_sign(&ring, std::convert::identity).is_none(),
            "nonlocal crossings must reach exact narrow phase"
        );
    }

    #[test]
    fn closed_bounds_include_touches_and_collinear_contacts() {
        let a = [point(0., 0.), point(2., 0.), point(2., 2.), point(0., 2.)];
        let touching = [
            point(2., 0.5),
            point(3., 0.5),
            point(3., 1.5),
            point(2., 1.5),
        ];
        let separate = touching.map(|p| point(p.x.next_up(), p.y));
        assert!(
            !disjoint_boundaries(&a, &touching),
            "overlapping boundary segments"
        );
        assert!(
            disjoint_boundaries(&a, &separate),
            "one ulp separation is exact"
        );
        let corner = [point(2., 2.), point(3., 2.), point(3., 3.)];
        assert!(!disjoint_boundaries(&a, &corner), "single-point contact");
    }
}
