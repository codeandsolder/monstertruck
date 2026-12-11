//! Directed geometric coverage with outward-rounded convex witnesses.
//! Candidate nearest-point arithmetic only proposes a witness. Admission
//! uses exact represented convex interpolation and the interval distance
//! to every corner of an adaptively subdivided original triangle.

use crate::{InnerSpace, Point3};
use monstertruck_core::interval::Interval;

type BoxPoint = [Interval; 3];

fn point(p: Point3) -> BoxPoint { [p.x, p.y, p.z].map(Interval::point) }

fn interpolate(a: BoxPoint, b: BoxPoint, t: f64) -> BoxPoint {
    std::array::from_fn(|i| a[i].add_outward(b[i].sub_outward(a[i]).scale(t)))
}

fn distance(a: BoxPoint, b: BoxPoint) -> Option<f64> {
    (0..3)
        .fold(Interval::point(0.0), |sum, i| {
            sum.add_outward(a[i].sub_outward(b[i]).square())
        })
        .sqrt()
        .map(|r| r.hi)
}

struct Witness {
    triangle: [Point3; 3],
    parameters: [f64; 2],
    distance: f64,
}

impl Witness {
    fn new(triangle: [Point3; 3], parameters: [f64; 2], query: Point3) -> Self {
        let [a, b, c] = triangle;
        let [t, u] = parameters;
        let q = a + (b - a) * t;
        let q = q + (c - q) * u;
        Self {
            triangle,
            parameters,
            distance: (query - q).magnitude2(),
        }
    }

    fn enclosure(&self) -> BoxPoint {
        let [a, b, c] = self.triangle.map(point);
        let [t, u] = self.parameters;
        interpolate(interpolate(a, b, t), c, u)
    }
}

fn nearest(triangle: [Point3; 3], query: Point3) -> Witness {
    let [a, b, c] = triangle;
    let [u, v, w] = [b - a, c - a, query - a];
    let (uu, uv, vv) = (u.dot(u), u.dot(v), v.dot(v));
    let denominator = uu.mul_add(vv, -uv * uv);
    let s = w.dot(u).mul_add(vv, -w.dot(v) * uv) / denominator;
    let t = w.dot(v).mul_add(uu, -w.dot(u) * uv) / denominator;
    if s >= 0.0 && t >= 0.0 && s + t <= 1.0 {
        // Nested lerps ensure the represented witness is genuinely inside
        // the triangle even if the approximate barycentric solve rounded.
        return Witness::new(
            triangle,
            [
                if t < 1.0 {
                    (s / (1.0 - t)).clamp(0.0, 1.0)
                } else {
                    0.0
                },
                t,
            ],
            query,
        );
    }
    let parameter = |a: Point3, b: Point3| {
        let d = b - a;
        let length = d.magnitude2();
        if length > 0.0 {
            ((query - a).dot(d) / length).clamp(0.0, 1.0)
        } else {
            0.0
        }
    };
    [
        [parameter(a, b), 0.0],
        [1.0, parameter(b, c)],
        [0.0, parameter(a, c)],
    ]
    .into_iter()
    .map(|p| Witness::new(triangle, p, query))
    .min_by(|a, b| a.distance.total_cmp(&b.distance))
    .unwrap_or_else(|| Witness::new(triangle, [0.0, 0.0], query))
}

fn cell_bound(cell: [BoxPoint; 3], candidate: &[[Point3; 3]]) -> Option<f64> {
    let center =
        |i: usize| cell[0][i].mid() / 3.0 + cell[1][i].mid() / 3.0 + cell[2][i].mid() / 3.0;
    let query = Point3::new(center(0), center(1), center(2));
    let witness = candidate
        .iter()
        .map(|&t| nearest(t, query))
        .min_by(|a, b| a.distance.total_cmp(&b.distance))?
        .enclosure();
    cell.iter()
        .try_fold(0.0_f64, |bound, &p| Some(bound.max(distance(p, witness)?)))
}

/// Prove one directed distance bound over the complete source triangles.
/// The proof counts every visited cell, including rejected coarse cells.
pub(super) fn directed_bound(
    source: impl IntoIterator<Item = [Point3; 3]>,
    candidate: &[[Point3; 3]],
    limit: f64,
    max_cells: usize,
) -> Option<(f64, usize)> {
    if !limit.is_finite() || limit <= 0.0 || candidate.is_empty() || max_cells == 0 {
        return None;
    }
    let mut visited = 0usize;
    let mut maximum = 0.0_f64;
    for triangle in source {
        let mut stack = vec![triangle.map(point)];
        while let Some(cell) = stack.pop() {
            if visited >= max_cells {
                return None;
            }
            visited += 1;
            let bound = cell_bound(cell, candidate)?;
            if bound <= limit {
                maximum = maximum.max(bound);
                continue;
            }
            let [a, b, c] = cell;
            let [ab, bc, ca] = [
                interpolate(a, b, 0.5),
                interpolate(b, c, 0.5),
                interpolate(c, a, 0.5),
            ];
            stack.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]);
        }
    }
    Some((maximum, visited))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn coverage_requires_the_entire_source_domain() -> anyhow::Result<()> {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let c = Point3::new(0.0, 1.0, 0.0);
        let d = Point3::new(0.5, 0.5, 0.0);
        let (bound, cells) = directed_bound([[a, b, c]], &[[a, b, d], [a, d, c]], 0.05, 4096)
            .ok_or_else(|| anyhow::anyhow!("complete covered domain"))?;
        assert!(bound <= 0.05 && cells > 1);
        assert!(directed_bound([[a, b, c]], &[[a, b, d]], 0.05, 4096).is_none());
        assert!(directed_bound([[a, b, c]], &[[a, b, d], [a, d, c]], 0.05, 1).is_none());
        Ok(())
    }
}
