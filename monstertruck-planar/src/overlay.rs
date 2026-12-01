//! Certified error over a common oriented triangulated domain.
//!
//! The difference of two piecewise-affine fields is affine on every
//! intersection of a source and replacement triangle. Its extrema occur
//! at original vertices or proper crossings of the two edge sets.

use crate::{domain, interval::Interval};

type Point = [f64; 2];
type Vector = [Interval; 2];
type Triangle = [usize; 3];

// The adaptive orientation predicate assumes its expansion products do
// not underflow or overflow. Keep the coordinate lattice quantum above
// sqrt(MIN_POSITIVE), with margin for significand tails; leave headroom
// for differences and products at the upper end. Every finite f32 chart
// is inside this representable range. This is an arithmetic admissibility
// check, not a geometric tolerance or an incidence threshold.
fn representable(point: Point) -> bool {
    let minimum = f64::MIN_POSITIVE.sqrt() * 2.0_f64.powi(57);
    let maximum = f64::MAX.sqrt() * 0.125;
    point
        .into_iter()
        .all(|coordinate| coordinate == 0.0 || (minimum..=maximum).contains(&coordinate.abs()))
}

fn difference(a: Point, b: Point) -> Vector {
    std::array::from_fn(|i| Interval::point(a[i]).sub_outward(Interval::point(b[i])))
}

fn det(a: Vector, b: Vector) -> Interval {
    a[0].mul_outward(b[1]).sub_outward(a[1].mul_outward(b[0]))
}

#[derive(Clone, Copy, Debug)]
struct Sample {
    origin: usize,
    terms: [Option<(usize, Interval)>; 2],
}

impl Sample {
    const fn vertex(id: usize) -> Self {
        Self {
            origin: id,
            terms: [None; 2],
        }
    }

    const fn edge(ids: [usize; 2], parameter: Interval) -> Self {
        Self {
            origin: ids[0],
            terms: [Some((ids[1], parameter)), None],
        }
    }

    fn triangle(points: &[Point], vertex: usize, triangle: Triangle) -> Option<Self> {
        let [a, b, c] = triangle.map(|id| points[id]);
        let first = difference(b, a);
        let second = difference(c, a);
        let offset = difference(*points.get(vertex)?, a);
        let denominator = det(first, second);
        let unit = Interval::range(0.0, 1.0);
        let beta = det(offset, second)
            .checked_div(denominator)?
            .intersection(unit)?;
        let gamma = det(first, offset)
            .checked_div(denominator)?
            .intersection(unit)?;
        Some(Self {
            origin: triangle[0],
            terms: [Some((triangle[1], beta)), Some((triangle[2], gamma))],
        })
    }

    fn accumulate(self, field: &[f64], mut delta: Interval, sign: f64) -> Option<Interval> {
        let origin = Interval::point(*field.get(self.origin)?);
        if !origin.finite() {
            return None;
        }
        for (id, weight) in self.terms.into_iter().flatten() {
            let value = Interval::point(*field.get(id)?);
            if !value.finite() {
                return None;
            }
            if value.lo.to_bits() == origin.lo.to_bits() {
                continue;
            }
            let term = value.sub_outward(origin).mul_outward(weight);
            delta = if sign > 0.0 {
                delta.add_outward(term)
            } else {
                delta.sub_outward(term)
            };
        }
        delta.finite().then_some(delta)
    }
}

#[derive(Clone, Copy, Debug)]
struct Witness {
    left: Sample,
    right: Sample,
}

impl Witness {
    fn error(self, field: &[f64]) -> Option<f64> {
        let left = Interval::point(*field.get(self.left.origin)?);
        let right = Interval::point(*field.get(self.right.origin)?);
        if !left.finite() || !right.finite() {
            return None;
        }
        let delta = if left.lo.to_bits() == right.lo.to_bits() {
            Interval::point(0.0)
        } else {
            left.sub_outward(right)
        };
        let delta = self.left.accumulate(field, delta, 1.0)?;
        Some(self.right.accumulate(field, delta, -1.0)?.magnitude())
    }
}

/// Test whether a vertex belongs to the closed positively oriented triangle.
///
/// Returns None for invalid indices or nonfinite orientation.
#[must_use = "Use containment before evaluating the interpolant"]
pub fn contains_vertex(points: &[Point], vertex: usize, triangle: Triangle) -> Option<bool> {
    let point = *points.get(vertex)?;
    if !representable(point)
        || !triangle
            .iter()
            .all(|&id| points.get(id).is_some_and(|&p| representable(p)))
    {
        return None;
    }
    let mut inside = true;
    for (a, b) in domain::edges(&triangle) {
        let turn = domain::turn(*points.get(a)?, *points.get(b)?, point);
        if !turn.is_finite() {
            return None;
        }
        inside &= turn >= 0.0;
    }
    Some(inside)
}

fn vertex_witness(points: &[Point], vertex: usize, triangle: Triangle) -> Option<Witness> {
    Some(Witness {
        left: Sample::vertex(vertex),
        right: Sample::triangle(points, vertex, triangle)?,
    })
}

/// Bound a vertex's field difference from a triangle interpolant.
///
/// The triangle must be positive and contain the vertex, including its
/// boundary. Returns None if interpolation cannot be certified.
#[must_use = "Use the certified interpolation error"]
pub fn vertex_error(
    points: &[Point],
    field: &[f64],
    vertex: usize,
    triangle: Triangle,
) -> Option<f64> {
    Bounds::triangle(points, triangle)?;
    if !contains_vertex(points, vertex, triangle)? {
        return None;
    }
    if triangle.contains(&vertex) {
        return field.get(vertex).filter(|v| v.is_finite()).map(|_| 0.0);
    }
    vertex_witness(points, vertex, triangle)?.error(field)
}

enum Crossing {
    Disjoint,
    Proper(Witness),
}

fn crossing_witness(points: &[Point], left: [usize; 2], right: [usize; 2]) -> Option<Crossing> {
    let [a, b] = [*points.get(left[0])?, *points.get(left[1])?];
    let [c, d] = [*points.get(right[0])?, *points.get(right[1])?];
    if ![a, b, c, d].into_iter().all(representable) {
        return None;
    }
    let turns = [
        domain::turn(a, b, c),
        domain::turn(a, b, d),
        domain::turn(c, d, a),
        domain::turn(c, d, b),
    ];
    if !turns.into_iter().all(f64::is_finite) {
        return None;
    }
    let opposite = |x: f64, y: f64| (x < 0.0 && y > 0.0) || (x > 0.0 && y < 0.0);
    if !opposite(turns[0], turns[1]) || !opposite(turns[2], turns[3]) {
        return Some(Crossing::Disjoint);
    }
    let left_vector = difference(b, a);
    let right_vector = difference(d, c);
    let offset = difference(c, a);
    let denominator = det(left_vector, right_vector);
    let unit = Interval::range(0.0, 1.0);
    let left_t = det(offset, right_vector)
        .checked_div(denominator)?
        .intersection(unit)?;
    let right_t = det(offset, left_vector)
        .checked_div(denominator)?
        .intersection(unit)?;
    Some(Crossing::Proper(Witness {
        left: Sample::edge(left, left_t),
        right: Sample::edge(right, right_t),
    }))
}

/// Bound field disagreement at a proper crossing of two segments.
///
/// Non-crossing segments contribute zero. Endpoint and collinear contacts
/// are evaluated separately by the vertex interpolation certificate.
#[must_use = "Use the certified crossing error"]
pub fn crossing_error(
    points: &[Point],
    field: &[f64],
    left: [usize; 2],
    right: [usize; 2],
) -> Option<f64> {
    match crossing_witness(points, left, right)? {
        Crossing::Disjoint => Some(0.0),
        Crossing::Proper(witness) => witness.error(field),
    }
}

#[derive(Clone, Copy, Debug)]
struct Bounds {
    min: Point,
    max: Point,
}

impl Bounds {
    fn triangle(points: &[Point], triangle: Triangle) -> Option<Self> {
        let [a, b, c] = [
            *points.get(triangle[0])?,
            *points.get(triangle[1])?,
            *points.get(triangle[2])?,
        ];
        if ![a, b, c].into_iter().all(representable) {
            return None;
        }
        let sign = domain::turn(a, b, c);
        if !sign.is_finite() || sign <= 0.0 {
            return None;
        }
        Some(Self {
            min: std::array::from_fn(|i| a[i].min(b[i]).min(c[i])),
            max: std::array::from_fn(|i| a[i].max(b[i]).max(c[i])),
        })
    }

    fn union(self, other: Self) -> Self {
        Self {
            min: std::array::from_fn(|i| self.min[i].min(other.min[i])),
            max: std::array::from_fn(|i| self.max[i].max(other.max[i])),
        }
    }

    fn intersects(self, other: Self) -> bool {
        (0..2).all(|i| self.min[i] <= other.max[i] && other.min[i] <= self.max[i])
    }
}

struct Face {
    triangle: Triangle,
    bounds: Bounds,
}

enum Node {
    Leaf(Bounds, Vec<Face>),
    Branch(Bounds, Box<[Self; 2]>),
}

impl Node {
    fn build(mut faces: Vec<Face>) -> Option<Self> {
        let bounds = faces.iter().map(|face| face.bounds).reduce(Bounds::union)?;
        if faces.len() <= 8 {
            return Some(Self::Leaf(bounds, faces));
        }
        let extent = std::array::from_fn::<_, 2, _>(|i| bounds.max[i] - bounds.min[i]);
        let axis = usize::from(extent[1] > extent[0]);
        let middle = faces.len() / 2;
        faces.select_nth_unstable_by(middle, |a, b| {
            a.bounds.min[axis]
                .midpoint(a.bounds.max[axis])
                .total_cmp(&b.bounds.min[axis].midpoint(b.bounds.max[axis]))
                .then_with(|| a.triangle.cmp(&b.triangle))
        });
        let right = faces.split_off(middle);
        Some(Self::Branch(
            bounds,
            Box::new([Self::build(faces)?, Self::build(right)?]),
        ))
    }

    fn visit(
        &self,
        face: &Face,
        work: &mut usize,
        visit: &mut impl FnMut(Triangle, Triangle) -> Option<()>,
    ) -> Option<()> {
        *work = work.checked_sub(1)?;
        match self {
            Self::Leaf(bounds, faces) => {
                if bounds.intersects(face.bounds) {
                    for other in faces {
                        *work = work.checked_sub(1)?;
                        if other.bounds.intersects(face.bounds) {
                            visit(face.triangle, other.triangle)?;
                        }
                    }
                }
            }
            Self::Branch(bounds, children) => {
                if bounds.intersects(face.bounds) {
                    for child in children.as_ref() {
                        child.visit(face, work, visit)?;
                    }
                }
            }
        }
        Some(())
    }
}

fn collect_witnesses(
    points: &[Point],
    left: Triangle,
    right: Triangle,
    witnesses: &mut Vec<Witness>,
) -> Option<()> {
    for (vertices, triangle) in [(left, right), (right, left)] {
        for vertex in vertices {
            if !triangle.contains(&vertex) && contains_vertex(points, vertex, triangle)? {
                witnesses.push(vertex_witness(points, vertex, triangle)?);
            }
        }
    }
    for first in domain::edges(&left) {
        for second in domain::edges(&right) {
            if let Crossing::Proper(witness) =
                crossing_witness(points, first.into(), second.into())?
            {
                witnesses.push(witness);
            }
        }
    }
    Some(())
}

/// Reusable interpolation witnesses for two triangulations of the same domain.
///
/// Construct once and evaluate arbitrary scalar fields defined on the same
/// source vertex identities. All intermediate interpolation weights are
/// outward-rounded intervals; bounds are independent of sampling density.
#[derive(Debug)]
pub struct GraphOverlay {
    witnesses: Vec<Witness>,
    used: Vec<usize>,
}

impl GraphOverlay {
    /// Certify positive orientation, matching boundary and overlay witnesses.
    ///
    /// The remaining work budget is debited for spatial-tree visits and candidate comparisons,
    /// not geometry error. Returns None for uncertifiable geometry or
    /// exhaustion of that explicit computational budget.
    #[must_use = "Use the overlay only after successful certification"]
    pub fn new(
        points: &[Point],
        left: &[Triangle],
        right: &[Triangle],
        work: &mut usize,
    ) -> Option<Self> {
        let faces = |triangles: &[Triangle]| {
            triangles
                .iter()
                .map(|&triangle| {
                    Some(Face {
                        triangle,
                        bounds: Bounds::triangle(points, triangle)?,
                    })
                })
                .collect::<Option<Vec<_>>>()
        };
        let left_faces = faces(left)?;
        let right_faces = faces(right)?;
        let loops = domain::boundary(left.iter().map(<[usize; 3]>::as_slice))?;
        if !domain::valid_domain(points, &loops)
            || domain::boundary(right.iter().map(<[usize; 3]>::as_slice))? != loops
        {
            return None;
        }
        let tree = Node::build(right_faces)?;
        let mut witnesses = Vec::new();
        for face in &left_faces {
            tree.visit(face, work, &mut |a, b| {
                collect_witnesses(points, a, b, &mut witnesses)
            })?;
        }
        let mut used: Vec<_> = left.iter().chain(right).flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        Some(Self { witnesses, used })
    }

    /// Upper bound on the maximum pointwise difference of both fields.
    ///
    /// Returns None for missing or nonfinite field values.
    #[must_use = "Use the bound in the original field units"]
    pub fn bound(&self, field: &[f64]) -> Option<f64> {
        if self
            .used
            .iter()
            .any(|&id| !field.get(id).is_some_and(|v| v.is_finite()))
        {
            return None;
        }
        self.witnesses.iter().try_fold(0.0_f64, |bound, &witness| {
            Some(bound.max(witness.error(field)?))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diagonal_flip_checks_crossing_not_only_original_vertices() {
        let points = [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]];
        let left = [[0, 1, 2], [0, 2, 3]];
        let right = [[0, 1, 3], [1, 2, 3]];
        let overlay =
            GraphOverlay::new(&points, &left, &right, &mut 100).expect("same oriented square");
        let bound = overlay.bound(&[1., -1., 1., -1.]).expect("saddle crossing");
        assert!(
            (2.0..2.000_001).contains(&bound),
            "interior crossing carries the full saddle error: {bound}"
        );
        let affine = overlay.bound(&[0., 2., 4., 2.]).expect("affine field");
        assert!(affine < 1e-12, "unchanged affine field: {affine}");
        assert!(
            GraphOverlay::new(&points, &left, &right, &mut 0).is_none(),
            "explicit work bound"
        );
        assert!(
            GraphOverlay::new(&points, &left, &[[0, 1, 2]], &mut 100).is_none(),
            "unequal boundary"
        );
        assert!(
            overlay.bound(&[0., 0., 0., f64::NAN]).is_none(),
            "invalid field"
        );
    }

    #[test]
    fn extreme_f64_charts_without_representable_orientation_are_rejected() {
        for scale in [1.0e-250, 1.0e250] {
            let points = [[0., 0.], [scale, 0.], [scale, scale], [0., scale]];
            assert!(
                GraphOverlay::new(
                    &points,
                    &[[0, 1, 2], [0, 2, 3]],
                    &[[0, 1, 3], [1, 2, 3]],
                    &mut 100
                )
                .is_none(),
                "unrepresentable determinant must not certify a chart"
            );
        }
        for scale in [f64::from(f32::from_bits(1)), f64::from(f32::MAX)] {
            let points = [[0., 0.], [scale, 0.], [scale, scale], [0., scale]];
            assert!(
                GraphOverlay::new(
                    &points,
                    &[[0, 1, 2], [0, 2, 3]],
                    &[[0, 1, 3], [1, 2, 3]],
                    &mut 100
                )
                .is_some(),
                "finite f32 coordinates must remain certifiable"
            );
        }
    }

    #[test]
    fn removed_interior_vertex_and_edge_contact_are_evaluated() {
        let points = [[0., 0.], [2., 0.], [2., 2.], [0., 2.], [1., 1.]];
        let left = [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]];
        let right = [[0, 1, 2], [0, 2, 3]];
        let overlay = GraphOverlay::new(&points, &left, &right, &mut 100)
            .expect("center lies on replacement diagonal");
        let bound = overlay
            .bound(&[0., 0., 0., 0., 0.125])
            .expect("interior vertex displacement");
        assert!(
            (0.125..0.125_001).contains(&bound),
            "removed center must be checked: {bound}"
        );
    }
}
