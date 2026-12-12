//! Constrained triangulation of planar domains with unchanged boundary IDs.
//!
//! Reject intersecting, touching or incompletely recovered constraint loops.
use crate::{edge_key, predicates as planar_predicates, trace_oriented_boundary_cycles};
use robust::{Coord, orient2d};
use rustc_hash::{FxHashMap, FxHashSet};
use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};

const fn coord([x, y]: [f64; 2]) -> Coord<f64> { Coord { x, y } }

/// Robust signed orientation of three projected points.
#[must_use = "Use the planar geometry result"]
pub fn turn(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 { orient2d(coord(a), coord(b), coord(c)) }

/// Exact contact between two closed planar segments.
#[must_use = "Observe the segment contact predicate."]
pub fn segments_intersect(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    planar_predicates::intersects(coord(a), coord(b), coord(c), coord(d))
}

/// Iterate directed cyclic edges of a ring, retaining original IDs.
#[must_use = "Use the planar geometry result"]
pub fn edges(ring: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    ring.iter()
        .copied()
        .zip(ring.iter().copied().cycle().skip(1))
}

/// Twice the signed area of a polygon in traversal order.
///
/// Use a translated triangle fan and robust orientation to avoid the
/// cancellation of a global-origin shoelace sum. The polygon is implicitly
/// closed, and may explicitly repeat the first vertex. Empty, one-point and
/// two-point polygons have zero area; nonfinite coordinates produce NaN.
/// This measures area, not simplicity or a topological certificate.
#[must_use = "Use the planar area measurement."]
pub fn polygon_area_twice(points: impl IntoIterator<Item = [f64; 2]>) -> f64 {
    let mut points = points.into_iter();
    let Some(origin) = points.next() else {
        return 0.0;
    };
    if !origin.into_iter().all(f64::is_finite) {
        return f64::NAN;
    }
    let mut previous = origin;
    let mut area = 0.0;
    for next in points {
        if !next.into_iter().all(f64::is_finite) {
            return f64::NAN;
        }
        area += turn(origin, previous, next);
        previous = next;
    }
    area
}

/// Twice the signed polygon area, for measurement rather than certification.
///
/// Returns NaN for invalid rings or coordinates.
#[must_use = "Use the planar geometry result"]
pub fn area_twice(points: &[[f64; 2]], ring: &[usize]) -> f64 {
    if !valid_ring(points, ring) {
        return f64::NAN;
    }
    polygon_area_twice(ring.iter().map(|&id| points[id]))
}

fn on_segment(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> bool {
    planar_predicates::on_segment(coord(a), coord(b), coord(p))
}

fn valid_ring(points: &[[f64; 2]], ring: &[usize]) -> bool {
    ring.len() >= 3
        && ring.iter().all(|&id| {
            points
                .get(id)
                .is_some_and(|p| p.iter().all(|v| v.is_finite()))
        })
}

/// Certify a simple ring and return its positive or negative winding.
#[must_use = "Use the planar geometry result"]
pub fn orientation(points: &[[f64; 2]], ring: &[usize]) -> Option<bool> {
    if !valid_ring(points, ring) {
        return None;
    }
    planar_predicates::polygon_sign(ring, |id| coord(points[id]))
}

/// Oriented half-open ray crossing count and independent boundary membership.
///
/// Boundary points are not silently classified as interior or exterior.
/// The caller chooses whether to admit them. Nonfinite geometry produces
/// no result, never a zero crossing count.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Winding {
    /// Signed number of crossings of the ray towards positive X.
    pub crossings: i64,
    /// Whether the query lies on the boundary (within the requested distance).
    pub on_boundary: bool,
}

impl Winding {
    /// Combine oriented contributions, including holes and retraced edges.
    #[must_use = "Observe the checked sum of winding contributions."]
    pub fn combine(self, other: Self) -> Option<Self> {
        Some(Self {
            crossings: self.crossings.checked_add(other.crossings)?,
            on_boundary: self.on_boundary || other.on_boundary,
        })
    }
}

/// One exact half-open crossing contribution, with explicit boundary contact.
#[must_use = "Distinguish a valid crossing contribution from invalid geometry."]
pub fn edge_winding(start: [f64; 2], end: [f64; 2], point: [f64; 2]) -> Option<Winding> {
    if !start
        .into_iter()
        .chain(end)
        .chain(point)
        .all(f64::is_finite)
    {
        return None;
    }
    // A segment strictly outside the ray's closed bounding interval
    // contributes neither a crossing nor exact boundary contact.
    if point[1] < start[1].min(end[1])
        || point[1] > start[1].max(end[1])
        || point[0] > start[0].max(end[0])
    {
        return Some(Winding::default());
    }
    let determinant = turn(start, end, point);
    if !determinant.is_finite() {
        return None;
    }
    let on_boundary =
        determinant == 0.0 && planar_predicates::in_bounds(coord(start), coord(end), coord(point));
    let crossings = if start[1] <= point[1] && point[1] < end[1] && determinant > 0.0 {
        1
    } else if end[1] <= point[1] && point[1] < start[1] && determinant < 0.0 {
        -1
    } else {
        0
    };
    Some(Winding {
        crossings,
        on_boundary,
    })
}

/// Find a strictly interior witness of an implicitly closed polygon.
///
/// Sweep between consecutive distinct vertex coordinates. A nonempty
/// open cell has a cross-section between two boundary intersections in
/// such a slab. Test both coordinate directions to avoid depending on a
/// particular chart aspect ratio. Every returned point is independently
/// verified by the robust winding predicate; no length or area epsilon
/// is used. Self-intersections are not certified by this measurement.
#[must_use = "Use only a verified strict interior witness."]
pub fn interior_witness(vertices: &[[f64; 2]]) -> Option<[f64; 2]> {
    if vertices.len() < 3 || !vertices.iter().flatten().all(|v| v.is_finite()) {
        return None;
    }
    for axis in [0, 1] {
        let other = 1 - axis;
        let mut levels = vertices.iter().map(|p| p[axis]).collect::<Vec<_>>();
        levels.sort_by(f64::total_cmp);
        levels.dedup_by(|a, b| a.total_cmp(b).is_eq());
        let mut slabs = levels.windows(2).map(|p| (p[0], p[1])).collect::<Vec<_>>();
        slabs.sort_by(|a, b| (b.1 - b.0).total_cmp(&(a.1 - a.0)));
        let mut intersections = Vec::new();
        for (lo, hi) in slabs {
            let level = lo.midpoint(hi);
            if level <= lo || level >= hi {
                continue;
            }
            intersections.clear();
            for (a, b) in vertices.iter().zip(vertices.iter().cycle().skip(1)) {
                if (a[axis] < level) == (b[axis] < level) {
                    continue;
                }
                let t = (level - a[axis]) / (b[axis] - a[axis]);
                let cross = (b[other] - a[other]).mul_add(t, a[other]);
                if !cross.is_finite() {
                    return None;
                }
                intersections.push(cross);
            }
            intersections.sort_by(f64::total_cmp);
            // Consecutive crossings bound the cells of this scanline,
            // including multiply wound contours. Check winding instead of
            // assuming that every second interval is filled.
            for pair in intersections.windows(2) {
                let cross = pair[0].midpoint(pair[1]);
                if cross <= pair[0] || cross >= pair[1] {
                    continue;
                }
                let mut point = [0.0; 2];
                point[axis] = level;
                point[other] = cross;
                if polygon_winding(vertices.iter().copied(), point, 0.0)
                    .is_some_and(|w| !w.on_boundary && w.crossings != 0)
                {
                    return Some(point);
                }
            }
        }
    }
    None
}

/// Winding of an implicitly closed polygon. Boundary tolerance is a
/// distance in the supplied chart, not an orientation determinant threshold.
///
/// A zero tolerance uses exact predicates. Empty rings contribute zero.
#[must_use = "Inspect valid winding and boundary membership."]
pub fn polygon_winding(
    vertices: impl IntoIterator<Item = [f64; 2]>,
    point: [f64; 2],
    boundary_distance: f64,
) -> Option<Winding> {
    if !point.into_iter().all(f64::is_finite)
        || !boundary_distance.is_finite()
        || boundary_distance < 0.0
    {
        return None;
    }
    let mut vertices = vertices.into_iter();
    let Some(first) = vertices.next() else {
        return Some(Winding::default());
    };
    let mut previous = first;
    let mut winding = Winding::default();
    let edge = |start, end| {
        let mut result = edge_winding(start, end, point)?;
        if boundary_distance > 0.0 && !result.on_boundary {
            let squared = monstertruck_core::point_segment_distance_squared(
                monstertruck_core::Point2::from(point),
                monstertruck_core::Point2::from(start),
                monstertruck_core::Point2::from(end),
            );
            if !squared.is_finite() {
                return None;
            }
            result.on_boundary = squared.sqrt() <= boundary_distance;
        }
        Some(result)
    };
    for next in vertices.chain(std::iter::once(first)) {
        winding = winding.combine(edge(previous, next)?)?;
        previous = next;
    }
    Some(winding)
}

fn winding(points: &[[f64; 2]], ring: &[usize], p: [f64; 2]) -> Option<i64> {
    if !valid_ring(points, ring) {
        return None;
    }
    let result = polygon_winding(ring.iter().map(|&id| points[id]), p, 0.0)?;
    (!result.on_boundary).then_some(result.crossings)
}

/// Test strict membership in the oriented outer-minus-holes domain.
#[must_use = "Use the planar geometry result"]
pub fn inside_domain(points: &[[f64; 2]], loops: &[Vec<usize>], p: [f64; 2]) -> bool {
    if !p.into_iter().all(f64::is_finite) {
        return false;
    }
    loops
        .iter()
        .try_fold(0_i64, |n, ring| n.checked_add(winding(points, ring, p)?))
        == Some(1)
}

/// Test whether two rings have no shared or intersecting boundary.
#[must_use = "Use the planar geometry result"]
pub fn disjoint(points: &[[f64; 2]], a: &[usize], b: &[usize]) -> bool {
    if !valid_ring(points, a) || !valid_ring(points, b) {
        return false;
    }
    let project = |ring: &[usize]| ring.iter().map(|&id| coord(points[id])).collect::<Vec<_>>();
    planar_predicates::disjoint_boundaries(&project(a), &project(b))
}

/// Certify one positive outer loop and disjoint, negatively oriented holes.
#[must_use = "Use the planar geometry result"]
pub fn valid_domain(points: &[[f64; 2]], loops: &[Vec<usize>]) -> bool {
    let Some(orientations) = loops
        .iter()
        .map(|r| orientation(points, r))
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    let mut positive = orientations
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| s.then_some(i));
    let Some(outer) = positive.next() else {
        return false;
    };
    if positive.next().is_some() {
        return false;
    }
    loops
        .iter()
        .enumerate()
        .all(|(i, r)| i == outer || winding(points, &loops[outer], points[r[0]]) == Some(1))
        && loops.iter().enumerate().all(|(i, r)| {
            loops.iter().enumerate().skip(i + 1).all(|(j, s)| {
                disjoint(points, r, s)
                    && (i == outer
                        || j == outer
                        || (winding(points, r, points[s[0]]) == Some(0)
                            && winding(points, s, points[r[0]]) == Some(0)))
            })
        })
}

// For a simple disk, a segment with no proper boundary crossing can still
// exit through a reflex corner. Split at every exactly incident ring vertex
// and test each interval. Boundary-following intervals remain admissible.
/// Test whether a segment lies entirely within a certified simple disk.
#[must_use = "Use the planar geometry result"]
pub fn segment_in_disk(points: &[[f64; 2]], ring: &[usize], a: [f64; 2], b: [f64; 2]) -> bool {
    if !valid_ring(points, ring) || !a.into_iter().chain(b).all(f64::is_finite) {
        return false;
    }
    let contains = |p| {
        polygon_winding(ring.iter().map(|&id| points[id]), p, 0.0)
            .is_some_and(|result| result.on_boundary || matches!(result.crossings, -1 | 1))
    };
    if !contains(a) || !contains(b) {
        return false;
    }
    let delta = [b[0] - a[0], b[1] - a[1]];
    let axis = usize::from(delta[1].abs() > delta[0].abs());
    if delta[axis] == 0.0 {
        return true;
    }
    let mut cuts = vec![a, b];
    for (i, j) in edges(ring) {
        let [c, d] = [points[i], points[j]];
        if planar_predicates::proper_crossing(coord(a), coord(b), coord(c), coord(d)) {
            return false;
        }
        if on_segment(a, b, c) {
            cuts.push(c);
        }
    }
    cuts.sort_by(|x, y| x[axis].total_cmp(&y[axis]));
    cuts.dedup_by(|x, y| (x[axis] - y[axis]).abs() == 0.0);
    cuts.windows(2).all(|pair| {
        let [a, b] = [pair[0], pair[1]];
        edges(ring).any(|(i, j)| {
            on_segment(points[i], points[j], a) && on_segment(points[i], points[j], b)
        }) || contains([a[0].midpoint(b[0]), a[1].midpoint(b[1])])
    })
}

/// Select a nonadjacent interior diagonal from a reflex vertex of a simple ring.
///
/// The returned IDs refer to the original projected points. Both ring
/// orientations are supported. No area, angle, or endpoint-distance threshold
/// is used for the topological decision. Unlike a general closed-disk segment,
/// a splitting diagonal must not follow the boundary or touch another vertex.
#[must_use = "Use only a certified interior splitting diagonal."]
pub fn concave_diagonal(points: &[[f64; 2]], ring: &[usize]) -> Option<(usize, usize)> {
    let positive = orientation(points, ring)?;
    let count = ring.len();
    let oriented_turn = |a, b, c| {
        let value = turn(points[a], points[b], points[c]);
        if positive { value } else { -value }
    };
    for (i, &start) in ring.iter().enumerate() {
        let previous = ring[(i + count - 1) % count];
        let next = ring[(i + 1) % count];
        let reflex = oriented_turn(previous, start, next);
        if !reflex.is_finite() || reflex >= 0.0 {
            continue;
        }
        for &end in ring {
            if [previous, start, next].contains(&end) {
                continue;
            }
            // At a reflex vertex the interior cone is the union of the
            // two inward half planes. This avoids inferring interior from
            // a midpoint that can round onto an endpoint.
            let sides = [
                oriented_turn(previous, start, end),
                oriented_turn(start, next, end),
            ];
            if !sides.into_iter().all(f64::is_finite) || !sides.into_iter().any(|side| side > 0.0) {
                continue;
            }
            let [a, b] = [points[start], points[end]];
            if ring
                .iter()
                .copied()
                .any(|id| id != start && id != end && on_segment(a, b, points[id]))
            {
                continue;
            }
            if segment_in_disk(points, ring, a, b) {
                return Some((start, end));
            }
        }
    }
    None
}

// Oriented chain boundary with exactly two opposite uses for each
// interior edge. Vertices are not merged or simplified.
/// Extract oriented boundary loops by cancelling opposite interior edge uses.
#[must_use = "Use the planar geometry result"]
pub fn boundary<'a>(polygons: impl Iterator<Item = &'a [usize]>) -> Option<Vec<Vec<usize>>> {
    let mut incidence = FxHashMap::<[usize; 2], (usize, i32)>::default();
    for polygon in polygons {
        if polygon.len() < 3 {
            return None;
        }
        for (a, b) in edges(polygon) {
            if a == b {
                return None;
            }
            let (key, forward) = edge_key(a, b);
            let record = incidence.entry(key).or_default();
            record.0 = record.0.checked_add(1)?;
            if record.0 > 2 {
                return None;
            }
            record.1 += if forward { 1 } else { -1 };
        }
    }
    let mut next = FxHashMap::default();
    let mut incoming = FxHashMap::default();
    for ([a, b], (count, sign)) in incidence {
        let (a, b) = match (count, sign) {
            (2, 0) => continue,
            (1, 1) => (a, b),
            (1, -1) => (b, a),
            _ => return None,
        };
        if next.insert(a, b).is_some() || incoming.insert(b, a).is_some() {
            return None;
        }
    }
    if next.len() != incoming.len() || next.keys().any(|id| !incoming.contains_key(id)) {
        return None;
    }
    trace_oriented_boundary_cycles(next)
}

fn boundary_edges(loops: &[Vec<usize>]) -> Vec<(usize, usize)> {
    let mut result = loops
        .iter()
        .flat_map(|ring| edges(ring))
        .collect::<Vec<_>>();
    result.sort_unstable();
    result
}

/// Triangulate a certified polygonal domain with exactly the original boundary IDs.
#[must_use = "Use the planar geometry result"]
pub fn triangulate(points: &[[f64; 2]], loops: &[Vec<usize>]) -> Option<Vec<[usize; 3]>> {
    triangulate_retaining(points, loops, &[])
}

// Every oriented constraint has the filled domain on its left, including
// clockwise hole boundaries. Traverse the dual graph without crossing a
// constraint. This classifies all faces in linear time after the CDT;
// no rounded centroid is needed, even for arbitrarily thin triangles.
fn interior_faces(
    cdt: &ConstrainedDelaunayTriangulation<Point2<f64>>,
    constraints: &[[usize; 2]],
) -> Option<Vec<bool>> {
    let mut remaining: FxHashSet<_> = constraints.iter().copied().collect();
    let mut inside = vec![false; cdt.num_all_faces()];
    let mut queue = Vec::new();
    let mut outside = Vec::with_capacity(constraints.len());
    for edge in cdt
        .directed_edges()
        .filter(|edge| edge.is_constraint_edge())
    {
        let pair = [edge.from().index(), edge.to().index()];
        if remaining.remove(&pair) {
            let face = edge.face().as_inner()?;
            outside.push(edge.rev().face().index());
            if !inside[face.index()] {
                inside[face.index()] = true;
                queue.push(face);
            }
        }
    }
    if !remaining.is_empty() {
        return None;
    }
    while let Some(face) = queue.pop() {
        for edge in face.adjacent_edges() {
            if !edge.is_constraint_edge() {
                let other = edge.rev().face().as_inner()?;
                if !inside[other.index()] {
                    inside[other.index()] = true;
                    queue.push(other);
                }
            }
        }
    }
    outside.iter().all(|&id| !inside[id]).then_some(inside)
}

fn triangulate_retaining(
    points: &[[f64; 2]],
    loops: &[Vec<usize>],
    retained: &[usize],
) -> Option<Vec<[usize; 3]>> {
    if !valid_domain(points, loops) {
        return None;
    }
    let boundary_ids: FxHashSet<_> = loops.iter().flatten().copied().collect();
    if retained.iter().any(|&id| {
        !points
            .get(id)
            .is_some_and(|point| point.iter().all(|v| v.is_finite()))
    }) {
        return None;
    }
    let mut ids: Vec<_> = boundary_ids
        .into_iter()
        .chain(retained.iter().copied())
        .collect();
    ids.sort_unstable();
    ids.dedup();
    let local = ids
        .iter()
        .enumerate()
        .map(|(i, &id)| (id, i))
        .collect::<FxHashMap<_, _>>();
    let vertices = ids
        .iter()
        .map(|&id| Point2::new(points[id][0], points[id][1]))
        .collect::<Vec<_>>();
    let constraints = loops
        .iter()
        .flat_map(|ring| edges(ring).map(|(a, b)| [local[&a], local[&b]]))
        .collect::<Vec<_>>();
    let count = constraints.len();
    let mut conflict = false;
    let cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::try_bulk_load_cdt(
        vertices,
        constraints.clone(),
        |_| conflict = true,
    )
    .ok()?;
    if conflict || cdt.num_constraints() != count || cdt.num_vertices() != ids.len() {
        return None;
    }
    let inside = interior_faces(&cdt, &constraints)?;
    let mut triangles = Vec::new();
    for face in cdt.inner_faces().filter(|face| inside[face.index()]) {
        let tri = face.vertices().map(|v| ids[v.index()]);
        let [a, b, c] = tri.map(|id| points[id]);
        let sign = turn(a, b, c);
        if !sign.is_finite() || sign <= 0.0 {
            return None;
        }
        triangles.push(tri);
    }
    let recovered = boundary(triangles.iter().map(<[usize; 3]>::as_slice))?;
    if boundary_edges(&recovered) != boundary_edges(loops) {
        return None;
    }
    let used: FxHashSet<_> = triangles.iter().flatten().copied().collect();
    retained
        .iter()
        .all(|id| used.contains(id))
        .then_some(triangles)
}

/// Retriangulate an already identified, oriented planar triangle patch.
///
/// Positive input orientation and a valid directed boundary imply unit
/// winding over the domain and zero winding outside it. Thus the original
/// triangles cover the same planar region as the replacement, without
/// overlap of positive area. No 3-D carrier or attribute claim is implied.
/// Boundary and caller-designated interior vertex identities are retained.
/// The retained IDs must already belong to the source triangle patch.
/// Callers must separately certify interpolation and three-dimensional error.
///
/// Returns None for invalid, nonmanifold, or non-reducing input.
#[must_use = "Use a replacement only after verifying 3-D geometry and attributes"]
pub fn retriangulate_patch(
    points: &[[f64; 2]],
    triangles: &[[usize; 3]],
    retained: &[usize],
) -> Option<Vec<[usize; 3]>> {
    if triangles.is_empty()
        || !triangles.iter().all(|triangle| {
            valid_ring(points, triangle) && {
                let [a, b, c] = triangle.map(|id| points[id]);
                let sign = turn(a, b, c);
                sign.is_finite() && sign > 0.0
            }
        })
    {
        return None;
    }
    let loops = boundary(triangles.iter().map(<[usize; 3]>::as_slice))?;
    let used: FxHashSet<_> = triangles.iter().flatten().copied().collect();
    if retained.iter().any(|id| !used.contains(id)) {
        return None;
    }
    // A connected triangulation with B boundary vertices, I retained
    // interior vertices and H holes has B + 2I + 2H - 2 faces by Euler's
    // formula. Avoid expensive polygon certification and CDT when even
    // this required face count cannot improve the source.
    let boundary_ids: FxHashSet<_> = loops.iter().flatten().copied().collect();
    let interior: FxHashSet<_> = retained
        .iter()
        .copied()
        .filter(|id| !boundary_ids.contains(id))
        .collect();
    let required = boundary_ids
        .len()
        .checked_add(interior.len().checked_mul(2)?)?
        .checked_add(loops.len().checked_sub(1)?.checked_mul(2)?)?
        .checked_sub(2)?;
    if required >= triangles.len() {
        return None;
    }
    let replacement = triangulate_retaining(points, &loops, retained)?;
    (replacement.len() < triangles.len()).then_some(replacement)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reflex_diagonal_is_interior_for_both_orientations_and_independent_axis_scales() {
        let polygon = [
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 1.0],
            [2.0, 1.0],
            [2.0, 3.0],
            [0.0, 3.0],
        ];
        let mut ring = (0..polygon.len()).collect::<Vec<_>>();
        let expected = Some((3, 0));
        for scales in [[1.0, 1.0], [1.0e-9, 1.0e9], [1.0e9, 1.0e-9]] {
            let points = polygon.map(|point| [point[0] * scales[0], point[1] * scales[1]]);
            assert_eq!(concave_diagonal(&points, &ring), expected);
        }
        ring.reverse();
        assert_eq!(concave_diagonal(&polygon, &ring), Some((3, 5)));
        let convex = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert_eq!(concave_diagonal(&convex, &[0, 1, 2, 3]), None);
        let bow_tie = [convex[0], convex[2], convex[1], convex[3]];
        assert_eq!(concave_diagonal(&bow_tie, &[0, 1, 2, 3]), None);
        let shallow_notch = [
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [2.0, 4.0 - 1.0e-10],
            [0.0, 4.0],
        ];
        assert_eq!(
            concave_diagonal(&shallow_notch, &[0, 1, 2, 3, 4]),
            Some((3, 0))
        );
    }

    #[test]
    fn reflex_diagonal_does_not_follow_a_reentrant_boundary_or_hit_another_vertex() {
        let points = [
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [3.0, 4.0],
            [3.0, 1.0],
            [1.0, 1.0],
            [1.0, 4.0],
            [0.0, 4.0],
        ];
        let ring = (0..points.len()).collect::<Vec<_>>();
        assert_eq!(concave_diagonal(&points, &ring), Some((4, 0)));
        // A straight-through third vertex lies between reflex vertex 4 and
        // the first candidate; it must not be bypassed by a new coedge.
        let points = [
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [3.0, 4.0],
            [3.0, 1.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 4.0],
            [0.0, 4.0],
        ];
        let ring = [4, 5, 6, 7, 8, 0, 1, 2, 3];
        assert_eq!(concave_diagonal(&points, &ring), Some((4, 0)));
    }

    #[test]
    fn winding_resolves_vertices_holes_and_boundary_distance() {
        let square = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        let hole = [[1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]];
        let query = [2.0, 2.0];
        let outer = polygon_winding(square, query, 0.0);
        let inner = polygon_winding(hole, query, 0.0);
        assert_eq!(
            outer,
            Some(Winding {
                crossings: 1,
                on_boundary: false
            })
        );
        assert_eq!(
            inner,
            Some(Winding {
                crossings: -1,
                on_boundary: false
            })
        );
        assert_eq!(
            outer.and_then(|outer| outer.combine(inner?)),
            Some(Winding::default())
        );
        for query in [[0.0, 0.0], [0.0, 2.0], [4.0, 4.0]] {
            assert!(polygon_winding(square, query, 0.0).is_some_and(|w| w.on_boundary));
        }
        let query = [-0.001, 2.0];
        assert_eq!(
            polygon_winding(square, query, 0.0),
            Some(Winding::default())
        );
        assert!(polygon_winding(square, query, 0.002).is_some_and(|w| w.on_boundary));
        assert_eq!(
            polygon_winding([[0.0, 0.0]; 3], [1.0, 1.0], 0.0),
            Some(Winding::default())
        );
        assert!(polygon_winding(square, [f64::NAN, 0.0], 0.0).is_none());
        assert!(polygon_winding(square, query, -1.0).is_none());
    }

    #[test]
    fn polygon_area_is_translation_invariant_and_oriented() {
        let base = 1.0e12;
        let points = [
            [base, -base],
            [base + 4.0, -base],
            [base + 4.0, -base + 3.0],
            [base, -base + 3.0],
        ];
        assert_eq!(polygon_area_twice(points), 24.0);
        assert_eq!(polygon_area_twice(points.into_iter().rev()), -24.0);
        assert_eq!(
            polygon_area_twice(points.into_iter().chain([points[0]])),
            24.0
        );
        assert_eq!(area_twice(&points, &[0, 1, 2, 3]), 24.0);
        assert_eq!(polygon_area_twice([points[0], points[1]]), 0.0);
        assert!(polygon_area_twice([[f64::NAN, 1.0]]).is_nan());
        assert!(area_twice(&points, &[0, 1, 9]).is_nan());
    }

    #[test]
    fn dual_graph_respects_concavity_holes_and_exterior_retained_points() {
        // Concave U-shaped domain with two holes in its arms. The holes
        // and outer constraints can appear in arbitrary loop order.
        let points = [
            [0., 0.],
            [8., 0.],
            [8., 8.],
            [5., 8.],
            [5., 3.],
            [3., 3.],
            [3., 8.],
            [0., 8.],
            [1., 4.],
            [1., 6.],
            [2., 6.],
            [2., 4.],
            [6., 4.],
            [6., 6.],
            [7., 6.],
            [7., 4.],
            [4., 6.],
            [1.5, 5.],
            [4., 1.],
        ];
        let loops = vec![
            vec![8, 9, 10, 11],
            vec![0, 1, 2, 3, 4, 5, 6, 7],
            vec![12, 13, 14, 15],
        ];
        let replacement =
            triangulate_retaining(&points, &loops, &[18]).expect("valid interior retained point");
        assert_eq!(
            replacement.len(),
            20,
            "Euler face count includes both holes and retained vertex"
        );
        assert!(
            replacement.iter().flatten().any(|&id| id == 18),
            "retained interior identity"
        );
        let actual =
            boundary(replacement.iter().map(<[usize; 3]>::as_slice)).expect("oriented boundary");
        assert_eq!(
            boundary_edges(&actual),
            boundary_edges(&loops),
            "all directed constraints survive"
        );
        assert!(
            triangulate_retaining(&points, &loops, &[16]).is_none(),
            "concave exterior point cannot be retained"
        );
        assert!(
            triangulate_retaining(&points, &loops, &[17]).is_none(),
            "hole point cannot be retained"
        );
    }

    #[test]
    fn adjacent_float_coordinates_need_no_representable_interior_centroid() {
        let next = 1.0_f64.next_up();
        let points = [[1., 1.], [next, 1.], [next, next], [1., next]];
        let result = triangulate(&points, &[vec![0, 1, 2, 3]])
            .expect("positive-area square of adjacent f64 coordinates");
        assert_eq!(
            result.len(),
            2,
            "topological classification does not require an interior floating-point sample"
        );
    }

    #[test]
    fn interior_vertex_removal_preserves_directed_square_boundary() {
        let points = [[0., 0.], [2., 0.], [2., 2.], [0., 2.], [1., 1.]];
        let source = [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]];
        let replacement = retriangulate_patch(&points, &source, &[]).expect("certified planar fan");
        assert_eq!(replacement.len(), 2, "interior vertex should be removable");
        let loops =
            boundary(replacement.iter().map(<[usize; 3]>::as_slice)).expect("replacement boundary");
        assert_eq!(
            loops,
            vec![vec![0, 1, 2, 3]],
            "boundary must preserve winding and IDs"
        );
        assert!(
            replacement.iter().flatten().all(|&id| id != 4),
            "only original boundary IDs survive"
        );
    }

    #[test]
    fn triangulated_annulus_keeps_hole_and_boundary_ids() {
        let points = [
            [0., 0.],
            [4., 0.],
            [4., 4.],
            [0., 4.],
            [1., 1.],
            [1., 3.],
            [3., 3.],
            [3., 1.],
        ];
        let loops = vec![vec![0, 1, 2, 3], vec![4, 5, 6, 7]];
        let source = triangulate(&points, &loops).expect("valid annulus");
        let mut refined_points = points.to_vec();
        let mut refined = Vec::new();
        for [a, b, c] in source {
            let id = refined_points.len();
            refined_points.push(std::array::from_fn(|axis| {
                (points[a][axis] + points[b][axis] + points[c][axis]) / 3.
            }));
            refined.extend([[a, b, id], [b, c, id], [c, a, id]]);
        }
        let replacement =
            retriangulate_patch(&refined_points, &refined, &[]).expect("certified annulus");
        assert_eq!(
            replacement.len(),
            8,
            "annulus without interior vertices has eight triangles"
        );
        assert_eq!(
            boundary(replacement.iter().map(<[usize; 3]>::as_slice)),
            Some(loops),
            "hole orientation and constraints must survive"
        );
        assert!(
            !inside_domain(&points, &[vec![0, 1, 2, 3], vec![4, 5, 6, 7]], [2., 2.]),
            "hole must stay empty"
        );
    }

    #[test]
    fn malformed_or_overlapping_domains_do_not_certify() {
        let points = [[0., 0.], [2., 0.], [2., 2.], [0., 2.], [1., 1.]];
        assert!(
            retriangulate_patch(&points, &[[0, 1, 4], [1, 4, 2]], &[]).is_none(),
            "reversed triangle"
        );
        assert!(
            retriangulate_patch(&points, &[[0, 1, 4], [0, 1, 4]], &[]).is_none(),
            "duplicate positive triangle"
        );
        assert!(
            retriangulate_patch(&points, &[[0, 1, 99]], &[]).is_none(),
            "invalid vertex ID"
        );
        assert!(
            retriangulate_patch(&points, &[[0, 1, 2], [0, 2, 3]], &[]).is_none(),
            "no smaller replacement"
        );
        assert!(
            !valid_domain(&points, &[vec![0, 2, 1, 3]]),
            "self-crossing ring"
        );
        assert!(
            !valid_domain(&points, &[vec![0, 1, 99]]),
            "invalid boundary ID"
        );
        assert!(
            !valid_domain(&points, &[vec![0, 1, 2, 3], vec![0, 3, 4]]),
            "hole touching outer boundary"
        );
        assert!(
            !inside_domain(&points, &[vec![0, 1, 2, 3]], [f64::NAN, 0.]),
            "invalid query"
        );
        assert!(
            boundary([&[0, 0, 1][..]].into_iter()).is_none(),
            "degenerate edge"
        );
    }
}

#[cfg(test)]
mod interior_witness_tests {
    use super::*;
    #[test]
    fn interior_witness_is_independent_of_aspect_ratio_and_traversal() {
        for [sx, sy] in [[1.0, 1.0], [1.0e-12, 1.0e12], [1.0e12, 1.0e-12]] {
            let mut ring = [
                [0.0, 0.0],
                [sx, 0.0],
                [sx, sy * 1.0e-13],
                [0.0, sy * 1.0e-13],
            ];
            for _ in 0..2 {
                let p = interior_witness(&ring).expect("representable interior");
                assert!(p[0] > 0.0 && p[0] < sx && p[1] > 0.0 && p[1] < sy * 1.0e-13);
                ring.reverse();
            }
        }
        assert!(interior_witness(&[[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]]).is_none());
    }
}
