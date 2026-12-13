//! Canonicalize selected Boolean regions into shared manifold topology.

use super::curve_equivalence::{
    CurveCoincidence, validate_endpoint_aligned_coincidence, validate_sampled_coincidence,
};
use super::tolerance::BooleanTolerance;
use super::{
    AltCurve, AltCurveShell, AltRegion, Alternative, BoundedCurve, BoundingBox, Cut, Edge, EdgeId,
    HashMap, NurbsCurve, ParametricCurve, Point3, SearchNearestParameter, SearchParameter,
    ShapeOpsCurve, ShapeOpsSurface, Shell, SnapCurveEndpoints, Vector4, Vertex, VertexId, Wire,
    conversion, faces_classification,
};
use monstertruck_core::{cgmath64::MetricSpace, tolerance::DEFAULT_NUMERICAL_TOLERANCES};
use monstertruck_topology::GeometryAccess;
use std::{cmp::Ordering, collections::BTreeMap};

fn certified_homogeneous_curve_box(curve: &NurbsCurve<Vector4>) -> Option<BoundingBox<Point3>> {
    let mut bounds = BoundingBox::new();
    let mut any = false;
    for control in curve.control_points() {
        let weight = control.w;
        if !(weight > 0.0 && weight.is_finite()) {
            return None;
        }
        let point = Point3::new(control.x / weight, control.y / weight, control.z / weight);
        if !point.x.is_finite() || !point.y.is_finite() || !point.z.is_finite() {
            return None;
        }
        bounds.push(point);
        any = true;
    }
    any.then_some(bounds)
}

pub(super) fn certified_alt_curve_box<C, S>(
    curve: &AltCurve<C, S>,
    tolerances: BooleanTolerance,
) -> Option<BoundingBox<Point3>>
where
    C: BoundedCurve<Point = Point3>,
    S: ShapeOpsSurface,
{
    match curve {
        Alternative::FirstType(curve) => curve.certified_spatial_bounds(),
        Alternative::SecondType(curve) => conversion::exact_iso_leader(curve, tolerances)
            .and_then(|exact| certified_homogeneous_curve_box(&exact)),
    }
}

pub(super) fn point_inside_padded_box(
    bounds: BoundingBox<Point3>,
    point: Point3,
    pad: f64,
) -> bool {
    let min = bounds.min();
    let max = bounds.max();
    (0..3).all(|axis| point[axis] >= min[axis] - pad && point[axis] <= max[axis] + pad)
}

type AltEdge<C, S> = Edge<Point3, AltCurve<C, S>>;
type VertexKey = VertexId<Point3>;
type SourceEdgeId<C, S> = EdgeId<AltCurve<C, S>>;
type SourceVertexId = VertexId<Point3>;
type SourceVertex = (SourceVertexId, Point3);
type SourceEdgeEvidence = (SourceVertexId, Point3);
type RebuiltEdgeCache<C, S> = HashMap<SourceEdgeId<C, S>, (bool, Vec<AltEdge<C, S>>)>;

// Weld representatives are geometric, not HashMap/EdgeId insertion-order
// choices. A full ordering is necessary near tolerance-cell boundaries.
pub(super) fn point_lex_cmp(a: &Point3, b: &Point3) -> std::cmp::Ordering {
    a.x.total_cmp(&b.x)
        .then_with(|| a.y.total_cmp(&b.y))
        .then_with(|| a.z.total_cmp(&b.z))
}

/// Total-ordered floating X coordinate for an unquantized spatial index.
#[derive(Clone, Copy, Debug)]
struct SpatialX(f64);
impl PartialEq for SpatialX {
    fn eq(&self, other: &Self) -> bool { self.cmp(other) == Ordering::Equal }
}
impl Eq for SpatialX {}
impl PartialOrd for SpatialX {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> { Some(self.cmp(other)) }
}
impl Ord for SpatialX {
    fn cmp(&self, other: &Self) -> Ordering { self.0.total_cmp(&other.0) }
}
const fn finite_point(point: Point3) -> bool {
    point.x.is_finite() && point.y.is_finite() && point.z.is_finite()
}

fn curves_sampled_coincident<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    lhs: &AltEdge<C, S>,
    rhs: &AltEdge<C, S>,
    tolerances: BooleanTolerance,
) -> bool {
    lhs.with_geometry_pair(rhs, |lhs_curve, rhs_curve| {
        // Retain the original oriented numerical charts for reversed uses.
        let lhs_owned = (!lhs.orientation())
            .then(|| monstertruck_geometry::prelude::Invertible::inverse(lhs_curve));
        let rhs_owned = (!rhs.orientation())
            .then(|| monstertruck_geometry::prelude::Invertible::inverse(rhs_curve));
        let lhs = lhs_owned.as_ref().unwrap_or(lhs_curve);
        let rhs = rhs_owned.as_ref().unwrap_or(rhs_curve);
        validate_endpoint_aligned_coincidence::<Point3, _>(lhs, rhs, tolerances)
            == CurveCoincidence::SampledValidation
            || validate_sampled_coincidence::<Point3, _>(lhs, rhs, tolerances)
                == CurveCoincidence::SampledValidation
    })
}

/// Immutable source graph, with a separate ordered point index for each
/// coordinate. A certified curve enclosure bounds the query on every axis;
/// choose the smallest interval and retain the exact existing 3D filter.
struct SourceIncidence {
    vertices: [Vec<SourceVertex>; 3],
    outgoing: HashMap<SourceVertexId, Vec<SourceEdgeEvidence>>,
}

impl SourceIncidence {
    fn new(
        vertices: HashMap<SourceVertexId, Point3>,
        edges: impl IntoIterator<Item = (SourceVertexId, SourceVertexId, Point3)>,
    ) -> Option<Self> {
        if vertices.values().any(|&point| !finite_point(point)) {
            return None;
        }
        let points = vertices.into_iter().collect::<Vec<_>>();
        let vertices = std::array::from_fn(|axis| {
            let mut sorted = points.clone();
            sorted.sort_by(|a, b| {
                a.1[axis]
                    .total_cmp(&b.1[axis])
                    .then_with(|| point_lex_cmp(&a.1, &b.1))
            });
            sorted
        });
        let mut outgoing = HashMap::<_, Vec<_>>::new();
        for (front, back, midpoint) in edges {
            outgoing.entry(front).or_default().push((back, midpoint));
        }
        Some(Self { vertices, outgoing })
    }

    fn candidate_vertices(&self, bounds: Option<BoundingBox<Point3>>, pad: f64) -> &[SourceVertex] {
        let Some(bounds) = bounds else {
            return &self.vertices[0];
        };
        let min = bounds.min();
        let max = bounds.max();
        (0..3)
            .map(|axis| {
                let sorted = &self.vertices[axis];
                let lo = min[axis] - pad;
                let hi = max[axis] + pad;
                let start = sorted.partition_point(|(_, point)| point[axis] < lo);
                let end = sorted.partition_point(|(_, point)| point[axis] <= hi);
                &sorted[start..end.max(start)]
            })
            .min_by_key(|slice| slice.len())
            .unwrap_or(&self.vertices[0])
    }
}

struct WeldContext<C: ShapeOpsCurve<S>, S: ShapeOpsSurface> {
    vertices_by_x: BTreeMap<SpatialX, Vec<Vertex<Point3>>>,
    tolerances: BooleanTolerance,
    edges: HashMap<(VertexKey, VertexKey), Vec<AltEdge<C, S>>>,
    source: SourceIncidence,
    additional_nodes: Vec<Point3>,
    // An edge can occur in multiple selected face regions. Splitting it is
    // purely a function of the fixed input graph and canonical vertex set.
    rebuilt_edges: RebuiltEdgeCache<C, S>,
}

impl<C: ShapeOpsCurve<S>, S: ShapeOpsSurface> WeldContext<C, S> {
    fn new(regions: &[AltRegion<C, S>], tolerances: BooleanTolerance) -> Option<Self> {
        let mut source_edges_by_id =
            HashMap::<SourceEdgeId<C, S>, (SourceVertexId, SourceVertexId, Point3)>::new();
        let mut source_vertex_points = HashMap::<SourceVertexId, Point3>::new();
        for edge in regions
            .iter()
            .flat_map(super::faces_classification::BooleanRegion::absolute_boundaries)
            .flat_map(|wire| wire.iter())
        {
            let front = edge.absolute_front();
            let back = edge.absolute_back();
            source_vertex_points
                .entry(front.id())
                .or_insert_with(|| front.point());
            source_vertex_points
                .entry(back.id())
                .or_insert_with(|| back.point());
            source_edges_by_id.entry(edge.id()).or_insert_with(|| {
                let midpoint = edge.with_geometry(|curve| {
                    let (t0, t1) = curve.range_tuple();
                    curve.evaluate(f64::midpoint(t0, t1))
                });
                (front.id(), back.id(), midpoint)
            });
        }
        let source = SourceIncidence::new(source_vertex_points, source_edges_by_id.into_values())?;
        let mut context = Self {
            vertices_by_x: BTreeMap::new(),
            tolerances,
            edges: HashMap::new(),
            source,
            additional_nodes: Vec::new(),
            rebuilt_edges: HashMap::default(),
        };
        let source_points = context.source.vertices[0]
            .iter()
            .map(|&(_, point)| point)
            .collect::<Vec<_>>();
        for point in source_points {
            context.canonical_vertex(point)?;
        }
        Some(context)
    }

    fn canonical_vertex(&mut self, point: Point3) -> Option<Vertex<Point3>> {
        if !finite_point(point) {
            return None;
        }
        let tol = self.tolerances.length;
        // Ordered X-coordinate interval only discovers candidates. Exact
        // 3D distance at the operation's requested length proves acceptance.
        let min = SpatialX(point.x - tol);
        let max = SpatialX(point.x + tol);
        if let Some(existing) = self
            .vertices_by_x
            .range(min..=max)
            .flat_map(|(_, vertices)| vertices)
            .filter(|vertex| vertex.point().distance(point) <= tol)
            .min_by(|a, b| point_lex_cmp(&a.point(), &b.point()))
        {
            return Some(existing.clone());
        }
        let vertex = Vertex::new(point);
        self.vertices_by_x
            .entry(SpatialX(point.x))
            .or_default()
            .push(vertex.clone());
        Some(vertex)
    }

    fn canonical_edge(&mut self, rebuilt: AltEdge<C, S>) -> AltEdge<C, S> {
        let forward = (rebuilt.front().id(), rebuilt.back().id());
        let reverse = (rebuilt.back().id(), rebuilt.front().id());
        let canonical = self
            .edges
            .get(&forward)
            .into_iter()
            .chain(self.edges.get(&reverse))
            .flatten()
            .find(|candidate| curves_sampled_coincident(candidate, &rebuilt, self.tolerances))
            .cloned();
        if let Some(canonical) = canonical {
            if canonical.front() == rebuilt.front() {
                canonical
            } else {
                canonical.inverse()
            }
        } else {
            self.edges.entry(forward).or_default().push(rebuilt.clone());
            rebuilt
        }
    }

    fn split_vertices(
        &mut self,
        curve: &AltCurve<C, S>,
        front: &Vertex<Point3>,
        back: &Vertex<Point3>,
    ) -> Option<Vec<(f64, f64, Vertex<Point3>)>> {
        let curve_bounds = certified_alt_curve_box(curve, self.tolerances);
        let (t0, t1) = curve.range_tuple();
        let span = t1 - t0;
        if !t0.is_finite() || !t1.is_finite() || t1 <= t0 {
            return None;
        }
        // The curve and numerical chart remain immutable throughout this
        // split search. Distinct source vertices, explicit nodes and edge
        // midpoints may share exact coordinates; memoize both hits and misses.
        let mut projected_points = HashMap::<[u64; 3], Option<f64>>::default();
        let tolerance = self.tolerances.length;
        let mut parameter_on_curve = |point: Point3| {
            *projected_points
                .entry([point.x.to_bits(), point.y.to_bits(), point.z.to_bits()])
                .or_insert_with(|| {
                    curve
                        .search_parameter(point, None, 100)
                        .or_else(|| curve.search_nearest_parameter(point, None, 100))
                        .and_then(|seed| {
                            super::curve_refinement::point_parameter(curve, point, seed, tolerance)
                        })
                        .filter(|&parameter| {
                            parameter.is_finite()
                                && curve.evaluate(parameter).distance(point) <= tolerance
                        })
                })
        };
        let projection_pad =
            DEFAULT_NUMERICAL_TOLERANCES.boolean_weld_projection_factor * self.tolerances.length;
        let projected_vertices = self
            .source
            .candidate_vertices(curve_bounds, projection_pad)
            .iter()
            .filter(|(_, point)| {
                curve_bounds
                    .is_none_or(|bounds| point_inside_padded_box(bounds, *point, projection_pad))
            })
            .filter_map(|(id, point)| {
                parameter_on_curve(*point).map(|parameter| (*id, (*point, parameter)))
            })
            .collect::<HashMap<_, _>>();
        let mut raw_splits = Vec::new();
        // Explicit noding uses verified exact on-curve points, including
        // T-junction endpoints and proper intersections of two curves.
        // The ordinary topology weld retains its existing segment evidence.
        if !self.additional_nodes.is_empty() {
            for &point in &self.additional_nodes {
                if curve_bounds
                    .is_some_and(|bounds| !point_inside_padded_box(bounds, point, projection_pad))
                {
                    continue;
                }
                if let Some(parameter) = parameter_on_curve(point) {
                    let progress = (parameter - t0) / span;
                    if progress > 0.0 && progress < 1.0 {
                        raw_splits.push((progress, parameter, point));
                    }
                }
            }
        }
        // Only source edges whose two endpoints project to this curve can
        // supply segment evidence. Follow the source adjacency instead of
        // scanning unrelated edges on every noding operation.
        for (candidate_front, &(front_point, front_parameter)) in &projected_vertices {
            for (candidate_back, candidate_midpoint) in self
                .source
                .outgoing
                .get(candidate_front)
                .into_iter()
                .flatten()
            {
                let Some(&(back_point, back_parameter)) = projected_vertices.get(candidate_back)
                else {
                    continue;
                };
                if curve_bounds.is_some_and(|bounds| {
                    !point_inside_padded_box(bounds, *candidate_midpoint, projection_pad)
                }) || parameter_on_curve(*candidate_midpoint).is_none()
                {
                    continue;
                }
                for (point, parameter) in
                    [(front_point, front_parameter), (back_point, back_parameter)]
                {
                    let progress = (parameter - t0) / span;
                    if progress > 0.0 && progress < 1.0 {
                        raw_splits.push((progress, parameter, point));
                    }
                }
            }
        }
        // Canonicalize near-equal cut points in geometric order BEFORE
        // assigning their shared vertex identity. Sorting only after this
        // step leaves the representative to arbitrary source-edge ordering.
        raw_splits.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| point_lex_cmp(&a.2, &b.2)));
        let mut split_vertices = Vec::new();
        for (progress, parameter, point) in raw_splits {
            let vertex = self.canonical_vertex(point)?;
            if vertex != *front
                && vertex != *back
                && !split_vertices
                    .iter()
                    .any(|(_, _, existing)| existing == &vertex)
            {
                split_vertices.push((progress, parameter, vertex));
            }
        }
        split_vertices.sort_by(|lhs, rhs| lhs.0.total_cmp(&rhs.0));
        split_vertices.dedup_by(|lhs, rhs| lhs.2 == rhs.2);
        Some(split_vertices)
    }

    fn rebuild_edge(&mut self, edge: &AltEdge<C, S>) -> Option<Vec<AltEdge<C, S>>> {
        let key = edge.id();
        let orientation = edge.orientation();
        if !self.rebuilt_edges.contains_key(&key) {
            // Preserve the traversal in which the edge is first admitted to
            // the weld. Subsequent uses must share the resulting topology.
            let rebuilt = self.rebuild_edge_uncached(edge)?;
            self.rebuilt_edges.insert(key, (orientation, rebuilt));
        }
        let (first_orientation, rebuilt) = self.rebuilt_edges.get(&key)?;
        Some(if orientation == *first_orientation {
            rebuilt.clone()
        } else {
            rebuilt.iter().rev().map(Edge::inverse).collect()
        })
    }

    fn rebuild_edge_uncached(&mut self, edge: &AltEdge<C, S>) -> Option<Vec<AltEdge<C, S>>> {
        let front = self.canonical_vertex(edge.front().point())?;
        let back = self.canonical_vertex(edge.back().point())?;
        if front == back {
            return Some(Vec::new());
        }
        let curve = edge.oriented_curve();
        let split_vertices = self.split_vertices(&curve, &front, &back)?;
        let mut pieces = Vec::with_capacity(split_vertices.len() + 1);
        let mut remaining = curve;
        let mut segment_front = front;
        for (_, original_parameter, split_vertex) in split_vertices {
            let point = split_vertex.point();
            // The discovery pass already certified this original-curve
            // parameter. Prefer it when it is still valid in the *remaining*
            // curve's domain. B-spline cuts often preserve knot parameters,
            // but lines reset their domain: a later split must be recovered
            // from the remaining curve if the initial parameter no longer
            // evaluates to this exact vertex.
            let on_remaining = |t: f64| {
                let (start, end) = remaining.range_tuple();
                t.is_finite()
                    && t > start
                    && t < end
                    && remaining.evaluate(t).distance(point) <= self.tolerances.length
            };
            let seed = if on_remaining(original_parameter) {
                original_parameter
            } else {
                remaining
                    .search_parameter(point, None, 100)
                    .or_else(|| remaining.search_nearest_parameter(point, None, 100))?
            };
            let parameter = super::curve_refinement::point_parameter(
                &remaining,
                point,
                seed,
                self.tolerances.length,
            )
            .filter(|&t| on_remaining(t))?;
            let later = remaining.cut(parameter);
            if remaining.back().distance(point) > self.tolerances.length
                || later.front().distance(point) > self.tolerances.length
            {
                return None;
            }
            remaining.snap_endpoints(segment_front.point(), point);
            let segment = Edge::new_unchecked(&segment_front, &split_vertex, remaining);
            pieces.push(self.canonical_edge(segment));
            remaining = later;
            segment_front = split_vertex;
        }
        remaining.snap_endpoints(segment_front.point(), back.point());
        let segment = Edge::new_unchecked(&segment_front, &back, remaining);
        pieces.push(self.canonical_edge(segment));
        Some(pieces)
    }
}

/// Rebuild selected regions with shared exact edges noded at verified 3D
/// intersections and T-junctions. Analytic curves are cut at exact parameters,
/// not replaced with polygon segments.
pub(super) fn node_selected_regions<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    regions: &[AltRegion<C, S>],
    nodes: &[Point3],
    tolerances: BooleanTolerance,
) -> Option<Vec<AltRegion<C, S>>> {
    let mut context = WeldContext::new(regions, tolerances)?;
    context.additional_nodes = nodes.to_vec();
    regions
        .iter()
        .map(|region| {
            let wires = region
                .absolute_boundaries()
                .iter()
                .map(|wire| {
                    let pieces = wire
                        .iter()
                        .map(|edge| context.rebuild_edge(edge))
                        .collect::<Option<Vec<_>>>()?;
                    Some(Wire::from(pieces.into_iter().flatten().collect::<Vec<_>>()))
                })
                .collect::<Option<Vec<_>>>()?;
            Some(region.with_boundaries(wires))
        })
        .collect()
}

pub(super) fn weld_coincident_regions<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    regions: &[AltRegion<C, S>],
    tolerances: BooleanTolerance,
) -> Option<AltCurveShell<C, S>> {
    let rebuilt_regions = node_selected_regions(regions, &[], tolerances)?;
    let separated = rebuilt_regions
        .into_iter()
        .flat_map(|region| {
            super::planar_union::split_disconnected_planar_region(&region, tolerances.length)
                .unwrap_or_else(|| vec![region])
        })
        .collect::<Vec<_>>();
    faces_classification::materialize_regions(&separated)
}

/// Reconcile duplicate edge references after converting temporary SSI leaders
/// to final curve types. Only edges with an already-shared vertex index pair
/// are considered. Original curves are never altered: identity is shared only
/// after symmetric geometric validation at the *numerical* Boolean tolerance.
pub(super) fn weld_converted_duplicate_edges<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    shell: &Shell<Point3, C, S>,
    tolerances: BooleanTolerance,
) -> Option<Shell<Point3, C, S>> {
    let mut compressed = shell.compress();
    let mut buckets = HashMap::<(usize, usize), Vec<usize>>::default();
    let mut representatives = (0..compressed.edges.len()).collect::<Vec<_>>();
    let mut reconciled = false;
    for (index, edge) in compressed.edges.iter().enumerate() {
        let (front, back) = edge.vertices;
        let key = (front.min(back), front.max(back));
        let candidates = buckets.entry(key).or_default();
        let replacement = candidates.iter().copied().find(|&other| {
            let prior = &compressed.edges[other].curve;
            let candidate = &edge.curve;
            let prior_inverse = prior.inverse();
            let candidate_inverse = candidate.inverse();
            [prior, &prior_inverse].into_iter().any(|left| {
                [candidate, &candidate_inverse].into_iter().any(|right| {
                    super::curve_equivalence::validate_shared_endpoint_interior_coincidence::<
                        Point3,
                        _,
                    >(
                        left,
                        right,
                        &[compressed.vertices[key.0], compressed.vertices[key.1]],
                        tolerances,
                    ) == CurveCoincidence::SampledValidation
                        || validate_sampled_coincidence::<Point3, _>(left, right, tolerances)
                            == CurveCoincidence::SampledValidation
                        || validate_endpoint_aligned_coincidence::<Point3, _>(
                            left, right, tolerances,
                        ) == CurveCoincidence::SampledValidation
                })
            })
        });
        if let Some(other) = replacement {
            representatives[index] = other;
            reconciled = true;
        } else {
            candidates.push(index);
        }
    }
    if !reconciled {
        return None;
    }
    for use_ in compressed
        .faces
        .iter_mut()
        .flat_map(|face| face.boundaries.iter_mut())
        .flatten()
    {
        let original = use_.index;
        let representative = representatives[original];
        if representative != original {
            if compressed.edges[original].vertices != compressed.edges[representative].vertices {
                use_.orientation = !use_.orientation;
            }
            use_.index = representative;
        }
    }
    compressed.compact_unused_topology().ok()?;
    Shell::extract(compressed).ok()
}

#[cfg(test)]
fn weld_coincident_topology<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    shell: &AltCurveShell<C, S>,
) -> AltCurveShell<C, S> {
    let regions = shell
        .iter()
        .enumerate()
        .map(|(key, face)| {
            faces_classification::BooleanRegion::new(
                face.absolute_boundaries().clone(),
                face.surface(),
                face.orientation(),
                key,
                key,
            )
        })
        .collect::<Vec<_>>();
    weld_coincident_regions(
        &regions,
        BooleanTolerance::new(DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length),
    )
    .expect("test fixture must produce a valid welded shell")
}

#[cfg(test)]
mod weld_tests {
    use super::*;
    use monstertruck_core::cgmath64::EuclideanSpace;
    use monstertruck_core::tolerance::{KERNEL_EPSILON, Tolerance};
    use monstertruck_geometry::prelude::{BsplineCurve, KnotVector, Line, Plane};
    use monstertruck_modeling::{Curve, Surface};
    use monstertruck_topology::{Face, Shell};

    fn alt_line(front: Point3, back: Point3) -> AltCurve<Curve, Surface> {
        Alternative::FirstType(Curve::from(Line(front, back)))
    }

    #[test]
    fn indexed_source_vertices_match_full_enclosure_filter() {
        let vertices = (-5..=5)
            .flat_map(|x| {
                (-4..=4).flat_map(move |y| {
                    [-0.0, 0.0, 1.0]
                        .into_iter()
                        .map(move |z| Vertex::new(Point3::new(f64::from(x), f64::from(y), z)))
                })
            })
            .collect::<Vec<_>>();
        let points = vertices
            .iter()
            .map(|vertex| (vertex.id(), vertex.point()))
            .collect::<HashMap<_, _>>();
        let edges = vertices
            .windows(2)
            .map(|pair| (pair[0].id(), pair[1].id(), pair[0].point()));
        let index = SourceIncidence::new(points.clone(), edges).expect("finite input graph");
        assert_eq!(index.candidate_vertices(None, 0.).len(), points.len());
        for (lo, hi, pad) in [
            (Point3::new(-3., -0.5, -0.), Point3::new(3., 0.5, 0.), 0.),
            (Point3::new(-0.25, -4., 0.), Point3::new(0.25, 4., 1.), 0.),
            (Point3::new(-4., -4., 0.9), Point3::new(4., 4., 1.), 0.05),
            (Point3::new(-1.5, -1.5, -1.), Point3::new(1.5, 1.5, 1.), 0.5),
            (Point3::new(10., -4., 0.), Point3::new(11., 4., 1.), 0.),
        ] {
            let mut bounds = BoundingBox::new();
            bounds.push(lo);
            bounds.push(hi);
            let actual = index
                .candidate_vertices(Some(bounds), pad)
                .iter()
                .filter(|(_, point)| point_inside_padded_box(bounds, *point, pad))
                .map(|(id, _)| *id)
                .collect::<std::collections::HashSet<_>>();
            let expected = points
                .iter()
                .filter(|(_, point)| point_inside_padded_box(bounds, **point, pad))
                .map(|(id, _)| *id)
                .collect::<std::collections::HashSet<_>>();
            assert_eq!(actual, expected);
        }
        // Preserve distinct source identities including coincident vertices.
        for pair in vertices.windows(2) {
            assert_eq!(
                index.outgoing[&pair[0].id()],
                vec![(pair[1].id(), pair[0].point())]
            );
        }
    }

    #[test]
    fn source_edge_has_one_subdivision_for_both_orientations() {
        let endpoints =
            Vertex::from_points([Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)]);
        let original = Edge::new_unchecked(
            &endpoints[0],
            &endpoints[1],
            alt_line(endpoints[0].point(), endpoints[1].point()),
        );
        let mut context: WeldContext<Curve, Surface> =
            WeldContext::new(&[], BooleanTolerance::new(1.0e-6))
                .expect("empty input has a valid welding context");
        context.additional_nodes.push(Point3::new(0.5, 0.0, 0.0));
        // Exercise reverse-first visitation too: both incident faces
        // must share the same subdivision and edge identities.
        let reversed = context
            .rebuild_edge(&original.inverse())
            .expect("inverse split");
        let first = context.rebuild_edge(&original).expect("exact split");
        let second = context.rebuild_edge(&original).expect("cached split");
        assert_eq!(first.len(), 2);
        assert_eq!(first, second);
        assert_eq!(context.rebuilt_edges.len(), 1);
        assert_eq!(
            reversed,
            first.iter().rev().map(Edge::inverse).collect::<Vec<_>>()
        );
        assert_eq!(first[0].front().point(), reversed[1].back().point());
        assert_eq!(first[1].back().point(), reversed[0].front().point());
    }

    #[test]
    fn vertex_weld_respects_sub_epsilon_length_and_extreme_finite_coordinates() {
        let first = Point3::new(0.0, 0.0, 0.0);
        let different = Point3::new(0.0, 0.0, 5.0e-7);
        let genuinely_near = Point3::new(0.0, 0.0, 5.0e-9);
        let mut precise: WeldContext<Curve, Surface> =
            WeldContext::new(&[], BooleanTolerance::new(1.0e-8)).expect("empty source");
        let origin = precise.canonical_vertex(first).expect("finite point");
        let unrelated = precise.canonical_vertex(different).expect("finite point");
        assert_ne!(origin.id(), unrelated.id());
        assert_eq!(
            precise
                .canonical_vertex(genuinely_near)
                .expect("finite point")
                .id(),
            origin.id()
        );

        let mut broad: WeldContext<Curve, Surface> =
            WeldContext::new(&[], BooleanTolerance::new(1.0e-6)).expect("empty source");
        let same = broad.canonical_vertex(first).expect("finite point");
        assert_eq!(
            broad
                .canonical_vertex(different)
                .expect("finite point")
                .id(),
            same.id()
        );

        // The previous f64/i64 cell quantization saturated for large
        // coordinates. Ordered floating-coordinate searches do not.
        let high = 1.0e24_f64;
        let next = f64::from_bits(high.to_bits() + 1);
        let huge_a = Point3::new(high, 0.0, 0.0);
        let huge_b = Point3::new(next, 0.0, 0.0);
        let first = precise.canonical_vertex(huge_a).expect("finite huge point");
        let second = precise.canonical_vertex(huge_b).expect("finite huge point");
        assert_ne!(first.id(), second.id());
        assert!(
            precise
                .canonical_vertex(Point3::new(f64::NAN, 0.0, 0.0))
                .is_none()
        );
        assert!(
            precise
                .canonical_vertex(Point3::new(f64::INFINITY, 0.0, 0.0))
                .is_none()
        );
    }

    #[test]
    fn edge_coincidence_uses_operation_length_not_global_kernel_epsilon() {
        let start = Point3::new(0.0, 0.0, 0.0);
        let end = Point3::new(1.0, 0.0, 0.0);
        let gap = 5.0e-7;
        let offset_start = Point3::new(0.0, 0.0, gap);
        let offset_end = Point3::new(1.0, 0.0, gap);
        let a = Vertex::new(start);
        let b = Vertex::new(end);
        let c = Vertex::new(offset_start);
        let d = Vertex::new(offset_end);
        let first = Edge::new_unchecked(&a, &b, alt_line(start, end));
        let second = Edge::new_unchecked(&c, &d, alt_line(offset_start, offset_end));
        assert!(!curves_sampled_coincident(
            &first,
            &second,
            BooleanTolerance::new(1.0e-8),
        ));
        assert!(curves_sampled_coincident(
            &first,
            &second,
            BooleanTolerance::new(1.0e-6),
        ));
    }

    #[test]
    fn near_coincident_weld_representatives_are_order_invariant() {
        let first = Point3::new(0.0, 0.0, 0.0);
        let second = Point3::new(KERNEL_EPSILON * 0.25, 0.0, 0.0);
        let right = Point3::new(2.0, 0.0, 0.0);
        let top = Point3::new(2.0, 1.0, 0.0);
        let mk = |a: Point3, b: Point3, id: usize| {
            let front = Vertex::new(a);
            let back = Vertex::new(b);
            faces_classification::BooleanRegion::new(
                vec![Wire::from(vec![Edge::new_unchecked(
                    &front,
                    &back,
                    alt_line(a, b),
                )])],
                Surface::Plane(Plane::xy()),
                true,
                id,
                id,
            )
        };
        let near = mk(second, top, 1);
        let exact = mk(first, right, 2);
        for regions in [[near.clone(), exact.clone()], [exact, near]] {
            let mut context = WeldContext::new(
                &regions,
                BooleanTolerance::new(DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length),
            )
            .expect("valid finite source regions");
            assert_eq!(
                context
                    .canonical_vertex(first)
                    .expect("finite point")
                    .point(),
                first
            );
            assert_eq!(
                context
                    .canonical_vertex(second)
                    .expect("finite point")
                    .point(),
                first
            );
        }
    }

    #[test]
    fn weld_drops_face_collapsed_to_exact_edge_retrace() {
        let p0 = Point3::origin();
        let p1 = Point3::new(KERNEL_EPSILON * 0.5, 0.0, 0.0);
        let p2 = Point3::new(1.0, 1.0, 0.0);
        let v0 = Vertex::new(p0);
        let v1 = Vertex::new(p1);
        let v2 = Vertex::new(p2);
        let wire: Wire<Point3, AltCurve<Curve, Surface>> = vec![
            Edge::new_unchecked(&v0, &v1, alt_line(p0, p1)),
            Edge::new_unchecked(&v1, &v2, alt_line(p1, p2)),
            Edge::new_unchecked(&v2, &v0, alt_line(p2, p0)),
        ]
        .into();
        let face = Face::new_unchecked(
            vec![wire],
            Surface::Plane(Plane::new(
                Point3::origin(),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            )),
        );
        let shell: AltCurveShell<Curve, Surface> = Shell::from(vec![face]);

        let welded = weld_coincident_topology(&shell);

        assert!(
            welded.is_empty(),
            "a face reduced to one edge traversed both ways has zero area"
        );
    }

    #[test]
    fn weld_materializes_touching_negative_notch_as_simple_boundary() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let right_bottom = Point3::new(4.0, 0.0, 0.0);
        let right_top = Point3::new(4.0, 4.0, 0.0);
        let left_top = Point3::new(0.0, 4.0, 0.0);
        let notch_bottom = Point3::new(1.0, 0.0, 0.0);
        let notch_top = Point3::new(0.0, 1.0, 0.0);
        let va = Vertex::new(origin);
        let vb = Vertex::new(right_bottom);
        let vc = Vertex::new(right_top);
        let vd = Vertex::new(left_top);
        let ve = Vertex::new(notch_bottom);
        let vf = Vertex::new(notch_top);
        let wire: Wire<Point3, AltCurve<Curve, Surface>> = vec![
            Edge::new_unchecked(&va, &vb, alt_line(origin, right_bottom)),
            Edge::new_unchecked(&vb, &vc, alt_line(right_bottom, right_top)),
            Edge::new_unchecked(&vc, &vd, alt_line(right_top, left_top)),
            Edge::new_unchecked(&vd, &va, alt_line(left_top, origin)),
            Edge::new_unchecked(&va, &vf, alt_line(origin, notch_top)),
            Edge::new_unchecked(&vf, &ve, alt_line(notch_top, notch_bottom)),
            Edge::new_unchecked(&ve, &va, alt_line(notch_bottom, origin)),
        ]
        .into();
        let surface = Surface::Plane(Plane::new(
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ));
        let shell: AltCurveShell<Curve, Surface> =
            Shell::from(vec![Face::new_unchecked(vec![wire], surface)]);

        let welded = weld_coincident_topology(&shell);

        assert_eq!(welded.len(), 1);
        assert_eq!(welded[0].absolute_boundaries().len(), 1);
        let boundary = &welded[0].absolute_boundaries()[0];
        assert!(boundary.is_simple());
        assert!(
            boundary
                .vertex_iter()
                .all(|vertex| !vertex.point().near(&origin))
        );
        for expected in [right_bottom, right_top, left_top, notch_bottom, notch_top] {
            assert!(
                boundary
                    .vertex_iter()
                    .any(|vertex| vertex.point().near(&expected)),
                "materialized notch boundary must preserve geometric corner {expected:?}",
            );
        }
    }

    #[test]
    fn repeated_noding_preserves_curve_geometry_after_parameter_range_changes() {
        let start = Point3::new(0.0, 0.0, 0.0);
        let finish = Point3::new(4.0, 0.0, 0.0);
        for curve in [
            Alternative::FirstType(Curve::from(Line(start, finish))),
            Alternative::FirstType(Curve::from(BsplineCurve::new_unchecked(
                KnotVector::bezier_knot(1),
                vec![start, finish],
            ))),
        ] {
            let front = Vertex::new(start);
            let back = Vertex::new(finish);
            let whole = Edge::new_unchecked(&front, &back, curve);
            let region = faces_classification::BooleanRegion::new(
                vec![Wire::from(vec![whole.clone()])],
                Surface::Plane(Plane::xy()),
                true,
                0,
                0,
            );
            let mut context = WeldContext::new(
                &[region],
                BooleanTolerance::new(DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length),
            )
            .expect("finite region geometry");
            context.additional_nodes = [1.0, 2.0, 3.0].map(|x| Point3::new(x, 0.0, 0.0)).to_vec();
            let pieces = context
                .rebuild_edge(&whole)
                .expect("all exact cut points must be representable");
            assert_eq!(pieces.len(), 4);
            for (index, piece) in pieces.iter().enumerate() {
                let a = Point3::new(
                    monstertruck_core::scalar::exact_usize_to_f64(index)
                        .expect("fixture integer is exactly representable"),
                    0.0,
                    0.0,
                );
                let b = Point3::new(
                    monstertruck_core::scalar::exact_usize_to_f64(index)
                        .expect("fixture integer is exactly representable")
                        + 1.0,
                    0.0,
                    0.0,
                );
                assert!(piece.front().point().near(&a));
                assert!(piece.back().point().near(&b));
                assert!(
                    piece.is_geometric_consistent(),
                    "noding must not stretch curves away from canonical vertices"
                );
            }
        }
    }

    #[test]
    fn weld_multi_split_reuses_only_parameters_valid_on_remaining_curve() {
        let p0 = Point3::new(0.0, 0.0, 0.0);
        let p1 = Point3::new(1.0, 0.0, 0.0);
        let p2 = Point3::new(2.0, 0.0, 0.0);
        let p3 = Point3::new(3.0, 0.0, 0.0);
        for curve in [
            alt_line(p0, p3),
            Alternative::FirstType(Curve::from(BsplineCurve::new_unchecked(
                KnotVector::bezier_knot(1),
                vec![p0, p3],
            ))),
        ] {
            let first = Vertex::new(p0);
            let last = Vertex::new(p3);
            let edge = Edge::new_unchecked(&first, &last, curve);
            let mut context: WeldContext<Curve, Surface> = WeldContext::new(
                &[],
                BooleanTolerance::new(DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length),
            )
            .expect("empty regions admit a weld context");
            context.additional_nodes = vec![p1, p2];
            let fragments = context
                .rebuild_edge(&edge)
                .expect("two distinct exact interior nodes must both split the analytic edge");
            assert_eq!(fragments.len(), 3);
            assert_eq!(fragments[0].front().point(), p0);
            assert_eq!(fragments[0].back().point(), p1);
            assert_eq!(fragments[1].front().point(), p1);
            assert_eq!(fragments[1].back().point(), p2);
            assert_eq!(fragments[2].front().point(), p2);
            assert_eq!(fragments[2].back().point(), p3);
            for edge in fragments {
                assert!(edge.oriented_curve().front().near(&edge.front().point()));
                assert!(edge.oriented_curve().back().near(&edge.back().point()));
            }
        }
    }

    #[test]
    fn weld_partitions_coincident_edges_at_shared_vertices() {
        let p0 = Point3::new(0.0, 0.0, 0.0);
        let p1 = Point3::new(1.0, 0.0, 0.0);
        let p2 = Point3::new(2.0, 0.0, 0.0);
        let p3 = Point3::new(0.0, 1.0, 0.0);
        let v0 = Vertex::new(p0);
        let v1 = Vertex::new(p1);
        let v2 = Vertex::new(p2);
        let v3 = Vertex::new(p3);

        let whole: Wire<Point3, AltCurve<Curve, Surface>> = vec![
            Edge::new_unchecked(&v0, &v2, alt_line(p0, p2)),
            Edge::new_unchecked(&v2, &v3, alt_line(p2, p3)),
            Edge::new_unchecked(&v3, &v0, alt_line(p3, p0)),
        ]
        .into();
        let partitioned: Wire<Point3, AltCurve<Curve, Surface>> = vec![
            Edge::new_unchecked(&v0, &v1, alt_line(p0, p1)),
            Edge::new_unchecked(&v1, &v2, alt_line(p1, p2)),
            Edge::new_unchecked(&v2, &v3, alt_line(p2, p3)),
            Edge::new_unchecked(&v3, &v0, alt_line(p3, p0)),
        ]
        .into();
        let surface = Surface::Plane(Plane::new(
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ));
        let shell: AltCurveShell<Curve, Surface> = Shell::from(vec![
            Face::new_unchecked(vec![whole], surface.clone()),
            Face::new_unchecked(vec![partitioned], surface),
        ]);

        let welded = weld_coincident_topology(&shell);
        let whole = &welded[0].absolute_boundaries()[0];
        let partitioned = &welded[1].absolute_boundaries()[0];

        assert!(
            whole.vertex_iter().any(|vertex| vertex.point().near(&p1))
                && partitioned
                    .vertex_iter()
                    .any(|vertex| vertex.point().near(&p1)),
            "the shared geometric vertex must partition both coincident boundaries",
        );
        assert!(whole.iter().all(|edge| {
            partitioned
                .iter()
                .any(|candidate| candidate.id() == edge.id())
        }));
        assert!(
            partitioned
                .iter()
                .all(|edge| { whole.iter().any(|candidate| candidate.id() == edge.id()) })
        );
    }
}
