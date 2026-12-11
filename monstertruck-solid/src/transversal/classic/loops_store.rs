//! Intersection-loop store for the classic Boolean backend.
//!
//! This began as the published 0.3.2 loop store, but now also owns exact-boundary
//! endpoint resolution, coplanar interface matching, and partition stitching.
//! Geometric equality checks here are deliberately separated from broad-phase
//! signatures: sampled or summary evidence may select candidates, never prove
//! trimmed-region identity by itself.

#![expect(
    clippy::many_single_char_names,
    reason = "loop-intersection formulas follow compact geometric notation"
)]

use super::{
    curve_equivalence::{
        CurveCoincidence, trimmed_nearest_parameter, validate_endpoint_aligned_coincidence,
        validate_sampled_coincidence, validate_sampled_containment,
    },
    intersection_curve,
    tolerance::BooleanTolerance,
};
use crate::ShapeOpsError;
use std::result::Result;
mod planar;
mod ruled;
pub(super) use ruled::{
    certified_circular_cylinder, common_circular_extrusion_cylinder, common_ruled_extrusion_strip,
};

use monstertruck_core::{
    cgmath64::{EuclideanSpace, InnerSpace, MetricSpace, Point2, Point3, Vector2, Vector3},
    tolerance::DEFAULT_NUMERICAL_TOLERANCES,
};
use monstertruck_geometry::prelude::*;
use monstertruck_meshing::prelude::*;
use monstertruck_topology::{Edge, EdgeId, Face, Shell, Vertex, VertexId, Wire, wire};
use monstertruck_traits::SnapCurveEndpoints;
use planar::{
    FullPlanarInterfaceMatch, imprint_edges_on_faces, planar_polygons_same_trimmed_face,
    shells_full_planar_interface_pair, shells_have_partial_planar_overlap,
    shells_have_positive_aabb_overlap,
};
pub(in crate::transversal::classic) use planar::{
    PlanarMesh, direct_planar_face_match, single_face_matches_planar_partition,
};
use rayon::prelude::*;
use rustc_hash::{FxHashMap as HashMap, FxHashSet as HashSet};

type PolylineCurve = monstertruck_meshing::prelude::PolylineCurve<Point3>;
type PathGraph<C> = (Vec<Edge<Point3, C>>, HashMap<VertexId<Point3>, Vec<usize>>);
type BranchBoundaryVertices = (
    Vertex<Point3>,
    Vertex<Point3>,
    Vertex<Point3>,
    Vertex<Point3>,
);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ShapesOpStatus {
    Unknown,
    And,
    Or,
}

impl ShapesOpStatus {
    const fn not(self) -> Self {
        match self {
            Self::Unknown => Self::Unknown,
            Self::And => Self::Or,
            Self::Or => Self::And,
        }
    }
}

#[derive(Clone, Debug)]
pub(super) struct BoundaryWire<P, C> {
    wire: Wire<P, C>,
    status: ShapesOpStatus,
}

impl<P, C> BoundaryWire<P, C> {
    pub(super) const fn new(wire: Wire<P, C>, status: ShapesOpStatus) -> Self {
        Self { wire, status }
    }
    pub(super) const fn status(&self) -> ShapesOpStatus { self.status }
    pub(super) fn inverse(&self) -> Self {
        Self {
            wire: self.wire.inverse(),
            status: self.status.not(),
        }
    }
}

impl<P, C> std::ops::Deref for BoundaryWire<P, C> {
    type Target = Wire<P, C>;
    fn deref(&self) -> &Self::Target { &self.wire }
}

impl<P, C> std::ops::DerefMut for BoundaryWire<P, C> {
    fn deref_mut(&mut self) -> &mut Self::Target { &mut self.wire }
}

#[derive(Clone, Debug)]
pub(super) struct Loops<P, C>(Vec<BoundaryWire<P, C>>);
#[derive(Clone, Debug)]
pub(super) struct LoopsStore<P, C>(Vec<Loops<P, C>>);

impl<P, C> std::ops::Deref for Loops<P, C> {
    type Target = Vec<BoundaryWire<P, C>>;
    fn deref(&self) -> &Self::Target { &self.0 }
}

impl<P, C> std::ops::DerefMut for Loops<P, C> {
    fn deref_mut(&mut self) -> &mut Self::Target { &mut self.0 }
}

impl<P, C> std::ops::Deref for LoopsStore<P, C> {
    type Target = Vec<Loops<P, C>>;
    fn deref(&self) -> &Self::Target { &self.0 }
}

impl<P, C> std::ops::DerefMut for LoopsStore<P, C> {
    fn deref_mut(&mut self) -> &mut Self::Target { &mut self.0 }
}

impl<P, C> FromIterator<BoundaryWire<P, C>> for Loops<P, C> {
    fn from_iter<I: IntoIterator<Item = BoundaryWire<P, C>>>(iter: I) -> Self {
        Self(Vec::from_iter(iter))
    }
}

impl<'a, P, C, S> From<&'a Face<P, C, S>> for Loops<P, C> {
    fn from(face: &'a Face<P, C, S>) -> Self {
        face.absolute_boundaries()
            .iter()
            .map(|wire| BoundaryWire::new(wire.clone(), ShapesOpStatus::Unknown))
            .collect()
    }
}

impl<'a, P: 'a, C: 'a, S: 'a> FromIterator<&'a Face<P, C, S>> for LoopsStore<P, C> {
    fn from_iter<I: IntoIterator<Item = &'a Face<P, C, S>>>(iter: I) -> Self {
        Self(iter.into_iter().map(Loops::from).collect())
    }
}

impl<'a, P, C> IntoIterator for &'a LoopsStore<P, C> {
    type Item = <&'a Vec<Loops<P, C>> as IntoIterator>::Item;
    type IntoIter = <&'a Vec<Loops<P, C>> as IntoIterator>::IntoIter;
    fn into_iter(self) -> Self::IntoIter { self.0.iter() }
}

#[derive(Clone, Debug, Copy, PartialEq)]
enum ParameterKind {
    Front,
    Back,
    Inner(f64),
}

impl ParameterKind {
    /// Classify an evaluated point against the actual trimmed curve endpoints.
    ///
    /// Parameter values have arbitrary units and scale: being near an endpoint
    /// parameter does not mean being near the endpoint in model coordinates.
    /// An interior root within the operation's spatial length tolerance of
    /// exactly one endpoint belongs to that endpoint. A root close to both
    /// endpoints is ambiguous, never an arbitrary Front/Back preference.
    fn try_new<C>(t: f64, curve: &C, tolerances: BooleanTolerance) -> Option<Self>
    where
        C: BoundedCurve,
        C::Point: MetricSpace<Metric = f64> + Clone, {
        let (t0, t1) = curve.range_tuple();
        if !t.is_finite() || !t0.is_finite() || !t1.is_finite() || t0 >= t1 {
            return None;
        }
        // An inverse solver can return a parameter just outside an endpoint.
        // Allow an endpoint ONLY if the extrapolated *model-space point* is
        // within the requested numerical length of that endpoint. A parameter
        // epsilon would be meaningless on curves with arbitrary domains.
        let point = curve.evaluate(t);
        let front_distance = point.clone().distance(curve.evaluate(t0));
        let back_distance = point.distance(curve.evaluate(t1));
        if !front_distance.is_finite() || !back_distance.is_finite() {
            return None;
        }
        let at_front = front_distance <= tolerances.length;
        let at_back = back_distance <= tolerances.length;
        if t < t0 {
            return (at_front && !at_back).then_some(Self::Front);
        }
        if t > t1 {
            return (at_back && !at_front).then_some(Self::Back);
        }
        if t.partial_cmp(&t0).is_some_and(std::cmp::Ordering::is_eq) {
            return Some(Self::Front);
        }
        if t.partial_cmp(&t1).is_some_and(std::cmp::Ordering::is_eq) {
            return Some(Self::Back);
        }
        match (at_front, at_back) {
            (true, false) => Some(Self::Front),
            (false, true) => Some(Self::Back),
            (false, false) => Some(Self::Inner(t)),
            (true, true) => None,
        }
    }
}

impl<P: Copy, C: Clone> Loops<P, C> {
    /// An exact trim hit must satisfy the caller's *spatial* budget even when
    /// the individual inverse solver uses a looser global search epsilon.
    fn search_parameter(
        &self,
        point: P,
        tolerances: BooleanTolerance,
    ) -> Option<(usize, usize, ParameterKind)>
    where
        P: MetricSpace<Metric = f64>,
        C: BoundedCurve<Point = P> + SearchParameter<CurveParameter, Point = P>,
    {
        self.iter()
            .enumerate()
            .flat_map(|(i, wire)| wire.iter().enumerate().map(move |(j, edge)| (i, j, edge)))
            .find_map(|(i, j, edge)| {
                let curve = edge.curve();
                let t = curve.search_parameter(point, None, 1)?;
                if curve.evaluate(t).distance(point) > tolerances.length {
                    return None;
                }
                Some((i, j, ParameterKind::try_new(t, &curve, tolerances)?))
            })
    }

    fn change_vertex(
        &mut self,
        old_vertex: &Vertex<P>,
        new_vertex: &Vertex<P>,
        emap: &mut HashMap<EdgeId<C>, Edge<P, C>>,
    ) {
        self.iter_mut().for_each(|wire| {
            wire.retain_mut(|edge| {
                let edge_id = edge.id();
                let absolute_front = edge.absolute_front();
                let absolute_back = edge.absolute_back();
                let replaces_front = absolute_front == old_vertex;
                let replaces_back = absolute_back == old_vertex;
                if !replaces_front && !replaces_back {
                    return true;
                }

                // Vertex coalescing can make an already-split boundary segment
                // degenerate. This occurs when coplanar imprinting discovers
                // that two independently introduced topology vertices are the
                // same exact boundary point. The correct merged topology omits
                // that zero-length edge; constructing a self-edge would be both
                // invalid and, through `Edge::new`, a panic.
                if (replaces_front && absolute_back == new_vertex)
                    || (replaces_back && absolute_front == new_vertex)
                {
                    if edge.count() == 1 {
                        emap.remove(&edge_id);
                    }
                    return false;
                }

                let mut new_edge = emap
                    .entry(edge_id)
                    .or_insert_with(|| {
                        if replaces_front {
                            Edge::new_unchecked(new_vertex, absolute_back, edge.curve())
                        } else {
                            Edge::new_unchecked(absolute_front, new_vertex, edge.curve())
                        }
                    })
                    .clone();
                if !edge.orientation() {
                    new_edge.invert();
                }
                // Remove the edge from the HashMap when it is no longer there because Id reassignment will occur.
                if edge.count() == 1 {
                    emap.remove(&edge_id);
                }
                *edge = new_edge;
                true
            });
        });
    }

    fn swap_edge_into_wire(&mut self, edge_id: EdgeId<C>, new_wire: &Wire<P, C>) {
        self.iter_mut().for_each(|wire| {
            let mut iter = wire.iter().enumerate();
            if let Some((idx, edge)) = iter.find(|(_, edge)| edge.id() == edge_id) {
                if edge.orientation() {
                    wire.swap_edge_into_wire(idx, new_wire.clone());
                } else {
                    wire.swap_edge_into_wire(idx, new_wire.inverse());
                }
            }
        });
    }

    fn add_independent_loop(&mut self, r#loop: BoundaryWire<P, C>) {
        self.push(r#loop.inverse());
        self.push(r#loop);
    }

    fn reuse_coincident_edge(&mut self, edge0: &Edge<P, C>, tolerances: BooleanTolerance) -> bool
    where
        P: Tolerance + MetricSpace<Metric = f64>,
        C: ParametricCurve<Point = P>
            + BoundedCurve<Point = P>
            + SearchNearestParameter<CurveParameter, Point = P>
            + Invertible, {
        let curves_sampled_match = |edge: &Edge<P, C>| {
            validate_sampled_coincidence::<P, _>(
                &edge.oriented_curve(),
                &edge0.oriented_curve(),
                tolerances,
            ) == CurveCoincidence::SampledValidation
        };
        let coincident = self.iter().flat_map(|wire| wire.iter()).find_map(|edge| {
            let same_direction = edge.front().point().distance(edge0.front().point())
                <= tolerances.length
                && edge.back().point().distance(edge0.back().point()) <= tolerances.length;
            let opposite_direction = edge.front().point().distance(edge0.back().point())
                <= tolerances.length
                && edge.back().point().distance(edge0.front().point()) <= tolerances.length;
            (same_direction || opposite_direction)
                .then(|| curves_sampled_match(edge))
                .filter(|matched| *matched)
                .map(|_| (edge.front().clone(), edge.back().clone(), same_direction))
        });
        let Some((old_front, old_back, same_direction)) = coincident else {
            return false;
        };
        let (new_front, new_back) = if same_direction {
            (edge0.front().clone(), edge0.back().clone())
        } else {
            (edge0.back().clone(), edge0.front().clone())
        };
        let mut emap = HashMap::default();
        if old_front.id() != new_front.id() {
            self.change_vertex(&old_front, &new_front, &mut emap);
        }
        if old_back.id() != new_back.id() {
            self.change_vertex(&old_back, &new_back, &mut emap);
        }
        // Matching endpoints identify candidates, not an entire curve.
        // Another real divider can share those vertices (a lens). Only
        // replace each individually validated path, including inverse uses.
        let mut matched = HashMap::default();
        self.iter_mut().for_each(|wire| {
            wire.iter_mut().for_each(|edge| {
                let same_direction = edge.front().point().distance(edge0.front().point())
                    <= tolerances.length
                    && edge.back().point().distance(edge0.back().point()) <= tolerances.length;
                let opposite_direction = edge.front().point().distance(edge0.back().point())
                    <= tolerances.length
                    && edge.back().point().distance(edge0.front().point()) <= tolerances.length;
                if !(same_direction || opposite_direction)
                    || !*matched
                        .entry(edge.id())
                        .or_insert_with(|| curves_sampled_match(edge))
                {
                    return;
                }
                *edge = if same_direction {
                    edge0.clone()
                } else {
                    edge0.inverse()
                };
            });
        });
        true
    }

    fn add_edge(
        &mut self,
        edge0: Edge<P, C>,
        status: ShapesOpStatus,
        reuse_coincident: bool,
        tolerances: BooleanTolerance,
    ) -> [Option<(usize, usize)>; 2]
    where
        P: Tolerance + MetricSpace<Metric = f64>,
        C: ParametricCurve<Point = P>
            + BoundedCurve<Point = P>
            + SearchNearestParameter<CurveParameter, Point = P>
            + Invertible,
    {
        if reuse_coincident && self.reuse_coincident_edge(&edge0, tolerances) {
            return [None, None];
        }

        let matching_occurrences = |vertex: &Vertex<P>| {
            self.iter()
                .enumerate()
                .flat_map(|(wire_index, wire)| {
                    wire.iter()
                        .enumerate()
                        .filter_map(move |(edge_index, edge)| {
                            (edge.front() == vertex).then_some((wire_index, edge_index))
                        })
                })
                .collect::<Vec<_>>()
        };
        let a_occurrences = matching_occurrences(edge0.back());
        let b_occurrences = matching_occurrences(edge0.front());

        // A divider endpoint can legitimately occur in several sibling wires after
        // an earlier divider has split a face. Choosing the first occurrence of
        // each endpoint independently can therefore select two different siblings
        // even when both endpoints coexist on one sibling, incorrectly merging the
        // sibling regions into one non-simple walk. Prefer the first deterministic
        // same-wire pairing; preserve the historical cross-wire behavior only when
        // no such pairing exists.
        let same_wire_pair = a_occurrences.iter().find_map(|&a| {
            b_occurrences
                .iter()
                .find(|&&(wire_index, _)| wire_index == a.0)
                .copied()
                .map(|b| (a, b))
        });
        let (a, b) = match same_wire_pair {
            Some((a, b)) => (Some(a), Some(b)),
            None => (
                a_occurrences.first().copied(),
                b_occurrences.first().copied(),
            ),
        };
        if let Some((wire_index0, edge_index0)) = a {
            self[wire_index0].rotate_left(edge_index0);
            self[wire_index0].push_front(edge0.clone());
            self[wire_index0].push_back(edge0.inverse());
        }
        match (a, b) {
            (Some((wire_index0, edge_index0)), Some((wire_index1, edge_index1))) => {
                if wire_index0 == wire_index1 {
                    let len = self[wire_index0].len() - 2;
                    let edge_index1 = (len + edge_index1 - edge_index0) % len + 1;
                    let new_wire = self[wire_index0].split_off(edge_index1);
                    self[wire_index0].status = status;
                    self.push(BoundaryWire::new(new_wire, status.not()));
                } else {
                    let mut new_wire0 = self[wire_index1].clone();
                    let mut new_wire1 = new_wire0.split_off(edge_index1);
                    new_wire0.append(&mut self[wire_index0]);
                    new_wire0.append(&mut new_wire1);
                    self[wire_index0] = new_wire0;
                    self.swap_remove(wire_index1);
                }
            }
            (None, Some((wire_index1, edge_index1))) => {
                self[wire_index1].rotate_left(edge_index1);
                self[wire_index1].push_front(edge0.inverse());
                self[wire_index1].push_back(edge0);
            }
            (None, None) => self.push(BoundaryWire::new(
                vec![edge0.inverse(), edge0].into(),
                ShapesOpStatus::Unknown,
            )),
            _ => {}
        }
        [a, b]
    }
}

fn partition_path_graph<C: Clone>(loops: &Loops<Point3, C>) -> PathGraph<C> {
    let mut edge_index_by_id = HashMap::default();
    let mut unique_edges = Vec::new();
    let mut adjacency = HashMap::<VertexId<Point3>, Vec<usize>>::default();
    for edge in loops.iter().flat_map(|wire| wire.iter()) {
        let edge_id = edge.id();
        if edge_index_by_id.contains_key(&edge_id) {
            continue;
        }
        let edge = edge.absolute_clone();
        let index = unique_edges.len();
        let front = edge.absolute_front().id();
        let back = edge.absolute_back().id();
        edge_index_by_id.insert(edge_id, index);
        unique_edges.push(edge);
        adjacency.entry(front).or_default().push(index);
        adjacency.entry(back).or_default().push(index);
    }
    (unique_edges, adjacency)
}

fn same_boundary_candidate<C>(
    existing: &Edge<Point3, C>,
    existing_endpoint: Option<VertexId<Point3>>,
    edge: &Edge<Point3, C>,
    endpoint: Option<VertexId<Point3>>,
    tolerances: BooleanTolerance,
) -> bool
where
    C: Clone
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>,
{
    if existing.id() == edge.id() || existing_endpoint.is_some() && existing_endpoint == endpoint {
        return true;
    }
    let same_endpoints = (existing
        .absolute_front()
        .point()
        .distance(edge.absolute_front().point())
        <= tolerances.length
        && existing
            .absolute_back()
            .point()
            .distance(edge.absolute_back().point())
            <= tolerances.length)
        || (existing
            .absolute_front()
            .point()
            .distance(edge.absolute_back().point())
            <= tolerances.length
            && existing
                .absolute_back()
                .point()
                .distance(edge.absolute_front().point())
                <= tolerances.length);
    same_endpoints
        && (validate_sampled_coincidence::<Point3, _>(&existing.curve(), &edge.curve(), tolerances)
            == CurveCoincidence::SampledValidation
            || validate_endpoint_aligned_coincidence::<Point3, _>(
                &existing.curve(),
                &edge.curve(),
                tolerances,
            ) == CurveCoincidence::SampledValidation)
}

impl<C> Loops<Point3, C> {
    /// Canonicalize an edge already present in this face's trim arrangement.
    ///
    /// Independent STEP carriers may represent the same physical edge with
    /// slightly different parameterizations and sub-kernel geometric noise.
    /// The imprint stage is explicitly allowed the caller's Boolean length
    /// tolerance, unlike the kernel-global exact incidence methods. Require
    /// matching oriented endpoints AND agreement of the whole sampled path;
    /// otherwise a genuine thin lens sharing its endpoints must not collapse.
    fn reuse_imprinted_coincident_edge(
        &mut self,
        incoming: &Edge<Point3, C>,
        length_tol: f64,
    ) -> bool
    where
        C: ParametricCurve<Point = Point3>
            + BoundedCurve<Point = Point3>
            + ParameterDivision1D<Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Invertible
            + Clone,
    {
        // Reject an invalid tolerance; silently clamping it would change
        // which distinct trimmed edges can be welded into one identity.
        if !length_tol.is_finite() || length_tol <= 0.0 {
            return false;
        }
        let same_endpoints = |edge: &Edge<Point3, C>| {
            if edge.front().point().distance(incoming.front().point()) <= length_tol
                && edge.back().point().distance(incoming.back().point()) <= length_tol
            {
                Some(true)
            } else if edge.front().point().distance(incoming.back().point()) <= length_tol
                && edge.back().point().distance(incoming.front().point()) <= length_tol
            {
                Some(false)
            } else {
                None
            }
        };
        let same_path = |edge: &Edge<Point3, C>, _same_direction: bool| {
            // Trimmed curves can have unrelated parameterizations (especially
            // after STEP import and independent SSI reconstruction). Equality
            // at a normalized parameter fraction is NOT geometric equality.
            // Require both directed paths to project back onto the other
            // exact curve within the caller's actual length tolerance.
            let a = edge.curve();
            let b = incoming.curve();
            let samples_on = |curve: &C, other: &C| {
                let (t0, t1) = curve.range_tuple();
                // The adaptive division has *already evaluated* every
                // returned point on the exact curve. Do not throw those
                // results away and redo millions of expensive 4D SSI solves
                // merely to re-check their exact same parameter.
                let (parameters, points) = curve.parameter_division((t0, t1), length_tol);
                if parameters.len() != points.len() {
                    return false;
                }
                let mut previous = None;
                let mut verify = |point: Point3| {
                    let nearest = |hint| {
                        trimmed_nearest_parameter(
                            other,
                            point,
                            hint,
                            BooleanTolerance::new(length_tol),
                        )
                    };
                    let parameter = nearest(previous).or_else(|| nearest(None));
                    parameter.inspect(|&found| previous = Some(found)).is_some()
                };
                let dense = parameters
                    .into_iter()
                    .zip(points)
                    .map(|(parameter, point)| {
                        let fraction = (parameter - t0) / (t1 - t0);
                        // Original validation normalized and reconstructed every
                        // parameter. Reuse the stored exact evaluation when those
                        // floating-point operations return exactly the same bits.
                        // Otherwise retain the original re-evaluation to preserve
                        // all existing strict acceptance behavior, even at seams.
                        let mapped = (t1 - t0).mul_add(fraction, t0);
                        (
                            fraction,
                            if mapped.to_bits() == parameter.to_bits() {
                                point
                            } else {
                                curve.evaluate(mapped)
                            },
                        )
                    });
                let coarse = (0..=16).map(|i| {
                    let fraction = f64::from(i) / 16.0;
                    (fraction, curve.evaluate((t1 - t0).mul_add(fraction, t0)))
                });
                dense.chain(coarse).all(|(fraction, point)| {
                    fraction.is_finite() && (0.0..=1.0).contains(&fraction) && verify(point)
                })
            };
            samples_on(&a, &b) && samples_on(&b, &a)
        };
        let matching = self.iter().flat_map(|wire| wire.iter()).find_map(|edge| {
            let direction = same_endpoints(edge)?;
            same_path(edge, direction)
                .then(|| (edge.front().clone(), edge.back().clone(), direction))
        });
        let Some((old_front, old_back, direction)) = matching else {
            return false;
        };
        let (new_front, new_back) = if direction {
            (incoming.front().clone(), incoming.back().clone())
        } else {
            (incoming.back().clone(), incoming.front().clone())
        };
        let mut map = HashMap::default();
        if old_front.id() != new_front.id() {
            self.change_vertex(&old_front, &new_front, &mut map);
        }
        if old_back.id() != new_back.id() {
            self.change_vertex(&old_back, &new_back, &mut map);
        }

        // Only canonicalize edges individually proven to coincide. Another
        // contour can share both vertices without describing the same trim.
        self.iter_mut().for_each(|wire| {
            wire.iter_mut().for_each(|edge| {
                if let Some(direction) = same_endpoints(edge)
                    && same_path(edge, direction)
                {
                    *edge = if direction {
                        incoming.clone()
                    } else {
                        incoming.inverse()
                    };
                }
            });
        });
        true
    }

    fn has_partitioned_coincident_path(
        &self,
        edge0: &Edge<Point3, C>,
        tolerances: BooleanTolerance,
    ) -> bool
    where
        C: Clone
            + ParametricCurve<Point = Point3>
            + BoundedCurve<Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>,
    {
        let reference = edge0.curve();
        let start = edge0.front().id();
        let goal = edge0.back().id();

        let (unique_edges, adjacency) = partition_path_graph(self);

        if !adjacency.contains_key(&start) || !adjacency.contains_key(&goal) {
            return false;
        }

        // Geometric coincidence is expensive for intersection curves. Explore the
        // topological graph first and prove only edges reachable from the incoming
        // edge's start. This is equivalent to filtering every edge up front, while
        // avoiding inverse-mapping unrelated wires and branches.
        let mut coincident = vec![None; unique_edges.len()];
        let mut frontier = vec![start];
        let mut seen = HashSet::default();
        seen.insert(start);
        while let Some(current) = frontier.pop() {
            let Some(incident) = adjacency.get(&current) else {
                continue;
            };
            for &index in incident {
                let edge = &unique_edges[index];
                let front = edge.absolute_front().id();
                let back = edge.absolute_back().id();
                // Leave the single-edge case to `add_edge`, which also
                // canonicalizes the shared EdgeId across the two operands.
                if (front == start && back == goal) || (front == goal && back == start) {
                    continue;
                }
                let next = if front == current {
                    back
                } else if back == current {
                    front
                } else {
                    continue;
                };
                if next != goal && seen.contains(&next) {
                    continue;
                }

                let is_coincident = *coincident[index].get_or_insert_with(|| {
                    let curve = edge.curve();
                    let (t0, t1) = curve.range_tuple();
                    let forward = front == current;
                    let parameters = if forward {
                        [
                            (t1 - t0).mul_add(0.25, t0),
                            f64::midpoint(t0, t1),
                            (t1 - t0).mul_add(0.75, t0),
                        ]
                    } else {
                        [
                            (t1 - t0).mul_add(0.75, t0),
                            f64::midpoint(t0, t1),
                            (t1 - t0).mul_add(0.25, t0),
                        ]
                    };
                    let other_endpoint = if forward {
                        edge.absolute_back().point()
                    } else {
                        edge.absolute_front().point()
                    };
                    let points = parameters
                        .into_iter()
                        .map(|parameter| curve.evaluate(parameter))
                        .chain(std::iter::once(other_endpoint));
                    let mut hint = None;
                    points.into_iter().all(|point| {
                        let validated_parameter = |search_hint| {
                            let parameter =
                                reference.search_nearest_parameter(point, search_hint, 100)?;
                            ParameterKind::try_new(parameter, &reference, tolerances)?;
                            (reference.evaluate(parameter).distance(point) <= tolerances.length)
                                .then_some(parameter)
                        };
                        let parameter = validated_parameter(hint)
                            .or_else(|| hint.and_then(|_| validated_parameter(None)));
                        let Some(parameter) = parameter else {
                            return false;
                        };
                        hint = Some(parameter);
                        true
                    })
                });
                if !is_coincident {
                    continue;
                }
                if next == goal {
                    return true;
                }
                if seen.insert(next) {
                    frontier.push(next);
                }
            }
        }
        false
    }
}

impl<P: Copy + Tolerance, C: Clone> LoopsStore<P, C> {
    fn change_vertex(
        &mut self,
        old_vertex: &Vertex<P>,
        new_vertex: &Vertex<P>,
        emap: &mut HashMap<EdgeId<C>, Edge<P, C>>,
    ) {
        self.iter_mut()
            .for_each(|loops| loops.change_vertex(old_vertex, new_vertex, emap));
    }

    fn swap_edge_into_wire(&mut self, edge_id: EdgeId<C>, new_wire: &Wire<P, C>) {
        self.iter_mut()
            .for_each(|loops| loops.swap_edge_into_wire(edge_id, new_wire));
    }
}

/// Prove that a candidate canonical boundary point lies on the other exact
/// Boolean carrier, not merely within the coarse tessellation search radius.
///
/// Inverse search may find an approximate UV for an off-surface point. Only its
/// forward-evaluated spatial residual is evidence of incidence.
fn on_other_carrier<S>(
    point: Point3,
    other_surface: &S,
    tolerances: BooleanTolerance,
    hint: Option<(f64, f64)>,
) -> bool
where
    S: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let verifies = |(u, v)| {
        other_surface.evaluate(u, v).distance(point) <= tolerances.surface_support_residual()
    };
    hint.is_some_and(verifies)
        || other_surface
            .search_nearest_parameter(point, hint, 25)
            .is_some_and(verifies)
        || (hint.is_some()
            && other_surface
                .search_nearest_parameter(point, None, 25)
                .is_some_and(verifies))
}

/// Verify that two independently represented exact trims lie on one
/// imprintable locus, not merely at two coincident mesh endpoints.
fn certified_same_imprint_locus<C>(
    reference: &Edge<Point3, C>,
    candidate: &Edge<Point3, C>,
    tolerances: BooleanTolerance,
) -> bool
where
    C: ParametricCurve<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Clone,
{
    let same_endpoints = (reference
        .absolute_front()
        .point()
        .distance(candidate.absolute_front().point())
        <= tolerances.length
        && reference
            .absolute_back()
            .point()
            .distance(candidate.absolute_back().point())
            <= tolerances.length)
        || (reference
            .absolute_front()
            .point()
            .distance(candidate.absolute_back().point())
            <= tolerances.length
            && reference
                .absolute_back()
                .point()
                .distance(candidate.absolute_front().point())
                <= tolerances.length);
    let reference_curve = reference.curve();
    let edge_curve = candidate.curve();
    validate_sampled_coincidence::<Point3, _>(&reference_curve, &edge_curve, tolerances)
        == CurveCoincidence::SampledValidation
        || validate_sampled_containment::<Point3, _>(&reference_curve, &edge_curve, tolerances)
            == CurveCoincidence::SampledValidation
        || validate_sampled_containment::<Point3, _>(&edge_curve, &reference_curve, tolerances)
            == CurveCoincidence::SampledValidation
        || (same_endpoints
            && validate_endpoint_aligned_coincidence::<Point3, _>(
                &reference_curve,
                &edge_curve,
                tolerances,
            ) == CurveCoincidence::SampledValidation)
}

/// Conservative broad-phase rejection of a boundary inverse candidate.
/// An accepted inverse can extrapolate slightly beyond its bounded parameter
/// domain only when the extrapolated point is within the numerical length of
/// an actual endpoint. Include that allowance as well as the query radius.
fn boundary_bounds_may_hit(
    bounds: Option<BoundingBox<Point3>>,
    point: Point3,
    radius: f64,
    tolerances: BooleanTolerance,
) -> bool {
    let Some(bounds) = bounds else { return true };
    if bounds.is_empty() || !radius.is_finite() || radius < 0.0 {
        return true;
    }
    let pad = radius + tolerances.length;
    let (lo, hi) = (bounds.min(), bounds.max());
    (0..3).all(|axis| {
        // The hull is an exclusion certificate, not an equality test.
        // Leave arithmetic roundoff in the candidate set, even for caller
        // tolerances below the resolution of these world coordinates.
        let roundoff = 64.0 * f64::EPSILON * lo[axis].abs().max(hi[axis].abs());
        let pad = pad + roundoff;
        !lo[axis].is_finite()
            || !hi[axis].is_finite()
            || !point[axis].is_finite()
            || (point[axis] >= (lo[axis] - pad).next_down()
                && point[axis] <= (hi[axis] + pad).next_up())
    })
}

impl<C> LoopsStore<Point3, C> {
    fn search_boundary_parameter(
        &self,
        loops_index: usize,
        point: Point3,
        nearest_tolerance: f64,
        tolerances: BooleanTolerance,
    ) -> Option<(usize, usize, ParameterKind, Option<Point3>)>
    where
        C: Clone
            + BoundedCurve<Point = Point3>
            + SearchParameter<CurveParameter, Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Send
            + Sync,
    {
        let loops = &self[loops_index];
        let mut candidate = None;
        let mut candidate_edge: Option<Edge<Point3, C>> = None;
        let mut candidate_endpoint: Option<VertexId<Point3>> = None;

        let mut accept_candidate = |wire_index: usize,
                                    edge_index: usize,
                                    edge: &Edge<Point3, C>,
                                    kind: ParameterKind,
                                    projected: Option<Point3>| {
            let endpoint = match kind {
                ParameterKind::Front => Some(edge.absolute_front().id()),
                ParameterKind::Back => Some(edge.absolute_back().id()),
                ParameterKind::Inner(_) => None,
            };
            if let Some(existing) = candidate_edge.as_ref() {
                return same_boundary_candidate(
                    existing,
                    candidate_endpoint,
                    edge,
                    endpoint,
                    tolerances,
                );
            }

            let canonical_point = match kind {
                ParameterKind::Front => edge.absolute_front().point(),
                ParameterKind::Back => edge.absolute_back().point(),
                ParameterKind::Inner(_) => projected.unwrap_or(point),
            };
            candidate = Some((
                wire_index,
                edge_index,
                kind,
                projected.map(|_| canonical_point),
            ));
            candidate_edge = Some(edge.clone());
            candidate_endpoint = endpoint;
            true
        };

        // Inverse search is pure per edge. Calculate it in parallel, but consume
        // results in original wire/edge order to preserve ambiguity resolution.
        // An edge can occur several times in divided wires. Its absolute
        // curve and endpoint identities are shared, so the first occurrence
        // has exactly the same inverse-search evidence as subsequent uses.
        // Keep distinct EdgeIds (including coincident-looking geometry) in
        // the ambiguity check.
        let mut seen_edges = HashSet::default();
        let edges: Vec<_> = loops
            .iter()
            .enumerate()
            .flat_map(|(wi, wire)| {
                wire.iter()
                    .enumerate()
                    .map(move |(ei, edge)| (wi, ei, edge))
            })
            .filter(|(_, _, edge)| seen_edges.insert(edge.id()))
            .collect();
        let bounds: Vec<_> = edges
            .par_iter()
            .map(|(_, _, edge)| edge.with_curve(BoundedCurve::certified_spatial_bounds))
            .collect();
        let exact: Vec<_> = edges
            .par_iter()
            .zip(&bounds)
            .map(|((_, _, edge), &bounds)| {
                if !boundary_bounds_may_hit(bounds, point, tolerances.length, tolerances) {
                    return None;
                }
                edge.with_curve(|curve| {
                    let parameter = curve.search_parameter(point, None, 1)?;
                    (curve.evaluate(parameter).distance(point) <= tolerances.length)
                        .then(|| ParameterKind::try_new(parameter, curve, tolerances))
                        .flatten()
                })
            })
            .collect();
        let mut found_exact = false;
        for ((wire_index, edge_index, edge), kind) in edges.iter().zip(exact) {
            if let Some(kind) = kind {
                found_exact = true;
                if !accept_candidate(*wire_index, *edge_index, edge, kind, None) {
                    return None;
                }
            }
        }
        if found_exact {
            return candidate;
        }

        // SSI endpoints originate from tessellated carrier faces. Candidate
        // discovery may therefore use the caller's tessellation-error budget,
        // but the selected point is projected back onto exact boundary geometry
        // before topology is mutated. Distinct nearby loci remain ambiguous and
        // fail closed; only repeated uses/shared endpoints or sampled-validated
        // copies of the same complete edge are deduplicated.
        let nearest: Vec<_> = edges
            .par_iter()
            .zip(&bounds)
            .map(|((_, _, edge), &bounds)| {
                if !boundary_bounds_may_hit(bounds, point, nearest_tolerance, tolerances) {
                    return None;
                }
                edge.with_curve(|curve| {
                    let parameter = curve.search_nearest_parameter(point, None, 10)?;
                    let projected = curve.evaluate(parameter);
                    if projected.distance(point) > nearest_tolerance {
                        return None;
                    }
                    let kind = ParameterKind::try_new(parameter, curve, tolerances)?;
                    let canonical_point = match kind {
                        ParameterKind::Front => edge.absolute_front().point(),
                        ParameterKind::Back => edge.absolute_back().point(),
                        ParameterKind::Inner(_) => projected,
                    };
                    Some((kind, canonical_point))
                })
            })
            .collect();
        for ((wi, ei, edge), result) in edges.iter().zip(nearest) {
            if let Some((kind, canonical_point)) = result
                && !accept_candidate(*wi, *ei, edge, kind, Some(canonical_point))
            {
                return None;
            }
        }
        candidate
    }

    fn add_imprint_vertex(
        &mut self,
        loops_index: usize,
        vertex: &Vertex<Point3>,
        tolerances: BooleanTolerance,
        emap: &mut HashMap<EdgeId<C>, Edge<Point3, C>>,
    ) -> Option<()>
    where
        C: Clone
            + Cut<Point = Point3>
            + SearchParameter<CurveParameter, Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Send
            + Sync,
    {
        let point = vertex.point();
        let mut endpoint_vertices = Vec::<Vertex<Point3>>::new();
        let mut interior = Vec::<(EdgeId<C>, Edge<Point3, C>, f64)>::new();

        for wire in self[loops_index].iter() {
            for edge in wire.iter() {
                let kind = edge.with_curve(|curve| {
                    if !boundary_bounds_may_hit(
                        curve.certified_spatial_bounds(),
                        point,
                        tolerances.length,
                        tolerances,
                    ) {
                        return None;
                    }
                    let parameter = curve.search_parameter(point, None, 1)?;
                    // The inverse's kernel epsilon is not the operation's
                    // authoritative spatial tolerance.
                    (curve.evaluate(parameter).distance(point) <= tolerances.length)
                        .then(|| ParameterKind::try_new(parameter, curve, tolerances))
                        .flatten()
                });
                let Some(kind) = kind else { continue };
                match kind {
                    ParameterKind::Front => {
                        let endpoint = edge.absolute_front().clone();
                        if !endpoint_vertices
                            .iter()
                            .any(|known| known.id() == endpoint.id())
                        {
                            endpoint_vertices.push(endpoint);
                        }
                    }
                    ParameterKind::Back => {
                        let endpoint = edge.absolute_back().clone();
                        if !endpoint_vertices
                            .iter()
                            .any(|known| known.id() == endpoint.id())
                        {
                            endpoint_vertices.push(endpoint);
                        }
                    }
                    ParameterKind::Inner(parameter) => {
                        if interior.iter().any(|(edge_id, _, _)| *edge_id == edge.id()) {
                            continue;
                        }
                        if let Some((_, reference, _)) = interior.first() {
                            let same_curve =
                                certified_same_imprint_locus(reference, edge, tolerances);
                            if !same_curve {
                                return None;
                            }
                        }
                        interior.push((edge.id(), edge.absolute_clone(), parameter));
                    }
                }
            }
        }

        if endpoint_vertices.is_empty() && interior.is_empty() {
            self.add_polygon_vertex(
                loops_index,
                vertex,
                tolerances.boundary_residual(),
                tolerances,
                emap,
            )?;
            return Some(());
        }

        // A divided face can contain several topological representations of one
        // boundary locus, including a full edge beside an already-partitioned
        // sub-edge. Every proven-coincident copy must receive the split vertex or
        // the face set becomes unsynchronized. The scan above validates the
        // carrier relationship before any topology is mutated.
        for (edge_id, edge, parameter) in interior {
            let (edge0, edge1) = edge.cut_with_parameter(vertex, parameter)?;
            let new_wire: Wire<_, _> = vec![edge0, edge1].into();
            self.swap_edge_into_wire(edge_id, &new_wire);
        }

        for old_vertex in endpoint_vertices {
            if old_vertex.id() != vertex.id() {
                self.change_vertex(&old_vertex, vertex, emap);
            }
        }
        Some(())
    }

    /// Locate a polyline edge with an independent sampling-error radius.
    /// The radius selects an existing candidate, not a new exact geometric
    /// equality criterion; the attaching caller certifies exact incidence.
    fn add_polygon_vertex(
        &mut self,
        loops_index: usize,
        vertex: &Vertex<Point3>,
        discovery_radius: f64,
        tolerances: BooleanTolerance,
        emap: &mut HashMap<EdgeId<C>, Edge<Point3, C>>,
    ) -> Option<(usize, usize, ParameterKind)>
    where
        C: Clone
            + Cut<Point = Point3>
            + SearchParameter<CurveParameter, Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Send
            + Sync,
    {
        let (wire_index, edge_index, kind, projected) = self.search_boundary_parameter(
            loops_index,
            vertex.point(),
            discovery_radius,
            tolerances,
        )?;
        if let Some(projected) = projected {
            vertex.set_point(projected);
        }
        match kind {
            ParameterKind::Front => {
                let old_vertex = self[loops_index][wire_index][edge_index]
                    .absolute_front()
                    .clone();
                self.change_vertex(&old_vertex, vertex, emap);
            }
            ParameterKind::Back => {
                let old_vertex = self[loops_index][wire_index][edge_index]
                    .absolute_back()
                    .clone();
                self.change_vertex(&old_vertex, vertex, emap);
            }
            ParameterKind::Inner(parameter) => {
                let edge = self[loops_index][wire_index][edge_index].absolute_clone();
                let edge_id = edge.id();
                let (edge0, edge1) = edge.cut_with_parameter(vertex, parameter)?;
                let new_wire: Wire<_, _> = vec![edge0, edge1].into();
                self.swap_edge_into_wire(edge_id, &new_wire);
            }
        }
        Some((wire_index, edge_index, kind))
    }

    fn resolve_boundary_hint(
        &self,
        loops_index: usize,
        (wire_index, edge_index): (usize, usize),
        point: Point3,
        nearest_tolerance: f64,
        tolerances: BooleanTolerance,
    ) -> Option<(usize, usize, ParameterKind, Option<Point3>)>
    where
        C: BoundedCurve<Point = Point3>
            + SearchParameter<CurveParameter, Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>,
    {
        let edge = self.get(loops_index)?.get(wire_index)?.get(edge_index)?;
        edge.with_curve(|curve| {
            if !boundary_bounds_may_hit(
                curve.certified_spatial_bounds(),
                point,
                nearest_tolerance.max(tolerances.length),
                tolerances,
            ) {
                return None;
            }
            let classify = |parameter: f64, residual_limit: f64| {
                let projected = curve.evaluate(parameter);
                if projected.distance(point) > residual_limit {
                    return None;
                }
                let kind = ParameterKind::try_new(parameter, curve, tolerances)?;
                let canonical_point = match kind {
                    ParameterKind::Front => edge.absolute_front().point(),
                    ParameterKind::Back => edge.absolute_back().point(),
                    ParameterKind::Inner(_) => projected,
                };
                Some((wire_index, edge_index, kind, Some(canonical_point)))
            };

            curve
                .search_parameter(point, None, 1)
                .and_then(|t| classify(t, tolerances.length))
                .or_else(|| {
                    curve
                        .search_nearest_parameter(point, None, 10)
                        .and_then(|t| classify(t, nearest_tolerance))
                })
        })
    }

    /// Resolve a sampled SSI endpoint to an *existing* exact face vertex.
    ///
    /// After prior SSI splits, the polygonal wire index need no longer identify
    /// the same exact wire/edge. Search the entire face's existing vertices,
    /// selecting a unique nearest geometric locus within the tessellation
    /// seed error, and independently verify that locus on the intersecting
    /// surface before changing any topology. Distinct nearly equidistant
    /// locations are ambiguous, even if their edge inverse solvers disagree.
    fn supported_boundary_vertex<S>(
        &self,
        face_index: usize,
        point: Point3,
        nearest_tolerance: f64,
        tolerances: BooleanTolerance,
        other_surface: &S,
        surface_hint: Option<(f64, f64)>,
    ) -> Option<Vec<Vertex<Point3>>>
    where
        S: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    {
        let ambiguity_tol = tolerances.boundary_residual();
        let mut candidates: Vec<(Point3, f64, Vec<Vertex<Point3>>)> = Vec::new();
        for vertex in self
            .get(face_index)?
            .iter()
            .flat_map(|wire| wire.vertex_iter())
        {
            let location = vertex.point();
            let distance = location.distance(point);
            if distance > nearest_tolerance {
                continue;
            }
            if !on_other_carrier(location, other_surface, tolerances, surface_hint) {
                continue;
            }
            if let Some((_, _, vertices)) = candidates
                .iter_mut()
                .find(|(existing, _, _)| existing.distance(location) <= tolerances.length)
            {
                if !vertices.iter().any(|known| known.id() == vertex.id()) {
                    vertices.push(vertex);
                }
                continue;
            }
            candidates.push((location, distance, vec![vertex]));
        }
        candidates.sort_by(|lhs, rhs| lhs.1.total_cmp(&rhs.1));
        let (_, closest_distance, selected) = candidates.first()?;
        // Do not choose by index among two distinguishable but numerically
        // indistinguishable exact vertices.
        if candidates
            .get(1)
            .is_some_and(|(_, next_distance, _)| next_distance - closest_distance <= ambiguity_tol)
        {
            return None;
        }
        Some(selected.clone())
    }

    fn add_geom_vertex<S>(
        &mut self,
        loops_index: usize,
        request: BoundarySearchRequest,
        vertex: &Vertex<Point3>,
        another_surface: &S,
        tolerances: BooleanTolerance,
        emap: &mut HashMap<EdgeId<C>, Edge<Point3, C>>,
    ) -> Option<()>
    where
        C: BoundedCurve<Point = Point3>
            + Cut<Point = Point3, Vector = Vector3>
            + SearchParameter<CurveParameter, Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Send
            + Sync,
        S: ParametricSurface3D
            + SearchParameter<SurfaceParameter, Point = Point3>
            + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    {
        let BoundarySearchRequest {
            hint: boundary_hint,
            surface_hint,
            sampled_on_boundary_vertex,
            nearest_tolerance,
        } = request;
        // Polygon and exact loop stores can diverge after earlier endpoint
        // canonicalization. A polygon boundary index is therefore only a
        // candidate hint: accept it when the corresponding exact edge still
        // resolves the endpoint within the tessellation budget, otherwise fall
        // back to the global ambiguity-safe exact-boundary search.
        let hinted = boundary_hint.and_then(|hint| {
            self.resolve_boundary_hint(
                loops_index,
                hint,
                vertex.point(),
                nearest_tolerance,
                tolerances,
            )
        });
        let resolved = hinted.or_else(|| {
            self.search_boundary_parameter(
                loops_index,
                vertex.point(),
                nearest_tolerance,
                tolerances,
            )
        });
        if resolved.is_none()
            && sampled_on_boundary_vertex
            && let Some(vertices) = self.supported_boundary_vertex(
                loops_index,
                vertex.point(),
                nearest_tolerance,
                tolerances,
                another_surface,
                surface_hint,
            )
        {
            let canonical = vertices[0].point();
            vertex.set_point(canonical);
            for old in vertices {
                self.change_vertex(&old, vertex, emap);
            }
            return Some(());
        }
        let (wire_index, edge_index, kind, projected) = resolved?;
        // Nearest-curve search is only discovery. Before coalescing an
        // *existing* exact endpoint, certify its location against the
        // intersecting exact surface, independently of the mesh error budget.
        // Perform this before set_point/change_vertex mutates either store.
        let wire_edge = &self[loops_index][wire_index][edge_index];
        let endpoint = match kind {
            ParameterKind::Front => Some(wire_edge.absolute_front().point()),
            ParameterKind::Back => Some(wire_edge.absolute_back().point()),
            ParameterKind::Inner(_) => None,
        };
        if endpoint.is_some_and(|point| {
            !on_other_carrier(point, another_surface, tolerances, surface_hint)
        }) {
            return None;
        }
        if let Some(projected) = projected {
            vertex.set_point(projected);
        }
        let final_kind = if let ParameterKind::Inner(seed_parameter) = kind {
            let curve = self[loops_index][wire_index][edge_index].curve();
            // Polyline and exact curve endpoint labels may disagree: the exact
            // carrier projection resolves classification before topology edits.
            let (exact_point, parameter, _) = curve_surface_projection(
                &curve,
                Some(seed_parameter),
                another_surface,
                surface_hint,
                vertex.point(),
                tolerances,
                100,
            )?;
            let exact_kind = ParameterKind::try_new(parameter, &curve, tolerances)?;
            if let ParameterKind::Inner(parameter) = exact_kind {
                vertex.set_point(exact_point);
                let edge = self[loops_index][wire_index][edge_index].absolute_clone();
                let edge_id = edge.id();
                let (edge0, edge1) = edge.cut_with_parameter(vertex, parameter)?;
                let new_wire: Wire<_, _> = vec![edge0, edge1].into();
                self.swap_edge_into_wire(edge_id, &new_wire);
                return Some(());
            }
            exact_kind
        } else {
            kind
        };
        let old_vertex = match final_kind {
            ParameterKind::Front => self[loops_index][wire_index][edge_index]
                .absolute_front()
                .clone(),
            ParameterKind::Back => self[loops_index][wire_index][edge_index]
                .absolute_back()
                .clone(),
            ParameterKind::Inner(_) => return None,
        };
        vertex.set_point(old_vertex.point());
        self.change_vertex(&old_vertex, vertex, emap);
        Some(())
    }
}

fn curve_surface_projection<C, S>(
    curve: &C,
    curve_hint: Option<f64>,
    surface: &S,
    surface_hint: Option<(f64, f64)>,
    point: Point3,
    tolerances: BooleanTolerance,
    trials: usize,
) -> Option<(Point3, f64, Point2)>
where
    C: ParametricCurve3D
        + SearchParameter<CurveParameter, Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    if trials == 0 {
        return None;
    }
    // A selected boundary parameter is a local branch witness, not a
    // request to run the same global inverse again. Use it directly when
    // the forward evaluation is still within the mesh discovery radius.
    let radius = tolerances.mesh_seed;
    let t = curve_hint
        .filter(|&parameter| {
            parameter.is_finite() && curve.evaluate(parameter).distance(point) <= radius
        })
        .or_else(|| curve.search_parameter(point, curve_hint, 10))
        .or_else(|| curve.search_nearest_parameter(point, curve_hint, 10))?;
    let (u, v) = surface_hint
        .filter(|&(u, v)| surface.evaluate(u, v).distance(point) <= radius)
        .or_else(|| surface.search_parameter(point, surface_hint, 10))
        .or_else(|| surface.search_nearest_parameter(point, surface_hint, 10))
        .or_else(|| surface_hint.and_then(|_| surface.search_nearest_parameter(point, None, 10)))?;

    // Solve the original three chart coordinates directly. The old
    // recursive tangent/plane approximation re-inverted both geometries
    // at every step and compared the final intersection against the
    // *last* predictor instead of the original boundary seed. That could
    // walk arbitrarily far along a nearly tangent carrier.
    let [t, u, v] = super::curve_refinement::curve_surface_parameters(
        curve,
        surface,
        [t, u, v],
        point,
        radius,
        trials,
    )?;
    let curve_point = curve.evaluate(t);
    let surface_point = surface.evaluate(u, v);
    (curve_point.distance(surface_point) <= tolerances.length
        && curve_point.distance(point) <= radius
        && surface_point.distance(point) <= radius)
        .then_some((curve_point, t, Point2::new(u, v)))
}

fn unique_nearby_loop_point<C>(
    lhs: &Loops<Point3, C>,
    rhs: &Loops<Point3, C>,
    point: Point3,
    tolerances: BooleanTolerance,
) -> Option<Point3> {
    let mut candidate = None;
    let tolerance = tolerances.cross_face_stitch_residual();
    for nearby in lhs
        .iter()
        .chain(rhs.iter())
        .flat_map(|wire| wire.vertex_iter())
        .map(|vertex| vertex.point())
        .filter(|nearby| (*nearby - point).magnitude() <= tolerance)
    {
        match candidate {
            None => candidate = Some(nearby),
            Some(existing) if existing.distance(nearby) <= tolerances.length => {}
            Some(_) => return None,
        }
    }
    candidate
}

fn create_independent_loop<P, C, D>(mut poly_curve0: C) -> Wire<P, D>
where
    C: Cut<Point = P>,
    D: From<C>, {
    let (t0, t1) = poly_curve0.range_tuple();
    let t = f64::midpoint(t0, t1);
    let poly_curve1 = poly_curve0.cut(t);
    let v0 = Vertex::new(poly_curve0.front());
    let v1 = Vertex::new(poly_curve1.front());
    let edge0 = Edge::new_unchecked(&v0, &v1, poly_curve0.into());
    let edge1 = Edge::new_unchecked(&v1, &v0, poly_curve1.into());
    wire![edge0, edge1]
}

struct OperandLoopStores<C> {
    geom: LoopsStore<Point3, C>,
    poly: LoopsStore<Point3, PolylineCurve>,
}

struct BranchContext<'a, C, S> {
    operand0: &'a mut OperandLoopStores<C>,
    operand1: &'a mut OperandLoopStores<C>,
    face_indices: [usize; 2],
    surfaces: [&'a S; 2],
    nearest_tolerance: f64,
    tolerances: BooleanTolerance,
    reuse_coincident: bool,
    // Every SSI endpoint in one pair analysis is a single topological vertex
    // even when independently recovered branches use different face pairs.
    endpoint_registry: &'a mut Vec<(Vertex<Point3>, Vertex<Point3>)>,
}

/// Candidate boundary-search evidence and its independent mesh radius.
#[derive(Clone, Copy)]
struct BoundarySearchRequest {
    hint: Option<(usize, usize)>,
    surface_hint: Option<(f64, f64)>,
    sampled_on_boundary_vertex: bool,
    nearest_tolerance: f64,
}

#[derive(Clone, Copy)]
struct BoundaryEndpoint<'a, S> {
    face_index: usize,
    poly_vertex: &'a Vertex<Point3>,
    geom_vertex: &'a Vertex<Point3>,
    other_surface: &'a S,
    surface_hint: Option<(f64, f64)>,
    nearest_tolerance: f64,
    tolerances: BooleanTolerance,
    other_branch_endpoint: Point3,
    /// A previous original trim has already pinned this shared SSI endpoint;
    /// later attachments must preserve that certified exact locus.
    already_attached: bool,
}

impl<C> OperandLoopStores<C> {
    /// Resolve a missed sampled trim against the live exact arrangement and
    /// independently certify incidence on the opposite exact carrier.
    /// Candidate selection must include internal SSI edges as well as source trims.
    fn exact_boundary_contact<S>(
        &self,
        face_index: usize,
        seed: Point3,
        nearest_tolerance: f64,
        tolerances: BooleanTolerance,
        other_surface: &S,
        surface_hint: Option<(f64, f64)>,
    ) -> Option<Point3>
    where
        C: BoundedCurve<Point = Point3>
            + Cut<Point = Point3, Vector = Vector3>
            + SearchParameter<CurveParameter, Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Clone
            + Send
            + Sync,
        S: ParametricSurface3D
            + SearchParameter<SurfaceParameter, Point = Point3>
            + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    {
        let (wi, ei, kind, _) =
            self.geom
                .search_boundary_parameter(face_index, seed, nearest_tolerance, tolerances)?;
        let edge = &self.geom[face_index][wi][ei];
        match kind {
            ParameterKind::Front | ParameterKind::Back => {
                let point = if matches!(kind, ParameterKind::Front) {
                    edge.absolute_front().point()
                } else {
                    edge.absolute_back().point()
                };
                on_other_carrier(point, other_surface, tolerances, surface_hint).then_some(point)
            }
            ParameterKind::Inner(parameter) => {
                let curve = edge.curve();
                curve_surface_projection(
                    &curve,
                    Some(parameter),
                    other_surface,
                    surface_hint,
                    curve.evaluate(parameter),
                    tolerances,
                    100,
                )
                .map(|(point, _, _)| point)
            }
        }
    }

    fn add_boundary_endpoint<S>(
        &mut self,
        endpoint: &BoundaryEndpoint<'_, S>,
        poly_edge_map: &mut HashMap<EdgeId<PolylineCurve>, Edge<Point3, PolylineCurve>>,
        geom_edge_map: &mut HashMap<EdgeId<C>, Edge<Point3, C>>,
    ) -> Option<bool>
    where
        C: BoundedCurve<Point = Point3>
            + Cut<Point = Point3, Vector = Vector3>
            + SearchParameter<CurveParameter, Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Clone
            + Send
            + Sync,
        S: ParametricSurface3D
            + SearchParameter<SurfaceParameter, Point = Point3>
            + SearchNearestParameter<SurfaceParameter, Point = Point3>,
    {
        let BoundaryEndpoint {
            face_index,
            poly_vertex,
            geom_vertex,
            other_surface,
            surface_hint,
            nearest_tolerance,
            tolerances,
            other_branch_endpoint,
            already_attached,
        } = *endpoint;
        let sampled_attachment = self.poly.add_polygon_vertex(
            face_index,
            poly_vertex,
            tolerances.boundary_residual(),
            tolerances,
            poly_edge_map,
        );
        let Some((wire_index, edge_index, polygon_kind)) = sampled_attachment else {
            // A sampled SSI endpoint can overrun the exact trim. Use the mesh seed
            // only to discover a candidate; certify its incidence on the
            // opposite exact carrier before changing shared topology.
            let Some(point) = self.exact_boundary_contact(
                face_index,
                geom_vertex.point(),
                nearest_tolerance,
                tolerances,
                other_surface,
                surface_hint,
            ) else {
                return Some(false);
            };
            // Boundary discovery must not mutate an entire nonzero SSI
            // segment into one topological point. A nearby exact trim can be
            // a valid carrier intersection but the *wrong* endpoint for this
            // branch, especially at a multi-face junction. Leave the original
            // SSI endpoint alone so subsequent incident branches can join it.
            if point.distance(other_branch_endpoint) <= tolerances.length {
                return Some(false);
            }
            // Candidate discovery on a tessellated polyline must use its
            // sampling-error budget: a point already certified on the exact
            // source trim and opposing carrier need not lie within numerical
            // length of the approximate chord. Nearby distinct loci remain
            // ambiguous and fail closed in search_boundary_parameter.
            let sampled_candidate = self.poly.search_boundary_parameter(
                face_index,
                point,
                nearest_tolerance,
                tolerances,
            );
            // Once an earlier operand has certified the SSI endpoint on its
            // original trim, a later extended cutter cannot move that shared
            // vertex onto a distinct cap merely because the two trims are
            // closer than the (independently coarser) tessellation radius.
            let motion_budget = if already_attached {
                tolerances.fragment_residual()
            } else {
                nearest_tolerance
            };
            if geom_vertex.point().distance(point) > motion_budget || sampled_candidate.is_none() {
                return Some(false);
            }
            geom_vertex.set_point(point);
            poly_vertex.set_point(point);
            let (wi, ei, kind) = self.poly.add_polygon_vertex(
                face_index,
                poly_vertex,
                nearest_tolerance,
                tolerances,
                poly_edge_map,
            )?;
            self.geom.add_geom_vertex(
                face_index,
                BoundarySearchRequest {
                    hint: Some((wi, ei)),
                    surface_hint,
                    sampled_on_boundary_vertex: matches!(
                        kind,
                        ParameterKind::Front | ParameterKind::Back
                    ),
                    nearest_tolerance,
                },
                geom_vertex,
                other_surface,
                tolerances,
                geom_edge_map,
            )?;
            poly_vertex.set_point(geom_vertex.point());
            return Some(true);
        };
        self.geom.add_geom_vertex(
            face_index,
            BoundarySearchRequest {
                hint: Some((wire_index, edge_index)),
                surface_hint,
                sampled_on_boundary_vertex: matches!(
                    polygon_kind,
                    ParameterKind::Front | ParameterKind::Back
                ),
                nearest_tolerance,
            },
            geom_vertex,
            other_surface,
            tolerances,
            geom_edge_map,
        )?;
        // Both stores must share the same canonical endpoint coordinate.
        // A split of an exact curve is not represented by the polygon vertex
        // retaining its old mesh-only position.
        poly_vertex.set_point(geom_vertex.point());
        Some(true)
    }

    fn add_intersection_edge(
        &mut self,
        face_index: usize,
        poly_edge: Edge<Point3, PolylineCurve>,
        geom_edge: Edge<Point3, C>,
        status: ShapesOpStatus,
        reuse_coincident: bool,
        tolerances: BooleanTolerance,
    ) where
        C: ParametricCurve<Point = Point3>
            + BoundedCurve<Point = Point3>
            + SearchNearestParameter<CurveParameter, Point = Point3>
            + Invertible
            + Clone,
    {
        self.poly[face_index].add_edge(poly_edge, status, reuse_coincident, tolerances);
        self.geom[face_index].add_edge(geom_edge, status, reuse_coincident, tolerances);
    }
}

#[derive(Clone, Copy)]
struct BranchEndpointSeed {
    sampled: Point3,
    exact: Point3,
    hints: [Option<(f64, f64)>; 2],
}

fn add_branch_boundary_vertices<C, S>(
    context: &mut BranchContext<'_, C, S>,
    front: BranchEndpointSeed,
    back: BranchEndpointSeed,
) -> Option<BranchBoundaryVertices>
where
    C: BoundedCurve<Point = Point3>
        + Cut<Point = Point3, Vector = Vector3>
        + SearchParameter<CurveParameter, Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Clone
        + Send
        + Sync,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Send
        + Sync,
{
    let pv0 = Vertex::new(front.sampled);
    let pv1 = Vertex::new(back.sampled);
    let gv0 = Vertex::new(front.exact);
    let gv1 = Vertex::new(back.exact);
    let mut pemap0 = HashMap::default();
    let mut pemap1 = HashMap::default();
    let mut gemap0 = HashMap::default();
    let mut gemap1 = HashMap::default();
    let mut anchored_front = false;
    let mut anchored_back = false;
    for (opposite, operand, face_index, other_surface) in [
        (
            1,
            &mut *context.operand0,
            context.face_indices[0],
            context.surfaces[1],
        ),
        (
            0,
            &mut *context.operand1,
            context.face_indices[1],
            context.surfaces[0],
        ),
    ] {
        let attached_front = operand.add_boundary_endpoint(
            &BoundaryEndpoint {
                face_index,
                poly_vertex: &pv0,
                geom_vertex: &gv0,
                other_surface,
                surface_hint: front.hints[opposite],
                nearest_tolerance: context.nearest_tolerance,
                tolerances: context.tolerances,
                other_branch_endpoint: gv1.point(),
                already_attached: anchored_front,
            },
            &mut pemap0,
            &mut gemap0,
        )?;
        anchored_front |= attached_front;
        let attached_back = operand.add_boundary_endpoint(
            &BoundaryEndpoint {
                face_index,
                poly_vertex: &pv1,
                geom_vertex: &gv1,
                other_surface,
                surface_hint: back.hints[opposite],
                nearest_tolerance: context.nearest_tolerance,
                tolerances: context.tolerances,
                other_branch_endpoint: gv0.point(),
                already_attached: anchored_back,
            },
            &mut pemap1,
            &mut gemap1,
        )?;
        anchored_back |= attached_back;
    }
    // Even an endpoint with no original trim contact must keep the certified
    // intersection position in both representations.
    pv0.set_point(gv0.point());
    pv1.set_point(gv1.point());
    Some((pv0, pv1, gv0, gv1))
}

/// Join independently discovered SSI branches at an already certified
/// common endpoint. Both the polygonal and exact stores must share vertex
/// identities, otherwise two curves that geometrically close a contour
/// remain separate zero-area retraced walks.
fn share_intersection_endpoint<C, S>(
    context: &mut BranchContext<'_, C, S>,
    polygon: &mut Vertex<Point3>,
    exact: &mut Vertex<Point3>,
    hints: [Option<(f64, f64)>; 2],
) -> Option<()>
where
    C: Clone,
    S: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let precision = context.tolerances;
    let new_point = exact.point();
    let compatible = context
        .endpoint_registry
        .iter()
        .filter(|(_, known)| known.point().distance(new_point) <= precision.length)
        .filter(|(_, known)| {
            let point = known.point();
            on_other_carrier(point, context.surfaces[0], precision, hints[0])
                && on_other_carrier(point, context.surfaces[1], precision, hints[1])
        })
        .collect::<Vec<_>>();
    let matching = match compatible.as_slice() {
        [] => None,
        [one] => Some((one.0.clone(), one.1.clone())),
        _ => return None, // distinct existing vertex identities are ambiguous
    };
    let Some((old_poly, old_geom)) = matching else {
        context
            .endpoint_registry
            .push((polygon.clone(), exact.clone()));
        return Some(());
    };
    if old_geom.id() == exact.id() {
        *polygon = old_poly;
        return Some(());
    }
    // The same SSI edge occurs in both Boolean operands. Reconstruct its
    // identity once, then reuse the replacement in both stores.
    let mut exact_replacements = HashMap::default();
    let mut sampled_replacements = HashMap::default();
    for operand in [&mut *context.operand0, &mut *context.operand1] {
        operand
            .geom
            .change_vertex(exact, &old_geom, &mut exact_replacements);
        operand
            .poly
            .change_vertex(polygon, &old_poly, &mut sampled_replacements);
    }
    *polygon = old_poly;
    *exact = old_geom;
    Some(())
}

fn add_open_intersection_branch<C, S>(
    context: &mut BranchContext<'_, C, S>,
    mut polyline: PolylineCurve,
    mut intersection_curve: IntersectionCurve<PolylineCurve, S, S>,
    statuses: [ShapesOpStatus; 2],
) -> Option<()>
where
    C: SearchNearestParameter<CurveParameter, Point = Point3>
        + SearchParameter<CurveParameter, Point = Point3>
        + Cut<Point = Point3, Vector = Vector3>
        + From<IntersectionCurve<PolylineCurve, S, S>>
        + Invertible
        + Send
        + Sync,
    S: ParametricSurface3D
        + Clone
        + Invertible
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Send
        + Sync,
{
    let (t0, t1) = intersection_curve.range_tuple();
    let seed = |sampled, parameter| {
        let (exact, uv0, uv1) = intersection_curve.search_triple(parameter, 100)?;
        let hints = [Some((uv0.x, uv0.y)), Some((uv1.x, uv1.y))];
        let supported =
            |point| {
                context.surfaces.iter().zip(hints).all(|(surface, hint)| {
                    on_other_carrier(point, *surface, context.tolerances, hint)
                })
            };
        if !supported(exact) {
            return None;
        }
        let exact = unique_nearby_loop_point(
            &context.operand0.geom[context.face_indices[0]],
            &context.operand1.geom[context.face_indices[1]],
            exact,
            context.tolerances,
        )
        .filter(|&point| supported(point))
        .unwrap_or(exact);
        Some(BranchEndpointSeed {
            sampled,
            exact,
            hints,
        })
    };
    let front = seed(polyline.front(), t0)?;
    let back = seed(polyline.back(), t1)?;
    if front.exact.distance(back.exact) <= context.tolerances.length {
        return Some(());
    }

    let (mut pv0, mut pv1, mut gv0, mut gv1) = add_branch_boundary_vertices(context, front, back)?;
    share_intersection_endpoint(context, &mut pv0, &mut gv0, front.hints)?;
    share_intersection_endpoint(context, &mut pv1, &mut gv1, back.hints)?;
    // Attachment must not replace a certified branch endpoint with a point
    // off either carrier, or collapse a nonzero branch after topology edits.
    if gv0.point().distance(gv1.point()) <= context.tolerances.length {
        return None;
    }
    for (vertex, hints) in [(&gv0, front.hints), (&gv1, back.hints)] {
        if !context.surfaces.iter().zip(hints).all(|(surface, hint)| {
            on_other_carrier(vertex.point(), *surface, context.tolerances, hint)
        }) {
            return None;
        }
    }
    polyline.snap_endpoints(pv0.point(), pv1.point());
    intersection_curve.snap_endpoints(gv0.point(), gv1.point());

    let pedge = Edge::new_unchecked(&pv0, &pv1, polyline);
    let gedge = Edge::new_unchecked(&gv0, &gv1, intersection_curve.into());
    context.operand0.add_intersection_edge(
        context.face_indices[0],
        pedge.clone(),
        gedge.clone(),
        statuses[0],
        context.reuse_coincident,
        context.tolerances,
    );
    context.operand1.add_intersection_edge(
        context.face_indices[1],
        pedge,
        gedge,
        statuses[1],
        context.reuse_coincident,
        context.tolerances,
    );
    Some(())
}

fn loop_stores_are_synchronized<C>(
    geom: &LoopsStore<Point3, C>,
    poly: &LoopsStore<Point3, PolylineCurve>,
    tolerances: BooleanTolerance,
) -> bool {
    geom.len() == poly.len()
        && geom
            .iter()
            .zip(poly.iter())
            .all(|(geom_loops, poly_loops)| {
                geom_loops.len() == poly_loops.len()
                    && geom_loops
                        .iter()
                        .zip(poly_loops.iter())
                        .all(|(geom_wire, poly_wire)| {
                            geom_wire.len() == poly_wire.len()
                                && geom_wire.iter().zip(poly_wire.iter()).all(
                                    |(geom_edge, poly_edge)| {
                                        geom_edge
                                            .front()
                                            .point()
                                            .distance(poly_edge.front().point())
                                            <= tolerances.length
                                            && geom_edge
                                                .back()
                                                .point()
                                                .distance(poly_edge.back().point())
                                                <= tolerances.length
                                    },
                                )
                        })
            })
}

pub(super) struct InterfaceLoops<C> {
    pub(super) geom: [LoopsStore<Point3, C>; 2],
    pub(super) sampled: [Option<LoopsStore<Point3, PolylineCurve>>; 2],
    pub(super) coplanar_overlap: bool,
}

struct CoplanarInterfaceAnalysis {
    partial_overlap: bool,
    any_overlap: bool,
    full_interface_adjacency: Option<FullPlanarInterfaceMatch>,
}

fn analyze_coplanar_interfaces(
    poly_shell0: &[Option<PlanarMesh<'_>>],
    poly_shell1: &[Option<PlanarMesh<'_>>],
    tolerance: f64,
    imprint_coplanar: bool,
) -> Option<CoplanarInterfaceAnalysis> {
    let positive_aabb_overlap =
        shells_have_positive_aabb_overlap(poly_shell0, poly_shell1, tolerance)?;
    let full_interface = if imprint_coplanar {
        shells_full_planar_interface_pair(poly_shell0, poly_shell1, tolerance).ok()?
    } else {
        None
    };
    let full_interface_adjacency = if positive_aabb_overlap {
        None
    } else {
        full_interface
            .clone()
            .filter(|matched| !matched.lhs_faces.is_empty() && !matched.rhs_faces.is_empty())
    };
    // Partial planar interfaces can be exactly zero-volume contacts.
    // In that case a full-interface shortcut does not apply, but the
    // face-local positive-area test still must be considered.
    let partial_overlap = imprint_coplanar
        && full_interface_adjacency.is_none()
        && shells_have_partial_planar_overlap(poly_shell0, poly_shell1, tolerance)?;
    Some(CoplanarInterfaceAnalysis {
        partial_overlap,
        any_overlap: full_interface.is_some() || partial_overlap,
        full_interface_adjacency,
    })
}

/// Cache of algebraic surface-support certificates for one shell pair.
struct FacePairSupports {
    planes: [Vec<Option<Plane>>; 2],
    certified_trim_bounds: [Vec<Option<(Point3, Point3)>>; 2],
    shared_ruled_pairs: HashSet<(usize, usize)>,
}

/// Build an enclosure only from certified bounds of *every* original edge.
/// Mutable SSI overlay curves deliberately do not qualify as a source proof.
fn certified_planar_trim_bounds<C, S>(face: &Face<Point3, C, S>) -> Option<(Point3, Point3)>
where C: BoundedCurve<Point = Point3> {
    let mut edges = face.edge_iter();
    let mut bounds = edges.next()?.curve().certified_spatial_bounds()?;
    for edge in edges {
        bounds += edge.curve().certified_spatial_bounds()?;
    }
    Some((bounds.min(), bounds.max()))
}

/// Cache exact planar supports and pairs with algebraically certified
/// identical rational ruled carriers before the face-pair SSI sweep.
fn certify_face_pair_supports<C, S>(
    shells: [&Shell<Point3, C, S>; 2],
    surfaces: &[Vec<S>; 2],
) -> FacePairSupports
where
    C: BoundedCurve<Point = Point3>,
    S: TryIntoHomogeneousBsplineSurface + TryIntoAnalyticSurfaceKind,
{
    // Proof-first common-carrier discovery: identical rational profile control
    // nets with collinear affine sweep rows describe the same ruled support.
    // Cached once per input face; sampling never authorizes surface identity.
    let nets = surfaces.each_ref().map(|surfaces| {
        surfaces
            .iter()
            .map(TryIntoHomogeneousBsplineSurface::try_into_homogeneous_bspline_surface)
            .collect::<Vec<_>>()
    });
    let planes = std::array::from_fn(|operand| {
        surfaces[operand]
            .iter()
            .zip(&nets[operand])
            .map(|(surface, net)| intersection_curve::certified_plane(surface, net.as_ref()))
            .collect::<Vec<_>>()
    });
    let certified_trim_bounds = std::array::from_fn(|operand| {
        shells[operand]
            .iter()
            .zip(&planes[operand])
            .map(|(face, plane)| plane.and_then(|_| certified_planar_trim_bounds(face)))
            .collect()
    });
    let mut shared_ruled_pairs = HashSet::default();
    for (i, left) in nets[0].iter().enumerate() {
        for (j, right) in nets[1].iter().enumerate() {
            if let (Some(a), Some(b)) = (left, right)
                && (ruled::common_ruled_extrusion_strip(a, b)
                    || ruled::common_circular_extrusion_cylinder(a, b))
            {
                shared_ruled_pairs.insert((i, j));
            }
        }
    }
    FacePairSupports {
        planes,
        certified_trim_bounds,
        shared_ruled_pairs,
    }
}

impl FacePairSupports {
    /// Transverse SSI is undefined on a common certified planar carrier,
    /// regardless of whether its two trims cover equal or partial regions.
    fn has_common_planar_support(
        &self,
        face0: usize,
        face1: usize,
        polygon0: &PolygonMesh,
        polygon1: &PolygonMesh,
    ) -> bool {
        match (self.planes[0][face0], self.planes[1][face1]) {
            (Some(plane0), Some(plane1)) => {
                intersection_curve::common_planar_support(plane0, polygon0, plane1, polygon1)
                    || self.certified_trim_bounds[0][face0]
                        .zip(self.certified_trim_bounds[1][face1])
                        .is_some_and(|(bounds0, bounds1)| {
                            intersection_curve::finite_common_planar_support(
                                plane0, bounds0, plane1, bounds1,
                            )
                        })
            }
            _ => false,
        }
    }
}

/// Complete the exact face-pair interface after all SSI branches are split.
/// Coplanar edge imprint precedes sampled/analytic wire synchronization.
fn materialize_interface_loops<C>(
    [mut operand0, mut operand1]: [OperandLoopStores<C>; 2],
    [polygons0, polygons1]: [&[Option<PolygonMesh>]; 2],
    tolerances: BooleanTolerance,
    coplanar: &CoplanarInterfaceAnalysis,
    has_shared_ruled: bool,
) -> Result<InterfaceLoops<C>, ShapeOpsError>
where
    C: ParametricCurve3D
        + BoundedCurve<Point = Point3>
        + Cut<Point = Point3, Vector = Vector3>
        + SearchParameter<CurveParameter, Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + ParameterDivision1D<Point = Point3>
        + Invertible
        + Send
        + Sync,
{
    let tol = tolerances.length;
    // Mesh/mesh interference intentionally ignores coplanar contact. By this
    // point ordinary SSI has already split the boundary edges at transverse
    // intersections, so imprint those existing edge segments onto any face of
    // the opposite operand that contains them. This supplies the missing trim
    // lines for coplanar overlap without manufacturing approximate SSI curves.
    if coplanar.partial_overlap || has_shared_ruled {
        let source0 = operand0.geom.clone();
        let source1 = operand1.geom.clone();
        imprint_edges_on_faces(&source1, polygons0, &mut operand0.geom, tol)
            .ok_or(ShapeOpsError::InterfaceImprintFailed { shell_index: 0 })?;
        imprint_edges_on_faces(&source0, polygons1, &mut operand1.geom, tol)
            .ok_or(ShapeOpsError::InterfaceImprintFailed { shell_index: 1 })?;
    }

    let sampled0 = (!(coplanar.partial_overlap || has_shared_ruled)
        && loop_stores_are_synchronized(&operand0.geom, &operand0.poly, tolerances))
    .then_some(operand0.poly);
    let sampled1 = (!(coplanar.partial_overlap || has_shared_ruled)
        && loop_stores_are_synchronized(&operand1.geom, &operand1.poly, tolerances))
    .then_some(operand1.poly);
    Ok(InterfaceLoops {
        geom: [operand0.geom, operand1.geom],
        sampled: [sampled0, sampled1],
        coplanar_overlap: coplanar.any_overlap,
    })
}

/// Initialize exact and tessellated loops for one input shell without
/// conflating their independently owned topology.
fn operand_loops_from_shells<C, S>(
    geom_shell: &Shell<Point3, C, S>,
    poly_shell: &Shell<Point3, PolylineCurve, Option<PolygonMesh>>,
) -> OperandLoopStores<C> {
    OperandLoopStores {
        geom: geom_shell.face_iter().collect(),
        poly: poly_shell.face_iter().collect(),
    }
}

/// Apply precomputed immutable surface intersections in the source face-pair
/// order. Only this stage mutates the live exact and sampled arrangements.
fn add_face_pair_branches<C, S>(
    context: &mut BranchContext<'_, C, S>,
    curves: Vec<intersection_curve::IntersectionTuple<S>>,
    orientations: [bool; 2],
) -> Result<(), ShapeOpsError>
where
    C: SearchNearestParameter<CurveParameter, Point = Point3>
        + SearchParameter<CurveParameter, Point = Point3>
        + Cut<Point = Point3, Vector = Vector3>
        + From<IntersectionCurve<PolylineCurve, S, S>>
        + Invertible
        + Send
        + Sync,
    S: ParametricSurface3D
        + Clone
        + Invertible
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Send
        + Sync,
{
    curves
        .into_iter()
        .enumerate()
        .try_for_each(|(branch, (polyline, projected))| {
            let [first_face, second_face] = context.face_indices;
            let (polyline, intersection_curve) =
                projected.oriented(polyline).map_err(|source| {
                    ShapeOpsError::InterfaceBranchOrientationFailed {
                        first_face,
                        second_face,
                        branch,
                        source,
                    }
                })?;
            let status = ShapesOpStatus::Or;
            let [status0, status1] = match orientations {
                [true, true] => [status, status.not()],
                [true, false] => [status.not(), status.not()],
                [false, true] => [status, status],
                [false, false] => [status.not(), status],
            };
            if polyline.front().distance(polyline.back()) <= context.tolerances.length {
                let poly_wire = create_independent_loop(polyline);
                context.operand0.poly[context.face_indices[0]]
                    .add_independent_loop(BoundaryWire::new(poly_wire.clone(), status0));
                context.operand1.poly[context.face_indices[1]]
                    .add_independent_loop(BoundaryWire::new(poly_wire, status1));
                let geom_wire = create_independent_loop(intersection_curve);
                context.operand0.geom[context.face_indices[0]]
                    .add_independent_loop(BoundaryWire::new(geom_wire.clone(), status0));
                context.operand1.geom[context.face_indices[1]]
                    .add_independent_loop(BoundaryWire::new(geom_wire, status1));
            } else {
                add_open_intersection_branch(
                    context,
                    polyline,
                    intersection_curve,
                    [status0, status1],
                )
                .ok_or(ShapeOpsError::InterfaceBranchAttachmentFailed {
                    first_face,
                    second_face,
                    branch,
                })?;
            }
            Ok(())
        })
}

pub(super) fn create_loops_stores<C, S>(
    geom_shell0: &Shell<Point3, C, S>,
    poly_shell0: &Shell<Point3, PolylineCurve, Option<PolygonMesh>>,
    geom_shell1: &Shell<Point3, C, S>,
    poly_shell1: &Shell<Point3, PolylineCurve, Option<PolygonMesh>>,
    tol: f64,
    imprint_coplanar: bool,
) -> Result<InterfaceLoops<C>, ShapeOpsError>
where
    C: BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SearchParameter<CurveParameter, Point = Point3>
        + ParameterDivision1D<Point = Point3>
        + Cut<Point = Point3, Vector = Vector3>
        + From<IntersectionCurve<PolylineCurve, S, S>>
        + Invertible
        + Send
        + Sync,
    S: ParametricSurface3D
        + Clone
        + Invertible
        + TryIntoHomogeneousBsplineSurface
        + TryIntoAnalyticSurfaceKind
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Send
        + Sync,
{
    let mut operand0 = operand_loops_from_shells(geom_shell0, poly_shell0);
    let mut operand1 = operand_loops_from_shells(geom_shell1, poly_shell1);
    let store0_len = operand0.geom.len();
    let store1_len = operand1.geom.len();
    let boolean_tolerance = BooleanTolerance::new(tol);
    let coplanar_tol =
        DEFAULT_NUMERICAL_TOLERANCES.boolean_coplanar_scale * boolean_tolerance.length;
    let boundary_search_tolerance = boolean_tolerance.mesh_seed;
    // The pair sweep and branch attachment never modify source surface or
    // mesh geometry. Snapshot each once rather than deep-cloning both for
    // every Cartesian pair (including pairs with no intersection).
    let surfaces =
        [geom_shell0, geom_shell1].map(|shell| shell.iter().map(Face::surface).collect::<Vec<_>>());
    let sampled_meshes =
        [poly_shell0, poly_shell1].map(|shell| shell.iter().map(Face::surface).collect::<Vec<_>>());
    for (shell_index, meshes) in sampled_meshes.iter().enumerate() {
        for (face_index, mesh) in meshes.iter().enumerate() {
            if mesh.is_none() {
                return Err(ShapeOpsError::InterfaceTriangulationFailed {
                    shell_index,
                    face_index,
                });
            }
        }
    }
    let planar = sampled_meshes
        .each_ref()
        .map(|meshes| PlanarMesh::from_polygons(meshes, coplanar_tol));
    let coplanar =
        analyze_coplanar_interfaces(&planar[0], &planar[1], coplanar_tol, imprint_coplanar)
            .ok_or(ShapeOpsError::InterfaceCoplanarAnalysisFailed)?;
    let supports = certify_face_pair_supports([geom_shell0, geom_shell1], &surfaces);
    let mut endpoint_registry = Vec::<(Vertex<Point3>, Vertex<Point3>)>::new();
    let has_shared_ruled = !supports.shared_ruled_pairs.is_empty();
    // Surface/surface intersections read only the immutable input shells.
    // Evaluate bounded batches in parallel, then attach branches to the live
    // topology in the original face-pair order. Bounding the batch prevents
    // O(face_count^2) intermediate intersection curves from accumulating.
    let total_pairs = store0_len
        .checked_mul(store1_len)
        .ok_or(ShapeOpsError::InterfacePairCountOverflow)?;
    let batch_size = rayon::current_num_threads().saturating_mul(2).max(1);
    for batch_start in (0..total_pairs).step_by(batch_size) {
        let batch_end = batch_start.saturating_add(batch_size).min(total_pairs);
        let batch: Vec<Result<_, ShapeOpsError>> = (batch_start..batch_end)
            .into_par_iter()
            .map(|index| {
                let face_index0 = index / store1_len;
                let face_index1 = index % store1_len;
                // A complete planar contact needs no transverse SSI curves.
                if coplanar.full_interface_adjacency.is_some() {
                    return Ok((face_index0, face_index1, Vec::new()));
                }
                let polygon0 = sampled_meshes[0][face_index0].as_ref().ok_or(
                    ShapeOpsError::InterfaceTriangulationFailed {
                        shell_index: 0,
                        face_index: face_index0,
                    },
                )?;
                let polygon1 = sampled_meshes[1][face_index1].as_ref().ok_or(
                    ShapeOpsError::InterfaceTriangulationFailed {
                        shell_index: 1,
                        face_index: face_index1,
                    },
                )?;
                // A certified common ruled carrier also has no transverse SSI.
                if supports
                    .shared_ruled_pairs
                    .contains(&(face_index0, face_index1))
                    || supports.has_common_planar_support(
                        face_index0,
                        face_index1,
                        polygon0,
                        polygon1,
                    )
                    || planar_polygons_same_trimmed_face(
                        planar[0][face_index0].as_ref().ok_or(
                            ShapeOpsError::InterfaceTriangulationFailed {
                                shell_index: 0,
                                face_index: face_index0,
                            },
                        )?,
                        planar[1][face_index1].as_ref().ok_or(
                            ShapeOpsError::InterfaceTriangulationFailed {
                                shell_index: 1,
                                face_index: face_index1,
                            },
                        )?,
                        coplanar_tol,
                    )
                {
                    return Ok((face_index0, face_index1, Vec::new()));
                }
                let curves = intersection_curve::intersection_curves(
                    &surfaces[0][face_index0],
                    polygon0,
                    &surfaces[1][face_index1],
                    polygon1,
                    boolean_tolerance,
                    (
                        supports.planes[0][face_index0],
                        supports.planes[1][face_index1],
                    ),
                )
                .map_err(|source| ShapeOpsError::SurfaceIntersectionFailed {
                    first_face: face_index0,
                    second_face: face_index1,
                    source,
                })?;
                Ok((face_index0, face_index1, curves))
            })
            .collect();
        // Rayon indexed collection keeps the source pair order deterministic.
        // Mutating an operand while another pair is evaluated would be wrong;
        // no mutation is performed until the entire batch has finished.
        // Preserve the deterministic first failing face pair rather than
        // returning whichever worker happens to fail first.
        for pair in batch {
            let (face_index0, face_index1, curves) = pair?;
            if curves.is_empty() {
                continue;
            }
            let mut context = BranchContext {
                operand0: &mut operand0,
                operand1: &mut operand1,
                face_indices: [face_index0, face_index1],
                surfaces: [&surfaces[0][face_index0], &surfaces[1][face_index1]],
                nearest_tolerance: boundary_search_tolerance,
                tolerances: boolean_tolerance,
                reuse_coincident: coplanar.partial_overlap,
                endpoint_registry: &mut endpoint_registry,
            };
            add_face_pair_branches(
                &mut context,
                curves,
                [
                    geom_shell0[face_index0].orientation(),
                    geom_shell1[face_index1].orientation(),
                ],
            )?;
        }
    }

    materialize_interface_loops(
        [operand0, operand1],
        [&sampled_meshes[0], &sampled_meshes[1]],
        boolean_tolerance,
        &coplanar,
        has_shared_ruled,
    )
}

#[cfg(test)]
mod projection_tests {
    use super::*;
    use monstertruck_core::tolerance::KERNEL_EPSILON;

    #[test]
    fn open_branch_preserves_corrected_endpoints_without_trim_contact() {
        type TestCurve = crate::alternative::Alternative<
            Line<Point3>,
            IntersectionCurve<PolylineCurve, Plane, Plane>,
        >;
        let empty_operand = || OperandLoopStores::<TestCurve> {
            geom: LoopsStore(vec![Loops(vec![])]),
            poly: LoopsStore(vec![Loops(vec![])]),
        };
        let mut operand0 = empty_operand();
        let mut operand1 = empty_operand();
        let plane0 = Plane::xy();
        let plane1 = Plane::new(
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        );
        let exact_points = [Point3::new(0.25, 0.0, 0.0), Point3::new(0.75, 0.0, 0.0)];
        let sampled = PolylineCurve(
            exact_points
                .map(|p| p + Vector3::new(0.0, 0.0001, 0.0001))
                .to_vec(),
        );
        let tolerances = BooleanTolerance::new(1.0e-8);
        let guide = IntersectionSeedGuide::new(
            exact_points
                .map(|point| IntersectionSeedWitness {
                    point,
                    uv: [Point2::new(point.x, 0.0); 2],
                })
                .to_vec(),
            tolerances.mesh_seed,
            tolerances.surface_support_residual(),
        );
        let intersection =
            IntersectionCurve::new(plane0, plane1, PolylineCurve(exact_points.to_vec()))
                .with_seed_guide(guide);
        let mut registry = Vec::new();
        let mut context = BranchContext {
            operand0: &mut operand0,
            operand1: &mut operand1,
            face_indices: [0, 0],
            surfaces: [&plane0, &plane1],
            nearest_tolerance: tolerances.mesh_seed,
            tolerances,
            reuse_coincident: false,
            endpoint_registry: &mut registry,
        };
        add_open_intersection_branch(&mut context, sampled, intersection, [ShapesOpStatus::Or; 2])
            .expect("exact intersection remains attached without a trim");
        for operand in [&operand0, &operand1] {
            assert!(loop_stores_are_synchronized(
                &operand.geom,
                &operand.poly,
                tolerances
            ));
            for edge in operand.geom[0][0].iter() {
                let curve = edge.curve();
                assert_eq!(edge.absolute_front().point(), exact_points[0]);
                assert_eq!(edge.absolute_back().point(), exact_points[1]);
                assert_eq!(curve.front(), exact_points[0]);
                assert_eq!(curve.back(), exact_points[1]);
            }
            for edge in operand.poly[0][0].iter() {
                assert_eq!(edge.curve().front(), exact_points[0]);
                assert_eq!(edge.curve().back(), exact_points[1]);
            }
        }
        assert_eq!(registry.len(), 2);
    }

    #[test]
    fn exact_endpoint_lookup_keeps_internal_edges_not_on_original_trim() {
        let a0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let a1 = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let original = Edge::new_unchecked(&a0, &a1, Line(a0.point(), a1.point()));
        let b0 = Vertex::new(Point3::new(5.0, 0.0, 0.0));
        let b1 = Vertex::new(Point3::new(5.0, 1.0, 0.0));
        let internal = Edge::new_unchecked(&b0, &b1, Line(b0.point(), b1.point()));
        let store = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![original, internal].into(),
            ShapesOpStatus::Unknown,
        )])]);
        let tolerances = BooleanTolerance::new(1.0e-8);
        let (wire, edge, kind, _) = store
            .search_boundary_parameter(0, b0.point(), 1.0e-5, tolerances)
            .expect("an internal-only SSI endpoint is still a boundary candidate");
        assert_eq!((wire, edge), (0, 1));
        assert!(matches!(kind, ParameterKind::Front));
        let (wire, edge, kind, _) = store
            .search_boundary_parameter(0, Point3::new(5.0, 0.5, 0.0), 1.0e-5, tolerances)
            .expect("an internal-only SSI edge interior must remain searchable");
        assert_eq!((wire, edge), (0, 1));
        assert!(matches!(kind, ParameterKind::Inner(_)));
        // Mesh-seed endpoints can miss exact SSI geometry without being on
        // an original source trim. They still need a nearest-edge fallback.
        let (wire, edge, kind, _) = store
            .search_boundary_parameter(0, Point3::new(5.000_005, 0.5, 0.0), 1.0e-5, tolerances)
            .expect("internal SSI edge must remain a nearest candidate");
        assert_eq!((wire, edge), (0, 1));
        assert!(matches!(kind, ParameterKind::Inner(_)));
    }

    #[test]
    fn bounded_boundary_lookup_keeps_endpoint_extrapolation_and_nearest_hits() {
        let start = Vertex::new(Point3::origin());
        let end = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let distant_start = Vertex::new(Point3::new(0.0, 10.0, 0.0));
        let distant_end = Vertex::new(Point3::new(1.0, 10.0, 0.0));
        let near = Edge::new_unchecked(&start, &end, Line(start.point(), end.point()));
        let far = Edge::new_unchecked(
            &distant_start,
            &distant_end,
            Line(distant_start.point(), distant_end.point()),
        );
        let store = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![far, near].into(),
            ShapesOpStatus::Unknown,
        )])]);
        let tolerance = BooleanTolerance::new(1.0e-8);
        let hit = store
            .search_boundary_parameter(0, Point3::new(-0.5e-8, 0.9e-5, 0.0), 1.0e-5, tolerance)
            .expect("an admissible extrapolated endpoint remains searchable");
        assert_eq!((hit.0, hit.1, hit.2), (0, 1, ParameterKind::Front));
        assert_eq!(hit.3, Some(start.point()));
        assert!(
            store
                .search_boundary_parameter(0, Point3::new(0.5, 5.0, 0.0), 1.0e-5, tolerance)
                .is_none()
        );
    }

    #[test]
    fn mesh_fallback_cannot_collapse_an_open_ssi_branch() {
        let seed = Point3::new(0.2501, 0.0003, 0.0);
        let on_trim = Point3::new(0.25, 0.0, 0.0);
        let crossing_surface = Plane::new(
            on_trim,
            Point3::new(0.25, 1.0, 0.0),
            Point3::new(0.25, 0.0, 1.0),
        );
        let tolerances = BooleanTolerance::new(1.0e-8);
        let attach = |other_branch_endpoint| {
            let g0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
            let g1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
            let p0 = Vertex::new(g0.point());
            let p1 = Vertex::new(g1.point());
            let geom_edge = Edge::new_unchecked(&g0, &g1, Line(g0.point(), g1.point()));
            let poly_edge =
                Edge::new_unchecked(&p0, &p1, PolylineCurve(vec![p0.point(), p1.point()]));
            let mut operand = OperandLoopStores {
                geom: LoopsStore(vec![Loops(vec![BoundaryWire::new(
                    vec![geom_edge].into(),
                    ShapesOpStatus::Unknown,
                )])]),
                poly: LoopsStore(vec![Loops(vec![BoundaryWire::new(
                    vec![poly_edge].into(),
                    ShapesOpStatus::Unknown,
                )])]),
            };
            let poly_vertex = Vertex::new(seed);
            let geom_vertex = Vertex::new(seed);
            let mut poly_map = HashMap::default();
            let mut geom_map = HashMap::default();
            let result = operand.add_boundary_endpoint(
                &BoundaryEndpoint {
                    face_index: 0,
                    poly_vertex: &poly_vertex,
                    geom_vertex: &geom_vertex,
                    other_surface: &crossing_surface,
                    surface_hint: None,
                    nearest_tolerance: tolerances.mesh_seed,
                    tolerances,
                    other_branch_endpoint,
                    already_attached: false,
                },
                &mut poly_map,
                &mut geom_map,
            );
            (
                result,
                poly_vertex.point(),
                geom_vertex.point(),
                operand.geom[0][0].len(),
                operand.poly[0][0].len(),
            )
        };
        // Ordinary exact trim recovery remains allowed when it retains a
        // nonzero open intersection branch.
        let ordinary = attach(Point3::new(0.75, 0.0, 0.0));
        assert_eq!(ordinary.0, Some(true), "normal candidate: {ordinary:?}");
        assert!(ordinary.2.distance(on_trim) <= tolerances.length);
        // The same valid projection becomes illegal when it would collapse
        // the OTHER end of the branch to the very same point. Nothing may be
        // split or canonicalized before that decision.
        let collapsed = attach(on_trim);
        assert_eq!(
            collapsed.0,
            Some(false),
            "collapsing candidate: {collapsed:?}"
        );
        assert_eq!(collapsed.1, seed);
        assert_eq!(collapsed.2, seed);
        assert_eq!(collapsed.3, 1);
        assert_eq!(collapsed.4, 1);
    }

    #[test]
    fn sampled_exact_loop_synchronization_respects_requested_spatial_length() {
        let gap = 5.0e-7;
        let g0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let g1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let exact_edge = Edge::new_unchecked(&g0, &g1, Line(g0.point(), g1.point()));
        let geom = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![exact_edge].into(),
            ShapesOpStatus::Unknown,
        )])]);
        let p0 = Vertex::new(g0.point());
        let p1 = Vertex::new(Point3::new(1.0, gap, 0.0));
        let sampled_edge =
            Edge::new_unchecked(&p0, &p1, PolylineCurve(vec![p0.point(), p1.point()]));
        let sampled = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![sampled_edge].into(),
            ShapesOpStatus::Unknown,
        )])]);
        assert!(!loop_stores_are_synchronized(
            &geom,
            &sampled,
            BooleanTolerance::new(1.0e-8)
        ));
        assert!(loop_stores_are_synchronized(
            &geom,
            &sampled,
            BooleanTolerance::new(1.0e-6)
        ));
    }

    #[test]
    fn synchronized_sampling_evidence_rejects_structural_drift() {
        let g0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let g1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let geom_edge = Edge::new_unchecked(&g0, &g1, Line(g0.point(), g1.point()));
        let geom = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![geom_edge].into(),
            ShapesOpStatus::Unknown,
        )])]);

        let p0 = Vertex::new(g0.point());
        let p1 = Vertex::new(g1.point());
        let poly_edge = Edge::new_unchecked(
            &p0,
            &p1,
            PolylineCurve(vec![p0.point(), Point3::new(0.5, 0.0, 2.0e-4), p1.point()]),
        );
        let poly = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![poly_edge].into(),
            ShapesOpStatus::Unknown,
        )])]);
        assert!(loop_stores_are_synchronized(
            &geom,
            &poly,
            BooleanTolerance::new(KERNEL_EPSILON)
        ));

        let stale_back = Vertex::new(Point3::new(1.0, 0.01, 0.0));
        let stale_edge = Edge::new_unchecked(
            &p0,
            &stale_back,
            PolylineCurve(vec![p0.point(), stale_back.point()]),
        );
        let stale = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![stale_edge].into(),
            ShapesOpStatus::Unknown,
        )])]);
        assert!(!loop_stores_are_synchronized(
            &geom,
            &stale,
            BooleanTolerance::new(KERNEL_EPSILON)
        ));
    }

    #[test]
    fn change_vertex_removes_edge_collapsed_by_coalescing() {
        let v0 = Vertex::new(0usize);
        let v1 = Vertex::new(0usize);
        let v2 = Vertex::new(1usize);
        let edge01 = Edge::new_unchecked(&v0, &v1, ());
        let edge12 = Edge::new_unchecked(&v1, &v2, ());
        let edge20 = Edge::new_unchecked(&v2, &v0, ());
        let wire = BoundaryWire::new(vec![edge01, edge12, edge20].into(), ShapesOpStatus::Unknown);
        let mut loops = Loops(vec![wire]);
        let mut emap = HashMap::default();

        loops.change_vertex(&v1, &v0, &mut emap);

        assert_eq!(loops[0].len(), 2);
        assert!(loops[0].iter().all(|edge| edge.front() != edge.back()));
        assert!(loops[0].vertex_iter().all(|vertex| vertex != v1));
    }

    #[test]
    fn parameter_endpoint_classification_obeys_spatial_not_parameter_scale() {
        let tolerance = BooleanTolerance::new(1.0e-7);
        // The same 1e-8 normalized parameter shift is 1 mm on this line:
        // old global f64::near misclassified it as the front endpoint.
        let long = Line(Point3::new(0.0, 0.0, 0.0), Point3::new(100_000.0, 0.0, 0.0));
        assert_eq!(
            ParameterKind::try_new(1.0e-8, &long, tolerance),
            Some(ParameterKind::Inner(1.0e-8))
        );
        // Conversely, a 1e-2 parameter shift on a tiny line is only
        // 1e-8 model units: it should canonicalize to the true endpoint.
        let short = Line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0e-6, 0.0, 0.0));
        assert_eq!(
            ParameterKind::try_new(0.01, &short, tolerance),
            Some(ParameterKind::Front)
        );
        assert_eq!(
            ParameterKind::try_new(0.99, &short, tolerance),
            Some(ParameterKind::Back)
        );
        assert_eq!(
            ParameterKind::try_new(0.5, &long, tolerance),
            Some(ParameterKind::Inner(0.5))
        );
    }

    #[test]
    fn parameter_endpoint_classification_rejects_ambiguous_or_outside_trim() {
        let tolerance = BooleanTolerance::new(1.0e-7);
        let tiny = Line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0e-9, 0.0, 0.0));
        assert_eq!(ParameterKind::try_new(0.5, &tiny, tolerance), None);
        assert_eq!(
            ParameterKind::try_new(0.0, &tiny, tolerance),
            Some(ParameterKind::Front)
        );
        assert_eq!(
            ParameterKind::try_new(1.0, &tiny, tolerance),
            Some(ParameterKind::Back)
        );
        for t in [f64::INFINITY, f64::NAN] {
            assert_eq!(ParameterKind::try_new(t, &tiny, tolerance), None);
        }
        // A tiny edge shorter than the tolerance has *both* endpoints
        // nearby and remains ambiguous. An edge longer than the tolerance
        // can safely identify the extrapolated root's unique endpoint.
        assert_eq!(ParameterKind::try_new(-1.0e-8, &tiny, tolerance), None);
        let short = Line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0e-6, 0.0, 0.0));
        assert_eq!(
            ParameterKind::try_new(-1.0e-8, &short, tolerance),
            Some(ParameterKind::Front),
            "numerically extrapolated roots require unique spatial endpoint evidence"
        );
        assert_eq!(
            ParameterKind::try_new(1.0 + 1.0e-8, &short, tolerance),
            Some(ParameterKind::Back)
        );
        let long = Line(Point3::new(0.0, 0.0, 0.0), Point3::new(100_000.0, 0.0, 0.0));
        assert_eq!(ParameterKind::try_new(-1.0e-8, &long, tolerance), None);
        assert_eq!(ParameterKind::try_new(1.0 + 1.0e-8, &long, tolerance), None);
        let invalid = Line(Point3::new(f64::NAN, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        assert_eq!(ParameterKind::try_new(0.5, &invalid, tolerance), None);
    }

    #[test]
    fn loop_boundary_search_accepts_unique_bounded_nearest_projection() {
        let v0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let v1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&v0, &v1, Line(v0.point(), v1.point()));
        let loops = Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )]);
        let store = LoopsStore(vec![loops]);
        let point = Point3::new(0.5, 1.125 * KERNEL_EPSILON, 0.0);

        let (_, _, kind, projected) = store
            .search_boundary_parameter(
                0,
                point,
                8.0 * KERNEL_EPSILON,
                BooleanTolerance::new(KERNEL_EPSILON),
            )
            .expect("unique bounded nearest projection should recover the boundary parameter");

        assert!(matches!(kind, ParameterKind::Inner(_)));
        assert_eq!(projected, Some(Point3::new(0.5, 0.0, 0.0)));
    }

    #[test]
    fn boundary_exact_inverse_requires_requested_spatial_precision() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let z = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&a, &z, Line(a.point(), z.point()));
        let store = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )])]);
        let query = Point3::new(0.5, 5.0e-7, 0.0);
        let precision = BooleanTolerance::new(1.0e-8);
        // The line inverse itself uses the generic kernel epsilon and
        // regards this point as on the line. The Boolean MUST reject that
        // classification at the tighter operation-specific tolerance.
        assert!(
            store
                .search_boundary_parameter(0, query, precision.boundary_residual(), precision)
                .is_none()
        );
        // A separate mesh candidate search is allowed to find the line:
        // candidate proximity is not an exact-incidence certificate.
        let (_, _, kind, projected) = store
            .search_boundary_parameter(0, query, 1.0e-3, precision)
            .expect("coarse candidate search should return the exact projection");
        assert!(matches!(kind, ParameterKind::Inner(_)));
        assert_eq!(projected, Some(Point3::new(0.5, 0.0, 0.0)));
    }

    #[test]
    fn loop_boundary_vertex_insertion_snaps_recovered_projection_before_cut() {
        let v0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let v1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&v0, &v1, Line(v0.point(), v1.point()));
        let loops = Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )]);
        let mut store = LoopsStore(vec![loops]);
        let vertex = Vertex::new(Point3::new(0.5, 1.125 * KERNEL_EPSILON, 0.0));
        let mut emap = HashMap::default();

        let (_, _, kind) = store
            .add_polygon_vertex(
                0,
                &vertex,
                BooleanTolerance::new(KERNEL_EPSILON).boundary_residual(),
                BooleanTolerance::new(KERNEL_EPSILON),
                &mut emap,
            )
            .expect("recovered boundary projection should split the exact edge");

        assert!(matches!(kind, ParameterKind::Inner(_)));
        assert_eq!(vertex.point(), Point3::new(0.5, 0.0, 0.0));
        assert_eq!(store[0][0].len(), 2);
    }

    #[test]
    fn coarse_endpoint_candidates_must_belong_to_other_exact_carrier() {
        // The input SSI seed lies on z=0 but the unique nearby boundary edge
        // is actually on z=5e-7. Global Point::near and mesh search would
        // have incorrectly welded that boundary into the plane.
        let gap = 5.0e-7;
        for hint in [None, Some((0, 0))] {
            let old_front = Vertex::new(Point3::new(0.0, 0.0, gap));
            let old_back = Vertex::new(Point3::new(1.0, 0.0, gap));
            let edge = Edge::new_unchecked(
                &old_front,
                &old_back,
                Line(old_front.point(), old_back.point()),
            );
            let mut store = LoopsStore(vec![Loops(vec![BoundaryWire::new(
                vec![edge].into(),
                ShapesOpStatus::Unknown,
            )])]);
            let seed = Vertex::new(Point3::new(0.0, 0.0, 0.0));
            let mut edge_map = HashMap::default();
            assert!(
                store
                    .add_geom_vertex(
                        0,
                        BoundarySearchRequest {
                            hint,
                            surface_hint: None,
                            sampled_on_boundary_vertex: false,
                            nearest_tolerance: 1.0e-3,
                        },
                        &seed,
                        &Plane::xy(),
                        BooleanTolerance::new(1.0e-8),
                        &mut edge_map,
                    )
                    .is_none(),
                "neither a hinted nor a global coarse candidate proves opposite-carrier incidence"
            );
            assert_eq!(store[0][0].len(), 1);
            assert_eq!(store[0][0][0].absolute_front().id(), old_front.id());
            assert_eq!(old_front.point(), Point3::new(0.0, 0.0, gap));
            assert_eq!(seed.point(), Point3::new(0.0, 0.0, 0.0));
            assert!(edge_map.is_empty());
        }
    }

    #[test]
    fn coarse_endpoint_search_may_snap_to_proven_exact_carrier() {
        // A mesh seed may be off the carrier. Its exact boundary candidate,
        // however, lies on the other surface and is safe to canonicalize.
        let old_front = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let old_back = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(
            &old_front,
            &old_back,
            Line(old_front.point(), old_back.point()),
        );
        let mut store = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )])]);
        let seed = Vertex::new(Point3::new(0.0, 0.0, 5.0e-7));
        let mut edge_map = HashMap::default();
        assert!(
            store
                .add_geom_vertex(
                    0,
                    BoundarySearchRequest {
                        hint: Some((0, 0)),
                        surface_hint: None,
                        sampled_on_boundary_vertex: false,
                        nearest_tolerance: 1.0e-3,
                    },
                    &seed,
                    &Plane::xy(),
                    BooleanTolerance::new(1.0e-8),
                    &mut edge_map,
                )
                .is_some()
        );
        assert_eq!(seed.point(), old_front.point());
        assert_eq!(store[0][0][0].absolute_front().id(), seed.id());
        assert_eq!(store[0][0].len(), 1);
    }

    #[test]
    fn exact_geometry_resolves_boundary_endpoint_independently() {
        let front = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let old_back = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&front, &old_back, Line(front.point(), old_back.point()));
        let loops = Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )]);
        let mut store = LoopsStore(vec![loops]);
        let recovered = Vertex::new(old_back.point());
        let mut emap = HashMap::default();

        let inserted = store.add_geom_vertex(
            0,
            BoundarySearchRequest {
                hint: None,
                surface_hint: None,
                sampled_on_boundary_vertex: false,
                nearest_tolerance: 8.0 * KERNEL_EPSILON,
            },
            &recovered,
            &Plane::xy(),
            BooleanTolerance::new(KERNEL_EPSILON),
            &mut emap,
        );
        assert!(
            inserted.is_some(),
            "exact endpoint must be reclassified before topology mutation"
        );

        assert_eq!(store[0][0].len(), 1);
        assert!(store[0][0].vertex_iter().any(|vertex| vertex == recovered));
        assert!(store[0][0].vertex_iter().all(|vertex| vertex != old_back));
    }

    #[test]
    fn loop_boundary_search_uses_explicit_tessellation_candidate_budget() {
        let v0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let v1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&v0, &v1, Line(v0.point(), v1.point()));
        let loops = Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )]);
        let store = LoopsStore(vec![loops]);
        let point = Point3::new(0.5, 3.0e-4, 0.0);

        assert!(
            store
                .search_boundary_parameter(
                    0,
                    point,
                    8.0 * KERNEL_EPSILON,
                    BooleanTolerance::new(KERNEL_EPSILON)
                )
                .is_none()
        );
        let recovered = store.search_boundary_parameter(
            0,
            point,
            1.0e-3,
            BooleanTolerance::new(KERNEL_EPSILON),
        );
        assert!(
            recovered.is_some(),
            "mesh-error budget may discover a unique exact boundary candidate"
        );
        let (_, _, kind, projected) = recovered.unwrap_or((0, 0, ParameterKind::Front, None));
        assert!(matches!(kind, ParameterKind::Inner(_)));
        assert_eq!(projected, Some(Point3::new(0.5, 0.0, 0.0)));
    }

    #[test]
    fn loop_boundary_search_deduplicates_distinct_vertices_at_same_geometric_endpoint() {
        let a0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let a1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let b0 = Vertex::new(a0.point());
        let b1 = Vertex::new(a1.point());
        let edge_a = Edge::new_unchecked(&a0, &a1, Line(a0.point(), a1.point()));
        let edge_b = Edge::new_unchecked(&b0, &b1, Line(b0.point(), b1.point()));
        let loops = Loops(vec![BoundaryWire::new(
            vec![edge_a, edge_b].into(),
            ShapesOpStatus::Unknown,
        )]);
        let store = LoopsStore(vec![loops]);
        let point = Point3::new(0.0, 3.0e-4, 0.0);

        let recovered = store.search_boundary_parameter(
            0,
            point,
            1.0e-3,
            BooleanTolerance::new(KERNEL_EPSILON),
        );
        assert!(
            recovered.is_some(),
            "coincident endpoint copies are one geometric boundary locus"
        );
        let (_, _, kind, projected) = recovered.unwrap_or((0, 0, ParameterKind::Front, None));
        assert!(matches!(kind, ParameterKind::Front));
        assert_eq!(projected, Some(a0.point()));
    }

    #[test]
    fn loop_boundary_search_rejects_distinct_exact_edges_at_same_coordinate() {
        let horizontal_front = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let horizontal_back = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let vertical_front = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let vertical_back = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let horizontal = Edge::new_unchecked(
            &horizontal_front,
            &horizontal_back,
            Line(horizontal_front.point(), horizontal_back.point()),
        );
        let vertical = Edge::new_unchecked(
            &vertical_front,
            &vertical_back,
            Line(vertical_front.point(), vertical_back.point()),
        );
        let loops = Loops(vec![
            BoundaryWire::new(vec![horizontal].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![vertical].into(), ShapesOpStatus::Unknown),
        ]);
        let store = LoopsStore(vec![loops]);

        assert!(
            store
                .search_boundary_parameter(
                    0,
                    Point3::new(0.0, 0.0, 0.0),
                    1.0e-3,
                    BooleanTolerance::new(KERNEL_EPSILON)
                )
                .is_none()
        );
    }

    #[test]
    fn imprint_splits_all_proven_copies_of_one_boundary_edge() {
        let a0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let a1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let b0 = Vertex::new(a0.point());
        let b1 = Vertex::new(a1.point());
        let edge_a = Edge::new_unchecked(&a0, &a1, Line(a0.point(), a1.point()));
        let edge_b = Edge::new_unchecked(&b0, &b1, Line(b0.point(), b1.point()));
        let loops = Loops(vec![
            BoundaryWire::new(vec![edge_a].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![edge_b].into(), ShapesOpStatus::Unknown),
        ]);
        let mut store = LoopsStore(vec![loops]);
        let split = Vertex::new(Point3::new(0.5, 0.0, 0.0));
        let mut emap = HashMap::default();

        assert!(
            store
                .add_imprint_vertex(0, &split, BooleanTolerance::new(KERNEL_EPSILON), &mut emap)
                .is_some()
        );
        assert_eq!(store[0][0].len(), 2);
        assert_eq!(store[0][1].len(), 2);
        assert!(
            store[0]
                .iter()
                .all(|wire| wire.vertex_iter().any(|v| v == split))
        );
    }

    #[test]
    fn imprint_splits_full_edge_and_partitioned_subedge_on_same_locus() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let d = Vertex::new(Point3::new(3.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let c = Vertex::new(Point3::new(2.0, 0.0, 0.0));
        let full = Edge::new_unchecked(&a, &d, Line(a.point(), d.point()));
        let sub = Edge::new_unchecked(&b, &c, Line(b.point(), c.point()));
        let loops = Loops(vec![
            BoundaryWire::new(vec![full].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![sub].into(), ShapesOpStatus::Unknown),
        ]);
        let mut store = LoopsStore(vec![loops]);
        let split = Vertex::new(Point3::new(1.5, 0.0, 0.0));
        let mut emap = HashMap::default();

        assert!(
            store
                .add_imprint_vertex(0, &split, BooleanTolerance::new(KERNEL_EPSILON), &mut emap)
                .is_some()
        );
        assert_eq!(store[0][0].len(), 2);
        assert_eq!(store[0][1].len(), 2);
        assert!(
            store[0]
                .iter()
                .all(|wire| wire.vertex_iter().any(|v| v == split))
        );
    }

    #[test]
    fn imprint_does_not_split_nearby_distinct_edges_with_sub_epsilon_tolerance() {
        let gap = 5.0e-7;
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let c = Vertex::new(Point3::new(0.0, 0.0, gap));
        let d = Vertex::new(Point3::new(1.0, 0.0, gap));
        let edge0 = Edge::new_unchecked(&a, &b, Line(a.point(), b.point()));
        let edge1 = Edge::new_unchecked(&c, &d, Line(c.point(), d.point()));
        let loops = Loops(vec![
            BoundaryWire::new(vec![edge0].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![edge1].into(), ShapesOpStatus::Unknown),
        ]);
        let mut store = LoopsStore(vec![loops]);
        let split = Vertex::new(Point3::new(0.5, 0.0, 0.0));
        let mut edge_map = HashMap::default();

        assert!(
            store
                .add_imprint_vertex(0, &split, BooleanTolerance::new(1.0e-8), &mut edge_map)
                .is_some()
        );
        assert_eq!(store[0][0].len(), 2);
        assert_eq!(
            store[0][1].len(),
            1,
            "the parallel edge 5e-7 away must not be split or welded"
        );
        assert_eq!(store[0][1][0].absolute_front().id(), c.id());
        assert_eq!(store[0][1][0].absolute_back().id(), d.id());
    }

    #[test]
    fn imprint_rejects_distinct_crossing_boundary_edges() {
        let h0 = Vertex::new(Point3::new(-1.0, 0.0, 0.0));
        let h1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let v0 = Vertex::new(Point3::new(0.0, -1.0, 0.0));
        let v1 = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let horizontal = Edge::new_unchecked(&h0, &h1, Line(h0.point(), h1.point()));
        let vertical = Edge::new_unchecked(&v0, &v1, Line(v0.point(), v1.point()));
        let loops = Loops(vec![
            BoundaryWire::new(vec![horizontal].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![vertical].into(), ShapesOpStatus::Unknown),
        ]);
        let mut store = LoopsStore(vec![loops]);
        let split = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let mut emap = HashMap::default();

        assert!(
            store
                .add_imprint_vertex(0, &split, BooleanTolerance::new(KERNEL_EPSILON), &mut emap)
                .is_none()
        );
        assert_eq!(store[0][0].len(), 1);
        assert_eq!(store[0][1].len(), 1);
    }

    #[test]
    fn loop_boundary_search_deduplicates_inverse_use_of_same_edge() {
        let v0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let v1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&v0, &v1, Line(v0.point(), v1.point()));
        let loops = Loops(vec![BoundaryWire::new(
            vec![edge.clone(), edge.inverse()].into(),
            ShapesOpStatus::Unknown,
        )]);
        let store = LoopsStore(vec![loops]);
        let point = Point3::new(0.5, 1.125 * KERNEL_EPSILON, 0.0);

        assert!(
            store
                .search_boundary_parameter(
                    0,
                    point,
                    8.0 * KERNEL_EPSILON,
                    BooleanTolerance::new(KERNEL_EPSILON)
                )
                .is_some()
        );
    }

    #[test]
    fn loop_boundary_search_accepts_distinct_edges_at_one_shared_vertex() {
        let left = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let shared = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let right = Vertex::new(Point3::new(2.0, 0.0, 0.0));
        let edge_left = Edge::new_unchecked(&left, &shared, Line(left.point(), shared.point()));
        let edge_right = Edge::new_unchecked(&shared, &right, Line(shared.point(), right.point()));
        let loops = Loops(vec![BoundaryWire::new(
            vec![edge_left, edge_right].into(),
            ShapesOpStatus::Unknown,
        )]);
        let store = LoopsStore(vec![loops]);
        let point = Point3::new(1.0, 1.125 * KERNEL_EPSILON, 0.0);

        let (_, _, kind, projected) = store
            .search_boundary_parameter(
                0,
                point,
                8.0 * KERNEL_EPSILON,
                BooleanTolerance::new(KERNEL_EPSILON),
            )
            .expect("incident edges sharing one vertex are one boundary locus");

        assert!(matches!(kind, ParameterKind::Front | ParameterKind::Back));
        assert_eq!(projected, Some(shared.point()));
    }

    #[test]
    fn loop_boundary_search_rejects_ambiguous_bounded_nearest_projection() {
        let a0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let a1 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let b0 = Vertex::new(Point3::new(0.0, 2.25 * KERNEL_EPSILON, 0.0));
        let b1 = Vertex::new(Point3::new(1.0, 2.25 * KERNEL_EPSILON, 0.0));
        let edge_a = Edge::new_unchecked(&a0, &a1, Line(a0.point(), a1.point()));
        let edge_b = Edge::new_unchecked(&b0, &b1, Line(b0.point(), b1.point()));
        let loops = Loops(vec![
            BoundaryWire::new(vec![edge_a].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![edge_b].into(), ShapesOpStatus::Unknown),
        ]);
        let store = LoopsStore(vec![loops]);
        let point = Point3::new(0.5, 1.125 * KERNEL_EPSILON, 0.0);

        assert!(
            store
                .search_boundary_parameter(
                    0,
                    point,
                    8.0 * KERNEL_EPSILON,
                    BooleanTolerance::new(KERNEL_EPSILON)
                )
                .is_none()
        );
    }

    #[test]
    fn nearby_distinct_boundary_edges_cannot_pass_global_coincidence_epsilon() {
        let gap = 5.0e-7;
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let c = Vertex::new(Point3::new(0.0, 0.0, gap));
        let d = Vertex::new(Point3::new(1.0, 0.0, gap));
        let edge0 = Edge::new_unchecked(&a, &b, Line(a.point(), b.point()));
        let edge1 = Edge::new_unchecked(&c, &d, Line(c.point(), d.point()));
        let store = LoopsStore(vec![Loops(vec![
            BoundaryWire::new(vec![edge0].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![edge1].into(), ShapesOpStatus::Unknown),
        ])]);
        let query = Point3::new(0.5, 0.0, gap / 2.0);
        let tolerances = BooleanTolerance::new(1.0e-8);
        // Both are plausible nearest-search candidates. Neither is exact,
        // and they do not constitute one topological locus at 1e-8.
        assert!(
            store
                .search_boundary_parameter(0, query, 1.0e-3, tolerances)
                .is_none(),
            "two globally-near but operation-distinct trim edges are ambiguous"
        );
    }

    #[test]
    fn sampled_endpoint_selects_unique_exact_vertex_on_opposite_surface() {
        let near = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let far = Vertex::new(Point3::new(1.0, 0.0003, 0.0));
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(2.0, 0.0003, 0.0));
        let edge0 = Edge::new_unchecked(&a, &near, Line(a.point(), near.point()));
        let edge1 = Edge::new_unchecked(&far, &b, Line(far.point(), b.point()));
        let loops = Loops(vec![
            BoundaryWire::new(vec![edge0].into(), ShapesOpStatus::Unknown),
            BoundaryWire::new(vec![edge1].into(), ShapesOpStatus::Unknown),
        ]);
        let store = LoopsStore(vec![loops]);
        let selected = store
            .supported_boundary_vertex(
                0,
                Point3::new(1.0, 0.00002, 0.0),
                0.001,
                BooleanTolerance::new(KERNEL_EPSILON),
                &Plane::xy(),
                None,
            )
            .expect("one supported exact vertex is decisively nearer");
        assert_eq!(selected.len(), 1);
        assert_eq!(selected[0].id(), near.id());
    }

    #[test]
    fn sampled_endpoint_rejects_ambiguous_or_unsupported_exact_vertices() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(0.0, 0.000_012, 0.0));
        let far0 = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let far1 = Vertex::new(Point3::new(1.0, 0.000_012, 0.0));
        let loops = Loops(vec![
            BoundaryWire::new(
                vec![Edge::new_unchecked(
                    &a,
                    &far0,
                    Line(a.point(), far0.point()),
                )]
                .into(),
                ShapesOpStatus::Unknown,
            ),
            BoundaryWire::new(
                vec![Edge::new_unchecked(
                    &b,
                    &far1,
                    Line(b.point(), far1.point()),
                )]
                .into(),
                ShapesOpStatus::Unknown,
            ),
        ]);
        let store = LoopsStore(vec![loops]);
        assert!(
            store
                .supported_boundary_vertex(
                    0,
                    Point3::new(0.0, 0.000_006, 0.0),
                    0.001,
                    BooleanTolerance::new(KERNEL_EPSILON),
                    &Plane::xy(),
                    None,
                )
                .is_none(),
            "two similarly close distinct vertices are ambiguous"
        );

        let lifted = LoopsStore(vec![Loops(vec![BoundaryWire::new(
            vec![Edge::new_unchecked(
                &Vertex::new(Point3::new(0.0, 0.0, 0.02)),
                &Vertex::new(Point3::new(1.0, 0.0, 0.02)),
                Line(Point3::new(0.0, 0.0, 0.02), Point3::new(1.0, 0.0, 0.02)),
            )]
            .into(),
            ShapesOpStatus::Unknown,
        )])]);
        assert!(
            lifted
                .supported_boundary_vertex(
                    0,
                    Point3::new(0.0, 0.0, 0.02),
                    0.001,
                    BooleanTolerance::new(KERNEL_EPSILON),
                    &Plane::xy(),
                    None,
                )
                .is_none(),
            "vertex off opposite carrier cannot be reused"
        );
    }

    #[test]
    fn cross_face_stitch_respects_sub_epsilon_numerical_length() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&a, &b, Line(a.point(), b.point()));
        let lhs = Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )]);
        let rhs = Loops(Vec::new());
        let near = Point3::new(0.0, 0.0, 5.0e-7);
        assert_eq!(
            unique_nearby_loop_point(&lhs, &rhs, near, BooleanTolerance::new(1.0e-8)),
            None,
            "a tight Boolean may not canonicalize different endpoints"
        );
        assert_eq!(
            unique_nearby_loop_point(&lhs, &rhs, near, BooleanTolerance::new(1.0e-6)),
            Some(a.point()),
            "a larger numerical budget admits the same candidate"
        );
    }

    #[test]
    fn cross_face_endpoint_stitch_rejects_model_scale_nearby_topology() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let edge = Edge::new_unchecked(&a, &b, Line(a.point(), b.point()));
        let lhs = Loops(vec![BoundaryWire::new(
            vec![edge].into(),
            ShapesOpStatus::Unknown,
        )]);
        let rhs = Loops(Vec::new());

        let kernel_near = Point3::new(0.0, 0.0, 4.0 * KERNEL_EPSILON);
        assert_eq!(
            unique_nearby_loop_point(
                &lhs,
                &rhs,
                kernel_near,
                BooleanTolerance::new(KERNEL_EPSILON)
            ),
            Some(a.point())
        );

        // A loose user-facing modeling budget must never scale this kernel-level
        // stitch envelope: z=0.8 and z=1.0 topology remain distinct endpoints.
        let model_scale_distinct = Point3::new(0.0, 0.0, 0.2);
        assert!(
            unique_nearby_loop_point(
                &lhs,
                &rhs,
                model_scale_distinct,
                BooleanTolerance::new(KERNEL_EPSILON)
            )
            .is_none()
        );
    }

    #[test]
    fn planar_partition_ignores_edge_touching_neighbor() {
        fn rectangle(x0: f64, x1: f64) -> PolygonMesh {
            PolygonMesh::new(
                StandardAttributes {
                    positions: vec![
                        Point3::new(x0, 0.0, 0.0),
                        Point3::new(x1, 0.0, 0.0),
                        Point3::new(x1, 1.0, 0.0),
                        Point3::new(x0, 1.0, 0.0),
                    ],
                    ..Default::default()
                },
                Faces::from_iter(vec![[0, 1, 2], [0, 2, 3]]),
            )
            .expect("fixture mesh is valid")
        }

        let target = rectangle(0.0, 2.0);
        let polygons = [
            Some(rectangle(0.0, 1.0)),
            Some(rectangle(1.0, 2.0)),
            // This face shares x=2 with the target but contributes no target area.
            Some(rectangle(2.0, 3.0)),
        ];
        let fragments = PlanarMesh::from_polygons(&polygons, 1.0e-6);

        assert!(
            single_face_matches_planar_partition(
                &PlanarMesh::new(&target, 1.0e-6),
                &fragments,
                1.0e-6
            )
            .ok()
            .flatten()
            .is_some()
        );
    }

    #[test]
    fn add_edge_prefers_same_sibling_wire_for_shared_endpoint() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(0.0, -1.0, 0.0));
        let c = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let d = Vertex::new(Point3::new(1.0, 1.0, 0.0));
        let e = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let f = Vertex::new(Point3::new(1.0, -1.0, 0.0));
        let line = |front: &Vertex<Point3>, back: &Vertex<Point3>| {
            Edge::new_unchecked(front, back, Line(front.point(), back.point()))
        };

        // C belongs to both sibling regions, while B belongs only to the lower
        // region. The incoming B->C divider must therefore split the lower
        // sibling rather than merging the two siblings through C.
        let upper = BoundaryWire::new(
            vec![line(&c, &d), line(&d, &e), line(&e, &a), line(&a, &c)].into(),
            ShapesOpStatus::Or,
        );
        let lower = BoundaryWire::new(
            vec![line(&a, &b), line(&b, &f), line(&f, &c), line(&c, &a)].into(),
            ShapesOpStatus::And,
        );
        let mut loops = Loops(vec![upper, lower]);
        let incoming = line(&b, &c);

        let _ = loops.add_edge(
            incoming,
            ShapesOpStatus::And,
            false,
            BooleanTolerance::new(KERNEL_EPSILON),
        );

        // The operation must split the lower sibling into the two triangles
        // A-B-C and B-F-C without merging the upper A-C-D-E region.
        assert_eq!(loops.len(), 3, "one sibling region should split into two");
        assert!(
            loops
                .iter()
                .all(|wire| wire.is_closed() && wire.is_simple())
        );

        let has = |wire: &BoundaryWire<_, _>, vertex: &Vertex<Point3>| {
            wire.vertex_iter().any(|item| item == *vertex)
        };
        let upper = loops
            .iter()
            .find(|wire| has(wire, &d) || has(wire, &e))
            .expect("upper sibling must survive");
        assert_eq!(upper.status(), ShapesOpStatus::Or);
        assert!(has(upper, &a) && has(upper, &c));
        assert!(!has(upper, &b) && !has(upper, &f));

        let lower_pieces = loops
            .iter()
            .filter(|wire| has(wire, &b) && has(wire, &c))
            .collect::<Vec<_>>();
        assert_eq!(lower_pieces.len(), 2);
        assert!(lower_pieces.iter().any(|wire| has(wire, &a)));
        assert!(lower_pieces.iter().any(|wire| has(wire, &f)));
    }

    #[test]
    fn shared_endpoint_reuse_preserves_distinct_lens_boundary() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let straight = Edge::new_unchecked(&a, &b, PolylineCurve(vec![a.point(), b.point()]));
        let bowed = Edge::new_unchecked(
            &b,
            &a,
            PolylineCurve(vec![b.point(), Point3::new(0.5, 0.01, 0.0), a.point()]),
        );
        let incoming = Edge::new_unchecked(
            &a,
            &b,
            PolylineCurve(vec![a.point(), Point3::new(0.2, 0.0, 0.0), b.point()]),
        );
        let mut loops = Loops(vec![BoundaryWire::new(
            vec![straight, bowed.clone()].into(),
            ShapesOpStatus::Or,
        )]);
        assert!(loops.reuse_coincident_edge(&incoming, BooleanTolerance::new(1.0e-6)));
        assert_eq!(loops[0][0].id(), incoming.id());
        assert_eq!(
            loops[0][1].id(),
            bowed.id(),
            "a distinct lens must survive reuse of its other boundary"
        );
        assert!(loops[0].is_closed());
    }

    #[test]
    fn imprint_reuses_wiggled_same_edge_within_explicit_boolean_tolerance() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let c = Vertex::new(Point3::new(1.0, 1.0, 0.0));
        let d = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let smooth = Edge::new_unchecked(
            &a,
            &b,
            PolylineCurve(vec![
                a.point(),
                Point3::new(0.25, 0.0, 0.0),
                Point3::new(0.5, 0.0, 0.0),
                Point3::new(0.75, 0.0, 0.0),
                b.point(),
            ]),
        );
        let line = |front: &Vertex<Point3>, back: &Vertex<Point3>| {
            Edge::new_unchecked(
                front,
                back,
                PolylineCurve(vec![front.point(), back.point()]),
            )
        };
        let mut loops = Loops(vec![BoundaryWire::new(
            vec![smooth.clone(), line(&b, &c), line(&c, &d), line(&d, &a)].into(),
            ShapesOpStatus::Or,
        )]);
        let a2 = Vertex::new(Point3::new(2.0e-7, 1.0e-7, 0.0));
        let b2 = Vertex::new(Point3::new(1.0 + 3.0e-7, 2.0e-7, 0.0));
        let incoming = Edge::new_unchecked(
            &a2,
            &b2,
            PolylineCurve(vec![
                a2.point(),
                Point3::new(0.25, -4.0e-7, 0.0),
                Point3::new(0.5, 2.0e-6, 0.0),
                Point3::new(0.75, -5.0e-7, 0.0),
                b2.point(),
            ]),
        );
        assert!(
            loops.reuse_imprinted_coincident_edge(&incoming, 1.0e-5),
            "a tolerance-supported coincident source edge must be reused"
        );
        assert_eq!(loops.len(), 1);
        assert_eq!(loops[0].len(), 4);
        assert!(
            loops[0].iter().any(|edge| edge.id() == incoming.id()),
            "the existing target uses must share the canonical incoming EdgeId"
        );
        assert!(
            !Loops(vec![BoundaryWire::new(
                vec![smooth, line(&b, &c), line(&c, &d), line(&d, &a)].into(),
                ShapesOpStatus::Or,
            )])
            .reuse_imprinted_coincident_edge(&incoming, 1.0e-6),
            "the same noise is distinguishable under a tighter Boolean tolerance"
        );
    }

    #[test]
    fn imprint_coincidence_does_not_require_matching_curve_parameters() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let existing = Edge::new_unchecked(
            &a,
            &b,
            PolylineCurve(vec![
                a.point(),
                Point3::new(0.25, 0.0, 0.0),
                Point3::new(0.5, 0.0, 0.0),
                Point3::new(0.75, 0.0, 0.0),
                b.point(),
            ]),
        );
        let incoming = Edge::new_unchecked(
            &a,
            &b,
            PolylineCurve(vec![
                a.point(),
                Point3::new(0.02, 0.0, 0.0),
                Point3::new(0.11, 0.0, 0.0),
                Point3::new(0.42, 0.0, 0.0),
                Point3::new(0.93, 0.0, 0.0),
                b.point(),
            ]),
        );
        let mut loops = Loops(vec![BoundaryWire::new(
            vec![existing].into(),
            ShapesOpStatus::Unknown,
        )]);
        assert!(
            loops.reuse_imprinted_coincident_edge(&incoming, 1.0e-6),
            "spatially identical curves with unrelated knot parameters must share an imprint edge"
        );
        assert_eq!(loops[0][0].id(), incoming.id());
    }

    #[test]
    fn imprint_keeps_real_thin_lenses_and_matching_endpoints_with_distinct_paths() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let start = Edge::new_unchecked(&a, &b, PolylineCurve(vec![a.point(), b.point()]));
        let candidate = |offsets: &[f64]| {
            Edge::new_unchecked(
                &a,
                &b,
                PolylineCurve(
                    offsets
                        .iter()
                        .enumerate()
                        .map(|(index, &y)| {
                            Point3::new(
                                monstertruck_core::scalar::exact_usize_to_f64(index)
                                    .expect("fixture integer is exactly representable")
                                    / monstertruck_core::scalar::exact_usize_to_f64(
                                        offsets.len() - 1,
                                    )
                                    .expect("fixture integer is exactly representable"),
                                y,
                                0.0,
                            )
                        })
                        .collect(),
                ),
            )
        };
        let mut existing = Loops(vec![BoundaryWire::new(
            vec![start].into(),
            ShapesOpStatus::Unknown,
        )]);
        assert!(
            !existing.reuse_imprinted_coincident_edge(&candidate(&[0.0, 5.0e-5, 0.0]), 1.0e-5,),
            "a nonzero thin lens beyond requested tolerance cannot collapse"
        );
        assert!(
            !existing.reuse_imprinted_coincident_edge(
                &candidate(&[0.0, 4.0e-5, 0.0, -4.0e-5, 0.0]),
                1.0e-5,
            ),
            "matching endpoints and midpoint must not hide a distinct path"
        );
    }

    #[test]
    fn partitioned_coincident_path_is_already_imprinted() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let c = Vertex::new(Point3::new(2.0, 0.0, 0.0));
        let d = Vertex::new(Point3::new(3.0, 0.0, 0.0));
        let e = Vertex::new(Point3::new(3.0, 1.0, 0.0));
        let f = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let wire = BoundaryWire::new(
            vec![
                Edge::new_unchecked(&a, &b, Line(a.point(), b.point())),
                Edge::new_unchecked(&b, &c, Line(b.point(), c.point())),
                Edge::new_unchecked(&c, &d, Line(c.point(), d.point())),
                Edge::new_unchecked(&d, &e, Line(d.point(), e.point())),
                Edge::new_unchecked(&e, &f, Line(e.point(), f.point())),
                Edge::new_unchecked(&f, &a, Line(f.point(), a.point())),
            ]
            .into(),
            ShapesOpStatus::Or,
        );
        let loops = Loops(vec![wire]);
        let incoming = Edge::new_unchecked(&a, &d, Line(a.point(), d.point()));

        assert!(loops.has_partitioned_coincident_path(
            &incoming,
            BooleanTolerance::new(DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length),
        ));
    }

    #[test]
    fn single_coincident_edge_still_uses_edge_id_canonicalization_path() {
        let a = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let d = Vertex::new(Point3::new(3.0, 0.0, 0.0));
        let e = Vertex::new(Point3::new(3.0, 1.0, 0.0));
        let f = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let wire = BoundaryWire::new(
            vec![
                Edge::new_unchecked(&a, &d, Line(a.point(), d.point())),
                Edge::new_unchecked(&d, &e, Line(d.point(), e.point())),
                Edge::new_unchecked(&e, &f, Line(e.point(), f.point())),
                Edge::new_unchecked(&f, &a, Line(f.point(), a.point())),
            ]
            .into(),
            ShapesOpStatus::Or,
        );
        let loops = Loops(vec![wire]);
        let incoming = Edge::new_unchecked(&a, &d, Line(a.point(), d.point()));

        assert!(!loops.has_partitioned_coincident_path(
            &incoming,
            BooleanTolerance::new(DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length),
        ));
    }

    #[test]
    fn tangent_boundary_projection_rejects_distinct_sub_epsilon_supports() {
        // This line and plane are parallel and genuinely 5e-7 apart.
        // Their projections coincide only if the caller explicitly permits
        // that much exact support error. A singular tangent update cannot
        // serve as an alternative proof of incidence.
        let z = 5.0e-7;
        let line = Line(Point3::new(0.0, 0.0, z), Point3::new(1.0, 0.0, z));
        let seed = Point3::new(0.5, 0.0, z);
        assert!(
            curve_surface_projection(
                &line,
                None,
                &Plane::xy(),
                None,
                seed,
                BooleanTolerance::new(1.0e-8),
                100,
            )
            .is_none(),
            "the exact supports are distinct at 1e-8 numerical length"
        );
        assert!(
            curve_surface_projection(
                &line,
                None,
                &Plane::xy(),
                None,
                seed,
                BooleanTolerance::new(1.0e-6),
                100,
            )
            .is_some(),
            "the same projected pair may pass a deliberately wider budget"
        );
    }

    #[test]
    fn transverse_boundary_projection_refines_a_weldable_seed() {
        let line = Line(Point3::new(0.0, 0.0, -1.0), Point3::new(1.0, 0.0, 1.0));
        let seed = line.evaluate(0.5 + 2e-7);
        let (point, parameter, _) = curve_surface_projection(
            &line,
            None,
            &Plane::xy(),
            None,
            seed,
            BooleanTolerance::new(1e-6),
            100,
        )
        .expect("transverse intersection");
        assert!(point.z.abs() < 1e-14);
        assert!((parameter - 0.5).abs() < 1e-14);
    }

    #[test]
    fn curve_surface_projection_does_not_follow_a_remote_shallow_crossing() {
        let line = Line(Point3::origin(), Point3::new(1.0, 0.0, 0.001));
        let plane = Plane::xy();
        let tolerances = BooleanTolerance::new(1.0e-6);
        // Both nearest carrier points lie in the mesh error tube, but the
        // actual intersection is far outside the local discovery radius.
        assert!(
            curve_surface_projection(
                &line,
                Some(0.5),
                &plane,
                None,
                line.evaluate(0.5),
                tolerances,
                100,
            )
            .is_none()
        );

        // The same shallow intersection must remain recoverable when the
        // original boundary seed actually locates it.
        let (point, parameter, _) = curve_surface_projection(
            &line,
            Some(0.0005),
            &plane,
            None,
            line.evaluate(0.0005),
            tolerances,
            100,
        )
        .expect("local transverse crossing");
        assert!(point.distance(Point3::origin()) < 1.0e-12);
        assert!(parameter.abs() < 1.0e-12);
    }

    #[test]
    fn curve_surface_projection_accepts_agreeing_tangent_projections() {
        let line = Line(Point3::new(1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0));
        let sphere = Sphere::new(Point3::origin(), 1.0);
        let seed = Point3::new(1.5f64.mul_add(KERNEL_EPSILON, 1.0), 0.0, 0.0);

        let (point, parameter, _) = curve_surface_projection(
            &line,
            None,
            &sphere,
            None,
            seed,
            BooleanTolerance::new(KERNEL_EPSILON),
            100,
        )
        .expect("agreeing exact projections should resolve a tangent SSI seed");

        assert!(point.near(&Point3::new(1.0, 0.0, 0.0)));
        assert!((parameter - 0.5).abs() <= KERNEL_EPSILON);
        assert!(sphere.include(point));
    }
}
