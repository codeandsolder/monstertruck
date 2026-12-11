//! Face division for the classic Boolean backend.
//!
//! The implementation descends from the published 0.3.2 kernel, but split regions
//! are now arranged by geometric nesting rather than status/shared-vertex cases.
//! Intermediate regions remain `FaceFragment`s until compressed-topology repair and
//! extraction establish valid [`Face`] invariants.

use super::faces_classification::{FacesClassification, cancel_retraced_edge_uses};
use super::loops_store::{BoundaryWire, Loops, LoopsStore, ShapesOpStatus};
use super::tolerance::BooleanTolerance;
use monstertruck_core::{scalar::lift_periodic_parameter, tolerance::DEFAULT_NUMERICAL_TOLERANCES};
use monstertruck_geometry::prelude::{AnalyticSurfaceKind, TryIntoAnalyticSurfaceKind};
use monstertruck_meshing::prelude::*;
use monstertruck_topology::{EdgeId, Face, Shell, Wire};
use rustc_hash::FxHashMap as HashMap;
use std::ops::Deref;

fn project_to_parameter<S>(
    surface: &S,
    point: Point3,
    hint: Option<Point2>,
    tol: f64,
) -> Option<Point2>
where
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let hint = hint.map(|uv| (uv.x, uv.y));
    let accept_nearest = |mut parameter: (f64, f64)| {
        // Even a successful unhinted retry must continue the same
        // periodic chart. Inverse implementations need not return the
        // spelling nearest a hint.
        if let Some((u, v)) = hint {
            if let Some(period) = surface.period_u() {
                parameter.0 = lift_periodic_parameter(parameter.0, u, period);
            }
            if let Some(period) = surface.period_v() {
                parameter.1 = lift_periodic_parameter(parameter.1, v, period);
            }
        }
        let projected = surface.evaluate(parameter.0, parameter.1);
        (projected.distance2(point).sqrt() <= tol).then(|| parameter.into())
    };

    if let Some(parameter) = surface
        .search_parameter(point, hint, 100)
        .and_then(accept_nearest)
    {
        return Some(parameter);
    }
    if let Some(parameter) = surface.search_nearest_parameter(point, hint, 100)
        && let Some(parameter) = accept_nearest(parameter)
    {
        return Some(parameter);
    }

    if hint.is_some() {
        if let Some(parameter) = surface
            .search_parameter(point, None, 100)
            .and_then(accept_nearest)
        {
            return Some(parameter);
        }
        if let Some(parameter) = surface.search_nearest_parameter(point, None, 100)
            && let Some(parameter) = accept_nearest(parameter)
        {
            return Some(parameter);
        }
    }

    None
}

pub(super) fn create_parameter_boundary_on_surface<C, S>(
    surface: &S,
    wire: &Wire<Point3, C>,
    sampled_wire: Option<&Wire<Point3, PolylineCurve<Point3>>>,
    polys: &mut HashMap<EdgeId<C>, PolylineCurve<Point3>>,
    tol: f64,
) -> Option<PolylineCurve<Point2>>
where
    C: BoundedCurve<Point = Point3> + ParameterDivision1D<Point = Point3> + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let sampling_tol = BooleanTolerance::new(tol).mesh_seed;
    let projection_tol = if sampled_wire.is_some() {
        sampling_tol
    } else {
        tol
    };
    let pt = wire.front_vertex()?.point();
    let p = project_to_parameter(surface, pt, None, projection_tol)?;
    let mut vec = vec![p];
    if let Some(sampled) = sampled_wire {
        for edge in sampled {
            let poly = edge.curve();
            let mut previous = vec.last().copied()?;
            let mut project = |q: &Point3| -> Option<Point2> {
                previous = project_to_parameter(surface, *q, Some(previous), sampling_tol)?;
                Some(previous)
            };
            let mut add = if edge.orientation() {
                poly.iter()
                    .skip(1)
                    .map(&mut project)
                    .collect::<Option<Vec<_>>>()?
            } else {
                poly.iter()
                    .rev()
                    .skip(1)
                    .map(&mut project)
                    .collect::<Option<Vec<_>>>()?
            };
            vec.append(&mut add);
        }
        return Some(PolylineCurve(vec));
    }

    for edge in wire {
        let curve = edge.curve();
        let poly = polys.entry(edge.id()).or_insert_with(|| {
            PolylineCurve(
                curve
                    .parameter_division(curve.range_tuple(), sampling_tol)
                    .1,
            )
        });
        // The exact curve endpoints, not independently sampled SSI leader
        // points, must agree with the topological vertices. The guide may
        // depart from the exact curve within the mesh sampling budget even
        // though the vertices remain correct to numerical precision.
        // Validate the two contracts separately before anchoring this walk.
        let (sampled_front, sampled_back) = if edge.orientation() {
            (poly.first()?, poly.last()?)
        } else {
            (poly.last()?, poly.first()?)
        };
        let (t0, t1) = curve.range_tuple();
        let (exact_front, exact_back) = if edge.orientation() {
            (curve.evaluate(t0), curve.evaluate(t1))
        } else {
            (curve.evaluate(t1), curve.evaluate(t0))
        };
        let endpoint_tol = DEFAULT_NUMERICAL_TOLERANCES.boolean_curve_endpoint_factor * tol;
        // The curve's parameter division is only a sampled approximation,
        // notably for SSI guides. Prove the exact curve endpoint agrees with
        // the topological vertex at numerical precision, and *independently*
        // prove the sampled point approximates that exact curve within the
        // tessellation budget. Never promote a sampled endpoint to exact
        // topological evidence.
        if exact_front.distance(edge.front().point()) > endpoint_tol
            || exact_back.distance(edge.back().point()) > endpoint_tol
            || sampled_front.distance(exact_front) > sampling_tol
            || sampled_back.distance(exact_back) > sampling_tol
        {
            return None;
        }
        let mut world_walk = if edge.orientation() {
            poly.iter().skip(1).copied().collect::<Vec<_>>()
        } else {
            poly.iter().rev().skip(1).copied().collect::<Vec<_>>()
        };
        *world_walk.last_mut()? = edge.back().point();
        let mut previous = vec.last().copied()?;
        let mut project = |q: &Point3| -> Option<Point2> {
            previous = project_to_parameter(surface, *q, Some(previous), tol)?;
            Some(previous)
        };
        let mut add = world_walk
            .iter()
            .map(&mut project)
            .collect::<Option<Vec<_>>>()?;
        vec.append(&mut add);
    }
    Some(PolylineCurve(vec))
}

fn create_parameter_boundary<C, S>(
    face: &Face<Point3, C, S>,
    wire: &Wire<Point3, C>,
    sampled_wire: Option<&Wire<Point3, PolylineCurve<Point3>>>,
    polys: &mut HashMap<EdgeId<C>, PolylineCurve<Point3>>,
    tol: f64,
) -> Option<PolylineCurve<Point2>>
where
    C: BoundedCurve<Point = Point3> + ParameterDivision1D<Point = Point3> + Clone,
    S: Clone
        + ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    create_parameter_boundary_on_surface(&face.surface(), wire, sampled_wire, polys, tol)
}

#[derive(Clone, Debug)]
struct WireChunk<'a, C> {
    poly: PolylineCurve<Point2>,
    wire: &'a BoundaryWire<Point3, C>,
    reverse_for_face: bool,
}

#[derive(Clone, Debug)]
struct FaceFragment<C, S> {
    wires: Vec<Wire<Point3, C>>,
    surface: S,
    orientation: bool,
    witness_parameters: Vec<Point2>,
}

#[cfg(test)]
impl<C: Clone, S> FaceFragment<C, S> {
    fn boundaries(&self) -> Vec<Wire<Point3, C>> {
        if self.orientation {
            self.wires.clone()
        } else {
            self.wires.iter().map(Wire::inverse).collect()
        }
    }
}

fn polyline_interior_candidates(poly: &PolylineCurve<Point2>) -> Vec<Point2> {
    let area = polyline_signed_area(poly);
    if area.abs() <= polyline_area_epsilon(poly) {
        return Vec::new();
    }
    let mut domain = poly.clone();
    if area < 0.0 {
        domain.invert();
    }
    let points = &poly.0;
    if points.len() < 2 {
        return Vec::new();
    }
    let (mut min_x, mut max_x, mut min_y, mut max_y) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for point in points {
        min_x = min_x.min(point.x);
        max_x = max_x.max(point.x);
        min_y = min_y.min(point.y);
        max_y = max_y.max(point.y);
    }
    let scale = (max_x - min_x).abs().max((max_y - min_y).abs());
    if !scale.is_finite() || scale <= f64::EPSILON {
        return Vec::new();
    }
    let mut candidates = Vec::new();
    for index in 0..points.len() {
        let a = points[index];
        let b = points[(index + 1) % points.len()];
        let edge = b - a;
        let length = edge.magnitude();
        if length <= f64::EPSILON {
            continue;
        }
        let left = Vector2::new(-edge.y, edge.x) / length;
        let inward = if area > 0.0 { left } else { -left };
        let midpoint = a.midpoint(b);
        // Prefer an interior witness with enough clearance to survive
        // downstream mesh/ray tolerance. Very thin true regions still fall
        // back to progressively smaller offsets.
        for relative in DEFAULT_NUMERICAL_TOLERANCES.boolean_interior_witness_insets {
            let distance = (scale * relative).min(length * 0.125);
            let candidate = midpoint + inward * distance;
            if domain.include(candidate) {
                candidates.push(candidate);
                break;
            }
        }
    }
    candidates
}

fn strict_interior_point(poly: &PolylineCurve<Point2>) -> Option<Point2> {
    polyline_interior_candidates(poly).into_iter().next()
}

fn split_non_simple_wire<P: Clone, C: Clone>(wire: &Wire<P, C>) -> Vec<Wire<P, C>> {
    let mut pending = vec![wire.iter().cloned().collect::<Vec<_>>()];
    let mut simple = Vec::new();
    while let Some(edges) = pending.pop() {
        if edges.len() < 2 {
            continue;
        }
        let starts = edges
            .iter()
            .map(|edge| edge.front().id())
            .collect::<Vec<_>>();
        let mut seen = HashMap::default();
        let revisit = starts
            .iter()
            .enumerate()
            .find_map(|(j, vertex)| seen.insert(*vertex, j).map(|i| (i, j)));
        let Some((i, j)) = revisit else {
            simple.push(Wire::from(edges));
            continue;
        };
        let sub = edges[i..j].to_vec();
        let outer = edges[..i]
            .iter()
            .chain(edges[j..].iter())
            .cloned()
            .collect::<Vec<_>>();
        if sub.len() >= 2 {
            pending.push(sub);
        }
        if outer.len() >= 2 {
            pending.push(outer);
        }
    }
    simple
}

// Keep the classifier's strongest independent witnesses, not a large
// collection of nearby points with correlated numerical error.
const MAX_REGION_WITNESSES: usize = 9;

/// Midrange of the continuous parameter walk, not its first sample or
/// arithmetic mean (which depends on tessellation density).
fn parameter_midrange(poly: &PolylineCurve<Point2>, axis: usize) -> Option<f64> {
    let (lo, hi) =
        poly.iter()
            .try_fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), point| {
                let value = point[axis];
                value.is_finite().then_some((lo.min(value), hi.max(value)))
            })?;
    (!poly.is_empty()).then_some(lo.midpoint(hi))
}

/// All contours of one bounded face must inhabit one lift of its periodic
/// chart. Lifting only successive samples is insufficient: a hole or an
/// imprinted disk may start on a different spelling of the same angle.
/// Translate the complete walk by an integral period, preserving winding,
/// segment lengths and source edge identities.
fn align_periodic_contour(
    poly: &mut PolylineCurve<Point2>,
    reference: &PolylineCurve<Point2>,
    periods: [Option<f64>; 2],
) -> Option<()> {
    for (axis, period) in periods.into_iter().enumerate() {
        let Some(period) = period else { continue };
        if !period.is_finite() || period <= 0.0 {
            return None;
        }
        let center = parameter_midrange(poly, axis)?;
        let target = parameter_midrange(reference, axis)?;
        let turns = ((target - center) / period).round();
        if !turns.is_finite() {
            return None;
        }
        if turns != 0.0 {
            for uv in poly.iter_mut() {
                uv[axis] = turns.mul_add(period, uv[axis]);
                if !uv[axis].is_finite() {
                    return None;
                }
            }
        }
    }
    Some(())
}

pub(super) fn sample_points_on_region<C, S>(
    boundaries: &[Wire<Point3, C>],
    surface: &S,
    tol: f64,
) -> Option<Vec<Point3>>
where
    C: BoundedCurve<Point = Point3> + ParameterDivision1D<Point = Point3> + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let points = sample_parameters_on_region(boundaries, surface, tol)?
        .into_iter()
        .map(|uv| surface.evaluate(uv.x, uv.y))
        .collect();
    Some(points)
}

pub(super) fn sample_parameters_on_region<C, S>(
    boundaries: &[Wire<Point3, C>],
    surface: &S,
    tol: f64,
) -> Option<Vec<Point2>>
where
    C: BoundedCurve<Point = Point3> + ParameterDivision1D<Point = Point3> + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let mut polys = HashMap::default();
    let mut parameter_loops = boundaries
        .iter()
        .flat_map(split_non_simple_wire)
        .map(|wire| create_parameter_boundary_on_surface(surface, &wire, None, &mut polys, tol))
        .collect::<Option<Vec<_>>>()?;
    let periods = [surface.period_u(), surface.period_v()];
    if periods.iter().any(Option::is_some) {
        let reference = parameter_loops
            .iter()
            .max_by(|a, b| {
                polyline_signed_area(a)
                    .abs()
                    .total_cmp(&polyline_signed_area(b).abs())
            })?
            .clone();
        for poly in &mut parameter_loops {
            align_periodic_contour(poly, &reference, periods)?;
        }
    }
    let parameters = sample_parameters_in_region(&parameter_loops);
    (!parameters.is_empty()).then_some(parameters)
}

/// Sample the actual oriented arrangement cell in its already established
/// chart. A clockwise hole is not a positive polygon: its boundary must
/// subtract winding, and candidates on its material side point outward.
/// This also handles thin regions between nearly coincident contours.
fn sample_parameters_in_region(parameter_loops: &[PolylineCurve<Point2>]) -> Vec<Point2> {
    let mut points = Vec::<[f64; 2]>::new();
    let mut rings = Vec::new();
    for poly in parameter_loops {
        if polyline_signed_area(poly).abs() <= polyline_area_epsilon(poly) {
            continue;
        }
        let start = points.len();
        let mut previous = None;
        for &point in poly.iter() {
            if previous == Some(point) {
                continue;
            }
            previous = Some(point);
            points.push([point.x, point.y]);
        }
        if points.len() > start + 1 && points[start] == points[points.len() - 1] {
            points.pop();
        }
        if points.len() < start + 3 {
            points.truncate(start);
            continue;
        }
        rings.push((start..points.len()).collect::<Vec<_>>());
    }
    if rings.is_empty() || points.iter().flatten().any(|value| !value.is_finite()) {
        return Vec::new();
    }
    let inside = |point: Point2| {
        monstertruck_planar::domain::oriented_winding(&points, &rings, [point.x, point.y])
            .is_some_and(|winding| winding > 0)
    };
    let extent = points.iter().fold(
        ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
        |(lo, hi), point| {
            (
                std::array::from_fn(|i| lo[i].min(point[i])),
                std::array::from_fn(|i| hi[i].max(point[i])),
            )
        },
    );
    let scale = (extent.1[0] - extent.0[0]).max(extent.1[1] - extent.0[1]);
    if !scale.is_finite() || scale <= 0.0 {
        return Vec::new();
    }
    let segments = rings
        .iter()
        .flat_map(|ring| {
            monstertruck_planar::domain::edges(ring)
                .map(|(a, b)| (Point2::from(points[a]), Point2::from(points[b])))
        })
        .collect::<Vec<_>>();
    let clearance2 = |candidate: Point2| {
        segments
            .iter()
            .map(|&(a, b)| {
                let delta = b - a;
                let denom = delta.magnitude2();
                let t = if denom > 0.0 {
                    ((candidate - a).dot(delta) / denom).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (candidate - (a + delta * t)).magnitude2()
            })
            .fold(f64::INFINITY, f64::min)
    };
    // Prefer a certified triangulation of the entire chart cell. Its triangle
    // incenters have a known positive clearance from every trim (the triangle
    // is contained in the material). In contrast, edge insets alone get
    // arbitrarily close to the boundary when the same curve is sampled more
    // densely. Triangulation does not evaluate or remesh the carrier surface.
    let mut candidates = monstertruck_planar::domain::triangulate(&points, &rings)
        .into_iter()
        .flatten()
        .filter_map(|triangle| {
            let [a, b, c] = triangle.map(|index| Point2::from(points[index]));
            let norm = |delta: Vector2| delta.x.hypot(delta.y);
            let weights = [norm(c - b), norm(a - c), norm(b - a)];
            let longest = weights.into_iter().fold(0.0, f64::max);
            if !longest.is_finite() || longest <= 0.0 {
                return None;
            }
            let weights = weights.map(|weight| weight / longest);
            let sum = weights.iter().sum::<f64>();
            let uv = a + (b - a) * (weights[1] / sum) + (c - a) * (weights[2] / sum);
            let ccw = |from: Point2, to: Point2| {
                monstertruck_planar::domain::turn(from.into(), to.into(), uv.into())
            };
            // Certify the actual rounded witness, rather than assuming
            // floating-point barycentric arithmetic remains strictly inside.
            let distances =
                [(a, b), (b, c), (c, a)].map(|(from, to)| ccw(from, to) / norm(to - from));
            if !distances
                .iter()
                .all(|distance| distance.is_finite() && *distance > 0.0)
            {
                return None;
            }
            let clearance = distances.into_iter().fold(f64::INFINITY, f64::min);
            let squared = clearance * clearance;
            (squared.is_finite() && squared > 0.0).then_some((squared, uv))
        })
        .collect::<Vec<_>>();

    // Some divided arrangement cells have touching or repeated contour uses
    // and cannot be passed to the simple-domain CDT. The oriented-winding
    // witness search still works in those charts without inventing a repair.
    if candidates.is_empty() {
        for &(a, b) in &segments {
            let edge = b - a;
            let length = edge.magnitude();
            if !length.is_finite() || length <= 0.0 {
                continue;
            }
            let left = Vector2::new(-edge.y, edge.x) / length;
            let midpoint = a.midpoint(b);
            // All oriented boundary uses have material on their left, even a
            // hole. Test the complete domain at each inset, not just the ring.
            // Halve down to the representable coordinate rather than imposing
            // an absolute UV threshold on arbitrarily scaled native charts.
            let mut distance = (scale * 0.1).min(length * 0.125);
            loop {
                let candidate = midpoint + left * distance;
                if candidate == midpoint || distance <= 0.0 {
                    break;
                }
                if inside(candidate) {
                    let clearance = clearance2(candidate);
                    if clearance.is_finite() && clearance > 0.0 {
                        candidates.push((clearance, candidate));
                        break;
                    }
                }
                distance *= 0.5;
            }
        }
    }
    candidates.sort_by(|lhs, rhs| rhs.0.total_cmp(&lhs.0));
    let mut chosen = Vec::<Point2>::new();
    if let Some((_, uv)) = candidates.first() {
        chosen.push(*uv);
    }
    while chosen.len() < MAX_REGION_WITNESSES {
        let next = candidates
            .iter()
            .filter(|(_, uv)| !chosen.contains(uv))
            .max_by(|(clear0, p0), (clear1, p1)| {
                let score = |clearance: &f64, point: &Point2| {
                    let distance = chosen
                        .iter()
                        .map(|p| (*p - *point).magnitude2())
                        .fold(f64::INFINITY, f64::min);
                    clearance.min(distance)
                };
                score(clear0, p0).total_cmp(&score(clear1, p1))
            })
            .map(|(_, uv)| *uv);
        let Some(next) = next else { break };
        chosen.push(next);
    }
    chosen
}

fn same_edge_set<C>(lhs: &BoundaryWire<Point3, C>, rhs: &BoundaryWire<Point3, C>) -> bool {
    lhs.len() == rhs.len()
        && lhs
            .edge_iter()
            .all(|edge| rhs.edge_iter().any(|other| edge.id() == other.id()))
}

fn polyline_signed_area(poly: &PolylineCurve<Point2>) -> f64 {
    let Some(origin) = poly.first().copied() else {
        return 0.0;
    };
    if poly.len() < 3 {
        return 0.0;
    }
    (1..poly.len() - 1)
        .map(|index| {
            let lhs = poly[index] - origin;
            let rhs = poly[index + 1] - origin;
            lhs.y.mul_add(-rhs.x, lhs.x * rhs.y)
        })
        .sum::<f64>()
        * 0.5
}

/// Numerical degeneracy threshold in the face's own parameter domain.
///
/// Boolean `tol` is a world-space length. UV coordinates can be arbitrarily
/// scaled or sheared by an equivalent surface parameterization, so feeding that
/// length directly into a UV-area threshold is not meaningful. Instead compare
/// signed area with the loop's own UV bounding-box area, yielding a
/// dimensionless relative test.
fn polyline_area_epsilon(poly: &PolylineCurve<Point2>) -> f64 {
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for point in poly {
        min_x = min_x.min(point.x);
        max_x = max_x.max(point.x);
        min_y = min_y.min(point.y);
        max_y = max_y.max(point.y);
    }
    let width = (max_x - min_x).abs();
    let height = (max_y - min_y).abs();
    let bbox_area = width * height;
    if bbox_area.is_finite() {
        DEFAULT_NUMERICAL_TOLERANCES.boolean_uv_loop_area_relative * bbox_area
    } else {
        f64::INFINITY
    }
}

fn materialize_pre_face<C, S>(
    face: &Face<Point3, C, S>,
    pre_face: Vec<WireChunk<'_, C>>,
) -> (FaceFragment<C, S>, ShapesOpStatus)
where
    C: Clone,
    S: Clone,
{
    let surface = face.surface();
    let status = pre_face
        .iter()
        .find(|chunk| chunk.wire.status() != ShapesOpStatus::Unknown)
        .map_or(ShapesOpStatus::Unknown, |chunk| chunk.wire.status());
    let witness_parameters = sample_parameters_in_region(
        &pre_face
            .iter()
            .map(|chunk| chunk.poly.clone())
            .collect::<Vec<_>>(),
    );
    let wires = pre_face
        .into_iter()
        .map(|chunk| {
            let wire = chunk.wire.deref().clone();
            if chunk.reverse_for_face {
                wire.inverse()
            } else {
                wire
            }
        })
        .collect::<Vec<_>>();
    // Touching negative contours can share inverse coedges with a positive
    // region. Cancel only those exact shared uses; the remaining directed
    // edges then form the true exterior, including an opening into a cavity.
    let wires = match cancel_retraced_edge_uses(&wires) {
        Some((normalized, true)) => normalized,
        _ => wires,
    };
    (
        FaceFragment {
            wires,
            surface,
            orientation: face.orientation(),
            witness_parameters,
        },
        status,
    )
}

/// Two planar parameter-space loops can form a hole/parent relationship only
/// when their boundaries are *strictly disjoint*. An interior witness alone
/// cannot prove this: tangencies, shared edges and crossing nonconvex boundaries
/// all admit interior witnesses while representing sibling regions instead.
fn uv_boundaries_meet(lhs: &PolylineCurve<Point2>, rhs: &PolylineCurve<Point2>) -> bool {
    if lhs.len() < 2 || rhs.len() < 2 {
        return true;
    }
    let extent = lhs.iter().chain(rhs.iter()).fold(
        (
            Point2::new(f64::INFINITY, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Point2::new(lo.x.min(p.x), lo.y.min(p.y)),
                Point2::new(hi.x.max(p.x), hi.y.max(p.y)),
            )
        },
    );
    let scale = (extent.1.x - extent.0.x).max(extent.1.y - extent.0.y);
    if !scale.is_finite() || scale <= 0.0 {
        return true;
    }
    let tol2 = (DEFAULT_NUMERICAL_TOLERANCES.boolean_uv_boundary_contact_relative * scale).powi(2);
    let cross = |a: Vector2, b: Vector2| a.x.mul_add(b.y, -(a.y * b.x));
    let near_segment = |p: Point2, a: Point2, b: Point2| {
        let ab = b - a;
        let length2 = ab.magnitude2();
        let t = if length2 > 0.0 {
            ((p - a).dot(ab) / length2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (p - (a + ab * t)).magnitude2() <= tol2
    };
    (0..lhs.len()).any(|i| {
        let (a, b) = (lhs[i], lhs[(i + 1) % lhs.len()]);
        (0..rhs.len()).any(|j| {
            let (c, d) = (rhs[j], rhs[(j + 1) % rhs.len()]);
            if near_segment(a, c, d)
                || near_segment(b, c, d)
                || near_segment(c, a, b)
                || near_segment(d, a, b)
            {
                return true;
            }
            let (ab, cd) = (b - a, d - c);
            let (c0, c1) = (cross(ab, c - a), cross(ab, d - a));
            let (a0, a1) = (cross(cd, a - c), cross(cd, b - c));
            (c0 < 0.0 && c1 > 0.0 || c0 > 0.0 && c1 < 0.0)
                && (a0 < 0.0 && a1 > 0.0 || a0 > 0.0 && a1 < 0.0)
        })
    })
}

/// A negative contour touching an outer boundary can still be a genuine
/// cavity if its common opposite coedges cancel into one connected wire.
fn adjoining_negative_contour_parent<C: Clone>(
    pre_faces: &[Vec<WireChunk<'_, C>>],
    chunk: &WireChunk<'_, C>,
    witness: Point2,
    chunk_area_abs: f64,
) -> Option<usize> {
    pre_faces
        .iter()
        .enumerate()
        .filter(|(_, pre_face)| !pre_face.is_empty())
        .filter(|(_, pre_face)| {
            let outer = &pre_face[0];
            let area_tol =
                polyline_area_epsilon(&outer.poly).max(polyline_area_epsilon(&chunk.poly));
            polyline_signed_area(&outer.poly).abs() > chunk_area_abs + area_tol
                && outer.poly.include(witness)
        })
        .find_map(|(index, pre_face)| {
            let mut wires = pre_face
                .iter()
                .map(|existing| existing.wire.deref().clone())
                .collect::<Vec<_>>();
            wires.push(chunk.wire.deref().clone());
            let (normalized, cancelled) = cancel_retraced_edge_uses(&wires)?;
            (cancelled && normalized.len() == 1).then_some(index)
        })
}

fn divide_one_face<C, S>(
    face: &Face<Point3, C, S>,
    loops: &Loops<Point3, C>,
    sampled_loops: Option<&Loops<Point3, PolylineCurve<Point3>>>,
    tol: f64,
) -> Option<Vec<(FaceFragment<C, S>, ShapesOpStatus)>>
where
    C: BoundedCurve<Point = Point3> + ParameterDivision1D<Point = Point3> + Clone,
    S: Clone
        + TryIntoAnalyticSurfaceKind
        + ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let is_planar = matches!(
        face.surface().try_into_analytic_surface_kind(),
        Some(AnalyticSurfaceKind::Plane(_))
    );
    let (mut pre_faces, mut negative_wires) = (Vec::new(), Vec::new());
    let mut map = HashMap::default();
    let surface = face.surface();
    let periods = [surface.period_u(), surface.period_v()];
    // Anchor every divided contour to the original bounded face, not to
    // whichever intersection fragment happens to be visited first.
    let reference = if periods.iter().any(Option::is_some) {
        let outer = face.absolute_boundaries().first()?;
        Some(create_parameter_boundary(face, outer, None, &mut map, tol)?)
    } else {
        None
    };
    loops
        .iter()
        .enumerate()
        .try_for_each(|(wire_index, wire)| {
            let sampled_wire = sampled_loops
                .and_then(|sampled| sampled.get(wire_index))
                .map(Deref::deref);
            let mut poly = create_parameter_boundary(face, wire, sampled_wire, &mut map, tol)?;
            if let Some(reference) = &reference {
                align_periodic_contour(&mut poly, reference, periods)?;
            }
            let area = polyline_signed_area(&poly);
            if area.abs() <= polyline_area_epsilon(&poly) {
                return Some(());
            }
            if area > 0.0 {
                pre_faces.push(vec![WireChunk {
                    poly,
                    wire,
                    reverse_for_face: false,
                }]);
            } else {
                negative_wires.push(WireChunk {
                    poly,
                    wire,
                    reverse_for_face: false,
                });
            }
            Some(())
        })?;
    negative_wires.into_iter().try_for_each(|mut chunk| {
        let witness = strict_interior_point(&chunk.poly)?;
        let chunk_area_abs = polyline_signed_area(&chunk.poly).abs();

        // Build the nesting relation from geometry, not Boolean status or shared
        // vertices. A negative loop is a hole of the smallest strictly larger
        // positive region containing an interior witness. Boundary contact alone
        // never establishes containment.
        let parent = pre_faces
            .iter()
            .enumerate()
            .filter(|(_, pre_face)| !pre_face.is_empty())
            .filter(|(_, pre_face)| {
                let outer = &pre_face[0];
                let area_tol =
                    polyline_area_epsilon(&outer.poly).max(polyline_area_epsilon(&chunk.poly));
                polyline_signed_area(&outer.poly).abs() > chunk_area_abs + area_tol
                    && outer.poly.include(witness)
                    && !uv_boundaries_meet(&outer.poly, &chunk.poly)
            })
            .min_by(|(_, lhs), (_, rhs)| {
                polyline_signed_area(&lhs[0].poly)
                    .abs()
                    .total_cmp(&polyline_signed_area(&rhs[0].poly).abs())
            })
            .map(|(index, _)| index);

        if let Some(index) = parent {
            pre_faces[index].push(chunk);
            return Some(());
        }

        // When a negative contour reaches the outer boundary along shared
        // opposite coedges, it is still the absence of material, not a
        // separate positive island. Cancel the coedges to yield one connected
        // boundary. Merely touching at a vertex is not sufficient.
        let adjoining = is_planar
            .then(|| adjoining_negative_contour_parent(&pre_faces, &chunk, witness, chunk_area_abs))
            .flatten();
        if let Some(index) = adjoining {
            pre_faces[index].push(chunk);
            return Some(());
        }

        // With no strictly larger parent, an equal inverse boundary cancels the
        // region. This is intentionally checked after nesting so a duplicated
        // inner cut becomes "outer-with-hole + inner disk" rather than deleting
        // the inner disk.
        let equal = pre_faces.iter().position(|pre_face| {
            if pre_face.is_empty() {
                return false;
            }
            let outer = &pre_face[0];
            let area_tol =
                polyline_area_epsilon(&outer.poly).max(polyline_area_epsilon(&chunk.poly));
            (polyline_signed_area(&outer.poly).abs() - chunk_area_abs).abs() <= area_tol
                && same_edge_set(outer.wire, chunk.wire)
        });
        if let Some(index) = equal {
            pre_faces[index].clear();
            return Some(());
        }

        // A clockwise region that is not contained by another positive region
        // is its own sibling cell. Flip it into the canonical positive
        // orientation; no status-specific special case is required.
        chunk.poly.invert();
        chunk.reverse_for_face = true;
        pre_faces.push(vec![chunk]);
        Some(())
    })?;
    Some(
        pre_faces
            .into_iter()
            .filter(|pre_face| !pre_face.is_empty())
            .map(|pre_face| materialize_pre_face(face, pre_face))
            .collect(),
    )
}

#[cfg(test)]
mod uv_area_tests {
    use super::*;

    #[test]
    fn trimmed_region_samples_spatially_separated_interior_not_boundary_epsilon() {
        use monstertruck_geometry::prelude::{Line, Plane};
        use monstertruck_modeling::{Curve, Surface};
        use monstertruck_topology::{Edge, Vertex};
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ];
        let vertices = corners.map(Vertex::new);
        let edges = (0..4)
            .map(|i| {
                let j = (i + 1) % 4;
                Edge::new_unchecked(
                    &vertices[i],
                    &vertices[j],
                    Curve::from(Line(corners[i], corners[j])),
                )
            })
            .collect::<Vec<_>>();
        let wire = Wire::from(edges);
        let surface = Surface::Plane(Plane::xy());
        let samples = sample_points_on_region(&[wire], &surface, 1.0e-6)
            .expect("rectangular trimmed region should give interior witnesses");
        assert!(
            samples.len() > 1,
            "multiple witnesses protect against a bad boundary ray"
        );
        assert!(
            samples
                .iter()
                .any(|p| { p.x > 0.1 && p.x < 9.9 && p.y > 0.1 && p.y < 1.9 }),
            "at least one witness must have macroscopic clearance, not just epsilon inset"
        );
    }

    #[test]
    fn dense_trim_discretization_does_not_force_witnesses_near_boundary() {
        let corners = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
        ];
        for subdivisions in [1, 16, 128] {
            let mut contour = Vec::new();
            for index in 0..4 {
                let a = corners[index];
                let b = corners[(index + 1) % 4];
                for step in 0..subdivisions {
                    contour.push(a + (b - a) * (f64::from(step) / f64::from(subdivisions)));
                }
            }
            contour.push(corners[0]);
            let witnesses = sample_parameters_in_region(&[PolylineCurve(contour)]);
            assert!(!witnesses.is_empty());
            assert!(
                witnesses
                    .iter()
                    .all(|p| p.x > 0.0 && p.x < 1.0 && p.y > 0.0 && p.y < 1.0)
            );
            assert!(
                witnesses
                    .iter()
                    .any(|p| p.x > 0.2 && p.x < 0.8 && p.y > 0.2 && p.y < 0.8),
                "a dense trim still has a macroscopic interior"
            );
        }
    }

    #[test]
    fn oriented_region_witnesses_avoid_clockwise_holes_even_in_thin_cells() {
        for scale in [1.0e-9, 1.0, 1.0e9] {
            for gap in [0.2, 1.0e-6, 1.0e-12] {
                let rectangle = |lo: f64, hi: f64| {
                    PolylineCurve(vec![
                        Point2::new(lo * scale, lo * scale),
                        Point2::new(hi * scale, lo * scale),
                        Point2::new(hi * scale, hi * scale),
                        Point2::new(lo * scale, hi * scale),
                        Point2::new(lo * scale, lo * scale),
                    ])
                };
                let outer = rectangle(0.0, 1.0);
                let mut hole = rectangle(gap, 1.0 - gap);
                hole.invert();
                let samples = sample_parameters_in_region(&[outer, hole.clone()]);
                assert!(
                    !samples.is_empty(),
                    "nonzero annulus scale={scale} gap={gap}"
                );
                assert!(
                    samples.iter().all(|p| {
                        let p = Point2::new(p.x / scale, p.y / scale);
                        p.x > 0.0
                            && p.x < 1.0
                            && p.y > 0.0
                            && p.y < 1.0
                            && (p.x < gap || p.x > 1.0 - gap || p.y < gap || p.y > 1.0 - gap)
                    }),
                    "sample in hole at scale={scale} gap={gap}: {samples:?}"
                );
                assert!(
                    sample_parameters_in_region(&[hole]).is_empty(),
                    "a hole alone does not enclose material"
                );
            }
        }
    }

    #[test]
    fn real_thin_uv_region_is_not_degenerate() {
        let poly = PolylineCurve(vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0e-9),
            Point2::new(0.0, 1.0e-9),
        ]);
        let area = polyline_signed_area(&poly).abs();
        assert!(area > polyline_area_epsilon(&poly));
    }

    #[test]
    fn collinear_uv_loop_is_degenerate() {
        let poly = PolylineCurve(vec![
            Point2::new(-2.0, -2.0),
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 2.0),
        ]);
        assert!(polyline_signed_area(&poly).abs() <= polyline_area_epsilon(&poly));
    }

    #[test]
    fn uv_degeneracy_ratio_is_scale_invariant() {
        let unit = PolylineCurve(vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 0.2),
            Point2::new(0.0, 0.2),
        ]);
        let scaled = PolylineCurve(
            unit.iter()
                .map(|point| Point2::new(point.x * 1.0e6, point.y * 1.0e6))
                .collect(),
        );
        let unit_ratio = polyline_signed_area(&unit).abs() / polyline_area_epsilon(&unit);
        let scaled_ratio = polyline_signed_area(&scaled).abs() / polyline_area_epsilon(&scaled);
        assert!((unit_ratio / scaled_ratio - 1.0).abs() < KERNEL_EPSILON);
    }
}

pub(super) fn divide_faces<C, S>(
    shell: &Shell<Point3, C, S>,
    loops_store: &LoopsStore<Point3, C>,
    sampled_store: Option<&LoopsStore<Point3, PolylineCurve<Point3>>>,
    original_meshes: Option<&super::PolyShell>,
    tol: f64,
) -> Option<FacesClassification<Point3, C, S>>
where
    C: BoundedCurve<Point = Point3> + ParameterDivision1D<Point = Point3> + Clone,
    S: Clone
        + TryIntoAnalyticSurfaceKind
        + ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let mut res = FacesClassification::<Point3, C, S>::default();
    shell
        .iter()
        .zip(loops_store)
        .enumerate()
        .try_for_each(|(source_face, (face, loops))| {
            let sampled_loops = sampled_store.and_then(|sampled| sampled.get(source_face));
            // Unknown is a classification state, not proof that the face
            // has not been partitioned. Preserve the unsplit fast path
            // only when every boundary use is still the original one.
            let original = face.absolute_boundaries();
            let same_geometry = loops.len() == original.len()
                && loops.iter().zip(original).all(|(candidate, source)| {
                    candidate.len() == source.len()
                        && candidate.iter().zip(source).all(|(lhs, rhs)| {
                            lhs.id() == rhs.id() && lhs.orientation() == rhs.orientation()
                        })
                });
            if same_geometry
                && loops
                    .iter()
                    .all(|wire| wire.status() == ShapesOpStatus::Unknown)
            {
                let parameters = original_meshes
                    .and_then(|shell| shell.get(source_face))
                    .and_then(Face::surface)
                    .map_or_else(Vec::new, |polygon| {
                        super::classification::sample_parameters_on_polygon(&polygon, tol)
                    });
                res.push_region(
                    face.absolute_boundaries().clone(),
                    face.surface(),
                    face.orientation(),
                    ShapesOpStatus::Unknown,
                    source_face,
                    parameters,
                );
            } else {
                divide_one_face(face, loops, sampled_loops, tol)?
                    .into_iter()
                    .for_each(|(fragment, status)| {
                        res.push_region(
                            fragment.wires,
                            fragment.surface,
                            fragment.orientation,
                            status,
                            source_face,
                            fragment.witness_parameters,
                        );
                    });
            }
            Some(())
        })?;
    Some(res)
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_geometry::prelude::{BsplineCurve, KnotVector, Line, Plane};
    use monstertruck_topology::{Edge, Vertex};

    #[test]
    fn nesting_requires_disjoint_boundaries_even_when_a_witness_is_inside() {
        let outer = PolylineCurve(vec![
            Point2::new(0.0, 0.0),
            Point2::new(4.0, 0.0),
            Point2::new(4.0, 4.0),
            Point2::new(0.0, 4.0),
        ]);
        let strict_hole = PolylineCurve(vec![
            Point2::new(1.0, 1.0),
            Point2::new(2.0, 1.0),
            Point2::new(2.0, 2.0),
            Point2::new(1.0, 2.0),
        ]);
        let touching = PolylineCurve(vec![
            Point2::new(0.0, 1.0),
            Point2::new(1.0, 1.0),
            Point2::new(1.0, 2.0),
            Point2::new(0.0, 2.0),
        ]);
        let crossing = PolylineCurve(vec![
            Point2::new(-1.0, 1.0),
            Point2::new(2.0, 1.0),
            Point2::new(2.0, 3.0),
            Point2::new(-1.0, 3.0),
        ]);
        let disjoint = PolylineCurve(vec![
            Point2::new(5.0, 1.0),
            Point2::new(6.0, 1.0),
            Point2::new(6.0, 2.0),
            Point2::new(5.0, 2.0),
        ]);
        assert!(!uv_boundaries_meet(&outer, &strict_hole));
        assert!(uv_boundaries_meet(&outer, &touching));
        assert!(uv_boundaries_meet(&outer, &crossing));
        assert!(!uv_boundaries_meet(&outer, &disjoint));
        assert!(outer.include(Point2::new(0.5, 1.5)));
    }

    #[test]
    fn approximate_surface_projection_is_bounded_by_boolean_tolerance() {
        let plane = Plane::xy();
        let point = Point3::new(0.25, 0.75, 0.01);

        let parameter = project_to_parameter(&plane, point, None, 0.02)
            .expect("a nearest projection inside the Boolean tolerance must be accepted");
        assert!(parameter.near(&Point2::new(0.25, 0.75)));

        assert!(
            project_to_parameter(&plane, point, None, 0.005).is_none(),
            "a nearest projection outside the Boolean tolerance must be rejected"
        );
    }

    fn test_line(
        front: &Vertex<Point3>,
        back: &Vertex<Point3>,
    ) -> Edge<Point3, BsplineCurve<Point3>> {
        Edge::new_unchecked(
            front,
            back,
            BsplineCurve::new_unchecked(
                KnotVector::bezier_knot(1),
                vec![front.point(), back.point()],
            ),
        )
    }

    #[test]
    fn periodic_imprinted_disk_and_hole_share_the_bounded_source_chart() -> anyhow::Result<()> {
        use monstertruck_geometry::prelude::RevolutionSurface;
        use monstertruck_modeling::{Curve, Processor, Surface, builder};
        // The source is a regular conical patch crossing the angular seam.
        // Its outer walk begins on the positive-angle side. The same
        // interior cut starts at negative angle (canonical angle near TAU),
        // while its reverse starts on the positive side.
        let surface = Surface::Revolution(Processor::new(RevolutionSurface::by_revolution(
            Curve::Line(Line(Point3::new(2.0, 0.0, 0.0), Point3::new(3.0, 0.0, 4.0))),
            Point3::origin(),
            Vector3::unit_z(),
        )));
        let ring = |u0: f64,
                    u1: f64,
                    v0: f64,
                    v1: f64,
                    first: usize|
         -> anyhow::Result<Wire<Point3, Curve>> {
            let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)];
            let vertices = corners.map(|(u, v)| Vertex::new(surface.evaluate(u, v)));
            let edges = (0..4)
                .map(|i| {
                    let j = (i + 1) % 4;
                    let (u, v) = corners[i];
                    let (_, end_v) = corners[j];
                    if v == end_v {
                        Ok(builder::line(&vertices[i], &vertices[j]))
                    } else {
                        Ok(builder::try_circle_arc(
                            &vertices[i],
                            &vertices[j],
                            surface.evaluate(u, v.midpoint(end_v)),
                        )?)
                    }
                })
                .collect::<anyhow::Result<Vec<_>>>()?;
            Ok((0..4).map(|i| edges[(first + i) % 4].clone()).collect())
        };
        let outer = ring(0.0, 1.0, -0.5, 0.5, 2)?;
        let inner = ring(0.25, 0.75, -0.2, 0.2, 0)?;
        let source = Face::new(vec![outer.clone()], surface.clone())?;
        let loops: Loops<_, _> = [
            BoundaryWire::new(outer, ShapesOpStatus::Unknown),
            BoundaryWire::new(inner.clone(), ShapesOpStatus::Unknown),
            BoundaryWire::new(inner.inverse(), ShapesOpStatus::Unknown),
        ]
        .into_iter()
        .collect();
        let regions = divide_one_face(&source, &loops, None, 1.0e-6)
            .ok_or_else(|| anyhow::anyhow!("valid seam-crossing region failed"))?;
        assert_eq!(regions.len(), 2);
        let mut disk = 0;
        let mut holed = 0;
        for (region, _) in regions {
            let inside_cut = |uv: &Point2| {
                let angle = lift_periodic_parameter(uv.y, 0.0, std::f64::consts::TAU);
                uv.x > 0.25 && uv.x < 0.75 && angle.abs() < 0.2
            };
            assert!(!region.witness_parameters.is_empty());
            if region.wires.len() == 1 {
                disk += 1;
                assert!(region.witness_parameters.iter().all(inside_cut));
            } else {
                holed += 1;
                assert_eq!(region.wires.len(), 2);
                assert!(region.witness_parameters.iter().all(|uv| !inside_cut(uv)));
            }
        }
        assert_eq!((disk, holed), (1, 1));
        Ok(())
    }

    #[test]
    fn all_unknown_imprinted_loops_still_divide_the_source_face() {
        use monstertruck_geometry::prelude::Plane;
        let point = |x, y| Vertex::new(Point3::new(x, y, 0.0));
        let outer = [
            point(0.0, 0.0),
            point(4.0, 0.0),
            point(4.0, 4.0),
            point(0.0, 4.0),
        ];
        let inner = [
            point(1.0, 1.0),
            point(3.0, 1.0),
            point(3.0, 3.0),
            point(1.0, 3.0),
        ];
        let perimeter = |vertices: &[Vertex<Point3>; 4]| -> Wire<Point3, BsplineCurve<Point3>> {
            (0..4)
                .map(|i| test_line(&vertices[i], &vertices[(i + 1) % 4]))
                .collect()
        };
        let outer_wire = perimeter(&outer);
        let inner_wire = perimeter(&inner);
        let source = Face::new(vec![outer_wire.clone()], Plane::xy()).expect("valid source face");
        let loops: Loops<_, _> = vec![
            BoundaryWire::new(outer_wire, ShapesOpStatus::Unknown),
            BoundaryWire::new(inner_wire.clone(), ShapesOpStatus::Unknown),
            BoundaryWire::new(inner_wire.inverse(), ShapesOpStatus::Unknown),
        ]
        .into_iter()
        .collect();
        let mut store: LoopsStore<_, _> = std::iter::once(&source).collect();
        store[0] = loops;
        let divided = divide_faces(&Shell::from(vec![source]), &store, None, None, 1.0e-6)
            .expect("valid new Unknown contours must not be discarded");
        let [and, or, unknown] = divided.and_or_unknown();
        assert!(and.is_empty() && or.is_empty());
        assert_eq!(
            unknown.len(),
            2,
            "unknown classification still requires separate inner and outer geometric regions"
        );
        let mut inner_regions = 0;
        for region in &unknown {
            let parameters = region.witness_parameters();
            assert!(!parameters.is_empty());
            let inside_hole = |p: &Point2| p.x > 1.0 && p.x < 3.0 && p.y > 1.0 && p.y < 3.0;
            if region.absolute_boundaries().len() == 1 {
                inner_regions += 1;
                assert!(parameters.iter().all(inside_hole));
            } else {
                assert!(parameters.iter().all(|p| !inside_hole(p)));
            }
        }
        assert_eq!(inner_regions, 1);
    }

    #[test]
    fn parameter_wire_uses_certified_topological_endpoints_not_drifting_curve_samples() {
        // A split curve is only approximate at its canonical endpoint.
        // Using that curve-evaluated endpoint directly fails the plane's
        // 1-um inverse projection; the true welded vertex is on the plane.
        let front = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let back = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let make_wire = |drift: f64| {
            let curve = BsplineCurve::new_unchecked(
                KnotVector::bezier_knot(1),
                vec![front.point(), Point3::new(1.0, 0.0, drift)],
            );
            Wire::from(vec![Edge::new_unchecked(&front, &back, curve)])
        };
        let mut polys = HashMap::default();
        let recovered = create_parameter_boundary_on_surface(
            &Plane::xy(),
            &make_wire(1.53e-6),
            None,
            &mut polys,
            1.0e-6,
        )
        .expect("a certified split-curve endpoint maps to the topological vertex");
        assert_eq!(recovered.front(), Point2::new(0.0, 0.0));
        assert_eq!(recovered.back(), Point2::new(1.0, 0.0));

        let mut polys = HashMap::default();
        assert!(
            create_parameter_boundary_on_surface(
                &Plane::xy(),
                &make_wire(1.0e-3),
                None,
                &mut polys,
                1.0e-6,
            )
            .is_none(),
            "curve endpoints outside the explicit endpoint-consistency budget must fail"
        );
    }

    #[test]
    fn synchronized_mesh_samples_use_mesh_projection_budget() {
        let front = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let back = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let exact: Wire<_, _> = vec![Edge::new_unchecked(
            &front,
            &back,
            Line(front.point(), back.point()),
        )]
        .into();
        let sampled_front = Vertex::new(front.point());
        let sampled_back = Vertex::new(back.point());
        let sampled_curve = PolylineCurve(vec![
            front.point(),
            Point3::new(0.5, 0.0, 5.0e-4),
            back.point(),
        ]);
        let sampled: Wire<_, _> = vec![Edge::new_unchecked(
            &sampled_front,
            &sampled_back,
            sampled_curve,
        )]
        .into();
        let mut polys = HashMap::default();

        let boundary = create_parameter_boundary_on_surface(
            &Plane::xy(),
            &exact,
            Some(&sampled),
            &mut polys,
            1.0e-6,
        );
        assert!(
            boundary.is_some(),
            "trusted mesh evidence must project within the mesh budget"
        );
        if let Some(boundary) = boundary {
            assert_eq!(boundary.len(), 3);
            assert!(boundary[1].near(&Point2::new(0.5, 0.0)));
        }
    }

    #[test]
    fn exact_fallback_does_not_inherit_mesh_projection_budget() {
        let plane = Plane::xy();
        let point = Point3::new(0.5, 0.0, 5.0e-4);
        assert!(project_to_parameter(&plane, point, None, 1.0e-6).is_none());
        assert!(
            project_to_parameter(&plane, point, None, BooleanTolerance::new(1.0e-6).mesh_seed)
                .is_some()
        );
    }

    #[test]
    fn non_simple_region_sampling_respects_touching_negative_notch() {
        let origin = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let right_bottom = Vertex::new(Point3::new(4.0, 0.0, 0.0));
        let right_top = Vertex::new(Point3::new(4.0, 4.0, 0.0));
        let left_top = Vertex::new(Point3::new(0.0, 4.0, 0.0));
        let notch_bottom = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let notch_top = Vertex::new(Point3::new(0.0, 1.0, 0.0));
        let boundary: Wire<_, _> = vec![
            test_line(&origin, &right_bottom),
            test_line(&right_bottom, &right_top),
            test_line(&right_top, &left_top),
            test_line(&left_top, &origin),
            test_line(&origin, &notch_top),
            test_line(&notch_top, &notch_bottom),
            test_line(&notch_bottom, &origin),
        ]
        .into();

        let samples =
            sample_points_on_region(&[boundary], &Plane::xy(), 1.0e-6).unwrap_or_default();
        assert_ne!(samples, [] as [monstertruck_core::cgmath::Point3<f64>; 0]);
        assert!(samples.iter().all(|point| {
            point.x >= 0.0
                && point.x <= 4.0
                && point.y >= 0.0
                && point.y <= 4.0
                && !(point.x > 0.0 && point.y > 0.0 && point.x + point.y < 1.0)
        }));
    }

    #[test]
    fn touching_complementary_loops_are_sibling_faces() {
        let l0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let a = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let r0 = Vertex::new(Point3::new(2.0, 0.0, 0.0));
        let l1 = Vertex::new(Point3::new(0.0, 2.0, 0.0));
        let b = Vertex::new(Point3::new(1.0, 2.0, 0.0));
        let r1 = Vertex::new(Point3::new(2.0, 2.0, 0.0));

        let outer: Wire<_, _> = vec![
            test_line(&l0, &r0),
            test_line(&r0, &r1),
            test_line(&r1, &l1),
            test_line(&l1, &l0),
        ]
        .into();
        let face = Face::new(vec![outer], Plane::xy()).expect("valid source face");

        let left: Wire<_, _> = vec![
            test_line(&l0, &a),
            test_line(&a, &b),
            test_line(&b, &l1),
            test_line(&l1, &l0),
        ]
        .into();
        let right_positive: Wire<_, _> = vec![
            test_line(&a, &r0),
            test_line(&r0, &r1),
            test_line(&r1, &b),
            test_line(&b, &a),
        ]
        .into();
        let loops: Loops<_, _> = vec![
            BoundaryWire::new(left, ShapesOpStatus::And),
            BoundaryWire::new(right_positive.inverse(), ShapesOpStatus::Or),
        ]
        .into_iter()
        .collect();

        let divided = divide_one_face(&face, &loops, None, 0.01).expect("split must succeed");
        assert_eq!(divided.len(), 2);
        assert!(divided.iter().all(|(face, _)| face.boundaries().len() == 1));
        assert!(
            divided
                .iter()
                .any(|(_, status)| *status == ShapesOpStatus::And)
        );
        assert!(
            divided
                .iter()
                .any(|(_, status)| *status == ShapesOpStatus::Or)
        );
    }

    #[test]
    fn touching_negative_region_merges_into_one_open_cavity_contour() {
        let points = [
            (0.0, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (2.0, 1.0),
            (2.0, 0.0),
            (4.0, 0.0),
            (4.0, 4.0),
            (0.0, 4.0),
            (1.0, 3.0),
            (3.0, 3.0),
            (3.0, 1.0),
        ];
        let vertices = points.map(|(x, y)| Vertex::new(Point3::new(x, y, 0.0)));
        let edge = |a: usize, b: usize| test_line(&vertices[a], &vertices[b]);
        let shared = edge(2, 3);
        let positive: Wire<_, _> = vec![
            edge(0, 1),
            edge(1, 2),
            shared.clone(),
            edge(3, 4),
            edge(4, 5),
            edge(5, 6),
            edge(6, 7),
            edge(7, 0),
        ]
        .into();
        let negative: Wire<_, _> = vec![
            shared.inverse(),
            edge(2, 8),
            edge(8, 9),
            edge(9, 10),
            edge(10, 3),
        ]
        .into();
        let source = Face::new(
            vec![Wire::from(vec![
                edge(0, 5),
                edge(5, 6),
                edge(6, 7),
                edge(7, 0),
            ])],
            Plane::xy(),
        )
        .expect("valid original face");
        let loops: Loops<_, _> = vec![
            BoundaryWire::new(positive, ShapesOpStatus::And),
            BoundaryWire::new(negative, ShapesOpStatus::Or),
        ]
        .into_iter()
        .collect();
        let regions = divide_one_face(&source, &loops, None, 1.0e-8)
            .expect("touching negative contour must partition");
        assert_eq!(
            regions.len(),
            1,
            "the negative must not become positive material"
        );
        let (region, _) = &regions[0];
        assert_eq!(region.wires.len(), 1);
        assert!(region.wires[0].is_simple());
        let mut samples = HashMap::default();
        let boundary = create_parameter_boundary_on_surface(
            &source.surface(),
            &region.wires[0],
            None,
            &mut samples,
            1.0e-8,
        )
        .expect("combined exact contour projects");
        assert!(boundary.include(Point2::new(0.5, 2.0)));
        assert!(!boundary.include(Point2::new(1.5, 0.5)));
        assert!(!boundary.include(Point2::new(2.0, 2.0)));
    }

    #[test]
    fn inverse_copy_of_closed_cut_still_partitions_outer_face_and_inner_disk() {
        let o0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let o1 = Vertex::new(Point3::new(4.0, 0.0, 0.0));
        let o2 = Vertex::new(Point3::new(4.0, 4.0, 0.0));
        let o3 = Vertex::new(Point3::new(0.0, 4.0, 0.0));
        let h0 = Vertex::new(Point3::new(1.0, 1.0, 0.0));
        let h1 = Vertex::new(Point3::new(3.0, 1.0, 0.0));
        let h2 = Vertex::new(Point3::new(3.0, 3.0, 0.0));
        let h3 = Vertex::new(Point3::new(1.0, 3.0, 0.0));

        let outer: Wire<_, _> = vec![
            test_line(&o0, &o1),
            test_line(&o1, &o2),
            test_line(&o2, &o3),
            test_line(&o3, &o0),
        ]
        .into();
        let face = Face::new(vec![outer.clone()], Plane::xy()).expect("valid source face");
        let inner: Wire<_, _> = vec![
            test_line(&h0, &h1),
            test_line(&h1, &h2),
            test_line(&h2, &h3),
            test_line(&h3, &h0),
        ]
        .into();
        let loops: Loops<_, _> = vec![
            BoundaryWire::new(outer, ShapesOpStatus::Unknown),
            BoundaryWire::new(inner.clone(), ShapesOpStatus::Or),
            BoundaryWire::new(inner.inverse(), ShapesOpStatus::And),
        ]
        .into_iter()
        .collect();

        let divided =
            divide_one_face(&face, &loops, None, 0.01).expect("closed cut must partition");
        assert_eq!(divided.len(), 2);
        assert!(divided.iter().any(|(face, _)| face.boundaries().len() == 2));
        assert!(divided.iter().any(|(face, _)| face.boundaries().len() == 1));
    }

    #[test]
    fn disjoint_negative_loop_remains_a_hole() {
        let o0 = Vertex::new(Point3::new(0.0, 0.0, 0.0));
        let o1 = Vertex::new(Point3::new(4.0, 0.0, 0.0));
        let o2 = Vertex::new(Point3::new(4.0, 4.0, 0.0));
        let o3 = Vertex::new(Point3::new(0.0, 4.0, 0.0));
        let h0 = Vertex::new(Point3::new(1.0, 1.0, 0.0));
        let h1 = Vertex::new(Point3::new(3.0, 1.0, 0.0));
        let h2 = Vertex::new(Point3::new(3.0, 3.0, 0.0));
        let h3 = Vertex::new(Point3::new(1.0, 3.0, 0.0));

        let outer: Wire<_, _> = vec![
            test_line(&o0, &o1),
            test_line(&o1, &o2),
            test_line(&o2, &o3),
            test_line(&o3, &o0),
        ]
        .into();
        let face = Face::new(vec![outer.clone()], Plane::xy()).expect("valid source face");
        let hole_positive: Wire<_, _> = vec![
            test_line(&h0, &h1),
            test_line(&h1, &h2),
            test_line(&h2, &h3),
            test_line(&h3, &h0),
        ]
        .into();
        let loops: Loops<_, _> = vec![
            BoundaryWire::new(outer, ShapesOpStatus::And),
            BoundaryWire::new(hole_positive.inverse(), ShapesOpStatus::Unknown),
        ]
        .into_iter()
        .collect();

        let divided =
            divide_one_face(&face, &loops, None, 0.01).expect("hole nesting must succeed");
        assert_eq!(divided.len(), 1);
        assert_eq!(divided[0].0.boundaries().len(), 2);
        assert_eq!(divided[0].1, ShapesOpStatus::And);
    }

    #[test]
    fn exact_surface_projection_does_not_depend_on_boolean_tolerance() {
        let plane = Plane::xy();
        let point = Point3::new(0.25, 0.75, 0.0);

        let parameter = project_to_parameter(&plane, point, None, f64::EPSILON)
            .expect("an exact surface point must use the exact inverse map");
        assert!(parameter.near(&Point2::new(0.25, 0.75)));
    }
}
