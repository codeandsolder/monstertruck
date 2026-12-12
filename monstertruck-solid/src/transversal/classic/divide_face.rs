//! Face division for the classic Boolean backend.
//!
//! The implementation descends from the published 0.3.2 kernel, but split regions
//! are now arranged by geometric nesting rather than status/shared-vertex cases.
//! Intermediate regions remain `FaceFragment`s until compressed-topology repair and
//! extraction establish valid [`Face`] invariants.

use super::faces_classification::{FacesClassification, cancel_retraced_edge_uses};
use super::loops_store::{BoundaryWire, Loops, LoopsStore, ShapesOpStatus};
use super::tolerance::BooleanTolerance;
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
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
    if let Some(parameter) = surface.search_parameter(point, hint, 100) {
        return Some(parameter.into());
    }

    let accept_nearest = |parameter: (f64, f64)| {
        let projected = surface.evaluate(parameter.0, parameter.1);
        (projected.distance2(point).sqrt() <= tol).then(|| parameter.into())
    };

    if let Some(parameter) = surface.search_nearest_parameter(point, hint, 100)
        && let Some(parameter) = accept_nearest(parameter)
    {
        return Some(parameter);
    }

    if hint.is_some() {
        if let Some(parameter) = surface.search_parameter(point, None, 100) {
            return Some(parameter.into());
        }
        if let Some(parameter) = surface.search_nearest_parameter(point, None, 100)
            && let Some(parameter) = accept_nearest(parameter)
        {
            return Some(parameter);
        }
    }

    None
}

/// A closed topological wire must not acquire an artificial gap merely
/// because its first UV inverse projection had no continuation hint while
/// the last one did. Preserve actual periodic winding: a full parameter
/// period is a nonlocal jump, larger than the adjacent sampled UV steps.
pub(super) fn reconcile_local_wire_uv_closure(
    world_vertex: Point3,
    uv: &mut [Point2],
    evaluate: impl Fn(Point2) -> Point3,
) {
    if uv.len() < 3 {
        return;
    }
    let first = uv[0];
    let last_index = uv.len() - 1;
    let last = uv[last_index];
    let gap = (first - last).magnitude2();
    let first_step = (uv[1] - first).magnitude2();
    let last_step = (uv[last_index - 1] - last).magnitude2();
    // Reconcile only a local inverse-map discrepancy. A wire which winds
    // around a periodic surface can legitimately start/end at parameter
    // coordinates a whole period apart despite sharing its 3D vertex.
    if !gap.is_finite() || gap >= first_step || gap >= last_step {
        return;
    }
    let first_residual = evaluate(first).distance2(world_vertex);
    let last_residual = evaluate(last).distance2(world_vertex);
    if !first_residual.is_finite() || !last_residual.is_finite() {
        return;
    }
    let representative = if first_residual <= last_residual {
        first
    } else {
        last
    };
    uv[0] = representative;
    uv[last_index] = representative;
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
    let finish = |mut points: Vec<Point2>| {
        if wire.is_closed() {
            reconcile_local_wire_uv_closure(pt, &mut points, |uv| surface.evaluate(uv.x, uv.y));
        }
        PolylineCurve(points)
    };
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
        return Some(finish(vec));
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
    Some(finish(vec))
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

fn polyline_interior_candidates(
    poly: &PolylineCurve<Point2>,
    chart_scale: [f64; 2],
) -> Vec<Point2> {
    let area = polyline_signed_area(poly);
    if area.abs() <= polyline_area_epsilon(poly, chart_scale) {
        return Vec::new();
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
    if !scale.is_finite() || scale <= 0.0 {
        return Vec::new();
    }
    let mut candidates = Vec::new();
    for index in 0..points.len() {
        let a = points[index];
        let b = points[(index + 1) % points.len()];
        let edge = b - a;
        let length = edge.magnitude();
        if !length.is_finite() || length <= 0.0 {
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
            if poly
                .winding(candidate, 0.0)
                .is_some_and(|result| !result.on_boundary && result.crossings != 0)
            {
                candidates.push(candidate);
                break;
            }
        }
    }
    if candidates.is_empty() {
        let vertices = points.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>();
        candidates
            .extend(monstertruck_planar::domain::interior_witness(&vertices).map(Point2::from));
    }
    candidates
}

fn strict_interior_point(poly: &PolylineCurve<Point2>, chart_scale: [f64; 2]) -> Option<Point2> {
    polyline_interior_candidates(poly, chart_scale)
        .into_iter()
        .next()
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
    let chart_scale = uv_chart_scale(surface);
    let mut polys = HashMap::default();
    let parameter_loops = boundaries
        .iter()
        .flat_map(split_non_simple_wire)
        .filter_map(|wire| {
            create_parameter_boundary_on_surface(surface, &wire, None, &mut polys, tol)
        })
        .filter(|poly| polyline_signed_area(poly).abs() > polyline_area_epsilon(poly, chart_scale))
        .collect::<Vec<_>>();
    if parameter_loops.is_empty() {
        return None;
    }
    let inside = |point: Point2| {
        parameter_loops
            .iter()
            .try_fold(
                monstertruck_planar::domain::Winding::default(),
                |winding, poly| winding.combine(poly.winding(point, 0.0)?),
            )
            .is_some_and(|result| !result.on_boundary && result.crossings > 0)
    };
    // The first topological edge may lie right on another solid's skin.
    // Picking its first epsilon-inset witness is not a geometric interior
    // classification. Rank witnesses by actual clearance to ALL projected
    // trim segments (including holes), and distribute the strongest samples.
    let clearance2 = |candidate: Point2| {
        parameter_loops
            .iter()
            .flat_map(|poly| poly.0.windows(2))
            .map(|segment| {
                monstertruck_core::point_segment_distance_squared(candidate, segment[0], segment[1])
            })
            .fold(f64::INFINITY, f64::min)
    };
    let mut candidates = parameter_loops
        .iter()
        .filter(|poly| polyline_signed_area(poly) > 0.0)
        .flat_map(|poly| polyline_interior_candidates(poly, chart_scale))
        .filter(|&uv| inside(uv))
        .map(|uv| (clearance2(uv), uv))
        .filter(|(distance, _)| distance.is_finite() && *distance > 0.0)
        .collect::<Vec<_>>();
    candidates.sort_by(|lhs, rhs| rhs.0.total_cmp(&lhs.0));
    let mut chosen = Vec::<Point2>::new();
    if let Some((_, uv)) = candidates.first() {
        chosen.push(*uv);
    }
    while chosen.len() < MAX_REGION_WITNESSES {
        let next = candidates
            .iter()
            .filter(|(_, uv)| {
                chosen
                    .iter()
                    .all(|p| (*p - *uv).magnitude2() > f64::EPSILON)
            })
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
    let points = chosen
        .into_iter()
        .map(|uv| surface.evaluate(uv.x, uv.y))
        .collect::<Vec<_>>();
    (!points.is_empty()).then_some(points)
}

fn same_edge_set<C>(lhs: &BoundaryWire<Point3, C>, rhs: &BoundaryWire<Point3, C>) -> bool {
    lhs.len() == rhs.len()
        && lhs
            .edge_iter()
            .all(|edge| rhs.edge_iter().any(|other| edge.id() == other.id()))
}

fn polyline_signed_area(poly: &PolylineCurve<Point2>) -> f64 {
    monstertruck_planar::domain::polygon_area_twice(poly.iter().map(|point| [point.x, point.y]))
        * 0.5
}

// Reference scales of the actual carrier chart, not admissible trim bounds.
// Planes expose a synthetic unit square: it describes the scale of their
// basis vectors even when the real trim lies outside that square.
fn uv_chart_scale(surface: &impl ParametricSurface3D) -> [f64; 2] {
    <[_; 2]>::from(surface.try_range_tuple())
        .map(|range| range.map_or(0.0, |(lo, hi)| lo.abs().max(hi.abs()).max((hi - lo).abs())))
}

/// Numerical degeneracy threshold in the face's own parameter domain.
///
/// The loop bounding box alone is inadequate: inverse projection of an
/// exactly retraced line can create a triangle whose height is pure
/// roundoff, yet whose area is half its bounding box. Include uncertainty
/// in each independent parameter coordinate using the carrier's reference
/// scale and the represented loop coordinates. The expanded-box area
/// increment is the numerical resolution of that local area measurement,
/// not an error bound on arbitrary multiply wound curves.
fn polyline_area_epsilon(poly: &PolylineCurve<Point2>, chart_scale: [f64; 2]) -> f64 {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for point in poly {
        for (axis, coordinate) in [point.x, point.y].into_iter().enumerate() {
            if !coordinate.is_finite() {
                return f64::INFINITY;
            }
            lo[axis] = lo[axis].min(coordinate);
            hi[axis] = hi[axis].max(coordinate);
        }
    }
    let [width, height] = std::array::from_fn(|axis| hi[axis] - lo[axis]);
    let slack = |axis: usize| {
        let scale = chart_scale[axis].max(lo[axis].abs()).max(hi[axis].abs());
        monstertruck_core::tolerance::parameter_span_slack(0.0, scale, 0.0)
    };
    let Some((du, dv)) = slack(0).zip(slack(1)) else {
        return f64::INFINITY;
    };
    let area = width * height;
    let roundoff = width.mul_add(dv, height.mul_add(du, du * dv));
    let threshold = DEFAULT_NUMERICAL_TOLERANCES
        .boolean_uv_loop_area_relative
        .mul_add(area, roundoff);
    if threshold.is_finite() {
        threshold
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
    let near_segment = |p: Point2, a: Point2, b: Point2| {
        monstertruck_core::point_segment_distance_squared(p, a, b) <= tol2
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
            monstertruck_planar::domain::segments_intersect(
                [a.x, a.y],
                [b.x, b.y],
                [c.x, c.y],
                [d.x, d.y],
            )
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
    chart_scale: [f64; 2],
) -> Option<usize> {
    pre_faces
        .iter()
        .enumerate()
        .filter(|(_, pre_face)| !pre_face.is_empty())
        .filter(|(_, pre_face)| {
            let outer = &pre_face[0];
            let area_tol = polyline_area_epsilon(&outer.poly, chart_scale)
                .max(polyline_area_epsilon(&chunk.poly, chart_scale));
            polyline_signed_area(&outer.poly).abs() > chunk_area_abs + area_tol
                && outer
                    .poly
                    .winding(witness, 0.0)
                    .is_some_and(|result| !result.on_boundary && result.crossings > 0)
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

type ContourPartition<'a, C> = (Vec<Vec<WireChunk<'a, C>>>, Vec<WireChunk<'a, C>>);

fn partition_contours<'a, C, S>(
    surface: &S,
    loops: &'a Loops<Point3, C>,
    sampled_loops: Option<&Loops<Point3, PolylineCurve<Point3>>>,
    tol: f64,
    chart_scale: [f64; 2],
) -> Option<ContourPartition<'a, C>>
where
    C: BoundedCurve<Point = Point3> + ParameterDivision1D<Point = Point3> + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let (mut pre_faces, mut negative_wires) = (Vec::new(), Vec::new());
    let mut map = HashMap::default();
    loops
        .iter()
        .enumerate()
        .try_for_each(|(wire_index, wire)| {
            let sampled_wire = sampled_loops
                .and_then(|sampled| sampled.get(wire_index))
                .map(Deref::deref);
            let poly =
                create_parameter_boundary_on_surface(surface, wire, sampled_wire, &mut map, tol)?;
            let area = polyline_signed_area(&poly);
            if area.abs() <= polyline_area_epsilon(&poly, chart_scale) {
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
    Some((pre_faces, negative_wires))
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
    let surface = face.surface();
    let chart_scale = uv_chart_scale(&surface);
    let is_planar = matches!(
        surface.try_into_analytic_surface_kind(),
        Some(AnalyticSurfaceKind::Plane(_))
    );
    let (mut pre_faces, negative_wires) =
        partition_contours(&surface, loops, sampled_loops, tol, chart_scale)?;
    negative_wires.into_iter().try_for_each(|mut chunk| {
        let witness = strict_interior_point(&chunk.poly, chart_scale)?;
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
                let area_tol = polyline_area_epsilon(&outer.poly, chart_scale)
                    .max(polyline_area_epsilon(&chunk.poly, chart_scale));
                polyline_signed_area(&outer.poly).abs() > chunk_area_abs + area_tol
                    && outer
                        .poly
                        .winding(witness, 0.0)
                        .is_some_and(|result| !result.on_boundary && result.crossings > 0)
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
            .then(|| {
                adjoining_negative_contour_parent(
                    &pre_faces,
                    &chunk,
                    witness,
                    chunk_area_abs,
                    chart_scale,
                )
            })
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
            let area_tol = polyline_area_epsilon(&outer.poly, chart_scale)
                .max(polyline_area_epsilon(&chunk.poly, chart_scale));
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
    fn retraced_projected_edge_does_not_invent_a_negative_region() {
        let surface = monstertruck_geometry::prelude::Plane::xy();
        let start = Point2::new(0.631_165_807_529_602, 0.380_000_000_002_942_7);
        let mut points = [
            start,
            Point2::new(0.628_393_958_412_713_7, 0.380_000_000_002_931_55),
            Point2::new(0.631_165_807_529_598_4, 0.380_000_000_002_942_76),
        ];
        reconcile_local_wire_uv_closure(surface.evaluate(start.x, start.y), &mut points, |uv| {
            surface.evaluate(uv.x, uv.y)
        });
        let poly = PolylineCurve(points.to_vec());
        assert_eq!(poly[0], poly[2]);
        assert!(polyline_signed_area(&poly).abs() <= polyline_area_epsilon(&poly, [1.0; 2]));
    }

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
    fn inverse_projection_roundoff_does_not_create_a_region_in_any_chart_scale() {
        // Observed when a real straight edge was subdivided and projected
        // independently along the two paths around a zero-area cell.
        for scales in [[1.0, 1.0], [1.0e-9, 1.0e9], [1.0e9, 1.0e-9]] {
            let polygon = |height| {
                PolylineCurve(vec![
                    Point2::new(0.0, 0.0),
                    Point2::new(0.1 * scales[0], height * scales[1]),
                    Point2::new(scales[0], 0.0),
                ])
            };
            let artifact = polygon(-1.387_778_780_781_446_6e-17);
            assert!(
                polyline_signed_area(&artifact).abs() <= polyline_area_epsilon(&artifact, scales)
            );
            let real = polygon(-1.0e-9);
            assert!(polyline_signed_area(&real).abs() > polyline_area_epsilon(&real, scales));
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
        assert!(area > polyline_area_epsilon(&poly, [1.0; 2]));
    }

    #[test]
    fn collinear_uv_loop_is_degenerate() {
        let poly = PolylineCurve(vec![
            Point2::new(-2.0, -2.0),
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 2.0),
        ]);
        assert!(polyline_signed_area(&poly).abs() <= polyline_area_epsilon(&poly, [1.0; 2]));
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
        let unit_ratio = polyline_signed_area(&unit).abs() / polyline_area_epsilon(&unit, [1.0; 2]);
        let scaled_ratio =
            polyline_signed_area(&scaled).abs() / polyline_area_epsilon(&scaled, [1.0e6; 2]);
        assert!((unit_ratio / scaled_ratio - 1.0).abs() < KERNEL_EPSILON);
    }
}

pub(super) fn divide_faces<C, S>(
    shell: &Shell<Point3, C, S>,
    loops_store: &LoopsStore<Point3, C>,
    sampled_store: Option<&LoopsStore<Point3, PolylineCurve<Point3>>>,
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
                res.push(face, ShapesOpStatus::Unknown, source_face);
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
        assert!(outer.include(Point2::new(0.5, 1.5), 0.0));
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
        let divided = divide_faces(&Shell::from(vec![source]), &store, None, 1.0e-6)
            .expect("valid new Unknown contours must not be discarded");
        let [and, or, unknown] = divided.and_or_unknown();
        assert!(and.is_empty() && or.is_empty());
        assert_eq!(
            unknown.len(),
            2,
            "unknown classification still requires separate inner and outer geometric regions"
        );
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
        assert!(boundary.include(Point2::new(0.5, 2.0), 0.0));
        assert!(!boundary.include(Point2::new(1.5, 0.5), 0.0));
        assert!(!boundary.include(Point2::new(2.0, 2.0), 0.0));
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
