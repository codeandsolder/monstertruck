//! `PolyBoundary`: assembling projected pieces into closed, consistently
//! wound parameter-space loops, testing point inclusion, cutting isoparametric
//! curves, and feeding the constrained Delaunay triangulation.
//!
//! Split out of the module file so the source stays readable; the module path
//! is unchanged.

use super::{
    Cdt, FixedVertexHandle, HashMap, IsoparametricCurveOptions, Itertools, MetricSpace, Point2,
    Point3, PolyBoundaryPiece, PreMeshableSurface, SPoint2, SurfacePoint, Tolerance, Triangulation,
    UvKey, align_full_period_open_pair, align_periodic_open_pair,
    close_open_periodic_curve_to_singular, compact_periodic_closed_loop, connect_edges, mesh,
    native_boundary_slack, normalize_range, open_periodic_closed_loop, periodic_axis_full_span,
    periodic_open_axis_full_span, polyline_on_surface, sampled_periodic_collapse,
    surface_point_with_cache,
};
use super::{
    ConstraintVertices,
    index::BoundaryIndex,
    winding::{close_singular_winding, close_winding_pair, lift_periodic_winding},
};
use mesh::spade_round;
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use std::mem;

const ISOPARAM_BOUNDARY_SEARCH_ITERATIONS: usize = 32;

const fn end_points<T: Copy>(slice: &[T]) -> (T, T) { (slice[0], slice[slice.len() - 1]) }

#[derive(Debug, Clone)]
pub(in crate::tessellation::triangulation) struct PolyBoundary {
    loops: Vec<Vec<SurfacePoint>>,
    /// UV-space axis-aligned bounding box for cheap rejection in include.
    uv_min: Point2,
    uv_max: Point2,
    index: Option<BoundaryIndex>,
    grid_slack: Option<Point2>,
    chart_aliases: HashMap<UvKey, UvKey>,
}

impl Default for PolyBoundary {
    fn default() -> Self { Self::from_closed_loops(Vec::new()) }
}

fn loop_signed_area(curve: &[SurfacePoint]) -> f64 {
    curve
        .iter()
        .circular_tuple_windows()
        .fold(0.0, |sum, (p, q)| f64::mul_add(q.x + p.x, q.y - p.y, sum))
}

fn loop_orientation(curve: &[SurfacePoint]) -> bool { loop_signed_area(curve) > 0.0 }

fn normalize_closed_loop_winding(closed: &mut [Vec<SurfacePoint>]) {
    let outer_index = closed
        .iter()
        .enumerate()
        .max_by(|(_, lhs), (_, rhs)| {
            loop_signed_area(lhs)
                .abs()
                .total_cmp(&loop_signed_area(rhs).abs())
        })
        .map(|(index, _)| index);
    if let Some(outer_index) = outer_index {
        closed.iter_mut().enumerate().for_each(|(index, curve)| {
            let should_be_positive = index == outer_index;
            if loop_orientation(curve) != should_be_positive {
                curve.reverse();
            }
        });
    }
}

/// Lift independently projected inner wires into the outer loop's chart.
fn align_periodic_inner_loops(closed: &mut [Vec<SurfacePoint>], surface: &impl PreMeshableSurface) {
    let periods = [surface.period_u(), surface.period_v()];
    if closed.len() < 2 || periods.iter().all(Option::is_none) {
        return;
    }
    let Some(outer_index) = closed.iter().position(|curve| loop_orientation(curve)) else {
        return;
    };
    let (before, rest) = closed.split_at_mut(outer_index);
    let Some((outer, after)) = rest.split_first_mut() else {
        return;
    };
    let Some(index) = BoundaryIndex::new(std::slice::from_ref(outer)) else {
        return;
    };
    for inner in before.iter_mut().chain(after) {
        if inner.iter().all(|point| index.contains(point.uv)) {
            continue;
        }
        let mut candidate = inner.clone();
        for (axis, period) in periods.into_iter().enumerate() {
            if let Some(period) = period {
                align_periodic_open_pair(outer, &mut candidate, axis, period);
            }
        }
        // Never translate a trim merely because its bounding box fits.
        // Confirm that the lifted samples are actually within the exterior.
        if candidate.iter().all(|point| index.contains(point.uv)) {
            *inner = candidate;
        }
    }
}

fn open_pair_connector_score(
    p0: SurfacePoint,
    p1: SurfacePoint,
    q0: SurfacePoint,
    q1: SurfacePoint,
) -> f64 {
    let p1q0 = p1.uv - q0.uv;
    let q1p0 = q1.uv - p0.uv;
    q1p0.y.mul_add(
        q1p0.y,
        q1p0.x
            .mul_add(q1p0.x, p1q0.y.mul_add(p1q0.y, p1q0.x * p1q0.x)),
    )
}

/// Connector scores are sums of squared native-UV distances. The tie
/// threshold must scale as a squared UV quantity, not as world-space length.
fn reversed_connector_is_shorter(direct: f64, reversed: f64) -> bool {
    let relative = DEFAULT_NUMERICAL_TOLERANCES.mesh_open_pair_connector_score_relative;
    direct.is_finite()
        && reversed.is_finite()
        && relative.mul_add(direct.max(reversed), reversed) < direct
}

fn push_isoparam_uv(curve: &mut Vec<Point2>, uv: Point2) {
    if curve.last().is_none_or(|previous| !previous.near(&uv)) {
        curve.push(uv);
    }
}

fn push_finished_isoparam_curve(curves: &mut Vec<Vec<Point2>>, curve: &mut Vec<Point2>) {
    if curve.len() >= 2 {
        curves.push(mem::take(curve));
    } else {
        curve.clear();
    }
}

fn add_direct_cdt_constraint(
    triangulation: &mut Cdt,
    added_constraints: &mut usize,
    skipped_constraints: &mut usize,
    front: FixedVertexHandle,
    back: FixedVertexHandle,
) -> bool {
    // The transactional Spade path gathers conflicts once and refuses an
    // intersecting constraint without mutating the triangulation. We never
    // wanted to split an existing transverse constraint in this caller.
    let constraints = triangulation.try_add_constraint(front, back);
    if constraints.is_empty() {
        *skipped_constraints += 1;
        false
    } else {
        *added_constraints += constraints.len();
        true
    }
}

#[cfg(test)]
#[test]
fn transactional_constraints_preserve_existing_edges_and_split_at_collinear_vertices()
-> anyhow::Result<()> {
    let mut cdt = Cdt::new();
    let start = cdt.insert(SPoint2::new(0.0, 0.0))?;
    let middle = cdt.insert(SPoint2::new(1.0, 0.0))?;
    let end = cdt.insert(SPoint2::new(3.0, 0.0))?;
    let below = cdt.insert(SPoint2::new(2.0, -1.0))?;
    let above = cdt.insert(SPoint2::new(2.0, 1.0))?;
    let (mut added, mut skipped) = (0, 0);
    assert!(add_direct_cdt_constraint(
        &mut cdt,
        &mut added,
        &mut skipped,
        start,
        end
    ));
    assert!(cdt.exists_constraint(start, middle));
    assert!(cdt.exists_constraint(middle, end));
    assert_eq!(cdt.num_constraints(), 2);
    assert_eq!((added, skipped), (2, 0));
    let vertices = cdt.num_vertices();
    assert!(!add_direct_cdt_constraint(
        &mut cdt,
        &mut added,
        &mut skipped,
        below,
        above
    ));
    assert!(!cdt.exists_constraint(below, above));
    assert_eq!(cdt.num_vertices(), vertices);
    assert_eq!(cdt.num_constraints(), 2);
    assert_eq!((added, skipped), (2, 1));
    assert!(add_direct_cdt_constraint(
        &mut cdt,
        &mut added,
        &mut skipped,
        end,
        start
    ));
    assert_eq!(cdt.num_constraints(), 2);
    assert!(!add_direct_cdt_constraint(
        &mut cdt,
        &mut added,
        &mut skipped,
        start,
        start
    ));
    Ok(())
}

// A cyclic rotation and period lift can produce two roundoff-distinct
// UVs for the same authored corner. Such a chart sliver is not a native
// edge, and its omission would expose an interior vertex as a boundary.
// Compare in native coordinate units and require world-space coincidence;
// never use a global UV epsilon to erase a genuinely short edge.
fn remove_chart_corner_duplicates(curve: &mut Vec<SurfacePoint>) {
    let (min, max) = boundary_uv_bounds(std::slice::from_ref(curve));
    let slack = Point2::new(
        native_boundary_slack((min.x, max.x), 0.0).unwrap_or(0.0),
        native_boundary_slack((min.y, max.y), 0.0).unwrap_or(0.0),
    );
    let same_corner = |a: &SurfacePoint, b: &SurfacePoint| {
        (a.x - b.x).abs() <= slack.x
            && (a.y - b.y).abs() <= slack.y
            && a.point.distance(b.point) <= monstertruck_geometry::prelude::KERNEL_EPSILON
    };
    curve.dedup_by(|a, b| same_corner(a, b));
    if curve.len() > 1
        && curve
            .first()
            .zip(curve.last())
            .is_some_and(|(a, b)| same_corner(a, b))
    {
        curve.pop();
    }
}

fn classify_boundary_pieces(
    pieces: Vec<PolyBoundaryPiece>,
    surface: &impl PreMeshableSurface,
) -> (Vec<Vec<SurfacePoint>>, Vec<Vec<SurfacePoint>>) {
    let (mut closed, mut open) = (Vec::new(), Vec::new());
    for PolyBoundaryPiece(mut curve) in pieces {
        if let Some(mut lifted) = lift_periodic_winding(&curve, surface) {
            remove_chart_corner_duplicates(&mut lifted);
            open.push(lifted);
            continue;
        }
        compact_periodic_closed_loop(&mut curve, surface);
        if let Some((axis, period)) = periodic_axis_full_span(&curve, surface) {
            open.push(open_periodic_closed_loop(curve, surface, axis, period));
        } else if curve[0].uv.distance(curve[curve.len() - 1].uv)
            < DEFAULT_NUMERICAL_TOLERANCES.mesh_uv_closure
        {
            curve.pop();
            remove_chart_corner_duplicates(&mut curve);
            closed.push(curve);
        } else {
            open.push(curve);
        }
    }
    open.retain(|curve| curve.len() >= 2);
    closed.retain(|curve| curve.len() >= 2);
    (closed, open)
}

/// Check actual compact authored loops in a common periodic chart before
/// generating artificial seam or singularity connectors. In addition to
/// crossings, a coarse chord must not eject or swallow an entire inner loop.
pub(in crate::tessellation::triangulation) fn needs_boundary_refinement(
    pieces: Vec<PolyBoundaryPiece>,
    surface: &impl PreMeshableSurface,
) -> bool {
    let (mut closed, open) = classify_boundary_pieces(pieces, surface);
    let explicit_outer = closed.iter().any(|curve| loop_orientation(curve))
        || surface.parameter_bounds_are_intrinsic() != (true, true);
    normalize_closed_loop_winding(&mut closed);
    align_periodic_inner_loops(&mut closed, surface);
    let indexes = closed
        .iter()
        .map(|wire| BoundaryIndex::new(std::slice::from_ref(wire)))
        .collect::<Option<Vec<_>>>();
    let Some(indexes) = indexes else { return false };
    if indexes
        .iter()
        .enumerate()
        .any(|(i, index)| closed[i..].iter().any(|other| index.crosses(other)))
    {
        return true;
    }
    // With open periodic rings or an implicit intrinsic exterior, the
    // artificial domain has not been built yet, so only crossings are evidence.
    if !open.is_empty() || !explicit_outer || closed.len() < 2 {
        return false;
    }
    let Some(outer) = closed.iter().position(|wire| loop_orientation(wire)) else {
        return false;
    };
    (0..closed.len()).filter(|&i| i != outer).any(|i| {
        let wire = &closed[i];
        !wire.iter().all(|point| indexes[outer].contains(point.uv))
            || (0..closed.len())
                .filter(|&j| j != i && j != outer)
                .any(|j| indexes[j].encloses(wire[0].uv))
    })
}

fn close_curve_via_corners(
    surface: &impl PreMeshableSurface,
    curve: Vec<SurfacePoint>,
    corner0: Point2,
    corner1: Point2,
    tolerance: f64,
    point_cache: &mut HashMap<UvKey, Point3>,
) -> Vec<SurfacePoint> {
    let (front, back) = end_points(&curve);
    let first_corner = surface_point_with_cache(surface, corner0, point_cache);
    let second_corner = surface_point_with_cache(surface, corner1, point_cache);
    let edge0 = polyline_on_surface(surface, back, first_corner, tolerance, point_cache);
    let edge1 = polyline_on_surface(surface, first_corner, second_corner, tolerance, point_cache);
    let edge2 = polyline_on_surface(surface, second_corner, front, tolerance, point_cache);
    connect_edges([edge0, edge1, edge2, curve])
}

fn close_single_open_boundary(
    mut curve: Vec<SurfacePoint>,
    surface: &impl PreMeshableSurface,
    tolerance: f64,
    point_cache: &mut HashMap<UvKey, Point3>,
) -> Option<Vec<SurfacePoint>> {
    if let Some((axis, _)) = periodic_open_axis_full_span(&curve, surface)
        && let Some(singular_curve) = close_open_periodic_curve_to_singular(
            curve.clone(),
            surface,
            axis,
            tolerance,
            point_cache,
        )
    {
        return Some(singular_curve);
    }
    let (Some((u0, u1)), Some((v0, v1))) = surface.try_range_tuple() else {
        return None;
    };
    let (front, back) = end_points(&curve);
    let u_slack = native_boundary_slack(
        (u0, u1),
        DEFAULT_NUMERICAL_TOLERANCES.mesh_open_boundary_direction_relative,
    )?;
    let v_slack = native_boundary_slack(
        (v0, v1),
        DEFAULT_NUMERICAL_TOLERANCES.mesh_open_boundary_direction_relative,
    )?;
    if front.x < back.x - u_slack {
        normalize_range(&mut curve, 0, (u0, u1));
        Some(close_curve_via_corners(
            surface,
            curve,
            Point2::new(u1, v1),
            Point2::new(u0, v1),
            tolerance,
            point_cache,
        ))
    } else if back.x < front.x - u_slack {
        normalize_range(&mut curve, 0, (u0, u1));
        Some(close_curve_via_corners(
            surface,
            curve,
            Point2::new(u0, v0),
            Point2::new(u1, v0),
            tolerance,
            point_cache,
        ))
    } else if front.y < back.y - v_slack {
        normalize_range(&mut curve, 1, (v0, v1));
        Some(close_curve_via_corners(
            surface,
            curve,
            Point2::new(u0, v1),
            Point2::new(u0, v0),
            tolerance,
            point_cache,
        ))
    } else if back.y < front.y - v_slack {
        normalize_range(&mut curve, 1, (v0, v1));
        Some(close_curve_via_corners(
            surface,
            curve,
            Point2::new(u1, v0),
            Point2::new(u1, v1),
            tolerance,
            point_cache,
        ))
    } else {
        None
    }
}

fn close_open_boundary_pair(
    mut curve0: Vec<SurfacePoint>,
    mut curve1: Vec<SurfacePoint>,
    surface: &impl PreMeshableSurface,
    tolerance: f64,
    point_cache: &mut HashMap<UvKey, Point3>,
) -> Vec<SurfacePoint> {
    let full_period_pair_aligned = align_full_period_open_pair(&mut curve0, &mut curve1, surface);
    let ((p0, p1), (q0, q1)) = (end_points(&curve0), end_points(&curve1));
    if !full_period_pair_aligned && !p0.x.near(&p1.x) && !q0.x.near(&q1.x) {
        if let Some(period) = surface.period_u() {
            align_periodic_open_pair(&curve0, &mut curve1, 0, period);
        } else if let (Some(urange), _) = surface.try_range_tuple() {
            normalize_range(&mut curve0, 0, urange);
            normalize_range(&mut curve1, 0, urange);
        }
    } else if !full_period_pair_aligned && !p0.y.near(&p1.y) && !q0.y.near(&q1.y) {
        if let Some(period) = surface.period_v() {
            align_periodic_open_pair(&curve0, &mut curve1, 1, period);
        } else if let (_, Some(vrange)) = surface.try_range_tuple() {
            normalize_range(&mut curve0, 1, vrange);
            normalize_range(&mut curve1, 1, vrange);
        }
    }
    let ((p0, p1), (q0, q1)) = (end_points(&curve0), end_points(&curve1));
    if reversed_connector_is_shorter(
        open_pair_connector_score(p0, p1, q0, q1),
        open_pair_connector_score(p0, p1, q1, q0),
    ) {
        curve1.reverse();
    }
    let ((p0, p1), (q0, q1)) = (end_points(&curve0), end_points(&curve1));
    let edge0 = polyline_on_surface(surface, p1, q0, tolerance, point_cache);
    let edge1 = polyline_on_surface(surface, q1, p0, tolerance, point_cache);
    connect_edges([curve0, edge0, curve1, edge1])
}

fn add_surface_domain_boundary_if_needed(
    closed: &mut Vec<Vec<SurfacePoint>>,
    surface: &impl PreMeshableSurface,
    tolerance: f64,
    point_cache: &mut HashMap<UvKey, Point3>,
) {
    // A synthetic search range (e.g. the unit square of an infinite plane)
    // is not a material boundary. A collapsed trim must not turn into it.
    if surface.parameter_bounds_are_intrinsic() != (true, true)
        || closed.iter().any(|curve| loop_orientation(curve))
    {
        return;
    }
    let (Some((u0, u1)), Some((v0, v1))) = surface.try_range_tuple() else {
        return;
    };
    let corners = [
        surface_point_with_cache(surface, Point2::new(u0, v0), point_cache),
        surface_point_with_cache(surface, Point2::new(u1, v0), point_cache),
        surface_point_with_cache(surface, Point2::new(u1, v1), point_cache),
        surface_point_with_cache(surface, Point2::new(u0, v1), point_cache),
    ];
    let edge0 = polyline_on_surface(surface, corners[0], corners[1], tolerance, point_cache);
    let edge1 = polyline_on_surface(surface, corners[1], corners[2], tolerance, point_cache);
    let edge2 = polyline_on_surface(surface, corners[2], corners[3], tolerance, point_cache);
    let edge3 = polyline_on_surface(surface, corners[3], corners[0], tolerance, point_cache);
    closed.push(connect_edges([edge0, edge1, edge2, edge3]));
}

fn boundary_uv_bounds(closed: &[Vec<SurfacePoint>]) -> (Point2, Point2) {
    let (mut uv_min, mut uv_max) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for point in closed.iter().flatten() {
        uv_min.x = f64::min(uv_min.x, point.x);
        uv_min.y = f64::min(uv_min.y, point.y);
        uv_max.x = f64::max(uv_max.x, point.x);
        uv_max.y = f64::max(uv_max.y, point.y);
    }
    (uv_min, uv_max)
}

// Consecutive representatives of a certified singular orbit describe
// one physical vertex. This is a chart identity, not proximity welding:
// distinct samples on an ordinary small curved edge remain distinct.
fn singular_segment_aliases(
    loops: &[Vec<SurfacePoint>],
    surface: &impl PreMeshableSurface,
) -> Vec<(Point2, Point2)> {
    let (u_range, v_range) = surface.try_range_tuple();
    let mut aliases = Vec::new();
    for (axis, period, transverse_range) in [
        (0, surface.period_u(), v_range),
        (1, surface.period_v(), u_range),
    ] {
        let (Some(period), Some(range)) = (period, transverse_range) else {
            continue;
        };
        let Some(slack) = native_boundary_slack(
            range,
            DEFAULT_NUMERICAL_TOLERANCES.mesh_projection_parameter_relative,
        ) else {
            continue;
        };
        for wire in loops {
            for (a, b) in wire.iter().circular_tuple_windows() {
                if a.point.distance(b.point) <= super::super::KERNEL_EPSILON
                    && (a[1 - axis] - b[1 - axis]).abs() <= slack
                    && (a[axis] - b[axis]).abs() > 0.0
                    && sampled_periodic_collapse(surface, axis, a.uv, period)
                    && sampled_periodic_collapse(surface, axis, b.uv, period)
                {
                    // Projection can leave more than a handful of ULPs
                    // of transverse drift at an exact pole. Confirm the
                    // intervening chart segment also collapses spatially.
                    let middle = Point2::new(f64::midpoint(a.x, b.x), f64::midpoint(a.y, b.y));
                    if surface.evaluate(middle.x, middle.y).distance(a.point)
                        <= super::super::KERNEL_EPSILON
                        && sampled_periodic_collapse(surface, axis, middle, period)
                    {
                        aliases.push((a.uv, b.uv));
                    }
                }
            }
        }
    }
    aliases
}

fn chart_alias_root(aliases: &mut HashMap<UvKey, UvKey>, key: UvKey) -> UvKey {
    let mut root = key;
    while let Some(&next) = aliases.get(&root) {
        if next == root {
            break;
        }
        root = next;
    }
    let mut current = key;
    while let Some(&next) = aliases.get(&current) {
        if next == root {
            break;
        }
        aliases.insert(current, root);
        current = next;
    }
    root
}

fn chart_alias_map(identifications: Vec<(Point2, Point2)>) -> HashMap<UvKey, UvKey> {
    let key = |p: Point2| super::uv_key(Point2::new(spade_round(p.x), spade_round(p.y)));
    let mut aliases = HashMap::default();
    for &(a, b) in &identifications {
        let (first, second) = (key(a), key(b));
        let root_a = chart_alias_root(&mut aliases, first);
        let root_b = chart_alias_root(&mut aliases, second);
        let root = root_a.min(root_b);
        aliases.insert(root_a, root);
        aliases.insert(root_b, root);
        aliases.entry(first).or_insert(root);
        aliases.entry(second).or_insert(root);
    }
    for (a, b) in identifications {
        chart_alias_root(&mut aliases, key(a));
        chart_alias_root(&mut aliases, key(b));
    }
    aliases
}

impl PolyBoundary {
    pub(in crate::tessellation::triangulation) fn new(
        pieces: Vec<PolyBoundaryPiece>,
        surface: &impl PreMeshableSurface,
        tolerance: f64,
    ) -> Self {
        let (mut closed, mut open) = classify_boundary_pieces(pieces, surface);
        let mut point_cache = HashMap::<UvKey, Point3>::default();
        let mut identifications = Vec::new();
        match open.len() {
            1 => {
                let wire = open.remove(0);
                if let Some(winding) =
                    close_singular_winding(&wire, surface, tolerance, &mut point_cache)
                {
                    identifications = winding.identifications;
                    closed.push(winding.wire);
                } else if let Some(curve) =
                    close_single_open_boundary(wire, surface, tolerance, &mut point_cache)
                {
                    closed.push(curve);
                }
            }
            2 => {
                let first = open.remove(0);
                let second = open.remove(0);
                if let Some(winding) =
                    close_winding_pair(&first, &second, surface, tolerance, &mut point_cache)
                {
                    identifications = winding.identifications;
                    closed.push(winding.wire);
                } else {
                    closed.push(close_open_boundary_pair(
                        first,
                        second,
                        surface,
                        tolerance,
                        &mut point_cache,
                    ));
                }
            }
            _ => {}
        }
        if closed.len() == 1 && !loop_orientation(&closed[0]) {
            closed[0].reverse();
        }
        add_surface_domain_boundary_if_needed(&mut closed, surface, tolerance, &mut point_cache);
        normalize_closed_loop_winding(&mut closed);
        align_periodic_inner_loops(&mut closed, surface);
        identifications.extend(singular_segment_aliases(&closed, surface));
        let mut boundary = Self::from_closed_loops(closed);
        boundary.chart_aliases = chart_alias_map(identifications);
        boundary
    }

    pub(in crate::tessellation::triangulation) fn from_closed_loops(
        loops: Vec<Vec<SurfacePoint>>,
    ) -> Self {
        let (uv_min, uv_max) = boundary_uv_bounds(&loops);
        let relative = DEFAULT_NUMERICAL_TOLERANCES.mesh_projection_parameter_relative;
        let grid_slack = native_boundary_slack((uv_min.x, uv_max.x), relative)
            .zip(native_boundary_slack((uv_min.y, uv_max.y), relative))
            .filter(|&(u, v)| u > 0.0 && v > 0.0)
            .map(|(u, v)| Point2::new(u, v));
        let index = BoundaryIndex::new(&loops);
        Self {
            loops,
            uv_min,
            uv_max,
            index,
            grid_slack,
            chart_aliases: HashMap::default(),
        }
    }

    pub(in crate::tessellation::triangulation) fn loops(&self) -> &[Vec<SurfacePoint>] {
        &self.loops
    }

    pub(in crate::tessellation::triangulation) fn chart_identity(
        &self,
        uv: Point2,
    ) -> Option<UvKey> {
        self.chart_aliases.get(&super::uv_key(uv)).copied()
    }

    pub(in crate::tessellation::triangulation) const fn uv_min(&self) -> Point2 { self.uv_min }

    pub(in crate::tessellation::triangulation) const fn uv_max(&self) -> Point2 { self.uv_max }

    /// Whether the query is strictly included in the oriented UV domain.
    /// Exact on-edge classification is retained at every hierarchy leaf.
    pub(in crate::tessellation::triangulation) fn include(&self, point: Point2) -> bool {
        point.x.is_finite()
            && point.y.is_finite()
            && point.x >= self.uv_min.x
            && point.x <= self.uv_max.x
            && point.y >= self.uv_min.y
            && point.y <= self.uv_max.y
            && self
                .index
                .as_ref()
                .is_some_and(|index| index.contains(point))
    }

    /// Generated grid vertices must not compete with the shared boundary
    /// polyline. This is a sampling clearance, not a domain-membership test.
    pub(in crate::tessellation::triangulation) fn include_grid_sample(
        &self,
        point: Point2,
    ) -> bool {
        self.grid_slack
            .zip(self.index.as_ref())
            .is_some_and(|(slack, index)| self.include(point) && index.clear(point, slack))
    }

    pub(in crate::tessellation::triangulation) fn isoparametric_curves<S: PreMeshableSurface>(
        &self,
        surface: &S,
        options: IsoparametricCurveOptions,
    ) -> Vec<Vec<Point3>> {
        if self.loops.is_empty()
            || options.samples_per_direction == 0
            || options.segments_per_curve == 0
            || self.uv_min.x >= self.uv_max.x
            || self.uv_min.y >= self.uv_max.y
        {
            Vec::new()
        } else {
            (0..=1)
                .flat_map(|axis| {
                    self.isoparametric_axis_values(axis, options.samples_per_direction)
                        .into_iter()
                        .flat_map(move |axis_value| {
                            self.isoparametric_uv_curves(
                                axis,
                                axis_value,
                                options.segments_per_curve,
                            )
                            .into_iter()
                            .map(|curve| {
                                curve
                                    .into_iter()
                                    .map(|uv| surface.evaluate(uv.x, uv.y))
                                    .collect::<Vec<_>>()
                            })
                        })
                })
                .collect()
        }
    }

    fn isoparametric_axis_values(&self, axis: usize, count: usize) -> Vec<f64> {
        let (min, max) = match axis {
            0 => (self.uv_min.x, self.uv_max.x),
            _ => (self.uv_min.y, self.uv_max.y),
        };
        (0..count)
            .map(|index| {
                let parameter =
                    (crate::count_as_f64(index) + 1.0) / (crate::count_as_f64(count) + 1.0);
                f64::mul_add(max - min, parameter, min)
            })
            .collect()
    }

    fn isoparametric_uv_curves(
        &self,
        constant_axis: usize,
        constant_value: f64,
        segments: usize,
    ) -> Vec<Vec<Point2>> {
        let variable_axis = 1 - constant_axis;
        let (min, max) = match variable_axis {
            0 => (self.uv_min.x, self.uv_max.x),
            _ => (self.uv_min.y, self.uv_max.y),
        };
        let samples = (0..=segments)
            .map(|index| {
                let parameter = crate::count_as_f64(index) / crate::count_as_f64(segments);
                let variable_value = f64::mul_add(max - min, parameter, min);
                match constant_axis {
                    0 => Point2::new(constant_value, variable_value),
                    _ => Point2::new(variable_value, constant_value),
                }
            })
            .collect::<Vec<_>>();
        self.trim_uv_samples(samples)
    }

    fn trim_uv_samples(&self, samples: Vec<Point2>) -> Vec<Vec<Point2>> {
        let (_, mut curves, mut current) = samples.into_iter().fold(
            (
                None::<(Point2, bool)>,
                Vec::<Vec<Point2>>::new(),
                Vec::<Point2>::new(),
            ),
            |(previous, mut curves, mut current), uv| {
                let included = self.include(uv);
                if let Some((previous_uv, previous_included)) = previous
                    && previous_included != included
                {
                    let crossing =
                        self.isoparametric_boundary_crossing(previous_uv, uv, previous_included);
                    push_isoparam_uv(&mut current, crossing);
                    if previous_included {
                        push_finished_isoparam_curve(&mut curves, &mut current);
                    }
                    if included {
                        push_isoparam_uv(&mut current, crossing);
                    }
                }
                if included {
                    push_isoparam_uv(&mut current, uv);
                }
                (Some((uv, included)), curves, current)
            },
        );
        push_finished_isoparam_curve(&mut curves, &mut current);
        curves
    }

    fn isoparametric_boundary_crossing(
        &self,
        front: Point2,
        back: Point2,
        front_included: bool,
    ) -> Point2 {
        let (mut included, mut excluded) = if front_included {
            (front, back)
        } else {
            (back, front)
        };
        (0..ISOPARAM_BOUNDARY_SEARCH_ITERATIONS).for_each(|_| {
            let middle = Point2::new(
                f64::midpoint(included.x, excluded.x),
                f64::midpoint(included.y, excluded.y),
            );
            if self.include(middle) {
                included = middle;
            } else {
                excluded = middle;
            }
        });
        Point2::new(
            f64::midpoint(included.x, excluded.x),
            f64::midpoint(included.y, excluded.y),
        )
    }

    /// Inserts points and adds constraint into triangulation.
    pub(in crate::tessellation::triangulation) fn insert_to(
        &self,
        triangulation: &mut Cdt,
        boundary_map: &mut HashMap<FixedVertexHandle, Point3>,
    ) -> (usize, usize, usize) {
        let poly2tri: Vec<_> = self
            .loops
            .iter()
            .flatten()
            .map(|pt| {
                let p = [spade_round(pt.x), spade_round(pt.y)];
                triangulation.insert(SPoint2::from(p)).ok().inspect(|&idx| {
                    boundary_map.insert(idx, pt.point);
                })
            })
            .collect();
        let mut split_vertices = ConstraintVertices::new(triangulation);
        let mut counter = 0;
        let mut added_constraints = 0usize;
        let mut skipped_constraints = 0usize;
        let mut add_constraint = |front: FixedVertexHandle, back: FixedVertexHandle| {
            if front == back {
                false
            } else {
                let front_point = triangulation.vertex(front).position();
                let back_point = triangulation.vertex(back).position();
                let front_point = Point2::new(front_point.x, front_point.y);
                let back_point = Point2::new(back_point.x, back_point.y);
                let mut did_handle = false;
                for (first, second) in split_vertices
                    .chain((front, front_point), (back, back_point))
                    .tuple_windows()
                {
                    if first != second {
                        did_handle = true;
                        add_direct_cdt_constraint(
                            triangulation,
                            &mut added_constraints,
                            &mut skipped_constraints,
                            first,
                            second,
                        );
                    }
                }
                did_handle
            }
        };
        self.loops.iter().map(Vec::len).for_each(|len| {
            let range = counter..counter + len;
            counter += len;
            let mut prev: Option<usize> = None;
            range.circular_tuple_windows().for_each(|(i, j)| {
                let Some(vj) = poly2tri[j] else { return };
                if let Some(p) = prev {
                    let Some(v) = poly2tri[p] else { return };
                    if add_constraint(v, vj) {
                        prev = None;
                    }
                } else {
                    let Some(vi) = poly2tri[i] else { return };
                    if !add_constraint(vi, vj) {
                        prev = Some(i);
                    }
                }
            });
        });
        (boundary_map.len(), added_constraints, skipped_constraints)
    }
}

#[cfg(test)]
mod numerical_domain_tests {
    use super::*;

    #[test]
    fn uv_connector_choice_is_invariant_under_parameter_scale() {
        for squared_scale in [1.0e-18, 1.0, 1.0e18] {
            assert!(reversed_connector_is_shorter(
                4.0 * squared_scale,
                2.0 * squared_scale
            ));
            assert!(!reversed_connector_is_shorter(
                2.0 * squared_scale,
                4.0 * squared_scale
            ));
            assert!(!reversed_connector_is_shorter(
                2.0 * squared_scale,
                2.0 * squared_scale
            ));
        }
    }

    #[test]
    fn open_contour_uv_direction_threshold_scales_with_native_domain() {
        let policy = DEFAULT_NUMERICAL_TOLERANCES;
        let tiny =
            native_boundary_slack((0.0, 1.0e-9), policy.mesh_open_boundary_direction_relative)
                .expect("positive parameter interval");
        let unit = native_boundary_slack((0.0, 1.0), policy.mesh_open_boundary_direction_relative)
            .expect("positive parameter interval");
        assert!(tiny < 1.0e-14);
        assert!(unit > 1.0e-7);
        assert!(native_boundary_slack((1.0, 1.0), policy.mesh_boundary_wrap_relative).is_none());
    }
}
