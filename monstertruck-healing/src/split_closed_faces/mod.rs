use super::{
    AffinePoint, BoundedCurve, CurveParameter, Cut, Edge, EdgeIndex, Face, HashMap, HashSet,
    Instant, Invertible, Line, MetricSpace, Origin, ParameterBoundary2D, ParameterCurve,
    ParameterDivision1D, ParametricCurve, ParametricCurve3D, ParametricSurface3D, Point2, Point3,
    PolylineCurve, SP, SearchNearestParameter, Shell, Tolerance, Wire,
    append_unassigned_stable_ids,
};
use monstertruck_core::scalar::lift_periodic_parameter;
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use std::env;
use std::ops::Range;

type ParamBoundaryCache = HashMap<(usize, usize, bool), Option<PolylineCurve<Point2>>>;

struct ParamBoundaryInput<'a, C, Sp> {
    edges: &'a [Edge<C>],
    poly_edges: &'a [PolylineCurve<Point3>],
    param_boundary_cache: &'a mut ParamBoundaryCache,
    sp: Sp,
    tol: f64,
}

struct SplitBoundariesByDivisorInput<'a, C, S, Sp> {
    face_index: usize,
    face: &'a Face<S>,
    closed: &'a [Wire],
    divisor: (usize, usize),
    edges: &'a mut Vec<Edge<C>>,
    poly_edges: &'a mut Vec<PolylineCurve<Point3>>,
    param_boundary_cache: &'a mut ParamBoundaryCache,
    sp: Sp,
    tol: f64,
}

struct AssortBoundaryInput<'a, C, S, Sp> {
    face_index: usize,
    surface: &'a S,
    boundaries: Vec<Wire>,
    edges: &'a [Edge<C>],
    poly_edges: &'a [PolylineCurve<Point3>],
    param_boundary_cache: &'a mut ParamBoundaryCache,
    sp: Sp,
    tol: f64,
}

struct DivideFaceInput<'a, C, S, Sp> {
    face_index: usize,
    face: &'a mut Face<S>,
    new_boundaries: Vec<Wire>,
    edges: &'a [Edge<C>],
    poly_edges: &'a [PolylineCurve<Point3>],
    param_boundary_cache: &'a mut ParamBoundaryCache,
    sp: Sp,
    tol: f64,
}

pub fn split_closed_faces<C, S>(shell: &mut Shell<Point3, C, S>, tol: f64, sp: impl SP<S>) -> bool
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D, {
    let original_vertex_count = shell.vertices.len();
    let original_edge_count = shell.edges.len();
    let original_face_count = shell.faces.len();
    let debug_trace = env::var("MT_BOOL_TRACE").is_ok();
    let mut changed = false;
    let to_poly = closure_to_poly(tol);
    let mut param_boundary_cache = ParamBoundaryCache::default();
    let mut poly_edges: Vec<_> = shell
        .edges
        .iter()
        .enumerate()
        .map(|(index, edge)| {
            let started = Instant::now();
            let poly = to_poly(edge);
            if debug_trace && started.elapsed().as_secs_f64() * 1000.0 >= 10.0 {
                tracing::debug!(
                    "trace bool split_closed_faces poly_edge edge={index} elapsed_ms={:.3}",
                    started.elapsed().as_secs_f64() * 1000.0,
                );
            }
            poly
        })
        .collect();
    let len = shell.faces.len();
    (0..len).for_each(|i| {
        let started = Instant::now();
        changed |= split_face_with_non_closed_boundary(
            i,
            shell,
            &mut poly_edges,
            &mut param_boundary_cache,
            &sp,
            tol,
        );
        if debug_trace && started.elapsed().as_secs_f64() * 1000.0 >= 10.0 {
            tracing::debug!(
                "trace bool split_closed_faces non_closed face={i} elapsed_ms={:.3}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
    });
    let len = shell.faces.len();
    let closure = |i| {
        let started = Instant::now();
        let result = split_face_with_non_simple_wire(
            i,
            shell,
            &mut poly_edges,
            &mut param_boundary_cache,
            &sp,
            tol,
        );
        if debug_trace && started.elapsed().as_secs_f64() * 1000.0 >= 10.0 {
            tracing::debug!(
                "trace bool split_closed_faces non_simple face={i} elapsed_ms={:.3}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
        result
    };
    let new_faces: Vec<_> = (0..len).filter_map(closure).flatten().collect();
    changed |= !new_faces.is_empty();
    shell.faces.extend(new_faces);
    let len = shell.faces.len();
    let closure = |i| {
        let started = Instant::now();
        let result = split_face_with_concave_wire(
            i,
            shell,
            &mut poly_edges,
            &mut param_boundary_cache,
            &sp,
            tol,
        );
        if debug_trace && started.elapsed().as_secs_f64() * 1000.0 >= 10.0 {
            tracing::debug!(
                "trace bool split_closed_faces concave face={i} elapsed_ms={:.3}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
        result
    };
    let new_faces: Vec<_> = (0..len).filter_map(closure).flatten().collect();
    changed |= !new_faces.is_empty();
    shell.faces.extend(new_faces);
    append_unassigned_stable_ids(
        &mut shell.vertex_stable_ids,
        shell.vertices.len() - original_vertex_count,
    );
    append_unassigned_stable_ids(
        &mut shell.edge_stable_ids,
        shell.edges.len() - original_edge_count,
    );
    append_unassigned_stable_ids(
        &mut shell.face_stable_ids,
        shell.faces.len() - original_face_count,
    );
    changed
}

fn split_face_with_non_closed_boundary<C, S>(
    face_index: usize,
    shell: &mut Shell<Point3, C, S>,
    poly_edges: &mut Vec<PolylineCurve<Point3>>,
    param_boundary_cache: &mut ParamBoundaryCache,
    sp: impl SP<S>,
    tol: f64,
) -> bool
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D,
{
    let Some((divisor, open, closed)) = non_closed_wires_in_param_divisor(
        face_index,
        shell,
        poly_edges,
        param_boundary_cache,
        &sp,
        tol,
    ) else {
        return false;
    };
    debug_assert_eq!(open.len(), 2);
    take_vertices_to_intersections(
        divisor,
        face_index,
        shell,
        poly_edges,
        param_boundary_cache,
        &sp,
        tol,
    );
    let Shell { faces, edges, .. } = shell;
    let Some(new_boundaries) = split_boundaries_by_divisor(SplitBoundariesByDivisorInput {
        face_index,
        face: &faces[face_index],
        closed: &closed,
        divisor,
        edges,
        poly_edges,
        param_boundary_cache,
        sp: &sp,
        tol,
    }) else {
        return false;
    };
    let boundaries = &mut faces[face_index].boundaries;
    connect_open_boundaries(boundaries, new_boundaries, divisor, edges, open).is_some()
}

fn split_face_with_non_simple_wire<C, S>(
    face_index: usize,
    shell: &mut Shell<Point3, C, S>,
    poly_edges: &mut Vec<PolylineCurve<Point3>>,
    param_boundary_cache: &mut ParamBoundaryCache,
    sp: impl SP<S>,
    tol: f64,
) -> Option<Vec<Face<S>>>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D,
{
    let Face { boundaries, .. } = &shell.faces[face_index];
    let divisor = find_non_simple_wire_divisor(boundaries, &shell.edges, &shell.vertices)?;
    split_face_by_divisor(
        face_index,
        divisor,
        shell,
        poly_edges,
        param_boundary_cache,
        sp,
        tol,
    )
}

fn split_face_with_concave_wire<C, S>(
    face_index: usize,
    shell: &mut Shell<Point3, C, S>,
    poly_edges: &mut Vec<PolylineCurve<Point3>>,
    param_boundary_cache: &mut ParamBoundaryCache,
    sp: impl SP<S>,
    tol: f64,
) -> Option<Vec<Face<S>>>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D,
{
    let Face {
        boundaries,
        surface,
        ..
    } = &shell.faces[face_index];
    if boundaries.len() != 1 || boundaries[0].len() < 4 {
        return None;
    }
    let param_boundaries = create_param_boundaries(
        face_index,
        boundaries,
        surface,
        &mut ParamBoundaryInput {
            edges: &shell.edges,
            poly_edges,
            param_boundary_cache,
            sp: &sp,
            tol,
        },
    )?;
    let ordered_vertices: Vec<_> = {
        let take_front = closure_take_front(&shell.edges);
        boundaries[0]
            .iter()
            .zip(&param_boundaries[0])
            .map(|(edge_index, param_edge)| {
                param_edge.first().map(|p| (take_front(*edge_index), *p))
            })
            .collect::<Option<_>>()?
    };
    let divisor = concave_wire_divisor(&ordered_vertices)?;
    split_face_by_divisor(
        face_index,
        divisor,
        shell,
        poly_edges,
        param_boundary_cache,
        sp,
        tol,
    )
}

// --- find_non_simple_wire_divisor ---

fn find_non_simple_wire_divisor<C>(
    boundaries: &[Wire],
    edges: &[Edge<C>],
    vertices: &[Point3],
) -> Option<(usize, usize)> {
    let closure = |boundary| non_simple_wire_divisor(boundary, edges, vertices);
    boundaries.iter().cloned().find_map(closure)
}

fn non_simple_wire_divisor<C>(
    mut boundary: Wire,
    edges: &[Edge<C>],
    vertices: &[Point3],
) -> Option<(usize, usize)> {
    if boundary.len() < 2 {
        return None;
    }
    let (i0, j0) = boundary.iter().enumerate().find_map(find_loop())?;
    boundary.rotate_left(i0);
    let j0 = j0 - i0;

    let (i1, j1) = boundary
        .iter()
        .enumerate()
        .skip(j0 + 1)
        .find_map(find_loop())
        .unwrap_or((j0, boundary.len()));

    let last_index = boundary.len() - 1;
    let (k0, k1) = (
        j0.div_ceil(2).min(last_index),
        (i1 + j1).div_ceil(2).min(last_index),
    );
    let f = closure_take_front(edges);
    let pre_divisor = (f(boundary[k0]), f(boundary[k1]));
    nearest_correction(
        pre_divisor,
        &boundary[1..j0],
        &boundary[i1 + 1..j1],
        vertices,
        closure_take_front(edges),
    )
}

/// Topological 2D decisions are invariant under *independent positive affine*
/// reparameterizations of U and V. Work on a unit-square-normalized chart,
/// rather than applying physical/model-length epsilon to raw parameter units.
fn normalized_polygon(points: &[Point2]) -> Option<Vec<Point2>> {
    let (min, max) = points.iter().try_fold(
        (
            Point2::new(f64::INFINITY, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(min, max), point| {
            (point.x.is_finite() && point.y.is_finite()).then(|| {
                (
                    Point2::new(min.x.min(point.x), min.y.min(point.y)),
                    Point2::new(max.x.max(point.x), max.y.max(point.y)),
                )
            })
        },
    )?;
    let span = max - min;
    if !span.x.is_finite() || !span.y.is_finite() || span.x <= 0.0 || span.y <= 0.0 {
        return None;
    }
    points
        .iter()
        .map(|point| {
            let x = (point.x - min.x) / span.x;
            let y = (point.y - min.y) / span.y;
            (x.is_finite() && y.is_finite()).then_some(Point2::new(x, y))
        })
        .collect()
}

fn concave_wire_divisor(vertices: &[(usize, Point2)]) -> Option<(usize, usize)> {
    if vertices.len() < 4 {
        return None;
    }
    let raw_polygon: Vec<_> = vertices.iter().map(|(_, point)| *point).collect();
    let polygon = normalized_polygon(&raw_polygon)?;
    let area = PolylineCurve(polygon.clone()).area();
    let epsilon = DEFAULT_NUMERICAL_TOLERANCES.healing_polygon_normalized_geometric;
    if !area.is_finite() || area.abs() <= epsilon {
        return None;
    }
    let orientation = area.signum();
    (0..polygon.len()).find_map(|i| {
        reflex_vertex_index(&polygon, orientation, i).and_then(|_| {
            (0..polygon.len())
                .filter(|&j| diagonal_candidate_indices(i, j, polygon.len()))
                .find(|&j| diagonal_is_inside(&polygon, i, j))
                .map(|j| (vertices[i].0, vertices[j].0))
        })
    })
}

fn reflex_vertex_index(points: &[Point2], orientation: f64, index: usize) -> Option<usize> {
    let len = points.len();
    let prev = points[(index + len - 1) % len];
    let curr = points[index];
    let next = points[(index + 1) % len];
    let cross =
        (curr.y - prev.y).mul_add(-(next.x - curr.x), (curr.x - prev.x) * (next.y - curr.y));
    (orientation * cross < -DEFAULT_NUMERICAL_TOLERANCES.healing_polygon_normalized_geometric)
        .then_some(index)
}

const fn diagonal_candidate_indices(i: usize, j: usize, len: usize) -> bool {
    i != j && (i + 1) % len != j && (j + 1) % len != i
}

fn diagonal_is_inside(polygon: &[Point2], i: usize, j: usize) -> bool {
    let start = polygon[i];
    let end = polygon[j];
    let midpoint = Point2::from((start.position_vector() + end.position_vector()) * 0.5);
    polygon_contains_point(polygon, midpoint) && !diagonal_intersects_edges(polygon, i, j)
}

fn diagonal_intersects_edges(polygon: &[Point2], i: usize, j: usize) -> bool {
    (0..polygon.len()).any(|k| {
        let next = (k + 1) % polygon.len();
        if k == i || next == i || k == j || next == j {
            false
        } else {
            segments_intersect_strict(polygon[i], polygon[j], polygon[k], polygon[next])
        }
    })
}

fn segments_intersect_strict(a0: Point2, a1: Point2, b0: Point2, b1: Point2) -> bool {
    Line(a0, a1)
        .intersection(Line(b0, b1))
        .is_some_and(|(s, t, _)| {
            let eps = DEFAULT_NUMERICAL_TOLERANCES.healing_polygon_intersection_parameter;
            let unit = eps..(1.0 - eps);
            unit.contains(&s) && unit.contains(&t)
        })
}

/// Winding test in a normalized UV chart. A point on any actual edge
/// belongs to the domain; duplicated (zero-length) edges must not
/// accidentally declare the entire plane to be inside.
fn polygon_contains_point(polygon: &[Point2], point: Point2) -> bool {
    if !point.x.is_finite() || !point.y.is_finite() || polygon.is_empty() {
        return false;
    }
    let epsilon = DEFAULT_NUMERICAL_TOLERANCES.healing_polygon_normalized_geometric;
    let mut winding = 0isize;
    for (start, end) in polygon
        .iter()
        .copied()
        .zip(polygon.iter().copied().cycle().skip(1).take(polygon.len()))
    {
        if segment_contains_point(start, end, point) {
            return true;
        }
        let upward = start.y <= point.y && end.y > point.y;
        let downward = start.y > point.y && end.y <= point.y;
        if upward || downward {
            let cross = (end.y - start.y).mul_add(
                -(point.x - start.x),
                (end.x - start.x) * (point.y - start.y),
            );
            if upward && cross > epsilon {
                winding += 1;
            } else if downward && cross < -epsilon {
                winding -= 1;
            }
        }
    }
    winding != 0
}

fn segment_contains_point(start: Point2, end: Point2, point: Point2) -> bool {
    let edge = end - start;
    let rel = point - start;
    let length_squared = edge.norm_squared();
    if !length_squared.is_finite() || !rel.x.is_finite() || !rel.y.is_finite() {
        return false;
    }
    let epsilon = DEFAULT_NUMERICAL_TOLERANCES.healing_polygon_normalized_geometric;
    let nearest_fraction = if length_squared == 0.0 {
        0.0
    } else {
        (rel.dot(&edge) / length_squared).clamp(0.0, 1.0)
    };
    let nearest = start + edge * nearest_fraction;
    point.distance2(nearest) <= epsilon * epsilon
}

fn find_loop() -> impl FnMut((usize, &EdgeIndex)) -> Option<(usize, usize)> {
    let mut map = HashMap::<usize, usize>::default();
    move |(i, edge)| map.insert(edge.index, i).map(move |j| (j, i))
}

/// A seam with periodic V must have one genuinely constant nonperiodic U
/// (and vice versa). Compare the *native* interval proportion first, then
/// independently verify that moving only on this axis is spatially small.
fn same_nonperiodic_section<S: ParametricSurface3D>(
    surface: &S,
    poly_wire: &[PolylineCurve<Point2>],
    first: Point2,
    last: Point2,
    axis: usize,
    spatial_tolerance: f64,
) -> bool {
    if axis > 1
        || !spatial_tolerance.is_finite()
        || spatial_tolerance < 0.0
        || !first.x.is_finite()
        || !first.y.is_finite()
        || !last.x.is_finite()
        || !last.y.is_finite()
    {
        return false;
    }
    let (min, max) = poly_wire
        .iter()
        .flat_map(|edge| edge.iter().map(|point| point[axis]))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), value| {
            (min.min(value), max.max(value))
        });
    let span = max - min;
    if !span.is_finite() || span < 0.0 {
        return false;
    }
    let policy = DEFAULT_NUMERICAL_TOLERANCES;
    let slack = (policy.healing_seam_axis_roundoff_ulps * f64::EPSILON).mul_add(
        min.abs().max(max.abs()),
        span * policy.healing_seam_axis_relative,
    );
    if (first[axis] - last[axis]).abs() > slack {
        return false;
    }
    let mut isolated = first;
    isolated[axis] = last[axis];
    let start = surface.evaluate(first.x, first.y);
    let end = surface.evaluate(isolated.x, isolated.y);
    let distance2 = start.distance2(end);
    distance2.is_finite() && distance2 <= spatial_tolerance * spatial_tolerance
}

// --- find_non_closed_wires_in_param_divisor ---

type FindNonClosedWiresInParamDivisorResult = Option<((usize, usize), Vec<Wire>, Vec<Wire>)>;
fn non_closed_wires_in_param_divisor<C, S>(
    face_index: usize,
    Shell {
        edges,
        faces,
        vertices,
        ..
    }: &mut Shell<Point3, C, S>,
    poly_edges: &[PolylineCurve<Point3>],
    param_boundary_cache: &mut ParamBoundaryCache,
    sp: impl SP<S>,
    tol: f64,
) -> FindNonClosedWiresInParamDivisorResult
where
    C: ParametricCurve3D
        + BoundedCurve
        + ParameterBoundary2D<S>
        + TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D,
{
    let Face {
        boundaries,
        surface,
        ..
    } = &faces[face_index];
    let param_boundaries = create_param_boundaries(
        face_index,
        boundaries,
        surface,
        &mut ParamBoundaryInput {
            edges,
            poly_edges,
            param_boundary_cache,
            sp,
            tol,
        },
    )?;
    let (mut open, mut closed) = (Vec::new(), Vec::new());
    boundaries
        .iter()
        .zip(param_boundaries)
        .for_each(|(boundary, param_boundary)| {
            let poly = PolylineCurve(param_boundary.iter().flatten().copied().collect());
            match boundary_type(&poly, surface, tol) {
                BoundaryType::NotClosed => open.push((boundary, param_boundary)),
                _ => closed.push((boundary, param_boundary)),
            }
        });
    if open.len() != 2 {
        return None;
    }
    let take_front = &closure_take_front(edges);
    let find_nearest_to_ends = move |i: usize, u0: f64, up: f64| {
        move |(edge_index, poly): ZippedEdge<'_>| {
            let u = poly.first()?[i];
            let shifted = get_mindiff(u, u0, up)?;
            Some((take_front(*edge_index), (shifted - u0).abs()))
        }
    };
    let create_pre_divisor = move |(wire, poly_wire): ZippedWire<'_>| {
        let (u_range, v_range) = surface.try_range_tuple();
        let (up, vp) = (surface.period_u(), surface.period_v());
        let p = *poly_wire.first()?.first()?;
        let q = *poly_wire.last()?.last()?;
        let vertices: Vec<(usize, f64)> =
            if same_nonperiodic_section(surface, poly_wire, p, q, 0, tol) {
                if let (Some(vp), Some((v0, _))) = (vp, v_range) {
                    let closure = find_nearest_to_ends(1, v0, vp);
                    wire.iter().zip(poly_wire).map(closure).collect()
                } else {
                    None
                }
            } else if same_nonperiodic_section(surface, poly_wire, p, q, 1, tol) {
                if let (Some(up), Some((u0, _))) = (up, u_range) {
                    let closure = find_nearest_to_ends(0, u0, up);
                    wire.iter().zip(poly_wire).map(closure).collect()
                } else {
                    None
                }
            } else {
                None
            }?;
        vertices
            .into_iter()
            .min_by(|(_, x), (_, y)| x.total_cmp(y))
            .map(|(v, _)| v)
    };
    let pre_divisor_vec = open
        .iter()
        .map(|entry| create_pre_divisor((entry.0, &entry.1)))
        .collect::<Option<Vec<_>>>()?;
    let open: Vec<_> = open.into_iter().map(|(wire, _)| wire.clone()).collect();
    let closed: Vec<_> = closed.into_iter().map(|(wire, _)| wire.clone()).collect();
    let divisor = nearest_correction(
        (pre_divisor_vec[0], pre_divisor_vec[1]),
        &open[0],
        &open[1],
        vertices,
        take_front,
    )?;
    Some((divisor, open, closed))
}

// --- split_face_by_divisor ---

fn split_face_by_divisor<C, S>(
    face_index: usize,
    divisor: (usize, usize),
    shell: &mut Shell<Point3, C, S>,
    poly_edges: &mut Vec<PolylineCurve<Point3>>,
    param_boundary_cache: &mut ParamBoundaryCache,
    sp: impl SP<S>,
    tol: f64,
) -> Option<Vec<Face<S>>>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterBoundary2D<S>
        + ParameterDivision1D<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D,
{
    take_vertices_to_intersections(
        divisor,
        face_index,
        shell,
        poly_edges,
        param_boundary_cache,
        &sp,
        tol,
    );
    let face = &shell.faces[face_index];
    let new_boundaries = split_boundaries_by_divisor(SplitBoundariesByDivisorInput {
        face_index,
        face,
        closed: &face.boundaries,
        divisor,
        edges: &mut shell.edges,
        poly_edges,
        param_boundary_cache,
        sp: &sp,
        tol,
    })?;
    divide_face(DivideFaceInput {
        face_index,
        face: &mut shell.faces[face_index],
        new_boundaries,
        edges: &shell.edges,
        poly_edges,
        param_boundary_cache,
        sp: &sp,
        tol,
    })
}

fn take_vertices_to_intersections<C, S>(
    divisor: (usize, usize),
    face_index: usize,
    Shell {
        vertices,
        edges,
        faces,
        ..
    }: &mut Shell<Point3, C, S>,
    poly_edges: &mut Vec<PolylineCurve<Point3>>,
    param_boundary_cache: &mut ParamBoundaryCache,
    sp: impl SP<S>,
    tol: f64,
) -> Option<()>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + ParameterDivision1D<Point = Point3>,
    S: ParametricSurface3D,
{
    let Face {
        ref boundaries,
        ref surface,
        ..
    } = faces[face_index];
    let param_boundaries = create_param_boundaries(
        face_index,
        boundaries,
        surface,
        &mut ParamBoundaryInput {
            edges,
            poly_edges,
            param_boundary_cache,
            sp: &sp,
            tol,
        },
    )?;
    let (v0, v1) = divisor;
    let Face {
        ref boundaries,
        ref surface,
        ..
    } = faces[face_index];
    let p = zip_boundaries(boundaries, &param_boundaries)
        .find_map(closure_find_vertex_parameter(v0, edges))?;
    let q = zip_boundaries(boundaries, &param_boundaries)
        .find_map(closure_find_vertex_parameter(v1, edges))?;
    let periods = (surface.period_u(), surface.period_v());
    let q = nearest_periodic_parameter(q, p, periods)?;
    let pcurve = ParameterCurve::new(Line(p, q), surface.clone());
    let cut_edge = |(edge_index, param_edge): ZippedEdge<'_>| {
        let index = edge_index.index;
        let vec = enumerate_intersections(&edges[index], param_edge, &pcurve)?;
        if vec.is_empty() {
            return Some(None);
        }
        let erange = cut_edge_by_intersections(index, vec, edges, poly_edges, vertices, tol);
        Some(Some((index, erange)))
    };
    let new_edges = zip_boundaries(boundaries, &param_boundaries)
        .map(cut_edge)
        .collect::<Option<Vec<_>>>()?;
    let mut insert = |(index, erange): (usize, Range<usize>)| {
        faces
            .iter_mut()
            .flat_map(|face| &mut face.boundaries)
            .for_each(|wire| insert_new_edges(wire, index, erange.clone()));
    };
    let mut changed = false;
    new_edges.into_iter().flatten().for_each(|entry| {
        changed = true;
        insert(entry);
    });
    if changed {
        param_boundary_cache.clear();
    }
    Some(())
}

fn closure_find_vertex_parameter<C>(
    v: usize,
    edges: &[Edge<C>],
) -> impl Fn(ZippedEdge<'_>) -> Option<Point2> + '_ {
    let take_front = closure_take_front(edges);
    move |(edge_index, param_edge): ZippedEdge<'_>| {
        if v == take_front(*edge_index) {
            Some(param_edge[0])
        } else {
            None
        }
    }
}

fn enumerate_intersections<C, S>(
    edge: &Edge<C>,
    param_edge: &PolylineCurve<Point2>,
    pcurve: &ParameterCurve<Line<Point2>, S>,
) -> Option<Vec<(f64, Point3)>>
where
    C: ParametricCurve3D + SearchNearestParameter<CurveParameter, Point = Point3>,
    S: ParametricSurface3D,
{
    let rough_intersections = intersections_between_line_polyline(*pcurve.curve(), param_edge);
    let intersections = exact_intersections(rough_intersections, pcurve, &edge.curve)?;
    Some(intersections)
}

fn intersections_between_line_polyline(
    line: Line<Point2>,
    param_edge: &PolylineCurve<Point2>,
) -> Vec<f64> {
    let filter = |p: &[Point2]| {
        let (s, t, _) = line.intersection(Line(p[0], p[1]))?;
        let unit = 0.0..1.0;
        if unit.contains(&s) && unit.contains(&t) {
            Some(s)
        } else {
            None
        }
    };
    let mut vec: Vec<_> = param_edge.windows(2).filter_map(filter).collect();
    if !vec.is_empty() {
        let (Some(first), Some(last)) = (param_edge.first().copied(), param_edge.last().copied())
        else {
            return vec;
        };
        if line.distance_to_point(first).so_small() {
            vec.remove(0);
        }
        if line.distance_to_point(last).so_small() {
            vec.pop();
        }
    }
    vec
}

fn exact_intersections<C, S>(
    naive_intersections: Vec<f64>,
    pcurve: &ParameterCurve<Line<Point2>, S>,
    curve: &C,
) -> Option<Vec<(f64, Point3)>>
where
    C: ParametricCurve3D + SearchNearestParameter<CurveParameter, Point = Point3>,
    S: ParametricSurface3D,
{
    let closure = |t| {
        let (_, t, p) = search_intersection(pcurve, curve, t)?;
        Some((t, p))
    };
    let mut res = naive_intersections
        .into_iter()
        .map(closure)
        .collect::<Option<Vec<_>>>()?;
    res.sort_by(|(s, _), (t, _)| s.total_cmp(t));
    Some(res)
}

fn search_intersection<C, S>(
    pcurve: &ParameterCurve<Line<Point2>, S>,
    curve: &C,
    mut t0: f64,
) -> Option<(f64, f64, Point3)>
where
    C: ParametricCurve3D + SearchNearestParameter<CurveParameter, Point = Point3>,
    S: ParametricSurface3D,
{
    let mut previous0 = t0;
    let mut previous1 = None;
    for _ in 0..100 {
        let p = pcurve.evaluate(t0);
        let t1 = curve.search_nearest_parameter(p, previous1, 100)?;
        let q = curve.evaluate(t1);
        t0 = pcurve.search_nearest_parameter(q, t0, 100)?;
        if let Some(previous1) = previous1
            && previous0.near(&t0)
            && previous1.near(&t1)
        {
            return Some((t0, t1, pcurve.evaluate(t0)));
        }
        previous0 = t0;
        previous1 = Some(t1);
    }
    None
}

fn cut_edge_by_intersections<C>(
    edge_index: usize,
    intersections: Vec<(f64, Point3)>,
    edges: &mut Vec<Edge<C>>,
    poly_edges: &mut Vec<PolylineCurve<Point3>>,
    vertices: &mut Vec<Point3>,
    tol: f64,
) -> Range<usize>
where
    C: Cut<Point = Point3> + ParameterDivision1D<Point = Point3>,
{
    let edge = &mut edges[edge_index];
    let vfirst = vertices.len();
    vertices.extend(intersections.iter().map(|(_, p)| *p));
    let original_back = edge.vertices.1;
    let later_segments: Vec<_> = intersections
        .into_iter()
        .rev()
        .map(|(t, _)| edge.curve.cut(t))
        .collect();
    let new_edges: Vec<_> = later_segments
        .into_iter()
        .rev()
        .enumerate()
        .map(|(i, curve)| Edge {
            vertices: (
                vfirst + i,
                if i + 1 == vertices.len() - vfirst {
                    original_back
                } else {
                    vfirst + i + 1
                },
            ),
            curve,
        })
        .collect();
    let to_poly = closure_to_poly(tol);
    poly_edges[edge_index] = to_poly(edge);
    poly_edges.extend(new_edges.iter().map(to_poly));
    let Some(first_new_vertex) = (vfirst..vertices.len()).next() else {
        return edges.len()..edges.len();
    };
    edge.vertices.1 = first_new_vertex;
    let efirst = edges.len();
    edges.extend(new_edges);
    efirst..edges.len()
}

fn insert_new_edges(wire: &mut Wire, pivot_edge_index: usize, inserted_range: Range<usize>) {
    let positions = wire
        .iter()
        .enumerate()
        .filter_map(|(i, edge_index)| (edge_index.index == pivot_edge_index).then_some(i))
        .collect::<Vec<usize>>();
    positions.into_iter().rev().for_each(|i| {
        let orientation = wire[i].orientation;
        let ei = |index| EdgeIndex { index, orientation };
        if orientation {
            let tmp_wire = wire.split_off(i + 1);
            wire.extend(inserted_range.clone().map(ei));
            wire.extend(tmp_wire);
        } else {
            let tmp_wire = wire.split_off(i);
            wire.extend(inserted_range.clone().rev().map(ei));
            wire.extend(tmp_wire);
        }
    });
}

// --- split boundaries ---

fn split_boundaries_by_divisor<C, S, Sp>(
    input: SplitBoundariesByDivisorInput<'_, C, S, Sp>,
) -> Option<Vec<Wire>>
where
    C: ParametricCurve3D
        + BoundedCurve
        + ParameterBoundary2D<S>
        + TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D,
    Sp: SP<S>, {
    let SplitBoundariesByDivisorInput {
        face_index,
        face: Face {
            boundaries,
            surface,
            ..
        },
        closed,
        divisor,
        edges,
        poly_edges,
        param_boundary_cache,
        sp,
        tol,
    } = input;
    let param_boundaries = create_param_boundaries(
        face_index,
        boundaries,
        surface,
        &mut ParamBoundaryInput {
            edges,
            poly_edges,
            param_boundary_cache,
            sp,
            tol,
        },
    )?;
    let param_vertices = create_param_vertices(boundaries, &param_boundaries, edges)?;
    let mut duplicated_edges = duplicated_edges(boundaries.iter().flatten().map(|ei| ei.index));
    let vertices_on_divisor =
        enumerate_vertices_on_divisor(divisor, &param_vertices, surface, tol)?;
    let new_edges = create_new_edges(&vertices_on_divisor, poly_edges, surface, tol)?;
    let (new_edge_range, new_edge_indices) = signup_new_edges(edges, new_edges);
    duplicated_edges.extend(new_edge_range);
    let edge_iter = closed.iter().flatten().copied().chain(new_edge_indices);
    let vemap = create_vemap(edges, edge_iter);
    construct_boundaries(vemap, edges, &duplicated_edges)
}

// --- create_param_boundaries ---

/// Choose the nearest representative of each periodic parameter axis,
/// independent of how many turns the input point is from its reference.
fn nearest_periodic_parameter(
    point: Point2,
    reference: Point2,
    periods: (Option<f64>, Option<f64>),
) -> Option<Point2> {
    if !point.x.is_finite()
        || !point.y.is_finite()
        || !reference.x.is_finite()
        || !reference.y.is_finite()
    {
        return None;
    }
    Some(Point2::new(
        periods
            .0
            .map_or(Some(point.x), |p| get_mindiff(point.x, reference.x, p))?,
        periods
            .1
            .map_or(Some(point.y), |p| get_mindiff(point.y, reference.y, p))?,
    ))
}

fn boundary_to_exact_param_polys<C, S>(
    face_index: usize,
    boundaries: &[Wire],
    surface: &S,
    edges: &[Edge<C>],
    param_boundary_cache: &mut ParamBoundaryCache,
    tol: f64,
) -> Option<Vec<Vec<PolylineCurve<Point2>>>>
where
    C: ParameterBoundary2D<S>,
    S: ParametricSurface3D,
{
    let periods = (surface.period_u(), surface.period_v());
    let mut previous = None;
    boundaries
        .iter()
        .map(|boundary| {
            boundary
                .iter()
                .map(|edge_index| {
                    let key = (face_index, edge_index.index, edge_index.orientation);
                    let mut poly = param_boundary_cache
                        .entry(key)
                        .or_insert_with(|| {
                            edges[edge_index.index]
                                .curve
                                .parameter_boundary_2d(surface, tol)
                                .map(PolylineCurve)
                        })
                        .clone()?;
                    if !edge_index.orientation {
                        poly.reverse();
                    }
                    let normalized = poly
                        .into_iter()
                        .map(|point| {
                            let adjusted = if let Some(reference) = previous {
                                nearest_periodic_parameter(point, reference, periods)?
                            } else {
                                point
                            };
                            previous = Some(adjusted);
                            Some(adjusted)
                        })
                        .collect::<Option<Vec<_>>>()?;
                    Some(PolylineCurve(normalized))
                })
                .collect()
        })
        .collect()
}

fn create_param_boundaries<C, S, Sp>(
    face_index: usize,
    boundaries: &[Wire],
    surface: &S,
    input: &mut ParamBoundaryInput<'_, C, Sp>,
) -> Option<Vec<Vec<PolylineCurve<Point2>>>>
where
    C: ParameterBoundary2D<S>,
    S: ParametricSurface3D,
    Sp: SP<S>,
{
    boundary_to_exact_param_polys(
        face_index,
        boundaries,
        surface,
        input.edges,
        input.param_boundary_cache,
        input.tol,
    )
    .or_else(|| {
        let closure = |boundary: &Wire| {
            boundary_to_param_polys(boundary, surface, input.poly_edges, &input.sp, input.tol)
        };
        boundaries.iter().map(closure).collect()
    })
}

fn boundary_to_param_polys<S: ParametricSurface3D>(
    boundary: &Wire,
    surface: &S,
    poly_edges: &[PolylineCurve<Point3>],
    sp: impl SP<S>,
    tol: f64,
) -> Option<Vec<PolylineCurve<Point2>>> {
    let get_poly = closure_get_poly(poly_edges);
    let poly_boundary: Vec<_> = boundary.iter().copied().map(get_poly).collect();
    let poly_wire_iter = PolyWireIter::try_new(&poly_boundary)?;
    let closure = poly_project_to_uv(surface, sp);
    let mut long_poly = poly_wire_iter.map(closure).collect::<Option<Vec<_>>>()?;
    boundary_into_domain(&mut long_poly, surface, tol)?;
    if long_poly.is_empty() {
        return None;
    }
    let mut vec = vec![long_poly.remove(0)];
    let split_into_2dpoly = move |poly: &PolylineCurve<_>| {
        let latter = long_poly.split_off(poly.len() - 1);
        vec.append(&mut long_poly);
        let mut res = Vec::new();
        res.append(&mut vec);
        if let Some(last) = res.last().copied() {
            vec.push(last);
        }
        long_poly = latter;
        PolylineCurve(res)
    };
    Some(poly_boundary.iter().map(split_into_2dpoly).collect())
}

struct PolyWireIter<'a, P> {
    current: std::slice::Iter<'a, P>,
    stock: std::vec::IntoIter<std::slice::Iter<'a, P>>,
}

impl<'a, P> PolyWireIter<'a, P> {
    fn try_new<I: AsRef<[P]> + 'a>(vec: &'a [I]) -> Option<Self> {
        let iters: Vec<_> = vec.iter().map(|v| v.as_ref().iter()).collect();
        let mut stock = iters.into_iter();
        Some(Self {
            current: stock.next()?,
            stock,
        })
    }
}

impl<P: Copy> Iterator for PolyWireIter<'_, P> {
    type Item = P;
    fn next(&mut self) -> Option<Self::Item> {
        if let Some(next) = self.current.next() {
            Some(*next)
        } else {
            self.current = self.stock.next()?;
            self.current.next()?;
            self.current.next().copied()
        }
    }
}

fn poly_project_to_uv<'a, S: ParametricSurface3D>(
    surface: &'a S,
    sp: impl SP<S> + 'a,
) -> impl FnMut(Point3) -> Option<Point2> + 'a {
    let (up, vp) = (surface.period_u(), surface.period_v());
    let mut previous = None;
    move |pt| {
        let (mut u, mut v) = sp(surface, pt, previous)?;
        if let (Some(up), Some((u0, _))) = (up, previous) {
            u = get_mindiff(u, u0, up)?;
        }
        if let (Some(vp), Some((_, v0))) = (vp, previous) {
            v = get_mindiff(v, v0, vp)?;
        }
        previous = Some((u, v));
        Some(Point2::new(u, v))
    }
}

/// The unique nearest native-period representative (apart from exact half
/// period ties), without a fixed number-of-turns search window.
fn get_mindiff(value: f64, previous: f64, period: f64) -> Option<f64> {
    if !value.is_finite() || !previous.is_finite() || !period.is_finite() || period <= 0.0 {
        return None;
    }
    let corrected = lift_periodic_parameter(value, previous, period);
    corrected.is_finite().then_some(corrected)
}

/// A periodic cross-section is singular only when sampling its entire
/// native period stays at the same physical point, not because the raw
/// derivative measured in model-length/native-UV happens to be small.
fn collapsed_periodic_section<S: ParametricSurface3D>(
    surface: &S,
    uv: Point2,
    periodic_axis: usize,
    period: f64,
    spatial_tolerance: f64,
) -> bool {
    if periodic_axis > 1
        || !period.is_finite()
        || period <= 0.0
        || !uv.x.is_finite()
        || !uv.y.is_finite()
        || !spatial_tolerance.is_finite()
        || spatial_tolerance < 0.0
    {
        return false;
    }
    let point = surface.evaluate(uv.x, uv.y);
    [0.25_f64, 0.5, 0.75, 1.0].into_iter().all(|fraction| {
        let mut sample = uv;
        sample[periodic_axis] = fraction.mul_add(period, uv[periodic_axis]);
        let other = surface.evaluate(sample.x, sample.y);
        let distance2 = point.distance2(other);
        distance2.is_finite() && distance2 <= spatial_tolerance * spatial_tolerance
    })
}

/// Check native UV seam residual independently on each axis, not via a
/// world-distance approximate-equality predicate.
fn sequence_uv_closed(points: &[Point2]) -> bool {
    let (Some(first), Some(last)) = (points.first(), points.last()) else {
        return false;
    };
    (0..2).all(|axis| {
        let (min, max) = points
            .iter()
            .map(|p| p[axis])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), x| {
                (min.min(x), max.max(x))
            });
        let span = max - min;
        if !span.is_finite() || span < 0.0 {
            return false;
        }
        let policy = DEFAULT_NUMERICAL_TOLERANCES;
        let slack = (policy.healing_boundary_uv_roundoff_ulps * f64::EPSILON).mul_add(
            min.abs().max(max.abs()),
            span * policy.healing_boundary_uv_relative,
        );
        (first[axis] - last[axis]).abs() <= slack
    })
}

/// Translate an unwrapped boundary to its native periodic chart and close
/// a seam only when a real singular physical endpoint is established.
fn boundary_into_domain<S: ParametricSurface3D>(
    vec: &mut Vec<Point2>,
    surface: &S,
    spatial_tolerance: f64,
) -> Option<()> {
    if vec.is_empty()
        || !spatial_tolerance.is_finite()
        || spatial_tolerance < 0.0
        || !vec.iter().all(|p| p.x.is_finite() && p.y.is_finite())
    {
        return None;
    }
    let (up, vp) = (surface.period_u(), surface.period_v());
    let (u_range, v_range) = surface.try_range_tuple();
    let intrinsic = surface.parameter_bounds_are_intrinsic();
    let count = num_traits::ToPrimitive::to_f64(&vec.len())?;
    // A rounded large integer would bias periodic-centroid projection.
    if num_traits::ToPrimitive::to_usize(&count)? != vec.len() {
        return None;
    }
    let origin = vec[0];
    let mean = vec.iter().fold((0.0, 0.0), |(u, v), p| {
        (u + (p.x - origin.x) / count, v + (p.y - origin.y) / count)
    });
    let mean = Point2::new(origin.x + mean.0, origin.y + mean.1);
    for (axis, period, range, bounded) in [
        (0usize, up, u_range, intrinsic.0),
        (1usize, vp, v_range, intrinsic.1),
    ] {
        if let Some(period) = period {
            if !period.is_finite() || period <= 0.0 {
                return None;
            }
            if bounded && let Some((min, _)) = range {
                if !min.is_finite() || !mean[axis].is_finite() {
                    return None;
                }
                let turns = ((mean[axis] - min) / period).floor();
                if !turns.is_finite() {
                    return None;
                }
                for point in vec.iter_mut() {
                    point[axis] = (-turns).mul_add(period, point[axis]);
                }
            }
        }
    }
    if !vec.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
        return None;
    }
    let first = *vec.first()?;
    let last = *vec.last()?;
    if !sequence_uv_closed(vec) {
        let first_position = surface.evaluate(first.x, first.y);
        let last_position = surface.evaluate(last.x, last.y);
        let separation2 = first_position.distance2(last_position);
        if separation2.is_finite()
            && separation2 <= spatial_tolerance * spatial_tolerance
            && [(0usize, up), (1usize, vp)]
                .into_iter()
                .any(|(axis, period)| {
                    period.is_some_and(|p| {
                        collapsed_periodic_section(surface, last, axis, p, spatial_tolerance)
                    })
                })
        {
            vec.push(first);
        }
    }
    Some(())
}

// --- create_param_vertices ---

fn create_param_vertices<C>(
    boundaries: &[Wire],
    param_boundaries: &[Vec<PolylineCurve<Point2>>],
    edges: &[Edge<C>],
) -> Option<HashMap<usize, Point2>> {
    let take_front = closure_take_front(edges);
    zip_boundaries(boundaries, param_boundaries)
        .map(|(edge_index, param_edge)| param_edge.first().map(|p| (take_front(*edge_index), *p)))
        .collect()
}

// --- duplicated_edges ---

fn duplicated_edges(edges: impl Iterator<Item = usize>) -> HashSet<usize> {
    let mut done = HashSet::default();
    edges.filter(move |index| !done.insert(*index)).collect()
}

// --- enumerate_vertices_on_divisor ---

/// The divisor endpoints are nearest periodic representatives, hence
/// the segment spans at most half a period along each periodic axis. After
/// centering on its midpoint, the candidate at that shift and ±1 neighbors
/// exhaust all representatives which can be close to the finite segment.
fn periodic_candidates_near_segment(
    point: Point2,
    midpoint: Point2,
    (up, vp): (Option<f64>, Option<f64>),
) -> Option<Vec<Point2>> {
    let axis = |value, reference, period: Option<f64>| -> Option<Vec<f64>> {
        if let Some(period) = period {
            let center = get_mindiff(value, reference, period)?;
            Some(
                [-1.0_f64, 0.0, 1.0]
                    .into_iter()
                    .filter_map(|delta| {
                        let coordinate = delta.mul_add(period, center);
                        coordinate.is_finite().then_some(coordinate)
                    })
                    .collect(),
            )
        } else {
            value.is_finite().then_some(vec![value])
        }
    };
    let us = axis(point.x, midpoint.x, up)?;
    let vs = axis(point.y, midpoint.y, vp)?;
    Some(
        itertools::iproduct!(us, vs)
            .map(|(u, v)| Point2::new(u, v))
            .collect(),
    )
}

fn enumerate_vertices_on_divisor<S: ParametricSurface3D>(
    divisor: (usize, usize),
    param_vertices: &HashMap<usize, Point2>,
    surface: &S,
    spatial_tolerance: f64,
) -> Option<Vec<(f64, (usize, Point2))>> {
    if !spatial_tolerance.is_finite() || spatial_tolerance < 0.0 {
        return None;
    }
    let (v0, v1) = divisor;
    let (p, original_q) = (*param_vertices.get(&v0)?, *param_vertices.get(&v1)?);
    let periods = (surface.period_u(), surface.period_v());
    let q = nearest_periodic_parameter(original_q, p, periods)?;
    let (min, max) = param_vertices.values().chain([&p, &q]).try_fold(
        (
            Point2::new(f64::INFINITY, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(min, max), point| {
            (point.x.is_finite() && point.y.is_finite()).then(|| {
                (
                    Point2::new(min.x.min(point.x), min.y.min(point.y)),
                    Point2::new(max.x.max(point.x), max.y.max(point.y)),
                )
            })
        },
    )?;
    let spans = max - min;
    let scales = [periods.0.unwrap_or(spans.x), periods.1.unwrap_or(spans.y)];
    if !scales
        .iter()
        .all(|scale| scale.is_finite() && *scale >= 0.0)
    {
        return None;
    }
    let normalized_difference = |a: Point2, b: Point2| -> Point2 {
        Point2::new(
            if scales[0] > 0.0 {
                (a.x - b.x) / scales[0]
            } else {
                0.0
            },
            if scales[1] > 0.0 {
                (a.y - b.y) / scales[1]
            } else {
                0.0
            },
        )
    };
    let direction = normalized_difference(q, p);
    let direction2 = direction.x.mul_add(direction.x, direction.y * direction.y);
    if !direction2.is_finite() || direction2 <= 0.0 {
        return None;
    }
    let midpoint = Point2::new(
        0.5_f64.mul_add(q.x - p.x, p.x),
        0.5_f64.mul_add(q.y - p.y, p.y),
    );
    let epsilon = DEFAULT_NUMERICAL_TOLERANCES.healing_divisor_parameter_relative;
    let max_distance2 = spatial_tolerance * spatial_tolerance;
    let mut found = param_vertices
        .iter()
        .filter_map(|(vertex, original_uv)| {
            let candidates = periodic_candidates_near_segment(*original_uv, midpoint, periods)?;
            candidates
                .into_iter()
                .filter_map(|uv| {
                    let relative = normalized_difference(uv, p);
                    let parameter =
                        relative.x.mul_add(direction.x, relative.y * direction.y) / direction2;
                    if !parameter.is_finite() || parameter < -epsilon || parameter > 1.0 + epsilon {
                        return None;
                    }
                    let parameter = parameter.clamp(0.0, 1.0);
                    let error_u = parameter.mul_add(-direction.x, relative.x);
                    let error_v = parameter.mul_add(-direction.y, relative.y);
                    let residual2 = error_u.mul_add(error_u, error_v * error_v);
                    if !residual2.is_finite() || residual2 > epsilon * epsilon {
                        return None;
                    }
                    let on_divisor = Point2::new(
                        parameter.mul_add(q.x - p.x, p.x),
                        parameter.mul_add(q.y - p.y, p.y),
                    );
                    let lhs = surface.evaluate(uv.x, uv.y);
                    let rhs = surface.evaluate(on_divisor.x, on_divisor.y);
                    let distance2 = lhs.distance2(rhs);
                    (distance2.is_finite() && distance2 <= max_distance2)
                        .then_some((parameter, (*vertex, uv)))
                })
                .min_by(|left, right| left.0.total_cmp(&right.0).then(left.1.0.cmp(&right.1.0)))
        })
        .collect::<Vec<_>>();
    found.sort_by(|lhs, rhs| lhs.0.total_cmp(&rhs.0).then(lhs.1.0.cmp(&rhs.1.0)));
    // Different topological vertices must remain distinct even if their
    // projected UV coordinates coincide, or the wire parity changes.
    found.dedup_by(|lhs, rhs| lhs.1.0 == rhs.1.0);
    (found.len() % 2 == 0).then_some(found)
}

// --- create_new_edges ---

fn create_new_edges<C, S>(
    vertices_on_divisor: &[(f64, (usize, Point2))],
    poly_edges: &mut Vec<PolylineCurve<Point3>>,
    surface: &S,
    tol: f64,
) -> Option<Vec<Edge<C>>>
where
    C: TryFrom<ParameterCurve<Line<Point2>, S>>,
    S: ParametricSurface3D,
{
    if !vertices_on_divisor.len().is_multiple_of(2) {
        return None;
    }
    let make_edge = move |p: &[(f64, (usize, Point2))]| {
        if p.len() < 2 {
            return None;
        }
        let ((_, (v0, uv0)), (_, (v1, uv1))) = (p[0], p[1]);
        let pcurve = ParameterCurve::new(Line(uv0, uv1), surface.clone());
        poly_edges.push(PolylineCurve::from_curve(&pcurve, (0.0, 1.0), tol));
        Some(Edge {
            vertices: (v0, v1),
            curve: C::try_from(pcurve).ok()?,
        })
    };
    vertices_on_divisor.chunks(2).map(make_edge).collect()
}

// --- signup new edges ---

fn signup_new_edges<C>(
    edges: &mut Vec<Edge<C>>,
    new_edges: Vec<Edge<C>>,
) -> (Range<usize>, impl Iterator<Item = EdgeIndex> + use<C>) {
    let len = edges.len();
    edges.extend(new_edges);
    let new_edge_indices = (len..edges.len()).flat_map(move |index| {
        let ei = |orientation: bool| EdgeIndex { index, orientation };
        [ei(true), ei(false)]
    });
    (len..edges.len(), new_edge_indices)
}

// --- create_vemap ---

fn create_vemap<C>(
    edges: &[Edge<C>],
    edge_iter: impl Iterator<Item = EdgeIndex>,
) -> HashMap<usize, Vec<EdgeIndex>> {
    let mut vemap = HashMap::<usize, Vec<EdgeIndex>>::default();
    let take_front = closure_take_front(edges);
    edge_iter.for_each(|edge_index| {
        let v = take_front(edge_index);
        vemap.entry(v).or_insert_with(Vec::new).push(edge_index);
    });
    vemap
}

// --- construct boundaries ---

fn construct_boundaries<C>(
    mut vemap: HashMap<usize, Vec<EdgeIndex>>,
    edges: &[Edge<C>],
    new_edge_range: &HashSet<usize>,
) -> Option<Vec<Wire>> {
    let take_back = closure_take_back(edges);
    let mut new_boundaries = Vec::new();
    while !vemap.is_empty() {
        let start = *vemap.keys().min()?;
        let mut edge_index = {
            let vec = vemap.get_mut(&start)?;
            vec.pop()?
        };
        if let Some(vec) = vemap.get(&start)
            && vec.is_empty()
        {
            vemap.remove(&start);
        }
        let mut wire = Vec::new();
        loop {
            wire.push(edge_index);
            let v = take_back(edge_index);
            if v == start {
                break;
            }
            let next_edge = {
                let vec = vemap.get_mut(&v)?;
                match vec.len() {
                    1 => vec.pop()?,
                    2 => {
                        let current_is_new = new_edge_range.contains(&edge_index.index);
                        let candidate_is_new = new_edge_range.contains(&vec[0].index);
                        let index = usize::from(current_is_new == candidate_is_new);
                        vec.remove(index)
                    }
                    _ => return None,
                }
            };
            if let Some(vec) = vemap.get(&v)
                && vec.is_empty()
            {
                vemap.remove(&v);
            }
            edge_index = next_edge;
        }
        new_boundaries.push(wire);
    }
    Some(new_boundaries)
}

fn assort_boundary<C, S, Sp>(input: AssortBoundaryInput<'_, C, S, Sp>) -> Option<Vec<Vec<Wire>>>
where
    C: ParameterBoundary2D<S>,
    S: ParametricSurface3D,
    Sp: SP<S>, {
    let AssortBoundaryInput {
        face_index,
        surface,
        boundaries,
        edges,
        poly_edges,
        param_boundary_cache,
        sp,
        tol,
    } = input;
    let (mut positives, mut negatives) = (Vec::new(), Vec::new());
    let param_boundaries = create_param_boundaries(
        face_index,
        &boundaries,
        surface,
        &mut ParamBoundaryInput {
            edges,
            poly_edges,
            param_boundary_cache,
            sp,
            tol,
        },
    )?;
    boundaries
        .into_iter()
        .zip(param_boundaries)
        .try_for_each(|(boundary, param_boundary)| {
            let poly_boundary = PolylineCurve(param_boundary.into_iter().flatten().collect());
            match boundary_type(&poly_boundary, surface, tol) {
                BoundaryType::Positive => positives.push((boundary, poly_boundary)),
                BoundaryType::Negative => negatives.push((boundary, poly_boundary)),
                BoundaryType::NotClosed => return None,
            }
            Some(())
        })?;
    let mut assorted = positives.into_iter().map(|x| vec![x]).collect::<Vec<_>>();
    negatives
        .into_iter()
        .try_for_each(|(boundary, poly_boundary)| {
            let p = poly_boundary[0];
            let vec = assorted.iter_mut().find(|vec| vec[0].1.include(p))?;
            vec.push((boundary, poly_boundary));
            Some(())
        })?;
    let res = assorted
        .into_iter()
        .map(|vec| vec.into_iter().map(|(x, _)| x).collect())
        .collect();
    Some(res)
}

fn divide_face<C, S, Sp>(input: DivideFaceInput<'_, C, S, Sp>) -> Option<Vec<Face<S>>>
where
    S: ParametricSurface3D,
    C: ParameterBoundary2D<S>,
    Sp: SP<S>, {
    let DivideFaceInput {
        face_index,
        face: Face {
            boundaries,
            surface,
            orientation,
        },
        new_boundaries,
        edges,
        poly_edges,
        param_boundary_cache,
        sp,
        tol,
    } = input;
    let mut face_boundaries = assort_boundary(AssortBoundaryInput {
        face_index,
        surface,
        boundaries: new_boundaries,
        edges,
        poly_edges,
        param_boundary_cache,
        sp,
        tol,
    })?
    .into_iter();
    *boundaries = face_boundaries.next()?;
    let create_face = |boundaries| Face {
        boundaries,
        surface: surface.clone(),
        orientation: *orientation,
    };
    Some(face_boundaries.map(create_face).collect())
}

// --- connect_open_boundaries ---

fn connect_open_boundaries<C>(
    boundaries: &mut Vec<Wire>,
    mut new_boundaries: Vec<Wire>,
    divisor: (usize, usize),
    edges: &[Edge<C>],
    mut open: Vec<Wire>,
) -> Option<()> {
    let (v0, v1) = divisor;
    let take_front = closure_take_front(edges);
    let find_index = move |wire: &Wire, v: usize| {
        wire.iter()
            .position(|edge_index| take_front(*edge_index) == v)
    };
    let (i, index) = open
        .iter()
        .enumerate()
        .find_map(|(i, wire)| find_index(wire, v0).map(|index| (i, index)))?;
    if index != 0 {
        open.swap(0, 1);
    }
    let (mut open_v1, mut open_v0) = (open.pop()?, open.pop()?);
    let j = find_index(&open_v1, v1)?;
    open_v0.rotate_left(i);
    open_v1.rotate_left(j);
    let (k, added_wire) = new_boundaries
        .iter_mut()
        .find_map(|wire| find_index(wire, v0).map(|index| (index, wire)))?;
    added_wire.rotate_left(k);
    open_v0.append(added_wire);
    let l = find_index(&open_v0, v1)?;
    open_v0.rotate_left(l);
    open_v0.append(&mut open_v1);
    *added_wire = open_v0;
    *boundaries = new_boundaries;
    Some(())
}

// --- common functions ---

fn closure_take_front<C>(edges: &[Edge<C>]) -> impl Fn(EdgeIndex) -> usize + '_ {
    move |edge_index: EdgeIndex| {
        let index = edge_index.index;
        let (v0, v1) = edges[index].vertices;
        if edge_index.orientation { v0 } else { v1 }
    }
}

fn closure_take_back<C>(edges: &[Edge<C>]) -> impl Fn(EdgeIndex) -> usize + '_ {
    move |edge_index: EdgeIndex| {
        let (v0, v1) = edges[edge_index.index].vertices;
        if edge_index.orientation { v1 } else { v0 }
    }
}

fn closure_get_poly<P: Clone>(
    poly_edges: &[PolylineCurve<P>],
) -> impl Fn(EdgeIndex) -> PolylineCurve<P> + '_ {
    move |edge_index: EdgeIndex| {
        let poly = &poly_edges[edge_index.index];
        if edge_index.orientation {
            poly.clone()
        } else {
            poly.inverse()
        }
    }
}

fn closure_to_poly<P, C>(tol: f64) -> impl Fn(&Edge<C>) -> PolylineCurve<P> + 'static
where C: BoundedCurve + ParameterDivision1D<Point = P> {
    move |Edge { curve, .. }: &Edge<C>| PolylineCurve::from_curve(curve, curve.range_tuple(), tol)
}

type ZippedEdge<'a> = (&'a EdgeIndex, &'a PolylineCurve<Point2>);
type ZippedWire<'a> = (&'a Wire, &'a Vec<PolylineCurve<Point2>>);

fn zip_boundaries<'a>(
    boundaries: &'a [Wire],
    param_boundaries: &'a [Vec<PolylineCurve<Point2>>],
) -> impl Iterator<Item = ZippedEdge<'a>> {
    boundaries
        .iter()
        .zip(param_boundaries)
        .flat_map(move |(b, pb)| b.iter().zip(pb))
}

#[derive(Clone, Copy, Debug)]
enum BoundaryType {
    Positive,
    Negative,
    NotClosed,
}

/// A UV closed loop must close within the *native parameter span* on
/// both axes AND within the operation's physical 3D spatial tolerance.
/// No universal squared-UV or world-distance constant is meaningful for
/// arbitrarily reparameterized surfaces.
fn boundary_type<S: ParametricSurface3D>(
    poly: &PolylineCurve<Point2>,
    surface: &S,
    spatial_tolerance: f64,
) -> BoundaryType {
    if !spatial_tolerance.is_finite() || spatial_tolerance < 0.0 || poly.len() < 4 {
        return BoundaryType::NotClosed;
    }
    let (Some(first), Some(last)) = (poly.first(), poly.last()) else {
        return BoundaryType::NotClosed;
    };
    if !poly
        .iter()
        .all(|point| point.x.is_finite() && point.y.is_finite())
    {
        return BoundaryType::NotClosed;
    }
    let uv_closed = (0..2).all(|axis| {
        let (min, max) = poly
            .iter()
            .map(|point| point[axis])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), value| {
                (min.min(value), max.max(value))
            });
        let span = max - min;
        if !span.is_finite() || span < 0.0 {
            return false;
        }
        let policy = DEFAULT_NUMERICAL_TOLERANCES;
        let slack = (policy.healing_boundary_uv_roundoff_ulps * f64::EPSILON).mul_add(
            min.abs().max(max.abs()),
            policy.healing_boundary_uv_relative * span,
        );
        ((*first)[axis] - (*last)[axis]).abs() <= slack
    });
    if !uv_closed {
        return BoundaryType::NotClosed;
    }
    let source = surface.evaluate(first.x, first.y);
    let end = surface.evaluate(last.x, last.y);
    let spatial_gap_squared = source.distance2(end);
    if !spatial_gap_squared.is_finite()
        || spatial_gap_squared > spatial_tolerance * spatial_tolerance
    {
        return BoundaryType::NotClosed;
    }
    let area = poly.area();
    if !area.is_finite() || area == 0.0 {
        BoundaryType::NotClosed
    } else if area > 0.0 {
        BoundaryType::Positive
    } else {
        BoundaryType::Negative
    }
}

fn nearest_correction(
    (v0, _v1): (usize, usize),
    wire0: &[EdgeIndex],
    wire1: &[EdgeIndex],
    vertices: &[Point3],
    take_front: impl Fn(EdgeIndex) -> usize,
) -> Option<(usize, usize)> {
    let p0 = vertices[v0];
    let v1 = wire1.iter().copied().map(&take_front).min_by(|v, w| {
        p0.distance2(vertices[*v])
            .total_cmp(&p0.distance2(vertices[*w]))
    })?;
    let p1 = vertices[v1];
    let v0 = wire0.iter().copied().map(&take_front).min_by(|v, w| {
        p1.distance2(vertices[*v])
            .total_cmp(&p1.distance2(vertices[*w]))
    })?;
    Some((v0, v1))
}

#[cfg(test)]
mod tests;
