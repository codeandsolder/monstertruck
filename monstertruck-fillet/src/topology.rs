use algo::curve::search_closest_parameter;
use itertools::Itertools;
use monstertruck_core::scalar::exact_usize_to_f64;
use monstertruck_geometry::prelude::*;

use super::geometry::{RelaySampling, expand_profile, profile_contacts};
use super::params::FilletProfile;
use super::types::{
    Curve, Edge, EdgeId, Face, NotStrictlyCut, Shell, Vertex, VertexId, Wire,
    approximate_edge_length,
};

pub fn find_adjacent_edge(face: &Face, edge_id: EdgeId) -> Option<(Edge, Edge)> {
    face.boundary_iters()
        .into_iter()
        .flat_map(itertools::Itertools::circular_tuple_windows)
        .find(|(_, edge, _)| edge.id() == edge_id)
        .map(|(x, _, y)| (x, y))
}

/// Prints a sub-step failure diagnostic when `MT_FILLET_DEBUG` is set, so a
/// `GeometryFailed("cut face by bezier")` can be localized without a
/// debugger.
fn cut_debug(message: impl FnOnce() -> String) {
    if std::env::var_os("MT_FILLET_DEBUG").is_some() {
        eprintln!("debug cut_face_by_bezier: {}", message());
    }
}

/// Which end of the fillet rail is being trimmed. The neighboring
/// boundary edge retains the complementary half of the cut.
#[derive(Clone, Copy, Debug)]
enum RailEnd {
    Front,
    Back,
}

fn cut_rail_end(rail: &mut NurbsCurve<Vector4>, edge: &Edge, end: RailEnd) -> Option<Edge> {
    let curve = edge.curve();
    let hint = algo::curve::presearch_closest_point(
        rail,
        &curve,
        (rail.range_tuple(), curve.range_tuple()),
        10,
    );
    let Some((rail_parameter, edge_parameter)) = search_closest_parameter(rail, &curve, hint, 100)
    else {
        cut_debug(|| {
            let (start, finish) = rail.range_tuple();
            format!(
                "{end:?} closest-parameter search failed (hint={hint:?}); rail=({:?})..({:?}) edge=({:?})..({:?})",
                rail.evaluate(start),
                rail.evaluate(finish),
                edge.front().point(),
                edge.back().point(),
            )
        });
        return None;
    };
    let vertex = Vertex::new(rail.evaluate(rail_parameter));
    let tail = rail.cut(rail_parameter);
    if matches!(end, RailEnd::Front) {
        *rail = tail;
    }
    let Some((first, second)) = edge.not_strictly_cut_with_parameter(&vertex, edge_parameter)
    else {
        cut_debug(|| {
            let (start, finish) = rail.range_tuple();
            format!(
                "{end:?} edge cut failed at t={edge_parameter} (edge range {:?}); rail t={rail_parameter}, rail=({:?})..({:?}) edge=({:?})..({:?})",
                curve.range_tuple(),
                rail.evaluate(start),
                rail.evaluate(finish),
                edge.front().point(),
                edge.back().point(),
            )
        });
        return None;
    };
    Some(match end {
        RailEnd::Front => first,
        RailEnd::Back => second,
    })
}

pub fn cut_face_by_bezier(
    face: &Face,
    mut bezier: NurbsCurve<Vector4>,
    filleted_edge_id: EdgeId,
) -> Option<(Face, Edge)> {
    let Some((front_edge, back_edge)) = find_adjacent_edge(face, filleted_edge_id) else {
        cut_debug(|| format!("adjacent edges not found for {filleted_edge_id:?}"));
        return None;
    };

    let new_front_edge = cut_rail_end(&mut bezier, &front_edge, RailEnd::Front)?;
    let new_back_edge = cut_rail_end(&mut bezier, &back_edge, RailEnd::Back)?;

    let fillet_edge =
        Edge::new_unchecked(new_front_edge.back(), new_back_edge.front(), bezier.into());
    let new_boundaries = face
        .absolute_boundaries()
        .iter()
        .cloned()
        .map(|mut boundary| {
            let fillet_pos = boundary.iter().position(|e| e.id() == filleted_edge_id);
            if let Some(fpos) = fillet_pos {
                let front_pos = boundary.iter().position(|e| e.is_same(&front_edge));
                let back_pos = boundary.iter().position(|e| e.is_same(&back_edge));
                if let (Some(fp), Some(bp)) = (front_pos, back_pos) {
                    if face.orientation() {
                        boundary[fp] = new_front_edge.clone();
                        boundary[fpos] = fillet_edge.clone();
                        boundary[bp] = new_back_edge.clone();
                    } else {
                        boundary[fp] = new_front_edge.inverse();
                        boundary[fpos] = fillet_edge.inverse();
                        boundary[bp] = new_back_edge.inverse();
                    }
                }
            }
            boundary
        })
        .collect::<Vec<_>>();
    let mut new_face = match Face::new(new_boundaries, face.surface()) {
        Ok(new_face) => new_face,
        Err(error) => {
            cut_debug(|| format!("rebuilt boundary rejected: {error}"));
            return None;
        }
    };
    if !face.orientation() {
        new_face.invert();
    }
    Some((new_face, fillet_edge))
}

pub fn create_pcurve_edge(
    (v0, hint0): (&Vertex, (f64, f64)),
    (v1, hint1): (&Vertex, (f64, f64)),
    fillet_surface: &NurbsSurface<Vector4>,
) -> Option<Edge> {
    let uv0 = fillet_surface.search_parameter(v0.point(), hint0, 100)?;
    let uv1 = fillet_surface.search_parameter(v1.point(), hint1, 100)?;
    let curve = ParameterCurve::new(
        Line(Point2::new(uv0.0, uv0.1), Point2::new(uv1.0, uv1.1)),
        fillet_surface.clone(),
    );
    Some(Edge::new_unchecked(v0, v1, curve.into()))
}

pub fn create_new_side(
    side: &Face,
    fillet_edge: &Edge,
    corner_vertex_id: VertexId,
    left_face_front_edge: &Edge,
    right_face_back_edge: &Edge,
) -> Option<Face> {
    let (boundary_idx, edge_idx) = side.boundary_iters().into_iter().enumerate().find_map(
        |(boundary_idx, boundary_iter)| {
            boundary_iter
                .enumerate()
                .find(|(_, edge)| edge.back().id() == corner_vertex_id)
                .map(move |(edge_idx, _)| (boundary_idx, edge_idx))
        },
    )?;
    let new_boundaries = side
        .absolute_boundaries()
        .iter()
        .enumerate()
        .map(|(idx, boundary)| {
            let mut new_boundary = boundary.clone();
            if idx == boundary_idx {
                let len = new_boundary.len();
                if side.orientation() {
                    new_boundary[edge_idx] = right_face_back_edge.inverse();
                    new_boundary[(edge_idx + 1) % len] = left_face_front_edge.inverse();
                    new_boundary.insert(edge_idx + 1, fillet_edge.inverse());
                } else {
                    new_boundary[len - edge_idx - 1] = right_face_back_edge.clone();
                    new_boundary[(2 * len - edge_idx - 2) % len] = left_face_front_edge.clone();
                    new_boundary.insert(len - edge_idx - 1, fillet_edge.clone());
                }
            }
            new_boundary
        })
        .collect();
    let side_surface = Box::new(side.oriented_surface());
    let Curve::Parameter(fillet_curve) = fillet_edge.curve() else {
        return None;
    };
    let fillet_surface = Box::new(fillet_curve.surface().clone());
    let new_curve = IntersectionCurve::new(side_surface, fillet_surface, fillet_curve);
    fillet_edge.set_curve(new_curve.into());
    let mut new_face = Face::new(new_boundaries, side.surface()).ok()?;
    if !side.orientation() {
        new_face.invert();
    }
    Some(new_face)
}

#[derive(Clone, Copy, Debug)]
pub struct BoundaryLocation {
    pub(super) face: usize,
    pub(super) boundary: usize,
    pub(super) edge: usize,
}

impl From<(usize, usize, usize)> for BoundaryLocation {
    fn from((face_index, boundary_index, edge_index): (usize, usize, usize)) -> Self {
        Self {
            face: face_index,
            boundary: boundary_index,
            edge: edge_index,
        }
    }
}

pub fn find_shared_face_with_front_edge(shell: &Shell, wire: &Wire) -> Option<BoundaryLocation> {
    let mut selected = wire.edge_iter();
    let first = selected.next()?;
    let second = selected.next()?;
    shell.iter().enumerate().find_map(|(face_idx, face)| {
        let mut boundary_iter = face.boundary_iters().into_iter().enumerate();
        boundary_iter.find_map(|(boundary_idx, boundary_iter)| {
            let mut edge_iter = boundary_iter.circular_tuple_windows().enumerate();
            edge_iter.find_map(|(edge_idx, (edge0, edge1))| {
                if edge0.is_same(first) && edge1.is_same(second) {
                    Some((face_idx, boundary_idx, edge_idx).into())
                } else {
                    None
                }
            })
        })
    })
}

pub fn enumerate_adjacent_faces(
    shell: &Shell,
    wire: &Wire,
    shared_face: BoundaryLocation,
) -> Option<Vec<BoundaryLocation>> {
    let iter = wire.edge_iter().map(|edge0| {
        shell.iter().enumerate().find_map(|(face_idx, face)| {
            if face_idx == shared_face.face {
                return None;
            }
            let mut boundary_iter = face.boundary_iters().into_iter().enumerate();
            boundary_iter.find_map(|(boundary_idx, boundary_iter)| {
                let mut edge_iter = boundary_iter.enumerate();
                edge_iter.find_map(|(edge_idx, edge)| {
                    if edge.is_same(edge0) {
                        Some((face_idx, boundary_idx, edge_idx).into())
                    } else {
                        None
                    }
                })
            })
        })
    });
    iter.collect()
}

pub fn wire_edge_starts_and_spans(wire: &Wire) -> Option<(Vec<f64>, Vec<f64>)> {
    let edge_count = wire.len();
    if edge_count == 0 {
        return None;
    }
    let lengths: Vec<_> = wire
        .edge_iter()
        .map(|edge| approximate_edge_length(edge, 10))
        .collect::<Option<_>>()?;
    let total_length: f64 = lengths.iter().sum();
    if !total_length.is_finite() {
        return None;
    }
    let spans: Vec<f64> = if total_length > KERNEL_EPSILON {
        lengths.iter().map(|length| length / total_length).collect()
    } else {
        std::iter::repeat_n(1.0 / exact_usize_to_f64(edge_count)?, edge_count).collect()
    };
    let starts = spans
        .iter()
        .scan(0.0, |acc, &span| {
            let start = *acc;
            *acc += span;
            Some(start)
        })
        .collect();
    Some((starts, spans))
}

pub fn fillet_surfaces_along_wire(
    shell: &Shell,
    wire: &Wire,
    shared_face_index: BoundaryLocation,
    adjacent_faces: &[BoundaryLocation],
    radius: impl Fn(usize, f64) -> f64,
    fillet_division: usize,
    profile: &FilletProfile,
) -> Option<Vec<NurbsSurface<Vector4>>> {
    if !profile.uses_radius() {
        return None;
    }
    let edge_count = wire.len();
    if edge_count == 0 || adjacent_faces.len() != edge_count {
        return None;
    }
    let surface0 = &shell[shared_face_index.face].oriented_surface();
    let closed = wire.is_closed();
    let last_index = edge_count - 1;
    let wire_faces_iter = wire.edge_iter().zip(adjacent_faces).enumerate();
    let create_fillet_surface =
        |(edge_index, (edge, face_index)): (usize, (&Edge, &BoundaryLocation))| {
            let surface1 = &shell[face_index.face].oriented_surface();
            let curve = &edge.oriented_curve();
            let radius_on_edge = |edge_t| radius(edge_index, edge_t);
            let first_wire = !closed && edge_index == 0;
            let last_wire = !closed && edge_index == last_index;
            let extend = first_wire || last_wire;
            let mut rs = profile_contacts(
                [surface0, surface1],
                curve,
                RelaySampling {
                    divisions: fillet_division,
                    extend,
                    flip_side: false,
                },
                profile,
                Some(&radius_on_edge),
            )?;
            if first_wire {
                rs.pop();
            }
            if last_wire {
                rs.remove(0);
            }
            expand_profile(&rs, [surface0, surface1], profile)
        };
    wire_faces_iter.map(create_fillet_surface).collect()
}

pub fn concat_fillet_surface(surfaces: &[&NurbsSurface<Vector4>]) -> Option<NurbsSurface<Vector4>> {
    let first = surfaces.first()?;
    let len = first.control_points().len();
    if len == 0
        || surfaces.iter().any(|surface| {
            surface.control_points().len() != len
                || surface.knot_vector_u() != first.knot_vector_u()
        })
    {
        return None;
    }
    let concat_beziers = |i: usize| -> Option<NurbsCurve<Vector4>> {
        let mut collector = CurveCollector::<NurbsCurve<Vector4>>::Singleton;
        for (n, surface) in surfaces.iter().enumerate() {
            let mut curve = surface.curve_v(i);
            curve.knot_translate(exact_usize_to_f64(n)?);
            collector.try_concat(&curve).ok()?;
        }
        collector.into_curve()
    };
    let long_beziers = (0..len).map(concat_beziers).collect::<Option<Vec<_>>>()?;

    let knot_vector_u = first.knot_vector_u().clone();
    let knot_vector_v = long_beziers[0].knot_vector().clone();
    let destruct_bezier = |bezier: NurbsCurve<Vector4>| BsplineCurve::from(bezier).destruct().1;
    let control_points = long_beziers.into_iter().map(destruct_bezier).collect();
    Some(NurbsSurface::new(BsplineSurface::new_unchecked(
        (knot_vector_u, knot_vector_v),
        control_points,
    )))
}

pub fn create_free_edge(curve: Curve) -> Edge {
    let v0 = Vertex::new(curve.front());
    let v1 = Vertex::new(curve.back());
    Edge::new_unchecked(&v0, &v1, curve)
}

pub fn cut_face_by_last_bezier(
    shell: &mut Shell,
    face_index: BoundaryLocation,
    fillet_surface: &NurbsSurface<Vector4>,
) -> Option<Edge> {
    let len = fillet_surface.control_points().len();
    let last_long_bezier = fillet_surface.curve_v(len - 1);
    let face = &shell[face_index.face];
    let filleted_edge = &face.boundaries()[face_index.boundary][face_index.edge];
    let (trimmed_face, edge1) =
        cut_face_by_bezier(face, last_long_bezier.inverse(), filleted_edge.id())?;
    shell[face_index.face] = trimmed_face;
    Some(edge1)
}
