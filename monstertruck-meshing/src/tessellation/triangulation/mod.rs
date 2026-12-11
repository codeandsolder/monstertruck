use super::{
    BoundedCurve, CdtEdge, CompressedEdge, CompressedEdgeIndex, CompressedEdgeUse, CompressedFace,
    CompressedShell, CompressedShellTessellation, CompressedTrimmedFace, CompressedTrimmedShell,
    ConstrainedDelaunayTriangulation, CurveParameter, Edge, EuclideanSpace,
    ExactParameterBoundary2D, Face, Faces, InnerFaceIterator, InnerSpace, Invertible,
    IsoparametricCurveOptions, KERNEL_EPSILON, MIN_ALLOWED_VALUE, MeshableSurface, MetricSpace,
    Origin, Parallelizable, ParameterBoundary2D, ParameterDivision1D, ParametricCurve2D,
    ParametricCurve3D, ParametricSurface3D, Point3, PolygonMesh, PolylineCurve, PolylineableCurve,
    PreMeshableSurface, RobustMeshableSurface, SearchNearestParameter, SearchParameter, Shell,
    StandardAttributes, StandardVertex, TessellationPrimitiveMode, TessellationPrimitiveOptions,
    Tolerance, Triangulation, Vector2, Vector3, VertexIterator, Wire, algo, handles,
};
#[cfg(not(target_arch = "wasm32"))]
use super::{
    IndexedParallelIterator, IntoParallelIterator, IntoParallelRefIterator, ParallelIterator,
};
use crate::Point2;
use crate::common::point_segment_distance2;
use crate::filters::StructuringFilter;
use array_macro::array;
use handles::FixedVertexHandle;
use itertools::{Either, Itertools};
use monstertruck_geometry::prelude::{ParameterCurve, ParametricSurface};
use rustc_hash::FxHashMap as HashMap;
use std::{collections::hash_map::Entry, env, iter};
// `std::time::Instant::now()` panics on `wasm32-unknown-unknown`.
// `web_time::Instant` is std-compatible on native and uses
// `performance.now()` in the browser.
use web_time::Instant;

mod boundary;
mod charted;
mod diagnostics;
mod edge_sampling;
mod grid_topology;
mod mesh;
mod quad_completion;

use boundary::{PolyBoundary, PolyBoundaryPiece};
use charted::TrimChart;
use diagnostics::observe_face_drop;
pub use diagnostics::{FaceDropReason, classify_face_drop, face_drop_count, reset_face_drop_count};
use edge_sampling::{
    ProjectedBoundary, project_indexed_boundaries, project_live_boundaries,
    refine_indexed_boundaries, refine_live_boundaries,
};
use mesh::{trimming_tessellation, untrimmed_tessellation};
use quad_completion::{complete_compressed, complete_live, initial_primitives};

type SPoint2 = spade::Point2<f64>;
type Cdt = ConstrainedDelaunayTriangulation<SPoint2>;
type MeshedShell = Shell<Point3, PolylineCurve, Option<PolygonMesh>>;
type MeshedCompressedShell = CompressedShell<Point3, PolylineCurve, Option<PolygonMesh>>;
type TrimmedShell<C, S, T> = CompressedTrimmedShell<Point3, C, S, T>;

const MAX_LIFTED_TRIM_SUBDIVISION_DEPTH: usize = 16;

/// Provides exact trim boundaries in surface parameter space.
pub trait ExactTrimBoundary2D {
    /// Samples the trim boundary in surface parameter space.
    fn exact_trim_boundary_2d(&self, tolerance: f64) -> Vec<Point2>;

    /// Projects a point on the spatial boundary back onto this trim boundary.
    fn project_boundary_point(
        &self,
        _point: Point3,
        _hint: Option<f64>,
        _tolerance: f64,
    ) -> Option<(f64, Point2)> {
        None
    }
}

impl<C, S> ExactTrimBoundary2D for ParameterCurve<C, S>
where
    C: ParametricCurve2D + BoundedCurve + ParameterDivision1D<Point = Point2>,
    S: ParametricSurface3D,
    Self: SearchParameter<CurveParameter, Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>,
{
    fn exact_trim_boundary_2d(&self, tolerance: f64) -> Vec<Point2> {
        lifted_trim_boundary_2d(self, tolerance)
    }

    fn project_boundary_point(
        &self,
        point: Point3,
        hint: Option<f64>,
        tolerance: f64,
    ) -> Option<(f64, Point2)> {
        let (start, end) = self.curve().range_tuple();
        if !start.is_finite()
            || !end.is_finite()
            || start > end
            || !tolerance.is_finite()
            || tolerance <= 0.0
        {
            return None;
        }
        // Newton's method is unconstrained. A stationary point of an
        // extrapolated (or periodically repeated) trim is not a point
        // on this finite edge. Verify the lifted residual even for the
        // checked inverse, which searches the surface and curve separately.
        let seed = hint
            .filter(|t| t.is_finite())
            .unwrap_or(start)
            .clamp(start, end);
        let candidate = |t: f64| {
            if !t.is_finite() {
                return None;
            }
            let t = t.clamp(start, end);
            let uv = self.curve().evaluate(t);
            (uv.x.is_finite()
                && uv.y.is_finite()
                && self.surface().evaluate(uv.x, uv.y).distance(point) <= tolerance)
                .then_some((t, uv))
        };
        // Closed spatial trims can have both endpoints at the same point.
        // Prefer the endpoint adjacent to the caller's seed when coincident.
        let mut ends = [start, end];
        ends.sort_by(|a, b| (a - seed).abs().total_cmp(&(b - seed).abs()));
        for t in ends {
            let uv = self.curve().evaluate(t);
            if self.surface().evaluate(uv.x, uv.y).distance(point) <= KERNEL_EPSILON.min(tolerance)
            {
                return candidate(t);
            }
        }
        self.search_parameter(point, Some(seed), 100)
            .and_then(candidate)
            .or_else(|| {
                self.search_nearest_parameter(point, Some(seed), 100)
                    .and_then(candidate)
            })
            .or_else(|| self.search_parameter(point, None, 100).and_then(candidate))
            .or_else(|| {
                self.search_nearest_parameter(point, None, 100)
                    .and_then(candidate)
            })
    }
}

fn lifted_trim_boundary_2d<C, S>(trim_curve: &ParameterCurve<C, S>, tolerance: f64) -> Vec<Point2>
where
    C: ParametricCurve2D + BoundedCurve + ParameterDivision1D<Point = Point2>,
    S: ParametricSurface3D, {
    let (parameters, boundary) = trim_curve
        .curve()
        .parameter_division(trim_curve.curve().range_tuple(), tolerance);
    if parameters.len() != boundary.len() || boundary.len() <= 1 {
        boundary
    } else {
        let mut refined = Vec::with_capacity(boundary.len());
        refined.push(boundary[0]);
        parameters
            .windows(2)
            .zip(boundary.windows(2))
            .for_each(|(parameters, boundary)| {
                append_lifted_trim_segment(
                    trim_curve,
                    (parameters[0], boundary[0]),
                    (parameters[1], boundary[1]),
                    tolerance * tolerance,
                    0,
                    &mut refined,
                );
            });
        refined
    }
}

fn append_lifted_trim_segment<C, S>(
    trim_curve: &ParameterCurve<C, S>,
    front: (f64, Point2),
    back: (f64, Point2),
    tolerance2: f64,
    depth: usize,
    refined: &mut Vec<Point2>,
) where
    C: ParametricCurve2D,
    S: ParametricSurface3D,
{
    let (front_parameter, front_uv) = front;
    let (back_parameter, back_uv) = back;
    if depth >= MAX_LIFTED_TRIM_SUBDIVISION_DEPTH || (back_parameter - front_parameter).so_small() {
        refined.push(back_uv);
    } else {
        let middle_parameter = f64::midpoint(front_parameter, back_parameter);
        let middle_uv = trim_curve.curve().evaluate(middle_parameter);
        let front_point = trim_curve.surface().evaluate(front_uv.x, front_uv.y);
        let middle_point = trim_curve.surface().evaluate(middle_uv.x, middle_uv.y);
        let back_point = trim_curve.surface().evaluate(back_uv.x, back_uv.y);
        if point_segment_distance2(middle_point, front_point, back_point) > tolerance2 {
            append_lifted_trim_segment(
                trim_curve,
                front,
                (middle_parameter, middle_uv),
                tolerance2,
                depth + 1,
                refined,
            );
            append_lifted_trim_segment(
                trim_curve,
                (middle_parameter, middle_uv),
                back,
                tolerance2,
                depth + 1,
                refined,
            );
        } else {
            refined.push(back_uv);
        }
    }
}

fn mesh_trace_enabled() -> bool { env::var_os("MT_MESH_TRACE").is_some() }

fn boundary_tolerance_candidates(tolerance: f64) -> Vec<f64> {
    iter::successors(Some(tolerance), |current| {
        let next = *current * 0.5;
        (next > KERNEL_EPSILON).then_some(next)
    })
    .take(5)
    .collect()
}

fn fallback_polyline_curve<C: PolylineableCurve>(
    edge: &CompressedEdge<C>,
    orientation: bool,
    tolerance: f64,
) -> PolylineCurve {
    let curve = PolylineCurve::from_curve(&edge.curve, edge.curve.range_tuple(), tolerance);
    if orientation { curve } else { curve.inverse() }
}

fn densify_curve_parameters(mut parameters: Vec<f64>, min_points: usize) -> Vec<f64> {
    if parameters.len() >= min_points || parameters.len() < 2 || min_points < 2 {
        return parameters;
    }
    let intervals = parameters.len() - 1;
    let extra = min_points - parameters.len();
    parameters = parameters
        .windows(2)
        .enumerate()
        .flat_map(|(interval, window)| {
            let extra_before = interval * extra / intervals;
            let extra_after = (interval + 1) * extra / intervals;
            let splits = 1 + extra_after - extra_before;
            (0..splits).map(move |index| {
                let weight = crate::count_as_f64(index) / crate::count_as_f64(splits);
                f64::mul_add(window[1] - window[0], weight, window[0])
            })
        })
        .chain(parameters.last().copied())
        .collect();
    parameters
}

fn sample_curve_with_min_points<C: PolylineableCurve>(
    curve: &C,
    tolerance: f64,
    min_points: usize,
) -> PolylineCurve {
    let parameters = densify_curve_parameters(
        curve.parameter_division(curve.range_tuple(), tolerance).0,
        min_points,
    );
    parameters
        .into_iter()
        .map(|parameter| curve.evaluate(parameter))
        .collect()
}

fn fallback_polyline_curve_with_min_points<C: PolylineableCurve>(
    edge: &CompressedEdge<C>,
    orientation: bool,
    tolerance: f64,
    min_points: usize,
) -> PolylineCurve {
    let curve = sample_curve_with_min_points(&edge.curve, tolerance, min_points);
    if orientation { curve } else { curve.inverse() }
}

fn untrimmed_isoparametric_curves<S: PreMeshableSurface>(
    surface: &S,
    uv_range: ((f64, f64), (f64, f64)),
    options: IsoparametricCurveOptions,
) -> Vec<Vec<Point3>> {
    if options.samples_per_direction == 0 || options.segments_per_curve == 0 {
        Vec::new()
    } else {
        let ((u_min, u_max), (v_min, v_max)) = uv_range;
        let axis_values = |min: f64, max: f64| {
            (0..options.samples_per_direction)
                .map(move |index| {
                    let parameter = (crate::count_as_f64(index) + 1.0)
                        / (crate::count_as_f64(options.samples_per_direction) + 1.0);
                    (max - min).mul_add(parameter, min)
                })
                .collect::<Vec<_>>()
        };
        let sample_axis = |constant_axis: usize, constant_value: f64| {
            (0..=options.segments_per_curve)
                .map(|index| {
                    let parameter = crate::count_as_f64(index)
                        / crate::count_as_f64(options.segments_per_curve);
                    let variable_value = match constant_axis {
                        0 => f64::mul_add(v_max - v_min, parameter, v_min),
                        _ => f64::mul_add(u_max - u_min, parameter, u_min),
                    };
                    match constant_axis {
                        0 => surface.evaluate(constant_value, variable_value),
                        _ => surface.evaluate(variable_value, constant_value),
                    }
                })
                .collect::<Vec<_>>()
        };
        axis_values(u_min, u_max)
            .into_iter()
            .map(|u| sample_axis(0, u))
            .chain(
                axis_values(v_min, v_max)
                    .into_iter()
                    .map(|v| sample_axis(1, v)),
            )
            .collect()
    }
}

fn oriented_edge_indices(
    wire: &[CompressedEdgeIndex],
    face_orientation: bool,
) -> impl Iterator<Item = (usize, bool)> + '_ {
    if face_orientation {
        Either::Left(
            wire.iter()
                .map(|edge_idx| (edge_idx.index, edge_idx.orientation)),
        )
    } else {
        Either::Right(
            wire.iter()
                .rev()
                .map(|edge_idx| (edge_idx.index, !edge_idx.orientation)),
        )
    }
}

fn oriented_trimmed_edge_uses<T>(
    wire: &[CompressedEdgeUse<T>],
    face_orientation: bool,
) -> impl Iterator<Item = (usize, bool, Option<&T>)> + '_ {
    if face_orientation {
        Either::Left(wire.iter().map(|edge_use| {
            (
                edge_use.index,
                edge_use.orientation,
                edge_use.trim_curve.as_ref(),
            )
        }))
    } else {
        Either::Right(wire.iter().rev().map(|edge_use| {
            (
                edge_use.index,
                !edge_use.orientation,
                edge_use.trim_curve.as_ref(),
            )
        }))
    }
}

fn polyline_from_trim_curve<S, T>(
    surface: &S,
    trim_curve: &T,
    edge_vertices: (usize, usize),
    vertices: &[Point3],
    tolerance: f64,
) -> Option<PolylineCurve>
where
    S: ParametricSurface3D,
    T: ExactTrimBoundary2D,
{
    let mut points = simplify_parameter_boundary(
        surface,
        trim_curve.exact_trim_boundary_2d(tolerance),
        tolerance,
    )
    .into_iter()
    .map(|uv| surface.evaluate(uv.x, uv.y))
    .collect::<Vec<_>>();
    if points.len() < 2 {
        return None;
    }
    let front = *vertices.get(edge_vertices.0)?;
    let back = *vertices.get(edge_vertices.1)?;
    let start = *points.first()?;
    let end = *points.last()?;
    let direct = start.distance2(front) + end.distance2(back);
    let reversed = start.distance2(back) + end.distance2(front);
    if reversed < direct {
        points.reverse();
    }
    Some(monstertruck_mesh::PolylineCurve(points))
}

fn simplify_parameter_boundary<S>(
    surface: &S,
    boundary: Vec<Point2>,
    tolerance: f64,
) -> Vec<Point2>
where
    S: ParametricSurface3D,
{
    let filtered = boundary
        .into_iter()
        .fold(Vec::<Point2>::new(), |mut acc, uv| {
            if acc.last().is_none_or(|last| !last.near(&uv)) {
                acc.push(uv);
            }
            acc
        });
    if filtered.len() <= 2
        || filtered
            .first()
            .zip(filtered.last())
            .is_some_and(|(front, back)| front.near(back))
    {
        filtered
    } else {
        let points = filtered
            .iter()
            .map(|uv| surface.evaluate(uv.x, uv.y))
            .collect::<Vec<_>>();
        let mut keep = vec![false; filtered.len()];
        keep[0] = true;
        keep[filtered.len() - 1] = true;
        let mut stack = vec![(0usize, filtered.len() - 1)];
        let tolerance2 = tolerance * tolerance;
        while let Some((front, back)) = stack.pop() {
            if back <= front + 1 {
                continue;
            }
            let (index, max_distance2) = ((front + 1)..back)
                .map(|index| {
                    (
                        index,
                        point_segment_distance2(points[index], points[front], points[back]),
                    )
                })
                .max_by(|lhs, rhs| lhs.1.total_cmp(&rhs.1))
                .unwrap_or((front, 0.0));
            if max_distance2 > tolerance2 {
                keep[index] = true;
                stack.push((front, index));
                stack.push((index, back));
            }
        }
        filtered
            .into_iter()
            .enumerate()
            .filter_map(|(index, uv)| keep[index].then_some(uv))
            .collect()
    }
}

fn resample_boundary(boundary: &[Point2], target_len: usize) -> Option<Vec<Point2>> {
    if target_len == 0 || boundary.is_empty() {
        None
    } else if target_len == 1 || boundary.len() == 1 {
        Some(vec![*boundary.first()?; target_len])
    } else {
        let cumulative = iter::once(0.0)
            .chain(boundary.windows(2).scan(0.0, |length, window| {
                *length += window[0].distance(window[1]);
                Some(*length)
            }))
            .collect::<Vec<_>>();
        let total = *cumulative.last()?;
        if total.so_small() {
            Some(vec![*boundary.first()?; target_len])
        } else {
            let last = *boundary.last()?;
            Some(
                (0..target_len)
                    .map(|index| {
                        if index + 1 == target_len {
                            last
                        } else {
                            let distance = total * crate::count_as_f64(index)
                                / crate::count_as_f64(target_len - 1);
                            let upper = cumulative.partition_point(|value| *value < distance);
                            let segment = upper.saturating_sub(1).min(boundary.len() - 2);
                            let front = boundary[segment];
                            let back = boundary[segment + 1];
                            let front_distance = cumulative[segment];
                            let back_distance = cumulative[segment + 1];
                            let weight = if (back_distance - front_distance).so_small() {
                                0.0
                            } else {
                                (distance - front_distance) / (back_distance - front_distance)
                            };
                            Point2::new(
                                (back.x - front.x).mul_add(weight, front.x),
                                (back.y - front.y).mul_add(weight, front.y),
                            )
                        }
                    })
                    .collect(),
            )
        }
    }
}

fn log_mesh_trace(face_idx: usize, stage: &str, extra: impl AsRef<str>, elapsed: Instant) {
    if mesh_trace_enabled() {
        eprintln!(
            "mesh_trace face={face_idx} stage={stage} elapsed_ms={:.3} {}",
            elapsed.elapsed().as_secs_f64() * 1000.0,
            extra.as_ref(),
        );
    }
}

pub(super) trait SP<S>:
    Fn(&S, Point3, Option<(f64, f64)>) -> Option<(f64, f64)> + Parallelizable {
}
impl<S, F> SP<S> for F where F: Fn(&S, Point3, Option<(f64, f64)>) -> Option<(f64, f64)> + Parallelizable {}

pub(super) fn search_parameter_sp<S: MeshableSurface>(trials: usize) -> impl SP<S> {
    move |surface: &S, point: Point3, hint: Option<(f64, f64)>| {
        surface
            .search_parameter(point, hint, trials)
            .or_else(|| surface.search_parameter(point, None, trials))
    }
}

pub(super) fn search_nearest_parameter_sp<S: RobustMeshableSurface>(trials: usize) -> impl SP<S> {
    move |surface: &S, point: Point3, hint: Option<(f64, f64)>| {
        surface
            .search_parameter(point, hint, trials)
            .or_else(|| surface.search_parameter(point, None, trials))
            .or_else(|| surface.search_nearest_parameter(point, hint, trials))
            .or_else(|| surface.search_nearest_parameter(point, None, trials))
    }
}

/// Compatibility wrapper: searches parameter with 100 trials.
#[cfg(test)]
pub(super) fn by_search_parameter<S: MeshableSurface>(
    surface: &S,
    point: Point3,
    hint: Option<(f64, f64)>,
) -> Option<(f64, f64)> {
    search_parameter_sp::<S>(100)(surface, point, hint)
}

/// Tessellates faces.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn shell_tessellation<'a, C, S>(
    shell: &Shell<Point3, C, S>,
    tolerance: f64,
    sp: impl SP<S>,
    primitive_config: TessellationPrimitiveOptions,
) -> MeshedShell
where
    C: PolylineableCurve + 'a,
    S: PreMeshableSurface + 'a,
{
    let vmap: HashMap<_, _> = shell
        .vertex_par_iter()
        .map(|v| (v.id(), v.mapped(Point3::clone)))
        .collect();
    let eset: HashMap<_, _> = shell.edge_par_iter().map(move |e| (e.id(), e)).collect();
    let edge_pairs: Vec<_> = eset
        .into_par_iter()
        .map(|(id, edge)| {
            let v0 = vmap.get(&edge.absolute_front().id())?;
            let v1 = vmap.get(&edge.absolute_back().id())?;
            let curve = edge.curve();
            let poly = PolylineCurve::from_curve(&curve, curve.range_tuple(), tolerance);
            Some((id, Edge::new_unchecked(v0, v1, poly)))
        })
        .collect();
    let Some(edge_map) = edge_pairs.into_iter().collect::<Option<HashMap<_, _>>>() else {
        return shell_tessellation_single_thread(shell, tolerance, sp, primitive_config);
    };
    refine_live_boundaries(shell, &edge_map, tolerance);
    let preboundaries = project_live_boundaries(shell, &edge_map, tolerance, &sp);
    let create_edge = |edge: &Edge<Point3, C>| -> Option<Edge<_, _>> {
        let new_edge = edge_map.get(&edge.id())?;
        Some(if edge.orientation() {
            new_edge.clone()
        } else {
            new_edge.inverse()
        })
    };
    let create_boundary = |wire: &Wire<Point3, C>| -> Option<Wire<_, _>> {
        let edges = wire
            .edge_iter()
            .map(create_edge)
            .collect::<Option<Vec<_>>>()?;
        Some(edges.into_iter().collect())
    };
    let create_face = |(face_idx, (face, preboundary)): (usize, (&Face<Point3, C, S>, _))| -> Option<Face<_, _, _>> {
        let wires = face
            .absolute_boundaries()
            .iter()
            .map(create_boundary)
            .collect::<Option<Vec<_>>>()?;
        Some(shell_create_polygon(
            &face.surface(),
            wires,
            face.orientation(),
            tolerance,
            preboundary,
            initial_primitives(primitive_config),
            Some(face_idx),
        ))
    };
    let faces: Vec<_> = shell
        .face_par_iter()
        .zip(preboundaries.into_par_iter())
        .enumerate()
        .map(create_face)
        .collect();
    faces.into_iter().collect::<Option<Vec<_>>>().map_or_else(
        || shell_tessellation_single_thread(shell, tolerance, sp, primitive_config),
        |faces| complete_live(faces.into_iter().collect(), primitive_config),
    )
}

/// Tessellates faces.
pub(super) fn shell_tessellation_single_thread<'a, C, S>(
    shell: &'a Shell<Point3, C, S>,
    tolerance: f64,
    sp: impl SP<S>,
    primitive_config: TessellationPrimitiveOptions,
) -> MeshedShell
where
    C: PolylineableCurve + 'a,
    S: PreMeshableSurface + 'a,
{
    use monstertruck_core::entry_map::FxEntryMap as EntryMap;
    use monstertruck_topology::Vertex as TVertex;
    let mut vmap = EntryMap::new(
        move |v: &TVertex<Point3>| v.id(),
        move |v| v.mapped(Point3::clone),
    );
    let mut edge_map = EntryMap::new(
        move |edge: &'a Edge<Point3, C>| edge.id(),
        move |edge| {
            let vf = edge.absolute_front();
            let v0 = vmap.entry_or_insert(vf).clone();
            let vb = edge.absolute_back();
            let v1 = vmap.entry_or_insert(vb).clone();
            let curve = edge.curve();
            let poly = PolylineCurve::from_curve(&curve, curve.range_tuple(), tolerance);
            // Spec 012 U4, as the parallel sibling above.
            Edge::new_unchecked(&v0, &v1, poly)
        },
    );
    // Populate and refine shared samples before meshing any incident face.
    shell
        .face_iter()
        .flat_map(monstertruck_topology::Face::absolute_boundaries)
        .for_each(|wire| {
            wire.iter().for_each(|edge| {
                let _ = edge_map.entry_or_insert(edge);
            });
        });
    let edge_map = HashMap::from(edge_map);
    refine_live_boundaries(shell, &edge_map, tolerance);
    let preboundaries = project_live_boundaries(shell, &edge_map, tolerance, &sp);
    let mut create_edge = move |edge: &'a Edge<Point3, C>| -> Edge<_, _> {
        let new_edge = &edge_map[&edge.id()];
        if edge.orientation() {
            new_edge.clone()
        } else {
            new_edge.inverse()
        }
    };
    let mut create_boundary = move |wire: &'a Wire<Point3, C>| -> Wire<_, _> {
        wire.edge_iter().map(&mut create_edge).collect()
    };
    let create_face = move |(face_idx, (face, preboundary)): (
        usize,
        (&'a Face<Point3, C, S>, _),
    )|
          -> Face<_, _, _> {
        let wires: Vec<_> = face
            .absolute_boundaries()
            .iter()
            .map(&mut create_boundary)
            .collect();
        shell_create_polygon(
            &face.surface(),
            wires,
            face.orientation(),
            tolerance,
            preboundary,
            initial_primitives(primitive_config),
            Some(face_idx),
        )
    };
    complete_live(
        shell
            .face_iter()
            .zip(preboundaries)
            .enumerate()
            .map(create_face)
            .collect(),
        primitive_config,
    )
}

fn log_exact_boundary(face_idx: usize, piece: Option<&PolyBoundaryPiece>) {
    if mesh_trace_enabled() {
        let exact_count = piece.map_or(0, |piece| piece.0.len());
        eprintln!(
            "mesh_trace face={face_idx} stage=exact_boundary points={exact_count} success={}",
            piece.is_some(),
        );
    }
}

fn tessellate_preboundary<S: PreMeshableSurface>(
    face_idx: usize,
    preboundary: Vec<PolyBoundaryPiece>,
    surface: &S,
    tolerance: f64,
    primitive_config: TessellationPrimitiveOptions,
) -> PolygonMesh {
    let close_start = Instant::now();
    let boundary = PolyBoundary::new(preboundary, surface, tolerance);
    log_mesh_trace(
        face_idx,
        "polyboundary",
        format!(
            "closed_loops={} uv_min=({:.6},{:.6}) uv_max=({:.6},{:.6})",
            boundary.loops().len(),
            boundary.uv_min().x,
            boundary.uv_min().y,
            boundary.uv_max().x,
            boundary.uv_max().y,
        ),
        close_start,
    );
    let mesh_start = Instant::now();
    let polygon = trimming_tessellation(surface, &boundary, tolerance, primitive_config, face_idx);
    log_mesh_trace(
        face_idx,
        "trimmed",
        format!(
            "tris={} quads={}",
            polygon.tri_faces().len(),
            polygon.quad_faces().len()
        ),
        mesh_start,
    );
    polygon
}

struct CShellTessellationContext<'a, C, S, P> {
    shell: &'a CompressedShell<Point3, C, S>,
    edges: &'a [CompressedEdge<PolylineCurve>],
    tolerance: f64,
    sp: &'a P,
}

fn cshell_boundary_piece<C, S, P>(
    face_idx: usize,
    wire: &[CompressedEdgeIndex],
    face_orientation: bool,
    surface: &S,
    context: &CShellTessellationContext<'_, C, S, P>,
) -> Option<PolyBoundaryPiece>
where
    C: PolylineableCurve + ParameterBoundary2D<S>,
    S: PreMeshableSurface,
    P: SP<S>,
{
    let shell = context.shell;
    let edges = context.edges;
    let tolerance = context.tolerance;
    let sp = context.sp;
    let exact_edges = |boundary_tolerance| {
        oriented_edge_indices(wire, face_orientation)
            .filter_map(|(edge_index, edge_orientation)| {
                let edge = shell.edges.get(edge_index)?;
                let mut boundary = edge
                    .curve
                    .parameter_boundary_2d(surface, boundary_tolerance);
                if !edge_orientation {
                    boundary = boundary.map(|mut boundary| {
                        boundary.reverse();
                        boundary
                    });
                }
                let polyline = if boundary_tolerance.near(&tolerance) {
                    if edge_orientation {
                        edges.get(edge_index)?.curve.clone()
                    } else {
                        edges.get(edge_index)?.curve.inverse()
                    }
                } else {
                    fallback_polyline_curve(edge, edge_orientation, boundary_tolerance)
                };
                Some((edge_orientation, &edge.curve, boundary, polyline))
            })
            .collect::<Vec<_>>()
    };
    let create_exact_piece = |boundary_tolerance| {
        let exact_edges = exact_edges(boundary_tolerance);
        let direct_piece = PolyBoundaryPiece::try_new_from_exact(
            surface,
            exact_edges
                .iter()
                .map(|(orientation, curve, _, _)| (*orientation, *curve)),
            boundary_tolerance,
        );
        let aligned_piece = PolyBoundaryPiece::try_new_from_aligned_exact(
            surface,
            exact_edges
                .into_iter()
                .map(|(_, _, boundary, polyline)| (boundary, polyline)),
            sp,
        );
        aligned_piece.or(direct_piece)
    };
    let exact_piece = create_exact_piece(tolerance);
    log_exact_boundary(face_idx, exact_piece.as_ref());
    exact_piece
        .or_else(|| {
            boundary_tolerance_candidates(tolerance)
                .into_iter()
                .skip(1)
                .find_map(create_exact_piece)
        })
        .or_else(|| {
            let wire_iter = oriented_edge_indices(wire, face_orientation).filter_map(
                |(edge_index, edge_orientation)| {
                    if edge_orientation {
                        Some(edges.get(edge_index)?.curve.clone())
                    } else {
                        Some(edges.get(edge_index)?.curve.inverse())
                    }
                },
            );
            PolyBoundaryPiece::try_new(surface, wire_iter, sp, tolerance)
        })
}

fn collect_cshell_preboundary<C, S, P>(
    face_idx: usize,
    face: &CompressedFace<S>,
    context: &CShellTessellationContext<'_, C, S, P>,
) -> Option<Vec<PolyBoundaryPiece>>
where
    C: PolylineableCurve + ParameterBoundary2D<S>,
    S: PreMeshableSurface,
    P: SP<S>,
{
    let boundary_start = Instant::now();
    let preboundary: Option<Vec<_>> = face
        .boundaries
        .iter()
        .map(|wire| cshell_boundary_piece(face_idx, wire, face.orientation, &face.surface, context))
        .collect();
    if let Some(preboundary) = &preboundary {
        let point_count = preboundary.iter().map(|piece| piece.0.len()).sum::<usize>();
        log_mesh_trace(
            face_idx,
            "preboundary",
            format!("loops={} points={point_count}", preboundary.len()),
            boundary_start,
        );
    } else {
        log_mesh_trace(face_idx, "preboundary", "failed", boundary_start);
    }
    preboundary
}

fn tessellate_cshell_face<S: PreMeshableSurface>(
    face_idx: usize,
    face: &CompressedFace<S>,
    preboundary: Option<Vec<PolyBoundaryPiece>>,
    tolerance: f64,
    primitive_config: TessellationPrimitiveOptions,
) -> CompressedFace<Option<PolygonMesh>> {
    let face_start = Instant::now();
    let boundaries = face.boundaries.clone();
    let surface = &face.surface;
    let is_untrimmed = boundaries.iter().all(std::vec::Vec::is_empty);
    if is_untrimmed && let (Some(urange), Some(vrange)) = surface.try_range_tuple() {
        let polygon =
            untrimmed_tessellation(surface, (urange, vrange), tolerance, primitive_config.mode);
        log_mesh_trace(face_idx, "untrimmed", "ok", face_start);
        observe_face_drop(
            surface,
            Some(face_idx),
            Some(&polygon),
            true,
            boundaries.len(),
            0,
        );
        return CompressedFace {
            boundaries,
            orientation: face.orientation,
            surface: Some(polygon),
        };
    }
    let polygon = preboundary.map(|preboundary| {
        tessellate_preboundary(face_idx, preboundary, surface, tolerance, primitive_config)
    });
    log_mesh_trace(
        face_idx,
        "face",
        format!("surface={}", polygon.is_some()),
        face_start,
    );
    observe_face_drop(
        surface,
        Some(face_idx),
        polygon.as_ref(),
        is_untrimmed,
        boundaries.len(),
        boundaries.iter().map(std::vec::Vec::len).sum(),
    );
    CompressedFace {
        boundaries,
        orientation: face.orientation,
        surface: polygon,
    }
}

/// Tessellates faces.
pub(super) fn cshell_tessellation<'a, C, S>(
    shell: &CompressedShell<Point3, C, S>,
    tolerance: f64,
    sp: impl SP<S>,
    primitive_config: TessellationPrimitiveOptions,
) -> MeshedCompressedShell
where
    C: PolylineableCurve + ParameterBoundary2D<S> + 'a,
    S: PreMeshableSurface + 'a,
{
    let vertices = shell.vertices.clone();
    let tessellate_edge = |edge: &CompressedEdge<C>| CompressedEdge {
        vertices: edge.vertices,
        curve: PolylineCurve::from_curve(&edge.curve, edge.curve.range_tuple(), tolerance),
    };
    #[cfg(not(target_arch = "wasm32"))]
    let mut edges: Vec<_> = shell.edges.par_iter().map(tessellate_edge).collect();
    #[cfg(target_arch = "wasm32")]
    let mut edges: Vec<_> = shell.edges.iter().map(tessellate_edge).collect();
    refine_indexed_boundaries(
        &shell.edges,
        &mut edges,
        shell
            .faces
            .iter()
            .flat_map(|face| face.boundaries.iter().map(Vec::as_slice)),
        |edge| edge.index,
        tolerance,
    );
    let preboundaries = project_indexed_boundaries(
        &shell.edges,
        &mut edges,
        &shell.faces,
        tolerance,
        |edges, index, face| {
            let context = CShellTessellationContext {
                shell,
                edges,
                tolerance,
                sp: &sp,
            };
            ProjectedBoundary::new(
                collect_cshell_preboundary(index, face, &context),
                &face.surface,
            )
        },
        |face| {
            face.boundaries
                .iter()
                .flatten()
                .map(|edge| edge.index)
                .collect()
        },
    );
    let tessellate_face = |(face_idx, (face, preboundary)): (usize, (&CompressedFace<S>, _))| {
        tessellate_cshell_face(
            face_idx,
            face,
            preboundary,
            tolerance,
            initial_primitives(primitive_config),
        )
    };
    #[cfg(not(target_arch = "wasm32"))]
    let faces = shell
        .faces
        .par_iter()
        .zip(preboundaries.into_par_iter())
        .enumerate()
        .map(tessellate_face)
        .collect();
    #[cfg(target_arch = "wasm32")]
    let faces = shell
        .faces
        .iter()
        .zip(preboundaries)
        .enumerate()
        .map(tessellate_face)
        .collect();
    complete_compressed(
        MeshedCompressedShell {
            vertices,
            edges,
            faces,
            vertex_stable_ids: None,
            edge_stable_ids: None,
            face_stable_ids: None,
        },
        primitive_config,
    )
}

pub(super) fn trimmed_cshell_tessellation<'a, C, S, T>(
    shell: &TrimmedShell<C, S, T>,
    tolerance: f64,
    sp: impl SP<S>,
    primitive_config: TessellationPrimitiveOptions,
) -> MeshedCompressedShell
where
    C: PolylineableCurve + ParameterBoundary2D<S> + ExactParameterBoundary2D<S> + 'a,
    S: PreMeshableSurface + 'a,
    T: ExactTrimBoundary2D + Parallelizable + 'a,
    <C as ExactParameterBoundary2D<S>>::BoundaryCurve: ExactTrimBoundary2D,
{
    compressed_trimmed_shell_tessellation_with_isoparams(
        shell,
        tolerance,
        sp,
        primitive_config,
        None,
    )
    .shell
}

fn trimmed_exact_edge_polylines<C, S, T>(
    shell: &TrimmedShell<C, S, T>,
    tolerance: f64,
) -> HashMap<usize, PolylineCurve>
where
    C: PolylineableCurve,
    S: PreMeshableSurface,
    T: ExactTrimBoundary2D,
{
    shell
        .faces
        .iter()
        .flat_map(|face| {
            face.boundaries.iter().flat_map(move |wire| {
                wire.iter().filter_map(move |edge_use| {
                    edge_use
                        .trim_curve
                        .as_ref()
                        .map(|trim_curve| (edge_use.index, &face.surface, trim_curve))
                })
            })
        })
        .fold(
            HashMap::<usize, PolylineCurve>::default(),
            |mut acc, (edge_idx, surface, trim_curve)| {
                let edge = &shell.edges[edge_idx];
                let candidate = polyline_from_trim_curve(
                    surface,
                    trim_curve,
                    edge.vertices,
                    &shell.vertices,
                    tolerance,
                )
                .map_or_else(
                    || fallback_polyline_curve(edge, true, tolerance),
                    |curve| {
                        fallback_polyline_curve_with_min_points(edge, true, tolerance, curve.len())
                    },
                );
                match acc.entry(edge_idx) {
                    Entry::Occupied(mut entry) => {
                        if candidate.len() > entry.get().len() {
                            entry.insert(candidate);
                        }
                    }
                    Entry::Vacant(entry) => {
                        entry.insert(candidate);
                    }
                }
                acc
            },
        )
}

fn tessellate_trimmed_edges<C: PolylineableCurve>(
    shell_edges: &[CompressedEdge<C>],
    exact_edge_polylines: &HashMap<usize, PolylineCurve>,
    tolerance: f64,
) -> Vec<CompressedEdge<PolylineCurve>> {
    let tessellate_edge = |(edge_idx, edge): (usize, &CompressedEdge<C>)| {
        let curve = &edge.curve;
        CompressedEdge {
            vertices: edge.vertices,
            curve: exact_edge_polylines
                .get(&edge_idx)
                .cloned()
                .unwrap_or_else(|| {
                    PolylineCurve::from_curve(curve, curve.range_tuple(), tolerance)
                }),
        }
    };
    #[cfg(not(target_arch = "wasm32"))]
    {
        shell_edges
            .par_iter()
            .enumerate()
            .map(tessellate_edge)
            .collect()
    }
    #[cfg(target_arch = "wasm32")]
    {
        shell_edges
            .iter()
            .enumerate()
            .map(tessellate_edge)
            .collect()
    }
}

struct TrimmedTessellationContext<'a, C, S, T, P> {
    shell: &'a TrimmedShell<C, S, T>,
    edges: &'a [CompressedEdge<PolylineCurve>],
    tolerance: f64,
    sp: &'a P,
}

fn fallback_trimmed_boundary_piece<C, S, T, P>(
    wire: &[CompressedEdgeUse<T>],
    face_orientation: bool,
    surface: &S,
    context: &TrimmedTessellationContext<'_, C, S, T, P>,
) -> Option<PolyBoundaryPiece>
where
    C: PolylineableCurve + ParameterBoundary2D<S> + ExactParameterBoundary2D<S>,
    S: PreMeshableSurface,
    T: ExactTrimBoundary2D,
    <C as ExactParameterBoundary2D<S>>::BoundaryCurve: ExactTrimBoundary2D,
    P: SP<S>,
{
    let shell = context.shell;
    let tolerance = context.tolerance;
    let sp = context.sp;
    boundary_tolerance_candidates(tolerance)
        .into_iter()
        .skip(1)
        .find_map(|boundary_tolerance| {
            PolyBoundaryPiece::try_new_from_trimmed(
                surface,
                oriented_trimmed_edge_uses(wire, face_orientation).filter_map(
                    |(edge_index, edge_orientation, trim_curve)| {
                        shell
                            .edges
                            .get(edge_index)
                            .map(|edge| (edge_orientation, trim_curve, &edge.curve))
                    },
                ),
                boundary_tolerance,
            )
            .or_else(|| {
                let wire_iter = oriented_trimmed_edge_uses(wire, face_orientation).filter_map(
                    |(edge_index, edge_orientation, _)| {
                        shell.edges.get(edge_index).map(|edge| {
                            fallback_polyline_curve(edge, edge_orientation, boundary_tolerance)
                        })
                    },
                );
                PolyBoundaryPiece::try_new(surface, wire_iter, sp, tolerance)
            })
        })
}

fn trace_trimmed_boundary_piece<C, S, T>(
    face_idx: usize,
    wire: &[CompressedEdgeUse<T>],
    surface: &S,
    shell: &TrimmedShell<C, S, T>,
    tolerance: f64,
    piece: Option<&PolyBoundaryPiece>,
    wire_start: Instant,
) where
    C: ParameterBoundary2D<S>,
    T: ExactTrimBoundary2D,
{
    if mesh_trace_enabled() {
        let exact_count = wire
            .iter()
            .filter(|edge_use| {
                edge_use.trim_curve.as_ref().is_some_and(|trim_curve| {
                    !trim_curve.exact_trim_boundary_2d(tolerance).is_empty()
                }) || shell.edges.get(edge_use.index).is_some_and(|edge| {
                    edge.curve
                        .parameter_boundary_2d(surface, tolerance)
                        .is_some()
                })
            })
            .count();
        eprintln!(
            "mesh_trace face={face_idx} stage=exact-boundary edges={exact_count}/{} success={}",
            wire.len(),
            piece.is_some(),
        );
    }
    log_mesh_trace(
        face_idx,
        "wire",
        format!("edges={} success={}", wire.len(), piece.is_some()),
        wire_start,
    );
}

fn trimmed_boundary_piece<C, S, T, P>(
    face_idx: usize,
    wire: &[CompressedEdgeUse<T>],
    face_orientation: bool,
    surface: &S,
    context: &TrimmedTessellationContext<'_, C, S, T, P>,
) -> Option<PolyBoundaryPiece>
where
    C: PolylineableCurve + ParameterBoundary2D<S> + ExactParameterBoundary2D<S>,
    S: PreMeshableSurface,
    T: ExactTrimBoundary2D,
    <C as ExactParameterBoundary2D<S>>::BoundaryCurve: ExactTrimBoundary2D,
    P: SP<S>,
{
    let shell = context.shell;
    let edges = context.edges;
    let tolerance = context.tolerance;
    let sp = context.sp;
    let wire_start = Instant::now();
    let all_exact = wire.iter().all(|edge_use| edge_use.trim_curve.is_some());
    let direct_trim_piece = || {
        PolyBoundaryPiece::try_new_from_trimmed(
            surface,
            oriented_trimmed_edge_uses(wire, face_orientation).filter_map(
                |(edge_index, edge_orientation, trim_curve)| {
                    shell
                        .edges
                        .get(edge_index)
                        .map(|edge| (edge_orientation, trim_curve, &edge.curve))
                },
            ),
            tolerance,
        )
    };
    let aligned_trim_piece =
        || {
            PolyBoundaryPiece::try_new_from_aligned_trimmed(
                surface,
                oriented_trimmed_edge_uses(wire, face_orientation).filter_map(
                    |(edge_index, edge_orientation, trim_curve)| {
                        shell.edges.get(edge_index).zip(edges.get(edge_index)).map(
                            |(edge, sample)| {
                                let mut polyline = sample.curve.clone();
                                if !edge_orientation {
                                    polyline.invert();
                                }
                                (edge_orientation, trim_curve, &edge.curve, polyline)
                            },
                        )
                    },
                ),
                sp,
                tolerance,
            )
        };
    // Every topological edge has a shell-wide sample chain, including
    // edges without authored pcurves. Prefer those exact 3D samples on
    // every face; independently evaluating a sampled UV trim can move
    // a point by the inverse-projection residual and break shell stitching.
    let mut piece = aligned_trim_piece()
        .filter(PolyBoundaryPiece::is_cdt_compatible)
        .or_else(direct_trim_piece);
    if piece.is_none() && !all_exact {
        piece = fallback_trimmed_boundary_piece(wire, face_orientation, surface, context);
    }
    trace_trimmed_boundary_piece(
        face_idx,
        wire,
        surface,
        shell,
        tolerance,
        piece.as_ref(),
        wire_start,
    );
    piece
}

fn tessellate_trimmed_preboundary<S: PreMeshableSurface>(
    face_idx: usize,
    preboundary: Vec<PolyBoundaryPiece>,
    surface: &S,
    tolerance: f64,
    primitive_config: TessellationPrimitiveOptions,
    isoparametric_options: Option<IsoparametricCurveOptions>,
) -> (Option<PolygonMesh>, Vec<Vec<Point3>>) {
    let close_start = Instant::now();
    let boundary = PolyBoundary::new(preboundary, surface, tolerance);
    log_mesh_trace(
        face_idx,
        "polyboundary",
        format!(
            "closed_loops={} uv_min=({:.6},{:.6}) uv_max=({:.6},{:.6})",
            boundary.loops().len(),
            boundary.uv_min().x,
            boundary.uv_min().y,
            boundary.uv_max().x,
            boundary.uv_max().y,
        ),
        close_start,
    );
    let isoparams = isoparametric_options
        .map_or_default(|options| boundary.isoparametric_curves(surface, options));
    let mesh_start = Instant::now();
    let polygon = trimming_tessellation(surface, &boundary, tolerance, primitive_config, face_idx);
    log_mesh_trace(
        face_idx,
        "trimmed",
        format!(
            "tris={} quads={}",
            polygon.tri_faces().len(),
            polygon.quad_faces().len()
        ),
        mesh_start,
    );
    (Some(polygon), isoparams)
}

fn collect_trimmed_preboundary<C, S, T, P>(
    face_idx: usize,
    face: &CompressedTrimmedFace<S, T>,
    context: &TrimmedTessellationContext<'_, C, S, T, P>,
) -> Option<Vec<PolyBoundaryPiece>>
where
    C: PolylineableCurve + ParameterBoundary2D<S> + ExactParameterBoundary2D<S>,
    S: PreMeshableSurface,
    T: ExactTrimBoundary2D,
    <C as ExactParameterBoundary2D<S>>::BoundaryCurve: ExactTrimBoundary2D,
    P: SP<S>,
{
    let boundary_start = Instant::now();
    let preboundary = face
        .boundaries
        .iter()
        .map(|wire| {
            trimmed_boundary_piece(face_idx, wire, face.orientation, &face.surface, context)
        })
        .collect::<Option<Vec<_>>>();
    if let Some(preboundary) = &preboundary {
        let point_count = preboundary.iter().map(|piece| piece.0.len()).sum::<usize>();
        log_mesh_trace(
            face_idx,
            "preboundary",
            format!("loops={} points={point_count}", preboundary.len()),
            boundary_start,
        );
    } else {
        log_mesh_trace(face_idx, "preboundary", "failed", boundary_start);
    }
    preboundary
}

fn tessellate_trimmed_face<S: PreMeshableSurface, T>(
    face_idx: usize,
    face: &CompressedTrimmedFace<S, T>,
    preboundary: Option<Vec<PolyBoundaryPiece>>,
    tolerance: f64,
    primitive_config: TessellationPrimitiveOptions,
    isoparametric_options: Option<IsoparametricCurveOptions>,
) -> (CompressedFace<Option<PolygonMesh>>, Vec<Vec<Point3>>) {
    let face_start = Instant::now();
    log_mesh_trace(face_idx, "face-start", "", face_start);
    let boundaries = face
        .boundaries
        .iter()
        .map(|wire| {
            wire.iter()
                .map(|edge_use| CompressedEdgeIndex {
                    index: edge_use.index,
                    orientation: edge_use.orientation,
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let surface = &face.surface;
    let is_untrimmed = boundaries.iter().all(std::vec::Vec::is_empty);
    if is_untrimmed && let (Some(urange), Some(vrange)) = surface.try_range_tuple() {
        let polygon =
            untrimmed_tessellation(surface, (urange, vrange), tolerance, primitive_config.mode);
        let isoparams = isoparametric_options.map_or_default(|options| {
            untrimmed_isoparametric_curves(surface, (urange, vrange), options)
        });
        log_mesh_trace(face_idx, "untrimmed", "ok", face_start);
        observe_face_drop(
            surface,
            Some(face_idx),
            Some(&polygon),
            true,
            boundaries.len(),
            0,
        );
        return (
            CompressedFace {
                boundaries,
                orientation: face.orientation,
                surface: Some(polygon),
            },
            isoparams,
        );
    }
    let (polygon, isoparams) = preboundary.map_or_default(|preboundary| {
        let chart = TrimChart::new(surface);
        if chart.is_wrapped() {
            // In particular, refuse independently generated extrapolated
            // pcurve samples that do not belong to the actual tiled chart.
            if !preboundary
                .iter()
                .flat_map(|piece| &piece.0)
                .all(|p| chart.evaluate(p.x, p.y).distance(p.point) <= tolerance)
            {
                return (None, Vec::new());
            }
            tessellate_trimmed_preboundary(
                face_idx,
                preboundary,
                &chart,
                tolerance,
                primitive_config,
                isoparametric_options,
            )
        } else {
            tessellate_trimmed_preboundary(
                face_idx,
                preboundary,
                surface,
                tolerance,
                primitive_config,
                isoparametric_options,
            )
        }
    });
    log_mesh_trace(
        face_idx,
        "face",
        format!("surface={}", polygon.is_some()),
        face_start,
    );
    observe_face_drop(
        surface,
        Some(face_idx),
        polygon.as_ref(),
        is_untrimmed,
        boundaries.len(),
        boundaries.iter().map(std::vec::Vec::len).sum(),
    );
    (
        CompressedFace {
            boundaries,
            orientation: face.orientation,
            surface: polygon,
        },
        isoparams,
    )
}

pub(super) fn compressed_trimmed_shell_tessellation_with_isoparams<'a, C, S, T>(
    shell: &TrimmedShell<C, S, T>,
    tolerance: f64,
    sp: impl SP<S>,
    primitive_config: TessellationPrimitiveOptions,
    isoparametric_options: Option<IsoparametricCurveOptions>,
) -> CompressedShellTessellation
where
    C: PolylineableCurve + ParameterBoundary2D<S> + ExactParameterBoundary2D<S> + 'a,
    S: PreMeshableSurface + 'a,
    T: ExactTrimBoundary2D + Parallelizable + 'a,
    <C as ExactParameterBoundary2D<S>>::BoundaryCurve: ExactTrimBoundary2D,
{
    let vertices = shell.vertices.clone();
    let exact_edge_polylines = trimmed_exact_edge_polylines(shell, tolerance);
    let mut edges = tessellate_trimmed_edges(&shell.edges, &exact_edge_polylines, tolerance);
    refine_indexed_boundaries(
        &shell.edges,
        &mut edges,
        shell
            .faces
            .iter()
            .flat_map(|face| face.boundaries.iter().map(Vec::as_slice)),
        |edge| edge.index,
        tolerance,
    );
    let preboundaries = project_indexed_boundaries(
        &shell.edges,
        &mut edges,
        &shell.faces,
        tolerance,
        |edges, index, face| {
            let context = TrimmedTessellationContext {
                shell,
                edges,
                tolerance,
                sp: &sp,
            };
            ProjectedBoundary::new(
                collect_trimmed_preboundary(index, face, &context),
                &face.surface,
            )
        },
        |face| {
            face.boundaries
                .iter()
                .flatten()
                .map(|edge| edge.index)
                .collect()
        },
    );
    let tessellate_face =
        |(face_idx, (face, preboundary)): (usize, (&CompressedTrimmedFace<S, T>, _))| {
            tessellate_trimmed_face(
                face_idx,
                face,
                preboundary,
                tolerance,
                initial_primitives(primitive_config),
                isoparametric_options,
            )
        };
    #[cfg(not(target_arch = "wasm32"))]
    let face_outputs = shell
        .faces
        .par_iter()
        .zip(preboundaries.into_par_iter())
        .enumerate()
        .map(tessellate_face)
        .collect::<Vec<_>>();
    #[cfg(target_arch = "wasm32")]
    let face_outputs = shell
        .faces
        .iter()
        .zip(preboundaries)
        .enumerate()
        .map(tessellate_face)
        .collect::<Vec<_>>();
    let (faces, face_isoparams) = face_outputs.into_iter().unzip();
    CompressedShellTessellation {
        shell: complete_compressed(
            MeshedCompressedShell {
                vertices,
                edges,
                faces,
                vertex_stable_ids: None,
                edge_stable_ids: None,
                face_stable_ids: None,
            },
            primitive_config,
        ),
        face_isoparams,
    }
}

fn shell_create_polygon<S: PreMeshableSurface>(
    surface: &S,
    wires: Vec<Wire<Point3, PolylineCurve>>,
    orientation: bool,
    tolerance: f64,
    preboundary: Option<Vec<PolyBoundaryPiece>>,
    primitive_config: TessellationPrimitiveOptions,
    face_idx: Option<usize>,
) -> Face<Point3, PolylineCurve, Option<PolygonMesh>> {
    // Fast path: untrimmed face with bounded surface domain.
    let is_untrimmed = wires.iter().all(|w| w.is_empty());
    let polygon = if is_untrimmed {
        if let (Some(urange), Some(vrange)) = surface.try_range_tuple() {
            Some(untrimmed_tessellation(
                surface,
                (urange, vrange),
                tolerance,
                primitive_config.mode,
            ))
        } else {
            None
        }
    } else {
        preboundary.map(|preboundary| {
            let boundary = PolyBoundary::new(preboundary, &surface, tolerance);
            trimming_tessellation(surface, &boundary, tolerance, primitive_config, usize::MAX)
        })
    };
    let loops = wires.len();
    let edges = wires.iter().map(|wire| wire.len()).sum();
    observe_face_drop(
        surface,
        face_idx,
        polygon.as_ref(),
        is_untrimmed,
        loops,
        edges,
    );
    let mut new_face = Face::new_unchecked(wires, polygon);
    if !orientation {
        new_face.invert();
    }
    new_face
}

#[test]
#[ignore = "resource-backed repeated tessellation timing benchmark"]
#[cfg(not(target_arch = "wasm32"))]
fn par_bench() {
    use monstertruck_modeling::*;
    use std::time::Instant;
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/shape/bottle.json"
    );
    let json = std::fs::read_to_string(path).expect("bottle.json resource missing");
    let solid: Solid = serde_json::from_str(&json).unwrap();
    let shell = solid.into_boundaries().pop().unwrap();

    let instant = Instant::now();
    (0..100).for_each(|_| {
        let _shell = shell_tessellation(
            &shell,
            0.01,
            by_search_parameter,
            TessellationPrimitiveOptions::default(),
        );
    });
    println!("{}ms", instant.elapsed().as_millis());

    let instant = Instant::now();
    (0..100).for_each(|_| {
        let _shell = shell_tessellation_single_thread(
            &shell,
            0.01,
            by_search_parameter,
            TessellationPrimitiveOptions::default(),
        );
    });
    println!("{}ms", instant.elapsed().as_millis());
}

#[cfg(test)]
mod tests;
