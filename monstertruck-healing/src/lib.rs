//! Shape healing for solids imported from other CAD systems.
//!
//! The compressed-shell repair passes that turn a loaded B-rep into something a
//! boolean kernel can work with: closed-edge and closed-face splitting, seam
//! stripping, pass-through-edge dedup, shell orientation normalization and opt-in
//! conservative naked-edge welding.
//!
//! These passes are POST-CSG and kernel-independent -- nothing here references a
//! boolean backend, which is why the crate sits below both the published
//! `monstertruck-solid` marching kernel and any external SSI boolean backend
//! rather than inside either.

#![cfg_attr(not(debug_assertions), deny(warnings))]
#![deny(clippy::all, rust_2018_idioms)]

pub(crate) use ahash::AHashSet as HashSet;

use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use monstertruck_geometry::prelude::*;
use monstertruck_meshing::rexport_polymesh::PolylineCurve;
use monstertruck_topology::StableId;
use monstertruck_topology::compress::{
    CompressedEdge, CompressedEdgeIndex, CompressedEdgeUse, CompressedFace, CompressedShell,
    CompressedSolid, CompressedTrimmedFace, CompressedTrimmedShell, CompressedTrimmedSolid,
};
use monstertruck_topology::repair::{
    SameDomainUnification, SurfaceDomainRelation, split_non_simple_compressed_trimmed_wires,
    split_non_simple_compressed_wires, split_pinched_compressed_faces,
    split_singular_compressed_trimmed_vertices, unify_same_domain_compressed_trimmed_faces,
};
use monstertruck_topology::trimmed::{TrimmedShell, TrimmedSolid};
use monstertruck_traits::SnapCurveEndpoints;
use rustc_hash::FxHashMap as HashMap;
use std::env;
// `web_time::Instant` is `std::time::Instant` on native and falls back to the
// browser performance clock on wasm32, where `std::time::Instant::now()` panics.
use web_time::Instant;

mod naked_edge_weld;
pub use naked_edge_weld::{SkipReason, SnapError, SnapReport, snap_naked_edges};

type Edge<C> = CompressedEdge<C>;
type EdgeIndex = CompressedEdgeIndex;
type Wire = Vec<EdgeIndex>;
type Face<S> = CompressedFace<S>;
type Shell<P, C, S> = CompressedShell<P, C, S>;

fn append_unassigned_stable_ids(ids: &mut Option<Vec<StableId>>, count: usize) {
    if let Some(ids) = ids {
        ids.extend(std::iter::repeat_n(StableId::UNASSIGNED, count));
    }
}

fn curves_cover_same_span<C>(left: &C, right: &C, tol: f64) -> bool
where C: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + ParameterDivision1D<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3> {
    if !tol.is_finite() || tol < KERNEL_EPSILON {
        return false;
    }
    let tol2 = tol * tol;
    let direction_is_covered = |source: &C, target: &C| {
        let Some(range) = source.try_range_tuple() else {
            return false;
        };
        let span = range.1 - range.0;
        if !range.0.is_finite()
            || !range.1.is_finite()
            || matches!(span.classify(), std::num::FpCategory::Zero)
        {
            return false;
        }
        let Some((_, points)) = source.try_parameter_division(range, tol) else {
            return false;
        };
        let mut hint = None;
        points.into_iter().all(|point| {
            let parameter = target
                .search_nearest_parameter(point, hint, 100)
                .or_else(|| target.search_nearest_parameter(point, None, 100));
            let Some(parameter) = parameter else {
                return false;
            };
            hint = Some(parameter);
            target.evaluate(parameter).distance2(point) <= tol2
        })
    };
    direction_is_covered(left, right) && direction_is_covered(right, left)
}

fn geometric_slit<C>(edges: &[CompressedEdge<C>], wire: &[CompressedEdgeIndex], tol: f64) -> bool
where C: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + ParameterDivision1D<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3> {
    if wire.len() != 2 || wire[0].index == wire[1].index {
        return false;
    }
    let Some(left) = edges.get(wire[0].index) else {
        return false;
    };
    let Some(right) = edges.get(wire[1].index) else {
        return false;
    };
    let (l0, l1) = left.vertices;
    let (r0, r1) = right.vertices;
    if !((l0 == r0 && l1 == r1) || (l0 == r1 && l1 == r0)) {
        return false;
    }
    curves_cover_same_span(&left.curve, &right.curve, tol)
}

fn remove_geometric_trimmed_slit_boundaries<C, S, T>(
    shell: &mut CompressedTrimmedShell<Point3, C, S, T>,
    tol: f64,
) where
    C: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + ParameterDivision1D<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>,
    T: Clone + Invertible + PartialEq,
{
    let edges = &shell.edges;
    shell.faces.iter_mut().for_each(|face| {
        face.boundaries.retain(|wire| {
            if wire.len() != 2 || wire[0].index == wire[1].index {
                return true;
            }
            let plain = [
                CompressedEdgeIndex {
                    index: wire[0].index,
                    orientation: wire[0].orientation,
                },
                CompressedEdgeIndex {
                    index: wire[1].index,
                    orientation: wire[1].orientation,
                },
            ];
            if !geometric_slit(edges, &plain, tol) {
                return true;
            }

            // Two distinct topological edges may be geometrically coincident for
            // a legitimate periodic seam. 3-D coincidence is therefore only a
            // candidate. A removable slit also needs face-local proof: both
            // stored trims must exist and retrace the same UV curve in opposite
            // directions. Literal trim equality after inversion is deliberately
            // a sufficient-only test; equivalent but differently represented
            // trims fail closed rather than deleting topology.
            let (Some(left_trim), Some(right_trim)) = (&wire[0].trim_curve, &wire[1].trim_curve)
            else {
                return true;
            };
            let mut reversed = right_trim.clone();
            reversed.invert();
            left_trim != &reversed
        });
    });
    shell.retain_faces(|face| !face.boundaries.is_empty());
}

trait SP<S>: Fn(&S, Point3, Option<(f64, f64)>) -> Option<(f64, f64)> {}
impl<S, F> SP<S> for F where F: Fn(&S, Point3, Option<(f64, f64)>) -> Option<(f64, f64)> {}

/// Numeric UV snap for a genuine finite domain, not a geometric relocation.
/// Values far outside the finite chart are refused; clamping them would
/// silently change the 3D trim curve and conceal an invalid projection.
fn normalize_intrinsic_parameter(value: f64, (min, max): (f64, f64)) -> Option<f64> {
    let span = max - min;
    if !value.is_finite() || !min.is_finite() || !max.is_finite() || !span.is_finite() || span < 0.0
    {
        return None;
    }
    let policy = DEFAULT_NUMERICAL_TOLERANCES;
    let slack = (policy.healing_projection_parameter_roundoff_ulps * f64::EPSILON).mul_add(
        min.abs().max(max.abs()),
        policy.healing_projection_parameter_relative * span,
    );
    if value < min {
        (min - value <= slack).then_some(min)
    } else if value > max {
        (value - max <= slack).then_some(max)
    } else {
        Some(value)
    }
}

/// Normalize along a native UV axis. Periods are expressed in native
/// parameter units; there is no relationship to model-space `KERNEL_EPSILON`.
fn normalize_parameter_axis(
    value: f64,
    previous: Option<f64>,
    period: Option<f64>,
    range: Option<(f64, f64)>,
) -> Option<f64> {
    if !value.is_finite()
        || previous.is_some_and(|previous| !previous.is_finite())
        || period.is_some_and(|period| !period.is_finite() || period <= 0.0)
    {
        return None;
    }
    if let Some(previous) = previous {
        return period.map_or_else(
            || {
                range.map_or(Some(value), |range| {
                    normalize_intrinsic_parameter(value, range)
                })
            },
            |period| {
                let turns = ((previous - value) / period).round();
                let shifted = turns.mul_add(period, value);
                shifted.is_finite().then_some(shifted)
            },
        );
    }
    match (period, range) {
        (Some(period), Some((min, max))) => {
            let span = max - min;
            if !min.is_finite() || !max.is_finite() || !span.is_finite() || span < 0.0 {
                return None;
            }
            let wrapped = min + (value - min).rem_euclid(period);
            normalize_intrinsic_parameter(wrapped, (min, max))
        }
        (Some(_) | None, None) => Some(value),
        (None, Some(range)) => normalize_intrinsic_parameter(value, range),
    }
}

/// Use one explicit intrinsic-bound policy for both sampled trim recovery
/// and analytically reconstructed linear trim segments.
fn normalize_surface_parameter<S: ParametricSurface>(
    surface: &S,
    uv: Point2,
    previous: Option<Point2>,
) -> Option<Point2> {
    let (u_range, v_range) = surface.try_range_tuple();
    let (intrinsic_u, intrinsic_v) = surface.parameter_bounds_are_intrinsic();
    Some(Point2::new(
        normalize_parameter_axis(
            uv.x,
            previous.map(|uv| uv.x),
            surface.period_u(),
            u_range.filter(|_| intrinsic_u),
        )?,
        normalize_parameter_axis(
            uv.y,
            previous.map(|uv| uv.y),
            surface.period_v(),
            v_range.filter(|_| intrinsic_v),
        )?,
    ))
}

fn search_surface_parameter<S>(
    surface: &S,
    point: Point3,
    hint: Option<(f64, f64)>,
) -> Option<(f64, f64)>
where
    S: SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    surface
        .search_parameter(point, hint, 100)
        .or_else(|| surface.search_parameter(point, None, 100))
        .or_else(|| surface.search_nearest_parameter(point, hint, 100))
        .or_else(|| surface.search_nearest_parameter(point, None, 100))
}

mod split_closed_edges;
use split_closed_edges::{split_closed_edges, split_closed_edges_trimmed};

mod split_pass_through_edges;
use split_pass_through_edges::{
    dedup_coincident_pass_through_edges, remap_trimmed_edge_uses_for_dedup,
    split_pass_through_edges, split_pass_through_edges_trimmed,
};

mod split_closed_faces;
use split_closed_faces::split_closed_faces;

mod split_seam_faces;
use split_seam_faces::split_seam_faces_trimmed;

fn same_surface<S: ParametricSurface3D>(lhs: &S, rhs: &S) -> bool {
    let sample_params = |surface: &S| {
        if let (Some((u0, u1)), Some((v0, v1))) = surface.try_range_tuple() {
            [
                (u0, v0),
                (u1, v0),
                (u0, v1),
                (u1, v1),
                (f64::midpoint(u0, u1), f64::midpoint(v0, v1)),
            ]
        } else {
            [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (0.5, 0.5)]
        }
    };
    sample_params(lhs)
        .into_iter()
        .zip(sample_params(rhs))
        .all(|((lu, lv), (ru, rv))| lhs.evaluate(lu, lv).near(&rhs.evaluate(ru, rv)))
}

fn preserved_trim_for_same_edge<C, S, T>(
    original: &CompressedTrimmedShell<Point3, C, S, T>,
    surface: &S,
    edge_index: usize,
    orientation: bool,
) -> Option<T>
where
    C: Clone,
    S: ParametricSurface3D,
    T: Clone + Invertible,
{
    original
        .faces
        .iter()
        .filter(|face| same_surface(&face.surface, surface))
        .find_map(|face| {
            face.boundaries.iter().flatten().find_map(|edge_use| {
                (edge_use.index == edge_index).then(|| {
                    edge_use.trim_curve.clone().map(|mut trim_curve| {
                        if edge_use.orientation != orientation {
                            trim_curve.invert();
                        }
                        trim_curve
                    })
                })
            })?
        })
}

/// Native curve-parameter slack for trim preservation and cutting.
fn trim_parameter_slack((first, last): (f64, f64)) -> Option<f64> {
    let span = last - first;
    if !first.is_finite() || !last.is_finite() || !span.is_finite() || span <= 0.0 {
        return None;
    }
    let policy = DEFAULT_NUMERICAL_TOLERANCES;
    let slack = (policy.trim_parameter_roundoff_ulps * f64::EPSILON).mul_add(
        first.abs().max(last.abs()),
        span * policy.trim_parameter_relative,
    );
    slack.is_finite().then_some(slack)
}

fn oriented_trim_segment<C, T>(
    edge_use: &CompressedEdgeUse<T>,
    segment_orientation: bool,
    segment_edge: &CompressedEdge<C>,
    vertices: &[Point3],
    tol: f64,
) -> Option<T>
where
    C: ParametricCurve3D<Point = Point3>,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Cut
        + Clone
        + Invertible,
{
    let mut trim_curve = edge_use.trim_curve.clone()?;
    if edge_use.orientation != segment_orientation {
        trim_curve.invert();
    }
    let segment_front = vertices[segment_edge.vertices.0];
    let segment_back = vertices[segment_edge.vertices.1];
    let t_front = trim_curve.search_nearest_parameter(segment_front, None, 100)?;
    let t_back = trim_curve.search_nearest_parameter(segment_back, Some(t_front), 100)?;
    let distance_ok = |lhs: Point3, rhs: Point3| lhs.distance2(rhs) <= tol * tol;
    if !distance_ok(trim_curve.evaluate(t_front), segment_front)
        || !distance_ok(trim_curve.evaluate(t_back), segment_back)
    {
        return None;
    }
    let (trim_t0, trim_t1) = trim_curve.range_tuple();
    let trim_len = trim_t1 - trim_t0;
    let param_tol = trim_parameter_slack((trim_t0, trim_t1))?;
    let map_alpha = |t| {
        let alpha = (t - trim_t0) / trim_len;
        if segment_orientation {
            alpha
        } else {
            1.0 - alpha
        }
    };
    let mut endpoint_fractions = [map_alpha(t_front), map_alpha(t_back)];
    endpoint_fractions.sort_by(f64::total_cmp);
    let [alpha0, alpha1] = endpoint_fractions;
    let relative_slack = param_tol / trim_len;
    if !alpha0.is_finite()
        || !alpha1.is_finite()
        || alpha0 < -relative_slack
        || alpha1 > 1.0 + relative_slack
    {
        return None;
    }
    if alpha0 <= relative_slack && 1.0 - alpha1 <= relative_slack {
        return Some(trim_curve);
    }
    let trim_start = f64::mul_add(trim_len, alpha0, trim_t0);
    let trim_end = f64::mul_add(trim_len, alpha1, trim_t0);
    if !trim_start.is_finite() || !trim_end.is_finite() || trim_end <= trim_start + param_tol {
        return None;
    }
    let cut_if_interior = |curve: &mut T, t: f64| {
        let (range_start, range_end) = curve.range_tuple();
        let param_tol = trim_parameter_slack((range_start, range_end))?;
        if !t.is_finite() || t < range_start - param_tol || t > range_end + param_tol {
            return None;
        }
        let t = t.clamp(range_start, range_end);
        if t <= range_start + param_tol || range_end <= t + param_tol {
            None
        } else {
            Some(curve.cut(t))
        }
    };
    if trim_start <= trim_t0 + param_tol {
        if trim_end < trim_t1 - param_tol {
            let _tail = cut_if_interior(&mut trim_curve, trim_end)?;
        }
        Some(trim_curve)
    } else {
        let mut middle = cut_if_interior(&mut trim_curve, trim_start)?;
        let (middle_t0, middle_t1) = middle.range_tuple();
        let middle_tol = trim_parameter_slack((middle_t0, middle_t1))?;
        if trim_end <= middle_t0 + middle_tol {
            return None;
        }
        if trim_end < middle_t1 - middle_tol {
            let _tail = cut_if_interior(&mut middle, trim_end)?;
        }
        Some(middle)
    }
}

fn derive_preserved_trim_segment<C, S, T>(
    original: &CompressedTrimmedShell<Point3, C, S, T>,
    surface: &S,
    orientation: bool,
    segment_edge: &CompressedEdge<C>,
    vertices: &[Point3],
    tol: f64,
) -> Option<T>
where
    C: ParametricCurve3D<Point = Point3>,
    S: ParametricSurface3D + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Cut
        + Clone
        + Invertible,
{
    original
        .faces
        .iter()
        .filter(|face| same_surface(&face.surface, surface))
        .flat_map(|face| face.boundaries.iter().flatten())
        .find_map(|edge_use| {
            oriented_trim_segment(edge_use, orientation, segment_edge, vertices, tol)
        })
}

#[derive(Clone, Copy, Debug, Default)]
struct TrimReattachStats {
    preserved: usize,
    derived: usize,
    regenerated: usize,
    missing: usize,
    missing_logged: usize,
}

struct TrimReattachContext<'a, C, S, T, F> {
    original: &'a CompressedTrimmedShell<Point3, C, S, T>,
    vertices: &'a [Point3],
    edges: &'a [CompressedEdge<C>],
    tol: f64,
    debug_missing: bool,
    regenerate_trim: F,
    stats: TrimReattachStats,
}

impl<C, S, T, F> TrimReattachContext<'_, C, S, T, F>
where
    C: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Clone,
    S: ParametricSurface3D + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Cut
        + Clone
        + Invertible,
    F: FnMut(&CompressedEdge<C>, &S) -> Option<T>,
{
    fn edge_use(&mut self, surface: &S, index: usize, orientation: bool) -> CompressedEdgeUse<T> {
        let preserved = preserved_trim_for_same_edge(self.original, surface, index, orientation);
        let derived = preserved.clone().or_else(|| {
            derive_preserved_trim_segment(
                self.original,
                surface,
                orientation,
                &self.edges[index],
                self.vertices,
                self.tol,
            )
        });
        let regenerated = (self.regenerate_trim)(&self.edges[index], surface);
        let trim_curve = if preserved.is_some() {
            self.stats.preserved += 1;
            preserved
        } else if derived.is_some() {
            self.stats.derived += 1;
            derived
        } else if regenerated.is_some() {
            self.stats.regenerated += 1;
            regenerated
        } else {
            self.stats.missing += 1;
            if self.debug_missing && self.stats.missing_logged < 32 {
                let edge = &self.edges[index];
                tracing::debug!(
                    "debug reattach missing surface_face edge={} orientation={} front={:?} back={:?}",
                    index,
                    orientation,
                    self.vertices[edge.vertices.0],
                    self.vertices[edge.vertices.1],
                );
                self.stats.missing_logged += 1;
            }
            None
        };
        CompressedEdgeUse {
            index,
            orientation,
            trim_curve,
        }
    }
}

fn reattach_preserved_face_trims_with<C, S, T, F>(
    original: &CompressedTrimmedShell<Point3, C, S, T>,
    healed: CompressedShell<Point3, C, S>,
    tol: f64,
    regenerate_trim: F,
) -> CompressedTrimmedShell<Point3, C, S, T>
where
    C: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Clone,
    S: ParametricSurface3D + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Cut
        + Clone
        + Invertible,
    F: FnMut(&CompressedEdge<C>, &S) -> Option<T>,
{
    let debug_trace = env::var("MT_BOOL_TRACE").is_ok();
    let CompressedShell {
        vertices,
        edges,
        faces: healed_faces,
        vertex_stable_ids,
        edge_stable_ids,
        face_stable_ids,
    } = healed;
    let (faces, stats) = {
        let mut context = TrimReattachContext {
            original,
            vertices: &vertices,
            edges: &edges,
            tol,
            debug_missing: env::var("MT_BOOL_DEBUG_REATTACH").is_ok(),
            regenerate_trim,
            stats: TrimReattachStats::default(),
        };
        let faces = healed_faces
            .into_iter()
            .map(|face| {
                let surface = face.surface.clone();
                let boundaries = face
                    .boundaries
                    .into_iter()
                    .map(|wire| {
                        wire.into_iter()
                            .map(|CompressedEdgeIndex { index, orientation }| {
                                context.edge_use(&surface, index, orientation)
                            })
                            .collect()
                    })
                    .collect();
                CompressedTrimmedFace {
                    boundaries,
                    orientation: face.orientation,
                    surface: face.surface,
                }
            })
            .collect();
        (faces, context.stats)
    };
    if debug_trace {
        tracing::debug!(
            "trace bool reattach_trims preserved={} derived={} regenerated={} missing={}",
            stats.preserved,
            stats.derived,
            stats.regenerated,
            stats.missing,
        );
    }
    CompressedTrimmedShell {
        vertices,
        edges,
        faces,
        vertex_stable_ids,
        edge_stable_ids,
        face_stable_ids,
    }
}

fn reattach_preserved_face_trims<C, S, T>(
    original: &CompressedTrimmedShell<Point3, C, S, T>,
    healed: CompressedShell<Point3, C, S>,
    tol: f64,
) -> CompressedTrimmedShell<Point3, C, S, T>
where
    C: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + ParameterDivision1D<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + ParameterBoundary2D<S>
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + ExactParameterBoundary2D<S, BoundaryCurve = T>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + BoundaryCurveFromSamples<S>
        + Cut
        + Clone
        + Invertible,
{
    fn sampled_trim_segment<C, S, T>(edge: &CompressedEdge<C>, surface: &S, tol: f64) -> Option<T>
    where
        C: ParametricCurve3D<Point = Point3>
            + BoundedCurve<Point = Point3>
            + ParameterDivision1D<Point = Point3>,
        S: ParametricSurface3D
            + SearchParameter<SurfaceParameter, Point = Point3>
            + SearchNearestParameter<SurfaceParameter, Point = Point3>,
        T: BoundaryCurveFromSamples<S>, {
        let project = |point: Point3, hint: Option<(f64, f64)>| {
            surface
                .search_parameter(point, hint, 100)
                .or_else(|| surface.search_parameter(point, None, 100))
                .or_else(|| surface.search_nearest_parameter(point, hint, 100))
                .or_else(|| surface.search_nearest_parameter(point, None, 100))
                .map(Point2::from)
                .and_then(|uv| normalize_surface_parameter(surface, uv, hint.map(Point2::from)))
        };
        let points = edge
            .curve
            .parameter_division(edge.curve.range_tuple(), tol)
            .1;
        points
            .iter()
            .copied()
            .scan(None, |hint, point| {
                let uv = project(point, *hint);
                *hint = uv.map(|uv| (uv.x, uv.y));
                Some(uv)
            })
            .collect::<Option<Vec<_>>>()
            .or_else(|| {
                points
                    .into_iter()
                    .map(|point| project(point, None))
                    .collect()
            })
            .and_then(|points| T::boundary_curve_from_samples(surface, points))
    }

    let debug_reattach = env::var("MT_BOOL_DEBUG_REATTACH").is_ok();
    reattach_preserved_face_trims_with(original, healed, tol, |edge, surface| {
        edge.curve
            .exact_parameter_boundary_2d(surface)
            .or_else(|| regenerate_linear_trim_segment(edge, surface, debug_reattach))
            .or_else(|| {
                edge.curve
                    .parameter_boundary_2d(surface, tol)
                    .and_then(|points| T::boundary_curve_from_samples(surface, points))
            })
            .or_else(|| sampled_trim_segment(edge, surface, tol))
    })
}

fn regenerate_linear_trim_segment<C, S, T>(
    edge: &CompressedEdge<C>,
    surface: &S,
    debug_reattach: bool,
) -> Option<T>
where
    C: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + ExactParameterBoundary2D<S, BoundaryCurve = T>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
    T: BoundedCurve + Cut + Clone + Invertible,
{
    let point_to_uv = |point, hint: Option<(f64, f64)>| {
        surface
            .search_parameter(point, hint, 100)
            .or_else(|| surface.search_parameter(point, None, 100))
            .or_else(|| surface.search_nearest_parameter(point, hint, 100))
            .or_else(|| surface.search_nearest_parameter(point, None, 100))
            .map(Point2::from)
            .and_then(|uv| normalize_surface_parameter(surface, uv, hint.map(Point2::from)))
    };
    let Some(uv0) = point_to_uv(edge.curve.front(), None) else {
        if debug_reattach {
            tracing::debug!(
                "debug reattach linear no_uv front={:?} back={:?}",
                edge.curve.front(),
                edge.curve.back(),
            );
        }
        return None;
    };
    let Some(uv1) = point_to_uv(edge.curve.back(), Some((uv0.x, uv0.y))) else {
        if debug_reattach {
            tracing::debug!(
                "debug reattach linear no_uv back front={:?} back={:?} uv0={:?}",
                edge.curve.front(),
                edge.curve.back(),
                uv0,
            );
        }
        return None;
    };
    let linear_trim = ParameterCurve::new(Line(uv0, uv1), surface.clone());
    let (t0, t1) = edge.curve.range_tuple();
    let quarters_ok = [0.25, 0.5, 0.75].into_iter().all(|alpha| {
        let uv = linear_trim.evaluate(alpha);
        surface
            .evaluate(uv.x, uv.y)
            .near(&edge.curve.evaluate(f64::mul_add(t1 - t0, alpha, t0)))
    });
    if !quarters_ok {
        if debug_reattach {
            tracing::debug!(
                "debug reattach linear mismatch front={:?} back={:?} uv0={:?} uv1={:?}",
                edge.curve.front(),
                edge.curve.back(),
                uv0,
                uv1,
            );
        }
        return None;
    }
    let Some(curve) = C::try_from(linear_trim).ok() else {
        if debug_reattach {
            tracing::debug!(
                "debug reattach linear try_from failed front={:?} back={:?} uv0={:?} uv1={:?}",
                edge.curve.front(),
                edge.curve.back(),
                uv0,
                uv1,
            );
        }
        return None;
    };
    let exact = curve.exact_parameter_boundary_2d(surface);
    if debug_reattach && exact.is_none() {
        tracing::debug!(
            "debug reattach linear exact_none front={:?} back={:?} uv0={:?} uv1={:?}",
            edge.curve.front(),
            edge.curve.back(),
            uv0,
            uv1,
        );
    }
    exact
}

/// Splits closed edges and faces.
///
/// # Details
/// The topology of the shapes handled by monstertruck has the following rules
/// - The endpoints of the edges must be different.
/// - The boundaries of the faces must be a simple wire.
///
/// Shapes created in other CAD systems do not necessarily follow these rules.
/// When such shapes are handled by monstertruck, this method is applied at the
/// stage of `CompressedShell` and `CompressedSolid`, which are intermediate
/// forms.
///
/// Parameter inversion falls back through [`SearchParameter`] and then
/// [`SearchNearestParameter`], with and without a hint. Imported CAD routinely
/// carries points a hair off their surface, and an exact-only inversion
/// silently declines to split those faces -- the caller gets an unhealed shell
/// with no error, and it breaks somewhere else entirely.
///
/// # Remarks
/// Boundary simplification is still only implemented for cylinders.
/// It has not yet been implemented for cases involving singularities, such as spherical surfaces.
pub trait SplitClosedEdgesAndFaces {
    /// Splits closed edges and faces
    fn split_closed_edges_and_faces(&mut self, tol: f64);
}

impl<C, S> SplitClosedEdgesAndFaces for CompressedShell<Point3, C, S>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SnapCurveEndpoints
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
{
    fn split_closed_edges_and_faces(&mut self, tol: f64) {
        let debug_trace = env::var("MT_BOOL_TRACE").is_ok();
        let enable_pass_through = env::var("MT_BOOL_DISABLE_PASS_THROUGH_SPLIT").is_err();
        let force_single_face_pass_through =
            env::var("MT_BOOL_FORCE_SINGLE_FACE_PASS_THROUGH").is_ok();
        let skip_single_face_pass_through =
            self.faces.len() <= 1 && !force_single_face_pass_through;
        let started = Instant::now();
        if debug_trace {
            tracing::debug!(
                "trace bool robust_split start vertices={} edges={} faces={}",
                self.vertices.len(),
                self.edges.len(),
                self.faces.len(),
            );
        }
        split_closed_edges(self);
        if debug_trace {
            tracing::debug!(
                "trace bool robust_split after_edges elapsed_ms={:.3}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
        if enable_pass_through && !skip_single_face_pass_through {
            split_pass_through_edges(self, tol);
        }
        if debug_trace {
            tracing::debug!(
                "trace bool robust_split after_pass_through elapsed_ms={:.3} skipped={}",
                started.elapsed().as_secs_f64() * 1000.0,
                skip_single_face_pass_through || !enable_pass_through,
            );
        }
        let faces_changed = split_closed_faces(self, tol, search_surface_parameter::<S>);
        if debug_trace {
            tracing::debug!(
                "trace bool robust_split after_faces elapsed_ms={:.3} changed={faces_changed}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
        // The geometric split passes can leave residual topology that is
        // individually closed but still invalid for `Face::new`: first split
        // boundary walks that revisit a vertex, then separate simple boundary
        // wires that still share vertices with each other.
        split_non_simple_compressed_wires(self);
        split_pinched_compressed_faces(self);
    }
}

impl<C, S> SplitClosedEdgesAndFaces for CompressedSolid<Point3, C, S>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SnapCurveEndpoints
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
{
    fn split_closed_edges_and_faces(&mut self, tol: f64) {
        let fs = SplitClosedEdgesAndFaces::split_closed_edges_and_faces;
        self.boundaries.iter_mut().for_each(|shell| fs(shell, tol));
    }
}

fn dedup_pass_through_trimmed<C, S, T>(
    shell: &mut CompressedTrimmedShell<Point3, C, S, T>,
    tol: f64,
) where
    C: ParametricCurve3D<Point = Point3> + BoundedCurve<Point = Point3> + Clone,
    S: Clone,
    T: Clone,
{
    let mut candidate = shell.clone();
    let mut use_orientations: Vec<Vec<(usize, bool)>> = vec![Vec::new(); candidate.edges.len()];
    for (face_index, face) in candidate.faces.iter().enumerate() {
        for edge_use in face.boundaries.iter().flatten() {
            if let Some(uses) = use_orientations.get_mut(edge_use.index) {
                uses.push((face_index, edge_use.orientation));
            }
        }
    }
    let remap = dedup_coincident_pass_through_edges(&candidate.edges, &use_orientations, tol);
    if remap.is_empty() {
        return;
    }
    for face in &mut candidate.faces {
        for wire in &mut face.boundaries {
            remap_trimmed_edge_uses_for_dedup(wire, &remap);
        }
    }
    if candidate.compact_unused_topology().is_ok() {
        *shell = candidate;
    }
}

impl<C, S, T> SplitClosedEdgesAndFaces for CompressedTrimmedShell<Point3, C, S, T>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SnapCurveEndpoints
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + ExactParameterBoundary2D<S, BoundaryCurve = T>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + BoundaryCurveFromSamples<S>
        + Cut
        + Clone
        + Invertible
        + PartialEq,
{
    fn split_closed_edges_and_faces(&mut self, tol: f64) {
        let debug_trace = env::var("MT_BOOL_TRACE").is_ok();
        let debug_heal_split = env::var("MT_BOOL_DEBUG_HEAL_SPLIT").is_ok();
        let enable_pass_through = env::var("MT_BOOL_DISABLE_PASS_THROUGH_SPLIT").is_err();
        let force_single_face_pass_through =
            env::var("MT_BOOL_FORCE_SINGLE_FACE_PASS_THROUGH").is_ok();
        let skip_single_face_pass_through =
            self.faces.len() <= 1 && !force_single_face_pass_through;
        let started = Instant::now();
        split_closed_edges_trimmed(self);
        if debug_trace {
            tracing::debug!(
                "trace bool robust_split_trimmed after_edges elapsed_ms={:.3}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
        if enable_pass_through && !skip_single_face_pass_through {
            split_pass_through_edges_trimmed(self, tol);
            if env::var("MT_BOOL_DISABLE_PASS_THROUGH_DEDUP").is_err() {
                dedup_pass_through_trimmed(self, tol);
            }
        }
        if debug_trace {
            tracing::debug!(
                "trace bool robust_split_trimmed after_pass_through elapsed_ms={:.3} skipped={}",
                started.elapsed().as_secs_f64() * 1000.0,
                skip_single_face_pass_through || !enable_pass_through,
            );
        }
        let mut plain = self.cloned_without_trims();
        let first_faces_changed =
            split_closed_faces(&mut plain, tol, search_surface_parameter::<S>);
        if debug_trace || debug_heal_split {
            tracing::debug!(
                "trace bool robust_split_trimmed after_faces elapsed_ms={:.3} changed={first_faces_changed}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
        if first_faces_changed {
            let original = self.clone();
            if enable_pass_through && !skip_single_face_pass_through {
                split_closed_edges(&mut plain);
                split_pass_through_edges(&mut plain, tol);
                let second_faces_changed =
                    split_closed_faces(&mut plain, tol, search_surface_parameter::<S>);
                if debug_trace || debug_heal_split {
                    tracing::debug!(
                        "trace bool robust_split_trimmed after_faces_propagate elapsed_ms={:.3} changed={second_faces_changed}",
                        started.elapsed().as_secs_f64() * 1000.0,
                    );
                }
            }
            *self = reattach_preserved_face_trims(&original, plain, tol);
        }
        // Resolve any residual periodic-surface seam face that `split_closed_faces`
        // could not divide into simple sub-faces (inward-normal / hole cylinders
        // whose param-space loops carry no positive outer, or seam-crossing halves
        // that wrap the u-period) into its two vertex-disjoint cap loops, so the
        // trimmed solid extracts instead of refusing `NotSimpleWire` at solidify.
        let seam_splits = split_seam_faces_trimmed(self);
        if debug_trace || debug_heal_split {
            tracing::debug!(
                "trace bool robust_split_trimmed after_seam elapsed_ms={:.3} seam_splits={seam_splits}",
                started.elapsed().as_secs_f64() * 1000.0,
            );
        }
        // The STEP/boolean split passes above may leave (or expose) a boundary walk
        // that revisits a vertex. The plain compressed path has always had a
        // general repair for this; apply the same topology operation here while
        // retaining each edge-use's exact face-local trim curve.
        split_non_simple_compressed_trimmed_wires(self);
        remove_geometric_trimmed_slit_boundaries(self, tol);
        split_singular_compressed_trimmed_vertices(self);
    }
}

impl<C, S, T> SplitClosedEdgesAndFaces for CompressedTrimmedSolid<Point3, C, S, T>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SnapCurveEndpoints
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + ExactParameterBoundary2D<S, BoundaryCurve = T>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + BoundaryCurveFromSamples<S>
        + Cut
        + Clone
        + Invertible
        + PartialEq,
{
    fn split_closed_edges_and_faces(&mut self, tol: f64) {
        let fs = SplitClosedEdgesAndFaces::split_closed_edges_and_faces;
        self.boundaries.iter_mut().for_each(|shell| fs(shell, tol));
    }
}

/// Convenience function: heal a compressed shell and extract it.
///
/// Applies [`SplitClosedEdgesAndFaces`] before calling
/// [`Shell::extract`](monstertruck_topology::Shell::extract), which avoids
/// `NotSimpleWire` errors from STEP files with repeated vertices.
///
/// # Errors
///
/// Returns a topology extraction error if the healed compressed shell still
/// cannot be represented as a valid shell.
pub fn extract_healed<C, S>(
    mut cshell: CompressedShell<Point3, C, S>,
    tol: f64,
) -> monstertruck_topology::Result<monstertruck_topology::Shell<Point3, C, S>>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SnapCurveEndpoints
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
{
    cshell.split_closed_edges_and_faces(tol);
    monstertruck_topology::Shell::extract(cshell)
}

/// Convenience function: heal a compressed trimmed shell and extract it while
/// preserving exact face-local trim curves when the edge curves can supply them.
///
/// # Errors
///
/// Returns a topology extraction error if neither the original nor healed
/// compressed trimmed shell can be represented as a valid trimmed shell.
pub fn extract_healed_trimmed<C, S, T>(
    mut cshell: CompressedTrimmedShell<Point3, C, S, T>,
    tol: f64,
) -> monstertruck_topology::Result<TrimmedShell<Point3, C, S, T>>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SnapCurveEndpoints
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + ExactParameterBoundary2D<S, BoundaryCurve = T>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + BoundaryCurveFromSamples<S>
        + Cut
        + Clone
        + Invertible
        + PartialEq,
{
    TrimmedShell::try_from(cshell.clone()).map_or_else(
        |_| {
            cshell.split_closed_edges_and_faces(tol);
            TrimmedShell::try_from(cshell)
        },
        Ok,
    )
}

fn validate_trimmed_solid_candidate<C: Clone, S: Clone, T: Clone>(
    csolid: CompressedTrimmedSolid<Point3, C, S, T>,
) -> monstertruck_topology::Result<TrimmedSolid<Point3, C, S, T>> {
    let solid = TrimmedSolid::try_from(csolid)?;
    let id_allocator = solid.id_allocator().clone();
    let attributes = solid.attributes().clone();
    let mut normalized = TrimmedSolid::new(
        solid
            .into_boundaries()
            .into_iter()
            .map(|shell| normalize_trimmed_shell_orientation(shell).0)
            .collect(),
    )?;
    *normalized.id_allocator_mut() = id_allocator;
    *normalized.attributes_mut() = attributes;
    Ok(normalized)
}

/// Convenience function: heal a compressed trimmed solid and extract it while
/// preserving exact face-local trim curves when the edge curves can supply them.
///
/// # Refuses a PARTIAL input instead of returning one (ledger class C11)
///
/// A `CompressedTrimmedSolid` can arrive short of faces: the STEP loader
/// converts a shell face by face, so a typed surface refusal -- spec 011 T1's
/// degenerate-torus refusal, for instance -- drops that face and the shell is
/// still returned as `Ok`. Healing cannot repair that; the shell it is handed
/// simply has a hole.
///
/// This function therefore ends in
/// [`TrimmedSolid::new`](monstertruck_topology::trimmed::TrimmedSolid::new)
/// and refuses such an input with the same typed error the plain path has
/// always used -- `NotClosedShell`, `NotConnected`, `NotManifold`,
/// `EmptyShell`. Measured over every in-repo fixture (15 files, 185 solids,
/// spec 011 C11 work): zero change, all 185 already satisfied the invariant.
/// Measured over `ROTOR-201NAL-Z7.STEP`: 3 of 33 solids move from `Ok`-and-
/// abort-downstream to a typed refusal here.
///
/// **What the error does NOT tell you** is WHY the shell is short -- that
/// knowledge belongs to the loader, which is a layer above this crate. A
/// caller who needs the reason should convert through the STEP loader's
/// `*_reported` conversions (spec 011 T7) and read the `ShellLoadReport`
/// alongside this refusal.
///
/// # Errors
///
/// Returns a topology extraction error if the input remains invalid after the
/// staged topology and geometry repairs, including incomplete or non-manifold shells.
pub fn extract_healed_trimmed_solid<C, S, T>(
    mut csolid: CompressedTrimmedSolid<Point3, C, S, T>,
    tol: f64,
) -> monstertruck_topology::Result<TrimmedSolid<Point3, C, S, T>>
where
    C: ParametricCurve3D
        + BoundedCurve
        + Cut
        + ParameterDivision1D<Point = Point3>
        + ParameterBoundary2D<S>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + SnapCurveEndpoints
        + TryFrom<ParameterCurve<Line<Point2>, S>>
        + ExactParameterBoundary2D<S, BoundaryCurve = T>
        + Clone,
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>
        + Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + BoundaryCurveFromSamples<S>
        + Cut
        + Clone
        + Invertible
        + PartialEq,
{
    // Admit the least invasive representation that satisfies the complete solid
    // invariant.  In particular, a repeated-vertex STEP wire often needs only
    // topological loop/fan separation; running the geometric closed-edge/face
    // splitter first can manufacture unnecessary partitions and new ambiguity.
    if let Ok(solid) = validate_trimmed_solid_candidate(csolid.clone()) {
        return Ok(solid);
    }

    let mut topology_repaired = csolid.clone();
    for shell in &mut topology_repaired.boundaries {
        split_non_simple_compressed_trimmed_wires(shell);
        split_singular_compressed_trimmed_vertices(shell);
    }
    if let Ok(solid) = validate_trimmed_solid_candidate(topology_repaired) {
        return Ok(solid);
    }

    // Only geometry that still cannot satisfy the solid invariant reaches the
    // heavier repair machinery.  Its result is validated independently below;
    // a failed repair therefore cannot leak a partial/non-manifold solid.
    csolid.split_closed_edges_and_faces(tol);
    validate_trimmed_solid_candidate(csolid)
}

/// Transactionally simplify a valid trimmed solid by removing same-domain face partitions.
///
/// `same_domain` is deliberately supplied by the geometry layer: topology does
/// not guess whether two differently parameterized surfaces are the same support.
/// For each proposed adjacent pair, every surviving edge trim is rebuilt exactly
/// on the chosen reference surface via [`ExactParameterBoundary2D`], and the
/// complete candidate shell must still be an extractable closed manifold before
/// the merge is committed. A too-permissive support predicate therefore produces
/// rejected proposals rather than a damaged solid.
///
/// This is intended to run *after* [`extract_healed_trimmed_solid`], when the
/// structural healer has already established the solid invariant.
///
/// # Errors
///
/// Returns a topology error if a same-domain merge operation fails or the
/// normalized compressed solid cannot be reconstructed as a valid trimmed solid.
pub fn normalize_same_domain_trimmed_solid<C, S, T, D>(
    solid: &TrimmedSolid<Point3, C, S, T>,
    same_domain: D,
) -> monstertruck_topology::Result<(TrimmedSolid<Point3, C, S, T>, SameDomainUnification)>
where
    C: ExactParameterBoundary2D<S, BoundaryCurve = T> + Clone,
    S: Clone,
    T: ParametricCurve3D<Point = Point3>
        + BoundedCurve<Point = Point3>
        + SearchNearestParameter<CurveParameter, Point = Point3>
        + Cut
        + Clone
        + Invertible,
    D: Fn(&S, &S) -> Option<SurfaceDomainRelation>,
{
    let mut compressed = CompressedTrimmedSolid::from(solid);
    let mut total = SameDomainUnification::default();
    let mut face_offset = 0;
    for shell in &mut compressed.boundaries {
        let input_faces = shell.faces.len();
        let report = unify_same_domain_compressed_trimmed_faces(
            shell,
            |left, right| same_domain(left, right),
            ExactParameterBoundary2D::exact_parameter_boundary_2d,
        )?;
        total.proposals += report.proposals;
        total.accepted += report.accepted;
        total.rejected_ambiguous_boundary += report.rejected_ambiguous_boundary;
        total.rejected_missing_trim += report.rejected_missing_trim;
        total.rejected_topology += report.rejected_topology;
        // Report original indices in flattened input boundary order.
        total.face_merges.extend(
            report
                .face_merges
                .into_iter()
                .map(|(keep, remove)| (keep + face_offset, remove + face_offset)),
        );
        face_offset += input_faces;
    }
    let normalized = TrimmedSolid::try_from(compressed)?;
    Ok((normalized, total))
}

/// Outcome of [`normalize_shell_orientation`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OrientationNormalization {
    /// Faces flipped to restore pairwise-opposite edge use.
    pub flipped_faces: usize,
    /// Orientation contradictions (non-orientable configurations); the
    /// affected faces are left as they were.
    pub conflicts: usize,
    /// Edge uses not shared by exactly two face boundaries; such edges carry
    /// no orientation constraint and are skipped.
    pub irregular_edges: usize,
}

/// Which faces must flip (relative to the shell's current state) so that
/// every edge shared by two faces is traversed in opposite directions.
fn shell_orientation_flips<P, C, S>(
    shell: &monstertruck_topology::Shell<P, C, S>,
) -> (Vec<bool>, OrientationNormalization) {
    let mut uses: HashMap<_, Vec<(usize, bool)>> = HashMap::default();
    shell.iter().enumerate().for_each(|(face_index, face)| {
        face.boundary_iters().into_iter().for_each(|boundary| {
            boundary.for_each(|edge| {
                uses.entry(edge.id())
                    .or_default()
                    .push((face_index, edge.orientation()));
            });
        });
    });

    let mut conflicts = 0usize;
    let mut irregular_edges = 0usize;
    let mut adjacency: Vec<Vec<(usize, bool)>> = vec![Vec::new(); shell.len()];
    for edge_uses in uses.values() {
        let [(face0, direction0), (face1, direction1)] = edge_uses[..] else {
            irregular_edges += 1;
            continue;
        };
        if face0 == face1 {
            // A closed face traverses its seam edge twice; a whole-face flip
            // cannot repair a same-direction seam.
            if direction0 == direction1 {
                conflicts += 1;
            }
            continue;
        }
        let same_direction = direction0 == direction1;
        adjacency[face0].push((face1, same_direction));
        adjacency[face1].push((face0, same_direction));
    }

    let mut flip = vec![false; shell.len()];
    let mut assigned = vec![false; shell.len()];
    let mut queue = std::collections::VecDeque::new();
    for seed in 0..shell.len() {
        if assigned[seed] {
            continue;
        }
        assigned[seed] = true;
        queue.push_back(seed);
        while let Some(face) = queue.pop_front() {
            for &(other, same_direction) in &adjacency[face] {
                // Opposite effective directions require
                // flip[other] = flip[face] XOR same_direction.
                let required = flip[face] ^ same_direction;
                if !assigned[other] {
                    assigned[other] = true;
                    flip[other] = required;
                    queue.push_back(other);
                } else if flip[other] != required {
                    conflicts += 1;
                }
            }
        }
    }

    let flipped_faces = flip.iter().filter(|flip| **flip).count();
    (
        flip,
        OrientationNormalization {
            flipped_faces,
            conflicts,
            irregular_edges,
        },
    )
}

/// Restores consistent face orientation on a shell whose faces disagree on
/// edge direction (shell condition `Regular`).
///
/// Flood-fills face flips so every shared edge is traversed in opposite
/// directions by its two faces.
///
/// Purely topological -- it never inspects geometry, and it does NOT decide
/// global outwardness (an all-flipped shell is equally consistent; boolean
/// entry points already detect inverted shells).
pub fn normalize_shell_orientation<P, C, S>(
    shell: &mut monstertruck_topology::Shell<P, C, S>,
) -> OrientationNormalization {
    let (flips, outcome) = shell_orientation_flips(shell);
    flips.into_iter().enumerate().for_each(|(index, flip)| {
        if flip {
            shell[index].invert();
        }
    });
    outcome
}

/// Trimmed variant of [`normalize_shell_orientation`]. Flipping is a face
/// orientation flag; the absolute-boundary trim layout is unaffected, so the
/// stored trims stay valid.
#[must_use = "use both the normalized trimmed shell and its orientation report"]
pub fn normalize_trimmed_shell_orientation<P: Clone, C: Clone, S: Clone, T: Clone>(
    shell: TrimmedShell<P, C, S, T>,
) -> (TrimmedShell<P, C, S, T>, OrientationNormalization) {
    let plain: monstertruck_topology::Shell<P, C, S> = shell
        .faces()
        .iter()
        .map(|face| face.face().clone())
        .collect();
    let (flips, outcome) = shell_orientation_flips(&plain);
    if outcome.flipped_faces == 0 {
        return (shell, outcome);
    }
    let rebuilt = shell
        .faces()
        .iter()
        .zip(flips)
        .map(|(trimmed_face, flip)| {
            if flip {
                let mut face = trimmed_face.face().clone();
                face.invert();
                monstertruck_topology::trimmed::TrimmedFace::new_unchecked(
                    face,
                    trimmed_face.trims().clone(),
                )
            } else {
                trimmed_face.clone()
            }
        })
        .collect();
    (rebuilt, outcome)
}

#[cfg(test)]
mod tests;
