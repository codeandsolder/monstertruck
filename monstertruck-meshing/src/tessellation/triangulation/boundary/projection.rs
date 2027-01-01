#![expect(
    clippy::similar_names,
    reason = "surface parameter algorithms intentionally use canonical paired parameter names"
)]

//! `PolyBoundaryPiece`: projecting a face's 3D wire into the surface's
//! parameter space, including the restart ladder and the verified-footpoint
//! solver rung.
//!
//! Split out of the module file so the source stays readable; the module path
//! is unchanged.

use super::super::charted::TrimChart;
use super::periodic::authored_periodic_pole;
use super::{
    AffinePoint, BoundarySamples, BoundedCurve, ExactParameterBoundary2D, ExactTrimBoundary2D,
    HashMap, MetricSpace, OrientedSamples, Origin, ParameterBoundary2D, ParametricCurve3D,
    ParametricSurface3D, Point2, Point3, PreMeshableSurface, ProjectionLocation, SP, SurfacePoint,
    Tolerance, algo, env, mesh, native_boundary_slack, periodic_min_difference,
    projection_debug_enabled, projection_debug_face, report_projection_failure,
    report_projection_outcome, resample_boundary, sampled_periodic_collapse,
    simplify_parameter_boundary,
};
use mesh::spade_round;
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use monstertruck_geometry::prelude::ParametricSurface;
use std::sync::OnceLock;

/// Trials for the verified nearest-parameter rung, matching the 100 the
/// robust path's `search_nearest_parameter_sp` uses by default.
const VERIFIED_FOOTPOINT_TRIALS: usize = 100;

/// `MT_MESH_VERIFIED_FOOTPOINT`: the spec 012 V1 treatment arm, **DEFAULT ON**.
/// See [`verified_footpoint`] for what it does and what it moves. Set the
/// variable to `0` for the pre-`882f9b6f` control arm -- both arms stay in one
/// binary (ledger M13). Read once, so a mid-run change is not observable.
fn verified_footpoint_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| !matches!(env::var("MT_MESH_VERIFIED_FOOTPOINT").as_deref(), Ok("0")))
}

/// The missing solver rung on the `Shell::triangulation` path, with a residual
/// check that ties acceptance to the caller's own tessellation tolerance.
///
/// WHY THIS EXISTS -- measured, spec 012 (`MT_DEBUG_BOUNDARY_PROJECTION=1`).
/// `search_parameter_sp` is CHECKED-ONLY: `search_parameter(hint)` then
/// `search_parameter(None)`. `search_parameter`'s Newton minimises the
/// TANGENTIAL residual, so it lands on the footpoint, and then accepts it only
/// if `surface.evaluate(u, v).near(&point)` -- an ABSOLUTE test at
/// `KERNEL_EPSILON = 1e-6`. Boundary polylines are sampled from the EDGE CURVE,
/// which in interchange data does not ride exactly on the face's surface.
///
/// Every boundary vertex that drops a face on the in-repo fixtures fails by
/// that margin and by nothing else. Censused at 1e-1/1e-2/1e-3, hinted
/// nearest-parameter from the previous vertex converges for ALL of them, with
/// residual `1.03e-6 .. 2.51e-6` -- between 1.03x and 2.51x the fixed 1e-6, and
/// three orders of magnitude INSIDE the finest chord ever requested (1e-3):
///
/// * coffy #219 faces 11/21/26/33 (`rational-bspline`, non-periodic, model
///   extent ~3.8e3): residual 1.03e-6 .. 2.51e-6.
/// * ap224 #1727 faces 28-39 and 44-47 (periodic-u revolutions, model extent
///   ~1.2): residual 2.38e-6 and 1.13e-6.
///
/// So the two "families" the drop census suggested are ONE cause. The
/// hint is load-bearing and the unhinted seed is not a substitute: seeded at
/// mid-domain the same solve returns residuals of 0.0625, 1.12 and 64.0, or
/// diverges. This rung is therefore hinted-only.
///
/// WHY IT CANNOT PRODUCE A SILENT PARTIAL. The result is accepted only when
/// `|surface(u, v) - point| <= tolerance`, the very chord the caller asked the
/// tessellator to honour. A boundary vertex admitted here is inside the
/// accuracy the output already advertises; anything worse is refused and the
/// face still drops, loudly, through `observe_face_drop`.
///
/// The free function is used deliberately: it needs only `ParametricSurface`,
/// so the rung is reachable under `PreMeshableSurface` with no bound change and
/// no API break. The `SearchNearestParameter` TRAIT bound -- not the algorithm
/// -- is what kept this path checked-only.
///
/// # `MT_MESH_VERIFIED_FOOTPOINT=0` -- the control arm (spec 019 R1c, task #80)
///
/// **DEFAULT ON.** Setting the variable to `0` selects the pre-`882f9b6f`
/// behaviour -- the rung returns `None` and the face drops as it used to -- so
/// both arms live in ONE binary (ledger M13). This fix shipped without an A/B
/// arm, and its absence is what kept the regression below unattributable for
/// three rounds of analysis.
///
/// **WHY THE ARM IS NOT COSMETIC: this rung changes BOOLEAN OUTPUT, not just
/// mesh output.** The boolean meshes shells internally at the operation's own
/// tolerance (`max(tol, 10*KERNEL_EPSILON)` in
/// `integrate::healing::{shell_signed_volume, solid_signed_volume}` and
/// `pipeline::orientation::resolve_material_side`), and carries a per-face
/// `PolygonMesh` into the SSI. A face that this rung rescues is a face those
/// consumers previously did not see, so the rung can move the assembled B-rep.
///
/// Measured on `SW-B3-SLIVER-ODD-ANGLE-Uab-T00-S1-D106-Ga`
/// (`sweep::runner::tests::smoke_sliver_union_near_contact_pass`), one binary,
/// oracle `1.8060271164836628`:
///
/// | arm | result B-rep | hole-free volume | vs oracle |
/// |---|---|---|---|
/// | `MT_MESH_VERIFIED_FOOTPOINT=0` | 24 faces, 88 edges | 1.8058267975602282 | -0.0111% |
/// | default (ON) | 27 faces, 94 edges | 1.7588726252461468 | **-2.611%** |
///
/// The rescued vertex is `(1, 0.995969663, 1)` at residual `3.927e-3` against
/// the operation's `tolerance = 0.01`: far outside the old fixed `1e-6`, well
/// inside what the caller asked for. The rung is doing exactly what it says.
///
/// **The defect it exposes is elsewhere, and reverting the rung is the wrong
/// fix.** `or()` arms the P-D106 certified sub-tolerance face repair ONLY on the
/// ERROR path of a completed first pass (`integrate::mod.rs`, "no currently-green
/// union can move"). With the rung off, the first pass refuses and the repair
/// runs; with it on the first pass CLOSES A MANIFOLD, so the repair never runs
/// and its un-repaired answer is returned. Counted under `MT_BOOL_TRACE`: the
/// control arm executes the pipeline twice (`divide_face` 46, `classify` 4,
/// `build_shells` 2), the default arm once (24, 2, 1). A failure-path-only
/// repair is silently bypassed the moment an unrelated improvement stops the
/// failure -- ledger class C18.
fn verified_footpoint<S: PreMeshableSurface>(
    surface: &S,
    point: Point3,
    hint: (f64, f64),
    tolerance: f64,
) -> Option<(f64, f64)> {
    if !verified_footpoint_enabled() {
        return None;
    }
    let (u, v) =
        algo::surface::search_nearest_parameter(surface, point, hint, VERIFIED_FOOTPOINT_TRIALS)?;
    if !u.is_finite() || !v.is_finite() {
        return None;
    }
    (surface.evaluate(u, v).distance(point) <= tolerance).then_some((u, v))
}

fn orient_boundary_to_edge<C, S>(
    surface: &S,
    boundary: &mut [Point2],
    edge_curve: &C,
    orientation: bool,
) where
    C: BoundedCurve<Point = Point3> + ParametricCurve3D,
    S: ParametricSurface3D,
{
    let (edge_front, edge_back) = if orientation {
        (edge_curve.front(), edge_curve.back())
    } else {
        (edge_curve.back(), edge_curve.front())
    };
    if edge_front.near(&edge_back) {
        return;
    }
    if let (Some(front_uv), Some(back_uv)) = (boundary.first(), boundary.last()) {
        let front_point = surface.evaluate(front_uv.x, front_uv.y);
        let back_point = surface.evaluate(back_uv.x, back_uv.y);
        let direct = front_point.distance2(edge_front) + back_point.distance2(edge_back);
        let reversed = front_point.distance2(edge_back) + back_point.distance2(edge_front);
        if reversed < direct {
            boundary.reverse();
        }
    }
}

#[derive(Debug, Default, Clone)]
pub(in crate::tessellation::triangulation) struct PolyBoundaryPiece(
    pub(in crate::tessellation::triangulation) Vec<SurfacePoint>,
);

impl PolyBoundaryPiece {
    fn rounded_uv_key(point: SurfacePoint) -> (u64, u64) {
        (
            spade_round(point.x).to_bits(),
            spade_round(point.y).to_bits(),
        )
    }

    pub(in crate::tessellation::triangulation) fn is_cdt_compatible(&self) -> bool {
        let len = self.0.len();
        let mut seen = HashMap::<(u64, u64), usize>::default();
        self.0.iter().copied().enumerate().all(|(index, point)| {
            let key = Self::rounded_uv_key(point);
            seen.insert(key, index)
                .is_none_or(|previous| index == previous + 1 || (previous == 0 && index + 1 == len))
        })
    }

    fn clamp_near_range(value: f64, range: (f64, f64)) -> f64 {
        let Some(slack) = native_boundary_slack(
            range,
            DEFAULT_NUMERICAL_TOLERANCES.native_parameter_relative,
        ) else {
            return value;
        };
        let (min, max) = range;
        if value < min && min - value <= slack {
            min
        } else if value > max && value - max <= slack {
            max
        } else {
            value
        }
    }

    /// A pole is a cut in the boundary chart, not an ordinary edge join.
    /// Starting at it preserves the winding of the noncollapsed edges:
    /// normalizing a full-turn seam at an intermediate pole would otherwise
    /// identify its two parameter representatives and erase the face.
    fn periodic_pole_at<S: PreMeshableSurface>(surface: &S, point: Point3, tolerance: f64) -> bool {
        if surface.period_u().is_none() && surface.period_v().is_none() {
            return false;
        }
        let (u, v) = surface.try_range_tuple();
        let (Some((u0, u1)), Some((v0, v1))) = (u, v) else {
            return false;
        };
        let tolerance = tolerance.min(monstertruck_geometry::prelude::KERNEL_EPSILON);
        Self::recover_periodic_pole(
            surface,
            point,
            (f64::midpoint(u0, u1), f64::midpoint(v0, v1)),
            tolerance,
        )
        .is_some()
    }

    fn projected_periodic_pole<S: PreMeshableSurface>(
        surface: &S,
        point: SurfacePoint,
        tolerance: f64,
    ) -> bool {
        let tolerance = tolerance.min(monstertruck_geometry::prelude::KERNEL_EPSILON);
        [surface.period_u(), surface.period_v()]
            .into_iter()
            .enumerate()
            .any(|(axis, period)| {
                period.is_some_and(|period| {
                    authored_periodic_pole(surface, point, axis, period, tolerance)
                })
            })
    }

    fn trim_starts_at_periodic_pole<S: PreMeshableSurface, T: ExactTrimBoundary2D>(
        chart: &TrimChart<'_, S>,
        sp: &impl SP<S>,
        trim: Option<&T>,
        point: Point3,
        tolerance: f64,
    ) -> bool {
        if chart.period_u().is_none() && chart.period_v().is_none() {
            return false;
        }
        if Self::periodic_pole_at(chart, point, tolerance) {
            return true;
        }
        trim.and_then(|trim| {
            trim.project_boundary_point(point, None, tolerance)
                .map(|(_, uv)| uv)
        })
        .or_else(|| sp(chart.original(), point, None).map(|(u, v)| Point2::new(u, v)))
        .is_some_and(|uv| {
            Self::projected_periodic_pole(chart, SurfacePoint::from((uv, point)), tolerance)
        })
    }

    fn from_surface_points(mut vec: Vec<SurfacePoint>) -> Option<Self> {
        vec = vec
            .into_iter()
            .fold(Vec::<SurfacePoint>::new(), |mut acc, point| {
                if acc.last().is_none_or(|last| !last.uv.near(&point.uv)) {
                    acc.push(point);
                }
                acc
            });
        if vec.is_empty() {
            None
        } else {
            if vec
                .first()
                .is_some_and(|first| vec.last().is_some_and(|last| !first.uv.near(&last.uv)))
            {
                vec.push(vec[0]);
            }
            Some(Self(vec))
        }
    }

    /// The endpoints of a closed native wire represent one vertex even
    /// when their incident curve fits differ by a small spatial residual.
    /// Keep the first representative, including its lifted periodic copy,
    /// instead of appending a second corner after the last edge endpoint.
    /// A pole is different: its two UV representatives delimit a chart cut.
    fn from_aligned_surface_points<S: PreMeshableSurface>(
        surface: &S,
        mut points: Vec<SurfacePoint>,
        tolerance: f64,
    ) -> Option<Self> {
        if (surface.period_u().is_some() || surface.period_v().is_some())
            && let Some(first) = points.first().copied()
            && let Some(last) = points.last_mut()
            && first.point.distance(last.point)
                <= tolerance.min(monstertruck_geometry::prelude::KERNEL_EPSILON)
            && !Self::projected_periodic_pole(surface, first, tolerance)
            && !Self::projected_periodic_pole(surface, *last, tolerance)
        {
            *last = first;
        }
        Self::from_surface_points(points)
    }

    fn from_parameter_boundary<S: PreMeshableSurface>(
        surface: &S,
        boundary: Vec<Point2>,
    ) -> Option<Self> {
        let mut previous = None;
        let vec = boundary
            .into_iter()
            .map(|uv| {
                let (u, v) = Self::normalize_uv(surface, (uv.x, uv.y), previous)?;
                previous = Some((u, v));
                Some(SurfacePoint::from((
                    Point2::new(u, v),
                    surface.evaluate(u, v),
                )))
            })
            .collect::<Option<Vec<_>>>()?;
        Self::from_surface_points(vec)
    }

    pub(in crate::tessellation::triangulation) fn try_new_from_trimmed<'a, S, T, C>(
        surface: &S,
        wire: impl Iterator<Item = (bool, Option<&'a T>, &'a C)>,
        tolerance: f64,
    ) -> Option<Self>
    where
        S: PreMeshableSurface,
        T: ExactTrimBoundary2D + 'a,
        C: ParametricCurve3D
            + BoundedCurve<Point = Point3>
            + ParameterBoundary2D<S>
            + ExactParameterBoundary2D<S>
            + 'a,
        <C as ExactParameterBoundary2D<S>>::BoundaryCurve: ExactTrimBoundary2D,
    {
        wire.map(|(orientation, trim_curve, edge_curve)| {
            let boundary = if let Some(trim_curve) = trim_curve {
                let mut boundary = trim_curve.exact_trim_boundary_2d(tolerance);
                orient_boundary_to_edge(surface, &mut boundary, edge_curve, orientation);
                boundary
            } else {
                let mut boundary = edge_curve
                    .exact_parameter_boundary_2d(surface)
                    .map(|trim_curve| trim_curve.exact_trim_boundary_2d(tolerance))
                    .or_else(|| edge_curve.parameter_boundary_2d(surface, tolerance))?;
                if !orientation {
                    boundary.reverse();
                }
                boundary
            };
            let boundary = simplify_parameter_boundary(surface, boundary, tolerance);
            Some(boundary)
        })
        .collect::<Option<Vec<Vec<Point2>>>>()
        .and_then(|mut boundaries| {
            let chart = TrimChart::new(surface);
            if let Some(start) = boundaries.iter().position(|boundary| {
                boundary.first().is_some_and(|uv| {
                    Self::projected_periodic_pole(
                        &chart,
                        SurfacePoint::from((*uv, chart.evaluate(uv.x, uv.y))),
                        tolerance,
                    )
                })
            }) {
                boundaries.rotate_left(start);
            }
            let concatenated =
                boundaries
                    .into_iter()
                    .fold(Vec::<Point2>::new(), |mut acc, mut boundary| {
                        if !acc.is_empty() && !boundary.is_empty() {
                            let uv = boundary[0];
                            if !Self::projected_periodic_pole(
                                &chart,
                                SurfacePoint::from((uv, chart.evaluate(uv.x, uv.y))),
                                tolerance,
                            ) {
                                boundary.remove(0);
                            }
                        }
                        acc.extend(boundary);
                        acc
                    });
            if chart.is_wrapped() {
                let mut previous = None;
                let points = concatenated
                    .into_iter()
                    .map(|uv| {
                        let (u, v) = Self::native_trim_uv(&chart, (uv.x, uv.y), previous)?;
                        previous = Some((u, v));
                        Some(SurfacePoint::from((
                            Point2::new(u, v),
                            chart.evaluate(u, v),
                        )))
                    })
                    .collect::<Option<Vec<_>>>()?;
                Self::from_surface_points(points)
            } else {
                Self::from_parameter_boundary(surface, concatenated)
            }
        })
    }

    // Unlike analytic periodic carriers, a closed clamped spline can
    // represent the same point by extrapolating its endpoint polynomial.
    // That is not a valid inverse on the intrinsic parameter rectangle.
    fn intrinsic_nonperiodic_ranges<S: PreMeshableSurface>(surface: &S) -> [Option<(f64, f64)>; 2] {
        let (u, v) = surface.try_range_tuple();
        let (real_u, real_v) = surface.parameter_bounds_are_intrinsic();
        [
            u.filter(|_| real_u && surface.period_u().is_none()),
            v.filter(|_| real_v && surface.period_v().is_none()),
        ]
    }

    fn normalize_trim_uv<S: PreMeshableSurface>(
        surface: &S,
        uv: (f64, f64),
        previous: Option<(f64, f64)>,
    ) -> Option<(f64, f64)> {
        let uv = Self::normalize_uv(surface, uv, previous)?;
        Self::intrinsic_nonperiodic_ranges(surface)
            .into_iter()
            .zip(<[f64; 2]>::from(uv))
            .all(|(range, value)| range.is_none_or(|(a, b)| (a..=b).contains(&value)))
            .then_some(uv)
    }

    // Accept a native inverse only on the represented domain, then move
    // to its equivalent unwrapped chart coordinate. Extrapolated spline
    // polynomial roots are not interchangeable with wrapped chart roots.
    fn native_trim_uv<S: PreMeshableSurface>(
        chart: &TrimChart<'_, S>,
        uv: (f64, f64),
        previous: Option<(f64, f64)>,
    ) -> Option<(f64, f64)> {
        let native = Self::normalize_trim_uv(
            chart.original(),
            uv,
            previous.map(|p| chart.canonical_uv(p)),
        )?;
        Self::normalize_uv(chart, native, previous)
    }

    // A native edge can lie just outside a finite carrier, even when its
    // unconstrained inverse has a tiny residual. Project onto the represented
    // parameter rectangle and let the spatial chord check decide acceptance.
    // Periodic chart axes and unbounded placeholder axes are never clipped.
    fn clamp_open_trim_uv<S: PreMeshableSurface>(
        chart: &TrimChart<'_, S>,
        uv: (f64, f64),
    ) -> Option<(f64, f64)> {
        let mut coordinates: [f64; 2] = uv.into();
        for (coordinate, range) in coordinates
            .iter_mut()
            .zip(Self::intrinsic_nonperiodic_ranges(chart))
        {
            if !coordinate.is_finite() {
                return None;
            }
            if let Some((min, max)) = range {
                if !min.is_finite() || !max.is_finite() || min > max {
                    return None;
                }
                *coordinate = coordinate.clamp(min, max);
            }
        }
        Some(coordinates.into())
    }

    fn bounded_native_trim_uv<S: PreMeshableSurface>(
        chart: &TrimChart<'_, S>,
        uv: (f64, f64),
        previous: Option<(f64, f64)>,
    ) -> Option<(f64, f64)> {
        Self::native_trim_uv(chart, Self::clamp_open_trim_uv(chart, uv)?, previous)
    }

    pub(super) fn search_trim_sample<S: PreMeshableSurface>(
        chart: &TrimChart<'_, S>,
        sp: &impl SP<S>,
        point: Point3,
        previous: Option<(f64, f64)>,
        tolerance: f64,
    ) -> Option<(f64, f64)> {
        let surface = chart.original();
        let verify_native = |uv| {
            let (u, v) = Self::bounded_native_trim_uv(chart, uv, previous)?;
            (chart.evaluate(u, v).distance(point) <= tolerance).then_some((u, v))
        };
        let verify_wrapped = |uv| {
            let (u, v) =
                Self::normalize_trim_uv(chart, Self::clamp_open_trim_uv(chart, uv)?, previous)?;
            (chart.evaluate(u, v).distance(point) <= tolerance).then_some((u, v))
        };
        sp(surface, point, previous.map(|uv| chart.canonical_uv(uv)))
            .and_then(verify_native)
            .or_else(|| {
                // A continuous closed chart permits Newton to cross the
                // seam while evaluating only actual native spline spans.
                if !chart.is_wrapped() {
                    return None;
                }
                let seed = previous?;
                algo::surface::search_parameter(chart, point, seed, 100)
                    .and_then(verify_wrapped)
                    .or_else(|| {
                        verified_footpoint(chart, point, seed, tolerance).and_then(verify_wrapped)
                    })
            })
            .or_else(|| {
                // On an open spline chart the checked inverse can reject
                // a small authored edge/carrier residual. Continue from
                // the preceding sample before trying unrelated seeds.
                let seed = chart.canonical_uv(previous?);
                verified_footpoint(surface, point, seed, tolerance).and_then(verify_native)
            })
            .or_else(|| sp(surface, point, None).and_then(verify_native))
            .or_else(|| {
                let (u, v) = surface.try_range_tuple();
                let seed = algo::surface::presearch(surface, point, (u?, v?), 16);
                algo::surface::search_parameter(surface, point, seed, 100)
                    .and_then(verify_native)
                    .or_else(|| {
                        verified_footpoint(surface, point, seed, tolerance).and_then(verify_native)
                    })
            })
    }

    // A face-local pcurve may be a bounded approximation, and a Newton
    // inverse may converge to another nearby portion of that curve. The
    // spatial chord tolerance alone cannot identify the UV of a shared
    // sample. Refine on the actual carrier, using the pcurve as a chart
    // hint (important on periodic and multiply parameterized surfaces).
    pub(super) fn refine_trim_sample<S: PreMeshableSurface>(
        chart: &TrimChart<'_, S>,
        sp: &impl SP<S>,
        point: Point3,
        uv: Point2,
        previous: Option<(f64, f64)>,
        tolerance: f64,
    ) -> Option<(f64, f64)> {
        let Some(seed) = Self::bounded_native_trim_uv(chart, (uv.x, uv.y), previous) else {
            return Self::search_trim_sample(chart, sp, point, previous, tolerance);
        };
        let residual = |(u, v)| chart.evaluate(u, v).distance(point);
        let error = residual(seed);
        let exact = monstertruck_geometry::prelude::KERNEL_EPSILON.min(tolerance);
        if error <= exact {
            return Some(seed);
        }
        let refine = |candidate| {
            let normalized = Self::normalize_trim_uv(
                chart,
                Self::clamp_open_trim_uv(chart, candidate)?,
                Some(seed),
            )?;
            let deviation = residual(normalized);
            deviation.is_finite().then_some((normalized, deviation))
        };
        let direct = sp(chart.original(), point, Some(chart.canonical_uv(seed)))
            .and_then(|uv| Self::bounded_native_trim_uv(chart, uv, Some(seed)))
            .and_then(refine);
        if let Some((candidate, deviation)) = direct
            && deviation <= exact
        {
            return Some(candidate);
        }
        let footpoint = verified_footpoint(chart, point, seed, tolerance).and_then(refine);
        direct
            .into_iter()
            .chain(footpoint)
            .chain([(seed, error)])
            .filter(|(_, deviation)| deviation.is_finite() && *deviation <= tolerance)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(uv, _)| uv)
            .or_else(|| Self::search_trim_sample(chart, sp, point, previous, tolerance))
    }

    // When the carrier-specific edge inverse samples the same chain, its
    // UVs are useful seeds for every shared 3D sample. Never interpolate an
    // unrelated sample count or replace the source positions with S(u,v).
    fn align_sampled_trim<S: PreMeshableSurface>(
        chart: &TrimChart<'_, S>,
        sp: &impl SP<S>,
        polyline: &OrientedSamples<'_>,
        boundary: Vec<Point2>,
        mut previous: Option<(f64, f64)>,
        tolerance: f64,
    ) -> Option<Vec<SurfacePoint>> {
        if boundary.len() != polyline.len() {
            return None;
        }
        polyline
            .iter()
            .zip(boundary)
            .map(|(point, uv)| {
                let (u, v) = Self::refine_trim_sample(chart, sp, point, uv, previous, tolerance)?;
                previous = Some((u, v));
                Some(SurfacePoint::from((Point2::new(u, v), point)))
            })
            .collect()
    }

    pub(in crate::tessellation::triangulation) fn try_new_from_aligned_trimmed<'a, S, T, C, P>(
        surface: &S,
        wire: impl Iterator<Item = (bool, Option<&'a T>, &'a C, P)>,
        sp: &impl SP<S>,
        tolerance: f64,
    ) -> Option<Self>
    where
        S: PreMeshableSurface,
        T: ExactTrimBoundary2D + 'a,
        C: ParameterBoundary2D<S> + ExactParameterBoundary2D<S> + 'a,
        <C as ExactParameterBoundary2D<S>>::BoundaryCurve: ExactTrimBoundary2D,
        P: Into<OrientedSamples<'a>>,
    {
        let chart = TrimChart::new(surface);
        let mut edges = wire
            .map(|(orientation, trim, curve, polyline)| (orientation, trim, curve, polyline.into()))
            .collect::<Vec<_>>();
        if let Some(start) = edges.iter().position(|(_, trim, _, polyline)| {
            polyline.first().is_some_and(|point| {
                Self::trim_starts_at_periodic_pole(&chart, sp, *trim, point, tolerance)
            })
        }) {
            edges.rotate_left(start);
        }
        let mut previous = None::<SurfacePoint>;
        edges
            .into_iter()
            .try_fold(
                Vec::<SurfacePoint>::new(),
                |mut acc, (orientation, trim_curve, edge_curve, polyline)| {
                    let seed_uv = previous.map(|p| (p.x, p.y));
                    let projected = trim_curve
                        .and_then(|trim_curve| {
                            let mut previous_t = None;
                            let mut previous_uv = seed_uv;
                            polyline
                                .iter()
                                .map(|point| {
                                    let (t, uv) = trim_curve
                                        .project_boundary_point(point, previous_t, tolerance)?;
                                    let (u, v) = Self::refine_trim_sample(
                                        &chart,
                                        sp,
                                        point,
                                        uv,
                                        previous_uv,
                                        tolerance,
                                    )?;
                                    previous_t = Some(t);
                                    previous_uv = Some((u, v));
                                    Some(SurfacePoint::from((Point2::new(u, v), point)))
                                })
                                .collect::<Option<Vec<_>>>()
                        })
                        .or_else(|| {
                            let mut boundary =
                                edge_curve.parameter_boundary_2d(surface, tolerance)?;
                            if !orientation {
                                boundary.reverse();
                            }
                            Self::align_sampled_trim(
                                &chart, sp, &polyline, boundary, seed_uv, tolerance,
                            )
                        })
                        .or_else(|| {
                            let mut previous_uv = seed_uv;
                            polyline
                                .iter()
                                .map(|point| {
                                    let (u, v) = Self::search_trim_sample(
                                        &chart,
                                        sp,
                                        point,
                                        previous_uv,
                                        tolerance,
                                    )?;
                                    previous_uv = Some((u, v));
                                    Some(SurfacePoint::from((Point2::new(u, v), point)))
                                })
                                .collect::<Option<Vec<_>>>()
                        })?;
                    previous = projected.last().copied();
                    let skip = usize::from(
                        !acc.is_empty()
                            && projected.first().is_some_and(|point| {
                                !Self::projected_periodic_pole(&chart, *point, tolerance)
                            }),
                    );
                    acc.extend(projected.into_iter().skip(skip));
                    Some(acc)
                },
            )
            .and_then(|points| Self::from_aligned_surface_points(&chart, points, tolerance))
    }

    pub(in crate::tessellation::triangulation) fn try_new_from_exact<
        'a,
        S: PreMeshableSurface,
        C: ParameterBoundary2D<S> + 'a,
    >(
        surface: &S,
        wire: impl Iterator<Item = (bool, &'a C)>,
        tolerance: f64,
    ) -> Option<Self> {
        wire.map(|(orientation, curve)| {
            let mut boundary = curve.parameter_boundary_2d(surface, tolerance)?;
            if !orientation {
                boundary.reverse();
            }
            Some(boundary)
        })
        .collect::<Option<Vec<Vec<Point2>>>>()
        .and_then(|boundaries| {
            let concatenated =
                boundaries
                    .into_iter()
                    .fold(Vec::<Point2>::new(), |mut acc, boundary| {
                        let skip = usize::from(!acc.is_empty());
                        acc.extend(boundary.into_iter().skip(skip));
                        acc
                    });
            Self::from_parameter_boundary(surface, concatenated)
        })
    }

    fn aligned_boundary_piece<S: PreMeshableSurface>(
        surface: &S,
        boundary: &[Point2],
        polyline: &OrientedSamples<'_>,
        sp: &impl SP<S>,
        previous: Option<SurfacePoint>,
    ) -> Option<(Vec<SurfacePoint>, Option<SurfacePoint>)> {
        let mut next_previous = previous;
        let piece = resample_boundary(boundary, polyline.len())?
            .into_iter()
            .zip(polyline.iter())
            .map(|(uv, point)| {
                let previous_uv = next_previous.map(|point| (point.x, point.y));
                let seed = Self::normalize_trim_uv(surface, (uv.x, uv.y), previous_uv)?;
                // UV arc-length interpolation is only a hint: the shared 3D
                // chain may resolve curvature absent from the coarse UV chain.
                let exact = monstertruck_geometry::prelude::KERNEL_EPSILON;
                let verify = |candidate| {
                    let (u, v) = Self::normalize_trim_uv(surface, candidate, Some(seed))?;
                    (surface.evaluate(u, v).distance(point) <= exact).then_some((u, v))
                };
                let (u, v) = verify(seed)
                    .or_else(|| sp(surface, point, Some(seed)).and_then(verify))
                    .or_else(|| verified_footpoint(surface, point, seed, exact).and_then(verify))?;
                let surface_point = SurfacePoint::from((Point2::new(u, v), point));
                next_previous = Some(surface_point);
                Some(surface_point)
            })
            .collect::<Option<Vec<_>>>()?;
        Some((piece, next_previous))
    }

    fn projected_polyline_piece<S: PreMeshableSurface>(
        surface: &S,
        polyline: &OrientedSamples<'_>,
        sp: &impl SP<S>,
        previous: Option<SurfacePoint>,
    ) -> Option<(Vec<SurfacePoint>, Option<SurfacePoint>)> {
        let mut next_previous = previous;
        let seed = next_previous.as_ref().and_then(|previous_point| {
            polyline
                .first()
                .filter(|point| point.near(&previous_point.point))
                .map(|point| {
                    SurfacePoint::from((Point2::new(previous_point.x, previous_point.y), point))
                })
        });
        let mut piece = Vec::with_capacity(polyline.len());
        piece.extend(seed);
        for point in polyline.iter().skip(piece.len()) {
            let surface_point = if next_previous
                .as_ref()
                .is_some_and(|previous_point| point.near(&previous_point.point))
            {
                next_previous.as_ref().map(|previous_point| {
                    SurfacePoint::from((Point2::new(previous_point.x, previous_point.y), point))
                })?
            } else {
                let (u, v) = sp(
                    surface,
                    point,
                    next_previous.as_ref().map(|point| (point.x, point.y)),
                )
                .and_then(|uv| {
                    Self::normalize_uv(
                        surface,
                        uv,
                        next_previous.as_ref().map(|point| (point.x, point.y)),
                    )
                })?;
                SurfacePoint::from((Point2::new(u, v), point))
            };
            next_previous = Some(surface_point);
            piece.push(surface_point);
        }
        Some((piece, next_previous))
    }

    pub(in crate::tessellation::triangulation) fn try_new_from_aligned_exact<
        'a,
        S: PreMeshableSurface,
        P: Into<OrientedSamples<'a>>,
    >(
        surface: &S,
        wire: impl Iterator<Item = (Option<Vec<Point2>>, P)>,
        sp: &impl SP<S>,
    ) -> Option<Self> {
        let mut pieces = wire
            .map(|(boundary, polyline)| (boundary, polyline.into()))
            .collect::<Vec<_>>();
        if pieces.is_empty() {
            None
        } else {
            let start = pieces
                .iter()
                .position(|(boundary, _)| boundary.is_some())
                .unwrap_or(0);
            pieces.rotate_left(start);
            let mut previous = None::<SurfacePoint>;
            let periodic_surface = surface.period_u().is_some() || surface.period_v().is_some();
            pieces
                .into_iter()
                .try_fold(
                    Vec::<SurfacePoint>::new(),
                    |mut acc, (boundary, polyline)| {
                        let boundary_piece = || {
                            boundary.as_ref().and_then(|boundary| {
                                Self::aligned_boundary_piece(
                                    surface, boundary, &polyline, sp, previous,
                                )
                            })
                        };
                        let projected_piece =
                            || Self::projected_polyline_piece(surface, &polyline, sp, previous);
                        let piece = if periodic_surface {
                            projected_piece().or_else(boundary_piece)
                        } else {
                            boundary_piece().or_else(projected_piece)
                        };
                        let piece = piece
                            .map(|(piece, next_previous)| {
                                previous = next_previous;
                                piece
                            })
                            .or_else(|| {
                                boundary.and_then(|boundary| {
                                    Self::from_parameter_boundary(surface, boundary).map(|piece| {
                                        previous = piece.0.last().copied();
                                        piece.0
                                    })
                                })
                            })?;
                        let skip = usize::from(!acc.is_empty());
                        acc.extend(piece.into_iter().skip(skip));
                        Some(acc)
                    },
                )
                .and_then(|points| {
                    Self::from_aligned_surface_points(
                        surface,
                        points,
                        monstertruck_geometry::prelude::KERNEL_EPSILON,
                    )
                })
        }
    }

    #[expect(
        clippy::option_if_let_else,
        reason = "explicit period and range case analysis is clearer than nested map_or_else closures"
    )]
    pub(super) fn normalize_axis(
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
            if let Some(period) = period {
                let normalized = periodic_min_difference(value, previous, period);
                normalized.is_finite().then_some(normalized)
            } else if let Some(range) = range {
                Some(Self::clamp_near_range(value, range))
            } else {
                Some(value)
            }
        } else if let Some((min, max)) = range {
            if let Some(period) = period {
                // A small *native* parameter interval is not degenerate
                // merely because its numerical width is below the global
                // world-distance epsilon.
                let span = max - min;
                if !span.is_finite() || span < 0.0 {
                    None
                } else if span == 0.0 {
                    Some(min)
                } else {
                    let mut normalized = f64::floor((value - min) / period).mul_add(-period, value);
                    if normalized < min {
                        normalized += period;
                    }
                    if normalized > max {
                        normalized -= period;
                    }
                    Some(normalized.clamp(min, max))
                }
            } else {
                Some(Self::clamp_near_range(value, (min, max)))
            }
        } else if let Some(period) = period {
            Some(value.rem_euclid(period))
        } else {
            Some(value)
        }
    }

    fn normalize_uv<S: PreMeshableSurface>(
        surface: &S,
        uv: (f64, f64),
        previous: Option<(f64, f64)>,
    ) -> Option<(f64, f64)> {
        let (urange, vrange) = surface.try_range_tuple();
        let (real_u, real_v) = surface.parameter_bounds_are_intrinsic();
        let u = Self::normalize_axis(
            uv.0,
            previous.map(|(u, _)| u),
            surface.period_u(),
            urange.filter(|_| real_u),
        )?;
        let v = Self::normalize_axis(
            uv.1,
            previous.map(|(_, v)| v),
            surface.period_v(),
            vrange.filter(|_| real_v),
        )?;
        Some((u, v))
    }

    fn parameter_seed_score<S: PreMeshableSurface>(surface: &S, (u, v): (f64, f64)) -> f64 {
        let uder = surface.derivative_u(u, v);
        let vder = surface.derivative_v(u, v);
        uder.dot(&uder) + vder.dot(&vder)
    }

    /// Recover a genuine periodic pole at either bounded parameter endpoint.
    ///
    /// A local +1-parameter check is not proof of periodic collapse. The
    /// periodic axis may be U or V and its native period is not necessarily
    /// one; sample a complete turn in physical 3D instead.
    fn recover_periodic_pole<S: PreMeshableSurface>(
        surface: &S,
        point: Point3,
        previous: (f64, f64),
        tolerance: f64,
    ) -> Option<(f64, f64)> {
        let (u_range, v_range) = surface.try_range_tuple();
        [
            (0usize, u_range, surface.period_v()),
            (1usize, v_range, surface.period_u()),
        ]
        .into_iter()
        .filter_map(|(bounded_axis, range, period)| {
            let (lower, upper) = range?;
            let period = period?;
            (lower.is_finite()
                && upper.is_finite()
                && lower <= upper
                && period.is_finite()
                && period > 0.0)
                .then_some((bounded_axis, [lower, upper], period))
        })
        .flat_map(|(bounded_axis, bounds, period)| {
            bounds
                .into_iter()
                .map(move |boundary| (bounded_axis, boundary, period))
        })
        .find_map(|(bounded_axis, boundary, period)| {
            let mut uv = Point2::new(previous.0, previous.1);
            uv[bounded_axis] = boundary;
            let pole = surface.evaluate(uv.x, uv.y);
            let at_pole = pole.distance2(point) <= tolerance.powi(2);
            (at_pole && sampled_periodic_collapse(surface, 1 - bounded_axis, uv, period))
                .then_some((uv.x, uv.y))
        })
    }

    // A collapsed nonperiodic side has the same 3D point across a
    // finite UV interval. Preserve entry and exit parameters in the
    // boundary polygon instead of spanning the interior of the chart.
    fn pole_exit<S: PreMeshableSurface>(
        surface: &S,
        previous: Option<(f64, f64)>,
        new_uv: Point2,
        tolerance: f64,
    ) -> Option<SurfacePoint> {
        let (u0, v0) = previous?;
        let old_uv = Point2::new(u0, v0);
        let previous_point = surface.evaluate(u0, v0);
        let certified_exit = surface
            .collapsed_boundary_parameter(previous_point, new_uv, tolerance)
            .filter(|exit| {
                surface
                    .collapsed_boundary_parameter(previous_point, old_uv, tolerance)
                    .is_some_and(|entry| entry.near(&old_uv))
                    && (exit.x.near(&u0) || exit.y.near(&v0))
                    && !exit.near(&old_uv)
            });
        let exit = certified_exit.or_else(|| {
            if !u0.near(&new_uv.x) && surface.derivative_u(u0, v0).so_small() {
                Some(Point2::new(new_uv.x, v0))
            } else if !v0.near(&new_uv.y) && surface.derivative_v(u0, v0).so_small() {
                Some(Point2::new(u0, new_uv.y))
            } else {
                None
            }
        });
        exit.map(|exit| SurfacePoint::from((exit, previous_point)))
    }

    fn project_loop<S: PreMeshableSurface>(
        surface: &S,
        boundary: &[Point3],
        sp: &impl SP<S>,
        start: usize,
        initial_uv: Option<(f64, f64)>,
        tolerance: f64,
        attempt: &str,
    ) -> Option<Vec<SurfacePoint>> {
        let mut initial_uv = initial_uv;
        let total = boundary.len();
        let count = total.checked_add(1)?;
        let mut projected = Vec::new();
        projected.try_reserve(count).ok()?;
        let collapse_tolerance = tolerance
            .min(DEFAULT_NUMERICAL_TOLERANCES.mesh_singularity_distance)
            .min(monstertruck_geometry::prelude::KERNEL_EPSILON);
        let mut previous = None;
        for (offset, point) in boundary
            .iter()
            .copied()
            .cycle()
            .skip(start)
            .take(count)
            .enumerate()
        {
            let location = ProjectionLocation {
                start,
                offset,
                total,
            };
            let raw = initial_uv.take()
                .or_else(|| {
                    let (u, v) = previous?;
                    let pole = surface.collapsed_boundary_parameter(
                        point, Point2::new(u, v), collapse_tolerance,
                    )?;
                    Some((pole.x, pole.y))
                })
                .or_else(|| sp(surface, point, previous))
                .or_else(|| {
                    // A numerical inverse is undefined at a periodic pole.
                    // Recover an endpoint only after proving its orbit collapses.
                    Self::recover_periodic_pole(surface, point, previous?, tolerance.min(DEFAULT_NUMERICAL_TOLERANCES.mesh_singularity_distance))
                })
                .or_else(|| {
                    let uv = verified_footpoint(surface, point, previous?, tolerance)?;
                    if projection_debug_enabled() {
                        eprintln!(
                            "BPROJ_RESCUE face={} attempt={attempt} vertex={}/{total} uv=({:.9},{:.9}) residual={:.9} tolerance={tolerance:.9}",
                            projection_debug_face(),
                            location.vertex(),
                            uv.0,
                            uv.1,
                            surface.evaluate(uv.0, uv.1).distance(point),
                        );
                    }
                    Some(uv)
                });
            let Some((u, v)) = raw.and_then(|uv| Self::normalize_uv(surface, uv, previous)) else {
                if projection_debug_enabled() {
                    report_projection_failure(surface, attempt, location, point, previous, raw);
                }
                return None;
            };
            let uv = Point2::new(u, v);
            // Emit the optional exit and the projected vertex directly into
            // the final buffer. Ordinary vertices require no separate allocation.
            projected.extend(Self::pole_exit(surface, previous, uv, collapse_tolerance));
            projected.push(SurfacePoint::from((uv, point)));
            previous = Some((u, v));
        }
        Some(projected)
    }

    pub(in crate::tessellation::triangulation) fn try_new<S: PreMeshableSurface>(
        surface: &S,
        samples: BoundarySamples,
        sp: impl SP<S>,
        tolerance: f64,
    ) -> Option<Self> {
        let (urange, vrange) = surface.try_range_tuple();
        let BoundarySamples {
            points: bdry3d,
            starts: candidate_starts,
        } = samples;
        if bdry3d.is_empty() {
            return None;
        }
        let projected = Self::project_loop(surface, &bdry3d, &sp, 0, None, tolerance, "head")
            .or_else(|| {
                candidate_starts
                    .into_iter()
                    .filter(|start| *start != 0)
                    .filter_map(|start| {
                        let point = bdry3d[start];
                        let uv = sp(surface, point, None)
                            .and_then(|uv| Self::normalize_uv(surface, uv, None))?;
                        Some((Self::parameter_seed_score(surface, uv), start, uv))
                    })
                    .max_by(|lhs, rhs| lhs.0.total_cmp(&rhs.0))
                    .and_then(|(_, start, uv)| {
                        Self::project_loop(
                            surface,
                            &bdry3d,
                            &sp,
                            start,
                            Some(uv),
                            tolerance,
                            "edge-seed",
                        )
                    })
                    .or_else(|| {
                        bdry3d
                            .iter()
                            .copied()
                            .enumerate()
                            .filter(|(start, _)| *start != 0)
                            .filter_map(|(start, point)| {
                                let uv = sp(surface, point, None)
                                    .and_then(|uv| Self::normalize_uv(surface, uv, None))?;
                                Some((Self::parameter_seed_score(surface, uv), start, uv))
                            })
                            .max_by(|lhs, rhs| lhs.0.total_cmp(&rhs.0))
                            .and_then(|(_, start, uv)| {
                                Self::project_loop(
                                    surface,
                                    &bdry3d,
                                    &sp,
                                    start,
                                    Some(uv),
                                    tolerance,
                                    "brute-seed",
                                )
                            })
                    })
            });
        report_projection_outcome("ladder", projected.is_some());
        let mut vec = projected?;
        let grav = vec
            .iter()
            .fold(Point2::origin(), |g, p| g + p.uv.position_vector())
            / crate::count_as_f64(vec.len());
        if let (Some(up), Some((u0, _))) = (surface.period_u(), urange) {
            let quot = f64::floor((grav.x - u0) / up);
            for point in &mut vec {
                point.x = quot.mul_add(-up, point.x);
            }
        }
        if let (Some(vp), Some((v0, _))) = (surface.period_v(), vrange) {
            let quot = f64::floor((grav.y - v0) / vp);
            for point in &mut vec {
                point.y = quot.mul_add(-vp, point.y);
            }
        }
        let last = *vec.last()?;
        if !vec[0].near(&last) {
            let [u0, v0] = <[f64; 2]>::from(last.uv);
            if surface.derivative_u(u0, v0).so_small() || surface.derivative_v(u0, v0).so_small() {
                vec.push(vec[0]);
            }
        }
        Some(Self(vec))
    }
}

#[cfg(test)]
mod numerical_projection_tests {
    use super::*;
    use monstertruck_geometry::prelude::{
        BsplineSurface, Invertible, KnotVector, Line, Matrix4, ParametricSurface, Plane, Processor,
        RevolutionSurface, Vector3,
    };

    #[test]
    fn projection_respects_intrinsic_bounded_vs_synthetic_plane_ranges() {
        let plane = Plane::xy();
        let sample = (1.0 + 5.0e-7, -5.0e-7);
        assert_eq!(
            plane.try_range_tuple(),
            (Some((0.0, 1.0)), Some((0.0, 1.0)))
        );
        assert_eq!(plane.parameter_bounds_are_intrinsic(), (false, false));
        assert_eq!(
            PolyBoundaryPiece::normalize_uv(&plane, sample, None),
            Some(sample)
        );

        let mut wrapped: Processor<_, Matrix4> = Processor::new(plane);
        assert_eq!(wrapped.parameter_bounds_are_intrinsic(), (false, false));
        assert_eq!(
            PolyBoundaryPiece::normalize_uv(&wrapped, sample, None),
            Some(sample)
        );
        wrapped.invert();
        assert_eq!(wrapped.parameter_bounds_are_intrinsic(), (false, false));
        assert_eq!(
            PolyBoundaryPiece::normalize_uv(&wrapped, sample, None),
            Some(sample)
        );

        let knots = KnotVector::bezier_knot(1);
        let surface = BsplineSurface::new_unchecked(
            (knots.clone(), knots),
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
        );
        assert_eq!(surface.parameter_bounds_are_intrinsic(), (true, true));
        assert_eq!(
            PolyBoundaryPiece::normalize_uv(&surface, sample, None),
            Some((1.0, 0.0)),
        );
    }

    #[test]
    fn streamed_projection_preserves_restart_order_and_rejects_failed_loops() -> anyhow::Result<()>
    {
        let surface = Plane::xy();
        let boundary = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let project = |_: &Plane, point: Point3, _: Option<(f64, f64)>| Some((point.x, point.y));
        let projected = PolyBoundaryPiece::project_loop(
            &surface,
            &boundary,
            &project,
            1,
            Some((1.0, 0.0)),
            1.0e-6,
            "test",
        )
        .ok_or_else(|| anyhow::anyhow!("valid planar loop failed"))?;
        let expected = [boundary[1], boundary[2], boundary[0], boundary[1]];
        assert_eq!(
            projected
                .iter()
                .map(|sample| sample.point)
                .collect::<Vec<_>>(),
            expected
        );
        for sample in projected {
            monstertruck_geometry::prelude::assert_near!(
                surface.evaluate(sample.uv.x, sample.uv.y),
                sample.point
            );
        }
        let reject = |_: &Plane, point: Point3, _: Option<(f64, f64)>| {
            if point.y > 0.0 {
                Some((f64::NAN, 0.0))
            } else {
                Some((point.x, point.y))
            }
        };
        assert!(
            PolyBoundaryPiece::project_loop(&surface, &boundary, &reject, 0, None, 1.0e-6, "test",)
                .is_none()
        );
        Ok(())
    }

    #[test]
    fn streamed_projection_retains_certified_collapsed_side_exit() -> anyhow::Result<()> {
        let knots = KnotVector::bezier_knot(1);
        let surface = BsplineSurface::new(
            (knots.clone(), knots),
            vec![
                vec![Point3::origin(), Point3::origin()],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
        )?;
        let exit =
            PolyBoundaryPiece::pole_exit(&surface, Some((0.0, 0.2)), Point2::new(0.5, 0.8), 1.0e-6)
                .ok_or_else(|| anyhow::anyhow!("collapsed side exit missing"))?;
        monstertruck_geometry::prelude::assert_near!(exit.uv, Point2::new(0.0, 0.8));
        monstertruck_geometry::prelude::assert_near!(exit.point, Point3::origin());
        assert!(
            PolyBoundaryPiece::pole_exit(&surface, None, Point2::new(0.5, 0.8), 1.0e-6).is_none()
        );
        Ok(())
    }

    #[test]
    fn nonrational_collapsed_boundary_recovers_singular_vertex_and_both_uv_representatives()
    -> anyhow::Result<()> {
        let knots = KnotVector::bezier_knot(1);
        let pole = Point3::origin();
        let a = Point3::new(1.0, 0.0, 0.0);
        let b = Point3::new(1.0, 1.0, 0.0);
        let surface =
            BsplineSurface::new((knots.clone(), knots), vec![vec![pole, pole], vec![a, b]])?;
        // A singular inverse has no unique UV. Model that refusal explicitly;
        // the clamped-side proof must recover the incident representatives.
        let sp = |_: &BsplineSurface<Point3>, point: Point3, _: Option<(f64, f64)>| {
            if point == pole {
                None
            } else {
                Some((1.0, point.y))
            }
        };
        let projected = PolyBoundaryPiece::project_loop(
            &surface,
            &[a, pole, b],
            &sp,
            0,
            Some((1.0, 0.0)),
            1.0e-6,
            "test",
        )
        .ok_or_else(|| anyhow::anyhow!("valid clamped singular loop failed"))?;
        let expected = [
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 0.0),
            Point2::new(0.0, 1.0),
            Point2::new(1.0, 1.0),
            Point2::new(1.0, 0.0),
        ];
        assert_eq!(
            projected.iter().map(|sample| sample.uv).collect::<Vec<_>>(),
            expected
        );
        for sample in projected {
            monstertruck_geometry::prelude::assert_near!(
                surface.evaluate(sample.uv.x, sample.uv.y),
                sample.point
            );
        }
        Ok(())
    }

    #[test]
    fn projector_clamp_respects_native_uv_scale_and_rejects_invalid_periods() {
        let projection = PolyBoundaryPiece::normalize_axis;
        assert_eq!(
            projection(1.0 + 5.0e-7, None, None, Some((0.0, 1.0))),
            Some(1.0)
        );
        assert_eq!(
            projection(1.0e-9 + 1.0e-11, None, None, Some((0.0, 1.0e-9))),
            Some(1.0e-9 + 1.0e-11)
        );
        assert_eq!(
            projection(1.0e-9 + 4.0e-16, None, None, Some((0.0, 1.0e-9))),
            Some(1.0e-9)
        );
        assert_eq!(
            projection(-4.0e-16, None, None, Some((0.0, 1.0e-9))),
            Some(0.0)
        );

        // Previously the span was called spatially "small" (< 1e-6)
        // and every point snapped to its lower endpoint.
        let wrapped = projection(1.5e-9, None, Some(1.0e-9), Some((0.0, 1.0e-9)))
            .expect("valid finite native period");
        assert!((wrapped - 0.5e-9).abs() <= 2.0 * f64::EPSILON * 1.0e-9);
        assert_eq!(
            projection(0.5e-9, None, Some(1.0e-9), Some((0.0, 1.0e-9))),
            Some(0.5e-9)
        );
        assert_eq!(
            projection(0.5e-9, Some(0.4e-9), Some(1.0e-9), Some((0.0, 1.0e-9))),
            Some(0.5e-9)
        );
        assert_eq!(projection(0.5, None, Some(0.0), Some((0.0, 1.0))), None);
        assert_eq!(
            projection(0.5, None, Some(f64::NAN), Some((0.0, 1.0))),
            None
        );
        assert_eq!(
            projection(0.5, Some(f64::NAN), None, Some((0.0, 1.0))),
            None
        );
        assert_eq!(
            projection(f64::INFINITY, None, None, Some((0.0, 1.0))),
            None
        );
    }

    #[test]
    fn real_periodic_cone_pole_recovery_handles_both_uv_axis_orientations() {
        let profile = Line(Point3::new(0.0, 0.0, 0.0), Point3::new(2.5, 0.0, 2.5));
        let origin = Point3::new(0.0, 0.0, 0.0);
        let base = RevolutionSurface::by_revolution(profile, origin, Vector3::z());
        let surface: Processor<_, Matrix4> = Processor::new(base);
        let pt = surface.evaluate(0.0, 0.7);
        let recovered = PolyBoundaryPiece::recover_periodic_pole(&surface, pt, (0.5, 0.7), 1e-6)
            .expect("genuine cone endpoint must be recoverable");
        assert_eq!(recovered, (0.0, 0.7));
        assert!(
            PolyBoundaryPiece::recover_periodic_pole(
                &surface,
                Point3::new(0.005, 0.0, 0.0),
                (0.5, 0.7),
                1e-6
            )
            .is_none()
        );

        let mut swapped = surface;
        swapped.invert();
        let swapped_pole = swapped.evaluate(0.7, 0.0);
        let recovered =
            PolyBoundaryPiece::recover_periodic_pole(&swapped, swapped_pole, (0.7, 0.5), 1e-6)
                .expect("periodic U and bounded V must recover same pole");
        assert_eq!(recovered, (0.7, 0.0));
    }

    #[test]
    fn noncollapsing_periodic_cylinder_does_not_forge_a_pole() {
        let profile = Line(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 1.0));
        let surface =
            RevolutionSurface::by_revolution(profile, Point3::new(0.0, 0.0, 0.0), Vector3::z());
        let point = surface.evaluate(0.0, 0.7);
        assert!(
            PolyBoundaryPiece::recover_periodic_pole(&surface, point, (0.5, 0.7), 1e-6).is_none()
        );
        assert!(!sampled_periodic_collapse(
            &surface,
            1,
            Point2::new(0.0, 0.7),
            f64::NAN
        ));
    }
}
