//! Marching intersection-curve backend, descended from the published 0.3.2 kernel.
//!
//! It still extracts mesh-vs-mesh interference segments and re-samples them onto
//! both carrier surfaces, but endpoint stitching is now fail-closed around branch
//! ambiguity and uses explicit sampled validation for short linear gaps. The old
//! parameter-space wrapper remains intentionally absent; the loops store consumes
//! only the cleaned 3-D [`IntersectionCurve`] leader.

mod analytic;
pub(in crate::transversal::classic) use analytic::{
    certified_plane, common_planar_support, finite_common_planar_support,
};

use super::tolerance::BooleanTolerance;
use crate::{
    IntersectionOrientationFailure, IntersectionOrientationWitness, IntersectionProjectionFailure,
    SurfaceIntersectionFailure,
};
use std::result::Result;

use monstertruck_core::{
    cgmath64::{EuclideanSpace, InnerSpace, MetricSpace, Point3},
    tolerance::DEFAULT_NUMERICAL_TOLERANCES,
};
use monstertruck_geometry::prelude::*;
use monstertruck_meshing::prelude::*;
use num_traits::ToPrimitive;

use crate::transversal::polyline_construction::{
    construct_polylines, enumerate_endpoint_joins, merge_endpoint_join,
    merge_endpoint_join_with_bridge, remove_redundant_interference_strands,
    stitch_nearby_polylines,
};

type Polyline = PolylineCurve<Point3>;

struct FragmentValidation<'a, S> {
    surface0: &'a S,
    polygon0: &'a PolygonMesh,
    surface1: &'a S,
    polygon1: &'a PolygonMesh,
    proximity0: std::cell::OnceCell<ProjectionNeighborhood<'a>>,
    proximity1: std::cell::OnceCell<ProjectionNeighborhood<'a>>,
    tolerance: f64,
    surface_residual: f64,
}

fn endpoint_and_inner(
    polyline: &Polyline,
    front: bool,
    minimum_span: f64,
) -> Option<(Point3, Point3)> {
    if polyline.len() < 2 {
        return None;
    }
    let endpoint = if front {
        polyline[0]
    } else {
        *polyline.last()?
    };
    let inner = if front {
        polyline
            .iter()
            .copied()
            .skip(1)
            .find(|point| endpoint.distance(*point) > minimum_span)?
    } else {
        polyline
            .iter()
            .copied()
            .rev()
            .skip(1)
            .find(|point| endpoint.distance(*point) > minimum_span)?
    };
    Some((endpoint, inner))
}

/// Track the exact UV branch along adjacent samples of one short SSI join.
/// Each candidate is still independently checked on the carrier; the hint
/// skips repeated global NURBS presearch when consecutive samples belong to
/// the same smooth trim. Fall back to the original unhinted projection whenever
/// local continuation cannot establish point-on-surface incidence.
fn point_is_on_surface<S>(
    surface: &S,
    point: Point3,
    tolerance: f64,
    hint: &mut Option<(f64, f64)>,
) -> bool
where
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let within_tolerance = |parameter: (f64, f64)| {
        surface.evaluate(parameter.0, parameter.1).distance(point) <= tolerance
    };
    let local = hint.and_then(|previous| {
        surface
            .search_parameter(point, Some(previous), 100)
            .filter(|parameter| within_tolerance(*parameter))
            .or_else(|| {
                surface
                    .search_nearest_parameter(point, Some(previous), 100)
                    .filter(|parameter| within_tolerance(*parameter))
            })
    });
    let parameter = local.or_else(|| {
        surface
            .search_parameter(point, None, 100)
            .filter(|parameter| within_tolerance(*parameter))
            .or_else(|| {
                surface
                    .search_nearest_parameter(point, None, 100)
                    .filter(|parameter| within_tolerance(*parameter))
            })
    });
    parameter.inspect(|&found| *hint = Some(found)).is_some()
}

fn validated_linear_fragment_join<S>(
    first: &Polyline,
    first_front: bool,
    second: &Polyline,
    second_front: bool,
    validation: &FragmentValidation<'_, S>,
) -> bool
where
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let Some((a, a_inner)) = endpoint_and_inner(first, first_front, validation.tolerance) else {
        return false;
    };
    let Some((b, b_inner)) = endpoint_and_inner(second, second_front, validation.tolerance) else {
        return false;
    };

    let bridge = b - a;
    let bridge_length = bridge.magnitude();

    let outward_a = a - a_inner;
    let outward_b = b - b_inner;
    let span_a = outward_a.magnitude();
    let span_b = outward_b.magnitude();
    if span_a <= validation.tolerance || span_b <= validation.tolerance {
        return false;
    }

    // The missing interval must continue outward from both fragments and remain
    // on their endpoint tangents to within the kernel validation tolerance.
    let direction_ok = outward_a.dot(bridge) > 0.0 && outward_b.dot(-bridge) > 0.0;
    let line_error_a = outward_a.cross(bridge).magnitude() / span_a;
    let line_error_b = outward_b.cross(bridge).magnitude() / span_b;
    let line_ok = line_error_a <= validation.tolerance && line_error_b <= validation.tolerance;
    if !(direction_ok && line_ok) {
        return false;
    }

    // Validate the entire short bridge, not just its endpoints. Dense samples must
    // stay on both exact carrier surfaces and inside both trimmed polygon faces.
    // Refuse pathological gaps rather than spending unbounded work validating them.
    let intervals = (bridge_length / (2.0 * validation.tolerance))
        .ceil()
        .max(2.0);
    if !intervals.is_finite() || intervals > 4096.0 {
        return false;
    }
    let samples: Vec<_> = (0_u32..=4096)
        .map(f64::from)
        .take_while(|&index| index <= intervals)
        .map(|index| a + bridge * (index / intervals))
        .collect();
    // The carrier polygons are tessellations, not proof of exact incidence,
    // but their trim bounds can cheaply reject impossible candidates *before*
    // the costly global NURBS inverse search. This only reorders two required
    // predicates, preserving the exact admission criteria.
    let polygon_tolerance = 2.0 * validation.tolerance;
    if !validation
        .proximity0
        .get_or_init(|| ProjectionNeighborhood::new(validation.polygon0, polygon_tolerance))
        .includes(&samples)
        || !validation
            .proximity1
            .get_or_init(|| ProjectionNeighborhood::new(validation.polygon1, polygon_tolerance))
            .includes(&samples)
    {
        return false;
    }
    let mut hint0 = None;
    let mut hint1 = None;
    samples.iter().copied().all(|point| {
        point_is_on_surface(
            validation.surface0,
            point,
            validation.surface_residual,
            &mut hint0,
        ) && point_is_on_surface(
            validation.surface1,
            point,
            validation.surface_residual,
            &mut hint1,
        )
    })
}

fn stitch_validated_linear_intersection_fragments<S>(
    mut polylines: Vec<Polyline>,
    surface0: &S,
    polygon0: &PolygonMesh,
    surface1: &S,
    polygon1: &PolygonMesh,
    tolerance: f64,
    surface_residual: f64,
) -> Vec<Polyline>
where
    S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let validation = FragmentValidation {
        surface0,
        polygon0,
        surface1,
        polygon1,
        proximity0: std::cell::OnceCell::new(),
        proximity1: std::cell::OnceCell::new(),
        tolerance,
        surface_residual,
    };
    loop {
        let Some(mut joins) =
            enumerate_endpoint_joins(&polylines, |first, first_front, second, second_front| {
                validated_linear_fragment_join(
                    first,
                    first_front,
                    second,
                    second_front,
                    &validation,
                )
            })
        else {
            return polylines;
        };

        joins.sort_by(|left, right| {
            left.distance2
                .total_cmp(&right.distance2)
                .then_with(|| left.first.chain.cmp(&right.first.chain))
                .then_with(|| left.second.chain.cmp(&right.second.chain))
        });
        let Some(join) = joins.first().copied() else {
            return polylines;
        };

        // Several fragments may lie on one validated straight intersection, so an
        // endpoint can legitimately see more than one farther mate. Continue to
        // the closest one. A near-equal alternative sharing either endpoint is a
        // real branch ambiguity and remains fail-closed.
        let join_distance = join.distance2.sqrt();
        let ambiguous = joins.iter().skip(1).any(|other| {
            let join_endpoints = [join.first, join.second];
            let shares_endpoint =
                join_endpoints.contains(&other.first) || join_endpoints.contains(&other.second);
            let distance_delta = (other.distance2.sqrt() - join_distance).abs();
            shares_endpoint && distance_delta <= tolerance
        });
        if ambiguous {
            return polylines;
        }

        if merge_endpoint_join(&mut polylines, join).is_none() {
            return polylines;
        }
    }
}

/// Seed an exact intersection projection without weakening incidence
/// checks. A missing seed remains an explicit rejection, with optional trace.
fn seed_bridge_surface<S>(surface: &S, at: Point3, name: &str, debug: bool) -> Option<(f64, f64)>
where S: ParametricSurface3D
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3> {
    let result = surface
        .search_parameter(at, None, 100)
        .or_else(|| surface.search_nearest_parameter(at, None, 100));
    if result.is_none() && debug {
        eprintln!("CURVED_BRIDGE_FAIL {name} at={at:?}");
    }
    result
}

/// Correct a short curved SSI gap using transverse slicing planes.
/// Both endpoints come from certified fragments, and intermediate predictor
/// points are corrected by the exact two-surface/one-plane Newton problem.
/// This never treats a straight chord as the true intersection geometry.
fn corrected_curved_fragment_bridge<S>(
    first: &Polyline,
    first_front: bool,
    second: &Polyline,
    second_front: bool,
    surface0: &S,
    surface1: &S,
    tolerances: BooleanTolerance,
) -> Option<Vec<Point3>>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let tolerance = tolerances.fragment_residual();
    let reference_tol = tolerances.surface_support_residual();
    let mesh_scale = tolerances.mesh_seed;
    let (a, a_inner) = endpoint_and_inner(first, first_front, tolerance)?;
    let (b, b_inner) = endpoint_and_inner(second, second_front, tolerance)?;
    let span = b - a;
    let length = span.magnitude();
    if !length.is_finite() || length <= tolerance || length > mesh_scale * 16.0 {
        return None;
    }
    let tangent_a = a - a_inner;
    let tangent_b = b - b_inner;
    let ta = tangent_a.magnitude();
    let tb = tangent_b.magnitude();
    if ta <= tolerance || tb <= tolerance {
        return None;
    }
    let direction = span / length;
    // Both samples must approach this missing interval from opposite ends;
    // require positive transverse progress, not identical straight tangents.
    if tangent_a.dot(direction) / ta <= 0.5 || -tangent_b.dot(direction) / tb <= 0.5 {
        return None;
    }

    let leader = PolylineCurve(vec![a, b]);
    let intersection = IntersectionCurve::new(surface0.clone(), surface1.clone(), leader);
    let debug = std::env::var_os("MT_CURVED_SSI_TRACE").is_some();
    let mut hint0 = seed_bridge_surface(surface0, a, "seed_surface0", debug)?;
    let mut hint1 = seed_bridge_surface(surface1, a, "seed_surface1", debug)?;
    // A nonfinite quotient is not a license to silently undersample a gap.
    let subdivisions = length / (mesh_scale * 0.5);
    if !subdivisions.is_finite() {
        return None;
    }
    let intervals = subdivisions.ceil().clamp(2.0, 128.0).to_usize()?;
    let mut samples = Vec::with_capacity(intervals + 1);
    samples.push(a);
    for index in 1..intervals {
        let fraction = index.to_f64()? / intervals.to_f64()?;
        let predictor = a + span * fraction;
        let (q, uv0, uv1) = intersection.search_intersection_in_plane(
            predictor,
            direction,
            Some(hint0),
            Some(hint1),
            100,
        ).or_else(||{
            if debug {eprintln!("CURVED_BRIDGE_FAIL plane_corrector step={index}/{intervals} a={a:?} b={b:?} predictor={predictor:?} hint0={hint0:?} hint1={hint1:?}");}
            None
        })?;
        let s0 = surface0.evaluate(uv0.x, uv0.y);
        let s1 = surface1.evaluate(uv1.x, uv1.y);
        if debug {
            eprintln!(
                "CURVED_BRIDGE_SAMPLE step={index}/{intervals} q={q:?} shift={} residual={}",
                q.distance(predictor),
                s0.distance(s1)
            );
        }
        if s0.distance(s1) > reference_tol
            || q.distance(predictor) > length * 0.5
            || !q.x.is_finite()
            || !q.y.is_finite()
            || !q.z.is_finite()
            || (q - a).dot(direction) < 0.0
            || (b - q).dot(direction) < 0.0
        {
            return None;
        }
        if let Some(previous) = samples.last()
            && (*previous - q).dot(direction) >= 0.0
        {
            return None;
        }
        hint0 = (uv0.x, uv0.y);
        hint1 = (uv1.x, uv1.y);
        samples.push(q);
    }
    samples.push(b);
    // Independent endpoint tangent checks detect a solver jumping to another
    // intersection branch near a tangency or self-crossing.
    let start = samples[1] - a;
    let end = b - samples[samples.len() - 2];
    if debug {
        eprintln!(
            "CURVED_BRIDGE_END length={length} start_alignment={} end_alignment={}",
            start.dot(tangent_a) / (start.magnitude() * ta),
            -end.dot(tangent_b) / (end.magnitude() * tb)
        );
    }
    if start.dot(tangent_a) / (start.magnitude() * ta) <= 0.5
        || -end.dot(tangent_b) / (end.magnitude() * tb) <= 0.5
    {
        return None;
    }
    Some(samples)
}

/// Reconstruct short gaps on curved SSI carriers. Each accepted bridge
/// includes its exact corrected interior samples, rather than a midpoint
/// snap or an unsupported straight chord.
fn stitch_validated_curved_intersection_fragments<S>(
    mut polylines: Vec<Polyline>,
    surface0: &S,
    surface1: &S,
    tolerances: BooleanTolerance,
) -> Vec<Polyline>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let tolerance = tolerances.fragment_residual();
    loop {
        let Some(mut joins) =
            enumerate_endpoint_joins(&polylines, |first, first_front, second, second_front| {
                corrected_curved_fragment_bridge(
                    first,
                    first_front,
                    second,
                    second_front,
                    surface0,
                    surface1,
                    tolerances,
                )
                .is_some()
            })
        else {
            return polylines;
        };
        joins.sort_by(|a, b| {
            a.distance2
                .total_cmp(&b.distance2)
                .then_with(|| a.first.chain.cmp(&b.first.chain))
                .then_with(|| a.second.chain.cmp(&b.second.chain))
        });
        let Some(join) = joins.first().copied() else {
            return polylines;
        };
        let closest = join.distance2.sqrt();
        if joins.iter().skip(1).any(|other| {
            let same = [join.first, join.second];
            (same.contains(&other.first) || same.contains(&other.second))
                && (other.distance2.sqrt() - closest).abs() <= tolerance
        }) {
            return polylines;
        }
        let Some(bridge) = corrected_curved_fragment_bridge(
            &polylines[join.first.chain],
            join.first.front,
            &polylines[join.second.chain],
            join.second.front,
            surface0,
            surface1,
            tolerances,
        ) else {
            return polylines;
        };
        if std::env::var_os("MT_CURVED_SSI_TRACE").is_some() {
            eprintln!(
                "CURVED_SSI_JOIN chains_before={} a={} b={} gap={} bridge_points={}",
                polylines.len(),
                join.first.chain,
                join.second.chain,
                join.distance2.sqrt(),
                bridge.len()
            );
        }
        if merge_endpoint_join_with_bridge(&mut polylines, join, &bridge, tolerance).is_none() {
            return polylines;
        }
    }
}

/// Locate a certified SSI point along the *interior* of an existing
/// already-corrected intersection fragment. A near 3D chord is only a
/// broad-phase candidate: the exact surface/surface/slicing-plane Newton
/// solution must coincide with the point and remain on this local branch.
fn locate_on_exact_fragment<S>(
    curve: &Polyline,
    point: Point3,
    surface0: &S,
    surface1: &S,
    tolerance: f64,
    surface_residual: f64,
    seed_tolerance: f64,
) -> Option<(usize, f64)>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let mut best = None::<(f64, usize, f64)>;
    let mut matched_progress = None::<f64>;
    for (index, segment) in curve.windows(2).enumerate() {
        let delta = segment[1] - segment[0];
        let length2 = delta.magnitude2();
        if length2 <= tolerance * tolerance {
            continue;
        }
        let along = (point - segment[0]).dot(delta) / length2;
        if !(-DEFAULT_NUMERICAL_TOLERANCES.boolean_leader_parameter_slack
            ..=1.0 + DEFAULT_NUMERICAL_TOLERANCES.boolean_leader_parameter_slack)
            .contains(&along)
        {
            continue;
        }
        let foot = segment[0] + delta * along.clamp(0.0, 1.0);
        let distance = foot.distance(point);
        if distance > seed_tolerance {
            continue;
        }
        let projection = IntersectionCurve::new(
            surface0.clone(),
            surface1.clone(),
            PolylineCurve(vec![segment[0], segment[1]]),
        );
        let hint = |surface: &S| {
            surface
                .search_parameter(segment[0], None, 100)
                .or_else(|| surface.search_nearest_parameter(segment[0], None, 100))
        };
        let Some((q, uv0, uv1)) = projection.search_intersection_in_plane(
            point,
            delta,
            hint(surface0),
            hint(surface1),
            100,
        ) else {
            continue;
        };
        let residual = surface0
            .evaluate(uv0.x, uv0.y)
            .distance(surface1.evaluate(uv1.x, uv1.y));
        if residual > surface_residual || q.distance(point) > tolerance {
            continue;
        }
        let progress = index.to_f64()? + along.clamp(0.0, 1.0);
        // Nonadjacent repeated solutions mean self-overlap, not a unique splice.
        if matched_progress.is_some_and(|prior| (progress - prior).abs() > 1.5) {
            return None;
        }
        matched_progress = Some(progress);
        if best.is_none_or(|(old, _, _)| distance < old) {
            best = Some((distance, index, along.clamp(0.0, 1.0)));
        }
    }
    best.map(|(_, index, along)| (index, along))
}

/// Find two fragments that trace a common local subarc in the same direction.
/// The first fragment overruns the second's start; discard *only* that
/// certified duplicate suffix. No new geometric surface tolerance is needed:
/// candidates are corrected on both exact surfaces and sampled through the
/// overlap, not guessed from a coincident endpoint.
/// Certify that every corrected point of a discarded suffix progresses
/// monotonically along exactly one branch of the retained SSI fragment.
fn certified_overlap_progress<S>(
    trace: &[Point3],
    second: &Polyline,
    surface0: &S,
    surface1: &S,
    tolerances: BooleanTolerance,
) -> Option<f64>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let tolerance = tolerances.fragment_residual();
    let surface_residual = tolerances.surface_support_residual();
    let second_start = *trace.first()?;
    let first_end = *trace.last()?;
    let mut previous_progress = 0.0_f64;
    let mesh_step = tolerances.mesh_seed * 0.5;
    let mut samples = 0usize;
    let ic = IntersectionCurve::new(
        surface0.clone(),
        surface1.clone(),
        PolylineCurve(vec![second_start, first_end]),
    );
    for pair in trace.windows(2) {
        let delta = pair[1] - pair[0];
        // Reject nonfinite/overflowed counts instead of saturating a float
        // cast and overflowing the cumulative sampling budget.
        let count = (delta.magnitude() / mesh_step).ceil().max(1.0).to_usize()?;
        if samples.checked_add(count).is_none_or(|total| total > 4096) {
            return None;
        }
        for step in 1..=count {
            let fraction = step.to_f64()? / count.to_f64()?;
            let point = if step == count {
                pair[1]
            } else {
                let predictor = pair[0] + delta * fraction;
                let seed = |surface: &S| {
                    surface
                        .search_parameter(pair[0], None, 100)
                        .or_else(|| surface.search_nearest_parameter(pair[0], None, 100))
                };
                let (exact, u0, u1) = ic.search_intersection_in_plane(
                    predictor,
                    delta,
                    seed(surface0),
                    seed(surface1),
                    100,
                )?;
                if surface0
                    .evaluate(u0.x, u0.y)
                    .distance(surface1.evaluate(u1.x, u1.y))
                    > surface_residual
                    || exact.distance(predictor) > delta.magnitude() * 0.5
                {
                    return None;
                }
                exact
            };
            let (index, local) = locate_on_exact_fragment(
                second,
                point,
                surface0,
                surface1,
                tolerance,
                surface_residual,
                tolerances.mesh_seed,
            )?;
            let progress = index.to_f64()? + local;
            if progress + DEFAULT_NUMERICAL_TOLERANCES.boolean_leader_progress_slack
                < previous_progress
            {
                return None;
            }
            previous_progress = progress;
            samples += 1;
        }
    }
    Some(previous_progress)
}

fn overlap_join_candidate<S>(
    first: &Polyline,
    second: &Polyline,
    surface0: &S,
    surface1: &S,
    tolerances: BooleanTolerance,
) -> Option<Vec<Point3>>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let tolerance = tolerances.fragment_residual();
    let surface_residual = tolerances.surface_support_residual();
    let first_start = *first.first()?;
    let second_start = *second.first()?;
    let first_end = *first.last()?;
    let second_end = *second.last()?;
    let (cut_index, cut_fraction) = locate_on_exact_fragment(
        first,
        second_start,
        surface0,
        surface1,
        tolerance,
        surface_residual,
        tolerances.mesh_seed,
    )?;
    let (overlap_index, overlap_fraction) = locate_on_exact_fragment(
        second,
        first_end,
        surface0,
        surface1,
        tolerance,
        surface_residual,
        tolerances.mesh_seed,
    )?;
    if cut_index == 0 && cut_fraction <= tolerance
        || cut_index + 1 >= first.len()
        || overlap_index + 1 >= second.len()
        || first_start.distance(second_start) <= tolerance
        || first_end.distance(second_end) <= tolerance
    {
        return None;
    }
    let (Some(forward0), Some(forward1)) = (
        first
            .get(cut_index + 1)
            .map(|point| point - first[cut_index]),
        second.get(1).map(|point| point - second[0]),
    ) else {
        return None;
    };
    let n0 = forward0.magnitude();
    let n1 = forward1.magnitude();
    if n0 <= tolerance
        || n1 <= tolerance
        || forward0.dot(forward1) / (n0 * n1)
            < DEFAULT_NUMERICAL_TOLERANCES.boolean_fragment_forward_alignment_cosine
    {
        return None;
    }
    // The discarded first suffix must progress along the retained second
    // fragment, not cross it or return along a distinct branch.
    let mut trace = Vec::with_capacity(first.len() - cut_index);
    trace.push(second_start);
    trace.extend_from_slice(&first[cut_index + 1..]);
    let previous_progress =
        certified_overlap_progress(&trace, second, surface0, surface1, tolerances)?;
    if previous_progress
        < overlap_index.to_f64()? + overlap_fraction
            - DEFAULT_NUMERICAL_TOLERANCES.boolean_fragment_overlap_parameter_slack
    {
        return None;
    }
    let prefix = PolylineCurve(first[..=cut_index].to_vec());
    let bridge = corrected_curved_fragment_bridge(
        &prefix, false, second, true, surface0, surface1, tolerances,
    )?;
    let mut result = prefix.0;
    result.extend_from_slice(&bridge[1..bridge.len() - 1]);
    result.extend(second.iter().copied());
    Some(result)
}

/// Splice only unique, same-direction exact overlap matches; an ambiguous
/// repeated locus is left unmodified for upstream fail-closed handling.
fn stitch_overlapping_intersection_fragments<S>(
    mut chains: Vec<Polyline>,
    surface0: &S,
    surface1: &S,
    tolerances: BooleanTolerance,
) -> Vec<Polyline>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    loop {
        let mut matches = Vec::new();
        for first in 0..chains.len() {
            for second in 0..chains.len() {
                if first == second {
                    continue;
                }
                for reverse_first in [false, true] {
                    for reverse_second in [false, true] {
                        let mut a = chains[first].clone();
                        let mut b = chains[second].clone();
                        if reverse_first {
                            a.0.reverse();
                        }
                        if reverse_second {
                            b.0.reverse();
                        }
                        if let Some(merged) =
                            overlap_join_candidate(&a, &b, surface0, surface1, tolerances)
                        {
                            // A and B can admit the same union in reversed order.
                            // Use canonical 3D endpoint order to admit one
                            // orientation while retaining genuine ambiguity.
                            let (Some(&front), Some(&back)) = (merged.first(), merged.last())
                            else {
                                continue;
                            };
                            if front
                                .x
                                .total_cmp(&back.x)
                                .then_with(|| front.y.total_cmp(&back.y))
                                .then_with(|| front.z.total_cmp(&back.z))
                                .is_lt()
                            {
                                matches.push((
                                    first,
                                    second,
                                    reverse_first,
                                    reverse_second,
                                    merged,
                                ));
                            }
                        }
                    }
                }
            }
        }
        if matches.len() != 1 {
            return chains;
        }
        let (first, second, _, _, merged) = matches.remove(0);
        if std::env::var_os("MT_CURVED_SSI_TRACE").is_some() {
            eprintln!(
                "SSI_OVERLAP_SPLICE before={} first={first} second={second} result_points={}",
                chains.len(),
                merged.len()
            );
        }
        for index in [first.max(second), first.min(second)] {
            chains.remove(index);
        }
        chains.push(PolylineCurve(merged));
    }
}

/// Traversal direction relative to the ordered carrier normals.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum BranchDirection {
    Forward,
    Reverse,
}

/// A corrected leader and its orientation evidence. The direction is
/// determined from the same UV witnesses that certified the intersection,
/// rather than solving a new, unhinted inverse at the leader midpoint.
pub(super) struct ProjectedIntersection<S> {
    curve: IntersectionCurve<Polyline, S, S>,
    direction: Result<BranchDirection, IntersectionOrientationFailure>,
}

impl<S> ProjectedIntersection<S> {
    pub(super) const fn leader(&self) -> &Polyline { self.curve.leader() }

    pub(super) fn oriented(
        mut self,
        mut raw: Polyline,
    ) -> Result<(Polyline, IntersectionCurve<Polyline, S, S>), IntersectionOrientationFailure>
    where
        S: Clone,
    {
        if self.direction? == BranchDirection::Reverse {
            raw.invert();
            self.curve.invert();
        }
        Ok((raw, self.curve))
    }
}

/// A regular transverse intersection has an oriented tangent n1 × n0.
/// Compare the witnessed tangent to each nonzero incident chord. Ignore
/// numerically unresolved samples (e.g. at a singular endpoint), but never
/// label a branch whose reliable signs disagree or which has no regular
/// orientation evidence.
fn branch_direction(
    polyline: &Polyline,
    tangents: &[Vector3],
    tolerances: BooleanTolerance,
) -> Result<BranchDirection, IntersectionOrientationFailure> {
    if polyline.len() != tangents.len() {
        return Err(IntersectionOrientationFailure::InvalidEvidence);
    }
    let mut direction = None::<(BranchDirection, IntersectionOrientationWitness)>;
    for (segment, (points, directions)) in polyline.windows(2).zip(tangents.windows(2)).enumerate()
    {
        let chord = points[1] - points[0];
        let length = chord.magnitude();
        if !length.is_finite() {
            return Err(IntersectionOrientationFailure::InvalidEvidence);
        }
        if length <= tolerances.length {
            continue;
        }
        for &tangent in directions {
            let alignment = (chord / length).dot(tangent);
            if !alignment.is_finite() || alignment.abs() <= tolerances.angular {
                continue;
            }
            let candidate = if alignment > 0.0 {
                BranchDirection::Forward
            } else {
                BranchDirection::Reverse
            };
            let witness = IntersectionOrientationWitness {
                segment,
                endpoints: [points[0], points[1]],
                alignment,
            };
            if let Some((known, first)) = direction {
                if known != candidate {
                    return Err(IntersectionOrientationFailure::Inconsistent {
                        first,
                        opposite: witness,
                    });
                }
            } else {
                direction = Some((candidate, witness));
            }
        }
    }
    direction
        .map(|(direction, _)| direction)
        .ok_or(IntersectionOrientationFailure::NoReliableTangent)
}

/// A surface tessellation error is not an intersection displacement error.
/// The intersection of two shallowly crossing approximations can move by
/// considerably more than either surface's mesh tolerance. Permit that
/// amplified correction only within a local guide neighborhood and the
/// two witnessed carrier-normal error slabs (plus the tangent slab).
///
/// This is a branch-discovery test, not the exact incidence certificate:
/// callers must independently verify that both carrier evaluations agree.
fn mesh_seed_correction<S>(
    surfaces: [&S; 2],
    seed: Point3,
    candidate: Point3,
    uv: [Point2; 2],
    local_span: f64,
    tolerances: BooleanTolerance,
) -> bool
where
    S: ParametricSurface3D + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let displacement = candidate - seed;
    let distance = displacement.magnitude();
    let mesh_error = tolerances.mesh_seed;
    if distance <= mesh_error {
        return true;
    }
    // A very ill-conditioned near-tangent pair can have a remote
    // intersection despite overlapping surface error tubes. A correction
    // outside the guide's adjacent segment scale cannot be assigned to
    // this local branch just from the two carrier residuals.
    if !distance.is_finite() || !local_span.is_finite() || distance > mesh_error + local_span {
        return false;
    }
    let mut normals = [0, 1].map(|i| surfaces[i].normal(uv[i].x, uv[i].y));
    for normal in &mut normals {
        let magnitude = normal.magnitude();
        if !magnitude.is_finite() || magnitude <= 0.0 {
            return false;
        }
        *normal /= magnitude;
    }
    let cross = normals[0].cross(normals[1]);
    let transverse = cross.magnitude();
    if !transverse.is_finite() || transverse <= tolerances.angular {
        return false;
    }
    let tangent = cross / transverse;
    if displacement.dot(tangent).abs() > mesh_error
        || normals.iter().any(|&normal| {
            let residual = displacement.dot(normal).abs();
            !residual.is_finite() || residual > mesh_error
        })
    {
        return false;
    }
    // The local normal slabs provide the condition-aware spatial
    // envelope, but actual curved surfaces need not follow their tangent
    // planes. Independently confirm the seed was within the original
    // surface tessellation allowance on BOTH carriers, using the local
    // witnessed chart as the inverse-search hint.
    surfaces.iter().zip(uv).all(|(surface, parameter)| {
        surface
            .search_nearest_parameter(seed, Some((parameter.x, parameter.y)), 100)
            .is_some_and(|(u, v)| surface.evaluate(u, v).distance(seed) <= mesh_error)
    })
}

/// Re-sample a raw interference polyline onto both surfaces, returning a
/// cleaned polyline intersection curve. Mirrors 0.3.2
/// `IntersectionCurveWithParameters::try_new`, keeping only the 3D leader.
fn build_intersection_curve<S>(
    surface0: S,
    surface1: S,
    poly: Polyline,
    tolerances: BooleanTolerance,
) -> Result<ProjectedIntersection<S>, IntersectionProjectionFailure>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let ic = IntersectionCurve::new(surface0.clone(), surface1.clone(), poly);
    let raw = ic.leader().clone();
    let len = raw.len();
    if len < 2 {
        return Err(IntersectionProjectionFailure::InsufficientSamples);
    }
    let independent_projection = |point: Point3, hints: Option<((f64, f64), (f64, f64))>| {
        let (hint0, hint1) = hints.map_or((None, None), |(a, b)| (Some(a), Some(b)));
        let p0 = ic
            .surface0()
            .search_parameter(point, hint0, 100)
            .or_else(|| ic.surface0().search_nearest_parameter(point, hint0, 100))?;
        let p1 = ic
            .surface1()
            .search_parameter(point, hint1, 100)
            .or_else(|| ic.surface1().search_nearest_parameter(point, hint1, 100))?;
        let q0 = ic.surface0().evaluate(p0.0, p0.1);
        let q1 = ic.surface1().evaluate(p1.0, p1.1);
        Some((q0.midpoint(q1), p0.into(), p1.into()))
    };
    // The original rescanning algorithm discarded the exact UV solution at
    // every sampled SSI vertex. On NURBS supports this makes the *next* point
    // redo two global 50x50 parameter preselections, before a 4-variable solve.
    // Continue the same intersection branch using the previously certified UVs
    // as Newton hints. Fall back to the existing global solver if local
    // continuation cannot prove exact incidence near the sampled leader.
    let mut prior = None::<((f64, f64), (f64, f64))>;
    let mut polyline = PolylineCurve(Vec::with_capacity(len));
    let mut tangents = Vec::with_capacity(len);
    let mut witnesses = Vec::with_capacity(len);
    let support_tol = tolerances.surface_support_residual();
    let mut first_witness = None::<(Point3, Point2, Point2)>;
    for index in 0..len {
        let parameter = index
            .to_f64()
            .ok_or(IntersectionProjectionFailure::InvalidParameter { sample: index })?;
        let point = raw[index];
        let local_span = [
            index.checked_sub(1).map(|i| point.distance(raw[i])),
            raw.get(index + 1).map(|next| point.distance(next)),
        ]
        .into_iter()
        .flatten()
        .fold(0.0_f64, f64::max);
        if index == len - 1 && raw[0].distance(point) <= tolerances.length {
            let (first, uv0, uv1) =
                first_witness.ok_or(IntersectionProjectionFailure::InsufficientSamples)?;
            if !mesh_seed_correction(
                [ic.surface0(), ic.surface1()],
                point,
                first,
                [uv0, uv1],
                local_span,
                tolerances,
            ) {
                return Err(IntersectionProjectionFailure::UnresolvedSample {
                    sample: index,
                    seed: point,
                });
            }
            polyline.push(first);
            tangents.push(tangents[0]);
            witnesses.push(IntersectionSeedWitness {
                point: first,
                uv: [uv0, uv1],
            });
            break;
        }
        let tangent = ic.leader().derivative(parameter);
        // A solver may converge to a different turn of a periodic carrier,
        // or return a stationary point where two disjoint surfaces have
        // different nearest points. Validate the returned UV witness once
        // and reuse it for continuation. Never discard the witness and try
        // a second unhinted global inverse just to validate the 3-D point.
        let valid = |&(candidate, uv0, uv1): &(Point3, Point2, Point2)| {
            let a = ic.surface0().evaluate(uv0.x, uv0.y);
            let b = ic.surface1().evaluate(uv1.x, uv1.y);
            a.distance(b) <= support_tol
                && a.distance(candidate) <= support_tol
                && b.distance(candidate) <= support_tol
                && mesh_seed_correction(
                    [ic.surface0(), ic.surface1()],
                    point,
                    candidate,
                    [uv0, uv1],
                    local_span,
                    tolerances,
                )
        };
        // A mesh chord can be nearly normal to the true intersection,
        // especially between adjacent triangle intersections separated
        // by less than the tessellation error. Prefer the already
        // witnessed exact tangent for the local slicing-plane corrector.
        // Normalize the plane normal so the Newton system does not become
        // artificially ill-conditioned as the mesh chord gets shorter.
        let correct_in_plane = |normal: Vector3, minimum: f64| {
            let length = normal.magnitude();
            if !length.is_finite() || length <= minimum {
                return None;
            }
            let (uv0, uv1) = prior?;
            ic.search_intersection_in_plane(point, normal / length, Some(uv0), Some(uv1), 100)
                .filter(valid)
        };
        let continuation = tangents
            .last()
            .copied()
            .and_then(|normal| correct_in_plane(normal, tolerances.angular))
            .or_else(|| correct_in_plane(tangent, tolerances.length));
        let (q, uv0, uv1) = continuation
            .or_else(|| {
                prior
                    .and_then(|(a, b)| ic.search_nearest_point(point, Some(a), Some(b), 100))
                    .filter(valid)
            })
            .or_else(|| {
                prior
                    .and_then(|hints| independent_projection(point, Some(hints)))
                    .filter(valid)
            })
            .or_else(|| {
                ic.search_nearest_point(point, None, None, 100)
                    .filter(valid)
            })
            .or_else(|| ic.search_triple(parameter, 100).filter(valid))
            .or_else(|| independent_projection(point, None).filter(valid))
            .ok_or(IntersectionProjectionFailure::UnresolvedSample {
                sample: index,
                seed: point,
            })?;
        if index == 0 {
            first_witness = Some((q, uv0, uv1));
        }
        prior = Some(((uv0.x, uv0.y), (uv1.x, uv1.y)));
        let normal0 = ic.surface0().normal(uv0.x, uv0.y);
        let normal1 = ic.surface1().normal(uv1.x, uv1.y);
        tangents.push(normal1.cross(normal0));
        witnesses.push(IntersectionSeedWitness {
            point: q,
            uv: [uv0, uv1],
        });
        polyline.push(q);
    }
    let direction = branch_direction(&polyline, &tangents, tolerances);
    Ok(ProjectedIntersection {
        curve: IntersectionCurve::new(surface0, surface1, polyline).with_seed_guide(
            IntersectionSeedGuide::new(witnesses, tolerances.mesh_seed, support_tol),
        ),
        direction,
    })
}

pub(super) type IntersectionTuple<S> = (Polyline, ProjectedIntersection<S>);

/// Marching intersection curves between two trimmed surfaces, keyed by their
/// tessellated polygon meshes. Returns, per intersection branch, the raw
/// interference polyline and the corrected intersection with local orientation evidence.
pub(super) fn intersection_curves<S>(
    surface0: &S,
    polygon0: &PolygonMesh,
    surface1: &S,
    polygon1: &PolygonMesh,
    tolerances: BooleanTolerance,
    certified_planes: (Option<Plane>, Option<Plane>),
) -> Result<Vec<IntersectionTuple<S>>, SurfaceIntersectionFailure>
where
    S: ParametricSurface3D
        + Clone
        + SearchParameter<SurfaceParameter, Point = Point3>
        + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    if let (Some(plane0), Some(plane1)) = certified_planes
        && let Some(exact_linear_branches) =
            analytic::planar_intersection(plane0, polygon0, plane1, polygon1)
    {
        // The supporting line is algebraically determined, but its finite
        // endpoints still come from the existing trim mesh. If projecting the
        // resulting leader onto either parametric chart fails, use the general
        // SSI path rather than turning a fast-path miss into a Boolean failure.
        let exact_curves = exact_linear_branches
            .into_iter()
            .map(|polyline| {
                let curve = build_intersection_curve(
                    surface0.clone(),
                    surface1.clone(),
                    polyline.clone(),
                    tolerances,
                )
                .ok()?;
                (curve.leader().len() == polyline.len()).then_some((polyline, curve))
            })
            .collect::<Option<Vec<_>>>();
        if let Some(exact_curves) = exact_curves {
            return Ok(exact_curves);
        }
    }
    let interferences = polygon0.extract_interference(polygon1);
    let stitch_tolerance =
        DEFAULT_NUMERICAL_TOLERANCES.boolean_fragment_stitch_scale * tolerances.length;
    let polylines = remove_redundant_interference_strands(
        construct_polylines(&interferences),
        tolerances.length,
    );
    let polylines = stitch_nearby_polylines(polylines, stitch_tolerance)
        .ok_or(SurfaceIntersectionFailure::MeshChainStitching)?;
    // Mesh intersections are seeds, not certified incidences. Project all
    // fragments onto both exact surfaces before attempting cross-gap joins.
    // Keep kernel-precision verification strict; only the mesh seed may move
    // up to the underlying discretization error.
    let support_tol = tolerances.surface_support_residual();
    let exact_fragments = polylines
        .into_iter()
        .filter(|raw| raw.len() >= 2)
        .enumerate()
        .map(|(fragment, raw)| {
            let recovered =
                build_intersection_curve(surface0.clone(), surface1.clone(), raw, tolerances)
                    .map_err(|source| SurfaceIntersectionFailure::FragmentProjection {
                        fragment,
                        source,
                    })?;
            Ok(recovered.leader().clone())
        })
        .collect::<Result<Vec<_>, SurfaceIntersectionFailure>>()?;
    // This pass repairs numerical fragmentation introduced by tessellation.
    // Its admission envelope is an explicit kernel-precision bound rather than
    // a threshold derived from the user-facing modeling-error budget.
    let validation_tolerance = tolerances.fragment_residual();
    let polylines = stitch_validated_linear_intersection_fragments(
        exact_fragments,
        surface0,
        polygon0,
        surface1,
        polygon1,
        validation_tolerance,
        support_tol,
    );
    let polylines =
        stitch_validated_curved_intersection_fragments(polylines, surface0, surface1, tolerances);
    let polylines =
        stitch_overlapping_intersection_fragments(polylines, surface0, surface1, tolerances);
    polylines
        .into_iter()
        // Mesh interference can contain isolated point contacts. They do not
        // define a one-dimensional trim and therefore cannot divide either
        // face. Keep real intersection branches strict, but discard these
        // zero-dimensional artifacts instead of letting one make the whole
        // Boolean look like an SSI failure.
        .filter(|polyline| polyline.len() >= 2)
        .enumerate()
        .map(|(branch, polyline)| {
            let curve = build_intersection_curve(
                surface0.clone(),
                surface1.clone(),
                polyline.clone(),
                tolerances,
            )
            .map_err(|source| SurfaceIntersectionFailure::BranchProjection { branch, source })?;
            Ok((polyline, curve))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_modeling::Surface;

    fn xy_mesh(x0: f64, x1: f64) -> PolygonMesh {
        PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(x0, -1.0, 0.0),
                    Point3::new(x1, -1.0, 0.0),
                    Point3::new(x1, 1.0, 0.0),
                    Point3::new(x0, 1.0, 0.0),
                ],
                ..Default::default()
            },
            Faces::from_iter(vec![[0, 1, 2], [0, 2, 3]]),
        )
        .expect("fixture mesh is valid")
    }

    fn disconnected_xy_mesh(gap: f64) -> PolygonMesh {
        PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(-1.0, -1.0, 0.0),
                    Point3::new(0.0, -1.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                    Point3::new(-1.0, 1.0, 0.0),
                    Point3::new(gap, -1.0, 0.0),
                    Point3::new(2.0, -1.0, 0.0),
                    Point3::new(2.0, 1.0, 0.0),
                    Point3::new(gap, 1.0, 0.0),
                ],
                ..Default::default()
            },
            Faces::from_iter(vec![[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7]]),
        )
        .expect("fixture mesh is valid")
    }

    fn zx_mesh(x0: f64, x1: f64) -> PolygonMesh {
        PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(x0, 0.0, -1.0),
                    Point3::new(x1, 0.0, -1.0),
                    Point3::new(x1, 0.0, 1.0),
                    Point3::new(x0, 0.0, 1.0),
                ],
                ..Default::default()
            },
            Faces::from_iter(vec![[0, 1, 2], [0, 2, 3]]),
        )
        .expect("fixture mesh is valid")
    }

    #[test]
    fn point_support_residual_respects_sub_epsilon_boolean_precision() {
        let plane = Plane::xy();
        let near_but_distinct = Point3::new(0.25, 0.5, 5.0e-7);
        let tight = BooleanTolerance::new(1.0e-8);
        let loose = BooleanTolerance::new(1.0e-6);
        assert!(
            !point_is_on_surface(
                &plane,
                near_but_distinct,
                tight.surface_support_residual(),
                &mut None
            ),
            "a tight operation must reject off-surface candidates"
        );
        assert!(
            point_is_on_surface(
                &plane,
                near_but_distinct,
                loose.surface_support_residual(),
                &mut None
            ),
            "a wider operation may admit nearby candidates"
        );
    }

    #[test]
    fn certified_planar_dispatch_builds_an_actual_intersection_curve() {
        let plane0 = Plane::xy();
        let plane1 = Plane::zx();
        let s0 = Surface::Plane(plane0);
        let s1 = Surface::Plane(plane1);
        let net0 = s0.try_into_homogeneous_bspline_surface();
        let net1 = s1.try_into_homogeneous_bspline_surface();
        let carrier0 = certified_plane(&s0, net0.as_ref());
        let carrier1 = certified_plane(&s1, net1.as_ref());
        let curves = intersection_curves(
            &s0,
            &disconnected_xy_mesh(0.01),
            &s1,
            &zx_mesh(-1.0, 1.0),
            BooleanTolerance::new(1.0e-5),
            (carrier0, carrier1),
        )
        .expect("certified transverse planes can be intersected without mesh SSI");
        assert_eq!(curves.len(), 2, "distinct trimmed regions stay distinct");
        for (polyline, exact_curve) in curves {
            assert_eq!(polyline.len(), 2);
            for point in exact_curve.leader() {
                assert!(point.y.abs() < 1.0e-8 && point.z.abs() < 1.0e-8);
            }
        }
    }

    #[test]
    fn meshed_ssi_fragments_project_to_exact_surfaces_before_bridge_validation() {
        let surface0 = Plane::xy();
        let surface1 = Plane::zx();
        let raw = [
            PolylineCurve(vec![
                Point3::new(-0.5, 0.0, 0.0),
                Point3::new(-0.25, 2.0e-5, -1.5e-5),
                Point3::new(-0.0002, 2.0e-5, -1.5e-5),
            ]),
            PolylineCurve(vec![
                Point3::new(0.0002, 2.0e-5, -1.5e-5),
                Point3::new(0.25, 1.8e-5, -1.7e-5),
                Point3::new(0.5, 0.0, 0.0),
            ]),
        ];
        let projected = raw
            .iter()
            .map(|poly| {
                build_intersection_curve(
                    surface0,
                    surface1,
                    poly.clone(),
                    BooleanTolerance::new(1.0e-6),
                )
                .expect("planes have an exact common line")
                .leader()
                .clone()
            })
            .collect::<Vec<_>>();
        for poly in &projected {
            assert!(
                poly.iter()
                    .all(|point| point.y.abs() < 4.0e-6 && point.z.abs() < 4.0e-6)
            );
        }
        let stitched = stitch_validated_linear_intersection_fragments(
            projected,
            &surface0,
            &xy_mesh(-1.0, 1.0),
            &surface1,
            &zx_mesh(-1.0, 1.0),
            4.0e-6,
            4.0e-6,
        );
        assert_eq!(
            stitched.len(),
            1,
            "corrected samples permit exact line joining"
        );
    }

    #[test]
    fn curved_intersection_bridge_retains_exact_circular_arc_samples() {
        // A plane intersects this rational quadratic cylinder in a true
        // circular arc: its gap MUST be filled by curved, not chordal points.
        let half = std::f64::consts::FRAC_PI_4;
        let weight = half.cos();
        let controls = [
            Vector4::new(1.0, 0.0, -1.0, 1.0),
            Vector4::new(weight, weight, -weight, weight),
            Vector4::new(0.0, 1.0, -1.0, 1.0),
        ];
        let net = controls
            .into_iter()
            .map(|p| vec![p, Vector4::new(p.x, p.y, -p.z, p.w)])
            .collect::<Vec<_>>();
        let cylinder = Surface::NurbsSurface(NurbsSurface::new(BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(2), KnotVector::bezier_knot(1)),
            net,
        )));
        let plane = Surface::Plane(Plane::xy());
        for theta in [0.2_f64, 0.28, 0.288, 0.37] {
            let p = Point3::new(theta.cos(), theta.sin(), 0.0);
            let uv = cylinder.search_nearest_parameter(p, None, 100).unwrap();
            assert!(
                cylinder.evaluate(uv.0, uv.1).distance(p) < 1.0e-7,
                "test arc samples must lie on the exact cylinder"
            );
        }
        let on_circle = |theta: f64| Point3::new(theta.cos(), theta.sin(), 0.0);
        let a = PolylineCurve(vec![on_circle(0.20), on_circle(0.24), on_circle(0.28)]);
        let b = PolylineCurve(vec![on_circle(0.288), on_circle(0.33), on_circle(0.37)]);
        let corrected = corrected_curved_fragment_bridge(
            &a,
            false,
            &b,
            true,
            &plane,
            &cylinder,
            BooleanTolerance::new(1.0e-6),
        )
        .expect("two exact intersecting surfaces admit continuous curved gap");
        assert!(corrected.len() >= 3);
        assert_eq!(corrected[0], a.back());
        assert_eq!(*corrected.last().unwrap(), b.front());
        let middle = corrected[corrected.len() / 2];
        assert!((f64::mul_add(middle.y, middle.y, middle.x * middle.x) - 1.0).abs() < 1e-6);
        // Chord midpoint would be strictly inside the circle.
        let chord_mid = a.back().midpoint(b.front());
        assert!(middle.distance(chord_mid) > 1e-6);
        let stitched = stitch_validated_curved_intersection_fragments(
            vec![a, b],
            &plane,
            &cylinder,
            BooleanTolerance::new(1.0e-6),
        );
        assert_eq!(stitched.len(), 1);
        assert!(stitched[0].len() > 6);
    }

    #[test]
    fn overlapping_exact_curved_fragments_splice_without_retracing() {
        let plane = Plane::xy();
        let cylinder = Plane::zx();
        let left = PolylineCurve(vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.005, 0.0, 0.0),
            Point3::new(0.009, 0.0, 0.0),
            Point3::new(0.012, 0.0, 0.0),
        ]);
        let right = PolylineCurve(vec![
            Point3::new(0.008, 0.0, 0.0),
            Point3::new(0.011, 0.0, 0.0),
            Point3::new(0.016, 0.0, 0.0),
            Point3::new(0.025, 0.0, 0.0),
        ]);
        let result = stitch_overlapping_intersection_fragments(
            vec![left, right],
            &plane,
            &cylinder,
            BooleanTolerance::new(1.0e-6),
        );
        assert_eq!(result.len(), 1);
        assert_eq!(result[0].front(), Point3::new(0.0, 0.0, 0.0));
        assert_eq!(result[0].back(), Point3::new(0.025, 0.0, 0.0));
        assert!(result[0].windows(2).all(|s| s[1].x > s[0].x));
    }

    #[test]
    fn overlapping_splice_refuses_transverse_crossings() {
        let plane = Plane::xy();
        let second = Plane::zx();
        let left = PolylineCurve(vec![
            Point3::new(-0.01, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.01, 0.0, 0.0),
        ]);
        let crossing = PolylineCurve(vec![
            Point3::new(0.0, -0.01, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.01, 0.0),
        ]);
        let result = stitch_overlapping_intersection_fragments(
            vec![left, crossing],
            &plane,
            &second,
            BooleanTolerance::new(1.0e-6),
        );
        assert_eq!(result.len(), 2);
    }

    #[test]
    fn curved_intersection_bridge_rejects_diverging_fragments() {
        let plane = Plane::xy();
        let transverse = Plane::zx();
        let a = PolylineCurve(vec![
            Point3::new(-0.05, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
        ]);
        // Endpoint touches the analytic intersection but the fragment
        // diverges along a different direction: no continuation allowed.
        let b = PolylineCurve(vec![
            Point3::new(0.003, 0.0, 0.0),
            Point3::new(0.004, 0.01, 0.0),
        ]);
        assert!(
            corrected_curved_fragment_bridge(
                &a,
                false,
                &b,
                true,
                &plane,
                &transverse,
                BooleanTolerance::new(1.0e-6)
            )
            .is_none()
        );
    }

    #[test]
    fn exact_tangent_continuation_preserves_progress_under_dense_normal_mesh_noise()
    -> anyhow::Result<()> {
        let tolerance = BooleanTolerance::new(1.0e-6);
        // The chord directions are almost perpendicular to the actual
        // intersection because tessellation noise exceeds point spacing.
        // The true intersection is the X axis and its station is known.
        let raw = PolylineCurve(
            (0..=50)
                .map(|i| {
                    let x = f64::from(i) * 2.0e-5;
                    let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
                    Point3::new(x, sign * 2.0e-4, sign * 3.0e-4)
                })
                .collect(),
        );
        let recovered = build_intersection_curve(Plane::xy(), Plane::zx(), raw, tolerance)?;
        assert!(recovered.direction.is_ok());
        let mut last = -1.0;
        for (i, &point) in recovered.leader().iter().enumerate() {
            let station = i.to_f64().expect("test index") * 2.0e-5;
            assert!(point.x > last);
            assert!((point.x - station).abs() <= tolerance.surface_support_residual());
            assert!(point.y.abs() <= tolerance.surface_support_residual());
            assert!(point.z.abs() <= tolerance.surface_support_residual());
            last = point.x;
        }
        Ok(())
    }

    #[test]
    fn shallow_crossing_amplifies_surface_mesh_error_without_losing_local_branch()
    -> anyhow::Result<()> {
        let base = Plane::xy();
        let tilted = Plane::new(
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.1),
            Point3::new(0.0, 1.0, 0.0),
        );
        let tolerance = BooleanTolerance::new(1.0e-6);
        // Both approximate carriers are within the mesh budget, but
        // their exact intersection is five mesh tolerances from the seed.
        // The raw trace still locates the local intersection unambiguously.
        let raw = PolylineCurve(vec![
            Point3::new(0.005, -0.02, 0.0),
            Point3::new(0.005, 0.0, 0.0),
            Point3::new(0.005, 0.02, 0.0),
        ]);
        let recovered = build_intersection_curve(base, tilted, raw, tolerance)?;
        for point in recovered.leader() {
            assert!(point.x.abs() <= tolerance.surface_support_residual());
            assert!(point.z.abs() <= tolerance.surface_support_residual());
        }
        assert!(recovered.direction.is_ok());

        // Two error tubes can overlap far from a nearly tangent actual
        // intersection. A tiny local guide segment is not evidence for
        // jumping half a millimeter (or more) to a remote branch.
        let shallow = Plane::new(
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.001),
            Point3::new(0.0, 1.0, 0.0),
        );
        let remote = PolylineCurve(vec![
            Point3::new(0.5, -0.005, 0.0),
            Point3::new(0.5, 0.005, 0.0),
        ]);
        assert!(matches!(
            build_intersection_curve(base, shallow, remote, tolerance),
            Err(IntersectionProjectionFailure::UnresolvedSample { .. })
        ));
        Ok(())
    }

    #[test]
    fn screw_cone_interference_seed_can_require_amplified_correction() -> anyhow::Result<()> {
        use monstertruck_geometry::rational_screw::{
            RationalScrewMotion, ScrewMeridianCarrier, intersect_screw_meridian_carrier,
        };

        // This is the concrete seed and carrier geometry from the generic
        // Boolean of the authored split-ring antenna's isolated stock.
        let seed = Point3::new(2.4698213952661727, 1.8197770729137819, 4.8178341414779355);
        let origin = Point3::origin();
        let axis = Vector3::unit_z();
        let radial = -Vector3::unit_x();
        let motion =
            RationalScrewMotion::new(origin, axis, -6.25 * std::f64::consts::TAU, -5.0, 50)
                .ok_or_else(|| anyhow::anyhow!("valid screw"))?;
        let section = [[2.6669873, 8.904748580499398], [3.1, 9.154748579406922]];
        let carrier = ScrewMeridianCarrier {
            start: [2.65, 4.4],
            end: [3.1, 4.85],
        };
        let profile = BsplineCurve::new(
            KnotVector::bezier_knot(1),
            section
                .iter()
                .map(|&[r, z]| (origin + radial * r + axis * z).to_homogeneous())
                .collect(),
        )?;
        let screw = motion
            .surface(&profile)
            .ok_or_else(|| anyhow::anyhow!("screw chart"))?;
        let cone = RevolutionSurface::by_revolution(
            Line(
                Point3::new(carrier.start[0], 0.0, carrier.start[1]),
                Point3::new(carrier.end[0], 0.0, carrier.end[1]),
            ),
            origin,
            axis,
        );
        let cone = NurbsSurface::new(
            cone.try_into_homogeneous_bspline_surface()
                .ok_or_else(|| anyhow::anyhow!("cone chart"))?,
        );
        let exact = intersect_screw_meridian_carrier(motion, radial, section, carrier)
            .ok_or_else(|| anyhow::anyhow!("exact finite intersection"))?;
        let progress = std::f64::consts::PI - seed.y.atan2(seed.x) + 5.0 * std::f64::consts::TAU;
        let t = motion
            .parameter_at_azimuth(progress)
            .ok_or_else(|| anyhow::anyhow!("witnessed azimuth"))?;
        let exact_seed = exact.curve.evaluate(t);
        let tolerance = BooleanTolerance::new(1.0e-6);
        assert!(seed.distance(exact_seed) > tolerance.mesh_seed);
        let raw = PolylineCurve(vec![
            exact.curve.evaluate(t - 0.0002),
            seed,
            exact.curve.evaluate(t + 0.0002),
        ]);
        let recovered = build_intersection_curve(cone, screw, raw, tolerance)?;
        for (&point, hint) in recovered.leader().iter().zip([t - 0.0002, t, t + 0.0002]) {
            let parameter = exact
                .curve
                .search_nearest_parameter(point, Some(hint), 100)
                .ok_or_else(|| anyhow::anyhow!("exact branch witness"))?;
            assert!(
                exact.curve.evaluate(parameter).distance(point)
                    <= tolerance.surface_support_residual()
            );
        }
        assert!(recovered.direction.is_ok());
        Ok(())
    }

    #[test]
    fn intersection_orientation_uses_projected_carrier_witnesses() -> anyhow::Result<()> {
        let start = Point3::new(0.0, -1.0, 0.0);
        let end = Point3::new(0.0, 1.0, 0.0);
        let tolerance = BooleanTolerance::new(1.0e-6);
        let mut normalized = Vec::new();
        for points in [vec![start, end], vec![end, start]] {
            let raw = PolylineCurve(points);
            let projected =
                build_intersection_curve(Plane::xy(), Plane::yz(), raw.clone(), tolerance)?;
            let (raw, oriented) = projected.oriented(raw)?;
            assert_eq!(oriented.leader().0, raw.0);
            normalized.push(raw.0);
        }
        assert_eq!(normalized[0], normalized[1]);

        // Coincident planes may have common points but cannot supply an
        // oriented transverse interface.
        let raw = PolylineCurve(vec![start, end]);
        let projected = build_intersection_curve(Plane::xy(), Plane::xy(), raw.clone(), tolerance)?;
        assert!(matches!(
            projected.oriented(raw),
            Err(IntersectionOrientationFailure::NoReliableTangent)
        ));
        Ok(())
    }

    #[test]
    fn intersection_projection_rejects_disjoint_carriers_and_remote_branches() {
        let base = Plane::xy();
        let disjoint = Plane::new(
            Point3::new(0.0, 0.0, 0.1),
            Point3::new(1.0, 0.0, 0.1),
            Point3::new(0.0, 1.0, 0.1),
        );
        let raw = PolylineCurve(vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)]);
        let tol = BooleanTolerance::new(1.0e-6);
        assert!(matches!(
            build_intersection_curve(base, disjoint, raw.clone(), tol),
            Err(IntersectionProjectionFailure::UnresolvedSample { sample: 0, .. })
        ));
        let remote = Plane::new(
            Point3::new(0.0, 0.1, 0.0),
            Point3::new(1.0, 0.1, 0.0),
            Point3::new(0.0, 0.1, 1.0),
        );
        assert!(matches!(
            build_intersection_curve(base, remote, raw, tol),
            Err(IntersectionProjectionFailure::UnresolvedSample { sample: 0, .. })
        ));
    }

    #[test]
    fn intersection_leader_keeps_multi_turn_screw_branch_through_cylinder_seams()
    -> anyhow::Result<()> {
        use monstertruck_geometry::rational_screw::RationalScrewMotion;

        let origin = Point3::origin();
        let axis = Vector3::unit_z();
        let profile = BsplineCurve::new(
            KnotVector::bezier_knot(1),
            vec![
                Point3::new(0.9, 0.0, 0.0).to_homogeneous(),
                Point3::new(1.1, 0.0, 0.2).to_homogeneous() * 0.7,
            ],
        )?;
        let cylinder = RevolutionSurface::by_revolution(
            Line(Point3::new(1.0, 0.0, -0.5), Point3::new(1.0, 0.0, 5.5)),
            origin,
            axis,
        );
        let cylinder = NurbsSurface::new(
            cylinder
                .try_into_homogeneous_bspline_surface()
                .ok_or_else(|| anyhow::anyhow!("exact cylindrical chart"))?,
        );
        let tolerance = BooleanTolerance::new(1.0e-6);
        for sign in [-1.0, 1.0] {
            let motion = RationalScrewMotion::new(
                origin,
                axis,
                sign * 6.25 * std::f64::consts::TAU,
                5.0,
                50,
            )
            .ok_or_else(|| anyhow::anyhow!("regular multi-turn motion"))?;
            let strip = motion
                .surface(&profile)
                .ok_or_else(|| anyhow::anyhow!("authored screw surface"))?;
            // Radius 1 cuts the straight section at its physical midpoint,
            // regardless of the unequal section weights. Its path is the
            // independently constructed exact rational intersection curve.
            let expected = motion
                .curve(Point3::new(1.0, 0.0, 0.1))
                .ok_or_else(|| anyhow::anyhow!("exact intersection"))?;
            let parameters = (0..=200)
                .map(|i| 0.98f64.mul_add(f64::from(i) / 200.0, 0.01))
                .collect::<Vec<_>>();
            let raw = PolylineCurve(
                parameters
                    .iter()
                    .map(|&t| {
                        let p = expected.evaluate(t);
                        p + Vector3::new(p.x, p.y, 0.0) * 2.0e-5 + axis * 1.0e-5
                    })
                    .collect(),
            );
            let recovered =
                build_intersection_curve(strip, cylinder.clone(), raw.clone(), tolerance)?;
            assert_eq!(recovered.leader().len(), raw.len());
            assert!(
                recovered.direction.is_ok(),
                "regular screw/cylinder crossing"
            );
            let mut previous = 0.0;
            for ((&t, &seed), &point) in parameters
                .iter()
                .zip(raw.iter())
                .zip(recovered.leader().iter())
            {
                let parameter = expected
                    .search_nearest_parameter(point, Some(t), 100)
                    .ok_or_else(|| anyhow::anyhow!("intersection branch projection"))?;
                assert!(
                    parameter > previous,
                    "intersection must advance through all turns"
                );
                assert!(
                    expected.evaluate(parameter).distance(point)
                        <= tolerance.surface_support_residual()
                );
                assert!(point.distance(seed) <= tolerance.mesh_seed);
                previous = parameter;
            }
            for (i, ts) in parameters.windows(2).enumerate() {
                let t = f64::midpoint(ts[0], ts[1]);
                let leader_t = i.to_f64().expect("test index") + 0.5;
                let point = recovered.curve.evaluate(leader_t);
                let exact_t = expected
                    .search_nearest_parameter(point, Some(t), 100)
                    .ok_or_else(|| anyhow::anyhow!("continued exact branch"))?;
                assert!(
                    expected.evaluate(exact_t).distance(point)
                        <= tolerance.surface_support_residual()
                );
                assert!(
                    exact_t >= ts[0] && exact_t <= ts[1],
                    "the evaluated point stays on the local turn"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn intersection_leader_continuation_certifies_dense_transverse_planes() {
        let leader = PolylineCurve(
            (0..=100)
                .map(|i| {
                    let x = -0.5 + f64::from(i) / 100.0;
                    Point3::new(x, 0.0, 0.0)
                })
                .collect(),
        );
        let recovered = build_intersection_curve(
            Plane::xy(),
            Plane::zx(),
            leader,
            BooleanTolerance::new(1.0e-6),
        )
        .expect("transverse planes share an exact line");
        assert_eq!(recovered.leader().len(), 101);
        for (i, point) in recovered.leader().iter().enumerate() {
            assert!(
                (point.x
                    - (-0.5
                        + monstertruck_core::scalar::exact_usize_to_f64(i)
                            .expect("fixture integer is exactly representable")
                            / 100.0))
                    .abs()
                    < 1.0e-6
            );
            assert!(point.y.abs() < 1.0e-6);
            assert!(point.z.abs() < 1.0e-6);
        }
    }

    #[test]
    fn validated_linear_stitch_skips_tiny_endpoint_segments() {
        let tolerance = 4.0e-6;
        let gap = 5.0e-5;
        let fragments = vec![
            PolylineCurve(vec![
                Point3::new(-0.5, 0.0, 0.0),
                Point3::new(-2.0e-6, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            ]),
            PolylineCurve(vec![
                Point3::new(gap, 0.0, 0.0),
                Point3::new(gap + 2.0e-6, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ]),
        ];
        let stitched = stitch_validated_linear_intersection_fragments(
            fragments,
            &Plane::xy(),
            &xy_mesh(-1.0, 2.0),
            &Plane::zx(),
            &zx_mesh(-1.0, 2.0),
            tolerance,
            tolerance,
        );
        assert_eq!(stitched.len(), 1);
        assert_eq!(stitched[0].front(), Point3::new(-0.5, 0.0, 0.0));
        assert_eq!(stitched[0].back(), Point3::new(1.0, 0.0, 0.0));
    }

    #[test]
    fn validated_linear_stitch_does_not_cross_real_trim_gap() {
        let tolerance = 4.0e-6;
        let gap = 5.0e-5;
        let fragments = vec![
            PolylineCurve(vec![
                Point3::new(-0.5, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            ]),
            PolylineCurve(vec![Point3::new(gap, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)]),
        ];
        let stitched = stitch_validated_linear_intersection_fragments(
            fragments,
            &Plane::xy(),
            &disconnected_xy_mesh(gap),
            &Plane::zx(),
            &zx_mesh(-1.0, 2.0),
            tolerance,
            tolerance,
        );
        assert_eq!(stitched.len(), 2);
    }
}
