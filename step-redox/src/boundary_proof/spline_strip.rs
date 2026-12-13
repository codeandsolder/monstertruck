//! Full-domain spline-strip certificates. Neither fitting sampled points nor
//! matching endpoint pairs establishes a curved edge. Retain complete positive-
//! weight rational Bernstein control nets, ordered spans, and actual trims.

use super::{
    BSplineSupport, BoundaryProofContext, CurveSupport, EdgeGeometry, OrientedSupportKey,
    POINT_Q_MM, PointKey, SupportLocusKey, bounded, dequantize_vector, point_key,
};
use crate::{
    brep,
    math3::{distance, dot, mul, normalize, sub},
};
use monstertruck_geometry::{
    analytic_curve_incidence::certify_nurbs_curve_on_support,
    analytic_line_segment::coarse_nurbs_segment_locus_bound,
    prelude::{Point3, Vector4},
    proof_bezier_spans,
};
use monstertruck_io::step::load::StepModelSpace;
use serde::Serialize;
use std::collections::HashMap;
use step_p21::ast::EntityInstance;

mod affine_correspondence;
#[cfg(feature = "cad-kernel-monstertruck")]
mod cap_trim;
pub(super) mod coincidence;
mod embedding;
mod native;
mod restriction;
pub(super) use restriction::{ProfilePosition, complete_profile_cover};
use restriction::{complete_directed_cover, profile_piece};

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
struct BernsteinSpanKey {
    points_mm: Vec<PointKey>,
    // Positive weights with a common homogeneous scale removed. Do not
    // quantize weights or silently collapse unequal rational basis ratios.
    weights: Vec<u64>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct SplineCurveKey {
    spans: Vec<BernsteinSpanKey>,
    // The topological trim endpoints are not necessarily the evaluated
    // carrier endpoints. Registration is independently bounded.
    endpoints_mm: [PointKey; 2],
}

impl SplineCurveKey {
    pub(super) fn map_points(&mut self, mut map: impl FnMut(&mut PointKey)) {
        for point in &mut self.endpoints_mm {
            map(point);
        }
        for point in self.spans.iter_mut().flat_map(|span| &mut span.points_mm) {
            map(point);
        }
    }

    pub(super) fn displacement_mm(&self, other: &Self) -> Option<f64> {
        if self.spans.len() != other.spans.len() {
            return None;
        }
        let endpoint_fit = distance(
            decode(self.endpoints_mm[0])?,
            decode(other.endpoints_mm[0])?,
        )
        .max(distance(
            decode(self.endpoints_mm[1])?,
            decode(other.endpoints_mm[1])?,
        ));
        self.spans
            .iter()
            .zip(&other.spans)
            .try_fold(endpoint_fit, |bound, (a, b)| {
                if a.weights != b.weights || a.points_mm.len() != b.points_mm.len() {
                    return None;
                }
                a.points_mm
                    .iter()
                    .zip(&b.points_mm)
                    .try_fold(bound, |bound, (&p, &q)| {
                        Some(bound.max(distance(decode(p)?, decode(q)?)))
                    })
            })
    }

    pub(super) const fn ends(&self) -> [PointKey; 2] { self.endpoints_mm }

    fn geometric_ends(&self) -> Option<[PointKey; 2]> {
        Some([
            *self.spans.first()?.points_mm.first()?,
            *self.spans.last()?.points_mm.last()?,
        ])
    }
    fn reverse(&mut self) {
        self.endpoints_mm.reverse();
        self.spans.reverse();
        for span in &mut self.spans {
            span.points_mm.reverse();
            span.weights.reverse();
        }
    }

    fn register(
        &mut self,
        mut corners: [[f64; 3]; 2],
        forward: &mut bool,
        cells: &mut BoundaryProofContext,
    ) -> Option<()> {
        if !*forward {
            corners.reverse();
        }
        let geometry = self.geometric_ends()?;
        let mut endpoints = [cells.point(corners[0])?, cells.point(corners[1])?];
        if endpoints[0] == endpoints[1] {
            return None;
        }
        for (point, key) in corners.into_iter().zip(geometry) {
            if distance(point, decode(key)?) > cells.tolerance_mm() {
                return None;
            }
        }
        if endpoints[0] > endpoints[1] {
            endpoints.reverse();
            self.reverse();
            *forward = !*forward;
        }
        self.endpoints_mm = endpoints;
        Some(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct SplineStripKey {
    profiles: [SplineCurveKey; 2],
    opposed_profile_directions: bool,
}

impl SplineStripKey {
    fn generator_ends(&self, geometric: bool) -> Option<[[PointKey; 2]; 2]> {
        let ends = |profile: &SplineCurveKey| {
            if geometric {
                profile.geometric_ends()
            } else {
                Some(profile.ends())
            }
        };
        let [a, b] = ends(&self.profiles[0])?;
        let mut second = ends(&self.profiles[1])?;
        if self.opposed_profile_directions {
            second.reverse();
        }
        let [c, d] = second;
        Some([[a, c], [b, d]])
    }

    pub(super) fn map_points(&mut self, mut map: impl FnMut(&mut PointKey)) {
        for profile in &mut self.profiles {
            profile.map_points(&mut map);
        }
    }
}

fn decode(p: PointKey) -> Option<[f64; 3]> { dequantize_vector(p, POINT_Q_MM) }

fn weight_ratios(weights: &[f64]) -> Option<Vec<u64>> {
    if weights.iter().any(|w| !w.is_finite() || *w <= 0.) {
        return None;
    }
    let scale = weights.iter().copied().reduce(f64::max)?;
    weights
        .iter()
        .map(|w| {
            let ratio = w / scale;
            (ratio.is_finite() && ratio > 0.).then_some(ratio.to_bits())
        })
        .collect()
}

/// Bound numerical conditioning before using rounded Bernstein control keys.
/// Each blossom round makes at most sixteen elementary operations including
/// knot normalization and homogeneous interpolation. Positive convex
/// combinations do not amplify earlier absolute coefficient errors. The
/// reciprocal minimum normalized knot spacing bounds perturbations of an
/// interpolation fraction; two reciprocal minimum relative weights bound
/// dehomogenization and rational evaluation. Reject rather than claim a
/// sub-quantum geometric certificate for very ill-conditioned input.
/// The actual (input-dependent) conservative arithmetic margin for the
/// polynomial/rational B-spline to homogeneous Bernstein conversion.
/// The strict key proof only needs to know whether this fits a quarter of
/// its coordinate quantum; a geometric proximity proof also needs the value.
#[expect(
    clippy::float_cmp,
    reason = "The interval and floating extractors must produce the identical original knot partition."
)]
fn certified_bspline_extraction_error_mm(spline: &BSplineSupport) -> Option<f64> {
    use monstertruck_core::interval::Interval;
    let (lo, hi) = super::bspline_domain(spline)?;
    let n = spline.control_points_mm.len();
    let order = spline.degree.checked_add(1)?;
    if n < order
        || spline.knots[..order]
            .iter()
            .any(|k| k.total_cmp(&lo).is_ne())
        || spline.knots[n..].iter().any(|k| k.total_cmp(&hi).is_ne())
    {
        return None;
    }
    // Compare the extracted floating Bernstein coefficients with outward
    // enclosures of the original Cartesian poles and weights. Knot widths
    // are not themselves an error estimate: a clamped, arbitrarily short
    // Bezier span requires no extraction blends at all.
    let weights = spline.weights.clone().unwrap_or_else(|| vec![1.0; n]);
    if weights.len() != n || weights.iter().any(|w| !w.is_finite() || *w <= 0.0) {
        return None;
    }
    let scale = Interval::point(weights.iter().copied().reduce(f64::max)?);
    let controls = spline
        .control_points_mm
        .iter()
        .zip(weights)
        .map(|(p, w)| {
            let w = Interval::point(w).checked_div(scale)?;
            Some([
                Interval::point(p[0]).mul_outward(w),
                Interval::point(p[1]).mul_outward(w),
                Interval::point(p[2]).mul_outward(w),
                w,
            ])
        })
        .collect::<Option<Vec<_>>>()?;
    let exact = monstertruck_geometry::interval_bezier_spans(&controls, &spline.knots)?;
    let numeric = spline.rational_curve()?;
    let approx = proof_bezier_spans(numeric.non_rationalized())?;
    if exact.len() != approx.len() {
        return None;
    }
    let mut error = 0.0_f64;
    for (a, b) in exact.iter().zip(approx) {
        if a.parameter != [b.start, b.end] || a.values.len() != b.controls.len() {
            return None;
        }
        let mut min_w = f64::INFINITY;
        let mut max_xyz_error = 0.0_f64;
        let mut max_w_error = 0.0_f64;
        let mut position_bound = 0.0_f64;
        for (enclosure, pole) in a.values.iter().zip(b.controls) {
            min_w = min_w.min(enclosure[3].lo);
            if pole[3] <= 0.0 || min_w <= 0.0 {
                return None;
            }
            let delta = std::array::from_fn::<_, 4, _>(|i| {
                enclosure[i].sub_outward(Interval::point(pole[i]))
            });
            let norm = |v: &[Interval]| {
                v.iter()
                    .fold(Interval::point(0.0), |s, x| s.add_outward(x.square()))
                    .sqrt()
            };
            max_xyz_error = max_xyz_error.max(norm(&delta[..3])?.hi);
            max_w_error = max_w_error.max(delta[3].magnitude());
            let position = [
                Interval::point(pole[0]).checked_div(Interval::point(pole[3]))?,
                Interval::point(pole[1]).checked_div(Interval::point(pole[3]))?,
                Interval::point(pole[2]).checked_div(Interval::point(pole[3]))?,
            ];
            position_bound = position_bound.max(norm(&position)?.hi);
        }
        // Positive Bernstein weights bound each homogeneous error by
        // its largest coefficient; the approximate rational position
        // lies in its projected control hull.
        let span_error = Interval::point(max_xyz_error)
            .add_outward(Interval::point(position_bound).scale(max_w_error))
            .checked_div(Interval::point(min_w))?
            .hi;
        error = error.max(span_error);
    }
    (error.is_finite() && error <= POINT_Q_MM / 4.0).then_some(error)
}

/// Compare two independently constructed bounded rational loci, allowing
/// different positive-weight Bernstein degrees and knot partitions.
pub(super) fn certified_rational_curve_pair(
    a: &monstertruck_geometry::prelude::NurbsCurve<Vector4>,
    ar: [f64; 2],
    af: bool,
    b: &monstertruck_geometry::prelude::NurbsCurve<Vector4>,
    br: [f64; 2],
    bf: bool,
    tolerance: f64,
) -> Option<f64> {
    let error = |curve: &monstertruck_geometry::prelude::NurbsCurve<Vector4>| {
        let net = curve.non_rationalized();
        let points = net
            .control_points()
            .iter()
            .map(|p| [p.x / p.w, p.y / p.w, p.z / p.w])
            .collect::<Vec<_>>();
        let scale = points
            .iter()
            .map(|p| crate::math3::norm(*p))
            .fold(1., f64::max);
        let spline = BSplineSupport {
            degree: net.degree(),
            knots: net.knot_vector().as_ref().to_vec(),
            control_points_mm: points,
            weights: Some(net.control_points().iter().map(|p| p.w).collect()),
        };
        Some((4096. * f64::EPSILON).mul_add(scale, certified_bspline_extraction_error_mm(&spline)?))
    };
    affine_correspondence::certify_ranges(
        (proof_bezier_spans(a.non_rationalized())?, ar, af),
        (proof_bezier_spans(b.non_rationalized())?, br, bf),
        error(a)? + error(b)?,
        tolerance,
    )
}

/// Prove an authored curve against a finite restriction of an independently
/// constructed rational carrier. Parameter endpoints are proposals only;
/// the ordered Bernstein correspondence certifies both complete loci.
#[expect(
    clippy::too_many_lines,
    reason = "One finite correspondence proof keeps endpoint extensions and error accounting in a single scope."
)]
pub fn certified_rational_curve_restriction(
    parent: &monstertruck_geometry::prelude::NurbsCurve<Vector4>,
    range: [f64; 2],
    child: &BSplineSupport,
    child_forward: bool,
    tolerance_mm: f64,
    preferred_direction: Option<[f64; 3]>,
) -> Option<f64> {
    let [lo, hi] = range;
    if !lo.is_finite() || !hi.is_finite() || lo >= hi {
        return None;
    }
    let raw = proof_bezier_spans(parent.non_rationalized())?;
    if lo < raw.first()?.start || hi > raw.last()?.end {
        return None;
    }
    let mut parent_pieces = Vec::new();
    for span in raw {
        let a = lo.max(span.start);
        let b = hi.min(span.end);
        if a >= b {
            continue;
        }
        let controls = span
            .controls
            .into_iter()
            .map(Vector4::from)
            .collect::<Vec<_>>();
        let width = span.end - span.start;
        parent_pieces.push(restriction::restrict_span(
            &controls,
            (a - span.start) / width,
            (b - span.start) / width,
        ));
    }
    let parent_error = parent_pieces
        .iter()
        .flatten()
        .map(|p| crate::math3::norm([p.x / p.w, p.y / p.w, p.z / p.w]))
        .fold(1.0, f64::max)
        * 4096.0
        * f64::EPSILON;
    let child_error = certified_bspline_extraction_error_mm(child)?;
    let child = child.rational_curve()?;
    // Authored screw rails frequently use the original motion knot chart,
    // while reconstructed cone/cylinder intersections have a different
    // rational degree. First attempt a complete common-chart certificate
    // before more expensive geometry-derived parameter correspondence.
    if let Some(fit) = affine_correspondence::certify(
        proof_bezier_spans(parent.non_rationalized())?,
        range,
        proof_bezier_spans(child.non_rationalized())?,
        child_forward,
        parent_error + child_error,
        tolerance_mm,
    ) {
        return Some(fit);
    }
    let mut pieces = proof_bezier_spans(child.non_rationalized())?
        .into_iter()
        .map(|span| {
            span.controls
                .into_iter()
                .map(Vector4::from)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    if !child_forward {
        pieces.reverse();
        for piece in &mut pieces {
            piece.reverse();
        }
    }
    // A computed trim parameter may lie a few ulps on the far side of
    // an exact parent knot. The resulting tiny endpoint span is below the
    // resolvable progress of an ordered chart. Bound its entire rational
    // convex hull against the retained endpoint, and charge that extension
    // explicitly to the final correspondence. Never drop an internal span.
    let mut endpoint_extension = 0.0_f64;
    let endpoint_bound = |span: &[Vector4], first: bool| -> Option<f64> {
        let endpoint = restriction::projected(if first { *span.last()? } else { *span.first()? });
        let mut bound = 0.0_f64;
        for &p in span {
            if !p.w.is_finite() || p.w <= 0.0 {
                return None;
            }
            let point = restriction::projected(p);
            let d = crate::math3::distance(point, endpoint);
            if !d.is_finite() {
                return None;
            }
            bound = bound.max(d);
        }
        Some(2.0_f64.mul_add(parent_error, bound))
    };
    // These are numerical slivers only; the physical tolerance is not
    // used to erase ordinary finite features at the edge ends.
    let sliver_limit = (128. * parent_error).min(tolerance_mm / 64.);
    for first in [true, false] {
        while parent_pieces.len() > 1 {
            let span = if first {
                parent_pieces.first()?
            } else {
                parent_pieces.last()?
            };
            let extension = endpoint_bound(span, first)?;
            if extension > sliver_limit {
                break;
            }
            endpoint_extension += extension;
            if first {
                parent_pieces.remove(0);
            } else {
                parent_pieces.pop();
            }
        }
    }
    let limit = tolerance_mm - endpoint_extension;
    if limit <= 0. {
        return None;
    }
    let fit = preferred_direction
        .and_then(|direction| {
            coincidence::certified_directed_span_loci(
                &parent_pieces,
                &pieces,
                parent_error,
                child_error,
                limit,
                direction,
            )
        })
        .or_else(|| {
            coincidence::certified_ordered_span_loci(
                &parent_pieces,
                &pieces,
                parent_error,
                child_error,
                limit,
                None,
            )
        })?;
    Some(fit + endpoint_extension)
}

/// A finite union of planes and elliptic cylinders cannot contain an
/// open nonplanar polynomial surface patch. Substituting its polynomial
/// parameterization into a carrier's implicit equation must give the
/// zero polynomial on an open set. For an elliptic cylinder, the sum of
/// squares of two transverse coordinate polynomials would be constant,
/// forcing both to be constant and the patch to have rank at most one.
/// For a plane, every Bernstein control point must be coplanar.
fn nonplanar_polynomial_profiles(profiles: &[BSplineSupport; 2], tolerance_mm: f64) -> bool {
    if profiles.iter().any(|profile| {
        profile.weights.as_ref().is_some_and(|weights| {
            weights.first().is_none_or(|first| {
                !first.is_finite()
                    || *first <= 0.
                    || weights.iter().any(|w| w.to_bits() != first.to_bits())
            })
        })
    }) {
        return false;
    }
    // Constant weights on each row also permit a common rational linear
    // reparameterization in the sweep direction; the geometric patch
    // remains the polynomial homotopy of the two profile rows.
    let Some(a) = curve_evidence(&profiles[0]) else {
        return false;
    };
    let Some(b) = curve_evidence(&profiles[1]) else {
        return false;
    };
    if a.forward != b.forward || a.controls.len() != b.controls.len() {
        return false;
    }
    a.controls.iter().zip(&b.controls).any(|(first, second)| {
        let points = first
            .iter()
            .chain(second)
            .map(|p| [p.x / p.w, p.y / p.w, p.z / p.w])
            .collect::<Vec<_>>();
        nonplanar_control_net(&points, tolerance_mm)
    })
}

fn nonplanar_control_net(points: &[[f64; 3]], tolerance_mm: f64) -> bool {
    let Some(&origin) = points.first() else {
        return false;
    };
    let vectors = points.iter().map(|&p| sub(p, origin)).collect::<Vec<_>>();
    let norm = crate::math3::norm;
    let cross = crate::math3::cross;
    let Some(&a) = vectors
        .iter()
        .max_by(|&&a, &&b| norm(a).total_cmp(&norm(b)))
    else {
        return false;
    };
    let Some(&b) = vectors
        .iter()
        .max_by(|&&b, &&c| norm(cross(a, b)).total_cmp(&norm(cross(a, c))))
    else {
        return false;
    };
    let normal = cross(a, b);
    // Reserve the existing source proof length for each control point.
    // Differences can have twice that error. Bound all terms of the
    // perturbed scalar triple product, including arithmetic roundoff.
    let e = 2. * tolerance_mm;
    let (na, nb) = (norm(a), norm(b));
    vectors.iter().any(|&c| {
        let nc = norm(c);
        let pairwise = nb.mul_add(nc, na.mul_add(nc, na * nb));
        let bound = (e * e).mul_add(na + nb + nc, e.mul_add(pairwise, e.powi(3)));
        let bound = (32. * f64::EPSILON * na * nb).mul_add(nc, bound);
        let determinant = dot(normal, c).abs();
        determinant.is_finite() && determinant > bound
    })
}

/// Require a complete certified strip, not just a nonplanar untrimmed
/// carrier which could have been trimmed to one of its planar spans.
pub(super) fn has_nonplanar_polynomial_patch(
    face_id: u64,
    surface_id: u64,
    forward: bool,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
    space: StepModelSpace,
) -> bool {
    crate::surface_recovery::boundary_strip_profiles(surface_id, entities, index, space)
        .is_some_and(|(profiles, _)| {
            nonplanar_polynomial_profiles(&profiles, tolerance_mm)
                && oriented_key(
                    face_id,
                    surface_id,
                    forward,
                    entities,
                    index,
                    &mut BoundaryProofContext::new(tolerance_mm, space),
                )
                .is_some()
        })
}

/// Canonicalize the whole curve, allowing affine reversal and different
/// knot interval lengths. Each positive span retains every homogeneous
/// Bernstein coefficient, with its own common weight scale removed.
#[derive(Clone)]
struct CurveEvidence {
    key: SplineCurveKey,
    forward: bool,
    controls: Vec<Vec<Vector4>>,
    extraction_mm: f64,
}

fn curve_evidence(spline: &BSplineSupport) -> Option<CurveEvidence> {
    let extraction_mm = certified_bspline_extraction_error_mm(spline)?;
    let rational = spline.rational_curve()?;
    let mut spans = proof_bezier_spans(rational.non_rationalized())?;
    let start = point_key(*spline.control_points_mm.first()?)?;
    let end = point_key(*spline.control_points_mm.last()?)?;
    if start == end {
        return None;
    }
    let forward = start < end;
    if !forward {
        spans.reverse();
        for span in &mut spans {
            span.controls.reverse();
        }
    }
    let polynomial = spline
        .weights
        .as_ref()
        .is_none_or(|weights| weights.iter().all(|w| w.to_bits() == weights[0].to_bits()));
    let controls = spans
        .iter()
        .map(|span| {
            span.controls
                .iter()
                .map(|p| Vector4::new(p[0], p[1], p[2], p[3]))
                .collect()
        })
        .collect();
    let spans = spans
        .into_iter()
        .map(|span| {
            let points_mm = span
                .controls
                .iter()
                .map(|p| point_key([p[0] / p[3], p[1] / p[3], p[2] / p[3]]))
                .collect::<Option<_>>()?;
            let weights = if polynomial {
                vec![1.0_f64.to_bits(); span.controls.len()]
            } else {
                weight_ratios(&span.controls.iter().map(|p| p[3]).collect::<Vec<_>>())?
            };
            Some(BernsteinSpanKey { points_mm, weights })
        })
        .collect::<Option<Vec<_>>>()?;
    let key = SplineCurveKey {
        spans,
        endpoints_mm: if forward { [start, end] } else { [end, start] },
    };
    if key.geometric_ends()? != key.endpoints_mm {
        return None;
    }
    // Discontinuous pieces may not be admitted as one complete edge.
    if key
        .spans
        .windows(2)
        .any(|pair| pair[0].points_mm.last() != pair[1].points_mm.first())
    {
        return None;
    }
    Some(CurveEvidence {
        key,
        forward,
        controls,
        extraction_mm,
    })
}

/// Establish monotonicity of the canonical Bernstein locus, not of an arbitrary
/// source control polygon. The same rounded control keys establish geometric
/// equivalence; exact positive weight ratios retain the rational basis.
/// This permits equal coordinates in the proof grid without introducing a
/// second tolerance for almost-monotone control polygons.
fn monotone_profile(key: &SplineCurveKey, direction: [f64; 3]) -> bool {
    key.spans.iter().all(|span| {
        let Some(points) = span
            .points_mm
            .iter()
            .map(|&p| decode(p))
            .collect::<Option<Vec<_>>>()
        else {
            return false;
        };
        let increments = points
            .windows(2)
            .map(|pair| dot(sub(pair[1], pair[0]), direction));
        let (minimum, maximum) = increments
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), d| {
                (lo.min(d), hi.max(d))
            });
        minimum >= 0. && maximum > POINT_Q_MM
    })
}

type DirectedProfile = (SplineCurveKey, bool);

fn same_profile_basis(first: &BSplineSupport, second: &BSplineSupport) -> bool {
    if first.degree != second.degree
        || first.knots != second.knots
        || first.control_points_mm.len() != second.control_points_mm.len()
    {
        return false;
    }
    let weights = |s: &BSplineSupport| {
        weight_ratios(
            &s.weights
                .clone()
                .unwrap_or_else(|| vec![1.; s.control_points_mm.len()]),
        )
    };
    weights(first)
        .zip(weights(second))
        .is_some_and(|(a, b)| a == b)
}

/// The height function has the same positive rational basis as both
/// profiles. Prove strict positivity over *every* original span; negative
/// control heights alone are not a crossing certificate. Arithmetic
/// separation is independent of the source's physical fitting tolerance.
fn positive_sweep_height(profiles: &[BSplineSupport; 2], axis: [f64; 3]) -> Option<()> {
    let [first, second] = profiles;
    let heights = first
        .control_points_mm
        .iter()
        .zip(&second.control_points_mm)
        .map(|(&a, &b)| dot(sub(b, a), axis))
        .collect::<Vec<_>>();
    let maximum = heights.iter().copied().reduce(f64::max)?;
    let floor = POINT_Q_MM
        + certified_bspline_extraction_error_mm(first)?
        + certified_bspline_extraction_error_mm(second)?;
    if !maximum.is_finite() || maximum <= floor {
        return None;
    }
    if heights.iter().all(|&h| h > floor) {
        return Some(());
    }
    let scalar = BSplineSupport {
        degree: first.degree,
        control_points_mm: heights.into_iter().map(|h| [h, 0., 0.]).collect(),
        knots: first.knots.clone(),
        weights: first.weights.clone(),
    };
    let curve = scalar.rational_curve()?;
    let spans = proof_bezier_spans(curve.non_rationalized())?;
    let bracket = monstertruck_geometry::refine_maximum(spans, floor, |controls| {
        let deficit = |p: &[f64; 4]| (maximum - p[0] / p[3]).max(0.);
        let lower = deficit(controls.first()?).max(deficit(controls.last()?));
        let upper = controls.iter().map(deficit).fold(lower, f64::max);
        Some((lower, upper))
    })?;
    (maximum - bracket.upper > floor).then_some(())
}

fn swept_geometry(
    profiles: &[BSplineSupport; 2],
    cells: &mut BoundaryProofContext,
) -> Option<([DirectedProfile; 2], [f64; 3], [f64; 3])> {
    let tolerance_mm = cells.tolerance_mm();
    let [first, second] = profiles;
    if !same_profile_basis(first, second) {
        return None;
    }
    let delta = sub(
        *second.control_points_mm.first()?,
        *first.control_points_mm.first()?,
    );
    let axis = normalize(delta, POINT_Q_MM)?;
    let displacements = first
        .control_points_mm
        .iter()
        .zip(&second.control_points_mm)
        .map(|(&a, &b)| sub(b, a));
    // Preserve the established affine-translation fit. A variable-height
    // pair must additionally have the same transverse chart, up to the
    // numerical representation margin, rather than a loosely fitted skew
    // ruled surface. The actual row geometry remains in the proof key.
    let translated = displacements
        .clone()
        .all(|d| distance(d, delta) <= tolerance_mm);
    if !translated
        && displacements
            .map(|d| crate::math3::norm(crate::math3::cross(d, axis)))
            .any(|error| error > POINT_Q_MM.min(tolerance_mm))
    {
        return None;
    }
    positive_sweep_height(profiles, axis)?;
    let chord = sub(
        *first.control_points_mm.last()?,
        *first.control_points_mm.first()?,
    );
    let evidence = [curve_evidence(first)?, curve_evidence(second)?];
    if cells.enabled() {
        for profile in &evidence {
            for (span, controls) in profile.key.spans.iter().zip(&profile.controls) {
                for (&key, p) in span.points_mm.iter().zip(controls) {
                    cells.record_point(key, [p.x / p.w, p.y / p.w, p.z / p.w]);
                }
            }
        }
    }
    let keys = evidence.map(|evidence| (evidence.key, evidence.forward));
    Some((keys, axis, chord))
}

fn monotone_sweep_profiles(
    profiles: &[BSplineSupport; 2],
    cells: &mut BoundaryProofContext,
) -> Option<[DirectedProfile; 2]> {
    let (keys, axis, chord) = swept_geometry(profiles, cells)?;
    [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], chord]
        .into_iter()
        .filter_map(|e| normalize(sub(e, mul(axis, dot(axis, e))), 0.0))
        .flat_map(|d| [d, mul(d, -1.)])
        .any(|d| keys.iter().all(|(key, _)| monotone_profile(key, d)))
        .then_some(keys)
}

/// The global monotonicity check is a cheap certificate for most profiles.
/// For turning profiles prove each span injective and every projected
/// span pair separated, rather than weakening the monotonicity inequalities.
fn embedded_sweep_profiles(
    profiles: &[BSplineSupport; 2],
    cells: &mut BoundaryProofContext,
) -> Option<[DirectedProfile; 2]> {
    monotone_sweep_profiles(profiles, cells).or_else(|| {
        let (keys, axis, _) = swept_geometry(profiles, cells)?;
        keys.iter()
            .all(|(key, _)| embedding::is_embedded(key, axis))
            .then_some(keys)
    })
}

/// Keep the source point separate from its canonical topology identity.
#[derive(Clone, Copy)]
struct TrimEndpoint {
    key: PointKey,
    mm: [f64; 3],
}

impl TrimEndpoint {
    fn new(mm: [f64; 3]) -> Option<Self> {
        Some(Self {
            key: point_key(mm)?,
            mm,
        })
    }
}

/// The topological trim vertices are shared by the incident faces and
/// adjacent pieces. The spline's endpoint evaluations may straddle a
/// coordinate-key cell boundary despite being within the proof budget.
fn curve_matches_edge(
    spline: &BSplineSupport,
    edge: &EdgeGeometry,
    tolerance_mm: f64,
) -> Option<(CurveEvidence, [TrimEndpoint; 2], f64)> {
    let evidence = curve_evidence(spline)?;
    let [start, end] = edge.points_mm;
    let mut actual = [TrimEndpoint::new(start)?, TrimEndpoint::new(end)?];
    if actual.map(|point| point.key) != [edge.start, edge.end] {
        return None;
    }
    if edge.parameter_forward != evidence.forward {
        actual.reverse();
    }
    let mut expected = [
        *spline.control_points_mm.first()?,
        *spline.control_points_mm.last()?,
    ];
    if !evidence.forward {
        expected.reverse();
    }
    let expected_keys = evidence.key.ends();
    let fit = |point: TrimEndpoint, end: [f64; 3]| {
        let error = distance(point.mm, end);
        (error.is_finite() && error <= tolerance_mm).then_some(error)
    };
    if actual[0].key == actual[1].key {
        return None;
    }
    let fit_mm = fit(actual[0], expected[0])?.max(fit(actual[1], expected[1])?);
    // Preserve the authored curve sense. If quantized endpoints do not
    // identify the direction exactly and both matches are plausible, refuse.
    if actual.map(|point| point.key) != expected_keys
        && fit(actual[0], expected[1]).is_some()
        && fit(actual[1], expected[0]).is_some()
    {
        return None;
    }
    Some((evidence, actual, fit_mm))
}

/// Coverage of an independently certified restriction of a canonical cap.
#[derive(Debug, Clone)]
pub(super) struct ProfilePiece {
    pub profile: Box<SplineCurveKey>,
    pub interval: [ProfilePosition; 2],
    pub fit_mm: f64,
}

fn generator_chord_fit(
    parent: [PointKey; 2],
    ends: [PointKey; 2],
    tolerance_mm: f64,
) -> Option<(f64, [f64; 3])> {
    let [a, b] = parent.map(decode);
    let (a, b) = (a?, b?);
    let delta = sub(b, a);
    let direction = normalize(delta, POINT_Q_MM)?;
    let [start, end] = [decode(ends[0])?, decode(ends[1])?];
    let length = crate::math3::norm(delta);
    let lo = dot(sub(start, a), direction);
    let hi = dot(sub(end, a), direction);
    if lo < -tolerance_mm || hi > length + tolerance_mm || lo.max(0.) >= hi.min(length) {
        return None;
    }
    let distance_to_generator = |point| {
        let local = sub(point, a);
        let station = dot(local, direction).clamp(0., length);
        crate::math3::norm(sub(local, mul(direction, station)))
    };
    let parent_fit = distance_to_generator(start).max(distance_to_generator(end));
    if parent_fit > tolerance_mm {
        return None;
    }
    Some((parent_fit, direction))
}

fn generator_piece(parent: [PointKey; 2], edge: &EdgeGeometry, tolerance_mm: f64) -> Option<f64> {
    let (parent_fit, direction) =
        generator_chord_fit(parent, [edge.start, edge.end], tolerance_mm)?;
    let [start, end] = [decode(edge.start)?, decode(edge.end)?];
    let curve_fit = match &edge.support {
        CurveSupport::Line(line) => {
            let axis = normalize(line.direction, 0.)?;
            if (dot(sub(end, start), axis) > 0.) != edge.parameter_forward {
                return None;
            }
            bounded::literal_line_fit(edge, *line)?
        }
        CurveSupport::BSpline(spline) => {
            let rational = spline.rational_curve()?;
            let fit = coarse_nurbs_segment_locus_bound(
                &rational,
                Point3::from(start),
                Point3::from(end),
                tolerance_mm,
            )?;
            let (evidence, ends, endpoint_fit) = curve_matches_edge(spline, edge, tolerance_mm)?;
            let direction = if ends[0].key == edge.start {
                direction
            } else {
                mul(direction, -1.)
            };
            if !monotone_profile(&evidence.key, direction) {
                return None;
            }
            fit.max(endpoint_fit)
        }
        _ => return None,
    };
    let fit = parent_fit + curve_fit;
    (fit.is_finite() && fit <= tolerance_mm).then_some(fit)
}

/// Verify one complete rectangle in parameter space. The physical boundary
/// must traverse both complete cap curves and both end generators exactly
/// once in the sense of its oriented surface; holes, partial trims, and
/// unrelated curves sharing only endpoints cannot establish this certificate.
fn full_trim(
    strip: &SplineStripKey,
    forward: bool,
    loops: &[brep::FaceLoop],
    tolerance_mm: f64,
) -> Option<f64> {
    let [boundary] = loops else {
        return None;
    };
    let profiles = &strip.profiles;
    let directed_generators = |geometric| {
        let [[first_start, second_start], [first_end, second_end]] =
            strip.generator_ends(geometric)?;
        let mut generators = [[first_end, second_end], [second_start, first_start]];
        if forward != boundary.orientation {
            for ends in &mut generators {
                ends.reverse();
            }
        }
        Some(generators)
    };
    let generators = directed_generators(true)?;
    let registered_generators = directed_generators(false)?;
    let cap_forward = [
        forward == boundary.orientation,
        (forward != boundary.orientation) ^ strip.opposed_profile_directions,
    ];
    let mut generator_covers = [Vec::new(), Vec::new()];
    let mut covers = [Vec::new(), Vec::new()];
    let mut fit_mm = 0.0_f64;
    for edge in &boundary.edges {
        let ends = [point_key(edge.start_mm)?, point_key(edge.end_mm)?];
        let geometry = EdgeGeometry {
            points_mm: [edge.start_mm, edge.end_mm],
            start: ends[0],
            end: ends[1],
            start_vertex: edge.start_vertex,
            end_vertex: edge.end_vertex,
            parameter_forward: edge.parameter_forward,
            curve_id: edge.curve_id,
            support: edge.support.clone(),
        };
        let matching_generators = generators
            .iter()
            .enumerate()
            .filter_map(|(i, &generator)| {
                generator_piece(generator, &geometry, tolerance_mm).map(|fit| (i, fit))
            })
            .collect::<Vec<_>>();
        match matching_generators.as_slice() {
            [(i, fit)] => {
                fit_mm = fit_mm.max(*fit);
                generator_covers[*i].push(ends);
                continue;
            }
            [] => {}
            _ => return None,
        }
        let CurveSupport::BSpline(spline) = &geometry.support else {
            return None;
        };
        let (key, actual, endpoint_fit) = curve_matches_edge(spline, &geometry, tolerance_mm)?;
        let matches = profiles
            .iter()
            .enumerate()
            .filter_map(|(i, parent)| {
                let piece = profile_piece(parent, &key, actual, tolerance_mm)?;
                let mut directed = piece.interval.map(|position| position.point);
                if !cap_forward[i] {
                    directed.reverse();
                }
                (directed == ends).then_some((i, piece))
            })
            .collect::<Vec<_>>();
        let [(i, piece)] = matches.as_slice() else {
            return None;
        };
        fit_mm = fit_mm.max(piece.fit_mm).max(endpoint_fit);
        covers[*i].push(piece.interval);
    }
    for (generator, cover) in registered_generators.into_iter().zip(&generator_covers) {
        complete_directed_cover(generator, cover)?;
    }
    for (parent, cover) in profiles.iter().zip(&covers) {
        complete_profile_cover(parent, cover)?;
    }
    Some(fit_mm)
}

#[derive(Clone)]
struct StripRows {
    profiles: [BSplineSupport; 2],
    swapped: bool,
    native: bool,
    carrier_fit_mm: f64,
    corners: Option<[[[f64; 3]; 2]; 2]>,
}

impl StripRows {
    fn native(candidate: native::NativeStripCandidate) -> Self {
        Self {
            profiles: candidate.profiles,
            swapped: false,
            native: true,
            carrier_fit_mm: candidate.carrier_fit_mm,
            corners: Some(candidate.corners),
        }
    }

    fn extraction_fit(&self) -> Option<f64> {
        Some(
            certified_bspline_extraction_error_mm(&self.profiles[0])?
                .max(certified_bspline_extraction_error_mm(&self.profiles[1])?)
                + self.carrier_fit_mm,
        )
    }

    fn support_fit(&self, trim_fit: f64) -> Option<f64> {
        // Authored tensor rows are the exact support; their separately
        // certified edge fit belongs to the boundary chain. Virtual
        // native restrictions also spend the measured trim allowance.
        let registration_fit = if let Some(corners) = self.corners {
            self.profiles
                .iter()
                .zip(corners)
                .try_fold(0.0_f64, |bound, (profile, ends)| {
                    Some(
                        bound
                            .max(distance(*profile.control_points_mm.first()?, ends[0]))
                            .max(distance(*profile.control_points_mm.last()?, ends[1])),
                    )
                })?
        } else {
            0.
        };
        Some(
            self.extraction_fit()?
                + if self.native {
                    trim_fit.max(registration_fit)
                } else {
                    0.
                },
        )
    }
}

/// Keep virtual native sweep rows separate from authored B-spline rows:
/// source recharting and cap repair must not mistake them for STEP poles.
fn certified_face_strip_rows(
    surface_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    cells: &BoundaryProofContext,
    loops: &[brep::FaceLoop],
    forward: bool,
) -> Option<(StripRows, f64)> {
    if let Some((profiles, swapped)) =
        crate::surface_recovery::boundary_strip_profiles(surface_id, entities, index, cells.space())
    {
        let candidate = StripRows {
            profiles,
            swapped,
            native: false,
            carrier_fit_mm: 0.,
            corners: None,
        };
        let (_, fit) =
            certified_strip_rows(std::slice::from_ref(&candidate), forward, loops, cells)?;
        return Some((candidate, fit));
    }
    let brep::SurfaceSupport::LinearExtrusion(surface) = brep::surface_support(
        surface_id,
        entities,
        index,
        cells.tolerance_mm(),
        cells.space(),
    ) else {
        return None;
    };
    certified_native_rows(&surface, loops, forward, cells)
}

fn canonical_strip(
    profiles: &[BSplineSupport; 2],
    swapped: bool,
    forward: bool,
    corners: Option<[[[f64; 3]; 2]; 2]>,
    cells: &mut BoundaryProofContext,
) -> Option<(SplineStripKey, bool)> {
    let [(mut a, mut u_forward), (mut b, mut other_forward)] =
        embedded_sweep_profiles(profiles, cells)?;
    if let Some([first, second]) = corners {
        a.register(first, &mut u_forward, cells)?;
        b.register(second, &mut other_forward, cells)?;
        let mut vertices = a
            .endpoints_mm
            .into_iter()
            .chain(b.endpoints_mm)
            .collect::<Vec<_>>();
        vertices.sort_unstable();
        vertices.dedup();
        if vertices.len() != 4 {
            return None;
        }
    }
    if a == b {
        return None;
    }
    let v_forward = a < b;
    let first_u_forward = if v_forward { u_forward } else { other_forward };
    let strip = SplineStripKey {
        profiles: if v_forward { [a, b] } else { [b, a] },
        opposed_profile_directions: u_forward != other_forward,
    };
    Some((strip, forward ^ swapped ^ !first_u_forward ^ !v_forward))
}

/// Select the first completely certified precise chart, or a chart
/// independently proven at the source's physical precision. Trial
/// witnesses must never contaminate the selected geometry's cell bounds.
fn certified_strip_rows<'a>(
    candidates: &'a [StripRows],
    forward: bool,
    loops: &[brep::FaceLoop],
    cells: &BoundaryProofContext,
) -> Option<(&'a StripRows, f64)> {
    let mut scratch = BoundaryProofContext::new(cells.tolerance_mm(), cells.space());
    let mut best: Option<(&StripRows, f64)> = None;
    for candidate in candidates {
        let Some((strip, orientation)) = canonical_strip(
            &candidate.profiles,
            candidate.swapped,
            forward,
            candidate.corners,
            &mut scratch,
        ) else {
            continue;
        };
        let tolerance = cells.tolerance_mm();
        let Some(extraction) = candidate.extraction_fit() else {
            continue;
        };
        let available = if candidate.native {
            tolerance - extraction
        } else {
            tolerance
        };
        if available <= 0. {
            continue;
        }
        let strict = (4. * POINT_Q_MM).min(available);
        if let Some(fit) =
            full_trim(&strip, orientation, loops, strict).and_then(|fit| candidate.support_fit(fit))
            && fit <= strict + extraction
            && fit <= tolerance
        {
            return Some((candidate, fit));
        }
        if let Some(fit) = full_trim(&strip, orientation, loops, available)
            .and_then(|fit| candidate.support_fit(fit))
            && fit <= tolerance
            && best.is_none_or(|(_, previous)| fit < previous)
        {
            best = Some((candidate, fit));
        }
    }
    best
}

fn certified_native_rows(
    surface: &brep::LinearExtrusionSupport,
    loops: &[brep::FaceLoop],
    forward: bool,
    cells: &BoundaryProofContext,
) -> Option<(StripRows, f64)> {
    let candidates = native::NativeCandidates::new(surface, loops, cells.tolerance_mm())?;
    // Most authored faces need only the cheap analytic cap chart. Only
    // unresolved faces pay for adaptive independent-height construction.
    let rows = candidates
        .basic()
        .map(StripRows::native)
        .collect::<Vec<_>>();
    if let Some((selected, fit)) = certified_strip_rows(&rows, forward, loops, cells) {
        return Some((selected.clone(), fit));
    }
    for candidate in candidates.lifted() {
        let row = StripRows::native(candidate);
        if let Some((_, fit)) =
            certified_strip_rows(std::slice::from_ref(&row), forward, loops, cells)
        {
            return Some((row, fit));
        }
    }
    None
}

/// Reuse the complete native face proof for primitive recognition, without
/// resolving an AST carrier or rebuilding an independent trim approximation.
pub fn certified_native_sweep_face(
    surface: &brep::LinearExtrusionSupport,
    loops: &[brep::FaceLoop],
    forward: bool,
    tolerance_mm: f64,
) -> Option<f64> {
    let cells = BoundaryProofContext::new(tolerance_mm, StepModelSpace::AUTHORED);
    certified_native_rows(surface, loops, forward, &cells).map(|(_, fit)| fit)
}

pub(super) fn oriented_key(
    face_id: u64,
    surface_id: u64,
    forward: bool,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    cells: &mut BoundaryProofContext,
) -> Option<OrientedSupportKey> {
    let loops = brep::face_loops(face_id, entities, index, cells.space())?;
    let (selected, fit_mm) =
        certified_face_strip_rows(surface_id, entities, index, cells, &loops, forward)?;
    let (profiles, outward_positive) = canonical_strip(
        &selected.profiles,
        selected.swapped,
        forward,
        selected.corners,
        cells,
    )?;
    cells.support_with_fit(
        OrientedSupportKey::SplineStrip {
            strip: Box::new(profiles),
            outward_positive,
        },
        fit_mm,
    )
}

/// Check that an already-authored complete trim traverses an embedded strip
/// in exactly the opposite sense to its declared `FACE_SURFACE.same_sense`.
/// This does not by itself establish an oriented closed shell; callers must
/// separately validate the entire reconciled boundary, including coedges.
pub(super) fn reversed_face_sense_is_proven(
    face_id: u64,
    surface_id: u64,
    forward: bool,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
    space: StepModelSpace,
) -> bool {
    let cells = BoundaryProofContext::new(tolerance_mm, space);
    let Some(loops) = brep::face_loops(face_id, entities, index, space) else {
        return false;
    };
    certified_face_strip_rows(surface_id, entities, index, &cells, &loops, forward).is_none()
        && certified_face_strip_rows(surface_id, entities, index, &cells, &loops, !forward)
            .is_some()
}

/// Associate a finite chord with one of the already-certified generators.
/// Its exact finite extent matters: a collinear edge extending beyond the
/// cap is not a boundary of this bounded strip.
pub(super) fn generator_segment_fit(
    ends: [PointKey; 2],
    strip: &SplineStripKey,
    tolerance_mm: f64,
) -> Option<f64> {
    let generators = strip.generator_ends(true)?;
    // The oriented face proof already establishes the unique complete
    // directed trim and the registered endpoint identities. This local
    // incidence test does not infer a new ownership relation. On small
    // features both generators can lie inside the physical fit budget.
    // Use the smallest certified geometric residual without merging the
    // two distinct topological edges.
    generators
        .into_iter()
        .filter_map(|mut generator| {
            if let Some((fit, _)) = generator_chord_fit(generator, ends, tolerance_mm) {
                return Some(fit);
            }
            generator.reverse();
            generator_chord_fit(generator, ends, tolerance_mm).map(|(fit, _)| fit)
        })
        .min_by(f64::total_cmp)
}

pub(super) fn certified_edge(
    edge: &EdgeGeometry,
    spline: &BSplineSupport,
    loci: &[SupportLocusKey; 2],
    tolerance_mm: f64,
) -> Option<ProfilePiece> {
    if !loci
        .iter()
        .any(|locus| matches!(locus, SupportLocusKey::SplineStrip { .. }))
    {
        return None;
    }
    let (key, actual, endpoint_fit) = curve_matches_edge(spline, edge, tolerance_mm)?;
    // The source edge must lie on both incident carriers. Reserve the
    // measured analytic incidence error before associating a strip cap:
    // the canonical cap's displacement and the source curve's analytic
    // residual compose, rather than receiving separate full allowances.
    let mut analytic_fit = 0.0_f64;
    for locus in loci {
        if matches!(locus, SupportLocusKey::SplineStrip { .. }) {
            continue;
        }
        let support = bounded::analytic_support(locus)?;
        let fit = certify_nurbs_curve_on_support(&spline.rational_curve()?, support, tolerance_mm)
            .deviation_mm()?;
        analytic_fit = analytic_fit.max(fit);
    }
    let remaining = tolerance_mm - analytic_fit;
    let mut selected: Option<ProfilePiece> = None;
    for locus in loci {
        if let SupportLocusKey::SplineStrip { strip } = locus {
            let matches = strip
                .profiles
                .iter()
                .filter_map(|parent| {
                    let restriction = profile_piece(parent, &key, actual, remaining)?;
                    Some(ProfilePiece {
                        profile: Box::new(parent.clone()),
                        interval: restriction.interval,
                        fit_mm: restriction.fit_mm,
                    })
                })
                .collect::<Vec<_>>();
            let piece = match matches.as_slice() {
                [piece] => piece,
                [first, second]
                    if first.fit_mm <= 4. * POINT_Q_MM && second.fit_mm > 4. * POINT_Q_MM =>
                {
                    first
                }
                [first, second]
                    if second.fit_mm <= 4. * POINT_Q_MM && first.fit_mm > 4. * POINT_Q_MM =>
                {
                    second
                }
                _ => return None,
            };
            if selected.as_ref().is_some_and(|other| {
                other.profile != piece.profile || other.interval != piece.interval
            }) {
                return None;
            }
            let mut piece = piece.clone();
            if let Some(other) = &selected {
                piece.fit_mm = piece.fit_mm.max(other.fit_mm);
            }
            selected = Some(piece);
        }
    }
    let mut piece = selected?;
    piece.fit_mm = piece.fit_mm.max(endpoint_fit) + analytic_fit;
    (piece.fit_mm <= tolerance_mm).then_some(piece)
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::{Context, Result};

    #[test]
    fn strip_cap_requires_full_domain_incidence_on_neighboring_analytic_carrier() {
        use super::super::{DIRECTION_Q, SCALAR_Q_MM, quantize, vector_key};

        let cap = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[1., 0., 0.], [1., 1., 0.2], [0., 1., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.]),
        };
        let mut high = cap.clone();
        for point in &mut high.control_points_mm {
            point[2] += 1.;
        }
        let cylinder = |radius| -> Option<SupportLocusKey> {
            Some(SupportLocusKey::Cylinder {
                axis: vector_key([0., 0., 1.], DIRECTION_Q)?,
                closest_mm: point_key([0.; 3])?,
                radius_mm: quantize(radius, SCALAR_Q_MM)?,
            })
        };
        let edge_on = |spline: &BSplineSupport| -> Option<EdgeGeometry> {
            Some(EdgeGeometry {
                points_mm: [
                    *spline.control_points_mm.first()?,
                    *spline.control_points_mm.last()?,
                ],
                start: point_key(*spline.control_points_mm.first()?)?,
                end: point_key(*spline.control_points_mm.last()?)?,
                start_vertex: 1,
                end_vertex: 2,
                parameter_forward: true,
                curve_id: 3,
                support: CurveSupport::BSpline(spline.clone()),
            })
        };
        let certify = |low: &BSplineSupport, upper: &BSplineSupport, radius, tolerance| {
            let strip = SplineStripKey {
                profiles: [curve_evidence(low)?.key, curve_evidence(upper)?.key],
                opposed_profile_directions: false,
            };
            let edge = edge_on(low)?;
            certified_edge(
                &edge,
                low,
                &[
                    SupportLocusKey::SplineStrip {
                        strip: Box::new(strip),
                    },
                    cylinder(radius)?,
                ],
                tolerance,
            )
        };
        assert!(certify(&cap, &high, 1., 1e-5).is_some());
        assert!(certify(&cap, &high, 1.1, 1e-5).is_none());
        let mut displaced = cap;
        displaced.control_points_mm[1][0] += 0.1;
        assert!(certify(&displaced, &high, 1., 1e-5).is_none());
    }

    #[test]
    fn authored_relief_box_has_certified_spline_strips() -> Result<()> {
        let input = crate::test_fixtures::BATCHED_SPLINE_RELIEFS;
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let entities = &exchange.data[0].entities;
        let ids = crate::brep::manifold_solid_ids(entities);
        let &[id] = ids.as_slice() else {
            anyhow::bail!("expected one authored relief solid");
        };
        let diagnostic = super::super::analytic_boundary_diagnostic(
            id,
            &exchange.data[0].entities,
            &crate::step_graph::build_index(&exchange.data[0].entities),
        );
        let signature = diagnostic
            .signature
            .with_context(|| format!("source refused: {:?}", diagnostic.reason))?;
        assert_eq!(
            signature
                .supports
                .iter()
                .filter(|key| matches!(key, OrientedSupportKey::SplineStrip { .. }))
                .count(),
            13
        );
        assert_eq!(
            signature
                .chains
                .iter()
                .filter(|key| matches!(key, super::super::BoundaryChainKey::Spline { .. }))
                .count(),
            26
        );
        Ok(())
    }

    fn profile(z: f64) -> BSplineSupport {
        BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., z], [0.25, 0.5, z], [0.75, 0.5, z], [1., 0., z]],
            knots: vec![0., 0., 0., 0.5, 1., 1., 1.],
            weights: None,
        }
    }

    #[test]
    fn polynomial_exclusion_requires_a_single_nonplanar_full_span() {
        let mut profiles = [profile(0.), profile(0.01)];
        assert!(nonplanar_polynomial_profiles(
            &profiles,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        // Different common weights in the two sweep rows only rechart v.
        profiles[0].weights = Some(vec![1.; 4]);
        profiles[1].weights = Some(vec![2.; 4]);
        assert!(nonplanar_polynomial_profiles(
            &profiles,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        // A rational arc is not ruled out by polynomial algebra.
        profiles[0].weights = Some(vec![1., 0.8, 0.8, 1.]);
        profiles[1].weights = Some(vec![2., 1.6, 1.6, 2.]);
        assert!(!nonplanar_polynomial_profiles(
            &profiles,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));

        // A bent piecewise-linear profile has a nonplanar complete
        // control net but each individual swept span is a plane.
        let bent = |z| BSplineSupport {
            degree: 1,
            control_points_mm: vec![[0., 0., z], [1., 1., z], [2., 0., z]],
            knots: vec![0., 0., 0.5, 1., 1.],
            weights: None,
        };
        assert!(!nonplanar_polynomial_profiles(
            &[bent(0.), bent(1.)],
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));

        // A degree-elevated line remains planar.
        let mut profiles = [profile(0.), profile(0.01)];
        for p in &mut profiles {
            for point in &mut p.control_points_mm {
                point[1] = 0.;
            }
        }
        assert!(!nonplanar_polynomial_profiles(
            &profiles,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    #[test]
    fn full_curve_key_retains_all_spans_and_is_reversal_invariant() -> Result<()> {
        let original = profile(0.);
        let CurveEvidence { key, forward, .. } = curve_evidence(&original).context("original")?;
        assert!(forward);
        assert_eq!(key.spans.len(), 2);
        let mut reversed = original.clone();
        reversed.control_points_mm.reverse();
        reversed.knots.reverse();
        for k in &mut reversed.knots {
            *k = 4.0f64.mul_add(-*k, 16.);
        }
        let CurveEvidence {
            key: other,
            forward,
            ..
        } = curve_evidence(&reversed).context("reversed and recharted")?;
        assert!(!forward);
        assert_eq!(key, other);
        let mut changed = original;
        changed.control_points_mm[1][1] += 0.001;
        let changed = curve_evidence(&changed).context("changed curvature")?.key;
        assert_ne!(changed, key);
        assert_eq!(changed.ends(), key.ends());
        Ok(())
    }

    #[test]
    fn strip_requires_shared_positive_weight_basis_and_positive_height() {
        let mut profiles = [profile(0.), profile(0.01)];
        assert!(monotone_sweep_profiles(&profiles, &mut BoundaryProofContext::default()).is_some());
        profiles[0].weights = Some(vec![1., 2., 2., 1.]);
        profiles[1].weights = Some(vec![2., 4., 4., 2.]);
        assert!(monotone_sweep_profiles(&profiles, &mut BoundaryProofContext::default()).is_some());
        profiles[1].weights = Some(vec![2., 4., 3., 2.]);
        assert!(monotone_sweep_profiles(&profiles, &mut BoundaryProofContext::default()).is_none());
        profiles[1].weights = Some(vec![2., 4., 4., 2.]);
        profiles[1].control_points_mm[1][2] += 0.001;
        assert!(monotone_sweep_profiles(&profiles, &mut BoundaryProofContext::default()).is_some());
        // A nonpositive Bernstein pole may still describe a positive height.
        profiles[1].control_points_mm[1][2] = -0.001;
        assert!(positive_sweep_height(&profiles, [0., 0., 1.]).is_some());
        profiles[1].control_points_mm[1][2] = -0.1;
        assert!(positive_sweep_height(&profiles, [0., 0., 1.]).is_none());
        profiles[1].control_points_mm[1][2] = 0.011;
        for p in &mut profiles {
            p.control_points_mm[1] = [2., 0., p.control_points_mm[0][2]];
            p.control_points_mm[2] = [-1., 0., p.control_points_mm[0][2]];
        }
        assert!(monotone_sweep_profiles(&profiles, &mut BoundaryProofContext::default()).is_none());
    }

    #[test]
    fn canonical_monotonicity_accepts_stationary_roundoff_but_not_real_backtracking() {
        let profile = |z| BSplineSupport {
            degree: 3,
            control_points_mm: vec![
                [0., 0., z],
                [0.3, -1e-15, z],
                [0.6, 0.25, z],
                [0.6, 0.5, z],
                [0.6, 0.75, z],
                [0.3, 1. + 1e-15, z],
                [0., 1., z],
            ],
            knots: vec![0., 0., 0., 0., 0.5, 0.5, 0.5, 1., 1., 1., 1.],
            weights: None,
        };
        let mut profiles = [profile(0.), profile(0.01)];
        assert!(monotone_sweep_profiles(&profiles, &mut BoundaryProofContext::default()).is_some());
        for p in &mut profiles {
            p.control_points_mm[1][1] = -0.0001;
            p.control_points_mm[5][1] = 1.0001;
        }
        assert!(monotone_sweep_profiles(&profiles, &mut BoundaryProofContext::default()).is_none());
    }

    fn edge(
        start: [f64; 3],
        end: [f64; 3],
        support: CurveSupport,
        forward: bool,
        id: u64,
    ) -> brep::OrientedEdgeUse {
        brep::OrientedEdgeUse {
            oriented_edge_id: id,
            edge_id: id,
            curve_id: id,
            curve_same_sense: forward,
            parameter_forward: forward,
            start_vertex: id,
            end_vertex: id + 1,
            start_mm: start,
            end_mm: end,
            support,
        }
    }

    fn strip_loop(low: &BSplineSupport, high: BSplineSupport) -> Result<brep::FaceLoop> {
        let a = low.control_points_mm[0];
        let b = *low.control_points_mm.last().context("end")?;
        let c = high.control_points_mm[0];
        let d = *high.control_points_mm.last().context("end")?;
        let line = |origin_mm| {
            CurveSupport::Line(brep::LineSupport {
                origin_mm,
                direction: [0., 0., 1.],
            })
        };
        let mut edges = vec![
            edge(a, b, CurveSupport::BSpline(low.clone()), true, 1),
            edge(b, d, line(b), true, 2),
            edge(d, c, CurveSupport::BSpline(high), false, 3),
            edge(c, a, line(a), false, 4),
        ];
        edges[3].end_vertex = edges[0].start_vertex;
        Ok(brep::FaceLoop {
            bound_id: 10,
            loop_id: 11,
            outer: true,
            orientation: true,
            edges,
        })
    }

    fn native_certificate(
        surface: &brep::LinearExtrusionSupport,
        loops: &[brep::FaceLoop],
        forward: bool,
        cells: &mut BoundaryProofContext,
    ) -> Option<(SplineStripKey, bool)> {
        let (selected, _) = certified_native_rows(surface, loops, forward, cells)?;
        canonical_strip(
            &selected.profiles,
            selected.swapped,
            forward,
            selected.corners,
            cells,
        )
    }

    #[test]
    fn native_sweep_height_and_orientation_come_from_actual_trim() -> Result<()> {
        let low = profile(0.);
        let high = profile(0.001);
        let boundary = strip_loop(&low, high.clone())?;
        let loops = [boundary.clone()];
        let tolerance = 0.01;
        let mut cells = BoundaryProofContext::new(tolerance, StepModelSpace::AUTHORED);
        let expected = canonical_strip(&[low, high], false, true, None, &mut cells)
            .context("bounded spline strip")?;
        let mut native = brep::LinearExtrusionSupport {
            profile: CurveSupport::BSpline(profile(-2.)),
            vector_mm: [0., 0., 97.],
            swept_curve_id: 1,
        };
        let actual = native_certificate(&native, &loops, true, &mut cells)
            .context("native sweep certificate")?;
        assert_eq!(actual, expected);
        assert!(native_certificate(&native, &loops, false, &mut cells).is_none());
        native.vector_mm = [0., 0., -0.003];
        assert_eq!(
            native_certificate(&native, &loops, false, &mut cells),
            Some(expected)
        );
        let CurveSupport::BSpline(profile) = &mut native.profile else {
            anyhow::bail!("expected spline");
        };
        profile.control_points_mm[1][1] += 0.1;
        assert!(native_certificate(&native, &loops, false, &mut cells).is_none());
        assert!(
            native_certificate(&native, &[boundary.clone(), boundary], false, &mut cells).is_none()
        );
        Ok(())
    }

    #[test]
    fn oblique_planar_caps_ignore_arbitrary_axial_generator_chart() -> Result<()> {
        let mut low = profile(5.);
        for point in &mut low.control_points_mm {
            point[2] = 0.3_f64.mul_add(point[0], 0.2_f64.mul_add(point[1], 5.));
        }
        let mut high = low.clone();
        for point in &mut high.control_points_mm {
            point[2] += 2.;
        }
        let mut authored = profile(0.);
        for (point, station) in authored
            .control_points_mm
            .iter_mut()
            .zip([-17., 3., 1., -11.])
        {
            point[2] = station;
        }
        let mut native = brep::LinearExtrusionSupport {
            profile: CurveSupport::BSpline(authored),
            vector_mm: [0., 0., 19.],
            swept_curve_id: 1,
        };
        let mut cells = BoundaryProofContext::new(0.01, StepModelSpace::AUTHORED);
        let boundary = strip_loop(&low, high.clone())?;
        let expected = canonical_strip(&[low.clone(), high.clone()], false, true, None, &mut cells)
            .context("oblique reference strip")?;
        assert_eq!(
            native_certificate(&native, std::slice::from_ref(&boundary), true, &mut cells),
            Some(expected.clone())
        );
        native.vector_mm[2] = -19.;
        assert_eq!(
            native_certificate(&native, std::slice::from_ref(&boundary), false, &mut cells),
            Some(expected)
        );
        // Varying cap height is valid while all generators remain positive.
        for point in &mut high.control_points_mm {
            point[2] = 0.5f64.mul_add(point[0], point[2]);
        }
        let nonparallel = strip_loop(&low, high.clone())?;
        let expected = canonical_strip(&[low.clone(), high.clone()], false, true, None, &mut cells)
            .context("nonparallel cap reference")?;
        assert_eq!(
            native_certificate(&native, &[nonparallel], false, &mut cells),
            Some(expected)
        );
        // A nonplanar positive cap with a matching common basis is valid too.
        high.control_points_mm[1][2] += 0.7;
        let nonplanar = strip_loop(&low, high.clone())?;
        let expected = canonical_strip(&[low.clone(), high.clone()], false, true, None, &mut cells)
            .context("nonplanar cap reference")?;
        assert_eq!(
            native_certificate(&native, &[nonplanar], false, &mut cells),
            Some(expected)
        );
        high.control_points_mm[1][2] -= 10.;
        let crossing = strip_loop(&low, high)?;
        assert!(native_certificate(&native, &[crossing], false, &mut cells).is_none());
        Ok(())
    }

    #[test]
    fn native_sweep_is_restricted_to_interior_generators() -> Result<()> {
        let generating = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., -2.], [1., 1., 7.], [2., 0., -4.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: None,
        };
        // Exact quadratic restriction on t in [1/4,3/4].
        let low = BSplineSupport {
            control_points_mm: vec![[0.5, 0.375, 0.], [1., 0.625, 0.], [1.5, 0.375, 0.]],
            ..generating.clone()
        };
        let mut high = low.clone();
        for point in &mut high.control_points_mm {
            point[2] = 0.1;
        }
        let boundary = strip_loop(&low, high.clone())?;
        let native = brep::LinearExtrusionSupport {
            profile: CurveSupport::BSpline(generating),
            vector_mm: [0., 0., 97.],
            swept_curve_id: 1,
        };
        let mut cells = BoundaryProofContext::new(0.01, StepModelSpace::AUTHORED);
        let expected = canonical_strip(&[low, high], false, true, None, &mut cells)
            .context("expected restricted strip")?;
        assert_eq!(
            native_certificate(&native, std::slice::from_ref(&boundary), true, &mut cells),
            Some(expected)
        );
        assert!(native_certificate(&native, &[boundary], false, &mut cells).is_none());
        Ok(())
    }

    #[test]
    fn native_sweep_keeps_registered_vertices_distinct_from_carrier_poles() -> Result<()> {
        let low = profile(0.);
        let mut high = profile(0.02);
        let shift = 1e-5;
        let last = high.control_points_mm.last_mut().context("high endpoint")?;
        last[0] += shift;
        let mut boundary = strip_loop(&low, high)?;
        let generator = &mut boundary.edges[1];
        let direction =
            normalize(sub(generator.end_mm, generator.start_mm), 0.).context("finite generator")?;
        generator.support = CurveSupport::Line(brep::LineSupport {
            origin_mm: generator.start_mm,
            direction,
        });
        let native = brep::LinearExtrusionSupport {
            profile: CurveSupport::BSpline(low),
            vector_mm: [0., 0., 1.],
            swept_curve_id: 1,
        };
        let tolerance = 1e-4;
        let mut cells = BoundaryProofContext::new(tolerance, StepModelSpace::AUTHORED);
        let (key, _) =
            native_certificate(&native, std::slice::from_ref(&boundary), true, &mut cells)
                .context("bounded drift with original vertex registration")?;
        assert_ne!(key.generator_ends(true), key.generator_ends(false));
        let fit =
            certified_native_sweep_face(&native, std::slice::from_ref(&boundary), true, tolerance)
                .context("measured trim fit")?;
        assert!(fit >= shift * 0.99 && fit <= tolerance);
        assert!(
            native_certificate(&native, std::slice::from_ref(&boundary), false, &mut cells)
                .is_none()
        );
        boundary.edges[2].start_vertex += 100;
        assert!(native_certificate(&native, &[boundary], true, &mut cells).is_none());
        Ok(())
    }

    #[test]
    fn native_sweep_lifts_independent_nonplanar_cap_heights() -> Result<()> {
        let generating = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [1., 1., 0.], [2., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: None,
        };
        let cap = |heights: [f64; 4]| BSplineSupport {
            degree: 3,
            control_points_mm: vec![
                [0., 0., heights[0]],
                [2. / 3., 2. / 3., heights[1]],
                [4. / 3., 2. / 3., heights[2]],
                [2., 0., heights[3]],
            ],
            knots: vec![0., 0., 0., 0., 1., 1., 1., 1.],
            weights: None,
        };
        let low = cap([0., 0.4, -0.3, 0.]);
        let high = cap([0.2, 0.6, -0.1, 0.2]);
        let boundary = strip_loop(&low, high)?;
        let native = brep::LinearExtrusionSupport {
            profile: CurveSupport::BSpline(generating),
            vector_mm: [0., 0., 1.],
            swept_curve_id: 1,
        };
        let tolerance = 0.001;
        let cells = BoundaryProofContext::new(tolerance, StepModelSpace::AUTHORED);
        let loops = [boundary];
        let proposals = native::NativeCandidates::new(&native, &loops, tolerance)
            .context("carrier proposals")?;
        let basic = proposals.basic().map(StripRows::native).collect::<Vec<_>>();
        assert!(certified_strip_rows(&basic, true, &loops, &cells).is_none());
        let (selected, fit) = certified_native_rows(&native, &loops, true, &cells)
            .context("nonplanar independent cap lift")?;
        assert!(fit <= tolerance);
        assert!(selected.profiles[0].control_points_mm.len() > 3);
        Ok(())
    }

    /// Change the plane carrier spelling without touching the source trims.
    fn rechart_planes_as_native_sweeps(entities: &mut Vec<EntityInstance>) -> Result<usize> {
        use crate::step_entities::{entity_ref, named_entity_parameters, push_point, push_simple};
        use crate::step_graph::{build_index, entity_id, entity_ref_value, simple_record_mut};
        use step_p21::ast::Parameter;
        let index = build_index(entities);
        let plane_ids = entities
            .iter()
            .filter_map(|entity| {
                crate::step_graph::simple_record(entity)
                    .is_some_and(|record| record.name == "PLANE")
                    .then_some(entity_id(entity))
            })
            .collect::<Vec<_>>();
        let mut next = entities
            .iter()
            .map(entity_id)
            .max()
            .context("authored entities")?
            + 1;
        let empty = || Parameter::String(String::new());
        let vector = |entities: &mut Vec<_>, next: &mut u64, direction: [f64; 3]| {
            let direction = push_simple(
                entities,
                next,
                "DIRECTION",
                vec![
                    empty(),
                    Parameter::List(direction.into_iter().map(Parameter::Real).collect()),
                ],
            );
            push_simple(
                entities,
                next,
                "VECTOR",
                vec![empty(), entity_ref(direction), Parameter::Real(1.)],
            )
        };
        // Rewrite the literal 3-D plane chart as an exact native linear
        // extrusion. The original trims and oriented edge incidences stay
        // untouched; half the generators have a finite degree-one basis.
        let count = plane_ids.len();
        for (i, id) in plane_ids.into_iter().enumerate() {
            let params =
                named_entity_parameters(id, "PLANE", entities, &index).context("authored plane")?;
            let placement = entity_ref_value(&params[1]).context("authored placement")?;
            let (origin, normal, x) =
                brep::axis2_placement_3d(placement, entities, &index).context("authored chart")?;
            let y = crate::math3::cross(normal, x);
            let profile = if i % 2 == 0 {
                let first = push_point(entities, &mut next, origin);
                let along = vector(entities, &mut next, x);
                push_simple(
                    entities,
                    &mut next,
                    "LINE",
                    vec![empty(), entity_ref(first), entity_ref(along)],
                )
            } else {
                // Enclose every trim of this 20 x 15 x 3 mm specimen
                // within the finite generator domain.
                let first = push_point(
                    entities,
                    &mut next,
                    crate::math3::add(origin, crate::math3::scale(x, -30.)),
                );
                let second = push_point(
                    entities,
                    &mut next,
                    crate::math3::add(origin, crate::math3::scale(x, 30.)),
                );
                push_simple(
                    entities,
                    &mut next,
                    "B_SPLINE_CURVE_WITH_KNOTS",
                    vec![
                        empty(),
                        Parameter::Integer(1),
                        Parameter::List(vec![entity_ref(first), entity_ref(second)]),
                        Parameter::Enumeration("UNSPECIFIED".into()),
                        Parameter::Enumeration("F".into()),
                        Parameter::Enumeration("F".into()),
                        Parameter::List(vec![Parameter::Integer(2), Parameter::Integer(2)]),
                        Parameter::List(vec![Parameter::Real(0.), Parameter::Real(1.)]),
                        Parameter::Enumeration("UNSPECIFIED".into()),
                    ],
                )
            };
            let sweep = vector(entities, &mut next, y);
            let record =
                simple_record_mut(&mut entities[index[&id]]).context("authored plane record")?;
            record.name = "SURFACE_OF_LINEAR_EXTRUSION".into();
            record.parameter =
                Parameter::List(vec![empty(), entity_ref(profile), entity_ref(sweep)]);
        }
        Ok(count)
    }

    #[test]
    fn authored_native_sweep_carriers_recover_planar_and_curved_geometry() -> Result<()> {
        use crate::step_graph::build_index;
        use monstertruck_io::step::load::{StepModelSpace, units::SourceLengthUnits};
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(
            crate::test_fixtures::BATCHED_SPLINE_RELIEFS,
        )?
        .exchange;
        let original = &exchange.data[0].entities;
        let mut entities = original.clone();
        let solid_id = crate::test_fixtures::authored_solid_id(original)?;
        let stats = crate::surface_recovery::recover_v_extrusion_surfaces(&mut entities);
        assert_eq!(stats.surfaces_recovered, 13);
        assert_eq!(rechart_planes_as_native_sweeps(&mut entities)?, 58);
        let index = build_index(&entities);
        let units = SourceLengthUnits::new(&entities, &index);
        let tolerance = crate::source_accuracy::recovery_tolerance_for_units(&units, solid_id);
        let space = StepModelSpace::AUTHORED;
        let faces = brep::solid_face_ids(solid_id, &entities, &index).context("authored shell")?;
        assert_eq!(faces.len(), 71);
        let mut planar = 0;
        let mut straight = 0;
        for face in faces {
            let support =
                brep::face_surface(face, &entities, &index).context("authored support")?;
            let loops =
                brep::face_loops(face, &entities, &index, space).context("native sweep trim")?;
            let geometry = brep::surface_support(support, &entities, &index, tolerance, space);
            if loops
                .iter()
                .flat_map(|wire| &wire.edges)
                .all(|edge| matches!(edge.support, CurveSupport::Line(_)))
            {
                straight += 1;
                assert!(matches!(geometry, brep::SurfaceSupport::Plane(_)));
            }
            planar += usize::from(matches!(geometry, brep::SurfaceSupport::Plane(_)));
            let mut cells = BoundaryProofContext::new(tolerance, space);
            assert!(
                super::super::oriented_support_key(face, &entities, &index, &mut cells).is_some(),
                "face #{face} lost native swept geometry"
            );
        }
        assert_eq!(planar, 58);
        assert_eq!(straight, 44);
        let proof =
            super::super::compare_analytic_boundaries(solid_id, original, solid_id, &entities);
        assert!(
            proof.equivalent,
            "rechart changed physical boundary: {:?} {:?}",
            proof.first.reason, proof.second.reason
        );
        Ok(())
    }

    #[test]
    fn authored_spline_strips_recharted_as_native_sweeps_preserve_boundary() -> Result<()> {
        let input = crate::test_fixtures::BATCHED_SPLINE_RELIEFS;
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let original = &exchange.data[0].entities;
        let ids = crate::brep::manifold_solid_ids(original);
        let &[id] = ids.as_slice() else {
            anyhow::bail!("expected one authored relief solid");
        };
        let mut recharted = original.clone();
        let stats = crate::surface_recovery::recover_v_extrusion_surfaces(&mut recharted);
        eprintln!("native sweep rechart: {stats:?}");
        assert_eq!(stats.surfaces_recovered, 13);
        let proof = super::super::compare_analytic_boundaries(id, original, id, &recharted);
        assert!(proof.first.supported, "{:?}", proof.first.reason);
        assert!(proof.second.supported, "{:?}", proof.second.reason);
        assert!(
            proof.equivalent,
            "whole solid boundary changed under native sweep rechart"
        );
        Ok(())
    }

    #[test]
    fn full_trim_rejects_wrong_curve_interior_wrong_sense_and_extra_loop() -> Result<()> {
        let low = profile(0.);
        let high = profile(0.01);
        let keys = SplineStripKey {
            profiles: [
                curve_evidence(&low).context("low")?.key,
                curve_evidence(&high).context("high")?.key,
            ],
            opposed_profile_directions: false,
        };
        let mut boundary = strip_loop(&low, high)?;
        assert!(
            full_trim(
                &keys,
                true,
                std::slice::from_ref(&boundary),
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
            )
            .is_some()
        );
        let unpartitioned = boundary.clone();
        let generator = &boundary.edges[1];
        let (b, d) = (generator.start_mm, generator.end_mm);
        let line = generator.support.clone();
        let midpoint = [b[0], b[1], f64::midpoint(b[2], d[2])];
        boundary.edges.splice(
            1..2,
            [
                edge(b, midpoint, line.clone(), true, 2),
                edge(midpoint, d, line, true, 5),
            ],
        );
        assert!(
            full_trim(
                &keys,
                true,
                std::slice::from_ref(&boundary),
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_some()
        );
        boundary.edges[2].start_mm = b;
        assert!(
            full_trim(
                &keys,
                true,
                std::slice::from_ref(&boundary),
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_none()
        );
        boundary = unpartitioned;
        assert!(
            full_trim(
                &keys,
                false,
                std::slice::from_ref(&boundary),
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_none()
        );
        assert!(
            full_trim(
                &keys,
                true,
                &[boundary.clone(), boundary.clone()],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_none()
        );
        boundary.edges[0].parameter_forward = false;
        assert!(
            full_trim(
                &keys,
                true,
                std::slice::from_ref(&boundary),
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_none()
        );
        boundary.edges[0].parameter_forward = true;
        let mut changed = low;
        changed.control_points_mm[1][1] += 0.01;
        boundary.edges[0].support = CurveSupport::BSpline(changed);
        assert!(
            full_trim(
                &keys,
                true,
                std::slice::from_ref(&boundary),
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_none()
        );
        Ok(())
    }
}
