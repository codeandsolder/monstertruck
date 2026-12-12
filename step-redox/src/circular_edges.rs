//! Representation-independent bounded circle trims.
//! A rational edge becomes a circular edge only after complete incidence,
//! endpoint and ordered angular coverage have all been certified.

use crate::brep::{CircleSupport, CurveSupport, OrientedEdgeUse};
use crate::math3::{cross, distance, dot, norm, normalize, sub};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES as TOL;
use monstertruck_geometry::{
    analytic_curve_incidence::{CircularArcFrame, certify_circular_arc_coverage, propose_circle},
    prelude::{BoundedCurve, NurbsCurve, Point3, Vector3, Vector4},
};
use std::{
    collections::{HashMap, HashSet},
    f64::consts::TAU,
};

/// Propose a circle; the returned support is not yet a curve certificate.
pub fn propose_spline_circle(curve: &NurbsCurve<Vector4>, tolerance: f64) -> Option<CircleSupport> {
    let candidate = propose_circle(curve.non_rationalized(), tolerance)?;
    let center = candidate.center;
    let normal = candidate.normal;
    let first = curve.front();
    let x = normalize(
        [first.x - center.x, first.y - center.y, first.z - center.z],
        0.0,
    )?;
    Some(CircleSupport {
        center_mm: [center.x, center.y, center.z],
        radius_mm: candidate.radius,
        normal: [normal.x, normal.y, normal.z],
        x_direction: x,
    })
}

/// Normalize a bounded edge on a circular carrier. An independent known
/// circle is preferred when available; otherwise propose and prove one from
/// the actual rational curve. Parameter orientation is recovered from the
/// global angular proof, not derivative samples.
pub fn normalize_circular_edge(
    edge: &OrientedEdgeUse,
    expected: Option<CircleSupport>,
    tolerance_mm: f64,
) -> Option<OrientedEdgeUse> {
    certify_circular_edge(edge, expected, tolerance_mm).map(|(edge, _)| edge)
}

/// The geometric normalization and its source-to-circle deviation are one
/// certificate. Callers replacing evidence in a reduced analytic view must
/// retain the deviation rather than treating a fitted support as exact.
fn certify_circular_edge(
    edge: &OrientedEdgeUse,
    expected: Option<CircleSupport>,
    tolerance_mm: f64,
) -> Option<(OrientedEdgeUse, f64)> {
    let CurveSupport::BSpline(spline) = &edge.support else {
        return matches!(edge.support, CurveSupport::Circle(_)).then(|| (edge.clone(), 0.0));
    };
    let curve = spline.rational_curve()?;
    let circle = expected.or_else(|| propose_spline_circle(&curve, tolerance_mm))?;
    let front = curve.front();
    let back = curve.back();
    let point = |p: Point3| [p.x, p.y, p.z];
    let (start, end) = if edge.parameter_forward {
        (front, back)
    } else {
        (back, front)
    };
    let vertex_deviation_mm =
        distance(point(start), edge.start_mm).max(distance(point(end), edge.end_mm));
    if vertex_deviation_mm > tolerance_mm {
        return None;
    }
    let frame = CircularArcFrame::new(
        Point3::from(circle.center_mm),
        Vector3::from(circle.normal),
        circle.radius_mm,
        front,
        tolerance_mm,
    )?;
    let coverage = certify_circular_arc_coverage(&curve, frame)?;
    let circle = CircleSupport {
        x_direction: normalize(sub(point(frame.point(0.0)), circle.center_mm), 0.0)?,
        ..circle
    };
    let mut normalized = edge.clone();
    normalized.support = CurveSupport::Circle(circle);
    normalized.parameter_forward = coverage.forward == edge.parameter_forward;
    let sweep = circle_edge_sweep(&normalized, circle, tolerance_mm)?;
    let angle_tolerance = TOL.source_sweep_angle_rad.max(frame.angle_tolerance());
    ((sweep.abs() - coverage.sweep_rad).abs() <= angle_tolerance).then_some((
        normalized,
        coverage.max_deviation_mm.max(vertex_deviation_mm),
    ))
}

pub fn circle_edge_sweep(
    edge: &OrientedEdgeUse,
    circle: CircleSupport,
    tolerance_mm: f64,
) -> Option<f64> {
    let start = circle_angle_3d(edge.start_mm, circle, tolerance_mm)?;
    let end = circle_angle_3d(edge.end_mm, circle, tolerance_mm)?;
    let closed = edge.start_vertex == edge.end_vertex;
    Some(directional_sweep(
        start,
        end,
        edge.parameter_forward,
        closed,
    ))
}

pub fn directional_sweep(start: f64, end: f64, increasing: bool, closed: bool) -> f64 {
    if closed {
        return if increasing { TAU } else { -TAU };
    }
    if increasing {
        (end - start).rem_euclid(TAU)
    } else {
        -((start - end).rem_euclid(TAU))
    }
}

pub fn circle_angle_3d(point: [f64; 3], circle: CircleSupport, tolerance_mm: f64) -> Option<f64> {
    let y_direction = normalize(
        cross(circle.normal, circle.x_direction),
        TOL.solid_direction,
    )?;
    let relative = sub(point, circle.center_mm);
    if dot(relative, circle.normal).abs() > tolerance_mm {
        return None;
    }
    let radial = norm(relative);
    if (radial - circle.radius_mm).abs() > tolerance_mm {
        return None;
    }
    Some(dot(relative, y_direction).atan2(dot(relative, circle.x_direction)))
}

/// Two circular supports represent the same physical ring to the source
/// tolerance. Direction is compared independently of length precision.
pub(crate) fn same_circle_support(a: CircleSupport, b: CircleSupport, tolerance_mm: f64) -> bool {
    (a.radius_mm - b.radius_mm).abs() <= tolerance_mm
        && distance(a.center_mm, b.center_mm) <= tolerance_mm
        && 1.0 - dot(a.normal, b.normal).abs() <= TOL.sweep_direction
}

/// Certify a single connected, once-covered circular interface from actual
/// bounded edge uses. Edges must already have literal or independently
/// certified circular supports. One periodic edge is a valid whole ring.
pub(crate) fn prove_complete_circle(
    circle: CircleSupport,
    edges: &[OrientedEdgeUse],
    tolerance_mm: f64,
) -> Option<()> {
    if !tolerance_mm.is_finite()
        || tolerance_mm <= 0.0
        || !circle.radius_mm.is_finite()
        || circle.radius_mm <= 0.0
    {
        return None;
    }
    let normal = normalize(circle.normal, TOL.source_brep_direction)?;
    let x = normalize(circle.x_direction, TOL.source_brep_direction)?;
    let circle = CircleSupport {
        normal,
        x_direction: x,
        ..circle
    };
    let tolerance = TOL
        .source_sweep_angle_rad
        .max(tolerance_mm / circle.radius_mm);
    let mut neighbors = HashMap::<u64, Vec<u64>>::new();
    let mut intervals = Vec::new();
    for edge in edges {
        let CurveSupport::Circle(authored) = edge.support else {
            return None;
        };
        if !same_circle_support(circle, authored, tolerance_mm) {
            return None;
        }
        neighbors
            .entry(edge.start_vertex)
            .or_default()
            .push(edge.end_vertex);
        neighbors
            .entry(edge.end_vertex)
            .or_default()
            .push(edge.start_vertex);
        let sweep = circle_edge_sweep(edge, authored, tolerance_mm)?
            * dot(authored.normal, normal).signum();
        if !sweep.is_finite() || sweep.abs() <= TOL.source_sweep_curve_parameter {
            return None;
        }
        let point = if sweep >= 0.0 {
            edge.start_mm
        } else {
            edge.end_mm
        };
        let start = circle_angle_3d(point, circle, tolerance_mm)?.rem_euclid(TAU);
        let end = start + sweep.abs();
        intervals.extend(
            [(start, end.min(TAU)), (0.0, (end - TAU).max(0.0))]
                .into_iter()
                .filter(|(a, b)| b > a),
        );
    }
    let first = *neighbors.keys().next()?;
    if neighbors.values().any(|adjacent| adjacent.len() != 2) {
        return None;
    }
    let mut seen = HashSet::new();
    let mut pending = vec![first];
    while let Some(vertex) = pending.pop() {
        if seen.insert(vertex) {
            pending.extend(neighbors.get(&vertex)?);
        }
    }
    if seen.len() != neighbors.len() {
        return None;
    }
    intervals.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut end = 0.0;
    let mut discrepancy = 0.0;
    for (start, stop) in intervals {
        discrepancy += (start - end).abs();
        end = stop.max(end);
    }
    (discrepancy + (TAU - end).abs() <= tolerance).then_some(())
}

/// Complete circular rim evidence in a disposable analytic view. The authored
/// edge identities and endpoints are retained, but certified rational trims
/// can be consumed by recognizers as circular geometry.
pub(crate) struct CertifiedCircularRing {
    pub circle: CircleSupport,
    pub edges: Vec<OrientedEdgeUse>,
    pub max_curve_deviation_mm: f64,
}

/// Establish the support and complete coverage of a bounded circular rim.
/// Prefer a literal source carrier; otherwise use a deterministic edge to
/// propose the carrier, and certify every edge against it.
pub(crate) fn certify_circular_ring(
    mut edges: Vec<&OrientedEdgeUse>,
    tolerance_mm: f64,
) -> Option<CertifiedCircularRing> {
    edges.sort_by_key(|edge| {
        (
            !matches!(edge.support, CurveSupport::Circle(_)),
            edge.edge_id,
        )
    });
    let mut edges = edges.into_iter();
    let (first, mut max_curve_deviation_mm) =
        certify_circular_edge(edges.next()?, None, tolerance_mm)?;
    let CurveSupport::Circle(circle) = first.support else {
        return None;
    };
    let mut normalized = vec![first];
    for edge in edges {
        let (edge, deviation_mm) = certify_circular_edge(edge, Some(circle), tolerance_mm)?;
        max_curve_deviation_mm = max_curve_deviation_mm.max(deviation_mm);
        normalized.push(edge);
    }
    prove_complete_circle(circle, &normalized, tolerance_mm)?;
    Some(CertifiedCircularRing {
        circle,
        edges: normalized,
        max_curve_deviation_mm,
    })
}
