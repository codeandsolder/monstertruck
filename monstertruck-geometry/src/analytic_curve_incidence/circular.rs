//! Whole-domain angular coverage of positive-weight rational circular curves.
use super::certify_nurbs_curve_on_support;
use crate::{
    analytic_bezier_partition::{proof_bezier_spans, proof_bezier_spans_for_controls},
    analytic_carrier::AnalyticSupport,
    prelude::*,
};

const TURN: f64 = std::f64::consts::TAU;

/// Validated local frame for measuring circular-arc coverage.
#[derive(Clone, Copy)]
pub struct CircularArcFrame {
    center: Point3,
    normal: Vector3,
    x: Vector3,
    y: Vector3,
    radius: f64,
    tolerance: f64,
}

impl CircularArcFrame {
    /// Validate a circle and its angular origin. A starting point may differ
    /// from the exact circle by at most the requested geometric tolerance.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn new(
        center: Point3,
        normal: Vector3,
        radius: f64,
        start: Point3,
        tolerance: f64,
    ) -> Option<Self> {
        let length = normal.norm();
        if !length.is_finite()
            || length <= 0.0
            || !radius.is_finite()
            || !tolerance.is_finite()
            || tolerance <= 0.0
            || radius <= 0.0
        {
            return None;
        }
        let normal = normal / length;
        let offset = start - center;
        let axial = offset.dot(&normal);
        let radial = offset - normal * axial;
        let length = radial.norm();
        if !length.is_finite() || length <= 0.0 || axial.hypot(length - radius) > tolerance {
            return None;
        }
        let x = radial / length;
        Some(Self {
            center,
            normal,
            x,
            y: normal.cross(&x),
            radius,
            tolerance,
        })
    }

    /// Geometric tolerance expressed in radians on this circle.
    #[must_use = "The computed angle tolerance quantity is reported through this return value."]
    pub fn angle_tolerance(self) -> f64 { self.tolerance / self.radius }

    /// Evaluate a point in the positive angular direction around the axis.
    #[must_use = "The evaluated point on the circular carrier is returned, not stored."]
    pub fn point(self, angle: f64) -> Point3 {
        self.center + (self.x * angle.cos() + self.y * angle.sin()) * self.radius
    }

    fn homogeneous_ray(self, point: Vector4) -> Vector4 {
        let offset = Vector3::new(
            (-self.center.x).mul_add(point.w, point.x),
            (-self.center.y).mul_add(point.w, point.y),
            (-self.center.z).mul_add(point.w, point.z),
        );
        Vector4::new(offset.dot(&self.x), offset.dot(&self.y), 0.0, point.w)
    }
}

fn angle_between(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0].mul_add(b[1], -a[1] * b[0])
        .atan2(a[0].mul_add(b[0], a[1] * b[1]))
}

/// The ordered Bernstein control rays must lie in a single proper angular
/// wedge. Positive weights keep the whole rational span within this wedge.
/// Pairwise ray ordering checks angular traversal within tolerance (the numerator of
/// the angular derivative is the sum of ordered Bernstein cross products).
/// This also excludes a hidden extra revolution between endpoint samples.
fn span_sweep(rays: &[[f64; 2]], tolerance: f64) -> Option<f64> {
    let first = *rays.first()?;
    let last = *rays.last()?;
    let sweep = rays
        .windows(2)
        .map(|pair| angle_between(pair[0], pair[1]))
        .sum::<f64>();
    if !sweep.is_finite() || sweep == 0.0 || sweep.abs() > std::f64::consts::PI + tolerance {
        return None;
    }
    // Adjacent principal angles establish a consistently unwrapped
    // control-ray order within one half-plane. The derivative numerator
    // uses ordered cross products, not principal angles: at antipodal
    // endpoints atan2 may return either sign of pi for the same valid
    // semicircle. Its cross product is zero in either representation.
    let direction = sweep.signum();
    if rays
        .windows(2)
        .any(|pair| direction * angle_between(pair[0], pair[1]) < -tolerance)
    {
        return None;
    }
    let cross_tolerance = tolerance.sin();
    for (i, &a) in rays.iter().enumerate() {
        for &b in &rays[i + 1..] {
            let cross = a[0].mul_add(b[1], -a[1] * b[0]);
            if direction * cross < -cross_tolerance {
                return None;
            }
        }
    }
    let end_angle = angle_between(first, last);
    let delta = (sweep - end_angle).abs();
    if delta.min((TURN - delta).abs()) > tolerance {
        return None;
    }
    Some(sweep)
}

/// Unwrapped angular interval on a certified circular support.
#[derive(Clone, Copy)]
pub struct CircularArcCoverage {
    /// Increasing angular endpoint, measured from the supplied arc origin.
    pub start_rad: f64,
    /// Positive angular length, at most one revolution.
    pub sweep_rad: f64,
    /// Whether the authored parameter increases the frame angle.
    pub forward: bool,
    /// Maximum spatial distance to the associated carrier at the same
    /// angular coordinate. For a cylinder, axial height is unchanged.
    pub max_deviation_mm: f64,
}

/// Prove every rational span lies on the supplied circle and traverses one
/// unambiguous angular interval. Supports either curve orientation.
#[must_use = "The optional certify circular arc coverage outcome must be inspected to distinguish a value from absence."]
pub fn certify_circular_arc_coverage(
    rational: &NurbsCurve<Vector4>,
    frame: CircularArcFrame,
) -> Option<CircularArcCoverage> {
    let plane = AnalyticSupport::Plane {
        origin: frame.center,
        normal: frame.normal,
    };
    let cylinder = AnalyticSupport::Cylinder {
        origin: frame.center,
        axis: frame.normal,
        radius: frame.radius,
    };
    let axial = certify_nurbs_curve_on_support(rational, plane, frame.tolerance).deviation_mm()?;
    let radial =
        certify_nurbs_curve_on_support(rational, cylinder, frame.tolerance).deviation_mm()?;
    let max_deviation_mm = axial.hypot(radial);
    if max_deviation_mm > frame.tolerance {
        return None;
    }
    angular_coverage(rational, frame, max_deviation_mm)
}

/// Prove continuous, single-turn angular coverage on a cylinder.
///
/// The frame
/// defines the transverse circle and the cylinder axis through its center.
/// Unlike the circular certificate this makes no claim about axial height:
/// an oblique planar ellipse additionally requires whole-curve plane incidence.
#[must_use = "The optional certify cylindrical arc coverage outcome must be inspected to distinguish a value from absence."]
pub fn certify_cylindrical_arc_coverage(
    rational: &NurbsCurve<Vector4>,
    frame: CircularArcFrame,
) -> Option<CircularArcCoverage> {
    let cylinder = AnalyticSupport::Cylinder {
        origin: frame.center,
        axis: frame.normal,
        radius: frame.radius,
    };
    let max_deviation_mm =
        certify_nurbs_curve_on_support(rational, cylinder, frame.tolerance).deviation_mm()?;
    angular_coverage(rational, frame, max_deviation_mm)
}

fn angular_coverage(
    rational: &NurbsCurve<Vector4>,
    frame: CircularArcFrame,
    max_deviation_mm: f64,
) -> Option<CircularArcCoverage> {
    // The affine homogeneous chart commutes with the B-spline blossom.
    // Apply it first: extracting a short span in world coordinates can
    // round a real angular displacement to a stationary point. Preserve
    // every positive knot interval, including sub-ULP physical motion.
    let curve = rational.non_rationalized();
    let controls: Vec<_> = curve
        .control_points()
        .iter()
        .map(|&point| frame.homogeneous_ray(point))
        .collect();
    let spans = proof_bezier_spans_for_controls(&controls, curve.knot_vector().as_ref())?;
    // Coverage and winding are topological facts, even if the entire
    // circle fits inside the positional allowance. Do not turn the
    // physical error budget into permission for angular backtracking.
    let tolerance = frame
        .angle_tolerance()
        .min(monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.analytic_curve_axis_unit);
    let mut total: f64 = 0.0;
    let mut first = None;
    let mut last = None;
    for span in spans {
        let rays = span
            .controls
            .into_iter()
            .map(|p| {
                let ray = [p[0], p[1]];
                let length = ray[0].hypot(ray[1]);
                (length.is_finite() && length > 0.0).then(|| ray.map(|v| v / length))
            })
            .collect::<Option<Vec<_>>>()?;
        let a = *rays.first()?;
        let b = *rays.last()?;
        let sweep = span_sweep(&rays, tolerance)?;
        if last.is_some_and(|previous| angle_between(previous, a).abs() > tolerance)
            || (total != 0.0 && total.signum() != sweep.signum())
        {
            return None;
        }
        first.get_or_insert(a);
        last = Some(b);
        total += sweep;
    }
    if total.abs() > TURN + tolerance {
        return None;
    }
    let start = if total > 0.0 { first? } else { last? };
    let mut from = start[1].atan2(start[0]).rem_euclid(TURN);
    if TURN - from <= tolerance {
        from = 0.0;
    }
    Some(CircularArcCoverage {
        start_rad: from,
        sweep_rad: total.abs(),
        forward: total > 0.0,
        max_deviation_mm,
    })
}

/// Candidate circle from well-separated points of an authored spline.
///
/// This is NOT a geometric certificate. Callers must certify full-domain
/// incidence and, when needed, angular coverage before accepting it.
#[derive(Clone, Copy, Debug)]
pub struct CircleProposal {
    /// Candidate center.
    pub center: Point3,
    /// Candidate unit normal.
    pub normal: Vector3,
    /// Candidate radius.
    pub radius: f64,
}

/// Propose a circle without assuming the endpoints are distinct or the
/// parameterization is uniform. Every positive span supplies witnesses.
#[must_use = "the proposal requires a subsequent full-domain certificate"]
pub fn propose_circle(curve: &BsplineCurve<Vector4>, tolerance: f64) -> Option<CircleProposal> {
    use crate::analytic_cylinder_intersection::project_positive_homogeneous_point as project;
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return None;
    }
    let spans = proof_bezier_spans(curve)?;
    let point = |p: [f64; 4]| project(Vector4::new(p[0], p[1], p[2], p[3]));
    let mut witnesses = Vec::new();
    for span in spans {
        witnesses.push(point(*span.controls.first()?)?);
        witnesses.push(project(
            curve.evaluate(f64::midpoint(span.start, span.end)),
        )?);
        witnesses.push(point(*span.controls.last()?)?);
    }
    let first = *witnesses.first()?;
    let u = witnesses
        .iter()
        .map(|p| *p - first)
        .max_by(|a, b| a.norm_squared().total_cmp(&b.norm_squared()))?;
    let v = witnesses.iter().map(|p| *p - first).max_by(|a, b| {
        u.cross(a)
            .norm_squared()
            .total_cmp(&u.cross(b).norm_squared())
    })?;
    let normal = u.cross(&v);
    let denominator = 2.0 * normal.norm_squared();
    if !denominator.is_finite() || denominator <= 0.0 {
        return None;
    }
    let displacement =
        (v.cross(&normal) * u.norm_squared() + normal.cross(&u) * v.norm_squared()) / denominator;
    let center = first + displacement;
    let radius = displacement.norm();
    (radius.is_finite() && radius > 0.0).then_some(CircleProposal {
        center,
        normal: normal.normalize(),
        radius,
    })
}
