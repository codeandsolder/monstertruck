//! Global curve-on-carrier proof using homogeneous Bernstein coefficient bounds.
//!
//! Every rational spline knot interval is Bezierized; no sampled points can
//! promote an off-carrier curve into geometric equality.

mod circular;
pub use circular::{
    CircleProposal, CircularArcCoverage, CircularArcFrame, certify_circular_arc_coverage,
    certify_cylindrical_arc_coverage, propose_circle,
};

use crate::analytic_bezier_partition::proof_bezier_spans;
use crate::analytic_carrier::AnalyticSupport;
use crate::prelude::*;
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use num_traits::ToPrimitive;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveIncidence {
    /// All points on the entire supplied curve are within the stated tolerance.
    Proven,
    /// The coefficient bound does not establish incidence.
    NotProven,
    /// Input is malformed, underconstrained or cannot be handled safely.
    Unsupported,
}

// Explicit work budget: even a torus quartic at degree 64 has 257 coefficients.
const MAX_PROOF_DEGREE: usize = 64;

fn choose(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    (1..=k).fold(1.0, |acc, i| {
        // All degrees at this call site are bounded to 4 * MAX_PROOF_DEGREE.
        let numerator = (n - k + i).to_f64().unwrap_or(f64::INFINITY);
        let denominator = i.to_f64().unwrap_or(f64::INFINITY);
        acc * numerator / denominator
    })
}

fn multiply(first: &[f64], second: &[f64]) -> Option<Vec<f64>> {
    let n = first.len().checked_sub(1)?;
    let m = second.len().checked_sub(1)?;
    let degree = n.checked_add(m)?;
    let a = (0..=n).map(|i| choose(n, i)).collect::<Vec<_>>();
    let b = (0..=m).map(|i| choose(m, i)).collect::<Vec<_>>();
    let denominator = (0..=degree).map(|i| choose(degree, i)).collect::<Vec<_>>();
    let mut out = vec![0.0; degree + 1];
    for (i, &v) in first.iter().enumerate() {
        for (j, &w) in second.iter().enumerate() {
            out[i + j] = (v * w).mul_add(a[i] * b[j] / denominator[i + j], out[i + j]);
        }
    }
    out.iter().all(|v| v.is_finite()).then_some(out)
}

fn add_scaled(first: &[f64], second: &[f64], scale: f64) -> Option<Vec<f64>> {
    if first.len() != second.len() || !scale.is_finite() {
        return None;
    }
    first
        .iter()
        .zip(second)
        .map(|(&a, &b)| {
            let value = scale.mul_add(b, a);
            value.is_finite().then_some(value)
        })
        .collect()
}
fn squared(poly: &[f64]) -> Option<Vec<f64>> { multiply(poly, poly) }

fn centered(points: &[[f64; 4]], origin: Point3, direction: Vector3) -> Option<Vec<f64>> {
    points
        .iter()
        .map(|p| {
            let value = direction.x.mul_add(
                origin.x.mul_add(-p[3], p[0]),
                direction.y.mul_add(
                    origin.y.mul_add(-p[3], p[1]),
                    direction.z * (origin.z.mul_add(-p[3], p[2])),
                ),
            );
            value.is_finite().then_some(value)
        })
        .collect()
}

fn coordinates(points: &[[f64; 4]], origin: Point3) -> Option<[Vec<f64>; 4]> {
    Some([
        centered(points, origin, Vector3::unit_x())?,
        centered(points, origin, Vector3::unit_y())?,
        centered(points, origin, Vector3::unit_z())?,
        points.iter().map(|p| p[3]).collect(),
    ])
}

fn dot3(a: &[Vec<f64>; 3]) -> Option<Vec<f64>> {
    let first = squared(&a[0])?;
    let with_y = add_scaled(&first, &squared(&a[1])?, 1.0)?;
    add_scaled(&with_y, &squared(&a[2])?, 1.0)
}

fn quadric(
    points: &[[f64; 4]],
    origin: Point3,
    axis: Option<Vector3>,
    radius_squared: f64,
) -> Option<Vec<f64>> {
    let [x, y, z, w] = coordinates(points, origin)?;
    let mut norm = dot3(&[x, y, z])?;
    if let Some(axis) = axis {
        norm = add_scaled(&norm, &squared(&centered(points, origin, axis)?)?, -1.0)?;
    }
    add_scaled(&norm, &squared(&w)?, -radius_squared)
}

fn cone(points: &[[f64; 4]], apex: Point3, axis: Vector3, slope: f64) -> Option<Vec<f64>> {
    let [x, y, z, _] = coordinates(points, apex)?;
    let axial2 = squared(&centered(points, apex, axis)?)?;
    add_scaled(&dot3(&[x, y, z])?, &axial2, slope.mul_add(-slope, -1.0))
}

/// Homogeneous Bernstein polynomial for the squared radial residual of a
/// cone referenced at an arbitrary positive radius, without forming its apex.
/// The result is `(radial_distance² - expected_radius²) * weight²`.
pub(crate) fn reference_cone_polynomial(
    points: &[[f64; 4]],
    origin: Point3,
    axis: Vector3,
    reference_radius: f64,
    slope: f64,
) -> Option<Vec<f64>> {
    // Compute the transverse vector directly in homogeneous coordinates.
    // Subtracting axial² from |delta|² loses all radial precision when
    // a cylinder's reference origin is far along its own axis.
    let transverse = [
        centered(points, origin, Vector3::new(0.0, -axis.z, axis.y))?,
        centered(points, origin, Vector3::new(axis.z, 0.0, -axis.x))?,
        centered(points, origin, Vector3::new(-axis.y, axis.x, 0.0))?,
    ];
    let axial = centered(points, origin, axis)?;
    let radial_squared = dot3(&transverse)?;
    let w = points.iter().map(|p| p[3]);
    let radius = w
        .zip(axial)
        .map(|(weight, height)| {
            let value = slope.mul_add(height, reference_radius * weight);
            value.is_finite().then_some(value)
        })
        .collect::<Option<Vec<_>>>()?;
    add_scaled(&radial_squared, &squared(&radius)?, -1.0)
}

// For same-degree Bernstein polynomials with positive denominator
// coefficients, their quotient is a convex combination of coefficient
// ratios. Subtract a separate scale-aware arithmetic allowance before
// using this as a nonnegative squared-distance lower bound.
fn nonnegative_quotient_lower(numerator: &[f64], denominator: &[f64], allowance: f64) -> f64 {
    let lower = numerator
        .iter()
        .zip(denominator)
        .map(|(&n, &d)| n / d)
        .fold(f64::INFINITY, f64::min);
    (lower - allowance).max(0.0)
}

fn torus(
    points: &[[f64; 4]],
    center: Point3,
    axis: Vector3,
    major: f64,
    minor: f64,
) -> Option<(Vec<f64>, f64)> {
    let [x, y, z, w] = coordinates(points, center)?;
    let norm = dot3(&[x, y, z])?;
    let w2 = squared(&w)?;
    let radial = add_scaled(&norm, &squared(&centered(points, center, axis)?)?, -1.0)?;
    let lhs = add_scaled(&norm, &w2, minor.mul_add(-minor, major * major))?;
    let polynomial = add_scaled(
        &squared(&lhs)?,
        &multiply(&radial, &w2)?,
        -4.0 * major * major,
    )?;
    // The second quartic factor equals ||p-center||² + 2 R rho
    // + R²-r². Its global lower bound R²-r² is unnecessarily weak
    // on most arcs, especially for thin-hole (R ≈ r) ring tori.
    // Bound both squared distances over this particular Bezier span.
    let degree = (points.len() - 1).to_f64()?;
    let max_weight = w.iter().copied().fold(0.0_f64, f64::max);
    let min_weight = w.iter().copied().fold(f64::INFINITY, f64::min);
    let scale = points
        .iter()
        .flat_map(|p| p[..3].iter().map(move |v| v.abs() / p[3]))
        .chain([center.x.abs(), center.y.abs(), center.z.abs(), major, minor])
        .fold(1.0_f64, f64::max);
    let allowance =
        256.0 * f64::EPSILON * (degree + 1.0).powi(2) * (scale * (max_weight / min_weight)).powi(2);
    let norm_lower = nonnegative_quotient_lower(&norm, &w2, allowance);
    let radial_lower = nonnegative_quotient_lower(&radial, &w2, allowance);
    let global = minor.mul_add(-minor, major * major);
    let rho_lower = radial_lower.sqrt();
    let factor_lower = (2.0 * major).mul_add(rho_lower, norm_lower + global) - allowance;
    // Away from the rotation axis, the positive-radius profile and the
    // reflected profile are distinct. For a spindle/horn torus the
    // competing quartic factor must be strictly separated locally; there
    // is no globally positive lower bound for that factor.
    if major <= minor && (rho_lower <= 0.0 || factor_lower <= 0.0) {
        return None;
    }
    Some((polynomial, factor_lower))
}

pub(crate) fn valid(curve: &BsplineCurve<Vector4>) -> bool {
    let cp = curve.control_points();
    let knots = curve.knot_vector();
    let n = cp.len();
    if n < 2 || knots.len() <= n + 1 {
        return false;
    }
    let degree = knots.len() - n - 1;
    degree > 0
        && degree < n
        && degree <= MAX_PROOF_DEGREE
        && knots.iter().all(|x| x.is_finite())
        && knots.iter().zip(knots.iter().skip(1)).all(|(a, b)| a <= b)
        && knots[degree] < knots[n]
        && cp
            .iter()
            .all(|p| [p.x, p.y, p.z, p.w].iter().all(|x| x.is_finite()) && p.w > 0.0)
}

fn valid_axis(axis: Vector3) -> bool {
    axis.magnitude2().is_finite()
        && (axis.magnitude2() - 1.0).abs() <= DEFAULT_NUMERICAL_TOLERANCES.analytic_curve_axis_unit
}
fn finite_point(p: Point3) -> bool { [p.x, p.y, p.z].iter().all(|x| x.is_finite()) }

// Refuse cases in which floating-point conditioning could swallow a genuine
// geometric departure smaller than the arithmetic error of the implicit
// polynomial. The Bernstein hull bounds are algebraic; this check supplies
// a separate arithmetic safety margin before relying on those bounds.
fn well_conditioned(points: &[[f64; 4]], support: AnalyticSupport, tolerance: f64) -> bool {
    let min_weight = points.iter().map(|p| p[3]).fold(f64::INFINITY, f64::min);
    let max_weight = points.iter().map(|p| p[3]).fold(0.0_f64, f64::max);
    if min_weight <= 0.0 || !min_weight.is_finite() {
        return false;
    }
    let weight_ratio = max_weight / min_weight;
    let location_scale = points
        .iter()
        .flat_map(|p| p[..3].iter().map(move |v| v.abs() / p[3]))
        .fold(1.0_f64, f64::max);
    let reference_scale = match support {
        AnalyticSupport::Plane { origin, .. } => [origin.x, origin.y, origin.z, 0.0, 0.0],
        AnalyticSupport::Sphere { center, radius } => [center.x, center.y, center.z, radius, 0.0],
        AnalyticSupport::Cylinder { origin, radius, .. } => {
            [origin.x, origin.y, origin.z, radius, 0.0]
        }
        AnalyticSupport::Cone { apex, slope, .. } => [apex.x, apex.y, apex.z, slope, 0.0],
        AnalyticSupport::Torus {
            center,
            major_radius,
            minor_radius,
            ..
        } => [center.x, center.y, center.z, major_radius, minor_radius],
    }
    .into_iter()
    .map(f64::abs)
    .fold(1.0_f64, f64::max);
    let scale = location_scale.max(reference_scale);
    let degree = points
        .len()
        .saturating_sub(1)
        .to_f64()
        .unwrap_or(f64::INFINITY);
    let operation_budget = 256.0 * (degree + 1.0).powi(2);
    let resolution_floor = (operation_budget * f64::EPSILON) * scale * weight_ratio;
    resolution_floor.is_finite() && tolerance > resolution_floor
}

/// Bounds on the signed squared-radius residual. The inner side of a
/// distance tube is truncated at zero: a radius smaller than the physical
/// allowance is not a degenerate carrier. Angular/topological evidence is
/// established separately by the bounded curve certificate.
#[derive(Clone, Copy)]
struct ResidualBand {
    lower: f64,
    upper: f64,
}

impl ResidualBand {
    const fn symmetric(limit: f64) -> Self {
        Self {
            lower: -limit,
            upper: limit,
        }
    }

    fn radial(
        min_radius: f64,
        max_radius: f64,
        tolerance: f64,
        denominator_min: f64,
    ) -> Option<Self> {
        if !min_radius.is_finite()
            || min_radius <= 0.0
            || !max_radius.is_finite()
            || max_radius < min_radius
            || !denominator_min.is_finite()
            || denominator_min <= 0.0
        {
            return None;
        }
        let upper = tolerance * (2.0 * min_radius + tolerance) * denominator_min;
        let lower = if max_radius <= tolerance {
            // Every nonnegative radial distance already satisfies the
            // inner bound when the entire reference radius is <= tolerance.
            f64::NEG_INFINITY
        } else {
            // For a varying cone radius, the smallest nontrivial inner
            // threshold occurs at max(min_radius, tolerance).
            -tolerance * 2.0_f64.mul_add(min_radius.max(tolerance), -tolerance) * denominator_min
        };
        (upper.is_finite() && upper > 0.0 && lower < 0.0).then_some(Self { lower, upper })
    }

    fn contains(self, residual: f64) -> bool {
        residual.is_finite() && residual >= self.lower && residual <= self.upper
    }
}

fn cone_bound(
    points: &[[f64; 4]],
    apex: Point3,
    axis: Vector3,
    slope: f64,
    positive_nappe: bool,
    tolerance: f64,
    min_w: f64,
) -> Option<(Vec<f64>, ResidualBand)> {
    if !finite_point(apex) || !valid_axis(axis) || !slope.is_finite() || slope <= 0.0 {
        return None;
    }
    let axial = centered(points, apex, axis)?;
    let mut min_radius = f64::INFINITY;
    let mut max_radius = f64::NEG_INFINITY;
    for (a, p) in axial.iter().zip(points) {
        let radius = slope * (if positive_nappe { *a } else { -*a }) / p[3];
        if !radius.is_finite() || radius <= 0.0 {
            return None;
        }
        min_radius = min_radius.min(radius);
        max_radius = max_radius.max(radius);
    }
    let band = ResidualBand::radial(min_radius, max_radius, tolerance, min_w * min_w)?;
    Some((cone(points, apex, axis, slope)?, band))
}

fn torus_bound(
    points: &[[f64; 4]],
    center: Point3,
    axis: Vector3,
    major_radius: f64,
    minor_radius: f64,
    tolerance: f64,
    min_w: f64,
) -> Option<(Vec<f64>, ResidualBand)> {
    if !finite_point(center)
        || !valid_axis(axis)
        || !major_radius.is_finite()
        || !minor_radius.is_finite()
        || major_radius <= 0.0
        || minor_radius <= 0.0
    {
        return None;
    }
    // F = (tube_distance^2-r^2)*((rho+R)^2+z^2-r^2).
    // For a ring torus the second factor is globally positive. For a
    // horn/spindle torus, only a locally positive, separated factor admits
    // the positive-radial sheet; the reflected sheet is not interchangeable.
    let (polynomial, factor_lower) = torus(points, center, axis, major_radius, minor_radius)?;
    let band = ResidualBand::radial(
        minor_radius,
        minor_radius,
        tolerance,
        factor_lower * min_w.powi(4),
    )?;
    Some((polynomial, band))
}

fn prove_span(points: &[[f64; 4]], support: AnalyticSupport, tolerance: f64) -> CurveIncidence {
    let min_w = points.iter().map(|p| p[3]).fold(f64::INFINITY, f64::min);
    if !min_w.is_finite() || min_w <= 0.0 || !well_conditioned(points, support, tolerance) {
        return CurveIncidence::Unsupported;
    }
    let result = match support {
        AnalyticSupport::Plane { origin, normal } => {
            if !finite_point(origin) || !valid_axis(normal) {
                return CurveIncidence::Unsupported;
            }
            centered(points, origin, normal)
                .map(|p| (p, ResidualBand::symmetric(tolerance * min_w)))
        }
        AnalyticSupport::Cylinder {
            origin,
            axis,
            radius,
        } => {
            if !finite_point(origin) || !valid_axis(axis) || !radius.is_finite() || radius <= 0.0 {
                return CurveIncidence::Unsupported;
            }
            quadric(points, origin, Some(axis), radius * radius).zip(ResidualBand::radial(
                radius,
                radius,
                tolerance,
                min_w * min_w,
            ))
        }
        AnalyticSupport::Sphere { center, radius } => {
            if !finite_point(center) || !radius.is_finite() || radius <= 0.0 {
                return CurveIncidence::Unsupported;
            }
            quadric(points, center, None, radius * radius).zip(ResidualBand::radial(
                radius,
                radius,
                tolerance,
                min_w * min_w,
            ))
        }
        AnalyticSupport::Cone {
            apex,
            axis,
            slope,
            positive_nappe,
        } => cone_bound(points, apex, axis, slope, positive_nappe, tolerance, min_w),
        AnalyticSupport::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } => torus_bound(
            points,
            center,
            axis,
            major_radius,
            minor_radius,
            tolerance,
            min_w,
        ),
    };
    let Some((poly, bound)) = result else {
        return CurveIncidence::Unsupported;
    };
    if !bound.upper.is_finite() || bound.upper <= 0.0 || bound.lower.is_nan() || bound.lower >= 0.0
    {
        return CurveIncidence::Unsupported;
    }
    if poly.iter().all(|&x| bound.contains(x)) {
        CurveIncidence::Proven
    } else {
        CurveIncidence::NotProven
    }
}

/// Proves a global bounded-deviation claim for every knot span of a NURBS curve.
///
/// The curve and analytic support must be independently validated. A global
/// proof is sufficient for a trimmed edge, but not necessary: trimming a
/// partially off-carrier parent must instead use a separate range restriction.
#[must_use = "The returned incidence certificate records complete-domain NURBS support agreement."]
pub fn certify_nurbs_curve_on_support(
    curve: &NurbsCurve<Vector4>,
    support: AnalyticSupport,
    tolerance: f64,
) -> CurveIncidence {
    if !tolerance.is_finite() || tolerance <= 0.0 || !valid(curve.non_rationalized()) {
        return CurveIncidence::Unsupported;
    }
    let Some(pieces) = proof_bezier_spans(curve.non_rationalized()) else {
        return CurveIncidence::Unsupported;
    };
    for piece in &pieces {
        let result = prove_span(&piece.controls, support, tolerance);
        if result != CurveIncidence::Proven {
            return result;
        }
    }
    CurveIncidence::Proven
}

/// Weight-one embedding of a polynomial B-spline; same complete-domain proof.
#[must_use = "The returned incidence certificate records complete-domain B-spline support agreement."]
pub fn certify_bspline_curve_on_support(
    curve: &BsplineCurve<Point3>,
    support: AnalyticSupport,
    tolerance: f64,
) -> CurveIncidence {
    certify_nurbs_curve_on_support(&NurbsCurve::from(curve.clone()), support, tolerance)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64, z: f64) -> Point3 { Point3::new(x, y, z) }
    fn point_support() -> AnalyticSupport {
        AnalyticSupport::Plane {
            origin: p(0.0, 0.0, 0.0),
            normal: Vector3::unit_z(),
        }
    }
    fn rational_circle(radius: f64) -> NurbsCurve<Vector4> {
        let q = 0.5_f64.sqrt();
        NurbsCurve::new(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(2),
            vec![
                Vector4::new(radius, 0.0, 0.0, 1.0),
                Vector4::new(radius * q, radius * q, 0.0, q),
                Vector4::new(0.0, radius, 0.0, 1.0),
            ],
        ))
    }
    #[test]
    fn cubic_polynomial_on_plane_proves_whole_curve() {
        let curve = BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(3),
            vec![
                p(0.0, 0.0, 0.0),
                p(1.0, 5.0, 0.0),
                p(2.0, -5.0, 0.0),
                p(3.0, 0.0, 0.0),
            ],
        );
        assert_eq!(
            certify_bspline_curve_on_support(&curve, point_support(), 1.0e-7),
            CurveIncidence::Proven
        );
        let mut bumped = curve;
        if let Some(second) = bumped.control_points_mut().nth(1) {
            second.z = 0.01;
        }
        assert_eq!(
            certify_bspline_curve_on_support(&bumped, point_support(), 1.0e-7),
            CurveIncidence::NotProven
        );
    }

    #[test]
    fn circular_rational_quadratic_proves_plane_cylinder_and_sphere() {
        let curve = rational_circle(2.0);
        let support = [
            point_support(),
            AnalyticSupport::Cylinder {
                origin: p(0.0, 0.0, 0.0),
                axis: Vector3::unit_z(),
                radius: 2.0,
            },
            AnalyticSupport::Sphere {
                center: p(0.0, 0.0, 0.0),
                radius: 2.0,
            },
        ];
        for s in support {
            assert_eq!(
                certify_nurbs_curve_on_support(&curve, s, 1.0e-7),
                CurveIncidence::Proven
            );
        }
        let wrong = AnalyticSupport::Cylinder {
            origin: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radius: 2.01,
        };
        assert_eq!(
            certify_nurbs_curve_on_support(&curve, wrong, 1.0e-7),
            CurveIncidence::NotProven
        );
    }

    #[test]
    fn small_positive_carriers_do_not_disappear_inside_the_distance_budget() {
        let tolerance = 0.01;
        for radius in [0.001, 0.009_999_999_999_999_9, 0.01, 0.1] {
            let curve = rational_circle(radius);
            let center = p(0.0, 0.0, 0.0);
            let axis = Vector3::unit_z();
            let supports = [
                AnalyticSupport::Cylinder {
                    origin: center,
                    axis,
                    radius,
                },
                AnalyticSupport::Sphere { center, radius },
            ];
            for support in supports {
                assert_eq!(
                    certify_nurbs_curve_on_support(&curve, support, tolerance),
                    CurveIncidence::Proven,
                );
                let far = rational_circle(radius + 2.0 * tolerance);
                assert_ne!(
                    certify_nurbs_curve_on_support(&far, support, tolerance),
                    CurveIncidence::Proven,
                );
            }
            let frame = CircularArcFrame::new(center, axis, radius, p(radius, 0.0, 0.0), tolerance)
                .expect("valid positive circle frame");
            let coverage =
                certify_circular_arc_coverage(&curve, frame).expect("whole quarter-circle");
            assert!(coverage.forward);
            assert!((coverage.sweep_rad - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
            let proposal = propose_circle(curve.non_rationalized(), tolerance)
                .expect("noncollinear circle witnesses");
            assert!((proposal.radius - radius).abs() < 1e-12);
        }
    }

    #[test]
    fn circle_between_sample_deviation_cannot_pass_bernstein_bound() {
        let mut curve = rational_circle(2.0);
        curve.control_points_mut().nth(1).expect("middle control").x += 0.01;
        let cylinder = AnalyticSupport::Cylinder {
            origin: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radius: 2.0,
        };
        assert_eq!(
            certify_nurbs_curve_on_support(&curve, cylinder, 1.0e-7),
            CurveIncidence::NotProven
        );
    }

    #[test]
    fn cone_generatrix_is_proven_only_on_correct_nappe() {
        let curve = BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(1),
            vec![p(1.0, 0.0, 1.0), p(2.0, 0.0, 2.0)],
        );
        let cone = AnalyticSupport::Cone {
            apex: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            slope: 1.0,
            positive_nappe: true,
        };
        assert_eq!(
            certify_bspline_curve_on_support(&curve, cone, 1.0e-7),
            CurveIncidence::Proven
        );
        let opposite = AnalyticSupport::Cone {
            apex: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            slope: 1.0,
            positive_nappe: false,
        };
        assert_eq!(
            certify_bspline_curve_on_support(&curve, opposite, 1.0e-7),
            CurveIncidence::Unsupported
        );
    }

    #[test]
    fn ring_torus_outer_equatorial_circle_is_proven() {
        let circle = rational_circle(4.0);
        let ring = AnalyticSupport::Torus {
            center: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            major_radius: 3.0,
            minor_radius: 1.0,
        };
        assert_eq!(
            certify_nurbs_curve_on_support(&circle, ring, 1.0e-7),
            CurveIncidence::Proven
        );
        let wrong = AnalyticSupport::Torus {
            center: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            major_radius: 3.2,
            minor_radius: 1.0,
        };
        assert_eq!(
            certify_nurbs_curve_on_support(&circle, wrong, 1.0e-7),
            CurveIncidence::NotProven
        );
    }

    #[test]
    fn spindle_torus_certifies_only_regular_positive_radius_sheet() {
        for major in [1.0, 2.0] {
            let minor = 2.0;
            let support = AnalyticSupport::Torus {
                center: p(0.0, 0.0, 0.0),
                axis: Vector3::unit_z(),
                major_radius: major,
                minor_radius: minor,
            };
            assert_eq!(
                certify_nurbs_curve_on_support(&rational_circle(major + minor), support, 1.0e-7),
                CurveIncidence::Proven
            );
            if major < minor {
                // The reflected spindle sheet satisfies the quartic but
                // not (rho-R)^2+z^2=r^2.
                assert_ne!(
                    certify_nurbs_curve_on_support(
                        &rational_circle(minor - major),
                        support,
                        1.0e-7
                    ),
                    CurveIncidence::Proven
                );
            }
        }
    }

    #[test]
    fn tight_hole_torus_uses_local_quartic_factor_bound() {
        let ring = AnalyticSupport::Torus {
            center: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            major_radius: 1.0001,
            minor_radius: 1.0,
        };
        let near = rational_circle(2.00010001);
        let far = rational_circle(2.0001002);
        assert_eq!(
            certify_nurbs_curve_on_support(&near, ring, 1.0e-7),
            CurveIncidence::Proven
        );
        assert_eq!(
            certify_nurbs_curve_on_support(&far, ring, 1.0e-7),
            CurveIncidence::NotProven
        );
    }

    #[test]
    fn multiple_rational_quadratic_spans_are_all_checked() {
        let q = 0.5_f64.sqrt();
        let spline = NurbsCurve::new(BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
            vec![
                Vector4::new(1.0, 0.0, 0.0, 1.0),
                Vector4::new(q, q, 0.0, q),
                Vector4::new(0.0, 1.0, 0.0, 1.0),
                Vector4::new(-q, q, 0.0, q),
                Vector4::new(-1.0, 0.0, 0.0, 1.0),
            ],
        ));
        let circle = AnalyticSupport::Cylinder {
            origin: p(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radius: 1.0,
        };
        assert_eq!(
            certify_nurbs_curve_on_support(&spline, circle, 1.0e-7),
            CurveIncidence::Proven
        );
        let mut changed = spline;
        changed
            .control_points_mut()
            .nth(3)
            .expect("fourth control")
            .x -= 0.1;
        assert_eq!(
            certify_nurbs_curve_on_support(&changed, circle, 1.0e-7),
            CurveIncidence::NotProven
        );
    }

    #[test]
    fn malformed_and_nonfinite_splines_refuse() {
        let wrong = NurbsCurve::new(BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 1.0, 1.0]),
            vec![
                Vector4::new(0.0, 0.0, 0.0, 0.0),
                Vector4::new(1.0, 0.0, 0.0, 1.0),
            ],
        ));
        assert_eq!(
            certify_nurbs_curve_on_support(&wrong, point_support(), 1.0e-7),
            CurveIncidence::Unsupported
        );
        assert_eq!(
            certify_nurbs_curve_on_support(&rational_circle(1.0), point_support(), f64::NAN),
            CurveIncidence::Unsupported
        );
        assert_eq!(
            certify_nurbs_curve_on_support(&rational_circle(1.0), point_support(), -1.0),
            CurveIncidence::Unsupported
        );
    }

    #[test]
    fn near_distinct_knots_prove_and_overmultiplicity_refuses() {
        let controls = vec![
            p(0.0, 0.0, 0.0),
            p(0.25, 0.0, 0.0),
            p(0.75, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
        ];
        let near_distinct = BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.5, 0.5 + 1.0e-9, 1.0, 1.0]),
            controls.clone(),
        );
        assert_eq!(
            certify_bspline_curve_on_support(&near_distinct, point_support(), 1.0e-7),
            CurveIncidence::Proven,
        );
        let too_many = BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0]),
            vec![
                p(0.0, 0.0, 0.0),
                p(0.2, 0.0, 0.0),
                p(0.3, 0.0, 0.0),
                p(0.7, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
            ],
        );
        assert_eq!(
            certify_bspline_curve_on_support(&too_many, point_support(), 1.0e-7),
            CurveIncidence::Unsupported,
        );
    }

    #[test]
    fn unresolvable_large_coordinates_do_not_masquerade_as_proofs() {
        let huge = 1.0e12;
        let curve = rational_circle(huge);
        let sphere = AnalyticSupport::Sphere {
            center: p(0.0, 0.0, 0.0),
            radius: huge,
        };
        assert_eq!(
            certify_nurbs_curve_on_support(&curve, sphere, 1.0e-9),
            CurveIncidence::Unsupported,
        );
        // A range wide enough to resolve at this scale is still allowed.
        assert_eq!(
            certify_nurbs_curve_on_support(&curve, sphere, 1.0),
            CurveIncidence::Proven,
        );
    }
}
