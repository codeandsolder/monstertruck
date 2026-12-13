//! Exact positive-weight affine circular arcs in homogeneous coordinates.
//!
//! A circle's authored center and basis determine the carrier; nearby
//! topological endpoints must never trigger a new three-point circle fit.

use crate::prelude::{
    AffinePoint, BsplineCurve, KnotVector, Matrix4, NurbsCurve, Point3, Vector3, Vector4,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Oriented circle through three points, with the arc traversing the transit
/// point between its endpoints.
#[derive(Clone, Copy, Debug)]
pub struct ThreePointArc {
    /// Center of the supporting circle.
    pub center: Point3,
    /// Unit normal oriented along the requested traversal.
    pub axis: Vector3,
    /// Positive sweep in radians.
    pub sweep: f64,
}

/// Fit a circle through three finite, distinct, noncollinear points.
///
/// Solve in a chord-aligned orthonormal basis, rather than forming a Gram
/// determinant proportional to the fourth power of the radius. Reject
/// ill-conditioned chord angles using a dimensionless roundoff threshold.
#[must_use = "Use only a successfully constructed circular arc."]
pub fn arc_through_three_points(
    start: Point3,
    end: Point3,
    transit: Point3,
) -> Option<ThreePointArc> {
    use monstertruck_core::scalar::norm3;
    let length = |v: Vector3| norm3([v.x, v.y, v.z]);
    let first = start - transit;
    let second = end - transit;
    let first_length = length(first);
    let second_length = length(second);
    if ![first_length, second_length]
        .into_iter()
        .all(|value| value.is_finite() && value > 0.0)
    {
        return None;
    }
    let first_unit = first / first_length;
    let second_unit = second / second_length;
    let normal = second_unit.cross(&first_unit);
    let sine_squared = normal.norm_squared();
    if !sine_squared.is_finite() || sine_squared <= f64::EPSILON {
        return None;
    }
    let sine = sine_squared.sqrt();
    let cosine = first_unit.dot(&second_unit);
    let axis = normal / sine;
    let transverse = first_unit.cross(&axis);
    let first_half = first_length * 0.5;
    let offset = (-cosine).mul_add(first_half, second_length * 0.5) / sine;
    let center = transit + (first_unit * first_half + transverse * offset);
    let sweep = 2.0 * sine.atan2(-cosine);
    let radius = length(start - center);
    ([center.x, center.y, center.z, sweep, radius]
        .into_iter()
        .all(f64::is_finite)
        && radius > 0.0
        && sweep > 0.0
        && sweep < TAU)
        .then_some(ThreePointArc {
            center,
            axis,
            sweep,
        })
}

/// Transform a unit circle to a given center, radial start, and oriented
/// unit normal.
///
/// Shift the axial origin onto the start point's plane.
#[must_use = "Apply the returned circular frame to the unit curve."]
pub fn circle_arc_transform(start: Point3, center: Point3, axis: Vector3) -> Matrix4 {
    let center = center + axis.dot(&(start - center)) * axis;
    let radial = start - center;
    Matrix4::from_columns(&[
        radial.push(0.0),
        axis.cross(&radial).push(0.0),
        axis.push(0.0),
        center.to_homogeneous(),
    ])
}

/// Construct a directed circular arc or its nonsingular affine image.
///
/// The supplied radial basis vectors already include scale. Minor arcs use
/// a smooth quadratic parameterization with interior knots; major arcs
/// split at quarter turns to keep all rational weights strictly positive.
#[must_use = "The returned rational curve is the constructed arc."]
pub fn affine_arc(
    origin: Point3,
    x: Vector3,
    y: Vector3,
    sweep: f64,
) -> Option<NurbsCurve<Vector4>> {
    if !sweep.is_finite()
        || sweep == 0.0
        || sweep.abs() > TAU
        || !x.cross(&y).norm_squared().is_finite()
        || x.cross(&y).norm_squared() <= 0.0
    {
        return None;
    }
    if sweep.abs() <= PI {
        let (sin_half, cos_half) = (0.5 * sweep).sin_cos();
        let (sin, cos) = sweep.sin_cos();
        let mut curve = NurbsCurve::new(
            BsplineCurve::new(
                KnotVector::bezier_knot(2),
                vec![
                    (origin.position_vector() + x).push(1.0),
                    (origin.position_vector() * cos_half + x * cos_half + y * sin_half)
                        .push(cos_half),
                    (origin.position_vector() + x * cos + y * sin).push(1.0),
                ],
            )
            .ok()?,
        );
        // Knot insertion preserves the homogeneous conic exactly, including
        // semicircles whose original middle weight is nearly zero.
        for knot in [0.25, 0.5, 0.75] {
            curve.add_knot(knot);
        }
        return curve
            .control_points()
            .iter()
            .all(|h| h.w > 0.0 && [h.x, h.y, h.z, h.w].into_iter().all(f64::is_finite))
            .then_some(curve);
    }
    let count = (1..=4).find(|n| sweep.abs() <= f64::from(*n) * FRAC_PI_2)?;
    let step = sweep / f64::from(count);
    let weight = (0.5 * step).cos();
    let control = |angle: f64, w: f64| {
        let (sin, cos) = angle.sin_cos();
        let h = origin.position_vector() * w + x * cos + y * sin;
        h.push(w)
    };
    let mut controls = vec![control(0.0, 1.0)];
    let mut knots = vec![0.0; 3];
    for i in 0..count {
        let start = f64::from(i) * step;
        controls.push(control(step.mul_add(0.5, start), weight));
        controls.push(control(start + step, 1.0));
        let knot = f64::from(i + 1) / f64::from(count);
        knots.extend([knot; 2]);
    }
    knots.push(1.0);
    if controls
        .iter()
        .any(|h| !h.x.is_finite() || !h.y.is_finite() || !h.z.is_finite())
    {
        return None;
    }
    Some(NurbsCurve::new(
        BsplineCurve::new(KnotVector::from(knots), controls).ok()?,
    ))
}

#[cfg(test)]
mod three_point_arc_tests {
    use super::*;
    use monstertruck_core::scalar::norm3;

    #[test]
    fn three_point_circle_support_spans_many_orders_of_magnitude() {
        for radius in [1.0e-150, 1.0e-10, 1.0, 1.0e10, 1.0e150] {
            let start = Point3::new(radius, 0.0, 0.0);
            let end = Point3::new(0.0, radius, 0.0);
            let transit = Point3::new(
                radius * std::f64::consts::FRAC_1_SQRT_2,
                radius * std::f64::consts::FRAC_1_SQRT_2,
                0.0,
            );
            let result = arc_through_three_points(start, end, transit);
            assert!(result.is_some_and(|arc| {
                norm3([
                    arc.center.x / radius,
                    arc.center.y / radius,
                    arc.center.z / radius,
                ]) < 1.0e-12
                    && arc.axis.z > 0.0
                    && (arc.sweep - FRAC_PI_2).abs() < 1.0e-12
            }));
        }
    }

    #[test]
    fn three_point_circle_selects_major_arc_and_rejects_degenerate_chords() {
        let start = Point3::new(1.0, 0.0, 0.0);
        let end = Point3::new(0.0, 1.0, 0.0);
        let transit = Point3::new(-1.0, 0.0, 0.0);
        assert!(
            arc_through_three_points(start, end, transit).is_some_and(|arc| {
                arc.axis.z < 0.0 && (-3.0_f64).mul_add(FRAC_PI_2, arc.sweep).abs() < 1.0e-12
            })
        );
        assert!(arc_through_three_points(start, end, start).is_none());
        assert!(arc_through_three_points(start, end, start.midpoint(end)).is_none());
        assert!(arc_through_three_points(start, end, Point3::new(f64::NAN, 1.0, 0.0)).is_none());
    }
}
