//! Rational ruled screw strips: exact transverse circles, bounded axial
//! approximation. Constant-radius curves use the same homogeneous basis as
//! the surface, allowing shared cylinder/screw boundary construction.

use super::ScrewCarrier;
use crate::{
    BsplineCurve, BsplineSurface, InnerSpace, KnotVector, NurbsCurve, NurbsSurface, Vector4,
    usize_to_f64,
};
use std::f64::consts::FRAC_PI_2;

/// Finite rational screw carrier, before any source-domain trim construction.
#[derive(Clone, Debug)]
pub struct ScrewStripApproximation {
    /// Rational ruled surface with radius as its second parameter.
    pub surface: NurbsSurface<Vector4>,
    /// Proven upper bound on axial discrepancy from the ideal screw carrier.
    pub max_axial_error: f64,
    carrier: ScrewCarrier,
    angle_breaks: Vec<f64>,
    radius_range: [f64; 2],
}

impl ScrewStripApproximation {
    /// Number of exact circular spans in the angular direction.
    #[must_use = "span count describes the approximation complexity"]
    pub const fn segment_count(&self) -> usize { self.angle_breaks.len() - 1 }

    /// Convert a physical unwrapped azimuth to its rational-circle parameter.
    /// The spline knot positions are angular breakpoints, but between them
    /// the parameter is not the physical azimuth.
    #[must_use = "the parameter is required for consistent surface and seam evaluation"]
    pub fn parameter_at_angle(&self, theta: f64) -> Option<f64> {
        let first = *self.angle_breaks.first()?;
        let last = *self.angle_breaks.last()?;
        if !theta.is_finite() || theta < first || theta > last {
            return None;
        }
        let i = self.angle_breaks.partition_point(|&angle| angle <= theta);
        if i == self.angle_breaks.len() {
            return Some(last);
        }
        let a = self.angle_breaks[i - 1];
        let b = self.angle_breaks[i];
        let half = (b - a) * 0.5;
        let mid = a + half;
        let q = ((theta - mid) * 0.5).tan() / (half * 0.5).tan();
        Some((b - a).mul_add(1.0_f64.midpoint(q), a).clamp(a, b))
    }

    /// Native rational helix at a constant radius, with exactly the same
    /// angular basis and control rule as the strip. Its transverse locus is
    /// an exact circle, including between source samples.
    #[must_use = "the curve can be shared with a coaxial cylindrical carrier"]
    pub fn constant_radius_curve(&self, radius: f64) -> Option<NurbsCurve<Vector4>> {
        if !radius.is_finite() || radius < self.radius_range[0] || radius > self.radius_range[1] {
            return None;
        }
        let (knots, control) = angular_net(self.carrier, &self.angle_breaks, radius)?;
        Some(NurbsCurve::new(BsplineCurve::new(knots, control).ok()?))
    }
}

// For a symmetric circular span [-a,a], set T=tan(a/2), q=2t-1.
// Physical azimuth = 2 atan(qT). The rational interpolation of endpoint
// heights uses angle a*q*(1+T²)/(1+q²T²). Subtracting their integral
// representations gives a numerator (1-q²)(T²-s²) with denominator >=1.
// The difference is bounded by (4/3)*|q|*(1-q²)*T³ <= 8*T³/(9*sqrt(3)).
fn axial_bound(advance: f64, span: f64) -> f64 {
    advance.abs() * (8.0 / (9.0 * 3.0_f64.sqrt())) * (span * 0.25).tan().powi(3)
}

fn angular_net(
    carrier: ScrewCarrier,
    breaks: &[f64],
    radius: f64,
) -> Option<(KnotVector, Vec<Vector4>)> {
    let first = *breaks.first()?;
    let last = *breaks.last()?;
    let mut knots = vec![first; 3];
    let mut controls = Vec::new();
    let control = |theta: f64, weight: f64| {
        let (sin, cos) = theta.sin_cos();
        let radial = carrier.reference * cos + carrier.axis.cross(carrier.reference) * sin;
        let axial = carrier.advance.mul_add(
            theta,
            carrier.radial_slope.mul_add(radius, carrier.intercept),
        );
        let base = carrier.origin + carrier.axis * axial;
        // Homogeneous tangent-intersection control: middle circle weight
        // multiplies the axis point but cancels the transverse secant.
        let point = Vector4::new(
            base.x.mul_add(weight, radial.x * radius),
            base.y.mul_add(weight, radial.y * radius),
            base.z.mul_add(weight, radial.z * radius),
            weight,
        );
        [point.x, point.y, point.z, point.w]
            .into_iter()
            .all(f64::is_finite)
            .then_some(point)
    };
    controls.push(control(first, 1.0)?);
    for (span, pair) in breaks.windows(2).enumerate() {
        let half = 0.5 * (pair[1] - pair[0]);
        controls.push(control(pair[0] + half, half.cos())?);
        controls.push(control(pair[1], 1.0)?);
        if span + 2 < breaks.len() {
            knots.extend([pair[1]; 2]);
        }
    }
    knots.extend([last; 3]);
    Some((KnotVector::from(knots), controls))
}

impl ScrewCarrier {
    /// Construct a finite rational ruled strip over the supplied unwrapped
    /// angular and radial ranges. The bound is an axial distance, with exact
    /// transverse projection. This does not certify a trimmed source domain.
    #[must_use = "the returned approximation carries its own error bound"]
    pub fn approximate_strip(
        self,
        angle_range: [f64; 2],
        radius_range: [f64; 2],
        axial_budget: f64,
        max_segments: usize,
    ) -> Option<ScrewStripApproximation> {
        let [lo, hi] = angle_range;
        let [rmin, rmax] = radius_range;
        let span = hi - lo;
        if !lo.is_finite()
            || !hi.is_finite()
            || !span.is_finite()
            || span <= 0.0
            || !rmin.is_finite()
            || !rmax.is_finite()
            || rmin <= 0.0
            || rmax <= rmin
            || !axial_budget.is_finite()
            || axial_budget <= 0.0
            || max_segments == 0
            || !self.advance.is_finite()
            || !self.radial_slope.is_finite()
            || !self.intercept.is_finite()
            || (self.axis.magnitude2() - 1.0).abs() > crate::KERNEL_EPSILON
            || (self.reference.magnitude2() - 1.0).abs() > crate::KERNEL_EPSILON
            || self.axis.dot(self.reference).abs() > crate::KERNEL_EPSILON
        {
            return None;
        }
        let mut count = 1_usize;
        loop {
            let step = span / usize_to_f64(count);
            if step <= FRAC_PI_2 && axial_bound(self.advance, step) <= axial_budget {
                break;
            }
            if count == max_segments {
                return None;
            }
            count = count.saturating_mul(2).min(max_segments);
        }
        let mut breaks = (0..count)
            .map(|i| span.mul_add(usize_to_f64(i) / usize_to_f64(count), lo))
            .collect::<Vec<_>>();
        breaks.push(hi);
        let mut error = 0.0_f64;
        for pair in breaks.windows(2) {
            let step = pair[1] - pair[0];
            if step <= 0.0 || step > FRAC_PI_2 {
                return None;
            }
            error = error.max(axial_bound(self.advance, step));
        }
        if !error.is_finite() || error > axial_budget {
            return None;
        }
        let (knots, left) = angular_net(self, &breaks, rmin)?;
        let (_, right) = angular_net(self, &breaks, rmax)?;
        let control = left
            .into_iter()
            .zip(right)
            .map(|(a, b)| vec![a, b])
            .collect();
        let radius_knots = KnotVector::from(vec![rmin, rmin, rmax, rmax]);
        let surface = NurbsSurface::new(BsplineSurface::new((knots, radius_knots), control).ok()?);
        Some(ScrewStripApproximation {
            surface,
            max_axial_error: error,
            carrier: self,
            angle_breaks: breaks,
            radius_range,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::sample_fit::normal_basis;
    use crate::{ParametricCurve, ParametricSurface, Point3, Vector3};
    use std::f64::consts::TAU;

    #[test]
    fn rational_screw_strip_preserves_exact_radius_and_shared_curve()
    -> Result<(), Box<dyn std::error::Error>> {
        let axis = Vector3::new(1.0, -2.0, 3.0).normalize();
        let (reference, _) = normal_basis(axis);
        let carrier = ScrewCarrier {
            origin: Point3::new(19.0, -3.0, 7.0),
            axis,
            reference,
            advance: -0.13,
            radial_slope: 0.58,
            intercept: 3.0,
        };
        let angular = [-0.3, 5.2 * TAU];
        let radial = [2.67, 3.1];
        let budget = 1.0e-4;
        let strip = carrier
            .approximate_strip(angular, radial, budget, 1024)
            .ok_or("missing strip")?;
        assert!(strip.max_axial_error <= budget);
        assert!(strip.segment_count() > 1);
        assert!(
            carrier
                .approximate_strip(angular, radial, budget, 1)
                .is_none()
        );
        for radius in [radial[0], 2.8, radial[1]] {
            let curve = strip
                .constant_radius_curve(radius)
                .ok_or("missing shared curve")?;
            for i in 0..=1024 {
                let theta = (angular[1] - angular[0]).mul_add(usize_to_f64(i) / 1024.0, angular[0]);
                let u = strip
                    .parameter_at_angle(theta.min(angular[1]))
                    .ok_or("missing chart parameter")?;
                let expected = carrier.point(theta, radius);
                let actual = strip.surface.evaluate(u, radius);
                let from_curve = curve.evaluate(u);
                assert!((actual - from_curve).magnitude() < 1.0e-10);
                let offset = actual - carrier.origin;
                let axial = offset.dot(axis);
                let transverse = offset - axis * axial;
                assert!((transverse.magnitude() - radius).abs() < 1.0e-10);
                assert!((actual - expected).magnitude() <= strip.max_axial_error + 1.0e-10);
            }
        }
        Ok(())
    }
}
