//! Exact azimuth/axial registration of the authored rational quadratic
//! screw chart. The angular numerator is the square of a linear complex
//! interpolation, making its inverse analytic rather than iterative.

use super::RationalScrewMotion;
use crate::usize_to_f64;

impl RationalScrewMotion {
    fn span_parameter(self, parameter: f64) -> Option<(f64, f64)> {
        if !parameter.is_finite() || !(0.0..=1.0).contains(&parameter) {
            return None;
        }
        let count = usize_to_f64(self.spans());
        let scaled = parameter * count;
        let index = scaled.floor().min(count - 1.0);
        Some((index, (scaled - index).clamp(0.0, 1.0)))
    }

    /// Nonnegative, unwrapped angular progress in the actual rational
    /// chart, from zero to the magnitude of the signed motion angle.
    #[must_use = "Only in-domain parameters have an azimuth."]
    pub fn azimuth_at_parameter(self, parameter: f64) -> Option<f64> {
        let (index, t) = self.span_parameter(parameter)?;
        if parameter >= 1.0 {
            return Some(self.angle_rad().abs());
        }
        let step = self.angle_rad().abs() / usize_to_f64(self.spans());
        let (sin, cos) = (step * 0.5).sin_cos();
        // Numerator of the circular rational quadratic:
        // ((1-t)+t*exp(i*step/2))^2.
        let angle = 2.0 * (t * sin).atan2(t.mul_add(cos, 1.0 - t));
        Some(step.mul_add(index, angle))
    }

    /// Inverse of the nonnegative unwrapped azimuth.
    ///
    /// The formula follows by intersecting the complex chord with the ray
    /// at half the desired azimuth, and retains the exact authored rational
    /// chart.
    #[must_use = "Only in-domain angular progress has a parameter."]
    pub fn parameter_at_azimuth(self, progress_rad: f64) -> Option<f64> {
        let total = self.angle_rad().abs();
        if !progress_rad.is_finite() || progress_rad < 0.0 || progress_rad > total {
            return None;
        }
        if progress_rad >= total {
            return Some(1.0);
        }
        let count = usize_to_f64(self.spans());
        let step = total / count;
        let index = (progress_rad / step).floor().min(count - 1.0);
        let angle = (-index).mul_add(step, progress_rad).clamp(0.0, step);
        let a = (angle * 0.5).sin();
        let b = ((step - angle) * 0.5).sin();
        Some((index + a / (a + b)) / count)
    }

    /// Actual signed axial shift of the rational chart. It is not assumed
    /// linear in either the normalized parameter or the physical azimuth.
    #[must_use = "Only in-domain parameters have an axial shift."]
    pub fn axial_shift_at_parameter(self, parameter: f64) -> Option<f64> {
        let (index, t) = self.span_parameter(parameter)?;
        if parameter >= 1.0 {
            return Some(self.axial_travel_mm());
        }
        let count = usize_to_f64(self.spans());
        let w = (self.angle_rad() * 0.5 / count).cos();
        let a = 1.0 - t;
        let mixed = w * a * t;
        let q = t.mul_add(t, mixed) / 2.0_f64.mul_add(mixed, a.mul_add(a, t * t));
        Some(self.axial_travel_mm() / count * (index + q))
    }
}

/// Register a physical trim vertex on a finite rational screw curve.
///
/// Enumerate every turn, use the actual rational azimuth inverse, and reject
/// competing distant turns instead of selecting the closest sampled point.
#[must_use = "a unique finite screw parameter must be established"]
pub fn register_screw_curve_parameter(
    motion: RationalScrewMotion,
    phase: crate::prelude::Vector3,
    curve: &crate::prelude::NurbsCurve<crate::prelude::Vector4>,
    range: [f64; 2],
    point: crate::prelude::Point3,
    tolerance: f64,
) -> Option<f64> {
    use crate::prelude::*;
    if !(tolerance.is_finite()
        && tolerance > 0.0
        && range[0] >= 0.0
        && range[0] < range[1]
        && range[1] <= 1.0)
    {
        return None;
    }
    let delta = point - motion.origin();
    let radial = delta - motion.axis() * delta.dot(motion.axis());
    let radius = radial.magnitude();
    if !(radius.is_finite() && radius > 0.0) {
        return None;
    }
    let sign = motion.angle_rad().signum();
    let step = motion.angle_rad().abs() / usize_to_f64(motion.spans());
    let angle_margin = (tolerance / radius).min(0.1);
    let mut candidates = Vec::new();
    for index in 0..motion.spans() {
        let i = usize_to_f64(index);
        let (sine, cosine) = (i * step * sign).sin_cos();
        let x = phase * cosine + motion.axis().cross(phase) * sine;
        let angle = motion.axis().dot(x.cross(radial)).atan2(x.dot(radial)) * sign;
        if angle < -angle_margin || angle > step + angle_margin {
            continue;
        }
        let progress = step
            .mul_add(i, angle.clamp(0.0, step))
            .min(motion.angle_rad().abs());
        let t = motion
            .parameter_at_azimuth(progress)?
            .clamp(range[0], range[1]);
        let fit = curve.evaluate(t).distance(point);
        if fit <= tolerance {
            candidates.push((t, fit));
        }
    }
    candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
    candidates.dedup_by(|a, b| (a.0 - b.0).abs() <= 64.0 * f64::EPSILON);
    let best = candidates.iter().min_by(|a, b| a.1.total_cmp(&b.1))?;
    candidates
        .iter()
        .all(|p| (p.0 - best.0).abs() * motion.angle_rad().abs() <= 2.0 * angle_margin)
        .then_some(best.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::*;

    #[test]
    fn exact_screw_azimuth_and_axial_registration_matches_rational_curve() -> anyhow::Result<()> {
        let origin = Point3::new(0.1, 2.0, -0.5);
        let axis = Vector3::new(1.0, 2.0, -3.0).normalize();
        let radial = axis.cross(Vector3::unit_x()).normalize();
        for angle in [-17.2, 17.2] {
            for travel in [-3.6, 3.6] {
                let motion = RationalScrewMotion::new(origin, axis, angle, travel, 13)
                    .ok_or_else(|| anyhow::anyhow!("valid screw"))?;
                let curve = motion
                    .curve(origin + radial)
                    .ok_or_else(|| anyhow::anyhow!("rational curve"))?;
                for i in 0..=1000 {
                    let t = f64::from(i) / 1000.0;
                    let phi = motion.azimuth_at_parameter(t).unwrap();
                    let h = motion.axial_shift_at_parameter(t).unwrap();
                    assert!((motion.parameter_at_azimuth(phi).unwrap() - t).abs() < 2e-15);
                    assert!((motion.parameter_at_axial_shift(h).unwrap() - t).abs() < 2e-15);
                    let (sin, cos) = (phi * angle.signum()).sin_cos();
                    let expected = origin + radial * cos + axis.cross(radial) * sin + axis * h;
                    assert!(expected.distance(curve.evaluate(t)) < 1e-12);
                }
            }
        }
        Ok(())
    }
}
