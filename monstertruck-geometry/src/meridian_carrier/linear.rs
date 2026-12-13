//! Convex-hull bound on filled facets for affine radial profiles.
use super::{SurfaceCarrier, normal_basis, unit};
use crate::prelude::*;

/// Affine signed radial profile in a physical axial frame.
#[derive(Clone, Copy, Debug)]
pub struct LinearMeridian {
    /// Reference point on the axis.
    pub origin: Point3,
    /// Unit axial direction.
    pub axis: Vector3,
    /// Signed radial coordinate at the reference point.
    pub radius: f64,
    /// Radial change per unit axial distance.
    pub slope: f64,
}

impl LinearMeridian {
    /// Interpret a linear-revolution carrier without altering its frame.
    #[must_use = "only affine radial profiles have this representation"]
    pub const fn from_carrier(carrier: SurfaceCarrier) -> Option<Self> {
        let SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            radius_at_origin,
            slope,
        } = carrier
        else {
            return None;
        };
        Some(Self {
            origin,
            axis,
            radius: radius_at_origin,
            slope,
        })
    }

    /// Axial coordinate and transverse vector at a point.
    #[must_use = "the axial and transverse coordinates define the local profile sample"]
    pub fn sample(self, point: Point3) -> (f64, Vector3) {
        let delta = point - self.origin;
        let z = delta.dot(self.axis);
        (z, delta - self.axis * z)
    }

    /// Signed expected radius at the supplied axial coordinate.
    #[must_use = "the signed radius selects the physical meridian branch"]
    pub const fn expected(self, z: f64) -> f64 { self.slope.mul_add(z, self.radius) }

    /// Reconstruct the analytic carrier geometry from this profile.
    #[must_use = "the returned carrier is geometry, not a source proof"]
    pub const fn carrier(self) -> SurfaceCarrier {
        SurfaceCarrier::LinearRevolution {
            origin: self.origin,
            axis: self.axis,
            radius_at_origin: self.radius,
            slope: self.slope,
        }
    }
}

/// Midpoint direction of the smallest circular interval containing the sampled angles.
#[must_use = "the covering direction must be tested against the actual source coordinates"]
pub fn azimuth_direction(angles: &mut [f64], u: Vector3, v: Vector3) -> Option<Vector3> {
    angles.sort_unstable_by(f64::total_cmp);
    angles.first().zip(angles.last()).map(|(&first, &last)| {
        let mut gap = first + std::f64::consts::TAU - last;
        let mut start = first;
        for pair in angles.windows(2) {
            if pair[1] - pair[0] > gap {
                gap = pair[1] - pair[0];
                start = pair[1];
            }
        }
        let midpoint = (std::f64::consts::TAU - gap).mul_add(0.5, start);
        let (sin, cos) = midpoint.sin_cos();
        (u * cos + v * sin).normalize()
    })
}

/// A fixed carrier frame reused by the entire continuous facet proof.
struct PreparedMeridian {
    profile: LinearMeridian,
    scale: f64,
    u: Vector3,
    v: Vector3,
}

/// The exact source coordinate and its immutable radial evidence. Every
/// subdivision creates only one new midpoint; its sibling reuses that sample.
#[derive(Clone, Copy)]
struct RadialSample {
    point: Point3,
    radial: Vector3,
    rho: f64,
    expected: f64,
    angle: Option<f64>,
    apex: f64,
}

impl PreparedMeridian {
    fn new(profile: LinearMeridian) -> Option<Self> {
        let scale = profile.slope.hypot(1.0);
        if !scale.is_finite() || !unit(profile.axis) {
            return None;
        }
        let (u, v) = normal_basis(profile.axis);
        Some(Self {
            profile,
            scale,
            u,
            v,
        })
    }

    fn sample(&self, point: Point3) -> Option<RadialSample> {
        let (z, radial) = self.profile.sample(point);
        let expected = self.profile.expected(z);
        let rho = radial.magnitude();
        if !expected.is_finite() || !rho.is_finite() {
            return None;
        }
        let slope = self.profile.slope;
        let mut apex = 0.0_f64;
        if slope == 0.0 {
            if expected < 0.0 {
                return None;
            }
        } else if (rho * slope).mul_add(slope, expected) < 0.0 {
            apex = rho.hypot(expected / slope);
        }
        let angle = (rho > 0.0).then(|| radial.dot(self.v).atan2(radial.dot(self.u)));
        Some(RadialSample {
            point,
            radial,
            rho,
            expected,
            angle,
            apex,
        })
    }

    fn sample_polygon(&self, points: &[Point3]) -> Option<smallvec::SmallVec<[RadialSample; 4]>> {
        if points.len() < 3 {
            return None;
        }
        points.iter().map(|&point| self.sample(point)).collect()
    }

    fn bound(&self, samples: &[RadialSample]) -> Option<f64> {
        let mut angles = smallvec::SmallVec::<[f64; 4]>::new();
        let mut above = 0.0_f64;
        let mut max_expected = 0.0_f64;
        let mut apex = 0.0_f64;
        for sample in samples {
            angles.extend(sample.angle);
            above = above.max(sample.rho - sample.expected);
            max_expected = max_expected.max(sample.expected);
            apex = apex.max(sample.apex);
        }
        let below =
            azimuth_direction(&mut angles, self.u, self.v).map_or(max_expected, |direction| {
                samples
                    .iter()
                    .map(|sample| sample.expected - sample.radial.dot(direction))
                    .fold(0.0_f64, f64::max)
                    .min(max_expected)
            });
        let bound = (above.max(below) / self.scale).max(apex);
        bound.is_finite().then_some(bound)
    }

    // Subdivision changes the supporting azimuth but not the radial evidence
    // at inherited vertices. Preserve the same convex-hull and witnessed
    // residual tests, refining only regions whose bound is inconclusive.
    fn triangle_to_budget(
        &self,
        samples: [RadialSample; 3],
        budget: f64,
        depth: usize,
    ) -> Option<f64> {
        let bound = self.bound(&samples)?;
        if bound <= budget || depth == 0 {
            return Some(bound);
        }
        if samples
            .iter()
            .any(|sample| (sample.rho - sample.expected).abs() / self.scale > budget)
        {
            return Some(bound);
        }
        let points = samples.map(|sample| sample.point);
        let center = points[0] + ((points[1] - points[0]) + (points[2] - points[0])) / 3.0;
        let (z, radial) = self.profile.sample(center);
        if (radial.magnitude() - self.profile.expected(z)).abs() / self.scale > budget {
            return Some(bound);
        }
        let edge = (0..3).max_by(|&a, &b| {
            (points[(a + 1) % 3] - points[a])
                .magnitude2()
                .total_cmp(&(points[(b + 1) % 3] - points[b]).magnitude2())
        })?;
        let [a, b, c] = [
            samples[edge],
            samples[(edge + 1) % 3],
            samples[(edge + 2) % 3],
        ];
        let middle = self.sample(a.point + (b.point - a.point) * 0.5)?;
        let left = self.triangle_to_budget([a, middle, c], budget, depth - 1)?;
        let right = self.triangle_to_budget([middle, b, c], budget, depth - 1)?;
        Some(bound.min(left.max(right)))
    }
}

impl LinearMeridian {
    /// A common convex-hull bound for a complete source facet or a proposed
    /// replacement facet. Keep the correct apex-ray branch for affine profiles.
    #[must_use = "the returned bound covers the filled facet, not just its vertices"]
    pub fn absolute_polygon_bound(self, points: &[Point3]) -> Option<f64> {
        let prepared = PreparedMeridian::new(self)?;
        let samples = prepared.sample_polygon(points)?;
        prepared.bound(&samples)
    }

    /// Tighten a continuous bound over the filled polygon's triangle fan.
    #[must_use = "compare the continuous facet bound to the requested tolerance"]
    pub fn polygon_bound_to_budget(self, points: &[Point3], budget: f64) -> Option<f64> {
        let prepared = PreparedMeridian::new(self)?;
        let samples = prepared.sample_polygon(points)?;
        let hull = prepared.bound(&samples)?;
        if hull <= budget {
            return Some(hull);
        }
        let mut upper = 0.0_f64;
        for pair in samples[1..].windows(2) {
            let bound = prepared.triangle_to_budget([samples[0], pair[0], pair[1]], budget, 8)?;
            upper = upper.max(bound);
        }
        Some(hull.min(upper))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refined_cylinder_bound_contains_filled_chord_and_handles_large_polygon() -> anyhow::Result<()>
    {
        let profile = LinearMeridian {
            origin: Point3::origin(),
            axis: Vector3::unit_z(),
            radius: 2.0,
            slope: 0.0,
        };
        let points = [
            Point3::new(2., 0., 0.),
            Point3::new(0., 2., 0.),
            Point3::new(0., 2., 1.),
            Point3::new(2., 0., 1.),
            Point3::new(2., 0., 0.5),
        ];
        let hull = profile
            .absolute_polygon_bound(&points)
            .ok_or_else(|| anyhow::anyhow!("finite cylinder hull"))?;
        let refined = profile
            .polygon_bound_to_budget(&points, 0.1)
            .ok_or_else(|| anyhow::anyhow!("finite refined cylinder hull"))?;
        let chord_error = 2.0 - 2.0_f64.sqrt();
        assert!(refined >= chord_error - 1e-12 && refined <= hull + 1e-12);
        assert!(profile.polygon_bound_to_budget(&points[..2], 0.1).is_none());
        let cone = LinearMeridian {
            slope: 1.0,
            radius: 0.0,
            ..profile
        };
        let apex = [
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 1.),
            Point3::new(0., 1., 1.),
        ];
        let bound = cone
            .polygon_bound_to_budget(&apex, 0.1)
            .ok_or_else(|| anyhow::anyhow!("finite cone including apex"))?;
        assert!(bound.is_finite() && bound > 0.1);
        Ok(())
    }
}
