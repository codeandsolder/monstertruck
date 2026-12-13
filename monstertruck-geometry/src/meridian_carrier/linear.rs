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

impl LinearMeridian {
    /// A common convex-hull bound for a complete source facet or a proposed
    /// replacement facet. Keep the correct apex-ray branch for affine profiles.
    #[must_use = "the returned bound covers the filled facet, not just its vertices"]
    pub fn absolute_polygon_bound(self, points: &[Point3]) -> Option<f64> {
        let profile = self;
        let scale = profile.slope.hypot(1.0);
        if points.len() < 3 || !scale.is_finite() || !unit(profile.axis) {
            return None;
        }
        let (u, v) = normal_basis(profile.axis);
        let mut angles = Vec::with_capacity(points.len());
        let mut samples = Vec::with_capacity(points.len());
        let mut above = 0.0_f64;
        let mut max_expected = 0.0_f64;
        let mut apex = 0.0_f64;
        for &point in points {
            let (z, radial) = profile.sample(point);
            let expected = profile.expected(z);
            let rho = radial.magnitude();
            if !expected.is_finite() || !rho.is_finite() {
                return None;
            }
            if profile.slope == 0.0 {
                if expected < 0.0 {
                    return None;
                }
            } else if (rho * profile.slope).mul_add(profile.slope, expected) < 0.0 {
                apex = apex.max(rho.hypot(expected / profile.slope));
            }
            if rho > 0.0 {
                angles.push(radial.dot(v).atan2(radial.dot(u)));
            }
            above = above.max(rho - expected);
            max_expected = max_expected.max(expected);
            samples.push((radial, expected));
        }
        let below = azimuth_direction(&mut angles, u, v).map_or(max_expected, |direction| {
            samples
                .into_iter()
                .map(|(radial, expected)| expected - radial.dot(direction))
                .fold(0.0_f64, f64::max)
                .min(max_expected)
        });
        let bound = (above.max(below) / scale).max(apex);
        bound.is_finite().then_some(bound)
    }
}

impl LinearMeridian {
    // The azimuth hull bound is conservative even on small subtriangles:
    // restricting the facet to a smaller region can change its supporting
    // direction. Subdivide only inconclusive regions, without moving any
    // geometry or creating mesh samples.
    fn triangle_to_budget(self, points: [Point3; 3], budget: f64, depth: usize) -> Option<f64> {
        let bound = self.absolute_polygon_bound(&points)?;
        if bound <= budget || depth == 0 {
            return Some(bound);
        }
        let center = points[0] + ((points[1] - points[0]) + (points[2] - points[0])) / 3.0;
        let scale = self.slope.hypot(1.0);
        // A witnessed radial residual already exceeding the budget is a
        // lower bound on distance to the chosen cone/cylinder; tightening
        // the upper bound further cannot establish compliance.
        if points.into_iter().chain([center]).any(|point| {
            let (z, radial) = self.sample(point);
            (radial.magnitude() - self.expected(z)).abs() / scale > budget
        }) {
            return Some(bound);
        }
        let edge = (0..3).max_by(|&a, &b| {
            (points[(a + 1) % 3] - points[a])
                .magnitude2()
                .total_cmp(&(points[(b + 1) % 3] - points[b]).magnitude2())
        })?;
        let [a, b, c] = [points[edge], points[(edge + 1) % 3], points[(edge + 2) % 3]];
        let middle = a + (b - a) * 0.5;
        let left = self.triangle_to_budget([a, middle, c], budget, depth - 1)?;
        let right = self.triangle_to_budget([middle, b, c], budget, depth - 1)?;
        Some(bound.min(left.max(right)))
    }

    /// Tighten a continuous bound over the filled polygon's triangle fan.
    #[must_use = "compare the continuous facet bound to the requested tolerance"]
    pub fn polygon_bound_to_budget(self, points: &[Point3], budget: f64) -> Option<f64> {
        let hull = self.absolute_polygon_bound(points)?;
        if hull <= budget {
            return Some(hull);
        }
        let mut upper = 0.0_f64;
        for pair in points[1..].windows(2) {
            let bound = self.triangle_to_budget([points[0], pair[0], pair[1]], budget, 8)?;
            upper = upper.max(bound);
        }
        Some(hull.min(upper))
    }
}
