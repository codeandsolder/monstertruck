//! Exact rational intersections of a swept straight meridian section with
//! coaxial conical and cylindrical carriers. Axial height and the transverse
//! circle share the authored quadratic denominator; their product yields a
//! quartic rational curve, without approximating the screw by an ideal helix.

use super::RationalScrewMotion;
use crate::{prelude::*, usize_to_f64};

/// Bounded generatrix of a cylinder or cone in a screw motion's frame.
/// Radius is affine in axial station, and only the stated positive-radius
/// branch and axial interval are included.
#[derive(Clone, Copy, Debug)]
pub struct ScrewMeridianCarrier {
    /// Radius and axial station of the first end.
    pub start: [f64; 2],
    /// Radius and axial station of the second end.
    pub end: [f64; 2],
}

/// An exact finite intersection curve in increasing screw motion order.
/// The curve parameter is the normalized authored piecewise quadratic
/// motion parameter, restricted to the physically admissible interval.
#[derive(Clone, Debug)]
pub struct ScrewMeridianIntersection {
    pub curve: NurbsCurve<Vector4>,
    pub motion_range: [f64; 2],
}

#[derive(Clone, Copy)]
struct Affine {
    offset: f64,
    slope: f64,
}

impl Affine {
    fn at(self, x: f64) -> f64 { self.slope.mul_add(x, self.offset) }

    /// Intersect a scalar interval with a closed affine range.
    fn restrict(self, range: &mut [f64; 2], bounds: [f64; 2]) -> Option<()> {
        if self.slope == 0.0 {
            return (self.offset >= bounds[0] && self.offset <= bounds[1]).then_some(());
        }
        let a = (bounds[0] - self.offset) / self.slope;
        let b = (bounds[1] - self.offset) / self.slope;
        range[0] = range[0].max(a.min(b));
        range[1] = range[1].min(a.max(b));
        (range[0] < range[1]).then_some(())
    }
}

fn fraction_at_height(h: f64, start: f64, end: f64, w: f64) -> f64 {
    let fraction = ((h - start) / (end - start)).clamp(0.0, 1.0);
    if fraction == 0.0 || fraction == 1.0 {
        return fraction;
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    // h(t)/step = [w*t*(1-t) + t²] / [(1-t)² + 2*w*t*(1-t) + t²].
    // Positive weights and increasing axial poles guarantee monotonicity.
    for _ in 0..53 {
        let t = f64::midpoint(lo, hi);
        let a = 1.0 - t;
        let mixed = w * a * t;
        let value = (mixed + t * t) / (a * a + 2.0 * mixed + t * t);
        if value < fraction {
            lo = t;
        } else {
            hi = t;
        }
    }
    f64::midpoint(lo, hi)
}

impl RationalScrewMotion {
    /// Invert the monotone rational axial shift, not a linear helix surrogate.
    #[must_use]
    pub fn parameter_at_axial_shift(self, shift: f64) -> Option<f64> {
        let travel = self.axial_travel_mm();
        let fraction = shift / travel;
        if !fraction.is_finite() || !(0.0..=1.0).contains(&fraction) {
            return None;
        }
        let n = usize_to_f64(self.spans());
        let index = (fraction * n).floor().min(n - 1.0);
        let delta = travel / n;
        let w = (self.angle_rad() * 0.5 / n).cos();
        Some((index + fraction_at_height(shift, index * delta, (index + 1.0) * delta, w)) / n)
    }
}

fn restrict_quartic(poles: [Vector4; 5], lo: f64, hi: f64) -> [Vector4; 5] {
    std::array::from_fn(|right| {
        let mut work = poles;
        for round in 0..4 {
            let t = if round < 4 - right { lo } else { hi };
            for i in 0..4 - round {
                work[i] = work[i] * (1.0 - t) + work[i + 1] * t;
            }
        }
        work[0]
    })
}

struct IntersectionChart {
    radius: Affine,
    height: Affine,
    radial: Vector3,
}

impl IntersectionChart {
    fn span(&self, motion: RationalScrewMotion, index: usize) -> [Vector4; 5] {
        let step = motion.angle_rad() / usize_to_f64(motion.spans());
        let delta = motion.axial_travel_mm() / usize_to_f64(motion.spans());
        let weight = [1.0, (step * 0.5).cos(), 1.0];
        let h = [0.0, 0.5, 1.0].map(|u| delta * (usize_to_f64(index) + u));
        let radial = [0.0, 0.5, 1.0].map(|u| {
            let (sin, cos) = (step * (usize_to_f64(index) + u)).sin_cos();
            self.radial * cos + motion.axis().cross(self.radial) * sin
        });
        // Bernstein multiplication: B_i^2 B_j^2 =
        // C(2,i) C(2,j) / C(4,i+j) B_(i+j)^4.
        let c2 = [1.0, 2.0, 1.0];
        let c4 = [1.0, 4.0, 6.0, 4.0, 1.0];
        let mut result = [Vector4::zero(); 5];
        for i in 0..3 {
            for j in 0..3 {
                let w = weight[i] * weight[j];
                let xyz = motion.origin().to_vec() * w
                    + motion.axis() * (self.height.at(h[j]) * w)
                    + radial[i] * (self.radius.at(h[j]) * weight[j]);
                result[i + j] += xyz.extend(w) * (c2[i] * c2[j] / c4[i + j]);
            }
        }
        result
    }
}

/// Construct the complete intersection of a finite rational screw strip and
/// a bounded coaxial meridian carrier. The section endpoints are [radius,
/// axial station] in the motion frame. Their common radial direction defines
/// the initial azimuth. Positive radii and a nonparallel meridian crossing
/// make the intersection single-valued in motion parameter.
///
/// Intersect the actual strip and carrier domains, not their infinite
/// extensions. Returns None for no regular intersection, a parallel or
/// coincident meridian, invalid inputs, or an unrepresentable result.
#[must_use]
pub fn intersect_screw_meridian_carrier(
    motion: RationalScrewMotion,
    radial_direction: Vector3,
    section: [[f64; 2]; 2],
    carrier: ScrewMeridianCarrier,
) -> Option<ScrewMeridianIntersection> {
    let [[r0, z0], [r1, z1]] = section;
    let [ra, za] = carrier.start;
    let [rb, zb] = carrier.end;
    if [r0, z0, r1, z1, ra, za, rb, zb]
        .into_iter()
        .any(|v| !v.is_finite())
        || [r0, r1, ra, rb].into_iter().any(|r| r <= 0.0)
        || za == zb
    {
        return None;
    }
    let radial = radial_direction - motion.axis() * radial_direction.dot(motion.axis());
    let length = radial.magnitude();
    if !length.is_finite() || length <= 0.0 {
        return None;
    }
    let radial = radial / length;
    let slope = (rb - ra) / (zb - za);
    let intercept = slope.mul_add(-za, ra);
    let dr = r1 - r0;
    let dz = z1 - z0;
    let denominator = slope.mul_add(-dz, dr);
    // Near-parallel intersection is ill-conditioned, even though division
    // by a tiny nonzero floating denominator would give a formal result.
    let scale = dr.abs().max((slope * dz).abs());
    if !denominator.is_finite() || denominator.abs() <= 64.0 * f64::EPSILON * scale {
        return None;
    }
    // r0+dr*s = intercept+slope*(z0+dz*s+h).
    let mut s = Affine {
        offset: (slope.mul_add(z0, intercept) - r0) / denominator,
        slope: slope / denominator,
    };
    // A rail on the cylinder is a regular boundary intersection. Numerical
    // reconstruction of an exact mouth radius can shift its constant
    // segment fraction by a few ulps outside [0,1].
    if s.slope == 0.0 && (-64.0 * f64::EPSILON..=1.0 + 64.0 * f64::EPSILON).contains(&s.offset) {
        s.offset = s.offset.clamp(0.0, 1.0);
    }
    let radius = Affine {
        offset: dr.mul_add(s.offset, r0),
        slope: dr * s.slope,
    };
    let height = Affine {
        offset: dz.mul_add(s.offset, z0),
        slope: dz.mul_add(s.slope, 1.0),
    };
    if [
        s.offset,
        s.slope,
        radius.offset,
        radius.slope,
        height.offset,
        height.slope,
    ]
    .into_iter()
    .any(|v| !v.is_finite())
    {
        return None;
    }
    let travel = motion.axial_travel_mm();
    let mut range = [travel.min(0.0), travel.max(0.0)];
    s.restrict(&mut range, [0.0, 1.0])?;
    height.restrict(&mut range, [za.min(zb), za.max(zb)])?;
    if range.iter().any(|&h| !h.is_finite() || radius.at(h) <= 0.0) {
        return None;
    }
    let chart = IntersectionChart {
        radius,
        height,
        radial,
    };
    let n = usize_to_f64(motion.spans());
    let delta = travel / n;
    let w = (motion.angle_rad() * 0.5 / n).cos();
    let mut controls = Vec::new();
    let mut knots = Vec::new();
    let mut motion_range = None::<[f64; 2]>;
    for index in 0..motion.spans() {
        let i = usize_to_f64(index);
        let start = delta * i;
        let end = delta * (i + 1.0);
        let low = range[0].max(start.min(end));
        let high = range[1].min(start.max(end));
        if low >= high {
            continue;
        }
        let a = fraction_at_height(low, start, end, w);
        let b = fraction_at_height(high, start, end, w);
        let lo = a.min(b);
        let hi = a.max(b);
        if lo >= hi {
            continue;
        }
        let u = (i + lo) / n;
        let v = (i + hi) / n;
        if u >= v {
            return None;
        }
        let poles = restrict_quartic(chart.span(motion, index), lo, hi);
        if poles
            .iter()
            .any(|p| p.w <= 0.0 || ![p.x, p.y, p.z, p.w].into_iter().all(f64::is_finite))
        {
            return None;
        }
        if let Some(bounds) = &mut motion_range {
            if (bounds[1] - u).abs() > 64.0 * f64::EPSILON {
                return None;
            }
            // Both span endpoints have the same unit homogeneous weight
            // and physical position by construction. Check roundoff before
            // sharing their control; never bridge a disjoint interval.
            let previous: Vector4 = *controls.last()?;
            let first = poles[0];
            let scale = previous.magnitude().max(first.magnitude()).max(1.0);
            if (previous - first).magnitude() > 1024.0 * f64::EPSILON * scale {
                return None;
            }
            knots.extend([u; 4]);
            controls.extend_from_slice(&poles[1..]);
            bounds[1] = v;
        } else {
            knots.extend([u; 5]);
            controls.extend(poles);
            motion_range = Some([u, v]);
        }
    }
    let motion_range = motion_range?;
    knots.extend([motion_range[1]; 5]);
    let curve =
        NurbsCurve::new(BsplineCurve::new(KnotVector::try_from(knots).ok()?, controls).ok()?);
    Some(ScrewMeridianIntersection {
        curve,
        motion_range,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_screw_cone_intersection_uses_authored_motion_and_bounded_section() {
        let origin = Point3::new(1.0, -2.0, 4.0);
        let axis = Vector3::new(1.0, 2.0, -3.0).normalize();
        let radial = axis.cross(Vector3::unit_x()).normalize();
        let section = [[2.0, 0.0], [3.0, 0.5]];
        for travel in [-3.0, 3.0] {
            let motion =
                RationalScrewMotion::new(origin, axis, -3.0 * std::f64::consts::TAU, travel, 24)
                    .unwrap();
            let carrier = ScrewMeridianCarrier {
                start: [2.0, travel.min(0.0)],
                end: [3.0, travel.max(0.0) + 0.5],
            };
            let intersection = intersect_screw_meridian_carrier(motion, radial, section, carrier)
                .expect("nonparallel finite intersection");
            let path = motion.curve(origin + radial).unwrap();
            let [lo, hi] = intersection.motion_range;
            for i in 0..=200 {
                let t = lo + (hi - lo) * f64::from(i) / 200.0;
                let local = intersection.curve.evaluate(t) - origin;
                let z = local.dot(axis);
                let r = (local - axis * z).magnitude();
                let moving = path.evaluate(t) - origin;
                let h = moving.dot(axis);
                let direction = moving - axis * h;
                let s = r - 2.0;
                assert!((-1e-10..=1.0 + 1e-10).contains(&s));
                assert!((z - h - 0.5 * s).abs() < 1e-10);
                assert!(
                    (r - (2.0 + (z - carrier.start[1]) / (carrier.end[1] - carrier.start[1])))
                        .abs()
                        < 1e-10
                );
                assert!((local - axis * z - direction * r).magnitude() < 1e-10);
                assert!(z >= carrier.start[1] - 1e-10 && z <= carrier.end[1] + 1e-10);
            }
        }
    }

    #[test]
    fn cylinder_intersection_clips_both_motion_and_carrier_domains() {
        let motion = RationalScrewMotion::new(
            Point3::origin(),
            Vector3::unit_z(),
            2.0 * std::f64::consts::TAU,
            2.0,
            8,
        )
        .unwrap();
        let section = [[2.0, 0.0], [3.0, 1.0]];
        let carrier = ScrewMeridianCarrier {
            start: [2.5, 0.9],
            end: [2.5, 1.6],
        };
        let result =
            intersect_screw_meridian_carrier(motion, Vector3::unit_x(), section, carrier).unwrap();
        assert!(result.motion_range[0] > 0.0 && result.motion_range[1] < 1.0);
        for (t, z) in result.motion_range.into_iter().zip([0.9, 1.6]) {
            let p = result.curve.evaluate(t);
            assert!((p.z - z).abs() < 1e-12);
            assert!((p.x.hypot(p.y) - 2.5).abs() < 1e-12);
        }
        assert!(
            intersect_screw_meridian_carrier(
                motion,
                Vector3::unit_x(),
                section,
                ScrewMeridianCarrier {
                    start: [4.0, 0.0],
                    end: [4.0, 3.0]
                }
            )
            .is_none()
        );
        assert!(
            intersect_screw_meridian_carrier(
                motion,
                Vector3::unit_x(),
                [[2.5, 0.0], [2.5, 1.0]],
                carrier
            )
            .is_none()
        );
    }
}
