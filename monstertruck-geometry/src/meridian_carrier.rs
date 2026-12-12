//! Source-independent analytic carrier geometry and continuous residual bounds.
//!
//! Fitted hypotheses and structurally certified native carriers share the
//! mathematics; neither a local residual nor carrier identity proves a trim
//! or occupied solid.

use crate::{
    analytic_carrier::{AnalyticCarrier, AnalyticSupport},
    prelude::*,
};

mod circular;
mod coincidence;
mod linear;
use circular::CircularProfile;
pub use coincidence::CarrierCoincidenceEvidence;
pub use linear::{LinearMeridian, azimuth_direction};

/// Infinite analytic carrier geometry, expressed as a signed meridian profile.
///
/// This is geometry, not a certificate of a fitted or authored surface.
/// Source coverage, chart orientation and finite trim ownership are separate.
///
/// Linear and circular meridians represent different rotational carriers.
#[derive(Clone, Copy, Debug)]
pub enum SurfaceCarrier {
    /// Oriented plane.
    Plane {
        /// Physical plane reference point.
        origin: Point3,
        /// Unit plane normal.
        normal: Vector3,
    },
    /// Surface of revolution with affine radius in axial coordinate.
    LinearRevolution {
        /// Reference point on the axis.
        origin: Point3,
        /// Unit axial direction.
        axis: Vector3,
        /// Profile radius at the reference point (may extrapolate below zero).
        radius_at_origin: f64,
        /// Change in radius per unit axial distance.
        slope: f64,
    },
    /// Surface of revolution whose meridian is circular (including spheres).
    CircularRevolution {
        /// Axis point at the meridian circle center's axial coordinate.
        axial_center: Point3,
        /// Unit axial direction.
        axis: Vector3,
        /// Signed radial coordinate of the meridian circle center.
        radial_center: f64,
        /// Radius of the meridian circle.
        profile_radius: f64,
    },
}

/// Numerical continuous-carrier residual, in physical length units.
/// The bound is analytic (not a finite sample estimate), evaluated in f64;
/// it is not a directed-rounding interval arithmetic certificate.
#[derive(Clone, Copy, Debug)]
pub struct CarrierResidual {
    /// Upper bound on maximum absolute plane or meridian residual.
    pub upper_bound: f64,
    /// Maximum directly evaluated residual, a lower witness for the maximum.
    pub witnessed_max: f64,
    /// Minimum predicted radius anywhere along the tested carrier domain.
    /// Negative means the proposed trim extends beyond the selected profile
    /// sheet. Only defined for linear meridians.
    pub minimum_profile_radius: Option<f64>,
}

/// Bound the actual filled triangle in physical space.
///
/// Affine embeddings
/// preserve its barycentric domain; the operator-norm bound transports
/// local carrier deviation without assuming a similarity transformation.
#[must_use = "the bound must be compared with the requested physical tolerance"]
pub fn measure_analytic_facet(
    model: &monstertruck_core::analytic_support::AnalyticFacetModel,
    triangle: [Point3; 3],
    tolerance: f64,
) -> Option<f64> {
    let scale = model.distance_scale();
    let local = triangle.map(|point| model.local_point(point));
    let bound = SurfaceCarrier::from(model.support())
        .measure_filled_polygon(&local, tolerance / scale)?
        * scale;
    bound.is_finite().then_some(bound)
}

/// Extract the geometric locus from a certified native carrier. Chart
/// orientation remains in the original certificate, not this profile.
impl From<AnalyticCarrier> for SurfaceCarrier {
    fn from(carrier: AnalyticCarrier) -> Self { Self::from(carrier.support()) }
}

impl From<AnalyticSupport> for SurfaceCarrier {
    fn from(support: AnalyticSupport) -> Self {
        match support {
            AnalyticSupport::Plane { origin, normal } => Self::Plane { origin, normal },
            AnalyticSupport::Cylinder {
                origin,
                axis,
                radius,
            } => Self::LinearRevolution {
                origin,
                axis,
                radius_at_origin: radius,
                slope: 0.0,
            },
            AnalyticSupport::Cone {
                apex,
                axis,
                slope,
                positive_nappe,
            } => Self::LinearRevolution {
                origin: apex,
                axis,
                radius_at_origin: 0.0,
                slope: if positive_nappe { slope } else { -slope },
            },
            AnalyticSupport::Sphere { center, radius } => Self::CircularRevolution {
                axial_center: center,
                axis: Vector3::unit_z(),
                radial_center: 0.0,
                profile_radius: radius,
            },
            AnalyticSupport::Torus {
                center,
                axis,
                major_radius,
                minor_radius,
            } => Self::CircularRevolution {
                axial_center: center,
                axis,
                radial_center: major_radius,
                profile_radius: minor_radius,
            },
        }
    }
}

impl SurfaceCarrier {
    fn valid(self) -> bool {
        match self {
            Self::Plane { origin, normal } => finite_point(origin) && unit(normal),
            Self::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } => {
                finite_point(origin)
                    && unit(axis)
                    && radius_at_origin.is_finite()
                    && slope.is_finite()
            }
            Self::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius,
            } => CircularProfile::new(axial_center, axis, radial_center, profile_radius).is_some(),
        }
    }

    /// Signed implicit residual and gradient, in physical coordinates.
    /// Linear profile residual is normalized to unit gradient.
    #[must_use = "the signed residual and gradient are a local geometric constraint"]
    pub fn signed_constraint(self, point: Point3) -> Option<(Vector3, f64)> {
        if !self.valid() || !finite_point(point) {
            return None;
        }
        match self {
            Self::Plane { origin, normal } => Some((normal, (point - origin).dot(normal))),
            Self::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } => {
                let delta = point - origin;
                let z = delta.dot(axis);
                let radial = delta - axis * z;
                let rho = radial.magnitude();
                if rho <= 0.0 {
                    return None;
                }
                let factor = 1.0_f64.hypot(slope);
                Some((
                    (radial / rho - axis * slope) / factor,
                    (rho - slope.mul_add(z, radius_at_origin)) / factor,
                ))
            }
            Self::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius,
            } => {
                let delta = point - axial_center;
                if radial_center == 0.0 {
                    let rho = delta.magnitude();
                    return (rho > 0.0).then(|| (delta / rho, rho - profile_radius));
                }
                let z = delta.dot(axis);
                let radial = delta - axis * z;
                let rho = radial.magnitude();
                let distance = z.hypot(rho - radial_center);
                if rho <= 0.0 || distance <= 0.0 {
                    return None;
                }
                Some((
                    (axis * z + radial * ((rho - radial_center) / rho)) / distance,
                    distance - profile_radius,
                ))
            }
        }
    }

    /// Candidate intersections with a plane at the azimuth of a reference
    /// point. Circular profiles use both meridian roots; spherical profiles
    /// instead use the exact plane/sphere intersection circle. These are
    /// geometric proposals, not proof of finite trim ownership.
    #[must_use = "intersection proposals must satisfy every incident carrier"]
    pub fn plane_intersection_seeds(self, plane: Self, reference: Point3) -> Option<[Point3; 2]> {
        let Self::Plane { origin, normal } = plane else {
            return None;
        };
        let Self::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            profile_radius,
        } = self
        else {
            return None;
        };
        if !self.valid() || !plane.valid() || !finite_point(reference) {
            return None;
        }
        if radial_center == 0.0 {
            let distance = (axial_center - origin).dot(normal);
            let circle_center = axial_center - normal * distance;
            let radius = circle_chord_radius(profile_radius, distance)?;
            let offset = reference - circle_center;
            let transverse = offset - normal * offset.dot(normal);
            let direction = if transverse.magnitude() > 0.0 {
                transverse.normalize()
            } else {
                normal_basis(normal).0
            };
            return Some([
                circle_center + direction * radius,
                circle_center - direction * radius,
            ]);
        }
        let relative = reference - axial_center;
        let transverse = relative - axis * relative.dot(axis);
        let length = transverse.magnitude();
        if !length.is_finite() || length <= 0.0 {
            return None;
        }
        let radial = transverse / length;
        let radial_coeff = radial.dot(normal);
        let axial_coeff = axis.dot(normal);
        let projected_length = radial_coeff.hypot(axial_coeff);
        if projected_length <= 64.0 * f64::EPSILON {
            return None;
        }
        let center = axial_center + radial * radial_center;
        let distance = (center - origin).dot(normal) / projected_length;
        let projected =
            radial * (radial_coeff / projected_length) + axis * (axial_coeff / projected_length);
        let along =
            axis * (radial_coeff / projected_length) - radial * (axial_coeff / projected_length);
        let foot = center - projected * distance;
        let radius = circle_chord_radius(profile_radius, distance)?;
        Some([foot - along * radius, foot + along * radius])
    }

    /// Bound the continuous residual on a finite source chord.
    /// This does not require the chord to be an intended analytic trim.
    #[must_use = "the witnessed and upper bounds have different meanings"]
    pub fn measure_segment(self, start: Point3, end: Point3) -> Option<CarrierResidual> {
        if !finite_point(start) || !finite_point(end) || !self.valid() {
            return None;
        }
        match self {
            Self::Plane { origin, normal } if unit(normal) => {
                let a = (start - origin).dot(normal).abs();
                let b = (end - origin).dot(normal).abs();
                if !a.is_finite() || !b.is_finite() {
                    return None;
                }
                let error = a.max(b);
                residual(error, error, None)
            }
            Self::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } if unit(axis) && radius_at_origin.is_finite() && slope.is_finite() => {
                let a = RadialTerm::new(start - origin, axis, radius_at_origin, slope);
                let b = RadialTerm::new(end - start, axis, 0.0, slope);
                let c0 = a.form(a);
                let c1 = 2.0 * a.form(b);
                let c2 = b.form(b);
                let mut maximum = c0.abs().max((c0 + c1 + c2).abs());
                let minimum_radius = a.expected.min(a.expected + b.expected);
                let mut witness = a.error().max(a.add_scaled(b, 1.0).error());
                if c2 != 0.0 {
                    let extremum = -c1 / (2.0 * c2);
                    if (0.0..=1.0).contains(&extremum) {
                        maximum = maximum.max(c2.mul_add(extremum, c1).mul_add(extremum, c0).abs());
                        witness = witness.max(a.add_scaled(b, extremum).error());
                    }
                }
                // The minimum radial distance may occur inside a chord.
                let denominator = b.radial.magnitude2();
                if denominator > 0.0 {
                    let t = (-a.radial.dot(b.radial) / denominator).clamp(0.0, 1.0);
                    witness = witness.max(a.add_scaled(b, t).error());
                }
                radial_residual(maximum, witness, minimum_radius)
            }
            Self::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius,
            } => CircularProfile::new(axial_center, axis, radial_center, profile_radius)?
                .line(start, end),
            _ => None,
        }
    }

    /// Bound the filled polygon's deviation from this infinite carrier.
    ///
    /// The bound covers the entire polygonal facet, not just its vertices.
    /// It does not establish ownership, finite trim equivalence, or a reverse
    /// distance to a missing source surface.
    #[must_use = "use the filled-facet bound rather than vertex residual alone"]
    pub fn measure_filled_polygon(self, points: &[Point3], budget: f64) -> Option<f64> {
        if points.len() < 3 || !budget.is_finite() || budget < 0.0 || !self.valid() {
            return None;
        }
        match self {
            Self::Plane { origin, normal } if unit(normal) => {
                let max = points.iter().try_fold(0.0_f64, |max, &p| {
                    let distance = (p - origin).dot(normal).abs();
                    distance.is_finite().then_some(max.max(distance))
                })?;
                Some(max)
            }
            Self::LinearRevolution { axis, .. } if unit(axis) => {
                LinearMeridian::from_carrier(self)?.polygon_bound_to_budget(points, budget)
            }
            Self::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius,
            } => Some(
                CircularProfile::new(axial_center, axis, radial_center, profile_radius)?
                    .facet(points, budget)?
                    .upper_bound,
            ),
            _ => None,
        }
    }

    /// Bound the original filled polygon on a circular meridian, including its interior.
    #[must_use = "the full-facet residual differs from source chord evidence"]
    pub fn measure_circular_polygon(
        self,
        points: &[Point3],
        budget: f64,
    ) -> Option<CarrierResidual> {
        let Self::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            profile_radius,
        } = self
        else {
            return None;
        };
        CircularProfile::new(axial_center, axis, radial_center, profile_radius)?
            .facet(points, budget)
    }

    /// Refine a continuous segment bound only while it straddles the supplied budget.
    #[must_use = "the measured bound must be checked against the source policy"]
    pub fn measure_segment_to_budget(
        self,
        start: Point3,
        end: Point3,
        budget: f64,
        depth: usize,
    ) -> Option<CarrierResidual> {
        if budget.is_nan() || budget < 0.0 {
            return None;
        }
        let measured = self.measure_segment(start, end)?;
        if depth == 0 || measured.upper_bound <= budget || measured.witnessed_max > budget {
            return Some(measured);
        }
        let middle = start + (end - start) * 0.5;
        let left = self.measure_segment_to_budget(start, middle, budget, depth - 1)?;
        let right = self.measure_segment_to_budget(middle, end, budget, depth - 1)?;
        Some(CarrierResidual {
            upper_bound: left.upper_bound.max(right.upper_bound),
            witnessed_max: left.witnessed_max.max(right.witnessed_max),
            minimum_profile_radius: left
                .minimum_profile_radius
                .zip(right.minimum_profile_radius)
                .map(|(a, b)| a.min(b)),
        })
    }

    /// Finite observed circle arc on the selected radial sheet.
    /// Keep whole-circle carrier comparisons separate from this trim proof.
    #[must_use = "arc containment must be checked on the selected radial sheet"]
    pub fn measure_circle_arc(
        self,
        center: Point3,
        normal: Vector3,
        radius: f64,
        first: Point3,
        signed_sweep_radians: f64,
    ) -> Option<CarrierResidual> {
        if !finite_point(first) || !signed_sweep_radians.is_finite() || signed_sweep_radians == 0.0
        {
            return None;
        }
        let Self::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            profile_radius,
        } = self
        else {
            return self.measure_circle(center, normal, radius);
        };
        if !finite_point(center) || !unit(normal) || !radius.is_finite() || radius <= 0.0 {
            return None;
        }
        let relative = first - center;
        let radial = relative - normal * relative.dot(normal);
        let length = radial.magnitude();
        if length <= 0.0 || !length.is_finite() {
            return None;
        }
        let u = radial * (radius / length);
        let v = normal.cross(u);
        CircularProfile::new(axial_center, axis, radial_center, profile_radius)?.circle_over(
            center,
            u,
            v,
            radius,
            signed_sweep_radians,
        )
    }

    /// Bound the residual over a complete circular carrier, independent of trim evidence.
    #[must_use = "a whole-circle bound is not a finite trim or topology certificate"]
    pub fn measure_circle(
        self,
        center: Point3,
        normal: Vector3,
        radius: f64,
    ) -> Option<CarrierResidual> {
        if !self.valid()
            || !finite_point(center)
            || !unit(normal)
            || !radius.is_finite()
            || radius <= 0.0
        {
            return None;
        }
        let (basis_u, basis_v) = normal_basis(normal);
        let (basis_u, basis_v) = (basis_u * radius, basis_v * radius);
        match self {
            Self::Plane { origin, normal } if unit(normal) => {
                let error = (center - origin).dot(normal).abs()
                    + basis_u.dot(normal).hypot(basis_v.dot(normal));
                residual(error, error, None)
            }
            Self::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } if unit(axis) && radius_at_origin.is_finite() && slope.is_finite() => {
                let a = RadialTerm::new(center - origin, axis, radius_at_origin, slope);
                let b = RadialTerm::new(basis_u, axis, 0.0, slope);
                let c = RadialTerm::new(basis_v, axis, 0.0, slope);
                // Restrict Q = radial² - expected_radius² to
                // a + b cos(t) + c sin(t). Its Fourier series has degree two.
                let bb = b.form(b);
                let cc = c.form(c);
                let constant = a.form(a) + bb.midpoint(cc);
                let first = 2.0 * a.form(b).hypot(a.form(c));
                let second = ((bb - cc) * 0.5).hypot(b.form(c));
                let maximum = constant.abs() + first + second;
                let minimum_radius = a.expected - b.expected.hypot(c.expected);
                let witness = (0..8)
                    .map(|i| {
                        let (sin, cos) = (f64::from(i) * std::f64::consts::FRAC_PI_4).sin_cos();
                        a.add_scaled(b, cos).add_scaled(c, sin).error()
                    })
                    .fold(0.0_f64, f64::max);
                radial_residual(maximum, witness, minimum_radius)
            }
            Self::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius,
            } => CircularProfile::new(axial_center, axis, radial_center, profile_radius)?
                .circle(center, basis_u, basis_v, radius),
            _ => None,
        }
    }
}

/// Check the unit-direction invariant without silently changing the geometry.
#[must_use = "the direction must be unit length for the analytic bounds"]
pub fn unit(axis: Vector3) -> bool {
    (0.0..=64.0 * f64::EPSILON).contains(&(axis.magnitude2() - 1.0).abs())
}

// Factor the difference of squares and scale before multiplying. This keeps
// near-tangent roots accurate without overflowing at large physical scales.
fn circle_chord_radius(radius: f64, distance: f64) -> Option<f64> {
    let distance = distance.abs();
    if !distance.is_finite() || distance > radius {
        return None;
    }
    let chord = radius * (((radius - distance) / radius) * (1.0 + distance / radius)).sqrt();
    chord.is_finite().then_some(chord)
}

fn finite_point(p: Point3) -> bool { [p.x, p.y, p.z].into_iter().all(f64::is_finite) }

fn residual(
    bound: f64,
    witness: f64,
    minimum_profile_radius: Option<f64>,
) -> Option<CarrierResidual> {
    if !bound.is_finite()
        || !witness.is_finite()
        || minimum_profile_radius.is_some_and(|r| !r.is_finite())
    {
        return None;
    }
    Some(CarrierResidual {
        upper_bound: bound.max(witness),
        witnessed_max: witness,
        minimum_profile_radius,
    })
}

/// Difference-of-squares bound: |r-e| = |r²-e²|/(r+e) when e>0.
/// Near an apex use |r-|e|| ≤ sqrt(|r²-e²|); for a negative expected
/// radius also account for 2|e| and report the sheet crossing separately.
fn radial_residual(
    squared_bound: f64,
    witness: f64,
    minimum_radius: f64,
) -> Option<CarrierResidual> {
    let root = squared_bound.sqrt();
    let bound = if minimum_radius > 0.0 {
        root.min(squared_bound / minimum_radius)
    } else {
        2.0f64.mul_add(-minimum_radius, root)
    };
    residual(bound, witness, Some(minimum_radius))
}

#[derive(Clone, Copy)]
struct RadialTerm {
    radial: Vector3,
    expected: f64,
}

impl RadialTerm {
    fn new(delta: Vector3, axis: Vector3, radius: f64, slope: f64) -> Self {
        let axial = delta.dot(axis);
        Self {
            radial: delta - axis * axial,
            expected: slope.mul_add(axial, radius),
        }
    }

    fn form(self, other: Self) -> f64 {
        self.expected
            .mul_add(-other.expected, self.radial.dot(other.radial))
    }

    fn add_scaled(self, other: Self, scale: f64) -> Self {
        Self {
            radial: self.radial + other.radial * scale,
            expected: other.expected.mul_add(scale, self.expected),
        }
    }

    fn error(self) -> f64 { (self.radial.magnitude() - self.expected).abs() }
}

/// Deterministic orthonormal transverse basis for a unit axis.
#[must_use = "the two transverse basis directions define the local geometry"]
pub fn normal_basis(axis: Vector3) -> (Vector3, Vector3) {
    // Select a transverse reference away from the axis for conditioning.
    let reference = if axis.z.abs() <= 0.75 {
        Vector3::unit_z()
    } else {
        Vector3::unit_x()
    };
    let u = axis.cross(reference).normalize();
    let v = axis.cross(u);
    (u, v)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn native_revolution(first: Point3, second: Point3) -> Option<AnalyticCarrier> {
        AnalyticCarrier::linear_revolution(
            Line(first, second),
            Point3::new(0.0, 0.0, 0.0),
            Vector3::unit_z(),
            Matrix4::from_scale(1.0),
            true,
        )
    }

    #[test]
    fn circular_plane_seeds_preserve_both_near_tangent_intersections() -> anyhow::Result<()> {
        for scale in [1.0e-6, 1.0, 1.0e6] {
            let center = Point3::new(0.0, 0.0, 0.0);
            let major = 0.6 * scale;
            let minor = 0.05 * scale;
            let height = 0.049_999_96 * scale;
            let carrier = SurfaceCarrier::CircularRevolution {
                axial_center: center,
                axis: Vector3::unit_z(),
                radial_center: major,
                profile_radius: minor,
            };
            let plane = SurfaceCarrier::Plane {
                origin: Point3::new(0.0, 0.0, height),
                normal: Vector3::unit_z(),
            };
            let points = carrier
                .plane_intersection_seeds(plane, Point3::new(major, 0.0, height))
                .ok_or_else(|| anyhow::anyhow!("two near-tangent roots"))?;
            assert!(
                points[0].x < major && points[1].x > major
                    || points[1].x < major && points[0].x > major
            );
            for point in points {
                assert!((point.z - height).abs() <= 1.0e-12 * scale);
                assert!(((point.x - major).hypot(point.z) - minor).abs() <= 1.0e-12 * scale);
            }
        }
        Ok(())
    }

    #[test]
    fn spherical_plane_seeds_use_geometric_circle_even_on_axis() -> anyhow::Result<()> {
        let center = Point3::new(0.0, 0.0, 0.0);
        let sphere = SurfaceCarrier::CircularRevolution {
            axial_center: center,
            axis: Vector3::unit_z(),
            radial_center: 0.0,
            profile_radius: 2.0,
        };
        let plane = SurfaceCarrier::Plane {
            origin: Point3::new(0.0, 0.0, 1.5),
            normal: Vector3::unit_z(),
        };
        for reference in [Point3::new(0.0, 0.0, 1.5), Point3::new(1.0, 2.0, 1.5)] {
            let points = sphere
                .plane_intersection_seeds(plane, reference)
                .ok_or_else(|| anyhow::anyhow!("circle roots"))?;
            for point in points {
                assert!((point.z - 1.5).abs() < 1.0e-12);
                assert!(((point - center).magnitude() - 2.0).abs() < 1.0e-12);
            }
            assert!((points[0].x + points[1].x).abs() < 1.0e-12);
            assert!((points[0].y + points[1].y).abs() < 1.0e-12);
        }
        let exterior = SurfaceCarrier::Plane {
            origin: Point3::new(0.0, 0.0, 2.1),
            normal: Vector3::unit_z(),
        };
        assert!(sphere.plane_intersection_seeds(exterior, center).is_none());
        Ok(())
    }

    #[test]
    fn native_and_fitted_cone_use_the_same_signed_meridian() -> anyhow::Result<()> {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let axis = Vector3::unit_z();
        let native = native_revolution(Point3::new(1.0, 0.0, -2.0), Point3::new(2.0, 0.0, -4.0))
            .ok_or_else(|| anyhow::anyhow!("negative nappe"))?;
        let native_profile = SurfaceCarrier::from(native);
        let fitted = SurfaceCarrier::LinearRevolution {
            origin: Point3::new(0.0, 0.0, -2.0),
            axis: -axis,
            radius_at_origin: 1.0,
            slope: 0.5,
        };
        let comparison = native_profile
            .compare_in_ball(fitted, origin, 10.0)
            .ok_or_else(|| anyhow::anyhow!("local carrier comparison"))?;
        assert!(comparison.residual_difference_upper_bound < 1.0e-12);
        let good = native_profile
            .measure_circle(Point3::new(0.0, 0.0, -4.0), axis, 2.0)
            .ok_or_else(|| anyhow::anyhow!("correct nappe"))?;
        let wrong = native_profile
            .measure_circle(Point3::new(0.0, 0.0, 4.0), axis, 2.0)
            .ok_or_else(|| anyhow::anyhow!("opposite nappe"))?;
        assert!(good.upper_bound < 1.0e-12);
        assert!(wrong.minimum_profile_radius.is_some_and(|r| r < 0.0));
        assert!(wrong.witnessed_max > 3.99);
        Ok(())
    }

    #[test]
    fn native_elementary_surfaces_share_continuous_circle_bounds() -> anyhow::Result<()> {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let axis = Vector3::unit_z();
        let cylinder = native_revolution(Point3::new(2.0, 0.0, -1.0), Point3::new(2.0, 0.0, 1.0))
            .ok_or_else(|| anyhow::anyhow!("cylinder"))?;
        let plane = AnalyticCarrier::plane(&Plane::xy()).ok_or_else(|| anyhow::anyhow!("plane"))?;
        let sphere = AnalyticCarrier::sphere(&Processor::new(Sphere::new(origin, 2.0)))
            .ok_or_else(|| anyhow::anyhow!("sphere"))?;
        let torus = AnalyticCarrier::torus(&Processor::new(Torus::new_unchecked(origin, 3.0, 1.0)))
            .ok_or_else(|| anyhow::anyhow!("torus"))?;
        for (carrier, radius) in [(plane, 2.0), (cylinder, 2.0), (sphere, 2.0), (torus, 4.0)] {
            let measured = SurfaceCarrier::from(carrier)
                .measure_circle(origin, axis, radius)
                .ok_or_else(|| anyhow::anyhow!("shared circle proof"))?;
            assert!(measured.upper_bound < 1.0e-10);
        }
        let chord = SurfaceCarrier::from(cylinder)
            .measure_segment(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0))
            .ok_or_else(|| anyhow::anyhow!("cylinder chord"))?;
        assert!((chord.witnessed_max - 2.0).abs() < 1.0e-12);
        Ok(())
    }
}
