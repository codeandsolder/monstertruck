//! Separated regular two-branch sections of a ring torus by a plane.
//!
//! In an orthonormal frame (transverse projection of the plane normal, perpendicular direction, torus
//! axis), a section has x=a+b*z and two disjoint branches
//! y=±sqrt((R+r cos(t))²-x²), z=r sin(t). For
//! R-|a| > r*sqrt(1+b²), the lift from the meridian circle is
//! single-valued and uniformly conditioned.
//!
//! Interval Bézier hulls bound both deviation and angular traversal of a
//! source curve. A successful certificate covers a complete directed
//! branch interval, not just a set of sampled points on the two supports.

use crate::{
    IntervalBezierSpan, IntervalControl, RationalControlBounds,
    analytic_carrier::AnalyticSupport,
    analytic_curve_incidence::certify_nurbs_curve_on_support,
    analytic_section_spline::{anchored_hermite, section_curve},
    prelude::*,
    proof_interval_bezier_spans,
};
use monstertruck_core::interval::Interval;
use std::f64::consts::{PI, TAU};

/// Exact regular two-branch section chart of a plane and ring torus.
#[derive(Clone, Copy, Debug)]
pub struct TorusPlaneSection {
    center: Point3,
    axis: Vector3,
    normal: Vector3,
    transverse: Vector3,
    major: f64,
    minor: f64,
    offset: f64,
    slope: f64,
}

/// Complete-locus correspondence of a source curve to a finite section.
#[derive(Clone, Copy, Debug)]
pub struct TorusSectionCoverage {
    /// Angle at the source's first parameter endpoint.
    pub start_rad: f64,
    /// Signed unwrapped angular traversal, at most one revolution.
    pub sweep_rad: f64,
    /// Which of the two disconnected transverse branches is occupied.
    pub positive_branch: bool,
    /// Bidirectional separation bound at corresponding meridian angles.
    pub max_deviation_mm: f64,
    /// Accumulated numerical angular uncertainty of the endpoints.
    pub angular_error_rad: f64,
}

impl TorusPlaneSection {
    /// Create a regular chart, rejecting tangent or merged branches.
    /// This represents the actual tilted plane, not its axial approximation.
    #[must_use = "Invalid geometry has no regular motion or section chart."]
    pub fn new(
        center: Point3,
        axis: Vector3,
        plane_origin: Point3,
        plane_normal: Vector3,
        major: f64,
        minor: f64,
    ) -> Option<Self> {
        let al = axis.magnitude();
        let nl = plane_normal.magnitude();
        if !([
            center.x,
            center.y,
            center.z,
            plane_origin.x,
            plane_origin.y,
            plane_origin.z,
            major,
            minor,
            al,
            nl,
        ]
        .into_iter()
        .all(f64::is_finite)
            && major > minor
            && minor > 0.0
            && al > 0.0
            && nl > 0.0)
        {
            return None;
        }
        let axis = axis / al;
        let normal = plane_normal / nl;
        let cosine = normal.dot(axis);
        let horizontal = normal - axis * cosine;
        let horizontal_norm = horizontal.magnitude();
        if horizontal_norm <= f64::EPSILON {
            return None;
        }
        let offset = (plane_origin - center).dot(normal) / horizontal_norm;
        let slope = -cosine / horizontal_norm;
        let normal = horizontal / horizontal_norm;
        let transverse = axis.cross(normal).normalize();
        if !offset.is_finite()
            || !slope.is_finite()
            || major - offset.abs() <= minor * slope.hypot(1.0)
        {
            return None;
        }
        Some(Self {
            center,
            axis,
            normal,
            transverse,
            major,
            minor,
            offset,
            slope,
        })
    }

    /// The tube radius controls angular endpoint registration.
    #[must_use = "The tube radius determines the angular registration scale."]
    pub const fn minor_radius(self) -> f64 { self.minor }

    /// Conservative global speed per radian of the lifted meridian.
    #[must_use = "The returned bound controls the physical angular error."]
    pub fn speed_bound(self) -> f64 {
        let inner = self.major - self.minor;
        let separation = self
            .minor
            .mul_add(-self.slope.hypot(1.0), self.major - self.offset.abs());
        let root = (inner * separation).sqrt();
        let rho = self.major + self.minor;
        let x = self.minor.mul_add(self.slope.abs(), self.offset.abs());
        self.minor
            * self
                .slope
                .hypot(1.0)
                .hypot((x.mul_add(self.slope.abs(), rho)) / root)
    }

    fn root_lower(self) -> f64 {
        ((self.major - self.minor)
            * (self
                .minor
                .mul_add(-self.slope.hypot(1.0), self.major - self.offset.abs())))
        .sqrt()
    }

    /// Bound both complete exact curves at equal meridian angle.
    ///
    /// Pair the same branch sign in both charts. The square-root difference
    /// factors through its positive separated roots; no sampled point
    /// correspondence is required.
    #[must_use = "An available bound is required for continuous section equivalence."]
    pub fn same_angle_correspondence(self, other: Self) -> Option<f64> {
        let rho_a = self.major + self.minor;
        let rho_b = other.major + other.minor;
        let x_a = self.minor.mul_add(self.slope.abs(), self.offset.abs());
        let x_b = other.minor.mul_add(other.slope.abs(), other.offset.abs());
        let z_delta = (self.minor - other.minor).abs();
        let rho_delta = (self.major - other.major).abs() + z_delta;
        let x_delta = other.slope.abs().mul_add(
            z_delta,
            (self.slope - other.slope)
                .abs()
                .mul_add(self.minor, (self.offset - other.offset).abs()),
        );
        let denominator = self.root_lower() + other.root_lower();
        if denominator <= 0.0 {
            return None;
        }
        let y_delta = (rho_a + rho_b).mul_add(rho_delta, (x_a + x_b) * x_delta) / denominator;
        let frame = (self.axis - other.axis).magnitude().mul_add(
            self.minor,
            (self.transverse - other.transverse).magnitude().mul_add(
                rho_a,
                (self.normal - other.normal)
                    .magnitude()
                    .mul_add(x_a, (self.center - other.center).magnitude()),
            ),
        );
        let scale = self
            .center
            .to_vec()
            .magnitude()
            .max(other.center.to_vec().magnitude())
            .max(rho_a)
            .max(rho_b)
            .max(x_a)
            .max(x_b)
            .max(1.0);
        let margin = 2048.0 * f64::EPSILON * scale * (1.0 + scale / denominator);
        let bound = frame + x_delta.hypot(y_delta).hypot(z_delta) + margin;
        bound.is_finite().then_some(bound)
    }

    /// Evaluate either separated exact branch at a meridian angle.
    #[must_use = "The returned point lies on the selected analytic branch."]
    pub fn evaluate(self, angle: f64, positive_branch: bool) -> Point3 {
        let (sine, cosine) = angle.sin_cos();
        let rho = self.minor.mul_add(cosine, self.major);
        let height = self.minor * sine;
        let plane_x = self.slope.mul_add(height, self.offset);
        let branch_y = ((rho - plane_x.abs()) * (rho + plane_x.abs())).sqrt()
            * if positive_branch { 1.0 } else { -1.0 };
        self.center + self.normal * plane_x + self.transverse * branch_y + self.axis * height
    }

    /// Exact point and meridian-angle derivative on one separated branch.
    #[must_use = "The returned point and derivative define the analytic section jet."]
    pub fn evaluate_with_tangent(self, angle: f64, positive_branch: bool) -> (Point3, Vector3) {
        let (sine, cosine) = angle.sin_cos();
        let rho = self.minor.mul_add(cosine, self.major);
        let drho = -self.minor * sine;
        let height = self.minor * sine;
        let axial_velocity = self.minor * cosine;
        let plane_x = self.slope.mul_add(height, self.offset);
        let plane_velocity = self.slope * axial_velocity;
        let branch_y = ((rho - plane_x.abs()) * (rho + plane_x.abs())).sqrt()
            * if positive_branch { 1.0 } else { -1.0 };
        let branch_velocity = rho.mul_add(drho, -plane_x * plane_velocity) / branch_y;
        (
            self.center + self.normal * plane_x + self.transverse * branch_y + self.axis * height,
            self.normal * plane_velocity
                + self.transverse * branch_velocity
                + self.axis * axial_velocity,
        )
    }

    /// Construct a finite directed section spline with a complete physical
    /// error bound and actual topology endpoints.
    ///
    /// A regular noncircular torus-plane section is not itself a rational
    /// conic.
    #[must_use = "The result is the certified finite spline, if one exists."]
    pub fn spline_between(
        self,
        start: f64,
        sweep: f64,
        positive_branch: bool,
        endpoints: [Point3; 2],
        tolerance: f64,
    ) -> Option<BsplineCurve<Point3>> {
        if !start.is_finite()
            || !sweep.is_finite()
            || sweep == 0.
            || sweep.abs() > TAU
            || !tolerance.is_finite()
            || tolerance <= 0.
        {
            return None;
        }
        let end = start + sweep;
        if (self.evaluate(start, positive_branch) - endpoints[0]).magnitude() > tolerance * 0.25
            || (self.evaluate(end, positive_branch) - endpoints[1]).magnitude() > tolerance * 0.25
        {
            return None;
        }
        let curve = section_curve(start, end, endpoints, |a, b, anchors| {
            let controls = anchored_hermite(
                self.evaluate_with_tangent(a, positive_branch),
                self.evaluate_with_tangent(b, positive_branch),
                b - a,
                anchors,
            );
            let span = BsplineCurve::new(KnotVector::bezier_knot(3), controls.to_vec()).ok()?;
            // Prove the whole cubic's carrier residual and correct directed
            // branch, not merely its analytic endpoint interpolation.
            let rational = NurbsCurve::from(span);
            // Reject coarse Hermite candidates algebraically before the
            // interval traversal. Refining a poor candidate's enclosure
            // cannot improve the actual curve.
            self.global_section_fit(&rational, tolerance * 0.4)?;
            let proof = self.certify(&rational, tolerance * 0.5)?;
            (proof.positive_branch == positive_branch && proof.sweep_rad * sweep > 0.)
                .then_some(controls)
        })?;
        let proof = self.certify(&NurbsCurve::from(curve.clone()), tolerance)?;
        let angular = proof.angular_error_rad + tolerance / self.minor;
        let start_delta =
            monstertruck_core::scalar::signed_periodic_delta(start, proof.start_rad, TAU);
        (proof.positive_branch == positive_branch
            && start_delta.abs() <= angular
            && (proof.sweep_rad - sweep).abs() <= 2. * angular)
            .then_some(curve)
    }

    // A whole-spline polynomial incidence bound avoids subdividing every
    // span down to the requested length tolerance merely to bound the
    // variation of its enclosing coordinate box. Projection onto the plane
    // changes x alone; the torus distance is exactly the radial error of
    // its meridian circle. Lift that meridian displacement through the
    // separated branch's uniformly bounded Jacobian.
    fn global_section_fit(self, curve: &NurbsCurve<Vector4>, tolerance: f64) -> Option<f64> {
        let normal = (self.normal - self.axis * self.slope).normalize();
        let plane = AnalyticSupport::Plane {
            origin: self.center + self.normal * self.offset,
            normal,
        };
        let torus = AnalyticSupport::Torus {
            center: self.center,
            axis: self.axis,
            major_radius: self.major,
            minor_radius: self.minor,
        };
        let dp = certify_nurbs_curve_on_support(curve, plane, tolerance).deviation_mm()?;
        let dt = certify_nurbs_curve_on_support(curve, torus, tolerance).deviation_mm()?;
        let slope = Interval::point(self.slope.abs());
        let x_error = Interval::point(dp)
            .mul_outward(Interval::point(1.).add_outward(slope.square()).sqrt()?);
        let meridian_error = Interval::point(dt).add_outward(x_error);
        if meridian_error.hi >= self.minor {
            return None;
        }
        let band = Interval::point(self.minor).add_outward(meridian_error);
        let rho_min = Interval::point(self.major).sub_outward(band).lo;
        let rho_max = Interval::point(self.major).add_outward(band).hi;
        let x_max = Interval::point(self.offset.abs())
            .add_outward(slope.mul_outward(band))
            .hi;
        if rho_min <= x_max {
            return None;
        }
        let root = Interval::point(rho_min)
            .square()
            .sub_outward(Interval::point(x_max).square())
            .sqrt()?;
        let lift_radial_derivative = Interval::point(rho_max).checked_div(root)?;
        let d_z = Interval::point(x_max)
            .mul_outward(slope)
            .checked_div(root)?;
        let lift = lift_radial_derivative
            .square()
            .add_outward(d_z.square())
            .add_outward(slope.square())
            .add_outward(Interval::point(1.))
            .sqrt()?;
        let fit = x_error.add_outward(meridian_error.mul_outward(lift)).hi;
        (fit.is_finite() && fit < tolerance).then_some(fit)
    }

    /// Read the meridian chart of a plane-projected physical point. This is
    /// a proposal only; use the complete-curve certificate for admission.
    #[must_use = "The chart proposal must identify a regular branch."]
    pub fn angle_and_branch(self, point: Point3) -> Option<(f64, bool)> {
        let p = point - self.center;
        let y = p.dot(self.transverse);
        let z = p.dot(self.axis);
        let radial = self.slope.mul_add(z, self.offset).hypot(y) - self.major;
        (y.is_finite() && y != 0.0 && z.is_finite() && radial.is_finite() && radial.hypot(z) > 0.0)
            .then(|| (z.atan2(radial), y > 0.0))
    }

    fn local_control(self, control: IntervalControl) -> IntervalControl {
        let xyz = std::array::from_fn::<_, 3, _>(|i| {
            control[i].sub_outward(control[3].scale(self.center[i]))
        });
        let project = |v: Vector3| {
            xyz[0]
                .scale(v.x)
                .add_outward(xyz[1].scale(v.y))
                .add_outward(xyz[2].scale(v.z))
        };
        [
            project(self.normal),
            project(self.transverse),
            project(self.axis),
            control[3],
        ]
    }

    fn plane_x(self, z: Interval) -> Interval {
        z.scale(self.slope)
            .add_outward(Interval::point(self.offset))
    }

    fn meridian(self, y: Interval, z: Interval) -> Option<(Interval, Interval, Interval)> {
        let rho = self.plane_x(z).square().add_outward(y.square()).sqrt()?;
        let u = rho.sub_outward(Interval::point(self.major));
        Some((rho, u, z))
    }

    fn endpoint_angle(self, control: &IntervalControl) -> Option<(f64, f64)> {
        let bounds = RationalControlBounds::from_controls(std::iter::once(control))?;
        let [_, y, z] = bounds.position;
        let (_, u, v) = self.meridian(y, z)?;
        let center = u.mid().hypot(v.mid());
        let delta = u.width().hypot(v.width());
        if center <= delta || !center.is_finite() {
            return None;
        }
        let uncertainty = 64.0_f64.mul_add(f64::EPSILON, (delta / (center - delta)).atan());
        Some((v.mid().atan2(u.mid()), uncertainty))
    }

    // One finite interval of the original rational curve. All expressions
    // are enclosed by outward-rounded arithmetic and positive rational
    // Bernstein hulls, including its angular derivative.
    fn piece(
        self,
        span: &IntervalBezierSpan,
        tolerance: f64,
        global_fit: Option<f64>,
    ) -> Option<Piece> {
        let bounds = RationalControlBounds::from_controls(span.values.iter())?;
        let [source_x, source_y, height] = bounds.position;
        if !source_y.directed() {
            return None;
        }
        let (rho, meridian_x, meridian_z) = self.meridian(source_y, height)?;
        // A proper open angular half-plane excludes hidden extra turns.
        if !(meridian_x.directed() || meridian_z.directed()) {
            return None;
        }
        let [_, transverse_velocity, height_velocity] = bounds.derivative(
            span.values.iter().zip(span.values.iter().skip(1)),
            span.values.len().checked_sub(1)?,
        )?;
        let projected_x = self.plane_x(height);
        let drho = projected_x
            .mul_outward(height_velocity.scale(self.slope))
            .add_outward(source_y.mul_outward(transverse_velocity))
            .checked_div(rho)?;
        let numerator = meridian_x
            .mul_outward(height_velocity)
            .sub_outward(meridian_z.mul_outward(drho));
        if !numerator.directed() {
            return None;
        }
        let fit = if let Some(fit) = global_fit {
            fit
        } else {
            let meridian_length = meridian_x
                .square()
                .add_outward(meridian_z.square())
                .sqrt()?;
            let meridian_error = meridian_length
                .sub_outward(Interval::point(self.minor))
                .magnitude();
            // Compare the projected source (rho,z) with its radial image on
            // the meridian circle. Both endpoints and the intervening segment
            // lie in this bounded box. Bound the exact lift Jacobian there.
            let scale = Interval::point(self.minor).checked_div(meridian_length)?;
            let radial_box = rho.union(
                meridian_x
                    .mul_outward(scale)
                    .add_outward(Interval::point(self.major)),
            );
            let height_box = height.union(meridian_z.mul_outward(scale));
            let x_box = self.plane_x(height_box);
            let min_rho = radial_box.lo;
            let max_x = x_box.magnitude();
            if min_rho <= max_x {
                return None;
            }
            let root = Interval::point(min_rho)
                .square()
                .sub_outward(Interval::point(max_x).square())
                .sqrt()?;
            let lift_radial_derivative = Interval::point(radial_box.hi).checked_div(root)?;
            let lift_height_derivative = Interval::point(max_x)
                .scale(self.slope.abs())
                .checked_div(root)?;
            // Frobenius norm is a conservative upper bound on the 3x2 lift
            // Jacobian. Both parameter directions are included.
            let lift = lift_radial_derivative
                .square()
                .add_outward(lift_height_derivative.square())
                .add_outward(Interval::point(self.slope).square())
                .add_outward(Interval::point(1.0))
                .sqrt()?
                .hi;
            let plane_error = source_x.sub_outward(projected_x).magnitude();
            Interval::point(meridian_error)
                .scale(lift)
                .add_outward(Interval::point(plane_error))
                .hi
        };
        if !fit.is_finite() || fit > tolerance {
            return None;
        }
        let (start_angle, start_error) = self.endpoint_angle(span.values.first()?)?;
        let (end_angle, end_error) = self.endpoint_angle(span.values.last()?)?;
        let sweep = monstertruck_core::scalar::signed_periodic_delta(start_angle, end_angle, TAU);
        let error = 64.0_f64.mul_add(f64::EPSILON, start_error + end_error);
        if sweep.abs() + error >= PI
            || (sweep.is_sign_positive() != (numerator.lo > 0.0) && sweep.abs() > error)
        {
            return None;
        }
        Some(Piece {
            start: start_angle,
            end: end_angle,
            sweep,
            error,
            fit,
            positive: source_y.lo > 0.0,
            forward: numerator.lo > 0.0,
        })
    }

    /// Certify branch separation, incidence and strictly directed
    /// continuous angular coverage for every positive source knot span.
    ///
    /// Failure or exhaustion of the explicit subdivision budget is not
    /// acceptance.
    #[must_use = "The caller must inspect the complete geometric certificate before using the section."]
    #[expect(
        clippy::float_cmp,
        reason = "Internal full-multiplicity knots must be detected exactly, without merging narrow spans."
    )]
    pub fn certify(
        self,
        curve: &NurbsCurve<Vector4>,
        tolerance: f64,
    ) -> Option<TorusSectionCoverage> {
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return None;
        }
        let spline = curve.non_rationalized();
        let knots = spline.knot_vector();
        let degree = spline.degree();
        let count = spline.control_points().len();
        let lo = knots[degree];
        let hi = knots[count];
        // An internal full-multiplicity knot may be discontinuous even
        // though both incident spans separately lie on the branch.
        if knots
            .as_ref()
            .windows(degree + 1)
            .any(|w| w[0] > lo && w[0] < hi && w[0] == w[degree])
        {
            return None;
        }
        let global_fit = self.global_section_fit(curve, tolerance);
        let mut spans = proof_interval_bezier_spans(spline)?;
        for span in &mut spans {
            for p in &mut span.values {
                *p = self.local_control(*p);
            }
        }
        let mut stack = spans
            .into_iter()
            .rev()
            .map(|span| (span, 0usize))
            .collect::<Vec<_>>();
        let mut total = 0.0_f64;
        let mut uncertainty = 0.0_f64;
        let mut max_fit = 0.0_f64;
        let mut first: Option<Piece> = None;
        let mut last: Option<Piece> = None;
        let mut visits = 0usize;
        while let Some((span, depth)) = stack.pop() {
            visits += 1;
            if visits > 65_536 || depth > 32 {
                return None;
            }
            let Some(piece) = self.piece(&span, tolerance, global_fit) else {
                let [left, right] = span.split()?;
                stack.push((right, depth + 1));
                stack.push((left, depth + 1));
                continue;
            };
            if let Some(previous) = last
                && (previous.positive != piece.positive
                    || previous.forward != piece.forward
                    || monstertruck_core::scalar::signed_periodic_delta(
                        previous.end,
                        piece.start,
                        TAU,
                    )
                    .abs()
                        > previous.error + piece.error)
            {
                return None;
            }
            first.get_or_insert(piece);
            last = Some(piece);
            total += piece.sweep;
            uncertainty += piece.error;
            max_fit = max_fit.max(piece.fit);
        }
        let first = first?;
        if total.abs() <= uncertainty || total.abs() > TAU + uncertainty {
            return None;
        }
        let fit = self.speed_bound().mul_add(uncertainty, max_fit);
        if !fit.is_finite() || fit > tolerance {
            return None;
        }
        Some(TorusSectionCoverage {
            start_rad: first.start,
            sweep_rad: total,
            positive_branch: first.positive,
            max_deviation_mm: fit,
            angular_error_rad: uncertainty,
        })
    }
}

#[derive(Clone, Copy)]
struct Piece {
    start: f64,
    end: f64,
    sweep: f64,
    error: f64,
    fit: f64,
    positive: bool,
    forward: bool,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn torus_section_certifies_both_branches_and_reversal() -> anyhow::Result<()> {
        let origin = Point3::new(0.075, 0.0, 0.0);
        for normal in [Vector3::unit_x(), Vector3::new(1.0, 0.0, 0.4)] {
            let chart = TorusPlaneSection::new(
                Point3::origin(),
                Vector3::unit_z(),
                origin,
                normal,
                0.55,
                0.2,
            )
            .ok_or_else(|| anyhow::anyhow!("valid chart"))?;
            // The polyline is an approximate source. Its complete segments,
            // not merely their vertices, must match the analytic branch.
            let n = 128;
            for branch in [false, true] {
                for direction in [-1.0, 1.0] {
                    let points = (0..=n)
                        .map(|i| {
                            chart.evaluate(direction * PI * f64::from(i) / f64::from(n), branch)
                        })
                        .collect::<Vec<_>>();
                    for p in &points {
                        assert!(((*p - origin).dot(normal)).abs() < 1e-12);
                        let rho = p.x.hypot(p.y);
                        assert!(((rho - 0.55).hypot(p.z) - 0.2).abs() < 1e-12);
                    }
                    let mut knots = vec![0.0];
                    knots.extend((0..=n).map(f64::from));
                    knots.push(f64::from(n));
                    let spline =
                        NurbsCurve::from(BsplineCurve::new(KnotVector::from(knots), points)?);
                    let proof = chart
                        .certify(&spline, 0.001)
                        .ok_or_else(|| anyhow::anyhow!("section coverage"))?;
                    assert_eq!(proof.positive_branch, branch);
                    assert!((-direction).mul_add(PI, proof.sweep_rad).abs() < 1e-8);
                    assert!(proof.max_deviation_mm <= 0.001);
                }
            }
        }
        assert!(
            TorusPlaneSection::new(
                Point3::origin(),
                Vector3::unit_z(),
                Point3::new(0.36, 0.0, 0.0),
                Vector3::unit_x(),
                0.55,
                0.2
            )
            .is_none()
        );
        Ok(())
    }

    #[test]
    fn constructs_nonradial_quarter_round_at_native_precision() -> anyhow::Result<()> {
        for normal in [Vector3::unit_x(), Vector3::new(1., 0., 0.4)] {
            let chart = TorusPlaneSection::new(
                Point3::origin(),
                Vector3::unit_z(),
                Point3::new(0.075, 0., 0.),
                normal,
                0.55,
                0.2,
            )
            .ok_or_else(|| anyhow::anyhow!("valid regular chart"))?;
            for branch in [false, true] {
                for (start, sweep) in [(PI / 2., PI / 2.), (PI, -PI / 2.)] {
                    let ends = [
                        chart.evaluate(start, branch),
                        chart.evaluate(start + sweep, branch),
                    ];
                    let spline = chart
                        .spline_between(start, sweep, branch, ends, 1e-6)
                        .ok_or_else(|| anyhow::anyhow!("native precision finite section"))?;
                    let rational = NurbsCurve::from(spline);
                    let proof = chart
                        .certify(&rational, 1e-6)
                        .ok_or_else(|| anyhow::anyhow!("complete section proof"))?;
                    assert!(proof.max_deviation_mm <= 1e-6);
                    assert_eq!(proof.positive_branch, branch);
                    assert!((proof.sweep_rad - sweep).abs() < 1e-8);
                    assert!((rational.front() - ends[0]).magnitude() < 1e-12);
                    assert!((rational.back() - ends[1]).magnitude() < 1e-12);
                    for i in 0..=32 {
                        let p = rational.evaluate(f64::from(i) / 32.);
                        assert!(((p.x.hypot(p.y) - 0.55).hypot(p.z) - 0.2).abs() < 1e-6);
                        assert!(
                            (p - Point3::new(0.075, 0., 0.))
                                .dot(normal.normalize())
                                .abs()
                                < 1e-6
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn axial_torus_section_rejects_branch_switch_and_retracing() -> anyhow::Result<()> {
        let chart = TorusPlaneSection::new(
            Point3::origin(),
            Vector3::unit_z(),
            Point3::new(0.075, 0.0, 0.0),
            Vector3::unit_x(),
            0.55,
            0.2,
        )
        .ok_or_else(|| anyhow::anyhow!("valid chart"))?;
        let a = chart.evaluate(0.0, true);
        let b = chart.evaluate(0.1, true);
        let knots = KnotVector::from(vec![0.0, 0.0, 1.0, 2.0, 2.0]);
        let backtracking = NurbsCurve::from(BsplineCurve::new(knots, vec![a, b, a])?);
        assert!(chart.certify(&backtracking, 0.01).is_none());
        let crossing = NurbsCurve::from(BsplineCurve::new(
            KnotVector::bezier_knot(1),
            vec![a, chart.evaluate(0.1, false)],
        )?);
        assert!(chart.certify(&crossing, 0.01).is_none());
        Ok(())
    }
}
