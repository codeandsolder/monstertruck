//! The analytic hyperbola at an axis-parallel, axis-offset plane/cone intersection.
//!
//! This is a deliberately named conic regime. Oblique planes and planes
//! containing the cone axis are not misclassified as hyperbolas.

use crate::{
    analytic_curve_incidence::clamped_continuous,
    analytic_plane_deviation::{PlaneDeviationBounds, bound_nurbs_plane_deviation},
    analytic_radial_deviation::{RadialDeviationBounds, bound_nurbs_radial_deviation},
    prelude::{
        BoundedCurve, Matrix4, NurbsCurve, Point3, Processor, TrimmedCurve, UnitHyperbola, Vector3,
        Vector4,
    },
};
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;

/// Positive-radius cone/plane intersection, with a unique real branch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AxisParallelPlaneConeHyperbola {
    origin: Point3,
    axis: Vector3,
    plane_normal: Vector3,
    transverse: Vector3,
    offset: f64,
    radius: f64,
    slope: f64,
    /// Source normal/axis orthogonality residual (numerical, not silently zero).
    pub normal_axis_misalignment: f64,
}

/// Directed trim of a newly constructed analytic conic, not the original cubic.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrientedHyperbolaTrim {
    pub start_parameter: f64,
    pub end_parameter: f64,
    pub start_residual: f64,
    pub end_residual: f64,
}

impl OrientedHyperbolaTrim {
    #[must_use = "The returned direction flag identifies increasing hyperbola trim parameters."]
    pub fn forward(self) -> bool { self.start_parameter < self.end_parameter }
}

/// Whole-locus bounds in the same physical coordinate system as the carriers.
/// The symmetric upper bound is not a certificate of unchanged source B-rep.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HyperbolaSourceLocusBounds {
    /// Original spline deviation from the orthogonalized analytic plane.
    pub corrected_plane: PlaneDeviationBounds,
    /// Original spline deviation from the analytic cone.
    pub cone: RadialDeviationBounds,
    /// Upper bound on the Hausdorff distance to the finite healed trim.
    pub separation_upper: f64,
}

fn valid_point(point: Point3) -> bool {
    [point.x, point.y, point.z].into_iter().all(f64::is_finite)
}

fn unit(vector: Vector3) -> bool {
    vector.norm_squared().is_finite()
        && (vector.norm_squared() - 1.0).abs()
            <= DEFAULT_NUMERICAL_TOLERANCES.analytic_curve_axis_unit
}

impl AxisParallelPlaneConeHyperbola {
    /// Derive a single-nappe hyperbola from independently authored carriers.
    ///
    /// The source plane is parallel to the cone axis within a reported
    /// floating-point misalignment, and must not contain that axis. Other
    /// intersection regimes are rejected; there is no silent healing.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_carriers(
        plane_origin: Point3,
        plane_normal: Vector3,
        cone_origin: Point3,
        cone_axis: Vector3,
        reference_radius: f64,
        slope: f64,
    ) -> Option<Self> {
        if !valid_point(plane_origin)
            || !valid_point(cone_origin)
            || !unit(plane_normal)
            || !unit(cone_axis)
            || !reference_radius.is_finite()
            || reference_radius <= 0.0
            || !slope.is_finite()
            || slope <= 0.0
        {
            return None;
        }
        let misalignment = plane_normal.dot(&cone_axis);
        if !misalignment.is_finite()
            || misalignment.abs() > DEFAULT_NUMERICAL_TOLERANCES.analytic_curve_axis_unit
        {
            return None;
        }
        // Project away small source-axis direction noise; retain its amount
        // so that users can account for non-exact input plane parallelism.
        let axis = cone_axis.normalize();
        let normal = (plane_normal - axis * plane_normal.dot(&axis)).normalize();
        let transverse = axis.cross(&normal).normalize();
        let offset = (plane_origin - cone_origin).dot(&normal);
        let scale = [
            plane_origin.x.abs(),
            plane_origin.y.abs(),
            plane_origin.z.abs(),
            cone_origin.x.abs(),
            cone_origin.y.abs(),
            cone_origin.z.abs(),
            reference_radius,
            1.0,
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        let floor = 256.0 * f64::EPSILON * scale;
        // A plane through the cone axis produces intersecting generators,
        // not a hyperbola; a near-axis plane is not numerically resolvable.
        if !offset.is_finite() || offset.abs() <= floor || !floor.is_finite() {
            return None;
        }
        let semireal = offset.abs() / slope;
        let vertex_axial = (offset.abs() - reference_radius) / slope;
        if !semireal.is_finite() || semireal <= 0.0 || !vertex_axial.is_finite() {
            return None;
        }
        Some(Self {
            origin: cone_origin,
            axis,
            plane_normal: normal,
            transverse,
            offset,
            radius: reference_radius,
            slope,
            normal_axis_misalignment: misalignment,
        })
    }

    /// Evaluate the analytic hyperbola, including its smooth vertex at t=0.
    #[must_use = "The evaluated analytic hyperbola point is returned if the parameter is valid."]
    pub fn evaluate(self, t: f64) -> Option<Point3> {
        if !t.is_finite() {
            return None;
        }
        let transverse = self.offset.abs() * t.sinh();
        let radius = self.offset.abs() * t.cosh();
        let axial = (radius - self.radius) / self.slope;
        let point = self.origin
            + self.plane_normal * self.offset
            + self.transverse * transverse
            + self.axis * axial;
        valid_point(point).then_some(point)
    }

    /// Invert an original source topological vertex; reject any off-branch
    /// point rather than projecting it onto an unrelated nearby conic.
    #[must_use = "The optional parameter at vertex outcome must be inspected to distinguish a value from absence."]
    pub fn parameter_at_vertex(self, point: Point3, tolerance: f64) -> Option<(f64, f64)> {
        if !valid_point(point) || !tolerance.is_finite() || tolerance < 0.0 {
            return None;
        }
        let projected = (point - self.origin).dot(&self.transverse);
        let parameter = (projected / self.offset.abs()).asinh();
        let actual = self.evaluate(parameter)?;
        let residual = (actual - point).norm();
        (residual.is_finite() && residual <= tolerance).then_some((parameter, residual))
    }

    /// Maintain source edge start/end direction, including decreasing conic
    /// parameters across the vertex; no periodic wrapping is permitted.
    #[must_use = "The optional oriented trim outcome must be inspected to distinguish a value from absence."]
    pub fn oriented_trim(
        self,
        start: Point3,
        end: Point3,
        tolerance: f64,
    ) -> Option<OrientedHyperbolaTrim> {
        let (start_parameter, start_residual) = self.parameter_at_vertex(start, tolerance)?;
        let (end_parameter, end_residual) = self.parameter_at_vertex(end, tolerance)?;
        if !(start - end).norm().is_finite()
            || (start - end).norm() <= tolerance
            || start_parameter.total_cmp(&end_parameter).is_eq()
        {
            return None;
        }
        Some(OrientedHyperbolaTrim {
            start_parameter,
            end_parameter,
            start_residual,
            end_residual,
        })
    }

    /// Exact kernel-native hyperbola carrier, exportable as STEP HYPERBOLA.
    ///
    /// The source cubic is not reused and is not claimed equivalent. The
    /// returned trim retains the original directed endpoint order.
    #[must_use = "The native modeling curve is returned and must be retained for geometry construction."]
    pub fn modeling_curve(
        self,
        trim: OrientedHyperbolaTrim,
    ) -> Processor<TrimmedCurve<UnitHyperbola<Point3>>, Matrix4> {
        let real = self.offset.abs() / self.slope;
        let imaginary = self.offset.abs();
        let center =
            self.origin + self.plane_normal * self.offset - self.axis * (self.radius / self.slope);
        let normal = self.axis.cross(&self.transverse);
        let transform = Matrix4::from_columns(&[
            (self.axis * real).push(0.0),
            (self.transverse * imaginary).push(0.0),
            (normal * real.min(imaginary)).push(0.0),
            Vector4::new(center.x, center.y, center.z, 1.0),
        ]);
        Processor::with_transform(
            TrimmedCurve::new(
                UnitHyperbola::<Point3>::new(),
                (trim.start_parameter, trim.end_parameter),
            ),
            transform,
        )
    }

    /// Bound both directed distances between a complete continuous rational
    /// spline and the finite analytical hyperbola. Use the same transverse
    /// coordinate on both curves: after projecting the spline onto the
    /// corrected plane, the axial correction is at most the sum of the
    /// radial and plane residuals divided by the cone slope. A transverse
    /// coordinate outside the finite trim is clamped, charging the full
    /// Lipschitz bound on the analytic curve. Conversely, continuity covers
    /// the interval between the source endpoints, so only their transverse
    /// shortfall needs to be charged in the reverse direction.
    /// On a single regular branch, equal axial stations give an independent
    /// bound, without charging an axial move for a transverse source error.
    ///
    /// These proofs are independent of the two curves' parameterizations. The
    /// geometric brackets include their finite-f64 conditioning allowances;
    /// the final frame arithmetic is padded separately. As elsewhere these
    /// are not directed-rounding IEEE interval certificates.
    #[must_use = "inspect the whole-locus separation bound before admitting a repair"]
    pub fn bound_source_locus(
        self,
        source: &NurbsCurve<Vector4>,
        trim: OrientedHyperbolaTrim,
        target_gap: f64,
    ) -> Option<HyperbolaSourceLocusBounds> {
        if !clamped_continuous(source.non_rationalized()) {
            return None;
        }
        let transverse = |p: Point3| (p - self.origin).dot(&self.transverse);
        let first = transverse(self.evaluate(trim.start_parameter)?);
        let last = transverse(self.evaluate(trim.end_parameter)?);
        let (lo, hi) = (first.min(last), first.max(last));
        if !lo.is_finite() || !hi.is_finite() || lo >= hi {
            return None;
        }
        let corrected_plane = bound_nurbs_plane_deviation(
            source,
            self.origin + self.plane_normal * self.offset,
            self.plane_normal,
            target_gap,
        )?;
        let cone = bound_nurbs_radial_deviation(
            source,
            self.origin,
            self.axis,
            self.radius,
            self.slope,
            target_gap,
        )?;
        let transverse_extent = bound_nurbs_plane_deviation(
            source,
            self.origin + self.transverse * f64::midpoint(lo, hi),
            self.transverse,
            target_gap,
        )?;
        let source_first = transverse(source.front());
        let source_last = transverse(source.back());
        if !source_first.is_finite() || !source_last.is_finite() {
            return None;
        }
        let overshoot = (hi - lo).mul_add(-0.5, transverse_extent.upper).max(0.0);
        let endpoint_gap = (source_first.min(source_last) - lo)
            .max(hi - source_first.max(source_last))
            .max(0.0);
        let trim_gap = overshoot.max(endpoint_gap);
        let inverse_slope = self.slope.recip();
        let axial = (cone.radial_upper + corrected_plane.upper) * inverse_slope;
        let speed = inverse_slope.hypot(1.0);
        let scale = source
            .non_rationalized()
            .control_points()
            .iter()
            .fold(
                self.origin
                    .x
                    .abs()
                    .max(self.origin.y.abs())
                    .max(self.origin.z.abs())
                    .max(self.radius)
                    .max(self.offset.abs())
                    .max(1.0),
                |scale, p| {
                    scale
                        .max((p.x / p.w).abs())
                        .max((p.y / p.w).abs())
                        .max((p.z / p.w).abs())
                },
            )
            .max(lo.abs())
            .max(hi.abs());
        let frame_margin =
            1024.0 * f64::EPSILON * scale * (1.0 + self.slope) * (1.0 + inverse_slope);
        let separation_upper =
            speed.mul_add(trim_gap, corrected_plane.upper.hypot(axial)) + frame_margin;
        let separation_upper = self
            .same_axial_locus_upper(
                source,
                trim,
                corrected_plane.upper,
                target_gap,
                frame_margin,
            )
            .map_or(separation_upper, |bound| separation_upper.min(bound));
        separation_upper
            .is_finite()
            .then_some(HyperbolaSourceLocusBounds {
                corrected_plane,
                cone,
                separation_upper,
            })
    }

    // Match the source by axial station on any single regular half of the
    // hyperbola. This avoids converting a transverse source perturbation into
    // an unnecessarily large axial displacement on a shallow cone.
    fn same_axial_locus_upper(
        self,
        source: &NurbsCurve<Vector4>,
        trim: OrientedHyperbolaTrim,
        plane_error: f64,
        target_gap: f64,
        frame_margin: f64,
    ) -> Option<f64> {
        use crate::prelude::BsplineCurve;
        let sign = trim.start_parameter.signum();
        if !frame_margin.is_finite()
            || sign * trim.start_parameter <= 0.0
            || sign * trim.end_parameter <= 0.0
        {
            return None;
        }
        let points = source.non_rationalized().control_points();
        let max_weight = points.iter().map(|p| p.w).fold(0.0_f64, f64::max);
        let mut min_transverse = f64::INFINITY;
        let mut min_axial = f64::INFINITY;
        let mut projected = Vec::with_capacity(points.len());
        // Move each control into the orthonormal local frame and project onto
        // the analytic plane. Positive rational weights preserve the complete
        // convex-hull bounds, not just endpoint or sampled positions.
        for p in points {
            let weight = p.w / max_weight;
            let position = Point3::new(p.x / p.w, p.y / p.w, p.z / p.w) - self.origin;
            let x = position.dot(&self.transverse);
            let z = position.dot(&self.axis);
            if !(weight.is_normal() && weight > 0.0 && x.is_finite() && z.is_finite()) {
                return None;
            }
            min_transverse = min_transverse.min(sign * x);
            min_axial = min_axial.min(z);
            projected.push(Vector4::new(
                x * weight,
                self.offset * weight,
                z * weight,
                weight,
            ));
        }
        let axial = |point: Point3| (point - self.origin).dot(&self.axis);
        let first = axial(self.evaluate(trim.start_parameter)?);
        let last = axial(self.evaluate(trim.end_parameter)?);
        let (lo, hi) = (first.min(last), first.max(last));
        let transverse_floor = (min_transverse - frame_margin).next_down();
        if transverse_floor <= 0.0 || lo >= hi {
            return None;
        }
        let offset = self.offset.abs();
        // Both R = r0 + slope*z and S = hypot(x, offset) must stay strictly
        // above the vertex radius. For r >= min(R,S), the derivative of
        // sqrt(r^2-offset^2) is bounded by this decreasing function of r.
        let radius_floor = (self
            .slope
            .mul_add(min_axial.min(lo), self.radius)
            .min(transverse_floor.hypot(offset))
            - frame_margin)
            .next_down();
        if radius_floor <= offset || !radius_floor.is_finite() {
            return None;
        }
        let ratio = (offset / radius_floor).next_up();
        if ratio >= 1.0 {
            return None;
        }
        let denominator = ((1.0 - ratio).next_down() * (1.0 + ratio).next_down())
            .next_down()
            .sqrt()
            .next_down();
        if denominator <= 0.0 {
            return None;
        }
        let derivative = denominator.recip().next_up();
        let projected = NurbsCurve::new(BsplineCurve::new_unchecked(
            source.knot_vector().clone(),
            projected,
        ));
        let radial = bound_nurbs_radial_deviation(
            &projected,
            Point3::origin(),
            Vector3::z(),
            self.radius,
            self.slope,
            target_gap,
        )?;
        let transverse_error =
            ((radial.radial_upper + frame_margin).next_up() * derivative).next_up();
        // Match equal axial stations wherever possible and clamp the rest,
        // charging the complete axial extension/missing endpoint distance.
        // Continuity again supplies reverse-direction coverage between the
        // original endpoints, even for a nonuniform source parameterization.
        let extent = bound_nurbs_plane_deviation(
            source,
            self.origin + self.axis * lo.midpoint(hi),
            self.axis,
            target_gap,
        )?;
        let source_first = axial(source.front());
        let source_last = axial(source.back());
        if !source_first.is_finite() || !source_last.is_finite() {
            return None;
        }
        let overshoot = (hi - lo).mul_add(-0.5, extent.upper).max(0.0);
        let endpoint_gap = (source_first.min(source_last) - lo)
            .max(hi - source_first.max(source_last))
            .max(0.0);
        let speed = (self.slope * derivative).hypot(1.0);
        let bound = frame_margin
            .mul_add(
                1.0 + derivative + speed,
                speed.mul_add(
                    overshoot.max(endpoint_gap),
                    plane_error.hypot(transverse_error),
                ),
            )
            .next_up();
        bound.is_finite().then_some(bound)
    }

    /// Upper bound on the maximum distance of the *entire finite trim*
    /// from its original authored source plane, not only the endpoints.
    ///
    /// For the constructed analytic branch the signed plane residual is
    /// `C + A*cosh(t) + B*sinh(t)`. Bounding *both* hyperbolic functions
    /// over the complete closed parameter interval also covers floating-
    /// point transverse-frame nonorthogonality and small source plane tilt.
    /// A finite-f64 arithmetic allowance is added; this is not formally
    /// outward-rounded IEEE interval arithmetic.
    #[must_use = "The optional source plane residual upper outcome must be inspected to distinguish a value from absence."]
    pub fn source_plane_residual_upper(
        self,
        original_plane_origin: Point3,
        original_plane_normal: Vector3,
        trim: OrientedHyperbolaTrim,
    ) -> Option<f64> {
        if !valid_point(original_plane_origin)
            || !unit(original_plane_normal)
            || !trim.start_parameter.is_finite()
            || !trim.end_parameter.is_finite()
        {
            return None;
        }
        let largest_parameter = trim.start_parameter.abs().max(trim.end_parameter.abs());
        let largest_cosh = largest_parameter.cosh();
        let largest_sinh = largest_parameter.sinh();
        let real = self.offset.abs() / self.slope;
        let imaginary = self.offset.abs();
        let center =
            self.origin + self.plane_normal * self.offset - self.axis * (self.radius / self.slope);
        let constant = (center - original_plane_origin).dot(&original_plane_normal);
        let cosh_coefficient = real * self.axis.dot(&original_plane_normal);
        let sinh_coefficient = imaginary * self.transverse.dot(&original_plane_normal);
        let algebraic_upper = sinh_coefficient.abs().mul_add(
            largest_sinh,
            cosh_coefficient.abs().mul_add(largest_cosh, constant.abs()),
        );
        let coordinate_scale = [
            original_plane_origin.x.abs(),
            original_plane_origin.y.abs(),
            original_plane_origin.z.abs(),
            self.origin.x.abs(),
            self.origin.y.abs(),
            self.origin.z.abs(),
            center.x.abs(),
            center.y.abs(),
            center.z.abs(),
            real,
            imaginary,
            1.0,
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        let margin = 512.0 * f64::EPSILON * coordinate_scale * (1.0 + largest_cosh + largest_sinh);
        let upper = algebraic_upper + margin;
        upper.is_finite().then_some(upper)
    }

    #[must_use = "The cone reference origin is returned; ignoring it discards its placement."]
    pub const fn reference_origin(self) -> Point3 { self.origin }
    #[must_use = "The computed signed plane offset quantity is reported through this return value."]
    pub const fn signed_plane_offset(self) -> f64 { self.offset }
    #[must_use = "The computed reference radius quantity is reported through this return value."]
    pub const fn reference_radius(self) -> f64 { self.radius }
    #[must_use = "The computed slope quantity is reported through this return value."]
    pub const fn slope(self) -> f64 { self.slope }
    #[must_use = "The source plane normal is returned; ignoring it loses the orientation."]
    pub const fn plane_normal(self) -> Vector3 { self.plane_normal }
    #[must_use = "The source cone axis is returned; ignoring it loses the orientation."]
    pub const fn cone_axis(self) -> Vector3 { self.axis }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::ParametricCurve;

    fn example() -> AxisParallelPlaneConeHyperbola {
        AxisParallelPlaneConeHyperbola::from_carriers(
            Point3::new(0.0, -0.3, 2.0),
            Vector3::new(0.0, -1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Vector3::z(),
            0.5,
            1.5,
        )
        .unwrap()
    }

    #[test]
    fn full_hyperbola_lies_on_both_exact_carriers() {
        let curve = example();
        for i in -32..=32 {
            let t = f64::from(i) / 16.0;
            let p = curve.evaluate(t).unwrap();
            assert!((p.x.hypot(p.y) - 1.5f64.mul_add(p.z, 0.5)).abs() < 2.0e-14);
            assert!((p.y + 0.3).abs() < 1.0e-14);
            let (inverted, residual) = curve.parameter_at_vertex(p, 1.0e-12).unwrap();
            assert!((inverted - t).abs() < 1.0e-12);
            assert!(residual < 1.0e-12);
        }
    }

    #[test]
    fn modeling_curve_preserves_reversed_nonperiodic_parameters() {
        let hyperbola = example();
        let start = hyperbola.evaluate(1.2).unwrap();
        let end = hyperbola.evaluate(-0.4).unwrap();
        let trim = hyperbola.oriented_trim(start, end, 1.0e-12).unwrap();
        assert!(!trim.forward());
        let output = hyperbola.modeling_curve(trim);
        assert!((output.evaluate(trim.start_parameter) - start).norm() < 1.0e-12);
        assert!((output.evaluate(trim.end_parameter) - end).norm() < 1.0e-12);
        assert!(
            hyperbola
                .parameter_at_vertex(end + Vector3::new(0.01, 0.0, 0.0), 1.0e-8)
                .is_none()
        );
    }

    #[test]
    fn full_trim_source_plane_bound_includes_transverse_projection_residual() {
        let curve = example();
        let source_origin = Point3::new(0.0, -0.3, 2.0);
        let source_normal = Vector3::new(1.0e-9, -1.0, 0.0);
        let trim = curve
            .oriented_trim(
                curve.evaluate(-1.3).unwrap(),
                curve.evaluate(1.8).unwrap(),
                1.0e-12,
            )
            .unwrap();
        let upper = curve
            .source_plane_residual_upper(source_origin, source_normal, trim)
            .unwrap();
        assert!(upper.is_finite() && upper > 0.0);
        for sample in 0..=4096 {
            let t = -1.3 + 3.1 * f64::from(sample) / 4096.0;
            let point = curve.evaluate(t).unwrap();
            let deviation = (point - source_origin).dot(&source_normal).abs();
            assert!(
                deviation <= upper,
                "t={t}, deviation={deviation}, upper={upper}"
            );
        }
    }

    #[test]
    fn axial_witness_admits_small_transverse_displacement_on_regular_branch() {
        use crate::prelude::{BsplineCurve, KnotVector, MetricSpace};
        let hyperbola = AxisParallelPlaneConeHyperbola::from_carriers(
            Point3::new(0.0, 0.35, 0.0),
            Vector3::y(),
            Point3::origin(),
            Vector3::z(),
            1.0,
            0.5,
        )
        .unwrap();
        for sign in [1.0_f64, -1.0] {
            let [a, b] = [sign * 2.4, sign * 2.7];
            let endpoints = [a, b].map(|t| hyperbola.evaluate(t).unwrap());
            let center = hyperbola.origin + hyperbola.plane_normal * hyperbola.offset
                - hyperbola.axis * (hyperbola.radius / hyperbola.slope);
            // Exact rational quadratic for the independently specified
            // finite hyperbola: the middle pole is the tangent intersection,
            // with homogeneous weight cosh(half of the parameter span).
            let weight = ((b - a) * 0.5).cosh();
            let middle = hyperbola.evaluate(a.midpoint(b)).unwrap();
            let pole = center + (middle - center) / weight;
            let moved =
                pole + hyperbola.transverse * (sign * 0.0003) + hyperbola.plane_normal * 0.0004;
            let homogeneous = |p: Point3, w: f64| Vector4::new(p.x * w, p.y * w, p.z * w, w);
            let source = NurbsCurve::new(BsplineCurve::new_unchecked(
                KnotVector::from(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
                vec![
                    homogeneous(endpoints[0], 1.0),
                    homogeneous(moved, weight),
                    homogeneous(endpoints[1], 1.0),
                ],
            ));
            // Neither ordering nor a tiny endpoint shortfall may change
            // the whole-locus geometric guarantee.
            for (shift, reverse) in [(0.0, false), (0.0, true), (1e-6, false), (-1e-6, true)] {
                let ta = sign.mul_add(shift, a);
                let tb = sign.mul_add(-shift, b);
                let ends = [ta, tb].map(|t| hyperbola.evaluate(t).unwrap());
                let trim = if reverse {
                    hyperbola.oriented_trim(ends[1], ends[0], 1e-10)
                } else {
                    hyperbola.oriented_trim(ends[0], ends[1], 1e-10)
                }
                .unwrap();
                let bound = hyperbola
                    .bound_source_locus(&source, trim, 1e-9)
                    .unwrap()
                    .separation_upper;
                // The authored control moved exactly 500 nm, with the
                // same rational basis and unchanged endpoints.
                assert!(bound <= 0.0005, "sign {sign}, bound {bound}");
                for i in 0..=1024 {
                    let p = source.evaluate(f64::from(i) / 1024.0);
                    let radial = hyperbola.slope.mul_add(p.z, hyperbola.radius);
                    let parameter = sign * (radial / hyperbola.offset.abs()).acosh();
                    let q = hyperbola
                        .evaluate(parameter.clamp(ta.min(tb), ta.max(tb)))
                        .unwrap();
                    assert!(p.distance(q) <= bound);
                }
            }
        }
    }

    #[test]
    fn symmetric_locus_bound_covers_interior_departure_and_trim_mismatch() {
        use crate::prelude::{BsplineCurve, KnotVector, MetricSpace};
        let hyperbola = example();
        // Independent, continuous piecewise-linear approximation of a conic
        // with interior departures from its plane and a transverse overshoot.
        let points = [-0.5, -0.25, 0.0, 0.25, 0.5]
            .into_iter()
            .map(|t| {
                hyperbola.evaluate(t).unwrap()
                    + Vector3::new(0.0, 0.003 * (4.0 * t).mul_add(-t, 1.0), 0.0)
            })
            .collect::<Vec<_>>();
        let source = NurbsCurve::<Vector4>::from(BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]),
            points.clone(),
        ));
        // Shorter, equal, and longer finite trims; the reverse direction
        // requires a separate coverage argument even when both carriers fit.
        for (start, end) in [(-0.4, 0.4), (-0.5, 0.5), (-0.6, 0.6), (0.6, -0.6)] {
            let trim = hyperbola
                .oriented_trim(
                    hyperbola.evaluate(start).unwrap(),
                    hyperbola.evaluate(end).unwrap(),
                    1.0e-12,
                )
                .unwrap();
            let bound = hyperbola
                .bound_source_locus(&source, trim, 1.0e-9)
                .unwrap()
                .separation_upper;
            let target = (0..=1024)
                .map(|i| {
                    hyperbola
                        .evaluate((end - start).mul_add(f64::from(i) / 1024.0, start))
                        .unwrap()
                })
                .collect::<Vec<_>>();
            let segment_distance = |point: Point3, a: Point3, b: Point3| {
                let delta = b - a;
                let fraction = ((point - a).dot(&delta) / delta.norm_squared()).clamp(0.0, 1.0);
                point.distance(a + delta * fraction)
            };
            // Reverse direction: exact point-to-polyline distances, not
            // another use of the bound's carrier residual construction.
            for point in &target {
                let distance = points
                    .windows(2)
                    .map(|pair| segment_distance(*point, pair[0], pair[1]))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    distance <= bound,
                    "reverse distance {distance} exceeds {bound}"
                );
            }
            // Forward direction: dense independent target samples give a
            // slightly high estimate, allowing one target sample spacing.
            let sample_spacing = target
                .windows(2)
                .map(|pair| pair[0].distance(pair[1]))
                .fold(0.0_f64, f64::max);
            for i in 0..=256 {
                let point = source.evaluate(f64::from(i) / 256.0);
                let distance = target
                    .iter()
                    .map(|q| q.distance(point))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    distance <= bound + sample_spacing,
                    "forward distance {distance} exceeds {bound}"
                );
            }
            assert!(bound < 0.1, "unusable repair bound: {bound}");
        }
        let trim = hyperbola
            .oriented_trim(points[0], points[4], 1.0e-12)
            .unwrap();
        let discontinuous = NurbsCurve::<Vector4>::from(BsplineCurve::new_unchecked(
            KnotVector::from(vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0]),
            vec![points[0], points[1], points[3], points[4]],
        ));
        assert!(
            hyperbola
                .bound_source_locus(&discontinuous, trim, 1.0e-9)
                .is_none()
        );
    }

    #[test]
    fn other_plane_cone_intersection_regimes_are_rejected() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let axis = Vector3::z();
        assert!(
            AxisParallelPlaneConeHyperbola::from_carriers(
                origin,
                Vector3::y(),
                origin,
                axis,
                0.5,
                1.0,
            )
            .is_none()
        );
        assert!(
            AxisParallelPlaneConeHyperbola::from_carriers(
                Point3::new(0.0, 1.0, 0.0),
                axis,
                origin,
                axis,
                0.5,
                1.0,
            )
            .is_none()
        );
        assert!(
            AxisParallelPlaneConeHyperbola::from_carriers(
                Point3::new(0.0, 1.0, 0.0),
                Vector3::y(),
                origin,
                axis,
                0.5,
                0.0,
            )
            .is_none()
        );
    }
}
