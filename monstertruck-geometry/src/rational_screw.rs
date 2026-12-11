//! Piecewise rational-quadratic screw motion used by CAD exporters.
//!
//! The transverse projection is an exact circular arc. Axial height is
//! interpolated with the same rational weights, so this is not the ideal
//! constant-speed mathematical helix. Preserve the actual chart when
//! reconstructing a source rather than silently substituting an ideal helix.

use crate::{prelude::*, usize_to_f64};

mod meridian_intersection;
pub use meridian_intersection::{
    ScrewMeridianCarrier, ScrewMeridianIntersection, intersect_screw_meridian_carrier,
};

/// A finite screw motion with a uniform angular increment per rational span.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RationalScrewMotion {
    origin: Point3,
    axis: Vector3,
    angle_rad: f64,
    axial_travel_mm: f64,
    spans: usize,
}

impl RationalScrewMotion {
    /// Construct a motion. Each rational circular span must be strictly
    /// shorter than a half-turn, with positive midpoint weight.
    #[must_use]
    pub fn new(
        origin: Point3,
        axis: Vector3,
        angle_rad: f64,
        axial_travel_mm: f64,
        spans: usize,
    ) -> Option<Self> {
        let magnitude = axis.magnitude();
        let step = angle_rad / usize_to_f64(spans);
        spans.checked_mul(2)?.checked_add(4)?;
        if !finite_point(origin)
            || !magnitude.is_finite()
            || magnitude <= 0.0
            || !step.is_finite()
            || step == 0.0
            || step.abs() >= std::f64::consts::PI
            || !axial_travel_mm.is_finite()
            || axial_travel_mm == 0.0
        {
            return None;
        }
        Some(Self {
            origin,
            axis: axis / magnitude,
            angle_rad,
            axial_travel_mm,
            spans,
        })
    }

    /// Point on the motion axis.
    #[must_use]
    pub const fn origin(self) -> Point3 { self.origin }

    /// Unit axis, defining the signs of both rotation and translation.
    #[must_use]
    pub const fn axis(self) -> Vector3 { self.axis }

    /// Signed total angular travel, including multiple turns.
    #[must_use]
    pub const fn angle_rad(self) -> f64 { self.angle_rad }

    /// Signed total axial travel.
    #[must_use]
    pub const fn axial_travel_mm(self) -> f64 { self.axial_travel_mm }

    /// Number of quadratic circular spans.
    #[must_use]
    pub const fn spans(self) -> usize { self.spans }

    /// Signed axial advance in one positive revolution around the axis.
    #[must_use]
    pub fn pitch_mm(self) -> f64 { std::f64::consts::TAU * self.axial_travel_mm / self.angle_rad }

    /// Rigid transform of the initial section to the final section.
    #[must_use]
    pub fn end_transform(self) -> Matrix4 {
        Matrix4::from_translation(self.origin.to_vec() + self.axis * self.axial_travel_mm)
            * Matrix4::from_axis_angle(self.axis, Rad(self.angle_rad))
            * Matrix4::from_translation(-self.origin.to_vec())
    }

    /// Bound the axial difference between this rational path and the
    /// constant-pitch mathematical helix at the same azimuth.
    #[must_use]
    pub fn max_axial_deviation_mm(self) -> f64 {
        let half_angle = self.angle_rad.abs() / (2.0 * usize_to_f64(self.spans));
        let weight = half_angle.cos();
        let denominator_min = (1.0 + weight) * 0.5;
        // The circular rational azimuth has derivative 2*sin(half)/D(t).
        // Integrate its deviation from uniform angular speed from the
        // nearer endpoint (distance at most 1/2 in local parameter).
        let slope = half_angle.sin() / half_angle;
        let angular_fraction_error = 0.5
            * (slope - 1.0)
                .abs()
                .max((slope / denominator_min - 1.0).abs());
        // The rational axial fraction differs from t by
        // (w-1)*t*(1-t)*(1-2*t)/D(t).
        let axial_fraction_error = (1.0 - weight) / (4.0 * denominator_min);
        self.axial_travel_mm.abs() / usize_to_f64(self.spans)
            * (angular_fraction_error + axial_fraction_error)
    }

    fn count(self) -> usize { self.spans * 2 + 1 }

    /// Euclidean pole and positive relative weight for one path control.
    #[must_use]
    pub fn control(self, point: Point3, index: usize) -> Option<(Point3, f64)> {
        if index >= self.count() {
            return None;
        }
        let fraction = usize_to_f64(index) / usize_to_f64(self.count() - 1);
        let (sin, cos) = (self.angle_rad * fraction).sin_cos();
        let weight = if index % 2 == 0 {
            1.0
        } else {
            (0.5 * self.angle_rad / usize_to_f64(self.spans)).cos()
        };
        let local = point - self.origin;
        let axial = self.axis.dot(local);
        let radial = local - self.axis * axial;
        let pole = self.origin
            + self.axis * self.axial_travel_mm.mul_add(fraction, axial)
            + (radial * cos + self.axis.cross(radial) * sin) / weight;
        finite_point(pole).then_some((pole, weight))
    }

    fn knots(self) -> Option<KnotVector> {
        let mut knots = Vec::new();
        knots.try_reserve_exact(self.count() + 3).ok()?;
        knots.extend([0.0; 3]);
        for span in 1..self.spans {
            let t = usize_to_f64(span) / usize_to_f64(self.spans);
            knots.extend([t; 2]);
        }
        knots.extend([1.0; 3]);
        KnotVector::try_from(knots).ok()
    }

    fn controls(self, point: Point3, profile_weight: f64) -> Option<Vec<Vector4>> {
        let mut controls = Vec::new();
        controls.try_reserve_exact(self.count()).ok()?;
        for index in 0..self.count() {
            let (pole, weight) = self.control(point, index)?;
            let homogeneous = pole.to_homogeneous() * (weight * profile_weight);
            project(homogeneous)?;
            controls.push(homogeneous);
        }
        Some(controls)
    }

    /// Exact rational path of a point under this finite motion.
    #[must_use]
    pub fn curve(self, point: Point3) -> Option<NurbsCurve<Vector4>> {
        Some(NurbsCurve::new(
            BsplineCurve::new(self.knots()?, self.controls(point, 1.0)?).ok()?,
        ))
    }

    /// Tensor-product sweep of a positive-weight rational profile. The
    /// original profile is the U direction; screw motion is the V direction.
    #[must_use]
    pub fn surface(self, profile: &BsplineCurve<Vector4>) -> Option<NurbsSurface<Vector4>> {
        let controls = profile
            .control_points()
            .iter()
            .map(|&pole| self.controls(project(pole)?, pole.w))
            .collect::<Option<Vec<_>>>()?;
        Some(NurbsSurface::new(
            BsplineSurface::new((profile.knot_vector().clone(), self.knots()?), controls).ok()?,
        ))
    }
}

fn finite_point(point: Point3) -> bool {
    point.x.is_finite() && point.y.is_finite() && point.z.is_finite()
}

fn project(pole: Vector4) -> Option<Point3> {
    if !pole.w.is_finite() || pole.w <= 0.0 {
        return None;
    }
    let point = Point3::new(pole.x / pole.w, pole.y / pole.w, pole.z / pole.w);
    finite_point(point).then_some(point)
}

/// A source ruled strip reconstructed by one shared rational screw motion.
#[derive(Clone, Copy, Debug)]
pub struct RationalScrewStrip {
    /// Motion recovered from the complete authored control net.
    pub motion: RationalScrewMotion,
    /// Initial cross-section segment, in source chart order.
    pub section: [Point3; 2],
    /// Initial section's homogeneous weights (up to one common scale).
    pub section_weights: [f64; 2],
    /// Whether the authored U parameter follows the screw, rather than V.
    pub sweep_along_u: bool,
    /// Continuous distance bound after piecewise affine reparameterization
    /// of the quadratic knot intervals, including relative weight error.
    pub max_deviation_mm: f64,
}

fn bezier_partition(knots: &KnotVector, spans: usize) -> bool {
    let n = knots.len();
    if n != spans * 2 + 4 || n < 6 {
        return false;
    }
    let first = knots[0];
    let last = knots[n - 1];
    if !first.is_finite()
        || !last.is_finite()
        || knots[..3].iter().any(|&k| k != first)
        || knots[n - 3..].iter().any(|&k| k != last)
    {
        return false;
    }
    let mut previous = first;
    for pair in knots[3..n - 3].chunks_exact(2) {
        if !pair[0].is_finite() || pair[0] <= previous || pair[0] != pair[1] {
            return false;
        }
        previous = pair[0];
    }
    last > previous
}

fn axis_from_cross(cross: Vector3) -> Option<Vector3> {
    let magnitude = cross.magnitude();
    (magnitude.is_finite() && magnitude > 0.0).then(|| cross / magnitude)
}

fn row_axis_candidates(points: &[Point3]) -> impl Iterator<Item = Vector3> {
    // Translation cancels in consecutive endpoint second differences.
    // Midpoint sag also cancels translation, providing a second independent
    // radial direction even for a strip containing only two angular spans.
    let differences = points
        .iter()
        .step_by(2)
        .collect::<Vec<_>>()
        .windows(3)
        .map(|p| (*p[2] - *p[1]) - (*p[1] - *p[0]))
        .collect::<Vec<_>>();
    let sags = (0..points.len() - 2)
        .step_by(2)
        .map(|i| (points[i + 1] - points[i]) - (points[i + 2] - points[i]) * 0.5)
        .collect::<Vec<_>>();
    [differences, sags].into_iter().filter_map(|vectors| {
        let cross = vectors
            .windows(2)
            .map(|d| d[0].cross(d[1]))
            .max_by(|a, b| a.magnitude2().total_cmp(&b.magnitude2()))?;
        axis_from_cross(cross)
    })
}

fn shared_axis_candidates(rows: &[Vec<Point3>; 2]) -> impl Iterator<Item = Vector3> {
    let chord = |row: &[Point3]| row[2] - row[0];
    let sag = |row: &[Point3]| (row[1] - row[0]) - chord(row) * 0.5;
    let [a, b] = rows;
    let rail_chord = chord(b) - chord(a);
    let rail_sag = sag(b) - sag(a);
    // For non-axial section directions, differences between rails cancel
    // the common screw advance. The sag is radial and the chord tangential.
    // For axial sections the section itself supplies the axis; orient it
    // using the rotation of the nondegenerate rail.
    let section = b[0] - a[0];
    let rotation = [sag(a).cross(chord(a)), sag(b).cross(chord(b))]
        .into_iter()
        .max_by(|a, b| a.magnitude2().total_cmp(&b.magnitude2()))
        .unwrap_or_else(Vector3::zero);
    [
        axis_from_cross(rail_sag.cross(rail_chord)),
        axis_from_cross(section * section.dot(rotation).signum()),
    ]
    .into_iter()
    .flatten()
}

fn propose_motion(
    row: &[Vector4],
    points: &[Point3],
    axis: Vector3,
    spans: usize,
) -> Option<RationalScrewMotion> {
    let midpoint_weight = row[1].w / row[0].w;
    if !(0.0..1.0).contains(&midpoint_weight) {
        return None;
    }
    let step = 2.0 * midpoint_weight.acos();
    let chord = points[2] - points[0];
    let transverse = chord - axis * axis.dot(chord);
    // Invert the circular chord relation in the axis plane. The half-angle
    // form avoids cancellation of cos(step)-1 for short angular increments.
    let radial = (transverse + axis.cross(transverse) / (step * 0.5).tan()) * -0.5;
    let origin = points[0] - radial;
    let travel = axis.dot(*points.last()? - points[0]);
    RationalScrewMotion::new(origin, axis, step * usize_to_f64(spans), travel, spans)
}

fn certify_motion(
    rows: &[Vec<Vector4>; 2],
    motion: RationalScrewMotion,
    tolerance_mm: f64,
    sweep_along_u: bool,
) -> Option<RationalScrewStrip> {
    let section = [project(rows[0][0])?, project(rows[1][0])?];
    if section[0].distance(section[1]) <= 0.0 {
        return None;
    }
    let section_weights = [rows[0][0].w, rows[1][0].w];
    let mut point_error = 0.0_f64;
    let mut weight_error = 0.0_f64;
    let mut extent = 0.0_f64;
    for ((row, point), weight) in rows.iter().zip(section).zip(section_weights) {
        for (index, &authored) in row.iter().enumerate() {
            let source = project(authored)?;
            let (pole, relative_weight) = motion.control(point, index)?;
            point_error = point_error.max(source.distance(pole));
            let expected_weight = weight * relative_weight;
            if !expected_weight.is_finite() || expected_weight <= 0.0 {
                return None;
            }
            weight_error = weight_error.max((authored.w / expected_weight - 1.0).abs());
            extent = extent.max(pole.distance(section[0]));
        }
    }
    // With positive weights, the normalized rational basis is a convex
    // combination. Bound the Euclidean control perturbation directly and
    // the normalized-basis perturbation by the control-net diameter.
    if weight_error >= 1.0 {
        return None;
    }
    let max_deviation_mm = point_error + 4.0 * extent * weight_error / (1.0 - weight_error);
    (max_deviation_mm.is_finite() && max_deviation_mm <= tolerance_mm).then_some(
        RationalScrewStrip {
            motion,
            section,
            section_weights,
            sweep_along_u,
            max_deviation_mm,
        },
    )
}

/// Certify a degree-one by piecewise quadratic rational ruled strip in
/// either parameter direction. The angular step, pitch, and shared axis
/// are inferred from the authored poles, never from a tessellation.
/// Short strips can use the relationship between their two section rails to
/// recover the axis even when only one angular span is present.
/// Returns no evidence if the complete net exceeds the supplied allowance.
#[must_use]
pub fn certify_rational_screw_strip(
    net: &BsplineSurface<Vector4>,
    tolerance_mm: f64,
) -> Option<RationalScrewStrip> {
    if !tolerance_mm.is_finite() || tolerance_mm < 0.0 {
        return None;
    }
    let grid = net.control_points();
    let (rows, sweep_knots, section_knots, sweep_along_u) = match net.degrees() {
        (1, 2) if grid.len() == 2 => (
            [grid[0].clone(), grid[1].clone()],
            net.knot_vector_v(),
            net.knot_vector_u(),
            false,
        ),
        (2, 1) if grid.first()?.len() == 2 => (
            [
                grid.iter().map(|row| row[0]).collect(),
                grid.iter().map(|row| row[1]).collect(),
            ],
            net.knot_vector_u(),
            net.knot_vector_v(),
            true,
        ),
        _ => return None,
    };
    let count = rows[0].len();
    if count < 3
        || count % 2 == 0
        || rows[1].len() != count
        || section_knots.len() != 4
        || section_knots[0] != section_knots[1]
        || section_knots[2] != section_knots[3]
        || section_knots[1] >= section_knots[2]
    {
        return None;
    }
    let spans = (count - 1) / 2;
    if !bezier_partition(sweep_knots, spans) {
        return None;
    }
    let points = [
        rows[0]
            .iter()
            .copied()
            .map(project)
            .collect::<Option<Vec<_>>>()?,
        rows[1]
            .iter()
            .copied()
            .map(project)
            .collect::<Option<Vec<_>>>()?,
    ];
    let axes = points
        .iter()
        .flat_map(|row| row_axis_candidates(row))
        .chain(shared_axis_candidates(&points));
    axes.flat_map(|axis| {
        rows.iter()
            .zip(&points)
            .filter_map(move |(row, points)| propose_motion(row, points, axis, spans))
    })
    .filter_map(|motion| certify_motion(&rows, motion, tolerance_mm, sweep_along_u))
    .min_by(|a, b| a.max_deviation_mm.total_cmp(&b.max_deviation_mm))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_screw_strips_recover_from_shared_rail_evidence() -> anyhow::Result<()> {
        let origin = Point3::new(4.0, -2.0, 7.0);
        let axis = Vector3::new(1.0, -2.0, 3.0).normalize();
        let radial = axis.cross(Vector3::unit_x()).normalize();
        for spans in [1, 2] {
            for angle in [-0.8, 0.8] {
                let motion = RationalScrewMotion::new(origin, axis, angle, -0.5, spans)
                    .expect("valid screw");
                // Radial, axial, and skew section directions, including one
                // rail on the axis. Recognition must recover the same motion,
                // not merely fit the sampled end positions.
                for (first, second) in [
                    (origin + radial * 2.0, origin + radial * 3.0),
                    (origin + radial * 2.0, origin + radial * 2.0 + axis * 0.4),
                    (origin + radial * 2.0, origin + radial * 3.0 + axis * 0.4),
                    (origin, origin + radial * 3.0 + axis * 0.4),
                ] {
                    let profile = BsplineCurve::new(
                        KnotVector::bezier_knot(1),
                        vec![first.to_homogeneous(), second.to_homogeneous() * 0.7],
                    )?;
                    let source = motion.surface(&profile).expect("screw chart");
                    let mut net: BsplineSurface<Vector4> = source.clone().into();
                    for sweep_along_u in [false, true] {
                        let recovered = certify_rational_screw_strip(&net, 1.0e-9)
                            .expect("short complete chart proof");
                        assert_eq!(recovered.sweep_along_u, sweep_along_u);
                        assert_eq!(recovered.motion.spans(), spans);
                        assert!((recovered.motion.pitch_mm() - motion.pitch_mm()).abs() < 1.0e-9);
                        assert!(recovered.motion.axis().dot(axis).abs() > 1.0 - 1.0e-12);
                        let recovered_profile = BsplineCurve::new(
                            KnotVector::bezier_knot(1),
                            recovered
                                .section
                                .into_iter()
                                .zip(recovered.section_weights)
                                .map(|(p, w)| p.to_homogeneous() * w)
                                .collect(),
                        )?;
                        let replay = recovered
                            .motion
                            .surface(&recovered_profile)
                            .expect("replay");
                        for u in [0.0, 0.37, 1.0] {
                            for v in [0.0, 0.19, 0.57, 1.0] {
                                assert!(
                                    source.evaluate(u, v).distance(replay.evaluate(u, v)) < 1.0e-9
                                );
                            }
                        }
                        net.swap_axes();
                    }
                    net.control_points_mut().nth(1).expect("interior pole").x += 0.02;
                    assert!(certify_rational_screw_strip(&net, 1.0e-6).is_none());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn rational_screw_strip_recovers_rotated_axis_and_rejects_local_distortion()
    -> anyhow::Result<()> {
        let origin = Point3::new(4.0, -2.0, 7.0);
        let axis = Vector3::new(1.0, -2.0, 3.0).normalize();
        let radial = axis.cross(Vector3::unit_x()).normalize();
        let motion = RationalScrewMotion::new(origin, axis, -2.5 * std::f64::consts::TAU, -3.0, 20)
            .expect("valid screw");
        let profile = BsplineCurve::new(
            KnotVector::bezier_knot(1),
            vec![
                (origin + radial * 2.0).to_homogeneous(),
                (origin + radial * 3.0 + axis * 0.4).to_homogeneous() * 0.7,
            ],
        )?;
        let mut net: BsplineSurface<Vector4> =
            motion.surface(&profile).expect("screw chart").into();
        for sweep_along_u in [false, true] {
            let recovered =
                certify_rational_screw_strip(&net, 1.0e-9).expect("complete chart proof");
            assert_eq!(recovered.sweep_along_u, sweep_along_u);
            assert_eq!(recovered.motion.spans(), 20);
            assert!((recovered.motion.pitch_mm() - motion.pitch_mm()).abs() < 1.0e-9);
            assert!(recovered.motion.axis().dot(axis).abs() > 1.0 - 1.0e-12);
            net.swap_axes();
        }
        net.control_points_mut().nth(7).expect("interior pole").x += 0.02;
        assert!(certify_rational_screw_strip(&net, 1.0e-6).is_none());
        Ok(())
    }
}
