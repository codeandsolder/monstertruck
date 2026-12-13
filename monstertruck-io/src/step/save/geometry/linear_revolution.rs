//! Exact circular elementary surfaces obtained from a straight meridian.
//! Both imported and modeling-layer revolutions use this placement and UV
//! transform. STEP ISO 10303-42 §4.5.61 uses axial length, not slant length,
//! as the second cone parameter: radius(v) = radius(0) + v*tan(alpha).

use super::{ConstStepLength, Formatter, Result, StepFormat, VectorAsDirection};
use monstertruck_geometry::prelude::*;
use step_p21::text::RealDisplay;

/// Right-circular STEP placement and native-to-STEP parameter transform.
pub struct LinearRevolutionFrame {
    pub(crate) location: Point3,
    pub(crate) axis: Vector3,
    pub(crate) reference: Vector3,
    pub(crate) radius: f64,
    pub(crate) semi_angle: f64,
    pub(crate) uv: Matrix3,
}

struct Meridian {
    axis: Vector3,
    reference: Vector3,
    foot: Point3,
    radius: f64,
    radial_step: f64,
    axial_step: f64,
    anchor: f64,
}

impl Meridian {
    fn new(line: Line<Point3>, origin: Point3, axis: Vector3) -> Option<Self> {
        let axis_length = axis.magnitude();
        if !axis_length.is_finite() || axis_length <= 0.0 {
            return None;
        }
        let axis = axis / axis_length;
        let foot = |point: Point3| origin + axis * (point - origin).dot(axis);
        let radial = [line.0 - foot(line.0), line.1 - foot(line.1)];
        let lengths = radial.map(InnerSpace::magnitude);
        // A cone may begin exactly at the singular apex. Use the other
        // meridian end when the first radial direction is roundoff-sized.
        let second = lengths[0] <= 64.0 * f64::EPSILON * lengths[1];
        let index = usize::from(second);
        let radius = lengths[index];
        if !radius.is_finite() || radius <= 0.0 {
            return None;
        }
        let reference = radial[index] / radius;
        let derivative = line.1 - line.0;
        let length = derivative.magnitude();
        let axial_step = derivative.dot(axis);
        let radial_step = derivative.dot(reference);
        let tangential = derivative.dot(axis.cross(reference));
        if !length.is_finite()
            || !axial_step.is_finite()
            || axial_step.abs() <= 1.0e-11 * length
            || tangential.abs() > 1.0e-11 * length
        {
            // A skew generator is not a circular cone or cylinder.
            return None;
        }
        // Eliminate only roundoff-level radial drift, not an engineering
        // approximation of a shallow cone by a cylinder.
        let radial_step = if radial_step.abs() <= 64.0 * f64::EPSILON * length {
            0.0
        } else {
            radial_step
        };
        Some(Self {
            axis,
            reference,
            foot: foot(if second { line.1 } else { line.0 }),
            radius,
            radial_step,
            axial_step,
            anchor: if second { 1.0 } else { 0.0 },
        })
    }
}

struct CircularPlacement {
    axis: Vector3,
    reference: Vector3,
    radial_scale: f64,
    axial_scale: f64,
    angular_sign: f64,
}

impl CircularPlacement {
    fn new(transform: Matrix4, meridian: &Meridian) -> Option<Self> {
        let columns = [transform.x, transform.y, transform.z, transform.w];
        if columns
            .into_iter()
            .flat_map(|p| [p.x, p.y, p.z, p.w])
            .any(|x| !x.is_finite())
            || transform.x.w != 0.0
            || transform.y.w != 0.0
            || transform.z.w != 0.0
            || transform.w.w == 0.0
        {
            return None;
        }
        let vector = |v| transform.transform_vector(v) / transform.w.w;
        let reference = vector(meridian.reference);
        let tangent = vector(meridian.axis.cross(meridian.reference));
        let axis = vector(meridian.axis);
        let [radial_scale, tangent_scale, axial_scale] =
            [reference, tangent, axis].map(InnerSpace::magnitude);
        if [radial_scale, tangent_scale, axial_scale]
            .into_iter()
            .any(|x| !x.is_finite() || x <= 0.0)
        {
            return None;
        }
        let [reference, tangent, axis] = [
            reference / radial_scale,
            tangent / tangent_scale,
            axis / axial_scale,
        ];
        let eps = 1.0e-11;
        if (radial_scale - tangent_scale).abs() > eps * radial_scale.max(tangent_scale)
            || reference.dot(tangent).abs() > eps
            || reference.dot(axis).abs() > eps
            || tangent.dot(axis).abs() > eps
        {
            // Distinct axial scaling is allowed; elliptic and sheared
            // cross-sections are not elementary circular STEP surfaces.
            return None;
        }
        let angular_sign = reference.cross(tangent).dot(axis).signum();
        Some(Self {
            axis,
            reference,
            radial_scale,
            axial_scale,
            angular_sign,
        })
    }
}

impl LinearRevolutionFrame {
    pub(crate) fn new(
        profile: Line<Point3>,
        origin: Point3,
        axis: Vector3,
        transform: Matrix4,
        orientation: bool,
    ) -> Option<Self> {
        let meridian = Meridian::new(profile, origin, axis)?;
        let placement = CircularPlacement::new(transform, &meridian)?;
        let axial_step = meridian.axial_step * placement.axial_scale;
        let radius = meridian.radius * placement.radial_scale;
        let semi_angle = (meridian.radial_step * placement.radial_scale / axial_step).atan();
        let location = transform.transform_point(meridian.foot);
        if !radius.is_finite()
            || radius <= 0.0
            || !semi_angle.is_finite()
            || [location.x, location.y, location.z]
                .into_iter()
                .any(|x| !x.is_finite())
        {
            return None;
        }
        // Represent narrowing cones by reversing the STEP axis. Both chart
        // coordinates change sign, preserving handedness and the physical
        // points. Negative STEP semi-angles are not interoperable.
        let axis_sign = if semi_angle < 0.0 { -1.0 } else { 1.0 };
        let axial_step = axial_step * axis_sign;
        let axial = Vector3::new(0.0, axial_step, 0.0);
        let angular = Vector3::new(placement.angular_sign * axis_sign, 0.0, 0.0);
        let offset = Vector3::new(0.0, -meridian.anchor * axial_step, 1.0);
        let (first, second) = if orientation {
            (axial, angular)
        } else {
            (angular, axial)
        };
        Some(Self {
            location,
            axis: placement.axis * axis_sign,
            reference: placement.reference,
            radius,
            semi_angle: semi_angle.abs(),
            uv: Matrix3::from_cols(first, second, offset),
        })
    }
}

impl StepFormat for LinearRevolutionFrame {
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result {
        let position_idx = idx + 1;
        let location_idx = idx + 2;
        let axis_idx = idx + 3;
        let ref_direction_idx = idx + 4;
        let radius = RealDisplay(self.radius);
        if self.semi_angle == 0.0 {
            f.write_fmt(format_args!(
                "#{idx} = CYLINDRICAL_SURFACE('', #{position_idx}, {radius});\n"
            ))?;
        } else {
            let semi_angle = RealDisplay(self.semi_angle);
            f.write_fmt(format_args!(
                "#{idx} = CONICAL_SURFACE('', #{position_idx}, {radius}, {semi_angle});\n"
            ))?;
        }
        f.write_fmt(format_args!("#{position_idx} = AXIS2_PLACEMENT_3D('', #{location_idx}, #{axis_idx}, #{ref_direction_idx});\n"))?;
        StepFormat::fmt(&self.location, location_idx, f)?;
        StepFormat::fmt(&VectorAsDirection(self.axis), axis_idx, f)?;
        StepFormat::fmt(&VectorAsDirection(self.reference), ref_direction_idx, f)
    }
}
impl ConstStepLength for LinearRevolutionFrame {
    const LENGTH: usize = 5;
}
impl super::StepLength for LinearRevolutionFrame {
    fn step_length(&self) -> usize { Self::LENGTH }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::load::{PcurveHolder, Table, step_geometry::StepParameterCurve};
    use crate::step::save::{CompleteStepDisplay, StepDisplay, StepHeaderDescriptor, StepSurface};
    use monstertruck_modeling::{Curve, Curve2D, Surface};
    use step_p21::tables::EntityTable;

    #[test]
    fn exact_cone_pcurves_preserve_axial_units_orientation_and_apex() -> anyhow::Result<()> {
        for [front, back] in [[3.0, 5.0], [5.0, 3.0], [0.0, 3.0], [3.0, 0.0], [3.0, -2.0]] {
            let profile = Line(Point3::new(front, 0.0, 2.0), Point3::new(back, 0.0, 6.0));
            for reflection in [-1.0, 1.0] {
                for reversed in [false, true] {
                    let transform = Matrix4::from_translation(Vector3::new(1.0, 5.0, 3.0))
                        * Matrix4::from_nonuniform_scale(2.0, 2.0 * reflection, 4.0);
                    let mut revolution = Processor::new(RevolutionSurface::by_revolution(
                        Curve::Line(profile),
                        Point3::origin(),
                        Vector3::unit_z(),
                    ))
                    .transformed(transform);
                    if reversed {
                        revolution.invert();
                    }
                    let surface = Surface::Revolution(revolution);
                    let (p0, p1) = if reversed {
                        (Point2::new(0.3, 0.15), Point2::new(0.8, 0.85))
                    } else {
                        (Point2::new(0.15, 0.3), Point2::new(0.85, 0.8))
                    };
                    let native =
                        ParameterCurve::new(Curve2D::Line(Line(p0, p1)), Box::new(surface.clone()));
                    let step = CompleteStepDisplay::new(
                        StepDisplay::new(&native, 1),
                        StepHeaderDescriptor::default(),
                    )
                    .to_string();
                    let cone = step
                        .lines()
                        .find(|line| line.contains("CONICAL_SURFACE("))
                        .ok_or_else(|| anyhow::anyhow!("missing elementary cone"))?;
                    let angle: f64 = cone
                        .rsplit_once(',')
                        .ok_or_else(|| anyhow::anyhow!("missing cone angle"))?
                        .1
                        .trim()
                        .trim_end_matches(");")
                        .parse()?;
                    assert!(angle > 0.0 && angle < std::f64::consts::FRAC_PI_2);
                    assert!(!step.contains("B_SPLINE_SURFACE"));
                    let table = Table::from_step(&step)?;
                    let owned = EntityTable::<PcurveHolder>::get_owned(&table, 1)?;
                    let restored: StepParameterCurve = (&owned)
                        .try_into()
                        .map_err(|error| anyhow::anyhow!("{error}"))?;
                    for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
                        assert!(
                            native.evaluate(t).near(&restored.evaluate(t)),
                            "cone pcurve: {front}->{back}, reflection={reflection}, reversed={reversed}, t={t}: {:?} vs {:?}",
                            native.evaluate(t),
                            restored.evaluate(t)
                        );
                        let uv = Line(p0, p1).evaluate(t);
                        let point = native.evaluate(t);
                        let radial = Vector3::new(point.x - 1.0, point.y - 5.0, 0.0);
                        if radial.magnitude() > KERNEL_EPSILON {
                            assert_eq!(
                                surface.normal(uv.x, uv.y).dot(radial) > 0.0,
                                surface.same_sense()
                            );
                        }
                    }
                }
            }
        }
        Ok(())
    }
}
