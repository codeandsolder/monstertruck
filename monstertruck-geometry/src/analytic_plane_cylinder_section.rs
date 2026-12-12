//! Exact finite plane/cylinder intersections selected by a directed marching
//! trace. The trace selects a branch; it is not the materialized curve.
//! Every accepted section independently satisfies both analytic carriers.

use crate::{
    analytic_carrier::AnalyticSupport,
    analytic_conic::affine_arc,
    analytic_curve_incidence::{
        CircularArcFrame, certify_cylindrical_arc_coverage, certify_nurbs_curve_on_support,
    },
    prelude::*,
};
use std::f64::consts::{FRAC_PI_2, TAU};

/// A certified physical plane and cylinder frame.
#[derive(Clone, Copy, Debug)]
pub struct PlaneCylinderSection {
    origin: Point3,
    axis: Vector3,
    radius: f64,
    plane_origin: Point3,
    normal: Vector3,
}

impl PlaneCylinderSection {
    /// Form a section of the supplied analytic supports, without fitting them.
    #[must_use = "No section is available for unsupported or degenerate carriers."]
    pub fn from_supports(a: AnalyticSupport, b: AnalyticSupport) -> Option<Self> {
        let ((
            AnalyticSupport::Plane {
                origin: plane_origin,
                normal,
            },
            AnalyticSupport::Cylinder {
                origin,
                axis,
                radius,
            },
        )
        | (
            AnalyticSupport::Cylinder {
                origin,
                axis,
                radius,
            },
            AnalyticSupport::Plane {
                origin: plane_origin,
                normal,
            },
        )) = (a, b)
        else {
            return None;
        };
        let al = axis.magnitude();
        let nl = normal.magnitude();
        if ![
            origin.x,
            origin.y,
            origin.z,
            plane_origin.x,
            plane_origin.y,
            plane_origin.z,
            al,
            nl,
            radius,
        ]
        .into_iter()
        .all(f64::is_finite)
            || al <= 0.
            || nl <= 0.
            || radius <= 0.
        {
            return None;
        }
        Some(Self {
            origin,
            axis: axis / al,
            radius,
            plane_origin,
            normal: normal / nl,
        })
    }

    /// Recognize the complete circular tensor before selecting its section.
    /// Both angular-first and axial-first homogeneous representations qualify.
    #[must_use = "A tensor must certify as a circular cylinder before section construction."]
    pub fn from_plane_and_tensor(plane: &Plane, mut net: BsplineSurface<Vector4>) -> Option<Self> {
        if net.degrees() == (1, 2) {
            net.swap_axes();
        }
        let (origin, axis, radius, _) =
            crate::analytic_cylinder_intersection::certified_circular_cylinder(&net)?;
        Self::from_supports(
            AnalyticSupport::Plane {
                origin: plane.origin(),
                normal: plane.normal(),
            },
            AnalyticSupport::Cylinder {
                origin,
                axis,
                radius,
            },
        )
    }

    fn radial(self, p: Point3) -> Vector3 {
        let delta = p - self.origin;
        delta - self.axis * delta.dot(self.axis)
    }

    const fn supports(self) -> [AnalyticSupport; 2] {
        [
            AnalyticSupport::Plane {
                origin: self.plane_origin,
                normal: self.normal,
            },
            AnalyticSupport::Cylinder {
                origin: self.origin,
                axis: self.axis,
                radius: self.radius,
            },
        ]
    }

    /// The complete homogeneous curve must be incident to both carriers.
    #[must_use = "The caller must inspect the complete geometric certificate before using the section."]
    pub fn certify(self, curve: &NurbsCurve<Vector4>, tolerance: f64) -> bool {
        self.supports()
            .into_iter()
            .all(|support| certify_nurbs_curve_on_support(curve, support, tolerance).is_proven())
    }

    fn plane_project(self, p: Point3) -> Point3 {
        p + self.axis * ((self.plane_origin - p).dot(self.normal) / self.axis.dot(self.normal))
    }

    // An axial section consists of at most two generators. The entire
    // directed trace must follow one finite generator, not switch branches.
    fn generator(self, points: &[Point3], tolerance: f64) -> Option<NurbsCurve<Vector4>> {
        let start = *points.first()?;
        let end = *points.last()?;
        let delta = end - start;
        let length = delta.dot(self.axis);
        if length.abs() <= tolerance || (delta - self.axis * length).magnitude() > tolerance {
            return None;
        }
        let sign = length.signum();
        let mut previous = 0.;
        let direction = delta / delta.magnitude();
        for &p in points {
            let station = (p - start).dot(direction);
            let residual = (p - start - direction * station).magnitude();
            if !station.is_finite()
                || !residual.is_finite()
                || residual > tolerance
                || station + tolerance < previous
                || station > delta.magnitude() + tolerance
                || (p - start).dot(self.axis) * sign < -tolerance
            {
                return None;
            }
            previous = station;
        }
        Some(NurbsCurve::new(
            BsplineCurve::new(
                KnotVector::bezier_knot(1),
                vec![start.to_homogeneous(), end.to_homogeneous()],
            )
            .ok()?,
        ))
    }

    fn ellipse(
        self,
        points: &[Point3],
        trace_tol: f64,
        chord_tol: f64,
    ) -> Option<NurbsCurve<Vector4>> {
        let center = self.plane_project(self.origin);
        let x = self.radial(*points.first()?).normalize();
        let y = self.axis.cross(x);
        let project =
            |v: Vector3| v - self.axis * (v.dot(self.normal) / self.axis.dot(self.normal));
        let major_bound = self.radius / self.axis.dot(self.normal).abs();
        let mut previous = x;
        let mut sweep = 0.0_f64;
        let mut direction = 0.0_f64;
        let mut previous_error = 0.0_f64;
        let mut previous_point: Option<Point3> = None;
        for &point in points {
            let radial = self.radial(point);
            let ray = radial.normalize();
            let lifted = self.plane_project(self.origin + ray * self.radius);
            let error = (lifted - point).magnitude();
            if !error.is_finite() || error > trace_tol {
                return None;
            }
            let step = self.axis.dot(previous.cross(ray)).atan2(previous.dot(ray));
            if !step.is_finite() || step.abs() > FRAC_PI_2 {
                return None;
            }
            if let Some(last) = previous_point {
                // In a proper angular wedge the trace chord is single-valued
                // in azimuth. Its exact section arc stays within sagitta plus
                // the maximum of the two measured endpoint displacements.
                if step.abs() <= 64. * f64::EPSILON {
                    if (point - last).magnitude() > trace_tol {
                        return None;
                    }
                } else {
                    if direction != 0. && step.is_sign_positive() != direction.is_sign_positive() {
                        return None;
                    }
                    direction = step.signum();
                }
                let sagitta = major_bound * 2. * (step * 0.25).sin().powi(2);
                if sagitta + previous_error.max(error) > chord_tol {
                    return None;
                }
                sweep += step;
            }
            previous_point = Some(point);
            previous = ray;
            previous_error = error;
        }
        if !sweep.is_finite()
            || sweep.abs() <= trace_tol / self.radius
            || sweep.abs() > 64.0_f64.mul_add(f64::EPSILON, TAU)
        {
            return None;
        }
        affine_arc(
            center,
            project(x * self.radius),
            project(y * self.radius),
            sweep.clamp(-TAU, TAU),
        )
    }

    /// Build the exact finite branch represented by an ordered spatial
    /// trace.
    ///
    /// The trace's piecewise straight segments must be consistently ordered
    /// and within `chord_tolerance` of the selected branch. The output
    /// itself is certified at `proof_tolerance` independently of that mesh
    /// allowance. Its endpoints must register with the actual topology at
    /// proof precision.
    #[must_use = "Only a fully certified finite branch may replace the trace."]
    pub fn curve_from_trace(
        self,
        trace: &[Point3],
        endpoints: [Point3; 2],
        trace_tolerance: f64,
        chord_tolerance: f64,
        proof_tolerance: f64,
    ) -> Option<NurbsCurve<Vector4>> {
        if trace.len() < 2
            || ![trace_tolerance, chord_tolerance, proof_tolerance]
                .into_iter()
                .all(|v| v.is_finite() && v > 0.)
            || (trace[0] - endpoints[0]).magnitude() > trace_tolerance
            || (*trace.last()? - endpoints[1]).magnitude() > trace_tolerance
        {
            return None;
        }
        let mut points = trace.to_vec();
        points[0] = endpoints[0];
        *points.last_mut()? = endpoints[1];
        let axial = self.axis.dot(self.normal).abs()
            <= monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.analytic_curve_axis_unit;
        let curve = if axial {
            self.generator(&points, trace_tolerance)?
        } else {
            self.ellipse(&points, trace_tolerance, chord_tolerance)?
        };
        if (curve.front() - endpoints[0]).magnitude() > proof_tolerance
            || (curve.back() - endpoints[1]).magnitude() > proof_tolerance
            || !self.certify(&curve, proof_tolerance)
        {
            return None;
        }
        if !axial {
            let radial = self.origin + self.radial(curve.front());
            let frame = CircularArcFrame::new(
                self.origin,
                self.axis,
                self.radius,
                radial,
                proof_tolerance,
            )?;
            certify_cylindrical_arc_coverage(&curve, frame)?;
        }
        Some(curve)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn section(normal: Vector3) -> PlaneCylinderSection {
        PlaneCylinderSection::from_supports(
            AnalyticSupport::Plane {
                origin: Point3::new(1., 2., 4.),
                normal,
            },
            AnalyticSupport::Cylinder {
                origin: Point3::new(1., 2., 3.),
                axis: Vector3::unit_z(),
                radius: 0.5,
            },
        )
        .expect("regular analytic carriers")
    }

    #[test]
    fn exact_section_retains_directed_major_and_minor_branches() {
        for normal in [Vector3::unit_z(), Vector3::new(0.2, 0.4, 1.).normalize()] {
            let section = section(normal);
            for sweep in [0.8, -0.8, 4., -4., TAU, -TAU] {
                let trace = (0..=64)
                    .map(|i| {
                        let a = sweep * f64::from(i) / 64.;
                        section.plane_project(
                            section.origin + Vector3::new(a.cos(), a.sin(), 0.) * section.radius,
                        )
                    })
                    .collect::<Vec<_>>();
                let endpoints = [trace[0], trace[64]];
                let curve = section
                    .curve_from_trace(&trace, endpoints, 1e-8, 1e-3, 1e-8)
                    .expect("exact directed section");
                assert!(section.certify(&curve, 1e-8));
                let middle = section.radial(curve.evaluate(0.5)).normalize();
                assert!(
                    (middle - Vector3::new((sweep * 0.5).cos(), (sweep * 0.5).sin(), 0.))
                        .magnitude()
                        < 1e-8
                );
                let mut reversed = trace.clone();
                reversed[32] = reversed[30];
                assert!(
                    section
                        .curve_from_trace(&reversed, endpoints, 1e-8, 1e-3, 1e-8)
                        .is_none()
                );
                let mut wrong = endpoints;
                wrong[1] += Vector3::unit_z() * 0.01;
                assert!(
                    section
                        .curve_from_trace(&trace, wrong, 1e-8, 1e-3, 1e-8)
                        .is_none()
                );
            }
        }
        let section = section(Vector3::unit_y());
        let points = [
            Point3::new(1.5, 2., 3.),
            Point3::new(1.5, 2., 4.),
            Point3::new(1.5, 2., 5.),
        ];
        assert!(
            section
                .curve_from_trace(&points, [points[0], points[2]], 1e-8, 1e-3, 1e-8)
                .is_some()
        );
        let switched = [
            points[0],
            Point3::new(1. + 0.5 * PI.cos(), 2., 4.),
            points[2],
        ];
        assert!(
            section
                .curve_from_trace(&switched, [points[0], points[2]], 1e-8, 1e-3, 1e-8)
                .is_none()
        );
    }
}
