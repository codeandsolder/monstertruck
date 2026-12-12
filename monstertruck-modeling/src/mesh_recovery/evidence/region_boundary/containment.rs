//! Bind source polygon and contact evidence to the shared analytic carrier geometry.

use super::super::{CircularMeridianEvidence, MeshEvidence, PlanarSupport, SpatialTrackEvidence};
use super::ContactCurveEvidence;
pub(super) use monstertruck_geometry::meridian_carrier::unit;
pub use monstertruck_geometry::meridian_carrier::{CarrierResidual, SurfaceCarrier};

/// Independent carrier constraints for the competing shared trim curves.
#[derive(Clone, Copy, Debug)]
pub struct SurfaceCurveAgreement {
    /// Residual of the finite endpoint line segment.
    pub line: Option<CarrierResidual>,
    /// Residual over the entire circular carrier, not just the observed arc.
    /// Exact containment of a nontrivial circular arc by an infinite plane
    /// or polynomial surface implies containment of the whole circle on its
    /// algebraic carrier; the chosen radial sheet is checked separately.
    pub circle: Option<CarrierResidual>,
}

/// Source-dependent measurements and fitted carrier construction.
pub trait MeshCarrierEvidence: Sized {
    /// Obtain the independent plane hypothesis of an original local support.
    #[must_use = "the plane is a candidate, not a recovered face"]
    fn from_planar_support(support: &PlanarSupport) -> Self;

    /// Use the independently fitted linear vertex-radius profile, rather than
    /// the apothem of the original polygonal support planes. An unresolved
    /// slope does not supply a linear-revolution hypothesis.
    #[must_use = "an unresolved radial profile has no carrier"]
    fn from_spatial_fit(fit: &SpatialTrackEvidence) -> Option<Self>;

    /// Obtain the circular meridian hypothesis without discarding its carrier.
    #[must_use = "the meridian requires independent region validation"]
    fn from_circular_meridian(fit: &CircularMeridianEvidence) -> Self;

    /// Test the shared trim geometry against this independent surface.
    #[must_use = "inspect the residuals and radial-sheet evidence"]
    fn measure(self, curves: &ContactCurveEvidence) -> SurfaceCurveAgreement;

    /// Measure all finite polygon-edge chords in the selected original
    /// supports, including internal tessellation edges. The maximum witness
    /// is a lower bound, and the maximum upper bound covers every chord.
    /// This is not a bound over polygon interiors or the reverse direction.
    /// When a continuous bound straddles the specified chord budget,
    /// subdivide the chord rather than confuse a loose bound with an error.
    #[must_use = "chord approximation is distinct from vertex interpolation"]
    fn measure_source_chords(
        self,
        evidence: &MeshEvidence,
        supports: &[usize],
        chord_budget: f64,
    ) -> Option<CarrierResidual>;

    /// Measure the filled original source facets of a circular revolution.
    /// A perimeter-only chord certificate does not bound polygon interiors.
    /// All original triangles (including the mesh's polygon fan
    /// triangulation) are checked against the same absolute budget.
    #[must_use = "the full-facet bound is distinct from source chord evidence"]
    fn measure_circular_source_facets(
        self,
        evidence: &MeshEvidence,
        supports: &[usize],
        budget: f64,
    ) -> Option<CarrierResidual>;
}

impl MeshCarrierEvidence for SurfaceCarrier {
    fn from_planar_support(support: &PlanarSupport) -> Self {
        Self::Plane {
            origin: support.origin,
            normal: support.normal,
        }
    }

    fn from_spatial_fit(fit: &SpatialTrackEvidence) -> Option<Self> {
        Some(Self::LinearRevolution {
            origin: fit.axis_origin,
            axis: fit.axis,
            radius_at_origin: fit.fitted_sample_radius_at_origin,
            slope: fit.fitted_sample_radius_slope?,
        })
    }

    fn from_circular_meridian(fit: &CircularMeridianEvidence) -> Self {
        Self::CircularRevolution {
            axial_center: fit.axial_center,
            axis: fit.axis,
            radial_center: fit.radial_center,
            profile_radius: fit.profile_radius,
        }
    }

    fn measure(self, curves: &ContactCurveEvidence) -> SurfaceCurveAgreement {
        SurfaceCurveAgreement {
            line: curves
                .line
                .as_ref()
                .and_then(|line| self.measure_segment(line.endpoints[0], line.endpoints[1])),
            circle: curves.circle.as_ref().and_then(|circle| {
                self.measure_circle(circle.center, circle.normal, circle.radius)
            }),
        }
    }

    fn measure_source_chords(
        self,
        evidence: &MeshEvidence,
        supports: &[usize],
        chord_budget: f64,
    ) -> Option<CarrierResidual> {
        if chord_budget.is_nan() || chord_budget < 0.0 {
            return None;
        }
        let mut result = None::<CarrierResidual>;
        for &id in supports {
            for &polygon in &evidence.planar_supports.get(id)?.source_face_indices {
                let vertices = evidence.source_polygon_vertices(polygon)?;
                for (&a, &b) in vertices.iter().zip(vertices.iter().cycle().skip(1)) {
                    let measured = self.measure_segment_to_budget(
                        *evidence.source.positions.get(a)?,
                        *evidence.source.positions.get(b)?,
                        chord_budget,
                        8,
                    )?;
                    if let Some(previous) = &mut result {
                        previous.upper_bound = previous.upper_bound.max(measured.upper_bound);
                        previous.witnessed_max = previous.witnessed_max.max(measured.witnessed_max);
                        if let Some(radius) = measured.minimum_profile_radius {
                            previous.minimum_profile_radius = Some(
                                previous
                                    .minimum_profile_radius
                                    .map_or(radius, |old| old.min(radius)),
                            );
                        }
                    } else {
                        result = Some(measured);
                    }
                }
            }
        }
        result
    }

    fn measure_circular_source_facets(
        self,
        evidence: &MeshEvidence,
        supports: &[usize],
        budget: f64,
    ) -> Option<CarrierResidual> {
        if !matches!(self, Self::CircularRevolution { .. }) {
            return None;
        }
        let mut result = None::<CarrierResidual>;
        for &id in supports {
            for &polygon in &evidence.planar_supports.get(id)?.source_face_indices {
                let vertices = evidence.source_polygon_vertices(polygon)?;
                let points = vertices
                    .iter()
                    .map(|&id| evidence.source.positions.get(id).copied())
                    .collect::<Option<Vec<_>>>()?;
                let measured = self.measure_circular_polygon(&points, budget)?;
                result = Some(result.map_or(measured, |previous| CarrierResidual {
                    upper_bound: previous.upper_bound.max(measured.upper_bound),
                    witnessed_max: previous.witnessed_max.max(measured.witnessed_max),
                    minimum_profile_radius: None,
                }));
            }
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::super::sample_fit::normal_basis;
    use super::super::{ContactCircleEvidence, ContactLineEvidence};
    use super::*;
    use crate::{InnerSpace, Point3, Vector3};
    use std::f64::consts::TAU;

    fn line(start: Point3, end: Point3) -> ContactLineEvidence {
        ContactLineEvidence {
            endpoints: [start, end],
            direction: (end - start).normalize(),
            chord_length: (end - start).magnitude(),
            max_vertex_offset: 0.0,
            max_reverse_step: 0.0,
            exactly_collinear: true,
        }
    }

    fn circle(center: Point3, normal: Vector3, radius: f64) -> ContactCircleEvidence {
        ContactCircleEvidence {
            center,
            normal,
            radius,
            plane_span_strength: 1.0,
            max_plane_residual: 0.0,
            max_vertex_radial_residual: 0.0,
            max_chord_radial_residual: 0.0,
            signed_sweep_radians: TAU,
            unsigned_sweep_radians: TAU,
            max_step_radians: 0.1,
            zero_angular_steps: 0,
        }
    }

    #[test]
    fn independent_plane_and_cone_contain_same_circle() -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(1.0e6, -2.0e6, 3.0);
        let axis = Vector3::unit_z();
        let center = origin + axis * 4.0;
        let profile = SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            radius_at_origin: 2.0,
            slope: 0.5,
        };
        let plane = SurfaceCarrier::Plane {
            origin: center,
            normal: axis,
        };
        let curves = ContactCurveEvidence {
            source_vertex_count: 16,
            closed: true,
            source_length: TAU * 4.0,
            line: None,
            circle: Some(circle(center, axis, 4.0)),
        };
        for carrier in [plane, profile] {
            let measured = carrier
                .measure(&curves)
                .circle
                .ok_or("missing circle constraint")?;
            assert!(measured.upper_bound < 1.0e-12);
        }
        let shifted = circle(center + Vector3::unit_x() * 0.125, axis, 4.0);
        let residual = profile
            .measure_circle(shifted.center, shifted.normal, shifted.radius)
            .ok_or("missing circle residual")?;
        assert!(residual.witnessed_max >= 0.1249);
        assert!(residual.upper_bound >= residual.witnessed_max);
        Ok(())
    }

    #[test]
    fn endpoint_containment_does_not_prove_a_cylindrical_chord()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let carrier = SurfaceCarrier::LinearRevolution {
            origin,
            axis: Vector3::unit_z(),
            radius_at_origin: 1.0,
            slope: 0.0,
        };
        let chord = line(Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let residual = carrier
            .measure_segment(chord.endpoints[0], chord.endpoints[1])
            .ok_or("missing line residual")?;
        assert!((residual.witnessed_max - 1.0).abs() < 1.0e-12);
        assert!((residual.upper_bound - 1.0).abs() < 1.0e-12);
        let generator = line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 5.0));
        assert!(
            carrier
                .measure_segment(generator.endpoints[0], generator.endpoints[1])
                .ok_or("missing generator")?
                .upper_bound
                < 1.0e-12
        );
        Ok(())
    }

    #[test]
    fn source_chord_bounds_distinguish_planar_facets_from_exact_vertex_interpolants()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::{EvidenceOptions, analyze_mesh_evidence};
        use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};
        let positions = (0..3)
            .map(|i| {
                let (sin, cos) = (TAU * f64::from(i) / 3.0).sin_cos();
                Point3::new(21.0 * cos, 21.0 * sin, 0.0)
            })
            .collect::<Vec<_>>();
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter([[0, 1, 2]]),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radial_center: 20.0,
            profile_radius: 1.0,
        };
        for &point in evidence.source.positions.iter() {
            assert!(
                carrier
                    .measure_segment(point, point)
                    .ok_or("vertex residual")?
                    .witnessed_max
                    < 1.0e-12
            );
        }
        let residual = carrier
            .measure_source_chords(&evidence, &[0], f64::INFINITY)
            .ok_or("chord residual")?;
        assert!(residual.witnessed_max > 8.0);
        assert!(residual.upper_bound >= residual.witnessed_max);
        let plane = SurfaceCarrier::from_planar_support(&evidence.planar_supports[0]);
        assert!(
            plane
                .measure_source_chords(&evidence, &[0], f64::INFINITY)
                .ok_or("plane residual")?
                .upper_bound
                < 1.0e-12
        );
        Ok(())
    }

    #[test]
    fn squared_cone_equation_alone_cannot_select_the_radial_sheet()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cone = SurfaceCarrier::LinearRevolution {
            origin,
            axis: Vector3::unit_z(),
            radius_at_origin: 0.0,
            slope: 1.0,
        };
        let wrong_sheet = circle(Point3::new(0.0, 0.0, -2.0), Vector3::unit_z(), 2.0);
        let residual = cone
            .measure_circle(wrong_sheet.center, wrong_sheet.normal, wrong_sheet.radius)
            .ok_or("missing sheet evidence")?;
        assert!(residual.minimum_profile_radius.is_some_and(|r| r < 0.0));
        assert!((residual.witnessed_max - 4.0).abs() < 1.0e-12);
        assert!((residual.upper_bound - 4.0).abs() < 1.0e-12);
        let crossing = line(Point3::new(-2.0, 0.0, -2.0), Point3::new(2.0, 0.0, 2.0));
        let residual = cone
            .measure_segment(crossing.endpoints[0], crossing.endpoints[1])
            .ok_or("missing sheet evidence")?;
        assert!(residual.minimum_profile_radius.is_some_and(|r| r < 0.0));
        assert!(residual.upper_bound >= 4.0);
        Ok(())
    }

    #[test]
    fn full_circle_harmonic_bound_covers_off_axis_and_tilted_cases()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(2.0, -3.0, 1.0);
        let axis = Vector3::new(0.1, 0.2, 1.0).normalize();
        let normal = Vector3::new(-0.2, 0.5, 0.8).normalize();
        let candidate = circle(Point3::new(1.5, -2.8, 4.0), normal, 1.3);
        let carrier = SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            radius_at_origin: 1.0,
            slope: 0.25,
        };
        let measured = carrier
            .measure_circle(candidate.center, candidate.normal, candidate.radius)
            .ok_or("missing circle residual")?;
        let (u, v) = normal_basis(normal);
        for i in 0..4096 {
            let (sin, cos) = (TAU * f64::from(i) / 4096.0).sin_cos();
            let delta = candidate.center - origin + (u * cos + v * sin) * candidate.radius;
            let z = delta.dot(axis);
            let expected = 0.25_f64.mul_add(z, 1.0);
            let radial = (delta - axis * z).magnitude();
            assert!((radial - expected).abs() <= measured.upper_bound + 1.0e-12);
            assert!(
                measured
                    .minimum_profile_radius
                    .is_some_and(|r| r <= expected + 1.0e-12)
            );
        }
        Ok(())
    }
}
