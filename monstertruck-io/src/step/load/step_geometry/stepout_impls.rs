use super::{
    ConicalSurface, Curve3D, ElementarySurface, Matrix3, Matrix4, Point3, Processor, Sphere,
    SurfaceCurve3D, SurfaceCurveAssociatedGeometry, SurfaceCurveKind, SurfaceCurveRepresentation,
    Transformed, save,
};
use crate::step::load::{GeometricCurveSet, GeometricSetSelect};
use crate::step::save::{ConstStepLength, IndexSliceDisplay, LinearRevolutionFrame, StepLength};
use monstertruck_geometry::prelude::GeometryTransform;

impl save::StepFormat for SurfaceCurveAssociatedGeometry {
    fn fmt(&self, idx: usize, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ParameterCurve(curve) => curve.fmt(idx, f),
            Self::Surface(surface) => surface.fmt(idx, f),
        }
    }
}

impl save::StepLength for SurfaceCurveAssociatedGeometry {
    fn step_length(&self) -> usize {
        match self {
            Self::ParameterCurve(curve) => curve.step_length(),
            Self::Surface(surface) => surface.step_length(),
        }
    }
}

impl save::StepFormat for SurfaceCurve3D {
    fn fmt(&self, idx: usize, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let leader_idx = idx + 1;
        let (associated_indices, _) = self.associated_geometry().iter().fold(
            (
                Vec::<usize>::with_capacity(self.associated_geometry().len()),
                leader_idx + self.leader().step_length(),
            ),
            |(mut indices, cursor), entry| {
                indices.push(cursor);
                (indices, cursor + entry.step_length())
            },
        );
        let entity = match self.kind() {
            SurfaceCurveKind::Surface => "SURFACE_CURVE",
            SurfaceCurveKind::Seam => "SEAM_CURVE",
            SurfaceCurveKind::Intersection => "INTERSECTION_CURVE",
        };
        let master_representation = match self.master_representation() {
            SurfaceCurveRepresentation::Curve3D => ".CURVE_3D.",
            SurfaceCurveRepresentation::ParameterCurve0 => ".PCURVE_S1.",
            SurfaceCurveRepresentation::ParameterCurve1 => ".PCURVE_S2.",
        };
        f.write_fmt(format_args!(
            "#{idx} = {entity}('', #{leader_idx}, {associated_geometry}, {master_representation});\n",
            associated_geometry = IndexSliceDisplay(associated_indices.iter().copied()),
        ))?;
        self.leader().fmt(leader_idx, f)?;
        self.associated_geometry()
            .iter()
            .zip(associated_indices)
            .try_for_each(|(entry, entry_idx)| entry.fmt(entry_idx, f))
    }
}

impl save::StepLength for SurfaceCurve3D {
    fn step_length(&self) -> usize {
        1 + self.leader().step_length()
            + self
                .associated_geometry()
                .iter()
                .map(save::StepLength::step_length)
                .sum::<usize>()
    }
}

impl save::StepCurve for SurfaceCurve3D {
    fn same_sense(&self) -> bool { self.leader().same_sense() }
}

impl save::ConstStepLength for Processor<Sphere, Matrix4> {
    const LENGTH: usize = Processor::<monstertruck_geometry::prelude::Sphere, Matrix4>::LENGTH;
}
impl save::StepLength for Processor<Sphere, Matrix4> {
    fn step_length(&self) -> usize { <Self as save::ConstStepLength>::LENGTH }
}
impl save::StepFormat for Processor<Sphere, Matrix4> {
    fn fmt(&self, idx: usize, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        Processor::new(self.entity().0)
            .transformed(*self.transform())
            .fmt(idx, f)
    }
}

fn source_linear_frame(processor: &ConicalSurface) -> Option<LinearRevolutionFrame> {
    let revolution = processor.entity();
    LinearRevolutionFrame::new(
        *revolution.entity_curve(),
        revolution.origin(),
        revolution.axis(),
        *processor.transform(),
        processor.orientation(),
    )
}

impl save::StepFormat for ElementarySurface {
    fn fmt(&self, idx: usize, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Plane(x) => x.fmt(idx, f),
            Self::Sphere(x) => x.fmt(idx, f),
            Self::ToroidalSurface(x) => x.fmt(idx, f),
            Self::CylindricalSurface(processor) | Self::ConicalSurface(processor) => {
                let frame = source_linear_frame(processor).ok_or(std::fmt::Error)?;
                save::StepFormat::fmt(&frame, idx, f)
            }
        }
    }
    fn parameter_space_transform(&self) -> Option<Matrix3> {
        match self {
            Self::CylindricalSurface(processor) | Self::ConicalSurface(processor) => {
                source_linear_frame(processor).map(|frame| frame.uv)
            }
            _ => None,
        }
    }
}

impl save::StepLength for ElementarySurface {
    fn step_length(&self) -> usize {
        match self {
            Self::Plane(plane) => plane.step_length(),
            Self::Sphere(sphere) => sphere.step_length(),
            Self::ToroidalSurface(torus) => torus.step_length(),
            Self::CylindricalSurface(_) | Self::ConicalSurface(_) => LinearRevolutionFrame::LENGTH,
        }
    }
}

impl save::StepSurface for ElementarySurface {
    fn same_sense(&self) -> bool {
        match self {
            Self::Plane(plane) => save::StepSurface::same_sense(plane),
            Self::Sphere(sphere) => save::StepSurface::same_sense(sphere),
            Self::ToroidalSurface(torus) => save::StepSurface::same_sense(torus),
            Self::CylindricalSurface(processor) | Self::ConicalSurface(processor) => {
                source_linear_frame(processor).is_some_and(|frame| frame.uv.determinant() > 0.0)
            }
        }
    }
}

/// Step length of a single [`GeometricSetSelect`] element.
fn set_select_step_length(elem: &GeometricSetSelect) -> usize {
    match elem {
        GeometricSetSelect::Curve(c) => {
            Curve3D::try_from(c.as_ref()).map_or(0, |c3d| c3d.step_length())
        }
        // Point3 has ConstStepLength = 1.
        GeometricSetSelect::Point(_) => 1,
    }
}

impl save::StepLength for GeometricCurveSet {
    fn step_length(&self) -> usize {
        // 1 for the GEOMETRIC_CURVE_SET entity + sum of element lengths.
        1 + self
            .elements
            .iter()
            .map(set_select_step_length)
            .sum::<usize>()
    }
}

impl save::StepFormat for GeometricCurveSet {
    fn fmt(&self, idx: usize, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // Collect element start indices.
        let mut cursor = idx + 1;
        let element_indices: Vec<usize> = self
            .elements
            .iter()
            .filter_map(|e| {
                let len = set_select_step_length(e);
                if len == 0 {
                    return None;
                }
                let this = cursor;
                cursor += len;
                Some(this)
            })
            .collect();

        // Write the GEOMETRIC_CURVE_SET entity.
        f.write_fmt(format_args!(
            "#{idx} = GEOMETRIC_CURVE_SET('{}', {});\n",
            self.label,
            IndexSliceDisplay(element_indices.into_iter()),
        ))?;

        // Write each element.
        let mut cursor = idx + 1;
        for elem in &self.elements {
            match elem {
                GeometricSetSelect::Curve(c) => {
                    if let Ok(c3d) = Curve3D::try_from(c.as_ref()) {
                        save::StepFormat::fmt(&c3d, cursor, f)?;
                        cursor += c3d.step_length();
                    }
                }
                GeometricSetSelect::Point(p) => {
                    let pt = Point3::from(p.as_ref());
                    save::StepFormat::fmt(&pt, cursor, f)?;
                    cursor += 1;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod cone_serialization_tests {
    use super::*;
    use crate::step::save::StepDisplay;
    use monstertruck_geometry::prelude::{Line, RevolutionSurface, Vector3};

    fn cone(p: Point3, direction: Vector3, transform: Matrix4) -> ConicalSurface {
        let local = RevolutionSurface::by_revolution(
            Line(p, p + direction),
            Point3::new(0.0, 0.0, 0.0),
            Vector3::z(),
        );
        Processor::with_transform(local, transform)
    }

    fn serialized_direction_lengths(fragment: &str) -> Vec<f64> {
        use step_p21::ast::{EntityInstance, Parameter};
        let document = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('cone directions'),'2;1');\n\
FILE_NAME('cone','',(''),(''),'','','');\n\
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{fragment}\
ENDSEC;\nEND-ISO-10303-21;\n"
        );
        let parsed = step_p21::parser::parse(&document).expect("serialized cone is valid STEP");
        parsed.data[0]
            .entities
            .iter()
            .filter_map(|entity| {
                let EntityInstance::Simple { record, .. } = entity else {
                    return None;
                };
                if record.name != "DIRECTION" {
                    return None;
                }
                let Parameter::List(params) = &record.parameter else {
                    panic!("DIRECTION has no STEP parameter list")
                };
                let Some(Parameter::List(components)) = params.get(1) else {
                    panic!("DIRECTION is missing its coordinate ratios")
                };
                assert_eq!(components.len(), 3);
                let norm2 = components
                    .iter()
                    .map(|component| match component {
                        Parameter::Real(x) => x * x,
                        Parameter::Integer(x) => monstertruck_core::scalar::exact_i64_to_f64(*x)
                            .expect("fixture ratio exactly representable")
                            .powi(2),
                        _ => panic!("DIRECTION has a non-numeric ratio"),
                    })
                    .sum::<f64>();
                Some(norm2.sqrt())
            })
            .collect()
    }

    #[test]
    fn cone_radius_and_slope_follow_source_coordinate_scale() {
        let original = cone(
            Point3::new(0.3302, 0.0, 0.0),
            Vector3::new(0.6, 0.0, 1.0),
            Matrix4::new_scaling(1.0),
        );
        let converted = cone(
            Point3::new(0.3302, 0.0, 0.0),
            Vector3::new(0.6, 0.0, 1.0),
            Matrix4::new_scaling(0.1),
        );
        let orig = source_linear_frame(&original).expect("circular source cone");
        let scaled = source_linear_frame(&converted).expect("scaled circular source cone");
        assert!((orig.radius - 0.3302).abs() < 1.0e-14);
        assert!((scaled.radius - 0.03302).abs() < 1.0e-14);
        assert!((scaled.semi_angle - orig.semi_angle).abs() < 1.0e-14);
        let encoded = StepDisplay::new(ElementarySurface::ConicalSurface(converted), 1).to_string();
        assert!(encoded.contains("CONICAL_SURFACE"));
        assert!(encoded.contains("0.03302,"));
        assert!(!encoded.contains("0.3302,"));
        let lengths = serialized_direction_lengths(&encoded);
        assert_eq!(lengths.len(), 2);
        assert!(lengths.iter().all(|&length| (length - 1.0).abs() < 1.0e-12));
    }

    #[test]
    fn circular_cone_allows_distinct_axial_scale_and_general_radial_generator() {
        let transformed = cone(
            Point3::new(0.0, 0.3302, 0.4),
            Vector3::new(0.0, 0.6, 1.0),
            Matrix4::new_nonuniform_scaling(&Vector3::new(0.1, 0.1, 0.2)),
        );
        let frame = source_linear_frame(&transformed).expect("circular cone with axial stretch");
        assert!((frame.radius - 0.03302).abs() < 1.0e-14);
        assert!((frame.semi_angle - 0.3_f64.atan()).abs() < 1.0e-14);
        assert!((frame.location.z - 0.08).abs() < 1.0e-14);
    }

    #[test]
    fn cone_export_accepts_equivalent_nonunit_homogeneous_weight() {
        let point = Point3::new(0.3302, 0.0, 0.4);
        let generator = Vector3::new(0.6, 0.0, 1.0);
        let mut transform = Matrix4::new_scaling(0.1);
        transform[(0, 3)] = 1.3;
        transform[(1, 3)] = -0.4;
        transform[(2, 3)] = 2.0;
        let affine = cone(point, generator, transform);
        let expected = source_linear_frame(&affine).expect("affine cone");
        for homogeneous_scale in [2.0, -3.0] {
            let equivalent = cone(point, generator, transform * homogeneous_scale);
            let scaled = source_linear_frame(&equivalent).expect("same affine cone");
            assert!((scaled.radius - expected.radius).abs() < 1.0e-14);
            assert!((scaled.semi_angle - expected.semi_angle).abs() < 1.0e-14);
            assert!((scaled.location - expected.location).norm() < 1.0e-14);
            assert!((scaled.axis.normalize() - expected.axis.normalize()).norm() < 1.0e-14);
            assert!(
                (scaled.reference.normalize() - expected.reference.normalize()).norm() < 1.0e-14
            );
        }
    }

    #[test]
    fn exact_cone_export_rejects_projective_and_nonfinite_matrices() {
        let point = Point3::new(0.3302, 0.0, 0.4);
        let generator = Vector3::new(0.6, 0.0, 1.0);
        let mut projective = Matrix4::new_scaling(1.0);
        projective[(3, 0)] = 1.0e-14;
        assert!(source_linear_frame(&cone(point, generator, projective)).is_none());

        let mut nonfinite_translation = Matrix4::new_scaling(1.0);
        nonfinite_translation[(0, 3)] = f64::INFINITY;
        assert!(source_linear_frame(&cone(point, generator, nonfinite_translation)).is_none());

        let mut zero_weight = Matrix4::new_scaling(1.0);
        zero_weight[(3, 3)] = 0.0;
        assert!(source_linear_frame(&cone(point, generator, zero_weight)).is_none());
    }

    #[test]
    fn source_export_rejects_elliptic_radial_scaling_and_oblique_generator() {
        let uneven = cone(
            Point3::new(0.3302, 0.0, 0.0),
            Vector3::new(0.6, 0.0, 1.0),
            Matrix4::new_nonuniform_scaling(&Vector3::new(0.1, 0.2, 0.1)),
        );
        assert!(source_linear_frame(&uneven).is_none());

        let skew = cone(
            Point3::new(0.3302, 0.0, 0.0),
            Vector3::new(0.6, 0.1, 1.0),
            Matrix4::new_scaling(0.1),
        );
        assert!(source_linear_frame(&skew).is_none());
    }
}
