//! A coaxial cone and cylinder determine a unique circular intersection
//! on the positive-radius branch of the cone. A shared spline is a rim
//! only when its bounded locus and directed sweep prove that intersection.
use super::{
    DIR_TOL, GEOM_TOL_MM, LinearMeridianSupport, NUMERICAL_GEOMETRY_MM, ProfileSegmentContext,
    SurfaceSupport, certify_meridian_circle, parallel, point_to_unit_line_distance,
};
use crate::brep::OrientedEdgeUse;
use crate::math3::{add, dot, mul, norm, sub};

/// Bound the distance of *every* point of the proposed circle to a
/// corresponding point on the source section. First translate the center
/// to the true axis at the rim station, then tilt the circle normal and
/// change its radius. For the minimal tilt, ||rotation - I|| is exactly
/// the shorter chord between the two unit normals (either winding).
fn section_displacement(
    center: [f64; 3],
    axis: [f64; 3],
    radius: f64,
    source_origin: [f64; 3],
    source_axis: [f64; 3],
    source_radius: f64,
) -> Option<f64> {
    if !source_radius.is_finite() || source_radius <= 0.0 {
        return None;
    }
    let distance = point_to_unit_line_distance(center, source_origin, source_axis);
    let aligned = mul(source_axis, dot(axis, source_axis).signum());
    let bound = radius.mul_add(norm(sub(axis, aligned)), distance) + (radius - source_radius).abs();
    bound.is_finite().then_some(bound)
}

impl ProfileSegmentContext<'_, '_> {
    pub(super) fn cone_cylinder_spline_rim(
        &self,
        face_index: usize,
        edge: &OrientedEdgeUse,
    ) -> Option<([f64; 2], f64)> {
        let own = &self.topology.faces.get(face_index)?.surface;
        let other = &self.neighbor(face_index, edge.edge_id)?.1.surface;
        let ((SurfaceSupport::Cone(cone), SurfaceSupport::Cylinder(cylinder))
        | (SurfaceSupport::Cylinder(cylinder), SurfaceSupport::Cone(cone))) = (own, other)
        else {
            return None;
        };
        let axis = self.axis_direction;
        let origin = self.axis_origin_mm;
        let offset = point_to_unit_line_distance(cone.reference_origin_mm, origin, axis).max(
            point_to_unit_line_distance(cylinder.axis_origin_mm, origin, axis),
        );
        let radius = cylinder.radius_mm;
        if !parallel(cone.axis, axis)
            || !parallel(cylinder.axis, axis)
            || !offset.is_finite()
            || offset > GEOM_TOL_MM
            || !radius.is_finite()
            || radius <= NUMERICAL_GEOMETRY_MM
            || !cone.reference_radius_mm.is_finite()
            || cone.reference_radius_mm < 0.0
            || !(0.0..std::f64::consts::FRAC_PI_2).contains(&cone.semi_angle_rad)
        {
            return None;
        }
        let support = LinearMeridianSupport::from_cone(*cone, origin, axis)?;
        if support.slope.abs() <= DIR_TOL {
            return None;
        }
        // Solve for signed R(t)=radius, not |R(t)|=radius (the opposite
        // nappe would introduce a second, spurious boundary).
        let station =
            support.reference_t + (radius - support.reference_signed_radius) / support.slope;
        // Parallel directions alone do not certify coincident sections: a
        // small tilt can accumulate a large error far from its reference.
        let center = add(origin, mul(axis, station));
        let cone_axis = super::normalize(cone.axis)?;
        let cylinder_axis = super::normalize(cylinder.axis)?;
        let cone_station = dot(sub(center, cone.reference_origin_mm), cone_axis);
        let cone_radius = cone
            .semi_angle_rad
            .tan()
            .mul_add(cone_station, cone.reference_radius_mm);
        let residual = section_displacement(
            center,
            axis,
            radius,
            cone.reference_origin_mm,
            cone_axis,
            cone_radius,
        )?
        .max(section_displacement(
            center,
            axis,
            radius,
            cylinder.axis_origin_mm,
            cylinder_axis,
            radius,
        )?);
        let tol = self.source_tolerance_mm - residual;
        if !station.is_finite() || !tol.is_finite() || tol <= 0.0 {
            return None;
        }
        certify_meridian_circle(edge, origin, axis, station, radius, tol)?;
        Some(([radius, station], residual))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::{BSplineSupport, ConeSupport, CurveSupport, CylinderSupport};
    use crate::solid_revolutions::{FaceInfo, TopologyContext, face_edge_uses};

    #[test]
    fn intersecting_supports_require_the_whole_shared_spline() -> anyhow::Result<()> {
        let axis = [0.0, 0.0, 1.0];
        let x = [1.0, 0.0, 0.0];
        let cone = SurfaceSupport::Cone(ConeSupport {
            reference_origin_mm: [0.0, 0.0, 2.0],
            axis: [0.0, 0.0, -1.0],
            x_direction: x,
            reference_radius_mm: 2.0,
            semi_angle_rad: std::f64::consts::FRAC_PI_4,
        });
        let check = |offset: f64, bulge: f64, tilt: f64| {
            let cylinder = SurfaceSupport::Cylinder(CylinderSupport {
                axis_origin_mm: [offset, 0.0, -1000.0],
                axis: [tilt.sin(), 0.0, tilt.cos()],
                x_direction: x,
                radius_mm: 1.0,
                chart_outward: true,
            });
            // A rational quarter circle at z=3. Moving only the middle
            // pole does not change either apparently correct endpoint.
            let edge = OrientedEdgeUse {
                oriented_edge_id: 1,
                edge_id: 2,
                curve_id: 3,
                curve_same_sense: true,
                parameter_forward: true,
                start_vertex: 4,
                end_vertex: 5,
                start_mm: [1.0, 0.0, 3.0],
                end_mm: [0.0, 1.0, 3.0],
                support: CurveSupport::BSpline(BSplineSupport {
                    degree: 2,
                    control_points_mm: vec![
                        [1.0, 0.0, 3.0],
                        [1.0, 1.0, 3.0 + bulge],
                        [0.0, 1.0, 3.0],
                    ],
                    knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                    weights: Some(vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0]),
                }),
            };
            let faces = [cone.clone(), cylinder].map(|surface| FaceInfo {
                surface,
                loops: vec![crate::brep::FaceLoop {
                    bound_id: 6,
                    loop_id: 7,
                    outer: true,
                    orientation: true,
                    edges: vec![edge.clone()],
                }],
            });
            let edge_faces = face_edge_uses(&faces)?;
            let topology = TopologyContext {
                faces: &faces,
                edge_faces: &edge_faces,
            };
            let context =
                ProfileSegmentContext::without_angular_trims(&topology, [0.0; 3], axis, 1e-4);
            Some((
                context.cone_cylinder_spline_rim(0, &edge)?,
                context.cone_cylinder_spline_rim(1, &edge)?,
            ))
        };
        let (cone_rim, cylinder_rim) =
            check(0.0, 0.0, 0.0).ok_or_else(|| anyhow::anyhow!("reciprocal circular rim"))?;
        assert!((cone_rim.0[0] - cylinder_rim.0[0]).abs() < 1e-12);
        assert!((cone_rim.0[1] - cylinder_rim.0[1]).abs() < 1e-12);
        assert!(cone_rim.1.abs() < 1e-12 && cylinder_rim.1.abs() < 1e-12);
        assert!((cone_rim.0[1] - 3.0).abs() < 1e-12);
        assert!(check(0.1, 0.0, 0.0).is_none());
        assert!(check(0.0, 0.1, 0.0).is_none());
        // The directions pass the ordinary angular prefilter, but a 20
        // microradian tilt costs about 0.02006 mm at this physical rim.
        let tilt = 2.0e-5_f64;
        assert!(super::parallel(axis, [tilt.sin(), 0.0, tilt.cos()]));
        assert!(check(0.0, 0.0, tilt).is_none());
        assert!(check(0.0, 0.0, 2.0e-8).is_some());
        Ok(())
    }
}
