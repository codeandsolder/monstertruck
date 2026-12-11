//! Construct the exact conic section of a structurally certified cylinder
//! and plane. The directed SSI samples select the generator or angular
//! interval; the emitted rational curve is independently checked in full.
use super::{step_polylines_match, validated_step_parameter_curve, validated_step_surface_support};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use monstertruck_geometry::{
    analytic_plane_cylinder_section::PlaneCylinderSection,
    prelude::TryIntoHomogeneousBsplineSurface,
};
use monstertruck_modeling::{BoundedCurve, Curve, Point3, Surface, SurfaceCurve, algo};

pub(super) fn exact_plane_cylinder_step_guide(
    curve: &Curve,
    points: &[Point3],
    tolerance: f64,
) -> Option<Curve> {
    let Curve::Intersection(intersection) = curve else {
        return None;
    };
    let ((Surface::Plane(plane), surface) | (surface, Surface::Plane(plane))) = (
        intersection.surface0().as_ref(),
        intersection.surface1().as_ref(),
    ) else {
        return None;
    };
    if !surface.homogeneous_net_covers_domain() {
        return None;
    }
    let section = PlaneCylinderSection::from_plane_and_tensor(
        plane,
        surface.try_into_homogeneous_bspline_surface()?,
    )?;
    let proof = DEFAULT_STEP_RECOVERY_TOLERANCES
        .numerical_geometry_mm
        .min(tolerance);
    // The exported and original adaptive polylines are checked separately
    // below at the unchanged exchange tolerance. The trace's own chord
    // approximation and its vertex registration have separate budgets.
    let exact = section.curve_from_trace(
        points,
        [*points.first()?, *points.last()?],
        proof,
        tolerance + proof,
        proof,
    )?;
    let leader = Curve::NurbsCurve(exact);
    let (_, samples) = algo::curve::parameter_division(&leader, leader.range_tuple(), tolerance);
    if !step_polylines_match(&samples, points, tolerance)
        || ![intersection.surface0(), intersection.surface1()]
            .iter()
            .all(|carrier| validated_step_surface_support(carrier, &samples, tolerance))
        || ![intersection.boundary0(), intersection.boundary1()]
            .into_iter()
            .flatten()
            .all(|boundary| validated_step_parameter_curve(boundary, &samples, tolerance))
    {
        return None;
    }
    let mut exported = SurfaceCurve::with_boundaries(
        intersection.surface0().clone(),
        intersection.surface1().clone(),
        Box::new(leader),
        intersection.boundary0().cloned(),
        intersection.boundary1().cloned(),
    );
    let (front, back) = intersection.endpoint_anchors();
    exported.set_endpoint_anchors(front, back);
    Some(Curve::Intersection(exported))
}
