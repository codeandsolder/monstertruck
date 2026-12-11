//! Materialize exact conic/generator seams at the Boolean representation boundary.
use super::{
    BooleanTolerance, IntersectionCurve, NurbsCurve, Point3, PolylineCurve, ShapeOpsSurface,
    Vector4,
};
use monstertruck_core::tolerance::KERNEL_EPSILON;
use monstertruck_geometry::analytic_plane_cylinder_section::PlaneCylinderSection;

fn certified_section<S: ShapeOpsSurface>(plane: &S, cylinder: &S) -> Option<PlaneCylinderSection> {
    let plane_net = plane.try_into_homogeneous_bspline_surface();
    let plane = super::super::intersection_curve::certified_plane(plane, plane_net.as_ref())?;
    PlaneCylinderSection::from_plane_and_tensor(
        &plane,
        cylinder.try_into_homogeneous_bspline_surface()?,
    )
}

pub(super) fn section<S: ShapeOpsSurface>(
    intersection: &IntersectionCurve<PolylineCurve<Point3>, S, S>,
    endpoints: [Point3; 2],
    tolerance: BooleanTolerance,
) -> Option<NurbsCurve<Vector4>> {
    let section = certified_section(intersection.surface0(), intersection.surface1())
        .or_else(|| certified_section(intersection.surface1(), intersection.surface0()))?;
    section.curve_from_trace(
        intersection.leader().as_ref(),
        endpoints,
        tolerance.surface_support_residual(),
        tolerance.mesh_seed,
        tolerance.length.min(KERNEL_EPSILON),
    )
}
