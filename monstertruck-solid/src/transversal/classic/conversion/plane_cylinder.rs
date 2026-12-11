//! Materialize exact conic/generator seams at the Boolean representation boundary.
use super::{
    BooleanTolerance, IntersectionCurve, NurbsCurve, Point3, PolylineCurve, ShapeOpsSurface,
    Vector4,
};
use monstertruck_core::tolerance::KERNEL_EPSILON;
use monstertruck_geometry::{
    analytic_carrier::AnalyticSupport, analytic_cylinder_intersection::certified_circular_cylinder,
    analytic_plane_cylinder_section::PlaneCylinderSection,
};

fn supports<S: ShapeOpsSurface>(plane: &S, cylinder: &S) -> Option<[AnalyticSupport; 2]> {
    let plane_net = plane.try_into_homogeneous_bspline_surface();
    let plane = super::super::intersection_curve::certified_plane(plane, plane_net.as_ref())?;
    let mut net = cylinder.try_into_homogeneous_bspline_surface()?;
    if net.degrees() == (1, 2) {
        net.swap_axes();
    }
    let (origin, axis, radius, _) = certified_circular_cylinder(&net)?;
    Some([
        AnalyticSupport::Plane {
            origin: plane.origin(),
            normal: plane.normal(),
        },
        AnalyticSupport::Cylinder {
            origin,
            axis,
            radius,
        },
    ])
}

pub(super) fn section<S: ShapeOpsSurface>(
    intersection: &IntersectionCurve<PolylineCurve<Point3>, S, S>,
    endpoints: [Point3; 2],
    tolerance: BooleanTolerance,
) -> Option<NurbsCurve<Vector4>> {
    let [a, b] = supports(intersection.surface0(), intersection.surface1())
        .or_else(|| supports(intersection.surface1(), intersection.surface0()))?;
    PlaneCylinderSection::from_supports(a, b)?.curve_from_trace(
        intersection.leader().as_ref(),
        endpoints,
        tolerance.surface_support_residual(),
        tolerance.mesh_seed,
        tolerance.length.min(KERNEL_EPSILON),
    )
}
