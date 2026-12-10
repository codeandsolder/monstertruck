use super::*;
use crate::brep::SplineExtrusionSupport;
use monstertruck_geometry::{
    analytic_curve_incidence::{CircularArcFrame, certify_circular_arc_coverage},
    prelude::{BoundedCurve, Point3, Vector3},
};

#[test]
fn degree_elevated_rational_circle_is_certified_on_the_entire_domain() {
    // Degree elevation in homogeneous coordinates of the unit quarter-circle.
    let w = 0.5_f64.sqrt();
    let denominator = w.mul_add(2.0, 1.0);
    let q = denominator / 3.0;
    let inner = 2.0 * w / denominator;
    let mut profile = BSplineSupport {
        degree: 3,
        control_points_mm: vec![
            [1.0, 0.0, 0.0],
            [1.0, inner, 0.0],
            [inner, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        weights: Some(vec![1.0, q, q, 1.0]),
    };
    let certify = |spline: &BSplineSupport| {
        let curve = spline.rational_curve()?;
        let frame = CircularArcFrame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vector3::unit_z(),
            1.0,
            curve.front(),
            TEST_BOUNDARY_TOL_MM,
        )?;
        certify_circular_arc_coverage(&curve, frame)
    };
    assert!(certify(&profile).is_some());
    let surface = SplineExtrusionSupport {
        profile: profile.clone(),
        extrusion_mm: [0.0, 0.0, 2.0],
        max_residual_mm: 0.0,
    };
    let mut context = BoundaryProofContext::new(TEST_BOUNDARY_TOL_MM, StepModelSpace::AUTHORED);
    let key = surface
        .certified_cylinder(context.tolerance_mm())
        .and_then(|certificate| cylinder_certificate_key(certificate, true, &mut context));
    assert!(matches!(
        key,
        Some(OrientedSupportKey::Cylinder {
            radial_outward: true,
            ..
        })
    ));
    profile.control_points_mm[1][2] = 0.001;
    assert!(certify(&profile).is_none());
    profile.control_points_mm[1][2] = 0.0;
    profile.control_points_mm[1][0] += 0.001;
    assert!(certify(&profile).is_none());
}
