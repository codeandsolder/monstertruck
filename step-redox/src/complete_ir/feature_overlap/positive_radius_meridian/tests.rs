use super::*;
use crate::brep::TorusSupport;

fn meridian(start: f64, end: f64) -> RecoveredSolidRevolution {
    RecoveredSolidRevolution {
        solid_id: 1,
        face_ids: vec![2],
        profile_curves: vec![RecoveredProfileCurve::CircleArc {
            source_edge_ids: vec![],
            center_mm: [0.2, 0.],
            radius_mm: 0.5,
            start_angle_rad: start,
            end_angle_rad: end,
        }],
        axis_origin_mm: [0.; 3],
        axis_direction: [0., 0., 1.],
        radial_direction: [1., 0., 0.],
        max_residual_mm: 0.,
        source_tolerance_mm: EPS,
    }
}

fn face(forward: bool) -> ReducedFace {
    ReducedFace {
        id: 2,
        surface: SurfaceSupport::Torus(TorusSupport {
            center_mm: [0.; 3],
            axis: [0., 0., 1.],
            x_direction: [1., 0., 0.],
            major_radius_mm: 0.2,
            minor_radius_mm: 0.5,
            chart_outward: true,
            max_residual_mm: 0.,
        }),
        surface_forward: forward,
        loops: vec![],
    }
}

#[test]
fn positive_spindle_branch_requires_correct_oriented_normal() {
    let source = meridian(-PI / 2., 0.);
    assert_eq!(face_curve(&face(true), &source), Some(0));
    assert_eq!(face_curve(&face(false), &source), None);
    let crossing = meridian(0., PI);
    assert_eq!(face_curve(&face(true), &crossing), None);
}

#[test]
fn same_carrier_with_ambiguous_meridian_segments_refuses() {
    let mut source = meridian(-PI / 2., 0.);
    source
        .profile_curves
        .extend(meridian(0., PI / 2.).profile_curves);
    assert_eq!(face_curve(&face(true), &source), None);
}

#[test]
fn selected_spindle_meridian_rejects_long_negative_radius_seam() {
    let source = meridian(-PI / 2., 0.);
    let circle = CircleSupport {
        center_mm: [0.2, 0., 0.],
        normal: [0., -1., 0.],
        x_direction: [1., 0., 0.],
        radius_mm: 0.5,
    };
    let mut edge = OrientedEdgeUse {
        oriented_edge_id: 1,
        edge_id: 2,
        curve_id: 3,
        curve_same_sense: true,
        parameter_forward: true,
        start_vertex: 4,
        end_vertex: 5,
        start_mm: [0.2, 0., -0.5],
        end_mm: [0.7, 0., 0.],
        support: CurveSupport::Circle(circle),
    };
    assert!(seam_matches(&source, &edge, circle, &source.profile_curves[0]).is_some());
    edge.parameter_forward = false;
    assert!(seam_matches(&source, &edge, circle, &source.profile_curves[0]).is_none());
}

#[test]
fn strict_certified_meridian_lowers_without_refitting_or_relaxing_residual() -> anyhow::Result<()> {
    let mut source = meridian(-PI / 2., 0.);
    // Close the strictly positive, off-axis circular segment to the axis.
    let line = |a, b| RecoveredProfileCurve::Line {
        source_edge_ids: vec![],
        start_mm: a,
        end_mm: b,
    };
    source.profile_curves.extend([
        line([0.7, 0.0], [0.0, 0.0]),
        line([0.0, 0.0], [0.0, -0.5]),
        line([0.0, -0.5], [0.2, -0.5]),
    ]);
    source.max_residual_mm = EPS * 0.5;
    let ordinary_budget = monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
    assert!(crate::cad_recovery::recover_solid_revolution_fragment(&source).is_err());
    let direct = lower_certified_meridian(source.clone(), ordinary_budget)?;
    let mut ordinary = source.clone();
    ordinary.source_tolerance_mm = ordinary_budget;
    let original = crate::cad_recovery::recover_solid_revolution_fragment(&ordinary)?;
    assert_eq!(direct.model.nodes, original.model.nodes);
    assert_eq!(direct.model.provenance, original.model.provenance);
    assert_eq!(direct.root, original.root);
    assert_eq!(direct.model.roots, original.model.roots);
    source.max_residual_mm = 2.0 * EPS;
    assert!(lower_certified_meridian(source, ordinary_budget).is_err());
    Ok(())
}
