use super::*;
use crate::{
    cad_ir::{LoftSection, Profile2d, RigidTransform},
    planar_features::FeaturePolarity,
    profile_curves::RecoveredProfileCurve,
};

fn plane() -> InterfacePlane {
    InterfacePlane {
        axis: 2,
        station: 0.0,
        outward: -1.0,
    }
}

fn line(a: [f64; 2], b: [f64; 2]) -> RecoveredProfileCurve {
    RecoveredProfileCurve::Line {
        source_edge_ids: vec![],
        start_mm: a,
        end_mm: b,
    }
}

fn meridian(center_z: f64, end_angle: f64) -> RecoveredSolidRevolution {
    RecoveredSolidRevolution {
        solid_id: 1,
        face_ids: vec![2, 3, 4],
        profile_curves: vec![
            line([0.0, -0.3], [0.2, -0.3]),
            line([0.2, -0.3], [0.2, -0.1]),
            RecoveredProfileCurve::CircleArc {
                source_edge_ids: vec![],
                center_mm: [0.3, center_z],
                radius_mm: 0.1,
                start_angle_rad: std::f64::consts::PI,
                end_angle_rad: end_angle,
            },
            line([0.3, 0.0], [0.0, 0.0]),
            line([0.0, 0.0], [0.0, -0.3]),
        ],
        axis_origin_mm: [0.; 3],
        axis_direction: [0., 0., 1.],
        radial_direction: [1., 0., 0.],
        max_residual_mm: 2.22e-16,
        source_tolerance_mm: EPS,
    }
}

#[test]
fn shared_plane_witness_allows_only_cap_tangent_roundoff() {
    let source = meridian(-0.099_999_999_999_999_83, FRAC_PI_2);
    assert!(plane().meridian_outside(&source));
    let mut displaced = meridian(-0.099_999_99, FRAC_PI_2);
    displaced.max_residual_mm = EPS / 2.0;
    assert!(!plane().meridian_outside(&displaced));
    assert!(!plane().meridian_outside(&meridian(-0.099_999_999_999_999_83, FRAC_PI_2 + 0.001)));
    let mut line_penetration = source.clone();
    line_penetration.profile_curves[0] = line([0.0, -0.3], [0.2, 1.0e-12]);
    assert!(!plane().meridian_outside(&line_penetration));
    let mut displaced_plane = plane();
    displaced_plane.station = -1.0e-12;
    assert!(!displaced_plane.meridian_outside(&source));
}

fn loft(model: &mut CadModel, stations: [f64; 2]) -> anyhow::Result<NodeId> {
    let profile = Profile2d::polygon(vec![[0., 0.], [3., 0.], [3., 3.], [0., 3.]])?;
    Ok(model.add_node(CadNode::Loft {
        sections: stations
            .into_iter()
            .map(|z| LoftSection {
                profile: profile.clone(),
                transform: RigidTransform::translation_mm([0., 0., z]),
            })
            .collect(),
    }))
}

#[test]
fn host_inward_requires_every_ruled_loft_section() -> anyhow::Result<()> {
    let mut model = CadModel::new();
    let a = loft(&mut model, [0., 0.25])?;
    let b = loft(&mut model, [0.25, 0.3])?;
    let good = model.add_node(CadNode::Boolean {
        op: BooleanOp::Union,
        children: vec![a, b],
    });
    assert!(plane().host_inward(&model, good));
    let bad = loft(&mut model, [-1e-12, 0.0])?;
    let union = model.add_node(CadNode::Boolean {
        op: BooleanOp::Union,
        children: vec![good, bad],
    });
    assert!(!plane().host_inward(&model, union));
    let transformed = model.add_node(CadNode::Transform {
        transform: RigidTransform::identity(),
        child: good,
    });
    assert!(!plane().host_inward(&model, transformed));
    Ok(())
}

#[test]
fn certified_local_pair_precedes_cut_without_other_reordering() -> anyhow::Result<()> {
    let mut a =
        super::super::tests::prism(FeaturePolarity::Additive, [0., 0., -2.], [3., 3., 2.], 0)?;
    a.interface_plane = Some(plane());
    a.overlap_order_proven = true;
    let s =
        super::super::tests::prism(FeaturePolarity::Subtractive, [1., 1., -1.], [1., 1., 2.], 0)?;
    let other = super::super::tests::prism(FeaturePolarity::Additive, [10., 10., 0.], [1.; 3], 0)?;
    let pass = [a.clone(), other, s];
    let mut host = CadModel::new();
    let root = loft(&mut host, [0., 2.])?;
    let (tools, order) = crate::complete_ir::paired_overlap_tools(
        &mut host,
        root,
        99,
        &pass,
        crate::complete_ir::FeatureOverlapReplay::NativeStructural,
    )?;
    assert!(tools.is_empty());
    assert_eq!(order, vec![0, 2, 1]);
    let inside = loft(&mut host, [-1., 2.])?;
    let mut order = vec![2, 1, 0];
    assert!(!reorder_if_proven(
        &a,
        &host,
        inside,
        Pair {
            additive: 0,
            subtractive: 2
        },
        &mut order
    ));
    assert_eq!(order, vec![2, 1, 0]);
    // The earlier uncertified host must not materialize net tools in the
    // preferred search. It remains available when the real fallback begins.
    let mut deferred_pass = pass.clone();
    deferred_pass[0].overlap_qualified = true;
    deferred_pass[2].overlap_qualified = true;
    let Err(error) = crate::complete_ir::paired_overlap_tools(
        &mut host,
        inside,
        99,
        &deferred_pass,
        crate::complete_ir::FeatureOverlapReplay::NativeStructuralPreferDirect,
    ) else {
        anyhow::bail!("earlier host must defer rather than evaluate net fallback");
    };
    assert!(error.is::<crate::complete_ir::DeferredFeatureOverlap>());
    let (tools, order) = crate::complete_ir::paired_overlap_tools(
        &mut host,
        root,
        99,
        &deferred_pass,
        crate::complete_ir::FeatureOverlapReplay::NativeStructuralPreferDirect,
    )?;
    assert!(tools.is_empty());
    assert_eq!(order, vec![0, 2, 1]);
    let (tools, original_order) = crate::complete_ir::paired_overlap_tools(
        &mut host,
        inside,
        99,
        &deferred_pass,
        crate::complete_ir::FeatureOverlapReplay::NativeStructural,
    )?;
    assert_eq!(tools.len(), 2);
    assert_eq!(original_order, vec![2, 1, 0]);
    let mut order = original_order;
    a.overlap_order_proven = false;
    assert!(!reorder_if_proven(
        &a,
        &host,
        root,
        Pair {
            additive: 0,
            subtractive: 2
        },
        &mut order
    ));
    Ok(())
}
