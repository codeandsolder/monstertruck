use super::*;
use crate::{cad_recovery::CadFragmentSource, planar_features::BoundaryFeatureInstanceEvidence};

pub(super) fn prism(
    polarity: FeaturePolarity,
    low: [f64; 3],
    size: [f64; 3],
    pass: usize,
) -> anyhow::Result<RecoveredBoundaryFeatureFamily> {
    let mut model = CadModel::new();
    let profile = Profile2d::polygon(vec![
        [0., 0.],
        [size[0], 0.],
        [size[0], size[1]],
        [0., size[1]],
    ])?;
    let body = model.add_node(CadNode::Extrude {
        profile,
        vector_mm: [0., 0., size[2]],
    });
    let root = model.add_node(CadNode::Transform {
        transform: RigidTransform::translation_mm(low),
        child: body,
    });
    model.add_root(root)?;
    let member = BoundaryFeatureInstanceEvidence {
        face_ids: vec![],
        center_mm: low,
        normalized_quarter: 0,
        interface_bound_ids: vec![],
    };
    Ok(RecoveredBoundaryFeatureFamily {
        pass_index: pass,
        polarity,
        tool: CadFragment {
            source: CadFragmentSource::SolidExtrusion {
                solid_id: 1,
                cap_face_ids: [2, 3],
                side_face_ids: vec![],
            },
            model,
            root,
        },
        source_member: member.clone(),
        members: vec![member],
        original_source_ids: true,
        overlap_qualified: false,
        interface_plane: None,
        overlap_order_proven: false,
    })
}

#[test]
fn touching_and_separate_tools_do_not_trigger_cancellation() -> anyhow::Result<()> {
    let a = prism(FeaturePolarity::Additive, [0.; 3], [2.; 3], 0)?;
    let tangent = prism(FeaturePolarity::Subtractive, [0., 0., 2.], [1.; 3], 0)?;
    let distant = prism(FeaturePolarity::Subtractive, [3., 0., 0.], [1.; 3], 0)?;
    assert!(matches!(interaction(&[&a, &tangent]), Interaction::None));
    assert!(matches!(interaction(&[&a, &distant]), Interaction::None));
    Ok(())
}

#[test]
fn another_same_polarity_instance_refuses_isolated_pair_cancellation() -> anyhow::Result<()> {
    let a = prism(FeaturePolarity::Additive, [0.; 3], [2.; 3], 0)?;
    let s = prism(FeaturePolarity::Subtractive, [1., 1., 1.], [2.; 3], 0)?;
    assert!(matches!(interaction(&[&a, &s]), Interaction::Isolated(_)));
    let extra = prism(FeaturePolarity::Additive, [0.25, 0.25, 0.25], [0.5; 3], 0)?;
    assert!(matches!(
        interaction(&[&a, &s, &extra]),
        Interaction::Unresolved
    ));
    let separate = prism(FeaturePolarity::Additive, [10.; 3], [1.; 3], 0)?;
    assert!(matches!(
        interaction(&[&a, &s, &separate]),
        Interaction::Isolated(_)
    ));
    Ok(())
}

#[test]
fn opposite_tools_in_different_passes_keep_original_order() -> anyhow::Result<()> {
    let a = prism(FeaturePolarity::Additive, [0.; 3], [2.; 3], 0)?;
    let s = prism(FeaturePolarity::Subtractive, [1., 1., 1.], [2.; 3], 1)?;
    let host = prism(FeaturePolarity::Additive, [2., 0., 0.], [2.; 3], 0)?.tool;
    let fragment = super::super::compose_boundary_feature_fragment(
        99,
        &host,
        &[a, s],
        super::super::FeatureOverlapReplay::NativeStructural,
    )?;
    assert_eq!(
        fragment
            .model
            .nodes
            .iter()
            .filter(|n| matches!(n, CadNode::Boolean { .. }))
            .count(),
        2
    );
    Ok(())
}

#[cfg(feature = "cad-kernel-monstertruck")]
#[test]
fn empty_or_disconnected_net_remainders_are_not_qualified() -> anyhow::Result<()> {
    let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
    let a = prism(FeaturePolarity::Additive, [0.; 3], [4.; 3], 0)?;
    let inside = prism(FeaturePolarity::Subtractive, [1.; 3], [1.; 3], 0)?;
    assert!(!net_remainders_valid(&kernel, &a.tool, &inside.tool).unwrap_or(false));
    let splitter = prism(
        FeaturePolarity::Subtractive,
        [1., -1., -1.],
        [1., 6., 6.],
        0,
    )?;
    assert!(!net_remainders_valid(&kernel, &a.tool, &splitter.tool).unwrap_or(false));
    Ok(())
}
