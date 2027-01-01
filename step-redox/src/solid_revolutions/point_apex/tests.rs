use crate::boundary_proof::compare_analytic_boundaries;
use crate::solid_revolutions::RecoveredSolidRevolution;
use monstertruck_io::step::load::ParsedStepSource;

const FULL: &str = include_str!("../../../validation/fixtures/native_point_apex_cone_full.step");
const SPLIT: &str = include_str!("../../../validation/fixtures/native_point_apex_cone_split.step");

fn equivalent(first: &str, second: &str) -> anyhow::Result<bool> {
    let a = ParsedStepSource::parse(first.as_bytes())?.exchange;
    let b = ParsedStepSource::parse(second.as_bytes())?.exchange;
    let a = &a
        .data
        .first()
        .ok_or_else(|| anyhow::anyhow!("source DATA"))?
        .entities;
    let b = &b
        .data
        .first()
        .ok_or_else(|| anyhow::anyhow!("candidate DATA"))?
        .entities;
    Ok(compare_analytic_boundaries(10, a, 10, b).equivalent)
}

#[test]
fn point_apex_cone_full_and_split_rim_have_same_profile_and_boundary() -> anyhow::Result<()> {
    let full = crate::detect_solid_revolutions_bytes(FULL.as_bytes())?;
    let split = crate::detect_solid_revolutions_bytes(SPLIT.as_bytes())?;
    let ([full], [split]) = (full.as_slice(), split.as_slice()) else {
        anyhow::bail!("expected one recovered cone per authored representation");
    };
    assert_eq!(full.profile_curves, split.profile_curves);
    assert_eq!(full.face_ids, vec![12, 13]);
    let points = full
        .polygon_points()
        .ok_or_else(|| anyhow::anyhow!("triangular meridian"))?;
    assert_eq!(points.len(), 3);
    for expected in [[0., 0.], [10., 20.], [0., 20.]] {
        assert!(
            points
                .iter()
                .any(|point| crate::math2::distance(*point, expected) < 1e-10),
            "missing meridian station {expected:?}"
        );
    }
    assert!(full.max_residual_mm < 1e-8);
    assert!(equivalent(FULL, SPLIT)?);
    Ok(())
}

#[test]
fn point_apex_cone_refuses_unproven_point_and_ring_variants() -> anyhow::Result<()> {
    for (old, new) in [
        (
            "#34=CARTESIAN_POINT('',(0.,0.,0.));",
            "#34=CARTESIAN_POINT('',(0.1,0.,0.));",
        ),
        ("(#14,#15)", "(#14,#15,#15)"),
        ("#15=FACE_BOUND", "#15=FACE_OUTER_BOUND"),
        ("#22=VERTEX_LOOP('',#28);", "#22=EDGE_LOOP('',());"),
        (
            "#51=ORIENTED_EDGE('',*,*,#60,.T.);",
            "#51=ORIENTED_EDGE('',*,*,#60,.F.);",
        ),
        (
            "#13=ADVANCED_FACE('cap',(#17),#18,.T.);",
            "#13=ADVANCED_FACE('cap',(#17),#18,.F.);",
        ),
        ("#40=CIRCLE('',#26,10.);", "#40=CIRCLE('',#26,0.);"),
        ("#40=CIRCLE('',#26,10.);", "#40=CIRCLE('',#26,9.);"),
    ] {
        let changed = FULL.replace(old, new);
        assert_ne!(changed, FULL, "negative fixture must differ");
        let recovered = crate::detect_solid_revolutions_bytes(changed.as_bytes())?;
        assert!(recovered.is_empty(), "invalid point-cone witness: {new}");
        assert!(
            !equivalent(FULL, &changed)?,
            "invalid boundary accepted: {new}"
        );
    }
    for (old, new) in [
        (
            "#21=EDGE_LOOP('',(#52,#50));",
            "#21=EDGE_LOOP('',(#50,#50));",
        ),
        (
            "#60=EDGE_CURVE('',#27,#62,#40,.T.);",
            "#60=EDGE_CURVE('',#27,#27,#40,.T.);",
        ),
    ] {
        let changed = SPLIT.replace(old, new);
        assert_ne!(changed, SPLIT);
        assert_eq!(
            crate::detect_solid_revolutions_bytes(changed.as_bytes())?,
            Vec::<RecoveredSolidRevolution>::new()
        );
        assert!(!equivalent(FULL, &changed)?);
    }
    Ok(())
}

#[cfg(feature = "cad-kernel-monstertruck")]
#[test]
fn point_apex_cone_complete_ir_is_original_source_boundary_proven() -> anyhow::Result<()> {
    let kernel = crate::cad_kernel::monstertruck::MonstertruckKernel::project_standard();
    for input in [FULL, SPLIT] {
        let report =
            crate::complete_ir::recover_complete_ir_with_kernel_bytes(input.as_bytes(), &kernel)?;
        assert_eq!(report.body_count, 1);
        assert_eq!(
            report.constructively_recovered_solid_count, 1,
            "{:?}",
            report.kernel_recovery_failures
        );
        assert_eq!(report.unrecovered_solid_count, 0);
        assert_eq!(
            report.source_boundary_verified_solids,
            vec![report.body_scan.solids[0].source]
        );
    }
    Ok(())
}
