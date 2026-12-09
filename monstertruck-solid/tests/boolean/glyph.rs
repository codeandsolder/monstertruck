use super::{common::*, profile_fixtures::*};
use anyhow::Result;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::*;

fn thin_boss(wires: Vec<Wire>, x: f64, y: f64) -> Result<Solid> {
    let boss = profile::solid_from_planar_profile::<Curve, Surface>(
        wires,
        Vector3::new(0.0, 0.0, 0.010_010_000_000_000_008),
    )?;
    Ok(builder::transformed(
        &boss,
        Matrix4::from_translation(Vector3::new(x, y, 0.69999)),
    ))
}

fn checked_union(lhs: &Solid, rhs: &Solid, message: &str) -> Result<Solid> {
    let result = monstertruck_solid::or(
        lhs,
        rhs,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(result.is_geometric_consistent(), "{message}");
    Ok(result)
}

fn assert_both_materials(label: &str, lhs: &Solid, rhs: &Solid, result: &Solid) -> Result<()> {
    let stats = assert_union_matches_operand_occupancy(label, lhs, rhs, result)?;
    anyhow::ensure!(
        stats.lhs_only > 0 && stats.rhs_only > 0,
        "{label}: oracle must see unique material from both operands: {stats:?}"
    );
    Ok(())
}

#[test]
fn union_with_exact_step_redox_glyph_keeps_host() -> Result<()> {
    let host_wire = GLYPH_HOST_WIRE.build();
    let host = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![host_wire],
        Vector3::new(0.0, 0.0, 0.7),
    )?;
    let host = builder::transformed(
        &host,
        Matrix4::from_translation(Vector3::new(-6.0, -6.0, 0.0)),
    );
    let wire = GLYPH_WIRE.build();
    let feature = thin_boss(vec![wire], 2.811_769_740_903_599_3, 4.551_081_467_681_284_7)?;
    let result = checked_union(&host, &feature, "exact glyph union must stay consistent")?;
    assert_both_materials("exact glyph union", &host, &feature, &result)?;

    check_sequential_boss_interfaces(&result)?;

    let curved_boss_wire = GLYPH_CURVED_BOSS_WIRE.build();
    let curved_boss = thin_boss(
        vec![curved_boss_wire],
        4.016_440_167_390_873_8,
        4.742_352_985_454_922_5,
    )?;
    let before_curved_boss = result;
    let result = checked_union(
        &before_curved_boss,
        &curved_boss,
        "curved second boss union must stay consistent",
    )?;
    assert_both_materials(
        "curved second boss union",
        &before_curved_boss,
        &curved_boss,
        &result,
    )?;

    let boss_wire = GLYPH_BOSS_WIRE.build();
    let boss = thin_boss(
        vec![boss_wire],
        3.900_871_074_992_246,
        4.644_511_765_530_097,
    )?;
    let before_boss = result;
    let result = checked_union(
        &before_boss,
        &boss,
        "second disjoint boss union must stay consistent",
    )?;
    assert_both_materials("second disjoint boss union", &before_boss, &boss, &result)?;
    Ok(())
}

fn check_sequential_boss_interfaces(result: &Solid) -> Result<()> {
    // Exact sequential-feature regression from step-redox body #7493.
    // The final holed boss produces a valid intersection branch plus an
    // isolated one-point mesh contact. The point contact must not turn the
    // entire surface/surface intersection into a Boolean failure.
    let middle_boss_wire_0 = GLYPH_MIDDLE_BOSS_WIRE_0.build();
    let middle_boss = thin_boss(
        vec![middle_boss_wire_0],
        4.185_868_719_855_022,
        4.326_969_697_886_959,
    )?;
    let holed_boss_wire_0 = GLYPH_HOLED_BOSS_WIRE_0.build();
    let holed_boss_wire_1 = GLYPH_HOLED_BOSS_WIRE_1.build();
    let holed_boss = thin_boss(
        vec![holed_boss_wire_0, holed_boss_wire_1],
        4.034_635_930_926_474,
        4.360_761_830_167_558,
    )?;
    // A disjoint thin boss can cross several already-partitioned coplanar host
    // faces. The pairwise SSI segments must share their common endpoint even
    // when independently solved adjacent face pairs differ by a few tolerances.
    let with_holed_boss_only = monstertruck_solid::or(
        result,
        &holed_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    let rectilinear_wire = GLYPH_RECTILINEAR_WIRE.build();
    let rectilinear_boss = thin_boss(
        vec![rectilinear_wire],
        3.900_871_074_992_246,
        4.321_874_884_097_263,
    )?;
    checked_union(
        &with_holed_boss_only,
        &rectilinear_boss,
        "exact glyph + holed boss + rectilinear boss must stay consistent",
    )?;

    let with_middle_boss = monstertruck_solid::or(
        result,
        &middle_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    checked_union(
        &with_middle_boss,
        &rectilinear_boss,
        "exact glyph + middle boss + rectilinear boss must stay consistent",
    )?;
    let with_holed_boss = checked_union(
        &with_middle_boss,
        &holed_boss,
        "exact glyph + middle boss + holed boss must stay consistent",
    )?;
    checked_union(
        &with_holed_boss,
        &rectilinear_boss,
        "exact glyph + middle boss + holed boss + rectilinear boss must stay consistent",
    )?;

    Ok(())
}
