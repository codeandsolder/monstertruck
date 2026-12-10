use super::common::*;
use anyhow::Result;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::*;

const fn frame_matrix(origin: Point3, x: Vector3, y: Vector3, z: Vector3) -> Matrix4 {
    Matrix4::from_cols(
        Vector4::new(x.x, x.y, x.z, 0.0),
        Vector4::new(y.x, y.y, y.z, 0.0),
        Vector4::new(z.x, z.y, z.z, 0.0),
        Vector4::new(origin.x, origin.y, origin.z, 1.0),
    )
}

fn point_on_arc(center: [f64; 2], radius: f64, angle: f64) -> Point3 {
    Point3::new(
        radius.mul_add(angle.cos(), center[0]),
        radius.mul_add(angle.sin(), center[1]),
        0.0,
    )
}

fn arc_mid(center: [f64; 2], radius: f64, start: f64, end: f64) -> Point3 {
    point_on_arc(center, radius, f64::midpoint(start, end))
}

fn case_122_small() -> Result<Solid> {
    let small_uv = [
        [0.0, 0.0],
        [0.600_000_000_000_000_1, 0.0],
        [0.600_000_000_000_000_1, 0.396_672_711_295_552_8],
        [0.399_999_999_999_999, 0.596_672_711_295_553_9],
        [0.200_000_000_000_000_18, 0.596_672_711_295_553_9],
        [0.0, 0.396_672_711_295_554_6],
    ];
    let small_vertices = small_uv.map(|[x, y]| builder::vertex(Point3::new(x, y, 0.0)));
    let small_wire: Wire = (0..small_vertices.len())
        .map(|i| {
            builder::line(
                &small_vertices[i],
                &small_vertices[(i + 1) % small_vertices.len()],
            )
        })
        .collect();
    let small = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![small_wire],
        Vector3::unit_z() * 0.4,
    )?;
    let small = builder::transformed(
        &small,
        frame_matrix(
            Point3::new(
                3.509_999_999_999_999_3,
                3.987_245_864_257_702_4,
                -0.126_081_424_446_735_45,
            ),
            Vector3::new(
                1.0,
                -3.785_471_652_766_322_7e-31,
                1.084_202_172_485_504_4e-16,
            ),
            Vector3::new(0.0, 1.0, 3.491_481_338_843_133_4e-15),
            Vector3::new(
                1.084_202_172_485_504_4e-16,
                -3.491_481_338_843_133_4e-15,
                1.0,
            ),
        ),
    );
    Ok(small)
}

fn case_122_main() -> Result<Solid> {
    let main_uv = [
        [0.0, -0.400_000_000_000_000_13],
        [1.391_108_697_066_330_7, -0.399_999_999_999_952_5],
        [2.084_901_917_971_861_5, -0.679_825_738_709_345_3],
        [2.811_880_742_062_533_6, -1.380_174_261_290_637_6],
        [3.505_673_962_968_065_5, -1.659_999_999_999_988],
        [3.902_346_674_263_62, -1.659_999_999_999_986_6],
        [3.902_346_674_263_619_3, -1.259_999_999_999_986_5],
        [3.505_673_962_968_063_8, -1.259_999_999_999_988],
        [3.089_398_030_424_745, -1.092_104_556_774_377_7],
        [2.362_419_206_334_072_5, -0.391_756_034_193_085_25],
        [1.391_108_697_066_329_3, 0.0],
        [0.0, 0.0],
    ];
    let main_vertices = main_uv.map(|[x, y]| builder::vertex(Point3::new(x, y, 0.0)));
    let main_wire: Wire = vec![
        builder::line(&main_vertices[0], &main_vertices[1]),
        builder::circle_arc::<Curve>(
            &main_vertices[1],
            &main_vertices[2],
            arc_mid(
                [1.391_108_697_066_334, -1.399_999_999_999_95],
                0.999_999_999_999_999_8,
                1.570_796_326_794_899_9,
                0.804_053_457_999_018_5,
            ),
        )?,
        builder::line(&main_vertices[2], &main_vertices[3]),
        builder::circle_arc::<Curve>(
            &main_vertices[3],
            &main_vertices[4],
            arc_mid(
                [3.505_673_962_968_062, -0.659_999_999_999_879],
                0.999_999_999_999_999_8,
                -2.337_539_195_590_775_6,
                -1.570_796_326_794_893,
            ),
        )?,
        builder::line(&main_vertices[4], &main_vertices[5]),
        builder::line(&main_vertices[5], &main_vertices[6]),
        builder::line(&main_vertices[6], &main_vertices[7]),
        builder::circle_arc::<Curve>(
            &main_vertices[7],
            &main_vertices[8],
            arc_mid(
                [3.505_673_962_968_062, -0.659_999_999_998_79],
                0.599_999_999_999_999,
                -1.570_796_326_794_893_7,
                -2.337_539_195_590_775,
            ),
        )?,
        builder::line(&main_vertices[8], &main_vertices[9]),
        builder::circle_arc::<Curve>(
            &main_vertices[9],
            &main_vertices[10],
            arc_mid(
                [1.391_108_697_066_334, -1.399_999_999_999_95],
                1.399_999_999_999_997,
                0.804_053_457_999_018_6,
                1.570_796_326_794_899_9,
            ),
        )?,
        builder::line(&main_vertices[10], &main_vertices[11]),
        builder::line(&main_vertices[11], &main_vertices[0]),
    ]
    .into();
    let main = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![main_wire],
        Vector3::unit_z() * 0.600_000_000_000_000_1,
    )?;
    let main = builder::transformed(
        &main,
        frame_matrix(
            Point3::new(
                3.509_999_999_999_999_3,
                0.481_571_901_289_636_84,
                1.533_918_575_553_252_5,
            ),
            Vector3::new(3.785_471_652_766_322_7e-31, 1.0, 4.104_216_589_811_54e-47),
            Vector3::new(-1.084_202_172_485_504_4e-16, 0.0, 1.0),
            Vector3::new(
                1.0,
                -3.785_471_652_766_322_7e-31,
                1.084_202_172_485_504_4e-16,
            ),
        ),
    );
    Ok(main)
}

fn case_38_plate() -> Result<Solid> {
    let plate_starts = [
        Point3::new(0.0, 0.0, 0.0),
        point_on_arc(
            [0.5, -0.199_999_999_999_999_96],
            0.200_000_000_000_000_1,
            std::f64::consts::FRAC_PI_2,
        ),
        Point3::new(0.7, -0.199_999_999_999_999_96, 0.0),
        Point3::new(0.7, -1.7, 0.0),
        Point3::new(2.7, -1.700_000_000_000_000_2, 0.0),
        point_on_arc(
            [2.9, -0.199_999_999_999_999_96],
            0.200_000_000_000_000_1,
            std::f64::consts::PI,
        ),
        Point3::new(2.899_999_999_999_999_5, 0.0, 0.0),
        Point3::new(3.4, 0.0, 0.0),
        Point3::new(3.4, 2.5, 0.0),
        Point3::new(0.0, 2.5, 0.0),
    ];
    let plate_vertices = plate_starts.map(builder::vertex);
    let plate_wire: Wire = vec![
        builder::line(&plate_vertices[0], &plate_vertices[1]),
        builder::circle_arc::<Curve>(
            &plate_vertices[1],
            &plate_vertices[2],
            arc_mid(
                [0.5, -0.199_999_999_999_999_96],
                0.200_000_000_000_000_1,
                std::f64::consts::FRAC_PI_2,
                0.0,
            ),
        )?,
        builder::line(&plate_vertices[2], &plate_vertices[3]),
        builder::line(&plate_vertices[3], &plate_vertices[4]),
        builder::line(&plate_vertices[4], &plate_vertices[5]),
        builder::circle_arc::<Curve>(
            &plate_vertices[5],
            &plate_vertices[6],
            arc_mid(
                [2.9, -0.199_999_999_999_999_96],
                0.200_000_000_000_000_1,
                std::f64::consts::PI,
                f64::from_bits(0x3ff9_21fb_5444_2d22),
            ),
        )?,
        builder::line(&plate_vertices[6], &plate_vertices[7]),
        builder::line(&plate_vertices[7], &plate_vertices[8]),
        builder::line(&plate_vertices[8], &plate_vertices[9]),
        builder::line(&plate_vertices[9], &plate_vertices[0]),
    ]
    .into();
    let plate = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![plate_wire],
        Vector3::unit_z() * 0.199_999_999_999_999_73,
    )?;
    let plate = builder::transformed(
        &plate,
        frame_matrix(
            Point3::new(3.075_000_000_000_002, -1.349_999_999_999_999_2, 2.0),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
    );
    Ok(plate)
}

fn case_38_hook() -> Result<Solid> {
    let hook_starts = [
        point_on_arc(
            [0.300_000_000_000_000_04, 0.0],
            0.300_000_000_000_032_9,
            -std::f64::consts::PI,
        ),
        Point3::new(0.300_000_000_000_000_04, -0.300_000_000_000_000_27, 0.0),
        Point3::new(1.8, -0.300_000_000_000_000_27, 0.0),
        Point3::new(1.8, -0.100_000_000_000_000_53, 0.0),
        point_on_arc(
            [0.300_000_000_000_000_04, 0.0],
            0.100_000_000_000_032_78,
            4.712_388_980_384_706,
        ),
        Point3::new(0.200_000_000_000_000_1, 0.0, 0.0),
        Point3::new(0.200_000_000_000_000_1, 0.399_999_999_999_998_13, 0.0),
        Point3::new(0.0, 0.399_999_999_999_997_7, 0.0),
    ];
    let hook_vertices = hook_starts.map(builder::vertex);
    let hook_wire: Wire = vec![
        builder::circle_arc::<Curve>(
            &hook_vertices[0],
            &hook_vertices[1],
            arc_mid(
                [0.300_000_000_000_000_04, 0.0],
                0.300_000_000_000_032_9,
                -std::f64::consts::PI,
                -std::f64::consts::FRAC_PI_2,
            ),
        )?,
        builder::line(&hook_vertices[1], &hook_vertices[2]),
        builder::line(&hook_vertices[2], &hook_vertices[3]),
        builder::line(&hook_vertices[3], &hook_vertices[4]),
        builder::circle_arc::<Curve>(
            &hook_vertices[4],
            &hook_vertices[5],
            arc_mid(
                [0.300_000_000_000_000_04, 0.0],
                0.100_000_000_000_032_78,
                4.712_388_980_384_706,
                std::f64::consts::PI,
            ),
        )?,
        builder::line(&hook_vertices[5], &hook_vertices[6]),
        builder::line(&hook_vertices[6], &hook_vertices[7]),
        builder::line(&hook_vertices[7], &hook_vertices[0]),
    ]
    .into();
    let hook = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![hook_wire],
        Vector3::unit_z() * 2.0,
    )?;
    let hook = builder::transformed(
        &hook,
        frame_matrix(
            Point3::new(3.375_000_000_000_002, -0.649_999_999_999_999_4, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, -1.204_669_080_539_451_6e-16, 0.0),
            Vector3::new(1.204_669_080_539_451_6e-16, 1.0, 0.0),
        ),
    );
    Ok(hook)
}

fn case_38_rounded() -> Result<Solid> {
    let rounded_starts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.399_999_999_999_997_7, 0.0, 0.0),
        Point3::new(0.599_999_999_999_997_9, 0.2, 0.0),
        Point3::new(0.599_999_999_999_997_9, 1.799_999_999_999_999_8, 0.0),
        Point3::new(0.399_999_999_999_997_7, 2.0, 0.0),
        Point3::new(0.0, 2.0, 0.0),
    ];
    let rounded_vertices = rounded_starts.map(builder::vertex);
    let rounded_wire: Wire = vec![
        builder::line(&rounded_vertices[0], &rounded_vertices[1]),
        builder::circle_arc::<Curve>(
            &rounded_vertices[1],
            &rounded_vertices[2],
            arc_mid(
                [0.399_999_999_999_998_13, 0.2],
                0.200_000_000_000_000_1,
                f64::from_bits(0xbff9_21fb_5444_2d22),
                0.0,
            ),
        )?,
        builder::line(&rounded_vertices[2], &rounded_vertices[3]),
        builder::circle_arc::<Curve>(
            &rounded_vertices[3],
            &rounded_vertices[4],
            arc_mid(
                [0.399_999_999_999_998_13, 1.799_999_999_999_999_8],
                0.200_000_000_000_000_1,
                0.0,
                f64::from_bits(0x3ff9_21fb_5444_2d22),
            ),
        )?,
        builder::line(&rounded_vertices[4], &rounded_vertices[5]),
        builder::line(&rounded_vertices[5], &rounded_vertices[0]),
    ]
    .into();
    let rounded = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rounded_wire],
        Vector3::unit_z() * 0.200_000_000_000_000_1,
    )?;
    let rounded = builder::transformed(
        &rounded,
        frame_matrix(
            Point3::new(3.375_000_000_000_002, -0.649_999_999_999_999_4, 0.0),
            Vector3::unit_x(),
            Vector3::unit_y(),
            Vector3::unit_z(),
        ),
    );
    Ok(rounded)
}

fn case_173_plate() -> Result<Solid> {
    let plate_uv = [
        [0.0, -2.800_000_000_000_000_3],
        [0.549_999_999_999_999_4, -2.800_000_000_000_000_3],
        [0.549_999_999_999_999_4, -2.999_999_999_999_996],
        [2.049_999_999_999_999_4, -2.999_999_999_999_996],
        [2.049_999_999_999_999_4, -2.800_000_000_000_000_3],
        [2.600_000_000_000_000_5, -2.800_000_000_000_000_7],
        [2.6, 0.0],
        [0.0, 0.0],
    ];
    let plate_vertices = plate_uv.map(|[x, y]| builder::vertex(Point3::new(x, y, 0.0)));
    let plate_wire: Wire = (0..plate_vertices.len())
        .map(|index| {
            builder::line(
                &plate_vertices[index],
                &plate_vertices[(index + 1) % plate_vertices.len()],
            )
        })
        .collect();
    let plate = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![plate_wire],
        Vector3::unit_z() * 0.200_000_000_000_000_18,
    )?;
    let plate = builder::transformed(
        &plate,
        frame_matrix(
            Point3::new(
                5.949_999_999_999_996,
                -1.984_999_999_999_999_9,
                3.099_999_999_999_997,
            ),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(5.782_411_586_589_357e-16, 0.0, 1.0),
            Vector3::new(1.0, 0.0, -5.782_411_586_589_357e-16),
        ),
    );
    Ok(plate)
}

fn case_173_rounded() -> Result<Solid> {
    let rounded_points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.100_000_000_000_000_09, -0.100_000_000_000_000_53, 0.0),
        Point3::new(1.4, -0.100_000_000_000_000_53, 0.0),
        Point3::new(1.5, 0.0, 0.0),
        Point3::new(1.5, 0.510_000_000_000_006, 0.0),
        Point3::new(0.0, 0.510_000_000_000_006, 0.0),
    ];
    let rounded_vertices = rounded_points.map(builder::vertex);
    let rounded_wire: Wire = vec![
        builder::circle_arc::<Curve>(
            &rounded_vertices[0],
            &rounded_vertices[1],
            Point3::new(
                0.100_000_000_000_000_09 - 0.100_000_000_000_000_26 / f64::sqrt(2.0),
                -0.100_000_000_000_000_26 / f64::sqrt(2.0),
                0.0,
            ),
        )?,
        builder::line(&rounded_vertices[1], &rounded_vertices[2]),
        builder::circle_arc::<Curve>(
            &rounded_vertices[2],
            &rounded_vertices[3],
            Point3::new(
                1.4 + 0.100_000_000_000_000_26 / f64::sqrt(2.0),
                -0.100_000_000_000_000_26 / f64::sqrt(2.0),
                0.0,
            ),
        )?,
        builder::line(&rounded_vertices[3], &rounded_vertices[4]),
        builder::line(&rounded_vertices[4], &rounded_vertices[5]),
        builder::line(&rounded_vertices[5], &rounded_vertices[0]),
    ]
    .into();
    let rounded = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rounded_wire],
        Vector3::unit_z() * 0.2,
    )?;
    let rounded = builder::transformed(
        &rounded,
        frame_matrix(
            Point3::new(
                6.660_000_000_000_002,
                -1.435_000_000_000_000_5,
                -0.099_999_999_999_998_99,
            ),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(-1.0, 0.0, 2.221_725_763_289_944_7e-17),
            Vector3::new(2.221_725_763_289_944_7e-17, 0.0, 1.0),
        ),
    );
    Ok(rounded)
}

#[test]
fn step_redox_122_two_core_union_regression() -> Result<()> {
    let small = case_122_small()?;

    let main = case_122_main()?;

    for (lhs, rhs) in [(&main, &small), (&small, &main)] {
        let result = monstertruck_solid::or(
            lhs,
            rhs,
            monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
        )?;
        anyhow::ensure!(
            result.is_geometric_consistent(),
            "union must be consistent in both operand orders"
        );
        let stats = assert_union_matches_operand_occupancy(
            "step-redox case 122 core union",
            lhs,
            rhs,
            &result,
        )?;
        anyhow::ensure!(
            stats.lhs_only > 0 && stats.rhs_only > 0,
            "case 122 oracle must sample material contributed uniquely by both operands: {stats:?}"
        );
    }
    Ok(())
}

#[test]
fn step_redox_38_three_core_union_regression() -> Result<()> {
    let plate = case_38_plate()?;

    let hook = case_38_hook()?;

    let two_core = monstertruck_solid::or(
        &plate,
        &hook,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        two_core.is_geometric_consistent(),
        "two-core union must be consistent"
    );
    let two_core_stats = assert_union_matches_operand_occupancy(
        "step-redox case 38 two-core union",
        &plate,
        &hook,
        &two_core,
    )?;
    anyhow::ensure!(
        two_core_stats.lhs_only > 0 && two_core_stats.rhs_only > 0,
        "case 38 two-core oracle must see unique material from both operands: {two_core_stats:?}"
    );

    // Missing third strict core from the actual Step Redox admission. The historical
    // two-core regression above exercises B+C, but the recovered solid is A+B+C.
    // A and B are disjoint; `or(A, B)` therefore has two boundary shells, and
    // `or(or(A, B), C)` must join both through C without misclassifying either
    // coplanar interface.
    let rounded = case_38_rounded()?;

    let disconnected = monstertruck_solid::or(
        &rounded,
        &plate,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        disconnected.is_geometric_consistent(),
        "A+B disconnected union must be consistent"
    );
    assert_union_matches_operand_occupancy(
        "step-redox case 38 disconnected A+B union",
        &rounded,
        &plate,
        &disconnected,
    )?;
    anyhow::ensure!(
        disconnected.boundaries().len() == 2,
        "A+B must remain two disconnected boundary shells"
    );

    let result = monstertruck_solid::or(
        &disconnected,
        &hook,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "three-core union must be consistent"
    );
    let three_core_stats = assert_union_matches_operand_occupancy(
        "step-redox case 38 three-core union",
        &disconnected,
        &hook,
        &result,
    )?;
    anyhow::ensure!(
        three_core_stats.lhs_only > 0 && three_core_stats.rhs_only > 0,
        "case 38 three-core oracle must see retained A+B material and hook-only material: {three_core_stats:?}"
    );
    Ok(())
}

#[test]
fn step_redox_173_edge_touching_cores_remain_distinct() -> Result<()> {
    let plate = case_173_plate()?;

    let rounded = case_173_rounded()?;

    let result = monstertruck_solid::or(
        &plate,
        &rounded,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.boundaries().len() == 2,
        "edge-only contact must not weld two solids into one non-manifold shell"
    );
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "edge-touching union must remain geometrically consistent"
    );
    let stats = assert_union_matches_operand_occupancy(
        "step-redox case 173 edge-touching union",
        &plate,
        &rounded,
        &result,
    )?;
    anyhow::ensure!(
        stats.lhs_only > 0 && stats.rhs_only > 0,
        "case 173 oracle must see unique material from both edge-touching operands: {stats:?}"
    );
    Ok(())
}

fn case_97_core_1() -> Result<Solid> {
    let c1_v = [
        builder::vertex(Point3::new(0.0, 0.0, 0.0)),
        builder::vertex(Point3::new(3.000_000_000_000_001, 0.0, 0.0)),
        builder::vertex(Point3::new(
            3.000_000_000_000_001,
            5.590_833_366_263_048,
            0.0,
        )),
        builder::vertex(Point3::new(0.0, 5.590_833_366_263_048, 0.0)),
    ];
    let c1_wire: Wire = vec![
        builder::line(&c1_v[0], &c1_v[1]),
        builder::line(&c1_v[1], &c1_v[2]),
        builder::line(&c1_v[2], &c1_v[3]),
        builder::line(&c1_v[3], &c1_v[0]),
    ]
    .into();
    let c1 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c1_wire],
        Vector3::new(0.0, 0.0, 0.500_000_000_000_000_9),
    )?;
    let c1 = builder::transformed(
        &c1,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -6.363_043_686_338_096,
                3.543_736_047_141_197_6,
            ),
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, -1.357_196_610_018_297_8e-16),
            Vector3::new(0.0, 1.357_196_610_018_297_8e-16, 1.0),
        ),
    );
    Ok(c1)
}

fn case_97_core_2() -> Result<Solid> {
    let c2_v = [
        builder::vertex(Point3::new(
            -1.110_223_024_625_156_5e-16,
            -1.110_223_024_625_156_5e-16,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.497_913_833_770_857_3,
            -0.173_835_633_288_186_52,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.497_913_833_770_857_3,
            0.326_164_366_711_813_8,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.311_196_146_106_786_03,
            0.391_352_729_194_884_4,
            0.0,
        )),
    ];
    let c2_wire: Wire = vec![
        builder::circle_arc::<Curve>(
            &c2_v[0],
            &c2_v[1],
            Point3::new(0.234_220_350_128_818_03, -0.129_127_462_109_818_3, 0.0),
        )?,
        builder::line(&c2_v[1], &c2_v[2]),
        builder::circle_arc::<Curve>(
            &c2_v[2],
            &c2_v[3],
            Point3::new(0.399_028_777_405_092_46, 0.342_929_930_903_701_83, 0.0),
        )?,
        builder::line(&c2_v[3], &c2_v[0]),
    ]
    .into();
    let c2 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c2_wire],
        Vector3::new(0.0, 0.0, 3.000_000_000_000_001),
    )?;
    let c2 = builder::transformed(
        &c2,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -5.631_030_843_112_577,
                1.475_629_972_131_752_7,
            ),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
    );
    Ok(c2)
}

fn case_97_core_3() -> Result<Solid> {
    let c3_v = [
        builder::vertex(Point3::new(0.0, 0.0, 0.0)),
        builder::vertex(Point3::new(3.000_000_000_000_001, 0.0, 0.0)),
        builder::vertex(Point3::new(
            3.000_000_000_000_001,
            4.086_712_518_436_875,
            0.0,
        )),
        builder::vertex(Point3::new(0.0, 4.086_712_518_436_875, 0.0)),
    ];
    let c3_wire: Wire = vec![
        builder::line(&c3_v[0], &c3_v[1]),
        builder::line(&c3_v[1], &c3_v[2]),
        builder::line(&c3_v[2], &c3_v[3]),
        builder::line(&c3_v[3], &c3_v[0]),
    ]
    .into();
    let c3 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c3_wire],
        Vector3::new(0.0, 0.0, 0.500_000_000_000_000_4),
    )?;
    let c3 = builder::transformed(
        &c3,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -5.133_117_009_341_72,
                1.301_794_338_843_566_2,
            ),
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, -3.973_242_249_618_784_4e-16),
            Vector3::new(0.0, 3.973_242_249_618_784_4e-16, 1.0),
        ),
    );
    Ok(c3)
}

fn case_97_core_4() -> Result<Solid> {
    let c4_v = [
        builder::vertex(Point3::new(
            -1.110_223_024_625_156_5e-16,
            -9.797_174_393_178_825e-17,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.302_086_166_229_142_5,
            -0.626_164_366_711_814_9,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.613_282_312_335_928,
            -0.234_811_637_516_929_93,
            0.0,
        )),
        builder::vertex(Point3::new(0.5, 0.0, 0.0)),
    ];
    let c4_wire: Wire = vec![
        builder::circle_arc::<Curve>(
            &c4_v[0],
            &c4_v[1],
            Point3::new(0.079_468_575_627_445_03, -0.347_612_523_496_575_45, 0.0),
        )?,
        builder::line(&c4_v[1], &c4_v[2]),
        builder::circle_arc::<Curve>(
            &c4_v[2],
            &c4_v[3],
            Point3::new(0.529_800_715_860_291_6, -0.130_354_696_311_215_5, 0.0),
        )?,
        builder::line(&c4_v[3], &c4_v[0]),
    ]
    .into();
    let c4 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c4_wire],
        Vector3::new(0.0, 0.0, 3.000_000_000_000_001),
    )?;
    let c4 = builder::transformed(
        &c4,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -7.163_043_686_338_096,
                3.079_808_322_961_199_4,
            ),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
    );
    Ok(c4)
}

fn case_97_core_5() -> Result<Solid> {
    let c5_v = [
        builder::vertex(Point3::new(0.0, 0.0, 0.0)),
        builder::vertex(Point3::new(0.5, 0.0, 0.0)),
        builder::vertex(Point3::new(0.5, 0.163_927_724_179_998_35, 0.0)),
        builder::vertex(Point3::new(0.0, 0.163_927_724_179_998_35, 0.0)),
    ];
    let c5_wire: Wire = vec![
        builder::line(&c5_v[0], &c5_v[1]),
        builder::line(&c5_v[1], &c5_v[2]),
        builder::line(&c5_v[2], &c5_v[3]),
        builder::line(&c5_v[3], &c5_v[0]),
    ]
    .into();
    let c5 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c5_wire],
        Vector3::new(0.0, 0.0, 3.000_000_000_000_001),
    )?;
    let c5 = builder::transformed(
        &c5,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -7.163_043_686_338_096,
                3.079_808_322_961_199_4,
            ),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
    );
    Ok(c5)
}

fn case_97_core_6() -> Result<Solid> {
    let c6_v = [
        builder::vertex(Point3::new(0.0, 0.0, 0.0)),
        builder::vertex(Point3::new(
            0.499_999_999_999_999_9,
            3.673_940_397_442_059e-17,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.799_999_999_999_999_8,
            0.299_999_999_999_999_8,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.799_999_999_999_999_8,
            0.800_000_000_000_000_4,
            0.0,
        )),
    ];
    let c6_wire: Wire = vec![
        builder::line(&c6_v[0], &c6_v[1]),
        builder::circle_arc::<Curve>(
            &c6_v[1],
            &c6_v[2],
            Point3::new(0.587_867_965_644_035_7, 0.212_132_034_355_964_23, 0.0),
        )?,
        builder::line(&c6_v[2], &c6_v[3]),
        builder::circle_arc::<Curve>(
            &c6_v[3],
            &c6_v[0],
            Point3::new(0.234_314_575_050_761_6, 0.565_685_424_949_238_3, 0.0),
        )?,
    ]
    .into();
    let c6 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c6_wire],
        Vector3::new(0.0, 0.0, 3.000_000_000_000_001),
    )?;
    let c6 = builder::transformed(
        &c6,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -7.163_043_686_338_096,
                3.243_736_047_141_198,
            ),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
    );
    Ok(c6)
}

fn case_97_core_7() -> Result<Solid> {
    let c7_v = [
        builder::vertex(Point3::new(0.0, 0.0, 0.0)),
        builder::vertex(Point3::new(
            1.229_926_676_996_376_1,
            -0.978_013_984_117_631_9,
            0.0,
        )),
        builder::vertex(Point3::new(
            1.541_122_823_103_162_2,
            -0.586_661_254_922_747_5,
            0.0,
        )),
        builder::vertex(Point3::new(
            0.311_196_146_106_785_14,
            0.391_352_729_194_884_4,
            0.0,
        )),
    ];
    let c7_wire: Wire = vec![
        builder::line(&c7_v[0], &c7_v[1]),
        builder::line(&c7_v[1], &c7_v[2]),
        builder::line(&c7_v[2], &c7_v[3]),
        builder::line(&c7_v[3], &c7_v[0]),
    ]
    .into();
    let c7 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c7_wire],
        Vector3::new(0.0, 0.0, 3.000_000_000_000_001),
    )?;
    let c7 = builder::transformed(
        &c7,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -6.860_957_520_108_953,
                2.453_643_956_249_384_6,
            ),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
    );
    Ok(c7)
}

fn case_97_core_8() -> Result<Solid> {
    let c8_v = [
        builder::vertex(Point3::new(0.0, 0.0, 0.0)),
        builder::vertex(Point3::new(3.000_000_000_000_001, 0.0, 0.0)),
        builder::vertex(Point3::new(
            3.000_000_000_000_001,
            1.571_378_688_896_152_7,
            0.0,
        )),
        builder::vertex(Point3::new(0.0, 1.571_378_688_896_152_7, 0.0)),
    ];
    let c8_wire: Wire = vec![
        builder::line(&c8_v[0], &c8_v[1]),
        builder::line(&c8_v[1], &c8_v[2]),
        builder::line(&c8_v[2], &c8_v[3]),
        builder::line(&c8_v[3], &c8_v[0]),
    ]
    .into();
    let c8 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c8_wire],
        Vector3::new(0.0, 0.0, 0.5),
    )?;
    let c8 = builder::transformed(
        &c8,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -6.860_957_520_108_953,
                2.453_643_956_249_384_6,
            ),
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 0.782_705_458_389_768_2, -0.622_392_292_213_570_8),
            Vector3::new(0.0, 0.622_392_292_213_570_8, 0.782_705_458_389_768_2),
        ),
    );
    Ok(c8)
}

fn case_97_core_9() -> Result<Solid> {
    let c9_v = [
        builder::vertex(Point3::new(0.0, 0.0, 0.0)),
        builder::vertex(Point3::new(3.000_000_000_000_001, 0.0, 0.0)),
        builder::vertex(Point3::new(
            3.000_000_000_000_001,
            0.163_927_724_179_998_35,
            0.0,
        )),
        builder::vertex(Point3::new(0.0, 0.163_927_724_179_998_35, 0.0)),
    ];
    let c9_wire: Wire = vec![
        builder::line(&c9_v[0], &c9_v[1]),
        builder::line(&c9_v[1], &c9_v[2]),
        builder::line(&c9_v[2], &c9_v[3]),
        builder::line(&c9_v[3], &c9_v[0]),
    ]
    .into();
    let c9 = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![c9_wire],
        Vector3::new(0.0, 0.0, 0.5),
    )?;
    let c9 = builder::transformed(
        &c9,
        frame_matrix(
            Point3::new(
                -0.250_000_000_000_001_1,
                -7.163_043_686_338_096,
                3.243_736_047_141_198,
            ),
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, -1.0),
            Vector3::new(0.0, 1.0, 0.0),
        ),
    );
    Ok(c9)
}

#[test]
fn step_redox_97_nine_core_union_regression() -> Result<()> {
    let c1 = case_97_core_1()?;
    let c2 = case_97_core_2()?;
    let c3 = case_97_core_3()?;
    let c4 = case_97_core_4()?;
    let c5 = case_97_core_5()?;
    let c6 = case_97_core_6()?;
    let c7 = case_97_core_7()?;
    let c8 = case_97_core_8()?;
    let c9 = case_97_core_9()?;
    let mut result = c1;
    for (index, rhs) in [&c2, &c3, &c4, &c5, &c6, &c7, &c8, &c9]
        .into_iter()
        .enumerate()
    {
        let next = monstertruck_solid::or(
            &result,
            rhs,
            monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
        )
        .map_err(|error| anyhow::anyhow!("case 97 union child {} failed: {error}", index + 2))?;
        assert_union_matches_operand_occupancy(
            &format!("step-redox case 97 union child {}", index + 2),
            &result,
            rhs,
            &next,
        )?;
        result = next;
    }
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "case 97 nine-core union must be consistent"
    );
    anyhow::ensure!(
        result.boundaries().len() == 1,
        "case 97 union must produce one boundary shell"
    );
    Ok(())
}
