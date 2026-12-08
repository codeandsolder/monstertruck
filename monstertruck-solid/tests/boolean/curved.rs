use super::common::*;
use anyhow::Result;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::*;

#[test]
fn union_with_thin_overlapping_bezier_protrusion_keeps_host() -> Result<()> {
    let host = unit_cube(Point3::origin());
    let feature = bezier_disk_extrusion(0.5, 0.5, 0.999_99, 0.2, 0.100_01)?;
    let result = monstertruck_solid::or(
        &host,
        &feature,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "union must stay consistent"
    );
    let mesh = result.triangulation(0.005).to_polygon();
    let volume = mesh.volume();
    anyhow::ensure!(
        volume > 1.0 && volume < 1.02,
        "union volume {volume:.9} dropped the host or added unrelated material"
    );
    Ok(())
}

#[test]
fn union_with_thin_holed_profile_boss() -> Result<()> {
    fn rect_wire(x0: f64, y0: f64, x1: f64, y1: f64) -> Wire {
        let v = builder::vertices([
            Point3::new(x0, y0, 0.0),
            Point3::new(x1, y0, 0.0),
            Point3::new(x1, y1, 0.0),
            Point3::new(x0, y1, 0.0),
        ]);
        vec![
            builder::line(&v[0], &v[1]),
            builder::line(&v[1], &v[2]),
            builder::line(&v[2], &v[3]),
            builder::line(&v[3], &v[0]),
        ]
        .into()
    }

    let host = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rect_wire(-6.0, -6.0, 6.0, 6.0)],
        Vector3::new(0.0, 0.0, 0.7),
    )?;
    let boss = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rect_wire(0.0, 0.0, 1.0, 1.0), rect_wire(0.3, 0.3, 0.7, 0.7)],
        Vector3::new(0.0, 0.0, 0.01001),
    )?;
    let boss = builder::transformed(
        &boss,
        Matrix4::from_translation(Vector3::new(4.0, 4.0, 0.69999)),
    );
    let result = monstertruck_solid::or(
        &host,
        &boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    // Independent closed form: host = 12*12*0.7 = 100.8. The boss profile
    // area is 1 - 0.4^2 = 0.84; only 0.01000 of its 0.01001 height lies
    // above the host, so the union adds exactly 0.0084.
    assert_solid(
        "thin holed profile boss",
        &result,
        0.84f64.mul_add(0.01, 100.8),
    )
}

#[test]
fn union_with_step_redox_116_thin_holed_bezier_boss() -> Result<()> {
    let host_vertices_0 = builder::vertices([
        Point3::new(-20.32, 5.154_083_333_333_313, 3.884_083_333_333_33),
        Point3::new(-20.32, 7.694_083_333_333_322, 3.884_083_333_333_34),
        Point3::new(-20.32, 7.694_083_333_333_313, 6.424_083_333_333_341),
        Point3::new(-20.32, 7.262_283_333_333_313, 6.424_083_333_333_33),
        Point3::new(-20.32, 7.262_283_333_333_315, 5.916_083_333_333_339),
        Point3::new(-20.32, 5.585_883_333_333_315, 5.916_083_333_333_332),
        Point3::new(-20.32, 5.585_883_333_333_313, 6.424_083_333_333_33),
        Point3::new(-20.32, 5.154_083_333_333_313, 6.424_083_333_333_33),
    ]);
    let host_wire_0: Wire = vec![
        builder::line(&host_vertices_0[0], &host_vertices_0[1]),
        builder::line(&host_vertices_0[1], &host_vertices_0[2]),
        builder::line(&host_vertices_0[2], &host_vertices_0[3]),
        builder::line(&host_vertices_0[3], &host_vertices_0[4]),
        builder::line(&host_vertices_0[4], &host_vertices_0[5]),
        builder::line(&host_vertices_0[5], &host_vertices_0[6]),
        builder::line(&host_vertices_0[6], &host_vertices_0[7]),
        builder::line(&host_vertices_0[7], &host_vertices_0[0]),
    ]
    .into();
    let host = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![host_wire_0],
        Vector3::new(40.64, 0.0, 0.0),
    )?;
    let feature_vertices_0 = builder::vertices([
        Point3::new(
            -17.603_072_985_038_086,
            5.144_083_333_333_32,
            4.411_745_403_277_998,
        ),
        Point3::new(
            -17.582_277_826_711_188,
            5.144_083_333_333_32,
            4.360_277_386_418_9,
        ),
        Point3::new(
            -17.526_304_192_216_38,
            5.144_083_333_333_32,
            4.341_215_157_954_013,
        ),
        Point3::new(
            -17.452_134_794_185_948,
            5.144_083_333_333_32,
            4.384_365_111_480_513_6,
        ),
        Point3::new(
            -17.451_008_389_776_735,
            5.144_083_333_333_32,
            4.384_365_111_480_513_6,
        ),
        Point3::new(
            -17.451_008_389_776_735,
            5.144_083_333_333_32,
            4.346_933_826_494_174,
        ),
        Point3::new(
            -17.408_551_608_193_655,
            5.144_083_333_333_32,
            4.346_933_826_494_174,
        ),
        Point3::new(
            -17.408_551_608_193_655,
            5.144_083_333_333_32,
            4.502_724_220_953_719,
        ),
        Point3::new(
            -17.496_064_566_149_95,
            5.144_083_333_333_32,
            4.594_569_503_563_332,
        ),
        Point3::new(
            -17.579_418_492_442_26,
            5.144_083_333_333_32,
            4.572_041_415_376_723,
        ),
        Point3::new(
            -17.579_418_492_442_26,
            5.144_083_333_333_32,
            4.530_797_684_694_626,
        ),
        Point3::new(
            -17.500_050_304_829_244,
            5.144_083_333_333_32,
            4.560_084_199_338_842,
        ),
        Point3::new(
            -17.451_008_389_776_735,
            5.144_083_333_333_32,
            4.500_817_998_109_315,
        ),
        Point3::new(
            -17.522_751_686_002_874,
            5.144_083_333_333_32,
            4.490_767_004_918_148_5,
        ),
    ]);
    let feature_wire_0: Wire = vec![
        builder::bezier(
            &feature_vertices_0[0],
            &feature_vertices_0[1],
            vec![
                Point3::new(
                    -17.603_072_985_038_086,
                    5.144_083_333_333_32,
                    4.390_083_780_020_675,
                ),
                Point3::new(
                    -17.596_141_265_595_787,
                    5.144_083_333_333_32,
                    4.372_927_774_400_205,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_0[1],
            &feature_vertices_0[2],
            vec![
                Point3::new(
                    -17.568_414_387_827_744,
                    5.144_083_333_333_32,
                    4.347_626_998_437_596,
                ),
                Point3::new(
                    -17.549_785_391_826_337,
                    5.144_083_333_333_32,
                    4.341_215_157_954_013,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_0[2],
            &feature_vertices_0[3],
            vec![
                Point3::new(
                    -17.493_638_464_345_675,
                    5.144_083_333_333_32,
                    4.341_215_157_954_013,
                ),
                Point3::new(
                    -17.468_857_567_339_484,
                    5.144_083_333_333_32,
                    4.355_598_475_796_185,
                ),
            ],
        ),
        builder::line(&feature_vertices_0[3], &feature_vertices_0[4]),
        builder::line(&feature_vertices_0[4], &feature_vertices_0[5]),
        builder::line(&feature_vertices_0[5], &feature_vertices_0[6]),
        builder::line(&feature_vertices_0[6], &feature_vertices_0[7]),
        builder::bezier(
            &feature_vertices_0[7],
            &feature_vertices_0[8],
            vec![
                Point3::new(
                    -17.408_551_608_193_655,
                    5.144_083_333_333_32,
                    4.564_069_938_018_136,
                ),
                Point3::new(
                    -17.437_751_476_343_788,
                    5.144_083_333_333_32,
                    4.594_569_503_563_332,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_0[8],
            &feature_vertices_0[9],
            vec![
                Point3::new(
                    -17.527_603_889_611_438,
                    5.144_083_333_333_32,
                    4.594_569_503_563_332,
                ),
                Point3::new(
                    -17.555_417_413_873_574,
                    5.144_083_333_333_32,
                    4.587_117_905_162_304,
                ),
            ],
        ),
        builder::line(&feature_vertices_0[9], &feature_vertices_0[10]),
        builder::bezier(
            &feature_vertices_0[10],
            &feature_vertices_0[11],
            vec![
                Point3::new(
                    -17.555_504_060_366_5,
                    5.144_083_333_333_32,
                    4.550_206_499_133_537,
                ),
                Point3::new(
                    -17.529_076_879_993_52,
                    5.144_083_333_333_32,
                    4.560_084_199_338_842,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_0[11],
            &feature_vertices_0[12],
            vec![
                Point3::new(
                    -17.467_384_576_958_548,
                    5.144_083_333_333_32,
                    4.560_084_199_338_842,
                ),
                Point3::new(
                    -17.451_008_389_776_735,
                    5.144_083_333_333_32,
                    4.540_328_798_928_22,
                ),
            ],
        ),
        builder::line(&feature_vertices_0[12], &feature_vertices_0[13]),
        builder::bezier(
            &feature_vertices_0[13],
            &feature_vertices_0[0],
            vec![
                Point3::new(
                    -17.576_299_218_692_24,
                    5.144_083_333_333_32,
                    4.483_315_406_517_134,
                ),
                Point3::new(
                    -17.603_072_985_038_086,
                    5.144_083_333_333_32,
                    4.456_974_872_637_08,
                ),
            ],
        ),
    ]
    .into();
    let feature_vertices_1 = builder::vertices([
        Point3::new(
            -17.560_009_678_003_368,
            5.144_083_333_333_32,
            4.415_211_262_997_424,
        ),
        Point3::new(
            -17.548_745_633_910_05,
            5.144_083_333_333_32,
            4.445_884_121_528_482,
        ),
        Point3::new(
            -17.507_675_196_216_123,
            5.144_083_333_333_32,
            4.460_787_318_330_511,
        ),
        Point3::new(
            -17.451_008_389_776_735,
            5.144_083_333_333_32,
            4.468_412_209_717_388,
        ),
        Point3::new(
            -17.451_008_389_776_735,
            5.144_083_333_333_32,
            4.445_190_949_585_058,
        ),
        Point3::new(
            -17.469_204_153_312_337,
            5.144_083_333_333_32,
            4.395_802_448_560_835,
        ),
        Point3::new(
            -17.515_300_087_601_847,
            5.144_083_333_333_32,
            4.376_047_048_150_216,
        ),
        Point3::new(
            -17.547_705_875_993_77,
            5.144_083_333_333_32,
            4.386_964_506_270_652,
        ),
    ]);
    let feature_wire_1: Wire = vec![
        builder::bezier(
            &feature_vertices_1[0],
            &feature_vertices_1[1],
            vec![
                Point3::new(
                    -17.560_009_678_003_368,
                    5.144_083_333_333_32,
                    4.428_381_529_938_598,
                ),
                Point3::new(
                    -17.556_197_232_311_074,
                    5.144_083_333_333_32,
                    4.438_605_816_115_626_5,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_1[1],
            &feature_vertices_1[2],
            vec![
                Point3::new(
                    -17.541_207_389_017_263,
                    5.144_083_333_333_32,
                    4.453_162_426_943_634,
                ),
                Point3::new(
                    -17.527_517_243_118_513,
                    5.144_083_333_333_32,
                    4.458_014_630_552_212,
                ),
            ],
        ),
        builder::line(&feature_vertices_1[2], &feature_vertices_1[3]),
        builder::line(&feature_vertices_1[3], &feature_vertices_1[4]),
        builder::bezier(
            &feature_vertices_1[4],
            &feature_vertices_1[5],
            vec![
                Point3::new(
                    -17.451_008_389_776_735,
                    5.144_083_333_333_32,
                    4.425_262_256_188_587,
                ),
                Point3::new(
                    -17.457_073_644_288_61,
                    5.144_083_333_333_32,
                    4.408_799_422_513_839,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_1[5],
            &feature_vertices_1[6],
            vec![
                Point3::new(
                    -17.481_248_015_843_16,
                    5.144_083_333_333_32,
                    4.382_632_181_619_647,
                ),
                Point3::new(
                    -17.496_671_091_601_605,
                    5.144_083_333_333_32,
                    4.376_047_048_150_216,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_1[6],
            &feature_vertices_1[7],
            vec![
                Point3::new(
                    -17.528_730_294_021_81,
                    5.144_083_333_333_32,
                    4.376_047_048_150_216,
                ),
                Point3::new(
                    -17.539_561_105_649_323,
                    5.144_083_333_333_32,
                    4.379_686_200_857_799,
                ),
            ],
        ),
        builder::bezier(
            &feature_vertices_1[7],
            &feature_vertices_1[0],
            vec![
                Point3::new(
                    -17.555_937_292_831_135,
                    5.144_083_333_333_32,
                    4.394_242_811_685_818,
                ),
                Point3::new(
                    -17.560_009_678_003_368,
                    5.144_083_333_333_32,
                    4.403_600_632_933_563,
                ),
            ],
        ),
    ]
    .into();
    let feature = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![feature_wire_0, feature_wire_1],
        Vector3::new(0.0, 0.010_010_000_000_000_675, 0.0),
    )?;
    let result = monstertruck_solid::or(
        &host,
        &feature,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "step-redox 116 root1+microboss union must stay consistent"
    );
    let stats = assert_union_matches_operand_occupancy(
        "step-redox 116 root1+microboss",
        &host,
        &feature,
        &result,
    )?;
    anyhow::ensure!(
        stats.lhs_only > 0 && stats.rhs_only > 0,
        "step-redox 116 oracle must sample host-only and boss-only material: {stats:?}"
    );
    Ok(())
}
