use super::common::*;
use anyhow::Result;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::*;

#[test]
#[expect(
    clippy::excessive_precision,
    reason = "regression fixture preserves recovered STEP coordinates verbatim"
)]
fn union_with_exact_step_redox_glyph_keeps_host() -> Result<()> {
    let host_vertices = builder::vertices([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(12.0, 0.0, 0.0),
        Point3::new(12.0, 12.0, 0.0),
        Point3::new(0.0, 12.0, 0.0),
    ]);
    let host_wire: Wire = vec![
        builder::line(&host_vertices[0], &host_vertices[1]),
        builder::line(&host_vertices[1], &host_vertices[2]),
        builder::line(&host_vertices[2], &host_vertices[3]),
        builder::line(&host_vertices[3], &host_vertices[0]),
    ]
    .into();
    let host = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![host_wire],
        Vector3::new(0.0, 0.0, 0.7),
    )?;
    let host = builder::transformed(
        &host,
        Matrix4::from_translation(Vector3::new(-6.0, -6.0, 0.0)),
    );
    let vertices = builder::vertices([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.067_961_435_629_058_986, 0.164_842_518_138_607_73, 0.0),
        Point3::new(0.234_249_960_244_624_41, 0.234_249_905_083_892_43, 0.0),
        Point3::new(0.267_507_654_136_006_86, 0.231_357_933_501_391_78, 0.0),
        Point3::new(0.331_131_084_124_896, 0.294_981_370_384_593_16, 0.0),
        Point3::new(0.504_649_544_593_794_19, 0.351_374_871_416_539_67, 0.0),
        Point3::new(0.701_303_777_728_233_16, 0.276_183_534_409_173_43, 0.0),
        Point3::new(0.779_387_107_003_113_31, 0.161_950_546_556_108_85, 0.0),
        Point3::new(0.922_539_803_793_791_08, -0.027_473_723_145_671_869, 0.0),
        Point3::new(0.869_038_267_450_032_99, -0.164_842_504_349_981_49, 0.0),
        Point3::new(0.737_453_456_992_817_28, -0.229_911_927_026_509_31, 0.0),
        Point3::new(0.652_140_247_024_643_13, -0.229_911_927_026_509_31, 0.0),
        Point3::new(0.610_206_597_014_346_65, -0.185_086_346_801_667_47, 0.0),
        Point3::new(0.655_032_177_237_805_6, -0.140_260_766_578_210_29, 0.0),
        Point3::new(0.663_708_078_197_374_54, -0.141_706_731_684_443_81, 0.0),
        Point3::new(0.728_777_500_873_211_8, -0.141_706_731_684_443_81, 0.0),
        Point3::new(0.832_888_588_186_142_53, -0.028_919_743_411_946_364, 0.0),
        Point3::new(0.720_101_599_913_643_75, 0.083_867_244_860_552_859, 0.0),
        Point3::new(0.708_533_713_580_871_8, 0.083_867_244_860_552_859, 0.0),
        Point3::new(0.506_095_509_700_722_26, 0.264_615_641_182_091_47, 0.0),
        Point3::new(0.312_333_261_939_485_85, 0.125_800_950_030_195_76, 0.0),
        Point3::new(0.235_695_952_930_878_86, 0.147_490_757_589_500_81, 0.0),
        Point3::new(0.091_097_235_873_924_376, 0.002_892_040_532_547_213_2, 0.0),
        Point3::new(0.177_856_466_108_374_8, -0.130_138_790_191_629_99, 0.0),
        Point3::new(0.313_779_254_626_433_97, -0.034_703_631_418_292_247, 0.0),
        Point3::new(0.422_228_292_419_495_33, -0.083_867_189_701_898_326, 0.0),
        Point3::new(0.615_990_567_760_059, 0.017_351_912_237_826_284, 0.0),
        Point3::new(0.660_816_147_984_209_85, -0.059_285_424_350_106_197, 0.0),
        Point3::new(0.458_377_944_104_060_74, -0.166_288_469_456_222_11, 0.0),
        Point3::new(0.458_377_944_104_060_74, -0.180_748_341_162_887_63, 0.0),
        Point3::new(0.313_779_227_046_414_37, -0.325_347_058_219_835_89, 0.0),
        Point3::new(0.176_410_432_051_397_95, -0.227_019_941_652_621_07, 0.0),
        Point3::new(0.060_731_458_406_389_827, -0.157_612_568_497_341_95, 0.0),
    ]);
    let wire: Wire = vec![
        builder::bezier(
            &vertices[0],
            &vertices[1],
            vec![
                Point3::new(0.0, 0.062_177_437_301_247_807, 0.0),
                Point3::new(0.024_581_782_588_960_71, 0.121_462_916_811_393_21, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[1],
            &vertices[2],
            vec![
                Point3::new(0.112_787_043_432_536_2, 0.209_668_125_943_473_17, 0.0),
                Point3::new(0.172_072_509_151_979_69, 0.234_249_905_083_892_43, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[2],
            &vertices[3],
            vec![
                Point3::new(0.245_817_846_577_394_14, 0.234_249_905_083_892_43, 0.0),
                Point3::new(0.255_939_767_803_236_68, 0.232_803_926_187_646_23, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[3],
            &vertices[4],
            vec![
                Point3::new(0.286_305_476_321_417_01, 0.255_939_712_643_196_59, 0.0),
                Point3::new(0.306_549_291_193_081_61, 0.277_629_520_201_116_97, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[4],
            &vertices[5],
            vec![
                Point3::new(0.381_740_635_095_451_53, 0.331_131_051_373_450_45, 0.0),
                Point3::new(0.441_026_114_604_903_26, 0.351_374_871_416_539_67, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[5],
            &vertices[6],
            vec![
                Point3::new(0.576_948_903_122_271_43, 0.351_374_871_416_539_67, 0.0),
                Point3::new(0.646_356_276_278_238_44, 0.323_901_115_520_808_25, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[6],
            &vertices[7],
            vec![
                Point3::new(0.736_007_491_885_890_1, 0.244_371_812_520_418_17, 0.0),
                Point3::new(0.763_481_270_190_907_06, 0.205_330_161_671_946_95, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[7],
            &vertices[8],
            vec![
                Point3::new(0.861_808_331_597_393_01, 0.135_922_788_516_672_28, 0.0),
                Point3::new(0.921_093_838_686_865_67, 0.059_285_451_928_738_908, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[8],
            &vertices[9],
            vec![
                Point3::new(0.922_539_803_793_791_08, -0.078_083_274_115_535_062, 0.0),
                Point3::new(0.903_741_981_608_384_04, -0.127_246_859_979_165_63, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[9],
            &vertices[10],
            vec![
                Point3::new(0.834_334_608_453_105_36, -0.202_438_148_720_806_23, 0.0),
                Point3::new(0.788_063_007_961_989_47, -0.225_573_976_546_381_34, 0.0),
            ],
        ),
        builder::line(&vertices[10], &vertices[11]),
        builder::bezier(
            &vertices[11],
            &vertices[12],
            vec![
                Point3::new(0.629_004_419_199_063_58, -0.228_465_961_920_276_68, 0.0),
                Point3::new(0.610_206_597_014_346_65, -0.208_222_119_467_204_26, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[12],
            &vertices[13],
            vec![
                Point3::new(0.610_206_597_014_346_65, -0.160_504_609_029_890_06, 0.0),
                Point3::new(0.630_450_384_305_992_1, -0.140_260_766_578_210_29, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[13],
            &vertices[14],
            vec![
                Point3::new(0.657_924_107_450_970_3, -0.140_260_766_578_210_29, 0.0),
                Point3::new(0.660_816_092_824_172_42, -0.141_706_731_684_443_81, 0.0),
            ],
        ),
        builder::line(&vertices[14], &vertices[15]),
        builder::bezier(
            &vertices[15],
            &vertices[16],
            vec![
                Point3::new(0.788_063_007_961_989_47, -0.137_368_781_204_314_95, 0.0),
                Point3::new(0.832_888_588_186_142_53, -0.088_205_222_922_089_099, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[16],
            &vertices[17],
            vec![
                Point3::new(0.832_888_588_186_142_53, 0.033_257_693_890_688_778, 0.0),
                Point3::new(0.782_279_037_216_278_01, 0.083_867_244_860_552_859, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[17],
            &vertices[18],
            vec![
                Point3::new(0.715_763_649_433_513_12, 0.083_867_244_860_552_859, 0.0),
                Point3::new(0.712_871_664_060_309_22, 0.083_867_244_860_552_859, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[18],
            &vertices[19],
            vec![
                Point3::new(0.696_965_827_248_102_96, 0.185_086_346_800_281_02, 0.0),
                Point3::new(0.610_206_597_014_346_65, 0.264_615_641_182_091_47, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[19],
            &vertices[20],
            vec![
                Point3::new(0.414_998_328_986_142_97, 0.264_615_641_182_091_47, 0.0),
                Point3::new(0.339_806_985_084_464_05, 0.206_776_154_359_586_96, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[20],
            &vertices[21],
            vec![
                Point3::new(0.290_643_454_381_566_8, 0.138_814_829_050_605_94, 0.0),
                Point3::new(0.263_169_703_656_569, 0.147_490_757_589_500_81, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[21],
            &vertices[22],
            vec![
                Point3::new(0.156_166_658_549_760_75, 0.147_490_757_589_500_81, 0.0),
                Point3::new(0.091_097_235_873_924_376, 0.082_421_334_914_356_77, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[22],
            &vertices[23],
            vec![
                Point3::new(0.091_097_235_873_924_376, -0.056_393_438_977_597_299, 0.0),
                Point3::new(0.127_246_915_138_510_72, -0.107_002_989_947_461_38, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[23],
            &vertices[24],
            vec![
                Point3::new(0.198_100_280_980_732_18, -0.075_191_261_161_620_56, 0.0),
                Point3::new(0.251_601_789_743_779_23, -0.034_703_631_418_292_247, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[24],
            &vertices[25],
            vec![
                Point3::new(0.357_158_869_743_658_51, -0.034_703_631_418_292_247, 0.0),
                Point3::new(0.396_200_534_380_751_98, -0.053_501_453_603_701_954, 0.0),
            ],
        ),
        builder::line(&vertices[25], &vertices[26]),
        builder::line(&vertices[26], &vertices[27]),
        builder::line(&vertices[27], &vertices[28]),
        builder::bezier(
            &vertices[28],
            &vertices[29],
            vec![
                Point3::new(0.458_377_944_104_060_74, -0.172_072_440_202_621_91, 0.0),
                Point3::new(0.458_377_944_104_060_74, -0.176_410_390_682_750_77, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[29],
            &vertices[30],
            vec![
                Point3::new(0.458_377_944_104_060_74, -0.260_277_635_544_693_63, 0.0),
                Point3::new(0.393_308_521_427_530_7, -0.325_347_058_219_835_89, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[30],
            &vertices[31],
            vec![
                Point3::new(0.250_155_769_476_811_51, -0.325_347_058_219_835_89, 0.0),
                Point3::new(0.195_208_268_026_817_23, -0.284_859_428_476_509_36, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[31],
            &vertices[32],
            vec![
                Point3::new(0.131_584_838_037_928_53, -0.215_452_055_319_851_79, 0.0),
                Point3::new(0.092_543_173_400_141_399, -0.192_316_282_655_692_56, 0.0),
            ],
        ),
        builder::bezier(
            &vertices[32],
            &vertices[0],
            vec![
                Point3::new(0.021_689_807_557_919_494, -0.114_233_008_540_155_72, 0.0),
                Point3::new(0.0, -0.057_839_486_823_890_951, 0.0),
            ],
        ),
    ]
    .into();
    let feature = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![wire],
        Vector3::new(0.0, 0.0, 0.010_010_000_000_000_008),
    )?;
    let feature = builder::transformed(
        &feature,
        Matrix4::from_translation(Vector3::new(
            2.811_769_740_903_599_3,
            4.551_081_467_681_284_7,
            0.69999,
        )),
    );
    let result = monstertruck_solid::or(
        &host,
        &feature,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "exact glyph union must stay consistent"
    );
    let stats =
        assert_union_matches_operand_occupancy("exact glyph union", &host, &feature, &result)?;
    anyhow::ensure!(
        stats.lhs_only > 0 && stats.rhs_only > 0,
        "exact glyph oracle must see retained host material and feature-only material: {stats:?}"
    );

    // Exact sequential-feature regression from step-redox body #7493.
    // The final holed boss produces a valid intersection branch plus an
    // isolated one-point mesh contact. The point contact must not turn the
    // entire surface/surface intersection into a Boolean failure.
    let middle_boss_wire_0_vertices = builder::vertices([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 0.026_305_875_281_948_055, 0.0),
        Point3::new(0.041_902_244_027_644_64, 0.012_269_143_412_419_58, 0.0),
        Point3::new(0.071_951_247_808_926_59, 0.031_920_568_030_592_73, 0.0),
        Point3::new(0.065_400_772_935_969_8, 0.045_749_348_317_095_87, 0.0),
        Point3::new(0.038_730_982_383_031_076, 0.058_746_322_271_497_675, 0.0),
        Point3::new(0.007_382_281_205_754_459_6, 0.077_981_843_723_619_27, 0.0),
        Point3::new(0.000_155_963_687_271_665_2, 0.100_960_493_674_381_09, 0.0),
        Point3::new(0.016_480_162_973_559_587, 0.131_945_279_579_968_93, 0.0),
        Point3::new(0.056_718_794_334_911_67, 0.143_486_592_451_799_84, 0.0),
        Point3::new(0.091_134_781_365_292_74, 0.137_040_093_369_659_4, 0.0),
        Point3::new(0.091_134_781_365_291_85, 0.112_293_854_961_796_67, 0.0),
        Point3::new(0.054_223_375_335_825_885, 0.122_795_409_917_104_69, 0.0),
        Point3::new(0.034_156_047_550_903_956, 0.117_388_668_751_484_46, 0.0),
        Point3::new(0.026_409_851_074_157_942, 0.103_247_961_090_438_88, 0.0),
        Point3::new(0.031_972_555_926_355_284, 0.089_731_108_178_473_74, 0.0),
        Point3::new(0.056_718_794_334_911_67, 0.077_254_013_181_642_38, 0.0),
        Point3::new(0.089_575_144_490_517_29, 0.058_434_394_896_961_45, 0.0),
        Point3::new(0.098_101_159_404_301_97, 0.034_415_987_029_679_41, 0.0),
        Point3::new(0.081_724_972_222_258_61, 0.003_015_297_956_648_233, 0.0),
        Point3::new(0.039_406_825_028_559_744, -0.008_526_014_913_793_567, 0.0),
    ]);
    let middle_boss_wire_0: Wire = vec![
        builder::line(
            &middle_boss_wire_0_vertices[0],
            &middle_boss_wire_0_vertices[1],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[1],
            &middle_boss_wire_0_vertices[2],
            vec![
                Point3::new(0.012_996_973_953_709_023, 0.016_948_054_036_054_927, 0.0),
                Point3::new(0.026_929_730_032_414_056, 0.012_269_143_412_419_58, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[2],
            &middle_boss_wire_0_vertices[3],
            vec![
                Point3::new(0.061_917_583_916_812_01, 0.012_269_143_412_419_58, 0.0),
                Point3::new(0.071_951_247_808_926_59, 0.018_819_618_284_681_816, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[3],
            &middle_boss_wire_0_vertices[4],
            vec![
                Point3::new(0.071_951_247_808_926_59, 0.037_535_260_779_240_076, 0.0),
                Point3::new(0.069_767_756_185_068_92, 0.042_110_195_609_980_75, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[4],
            &middle_boss_wire_0_vertices[5],
            vec![
                Point3::new(0.061_033_789_687_562_57, 0.049_388_501_024_217_21, 0.0),
                Point3::new(0.052_143_859_503_478_22, 0.053_755_484_273_317_22, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[5],
            &middle_boss_wire_0_vertices[6],
            vec![
                Point3::new(0.022_666_722_575_524_823, 0.065_192_821_352_250_8, 0.0),
                Point3::new(0.012_165_167_620_908_69, 0.071_639_320_434_382_37, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[6],
            &middle_boss_wire_0_vertices[7],
            vec![
                Point3::new(0.002_547_406_894_849_224_6, 0.084_324_367_012_855_28, 0.0),
                Point3::new(0.000_155_963_687_271_665_2, 0.092_018_575_593_154_85, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[7],
            &middle_boss_wire_0_vertices[8],
            vec![
                Point3::new(0.000_155_963_687_271_665_2, 0.113_853_491_835_879_34, 0.0),
                Point3::new(0.005_614_692_747_952_787_5, 0.124_147_095_208_161_14, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[8],
            &middle_boss_wire_0_vertices[9],
            vec![
                Point3::new(0.027_397_621_094_921_83, 0.139_639_488_161_649_62, 0.0),
                Point3::new(0.040_810_498_215_369_86, 0.143_486_592_451_799_84, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[9],
            &middle_boss_wire_0_vertices[10],
            vec![
                Point3::new(0.069_091_913_538_846_58, 0.143_486_592_451_799_84, 0.0),
                Point3::new(0.080_529_250_618_473_82, 0.141_407_076_618_758_5, 0.0),
            ],
        ),
        builder::line(
            &middle_boss_wire_0_vertices[10],
            &middle_boss_wire_0_vertices[11],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[11],
            &middle_boss_wire_0_vertices[12],
            vec![
                Point3::new(0.080_269_311_139_685_05, 0.119_260_233_001_498_68, 0.0),
                Point3::new(0.068_000_167_727_267_25, 0.122_795_409_917_104_69, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[12],
            &middle_boss_wire_0_vertices[13],
            vec![
                Point3::new(0.046_009_287_797_269_316, 0.122_795_409_917_104_69, 0.0),
                Point3::new(0.039_302_849_236_348_97, 0.121_027_821_458_607_58, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[13],
            &middle_boss_wire_0_vertices[14],
            vec![
                Point3::new(0.029_009_245_865_453_614, 0.113_853_491_835_879_34, 0.0),
                Point3::new(0.026_409_851_074_157_942, 0.109_070_605_420_726, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[14],
            &middle_boss_wire_0_vertices[15],
            vec![
                Point3::new(0.026_409_851_074_157_942, 0.097_425_316_758_767_09, 0.0),
                Point3::new(0.028_281_415_323_478_498, 0.092_954_357_718_157_08, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[15],
            &middle_boss_wire_0_vertices[16],
            vec![
                Point3::new(0.035_715_684_425_682_07, 0.086_403_882_845_895_73, 0.0),
                Point3::new(0.043_929_771_964_237_75, 0.082_244_851_179_822_83, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[16],
            &middle_boss_wire_0_vertices[17],
            vec![
                Point3::new(0.072_939_017_829_691_37, 0.071_223_417_266_941_7, 0.0),
                Point3::new(0.083_856_475_951_053_61, 0.064_880_893_977_705_69, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[17],
            &middle_boss_wire_0_vertices[18],
            vec![
                Point3::new(0.095_241_825_134_223_75, 0.051_987_895_816_208_33, 0.0),
                Point3::new(0.098_101_159_404_301_97, 0.043_981_759_859_986_09, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[18],
            &middle_boss_wire_0_vertices[19],
            vec![
                Point3::new(0.098_101_159_404_301_97, 0.021_107_085_700_740_49, 0.0),
                Point3::new(0.092_642_430_343_620_85, 0.010_605_530_746_819_802, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[19],
            &middle_boss_wire_0_vertices[20],
            vec![
                Point3::new(0.070_859_501_996_650_92, -0.004_678_910_623_643_34, 0.0),
                Point3::new(0.056_718_794_334_911_67, -0.008_526_014_913_793_567, 0.0),
            ],
        ),
        builder::bezier(
            &middle_boss_wire_0_vertices[20],
            &middle_boss_wire_0_vertices[0],
            vec![
                Point3::new(0.024_330_335_241_818_27, -0.008_526_014_913_793_567, 0.0),
                Point3::new(0.011_229_385_495_904_687, -0.005_614_692_748_644_678_5, 0.0),
            ],
        ),
    ]
    .into();
    let middle_boss = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![middle_boss_wire_0],
        Vector3::new(0.0, 0.0, 0.010_010_000_000_000_008),
    )?;
    let middle_boss = builder::transformed(
        &middle_boss,
        Matrix4::from_translation(Vector3::new(
            4.185_868_719_855_022,
            4.326_969_697_886_959,
            0.69999,
        )),
    );
    let holed_boss_wire_0_vertices = builder::vertices([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.048_192_779_421_128_76, 0.047_412_960_984_090_98, 0.0),
        Point3::new(0.091_238_757_156_810_73, 0.053_443_556_898_789_88, 0.0),
        Point3::new(0.061_813_608_125_303_79, 0.089_003_277_636_505_73, 0.0),
        Point3::new(0.014_192_695_557_494_694, 0.071_431_368_849_976_8, 0.0),
        Point3::new(0.014_192_695_557_494_694, 0.096_177_607_259_234_85, 0.0),
        Point3::new(0.064_205_051_332_880_46, 0.109_694_460_171_200_88, 0.0),
        Point3::new(0.116_712_826_106_657_45, 0.054_587_290_605_432_77, 0.0),
        Point3::new(0.116_712_826_106_657_45, -0.038_886_946_070_294_75, 0.0),
        Point3::new(0.091_238_757_156_809_85, -0.038_886_946_070_294_75, 0.0),
        Point3::new(0.091_238_757_156_809_85, -0.016_428_175_078_490_703, 0.0),
        Point3::new(0.090_562_914_511_282_07, -0.016_428_175_078_490_703, 0.0),
        Point3::new(0.046_061_275_693_025_65, -0.042_318_147_194_392_53, 0.0),
        Point3::new(0.012_477_094_996_139_47, -0.030_880_810_115_458_956, 0.0),
    ]);
    let holed_boss_wire_0: Wire = vec![
        builder::bezier(
            &holed_boss_wire_0_vertices[0],
            &holed_boss_wire_0_vertices[1],
            vec![
                Point3::new(0.0, 0.027_137_681_615_448_273, 0.0),
                Point3::new(0.016_064_259_807_507_142, 0.042_942_001_943_480_97, 0.0),
            ],
        ),
        builder::line(
            &holed_boss_wire_0_vertices[1],
            &holed_boss_wire_0_vertices[2],
        ),
        builder::bezier(
            &holed_boss_wire_0_vertices[2],
            &holed_boss_wire_0_vertices[3],
            vec![
                Point3::new(0.091_238_757_156_810_73, 0.077_150_037_390_132_38, 0.0),
                Point3::new(0.081_413_044_847_723_27, 0.089_003_277_636_505_73, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_0_vertices[3],
            &holed_boss_wire_0_vertices[4],
            vec![
                Point3::new(0.044_397_663_026_740_2, 0.089_003_277_636_505_73, 0.0),
                Point3::new(0.028_541_354_802_953_833, 0.083_076_657_513_323_94, 0.0),
            ],
        ),
        builder::line(
            &holed_boss_wire_0_vertices[4],
            &holed_boss_wire_0_vertices[5],
        ),
        builder::bezier(
            &holed_boss_wire_0_vertices[5],
            &holed_boss_wire_0_vertices[6],
            vec![
                Point3::new(0.028_593_342_698_707_502, 0.105_223_501_130_583_76, 0.0),
                Point3::new(0.045_281_457_255_987_87, 0.109_694_460_171_200_88, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_0_vertices[6],
            &holed_boss_wire_0_vertices[7],
            vec![
                Point3::new(0.099_192_905_216_578_53, 0.109_694_460_171_200_88, 0.0),
                Point3::new(0.116_712_826_106_657_45, 0.091_394_720_844_081_51, 0.0),
            ],
        ),
        builder::line(
            &holed_boss_wire_0_vertices[7],
            &holed_boss_wire_0_vertices[8],
        ),
        builder::line(
            &holed_boss_wire_0_vertices[8],
            &holed_boss_wire_0_vertices[9],
        ),
        builder::line(
            &holed_boss_wire_0_vertices[9],
            &holed_boss_wire_0_vertices[10],
        ),
        builder::line(
            &holed_boss_wire_0_vertices[10],
            &holed_boss_wire_0_vertices[11],
        ),
        builder::bezier(
            &holed_boss_wire_0_vertices[11],
            &holed_boss_wire_0_vertices[12],
            vec![
                Point3::new(0.080_529_250_619_161_27, -0.033_688_156_489_088_07, 0.0),
                Point3::new(0.065_660_712_415_446_02, -0.042_318_147_194_392_53, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_0_vertices[12],
            &holed_boss_wire_0_vertices[13],
            vec![
                Point3::new(0.031_972_555_927_049_84, -0.042_318_147_194_392_53, 0.0),
                Point3::new(0.020_795_158_326_205_154, -0.038_471_042_904_242_3, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_0_vertices[13],
            &holed_boss_wire_0_vertices[0],
            vec![
                Point3::new(0.004_159_031_665_380_12, -0.023_290_577_326_676_498, 0.0),
                Point3::new(0.0, -0.012_996_973_954_393_809, 0.0),
            ],
        ),
    ]
    .into();
    let holed_boss_wire_1_vertices = builder::vertices([
        Point3::new(0.025_837_984_220_832_055, 0.002_079_515_831_654_888, 0.0),
        Point3::new(0.033_220_265_426_588_29, -0.014_868_538_204_408_033, 0.0),
        Point3::new(0.052_663_738_461_744_1, -0.021_419_013_076_669_38, 0.0),
        Point3::new(0.080_321_299_035_448_49, -0.009_565_772_830_296_915, 0.0),
        Point3::new(0.091_238_757_156_809_85, 0.020_067_327_784_236_255, 0.0),
        Point3::new(0.091_238_757_156_809_85, 0.034_000_083_863_633_18, 0.0),
        Point3::new(0.057_238_673_293_176_67, 0.029_425_149_031_508_724, 0.0),
        Point3::new(0.032_596_410_676_823_06, 0.020_483_230_950_289_588, 0.0),
    ]);
    let holed_boss_wire_1: Wire = vec![
        builder::bezier(
            &holed_boss_wire_1_vertices[0],
            &holed_boss_wire_1_vertices[1],
            vec![
                Point3::new(0.025_837_984_220_832_055, -0.004_886_862_206_661_568_6, 0.0),
                Point3::new(0.028_281_415_324_172_166, -0.010_501_554_955_308_023, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_1_vertices[1],
            &holed_boss_wire_1_vertices[2],
            vec![
                Point3::new(0.038_107_127_633_258_74, -0.019_235_521_452_119_82, 0.0),
                Point3::new(0.044_605_614_609_766_42, -0.021_419_013_076_669_38, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_1_vertices[2],
            &holed_boss_wire_1_vertices[3],
            vec![
                Point3::new(0.063_841_136_061_888_02, -0.021_419_013_076_669_38, 0.0),
                Point3::new(0.073_094_981_516_956_81, -0.017_467_932_995_010_926, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_1_vertices[3],
            &holed_boss_wire_1_vertices[4],
            vec![
                Point3::new(0.087_599_604_449_687_62, -0.001_767_588_458_494_451_2, 0.0),
                Point3::new(0.091_238_757_156_810_73, 0.008_110_111_746_353_788, 0.0),
            ],
        ),
        builder::line(
            &holed_boss_wire_1_vertices[4],
            &holed_boss_wire_1_vertices[5],
        ),
        builder::line(
            &holed_boss_wire_1_vertices[5],
            &holed_boss_wire_1_vertices[6],
        ),
        builder::bezier(
            &holed_boss_wire_1_vertices[6],
            &holed_boss_wire_1_vertices[7],
            vec![
                Point3::new(0.045_333_445_151_742_424, 0.027_761_536_364_526_94, 0.0),
                Point3::new(0.037_119_357_612_493_964, 0.024_850_214_199_381_604, 0.0),
            ],
        ),
        builder::bezier(
            &holed_boss_wire_1_vertices[7],
            &holed_boss_wire_1_vertices[0],
            vec![
                Point3::new(0.028_125_451_636_205_945, 0.016_116_247_702_576_914, 0.0),
                Point3::new(0.025_837_984_220_832_055, 0.009_981_675_996_360_018, 0.0),
            ],
        ),
    ]
    .into();
    let holed_boss = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![holed_boss_wire_0, holed_boss_wire_1],
        Vector3::new(0.0, 0.0, 0.010_010_000_000_000_008),
    )?;
    let holed_boss = builder::transformed(
        &holed_boss,
        Matrix4::from_translation(Vector3::new(
            4.034_635_930_926_474,
            4.360_761_830_167_558,
            0.69999,
        )),
    );
    // A disjoint thin boss can cross several already-partitioned coplanar host
    // faces. The pairwise SSI segments must share their common endpoint even
    // when independently solved adjacent face pairs differ by a few tolerances.
    let with_holed_boss_only = monstertruck_solid::or(
        &result,
        &holed_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    let rectilinear_vertices = builder::vertices([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.109_382_532_796_656_22, 0.0, 0.0),
        Point3::new(0.109_382_532_796_656_22, 0.023_186_601_533_788_043, 0.0),
        Point3::new(0.026_253_887_386_892_494, 0.023_186_601_533_788_043, 0.0),
        Point3::new(0.026_253_887_386_892_494, 0.091_602_672_427_100_63, 0.0),
        Point3::new(0.098_984_953_633_549_64, 0.091_602_672_427_100_63, 0.0),
        Point3::new(0.098_984_953_633_549_64, 0.114_893_249_752_396_9, 0.0),
        Point3::new(0.026_253_887_386_892_494, 0.114_893_249_752_396_9, 0.0),
        Point3::new(0.026_253_887_386_892_494, 0.179_982_095_314_525_03, 0.0),
        Point3::new(0.104_755_610_068_775_43, 0.179_982_095_314_525_03, 0.0),
        Point3::new(0.104_755_610_068_775_43, 0.203_376_648_431_333_96, 0.0),
        Point3::new(0.0, 0.203_376_648_431_333_96, 0.0),
    ]);
    let rectilinear_wire: Wire = vec![
        builder::line(&rectilinear_vertices[0], &rectilinear_vertices[1]),
        builder::line(&rectilinear_vertices[1], &rectilinear_vertices[2]),
        builder::line(&rectilinear_vertices[2], &rectilinear_vertices[3]),
        builder::line(&rectilinear_vertices[3], &rectilinear_vertices[4]),
        builder::line(&rectilinear_vertices[4], &rectilinear_vertices[5]),
        builder::line(&rectilinear_vertices[5], &rectilinear_vertices[6]),
        builder::line(&rectilinear_vertices[6], &rectilinear_vertices[7]),
        builder::line(&rectilinear_vertices[7], &rectilinear_vertices[8]),
        builder::line(&rectilinear_vertices[8], &rectilinear_vertices[9]),
        builder::line(&rectilinear_vertices[9], &rectilinear_vertices[10]),
        builder::line(&rectilinear_vertices[10], &rectilinear_vertices[11]),
        builder::line(&rectilinear_vertices[11], &rectilinear_vertices[0]),
    ]
    .into();
    let rectilinear_boss = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rectilinear_wire],
        Vector3::new(0.0, 0.0, 0.010_010_000_000_000_008),
    )?;
    let rectilinear_boss = builder::transformed(
        &rectilinear_boss,
        Matrix4::from_translation(Vector3::new(
            3.900_871_074_992_246,
            4.321_874_884_097_263,
            0.69999,
        )),
    );
    let with_rectilinear_boss = monstertruck_solid::or(
        &with_holed_boss_only,
        &rectilinear_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        with_rectilinear_boss.is_geometric_consistent(),
        "exact glyph + holed boss + rectilinear boss must stay consistent"
    );

    let with_middle_boss = monstertruck_solid::or(
        &result,
        &middle_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    let with_middle_rect = monstertruck_solid::or(
        &with_middle_boss,
        &rectilinear_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        with_middle_rect.is_geometric_consistent(),
        "exact glyph + middle boss + rectilinear boss must stay consistent"
    );
    let with_holed_boss = monstertruck_solid::or(
        &with_middle_boss,
        &holed_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        with_holed_boss.is_geometric_consistent(),
        "exact glyph + middle boss + holed boss must stay consistent"
    );
    let with_middle_holed_rect = monstertruck_solid::or(
        &with_holed_boss,
        &rectilinear_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        with_middle_holed_rect.is_geometric_consistent(),
        "exact glyph + middle boss + holed boss + rectilinear boss must stay consistent"
    );

    let curved_boss_vertices = builder::vertices([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.029_373_161_135_745_285, 0.079_021_601_640_144_823, 0.0),
        Point3::new(0.104_079_767_423_240_1, 0.108_966_629_630_603_33, 0.0),
        Point3::new(0.152_272_546_845_058_09, 0.100_648_566_299_842_2, 0.0),
        Point3::new(0.152_272_546_845_058_09, 0.073_198_957_309_858_592, 0.0),
        Point3::new(0.104_339_706_902_713_66, 0.085_260_149_137_866_392, 0.0),
        Point3::new(0.048_920_609_963_103_878, 0.062_697_402_354_548_792, 0.0),
        Point3::new(0.027_553_584_782_880_947, 0.001_559_636_875_471_781_5, 0.0),
        Point3::new(0.047_516_936_775_598_317, -0.056_458_854_855_436_336, 0.0),
        Point3::new(0.099_764_772_070_589_203, -0.077_877_867_932_110_156, 0.0),
        Point3::new(0.152_272_546_845_058_09, -0.064_257_039_227_245_905, 0.0),
        Point3::new(0.152_272_546_845_058_09, -0.089_419_180_802_552_845, 0.0),
        Point3::new(0.095_969_655_676_199_75, -0.101_272_421_048_920_87, 0.0),
        Point3::new(0.026_097_923_699_613_723, -0.073_510_884_683_011_035, 0.0),
    ]);
    let curved_boss_wire: Wire = vec![
        builder::bezier(
            &curved_boss_vertices[0],
            &curved_boss_vertices[1],
            vec![
                Point3::new(0.0, 0.032_752_374_364_088_51, 0.0),
                Point3::new(0.009_773_724_413_324_913_5, 0.059_058_249_647_427_452, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[1],
            &curved_boss_vertices[2],
            vec![
                Point3::new(0.048_972_597_858_857_547, 0.098_984_953_634_245_088, 0.0),
                Point3::new(0.073_874_799_954_686_488, 0.108_966_629_630_603_33, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[2],
            &curved_boss_vertices[3],
            vec![
                Point3::new(0.123_523_240_458_387_03, 0.108_966_629_630_603_33, 0.0),
                Point3::new(0.139_587_500_265_893_28, 0.106_159_283_256_973_32, 0.0),
            ],
        ),
        builder::line(&curved_boss_vertices[3], &curved_boss_vertices[4]),
        builder::bezier(
            &curved_boss_vertices[4],
            &curved_boss_vertices[5],
            vec![
                Point3::new(0.137_715_936_016_581_61, 0.081_309_069_056_206_162, 0.0),
                Point3::new(0.121_755_652_000_583_58, 0.085_260_149_137_866_392, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[5],
            &curved_boss_vertices[6],
            vec![
                Point3::new(0.081_672_984_327_188_836, 0.085_260_149_137_866_392, 0.0),
                Point3::new(0.063_217_281_312_114_793, 0.077_773_892_140_598_377, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[6],
            &curved_boss_vertices[7],
            vec![
                Point3::new(0.034_675_926_509_162_736, 0.047_516_936_775_600_094, 0.0),
                Point3::new(0.027_553_584_782_880_947, 0.027_137_681_616_831_166, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[7],
            &curved_boss_vertices[8],
            vec![
                Point3::new(0.027_553_584_782_880_947, -0.022_770_698_366_343_822, 0.0),
                Point3::new(0.034_208_035_446_659_402, -0.042_110_195_609_979_861, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[8],
            &curved_boss_vertices[9],
            vec![
                Point3::new(0.060_825_838_104_538_121, -0.070_703_538_309_381_919, 0.0),
                Point3::new(0.078_241_783_203_100_823, -0.077_877_867_932_110_156, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[9],
            &curved_boss_vertices[10],
            vec![
                Point3::new(0.119_884_087_751_271_91, -0.077_877_867_932_110_156, 0.0),
                Point3::new(0.137_404_008_641_343_72, -0.073_302_933_099_984_813, 0.0),
            ],
        ),
        builder::line(&curved_boss_vertices[10], &curved_boss_vertices[11]),
        builder::bezier(
            &curved_boss_vertices[11],
            &curved_boss_vertices[12],
            vec![
                Point3::new(0.137_300_032_849_835_5, -0.097_321_340_967_260_639, 0.0),
                Point3::new(0.118_532_402_460_207_46, -0.101_272_421_048_920_87, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[12],
            &curved_boss_vertices[13],
            vec![
                Point3::new(0.066_804_446_123_474_47, -0.101_272_421_048_920_87, 0.0),
                Point3::new(0.043_513_868_798_178_201, -0.092_018_575_593_155_738, 0.0),
            ],
        ),
        builder::bezier(
            &curved_boss_vertices[13],
            &curved_boss_vertices[0],
            vec![
                Point3::new(0.008_681_978_601_050_133_2, -0.055_003_193_772_865_444, 0.0),
                Point3::new(0.0, -0.030_464_906_948_025_394, 0.0),
            ],
        ),
    ]
    .into();
    let curved_boss = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![curved_boss_wire],
        Vector3::new(0.0, 0.0, 0.010_010_000_000_000_008),
    )?;
    let curved_boss = builder::transformed(
        &curved_boss,
        Matrix4::from_translation(Vector3::new(
            4.016_440_167_390_873_8,
            4.742_352_985_454_922_5,
            0.69999,
        )),
    );
    let before_curved_boss = result;
    let result = monstertruck_solid::or(
        &before_curved_boss,
        &curved_boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "curved second boss union must stay consistent"
    );
    let stats = assert_union_matches_operand_occupancy(
        "curved second boss union",
        &before_curved_boss,
        &curved_boss,
        &result,
    )?;
    anyhow::ensure!(
        stats.lhs_only > 0 && stats.rhs_only > 0,
        "curved second boss must preserve old material and add new material: {stats:?}"
    );

    let boss_vertices = builder::vertices([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.107_251_029_068_554_88, 0.0, 0.0),
        Point3::new(0.107_251_029_068_554_88, 0.023_186_601_533_782_714, 0.0),
        Point3::new(0.026_253_887_386_892_494, 0.023_186_601_533_782_714, 0.0),
        Point3::new(0.026_253_887_386_892_494, 0.203_376_648_431_333_96, 0.0),
        Point3::new(0.0, 0.203_376_648_431_333_96, 0.0),
    ]);
    let boss_wire: Wire = vec![
        builder::line(&boss_vertices[0], &boss_vertices[1]),
        builder::line(&boss_vertices[1], &boss_vertices[2]),
        builder::line(&boss_vertices[2], &boss_vertices[3]),
        builder::line(&boss_vertices[3], &boss_vertices[4]),
        builder::line(&boss_vertices[4], &boss_vertices[5]),
        builder::line(&boss_vertices[5], &boss_vertices[0]),
    ]
    .into();
    let boss = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![boss_wire],
        Vector3::new(0.0, 0.0, 0.010_010_000_000_000_008),
    )?;
    let boss = builder::transformed(
        &boss,
        Matrix4::from_translation(Vector3::new(
            3.900_871_074_992_246,
            4.644_511_765_530_097,
            0.69999,
        )),
    );
    let before_boss = result;
    let result = monstertruck_solid::or(
        &before_boss,
        &boss,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "second disjoint boss union must stay consistent"
    );
    let stats = assert_union_matches_operand_occupancy(
        "second disjoint boss union",
        &before_boss,
        &boss,
        &result,
    )?;
    anyhow::ensure!(
        stats.lhs_only > 0 && stats.rhs_only > 0,
        "second boss must preserve existing material and add its own material: {stats:?}"
    );
    Ok(())
}
