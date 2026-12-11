//! Unit tests for the parent module.
//!
//! Split out of the module file so the source stays readable; the module
//! path is unchanged.

use super::super::charted::TrimChart;
use super::*;
use monstertruck_core::tolerance::KERNEL_EPSILON;
use monstertruck_geometry::prelude::{
    Invertible, Line, Matrix4, ParameterCurve, ParameterDivision2D, ParametricSurface,
    ParametricSurface3D, Plane, Point2, Point3, Processor, RevolutionSurface, SearchParameter,
    Vector3,
};
use std::f64::consts::{FRAC_PI_2, TAU};

fn trim_line(surface: Plane, front: Point2, back: Point2) -> ParameterCurve<Line<Point2>, Plane> {
    ParameterCurve::new(Line(front, back), surface)
}

#[test]
fn normalize_axis_preserves_far_nonperiodic_values() {
    assert_eq!(
        PolyBoundaryPiece::normalize_axis(68.0, None, None, Some((0.0, 1.0))),
        Some(68.0),
    );
    assert_eq!(
        PolyBoundaryPiece::normalize_axis(
            KERNEL_EPSILON.mul_add(0.5, 1.0),
            None,
            None,
            Some((0.0, 1.0)),
        ),
        Some(1.0),
    );
}

#[test]
fn face_local_trim_orientation_is_not_reversed_by_edge_orientation() {
    let surface = Plane::xy();
    let trims = [
        trim_line(surface, Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)),
        trim_line(surface, Point2::new(1.0, 0.0), Point2::new(1.0, 1.0)),
        trim_line(surface, Point2::new(1.0, 1.0), Point2::new(0.0, 1.0)),
        trim_line(surface, Point2::new(0.0, 1.0), Point2::new(0.0, 0.0)),
    ];
    let edges = [
        Line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        Line(Point3::new(1.0, 1.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        Line(Point3::new(1.0, 1.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        Line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
    ];
    let wire = [
        (true, Some(&trims[0]), &edges[0]),
        (false, Some(&trims[1]), &edges[1]),
        (true, Some(&trims[2]), &edges[2]),
        (false, Some(&trims[3]), &edges[3]),
    ];

    let piece = PolyBoundaryPiece::try_new_from_trimmed(&surface, wire.into_iter(), KERNEL_EPSILON)
        .expect("face-local trims should build a boundary");
    let uvs = piece
        .0
        .iter()
        .map(|point| (point.x, point.y))
        .collect::<Vec<_>>();

    assert_eq!(
        uvs,
        vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]
    );
}

#[test]
fn shared_samples_survive_projected_trims_without_authored_pcurves() {
    let surface = Plane::xy();
    let uv = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    // The topological edge chain is slightly offset from the face carrier,
    // but every shared point remains within the requested chord allowance.
    let shared = uv.map(|p| Point3::new(p.x, p.y, 1e-5));
    let curves = [
        trim_line(surface, uv[0], uv[1]),
        trim_line(surface, uv[2], uv[1]),
        trim_line(surface, uv[2], uv[3]),
        trim_line(surface, uv[0], uv[3]),
    ];
    let wire = (0..4).map(|i| {
        (
            i % 2 == 0,
            None::<&ParameterCurve<Line<Point2>, Plane>>,
            &curves[i],
            monstertruck_mesh::PolylineCurve(vec![shared[i], shared[(i + 1) % 4]]),
        )
    });
    let search = |surface: &Plane, point: Point3, hint| surface.search_parameter(point, hint, 100);
    let piece = PolyBoundaryPiece::try_new_from_aligned_trimmed(&surface, wire, &search, 1e-3)
        .expect("shared trim chain fits the face within tolerance");
    assert!(piece.is_cdt_compatible());
    let emitted = piece
        .0
        .iter()
        .map(|sample| sample.point)
        .collect::<Vec<_>>();
    assert_eq!(emitted, [shared.as_slice(), &shared[..1]].concat());
    for (sample, expected_uv) in piece.0.iter().zip(uv.into_iter().chain([uv[0]])) {
        assert!(sample.uv.near(&expected_uv));
    }
}

#[test]
fn exact_trim_orientation_is_aligned_to_oriented_edge_endpoints() {
    let surface = Plane::xy();
    let trim = trim_line(surface, Point2::new(0.0, 0.0), Point2::new(1.0, 0.0));
    let edge = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0));
    let wire = [(true, Some(&trim), &edge)];

    let piece = PolyBoundaryPiece::try_new_from_trimmed(&surface, wire.into_iter(), KERNEL_EPSILON)
        .expect("exact trim should build a boundary");
    let uvs = piece
        .0
        .iter()
        .map(|point| (point.x, point.y))
        .collect::<Vec<_>>();

    assert_eq!(uvs[0], (1.0, 0.0));
    assert_eq!(uvs[1], (0.0, 0.0));
}

#[test]
fn closed_exact_trim_orientation_is_not_endpoint_aligned() {
    let surface = Plane::xy();
    let trim = trim_line(surface, Point2::new(0.0, 0.0), Point2::new(1.0, 0.0));
    let edge = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let wire = [(true, Some(&trim), &edge)];

    let piece = PolyBoundaryPiece::try_new_from_trimmed(&surface, wire.into_iter(), KERNEL_EPSILON)
        .expect("closed exact trim should build a boundary");
    let uvs = piece
        .0
        .iter()
        .map(|point| (point.x, point.y))
        .collect::<Vec<_>>();

    assert_eq!(uvs[0], (0.0, 0.0));
    assert_eq!(uvs[1], (1.0, 0.0));
}

#[test]
fn aligned_exact_projects_periodic_edge_samples_before_resampling() {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
    let half_span = FRAC_PI_2 / 3.0;
    let boundary = Some(vec![
        Point2::new(0.0, TAU - half_span),
        Point2::new(0.0, half_span),
    ]);
    let polyline = (0..=4)
        .map(|index| {
            let angle = -half_span + half_span * f64::from(index) / 2.0;
            surface.evaluate(0.0, angle)
        })
        .collect::<PolylineCurve>();
    let piece = PolyBoundaryPiece::try_new_from_aligned_exact(
        &surface,
        [(boundary, polyline)].into_iter(),
        &|_: &RevolutionSurface<Line<Point3>>, point: Point3, _| {
            let angle = point.y.atan2(point.x);
            Some((point.z, angle))
        },
    )
    .expect("periodic edge samples should project onto the surface");
    let span = piece
        .0
        .iter()
        .map(|point| point.y)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), value| {
            (min.min(value), max.max(value))
        });

    assert!(span.1 - span.0 <= 2.0f64.mul_add(half_span, KERNEL_EPSILON));
}

#[test]
fn full_period_cone_loop_closes_to_singular_side() {
    let profile = Line(Point3::new(2.5, 0.0, 0.0), Point3::new(3.5, 0.0, 1.0));
    let mut surface: Processor<_, Matrix4> = Processor::new(RevolutionSurface::by_revolution(
        profile,
        Point3::origin(),
        Vector3::unit_z(),
    ));
    surface.invert();
    let ring = PolyBoundaryPiece(
        (0..=16)
            .map(|index| Point2::new(TAU * f64::from(index) / 16.0, 0.0))
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    );
    let boundary = PolyBoundary::new(vec![ring], &surface, 0.01);

    assert!(
        boundary.uv_min().y <= -2.5 + KERNEL_EPSILON,
        "expected cone cap to include the apex side, got {:?}..{:?}",
        boundary.uv_min(),
        boundary.uv_max(),
    );
    assert!(
        boundary.uv_max().y <= KERNEL_EPSILON,
        "expected cone cap to end at the trim ring, got {:?}..{:?}",
        boundary.uv_min(),
        boundary.uv_max(),
    );
}

#[test]
fn full_period_ring_pair_uses_shared_periodic_seam() {
    let profile = Line(Point3::new(2.5, 0.0, 0.0), Point3::new(2.5, 0.0, 1.0));
    let mut surface: Processor<_, Matrix4> = Processor::new(RevolutionSurface::by_revolution(
        profile,
        Point3::origin(),
        Vector3::unit_z(),
    ));
    surface.invert();
    let ring = |v: f64, samples: &[f64]| {
        PolyBoundaryPiece(
            samples
                .iter()
                .map(|u| Point2::new(*u, v))
                .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
                .collect(),
        )
    };
    let ring0_samples = [
        3.0 * FRAC_PI_2,
        4.0,
        3.0,
        2.0,
        1.0,
        0.0,
        -0.8,
        -1.4,
        3.0f64.mul_add(FRAC_PI_2, -TAU),
    ];
    let ring1_samples = [0.0, -0.3, -0.9, -1.8, -2.7, -4.1, -5.4, -TAU];
    let original_points = ring0_samples
        .iter()
        .map(|u| surface.evaluate(*u, 0.25))
        .chain(ring1_samples.iter().map(|u| surface.evaluate(*u, 0.75)))
        .collect::<Vec<_>>();
    let boundary = PolyBoundary::new(
        vec![ring(0.25, &ring0_samples), ring(0.75, &ring1_samples)],
        &surface,
        0.01,
    );
    let span = boundary.uv_max().x - boundary.uv_min().x;

    assert!(
        span <= TAU + KERNEL_EPSILON,
        "expected full-period rings to share a seam, got {:?}..{:?}",
        boundary.uv_min(),
        boundary.uv_max(),
    );
    assert!(original_points.iter().all(|point| {
        boundary
            .loops()
            .iter()
            .flatten()
            .any(|boundary_point| boundary_point.point.distance(*point) <= KERNEL_EPSILON)
    }));
}

#[test]
fn cdt_insertion_splits_duplicate_seam_chords_through_existing_vertices() {
    const LOOP_POINT_BITS: &[(u64, u64)] = &[
        (4_614_256_656_552_045_848, 4_585_802_930_648_964_187),
        (4_614_138_752_589_512_040, 4_585_802_930_648_964_187),
        (4_614_020_848_626_978_228, 4_585_802_930_648_964_187),
        (4_613_785_040_701_910_618, 4_585_802_930_648_964_187),
        (4_613_549_232_776_843_003, 4_585_802_930_648_964_188),
        (4_613_313_424_851_775_388, 4_585_802_930_648_964_188),
        (4_613_077_616_926_707_775, 4_585_802_930_648_964_188),
        (4_612_841_809_001_640_160, 4_585_802_930_648_964_188),
        (4_612_606_001_076_572_546, 4_585_802_930_648_964_188),
        (4_612_370_193_151_504_928, 4_585_802_930_648_964_188),
        (4_612_134_385_226_437_316, 4_585_802_930_648_964_188),
        (4_611_898_577_301_369_703, 4_585_802_930_648_964_189),
        (4_611_639_520_325_216_272, 4_585_802_930_648_964_189),
        (4_611_167_904_475_081_038, 4_585_802_930_648_964_189),
        (4_610_696_288_624_945_807, 4_585_802_930_648_964_189),
        (4_610_224_672_774_810_583, 4_585_802_930_648_964_189),
        (4_609_753_056_924_675_350, 4_585_802_930_648_964_190),
        (4_609_517_248_999_607_734, 4_585_802_930_648_964_190),
        (4_609_281_441_074_540_120, 4_585_802_930_648_964_190),
        (4_608_809_825_224_404_895, 4_585_802_930_648_964_190),
        (4_608_338_209_374_269_663, 4_585_802_930_648_964_190),
        (4_607_866_593_524_134_430, 4_585_802_930_648_964_190),
        (4_607_394_977_673_999_207, 4_585_802_930_648_964_190),
        (4_606_664_304_847_710_542, 4_585_802_930_648_964_191),
        (4_605_721_073_147_440_095, 4_585_802_930_648_964_191),
        (4_604_777_841_447_169_628, 4_585_802_930_648_964_191),
        (4_603_834_609_746_899_166, 4_585_802_930_648_964_191),
        (4_602_891_378_046_628_704, 4_585_802_930_648_964_191),
        (4_601_217_473_520_069_596, 4_585_802_930_648_964_191),
        (4_599_331_010_119_528_668, 4_585_802_930_648_964_192),
        (4_596_713_873_892_699_142, 4_585_802_930_648_964_192),
        (4_592_210_274_265_328_630, 4_585_802_930_648_964_192),
        (0, 4_585_802_930_648_964_182),
        (4_614_256_656_552_045_848, 4_591_506_709_037_279_728),
        (4_592_210_274_265_328_640, 4_591_506_709_037_279_728),
        (4_596_713_873_892_699_136, 4_591_506_709_037_279_728),
        (4_599_331_010_119_528_672, 4_591_506_709_037_279_728),
        (4_601_217_473_520_069_600, 4_591_506_709_037_279_728),
        (4_602_891_378_046_628_704, 4_591_506_709_037_279_728),
        (4_603_834_609_746_899_168, 4_591_506_709_037_279_728),
        (4_604_777_841_447_169_628, 4_591_506_709_037_279_728),
        (4_605_721_073_147_440_096, 4_591_506_709_037_279_729),
        (4_606_664_304_847_710_544, 4_591_506_709_037_279_729),
        (4_607_394_977_673_999_208, 4_591_506_709_037_279_729),
        (4_607_866_593_524_134_430, 4_591_506_709_037_279_729),
        (4_608_338_209_374_269_663, 4_591_506_709_037_279_729),
        (4_608_809_825_224_404_895, 4_591_506_709_037_279_729),
        (4_609_281_441_074_540_120, 4_591_506_709_037_279_729),
        (4_609_517_248_999_607_735, 4_591_506_709_037_279_729),
        (4_609_753_056_924_675_350, 4_591_506_709_037_279_729),
        (4_610_224_672_774_810_584, 4_591_506_709_037_279_729),
        (4_610_696_288_624_945_807, 4_591_506_709_037_279_729),
        (4_611_167_904_475_081_040, 4_591_506_709_037_279_729),
        (4_611_639_520_325_216_270, 4_591_506_709_037_279_729),
        (4_611_898_577_301_369_703, 4_591_506_709_037_279_729),
        (4_612_134_385_226_437_316, 4_591_506_709_037_279_729),
        (4_612_370_193_151_504_928, 4_591_506_709_037_279_729),
        (4_612_606_001_076_572_547, 4_591_506_709_037_279_730),
        (4_612_841_809_001_640_160, 4_591_506_709_037_279_730),
        (4_613_077_616_926_707_775, 4_591_506_709_037_279_730),
        (4_613_313_424_851_775_388, 4_591_506_709_037_279_730),
        (4_613_549_232_776_843_003, 4_591_506_709_037_279_730),
        (4_613_785_040_701_910_618, 4_591_506_709_037_279_730),
        (4_614_020_848_626_978_228, 4_591_506_709_037_279_730),
        (4_614_138_752_589_512_039, 4_591_506_709_037_279_730),
        (4_614_256_656_552_045_848, 4_591_506_709_037_279_730),
        (0, 4_585_802_930_648_964_192),
    ];

    let boundary = PolyBoundary::from_closed_loops(vec![
        LOOP_POINT_BITS
            .iter()
            .map(|(u, v)| Point2::new(f64::from_bits(*u), f64::from_bits(*v)))
            .map(|uv| SurfacePoint::from((uv, Point3::new(uv.x, uv.y, 0.0))))
            .collect(),
    ]);
    let mut triangulation = Cdt::new();
    let mut boundary_map = HashMap::<FixedVertexHandle, Point3>::default();

    let (_, added_constraints, _) = boundary.insert_to(&mut triangulation, &mut boundary_map);

    assert!(added_constraints > 0);
}

#[test]
fn unwrap_distant_periodic_branches_without_moving_local_samples() {
    let previous = 0.31;
    let actual = 0.42;
    for turns in [-1_000_000.0_f64, -9.0, 0.0, 27.0, 1_000_000.0] {
        let shifted = turns.mul_add(TAU, actual);
        let normalized =
            PolyBoundaryPiece::normalize_axis(shifted, Some(previous), Some(TAU), Some((0.0, TAU)))
                .expect("finite periodic coordinate");
        assert!((normalized - actual).abs() < 1e-8);
    }
}

#[test]
fn approximate_trim_inverse_is_refined_on_the_actual_carrier() {
    let plane = Plane::xy();
    let actual = Point2::new(-0.001_535_883_247_325, -0.018_752_671_581_139);
    // Another nearby section of the same narrow bow is within the
    // coarse chord tolerance but makes its projected loop cross itself.
    let wrong = Point2::new(-0.004_554_913_501_238, -0.019_176_750_771_346);
    let point = plane.evaluate(actual.x, actual.y);
    let search = |surface: &Plane, point: Point3, _| surface.search_parameter(point, None, 100);
    let refined = PolyBoundaryPiece::refine_trim_sample(
        &TrimChart::new(&plane),
        &search,
        point,
        wrong,
        None,
        0.005,
    )
    .expect("plane inverse should recover the actual spatial sample");
    assert!(Point2::new(refined.0, refined.1).near(&actual));
}

#[test]
fn shared_trim_projection_stays_on_finite_carrier_within_chord_budget() {
    use monstertruck_geometry::prelude::{BsplineSurface, KnotVector};
    let surface = BsplineSurface::new_unchecked(
        (KnotVector::bezier_knot(1), KnotVector::bezier_knot(1)),
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
    );
    let chart = TrimChart::new(&surface);
    let search = |surface: &BsplineSurface<Point3>, point: Point3, hint| {
        surface.search_parameter(point, hint, 100)
    };
    let tolerance = 1e-3;
    let point = Point3::new(1.00001, 0.4, 0.0);
    let hint = Some((1.0, 0.39));
    let found = PolyBoundaryPiece::search_trim_sample(&chart, &search, point, hint, tolerance)
        .expect("nearby source edge fits the represented boundary");
    assert_eq!(found.0, 1.0);
    assert!((found.1 - 0.4).abs() < 1e-6);
    assert!(surface.evaluate(found.0, found.1).distance(point) <= tolerance);
    let refined = PolyBoundaryPiece::refine_trim_sample(
        &chart,
        &search,
        point,
        Point2::new(1.00001, 0.4),
        hint,
        tolerance,
    )
    .expect("out-of-domain trim hint projects onto the represented boundary");
    assert_eq!(refined.0, 1.0);
    assert!((refined.1 - 0.4).abs() < 1e-6);

    let outside = Point3::new(1.01, 0.4, 0.0);
    assert!(
        PolyBoundaryPiece::search_trim_sample(&chart, &search, outside, hint, tolerance).is_none()
    );
    assert!(
        PolyBoundaryPiece::refine_trim_sample(
            &chart,
            &search,
            outside,
            Point2::new(1.01, 0.4),
            hint,
            tolerance,
        )
        .is_none()
    );
}

#[test]
fn closed_rational_chart_wraps_evaluation_instead_of_extrapolating() {
    use monstertruck_geometry::prelude::{BsplineSurface, KnotVector, NurbsSurface, Vector4};
    // Full circle in a finite clamped rational chart, not a periodic
    // extension of its endpoint polynomial. The last quadrant is
    // geometrically reachable by extrapolating the first knot span.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let circle = [
        (1., 0., 1.),
        (1., 1., w),
        (0., 1., 1.),
        (-1., 1., w),
        (-1., 0., 1.),
        (-1., -1., w),
        (0., -1., 1.),
        (1., -1., w),
        (1., 0., 1.),
    ];
    let knots = KnotVector::from(vec![
        0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.,
    ]);
    let net = [0., 1.]
        .map(|z| {
            circle
                .iter()
                .map(|&(x, y, w)| Vector4::new(x * w, y * w, z * w, w))
                .collect::<Vec<_>>()
        })
        .to_vec();
    let surface = NurbsSurface::new(BsplineSurface::new_unchecked(
        (KnotVector::bezier_knot(1), knots),
        net,
    ));
    let search = |surface: &NurbsSurface<Vector4>, point: Point3, hint: Option<(f64, f64)>| {
        surface.search_parameter(point, hint, 100)
    };
    assert_eq!(surface.closed_chart_periods(), (None, Some(1.0)));
    let chart = TrimChart::new(&surface);
    assert!(chart.is_wrapped());
    let target = surface.evaluate(0.0, 0.9);
    let uv = PolyBoundaryPiece::search_trim_sample(&chart, &search, target, Some((0., 0.)), 1e-6)
        .expect("in-domain inverse through wrapped chart");
    assert!((uv.1 + 0.1).abs() < 1e-6);
    assert!(chart.evaluate(uv.0, uv.1).near(&target));
    assert!(chart.evaluate(0.5, 1.1).near(&surface.evaluate(0.5, 0.1)));
    assert!(chart.evaluate(0.5, -0.1).near(&surface.evaluate(0.5, 0.9)));
    let (_, vs) = chart.parameter_division(((0.0, 1.0), (0.9, 1.1)), 0.001);
    assert!(vs.contains(&1.0));
}

#[test]
fn periodic_holes_share_the_outer_chart_without_moving_world_samples() {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::unit_z());
    let make_loop = |coords: [(f64, f64); 5]| {
        PolyBoundaryPiece(
            coords
                .into_iter()
                .map(|(u, v)| SurfacePoint::from((Point2::new(u, v), surface.evaluate(u, v))))
                .collect(),
        )
    };
    let outer = make_loop([
        (0.0, -2.0),
        (1.0, -2.0),
        (1.0, 0.0),
        (0.0, 0.0),
        (0.0, -2.0),
    ]);
    let hole = make_loop([
        (0.2, TAU - 1.0),
        (0.2, TAU - 0.5),
        (0.8, TAU - 0.5),
        (0.8, TAU - 1.0),
        (0.2, TAU - 1.0),
    ]);
    let boundary = PolyBoundary::new(vec![outer, hole], &surface, 0.01);
    assert!(!boundary.include(Point2::new(0.5, -0.75)));
    assert!(boundary.include(Point2::new(0.1, -0.75)));
    assert!(boundary.uv_max().y <= KERNEL_EPSILON);
    for point in boundary.loops().iter().flatten() {
        assert!(point.point.distance(surface.evaluate(point.x, point.y)) <= KERNEL_EPSILON);
    }
}

#[test]
fn full_period_pole_bridge_keeps_its_chart_area() {
    let surface = monstertruck_geometry::prelude::Sphere::new(Point3::origin(), 1.0);
    // Geometry sphere coordinates are colatitude U and azimuth V.
    // Two distinct chart vertices at the north pole share one world point.
    let points = [
        (0.0, 0.0),
        (0.5, 0.0),
        (0.5, TAU / 4.0),
        (0.5, TAU / 2.0),
        (0.5, TAU * 0.75),
        (0.5, TAU),
        (0.0, TAU),
        (0.0, 0.0),
    ];
    let piece = PolyBoundaryPiece(
        points
            .into_iter()
            .map(|(u, v)| SurfacePoint::from((Point2::new(u, v), surface.evaluate(u, v))))
            .collect(),
    );
    let boundary = PolyBoundary::new(vec![piece], &surface, 0.01);
    for angle in [0.1, 1.0, 3.0, 5.0, 6.1] {
        assert!(boundary.include(Point2::new(0.25, angle)));
    }
    assert!(!boundary.include(Point2::new(0.75, 3.0)));
}
