//! Unit tests for the parent module.
//!
//! Split out of the module file so the source stays readable; the module
//! path is unchanged.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::{
    boundary::{PolyBoundary, PolyBoundaryPiece, SurfacePoint},
    mesh::trimming_tessellation,
    *,
};
use monstertruck_geometry::prelude::{
    Line, Matrix4, ParametricSurface, Plane, Processor, RevolutionSurface,
};

#[derive(Clone, Debug)]
struct SampledTrim {
    samples: Vec<Point2>,
}

impl ExactTrimBoundary2D for SampledTrim {
    fn exact_trim_boundary_2d(&self, _: f64) -> Vec<Point2> { self.samples.clone() }
}

fn sampled_trim(samples: impl IntoIterator<Item = Point2>) -> SampledTrim {
    SampledTrim {
        samples: samples.into_iter().collect(),
    }
}

fn square_piece(surface: &Plane, min: f64, max: f64, ccw: bool) -> PolyBoundaryPiece {
    let mut boundary = vec![
        Point2::new(min, min),
        Point2::new(max, min),
        Point2::new(max, max),
        Point2::new(min, max),
    ];
    if !ccw {
        boundary.reverse();
    }
    boundary.push(boundary[0]);
    PolyBoundaryPiece(
        boundary
            .into_iter()
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn cylinder_patch_piece(surface: &RevolutionSurface<Line<Point3>>) -> PolyBoundaryPiece {
    let lower = (0..=16).map(|index| Point2::new(0.0, TAU * f64::from(index) / 16.0));
    let right = [Point2::new(0.5, TAU), Point2::new(1.0, TAU)];
    let upper = (0..=16)
        .rev()
        .map(|index| Point2::new(1.0, TAU * f64::from(index) / 16.0));
    let left = [Point2::new(0.5, 0.0), Point2::new(0.0, 0.0)];
    PolyBoundaryPiece(
        lower
            .chain(right)
            .chain(upper)
            .chain(left)
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn cylinder_ring_piece(
    surface: &RevolutionSurface<Line<Point3>>,
    profile_parameter: f64,
    reversed: bool,
) -> PolyBoundaryPiece {
    let mut boundary = (0..=16)
        .map(|index| Point2::new(profile_parameter, TAU * f64::from(index) / 16.0))
        .chain([Point2::new(profile_parameter, 0.0)])
        .collect::<Vec<_>>();
    if reversed {
        boundary.reverse();
    }
    PolyBoundaryPiece(
        boundary
            .into_iter()
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn shortened_cylinder_ring_piece(
    surface: &RevolutionSurface<Line<Point3>>,
    profile_parameter: f64,
    reversed: bool,
) -> PolyBoundaryPiece {
    let mut boundary = (0..=16)
        .map(|index| Point2::new(profile_parameter, TAU * 0.95 * f64::from(index) / 16.0))
        .chain([Point2::new(profile_parameter, 0.0)])
        .collect::<Vec<_>>();
    if reversed {
        boundary.reverse();
    }
    PolyBoundaryPiece(
        boundary
            .into_iter()
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn step_cylinder_surface() -> Processor<RevolutionSurface<Line<Point3>>, Matrix4> {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0));
    let mut surface: Processor<_, Matrix4> = Processor::new(RevolutionSurface::by_revolution(
        profile,
        Point3::origin(),
        Vector3::z(),
    ));
    surface.invert();
    surface
}

fn double_lap_step_cylinder_piece(
    surface: &Processor<RevolutionSurface<Line<Point3>>, Matrix4>,
) -> PolyBoundaryPiece {
    let lower = (0..=16).map(|index| Point2::new(-TAU + TAU * f64::from(index) / 16.0, 0.0));
    let right = [Point2::new(0.0, 1.0), Point2::new(TAU, 1.0)];
    let upper = (0..=16)
        .rev()
        .map(|index| Point2::new(TAU * f64::from(index) / 16.0, 1.0));
    let left = [Point2::new(0.0, 0.0), Point2::new(-TAU, 0.0)];
    PolyBoundaryPiece(
        lower
            .chain(right)
            .chain(upper)
            .chain(left)
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn shortened_step_cylinder_ring_piece(
    surface: &Processor<RevolutionSurface<Line<Point3>>, Matrix4>,
    height_parameter: f64,
    reversed: bool,
) -> PolyBoundaryPiece {
    let mut boundary = (0..=16)
        .map(|index| Point2::new(TAU * 0.95 * f64::from(index) / 16.0, height_parameter))
        .chain([Point2::new(0.0, height_parameter)])
        .collect::<Vec<_>>();
    if reversed {
        boundary.reverse();
    }
    PolyBoundaryPiece(
        boundary
            .into_iter()
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn shifted_step_cylinder_ring_piece(
    surface: &Processor<RevolutionSurface<Line<Point3>>, Matrix4>,
    height_parameter: f64,
    offset: f64,
    reversed: bool,
) -> PolyBoundaryPiece {
    let mut boundary = (0..=16)
        .map(|index| {
            Point2::new(
                offset + TAU * 0.95 * f64::from(index) / 16.0,
                height_parameter,
            )
        })
        .chain([Point2::new(offset, height_parameter)])
        .collect::<Vec<_>>();
    if reversed {
        boundary.reverse();
    }
    PolyBoundaryPiece(
        boundary
            .into_iter()
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn seam_crossing_step_cylinder_ring_piece(
    surface: &Processor<RevolutionSurface<Line<Point3>>, Matrix4>,
    height_parameter: f64,
    reversed: bool,
) -> PolyBoundaryPiece {
    seam_crossing_step_cylinder_ring_piece_from(surface, height_parameter, PI, reversed)
}

fn seam_crossing_step_cylinder_ring_piece_from(
    surface: &Processor<RevolutionSurface<Line<Point3>>, Matrix4>,
    height_parameter: f64,
    start_angle: f64,
    reversed: bool,
) -> PolyBoundaryPiece {
    let mut boundary = (0..10)
        .map(|index| {
            Point2::new(
                (start_angle - TAU * f64::from(index) / 10.0).rem_euclid(TAU),
                height_parameter,
            )
        })
        .chain([Point2::new(start_angle.rem_euclid(TAU), height_parameter)])
        .collect::<Vec<_>>();
    if reversed {
        boundary.reverse();
    }
    PolyBoundaryPiece(
        boundary
            .into_iter()
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

fn seam_crossing_step_cylinder_patch_piece(
    surface: &Processor<RevolutionSurface<Line<Point3>>, Matrix4>,
) -> PolyBoundaryPiece {
    let upper = (0..=4).map(|index| {
        Point2::new(
            (TAU - FRAC_PI_2 * f64::from(index) / 4.0).rem_euclid(TAU),
            1.0,
        )
    });
    let left = [Point2::new(FRAC_PI_2 * 3.0, 0.0)];
    let lower = (0..=4).rev().map(|index| {
        Point2::new(
            (TAU - FRAC_PI_2 * f64::from(index) / 4.0).rem_euclid(TAU),
            0.0,
        )
    });
    let close = [Point2::new(0.0, 1.0)];
    PolyBoundaryPiece(
        upper
            .chain(left)
            .chain(lower)
            .chain(close)
            .map(|uv| SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y))))
            .collect(),
    )
}

#[test]
fn parameter_curve_trim_samples_curved_surface_lift() {
    let profile = Line(Point3::new(0.25, 0.0, 0.0), Point3::new(0.25, 0.0, 1.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());
    let trim = ParameterCurve::new(
        Line(Point2::new(0.5, 0.0), Point2::new(0.5, FRAC_PI_2)),
        surface,
    );

    let uv_points = trim.exact_trim_boundary_2d(0.01);
    let lifted = uv_points
        .iter()
        .map(|uv| trim.surface().evaluate(uv.x, uv.y))
        .collect::<Vec<_>>();
    let length = lifted
        .windows(2)
        .map(|window| window[0].distance(window[1]))
        .sum::<f64>();
    let direct = lifted
        .first()
        .zip(lifted.last())
        .map_or(0.0, |(front, back)| front.distance(*back));

    assert!(
        uv_points.len() > 4,
        "curved lifted trims need interior UV samples",
    );
    assert!(length / direct > 1.05);
}

#[test]
fn shared_polyline_preserves_exact_trim_samples() {
    let profile = Line(Point3::new(2.5, 0.0, 0.0), Point3::new(2.5, 0.0, 1.0));
    let mut surface: Processor<_, Matrix4> = Processor::new(RevolutionSurface::by_revolution(
        profile,
        Point3::origin(),
        Vector3::z(),
    ));
    surface.invert();
    let trim = ParameterCurve::new(
        Line(Point2::new(TAU * 0.75, 8.0), Point2::new(-TAU * 0.25, 8.0)),
        surface,
    );
    let trim_points = trim.exact_trim_boundary_2d(0.138_564_065);
    let polyline = polyline_from_trim_curve(
        trim.surface(),
        &trim,
        (0, 1),
        &[
            trim.surface().evaluate(TAU * 0.75, 8.0),
            trim.surface().evaluate(-TAU * 0.25, 8.0),
        ],
        0.138_564_065,
    )
    .expect("exact trim should produce a shared edge polyline");

    assert_eq!(polyline.len(), trim_points.len());
}

#[test]
fn shared_polyline_densifies_topological_edge_curve() {
    let surface = Plane::new(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    );
    let shell = CompressedTrimmedShell {
        vertices: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        edges: vec![CompressedEdge {
            vertices: (0, 1),
            curve: Line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        }],
        faces: vec![CompressedTrimmedFace {
            boundaries: vec![vec![CompressedEdgeUse::from((
                0,
                true,
                Some(sampled_trim([
                    Point2::new(0.0, 0.0),
                    Point2::new(0.5, 1.0),
                    Point2::new(1.0, 0.0),
                ])),
            ))]],
            orientation: true,
            surface,
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    let meshed = trimmed_cshell_tessellation(
        &shell,
        0.01,
        |surface: &Plane, point: Point3, _| surface.search_parameter(point, None, 100),
        TessellationPrimitiveOptions::default(),
    );
    let middle = meshed.edges[0].curve[1];

    assert_eq!(meshed.edges[0].curve.len(), 3);
    assert!((middle.x - 0.5).abs() <= KERNEL_EPSILON);
    assert!(middle.y.abs() <= KERNEL_EPSILON);
}

#[test]
fn trimmed_cshell_reuses_shared_edge_samples_for_exact_trims() {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());
    let curve_on_surface = |front, back| ParameterCurve::new(Line(front, back), surface);
    let vertices = vec![
        surface.evaluate(0.0, 0.0),
        surface.evaluate(0.0, FRAC_PI_2),
        surface.evaluate(1.0, FRAC_PI_2),
        surface.evaluate(1.0, 0.0),
    ];
    let edges = vec![
        CompressedEdge {
            vertices: (0, 1),
            curve: curve_on_surface(Point2::new(0.0, 0.0), Point2::new(0.0, FRAC_PI_2)),
        },
        CompressedEdge {
            vertices: (1, 2),
            curve: curve_on_surface(Point2::new(0.0, FRAC_PI_2), Point2::new(1.0, FRAC_PI_2)),
        },
        CompressedEdge {
            vertices: (2, 3),
            curve: curve_on_surface(Point2::new(1.0, FRAC_PI_2), Point2::new(1.0, 0.0)),
        },
        CompressedEdge {
            vertices: (3, 0),
            curve: curve_on_surface(Point2::new(1.0, 0.0), Point2::new(0.0, 0.0)),
        },
    ];
    let right = sampled_trim([Point2::new(0.0, FRAC_PI_2), Point2::new(1.0, FRAC_PI_2)]);
    let top = sampled_trim([Point2::new(1.0, FRAC_PI_2), Point2::new(1.0, 0.0)]);
    let left = sampled_trim([Point2::new(1.0, 0.0), Point2::new(0.0, 0.0)]);
    let face_with_bottom = |bottom| CompressedTrimmedFace {
        boundaries: vec![vec![
            CompressedEdgeUse::from((0, true, Some(bottom))),
            CompressedEdgeUse::from((1, true, Some(right.clone()))),
            CompressedEdgeUse::from((2, true, Some(top.clone()))),
            CompressedEdgeUse::from((3, true, Some(left.clone()))),
        ]],
        orientation: true,
        surface,
    };
    let shell = CompressedTrimmedShell {
        vertices,
        edges,
        faces: vec![
            face_with_bottom(sampled_trim([
                Point2::new(0.0, 0.0),
                Point2::new(0.0, FRAC_PI_2 * 0.5),
                Point2::new(0.0, FRAC_PI_2),
            ])),
            face_with_bottom(sampled_trim([
                Point2::new(0.0, 0.0),
                Point2::new(0.0, FRAC_PI_2 * 0.25),
                Point2::new(0.0, FRAC_PI_2 * 0.5),
                Point2::new(0.0, FRAC_PI_2 * 0.75),
                Point2::new(0.0, FRAC_PI_2),
            ])),
        ],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    let meshed = trimmed_cshell_tessellation(
        &shell,
        0.01,
        |_: &RevolutionSurface<Line<Point3>>, point: Point3, _| {
            Some((point.z, point.y.atan2(point.x)))
        },
        TessellationPrimitiveOptions::default(),
    );
    let shared_edge_count = meshed.edges[0].curve.len();
    let second_face = meshed.faces[1]
        .surface
        .as_ref()
        .expect("trimmed face should mesh");
    let bottom_angles = second_face
        .positions()
        .iter()
        .filter(|point| point.z.abs() <= 1.0e-8)
        .map(|point| point.y.atan2(point.x))
        .fold(Vec::<f64>::new(), |mut acc, x| {
            if !acc.iter().any(|known| (known - x).abs() <= 1.0e-8) {
                acc.push(x);
            }
            acc
        });

    assert!(shared_edge_count >= 5);
    assert_eq!(bottom_angles.len(), shared_edge_count);
}

#[test]
fn trimmed_shell_isoparams_stay_inside_trim_domain() {
    let surface = Plane::new(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    );
    let mut vertices = Vec::<Point3>::new();
    let mut edges = Vec::<CompressedEdge<Line<Point3>>>::new();
    let mut edge_use = |front: Point2, back: Point2| {
        let front_point = surface.evaluate(front.x, front.y);
        let back_point = surface.evaluate(back.x, back.y);
        let vertex_index = vertices.len();
        let edge_index = edges.len();
        vertices.extend([front_point, back_point]);
        edges.push(CompressedEdge {
            vertices: (vertex_index, vertex_index + 1),
            curve: Line(front_point, back_point),
        });
        CompressedEdgeUse::from((edge_index, true, Some(sampled_trim([front, back]))))
    };
    let outer = vec![
        edge_use(Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)),
        edge_use(Point2::new(2.0, 0.0), Point2::new(2.0, 2.0)),
        edge_use(Point2::new(2.0, 2.0), Point2::new(0.0, 2.0)),
        edge_use(Point2::new(0.0, 2.0), Point2::new(0.0, 0.0)),
    ];
    let hole = vec![
        edge_use(Point2::new(0.75, 0.75), Point2::new(0.75, 1.25)),
        edge_use(Point2::new(0.75, 1.25), Point2::new(1.25, 1.25)),
        edge_use(Point2::new(1.25, 1.25), Point2::new(1.25, 0.75)),
        edge_use(Point2::new(1.25, 0.75), Point2::new(0.75, 0.75)),
    ];
    let shell = CompressedTrimmedShell {
        vertices,
        edges,
        faces: vec![CompressedTrimmedFace {
            boundaries: vec![outer, hole],
            orientation: true,
            surface,
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    let output = compressed_trimmed_shell_tessellation_with_isoparams(
        &shell,
        0.01,
        |surface: &Plane, point: Point3, _| surface.search_parameter(point, None, 100),
        TessellationPrimitiveOptions::default(),
        Some(IsoparametricCurveOptions {
            samples_per_direction: 3,
            segments_per_curve: 32,
        }),
    );
    let curves = &output.face_isoparams[0];

    assert_ne!(curves.len(), 0);
    assert!(output.shell.faces[0].surface.is_some());
    assert!(curves.iter().flatten().all(|point| {
        let inside_outer = point.x >= -1.0e-6
            && point.x <= 2.0 + 1.0e-6
            && point.y >= -1.0e-6
            && point.y <= 2.0 + 1.0e-6;
        let inside_hole = point.x > 0.75 + 1.0e-5
            && point.x < 1.25 - 1.0e-5
            && point.y > 0.75 + 1.0e-5
            && point.y < 1.25 - 1.0e-5;
        inside_outer && !inside_hole
    }));
}

#[test]
fn trimmed_cylinder_patch_inserts_surface_rows_for_ruled_axis() {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 10.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());
    let boundary = PolyBoundary::new(vec![cylinder_patch_piece(&surface)], &surface, 0.01);

    let mesh = trimming_tessellation(
        &surface,
        &boundary,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );

    assert!(
        mesh.uv_coords()
            .iter()
            .any(|uv| uv.x > 0.01 && uv.x < 0.99 && uv.y > 0.01 && uv.y < TAU - 0.01),
        "trimmed cylinder mesh should include interior surface vertices",
    );
}

#[test]
fn periodic_full_rings_pair_into_cylinder_strip() {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 10.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());
    let boundary = PolyBoundary::new(
        vec![
            cylinder_ring_piece(&surface, 0.0, false),
            cylinder_ring_piece(&surface, 1.0, true),
        ],
        &surface,
        0.01,
    );

    assert_eq!(boundary.loops().len(), 1);
    assert!(boundary.include(Point2::new(0.5, TAU * 0.5)));

    let mesh = trimming_tessellation(
        &surface,
        &boundary,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );

    assert_ne!(mesh.tri_faces().len(), 0);
}

#[test]
fn periodic_ring_closed_by_wrap_completes_to_full_period() {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 10.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());
    let boundary = PolyBoundary::new(
        vec![
            shortened_cylinder_ring_piece(&surface, 0.0, false),
            shortened_cylinder_ring_piece(&surface, 1.0, true),
        ],
        &surface,
        0.01,
    );

    assert!(
        boundary.uv_max().y - boundary.uv_min().y >= TAU - 0.01,
        "wrapped full rings should open to one complete period",
    );
    assert!(
        boundary.uv_max().y - boundary.uv_min().y <= TAU + 0.01,
        "paired wrapped rings should not span multiple periods",
    );
    let middle_v = f64::midpoint(boundary.uv_min().y, boundary.uv_max().y);
    assert!(boundary.include(Point2::new(0.5, middle_v)));

    let mesh = trimming_tessellation(
        &surface,
        &boundary,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );

    assert!(mesh.tri_faces().len() > 16);
}

fn assert_step_cylinder_boundary(
    surface: &Processor<RevolutionSurface<Line<Point3>>, Matrix4>,
    boundary: &PolyBoundary,
    max_span: f64,
    message: &str,
) {
    assert!(
        boundary.uv_max().x - boundary.uv_min().x <= max_span + 0.01,
        "{message}"
    );
    let middle_u = boundary.uv_min().x.midpoint(boundary.uv_max().x);
    assert!(boundary.include(Point2::new(middle_u, 0.5)), "{message}");
    let mesh = trimming_tessellation(
        surface,
        boundary,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );
    assert!(mesh.tri_faces().len() > 16, "{message}");
}

#[test]
fn step_cylinder_ring_pair_compacts_to_one_period() {
    let surface = step_cylinder_surface();
    let boundary = PolyBoundary::new(
        vec![
            shortened_step_cylinder_ring_piece(&surface, 0.0, false),
            shortened_step_cylinder_ring_piece(&surface, 1.0, true),
        ],
        &surface,
        0.01,
    );

    assert_step_cylinder_boundary(
        &surface,
        &boundary,
        TAU,
        "STEP-style paired rings should not span multiple angular periods",
    );
}

#[test]
fn shifted_step_cylinder_ring_pair_compacts_to_one_period() {
    let surface = step_cylinder_surface();
    let boundary = PolyBoundary::new(
        vec![
            shifted_step_cylinder_ring_piece(&surface, 0.0, 0.0, false),
            shifted_step_cylinder_ring_piece(&surface, 1.0, TAU, true),
        ],
        &surface,
        0.01,
    );

    assert_step_cylinder_boundary(
        &surface,
        &boundary,
        TAU,
        "shifted STEP-style paired rings should not span multiple angular periods",
    );
}

#[test]
fn seam_crossing_step_cylinder_ring_pair_compacts_to_one_period() {
    let surface = step_cylinder_surface();
    let boundary = PolyBoundary::new(
        vec![
            seam_crossing_step_cylinder_ring_piece(&surface, 0.0, false),
            seam_crossing_step_cylinder_ring_piece(&surface, 1.0, true),
        ],
        &surface,
        0.01,
    );

    assert_step_cylinder_boundary(
        &surface,
        &boundary,
        TAU,
        "seam-crossing STEP-style paired rings should not span multiple angular periods",
    );
}

#[test]
fn mismatched_seam_step_cylinder_ring_pair_preserves_one_turn_and_native_chains() {
    let surface = step_cylinder_surface();
    let pieces = vec![
        seam_crossing_step_cylinder_ring_piece_from(&surface, 0.0, FRAC_PI_2 * 3.0, false),
        seam_crossing_step_cylinder_ring_piece_from(&surface, 1.0, 0.0, true),
    ];
    let boundary = PolyBoundary::new(pieces.clone(), &surface, 0.01);

    // The ten-point rings are offset by half a sample interval. The
    // periodic cut may be oblique rather than inventing a native sample.
    // Its bounding rectangle is therefore wider than one physical turn.
    assert_step_cylinder_boundary(
        &surface,
        &boundary,
        TAU + TAU / 20.0,
        "an oblique cut should add at most the nearest sample offset",
    );
    let mesh = trimming_tessellation(
        &surface,
        &boundary,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );
    assert_native_boundary_chains(&mesh, &pieces);
}

#[test]
fn partial_periodic_loop_crossing_seam_compacts_to_short_arc() {
    let surface = step_cylinder_surface();
    let boundary = PolyBoundary::new(
        vec![seam_crossing_step_cylinder_patch_piece(&surface)],
        &surface,
        0.01,
    );

    assert_step_cylinder_boundary(
        &surface,
        &boundary,
        FRAC_PI_2,
        "partial periodic loops crossing the seam should keep the short angular arc",
    );
}

#[test]
fn periodic_cylinder_loop_spanning_two_laps_collapses_to_one_lap() {
    let surface = step_cylinder_surface();
    let boundary = PolyBoundary::new(
        vec![double_lap_step_cylinder_piece(&surface)],
        &surface,
        0.01,
    );

    assert!(
        boundary.uv_max().x - boundary.uv_min().x <= TAU + 0.01,
        "periodic cylinder trim should not span two angular laps",
    );
    assert!(boundary.include(Point2::new(0.5 * TAU, 0.5)));

    let mesh = trimming_tessellation(
        &surface,
        &boundary,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );

    assert_ne!(mesh.tri_faces().len(), 0);
}

#[test]
fn winding_contains_thin_interior_without_admitting_boundary_or_hole() {
    let surface = Plane::xy();
    let boundary = PolyBoundary::new(
        vec![
            square_piece(&surface, 0.0, 1.0, true),
            square_piece(&surface, 0.25, 0.75, false),
        ],
        &surface,
        0.01,
    );
    for point in [
        Point2::new(0.5, 1e-12),
        Point2::new(0.5, 1.0 - 1e-12),
        Point2::new(0.25 - 1e-12, 0.5),
    ] {
        assert!(boundary.include(point), "{point:?} is strictly interior");
        assert!(
            !boundary.include_grid_sample(point),
            "{point:?} is too close to an existing trim for a generated grid vertex"
        );
    }
    for point in [
        Point2::new(0.5, 0.0),
        Point2::new(1.0, 0.5),
        Point2::new(0.25, 0.5),
        Point2::new(0.25 + 1e-12, 0.5),
        Point2::new(0.5, -1e-12),
    ] {
        assert!(
            !boundary.include(point),
            "{point:?} is on or outside the domain"
        );
    }
}

#[test]
fn trimming_tessellation_is_invariant_to_annulus_loop_winding() {
    let surface = Plane::xy();
    let canonical = PolyBoundary::new(
        vec![
            square_piece(&surface, 0.0, 1.0, true),
            square_piece(&surface, 0.25, 0.75, false),
        ],
        &surface,
        0.01,
    );
    let reversed = PolyBoundary::new(
        vec![
            square_piece(&surface, 0.0, 1.0, false),
            square_piece(&surface, 0.25, 0.75, true),
        ],
        &surface,
        0.01,
    );

    assert!(canonical.include(Point2::new(0.1, 0.1)));
    assert!(!canonical.include(Point2::new(0.5, 0.5)));
    assert!(reversed.include(Point2::new(0.1, 0.1)));
    assert!(!reversed.include(Point2::new(0.5, 0.5)));

    let canonical_mesh = trimming_tessellation(
        &surface,
        &canonical,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );
    let reversed_mesh = trimming_tessellation(
        &surface,
        &reversed,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );

    assert_eq!(
        canonical_mesh.tri_faces().len(),
        reversed_mesh.tri_faces().len(),
    );
    assert_ne!(canonical_mesh.tri_faces().len(), 0);
}

#[test]
fn trimming_tessellation_is_invariant_to_single_loop_winding() {
    let surface = Plane::xy();
    let forward = PolyBoundary::new(vec![square_piece(&surface, 0.0, 1.0, true)], &surface, 0.01);
    let reversed = PolyBoundary::new(
        vec![square_piece(&surface, 0.0, 1.0, false)],
        &surface,
        0.01,
    );

    assert!(forward.include(Point2::new(0.5, 0.5)));
    assert!(reversed.include(Point2::new(0.5, 0.5)));

    let forward_mesh = trimming_tessellation(
        &surface,
        &forward,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );
    let reversed_mesh = trimming_tessellation(
        &surface,
        &reversed,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );

    assert_eq!(
        forward_mesh.tri_faces().len(),
        reversed_mesh.tri_faces().len()
    );
    assert_ne!(forward_mesh.tri_faces().len(), 0);
}

#[test]
fn chart_winding_is_positive_in_every_primitive_mode() {
    use super::mesh::untrimmed_tessellation;

    let surface = Plane::xy();
    let boundary = PolyBoundary::new(vec![square_piece(&surface, 0.0, 1.0, true)], &surface, 0.01);
    let assert_positive = |mesh: &PolygonMesh| {
        assert!(!mesh.faces().is_empty());
        for polygon in mesh.face_iter() {
            let area = polygon
                .iter()
                .zip(polygon.iter().cycle().skip(1))
                .map(|(a, b)| {
                    let a = mesh.uv_coords()[a.uv.expect("chart UV")];
                    let b = mesh.uv_coords()[b.uv.expect("chart UV")];
                    a.x.mul_add(b.y, -a.y * b.x)
                })
                .sum::<f64>();
            assert!(area > 0.0, "nonpositive chart winding {area}");
        }
    };
    for mode in [
        TessellationPrimitiveMode::Triangles,
        TessellationPrimitiveMode::PreferQuads,
        TessellationPrimitiveMode::AllQuads,
        TessellationPrimitiveMode::IsoQuads,
    ] {
        assert_positive(&untrimmed_tessellation(
            &surface,
            ((0.0, 1.0), (0.0, 1.0)),
            0.01,
            mode,
        ));
        assert_positive(&trimming_tessellation(
            &surface,
            &boundary,
            0.01,
            TessellationPrimitiveOptions {
                mode,
                ..Default::default()
            },
            usize::MAX,
        ));
    }
}

// --- spec 007 D1: loud tessellation face-drop diagnostic ---------------

#[test]
fn classify_face_drop_maps_each_silent_drop() {
    use super::diagnostics::classify_face_drop;

    // `None` mesh on an untrimmed face -> the surface had no bounded domain.
    assert_eq!(
        classify_face_drop(None, true),
        Some(FaceDropReason::UnboundedDomain),
    );
    // `None` mesh on a trimmed face -> a boundary loop would not project
    // (the revolve-pole / periodic-seam / degenerate-trim family).
    assert_eq!(
        classify_face_drop(None, false),
        Some(FaceDropReason::BoundaryProjectionFailed),
    );
    // `Some` but empty -> a silently empty tessellation, on either path.
    let empty = PolygonMesh::default();
    assert_eq!(
        classify_face_drop(Some(&empty), false),
        Some(FaceDropReason::EmptyTessellation),
    );
    assert_eq!(
        classify_face_drop(Some(&empty), true),
        Some(FaceDropReason::EmptyTessellation),
    );

    // Nonempty index buffers alone do not prove a face has physical area.
    let degenerate = PolygonMesh::new(
        StandardAttributes {
            positions: vec![
                Point3::origin(),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            ..Default::default()
        },
        Faces::from_tri_and_quad_faces(
            vec![[0, 1, 2].map(|pos| StandardVertex {
                pos,
                uv: None,
                nor: None,
            })],
            Vec::new(),
        ),
    )
    .expect("valid indexed but zero-area polygon");
    assert_eq!(
        classify_face_drop(Some(&degenerate), false),
        Some(FaceDropReason::DegenerateTessellation),
    );

    // A real, non-empty tessellation is not a drop.
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 10.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());
    let boundary = PolyBoundary::new(vec![cylinder_patch_piece(&surface)], &surface, 0.01);
    let mesh = trimming_tessellation(
        &surface,
        &boundary,
        0.01,
        TessellationPrimitiveOptions::default(),
        usize::MAX,
    );
    assert!(!mesh.faces().is_empty());
    assert_eq!(classify_face_drop(Some(&mesh), false), None);
}

#[test]
fn observe_face_drop_advances_the_loud_metric() {
    use super::diagnostics::observe_face_drop;

    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 10.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());

    // The metric is process-global and monotonic within a run, so a strict
    // increase across our own dropping call proves the signal fired even if
    // other parallel tests advance it too.
    let before = face_drop_count();
    observe_face_drop(&surface, Some(7), None, false, 1, 4);
    assert!(
        face_drop_count() > before,
        "a boundary-projection drop must advance the face-drop metric",
    );
}

// Compare complete cyclic chains, not just point membership. The seam
// must be interior to the mesh and neither native loop may be subdivided.
fn assert_native_boundary_chains(mesh: &PolygonMesh, pieces: &[PolyBoundaryPiece]) {
    use crate::analyzers::Topology;
    use monstertruck_topology::shell::ShellCondition;

    assert_eq!(mesh.shell_condition(), ShellCondition::Oriented);
    let wires = mesh.extract_boundaries();
    assert_eq!(wires.len(), pieces.len());
    for piece in pieces {
        let samples = &piece.0[..piece.0.len() - 1];
        let matching = wires.iter().any(|wire| {
            if wire.len() != samples.len() {
                return false;
            }
            wire.iter().enumerate().any(|(start, &index)| {
                mesh.positions()[index].near(&samples[0].point)
                    && [false, true].into_iter().any(|reverse| {
                        samples.iter().enumerate().all(|(offset, sample)| {
                            let offset = if reverse { wire.len() - offset } else { offset };
                            let index = wire[(start + offset) % wire.len()];
                            mesh.positions()[index].near(&sample.point)
                        })
                    })
            })
        });
        assert!(matching, "artificial cut changed a native boundary chain");
    }
}

#[test]
fn oblique_periodic_band_preserves_both_native_sample_chains() {
    let profile = Line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 10.0));
    let surface = RevolutionSurface::by_revolution(profile, Point3::origin(), Vector3::z());
    let ring = |base: f64, phase: f64, reverse: bool| {
        let mut points = (0..64)
            .map(|index| {
                let v = (phase + TAU * f64::from(index) / 64.0).rem_euclid(TAU);
                let u = 0.1_f64.mul_add(v.cos(), base);
                SurfacePoint::from((Point2::new(u, v), surface.evaluate(u, v)))
            })
            .collect::<Vec<_>>();
        if reverse {
            points.reverse();
        }
        points.push(points[0]);
        PolyBoundaryPiece(points)
    };
    for phase in [0.0, 0.23] {
        let pieces = vec![ring(0.25, 0.0, false), ring(0.75, phase, true)];
        assert!(!boundary::needs_boundary_refinement(
            pieces.clone(),
            &surface
        ));
        let boundary = PolyBoundary::new(pieces.clone(), &surface, 0.01);
        assert!(boundary.include(Point2::new(0.5, TAU * 0.5)));
        let mesh = trimming_tessellation(
            &surface,
            &boundary,
            0.01,
            TessellationPrimitiveOptions::default(),
            usize::MAX,
        );
        assert_native_boundary_chains(&mesh, &pieces);
    }
}

#[test]
fn torus_winding_bands_select_the_oriented_material_and_preserve_chains() {
    use monstertruck_geometry::prelude::Torus;

    let surface = Torus::new_unchecked(Point3::origin(), 3.0, 1.0);
    // Stagger the seam samples so a common longitude cannot be assumed.
    let ring = |axis: usize, transverse: f64, phase: f64, reverse: bool| {
        let mut points = (0..128)
            .map(|index| {
                let angle = (phase + TAU * f64::from(index) / 128.0).rem_euclid(TAU);
                let mut uv = Point2::new(transverse, transverse);
                uv[axis] = angle;
                SurfacePoint::from((uv, surface.evaluate(uv.x, uv.y)))
            })
            .collect::<Vec<_>>();
        if reverse {
            points.reverse();
        }
        points.push(points[0]);
        PolyBoundaryPiece(points)
    };
    let lo = -0.5_f64;
    let hi = 0.6_f64;
    for axis in 0..2 {
        let short_area = if axis == 0 {
            TAU * 3.0_f64.mul_add(hi - lo, hi.sin() - lo.sin())
        } else {
            TAU * 3.0 * (hi - lo)
        };
        for complementary in [false, true] {
            let reverse_first = (axis == 1) != complementary;
            let pieces = vec![
                ring(axis, lo, 0.0, reverse_first),
                ring(axis, hi, 0.23, !reverse_first),
            ];
            let boundary = PolyBoundary::new(pieces.clone(), &surface, 0.005);
            let mesh = trimming_tessellation(
                &surface,
                &boundary,
                0.005,
                TessellationPrimitiveOptions::default(),
                usize::MAX,
            );
            assert_native_boundary_chains(&mesh, &pieces);
            let actual: f64 = mesh
                .faces()
                .triangle_iter()
                .map(|tri| {
                    let [a, b, c] = tri.map(|v| mesh.positions()[v.pos]);
                    0.5 * (b - a).cross(&(c - a)).norm()
                })
                .sum();
            let expected = if complementary {
                (3.0 * TAU).mul_add(TAU, -short_area)
            } else {
                short_area
            };
            assert!(
                (actual / expected - 1.0).abs() <= 0.02,
                "axis {axis}, complementary {complementary}: area {actual}, expected {expected}"
            );
        }
    }
}

#[test]
fn all_quad_subdivision_preserves_real_quad_cells_at_different_scales() {
    for scale in [0.001, 0.01, 1.0, 1000.0] {
        let mut mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::origin(),
                    Point3::new(scale, 0.0, 0.0),
                    Point3::new(0.0, scale, 0.0),
                ],
                ..Default::default()
            },
            Faces::from_tri_and_quad_faces(
                vec![[0, 1, 2].map(|pos| StandardVertex {
                    pos,
                    uv: None,
                    nor: None,
                })],
                Vec::new(),
            ),
        )
        .expect("valid triangular face");
        super::mesh::subdivide_polygons_to_quads(
            &mut mesh,
            TessellationPrimitiveOptions {
                mode: TessellationPrimitiveMode::AllQuads,
                ..Default::default()
            },
        );
        let no_triangles: &[[StandardVertex; 3]] = &[];
        assert_eq!(mesh.tri_faces(), no_triangles);
        assert_eq!(mesh.quad_faces().len(), 3, "scale {scale}");
        for quad in mesh.quad_faces() {
            assert_eq!(quad.iter().map(|vertex| vertex.pos).unique().count(), 4);
        }
        let area: f64 = mesh
            .faces()
            .triangle_iter()
            .map(|tri| {
                let [a, b, c] = tri.map(|v| mesh.positions()[v.pos]);
                0.5 * (b - a).cross(&(c - a)).norm()
            })
            .sum();
        assert!((area / (0.5 * scale * scale) - 1.0).abs() <= 1.0e-12);
    }
}
