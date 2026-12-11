use monstertruck_io::step::load::*;
use monstertruck_meshing::prelude::*;
use monstertruck_topology::shell::ShellCondition;

const STEP_DIRECTORY: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../resources/step/");

const STEP_FILES: &[&str] = &[
    "occt-cone.step",
    "occt-cube.step",
    "occt-cylinder.step",
    "occt-sphere.step",
    "occt-torus.step",
    "abc-0000.step",
    "abc-0006.step",
    "abc-0008.step",
    "abc-0035.step",
];

#[test]
fn tessellate_shape() {
    let closed_shell_count = STEP_FILES
        .iter()
        .map(|name| {
            let path = [STEP_DIRECTORY, name].concat();
            let step_string = std::fs::read_to_string(path).unwrap();
            let table = Table::from_step(&step_string).unwrap();
            table
                .shell
                .values()
                .filter(|step_shell| {
                    let cshell = table
                        .to_compressed_trimmed_shell(*step_shell, StepModelSpace::AUTHORED)
                        .unwrap();
                    let bdb = cshell
                        .robust_triangulation(0.01)
                        .to_polygon()
                        .bounding_box();
                    let diag = bdb.max() - bdb.min();
                    let r = diag.x.min(diag.y).min(diag.z);
                    let mut poly = cshell.robust_triangulation(0.01 * r).to_polygon();
                    poly.put_together_same_attrs(KERNEL_EPSILON * 50.0)
                        .remove_degenerate_faces();
                    poly.shell_condition() == ShellCondition::Closed
                })
                .count()
        })
        .sum::<usize>();
    assert!(closed_shell_count > 0);
}

#[test]
fn spherical_cap_seam_preserves_curved_face() {
    let table = Table::from_step(include_str!("../fixtures/occt-spherical-cap-seam.step")).unwrap();
    let shell = table
        .to_compressed_trimmed_shell(
            table.shell.values().next().unwrap(),
            StepModelSpace::AUTHORED,
        )
        .unwrap();
    // The loop's first edge is an arbitrary choice in STEP. Exercise every
    // cyclic ordering, including a loop which meets the pole in its interior.
    let mut shell = shell;
    let edge_count = shell.faces[0].boundaries[0].len();
    let radius = 0.13;
    let height = 0.057;
    let expected_area = std::f64::consts::TAU * radius * height;
    for rotation in 0..edge_count {
        for tolerance in [0.01, 0.001, 0.0001] {
            let meshed = shell.triangulation(tolerance);
            let dome = meshed.faces[0]
                .surface
                .as_ref()
                .expect("spherical face must tessellate");
            let mut minimum = f64::INFINITY;
            let mut maximum = f64::NEG_INFINITY;
            let mut area = 0.0_f64;
            for triangle in dome.faces().triangle_iter() {
                let [a, b, c] = triangle.map(|v| dome.positions()[v.pos]);
                for point in [a, b, c] {
                    minimum = minimum.min(point.z);
                    maximum = maximum.max(point.z);
                    assert!(
                        (point.x.hypot(point.y).hypot(point.z) - radius).abs() <= KERNEL_EPSILON
                    );
                }
                area = (b - a).cross(c - a).magnitude().mul_add(0.5, area);
            }
            assert!((minimum - (radius - height)).abs() <= KERNEL_EPSILON);
            assert!((maximum - radius).abs() <= KERNEL_EPSILON);
            assert!(
                (area - expected_area).abs()
                    < expected_area.mul_add(0.005, std::f64::consts::TAU * radius * tolerance),
                "dome area {area} (expected {expected_area}) at {tolerance}, rotation {rotation}"
            );
            let stitched = monstertruck_meshing::tessellation::stitch_compressed_shell(
                &meshed,
                KERNEL_EPSILON,
            )
            .expect("source shell must preserve shared seam and rim sample identities");
            assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
        }
        shell.faces[0].boundaries[0].rotate_left(1);
    }
}

#[test]
fn spherical_cap_reversed_closed_rim_preserves_native_edge_chain() {
    // Reversing the EDGE_CURVE and both uses leaves the represented solid
    // unchanged, including the shared boundary orientation.
    let source = include_str!("../fixtures/occt-spherical-cap-seam.step")
        .replace(
            "#52 = EDGE_CURVE('',#22,#22,#53,.T.);",
            "#52 = EDGE_CURVE('',#22,#22,#53,.F.);",
        )
        .replace(
            "#51 = ORIENTED_EDGE('',*,*,#52,.T.);",
            "#51 = ORIENTED_EDGE('',*,*,#52,.F.);",
        )
        .replace(
            "#82 = ORIENTED_EDGE('',*,*,#52,.F.);",
            "#82 = ORIENTED_EDGE('',*,*,#52,.T.);",
        );
    let table = Table::from_step(&source).unwrap();
    let shell = table
        .to_compressed_trimmed_shell(
            table.shell.values().next().unwrap(),
            StepModelSpace::AUTHORED,
        )
        .unwrap();
    let meshed = shell.triangulation(0.001);
    let stitched =
        monstertruck_meshing::tessellation::stitch_compressed_shell(&meshed, KERNEL_EPSILON)
            .expect("reversing a closed edge and its uses must preserve shared sample identities");
    assert_eq!(stitched.shell_condition(), ShellCondition::Closed);
}
