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
    for tolerance in [0.01, 0.001, 0.0001] {
        let meshed = shell.triangulation(tolerance);
        let dome = meshed.faces[0]
            .surface
            .as_ref()
            .expect("spherical face must tessellate");
        let area: f64 = dome
            .faces()
            .triangle_iter()
            .map(|tri| {
                let [a, b, c] = tri.map(|v| dome.positions()[v.pos]);
                (b - a).cross(c - a).magnitude() * 0.5
            })
            .sum();
        assert!(
            (area - 2.0 * std::f64::consts::PI * 0.13 * 0.057).abs() < 0.015,
            "dome area {area} at {tolerance}"
        );
    }
}
