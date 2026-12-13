//! Fast authored regression for exact SSI trim attachment. The public
//! difference and independent solid-angle occupancy oracle live in the
//! corresponding `boolean/ssi_radial_slot.rs` integration test.
use super::*;
use monstertruck_modeling::{Curve, Solid as ModelingSolid, Surface};

#[path = "../../../tests/fixtures/radial_slot.rs"]
mod fixture;

fn authored_operands() -> (ModelingSolid, ModelingSolid) {
    fixture::operands().expect("authored native radial slot operands")
}

/// Locate the original pair of semicylindrical faces by the independently
/// authored radius and axial trims, without depending on builder numbering.
fn cylinder_faces(
    host: &ModelingSolid,
    radius: f64,
    bottom: f64,
    top: f64,
) -> Vec<monstertruck_modeling::Face> {
    let close = |a: f64, b: f64| (a - b).abs() < 1e-8;
    let faces = host.boundaries()[0]
        .iter()
        .filter(|face| {
            let points = face
                .vertex_iter()
                .map(|vertex| vertex.point())
                .collect::<Vec<_>>();
            let (lo, hi) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), point| {
                    (lo.min(point.z), hi.max(point.z))
                });
            close(lo, bottom)
                && close(hi, top)
                && points.iter().all(|point| {
                    close(
                        (point.x - fixture::AXIS_X).hypot(point.y - fixture::AXIS_Y),
                        radius,
                    )
                })
        })
        .cloned()
        .collect::<Vec<_>>();
    assert_eq!(faces.len(), 2, "expected authored semicylinder pair");
    faces
}

type RadialFaceSplits = (
    loops_store::InterfaceLoops<AltCurve<Curve, Surface>>,
    AltCurveShell<Curve, Surface>,
    AltCurveShell<Curve, Surface>,
);

fn split_original_faces(
    source: &Shell<Point3, Curve, Surface>,
    cutter: &Shell<Point3, Curve, Surface>,
    source_face: usize,
) -> RadialFaceSplits {
    let numeric =
        monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length;
    let mesh_seed = BooleanTolerance::new(numeric).mesh_seed;
    let polygon0 = source.triangulation(mesh_seed);
    let polygon1 = cutter.triangulation(mesh_seed);
    let geom0: AltCurveShell<Curve, Surface> = source.mapped(
        |point| *point,
        |curve| Alternative::FirstType(curve.clone()),
        Clone::clone,
    );
    let geom1: AltCurveShell<Curve, Surface> = cutter.mapped(
        |point| *point,
        |curve| Alternative::FirstType(curve.clone()),
        Clone::clone,
    );
    let loops =
        loops_store::create_loops_stores(&geom0, &polygon0, &geom1, &polygon1, numeric, true)
            .unwrap_or_else(|| panic!("authored radial slot face {source_face} SSI lost"));
    (loops, geom0, geom1)
}

#[test]
fn radial_slot_bore_ssi_endpoints_remain_on_original_exact_trims() {
    let (host, cutter) = authored_operands();
    // The first half of the narrow bore is exactly cut at its original axial
    // end trims. The box cutter extends 0.0001 mm farther in that direction.
    let bore = Shell::from(vec![
        cylinder_faces(&host, fixture::BORE_RADIUS, 0., fixture::BORE_TOP)[0].clone(),
    ]);
    let original_bounds = bore[0]
        .vertex_iter()
        .map(|vertex| vertex.point().z)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), z| {
            (lo.min(z), hi.max(z))
        });
    let (loops, geom, _) = split_original_faces(&bore, &cutter.boundaries()[0], 0);
    let wires = &loops.geom[0][0];
    assert_eq!(
        wires.iter().map(|wire| wire.len()).collect::<Vec<_>>(),
        [4, 4]
    );
    for edge in wires.iter().flat_map(|wire| wire.iter()) {
        assert!(edge.is_geometric_consistent());
    }
    for vertex in wires.iter().flat_map(|wire| wire.vertex_iter()) {
        let z = vertex.point().z;
        assert!(z >= original_bounds.0 - 1.0e-6);
        assert!(z <= original_bounds.1 + 1.0e-6);
    }
    let numeric =
        monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length;
    let regions =
        divide_face::divide_faces(&geom, &loops.geom[0], loops.sampled[0].as_ref(), numeric)
            .expect("original bore remains divisible after exact SSI attachment");
    assert_eq!(regions.all_regions().len(), 2);
}

#[test]
fn radial_slot_curved_ssi_arcs_partition_the_flat_cutter_cap() {
    let (host, cutter) = authored_operands();
    // Both semicylinders cross the upper cutter cap, with intersection
    // leaders overrunning its side trims by sampled marching error.
    let source = Shell::from(cylinder_faces(&host, fixture::ROOT_RADIUS, 2., 4.5));
    let faces = cutter.boundaries()[0]
        .iter()
        .filter(|face| {
            face.vertex_iter()
                .all(|vertex| (vertex.point().z - fixture::ROOT_Z).abs() < 1e-8)
        })
        .cloned()
        .collect::<Vec<_>>();
    assert_eq!(faces.len(), 1);
    let cap = Shell::from(faces);
    let (loops, _, geom) = split_original_faces(&source, &cap, 0);
    assert_eq!(
        loops.geom[1][0]
            .iter()
            .map(|wire| wire.len())
            .collect::<Vec<_>>(),
        [5, 5]
    );
    let numeric =
        monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.boolean_default_numeric_length;
    let regions =
        divide_face::divide_faces(&geom, &loops.geom[1], loops.sampled[1].as_ref(), numeric)
            .expect("curved intersection arcs must separate cap material regions");
    assert_eq!(regions.all_regions().len(), 2);
}
