//! Unit tests for the parent module.
//!
//! Split out of the module file so the source stays readable; the module
//! path is unchanged.

use super::*;
use crate::step::load::step_geometry::SurfaceCurveRepresentation as StepSurfaceCurveRepresentation;
use crate::step::load::step_geometry::{
    Curve2D, ElementarySurface, SurfaceCurve3D, SurfaceCurveAssociatedGeometry,
};
use monstertruck_geometry::prelude::{
    BoundedCurve, Line, ParametricCurve, ParametricSurface, Processor, RevolutionSurface,
    Tolerance, Vector3,
};
use std::f64::consts::TAU;

/// Loads `occt-cylinder.step` and builds its trimmed shell. The
/// cylinder fixture carries `PCURVE` entities on both planar and
/// cylindrical surfaces, so this exercises the `ToSameGeometry<Curve2D>`
/// load path end-to-end -- the unit tests in `step_geometry/geom_impls`
/// only verify the impls in isolation. At least one of the resulting
/// trim curves must be present (`Some(_)`) and at least one of them
/// must contain a 2D curve variant that comes through the conversion.
#[test]
fn pcurve_load_path_populates_trim_curves() -> anyhow::Result<()> {
    let step_string = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/step/occt-cylinder.step",
    ));
    let table = crate::step::load::Table::from_step(step_string)?;
    let step_shell = table
        .shell
        .values()
        .next()
        .ok_or_else(|| anyhow::anyhow!("the cylinder fixture must contain a STEP shell."))?;
    let trimmed = table.to_compressed_trimmed_shell(step_shell, StepModelSpace::AUTHORED)?;
    let total_edge_uses: usize = trimmed
        .faces
        .iter()
        .flat_map(|face| &face.boundaries)
        .map(std::vec::Vec::len)
        .sum();
    let trim_curves_present: usize = trimmed
        .faces
        .iter()
        .flat_map(|face| &face.boundaries)
        .flat_map(|wire| wire.iter())
        .filter(|edge_use| edge_use.trim_curve.is_some())
        .count();
    assert!(
        total_edge_uses > 0,
        "the cylinder fixture should have at least one edge-use after trimmed loading.",
    );
    assert!(
        trim_curves_present > 0,
        "at least one edge-use should carry a trim curve. \
         total edge-uses: {total_edge_uses}.",
    );
    Ok(())
}

/// A physical scale changes the entire model, but must not reinterpret the
/// surface parameter coordinates or lose original topology provenance.
#[test]
fn scaled_import_preserves_exact_trim_charts_and_provenance() -> anyhow::Result<()> {
    let source = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/step/occt-cylinder.step",
    ));
    let table = Table::from_step(source)?;
    let solid = table
        .manifold_solid_brep
        .values()
        .next()
        .ok_or_else(|| anyhow::anyhow!("source solid"))?;
    let original = table.to_compressed_trimmed_solid_import(solid, StepModelSpace::AUTHORED)?;
    let compare = |a: Point3, b: Point3, space: StepModelSpace| {
        let expected = space.point(a);
        assert!(
            expected.distance(b) <= 1.0e-8 * expected.to_vec().magnitude().max(1.0),
            "expected {expected:?}, found {b:?}"
        );
    };
    for scale in [0.001, 10.0, 25.4, 1000.0] {
        let space = StepModelSpace::new(scale).ok_or_else(|| anyhow::anyhow!("scale"))?;
        let normalized = table.to_compressed_trimmed_solid_import(solid, space)?;
        assert_eq!(original.provenance, normalized.provenance);
        assert_eq!(original.shell_reports, normalized.shell_reports);
        let mut trims = 0;
        for (a, b) in original
            .solid
            .boundaries
            .iter()
            .zip(&normalized.solid.boundaries)
        {
            assert_eq!(a.vertex_stable_ids, b.vertex_stable_ids);
            assert_eq!(a.edge_stable_ids, b.edge_stable_ids);
            assert_eq!(a.face_stable_ids, b.face_stable_ids);
            assert_eq!(a.vertices.len(), b.vertices.len());
            assert_eq!(a.edges.len(), b.edges.len());
            assert_eq!(a.faces.len(), b.faces.len());
            for (&p, &q) in a.vertices.iter().zip(&b.vertices) {
                compare(p, q, space);
            }
            for (p, q) in a.edges.iter().zip(&b.edges) {
                assert_eq!(p.vertices, q.vertices);
                let (lo, hi) = p.curve.range_tuple();
                let (lq, hq) = q.curve.range_tuple();
                for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    compare(
                        p.curve.evaluate(f64::mul_add(hi - lo, fraction, lo)),
                        q.curve.evaluate(f64::mul_add(hq - lq, fraction, lq)),
                        space,
                    );
                }
            }
            for (p, q) in a.faces.iter().zip(&b.faces) {
                assert_eq!(p.orientation, q.orientation);
                assert_eq!(p.boundaries.len(), q.boundaries.len());
                for (first, second) in p.boundaries.iter().zip(&q.boundaries) {
                    assert_eq!(first.len(), second.len());
                    for (left, right) in first.iter().zip(second) {
                        assert_eq!(left.index, right.index);
                        assert_eq!(left.orientation, right.orientation);
                        match (&left.trim_curve, &right.trim_curve) {
                            (None, None) => {}
                            (Some(left), Some(right)) => {
                                trims += 1;
                                let (lo, hi) = left.range_tuple();
                                let (lq, hq) = right.range_tuple();
                                for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
                                    let t = f64::mul_add(hi - lo, fraction, lo);
                                    let u = f64::mul_add(hq - lq, fraction, lq);
                                    assert!(
                                        left.curve()
                                            .evaluate(t)
                                            .distance(right.curve().evaluate(u))
                                            <= 1.0e-8
                                    );
                                    compare(left.evaluate(t), right.evaluate(u), space);
                                }
                            }
                            _ => anyhow::bail!("scaled import changed authored trim availability"),
                        }
                    }
                }
            }
        }
        assert!(trims > 0);
    }
    Ok(())
}

#[test]
fn trimmed_solid_report_is_aligned_with_boundaries() -> anyhow::Result<()> {
    let step_string = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/step/occt-cylinder.step",
    ));
    let table = crate::step::load::Table::from_step(step_string)?;
    let step_solid = table
        .manifold_solid_brep
        .values()
        .next()
        .ok_or_else(|| anyhow::anyhow!("the cylinder fixture must contain a STEP solid."))?;

    let (trimmed, reports) =
        table.to_compressed_trimmed_solid_reported(step_solid, StepModelSpace::AUTHORED)?;
    assert_eq!(trimmed.boundaries.len(), reports.len());
    assert_eq!(trimmed.boundaries.len(), 1);
    assert_eq!(
        table.to_compressed_trimmed_solid(step_solid, StepModelSpace::AUTHORED)?,
        trimmed,
        "the compatibility wrapper must discard only the report",
    );
    Ok(())
}

#[test]
fn trimmed_solid_import_assigns_stable_identity_and_provenance() -> anyhow::Result<()> {
    let step_string = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/step/occt-cylinder.step",
    ));
    let table = crate::step::load::Table::from_step(step_string)?;
    let step_solid = table
        .manifold_solid_brep
        .values()
        .next()
        .ok_or_else(|| anyhow::anyhow!("the cylinder fixture must contain a STEP solid."))?;

    let import = table.to_compressed_trimmed_solid_import(step_solid, StepModelSpace::AUTHORED)?;
    assert_eq!(import.solid.boundaries.len(), import.shell_reports.len());

    let mut vertex_count = 0usize;
    let mut edge_count = 0usize;
    let mut face_count = 0usize;
    let mut max_stable_id = 0u64;
    for shell in &import.solid.boundaries {
        let vertex_ids = shell
            .vertex_stable_ids
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("imported vertices must carry stable IDs"))?;
        let edge_ids = shell
            .edge_stable_ids
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("imported edges must carry stable IDs"))?;
        let face_ids = shell
            .face_stable_ids
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("imported faces must carry stable IDs"))?;
        assert_eq!(vertex_ids.len(), shell.vertices.len());
        assert_eq!(edge_ids.len(), shell.edges.len());
        assert_eq!(face_ids.len(), shell.faces.len());
        for id in vertex_ids.iter().chain(edge_ids).chain(face_ids) {
            assert!(id.is_assigned());
            max_stable_id = max_stable_id.max(id.raw());
        }
        vertex_count += shell.vertices.len();
        edge_count += shell.edges.len();
        face_count += shell.faces.len();
    }

    assert_eq!(import.provenance.vertices.len(), vertex_count);
    assert_eq!(import.provenance.edges.len(), edge_count);
    assert_eq!(import.provenance.faces.len(), face_count);
    assert!(
        import
            .provenance
            .vertices
            .iter()
            .all(|entry| entry.stable_id.is_assigned())
    );
    assert!(
        import
            .provenance
            .edges
            .iter()
            .all(|entry| entry.stable_id.is_assigned())
    );
    assert!(
        import
            .provenance
            .faces
            .iter()
            .all(|entry| entry.stable_id.is_assigned())
    );
    assert!(
        import
            .solid
            .id_allocator
            .as_ref()
            .is_some_and(|allocator| allocator.peek() > max_stable_id),
        "the retained allocator must continue above every imported stable ID",
    );
    Ok(())
}

#[test]
fn plain_and_trimmed_solid_imports_assign_the_same_source_identity() -> anyhow::Result<()> {
    let step_string = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/step/occt-cylinder.step",
    ));
    let table = crate::step::load::Table::from_step(step_string)?;
    let step_solid = table
        .manifold_solid_brep
        .values()
        .next()
        .ok_or_else(|| anyhow::anyhow!("the cylinder fixture must contain a STEP solid."))?;

    let plain = table.to_compressed_solid_import(step_solid, StepModelSpace::AUTHORED)?;
    let trimmed = table.to_compressed_trimmed_solid_import(step_solid, StepModelSpace::AUTHORED)?;
    assert_eq!(plain.provenance, trimmed.provenance);
    assert_eq!(plain.shell_reports, trimmed.shell_reports);
    Ok(())
}

#[test]
fn shared_solid_import_preserves_identity_across_void_boundaries() -> anyhow::Result<()> {
    let step_string = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/step/occt-cylinder.step",
    ));
    let table = Table::from_step(step_string)?;
    let mut solid = table
        .manifold_solid_brep
        .values()
        .next()
        .ok_or_else(|| anyhow::anyhow!("the cylinder fixture must contain a STEP solid"))?
        .clone();

    // Repeat a source shell as a synthetic void to exercise the shared
    // allocator/provenance domain without depending on a particular void fixture.
    // This verifies import bookkeeping, not the validity of a B-rep cavity.
    let PlaceHolder::Ref(Name::Entity(outer_id)) = &solid.outer else {
        anyhow::bail!("the fixture must reference an outer shell");
    };
    let outer_id = *outer_id;
    solid.voids.push(PlaceHolder::Ref(Name::Entity(outer_id)));

    let plain = table.to_compressed_solid_import(&solid, StepModelSpace::AUTHORED)?;
    let trimmed = table.to_compressed_trimmed_solid_import(&solid, StepModelSpace::AUTHORED)?;
    assert_eq!(plain.solid.boundaries.len(), 2);
    assert_eq!(trimmed.solid.boundaries.len(), 2);
    assert_eq!(plain.shell_reports, trimmed.shell_reports);
    assert_eq!(plain.provenance, trimmed.provenance);
    for boundaries in [
        (
            &plain.solid.boundaries[0].vertex_stable_ids,
            &plain.solid.boundaries[1].vertex_stable_ids,
            &plain.solid.boundaries[0].edge_stable_ids,
            &plain.solid.boundaries[1].edge_stable_ids,
            &plain.solid.boundaries[0].face_stable_ids,
            &plain.solid.boundaries[1].face_stable_ids,
        ),
        (
            &trimmed.solid.boundaries[0].vertex_stable_ids,
            &trimmed.solid.boundaries[1].vertex_stable_ids,
            &trimmed.solid.boundaries[0].edge_stable_ids,
            &trimmed.solid.boundaries[1].edge_stable_ids,
            &trimmed.solid.boundaries[0].face_stable_ids,
            &trimmed.solid.boundaries[1].face_stable_ids,
        ),
    ] {
        assert_eq!(boundaries.0, boundaries.1);
        assert_eq!(boundaries.2, boundaries.3);
        assert_eq!(boundaries.4, boundaries.5);
    }
    Ok(())
}

#[test]
fn solid_import_rejects_unresolvable_outer_and_void_shells() -> anyhow::Result<()> {
    let step_string = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../resources/step/occt-cylinder.step",
    ));
    let table = Table::from_step(step_string)?;
    let solid = table
        .manifold_solid_brep
        .values()
        .next()
        .ok_or_else(|| anyhow::anyhow!("the cylinder fixture must contain a STEP solid"))?;

    let mut broken_outer = solid.clone();
    broken_outer.outer = PlaceHolder::Ref(Name::Entity(u64::MAX));
    let mut broken_void = solid.clone();
    broken_void
        .voids
        .push(PlaceHolder::Ref(Name::Entity(u64::MAX)));

    for malformed in [&broken_outer, &broken_void] {
        assert!(
            table
                .to_compressed_solid_import(malformed, StepModelSpace::AUTHORED)
                .is_err()
        );
        assert!(
            table
                .to_compressed_trimmed_solid_import(malformed, StepModelSpace::AUTHORED)
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn stable_id_assigner_reuses_source_identity_only_for_named_sources() -> anyhow::Result<()> {
    let mut assigner = StableIdAssigner::default();
    let named = assigner.id_for_source(Some(42))?;
    assert_eq!(assigner.id_for_source(Some(42))?, named);

    let first_owned = assigner.id_for_source(None)?;
    let second_owned = assigner.id_for_source(None)?;
    assert_ne!(named, first_owned);
    assert_ne!(first_owned, second_owned);
    Ok(())
}

fn cylinder_surface() -> Surface {
    let axis = Vector3::unit_z();
    let center = Point3::origin();
    let point = Point3::new(1.0, 0.0, 0.0);
    let line = Line(point, point + axis);
    let mut surface = Processor::new(RevolutionSurface::by_revolution(line, center, axis));
    // STEP cylinder convention: longitude U, axial coordinate V.
    surface.invert();
    Surface::Elementary(ElementarySurface::CylindricalSurface(surface))
}

fn line_pcurve(surface: &Surface, u: f64) -> step_geometry::StepParameterCurve {
    step_geometry::StepParameterCurve::new(
        Box::new(Curve2D::Line(Line(
            Point2::new(u, 0.0),
            Point2::new(u, 1.0),
        ))),
        Box::new(surface.clone()),
    )
}

fn seam_curve(surface: &Surface) -> Curve3D {
    let leader = Curve3D::Line(Line(surface.evaluate(0.0, 0.0), surface.evaluate(0.0, 1.0)));
    Curve3D::SurfaceCurve(SurfaceCurve3D::new(
        StepSurfaceCurveKind::Seam,
        Box::new(leader),
        vec![
            SurfaceCurveAssociatedGeometry::ParameterCurve(line_pcurve(surface, 0.0)),
            SurfaceCurveAssociatedGeometry::ParameterCurve(line_pcurve(surface, TAU)),
        ],
        StepSurfaceCurveRepresentation::ParameterCurve1,
    ))
}

#[test]
fn seam_curve_opposite_orientations_use_opposite_parameter_curves() {
    let surface = cylinder_surface();
    let curve = seam_curve(&surface);

    let forward = Table::exact_trim_curve_on(&curve, &surface, true)
        .expect("forward trim curve should exist");
    let backward = Table::exact_trim_curve_on(&curve, &surface, false)
        .expect("backward trim curve should exist");

    let forward_start = forward.curve().evaluate(forward.curve().range_tuple().0);
    let backward_start = backward.curve().evaluate(backward.curve().range_tuple().0);

    assert!(forward_start.x.near(&0.0));
    assert!(backward_start.x.near(&TAU));
}

#[test]
fn unbounded_line_seam_is_restricted_to_the_spatial_edge_and_preserves_both_branches() {
    let surface = cylinder_surface();
    let leader = Curve3D::Line(Line(surface.evaluate(0.0, 0.2), surface.evaluate(0.0, 0.8)));
    let unbounded = |longitude| {
        step_geometry::StepParameterCurve::new(
            Box::new(Curve2D::Line(Line(
                Point2::new(longitude, -30.0),
                Point2::new(longitude, -28.0),
            ))),
            Box::new(surface.clone()),
        )
    };
    let curve = Curve3D::SurfaceCurve(SurfaceCurve3D::new(
        StepSurfaceCurveKind::Seam,
        Box::new(leader),
        vec![
            SurfaceCurveAssociatedGeometry::ParameterCurve(unbounded(0.0)),
            SurfaceCurveAssociatedGeometry::ParameterCurve(unbounded(TAU)),
        ],
        StepSurfaceCurveRepresentation::ParameterCurve0,
    ));
    for (forward, longitude, start, end) in [(true, 0.0, 0.2_f64, 0.8), (false, TAU, 0.8, 0.2)] {
        let trim =
            Table::exact_trim_curve_on(&curve, &surface, forward).expect("bounded seam trim");
        let (t0, t1) = trim.curve().range_tuple();
        for index in 0..=8 {
            let fraction = f64::from(index) / 8.0;
            let uv = trim.curve().evaluate((t1 - t0).mul_add(fraction, t0));
            assert!(uv.x.near(&longitude));
            assert!(uv.y.near(&(end - start).mul_add(fraction, start)));
        }
    }
}
