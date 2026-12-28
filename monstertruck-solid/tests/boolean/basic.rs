use super::common::*;
use anyhow::Result;
use monstertruck_meshing::prelude::*;
use monstertruck_modeling::*;

#[test]
fn union_of_overlapping_cubes() -> Result<()> {
    // Two unit cubes overlapping in a `0.5` cube: `2 - 0.5^3 = 1.875`.
    let a = unit_cube(Point3::origin());
    let b = unit_cube(Point3::new(0.5, 0.5, 0.5));
    let result = monstertruck_solid::or(&a, &b, monstertruck_solid::GeometryPolicy::standard(TOL))?;
    assert_solid("union of overlapping cubes", &result, 1.875)
}

#[test]
fn intersection_of_overlapping_cubes() -> Result<()> {
    // The shared `0.5` cube: `0.5^3 = 0.125`.
    let a = unit_cube(Point3::origin());
    let b = unit_cube(Point3::new(0.5, 0.5, 0.5));
    let result =
        monstertruck_solid::and(&a, &b, monstertruck_solid::GeometryPolicy::standard(TOL))?;
    assert_solid("intersection of overlapping cubes", &result, 0.125)
}

#[test]
fn difference_of_overlapping_cubes() -> Result<()> {
    // First cube minus the shared region: `1 - 0.125 = 0.875`.
    let a = unit_cube(Point3::origin());
    let b = unit_cube(Point3::new(0.5, 0.5, 0.5));
    let result =
        monstertruck_solid::difference(&a, &b, monstertruck_solid::GeometryPolicy::standard(TOL))?;
    assert_solid("difference of overlapping cubes", &result, 0.875)
}

#[test]
fn cube_minus_column() -> Result<()> {
    // Unit cube with a `0.4 x 0.4` column punched through: `1 - 0.4^2 = 0.84`.
    let cube = unit_cube(Point3::origin());
    let column = square_column(0.5, 0.5, 0.2);
    let result = monstertruck_solid::difference(
        &cube,
        &column,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        result.boundaries().len() == 1,
        "through-column subtraction must produce one connected boundary shell, got {}",
        result.boundaries().len(),
    );
    anyhow::ensure!(
        result.face_iter().count() == 10,
        "through-column subtraction must produce 10 faces, got {}",
        result.face_iter().count(),
    );
    assert_solid("cube minus square column", &result, 0.84)
}

#[test]
fn profile_generated_difference_matrix() -> Result<()> {
    fn profile_box(min: Point3, max: Point3) -> Result<Solid> {
        let v = builder::vertices([
            Point3::new(min.x, min.y, min.z),
            Point3::new(max.x, min.y, min.z),
            Point3::new(max.x, max.y, min.z),
            Point3::new(min.x, max.y, min.z),
        ]);
        let wire: Wire = vec![
            builder::line(&v[0], &v[1]),
            builder::line(&v[1], &v[2]),
            builder::line(&v[2], &v[3]),
            builder::line(&v[3], &v[0]),
        ]
        .into();
        profile::solid_from_planar_profile::<Curve, Surface>(
            vec![wire],
            Vector3::new(0.0, 0.0, max.z - min.z),
        )
        .map_err(Into::into)
    }

    let primitive_host: Solid = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 6.0, 2.0),
    ]));
    let primitive_cutter: Solid = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(3.0, 2.0, -1.0),
        Point3::new(7.0, 4.0, 3.0),
    ]));
    let profile_host = profile_box(Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 6.0, 2.0))?;
    let profile_cutter = profile_box(Point3::new(3.0, 2.0, -1.0), Point3::new(7.0, 4.0, 3.0))?;
    let profile_cutter_at_origin =
        profile_box(Point3::new(3.0, 2.0, 0.0), Point3::new(7.0, 4.0, 4.0))?;
    let transformed_profile_cutter = builder::transformed(
        &profile_cutter_at_origin,
        Matrix4::new_translation(&Vector3::new(0.0, 0.0, -1.0)),
    );

    for (label, solid) in [
        ("primitive_host", &primitive_host),
        ("primitive_cutter", &primitive_cutter),
        ("profile_host", &profile_host),
        ("profile_cutter", &profile_cutter),
        ("transformed_profile_cutter", &transformed_profile_cutter),
    ] {
        eprintln!(
            "input_shell {label} condition={:?} consistent={}",
            solid.boundaries()[0].shell_condition(),
            solid.is_geometric_consistent(),
        );
    }

    for (label, host, cutter) in [
        ("primitive/primitive", &primitive_host, &primitive_cutter),
        ("profile/primitive", &profile_host, &primitive_cutter),
        ("primitive/profile", &primitive_host, &profile_cutter),
        ("profile/profile", &profile_host, &profile_cutter),
        (
            "profile/transformed-profile",
            &profile_host,
            &transformed_profile_cutter,
        ),
    ] {
        match monstertruck_solid::difference(
            host,
            cutter,
            monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
        ) {
            Ok(result) => {
                eprintln!("{label}: ok");
                assert_solid(label, &result, 104.0)?;
            }
            Err(error) => eprintln!("{label}: {error:?}"),
        }
    }

    // Keep the downstream construction as the actual regression assertion.
    let result = monstertruck_solid::difference(
        &profile_host,
        &transformed_profile_cutter,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    assert_solid(
        "profile-generated box minus transformed column",
        &result,
        104.0,
    )
}

#[test]
fn cube_minus_enclosed_cube_preserves_inward_cavity_orientation() -> Result<()> {
    let outer = unit_cube(Point3::origin());
    let inner: Solid = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.25, 0.25, 0.25),
        Point3::new(0.75, 0.75, 0.75),
    ]));
    let result = monstertruck_solid::difference(
        &outer,
        &inner,
        monstertruck_solid::GeometryPolicy::standard(TOL),
    )?;
    anyhow::ensure!(
        result.boundaries().len() == 2,
        "enclosed subtraction must produce outer and cavity boundary shells"
    );
    assert_solid("cube minus enclosed cube", &result, 0.875)
}

/// Regression for a radial slot cut from a solid of revolution.
///
/// The cutter reaches the revolution axis and exits through the top end.
/// A source profile traversed in the opposite direction produces a perfectly
/// closed but *inward*-oriented shell. `Solid::new` checks topology, not the
/// geometry's signed material orientation; feeding such a complemented shell
/// to a material Boolean makes the signed interior classifier reject it.
/// Use the outward-oriented generating profile, then verify the removed
/// analytic material volume as well as manifold closure.
#[test]
fn revolved_cylinder_minus_axis_touching_radial_slot() -> Result<()> {
    let vertices = builder::vertices([
        Point3::new(0.0, 0.0, -2.0),
        Point3::new(2.0, 0.0, -2.0),
        Point3::new(2.0, 0.0, 2.0),
        Point3::new(0.0, 0.0, 2.0),
    ]);
    // Use the axis-aware wire revolution path. Generic face revolution would
    // sweep the closing on-axis edge into zero-length topology, which is not a
    // valid input for testing the Boolean itself.
    let profile: Wire = vec![
        builder::line(&vertices[0], &vertices[1]),
        builder::line(&vertices[1], &vertices[2]),
        builder::line(&vertices[2], &vertices[3]),
    ]
    .into();
    // A wire's traversal direction controls the solid's material-facing
    // orientation. The original profile generated an inward (negative
    // winding) shell despite being a closed manifold; CSG accepts outward
    // material boundaries, not complemented solids.
    let outward_profile = profile.inverse();
    let shell: Shell = builder::revolve_wire(
        &outward_profile,
        Point3::origin(),
        Vector3::z(),
        builder::SweepAngle::Closed,
        2,
    )?;
    let host = Solid::new(vec![shell])?;
    anyhow::ensure!(
        host.is_geometric_consistent(),
        "axis-aware revolved host is not geometrically consistent"
    );

    let cutter: Solid = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.0, -0.25, 1.0),
        Point3::new(2.0001, 0.25, 2.0001),
    ]));

    let result = monstertruck_solid::difference(
        &host,
        &cutter,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(
        !result.boundaries().is_empty(),
        "radial-slot difference returned an empty solid"
    );
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "radial-slot difference returned inconsistent topology"
    );

    // The planar slot removes a circular disk segment on each Z slice from
    // z=1 to 2. Compare the *removed* volume against the exact section
    // integral, so meshing bias in the unchanged cylinder cancels.
    let half_slot_width: f64 = 0.25;
    let cylinder_radius: f64 = 2.0;
    let expected_removed = cylinder_radius.powi(2).mul_add(
        (half_slot_width / cylinder_radius).asin(),
        half_slot_width
            * half_slot_width
                .mul_add(-half_slot_width, cylinder_radius.powi(2))
                .sqrt(),
    );
    let host_volume = host.triangulation(0.01).to_polygon().volume();
    let result_volume = result.triangulation(0.01).to_polygon().volume();
    let removed_volume = host_volume - result_volume;
    anyhow::ensure!(
        host_volume > result_volume && result_volume > 0.0,
        "radial-slot subtraction must preserve positively oriented material: host={host_volume}, result={result_volume}"
    );
    anyhow::ensure!(
        (removed_volume - expected_removed).abs() < 0.025,
        "radial-slot subtraction removed {removed_volume:.6} cubic units instead of {expected_removed:.6}"
    );
    Ok(())
}

#[test]
fn union_of_end_to_end_cylinders_with_full_circular_interface() -> Result<()> {
    let a = unit_cylinder_y(0.0)?;
    let b = unit_cylinder_y(1.0)?;
    let result = monstertruck_solid::or(
        &a,
        &b,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    anyhow::ensure!(result.boundaries().len() == 1, "union must have one shell");
    anyhow::ensure!(
        result.is_geometric_consistent(),
        "union must be geometrically consistent"
    );
    Ok(())
}

#[test]
fn union_of_coaxial_overlapping_boxes_with_coplanar_sides() -> Result<()> {
    let a = unit_cube(Point3::origin());
    let b = unit_cube(Point3::new(0.0, 0.0, 0.5));
    let result =
        monstertruck_solid::or(&a, &b, monstertruck_solid::GeometryPolicy::standard(1.0e-6))?;
    assert_solid("union of coaxial overlapping boxes", &result, 1.5)
}

#[test]
fn intersection_of_coaxial_overlapping_boxes_with_coplanar_sides() -> Result<()> {
    let a = unit_cube(Point3::origin());
    let b = unit_cube(Point3::new(0.0, 0.0, 0.5));
    let result =
        monstertruck_solid::and(&a, &b, monstertruck_solid::GeometryPolicy::standard(1.0e-6))?;
    assert_solid("intersection of coaxial overlapping boxes", &result, 0.5)
}

/// Two volumes touch only across a partially overlapping planar interface.
/// Neither contact-face polygon contains a vertex of the other polygon:
/// their footprints cross. The interface must be imprinted and removed.
#[test]
fn union_of_orthogonal_boxes_touching_across_partial_face() -> Result<()> {
    let base: Solid = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 2.0, 1.0),
    ]));
    let cap: Solid = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.5, -1.0, 1.0),
        Point3::new(1.5, 3.0, 2.0),
    ]));
    for (left, right) in [(&base, &cap), (&cap, &base)] {
        let joined = monstertruck_solid::or(
            left,
            right,
            monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
        )?;
        anyhow::ensure!(
            joined.boundaries().len() == 1,
            "partial-face union must be connected"
        );
        assert_solid("partial-face planar-contact union", &joined, 8.0)?;
    }
    Ok(())
}

/// A hooked prism touches the underside of a hollow rectangular extrusion
/// through a planar strip opening into its central aperture. A label-only
/// Boolean result can be a perfectly closed copy of *just the hook*, so
/// topology validity alone is not evidence that the entire union survived.
#[test]
fn union_of_hollow_tube_and_underslung_hook_preserves_both_volumes() -> Result<()> {
    fn polygon(points: &[Point3]) -> Wire {
        let vertices = builder::vertices(points.iter().copied());
        (0..vertices.len())
            .map(|i| builder::line(&vertices[i], &vertices[(i + 1) % vertices.len()]))
            .collect::<Vec<_>>()
            .into()
    }
    let rect = |x0: f64, y0: f64, x1: f64, y1: f64| {
        polygon(&[
            Point3::new(x0, y0, 0.0),
            Point3::new(x1, y0, 0.0),
            Point3::new(x1, y1, 0.0),
            Point3::new(x0, y1, 0.0),
        ])
    };
    let tube = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![rect(0.0, 0.0, 1.36, 1.36), rect(0.2, 0.2, 1.16, 1.16)],
        Vector3::new(0.0, 0.0, 2.5),
    )?;
    // Cross-section in YZ, with its upper contact strip on Z=0.
    let yz = [
        (0.0, 0.0),
        (0.0, -0.219_021_120_132_902),
        (0.58, -0.439_021_120_132_9),
        (0.58, -0.52),
        (0.78, -0.52),
        (0.78, -0.300_978_879_867_095),
        (0.2, -0.080_978_879_867_097),
        (0.2, 0.0),
    ];
    let hook = profile::solid_from_planar_profile::<Curve, Surface>(
        vec![polygon(&yz.map(|(y, z)| Point3::new(0.43, y, z)))],
        Vector3::new(0.5, 0.0, 0.0),
    )?;
    let section_area = yz
        .iter()
        .enumerate()
        .map(|(i, &(y0, z0))| {
            let (y1, z1) = yz[(i + 1) % yz.len()];
            f64::mul_add(y1, -z0, y0 * z1)
        })
        .sum::<f64>()
        .abs()
        * 0.5;
    let expected = f64::mul_add(
        section_area,
        0.5,
        0.96_f64.mul_add(-0.96_f64, 1.36_f64.powi(2)) * 2.5,
    );
    for (lhs, rhs) in [(&tube, &hook), (&hook, &tube)] {
        let result = monstertruck_solid::or(
            lhs,
            rhs,
            monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
        )?;
        anyhow::ensure!(result.boundaries().len() == 1);
        anyhow::ensure!(result.is_geometric_consistent());
        assert_solid("hollow-tube-and-hook union", &result, expected)?;
    }
    Ok(())
}

#[test]
fn four_component_union_can_join_disconnected_prefix() -> Result<()> {
    let separated = [
        unit_cube(Point3::new(0.0, 0.0, 0.0)),
        unit_cube(Point3::new(3.0, 0.0, 0.0)),
        unit_cube(Point3::new(6.0, 0.0, 0.0)),
    ];
    let v = builder::vertex(Point3::new(0.5, 0.25, 0.25));
    let e = builder::extrude(&v, Vector3::x() * 6.0);
    let f = builder::extrude(&e, Vector3::y() * 0.5);
    let bridge = builder::extrude(&f, Vector3::z() * 0.5);
    let policy = monstertruck_solid::GeometryPolicy::standard(STRICT_TOL);

    let mut separated_first = separated[0].clone();
    for component in &separated[1..] {
        separated_first = monstertruck_solid::or(&separated_first, component, policy)?;
    }
    anyhow::ensure!(
        separated_first.boundaries().len() == 3,
        "three disjoint solids must remain three real boundary shells"
    );
    separated_first = monstertruck_solid::or(&separated_first, &bridge, policy)?;
    anyhow::ensure!(
        separated_first.boundaries().len() == 1 && separated_first.is_geometric_consistent(),
        "bridging the disjoint components must produce one valid solid"
    );

    let mut bridge_first = bridge;
    for component in &separated {
        bridge_first = monstertruck_solid::or(&bridge_first, component, policy)?;
    }
    anyhow::ensure!(
        bridge_first.boundaries().len() == 1 && bridge_first.is_geometric_consistent(),
        "the same union with the connector first must also be valid"
    );
    assert_solid("disconnected first then bridged", &separated_first, 4.0)?;
    assert_solid("bridged first then disconnected", &bridge_first, 4.0)?;
    Ok(())
}

#[test]
fn boolean_operands_with_cavities_use_signed_material() -> Result<()> {
    let outer = unit_cube(Point3::origin());
    let cavity = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.25, 0.25, 0.25),
        Point3::new(0.75, 0.75, 0.75),
    ]));
    let island = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.375, 0.375, 0.375),
        Point3::new(0.625, 0.625, 0.625),
    ]));
    let policy = monstertruck_solid::GeometryPolicy::standard(STRICT_TOL);
    let hollow = monstertruck_solid::difference(&outer, &cavity, policy)?;
    assert_solid("hollow", &hollow, 0.875)?;
    for (lhs, rhs) in [(&hollow, &island), (&island, &hollow)] {
        let intersection = monstertruck_solid::and(lhs, rhs, policy)?;
        anyhow::ensure!(intersection.is_empty(), "the island occupies only the void");
        let union = monstertruck_solid::or(lhs, rhs, policy)?;
        assert_eq!(union.boundaries().len(), 3);
        assert_solid(
            "material with an isolated island in its void",
            &union,
            0.890_625,
        )?;
        let mesh = union.triangulation(0.01).to_polygon();
        let mut contains = prepare_solid_angle_contains(&mesh);
        assert!(contains(Point3::new(0.5, 0.5, 0.5)));
        assert!(!contains(Point3::new(0.3, 0.3, 0.3)));
        assert!(contains(Point3::new(0.1, 0.1, 0.1)));
    }
    let xor = monstertruck_solid::symmetric_difference(&hollow, &island, policy)?;
    assert_solid(
        "symmetric difference with an island in a void",
        &xor,
        0.890_625,
    )?;
    let residual = monstertruck_solid::difference(&hollow, &island, policy)?;
    assert_solid("subtracting material in a void", &residual, 0.875)?;
    let residual = monstertruck_solid::difference(&island, &hollow, policy)?;
    assert_solid(
        "subtracting a hollow operand from its island",
        &residual,
        0.015_625,
    )
}

#[test]
fn intersection_and_difference_cover_every_disjoint_component() -> Result<()> {
    let first = unit_cube(Point3::origin());
    let second = unit_cube(Point3::new(3.0, 0.0, 0.0));
    let cutter = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.5, 0.25, 0.25),
        Point3::new(3.5, 0.75, 0.75),
    ]));
    let policy = monstertruck_solid::GeometryPolicy::standard(STRICT_TOL);
    let disjoint = monstertruck_solid::or(&first, &second, policy)?;
    assert_eq!(disjoint.boundaries().len(), 2);
    for (lhs, rhs) in [(&disjoint, &cutter), (&cutter, &disjoint)] {
        let intersection = monstertruck_solid::and(lhs, rhs, policy)?;
        assert_eq!(intersection.boundaries().len(), 2);
        assert_solid("intersection through both components", &intersection, 0.25)?;
    }
    let remainder = monstertruck_solid::difference(&disjoint, &cutter, policy)?;
    assert_eq!(remainder.boundaries().len(), 2);
    assert_solid("difference cuts both components", &remainder, 1.75)?;
    let reverse = monstertruck_solid::difference(&cutter, &disjoint, policy)?;
    assert_solid("difference removes both disjoint ends", &reverse, 0.5)
}

#[test]
fn xor_crossing_disconnected_components_preserves_material_and_manifold_sheets() -> Result<()> {
    let first = unit_cube(Point3::origin());
    let second = unit_cube(Point3::new(3.0, 0.0, 0.0));
    let cutter = primitive::cuboid(BoundingBox::from_iter([
        Point3::new(0.5, 0.25, 0.25),
        Point3::new(3.5, 0.75, 0.75),
    ]));
    let policy = monstertruck_solid::GeometryPolicy::standard(STRICT_TOL);
    let disjoint = monstertruck_solid::or(&first, &second, policy)?;
    for rotation in [0.0, 0.37] {
        let axis = Vector3::new(1.0, 2.0, 3.0).normalize();
        let transform = monstertruck_core::Rotation3::from_axis_angle(
            &monstertruck_core::Unit::new_unchecked(axis),
            rotation,
        )
        .to_homogeneous();
        let lhs = builder::transformed(&disjoint, transform);
        let rhs = builder::transformed(&cutter, transform);
        for (lhs, rhs) in [(&lhs, &rhs), (&rhs, &lhs)] {
            let result = monstertruck_solid::symmetric_difference(lhs, rhs, policy)?;
            assert_eq!(result.boundaries().len(), 3);
            assert!(result.is_geometric_consistent());
            let mut used_edges = std::collections::HashSet::new();
            let mut used_vertices = std::collections::HashSet::new();
            for shell in result.boundaries() {
                shell.check_solid_boundary()?;
                let edges = shell
                    .edge_iter()
                    .map(|edge| edge.id())
                    .collect::<std::collections::HashSet<_>>();
                let vertices = shell
                    .vertex_iter()
                    .map(|vertex| vertex.id())
                    .collect::<std::collections::HashSet<_>>();
                assert!(used_edges.is_disjoint(&edges));
                assert!(used_vertices.is_disjoint(&vertices));
                used_edges.extend(edges);
                used_vertices.extend(vertices);
            }
            assert_solid("XOR of separated cubes and crossing box", &result, 2.25)?;
            let result_mesh = result.triangulation(0.01).to_polygon();
            let left_mesh = lhs.triangulation(0.01).to_polygon();
            let right_mesh = rhs.triangulation(0.01).to_polygon();
            let mut contains_result = prepare_solid_angle_contains(&result_mesh);
            let mut contains_left = prepare_solid_angle_contains(&left_mesh);
            let mut contains_right = prepare_solid_angle_contains(&right_mesh);
            for x in [0.125, 0.75, 1.5, 2.5, 3.25, 3.875] {
                for y in [0.125, 0.5, 0.875] {
                    for z in [0.125, 0.5, 0.875] {
                        let point = transform.transform_point(&Point3::new(x, y, z));
                        assert_eq!(
                            contains_result(point),
                            contains_left(point) ^ contains_right(point),
                            "XOR at {point:?}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn xor_face_touching_operands_removes_internal_interface() -> Result<()> {
    let lhs = unit_cube(Point3::origin());
    let rhs = unit_cube(Point3::new(1.0, 0.0, 0.0));
    let result = monstertruck_solid::symmetric_difference(
        &lhs,
        &rhs,
        monstertruck_solid::GeometryPolicy::standard(STRICT_TOL),
    )?;
    assert_eq!(result.boundaries().len(), 1);
    result.boundaries()[0].check_solid_boundary()?;
    assert_solid("XOR of face-adjacent cubes", &result, 2.0)
}
