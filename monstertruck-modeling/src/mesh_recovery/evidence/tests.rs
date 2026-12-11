use super::*;
use crate::Vector3;
use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

fn make_mesh(positions: &[[f64; 3]], triangles: &[[usize; 3]]) -> PolygonMesh {
    let coordinates = positions
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    PolygonMesh::new(
        StandardAttributes {
            positions: coordinates,
            ..Default::default()
        },
        Faces::from_iter(triangles.iter().copied()),
    )
    .unwrap()
}

fn unit_box_mesh() -> PolygonMesh {
    let corners = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let quads = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let triangles = quads
        .into_iter()
        .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
        .collect::<Vec<_>>();
    make_mesh(&corners, &triangles)
}

#[test]
fn cube_diagonal_triangulation_disappears_before_parallel_grouping() {
    let input = unit_box_mesh();
    let evidence = analyze_mesh_evidence(&input, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.positions.len(), 8);
    assert_eq!(evidence.source.suppressed_interior_edge_count, 6);
    assert_eq!(evidence.source.edges.len(), 12);
    assert_eq!(evidence.source.chains.len(), 12);
    assert_eq!(evidence.source.parallel_bundles.len(), 3);
    for bundle in &evidence.source.parallel_bundles {
        assert_eq!(bundle.placements.len(), 4);
        assert!(
            bundle
                .placements
                .iter()
                .all(|member| member.angular_residual_radians <= 1.0e-12)
        );
        let separations = (0..4)
            .flat_map(|i| (i + 1..4).map(move |j| bundle.transverse_separation(i, j).unwrap()))
            .collect::<Vec<_>>();
        assert_eq!(
            separations
                .iter()
                .filter(|&&d| (d - 1.0).abs() < 1.0e-12)
                .count(),
            4
        );
        assert_eq!(
            separations
                .iter()
                .filter(|&&d| (d - 2.0_f64.sqrt()).abs() < 1.0e-12)
                .count(),
            2
        );
    }
}

#[test]
fn exact_collinear_source_subdivisions_form_one_chain_with_provenance() {
    let input = make_mesh(
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        &[[0, 1, 4], [1, 2, 3], [1, 3, 4]],
    );
    let evidence = analyze_mesh_evidence(&input, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.suppressed_interior_edge_count, 2);
    assert_eq!(evidence.source.edges.len(), 5);
    assert_eq!(evidence.source.chains.len(), 4);
    assert_eq!(evidence.source.parallel_bundles.len(), 2);
    let subdivided = evidence
        .source
        .chains
        .iter()
        .find(|chain| chain.edge_indices.len() == 2)
        .expect("two collinear source segments must be one exact chain");
    assert_eq!(subdivided.vertices, [0, 1, 2]);
    assert_eq!(subdivided.kind, FeatureEdgeKind::Boundary);
}

#[test]
fn separate_nearby_parallel_lines_are_hypothesized_not_welded() {
    let small = 0.000_000_001;
    let input = make_mesh(
        &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, small],
            [2.0, 0.0, small],
            [0.0, 1.0, small],
        ],
        &[[0, 1, 2], [3, 4, 5]],
    );
    let evidence = analyze_mesh_evidence(&input, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.positions.len(), 6);
    assert_eq!(evidence.source.edges.len(), 6);
    assert_eq!(evidence.source.chains.len(), 6);
    let grouped = evidence
        .source
        .parallel_bundles
        .iter()
        .find(|bundle| bundle.direction.dot(Vector3::unit_x()).abs() > 0.99999)
        .expect("same horizontal direction");
    assert_eq!(grouped.placements.len(), 2);
    assert!((grouped.transverse_separation(0, 1).unwrap() - small).abs() < 1.0e-15);
}

#[test]
fn faceted_through_hole_exposes_parallel_generatrices_without_cylinder_assumption() {
    let source = monstertruck_mesh::stl::read(
        &include_bytes!(
            "../../../../monstertruck-io/tests/fixtures/mesh-recovery/through-hole-32.stl"
        )[..],
        monstertruck_mesh::stl::StlType::Automatic,
    )
    .unwrap();
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    let axial = evidence
        .source
        .parallel_bundles
        .iter()
        .find(|bundle| bundle.direction.dot(Vector3::unit_z()).abs() > 0.99999)
        .expect("faceted wall has parallel axial sample edges");
    assert!(axial.placements.len() >= 32);
    assert!(axial.placements.iter().all(|member| {
        let span = member.longitudinal_interval[1] - member.longitudinal_interval[0];
        (span - 4.0).abs() < 1.0e-5
    }));
    assert!(
        evidence
            .source
            .edges
            .iter()
            .any(|edge| edge.kind == FeatureEdgeKind::Dihedral)
    );
    assert!(evidence.source.suppressed_interior_edge_count > 0);
}

#[test]
fn direction_cluster_does_not_grow_by_transitive_angular_drift() {
    let angles: [f64; 3] = [0.0, 0.75_f64.to_radians(), 1.5_f64.to_radians()];
    let mut coordinates = Vec::new();
    let mut triangles = Vec::new();
    for (i, angle) in angles.into_iter().enumerate() {
        let x = monstertruck_core::scalar::exact_usize_to_f64(i)
            .expect("fixture integer is exactly representable")
            * 20.0;
        let base = 10.0
            - monstertruck_core::scalar::exact_usize_to_f64(i)
                .expect("fixture integer is exactly representable");
        let first = coordinates.len();
        coordinates.extend([
            [x, 0.0, 0.0],
            [base.mul_add(angle.cos(), x), base * angle.sin(), 0.0],
            [x, 2.0, 0.0],
        ]);
        triangles.push([first, first + 1, first + 2]);
    }
    let input = make_mesh(&coordinates, &triangles);
    let evidence = analyze_mesh_evidence(
        &input,
        EvidenceOptions {
            max_parallel_angle_radians: 1.0_f64.to_radians(),
            ..Default::default()
        },
    )
    .unwrap();
    let seed = evidence
        .source
        .parallel_bundles
        .iter()
        .find(|bundle| {
            bundle.placements.iter().any(|placement| {
                let chain = &evidence.source.chains[placement.chain_index];
                chain.vertices.contains(&0) && chain.vertices.contains(&1)
            })
        })
        .unwrap();
    assert!(seed.placements.iter().any(|p| {
        let chain = &evidence.source.chains[p.chain_index];
        chain.vertices.contains(&3) && chain.vertices.contains(&4)
    }));
    assert!(!seed.placements.iter().any(|p| {
        let chain = &evidence.source.chains[p.chain_index];
        chain.vertices.contains(&6) && chain.vertices.contains(&7)
    }));
}

#[test]
fn invalid_evidence_options_are_rejected() {
    let input = unit_box_mesh();
    for bad in [
        EvidenceOptions {
            min_dihedral_angle_radians: f64::NAN,
            ..Default::default()
        },
        EvidenceOptions {
            min_dihedral_angle_radians: -1.0,
            ..Default::default()
        },
        EvidenceOptions {
            max_parallel_angle_radians: f64::INFINITY,
            ..Default::default()
        },
        EvidenceOptions {
            max_parallel_angle_radians: std::f64::consts::PI,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            analyze_mesh_evidence(&input, bad),
            Err(MeshRecoveryError::InvalidEvidenceOptions),
        ));
    }
}

fn chain_at(evidence: &MeshEvidence, a: usize, b: usize) -> usize {
    evidence
        .source
        .chains
        .iter()
        .position(|chain| {
            chain.vertices.len() == 2 && chain.vertices.contains(&a) && chain.vertices.contains(&b)
        })
        .expect("cube edge is an exact single-segment recovered chain")
}

#[test]
fn line_pair_relations_distinguish_coplanar_intersecting_and_skew_supports() {
    let cube = analyze_mesh_evidence(&unit_box_mesh(), EvidenceOptions::default()).unwrap();
    let x_front = chain_at(&cube, 0, 1);
    let x_back = chain_at(&cube, 3, 2);
    let y_front = chain_at(&cube, 0, 3);
    let z_back = chain_at(&cube, 2, 6);

    let parallel = cube.chain_pair(x_front, x_back).unwrap();
    assert!(parallel.angle_radians < 1.0e-12);
    assert!(parallel.exactly_coplanar);
    assert!(!parallel.exactly_coincident_carriers);
    assert!((parallel.supporting_line_distance - 1.0).abs() < 1.0e-12);

    let intersecting = cube.chain_pair(x_front, y_front).unwrap();
    assert!((intersecting.angle_radians - std::f64::consts::FRAC_PI_2).abs() < 1.0e-12);
    assert!(intersecting.exactly_coplanar);
    assert!(intersecting.supporting_line_distance < 1.0e-12);

    let skew = cube.chain_pair(x_front, z_back).unwrap();
    assert!((skew.angle_radians - std::f64::consts::FRAC_PI_2).abs() < 1.0e-12);
    assert!(!skew.exactly_coplanar);
    assert!((skew.supporting_line_distance - 1.0).abs() < 1.0e-12);
    assert!(cube.chain_pair(usize::MAX, 0).is_none());
}

fn assert_chain_cover_is_exact(evidence: &MeshEvidence) {
    let mut used = vec![0; evidence.source.edges.len()];
    for chain in &evidence.source.chains {
        assert_eq!(chain.vertices.len(), chain.edge_indices.len() + 1);
        for (i, &id) in chain.edge_indices.iter().enumerate() {
            used[id] += 1;
            let observed = evidence.source.edges[id].vertices;
            let mut expected = [chain.vertices[i], chain.vertices[i + 1]];
            expected.sort_unstable();
            assert_eq!(observed, expected);
        }
        if chain.vertices.len() > 2 {
            let first = evidence.source.positions[chain.vertices[0]];
            let last = evidence.source.positions[*chain.vertices.last().unwrap()];
            assert!(
                chain.vertices[1..chain.vertices.len() - 1]
                    .iter()
                    .all(
                        |&id| seams::on_segment(first, last, evidence.source.positions[id])
                            .is_some()
                    )
            );
        }
    }
    assert!(used.iter().all(|&count| count == 1));
}

#[test]
fn dense_planar_grid_preserves_linear_boundary_evidence_without_diagonals() {
    let grid_size = 64;
    let stride = grid_size + 1;
    let positions = (0..=grid_size)
        .flat_map(|y| {
            (0..=grid_size).map(move |x| [crate::usize_to_f64(x), crate::usize_to_f64(y), 0.0])
        })
        .collect::<Vec<_>>();
    let mut triangles = Vec::with_capacity(2 * grid_size * grid_size);
    for y in 0..grid_size {
        for x in 0..grid_size {
            let a = y * stride + x;
            let b = a + 1;
            let c = a + stride;
            let d = c + 1;
            triangles.extend([[a, b, d], [a, d, c]]);
        }
    }
    let source = make_mesh(&positions, &triangles);
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(
        evidence.source.suppressed_interior_edge_count,
        3 * grid_size * grid_size - 2 * grid_size
    );
    assert_eq!(evidence.source.edges.len(), 4 * grid_size);
    assert_eq!(evidence.source.chains.len(), 4);
    assert_eq!(evidence.source.parallel_bundles.len(), 2);
    assert_eq!(evidence.planar_supports.len(), 1);
    assert_eq!(
        evidence.planar_supports[0].source_vertices().len(),
        stride * stride
    );
    assert_eq!(
        evidence.planar_supports[0].source_vertices(),
        &(0..stride * stride).collect::<Vec<_>>()
    );

    assert!(
        evidence
            .source
            .chains
            .iter()
            .all(|chain| chain.edge_indices.len() == grid_size)
    );
    assert_chain_cover_is_exact(&evidence);
}

#[test]
fn local_refinement_keeps_large_connected_planar_remainder()
-> Result<(), Box<dyn std::error::Error>> {
    let n = 8;
    let stride = n + 1;
    let positions = (0..=n)
        .flat_map(|y| (0..=n).map(move |x| [crate::usize_to_f64(x), crate::usize_to_f64(y), 0.0]))
        .collect::<Vec<_>>();
    let mut triangles = Vec::new();
    for y in 0..n {
        for x in 0..n {
            let a = y * stride + x;
            triangles.extend([[a, a + 1, a + stride + 1], [a, a + stride + 1, a + stride]]);
        }
    }
    let source = make_mesh(&positions, &triangles);
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default())?;
    assert_eq!(evidence.planar_supports.len(), 1);
    let chosen = 2 * (n * 3 + 3);
    let refined = evidence.refine_source_facets(&[chosen])?;
    assert_eq!(refined.planar_supports.len(), 2);
    let selected = refined.source_planar_support[chosen];
    assert_eq!(
        refined.planar_supports[selected].source_face_indices,
        [chosen]
    );
    let remainder = &refined.planar_supports[1 - selected];
    assert_eq!(remainder.source_face_indices.len(), triangles.len() - 1);
    assert_eq!(remainder.origin, evidence.planar_supports[0].origin);
    assert_eq!(remainder.normal, evidence.planar_supports[0].normal);
    assert_eq!(
        refined.source.source_polygon_vertex_indices,
        evidence.source.source_polygon_vertex_indices
    );
    assert_eq!(
        refined.source.provenance.original_polygon_ids,
        evidence.source.provenance.original_polygon_ids
    );
    let boundary = RegionBoundaryIndex::new(&refined)?.boundary(&[1 - selected])?;
    assert_eq!(boundary.loops.len(), 2);
    assert_eq!(boundary.pinched_vertices, [] as [usize; 0]);
    assert_eq!(
        refined
            .refine_source_facets(&[chosen])?
            .source_planar_support,
        refined.source_planar_support
    );
    Ok(())
}

#[test]
fn local_refinement_preserves_disconnected_remainders() -> Result<(), Box<dyn std::error::Error>> {
    let positions = (0..=5)
        .flat_map(|x| {
            [
                Point3::new(crate::usize_to_f64(x), 0.0, 0.0),
                Point3::new(crate::usize_to_f64(x), 1.0, 0.0),
            ]
        })
        .collect::<Vec<_>>();
    let faces = (0..5).map(|i| [2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1]);
    let mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        Faces::from_iter(faces),
    )?;
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
    assert_eq!(evidence.planar_supports.len(), 1);
    let refined = evidence.refine_source_facets(&[2])?;
    assert_eq!(
        refined
            .planar_supports
            .iter()
            .map(|s| s.source_face_indices.as_slice())
            .collect::<Vec<_>>(),
        [&[0, 1][..], &[2], &[3, 4]]
    );
    let boundary = RegionBoundaryIndex::new(&refined)?;
    for id in 0..3 {
        assert_eq!(boundary.boundary(&[id])?.loops.len(), 1);
    }
    Ok(())
}

#[test]
fn distant_world_offset_preserves_pairwise_line_relationships() {
    let mut source = unit_box_mesh();
    for point in source.positions_mut() {
        point.x += 1.0e9;
        point.y -= 1.0e9;
        point.z += 1.0e9;
    }
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.parallel_bundles.len(), 3);
    let x_front = chain_at(&evidence, 0, 1);
    let x_back = chain_at(&evidence, 3, 2);
    let relation = evidence.chain_pair(x_front, x_back).unwrap();
    assert!(relation.exactly_coplanar);
    assert!((relation.supporting_line_distance - 1.0).abs() < 1.0e-12);
    assert_chain_cover_is_exact(&evidence);
}

#[test]
fn ambiguous_multiple_body_incidence_is_preserved_without_brep_certification() {
    let source = make_mesh(
        &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        &[[0, 1, 2], [1, 0, 3], [0, 1, 4]],
    );
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.non_manifold_edge_count, 1);
    assert_eq!(evidence.source.inconsistent_winding_edge_count, 0);
    let junction = evidence
        .source
        .edges
        .iter()
        .find(|edge| edge.kind == FeatureEdgeKind::NonManifoldJunction)
        .unwrap();
    assert_eq!(junction.vertices, [0, 1]);
    assert_eq!(junction.source_face_indices, [0, 1, 2]);
    assert_eq!(junction.source_forward_winding, [true, false, true]);
    assert_chain_cover_is_exact(&evidence);
    assert!(matches!(
        super::super::recover_planar_mesh(&source, super::super::PlanarRecoveryOptions::default()),
        Err(MeshRecoveryError::NonManifoldEdge(_))
    ));
}

#[test]
fn conflicting_mesh_windings_are_descriptive_not_implicitly_corrected() {
    let source = make_mesh(
        &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        &[[0, 1, 2], [0, 1, 3]],
    );
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.non_manifold_edge_count, 0);
    assert_eq!(evidence.source.inconsistent_winding_edge_count, 1);
    let conflict = evidence
        .source
        .edges
        .iter()
        .find(|edge| edge.kind == FeatureEdgeKind::WindingConflict)
        .unwrap();
    assert_eq!(conflict.vertices, [0, 1]);
    assert_eq!(conflict.source_forward_winding, [true, true]);
    assert!(matches!(
        super::super::recover_planar_mesh(&source, super::super::PlanarRecoveryOptions::default()),
        Err(MeshRecoveryError::InconsistentWinding(_))
    ));
}

fn observed_test_edge(a: usize, b: usize) -> FeatureEdge {
    FeatureEdge {
        vertices: [a.min(b), a.max(b)],
        source_face_indices: vec![],
        source_forward_winding: vec![],
        kind: FeatureEdgeKind::Dihedral,
        dihedral_angle_radians: Some(std::f64::consts::FRAC_PI_2),
    }
}

#[test]
fn collinear_tracks_continue_through_high_degree_mesh_vertices() {
    let positions = [
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    // Two geometrically independent lines cross at a topological branch.
    let edges = [
        observed_test_edge(0, 1),
        observed_test_edge(1, 2),
        observed_test_edge(3, 1),
        observed_test_edge(1, 4),
    ];
    let chains = trace_chains(&positions, &edges);
    assert_eq!(chains.len(), 2);
    assert!(chains.iter().all(|c| c.edge_indices.len() == 2));
    let mut covered = chains
        .iter()
        .flat_map(|chain| chain.edge_indices.iter().copied())
        .collect::<Vec<_>>();
    covered.sort_unstable();
    assert_eq!(covered, [0, 1, 2, 3]);
    assert!(
        chains
            .iter()
            .any(|c| c.vertices.contains(&0) && c.vertices.contains(&2))
    );
    assert!(
        chains
            .iter()
            .any(|c| c.vertices.contains(&3) && c.vertices.contains(&4))
    );
}

#[test]
fn overlapping_collinear_ambiguity_prevents_unjustified_continuation() {
    let positions = [
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
    ];
    let edges = [
        observed_test_edge(0, 1),
        observed_test_edge(1, 2),
        observed_test_edge(1, 3),
    ];
    let chains = trace_chains(&positions, &edges);
    assert_eq!(chains.len(), 3);
    assert!(chains.iter().all(|c| c.edge_indices.len() == 1));
}

#[test]
fn connected_planar_supports_recover_cube_planes_with_measured_area() {
    let source = unit_box_mesh();
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source_planar_support.len(), 12);
    assert_eq!(evidence.planar_supports.len(), 6);
    for support in &evidence.planar_supports {
        assert_eq!(support.source_face_indices.len(), 2);
        assert_eq!(support.source_vertices().len(), 4);
        assert!((support.area - 1.0).abs() < 1.0e-12);
        assert!(support.max_vertex_plane_residual < 1.0e-12);
        assert!(support.max_normal_angle_radians < 1.0e-12);
    }
    for (index, _) in evidence.source.edges.iter().enumerate() {
        let [a, b] = evidence.edge_planar_support_pair(index).unwrap();
        assert_ne!(a, b);
    }
}

#[test]
fn refined_planar_support_vertex_membership_matches_every_original_polygon()
-> Result<(), Box<dyn std::error::Error>> {
    let source = unit_box_mesh();
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default())?;
    for active in [&evidence, &evidence.refine_source_facets(&[0, 3])?] {
        for support in &active.planar_supports {
            let mut reference = Vec::new();
            for &polygon in &support.source_face_indices {
                reference.extend_from_slice(
                    active
                        .source_polygon_vertices(polygon)
                        .ok_or("source polygon")?,
                );
            }
            reference.sort_unstable();
            reference.dedup();
            assert_eq!(support.source_vertices(), reference);
        }
    }
    Ok(())
}

#[test]
fn planar_support_splits_touching_holes_without_fragmenting_facets()
-> Result<(), Box<dyn std::error::Error>> {
    let positions = (0..5)
        .flat_map(|y| (0..5).map(move |x| Point3::new(f64::from(x), f64::from(y), 0.0)))
        .collect();
    let polygons = (0..4)
        .flat_map(|y| {
            (0..4).filter_map(move |x| {
                if (x, y) == (1, 1) || (x, y) == (2, 2) {
                    return None;
                }
                let a = y * 5 + x;
                Some(vec![a, a + 1, a + 6, a + 5])
            })
        })
        .collect::<Vec<_>>();
    let mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        Faces::from_iter(polygons),
    )?;
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
    let index = RegionBoundaryIndex::new(&evidence)?;
    assert!(evidence.planar_supports.len() > 1);
    assert!(evidence.planar_supports.len() < 14);
    assert_eq!(evidence.source_planar_support.len(), 14);
    let mut covered = Vec::new();
    for (id, support) in evidence.planar_supports.iter().enumerate() {
        assert_eq!(index.boundary(&[id])?.pinched_vertices, [] as [usize; 0]);
        covered.extend_from_slice(&support.source_face_indices);
        assert_eq!(support.max_vertex_plane_residual, 0.0);
    }
    covered.sort_unstable();
    assert_eq!(covered, (0..14).collect::<Vec<_>>());
    Ok(())
}

#[test]
fn planar_supports_do_not_depend_on_dihedral_feature_selection() {
    let source = unit_box_mesh();
    let full = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    let fewer_features = analyze_mesh_evidence(
        &source,
        EvidenceOptions {
            min_dihedral_angle_radians: 1.75,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        full.planar_supports.len(),
        fewer_features.planar_supports.len()
    );
    assert_eq!(
        full.source_planar_support,
        fewer_features.source_planar_support
    );
    assert_eq!(fewer_features.source.edges.len(), 0);
}

#[test]
fn partial_or_ambiguous_incidence_does_not_fuse_planar_supports() {
    let source = make_mesh(
        &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 0.0, 1.0],
        ],
        &[[0, 1, 2], [1, 0, 3], [0, 1, 4]],
    );
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.non_manifold_edge_count, 1);
    assert_eq!(evidence.planar_supports.len(), 3);
    assert_eq!(evidence.source_planar_support.len(), 3);
    assert!(evidence.source.edges.iter().enumerate().any(|(id, edge)| {
        edge.kind == FeatureEdgeKind::NonManifoldJunction
            && evidence.edge_planar_support_pair(id).is_none()
    }));
}

#[test]
fn rejects_invalid_independent_planar_support_bounds() {
    let mesh = unit_box_mesh();
    for options in [
        PlanarRecoveryOptions {
            distance_tolerance: f64::NAN,
            ..Default::default()
        },
        PlanarRecoveryOptions {
            angular_tolerance_radians: f64::INFINITY,
            ..Default::default()
        },
        PlanarRecoveryOptions {
            distance_tolerance: -1.0,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            analyze_mesh_evidence(
                &mesh,
                EvidenceOptions {
                    planar_support: options,
                    ..Default::default()
                }
            ),
            Err(MeshRecoveryError::InvalidEvidenceOptions)
        ));
    }
}

#[test]
fn concave_polygon_support_uses_oriented_area_not_absolute_fan_triangles() {
    let coordinates = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 2.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.0, 2.0, 0.0],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z))
    .to_vec();
    let source = PolygonMesh::new(
        StandardAttributes {
            positions: coordinates,
            ..Default::default()
        },
        Faces::from_iter([vec![0, 1, 2, 3, 4]]),
    )
    .unwrap();
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source_planar_support, [0]);
    assert_eq!(evidence.planar_supports.len(), 1);
    assert!((evidence.planar_supports[0].area - 2.5).abs() < 1.0e-12);
    assert_eq!(evidence.source.edges.len(), 5);
}

#[test]
fn cube_support_interfaces_form_exact_original_shared_edges() {
    let mesh = unit_box_mesh();
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.planar_supports.len(), 6);
    assert_eq!(evidence.support_interfaces.len(), 12);
    assert_eq!(evidence.support_interface_indices.len(), 6);
    let mut seen = std::collections::HashSet::new();
    for interface in &evidence.support_interfaces {
        assert!(interface.supports[0] < interface.supports[1]);
        assert_eq!(interface.topology, SupportBoundaryTopology::OpenPath);
        assert_eq!(interface.source_edges.len(), 1);
        assert_eq!(interface.source_polygon_pairs.len(), 1);
        assert!(seen.insert(interface.source_edges[0]));
        assert!((interface.boundary_length - 1.0).abs() < 1.0e-12);
        assert!((interface.mean_turn_radians - std::f64::consts::FRAC_PI_2).abs() < 1.0e-12);
        assert!(interface.max_seed_line_offset < 1.0e-12);
        assert!(interface.max_seed_direction_spread_radians < 1.0e-12);
        for (region, &polygon) in interface
            .supports
            .iter()
            .zip(&interface.source_polygon_pairs[0])
        {
            assert_eq!(evidence.source_planar_support[polygon], *region);
        }
    }
    assert!(
        evidence
            .support_interface_indices
            .iter()
            .all(|ids| ids.len() == 4)
    );
}

#[test]
fn ambiguous_source_edge_incidence_does_not_produce_fake_interfaces() {
    let source = make_mesh(
        &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        &[[0, 1, 2], [1, 0, 3], [0, 1, 4]],
    );
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.non_manifold_edge_count, 1);
    assert!(evidence.support_interfaces.is_empty());
    assert!(evidence.support_interface_indices.iter().all(Vec::is_empty));
}

#[test]
fn cylinder_wall_reveals_repeated_coherent_normal_rotation_without_primitive_fitting() {
    let source = monstertruck_mesh::stl::read(
        &include_bytes!(
            "../../../../monstertruck-io/tests/fixtures/mesh-recovery/through-hole-32.stl"
        )[..],
        monstertruck_mesh::stl::StlType::Automatic,
    )
    .unwrap();
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    let mut coherent_axial = 0;
    for (center, interfaces) in evidence.support_interface_indices.iter().enumerate() {
        for (i, &first) in interfaces.iter().enumerate() {
            for &second in &interfaces[i + 1..] {
                let Some(observation) = evidence.support_normal_rotation(center, first, second)
                else {
                    continue;
                };
                let z = observation.reference_direction.dot(Vector3::unit_z()).abs();
                if z < 0.99999 || !observation.coherent_rotation {
                    continue;
                }
                if observation.interface_axis_residual_radians > 1.0e-4
                    || observation.max_normal_axis_dot > 1.0e-4
                    || observation.turn_magnitude_mismatch_radians > 1.0e-4
                {
                    continue;
                }
                let expected_turn = std::f64::consts::TAU / 32.0;
                if (observation.turn_radians[0] - expected_turn).abs() < 1.0e-3
                    && (observation.turn_radians[1] - expected_turn).abs() < 1.0e-3
                {
                    coherent_axial += 1;
                }
            }
        }
    }
    assert!(
        coherent_axial >= 24,
        "found {coherent_axial} coherent wall strips"
    );
}

#[test]
fn normal_rotation_requires_distinct_center_incident_interfaces() {
    let evidence = analyze_mesh_evidence(&unit_box_mesh(), EvidenceOptions::default()).unwrap();
    assert!(evidence.support_normal_rotation(0, 0, 0).is_none());
    assert!(evidence.support_normal_rotation(usize::MAX, 0, 1).is_none());
    assert!(evidence.support_normal_rotation(0, usize::MAX, 1).is_none());
    for (index, interface) in evidence.support_interfaces.iter().enumerate() {
        if !interface.supports.contains(&0) {
            assert!(evidence.support_normal_rotation(0, index, 0).is_none());
        }
    }
}

fn faceted_radial_profile(
    axial_rings: &[(f64, f64)],
    sectors: usize,
    xy_scale: [f64; 2],
    shift: [f64; 3],
) -> PolygonMesh {
    let mut vertices = Vec::with_capacity(axial_rings.len() * sectors);
    for &(z, radius) in axial_rings {
        for index in 0..sectors {
            let phi =
                std::f64::consts::TAU * crate::usize_to_f64(index) / crate::usize_to_f64(sectors);
            vertices.push([
                radius.mul_add(xy_scale[0] * phi.cos(), shift[0]),
                radius.mul_add(xy_scale[1] * phi.sin(), shift[1]),
                z + shift[2],
            ]);
        }
    }
    let mut triangles = Vec::with_capacity(2 * sectors * (axial_rings.len() - 1));
    for band in 0..axial_rings.len() - 1 {
        let offset = band * sectors;
        for index in 0..sectors {
            let next = (index + 1) % sectors;
            triangles.push([offset + index, offset + next, offset + sectors + next]);
            triangles.push([
                offset + index,
                offset + sectors + next,
                offset + sectors + index,
            ]);
        }
    }
    make_mesh(&vertices, &triangles)
}

/// Check a complete normal-space ring independently of the original wall
/// profile; cylinder/cone distinction comes from axial normal projection.
fn find_closed_normal_ring(mesh: &PolygonMesh, sectors: usize) -> CurvatureTrack {
    let evidence = analyze_mesh_evidence(mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let ring = tracks
        .into_iter()
        .find(|track| {
            track.closed
                && track.distinct_support_count == sectors
                && track.seed_axis.dot(Vector3::unit_z()).abs() > 0.9999
                && track.normal_axis_projection_spread < 1.0e-5
        })
        .unwrap_or_else(|| panic!("no {sectors}-sector closed normal ring"));
    assert_eq!(ring.support_indices.first(), ring.support_indices.last());
    assert_eq!(ring.interface_indices.len() + 1, ring.support_indices.len());
    // A conical normal traces a latitude on the unit sphere. The sum
    // of *3D* adjacent normal angles is smaller than 2π unless the
    // axial normal projection is zero (cylindrical equator).
    let transverse = ring
        .mean_normal_axis_projection
        .mul_add(-ring.mean_normal_axis_projection, 1.0)
        .sqrt();
    let sector_angle = std::f64::consts::PI / crate::usize_to_f64(sectors);
    let expected_turn =
        2.0 * crate::usize_to_f64(sectors) * (transverse * sector_angle.sin()).asin();
    assert!((ring.accumulated_normal_turn_radians - expected_turn).abs() < 1.0e-4);
    assert!(ring.max_seed_axis_error_radians < 1.0e-4);
    ring
}

#[test]
fn global_curvature_tracks_recover_full_cylindrical_normal_ring() {
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 1.0)], 32, [1.0, 1.0], [0.0; 3]);
    let ring = find_closed_normal_ring(&mesh, 32);
    assert!(ring.mean_normal_axis_projection.abs() < 1.0e-6);
    assert!(ring.normal_axis_projection_spread < 1.0e-6);
}

#[test]
fn normal_space_axis_tracks_conical_surfaces_without_cylinder_assumption() {
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 0.5)], 24, [1.0, 1.0], [0.0; 3]);
    let ring = find_closed_normal_ring(&mesh, 24);
    assert!(ring.mean_normal_axis_projection.abs() > 0.05);
}

#[test]
fn normal_space_tracks_validate_options_and_do_not_fuse_ambiguous_source_contacts() {
    let source = make_mesh(
        &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        &[[0, 1, 2], [1, 0, 3], [0, 1, 4]],
    );
    let evidence = analyze_mesh_evidence(&source, EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.non_manifold_edge_count, 1);
    assert!(
        trace_curvature_tracks(&evidence, CurvatureTrackOptions::default())
            .unwrap()
            .is_empty()
    );
    for bad_options in [
        CurvatureTrackOptions {
            min_normal_turn_radians: f64::NAN,
            ..Default::default()
        },
        CurvatureTrackOptions {
            min_normal_axis_strength: -1.0,
            ..Default::default()
        },
        CurvatureTrackOptions {
            max_seed_axis_error_radians: std::f64::consts::PI,
            ..Default::default()
        },
        CurvatureTrackOptions {
            max_normal_axis_projection_spread: f64::INFINITY,
            ..Default::default()
        },
        CurvatureTrackOptions {
            min_distinct_supports: 2,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            trace_curvature_tracks(&evidence, bad_options),
            Err(MeshRecoveryError::InvalidEvidenceOptions)
        ));
    }
}

#[test]
fn original_source_polygon_positions_are_available_without_mesh_reparsing() {
    let evidence = analyze_mesh_evidence(&unit_box_mesh(), EvidenceOptions::default()).unwrap();
    assert_eq!(evidence.source.source_polygon_vertex_offsets.len(), 13);
    assert_eq!(evidence.source.source_polygon_vertex_indices.len(), 36);
    assert_eq!(evidence.source_polygon_vertices(0).unwrap().len(), 3);
    assert_eq!(evidence.source_polygon_vertices(11).unwrap().len(), 3);
    assert!(evidence.source_polygon_vertices(12).is_none());
    assert!(evidence.source_polygon_vertices(usize::MAX).is_none());
}

#[test]
fn spatial_evidence_fits_shifted_cylinder_using_both_source_planes_and_vertices() {
    let shift = [1.0e7, -2.0e7, 3.0e7];
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 1.0)], 32, [1.0, 1.0], shift);
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let ring = tracks
        .iter()
        .find(|track| track.closed && track.distinct_support_count == 32)
        .unwrap();
    let spatial = measure_curvature_spatial(&evidence, ring).unwrap();
    assert_eq!(spatial.unique_source_vertex_count, 64);
    assert_eq!(spatial.axial_stations.len(), 2);
    assert!(spatial.max_meridian_slope_change.is_none());
    assert!(spatial.transverse_normal_rank_ratio > 0.9);
    assert!((spatial.axis_origin.x - shift[0]).abs() < 1.0e-7);
    assert!((spatial.axis_origin.y - shift[1]).abs() < 1.0e-7);
    assert!((spatial.mean_sample_radius - 1.0).abs() < 1.0e-7);
    assert!(spatial.max_support_plane_offset_residual < 1.0e-7);
    assert!(spatial.max_sample_radial_residual < 1.0e-7);
    assert!(spatial.relative_max_sample_radial_residual < 1.0e-7);
    assert!(spatial.fitted_sample_radius_slope.unwrap().abs() < 1.0e-7);
    assert!(spatial.normal_implied_radius_slope.unwrap().abs() < 1.0e-7);
    let apothem = (std::f64::consts::PI / 32.0).cos();
    assert!((spatial.signed_support_plane_offset.abs() - apothem).abs() < 1.0e-7);
}

#[test]
fn spatial_evidence_fits_cone_slope_independently_from_observed_normals() {
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 0.5)], 24, [1.0, 1.0], [12.0, -7.0, 3.0]);
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let ring = tracks
        .iter()
        .find(|track| track.closed && track.distinct_support_count == 24)
        .unwrap();
    let spatial = measure_curvature_spatial(&evidence, ring).unwrap();
    assert_eq!(spatial.unique_source_vertex_count, 48);
    assert_eq!(spatial.axial_stations.len(), 2);
    assert!(spatial.max_meridian_slope_change.is_none());
    assert!(spatial.transverse_normal_rank_ratio > 0.9);
    assert!(spatial.max_support_plane_offset_residual < 1.0e-9);
    assert!(spatial.max_sample_radial_residual < 1.0e-9);
    assert!((spatial.fitted_sample_radius_slope.unwrap().abs() - 0.25).abs() < 1.0e-9);
    // The facet plane describes the apothem, not the original circumradius.
    // Their expected slopes differ by cos(half a polygon segment angle);
    // this is a measurable faceting effect, not a bad conical fit.
    let polygon_apothem_factor = (std::f64::consts::PI / 24.0).cos();
    assert!(
        0.25f64
            .mul_add(
                -polygon_apothem_factor,
                spatial.normal_implied_radius_slope.unwrap().abs()
            )
            .abs()
            < 1.0e-9
    );
    assert!(
        0.25f64
            .mul_add(
                -(1.0 - polygon_apothem_factor),
                spatial.radius_slope_disagreement.unwrap()
            )
            .abs()
            < 1.0e-9
    );
}

#[test]
fn spatial_evidence_refutes_axis_coherent_elliptical_extrusion_as_a_cylinder() {
    // The normals still turn monotonically through 360 degrees around Z,
    // but no cylinder axis and fixed radius can explain the source vertices.
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 1.0)], 48, [1.6, 1.0], [0.0; 3]);
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let ring = tracks
        .iter()
        .find(|track| track.closed && track.distinct_support_count == 48)
        .unwrap();
    assert!(ring.max_seed_axis_error_radians < 1.0e-8);
    let spatial = measure_curvature_spatial(&evidence, ring).unwrap();
    assert_eq!(spatial.unique_source_vertex_count, 96);
    assert_eq!(spatial.axial_stations.len(), 2);
    assert!(spatial.max_meridian_slope_change.is_none());
    assert!(spatial.transverse_normal_rank_ratio > 0.1);
    assert!(spatial.relative_max_sample_radial_residual > 0.1);
    assert!(spatial.max_support_plane_offset_residual > 0.1);
}

#[test]
fn joined_source_tracks_refit_all_original_cylinder_vertices_under_one_axis() {
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 1.0)], 32, [1.0, 1.0], [0.0; 3]);
    let ring = find_closed_normal_ring(&mesh, 32);
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let mut first = ring.clone();
    first.support_indices = ring.support_indices[..17].to_vec();
    first.closed = false;
    let mut second = ring;
    second.support_indices = second.support_indices[16..].to_vec();
    second.closed = false;
    let joined = measure_curvature_spatial_join(&evidence, &first, &second).unwrap();
    assert_eq!(joined.shared_support_count, 2);
    assert!(joined.connecting_interface_count > 0);
    assert_eq!(joined.union_support_count, 32);
    assert!(joined.axis_angle_radians < 1.0e-8);
    assert!(joined.axis_line_separation < 1.0e-8);
    assert_eq!(joined.combined.unique_source_vertex_count, 64);
    assert!(joined.combined.max_sample_radial_residual < 1.0e-8);
    assert!(joined.combined.max_support_plane_offset_residual < 1.0e-8);
}

#[test]
fn geometrically_close_but_source_disconnected_support_paths_do_not_merge() {
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 1.0)], 32, [1.0, 1.0], [0.0; 3]);
    let ring = find_closed_normal_ring(&mesh, 32);
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let mut first = ring.clone();
    first.support_indices = ring.support_indices[..6].to_vec();
    first.closed = false;
    let mut second = ring;
    second.support_indices = second.support_indices[12..18].to_vec();
    second.closed = false;
    assert!(measure_curvature_spatial_join(&evidence, &first, &second).is_none());
}

#[test]
fn axially_joining_radius_kink_exposes_incompatible_local_surface_profiles() {
    // Both bands have a coherent full circular normal ring and each may be
    // represented locally by a cylinder or cone. Their shared original mesh
    // edge does not imply that *one* radial profile explains all three rings.
    let mesh = faceted_radial_profile(
        &[(0.0, 1.0), (1.0, 1.0), (2.0, 1.3)],
        32,
        [1.0, 1.0],
        [0.0; 3],
    );
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let rings = tracks
        .iter()
        .filter(|track| track.closed && track.distinct_support_count == 32)
        .collect::<Vec<_>>();
    let joined = rings
        .iter()
        .enumerate()
        .find_map(|(i, first)| {
            rings.iter().skip(i + 1).find_map(|second| {
                measure_curvature_spatial_join(&evidence, first, second)
                    .filter(|joined| joined.combined.axial_stations.len() >= 3)
            })
        })
        .unwrap_or_else(|| {
            panic!(
                "missing axial contact between {} complete normal rings",
                rings.len()
            )
        });
    assert!(joined.axis_angle_radians < 1.0e-6);
    assert!(joined.combined.max_sample_radial_residual > 0.04);
    assert!(joined.combined.max_meridian_slope_change.unwrap() > 0.1);
}

#[test]
fn globally_grown_curvature_reuses_one_placed_axis_across_compatible_bands() {
    let mesh = faceted_radial_profile(
        &[(0.0, 1.0), (1.0, 1.0001), (2.0, 1.0)],
        32,
        [1.0, 1.0],
        [0.0; 3],
    );
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let index =
        CurvatureGrowthIndex::new(&evidence, &tracks, CurvatureGrowthOptions::default()).unwrap();
    assert!(index.eligible_track_count() >= 2);
    let grown = tracks
        .iter()
        .enumerate()
        .filter_map(|(seed, _)| index.grow(seed))
        .max_by_key(|region| region.support_indices.len())
        .unwrap();
    assert!(grown.track_indices.len() >= 2);
    assert!(grown.support_indices.len() >= 64);
    assert!(grown.steps.iter().all(|step| step.new_supports > 0));
    assert!(grown.spatial.relative_max_sample_radial_residual < 0.01);
    assert!(
        grown.spatial.max_support_plane_offset_residual / grown.spatial.mean_sample_radius < 0.01
    );
    assert_eq!(grown.source_polygon_count, 128);
}

#[test]
fn short_axial_blend_retains_normal_latitude_change_despite_good_vertex_fit() {
    // The radius barely changes over this short height, making the two
    // joined bands almost indistinguishable from a single cylinder by vertex
    // position. Their original support normals nevertheless rotate out of
    // the equatorial normal plane by atan(0.02 / 0.1) ≈ 0.197 radians.
    let mesh = faceted_radial_profile(
        &[(0.0, 1.0), (0.1, 1.0), (0.2, 1.02)],
        32,
        [1.0, 1.0],
        [0.0; 3],
    );
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let index = CurvatureGrowthIndex::new(
        &evidence,
        &tracks,
        CurvatureGrowthOptions {
            max_relative_vertex_radial_residual: 0.02,
            max_relative_support_plane_residual: 0.02,
            ..Default::default()
        },
    )
    .unwrap();
    let grown = tracks
        .iter()
        .enumerate()
        .filter_map(|(i, _)| index.grow(i))
        .max_by_key(|region| region.support_indices.len())
        .unwrap();
    assert_eq!(grown.track_indices.len(), 1);
    assert!(grown.spatial.support_normal_axial_projection_spread < 0.06);
    let permissive = CurvatureGrowthIndex::new(
        &evidence,
        &tracks,
        CurvatureGrowthOptions {
            max_relative_vertex_radial_residual: 0.02,
            max_relative_support_plane_residual: 0.02,
            max_support_normal_axial_projection_spread: 0.25,
            ..Default::default()
        },
    )
    .unwrap();
    let joined = tracks
        .iter()
        .enumerate()
        .filter_map(|(i, _)| permissive.grow(i))
        .max_by_key(|region| region.support_indices.len())
        .unwrap();
    assert!(joined.track_indices.len() > 1);
    assert!(joined.spatial.relative_max_sample_radial_residual < 0.01);
    assert!(joined.spatial.support_normal_axial_projection_spread > 0.1);
}

#[test]
fn cumulative_spatial_growth_does_not_accept_nontransitive_axial_kink_chain() {
    // Every individual band is a perfect faceted cylinder/cone. Each pair
    // of neighboring bands fits a common profile within 0.4%, while all
    // three bands have >0.4% radial error under a *single* linear profile.
    let mesh = faceted_radial_profile(
        &[(0.0, 1.0), (1.0, 1.0), (2.0, 1.01), (3.0, 1.03)],
        32,
        [1.0, 1.0],
        [0.0; 3],
    );
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let tracks = trace_curvature_tracks(&evidence, CurvatureTrackOptions::default()).unwrap();
    let budget = CurvatureGrowthOptions {
        max_relative_vertex_radial_residual: 0.004,
        max_relative_support_plane_residual: 0.02,
        ..Default::default()
    };
    let index = CurvatureGrowthIndex::new(&evidence, &tracks, budget).unwrap();
    let grown = tracks
        .iter()
        .enumerate()
        .filter_map(|(seed, _)| index.grow(seed))
        .collect::<Vec<_>>();
    assert!(index.eligible_track_count() >= 3);
    assert!(grown.iter().any(|region| region.track_indices.len() >= 2));
    assert!(grown.iter().all(|region| region.support_indices.len() < 96));
    assert!(grown.iter().all(|region| {
        region.spatial.relative_max_sample_radial_residual
            <= budget.max_relative_vertex_radial_residual
            && region.spatial.max_support_plane_offset_residual / region.spatial.mean_sample_radius
                <= budget.max_relative_support_plane_residual
    }));
}

#[test]
fn growth_rejects_disconnected_source_tracks_and_invalid_limits() {
    let mesh = faceted_radial_profile(&[(0.0, 1.0), (2.0, 1.0)], 32, [1.0, 1.0], [0.0; 3]);
    let ring = find_closed_normal_ring(&mesh, 32);
    let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default()).unwrap();
    let mut first = ring.clone();
    first.support_indices = ring.support_indices[..6].to_vec();
    first.closed = false;
    let mut second = ring;
    second.support_indices = second.support_indices[12..18].to_vec();
    second.closed = false;
    let tracks = [first, second];
    let options = CurvatureGrowthOptions {
        min_track_supports: 6,
        ..Default::default()
    };
    let index = CurvatureGrowthIndex::new(&evidence, &tracks, options).unwrap();
    assert_eq!(index.eligible_track_count(), 2);
    let first = index.grow(0).unwrap();
    let second = index.grow(1).unwrap();
    assert_eq!(first.track_indices, [0]);
    assert_eq!(second.track_indices, [1]);
    assert!(index.grow(2).is_none());
    for invalid in [
        CurvatureGrowthOptions {
            min_track_supports: 2,
            ..options
        },
        CurvatureGrowthOptions {
            min_added_supports: 0,
            ..options
        },
        CurvatureGrowthOptions {
            max_seed_axis_angle_radians: f64::NAN,
            ..options
        },
        CurvatureGrowthOptions {
            max_relative_axis_line_separation: -1.0,
            ..options
        },
        CurvatureGrowthOptions {
            max_relative_vertex_radial_residual: f64::INFINITY,
            ..options
        },
        CurvatureGrowthOptions {
            max_support_normal_axial_projection_spread: f64::NAN,
            ..options
        },
    ] {
        assert!(CurvatureGrowthIndex::new(&evidence, &tracks, invalid).is_err());
    }
}
