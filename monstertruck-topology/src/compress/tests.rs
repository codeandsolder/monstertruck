//! Unit tests for the parent module.
//!
//! Split out of the module file so the source stays readable; the module
//! path is unchanged.

use super::*;
use crate::repair::split_non_simple_compressed_wires;
use monstertruck_core::cgmath64::{Point3, Vector3, Zero};
use monstertruck_traits::ParameterRange;

#[test]
fn face_mutations_keep_stable_id_sidecars_aligned() {
    let face = |orientation| CompressedFace {
        boundaries: Vec::new(),
        orientation,
        surface: (),
    };
    let mut plain = CompressedShell::<(), (), ()> {
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: vec![face(true), face(false), face(true)],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: Some(vec![
            StableId::new(11),
            StableId::new(12),
            StableId::new(13),
        ]),
    };
    plain.retain_faces(|face| face.orientation);
    assert_eq!(
        plain.face_stable_ids,
        Some(vec![StableId::new(11), StableId::new(13)])
    );
    plain.remove_face(0);
    assert_eq!(plain.face_stable_ids, Some(vec![StableId::new(13)]));

    let trimmed_face = |orientation| CompressedTrimmedFace::<(), ()> {
        boundaries: Vec::new(),
        orientation,
        surface: (),
    };
    let mut trimmed = CompressedTrimmedShell::<(), (), (), ()> {
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: vec![trimmed_face(true), trimmed_face(false), trimmed_face(true)],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: Some(vec![
            StableId::new(21),
            StableId::new(22),
            StableId::new(23),
        ]),
    };
    trimmed.retain_faces(|face| face.orientation);
    assert_eq!(
        trimmed.face_stable_ids,
        Some(vec![StableId::new(21), StableId::new(23)])
    );
    trimmed.remove_face(1);
    assert_eq!(trimmed.face_stable_ids, Some(vec![StableId::new(21)]));
}

fn stable_id_lookup_fixture() -> CompressedTrimmedSolid<(), (), (), ()> {
    let shell = |vertex_ids: Vec<StableId>, edge_ids: Vec<StableId>, face_ids: Vec<StableId>| {
        CompressedTrimmedShell::<(), (), (), ()> {
            vertices: vec![(); vertex_ids.len()],
            edges: edge_ids
                .iter()
                .map(|_| CompressedEdge {
                    vertices: (0, 0),
                    curve: (),
                })
                .collect(),
            faces: face_ids
                .iter()
                .map(|_| CompressedTrimmedFace {
                    boundaries: Vec::new(),
                    orientation: true,
                    surface: (),
                })
                .collect(),
            vertex_stable_ids: Some(vertex_ids),
            edge_stable_ids: Some(edge_ids),
            face_stable_ids: Some(face_ids),
        }
    };
    CompressedTrimmedSolid {
        boundaries: vec![
            shell(
                vec![StableId::new(11), StableId::new(12)],
                vec![StableId::new(21)],
                vec![StableId::new(31)],
            ),
            shell(
                vec![StableId::new(13), StableId::new(11)],
                vec![StableId::new(22)],
                vec![StableId::new(32)],
            ),
        ],
        id_allocator: None,
        attributes: None,
    }
}

#[test]
fn stable_id_lookup_requires_one_assigned_occurrence() {
    let solid = stable_id_lookup_fixture();

    assert_eq!(
        solid.location_by_stable_id(StableId::new(13)),
        Ok(StableIdLocation::Unique {
            entity: StableIdEntity::Vertex,
            boundary: 1,
            index: 0,
        })
    );
    assert_eq!(
        solid.location_by_stable_id(StableId::new(21)),
        Ok(StableIdLocation::Unique {
            entity: StableIdEntity::Edge,
            boundary: 0,
            index: 0,
        })
    );
    assert_eq!(
        solid.location_by_stable_id(StableId::new(32)),
        Ok(StableIdLocation::Unique {
            entity: StableIdEntity::Face,
            boundary: 1,
            index: 0,
        })
    );
    assert_eq!(
        solid.location_by_stable_id(StableId::new(11)),
        Ok(StableIdLocation::Ambiguous)
    );
    let mut cross_class_duplicate = solid.clone();
    cross_class_duplicate.boundaries[0].vertex_stable_ids =
        Some(vec![StableId::new(31), StableId::new(12)]);
    assert_eq!(
        cross_class_duplicate.location_by_stable_id(StableId::new(31)),
        Ok(StableIdLocation::Ambiguous)
    );
    assert_eq!(
        solid.location_by_stable_id(StableId::new(99)),
        Ok(StableIdLocation::Missing)
    );
    assert_eq!(
        solid.location_by_stable_id(StableId::UNASSIGNED),
        Ok(StableIdLocation::Missing)
    );

    let plain = solid.clone().erase_trims();
    assert_eq!(
        plain.location_by_stable_id(StableId::new(13)),
        Ok(StableIdLocation::Unique {
            entity: StableIdEntity::Vertex,
            boundary: 1,
            index: 0,
        })
    );
    assert_eq!(
        plain.location_by_stable_id(StableId::new(11)),
        Ok(StableIdLocation::Ambiguous)
    );

    let mut malformed = solid;
    malformed.boundaries[0].vertex_stable_ids = Some(vec![StableId::new(11)]);
    assert_eq!(
        malformed.location_by_stable_id(StableId::new(31)),
        Err(Error::StableIdCountMismatch {
            entity: "vertices",
            expected: 2,
            actual: 1,
        })
    );
}

#[test]
fn compact_unused_topology_preserves_sidecars_and_plain_trimmed_parity() -> Result<()> {
    let trimmed = CompressedTrimmedShell::<usize, usize, (), ()> {
        vertices: vec![100, 101, 102, 103, 104],
        edges: vec![
            CompressedEdge {
                vertices: (0, 1),
                curve: 200,
            },
            CompressedEdge {
                vertices: (1, 4),
                curve: 201,
            },
            CompressedEdge {
                vertices: (1, 2),
                curve: 202,
            },
            CompressedEdge {
                vertices: (2, 0),
                curve: 203,
            },
        ],
        faces: vec![CompressedTrimmedFace {
            boundaries: vec![vec![
                CompressedEdgeUse {
                    index: 0,
                    orientation: true,
                    trim_curve: Some(()),
                },
                CompressedEdgeUse {
                    index: 2,
                    orientation: true,
                    trim_curve: Some(()),
                },
                CompressedEdgeUse {
                    index: 3,
                    orientation: true,
                    trim_curve: Some(()),
                },
            ]],
            orientation: true,
            surface: (),
        }],
        vertex_stable_ids: Some((10..15).map(StableId::new).collect()),
        edge_stable_ids: Some((20..24).map(StableId::new).collect()),
        face_stable_ids: Some(vec![StableId::new(30)]),
    };
    let mut expected_plain = trimmed.clone().erase_trims();
    let mut compacted = trimmed;

    compacted.compact_unused_topology()?;
    expected_plain.compact_unused_topology()?;

    assert_eq!(compacted.vertices, vec![100, 101, 102]);
    assert_eq!(
        compacted.vertex_stable_ids,
        Some(vec![
            StableId::new(10),
            StableId::new(11),
            StableId::new(12)
        ])
    );
    assert_eq!(
        compacted
            .edges
            .iter()
            .map(|edge| edge.curve)
            .collect::<Vec<_>>(),
        vec![200, 202, 203]
    );
    assert_eq!(
        compacted.edge_stable_ids,
        Some(vec![
            StableId::new(20),
            StableId::new(22),
            StableId::new(23)
        ])
    );
    assert_eq!(
        compacted.faces[0].boundaries[0]
            .iter()
            .map(|edge_use| edge_use.index)
            .collect::<Vec<_>>(),
        vec![0, 1, 2]
    );
    assert_eq!(compacted.clone().erase_trims(), expected_plain);
    Ok(())
}

/// Check transactional failure for either compressed shell representation.
#[track_caller]
fn assert_compaction_rejected_without_mutation<T: Clone + PartialEq + std::fmt::Debug>(
    mut shell: T,
    expected: &Error,
    compact: impl FnOnce(&mut T) -> Result<()>,
) {
    let original = shell.clone();
    assert_eq!(compact(&mut shell).as_ref(), Err(expected));
    assert_eq!(shell, original);
}

#[test]
fn compact_unused_topology_refuses_invalid_references_without_mutation() {
    let bad_edge_use = CompressedTrimmedShell::<(), (), (), ()> {
        vertices: vec![(), ()],
        edges: vec![CompressedEdge {
            vertices: (0, 1),
            curve: (),
        }],
        faces: vec![CompressedTrimmedFace {
            boundaries: vec![vec![CompressedEdgeUse {
                index: 7,
                orientation: true,
                trim_curve: None,
            }]],
            orientation: true,
            surface: (),
        }],
        vertex_stable_ids: Some(vec![StableId::new(1), StableId::new(2)]),
        edge_stable_ids: Some(vec![StableId::new(3)]),
        face_stable_ids: Some(vec![StableId::new(4)]),
    };

    let invalid_edge = Error::CompressedReferenceOutOfBounds {
        entity: "edge",
        index: 7,
        len: 1,
    };
    assert_compaction_rejected_without_mutation(
        bad_edge_use.clone(),
        &invalid_edge,
        CompressedTrimmedShell::compact_unused_topology,
    );
    assert_compaction_rejected_without_mutation(
        bad_edge_use.clone().erase_trims(),
        &invalid_edge,
        CompressedShell::compact_unused_topology,
    );

    let mut bad_vertex = bad_edge_use;
    bad_vertex.faces[0].boundaries[0][0].index = 0;
    bad_vertex.edges[0].vertices.1 = 9;
    let invalid_vertex = Error::CompressedReferenceOutOfBounds {
        entity: "vertex",
        index: 9,
        len: 2,
    };
    assert_compaction_rejected_without_mutation(
        bad_vertex.clone(),
        &invalid_vertex,
        CompressedTrimmedShell::compact_unused_topology,
    );
    assert_compaction_rejected_without_mutation(
        bad_vertex.clone().erase_trims(),
        &invalid_vertex,
        CompressedShell::compact_unused_topology,
    );

    let mut bad_ids = bad_vertex;
    bad_ids.face_stable_ids = Some(Vec::new());
    let invalid_ids = Error::StableIdCountMismatch {
        entity: "faces",
        expected: 1,
        actual: 0,
    };
    assert_compaction_rejected_without_mutation(
        bad_ids.clone(),
        &invalid_ids,
        CompressedTrimmedShell::compact_unused_topology,
    );
    assert_compaction_rejected_without_mutation(
        bad_ids.erase_trims(),
        &invalid_ids,
        CompressedShell::compact_unused_topology,
    );
}

#[test]
fn discarding_topology_identity_clears_sidecars_allocator_and_attributes() {
    let mut solid = CompressedTrimmedSolid::<(), (), (), ()> {
        boundaries: vec![CompressedTrimmedShell {
            vertices: vec![()],
            edges: Vec::new(),
            faces: Vec::new(),
            vertex_stable_ids: Some(vec![StableId::new(11)]),
            edge_stable_ids: Some(Vec::new()),
            face_stable_ids: Some(Vec::new()),
        }],
        id_allocator: Some({
            let mut allocator = StableIdAllocator::new();
            allocator
                .ensure_above(11)
                .expect("small stable id must fit");
            allocator
        }),
        attributes: Some(SolidAttributes::new()),
    };

    solid.discard_topology_identity();

    let shell = &solid.boundaries[0];
    assert!(shell.vertex_stable_ids.is_none());
    assert!(shell.edge_stable_ids.is_none());
    assert!(shell.face_stable_ids.is_none());
    assert!(solid.id_allocator.is_none());
    assert!(solid.attributes.is_none());
}

#[test]
fn cloned_without_trims_matches_clone_then_erase_trims() {
    let shell = CompressedTrimmedShell {
        vertices: vec![0usize, 1usize],
        edges: vec![CompressedEdge {
            vertices: (0, 1),
            curve: 5usize,
        }],
        faces: vec![CompressedTrimmedFace {
            boundaries: vec![vec![CompressedEdgeUse {
                index: 0,
                orientation: true,
                trim_curve: Some(7usize),
            }]],
            orientation: true,
            surface: (),
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    assert_eq!(shell.cloned_without_trims(), shell.erase_trims());
}

/// Rectangular planar patch over `[0, 1]^2`, used to check that a shell with
/// no vertices or edges still yields a usable bounding box.
#[derive(Clone, Debug)]
struct TestPatch;

impl ParametricSurface for TestPatch {
    type Point = Point3;
    type Vector = Vector3;
    fn evaluate(&self, u: f64, v: f64) -> Point3 { Point3::new(u * 10.0, v * 20.0, 0.0) }
    fn derivative_u(&self, _: f64, _: f64) -> Vector3 { Vector3::zero() }
    fn derivative_v(&self, _: f64, _: f64) -> Vector3 { Vector3::zero() }
    fn derivative_uu(&self, _: f64, _: f64) -> Vector3 { Vector3::zero() }
    fn derivative_uv(&self, _: f64, _: f64) -> Vector3 { Vector3::zero() }
    fn derivative_vv(&self, _: f64, _: f64) -> Vector3 { Vector3::zero() }
    fn derivative_mn(&self, _: usize, _: usize, _: f64, _: f64) -> Vector3 { Vector3::zero() }
    fn parameter_range(&self) -> (ParameterRange, ParameterRange) {
        use std::ops::Bound::Included;
        (
            (Included(0.0), Included(1.0)),
            (Included(0.0), Included(1.0)),
        )
    }
}

/// Straight segment; only needed so the shell's curve type satisfies the
/// bound on `bounding_box`. The untrimmed cases carry no edges.
#[derive(Clone, Debug)]
struct TestSegment;

impl ParametricCurve for TestSegment {
    type Point = Point3;
    type Vector = Vector3;
    fn evaluate(&self, t: f64) -> Point3 { Point3::new(t, 0.0, 0.0) }
    fn derivative(&self, _: f64) -> Vector3 { Vector3::zero() }
    fn derivative_2(&self, _: f64) -> Vector3 { Vector3::zero() }
    fn derivative_n(&self, _: usize, _: f64) -> Vector3 { Vector3::zero() }
    fn parameter_range(&self) -> ParameterRange {
        use std::ops::Bound::Included;
        (Included(0.0), Included(1.0))
    }
}

fn untrimmed_patch_shell() -> CompressedTrimmedShell<Point3, TestSegment, TestPatch, ()> {
    CompressedTrimmedShell {
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: vec![CompressedTrimmedFace {
            boundaries: Vec::new(),
            orientation: true,
            surface: TestPatch,
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    }
}

#[test]
fn bounding_box_falls_back_to_surfaces_without_vertices_or_edges() {
    let bdd_box = untrimmed_patch_shell().bounding_box();

    assert!(
        !bdd_box.is_empty(),
        "untrimmed shell must still produce a bounding box"
    );
    assert_eq!(bdd_box.min(), Point3::new(0.0, 0.0, 0.0));
    assert_eq!(bdd_box.max(), Point3::new(10.0, 20.0, 0.0));
}

#[test]
fn bounding_box_prefers_topology_over_surface_parameter_rectangle() {
    let mut shell = untrimmed_patch_shell();
    shell.vertices = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)];

    let bdd_box = shell.bounding_box();

    assert_eq!(bdd_box.min(), Point3::new(0.0, 0.0, 0.0));
    assert_eq!(
        bdd_box.max(),
        Point3::new(1.0, 1.0, 1.0),
        "a trimmed shell must not be inflated to the surface parameter rectangle"
    );
}

#[test]
fn relative_tolerance_scales_with_shell_size() {
    // Patch spans 10 x 20, so the diagonal is sqrt(500).
    let diameter = 500.0_f64.sqrt();
    let tolerance = untrimmed_patch_shell().relative_tolerance(1.0e-3);

    assert!(
        diameter.mul_add(-1.0e-3, tolerance).abs() < 1.0e-12,
        "expected {} got {tolerance}",
        diameter * 1.0e-3
    );
}

#[test]
fn relative_tolerance_never_falls_below_the_floor() {
    let empty = CompressedTrimmedShell::<Point3, TestSegment, TestPatch, ()> {
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    assert_eq!(
        empty.relative_tolerance(1.0e-3),
        KERNEL_EPSILON,
        "a shell with no geometry must clamp to the tolerance floor",
    );
}

#[test]
fn bounding_box_with_maps_every_sampled_point() {
    let offset = Vector3::new(100.0, 200.0, 300.0);
    let bdd_box = untrimmed_patch_shell().bounding_box_with(|point| point + offset);

    // The mapping has to reach the surface-fallback tier too, not just the
    // vertex/edge passes.
    assert_eq!(bdd_box.min(), Point3::new(100.0, 200.0, 300.0));
    assert_eq!(bdd_box.max(), Point3::new(110.0, 220.0, 300.0));
}

#[test]
fn bounding_box_with_maps_vertices_and_edges() {
    let mut shell = untrimmed_patch_shell();
    shell.vertices = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)];
    let offset = Vector3::new(5.0, 0.0, 0.0);

    let bdd_box = shell.bounding_box_with(|point| point + offset);

    assert_eq!(bdd_box.min(), Point3::new(5.0, 0.0, 0.0));
    assert_eq!(bdd_box.max(), Point3::new(6.0, 1.0, 1.0));
}

#[test]
fn bounding_box_is_bounding_box_with_identity() {
    let shell = untrimmed_patch_shell();

    assert_eq!(shell.bounding_box(), shell.bounding_box_with(|point| point),);
}

#[test]
fn split_non_simple_wires_drops_complete_same_edge_retrace() {
    let mut shell = CompressedShell {
        vertices: vec![(), ()],
        edges: vec![CompressedEdge {
            vertices: (0, 1),
            curve: (),
        }],
        faces: vec![CompressedFace {
            boundaries: vec![vec![
                CompressedEdgeIndex {
                    index: 0,
                    orientation: true,
                },
                CompressedEdgeIndex {
                    index: 0,
                    orientation: false,
                },
            ]],
            orientation: true,
            surface: (),
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    split_non_simple_compressed_wires(&mut shell);

    assert_eq!(shell.faces, [] as [compress::CompressedFace<()>; 0]);
}

#[test]
fn split_non_simple_wires_preserves_distinct_edge_digon() {
    let mut shell = CompressedShell {
        vertices: vec![(), ()],
        edges: vec![
            CompressedEdge {
                vertices: (0, 1),
                curve: (),
            },
            CompressedEdge {
                vertices: (1, 0),
                curve: (),
            },
        ],
        faces: vec![CompressedFace {
            boundaries: vec![vec![
                CompressedEdgeIndex {
                    index: 0,
                    orientation: true,
                },
                CompressedEdgeIndex {
                    index: 1,
                    orientation: true,
                },
            ]],
            orientation: true,
            surface: (),
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    split_non_simple_compressed_wires(&mut shell);

    assert_eq!(shell.faces.len(), 1);
    assert_eq!(shell.faces[0].boundaries.len(), 1);
    assert_eq!(shell.faces[0].boundaries[0].len(), 2);
}

#[test]
fn split_non_simple_wires_preserves_distinct_edge_digon_subloop() {
    // The boundary touches vertex 0 twice. The first lobe is a legitimate
    // two-edge digon (two DISTINCT edges), and the second lobe is a triangle.
    // Splitting the repeated vertex must keep both loops; it must not mistake
    // the digon for one edge retraced backwards merely because the endpoints
    // are the same.
    let mut shell = CompressedShell {
        vertices: vec![(), (), (), ()],
        edges: vec![
            CompressedEdge {
                vertices: (0, 1),
                curve: (),
            },
            CompressedEdge {
                vertices: (1, 0),
                curve: (),
            },
            CompressedEdge {
                vertices: (0, 2),
                curve: (),
            },
            CompressedEdge {
                vertices: (2, 3),
                curve: (),
            },
            CompressedEdge {
                vertices: (3, 0),
                curve: (),
            },
        ],
        faces: vec![CompressedFace {
            boundaries: vec![vec![
                CompressedEdgeIndex {
                    index: 0,
                    orientation: true,
                },
                CompressedEdgeIndex {
                    index: 1,
                    orientation: true,
                },
                CompressedEdgeIndex {
                    index: 2,
                    orientation: true,
                },
                CompressedEdgeIndex {
                    index: 3,
                    orientation: true,
                },
                CompressedEdgeIndex {
                    index: 4,
                    orientation: true,
                },
            ]],
            orientation: true,
            surface: (),
        }],
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };

    split_non_simple_compressed_wires(&mut shell);

    assert_eq!(shell.faces.len(), 1);
    let mut lengths = shell.faces[0]
        .boundaries
        .iter()
        .map(Vec::len)
        .collect::<Vec<_>>();
    lengths.sort_unstable();
    assert_eq!(lengths, vec![2, 3]);
    let kept = shell.faces[0]
        .boundaries
        .iter()
        .flatten()
        .map(|edge_use| edge_use.index)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(kept, std::collections::BTreeSet::from([0, 1, 2, 3, 4]));
}
