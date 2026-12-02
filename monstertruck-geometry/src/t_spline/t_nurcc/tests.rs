use super::*;
use crate::prelude::{Point3, assert_near};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

/// Creates a T-NURCC cube with sides of lenth `1`, lower front left point at `(0, 0, 0)`,
/// and all verticies in the first octant.
fn cube_spec() -> (Vec<Point3>, Vec<TnurccFaceSpec>) {
    let points = vec![
        Point3::from((0.0, 0.0, 0.0)), // 0
        Point3::from((0.0, 0.0, 1.0)), // 1
        Point3::from((1.0, 0.0, 1.0)), // 2
        Point3::from((1.0, 0.0, 0.0)), // 3
        Point3::from((0.0, 1.0, 0.0)), // 4
        Point3::from((0.0, 1.0, 1.0)), // 5
        Point3::from((1.0, 1.0, 1.0)), // 6
        Point3::from((1.0, 1.0, 0.0)), // 7
    ];

    let faces = vec![
        [
            // Front
            (0, vec![(3, 1.0)]),
            (3, vec![(2, 1.0)]),
            (2, vec![(1, 1.0)]),
            (1, vec![(0, 1.0)]),
        ],
        [
            // Left
            (0, vec![(1, 1.0)]),
            (1, vec![(5, 1.0)]),
            (5, vec![(4, 1.0)]),
            (4, vec![(0, 1.0)]),
        ],
        [
            // Top
            (1, vec![(2, 1.0)]),
            (2, vec![(6, 1.0)]),
            (6, vec![(5, 1.0)]),
            (5, vec![(1, 1.0)]),
        ],
        [
            // Back
            (4, vec![(5, 1.0)]),
            (5, vec![(6, 1.0)]),
            (6, vec![(7, 1.0)]),
            (7, vec![(4, 1.0)]),
        ],
        [
            // Right
            (2, vec![(3, 1.0)]),
            (3, vec![(7, 1.0)]),
            (7, vec![(6, 1.0)]),
            (6, vec![(2, 1.0)]),
        ],
        [
            // Bottom
            (0, vec![(4, 1.0)]),
            (4, vec![(7, 1.0)]),
            (7, vec![(3, 1.0)]),
            (3, vec![(0, 1.0)]),
        ],
    ];

    (points, faces)
}

fn make_cube() -> Result<Tnurcc<Point3>> {
    let (points, faces) = cube_spec();
    Tnurcc::new(points, faces)
}

/// Verify full incidence, closure, opposite orientation, and radial
/// reciprocity independently of the topology builder's fan validation.
fn verify_topology<P>(mesh: &Tnurcc<P>) {
    let topology = &mesh.topology;
    assert_eq!(mesh.points.len(), topology.vertices.len());
    let mut uses = vec![0_usize; topology.edges.len()];
    for face in 0..topology.face_count() {
        let boundary = topology.face(face);
        assert!(boundary.len() >= 4);
        let mut vertices = HashSet::new();
        for (position, &usage) in boundary.iter().enumerate() {
            let [from, to] = topology.endpoints(usage);
            assert!(vertices.insert(from));
            assert_eq!(
                to,
                topology.endpoints(boundary[(position + 1) % boundary.len()])[0]
            );
            assert_eq!(topology.edges[usage.index].faces[usage.start_slot()], face);
            let opposite = topology.adjacent_face(usage);
            assert_ne!(opposite, face);
            assert!(
                topology
                    .face(opposite)
                    .iter()
                    .any(|other| other.index == usage.index && other.reversed != usage.reversed)
            );
            uses[usage.index] += 1;
        }
    }
    assert!(uses.iter().all(|&count| count == 2));
    for (vertex, incidence) in topology.vertices.iter().enumerate() {
        let actual = topology.vertex_edges(vertex).collect::<HashSet<_>>();
        let expected = topology
            .edges
            .iter()
            .enumerate()
            .filter_map(|(index, edge)| edge.segment.endpoints.contains(&vertex).then_some(index))
            .collect::<HashSet<_>>();
        assert_eq!(actual, expected);
        assert_eq!(actual.len(), incidence.valence);
        for edge in actual {
            let next = topology.radial_neighbor(edge, vertex, false);
            assert_eq!(topology.radial_neighbor(next, vertex, true), edge);
        }
    }
}

/// Independent edge-spacing oracle, Sederberg Figure 10. The vertex order
/// of the output is original vertices, original-edge points, face points.
fn reference_refined_intervals(topology: &topology::Topology) -> HashMap<[usize; 2], f64> {
    let vertex_count = topology.vertices.len();
    let mut expected = HashMap::new();
    for (index, edge) in topology.edges.iter().enumerate() {
        for endpoint in edge.segment.endpoints {
            expected.insert(
                [endpoint, vertex_count + index],
                edge.segment.interval / 2.0,
            );
        }
    }
    for face in 0..topology.face_count() {
        let boundary = topology.face(face);
        for (index, usage) in boundary.iter().enumerate() {
            let previous = boundary[(index + boundary.len() - 1) % boundary.len()];
            let next = boundary[(index + 1) % boundary.len()];
            let interval = (topology.edges[previous.index].segment.interval
                + topology.edges[next.index].segment.interval)
                / 4.0;
            expected.insert(
                [
                    vertex_count + usage.index,
                    vertex_count + topology.edges.len() + face,
                ],
                interval,
            );
        }
    }
    expected
}

#[test]
fn indexed_constructor_preserves_nonuniform_segment_weights() -> Result<()> {
    let (mut points, mut faces) = cube_spec();
    // Distinct knot lengths in all three coordinate directions distinguish
    // the authored interval from the next interval in a boundary.
    for face in &mut faces {
        for (origin, chain) in face {
            let mut from = points[*origin];
            for (to, interval) in chain {
                let dest = points[*to];
                let delta = dest - from;
                *interval = delta
                    .x
                    .abs()
                    .mul_add(2.0, delta.y.abs().mul_add(3.0, 5.0 * delta.z.abs()));
                from = dest;
            }
        }
    }
    // Segment a shared edge on both incident faces. The two pieces have
    // different intervals and form one complete side of each rectangle.
    let inserted = points.len();
    points.push(Point3::new(0.25, 0.0, 0.0));
    faces[0][0].1 = vec![(inserted, 0.5), (3, 1.5)];
    faces[5][3].1 = vec![(inserted, 1.5), (0, 0.5)];
    let mut mesh = Tnurcc::new(points, faces)?;
    assert_eq!(mesh.topology.edges.len(), 13);
    assert_eq!(mesh.topology.vertices[inserted].valence, 2);
    for edge in &mesh.topology.edges {
        let [origin, dest] = edge.segment.endpoints.map(|vertex| mesh.points[vertex]);
        let delta = dest - origin;
        let expected = delta
            .x
            .abs()
            .mul_add(2.0, delta.y.abs().mul_add(3.0, 5.0 * delta.z.abs()));
        assert_near!(edge.segment.interval, expected);
    }
    verify_topology(&mesh);
    let expected = reference_refined_intervals(&mesh.topology);
    mesh.global_subdivide()?;
    assert_eq!(mesh.points.len(), 28);
    assert_eq!(mesh.topology.edges.len(), 52);
    assert_eq!(mesh.topology.face_count(), 26);
    verify_topology(&mesh);
    for edge in &mesh.topology.edges {
        let mut key = edge.segment.endpoints;
        key.sort_unstable();
        assert_near!(edge.segment.interval, expected[&key]);
    }
    mesh.global_subdivide()?;
    verify_topology(&mesh);
    Ok(())
}

#[test]
fn indexed_constructor_rejects_malformed_face_and_shared_edge_evidence() {
    let (points, faces) = cube_spec();
    let mut invalid = faces.clone();
    // Opposing side errors cancel in the old four-term comparison.
    invalid[0][0].1[0].1 = 2.0;
    invalid[0][3].1[0].1 = 2.0;
    assert!(matches!(
        Tnurcc::new(points.clone(), invalid),
        Err(Error::TnurccNonRectangularFace)
    ));

    let mut invalid = faces.clone();
    invalid[0][0].1[0].0 = 2;
    assert!(matches!(
        Tnurcc::new(points.clone(), invalid),
        Err(Error::TnurccMalformedFace)
    ));
    for interval in [-1.0, f64::NAN, f64::INFINITY] {
        let mut invalid = faces.clone();
        invalid[0][0].1[0].1 = interval;
        assert!(matches!(
            Tnurcc::new(points.clone(), invalid),
            Err(Error::TnurccMalformedFace)
        ));
    }
    let mut invalid = faces.clone();
    invalid[0][0].1[0].1 = 2.0;
    invalid[0][2].1[0].1 = 2.0;
    assert!(matches!(
        Tnurcc::new(points.clone(), invalid),
        Err(Error::TnurccMalformedFace)
    ));

    let mut invalid = faces.clone();
    invalid[1] = invalid[0].clone();
    assert!(matches!(
        Tnurcc::new(points.clone(), invalid),
        Err(Error::TnurccMalformedFace)
    ));

    let mut invalid = faces;
    invalid.push(invalid[0].clone());
    assert!(matches!(
        Tnurcc::new(points, invalid),
        Err(Error::TnurccEdgeTripleFace)
    ));
}

#[test]
fn indexed_constructor_rejects_disconnected_vertex_fans() {
    let (mut points, mut faces) = cube_spec();
    let (second_points, second_faces) = cube_spec();
    // Both cubes have closed manifold edges but share just vertex zero.
    let offset = points.len() - 1;
    points.extend(second_points.into_iter().skip(1));
    faces.extend(second_faces.into_iter().map(|face| {
        face.map(|(origin, chain)| {
            let remap = |index| if index == 0 { 0 } else { index + offset };
            (
                remap(origin),
                chain
                    .into_iter()
                    .map(|(index, interval)| (remap(index), interval))
                    .collect(),
            )
        })
    }));
    assert!(matches!(
        Tnurcc::new(points, faces),
        Err(Error::TnurccMalformedFace)
    ));
}

#[test]
fn failed_topology_preflight_does_not_leak_control_points() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    #[derive(Debug)]
    struct DropProbe(Arc<AtomicUsize>);
    impl Drop for DropProbe {
        fn drop(&mut self) { self.0.fetch_add(1, Ordering::Relaxed); }
    }
    let (points, mut faces) = cube_spec();
    let count = points.len();
    let dropped = Arc::new(AtomicUsize::new(0));
    let probes = points
        .into_iter()
        .map(|_| DropProbe(Arc::clone(&dropped)))
        .collect();
    faces.pop();
    assert!(matches!(
        Tnurcc::new(probes, faces),
        Err(Error::TnurccMissingFace)
    ));
    assert_eq!(dropped.load(Ordering::Relaxed), count);
}

fn mean(points: impl Iterator<Item = Point3>, count: usize) -> Point3 {
    points.fold(Point3::new(0.0, 0.0, 0.0), |sum, point| {
        sum + point.to_vec()
    }) / crate::usize_to_f64(count)
}

/// Ordinary Catmull-Clark equations, with face/edge incidence derived
/// separately from the nonuniform stencil implementation.
fn uniform_reference(mesh: &Tnurcc<Point3>) -> Vec<Point3> {
    let topology = &mesh.topology;
    let faces = (0..topology.face_count())
        .map(|face| {
            let ring = topology.face(face);
            mean(
                ring.iter()
                    .map(|&usage| mesh.points[topology.endpoints(usage)[0]]),
                ring.len(),
            )
        })
        .collect::<Vec<_>>();
    let midpoints = topology
        .edges
        .iter()
        .map(|edge| {
            mean(
                edge.segment
                    .endpoints
                    .into_iter()
                    .map(|vertex| mesh.points[vertex]),
                2,
            )
        })
        .collect::<Vec<_>>();
    let vertices = mesh.points.iter().enumerate().map(|(vertex, &point)| {
        let edges = topology
            .edges
            .iter()
            .enumerate()
            .filter(|(_, edge)| edge.segment.endpoints.contains(&vertex))
            .collect::<Vec<_>>();
        let incident_faces = edges
            .iter()
            .flat_map(|(_, edge)| edge.faces)
            .collect::<HashSet<_>>();
        let valence = crate::usize_to_f64(edges.len());
        let face_average = mean(
            incident_faces.iter().map(|&face| faces[face]),
            incident_faces.len(),
        );
        let edge_average = mean(
            edges.iter().map(|(index, _)| midpoints[*index]),
            edges.len(),
        );
        (point * (valence - 3.0) + (edge_average * 2.0).to_vec() + face_average.to_vec()) / valence
    });
    let edge_points = topology.edges.iter().map(|edge| {
        let [origin, dest] = edge.segment.endpoints.map(|vertex| mesh.points[vertex]);
        let [left, right] = edge.faces.map(|face| faces[face]);
        mean([origin, dest, left, right].into_iter(), 4)
    });
    vertices
        .chain(edge_points)
        .chain(faces.iter().copied())
        .collect()
}

#[test]
fn uniform_refinement_matches_catmull_clark_at_every_level() -> Result<()> {
    let mut mesh = make_cube()?;
    for (count, interval) in [(26, 0.5_f64), (98, 0.25), (386, 0.125)] {
        let expected = uniform_reference(&mesh);
        mesh.global_subdivide()?;
        assert_eq!(mesh.points.len(), count);
        assert_eq!(mesh.points.len(), expected.len());
        for (&actual, expected) in mesh.points.iter().zip(expected) {
            assert_near!(actual, expected);
        }
        assert!(
            mesh.topology
                .edges
                .iter()
                .all(|edge| edge.segment.interval.to_bits() == interval.to_bits())
        );
        verify_topology(&mesh);
    }
    Ok(())
}

#[test]
fn uniform_knot_scale_and_zero_intervals_remain_finite() -> Result<()> {
    let (points, faces) = cube_spec();
    let mut ordinary = Tnurcc::new(points.clone(), faces.clone())?;
    ordinary.global_subdivide()?;
    for scale in [1.0e-200, 1.0e200, 0.0] {
        let scaled = faces
            .clone()
            .into_iter()
            .map(|face| {
                face.map(|(origin, mut chain)| {
                    for (_, interval) in &mut chain {
                        *interval *= scale;
                    }
                    (origin, chain)
                })
            })
            .collect();
        let mut mesh = Tnurcc::new(points.clone(), scaled)?;
        mesh.global_subdivide()?;
        assert!(
            mesh.points
                .iter()
                .all(|point| point.x.is_finite() && point.y.is_finite() && point.z.is_finite())
        );
        if scale > 0.0 {
            for (&actual, &expected) in mesh.points.iter().zip(&ordinary.points) {
                assert_near!(actual, expected);
            }
        } else {
            assert_eq!(&mesh.points[..points.len()], points.as_slice());
        }
        verify_topology(&mesh);
    }
    Ok(())
}

#[test]
fn refinement_failure_leaves_the_original_index_topology_intact() -> Result<()> {
    let (mut points, faces) = cube_spec();
    points[0].x = f64::NAN;
    let mut mesh = Tnurcc::new(points, faces)?;
    let before = mesh.clone();
    assert!(mesh.global_subdivide().is_err());
    assert_eq!(mesh.points.len(), before.points.len());
    assert_eq!(mesh.topology.edges.len(), before.topology.edges.len());
    for (actual, original) in mesh.points.iter().zip(before.points) {
        assert_eq!(actual.x.to_bits(), original.x.to_bits());
        assert_eq!(actual.y.to_bits(), original.y.to_bits());
        assert_eq!(actual.z.to_bits(), original.z.to_bits());
    }
    verify_topology(&mesh);
    Ok(())
}

#[test]
fn quad_constructor_and_clone_preserve_closed_topology() -> Result<()> {
    let (points, faces) = cube_spec();
    let quads = faces
        .iter()
        .map(|face| face.each_ref().map(|(origin, _)| *origin))
        .collect::<Vec<_>>();
    assert!(matches!(
        Tnurcc::from_quad_mesh(points.clone(), &quads[..5]),
        Err(Error::TnurccMissingFace)
    ));
    let mesh = Tnurcc::from_quad_mesh(points, &quads)?;
    verify_topology(&mesh);
    assert_eq!(mesh.topology.edges.len(), 12);
    assert_eq!(mesh.topology.face_count(), 6);
    assert!(
        mesh.topology
            .vertices
            .iter()
            .all(|vertex| vertex.valence == 3)
    );
    let mut clone = mesh.clone();
    clone.global_subdivide()?;
    clone.global_subdivide()?;
    assert_eq!(mesh.points.len(), 8);
    assert_eq!(clone.points.len(), 98);
    verify_topology(&clone);
    Ok(())
}

#[test]
fn tmesh_chart_connections_are_reciprocal_and_evaluable() -> Result<()> {
    use crate::t_spline::TmeshDirection;
    let mesh = make_cube()?.to_tmesh(2)?;
    assert!(mesh.control_points().len() > 20);
    for point in mesh.control_points() {
        let guard = point.read();
        for direction in TmeshDirection::iter() {
            let Some((Some(other), interval)) = guard.get(direction) else {
                continue;
            };
            let other = other.read();
            let Some((Some(back), reverse_interval)) = other.get(direction.flip()) else {
                return Err(Error::TmeshMalformedMesh);
            };
            assert!(Arc::ptr_eq(back, point));
            assert_eq!(interval.to_bits(), reverse_interval.to_bits());
        }
    }
    for (s, t) in [(0.25, 0.25), (0.5, 0.5), (0.75, 0.75), (0.1, 0.9)] {
        let point = mesh.try_evaluate(s, t)?;
        assert!(point.x.is_finite() && point.y.is_finite() && point.z.is_finite());
    }
    Ok(())
}

#[test]
fn first_component_chart_ignores_disconnected_shells_without_iteration_cutoff() -> Result<()> {
    let (mut points, mut faces) = cube_spec();
    let (other_points, other_faces) = cube_spec();
    let offset = points.len();
    points.extend(other_points);
    faces.extend(other_faces.into_iter().map(|face| {
        face.map(|(origin, chain)| {
            (
                origin + offset,
                chain
                    .into_iter()
                    .map(|(index, interval)| (index + offset, interval))
                    .collect(),
            )
        })
    }));
    let mesh = Tnurcc::new(points, faces)?;
    verify_topology(&mesh);
    let reference = make_cube()?.to_tmesh(0)?;
    let chart = mesh.to_tmesh(0)?;
    assert_eq!(
        chart.control_points().len(),
        reference.control_points().len()
    );
    for (point, expected) in chart
        .control_points()
        .iter()
        .zip(reference.control_points())
    {
        assert_eq!(point.read().point(), expected.read().point());
        assert_eq!(
            point.read().knot_coordinates(),
            expected.read().knot_coordinates()
        );
    }
    Ok(())
}
