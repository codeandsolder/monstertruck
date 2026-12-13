//! Validate compressed B-rep topology without materializing its geometry.
//!
//! A periodic STEP curve can have one vertex at both ends, and a face
//! chart may use a seam twice. Those are valid compressed incidences,
//! even though runtime edges/wires require distinct vertices. Validate
//! the actual chart identifications, then use an ephemeral subdivided
//! topology-only shell to enforce the same solid-boundary invariant as
//! the runtime representation. Never split the stored curves or trims.

use crate::{
    Edge, Face, Result, Shell, Vertex, Wire,
    compress::{CompressedTrimmedFace, CompressedTrimmedShell},
    errors::Error,
};
use rustc_hash::FxHashMap as HashMap;

/// Connectivity of corner occurrences identified by seam gluing.
const fn root(parents: &mut [usize], mut corner: usize) -> usize {
    while parents[corner] != corner {
        parents[corner] = parents[parents[corner]];
        corner = parents[corner];
    }
    corner
}

const fn join(parents: &mut [usize], a: usize, b: usize) {
    let a = root(parents, a);
    let b = root(parents, b);
    parents[a] = b;
}

#[derive(Clone, Copy)]
struct CoedgeCorners {
    start: usize,
    end: usize,
    forward: bool,
}

/// In the cut chart, each corner is a distinct occurrence. Only the
/// two opposed uses of a shared seam may identify occurrences on the
/// same face. A repeated vertex not explained by those identifications
/// is still a non-simple boundary, not a periodic chart.
fn validate_face_chart<S, T>(
    face: &CompressedTrimmedFace<S, T>,
    endpoints: &[(usize, usize)],
) -> Result<()> {
    if face.boundaries.is_empty() {
        return Err(Error::EmptyWire);
    }
    let count = face.boundaries.iter().map(Vec::len).sum();
    let mut parents: Vec<_> = (0..count).collect();
    let mut vertices = Vec::with_capacity(count);
    let mut uses = HashMap::<usize, CoedgeCorners>::default();
    for wire in &face.boundaries {
        if wire.is_empty() {
            return Err(Error::EmptyWire);
        }
        let base = vertices.len();
        for (i, edge) in wire.iter().enumerate() {
            let (a, b) = endpoints[edge.index];
            let corner = CoedgeCorners {
                start: base + i,
                end: base + (i + 1) % wire.len(),
                forward: edge.orientation,
            };
            vertices.push(if edge.orientation { a } else { b });
            if let Some(first) = uses.insert(edge.index, corner) {
                if first.forward == corner.forward {
                    return Err(Error::NotClosedShell);
                }
                join(&mut parents, first.start, corner.end);
                join(&mut parents, first.end, corner.start);
            }
        }
    }

    let mut representatives = HashMap::default();
    for (corner, vertex) in vertices.into_iter().enumerate() {
        let representative = root(&mut parents, corner);
        if representatives
            .insert(vertex, representative)
            .is_some_and(|prior| prior != representative)
        {
            return Err(Error::NotSimpleWire);
        }
    }
    Ok(())
}

pub(super) fn check_shell<P, C, S, T>(shell: &CompressedTrimmedShell<P, C, S, T>) -> Result<()> {
    let vertices = Vertex::from_points(vec![(); shell.vertices.len()]);
    let mut edges = Vec::with_capacity(shell.edges.len());
    let endpoints = shell
        .edges
        .iter()
        .map(|edge| edge.vertices)
        .collect::<Vec<_>>();
    for &(front, back) in &endpoints {
        let (a, b) = (&vertices[front], &vertices[back]);
        // Subdivision is solely in the incidence view: two edge-end
        // identities of a closed curve must remain distinguishable in
        // the vertex-link graph used by Shell::singular_vertices.
        let segments = if front == back {
            let midpoint = Vertex::new(());
            vec![Edge::new(a, &midpoint, ())?, Edge::new(&midpoint, b, ())?]
        } else {
            vec![Edge::new(a, b, ())?]
        };
        edges.push(segments);
    }
    let mut topology = Shell::new();
    for face in &shell.faces {
        validate_face_chart(face, &endpoints)?;
        let mut wires = Vec::with_capacity(face.boundaries.len());
        for boundary in &face.boundaries {
            let wire = boundary
                .iter()
                .flat_map(|edge| {
                    let segments = &edges[edge.index];
                    if edge.orientation {
                        segments.clone()
                    } else {
                        segments.iter().rev().map(Edge::inverse).collect()
                    }
                })
                .collect::<Wire<_, _>>();
            if !wire.is_closed() {
                return Err(Error::NotClosedWire);
            }
            wires.push(wire);
        }
        // Chart regularity has already been checked on its seam quotient.
        // This temporary incidence-only face is never used for geometry.
        let mut face_view = Face::new_unchecked(wires, ());
        if !face.orientation {
            face_view.invert();
        }
        topology.push(face_view);
    }
    topology.check_solid_boundary()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compress::{CompressedEdge, CompressedEdgeUse};

    fn face(uses: &[(usize, bool)]) -> CompressedTrimmedFace<(), ()> {
        CompressedTrimmedFace {
            boundaries: vec![
                uses.iter()
                    .map(|&(index, orientation)| CompressedEdgeUse {
                        index,
                        orientation,
                        trim_curve: None,
                    })
                    .collect(),
            ],
            orientation: true,
            surface: (),
        }
    }

    // A cylinder's two full-circle caps and one seam. Geometry is
    // irrelevant to the topological theorem; the integration test uses
    // the actual circular through-bore and native inverse chamfers.
    fn cylinder() -> CompressedTrimmedShell<(), (), (), ()> {
        CompressedTrimmedShell {
            vertices: vec![(), ()],
            edges: [(0, 0), (1, 1), (0, 1)]
                .into_iter()
                .map(|vertices| CompressedEdge {
                    vertices,
                    curve: (),
                })
                .collect(),
            faces: vec![
                face(&[(0, false)]),
                face(&[(1, true)]),
                face(&[(0, true), (2, true), (1, false), (2, false)]),
            ],
            vertex_stable_ids: None,
            edge_stable_ids: None,
            face_stable_ids: None,
        }
    }

    #[test]
    fn periodic_chart_is_a_closed_manifold_without_runtime_splitting() -> Result<()> {
        let shell = cylinder();
        check_shell(&shell)?;
        assert_eq!(shell.vertices.len(), 2);
        assert_eq!(shell.edges.len(), 3);
        Ok(())
    }

    #[test]
    fn periodic_chart_still_rejects_open_or_misoriented_shells() {
        let mut shell = cylinder();
        shell.faces[0].orientation = false;
        assert_eq!(check_shell(&shell), Err(Error::NotClosedShell));
        shell.faces.remove(0);
        assert_eq!(check_shell(&shell), Err(Error::NotClosedShell));
    }

    #[test]
    fn unrelated_repeated_corners_are_not_seam_identifications() {
        let face = face(&[(0, true), (1, true), (2, true), (3, true)]);
        let endpoints = [(0, 1), (1, 0), (0, 2), (2, 0)];
        assert_eq!(
            validate_face_chart(&face, &endpoints),
            Err(Error::NotSimpleWire)
        );
    }

    #[test]
    fn two_periodic_shells_touching_only_at_one_vertex_are_not_manifold() {
        let mut shell = cylinder();
        let other = cylinder();
        shell.vertices.push(());
        shell.edges.extend(other.edges.into_iter().map(|mut edge| {
            let remap = |vertex| if vertex == 0 { 0 } else { 2 };
            edge.vertices = (remap(edge.vertices.0), remap(edge.vertices.1));
            edge
        }));
        shell.faces.extend(other.faces.into_iter().map(|mut face| {
            for edge in face.boundaries.iter_mut().flatten() {
                edge.index += 3;
            }
            face
        }));
        assert_eq!(check_shell(&shell), Err(Error::NotManifold));
    }
}
