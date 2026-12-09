//! Recover distinct oriented manifold sheets from a geometrically welded
//! boundary. At a multiple-use edge, pair adjacent coedges around the
//! tangent according to their material-side orientation, not pointer identity.
use super::{BooleanTolerance, ShapeOpsCurve, ShapeOpsSurface, Shell};
use monstertruck_geometry::{meridian_carrier::normal_basis, prelude::*};
use monstertruck_topology::compress::{CompressedEdge, CompressedFace, CompressedShell};
use std::collections::VecDeque;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Coedge {
    face: usize,
    wire: usize,
    position: usize,
    forward: bool,
}

type Pair = [Coedge; 2];

fn incidence<S>(faces: &[CompressedFace<S>], edge_count: usize) -> Option<Vec<Vec<Coedge>>> {
    let mut uses = vec![Vec::new(); edge_count];
    for (face_index, face) in faces.iter().enumerate() {
        for (wire_index, wire) in face.boundaries.iter().enumerate() {
            for (position, edge) in wire.iter().enumerate() {
                uses.get_mut(edge.index)?.push(Coedge {
                    face: face_index,
                    wire: wire_index,
                    position,
                    forward: edge.orientation == face.orientation,
                });
            }
        }
    }
    Some(uses)
}

fn unit_vector(value: Vector3) -> Option<Vector3> {
    let norm = value.magnitude();
    (norm.is_finite() && norm > 0.0).then(|| value / norm)
}

fn radial_pairs<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    edge: &CompressedEdge<C>,
    faces: &[CompressedFace<S>],
    uses: &[Coedge],
    parameter: f64,
    tolerance: BooleanTolerance,
) -> Option<Vec<Pair>> {
    let point = edge.curve.evaluate(parameter);
    let tangent = unit_vector(edge.curve.derivative(parameter))?;
    let (radial, transverse) = normal_basis(tangent);
    let mut rays = Vec::with_capacity(uses.len());
    for &use_ in uses {
        let face = faces.get(use_.face)?;
        let surface = &face.surface;
        let (u, v) = surface
            .search_parameter(point, None, 100)
            .or_else(|| surface.search_nearest_parameter(point, None, 100))?;
        let residual = surface.evaluate(u, v).distance(point);
        if !residual.is_finite() || residual > tolerance.surface_support_residual() {
            return None;
        }
        let normal = unit_vector(surface.normal(u, v))? * if face.orientation { 1.0 } else { -1.0 };
        let inward = unit_vector(normal.cross(tangent))? * if use_.forward { 1.0 } else { -1.0 };
        let angle = inward.dot(transverse).atan2(inward.dot(radial));
        if !angle.is_finite() {
            return None;
        }
        rays.push((angle, use_));
    }
    rays.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut pairs = Vec::with_capacity(uses.len() / 2);
    for (i, &(angle, use_)) in rays.iter().enumerate() {
        let (next_angle, next) = rays[(i + 1) % rays.len()];
        let gap = (next_angle - angle).rem_euclid(std::f64::consts::TAU);
        // A coincident/tangent ray does not identify a unique radial sector.
        if gap <= tolerance.angular || use_.forward == next.forward {
            return None;
        }
        // For a reverse coedge, material is counterclockwise of the inward
        // face ray. The following forward coedge bounds the same sector.
        if !use_.forward {
            pairs.push([use_, next]);
        }
    }
    pairs.sort_unstable();
    Some(pairs)
}

fn pair_edge<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    edge: &CompressedEdge<C>,
    faces: &[CompressedFace<S>],
    uses: &[Coedge],
    tolerance: BooleanTolerance,
) -> Option<Vec<Pair>> {
    if let [a, b] = uses {
        return (a.forward != b.forward).then_some(vec![[*a, *b]]);
    }
    if uses.len() < 4 || !uses.len().is_multiple_of(2) {
        return None;
    }
    let (lo, hi) = edge.curve.range_tuple();
    if !lo.is_finite() || !hi.is_finite() || hi <= lo {
        return None;
    }
    // The local radial order must agree at independent regular positions;
    // unresolved or changing order is not repaired by guessing.
    let mut samples = [0.125, 0.375, 0.5, 0.625, 0.875].into_iter();
    let at = |fraction| {
        radial_pairs(
            edge,
            faces,
            uses,
            (hi - lo).mul_add(fraction, lo),
            tolerance,
        )
    };
    let pairs = at(samples.next()?)?;
    for fraction in samples {
        if at(fraction)? != pairs {
            return None;
        }
    }
    Some(pairs)
}

fn split_edges<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    compressed: &mut CompressedShell<Point3, C, S>,
    tolerance: BooleanTolerance,
) -> Option<()> {
    let uses = incidence(&compressed.faces, compressed.edges.len())?;
    let mut edges = Vec::new();
    for (edge, uses) in compressed.edges.iter().zip(uses) {
        for pair in pair_edge(edge, &compressed.faces, &uses, tolerance)? {
            let index = edges.len();
            edges.push(edge.clone());
            for use_ in pair {
                compressed.faces[use_.face].boundaries[use_.wire][use_.position].index = index;
            }
        }
    }
    compressed.edges = edges;
    Some(())
}

/// The two uses of a paired edge share endpoint slots. Consecutive coedges
/// in a wire identify a corner. Connected corner fans, not old welded
/// vertex indices, determine the new vertex identity.
fn split_vertex_fans<C, S>(compressed: &mut CompressedShell<Point3, C, S>) -> Option<()> {
    let endpoint_count = compressed.edges.len().checked_mul(2)?;
    let mut adjacency = vec![Vec::new(); endpoint_count];
    let original = compressed
        .edges
        .iter()
        .flat_map(|edge| <[usize; 2]>::from(edge.vertices))
        .collect::<Vec<_>>();
    for face in &compressed.faces {
        for wire in &face.boundaries {
            for (edge, next) in wire.iter().zip(wire.iter().cycle().skip(1)) {
                let back = edge.index * 2 + usize::from(edge.orientation);
                let front = next.index * 2 + usize::from(!next.orientation);
                if original[back] != original[front] {
                    return None;
                }
                adjacency[back].push(front);
                adjacency[front].push(back);
            }
        }
    }
    let mut indices = vec![None; endpoint_count];
    let mut vertices = Vec::new();
    for start in 0..endpoint_count {
        if indices[start].is_some() {
            continue;
        }
        let index = vertices.len();
        vertices.push(*compressed.vertices.get(original[start])?);
        indices[start] = Some(index);
        let mut queue = VecDeque::from([start]);
        while let Some(node) = queue.pop_front() {
            for &next in &adjacency[node] {
                if indices[next].is_none() {
                    indices[next] = Some(index);
                    queue.push_back(next);
                }
            }
        }
    }
    for (edge, endpoints) in compressed.edges.iter_mut().zip(indices.as_chunks::<2>().0) {
        edge.vertices = (endpoints[0]?, endpoints[1]?);
    }
    compressed.vertices = vertices;
    Some(())
}

pub(super) fn separate<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    shell: &Shell<Point3, C, S>,
    tolerance: BooleanTolerance,
) -> Option<Vec<Shell<Point3, C, S>>> {
    let mut compressed = shell.compress();
    split_edges(&mut compressed, tolerance)?;
    split_vertex_fans(&mut compressed)?;
    // Boolean surgery creates new edge/vertex identities, not aliases of
    // the original welded identities. Keep all geometry and face direction.
    compressed.discard_topology_identity();
    let rebuilt = Shell::extract(compressed).ok()?;
    let boundaries = rebuilt.connected_components();
    boundaries
        .iter()
        .all(|boundary| {
            boundary.check_solid_boundary().is_ok()
                && boundary
                    .edge_iter()
                    .all(|edge| edge.is_geometric_consistent())
        })
        .then_some(boundaries)
}
