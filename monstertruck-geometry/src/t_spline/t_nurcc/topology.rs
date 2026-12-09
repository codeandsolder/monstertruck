//! Indexed, closed, orientable topology shared by construction, refinement
//! and chart extraction. There are no reference cycles or per-edge locks.

use super::{Error, Result, TnurccFaceSpec, weight::Weight};
use smallvec::SmallVec;
use std::{
    collections::{HashMap, HashSet},
    ops::Range,
};

#[derive(Clone, Copy, Debug)]
pub(super) struct Segment {
    pub(super) endpoints: [usize; 2],
    pub(super) interval: f64,
}

fn authored_boundary(spec: TnurccFaceSpec, point_count: usize) -> Result<SmallVec<[Segment; 8]>> {
    let corners = spec.each_ref().map(|(origin, _)| *origin);
    let mut segments = SmallVec::new();
    let mut dimensions = [Weight::ZERO; 4];
    for (side, (origin, chain)) in spec.into_iter().enumerate() {
        if chain.is_empty() {
            return Err(Error::TnurccIncompleteFaceEdge);
        }
        if origin >= point_count
            || chain.last().map(|&(index, _)| index) != Some(corners[(side + 1) % 4])
        {
            return Err(Error::TnurccMalformedFace);
        }
        let mut from = origin;
        for (to, interval) in chain {
            if to >= point_count || from == to || !interval.is_finite() || interval < 0.0 {
                return Err(Error::TnurccMalformedFace);
            }
            segments.push(Segment {
                endpoints: [from, to],
                interval,
            });
            dimensions[side] = dimensions[side] + Weight::from_interval(interval);
            from = to;
        }
    }
    if !dimensions[0].same_interval(dimensions[2]) || !dimensions[1].same_interval(dimensions[3]) {
        return Err(Error::TnurccNonRectangularFace);
    }
    // Keep the historical reference-edge position, but rotate entire
    // segments so the interval remains attached to its authored endpoints.
    segments.rotate_left(1);
    Ok(segments)
}

#[derive(Clone, Copy, Debug)]
pub(super) struct EdgeUse {
    pub(super) index: usize,
    pub(super) reversed: bool,
}

impl EdgeUse {
    pub(super) const fn start_slot(self) -> usize { if self.reversed { 1 } else { 0 } }

    pub(super) const fn end_slot(self) -> usize { 1 - self.start_slot() }

    const fn face_slot(self) -> usize { self.start_slot() }

    const fn previous_slot(self) -> usize { 2 * self.face_slot() }

    const fn next_slot(self) -> usize { self.previous_slot() + 1 }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Edge {
    pub(super) segment: Segment,
    pub(super) faces: [usize; 2],
    // Left previous, left next, right previous, right next.
    neighbors: [usize; 4],
}

impl Edge {
    pub(super) fn endpoint_slot(self, vertex: usize) -> usize {
        usize::from(self.segment.endpoints[0] != vertex)
    }

    const fn adjacent(self, endpoint: usize, clockwise: bool) -> usize {
        let slot = if clockwise {
            3 - 2 * endpoint
        } else {
            2 * endpoint
        };
        self.neighbors[slot]
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Vertex {
    pub(super) incoming: usize,
    pub(super) valence: usize,
}

#[derive(Clone, Debug)]
pub(super) struct Topology {
    pub(super) vertices: Vec<Vertex>,
    pub(super) edges: Vec<Edge>,
    faces: Vec<Range<usize>>,
    boundary: Vec<EdgeUse>,
}

impl Topology {
    pub(super) fn new(point_count: usize, faces: Vec<TnurccFaceSpec>) -> Result<Self> {
        let mut builder = Builder::new(point_count, faces.len());
        for face in faces {
            builder.add_face(authored_boundary(face, point_count)?)?;
        }
        builder.finish()
    }

    pub(super) fn from_quads(point_count: usize, faces: &[[usize; 4]]) -> Result<Self> {
        let mut builder = Builder::new(point_count, faces.len());
        for face in faces {
            // Match authored_boundary's reference-edge rotation.
            let segments: [Segment; 4] = std::array::from_fn(|index| Segment {
                endpoints: [face[(index + 1) % 4], face[(index + 2) % 4]],
                interval: 1.0,
            });
            builder.add_face(segments)?;
        }
        builder.finish()
    }

    pub(super) const fn face_count(&self) -> usize { self.faces.len() }

    pub(super) fn face(&self, face: usize) -> &[EdgeUse] {
        &self.boundary[self.faces[face].clone()]
    }

    pub(super) fn endpoints(&self, usage: EdgeUse) -> [usize; 2] {
        let endpoints = self.edges[usage.index].segment.endpoints;
        [endpoints[usage.start_slot()], endpoints[usage.end_slot()]]
    }

    pub(super) fn adjacent_face(&self, usage: EdgeUse) -> usize {
        self.edges[usage.index].faces[1 - usage.face_slot()]
    }

    pub(super) fn radial_neighbor(&self, edge: usize, vertex: usize, clockwise: bool) -> usize {
        let edge = self.edges[edge];
        edge.adjacent(edge.endpoint_slot(vertex), clockwise)
    }

    pub(super) fn vertex_edges(&self, vertex: usize) -> impl Iterator<Item = usize> + '_ {
        let Vertex { incoming, valence } = self.vertices[vertex];
        std::iter::successors(Some(incoming), move |&edge| {
            Some(self.radial_neighbor(edge, vertex, false))
        })
        .take(valence)
    }

    fn validate_vertex_fans(&self) -> Result<()> {
        for (index, vertex) in self.vertices.iter().enumerate() {
            let mut current = vertex.incoming;
            for step in 0..vertex.valence {
                if !self.edges[current].segment.endpoints.contains(&index) {
                    return Err(Error::TnurccMalformedFace);
                }
                current = self.radial_neighbor(current, index, false);
                if (current == vertex.incoming) != (step + 1 == vertex.valence) {
                    return Err(Error::TnurccMalformedFace);
                }
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct PendingEdge {
    segment: Segment,
    faces: [Option<usize>; 2],
    neighbors: [usize; 4],
}

#[derive(Clone, Copy, Default)]
struct PendingVertex {
    incoming: Option<usize>,
    valence: usize,
}

/// The index is construction scratch only. Every incidence is proven before
/// the completed topology is returned.
pub(super) struct Builder {
    vertices: Vec<PendingVertex>,
    edges: Vec<PendingEdge>,
    index: HashMap<[usize; 2], usize>,
    faces: Vec<Range<usize>>,
    boundary: Vec<EdgeUse>,
    visited: HashSet<usize>,
}

impl Builder {
    pub(super) fn new(point_count: usize, face_count: usize) -> Self {
        Self {
            vertices: vec![PendingVertex::default(); point_count],
            edges: Vec::new(),
            index: HashMap::new(),
            faces: Vec::with_capacity(face_count),
            boundary: Vec::new(),
            visited: HashSet::new(),
        }
    }

    pub(super) fn add_face(&mut self, segments: impl IntoIterator<Item = Segment>) -> Result<()> {
        let face_index = self.faces.len();
        let start = self.boundary.len();
        self.visited.clear();
        let mut first = None;
        let mut previous_end = None;
        for segment in segments {
            let [from, to] = segment.endpoints;
            if previous_end.is_some_and(|end| end != from) || !self.visited.insert(from) {
                return Err(Error::TnurccMalformedFace);
            }
            first.get_or_insert(from);
            previous_end = Some(to);
            let usage = self.add_edge_use(segment, face_index)?;
            self.boundary.push(usage);
        }
        let end = self.boundary.len();
        if end - start < 4 || first != previous_end {
            return Err(Error::TnurccMalformedFace);
        }
        let uses = &self.boundary[start..end];
        for (position, current) in uses.iter().copied().enumerate() {
            let previous = uses[(position + uses.len() - 1) % uses.len()];
            let next = uses[(position + 1) % uses.len()];
            let edge = &mut self.edges[current.index];
            edge.neighbors[current.previous_slot()] = previous.index;
            edge.neighbors[current.next_slot()] = next.index;
        }
        self.faces.push(start..end);
        Ok(())
    }

    fn add_edge_use(&mut self, segment: Segment, face: usize) -> Result<EdgeUse> {
        let [from, to] = segment.endpoints;
        if from == to
            || from >= self.vertices.len()
            || to >= self.vertices.len()
            || !segment.interval.is_finite()
            || segment.interval < 0.0
        {
            return Err(Error::TnurccMalformedFace);
        }
        let mut key = segment.endpoints;
        key.sort_unstable();
        match self.index.entry(key) {
            std::collections::hash_map::Entry::Occupied(entry) => {
                let edge_index = *entry.get();
                let edge = &mut self.edges[edge_index];
                if edge.faces[1].is_some() {
                    return Err(Error::TnurccEdgeTripleFace);
                }
                if edge.segment.endpoints == segment.endpoints
                    || edge.faces[0] == Some(face)
                    || !Weight::from_interval(edge.segment.interval)
                        .same_interval(Weight::from_interval(segment.interval))
                {
                    return Err(Error::TnurccMalformedFace);
                }
                edge.faces[1] = Some(face);
                Ok(EdgeUse {
                    index: edge_index,
                    reversed: true,
                })
            }
            std::collections::hash_map::Entry::Vacant(entry) => {
                let edge_index = self.edges.len();
                entry.insert(edge_index);
                for endpoint in segment.endpoints {
                    self.vertices[endpoint].incoming = Some(edge_index);
                    self.vertices[endpoint].valence += 1;
                }
                self.edges.push(PendingEdge {
                    segment,
                    faces: [Some(face), None],
                    neighbors: [usize::MAX; 4],
                });
                Ok(EdgeUse {
                    index: edge_index,
                    reversed: false,
                })
            }
        }
    }

    pub(super) fn finish(self) -> Result<Topology> {
        let vertices = self
            .vertices
            .into_iter()
            .map(|vertex| {
                Ok(Vertex {
                    incoming: vertex.incoming.ok_or(Error::TnurccMalformedFace)?,
                    valence: vertex.valence,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let edges = self
            .edges
            .into_iter()
            .map(|edge| {
                let [Some(left), Some(right)] = edge.faces else {
                    return Err(Error::TnurccMissingFace);
                };
                if edge.neighbors.contains(&usize::MAX) {
                    return Err(Error::TnurccMalformedFace);
                }
                Ok(Edge {
                    segment: edge.segment,
                    faces: [left, right],
                    neighbors: edge.neighbors,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let topology = Topology {
            vertices,
            edges,
            faces: self.faces,
            boundary: self.boundary,
        };
        topology.validate_vertex_fans()?;
        Ok(topology)
    }
}
