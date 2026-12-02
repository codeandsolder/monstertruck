//! Validate indexed topology before constructing the reference-counted graph.
//! Every face contributes a directed loop; each undirected edge has exactly
//! two opposite uses. Connections are derived from those uses, not inferred
//! by searching partially constructed edge objects.

use super::{
    Arc, Error, Result, RwLock, Tnurcc, TnurccConnection, TnurccControlPoint, TnurccEdge,
    TnurccFace, TnurccFaceSpec,
};
use monstertruck_core::tolerance::Tolerance;
use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy)]
struct Segment {
    endpoints: [usize; 2],
    interval: f64,
}

struct FaceBoundary {
    corners: [usize; 4],
    segments: Vec<Segment>,
}

impl FaceBoundary {
    fn new(spec: TnurccFaceSpec, point_count: usize) -> Result<Self> {
        let corners = spec.each_ref().map(|(origin, _)| *origin);
        let mut segments = Vec::new();
        let mut visited = HashSet::new();
        let mut dimensions = [0.0; 4];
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
                if to >= point_count
                    || from == to
                    || !visited.insert(from)
                    || !interval.is_finite()
                    || interval < 0.0
                {
                    return Err(Error::TnurccMalformedFace);
                }
                segments.push(Segment {
                    endpoints: [from, to],
                    interval,
                });
                dimensions[side] += interval;
                from = to;
            }
        }
        if dimensions.iter().any(|length| !length.is_finite())
            || !(dimensions[0] - dimensions[2]).so_small()
            || !(dimensions[1] - dimensions[3]).so_small()
        {
            return Err(Error::TnurccNonRectangularFace);
        }
        // Keep the historical reference-edge position, but rotate entire
        // segments so the interval remains attached to its authored endpoints.
        segments.rotate_left(1);
        Ok(Self { corners, segments })
    }
}

#[derive(Clone, Copy)]
struct EdgeUse {
    index: usize,
    reversed: bool,
}

impl EdgeUse {
    const fn face_slot(self) -> usize { self.reversed as usize }

    const fn previous_slot(self) -> usize {
        if self.reversed {
            TnurccConnection::RightCw as usize
        } else {
            TnurccConnection::LeftCw as usize
        }
    }

    const fn next_slot(self) -> usize {
        if self.reversed {
            TnurccConnection::RightAcw as usize
        } else {
            TnurccConnection::LeftAcw as usize
        }
    }
}

struct EdgePlan {
    segment: Segment,
    faces: [Option<usize>; 2],
    connections: [usize; 4],
}

struct FacePlan {
    corners: [usize; 4],
    first_edge: usize,
}

#[derive(Clone, Copy, Default)]
struct VertexPlan {
    incoming: Option<usize>,
    valence: usize,
}

pub(super) struct TopologyPlan {
    vertices: Vec<VertexPlan>,
    edges: Vec<EdgePlan>,
    faces: Vec<FacePlan>,
}

impl TopologyPlan {
    pub(super) fn new(point_count: usize, faces: Vec<TnurccFaceSpec>) -> Result<Self> {
        let mut plan = Self {
            vertices: vec![VertexPlan::default(); point_count],
            edges: Vec::new(),
            faces: Vec::with_capacity(faces.len()),
        };
        let mut index = HashMap::new();
        for spec in faces {
            let boundary = FaceBoundary::new(spec, point_count)?;
            plan.add_face(boundary, &mut index)?;
        }
        if plan.edges.iter().any(|edge| edge.faces.contains(&None)) {
            return Err(Error::TnurccMissingFace);
        }
        plan.validate_vertex_fans()?;
        Ok(plan)
    }

    fn add_face(
        &mut self,
        boundary: FaceBoundary,
        index: &mut HashMap<[usize; 2], usize>,
    ) -> Result<()> {
        let face_index = self.faces.len();
        let uses = boundary
            .segments
            .into_iter()
            .map(|segment| self.add_edge_use(segment, face_index, index))
            .collect::<Result<Vec<_>>>()?;
        let first = uses.first().ok_or(Error::TnurccMalformedFace)?;
        self.faces.push(FacePlan {
            corners: boundary.corners,
            first_edge: first.index,
        });
        for (position, current) in uses.iter().copied().enumerate() {
            let previous = uses[(position + uses.len() - 1) % uses.len()];
            let next = uses[(position + 1) % uses.len()];
            let edge = &mut self.edges[current.index];
            edge.connections[current.previous_slot()] = previous.index;
            edge.connections[current.next_slot()] = next.index;
        }
        Ok(())
    }

    fn add_edge_use(
        &mut self,
        segment: Segment,
        face: usize,
        index: &mut HashMap<[usize; 2], usize>,
    ) -> Result<EdgeUse> {
        let mut key = segment.endpoints;
        key.sort_unstable();
        match index.entry(key) {
            std::collections::hash_map::Entry::Occupied(entry) => {
                let edge_index = *entry.get();
                let edge = &mut self.edges[edge_index];
                if edge.faces[1].is_some() {
                    return Err(Error::TnurccEdgeTripleFace);
                }
                if edge.segment.endpoints == segment.endpoints
                    || !(edge.segment.interval - segment.interval).so_small()
                {
                    return Err(Error::TnurccMalformedFace);
                }
                let usage = EdgeUse {
                    index: edge_index,
                    reversed: true,
                };
                edge.faces[usage.face_slot()] = Some(face);
                Ok(usage)
            }
            std::collections::hash_map::Entry::Vacant(entry) => {
                let edge_index = self.edges.len();
                entry.insert(edge_index);
                for endpoint in segment.endpoints {
                    self.vertices[endpoint].incoming = Some(edge_index);
                    self.vertices[endpoint].valence += 1;
                }
                self.edges.push(EdgePlan {
                    segment,
                    faces: [Some(face), None],
                    connections: [edge_index; 4],
                });
                Ok(EdgeUse {
                    index: edge_index,
                    reversed: false,
                })
            }
        }
    }

    /// The link of each used vertex must be a single cycle. Two closed shells
    /// touching only at a vertex otherwise satisfy all edge-incidence counts
    /// but leave subdivision traversing only one of the two disconnected fans.
    fn validate_vertex_fans(&self) -> Result<()> {
        for (vertex_index, vertex) in self.vertices.iter().enumerate() {
            let Some(start) = vertex.incoming else {
                // Unused control points have no valid subdivision stencil.
                return Err(Error::TnurccMalformedFace);
            };
            let mut current = start;
            for step in 0..vertex.valence {
                let edge = &self.edges[current];
                let slot = if edge.segment.endpoints[0] == vertex_index {
                    TnurccConnection::LeftCw
                } else if edge.segment.endpoints[1] == vertex_index {
                    TnurccConnection::RightCw
                } else {
                    return Err(Error::TnurccMalformedFace);
                };
                current = edge.connections[slot as usize];
                if (current == start) != (step + 1 == vertex.valence) {
                    return Err(Error::TnurccMalformedFace);
                }
            }
        }
        Ok(())
    }

    /// No fallible topology operations remain after the plan has been proven.
    /// In particular, invalid input never creates Arc reference cycles.
    pub(super) fn materialize<P>(self, points: Vec<P>) -> Tnurcc<P> {
        let control_points = points
            .into_iter()
            .zip(&self.vertices)
            .enumerate()
            .map(|(index, (point, vertex))| {
                Arc::new(RwLock::new(TnurccControlPoint {
                    index,
                    valence: vertex.valence,
                    point,
                    incoming_edge: None,
                }))
            })
            .collect::<Vec<_>>();
        let faces = self
            .faces
            .iter()
            .enumerate()
            .map(|(index, face)| {
                Arc::new(RwLock::new(TnurccFace {
                    index,
                    edge: None,
                    corners: face
                        .corners
                        .map(|index| Some(Arc::clone(&control_points[index]))),
                }))
            })
            .collect::<Vec<_>>();
        let edges = self
            .edges
            .iter()
            .enumerate()
            .map(|(index, edge)| {
                let [origin, dest] = edge
                    .segment
                    .endpoints
                    .map(|index| Arc::clone(&control_points[index]));
                let [face_left, face_right] = edge
                    .faces
                    .map(|face| face.map(|index| Arc::clone(&faces[index])));
                Arc::new(RwLock::new(TnurccEdge {
                    index,
                    origin,
                    dest,
                    face_left,
                    face_right,
                    knot_interval: edge.segment.interval,
                    connections: [const { None }; 4],
                }))
            })
            .collect::<Vec<_>>();
        for (edge, plan) in edges.iter().zip(self.edges) {
            edge.write().connections = plan
                .connections
                .map(|index| Some(Arc::clone(&edges[index])));
        }
        for (face, plan) in faces.iter().zip(self.faces) {
            face.write().edge = Some(Arc::clone(&edges[plan.first_edge]));
        }
        for (point, plan) in control_points.iter().zip(self.vertices) {
            point.write().incoming_edge = plan.incoming.map(|index| Arc::clone(&edges[index]));
        }
        let extraordinary_control_points = control_points
            .iter()
            .filter(|point| point.read().valence != 4)
            .map(Arc::clone)
            .collect();
        Tnurcc {
            extraordinary_control_points,
            control_points,
            faces,
            edges,
        }
    }
}
