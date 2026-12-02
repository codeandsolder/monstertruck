//! Nonuniform cubic refinement, Sederberg et al. (1998), equations 11–19
//! and figure 10. Every stencil reads the same immutable input mesh.

use super::{
    ControlPoint, Error, Result,
    topology::{Builder, EdgeUse, Segment, Topology},
};
use smallvec::SmallVec;

#[derive(Clone, Copy)]
struct KnotStencil {
    interval: f64,
    clockwise: [f64; 2],
    anticlockwise: [f64; 2],
}

impl KnotStencil {
    fn new(topology: &Topology, edge: usize, vertex: usize) -> Self {
        let clockwise = topology.radial_neighbor(edge, vertex, true);
        let anticlockwise = topology.radial_neighbor(edge, vertex, false);
        let interval = |index: usize| topology.edges[index].segment.interval;
        Self {
            interval: interval(edge),
            clockwise: [
                interval(clockwise),
                interval(topology.radial_neighbor(clockwise, vertex, true)),
            ],
            anticlockwise: [
                interval(anticlockwise),
                interval(topology.radial_neighbor(anticlockwise, vertex, false)),
            ],
        }
    }

    fn max_interval(self) -> f64 {
        self.clockwise
            .into_iter()
            .chain(self.anticlockwise)
            .fold(self.interval, f64::max)
    }

    fn axial(self, scale: f64) -> f64 {
        self.interval / scale + self.clockwise[1] / scale + self.anticlockwise[1] / scale
    }

    fn midpoint_weight(self, scale: f64) -> f64 {
        f64::midpoint(self.clockwise[0] / scale, self.anticlockwise[0] / scale)
            * (self.clockwise[1] / scale + self.anticlockwise[1] / scale)
    }
}

fn positive_scale(scale: f64) -> f64 { if scale > 0.0 { scale } else { 1.0 } }

#[derive(Clone, Copy)]
struct EdgePoints<P> {
    midpoint: P,
    split: P,
}

struct VertexWeight {
    edge: usize,
    face: usize,
    midpoint: f64,
    face_point: f64,
}

struct Refinement<'a, P> {
    points: &'a [P],
    topology: &'a Topology,
    stencils: Vec<[KnotStencil; 2]>,
}

impl<'a, P: ControlPoint<f64>> Refinement<'a, P> {
    fn new(points: &'a [P], topology: &'a Topology) -> Self {
        let stencils = topology
            .edges
            .iter()
            .enumerate()
            .map(|(index, edge)| {
                edge.segment
                    .endpoints
                    .map(|vertex| KnotStencil::new(topology, index, vertex))
            })
            .collect();
        Self {
            points,
            topology,
            stencils,
        }
    }

    fn stencil(&self, edge: usize, vertex: usize) -> KnotStencil {
        self.stencils[edge][self.topology.edges[edge].endpoint_slot(vertex)]
    }

    fn face_weight(&self, ring: &[EdgeUse], offset: usize, scale: f64) -> f64 {
        let [first, second, third, fourth] =
            std::array::from_fn(|step| ring[(offset + step) % ring.len()]);
        let first_sum = self.stencils[third.index][third.end_slot()].axial(scale)
            + self.stencils[first.index][first.start_slot()].axial(scale);
        let second_sum = self.stencils[second.index][second.start_slot()].axial(scale)
            + self.stencils[fourth.index][fourth.end_slot()].axial(scale);
        first_sum * second_sum
    }

    /// Normalize interval magnitudes before the quadratic products. Uniform
    /// rescaling of the knot domain must not change the geometric stencil.
    fn face_point(&self, face: usize) -> P {
        let ring = self.topology.face(face);
        let scale = positive_scale(
            ring.iter()
                .flat_map(|usage| self.stencils[usage.index])
                .map(KnotStencil::max_interval)
                .fold(0.0, f64::max),
        );
        let weights = (0..ring.len())
            .map(|offset| self.face_weight(ring, offset, scale))
            .collect::<SmallVec<[f64; 8]>>();
        let total = weights.iter().sum::<f64>();
        let uniform_weight = 1.0 / crate::usize_to_f64(ring.len());
        // All-zero stencils have no preferred corner. Their finite centroid
        // is the affine-invariant continuation of the equal-weight case.
        weights
            .into_iter()
            .enumerate()
            .fold(P::origin(), |sum, (offset, weight)| {
                let usage = ring[(offset + 2) % ring.len()];
                let vertex = self.topology.endpoints(usage)[0];
                let fraction = if total > 0.0 {
                    weight / total
                } else {
                    uniform_weight
                };
                sum + (self.points[vertex] * fraction).to_vec()
            })
    }

    fn edge_points(&self, index: usize, face_points: &[P]) -> EdgePoints<P> {
        let edge = self.topology.edges[index];
        let [origin, dest] = edge.segment.endpoints.map(|vertex| self.points[vertex]);
        let [left, right] = edge.faces.map(|face| face_points[face]);
        let [at_origin, at_dest] = self.stencils[index];
        let scale = positive_scale(at_origin.max_interval().max(at_dest.max_interval()));
        let left_sum = at_origin.anticlockwise[0] / scale + at_dest.clockwise[0] / scale;
        let right_sum = at_origin.clockwise[0] / scale + at_dest.anticlockwise[0] / scale;
        let alpha_denom = 2.0 * (left_sum + right_sum);
        let (alpha_left, alpha_right) = if alpha_denom > 0.0 {
            (left_sum / alpha_denom, right_sum / alpha_denom)
        } else {
            (0.0, 0.0)
        };
        let origin_sum = at_origin.axial(scale);
        let dest_sum = at_dest.axial(scale);
        let denominator = origin_sum + dest_sum;
        let (origin_weight, dest_weight) = if denominator > 0.0 {
            (origin_sum / denominator, dest_sum / denominator)
        } else {
            (0.5, 0.5)
        };
        let midpoint = origin * origin_weight + (dest * dest_weight).to_vec();
        let split = midpoint * (1.0 - alpha_right - alpha_left)
            + (left * alpha_left).to_vec()
            + (right * alpha_right).to_vec();
        EdgePoints { midpoint, split }
    }

    fn vertex_weight(&self, vertex: usize, edge: usize, scale: f64) -> VertexWeight {
        let stencil = self.stencil(edge, vertex);
        let next = self.topology.radial_neighbor(edge, vertex, false);
        let next_stencil = self.stencil(next, vertex);
        // The anticlockwise neighbor meets the left face at the edge origin,
        // or the right face at its destination. This disambiguates valence-two
        // vertices whose two incident edges share both faces.
        let incidence = self.topology.edges[edge];
        let face = incidence.faces[incidence.endpoint_slot(vertex)];
        VertexWeight {
            edge,
            face,
            midpoint: stencil.midpoint_weight(scale),
            face_point: (stencil.anticlockwise[0] / scale) * (next_stencil.clockwise[0] / scale),
        }
    }

    fn vertex_point(&self, vertex: usize, faces: &[P], edges: &[EdgePoints<P>]) -> P {
        let scale = positive_scale(
            self.topology
                .vertex_edges(vertex)
                .map(|edge| self.stencil(edge, vertex).max_interval())
                .fold(0.0, f64::max),
        );
        let weights = self
            .topology
            .vertex_edges(vertex)
            .map(|edge| self.vertex_weight(vertex, edge, scale))
            .collect::<SmallVec<[VertexWeight; 8]>>();
        let total = weights
            .iter()
            .map(|weight| weight.midpoint + weight.face_point)
            .sum::<f64>();
        let original = self.points[vertex];
        if total == 0.0 {
            return original;
        }
        let valence = crate::usize_to_f64(self.topology.vertices[vertex].valence);
        let average = weights.into_iter().fold(P::origin(), |sum, weight| {
            sum + (edges[weight.edge].midpoint * (weight.midpoint / total)).to_vec()
                + (faces[weight.face] * (weight.face_point / total)).to_vec()
        });
        original * ((valence - 3.0) / valence) + (average * (3.0 / valence)).to_vec()
    }

    fn refined_points(&self, count: usize) -> Result<Vec<P>> {
        let faces = (0..self.topology.face_count())
            .map(|face| self.face_point(face))
            .collect::<Vec<_>>();
        let edges = (0..self.topology.edges.len())
            .map(|edge| self.edge_points(edge, &faces))
            .collect::<Vec<_>>();
        let mut points = Vec::new();
        points
            .try_reserve_exact(count)
            .map_err(|_| Error::TnurccMalformedFace)?;
        points
            .extend((0..self.points.len()).map(|vertex| self.vertex_point(vertex, &faces, &edges)));
        points.extend(edges.into_iter().map(|edge| edge.split));
        points.extend(faces);
        if points
            .iter()
            .any(|point| (0..P::DIM).any(|coordinate| !point[coordinate].is_finite()))
        {
            return Err(Error::TnurccMalformedFace);
        }
        Ok(points)
    }
}

struct RefinedFace<'a> {
    topology: &'a Topology,
    ring: &'a [EdgeUse],
    edge_offset: usize,
    center: usize,
}

impl RefinedFace<'_> {
    fn interval(&self, position: usize) -> f64 {
        self.topology.edges[self.ring[position].index]
            .segment
            .interval
    }

    /// Figure 10: half the average of the neighboring ORIGINAL intervals.
    fn radial_interval(&self, position: usize) -> f64 {
        let count = self.ring.len();
        f64::midpoint(
            self.interval((position + count - 1) % count),
            self.interval((position + 1) % count),
        ) * 0.5
    }

    fn quad(&self, position: usize) -> [Segment; 4] {
        let previous = (position + self.ring.len() - 1) % self.ring.len();
        let usage = self.ring[position];
        let vertex = self.topology.endpoints(usage)[0];
        let corners = [
            vertex,
            self.edge_offset + usage.index,
            self.center,
            self.edge_offset + self.ring[previous].index,
        ];
        let intervals = [
            self.interval(position) * 0.5,
            self.radial_interval(position),
            self.radial_interval(previous),
            self.interval(previous) * 0.5,
        ];
        std::array::from_fn(|side| Segment {
            endpoints: [corners[side], corners[(side + 1) % 4]],
            interval: intervals[side],
        })
    }
}

fn refined_topology(topology: &Topology, count: usize) -> Result<Topology> {
    let edge_offset = topology.vertices.len();
    let face_offset = edge_offset + topology.edges.len();
    let face_count = topology
        .edges
        .len()
        .checked_mul(2)
        .ok_or(Error::TnurccMalformedFace)?;
    let mut builder = Builder::new(count, face_count);
    for face in 0..topology.face_count() {
        let refined = RefinedFace {
            topology,
            ring: topology.face(face),
            edge_offset,
            center: face_offset + face,
        };
        // Refinement of a segmented (n > 4) face may produce quads with
        // unequal opposite intervals. The paper explicitly permits these;
        // the input T-NURCC rectangular-side proof is not reapplied here.
        for position in 0..refined.ring.len() {
            builder.add_face(refined.quad(position))?;
        }
    }
    builder.finish()
}

pub(super) fn subdivide<P: ControlPoint<f64>>(
    points: &[P],
    topology: &Topology,
) -> Result<(Vec<P>, Topology)> {
    let count = points
        .len()
        .checked_add(topology.edges.len())
        .and_then(|count| count.checked_add(topology.face_count()))
        .ok_or(Error::TnurccMalformedFace)?;
    let refined = Refinement::new(points, topology).refined_points(count)?;
    Ok((refined, refined_topology(topology, count)?))
}
