//! Nonuniform cubic refinement, Sederberg et al. (1998), equations 11–19
//! and figure 10. Every stencil reads the same immutable input mesh.

use super::{
    ControlPoint, Error, Result,
    topology::{Builder, EdgeUse, Segment, Topology},
    weight::Weight,
};
use smallvec::SmallVec;

#[derive(Clone, Copy)]
struct KnotStencil {
    axial: Weight,
    clockwise: Weight,
    anticlockwise: Weight,
    midpoint: Weight,
}

impl KnotStencil {
    fn new(topology: &Topology, intervals: &[Weight], edge: usize, vertex: usize) -> Self {
        let clockwise = topology.radial_neighbor(edge, vertex, true);
        let anticlockwise = topology.radial_neighbor(edge, vertex, false);
        let second = intervals[topology.radial_neighbor(clockwise, vertex, true)]
            + intervals[topology.radial_neighbor(anticlockwise, vertex, false)];
        let clockwise = intervals[clockwise];
        let anticlockwise = intervals[anticlockwise];
        Self {
            axial: intervals[edge] + second,
            clockwise,
            anticlockwise,
            midpoint: (clockwise + anticlockwise).half() * second,
        }
    }
}

#[derive(Clone, Copy)]
struct EdgePoints<P> {
    midpoint: P,
    split: P,
}

struct VertexWeight {
    edge: usize,
    face: usize,
    midpoint: Weight,
    face_point: Weight,
}

struct Refinement<'a, P> {
    points: &'a [P],
    topology: &'a Topology,
    stencils: Vec<[KnotStencil; 2]>,
}

impl<'a, P: ControlPoint<f64>> Refinement<'a, P> {
    fn new(points: &'a [P], topology: &'a Topology) -> Self {
        let intervals = topology
            .edges
            .iter()
            .map(|edge| Weight::from_interval(edge.segment.interval))
            .collect::<Vec<_>>();
        let stencils = topology
            .edges
            .iter()
            .enumerate()
            .map(|(index, edge)| {
                edge.segment
                    .endpoints
                    .map(|vertex| KnotStencil::new(topology, &intervals, index, vertex))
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

    fn face_weight(&self, ring: &[EdgeUse], offset: usize) -> Weight {
        let [first, second, third, fourth] =
            std::array::from_fn(|step| ring[(offset + step) % ring.len()]);
        let first_sum = self.stencils[third.index][third.end_slot()].axial
            + self.stencils[first.index][first.start_slot()].axial;
        let second_sum = self.stencils[second.index][second.start_slot()].axial
            + self.stencils[fourth.index][fourth.end_slot()].axial;
        first_sum * second_sum
    }

    /// Compute the quadratic face weights without collapsing an entire
    /// parameter axis when knot intervals are highly anisotropic.
    fn face_point(&self, face: usize) -> P {
        let ring = self.topology.face(face);
        let weights = (0..ring.len())
            .map(|offset| self.face_weight(ring, offset))
            .collect::<SmallVec<[Weight; 8]>>();
        let total = weights
            .iter()
            .copied()
            .fold(Weight::ZERO, std::ops::Add::add);
        let uniform_weight = 1.0 / crate::usize_to_f64(ring.len());
        // All-zero stencils have no preferred corner. Their finite centroid
        // is the affine-invariant continuation of the equal-weight case.
        weights
            .into_iter()
            .enumerate()
            .fold(P::origin(), |sum, (offset, weight)| {
                let usage = ring[(offset + 2) % ring.len()];
                let vertex = self.topology.endpoints(usage)[0];
                let fraction = if total.is_zero() {
                    uniform_weight
                } else {
                    weight.fraction_of(total)
                };
                sum + (self.points[vertex] * fraction).to_vec()
            })
    }

    fn edge_points(&self, index: usize, face_points: &[P]) -> EdgePoints<P> {
        let edge = self.topology.edges[index];
        let [origin, dest] = edge.segment.endpoints.map(|vertex| self.points[vertex]);
        let [left, right] = edge.faces.map(|face| face_points[face]);
        let [at_origin, at_dest] = self.stencils[index];
        let left_sum = at_origin.anticlockwise + at_dest.clockwise;
        let right_sum = at_origin.clockwise + at_dest.anticlockwise;
        let alpha_denom = left_sum + right_sum;
        let (alpha_left, alpha_right) = if alpha_denom.is_zero() {
            (0.0, 0.0)
        } else {
            (
                // Each face coefficient uses the transverse intervals on
                // the other side of the edge, as in tensor-product doubling.
                right_sum.fraction_of(alpha_denom) * 0.5,
                left_sum.fraction_of(alpha_denom) * 0.5,
            )
        };
        let denominator = at_origin.axial + at_dest.axial;
        let (origin_weight, dest_weight) = if denominator.is_zero() {
            (0.5, 0.5)
        } else {
            (
                // Equation 15: each endpoint is weighted by the opposite
                // endpoint's axial stencil (the cubic knot-doubling rule).
                at_dest.axial.fraction_of(denominator),
                at_origin.axial.fraction_of(denominator),
            )
        };
        let midpoint = origin * origin_weight + (dest * dest_weight).to_vec();
        let split = midpoint * (1.0 - alpha_right - alpha_left)
            + (left * alpha_left).to_vec()
            + (right * alpha_right).to_vec();
        EdgePoints { midpoint, split }
    }

    fn vertex_weight(&self, vertex: usize, edge: usize) -> VertexWeight {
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
            midpoint: stencil.midpoint,
            // The intervals outside this face's sector determine its
            // contribution. Using the interior pair reverses the weights
            // on a nonuniform rectangular control grid.
            face_point: stencil.clockwise * next_stencil.anticlockwise,
        }
    }

    fn vertex_point(&self, vertex: usize, faces: &[P], edges: &[EdgePoints<P>]) -> P {
        let weights = self
            .topology
            .vertex_edges(vertex)
            .map(|edge| self.vertex_weight(vertex, edge))
            .collect::<SmallVec<[VertexWeight; 8]>>();
        let total = weights.iter().fold(Weight::ZERO, |sum, weight| {
            sum + weight.midpoint + weight.face_point
        });
        let original = self.points[vertex];
        if total.is_zero() {
            return original;
        }
        let valence = crate::usize_to_f64(self.topology.vertices[vertex].valence);
        let average = weights.into_iter().fold(P::origin(), |sum, weight| {
            sum + (edges[weight.edge].midpoint * (weight.midpoint.fraction_of(total))).to_vec()
                + (faces[weight.face] * (weight.face_point.fraction_of(total))).to_vec()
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
    fn radial_interval(&self, position: usize) -> Result<f64> {
        let count = self.ring.len();
        (Weight::from_interval(self.interval((position + count - 1) % count))
            + Weight::from_interval(self.interval((position + 1) % count)))
        .half()
        .half()
        .to_interval()
        .ok_or(Error::TnurccUnrepresentableKnotInterval)
    }

    fn quad(&self, position: usize) -> Result<[Segment; 4]> {
        let previous = (position + self.ring.len() - 1) % self.ring.len();
        let usage = self.ring[position];
        let vertex = self.topology.endpoints(usage)[0];
        let corners = [
            vertex,
            self.edge_offset + usage.index,
            self.center,
            self.edge_offset + self.ring[previous].index,
        ];
        let half = |position| {
            Weight::from_interval(self.interval(position))
                .half()
                .to_interval()
                .ok_or(Error::TnurccUnrepresentableKnotInterval)
        };
        let intervals = [
            half(position)?,
            self.radial_interval(position)?,
            self.radial_interval(previous)?,
            half(previous)?,
        ];
        Ok(std::array::from_fn(|side| Segment {
            endpoints: [corners[side], corners[(side + 1) % 4]],
            interval: intervals[side],
        }))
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
            builder.add_face(refined.quad(position)?)?;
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
