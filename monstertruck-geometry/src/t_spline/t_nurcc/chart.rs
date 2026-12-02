//! Extract a first-component parametric chart. Each face is scheduled once;
//! the first embedding of a shared vertex wins at unavoidable closed-mesh seams.

use super::super::{Arc, RwLock, TmeshControlPoint, TmeshDirection};
use super::{
    ControlPoint, Error, Result, Tmesh,
    topology::{EdgeUse, Topology},
};
use monstertruck_core::tolerance::{Origin, Tolerance};
use std::collections::VecDeque;

struct Quad {
    edges: [EdgeUse; 4],
    vertices: [usize; 4],
    intervals: [f64; 4],
}

impl Quad {
    fn new(topology: &Topology, face: usize) -> Result<Self> {
        let edges: [EdgeUse; 4] = topology
            .face(face)
            .try_into()
            .map_err(|_| Error::TmeshMalformedMesh)?;
        Ok(Self {
            vertices: edges.map(|usage| topology.endpoints(usage)[0]),
            intervals: edges.map(|usage| topology.edges[usage.index].segment.interval),
            edges,
        })
    }

    fn known_edge(&self, coordinates: &[Option<[f64; 2]>]) -> Option<(usize, [f64; 2], [f64; 2])> {
        let mut known = (0..4).filter_map(|side| {
            let from = coordinates[self.vertices[side]]?;
            let to = coordinates[self.vertices[(side + 1) % 4]]?;
            Some((side, from, to))
        });
        let first = known.next()?;
        // A collapsed edge does not determine a direction. Prefer a known
        // nonzero edge, otherwise retain the orientation of the parent face.
        if first.1 != first.2 {
            Some(first)
        } else {
            known.find(|(_, from, to)| from != to).or(Some(first))
        }
    }

    fn assign(&self, coordinates: &mut [Option<[f64; 2]>], hint: usize) -> Result<usize> {
        let (side, from, to) = self
            .known_edge(coordinates)
            .ok_or(Error::TmeshMalformedMesh)?;
        let delta = std::array::from_fn::<_, 2, _>(|axis| to[axis] - from[axis]);
        let direction = if delta == [0.0; 2] {
            (hint + side) % 4
        } else if delta[0].abs() > delta[1].abs() {
            if delta[0] > 0.0 { 0 } else { 2 }
        } else if delta[1] > 0.0 {
            1
        } else {
            3
        };
        let perpendicular =
            [[1.0_f64, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]][(direction + 1) % 4];
        let far = [
            std::array::from_fn(|axis| {
                perpendicular[axis].mul_add(self.intervals[(side + 1) % 4], to[axis])
            }),
            std::array::from_fn(|axis| {
                perpendicular[axis].mul_add(self.intervals[(side + 3) % 4], from[axis])
            }),
        ];
        for (offset, point) in far.into_iter().enumerate() {
            if point.iter().any(|coordinate| !coordinate.is_finite()) {
                return Err(Error::TmeshMalformedMesh);
            }
            coordinates[self.vertices[(side + offset + 2) % 4]].get_or_insert(point);
        }
        Ok((direction + 4 - side) % 4)
    }
}

struct Unfold<'a> {
    topology: &'a Topology,
    coordinates: Vec<Option<[f64; 2]>>,
    discovered: Vec<bool>,
    queue: VecDeque<(usize, usize)>,
}

impl<'a> Unfold<'a> {
    fn new(topology: &'a Topology) -> Self {
        Self {
            topology,
            coordinates: vec![None; topology.vertices.len()],
            discovered: vec![false; topology.face_count()],
            queue: VecDeque::new(),
        }
    }

    fn enqueue_neighbors(&mut self, quad: &Quad, rotation: usize) -> Result<()> {
        for (side, usage) in quad.edges.iter().copied().enumerate() {
            let neighbor = self.topology.adjacent_face(usage);
            if self.discovered[neighbor] {
                continue;
            }
            let neighbor_side = self
                .topology
                .face(neighbor)
                .iter()
                .position(|edge| edge.index == usage.index)
                .ok_or(Error::TmeshMalformedMesh)?;
            if self.topology.face(neighbor).len() != 4 {
                return Err(Error::TmeshMalformedMesh);
            }
            let hint = (rotation + side + 6 - neighbor_side) % 4;
            self.discovered[neighbor] = true;
            self.queue.push_back((neighbor, hint));
        }
        Ok(())
    }

    fn unfold(mut self) -> Result<Chart> {
        if self.topology.face_count() == 0 {
            return Err(Error::TmeshMalformedMesh);
        }
        let seed = Quad::new(self.topology, 0)?;
        let [width, height, _, _] = seed.intervals;
        for (vertex, position) in seed.vertices.into_iter().zip([
            [0.0, 0.0],
            [width, 0.0],
            [width, height],
            [0.0, height],
        ]) {
            self.coordinates[vertex] = Some(position);
        }
        self.discovered[0] = true;
        self.enqueue_neighbors(&seed, 0)?;
        while let Some((face, hint)) = self.queue.pop_front() {
            let quad = Quad::new(self.topology, face)?;
            let rotation = quad.assign(&mut self.coordinates, hint)?;
            self.enqueue_neighbors(&quad, rotation)?;
        }
        Chart::normalize(self.coordinates, [width, height])
    }
}

struct Chart {
    coordinates: Vec<Option<[f64; 2]>>,
    ranges: [f64; 2],
    seed_weights: [f64; 2],
}

impl Chart {
    fn normalize(mut coordinates: Vec<Option<[f64; 2]>>, seed: [f64; 2]) -> Result<Self> {
        let (minimum, maximum) = coordinates.iter().flatten().fold(
            ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
            |(minimum, maximum), position| {
                (
                    std::array::from_fn(|axis| minimum[axis].min(position[axis])),
                    std::array::from_fn(|axis| maximum[axis].max(position[axis])),
                )
            },
        );
        let ranges = std::array::from_fn(|axis| maximum[axis] - minimum[axis]);
        if ranges
            .iter()
            .any(|range| !range.is_finite() || *range < 0.0)
        {
            return Err(Error::TmeshMalformedMesh);
        }
        for position in coordinates.iter_mut().flatten() {
            *position = std::array::from_fn(|axis| {
                if ranges[axis] == 0.0 {
                    0.5
                } else {
                    (position[axis] - minimum[axis]) / ranges[axis]
                }
            });
        }
        let seed_weights = std::array::from_fn(|axis| {
            if ranges[axis] == 0.0 {
                0.1
            } else {
                seed[axis] / ranges[axis]
            }
        });
        Ok(Self {
            coordinates,
            ranges,
            seed_weights,
        })
    }

    fn connection(&self, endpoints: [usize; 2], interval: f64) -> Option<(TmeshDirection, f64)> {
        let [from, to] = endpoints.map(|vertex| self.coordinates[vertex]);
        let (from, to) = (from?, to?);
        let delta = std::array::from_fn::<_, 2, _>(|axis| to[axis] - from[axis]);
        let axis = usize::from(delta[1].abs() > delta[0].abs());
        if delta[axis].so_small() || !delta[1 - axis].so_small() || self.ranges[axis] == 0.0 {
            return None;
        }
        let weight = delta[axis].abs();
        // A closed surface cannot always be unfolded without cutting edges.
        // Do not turn a conflicting chart placement into a different knot length.
        if !weight.near(&(interval / self.ranges[axis])) {
            return None;
        }
        let direction = match (axis, delta[axis] > 0.0) {
            (0, true) => TmeshDirection::Right,
            (0, false) => TmeshDirection::Left,
            (_, true) => TmeshDirection::Up,
            (_, false) => TmeshDirection::Down,
        };
        Some((direction, weight))
    }
}

type ChartPoint<P> = Arc<RwLock<TmeshControlPoint<P>>>;

fn link<P>(from: &ChartPoint<P>, to: &ChartPoint<P>, direction: TmeshDirection, weight: f64) {
    let mut origin = from.write();
    let mut destination = to.write();
    let origin_slot = &mut origin.connections[direction as usize];
    let destination_slot = &mut destination.connections[direction.flip() as usize];
    // Chart seams can compete for a directional slot. Commit both ends or
    // neither; a one-sided link is never a valid T-mesh connection.
    if origin_slot
        .as_ref()
        .is_some_and(|connection| connection.0.is_none())
        && destination_slot
            .as_ref()
            .is_some_and(|connection| connection.0.is_none())
    {
        *origin_slot = Some((Some(Arc::clone(to)), weight));
        *destination_slot = Some((Some(Arc::clone(from)), weight));
    }
}

fn boundary_weights<P>(points: &[ChartPoint<P>], seed: [f64; 2]) {
    for point in points {
        let mut point = point.write();
        for direction in TmeshDirection::iter() {
            let index = direction as usize;
            if !point.connections[index]
                .as_ref()
                .is_some_and(|connection| connection.0.is_none() && connection.1 == 0.0)
            {
                continue;
            }
            let weight = [
                direction.flip(),
                direction.clockwise(),
                direction.anti_clockwise(),
            ]
            .into_iter()
            .find_map(|other| {
                point.connections[other as usize]
                    .as_ref()
                    .and_then(|connection| connection.0.is_some().then_some(connection.1))
            })
            .unwrap_or(seed[usize::from(!direction.horizontal())]);
            point.connections[index] = Some((None, weight));
        }
    }
}

pub(super) fn extract<P: ControlPoint<f64>>(points: &[P], topology: &Topology) -> Result<Tmesh<P>> {
    let chart = Unfold::new(topology).unfold()?;
    let indexed = points
        .iter()
        .zip(&chart.coordinates)
        .map(|(&position, coordinates)| {
            coordinates.map(|[s, t]| {
                let mut point = TmeshControlPoint::new(position, 0.0);
                point.knot_coordinates = (s, t);
                Arc::new(RwLock::new(point))
            })
        })
        .collect::<Vec<_>>();
    for edge in &topology.edges {
        let endpoints = edge.segment.endpoints;
        let [from, to] = endpoints.map(|vertex| indexed[vertex].as_ref());
        if let (Some(from), Some(to), Some((direction, weight))) =
            (from, to, chart.connection(endpoints, edge.segment.interval))
        {
            link(from, to, direction, weight);
        }
    }
    let control_points = indexed.into_iter().flatten().collect::<Vec<_>>();
    boundary_weights(&control_points, chart.seed_weights);
    Ok(Tmesh {
        control_points,
        knot_vectors: RwLock::new(None),
    })
}
