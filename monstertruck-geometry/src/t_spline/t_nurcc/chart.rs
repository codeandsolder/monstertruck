//! Extract a rectangular parametric patch from a closed control mesh.
//! Complete face strips extend the patch until topology, intervals, or
//! previously included faces prevent further growth. A closed surface
//! needs seams: the same source vertex may occur at distinct chart vertices.

use super::{
    ControlPoint, Error, Result, Tmesh,
    topology::{EdgeUse, Topology},
};
use monstertruck_core::tolerance::Origin;
use std::collections::{HashSet, VecDeque};

const BOTTOM: usize = 0;
const RIGHT: usize = 1;
const TOP: usize = 2;
const LEFT: usize = 3;

const fn opposite(side: usize) -> usize { (side + 2) % 4 }

fn same_interval(first: f64, second: f64) -> bool {
    let scale = first.max(second);
    scale == 0.0 || ((first - second) / scale).so_small()
}

#[derive(Clone, Copy)]
struct Quad {
    face: usize,
    edges: [EdgeUse; 4],
    vertices: [usize; 4],
    intervals: [f64; 4],
}

impl Quad {
    fn new(topology: &Topology, face: usize, rotation: usize) -> Option<Self> {
        let mut edges: [EdgeUse; 4] = topology.face(face).try_into().ok()?;
        edges.rotate_left(rotation);
        let intervals = edges.map(|usage| topology.edges[usage.index].segment.interval);
        if !same_interval(intervals[BOTTOM], intervals[TOP])
            || !same_interval(intervals[RIGHT], intervals[LEFT])
        {
            return None;
        }
        Some(Self {
            face,
            vertices: edges.map(|usage| topology.endpoints(usage)[0]),
            intervals,
            edges,
        })
    }

    fn neighbor(self, topology: &Topology, side: usize) -> Option<Self> {
        let edge = self.edges[side];
        let face = topology.adjacent_face(edge);
        let index = topology
            .face(face)
            .iter()
            .position(|usage| usage.index == edge.index)?;
        let rotation = (index + 4 - opposite(side)) % 4;
        Self::new(topology, face, rotation)
    }

    fn joins(self, other: Self, side: usize) -> bool {
        self.edges[side].index == other.edges[opposite(side)].index
            && self.edges[side].reversed != other.edges[opposite(side)].reversed
    }
}

struct Patch<'a> {
    topology: &'a Topology,
    rows: VecDeque<VecDeque<Quad>>,
    included: Vec<bool>,
}

impl<'a> Patch<'a> {
    fn new(topology: &'a Topology) -> Result<Self> {
        let seed = Quad::new(topology, 0, 0).ok_or(Error::TmeshMalformedMesh)?;
        let mut included = vec![false; topology.face_count()];
        included[seed.face] = true;
        Ok(Self {
            topology,
            rows: VecDeque::from([VecDeque::from([seed])]),
            included,
        })
    }

    fn strip(&self, side: usize) -> Option<Vec<Quad>> {
        let horizontal = side == BOTTOM || side == TOP;
        let border: Vec<_> = if horizontal {
            let row = if side == BOTTOM {
                self.rows.front()?
            } else {
                self.rows.back()?
            };
            row.iter().copied().collect()
        } else {
            self.rows
                .iter()
                .map(|row| {
                    if side == LEFT {
                        row.front().copied()
                    } else {
                        row.back().copied()
                    }
                })
                .collect::<Option<_>>()?
        };
        let strip = border
            .iter()
            .map(|quad| quad.neighbor(self.topology, side))
            .collect::<Option<Vec<_>>>()?;
        let mut distinct = HashSet::with_capacity(strip.len());
        let along = if horizontal { RIGHT } else { TOP };
        let thickness = strip.first()?.intervals[along];
        for quad in &strip {
            if self.included[quad.face]
                || !distinct.insert(quad.face)
                || !same_interval(thickness, quad.intervals[along])
            {
                return None;
            }
        }
        if strip.windows(2).any(|pair| !pair[0].joins(pair[1], along)) {
            return None;
        }
        Some(strip)
    }

    fn extend(&mut self, side: usize) -> bool {
        let Some(strip) = self.strip(side) else {
            return false;
        };
        for quad in &strip {
            self.included[quad.face] = true;
        }
        match side {
            BOTTOM => self.rows.push_front(strip.into()),
            TOP => self.rows.push_back(strip.into()),
            LEFT => {
                for (row, quad) in self.rows.iter_mut().zip(strip) {
                    row.push_front(quad);
                }
            }
            _ => {
                for (row, quad) in self.rows.iter_mut().zip(strip) {
                    row.push_back(quad);
                }
            }
        }
        true
    }

    fn grow(mut self) -> Self {
        // Each successful strip adds at least one new face. An unsuccessful
        // strip cannot become admissible by extending the other sides:
        // its frontier is unchanged or a superset of the failed frontier.
        let mut open = [true; 4];
        while open.iter().any(|&value| value) {
            for (side, available) in open.iter_mut().enumerate() {
                if *available {
                    *available = self.extend(side);
                }
            }
        }
        self
    }

    fn vertex(&self, column: usize, row: usize) -> usize {
        let last_row = self.rows.len() - 1;
        let last_column = self.rows[0].len() - 1;
        let corner = match (column > last_column, row > last_row) {
            (false, false) => 0,
            (true, false) => 1,
            (true, true) => 2,
            (false, true) => 3,
        };
        self.rows[row.min(last_row)][column.min(last_column)].vertices[corner]
    }

    fn mesh<P: ControlPoint<f64>>(&self, points: &[P]) -> Result<Tmesh<P>> {
        let horizontal = normalize_axis(self.rows[0].iter().map(|quad| quad.intervals[BOTTOM]))?;
        let vertical = normalize_axis(self.rows.iter().map(|row| row[0].intervals[LEFT]))?;
        let controls = (0..horizontal.len()).flat_map(|column| {
            (0..vertical.len()).map(move |row| points[self.vertex(column, row)])
        });
        Tmesh::from_rectangular_grid(controls, &horizontal, &vertical)
    }
}

/// Normalize cumulative knot positions without overflowing their sum.
/// Reject positive intervals that cannot be represented in the unit chart.
fn normalize_axis(intervals: impl Iterator<Item = f64> + Clone) -> Result<Vec<f64>> {
    let scale = intervals.clone().fold(0.0, f64::max);
    if scale == 0.0 {
        return Err(Error::TmeshMalformedMesh);
    }
    let mut positions = vec![0.0];
    let mut position = 0.0;
    for interval in intervals.clone() {
        let next = position + interval / scale;
        if interval > 0.0 && next <= position {
            return Err(Error::TmeshMalformedMesh);
        }
        positions.push(next);
        position = next;
    }
    for value in &mut positions {
        *value /= position;
    }
    if intervals
        .zip(positions.windows(2))
        .any(|(interval, pair)| interval > 0.0 && pair[1] <= pair[0])
    {
        return Err(Error::TmeshMalformedMesh);
    }
    Ok(positions)
}

pub(super) fn extract<P: ControlPoint<f64>>(points: &[P], topology: &Topology) -> Result<Tmesh<P>> {
    if topology.face_count() == 0 {
        return Err(Error::TmeshMalformedMesh);
    }
    Patch::new(topology)?.grow().mesh(points)
}
