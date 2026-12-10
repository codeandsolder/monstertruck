//! Exact stitching of bilinear Bezier faces into piecewise bilinear splines.
//!
//! The input coedges and control vertices define a rectangular tensor lattice.
//! A common oriented Cartesian graph and simple exterior perimeter certify
//! the union of the individual charts. Concatenating degree-one knot spans
//! changes neither the surface locus nor the original exterior edges.
use crate::{
    BsplineSurface, Curve, Edge, EdgeId, Face, KnotVector, Point3, Shell, Surface, Vertex,
    VertexId, Wire,
};
use monstertruck_planar::domain as planar;
use monstertruck_topology::shell::ShellCondition;
use rustc_hash::{FxHashMap, FxHashSet};

/// Explicit bounds on lattice discovery and the resulting native control net.
#[derive(Clone, Copy, Debug)]
pub struct BilinearGridOptions {
    /// Maximum number of original cells in a stitched surface.
    pub max_cells: usize,
}

/// Provenance of one exact rectangular lattice replacement.
#[derive(Debug)]
pub struct BilinearGridTransaction {
    /// Original face indices in rows of increasing v, each of increasing u.
    pub cell_faces: Vec<Vec<usize>>,
    /// New native face index.
    pub output_face: usize,
    /// Common certified Cartesian graph axis.
    pub projection_axis: usize,
}

/// Result of exact disjoint-grid stitching.
#[derive(Debug)]
pub struct BilinearGridRecovery {
    /// Native shell with original exterior edge identities.
    pub shell: Shell,
    /// Original face to output face mapping.
    pub original_to_recovered: Vec<usize>,
    /// Complete lattice inventory for each replacement.
    pub transactions: Vec<BilinearGridTransaction>,
}

fn project(p: Point3, axis: usize) -> [f64; 2] { [p[(axis + 1) % 3], p[(axis + 2) % 3]] }

fn convex_sign(points: [Point3; 4], axis: usize) -> Option<bool> {
    let q = points.map(|p| project(p, axis));
    let first = planar::turn(q[0], q[1], q[2]);
    if !first.is_finite() || first == 0.0 {
        return None;
    }
    let sign = first.signum();
    (0..4)
        .all(|i| {
            let t = sign * planar::turn(q[i], q[(i + 1) % 4], q[(i + 2) % 4]);
            t.is_finite() && t > 0.0
        })
        .then_some(sign > 0.0)
}

fn single_span(knots: &KnotVector) -> bool {
    knots.len() == 4
        && knots[0].is_finite()
        && knots[3].is_finite()
        && knots[0].to_bits() == knots[1].to_bits()
        && knots[2].to_bits() == knots[3].to_bits()
        && knots[1] < knots[2]
}

fn exact_line(edge: &Edge) -> bool {
    matches!(edge.oriented_curve(), Curve::Line(line)
        if line.0 == edge.front().point() && line.1 == edge.back().point())
}

struct Cell {
    edges: [Edge; 4],
    signs: [Option<bool>; 3],
}

impl Cell {
    fn new(face: &Face) -> Option<Self> {
        let Surface::BsplineSurface(surface) = face.oriented_surface() else {
            return None;
        };
        if !single_span(surface.knot_vector_u()) || !single_span(surface.knot_vector_v()) {
            return None;
        }
        let [first, second] = surface.control_points().as_slice() else {
            return None;
        };
        let ([a, d], [b, c]) = (first.as_slice(), second.as_slice()) else {
            return None;
        };
        let points = [*a, *b, *c, *d];
        let wires = face.boundaries();
        let [wire] = wires.as_slice() else {
            return None;
        };
        if wire.len() != 4 || !wire.iter().all(exact_line) {
            return None;
        }
        let edges: [Edge; 4] = wire.iter().cloned().collect::<Vec<_>>().try_into().ok()?;
        // A cyclic reparameterization preserves the directed surface chart.
        // Reversed or arbitrary control-net order does not.
        if !(0..4).any(|start| (0..4).all(|i| edges[(start + i) % 4].front().point() == points[i]))
        {
            return None;
        }
        let signs = std::array::from_fn(|axis| convex_sign(points, axis));
        signs
            .iter()
            .any(Option::is_some)
            .then_some(Self { edges, signs })
    }
}

struct Cells {
    faces: Vec<Option<Cell>>,
    uses: FxHashMap<EdgeId, Vec<(usize, usize)>>,
}

#[derive(Clone, Copy, Debug)]
struct Placement {
    face: usize,
    rotation: usize,
}

impl Cells {
    fn new(shell: &Shell) -> Self {
        let faces = shell.iter().map(Cell::new).collect::<Vec<_>>();
        let mut uses = FxHashMap::<EdgeId, Vec<(usize, usize)>>::default();
        for (face, cell) in faces.iter().enumerate() {
            if let Some(cell) = cell {
                for (i, edge) in cell.edges.iter().enumerate() {
                    uses.entry(edge.id()).or_default().push((face, i));
                }
            }
        }
        Self { faces, uses }
    }

    fn edge(&self, cell: Placement, side: usize) -> &Edge {
        // Placements are created only from the indexed eligible cells.
        &self.faces[cell.face]
            .as_ref()
            .expect("eligible grid cell")
            .edges[(cell.rotation + side) % 4]
    }

    fn neighbor(&self, cell: Placement, side: usize) -> Option<Placement> {
        let edge = self.edge(cell, side);
        let [a, b] = self.uses.get(&edge.id())?.as_slice() else {
            return None;
        };
        let &(face, local) = if a.0 == cell.face && b.0 != cell.face {
            b
        } else if b.0 == cell.face && a.0 != cell.face {
            a
        } else {
            return None;
        };
        let opposite = (side + 2) % 4;
        let result = Placement {
            face,
            rotation: (local + 4 - opposite) % 4,
        };
        let other = self.edge(result, opposite);
        (edge.orientation() != other.orientation()).then_some(result)
    }
}

#[derive(Clone)]
struct Grid {
    rows: Vec<Vec<Placement>>,
    axis: usize,
    sign: bool,
}

impl Grid {
    fn count(&self) -> usize { self.rows.len() * self.rows[0].len() }

    fn strip(&self, side: usize) -> Vec<Placement> {
        match side {
            0 => self.rows[0].clone(),
            1 => self.rows.iter().map(|r| r[r.len() - 1]).collect(),
            2 => self.rows[self.rows.len() - 1].clone(),
            3 => self.rows.iter().map(|r| r[0]).collect(),
            _ => unreachable!("four grid sides"),
        }
    }

    fn expanded(
        &self,
        cells: &Cells,
        side: usize,
        available: &[bool],
        limit: usize,
    ) -> Option<Self> {
        let strip = self.strip(side);
        if self.count().checked_add(strip.len())? > limit {
            return None;
        }
        let mut used: FxHashSet<_> = self.rows.iter().flatten().map(|p| p.face).collect();
        let additions = strip
            .into_iter()
            .map(|p| {
                let next = cells.neighbor(p, side)?;
                (available[next.face]
                    && used.insert(next.face)
                    && cells.faces[next.face].as_ref()?.signs[self.axis] == Some(self.sign))
                .then_some(next)
            })
            .collect::<Option<Vec<_>>>()?;
        let mut result = self.clone();
        match side {
            0 => result.rows.insert(0, additions),
            2 => result.rows.push(additions),
            1 => {
                for (r, p) in result.rows.iter_mut().zip(additions) {
                    r.push(p);
                }
            }
            3 => {
                for (r, p) in result.rows.iter_mut().zip(additions) {
                    r.insert(0, p);
                }
            }
            _ => return None,
        }
        result.certified_net(cells)?;
        Some(result)
    }

    fn rim(&self, cells: &Cells) -> Wire {
        let mut wire = Wire::new();
        for &p in &self.rows[0] {
            wire.push_back(cells.edge(p, 0).clone());
        }
        for r in &self.rows {
            wire.push_back(cells.edge(r[r.len() - 1], 1).clone());
        }
        for &p in self.rows[self.rows.len() - 1].iter().rev() {
            wire.push_back(cells.edge(p, 2).clone());
        }
        for r in self.rows.iter().rev() {
            wire.push_back(cells.edge(r[0], 3).clone());
        }
        wire
    }

    fn certified_net(&self, cells: &Cells) -> Option<Vec<Vec<Point3>>> {
        let width = self.rows[0].len();
        let height = self.rows.len();
        let mut nodes: Vec<Vec<Option<Vertex>>> = vec![vec![None; height + 1]; width + 1];
        for (v, row) in self.rows.iter().enumerate() {
            for (u, &p) in row.iter().enumerate() {
                if u > 0
                    && cells
                        .neighbor(row[u - 1], 1)
                        .is_none_or(|q| q.face != p.face || q.rotation != p.rotation)
                {
                    return None;
                }
                if v > 0
                    && cells
                        .neighbor(self.rows[v - 1][u], 2)
                        .is_none_or(|q| q.face != p.face || q.rotation != p.rotation)
                {
                    return None;
                }
                for (side, (x, y)) in [(u, v), (u + 1, v), (u + 1, v + 1), (u, v + 1)]
                    .into_iter()
                    .enumerate()
                {
                    let vertex = cells.edge(p, side).front();
                    let slot = &mut nodes[x][y];
                    if let Some(old) = slot {
                        if old.id() != vertex.id() {
                            return None;
                        }
                    } else {
                        *slot = Some(vertex.clone());
                    }
                }
            }
        }
        let mut seen = FxHashSet::<VertexId>::default();
        let net = nodes
            .into_iter()
            .map(|col| {
                col.into_iter()
                    .map(|vertex| {
                        let vertex = vertex?;
                        seen.insert(vertex.id()).then_some(vertex.point())
                    })
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()?;
        // All constituent bilinear charts are strictly positive in a
        // common projection (or all negative). Internal coedges cancel;
        // the simple exterior boundary has degree one. This proves an
        // injective chart of the whole rectangular union.
        let projected = self
            .rim(cells)
            .iter()
            .map(|e| project(e.front().point(), self.axis))
            .collect::<Vec<_>>();
        let ring = (0..projected.len()).collect::<Vec<_>>();
        if planar::orientation(&projected, &ring) != Some(self.sign) {
            return None;
        }
        Some(net)
    }

    fn grow(mut self, cells: &Cells, available: &[bool], limit: usize) -> Self {
        loop {
            let best = (0..4)
                .filter_map(|side| self.expanded(cells, side, available, limit))
                .max_by_key(Self::count);
            let Some(next) = best else {
                break;
            };
            self = next;
        }
        self
    }

    fn assemble(&self, cells: &Cells) -> Option<Face> {
        let net = self.certified_net(cells)?;
        let knots = |count: usize| {
            let count = u32::try_from(count).ok()?;
            Some(KnotVector::from(
                std::iter::once(0.0)
                    .chain((0..count).map(f64::from))
                    .chain(std::iter::once(f64::from(count - 1)))
                    .collect::<Vec<_>>(),
            ))
        };
        let surface = BsplineSurface::new((knots(net.len())?, knots(net[0].len())?), net).ok()?;
        let face = Face::new(vec![self.rim(cells)], Surface::BsplineSurface(surface)).ok()?;
        face.is_geometric_consistent().then_some(face)
    }
}

struct Replacement {
    face: Face,
    grid: Grid,
}

fn select(cells: &Cells, options: BilinearGridOptions) -> FxHashMap<usize, Replacement> {
    let mut available = vec![true; cells.faces.len()];
    let mut replacements = FxHashMap::default();
    for (id, cell) in cells.faces.iter().enumerate() {
        let Some(cell) = cell else {
            continue;
        };
        if !available[id] {
            continue;
        }
        let mut proposals = cell
            .signs
            .iter()
            .enumerate()
            .filter_map(|(axis, sign)| {
                Some(
                    Grid {
                        rows: vec![vec![Placement {
                            face: id,
                            rotation: 0,
                        }]],
                        axis,
                        sign: (*sign)?,
                    }
                    .grow(cells, &available, options.max_cells),
                )
            })
            .filter(|g| g.count() > 1)
            .collect::<Vec<_>>();
        proposals.sort_unstable_by_key(|g| std::cmp::Reverse(g.count()));
        let Some((grid, face)) = proposals
            .into_iter()
            .find_map(|g| g.assemble(cells).map(|f| (g, f)))
        else {
            continue;
        };
        let seed = grid
            .rows
            .iter()
            .flatten()
            .map(|p| p.face)
            .min()
            .expect("nonempty lattice");
        for p in grid.rows.iter().flatten() {
            available[p.face] = false;
        }
        replacements.insert(seed, Replacement { face, grid });
    }
    replacements
}

/// Stitch compatible single-span bilinear faces into exact multi-span surfaces.
///
/// Rectangular lattice discovery grows across complete adjacent strips, without
/// reordering coedges or moving any vertex. Every knot span has the same four
/// exact control points as an original face. Internal knots may have C0
/// continuity; this is geometric identity, not an inferred smooth CAD surface.
/// Returns None for an invalid input or failed shell-level transaction.
#[must_use = "the returned shell and lattice membership form one transaction"]
pub fn stitch_bilinear_grid_patches(
    shell: &Shell,
    options: BilinearGridOptions,
) -> Option<BilinearGridRecovery> {
    let condition = shell.shell_condition();
    if options.max_cells < 2
        || !matches!(condition, ShellCondition::Closed | ShellCondition::Oriented)
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return None;
    }
    let cells = Cells::new(shell);
    let mut replacements = select(&cells, options);
    let mut owner = (0..shell.len()).collect::<Vec<_>>();
    for (&seed, replacement) in &replacements {
        for p in replacement.grid.rows.iter().flatten() {
            owner[p.face] = seed;
        }
    }
    let mut result = Shell::new();
    let mut mapping = vec![0; shell.len()];
    let mut transactions = Vec::new();
    for (id, &seed) in owner.iter().enumerate() {
        if seed != id {
            mapping[id] = mapping[seed];
            continue;
        }
        mapping[id] = result.len();
        if let Some(replacement) = replacements.remove(&id) {
            transactions.push(BilinearGridTransaction {
                cell_faces: replacement
                    .grid
                    .rows
                    .iter()
                    .map(|row| row.iter().map(|p| p.face).collect())
                    .collect(),
                output_face: result.len(),
                projection_axis: replacement.grid.axis,
            });
            result.push(replacement.face);
        } else {
            result.push(shell[id].clone());
        }
    }
    if result.shell_condition() != condition
        || result.connected_components().len() != shell.connected_components().len()
        || !result.singular_vertices().is_empty()
        || !result.is_geometric_consistent()
    {
        return None;
    }
    Some(BilinearGridRecovery {
        shell: result,
        original_to_recovered: mapping,
        transactions,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builder;

    fn fixture(width: usize, height: usize, folded: bool) -> Option<Shell> {
        let vertices = (0..=height)
            .map(|v| {
                (0..=width)
                    .map(|u| {
                        let x = f64::from(u32::try_from(u).ok()?);
                        let y = f64::from(u32::try_from(v).ok()?);
                        let x = if folded && u == width { -x } else { x };
                        Some(builder::vertex(Point3::new(x, y, 0.02 * x * y)))
                    })
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()?;
        let mut edges = FxHashMap::default();
        let mut shell = Shell::new();
        for v in 0..height {
            for u in 0..width {
                let ids = [(u, v), (u + 1, v), (u + 1, v + 1), (u, v + 1)];
                let points = ids.map(|(x, y)| vertices[y][x].point());
                let mut wire = Wire::new();
                for i in 0..4 {
                    let a = ids[i];
                    let b = ids[(i + 1) % 4];
                    let key = if a < b { [a, b] } else { [b, a] };
                    let edge = edges.entry(key).or_insert_with(|| {
                        builder::line(&vertices[key[0].1][key[0].0], &vertices[key[1].1][key[1].0])
                    });
                    wire.push_back(if a < b { edge.clone() } else { edge.inverse() });
                }
                let [a, b, c, d] = points;
                let surface = BsplineSurface::new(
                    (KnotVector::bezier_knot(1), KnotVector::bezier_knot(1)),
                    vec![vec![a, d], vec![b, c]],
                )
                .ok()?;
                shell.push(Face::new(vec![wire], Surface::BsplineSurface(surface)).ok()?);
            }
        }
        Some(shell)
    }
    fn rim(shell: &Shell) -> FxHashSet<(EdgeId, bool)> {
        shell
            .extract_boundaries()
            .iter()
            .flatten()
            .map(|e| (e.id(), e.orientation()))
            .collect()
    }
    #[test]
    fn exact_rectangular_grid_retains_all_external_edges_and_cells()
    -> Result<(), Box<dyn std::error::Error>> {
        let shell = fixture(3, 2, false).ok_or("grid")?;
        for reverse in [false, true] {
            let shell = if reverse {
                shell.iter().map(Face::inverse).collect()
            } else {
                shell.clone()
            };
            let result =
                stitch_bilinear_grid_patches(&shell, BilinearGridOptions { max_cells: 16 })
                    .ok_or("stitch")?;
            assert_eq!(result.shell.len(), 1);
            assert_eq!(result.transactions.len(), 1);
            assert_eq!(
                result.transactions[0].cell_faces.iter().flatten().count(),
                6
            );
            assert_eq!(rim(&result.shell), rim(&shell));
            let Surface::BsplineSurface(s) = result.shell[0].surface() else {
                return Err("spline expected".into());
            };
            let sizes = [s.control_points().len(), s.control_points()[0].len()];
            assert!(sizes == [4, 3] || sizes == [3, 4]);
            let original: Vec<_> = shell
                .iter()
                .flat_map(Face::vertex_iter)
                .map(|v| v.point())
                .collect();
            assert!(
                s.control_points()
                    .iter()
                    .flatten()
                    .all(|p| original.contains(p))
            );
        }
        Ok(())
    }
    #[test]
    fn folded_grid_is_not_stitched_across_the_fold() -> Result<(), Box<dyn std::error::Error>> {
        let shell = fixture(2, 1, true).ok_or("grid")?;
        let result = stitch_bilinear_grid_patches(&shell, BilinearGridOptions { max_cells: 16 })
            .ok_or("stitch")?;
        assert_eq!(result.shell.len(), 2);
        assert!(result.transactions.is_empty());
        Ok(())
    }
    #[test]
    fn work_limit_bounds_lattice_size_without_losing_faces()
    -> Result<(), Box<dyn std::error::Error>> {
        let shell = fixture(4, 3, false).ok_or("grid")?;
        let result = stitch_bilinear_grid_patches(&shell, BilinearGridOptions { max_cells: 4 })
            .ok_or("stitch")?;
        assert!(result.shell.len() < shell.len());
        assert_eq!(rim(&result.shell), rim(&shell));
        assert!(
            result
                .transactions
                .iter()
                .all(|t| t.cell_faces.iter().flatten().count() <= 4)
        );
        assert_eq!(result.original_to_recovered.len(), shell.len());
        Ok(())
    }
}
