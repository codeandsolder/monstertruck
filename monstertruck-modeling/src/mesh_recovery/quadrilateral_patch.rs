//! Recover continuous tensor-product patches over exact quadrilateral rims.
//!
//! A strictly convex common Cartesian projection establishes a bijective
//! bilinear chart. Every old triangle has that same oriented projected
//! domain; interval subdivision bounds the difference of the continuous
//! height graphs. The original boundary edge identities are retained.
use super::faceted_compression::{carrier_height_error, exact_line};
use crate::{
    BsplineSurface, Edge, EdgeId, Face, KnotVector, Plane, Point3, Shell, Surface, VertexId, Wire,
};
use monstertruck_core::interval::Interval as I;
use monstertruck_planar::domain as planar;
use monstertruck_topology::shell::ShellCondition;
use rustc_hash::FxHashMap;
use std::collections::BTreeSet;

/// Physical and computational limits for reconstructing a bilinear patch.
#[derive(Clone, Copy, Debug)]
pub struct QuadrilateralPatchOptions {
    /// Maximum additional bidirectional geometric deviation, in model units.
    pub max_additional_deviation: f64,
    /// Maximum subdivision depth of the bilinear interval proof.
    pub max_subdivision_depth: usize,
    /// Maximum proof cells examined per input triangle and projection.
    pub cell_budget_per_triangle: usize,
}

impl QuadrilateralPatchOptions {
    fn valid(self) -> bool {
        self.max_additional_deviation.is_finite()
            && self.max_additional_deviation >= 0.0
            && self.cell_budget_per_triangle > 0
            && self.max_subdivision_depth <= 32
    }
}

/// A continuous replacement with complete original face membership.
#[derive(Debug)]
pub struct QuadrilateralPatch {
    /// Native degree-(1,1) B-spline face with the original four rim edges.
    pub face: Face,
    /// Original face indices, sorted in source order.
    pub input_faces: Vec<usize>,
    /// Four corners in oriented boundary order (00,10,11,01).
    pub corners: [Point3; 4],
    /// Cartesian coordinate axis dropped by the certified projection.
    pub projection_axis: usize,
    /// Additional two-sided deviation from the original triangular domain.
    pub deviation_upper_bound: f64,
}

/// Provenance of one accepted replacement in a bulk reconstruction.
#[derive(Debug, serde::Serialize)]
pub struct QuadrilateralPatchTransaction {
    /// Original face indices, sorted in source order.
    pub input_faces: Vec<usize>,
    /// New native face index.
    pub output_face: usize,
    /// Four corners in oriented boundary order (00,10,11,01).
    pub corners: [Point3; 4],
    /// Cartesian coordinate axis dropped by the common graph projection.
    pub projection_axis: usize,
    /// Additional two-sided deviation of this replacement.
    pub deviation_upper_bound: f64,
}

/// Bulk disjoint quadrilateral patch reconstruction.
#[derive(Debug)]
pub struct QuadrilateralPatchRecovery {
    /// Native shell with unchanged exterior edges.
    pub shell: Shell,
    /// Original face to output face mapping.
    pub original_to_recovered: Vec<usize>,
    /// Accepted disjoint local replacements.
    pub transactions: Vec<QuadrilateralPatchTransaction>,
    /// Maximum of the disjoint local additional deviations.
    pub deviation_upper_bound: f64,
}

type Box3 = [I; 3];
type Cell = [Box3; 4];

const fn xyz(p: Point3) -> [f64; 3] { [p.x, p.y, p.z] }
fn point(p: Point3) -> Box3 { xyz(p).map(I::point) }

fn projection(p: Point3, axis: usize) -> [f64; 2] { [p[(axis + 1) % 3], p[(axis + 2) % 3]] }
fn turn(a: Point3, b: Point3, c: Point3, axis: usize) -> f64 {
    planar::turn(
        projection(a, axis),
        projection(b, axis),
        projection(c, axis),
    )
}

fn subtract(a: Box3, b: Box3) -> Box3 { std::array::from_fn(|i| a[i].sub_outward(b[i])) }
fn cross(a: Box3, b: Box3) -> Box3 {
    std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        a[j].mul_outward(b[k]).sub_outward(a[k].mul_outward(b[j]))
    })
}
fn dot(a: Box3, b: Box3) -> I {
    a.into_iter()
        .zip(b)
        .fold(I::point(0.0), |s, (a, b)| s.add_outward(a.mul_outward(b)))
}
fn midpoint(a: Box3, b: Box3) -> Box3 { std::array::from_fn(|i| a[i].add_outward(b[i]).scale(0.5)) }

fn split([a, b, c, d]: Cell) -> [Cell; 4] {
    let ab = midpoint(a, b);
    let bc = midpoint(b, c);
    let cd = midpoint(c, d);
    let da = midpoint(d, a);
    let center = midpoint(ab, cd);
    [
        [a, ab, center, da],
        [ab, b, bc, center],
        [center, bc, c, cd],
        [da, center, cd, d],
    ]
}

#[derive(Clone)]
struct Triangle {
    points: [Point3; 3],
    plane: Plane,
}

impl Triangle {
    fn from_face(face: &Face) -> Option<(Self, Wire)> {
        if !face.is_geometric_consistent() {
            return None;
        }
        let Surface::Plane(plane) = face.oriented_surface() else {
            return None;
        };
        let wires = face.boundaries();
        let [wire] = wires.as_slice() else {
            return None;
        };
        if wire.len() != 3 || !wire.iter().all(exact_line) {
            return None;
        }
        let points: [Point3; 3] = wire
            .iter()
            .map(|e| e.front().point())
            .collect::<Vec<_>>()
            .try_into()
            .ok()?;
        if points
            .iter()
            .any(|p| xyz(*p).iter().any(|v| !v.is_finite()))
        {
            return None;
        }
        Some((Self { points, plane }, wire.clone()))
    }
}

struct GraphTriangle {
    origin: Box3,
    slopes: Box3,
    sides: [(Box3, Box3); 3],
    axis: usize,
    orientation: f64,
}

impl GraphTriangle {
    fn new(points: [Point3; 3], axis: usize, orientation: f64) -> Option<Self> {
        let [a, b, c] = points.map(point);
        let normal = cross(subtract(b, a), subtract(c, a));
        if !normal[axis].directed() {
            return None;
        }
        let slopes = [
            normal[0].checked_div(normal[axis])?,
            normal[1].checked_div(normal[axis])?,
            normal[2].checked_div(normal[axis])?,
        ];
        Some(Self {
            origin: a,
            slopes,
            sides: [
                (a, subtract(b, a)),
                (b, subtract(c, b)),
                (c, subtract(a, c)),
            ],
            axis,
            orientation,
        })
    }

    fn excludes(&self, cell: &Cell) -> bool {
        let u = (self.axis + 1) % 3;
        let v = (self.axis + 2) % 3;
        self.sides.iter().any(|&(origin, edge)| {
            cell.iter().all(|&p| {
                let delta = subtract(p, origin);
                edge[u]
                    .mul_outward(delta[v])
                    .sub_outward(edge[v].mul_outward(delta[u]))
                    .scale(self.orientation)
                    .hi
                    < 0.0
            })
        })
    }

    fn residual(&self, cell: &Cell) -> Option<f64> {
        cell.iter().try_fold(0.0_f64, |peak, &p| {
            let r = dot(self.slopes, subtract(p, self.origin));
            r.finite().then_some(peak.max(r.magnitude()))
        })
    }

    fn certify(&self, root: Cell, limit: f64, options: QuadrilateralPatchOptions) -> Option<f64> {
        let mut stack = vec![(root, 0)];
        let mut visited = 0;
        let mut bound = 0.0_f64;
        while let Some((cell, depth)) = stack.pop() {
            visited += 1;
            if visited > options.cell_budget_per_triangle {
                return None;
            }
            // Strictly outside one triangle half-plane proves that this
            // entire projected Bernstein control hull cannot contribute.
            if self.excludes(&cell) {
                continue;
            }
            let residual = self.residual(&cell)?;
            if residual <= limit {
                bound = bound.max(residual);
                continue;
            }
            if depth >= options.max_subdivision_depth {
                return None;
            }
            stack.extend(split(cell).map(|child| (child, depth + 1)));
        }
        Some(bound)
    }
}

struct Region {
    triangles: Vec<Triangle>,
    boundary: Wire,
    corners: [Point3; 4],
}

impl Region {
    fn new(shell: &Shell, ids: &[usize]) -> Option<Self> {
        let mut uses = FxHashMap::<EdgeId, Vec<Edge>>::default();
        let mut triangles = Vec::new();
        for &id in ids {
            let (tri, wire) = Triangle::from_face(shell.get(id)?)?;
            triangles.push(tri);
            for edge in wire {
                uses.entry(edge.id()).or_default().push(edge);
            }
        }
        let mut next = FxHashMap::<VertexId, Edge>::default();
        for edges in uses.into_values() {
            match edges.as_slice() {
                [edge] => {
                    if next.insert(edge.front().id(), edge.clone()).is_some() {
                        return None;
                    }
                }
                [a, b] if a.orientation() != b.orientation() => {}
                _ => return None,
            }
        }
        if next.len() != 4 {
            return None;
        }
        // Start at the first face's first retained boundary use, not at an
        // arbitrary hash-table or allocation-dependent vertex identity.
        let start = ids.iter().find_map(|&id| {
            shell[id]
                .boundaries()
                .iter()
                .flatten()
                .find(|e| next.get(&e.front().id()).is_some_and(|b| b.id() == e.id()))
                .map(|e| e.front().id())
        })?;
        let mut current = start;
        let mut boundary = Wire::new();
        while let Some(edge) = next.remove(&current) {
            current = edge.back().id();
            boundary.push_back(edge);
        }
        if current != start || !next.is_empty() || boundary.len() != 4 {
            return None;
        }
        let corners = boundary
            .iter()
            .map(|e| e.front().point())
            .collect::<Vec<_>>()
            .try_into()
            .ok()?;
        Some(Self {
            triangles,
            boundary,
            corners,
        })
    }

    fn certificate(&self, axis: usize, options: QuadrilateralPatchOptions) -> Option<f64> {
        let corners = self.corners;
        let first = turn(corners[0], corners[1], corners[2], axis);
        if !first.is_finite() || first == 0.0 {
            return None;
        }
        let orientation = first.signum();
        // Strict convexity of the four projected corners ensures a
        // bilinear chart with a nonzero, constant-sign Jacobian throughout
        // the square; its exact line boundary is the original rim.
        if !(0..4).all(|i| {
            let orientation_test =
                turn(corners[i], corners[(i + 1) % 4], corners[(i + 2) % 4], axis) * orientation;
            orientation_test.is_finite() && orientation_test > 0.0
        }) {
            return None;
        }
        let root = corners.map(point);
        self.triangles.iter().try_fold(0.0_f64, |peak, tri| {
            let [a, b, c] = tri.points;
            let orientation_test = turn(a, b, c, axis) * orientation;
            if !orientation_test.is_finite() || orientation_test <= 0.0 {
                return None;
            }
            // The common simple, oriented perimeter and strictly positive
            // triangles establish winding one in the same projected disk.
            let carrier = carrier_height_error(tri.plane, tri.points, axis)?;
            let remaining = (options.max_additional_deviation - carrier).next_down();
            if remaining < 0.0 {
                return None;
            }
            let graph = GraphTriangle::new(tri.points, axis, orientation)?
                .certify(root, remaining, options)?;
            let bound = I::point(carrier).add_outward(I::point(graph)).hi;
            (bound <= options.max_additional_deviation).then_some(peak.max(bound))
        })
    }

    fn proposal(
        self,
        ids: Vec<usize>,
        options: QuadrilateralPatchOptions,
    ) -> Option<QuadrilateralPatch> {
        let (axis, bound) = (0..3)
            .filter_map(|axis| self.certificate(axis, options).map(|b| (axis, b)))
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        let [a, b, c, d] = self.corners;
        let surface = BsplineSurface::new(
            (KnotVector::bezier_knot(1), KnotVector::bezier_knot(1)),
            vec![vec![a, d], vec![b, c]],
        )
        .ok()?;
        let face = Face::new(vec![self.boundary], Surface::BsplineSurface(surface)).ok()?;
        if !face.is_geometric_consistent() {
            return None;
        }
        Some(QuadrilateralPatch {
            face,
            input_faces: ids,
            corners: self.corners,
            projection_axis: axis,
            deviation_upper_bound: bound,
        })
    }
}

/// Reconstruct an arbitrary triangulated region with an exact four-edge rim.
///
/// Requires a common convex projected chart and unchanged straight native
/// boundary edges. All input faces must be oriented planar triangles; the
/// complete continuous graph difference is certified, not just vertices.
/// The original surface identity is not inferred.
#[must_use = "the returned face and deviation bound form one replacement"]
pub fn reconstruct_quadrilateral_patch(
    shell: &Shell,
    ids: &[usize],
    options: QuadrilateralPatchOptions,
) -> Option<QuadrilateralPatch> {
    if !options.valid() || ids.len() < 2 {
        return None;
    }
    let mut ids = ids.to_vec();
    ids.sort_unstable();
    if ids.windows(2).any(|p| p[0] == p[1]) {
        return None;
    }
    Region::new(shell, &ids)?.proposal(ids, options)
}

fn candidates(shell: &Shell) -> BTreeSet<Vec<usize>> {
    let mut edges = FxHashMap::<EdgeId, Vec<usize>>::default();
    let mut vertices = FxHashMap::<VertexId, Vec<usize>>::default();
    for (id, face) in shell.iter().enumerate() {
        let Some((_, wire)) = Triangle::from_face(face) else {
            continue;
        };
        for edge in wire {
            edges.entry(edge.id()).or_default().push(id);
            vertices.entry(edge.front().id()).or_default().push(id);
        }
    }
    // A diagonal pair and a complete four-valence interior star are
    // inexpensive discovery seeds. The region API itself is not restricted
    // to either source triangulation or to a particular number of faces.
    edges
        .into_values()
        .filter(|v| v.len() == 2)
        .chain(vertices.into_values().filter(|v| v.len() == 4))
        .collect()
}

/// Replace disjoint quadrilateral regions by native bilinear spline patches.
///
/// Curved carriers and their edge identities are untouched. A deterministic
/// selection favors the largest face-count reduction, then smallest certified
/// deviation. The result still requires independent global embedding or
/// solid validation.
#[must_use = "the returned shell and deviation bound form one transaction"]
pub fn recover_quadrilateral_patches(
    shell: &Shell,
    options: QuadrilateralPatchOptions,
) -> Option<QuadrilateralPatchRecovery> {
    recover_quadrilateral_patches_with_budgets(shell, options, None)
}

pub(super) fn recover_quadrilateral_patches_with_budgets(
    shell: &Shell,
    options: QuadrilateralPatchOptions,
    budgets: Option<&[f64]>,
) -> Option<QuadrilateralPatchRecovery> {
    let condition = shell.shell_condition();
    if budgets
        .is_some_and(|b| b.len() != shell.len() || b.iter().any(|x| !x.is_finite() || *x < 0.0))
        || !options.valid()
        || !matches!(condition, ShellCondition::Closed | ShellCondition::Oriented)
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return None;
    }
    let mut proposals = candidates(shell)
        .into_iter()
        .filter_map(|ids| {
            let max_additional_deviation = budgets.map_or(options.max_additional_deviation, |b| {
                ids.iter()
                    .map(|&i| b[i])
                    .fold(options.max_additional_deviation, f64::min)
            });
            reconstruct_quadrilateral_patch(
                shell,
                &ids,
                QuadrilateralPatchOptions {
                    max_additional_deviation,
                    ..options
                },
            )
        })
        .collect::<Vec<_>>();
    proposals.sort_unstable_by(|a, b| {
        b.input_faces
            .len()
            .cmp(&a.input_faces.len())
            .then_with(|| a.deviation_upper_bound.total_cmp(&b.deviation_upper_bound))
            .then_with(|| a.input_faces.cmp(&b.input_faces))
    });
    let mut owner = (0..shell.len()).collect::<Vec<_>>();
    let mut selected = FxHashMap::default();
    for patch in proposals {
        if patch
            .input_faces
            .iter()
            .any(|&id| owner[id] != id || selected.contains_key(&id))
        {
            continue;
        }
        let seed = patch.input_faces[0];
        for &id in &patch.input_faces {
            owner[id] = seed;
        }
        selected.insert(seed, patch);
    }
    let mut output = Shell::new();
    let mut mapping = vec![0; shell.len()];
    let mut transactions = Vec::new();
    let mut bound = 0.0_f64;
    for (id, &seed) in owner.iter().enumerate() {
        if seed != id {
            mapping[id] = mapping[seed];
            continue;
        }
        mapping[id] = output.len();
        if let Some(patch) = selected.remove(&id) {
            bound = bound.max(patch.deviation_upper_bound);
            transactions.push(QuadrilateralPatchTransaction {
                input_faces: patch.input_faces,
                output_face: output.len(),
                corners: patch.corners,
                projection_axis: patch.projection_axis,
                deviation_upper_bound: patch.deviation_upper_bound,
            });
            output.push(patch.face);
        } else {
            output.push(shell[id].clone());
        }
    }
    if output.shell_condition() != condition
        || output.connected_components().len() != shell.connected_components().len()
        || !output.singular_vertices().is_empty()
        || !output.is_geometric_consistent()
    {
        return None;
    }
    Some(QuadrilateralPatchRecovery {
        shell: output,
        original_to_recovered: mapping,
        transactions,
        deviation_upper_bound: bound,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    fn patch(points: Vec<Point3>, triangles: Vec<[usize; 3]>) -> Option<Shell> {
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: points,
                ..Default::default()
            },
            Faces::from_iter(triangles),
        )
        .ok()?;
        Some(
            super::super::recover_planar_mesh(
                &mesh,
                super::super::PlanarRecoveryOptions::default(),
            )
            .ok()?
            .shell,
        )
    }
    fn options(limit: f64) -> QuadrilateralPatchOptions {
        QuadrilateralPatchOptions {
            max_additional_deviation: limit,
            max_subdivision_depth: 8,
            cell_budget_per_triangle: 4096,
        }
    }
    fn rim(shell: &Shell) -> rustc_hash::FxHashSet<(EdgeId, bool)> {
        shell
            .extract_boundaries()
            .iter()
            .flatten()
            .map(|e| (e.id(), e.orientation()))
            .collect()
    }
    #[test]
    fn saddle_diagonal_recovers_continuous_bilinear_surface()
    -> Result<(), Box<dyn std::error::Error>> {
        let shell = patch(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(1., 1., 0.08),
                Point3::new(0., 1., 0.),
            ],
            vec![[0, 1, 2], [0, 2, 3]],
        )
        .ok_or("saddle")?;
        assert!(reconstruct_quadrilateral_patch(&shell, &[0, 1], options(0.019)).is_none());
        let result = recover_quadrilateral_patches(&shell, options(0.025)).ok_or("patch")?;
        assert_eq!(result.shell.len(), 1);
        assert!(matches!(
            result.shell[0].surface(),
            Surface::BsplineSurface(_)
        ));
        assert_eq!(rim(&result.shell), rim(&shell));
        assert!((0.02..0.025).contains(&result.deviation_upper_bound));
        Ok(())
    }
    #[test]
    fn interior_triangulation_can_be_replaced_without_losing_rim()
    -> Result<(), Box<dyn std::error::Error>> {
        let shell = patch(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(1., 1., 0.08),
                Point3::new(0., 1., 0.),
                Point3::new(0.5, 0.5, 0.02),
            ],
            vec![[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]],
        )
        .ok_or("fan")?;
        let result = recover_quadrilateral_patches(&shell, options(0.015)).ok_or("patch")?;
        assert_eq!(result.shell.len(), 1);
        assert_eq!(result.transactions[0].input_faces.len(), 4);
        assert_eq!(rim(&result.shell), rim(&shell));
        assert!(result.deviation_upper_bound <= 0.015);
        Ok(())
    }
    #[test]
    fn arbitrary_interior_triangulation_has_the_same_bounded_chart()
    -> Result<(), Box<dyn std::error::Error>> {
        // Interior samples are slightly off the bilinear surface so the
        // planar ingester does not collapse coplanar neighboring triangles.
        let shell = patch(
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.08),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.33, 0.5, 0.0142),
                Point3::new(0.67, 0.5, 0.0248),
            ],
            vec![
                [0, 1, 5],
                [0, 5, 4],
                [0, 4, 3],
                [3, 4, 5],
                [3, 5, 2],
                [5, 1, 2],
            ],
        )
        .ok_or("triangulation")?;
        assert_eq!(shell.len(), 6);
        for reverse in [false, true] {
            let input = if reverse {
                shell.iter().map(Face::inverse).collect()
            } else {
                shell.clone()
            };
            let replacement =
                reconstruct_quadrilateral_patch(&input, &[0, 1, 2, 3, 4, 5], options(0.03))
                    .ok_or("continuous chart")?;
            let result = std::iter::once(replacement.face).collect::<Shell>();
            assert_eq!(rim(&result), rim(&input));
            assert!(replacement.deviation_upper_bound <= 0.03);
        }
        Ok(())
    }

    #[test]
    fn nonconvex_boundary_is_rejected() -> Result<(), Box<dyn std::error::Error>> {
        let shell = patch(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(0.2, 0.2, 0.01),
                Point3::new(0., 1., 0.),
            ],
            vec![[0, 1, 2], [0, 2, 3]],
        )
        .ok_or("nonconvex")?;
        assert!(reconstruct_quadrilateral_patch(&shell, &[0, 1], options(1.)).is_none());
        Ok(())
    }
}
