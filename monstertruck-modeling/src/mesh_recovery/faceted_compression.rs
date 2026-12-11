//! Local compression of an already recovered faceted shell.
//!
//! Replace disjoint complete interior vertex stars by a triangulation of
//! their unchanged boundary. A common oriented coordinate projection proves
//! both domains have winding one; an interval proof over their common
//! triangulation overlay bounds the two-sided distance. Curved faces and
//! non-triangular faces are never rewritten.

use super::edge_key;
use crate::{
    Curve, Edge, EdgeId, Face, InnerSpace, Plane, Point3, Shell, Surface, Vertex, VertexId, Wire,
    builder,
};
use monstertruck_core::interval::Interval;
use monstertruck_planar::domain as planar;
use monstertruck_topology::shell::ShellCondition;
use rustc_hash::FxHashMap;
use std::ops::Range;

mod overlay;

/// Explicit approximation and work allowance, in model units.
#[derive(Clone, Copy, Debug)]
pub struct FacetedCompressionOptions {
    /// Maximum two-sided deviation from the original input geometry.
    /// The caller must reserve this separately from earlier recovery errors.
    pub max_additional_deviation: f64,
    /// Maximum number of disjoint-star passes.
    pub max_passes: usize,
}

/// One local, bidirectionally bounded replacement transaction.
#[derive(Debug, serde::Serialize)]
pub struct FacetedCompressionTransaction {
    /// Original face indices in the immediately preceding shell.
    pub input_faces: Vec<usize>,
    /// Replacement face range in the immediately following shell.
    pub output_faces: Range<usize>,
    /// Cartesian coordinate axis dropped by the common graph projection.
    pub projection_axis: usize,
    /// Replacement triangles in their oriented boundary order.
    pub triangles: Vec<[Point3; 3]>,
    /// Two-sided deviation of this replacement from its input region.
    pub local_deviation_upper_bound: f64,
    /// Largest possible cumulative deviation through this region.
    pub accumulated_deviation_upper_bound: f64,
}

/// Face-level provenance and bounds for a single disjoint pass.
#[derive(Debug, serde::Serialize)]
pub struct FacetedCompressionPass {
    /// Replacement face range for each input face, in input order.
    pub original_to_compressed: Vec<Range<usize>>,
    /// Disjoint local transactions. Faces not in a transaction are unchanged.
    pub transactions: Vec<FacetedCompressionTransaction>,
    /// Number of removed interior vertices.
    pub removed_vertices: usize,
    /// Maximum local additional deviation across this pass.
    pub local_deviation_upper_bound: f64,
    /// Maximum cumulative deviation along any face correspondence path.
    pub accumulated_deviation_upper_bound: f64,
}

/// Compressed shell and the complete sequence of bounded transactions.
#[derive(Debug)]
pub struct FacetedCompression {
    /// Native shell with unchanged external edges of each replaced star.
    pub shell: Shell,
    /// Nonempty compression passes in execution order.
    pub passes: Vec<FacetedCompressionPass>,
    /// Number of removed interior vertices.
    pub removed_vertices: usize,
    /// Certified two-sided deviation from the original input shell.
    pub deviation_upper_bound: f64,
    /// Per-output-face cumulative bound through its original region correspondence.
    pub face_deviation_upper_bounds: Vec<f64>,
}

const fn coordinates(p: Point3) -> [f64; 3] { [p.x, p.y, p.z] }

// Evaluate a plane as a graph over the two retained coordinates.
// All arithmetic is outward-rounded; the axis component must be
// separated from zero. The plane axes are the actual kernel vectors.
pub(super) fn carrier_height_error(plane: Plane, points: [Point3; 3], axis: usize) -> Option<f64> {
    let u = [plane.axis_u().x, plane.axis_u().y, plane.axis_u().z].map(Interval::point);
    let v = [plane.axis_v().x, plane.axis_v().y, plane.axis_v().z].map(Interval::point);
    let normal: [Interval; 3] = std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        u[j].mul_outward(v[k]).sub_outward(u[k].mul_outward(v[j]))
    });
    let origin = coordinates(plane.origin()).map(Interval::point);
    points.into_iter().try_fold(0.0_f64, |bound, p| {
        let xyz = coordinates(p).map(Interval::point);
        let residual = (0..3).fold(Interval::point(0.0), |sum, i| {
            sum.add_outward(xyz[i].sub_outward(origin[i]).mul_outward(normal[i]))
        });
        Some(bound.max(residual.checked_div(normal[axis])?.magnitude()))
    })
}

pub(super) fn exact_line(edge: &Edge) -> bool {
    matches!(edge.oriented_curve(), Curve::Line(line)
        if line.0 == edge.front().point() && line.1 == edge.back().point())
}

struct Star {
    // Boundary edges have the original face orientation.
    boundary: Vec<Edge>,
    faces: Vec<usize>,
    center: Point3,
}

impl Star {
    fn new(shell: &Shell, faces: &[usize], center: &Vertex) -> Option<Self> {
        if faces.len() < 3 {
            return None;
        }
        let mut edges = Vec::with_capacity(faces.len());
        let mut next = FxHashMap::default();
        let mut spokes = FxHashMap::<EdgeId, (usize, i32)>::default();
        for &id in faces {
            let face = &shell[id];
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
            let edge = wire
                .iter()
                .find(|edge| edge.front() != center && edge.back() != center)?;
            for spoke in wire
                .iter()
                .filter(|e| e.front() == center || e.back() == center)
            {
                let entry = spokes.entry(spoke.id()).or_default();
                entry.0 += 1;
                entry.1 += if spoke.orientation() { 1 } else { -1 };
            }
            let [a, b, c] = [center.point(), edge.front().point(), edge.back().point()];
            let scale = [a, b, c, plane.origin()]
                .into_iter()
                .flat_map(coordinates)
                .map(f64::abs)
                .fold(1.0_f64, f64::max);
            let normal = plane.normal();
            let triangle = (b - a).cross(c - a);
            // Admit actual planar triangular domains only, not a nearly
            // planar trim whose carrier is independently displaced.
            if normal.dot(triangle).partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater)
                || [a, b, c].into_iter().any(|p| {
                    let residual = (p - plane.origin()).dot(normal).abs();
                    !residual.is_finite() || residual > 64.0 * f64::EPSILON * scale
                })
            {
                return None;
            }
            if next.insert(edge.front().id(), edges.len()).is_some() {
                return None;
            }
            edges.push(edge.clone());
        }
        if spokes.len() != faces.len() || spokes.values().any(|&entry| entry != (2, 0)) {
            return None;
        }
        let mut boundary = Vec::with_capacity(edges.len());
        let start = edges.first()?.front().id();
        let mut current = start;
        while let Some(index) = next.remove(&current) {
            let edge = &edges[index];
            current = edge.back().id();
            boundary.push(edge.clone());
        }
        if current != start || !next.is_empty() || boundary.len() != faces.len() {
            return None;
        }
        Some(Self {
            boundary,
            faces: faces.to_vec(),
            center: center.point(),
        })
    }

    fn points(&self) -> Vec<Point3> {
        self.boundary
            .iter()
            .map(|edge| edge.front().point())
            .chain(std::iter::once(self.center))
            .collect()
    }

    fn proposal(self, shell: &Shell, inherited: f64, limit: f64) -> Option<Proposal> {
        let points = self.points();
        let ring = (0..self.boundary.len()).collect::<Vec<_>>();
        let mut best = None::<(Vec<[usize; 3]>, f64, usize)>;
        for axis in 0..3 {
            let Some((triangles, bound)) = self.project(shell, &points, &ring, axis, limit) else {
                continue;
            };
            if best
                .as_ref()
                .is_none_or(|(_, previous, _)| bound < *previous)
            {
                best = Some((triangles, bound, axis));
            }
        }
        let (triangles, bound, axis) = best?;
        let accumulated = Interval::point(inherited)
            .add_outward(Interval::point(bound))
            .hi;
        Some(Proposal {
            star: self,
            triangles,
            bound,
            accumulated,
            axis,
        })
    }

    fn project(
        &self,
        shell: &Shell,
        points: &[Point3],
        ring: &[usize],
        axis: usize,
        limit: f64,
    ) -> Option<(Vec<[usize; 3]>, f64)> {
        let mut projected = points
            .iter()
            .map(|&p| {
                let p = coordinates(p);
                [p[(axis + 1) % 3], p[(axis + 2) % 3]]
            })
            .collect::<Vec<_>>();
        let center = ring.len();
        if planar::turn(projected[center], projected[0], projected[1]) < 0.0 {
            for point in &mut projected {
                point.swap(0, 1);
            }
        }
        if planar::orientation(&projected, ring) != Some(true)
            || !planar::edges(ring).all(|(a, b)| {
                let turn = planar::turn(projected[center], projected[a], projected[b]);
                turn.is_finite() && turn > 0.0
            })
        {
            return None;
        }
        // Every old triangle projects positively; the shared internal
        // spokes cancel. A simple positive boundary therefore proves
        // multiplicity one throughout the interior of the projected disk.
        let heights = points
            .iter()
            .map(|&p| coordinates(p)[axis])
            .collect::<Vec<_>>();
        let direct = planar::triangulate(&projected, &[ring.to_vec()]).and_then(|triangles| {
            if triangles.len() + 2 != self.faces.len() {
                return None;
            }
            let error = overlay::height_error(&projected, &heights, &triangles)
                .or_else(|| self.reference_width(points, axis))?;
            (error <= limit).then_some((triangles, error))
        });
        let (triangles, graph_error) =
            direct.or_else(|| overlay::bounded_triangulation(&projected, &heights, limit))?;
        let input_error = self.faces.iter().try_fold(0.0_f64, |max, &id| {
            let Surface::Plane(plane) = shell[id].oriented_surface() else {
                return None;
            };
            let vertices = shell[id]
                .vertex_iter()
                .map(|v| v.point())
                .collect::<Vec<_>>();
            let points: [Point3; 3] = vertices.try_into().ok()?;
            Some(max.max(carrier_height_error(plane, points, axis)?))
        })?;
        let output_error = triangles.iter().try_fold(0.0_f64, |max, tri| {
            let [a, b, c] = tri.map(|id| points[id]);
            Some(max.max(carrier_height_error(Plane::new(a, b, c), [a, b, c], axis)?))
        })?;
        let bound = Interval::point(graph_error)
            .add_outward(Interval::point(input_error))
            .add_outward(Interval::point(output_error))
            .hi;
        (bound.is_finite() && bound <= limit).then_some((triangles, bound))
    }

    // A reference affine residual range is also a valid (coarser) bound
    // when an overlay intersection cannot be resolved by interval arithmetic.
    fn reference_width(&self, points: &[Point3], axis: usize) -> Option<f64> {
        let normal = self
            .boundary
            .iter()
            .map(|edge| {
                (edge.front().point() - self.center).cross(edge.back().point() - self.center)
            })
            .fold(crate::Vector3::new(0.0, 0.0, 0.0), |a, b| a + b);
        let length = normal.magnitude();
        if !(length.is_finite() && length > 0.0) {
            return None;
        }
        let normal = normal / length;
        let component = [normal.x, normal.y, normal.z][axis].abs();
        if component.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        // The reference is any affine height graph. Treat the computed
        // coefficients as exact floats, not as the exact average normal.
        // Over either triangulation, the residual to this graph is affine
        // per triangle. All extrema therefore occur at original vertices.
        let center = coordinates(self.center).map(Interval::point);
        let components = [normal.x, normal.y, normal.z];
        let slopes = components.map(|value| value / components[axis]);
        if slopes.iter().any(|v| !v.is_finite()) {
            return None;
        }
        let heights = points
            .iter()
            .map(|&point| {
                let xyz = coordinates(point).map(Interval::point);
                (0..3).fold(Interval::point(0.0), |sum, i| {
                    sum.add_outward(xyz[i].sub_outward(center[i]).scale(slopes[i]))
                })
            })
            .reduce(Interval::union)?;
        heights.finite().then_some(heights.width())
    }

    fn assemble(&self, triangles: &[[usize; 3]]) -> Option<Vec<Face>> {
        let ring = self.boundary.iter().map(Edge::front).collect::<Vec<_>>();
        let count = ring.len();
        let mut edges = FxHashMap::<[usize; 2], Edge>::default();
        for (i, edge) in self.boundary.iter().enumerate() {
            let (key, forward) = edge_key(i, (i + 1) % count);
            edges.insert(
                key,
                if forward {
                    edge.clone()
                } else {
                    edge.inverse()
                },
            );
        }
        let mut result = Vec::with_capacity(triangles.len());
        for tri in triangles {
            let mut wire = Wire::new();
            for (a, b) in planar::edges(tri) {
                let (key, forward) = edge_key(a, b);
                let edge = edges
                    .entry(key)
                    .or_insert_with(|| builder::line(ring[key[0]], ring[key[1]]));
                wire.push_back(if forward {
                    edge.clone()
                } else {
                    edge.inverse()
                });
            }
            let [a, b, c] = tri.map(|id| ring[id].point());
            let face = Face::new(vec![wire], Surface::Plane(Plane::new(a, b, c))).ok()?;
            if !face.is_geometric_consistent() {
                return None;
            }
            result.push(face);
        }
        Some(result)
    }
}

struct Proposal {
    star: Star,
    triangles: Vec<[usize; 3]>,
    bound: f64,
    accumulated: f64,
    axis: usize,
}

struct Replacement {
    faces: Vec<Face>,
    proposal: Proposal,
}

fn incidence(shell: &Shell) -> Vec<(Vertex, Vec<usize>)> {
    let mut indices = FxHashMap::<VertexId, usize>::default();
    let mut vertices: Vec<(Vertex, Vec<usize>)> = Vec::new();
    for (id, face) in shell.iter().enumerate() {
        for vertex in face.vertex_iter() {
            let index = *indices.entry(vertex.id()).or_insert_with(|| {
                vertices.push((vertex.clone(), Vec::new()));
                vertices.len() - 1
            });
            let faces = &mut vertices[index].1;
            if faces.last() != Some(&id) {
                faces.push(id);
            }
        }
    }
    vertices
}

struct CompressionPass {
    shell: Shell,
    face_bounds: Vec<f64>,
    report: FacetedCompressionPass,
}

// Each face starts with zero ancestry error. A replacement has a two-sided
// correspondence between its input and output unions. Every output face
// inherits the maximum input-face error plus the local bound. For a forward
// witness starting on any original face, follow successive replacement
// correspondences; at every step the current face's bound dominates the
// length of the path so far. Reverse witnesses follow the same relation in
// reverse. Thus the maximum final face bound, rather than a sum of unrelated
// pass maxima, bounds the complete shell in both directions.
fn ordered_proposals(shell: &Shell, face_bounds: &[f64], limit: f64) -> Vec<Proposal> {
    let mut proposals = Vec::new();
    for (center, faces) in incidence(shell) {
        let inherited = faces
            .iter()
            .map(|&id| face_bounds[id])
            .fold(0.0_f64, f64::max);
        let remaining = (limit - inherited).next_down();
        if remaining <= 0.0 {
            continue;
        }
        let Some(star) = Star::new(shell, &faces, &center) else {
            continue;
        };
        let Some(proposal) = star.proposal(shell, inherited, remaining) else {
            continue;
        };
        if proposal.accumulated <= limit {
            proposals.push(proposal);
        }
    }
    // Every successful interior-star removal saves exactly two faces. Prefer
    // the cheapest cumulative replacements, preserving expensive regions'
    // budget rather than depending on arbitrary input face enumeration.
    proposals.sort_unstable_by(|a, b| {
        a.accumulated
            .total_cmp(&b.accumulated)
            .then_with(|| a.bound.total_cmp(&b.bound))
            .then_with(|| a.star.faces.cmp(&b.star.faces))
    });
    proposals
}

fn compress_pass(shell: &Shell, face_bounds: &[f64], limit: f64) -> Option<CompressionPass> {
    let proposals = ordered_proposals(shell, face_bounds, limit);
    let mut membership = (0..shell.len()).collect::<Vec<_>>();
    let mut replacements = FxHashMap::<usize, Replacement>::default();
    for proposal in proposals {
        if proposal
            .star
            .faces
            .iter()
            .any(|&id| membership[id] != id || replacements.contains_key(&id))
        {
            continue;
        }
        let Some(faces) = proposal.star.assemble(&proposal.triangles) else {
            continue;
        };
        let seed = *proposal.star.faces.first()?;
        for &id in &proposal.star.faces {
            membership[id] = seed;
        }
        replacements.insert(seed, Replacement { faces, proposal });
    }
    let removed_vertices = replacements.len();
    let mut original_to_compressed = vec![0..0; shell.len()];
    let mut result = Shell::new();
    let mut output_bounds = Vec::new();
    let mut transactions = Vec::with_capacity(removed_vertices);
    let mut local_bound = 0.0_f64;
    for (id, &seed) in membership.iter().enumerate() {
        if seed != id {
            original_to_compressed[id] = original_to_compressed[seed].clone();
            continue;
        }
        let first = result.len();
        if let Some(replacement) = replacements.remove(&id) {
            let proposal = replacement.proposal;
            let points = proposal.star.points();
            let triangles = proposal
                .triangles
                .iter()
                .map(|tri| tri.map(|i| points[i]))
                .collect();
            output_bounds.extend(std::iter::repeat_n(
                proposal.accumulated,
                replacement.faces.len(),
            ));
            result.extend(replacement.faces);
            local_bound = local_bound.max(proposal.bound);
            transactions.push(FacetedCompressionTransaction {
                input_faces: proposal.star.faces,
                output_faces: first..result.len(),
                projection_axis: proposal.axis,
                triangles,
                local_deviation_upper_bound: proposal.bound,
                accumulated_deviation_upper_bound: proposal.accumulated,
            });
        } else {
            result.push(shell[id].clone());
            output_bounds.push(face_bounds[id]);
        }
        original_to_compressed[id] = first..result.len();
    }
    let accumulated = output_bounds.iter().copied().fold(0.0_f64, f64::max);
    if accumulated > limit
        || result.len() != shell.len().checked_sub(removed_vertices.checked_mul(2)?)?
        || result.shell_condition() != shell.shell_condition()
        || result.connected_components().len() != shell.connected_components().len()
        || !result.singular_vertices().is_empty()
        || !result.is_geometric_consistent()
    {
        return None;
    }
    Some(CompressionPass {
        shell: result,
        face_bounds: output_bounds,
        report: FacetedCompressionPass {
            original_to_compressed,
            transactions,
            removed_vertices,
            local_deviation_upper_bound: local_bound,
            accumulated_deviation_upper_bound: accumulated,
        },
    })
}

/// Compress complete triangular vertex stars with local error propagation.
///
/// No retained vertex or shared boundary edge is moved. Old and new local
/// polygonal domains are bounded in both directions. The original budget is
/// propagated along local correspondence paths across all passes; unrelated
/// modifications do not consume each other's geometric allowance.
/// No global embedding or original spline identity is inferred.
///
/// Returns None for invalid input or a failed shell-level transaction.
#[must_use = "the returned shell and deviation bound form one transaction"]
pub fn compress_faceted_shell(
    shell: &Shell,
    options: FacetedCompressionOptions,
) -> Option<FacetedCompression> {
    let limit = options.max_additional_deviation;
    if !limit.is_finite()
        || limit < 0.0
        || options.max_passes == 0
        || !matches!(
            shell.shell_condition(),
            ShellCondition::Closed | ShellCondition::Oriented
        )
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return None;
    }
    let mut shell = shell.clone();
    let mut face_bounds = vec![0.0; shell.len()];
    let mut passes = Vec::new();
    let mut removed_vertices = 0;
    for _ in 0..options.max_passes {
        let pass = compress_pass(&shell, &face_bounds, limit)?;
        if pass.report.removed_vertices == 0 {
            break;
        }
        removed_vertices += pass.report.removed_vertices;
        shell = pass.shell;
        face_bounds = pass.face_bounds;
        passes.push(pass.report);
    }
    Some(FacetedCompression {
        shell,
        passes,
        removed_vertices,
        deviation_upper_bound: face_bounds.iter().copied().fold(0.0_f64, f64::max),
        face_deviation_upper_bounds: face_bounds,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    fn patch(
        ring: &[Point3],
        center: Point3,
        close: bool,
    ) -> Result<Shell, Box<dyn std::error::Error>> {
        let n = ring.len();
        let mut positions = ring.to_vec();
        positions.push(center);
        let mut polygons = (0..n).map(|i| vec![n, i, (i + 1) % n]).collect::<Vec<_>>();
        if close {
            let bottom = positions.len();
            positions.extend(ring.iter().map(|p| Point3::new(p.x, p.y, p.z - 1.0)));
            polygons.push((bottom..bottom + n).rev().collect());
            for i in 0..n {
                let j = (i + 1) % n;
                polygons.push(vec![i, bottom + i, bottom + j, j]);
            }
        }
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(polygons),
        )?;
        Ok(super::super::recover_planar_mesh(
            &mesh,
            super::super::PlanarRecoveryOptions::default(),
        )?
        .shell)
    }

    fn boundary_uses(shell: &Shell) -> rustc_hash::FxHashSet<(EdgeId, bool)> {
        shell
            .extract_boundaries()
            .iter()
            .flatten()
            .map(|e| (e.id(), e.orientation()))
            .collect()
    }

    fn square() -> [Point3; 4] {
        [
            Point3::new(-1., -1., 0.),
            Point3::new(1., -1., 0.),
            Point3::new(1., 1., 0.),
            Point3::new(-1., 1., 0.),
        ]
    }

    #[test]
    fn bounded_star_removal_preserves_shell_and_perimeter() -> Result<(), Box<dyn std::error::Error>>
    {
        for close in [false, true] {
            let input = patch(&square(), Point3::new(0., 0., 0.02), close)?;
            let condition = input.shell_condition();
            let original = boundary_uses(&input);
            let small = compress_faceted_shell(
                &input,
                FacetedCompressionOptions {
                    max_additional_deviation: 0.01,
                    max_passes: 1,
                },
            )
            .ok_or("small budget")?;
            assert_eq!(small.removed_vertices, 0);
            let result = compress_faceted_shell(
                &input,
                FacetedCompressionOptions {
                    max_additional_deviation: 0.021,
                    max_passes: 1,
                },
            )
            .ok_or("bounded compression")?;
            assert_eq!(result.removed_vertices, 1);
            assert_eq!(result.shell.len() + 2, input.len());
            assert_eq!(result.shell.shell_condition(), condition);
            assert!(result.deviation_upper_bound >= 0.02 && result.deviation_upper_bound <= 0.021);
            assert_eq!(boundary_uses(&result.shell), original);
            assert!(
                result.passes[0]
                    .original_to_compressed
                    .iter()
                    .all(|r| !r.is_empty() && r.end <= result.shell.len())
            );
        }
        Ok(())
    }

    #[test]
    fn nonconvex_projected_disk_and_reversed_orientation() -> Result<(), Box<dyn std::error::Error>>
    {
        let ring = [
            Point3::new(-2., -1., 0.),
            Point3::new(2., -1., 0.),
            Point3::new(2., 1., 0.),
            Point3::new(0.5, 0.5, 0.),
            Point3::new(-2., 1., 0.),
        ];
        let input = patch(&ring, Point3::new(0., 0., 0.01), false)?;
        for reverse in [false, true] {
            let shell = if reverse {
                input.iter().map(Face::inverse).collect()
            } else {
                input.clone()
            };
            let result = compress_faceted_shell(
                &shell,
                FacetedCompressionOptions {
                    max_additional_deviation: 0.02,
                    max_passes: 1,
                },
            )
            .ok_or("compression")?;
            assert_eq!(result.removed_vertices, 1);
            assert_eq!(result.shell.len(), 3);
            assert_eq!(boundary_uses(&result.shell), boundary_uses(&shell));
        }
        Ok(())
    }

    #[test]
    fn saddle_compression_uses_local_overlay_instead_of_global_height_range()
    -> Result<(), Box<dyn std::error::Error>> {
        let ring = [
            Point3::new(-1., -1., 0.02),
            Point3::new(1., -1., -0.02),
            Point3::new(1., 1., 0.02),
            Point3::new(-1., 1., -0.02),
        ];
        let input = patch(&ring, Point3::new(0.5, 0., 0.009), false)?;
        let center = input
            .iter()
            .flat_map(Face::vertex_iter)
            .find(|v| v.point() == Point3::new(0.5, 0., 0.009))
            .ok_or("center")?;
        let ids = (0..input.len()).collect::<Vec<_>>();
        let star = Star::new(&input, &ids, &center).ok_or("triangle star")?;
        assert!(
            star.reference_width(&star.points(), 2)
                .ok_or("reference bound")?
                > 0.03
        );
        let result = compress_faceted_shell(
            &input,
            FacetedCompressionOptions {
                max_additional_deviation: 0.02,
                max_passes: 1,
            },
        )
        .ok_or("overlay compression")?;
        assert_eq!(result.removed_vertices, 1);
        assert_eq!(result.shell.len(), 2);
        assert!(result.deviation_upper_bound < 0.02);
        assert_eq!(boundary_uses(&result.shell), boundary_uses(&input));
        Ok(())
    }

    #[test]
    fn disjoint_regions_do_not_spend_each_others_error_allowance()
    -> Result<(), Box<dyn std::error::Error>> {
        // One isolated tall star uses nearly the entire allowance. A
        // separate shallow, nonplanar grid requires several passes.
        let mut input = patch(&square(), Point3::new(0.0, 0.0, 0.08), false)?;
        let n = 5;
        let points = (0..n)
            .flat_map(|j| {
                (0..n).map(move |i| {
                    let x = f64::from(i);
                    let y = f64::from(j);
                    Point3::new(
                        x + 10.0,
                        y,
                        0.001 * (0.2 * x).mul_add(y, (0.7 * y).mul_add(y, x * x)),
                    )
                })
            })
            .collect::<Vec<_>>();
        let mut triangles = Vec::new();
        for j in 0..n - 1 {
            for i in 0..n - 1 {
                let a = usize::try_from(j * n + i)?;
                let width = usize::try_from(n)?;
                triangles.extend([[a, a + 1, a + width + 1], [a, a + width + 1, a + width]]);
            }
        }
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: points,
                ..Default::default()
            },
            Faces::from_iter(triangles),
        )?;
        let grid = super::super::recover_planar_mesh(
            &mesh,
            super::super::PlanarRecoveryOptions::default(),
        )?
        .shell;
        input.extend(grid);
        let result = compress_faceted_shell(
            &input,
            FacetedCompressionOptions {
                max_additional_deviation: 0.081,
                max_passes: 16,
            },
        )
        .ok_or("local compression")?;
        assert!(result.passes.len() >= 2);
        assert!(result.removed_vertices >= 7);
        assert_eq!(
            result.shell.len(),
            input.len() - 2 * result.removed_vertices
        );
        assert_eq!(boundary_uses(&input), boundary_uses(&result.shell));
        assert_eq!(
            input.connected_components().len(),
            result.shell.connected_components().len()
        );
        assert!((0.08..0.081).contains(&result.deviation_upper_bound));
        let sum: f64 = result
            .passes
            .iter()
            .map(|p| p.local_deviation_upper_bound)
            .sum();
        assert!(sum > result.deviation_upper_bound);
        Ok(())
    }

    #[test]
    fn open_spokes_cannot_be_cancelled() -> Result<(), Box<dyn std::error::Error>> {
        let input = patch(&square(), Point3::new(0., 0., 0.02), false)?;
        let shell = input.iter().take(3).cloned().collect::<Shell>();
        let result = compress_faceted_shell(
            &shell,
            FacetedCompressionOptions {
                max_additional_deviation: 1.0,
                max_passes: 1,
            },
        )
        .ok_or("open patch")?;
        assert_eq!(result.removed_vertices, 0);
        assert_eq!(result.shell.len(), 3);
        Ok(())
    }
}
