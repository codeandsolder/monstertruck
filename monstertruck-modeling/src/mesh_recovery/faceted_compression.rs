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

/// Explicit additional approximation allowance, in model units.
#[derive(Clone, Copy, Debug)]
pub struct FacetedCompressionOptions {
    /// Maximum two-sided deviation from the input faceted geometry.
    /// The caller must reserve this separately from earlier recovery errors.
    pub max_additional_deviation: f64,
}

/// Compressed shell and face-level provenance for a single disjoint pass.
#[derive(Debug)]
pub struct FacetedCompression {
    /// Native shell with unchanged external edges of each replaced star.
    pub shell: Shell,
    /// Replacement face range for every input face. A replaced star maps
    /// all its original faces to the same range.
    pub original_to_compressed: Vec<Range<usize>>,
    /// Number of removed interior vertices.
    pub removed_vertices: usize,
    /// Maximum additional two-sided deviation across disjoint stars.
    pub deviation_upper_bound: f64,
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

    fn proposal(&self, shell: &Shell, limit: f64) -> Option<Replacement> {
        let points = self.points();
        let ring = (0..self.boundary.len()).collect::<Vec<_>>();
        let mut best = None::<(Vec<[usize; 3]>, f64)>;
        for axis in 0..3 {
            let Some((triangles, bound)) = self.project(shell, &points, &ring, axis, limit) else {
                continue;
            };
            if best.as_ref().is_none_or(|(_, previous)| bound < *previous) {
                best = Some((triangles, bound));
            }
        }
        let (triangles, bound) = best?;
        let faces = self.assemble(&triangles)?;
        Some(Replacement {
            originals: self.faces.clone(),
            faces,
            bound,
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

struct Replacement {
    originals: Vec<usize>,
    faces: Vec<Face>,
    bound: f64,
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

/// Compress disjoint complete triangular vertex stars.
///
/// No retained vertex or shared boundary edge is moved. Old and new local polygonal domains are
/// bounded in both directions; no global embedding or original spline identity
/// is inferred. Repeated passes require separately accounted allowances.
///
/// Returns None for invalid input or a failed shell-level transaction.
#[must_use = "the returned shell and deviation bound form one transaction"]
pub fn compress_faceted_shell(
    shell: &Shell,
    options: FacetedCompressionOptions,
) -> Option<FacetedCompression> {
    let limit = options.max_additional_deviation;
    let condition = shell.shell_condition();
    if !limit.is_finite()
        || limit < 0.0
        || !matches!(condition, ShellCondition::Closed | ShellCondition::Oriented)
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return None;
    }
    let mut membership = (0..shell.len()).collect::<Vec<_>>();
    let mut replacements = FxHashMap::default();
    let mut bound = 0.0_f64;
    let mut removed_vertices = 0;
    for (center, faces) in incidence(shell) {
        if faces
            .iter()
            .any(|&id| membership[id] != id || replacements.contains_key(&id))
        {
            continue;
        }
        let Some(star) = Star::new(shell, &faces, &center) else {
            continue;
        };
        let Some(replacement) = star.proposal(shell, limit) else {
            continue;
        };
        let seed = *replacement.originals.first()?;
        for &id in &replacement.originals {
            membership[id] = seed;
        }
        bound = bound.max(replacement.bound);
        removed_vertices += 1;
        replacements.insert(seed, replacement.faces);
    }
    let mut original_to_compressed = vec![0..0; shell.len()];
    let mut result = Shell::new();
    for (id, &seed) in membership.iter().enumerate() {
        if seed == id {
            let first = result.len();
            if let Some(faces) = replacements.remove(&id) {
                result.extend(faces);
            } else {
                result.push(shell[id].clone());
            }
            original_to_compressed[id] = first..result.len();
        } else {
            original_to_compressed[id] = original_to_compressed[seed].clone();
        }
    }
    if result.shell_condition() != condition
        || result.connected_components().len() != shell.connected_components().len()
        || !result.singular_vertices().is_empty()
        || !result.is_geometric_consistent()
    {
        return None;
    }
    Some(FacetedCompression {
        shell: result,
        original_to_compressed,
        removed_vertices,
        deviation_upper_bound: bound,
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
                },
            )
            .ok_or("small budget")?;
            assert_eq!(small.removed_vertices, 0);
            let result = compress_faceted_shell(
                &input,
                FacetedCompressionOptions {
                    max_additional_deviation: 0.021,
                },
            )
            .ok_or("bounded compression")?;
            assert_eq!(result.removed_vertices, 1);
            assert_eq!(result.shell.len() + 2, input.len());
            assert_eq!(result.shell.shell_condition(), condition);
            assert!(result.deviation_upper_bound >= 0.02 && result.deviation_upper_bound <= 0.021);
            assert_eq!(boundary_uses(&result.shell), original);
            assert!(
                result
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
    fn open_spokes_cannot_be_cancelled() -> Result<(), Box<dyn std::error::Error>> {
        let input = patch(&square(), Point3::new(0., 0., 0.02), false)?;
        let shell = input.iter().take(3).cloned().collect::<Shell>();
        let result = compress_faceted_shell(
            &shell,
            FacetedCompressionOptions {
                max_additional_deviation: 1.0,
            },
        )
        .ok_or("open patch")?;
        assert_eq!(result.removed_vertices, 0);
        assert_eq!(result.shell.len(), 3);
        Ok(())
    }
}
