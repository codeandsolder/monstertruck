//! Strict assembly using the shared native edge sample identities.
//!
//! Face-local UVs and normals remain distinct. Only known native vertex
//! and edge sample identities can share a global position. Coordinate
//! proximity is used to associate a face boundary with its own source
//! samples, never to merge unrelated source identities.

use super::{
    CompressedEdge, CompressedFace, CompressedShell, Faces, InnerSpace, Point3, PolygonMesh,
    PolylineCurve, StandardAttributes, StandardVertex,
};
use crate::spatial_hierarchy::{Bounds, SpatialHierarchy};
use monstertruck_mesh::MetricSpace;
use rustc_hash::FxHashMap;
use std::collections::BTreeSet;

/// Failure to match the emitted face mesh to its native source boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeshStitchError {
    /// Invalid budget, source vertex or sampled source edge.
    InvalidSource,
    /// One native face is absent or has no usable polygons.
    MissingFace(usize),
    /// A face boundary position has no unique matching native sample.
    UnmatchedBoundary {
        /// Native face index.
        face: usize,
        /// Face-local position index.
        position: usize,
    },
    /// Emitted face incidence differs from the native sample chain.
    BoundaryMismatch(usize),
    /// The final mesh has inconsistent edge incidence or a disconnected vertex link.
    InvalidShell,
}

impl std::fmt::Display for MeshStitchError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            Self::InvalidSource => write!(f, "invalid native sample source or stitching budget"),
            Self::MissingFace(face) => write!(f, "native face {face} has no usable mesh"),
            Self::UnmatchedBoundary { face, position } => write!(
                f,
                "native face {face} position {position} has no unique source sample"
            ),
            Self::BoundaryMismatch(face) => write!(
                f,
                "native face {face} does not consume its source edge sample chain"
            ),
            Self::InvalidShell => write!(
                f,
                "stitched mesh has inconsistent edge incidence or disconnected vertex link"
            ),
        }
    }
}
impl std::error::Error for MeshStitchError {}

type Incidence = FxHashMap<[usize; 2], [usize; 2]>;

fn directed_key(a: usize, b: usize) -> Option<([usize; 2], usize)> {
    match a.cmp(&b) {
        std::cmp::Ordering::Less => Some(([a, b], 0)),
        std::cmp::Ordering::Greater => Some(([b, a], 1)),
        std::cmp::Ordering::Equal => None,
    }
}

fn add_use(uses: &mut Incidence, a: usize, b: usize) {
    if let Some((key, dir)) = directed_key(a, b) {
        uses.entry(key).or_default()[dir] += 1;
    }
}

fn add_polygon(uses: &mut Incidence, polygon: &[StandardVertex]) {
    for (a, b) in polygon.iter().zip(polygon.iter().cycle().skip(1)) {
        add_use(uses, a.pos, b.pos);
    }
}

// A face's original directed edge multiset also describes the remapped
// polygons: map its endpoints, remove self-edges, and subtract the raw
// incidences of polygons discarded by simplification. No second full
// polygon-edge hash table is required, even for many-to-one source aliases.
fn remove_polygon(uses: &mut Incidence, polygon: &[StandardVertex]) -> Result<(), MeshStitchError> {
    for (a, b) in polygon.iter().zip(polygon.iter().cycle().skip(1)) {
        if let Some((key, dir)) = directed_key(a.pos, b.pos) {
            let count = &mut uses.get_mut(&key).ok_or(MeshStitchError::InvalidSource)?[dir];
            *count = count.checked_sub(1).ok_or(MeshStitchError::InvalidSource)?;
        }
    }
    Ok(())
}

fn remap_incidence(
    face: usize,
    orientation: bool,
    mapped: &[Option<usize>],
    incidence: Incidence,
    shared_position_count: usize,
    expected: &Incidence,
) -> Result<Incidence, MeshStitchError> {
    let mut actual = Incidence::default();
    for ([a, b], mut counts) in incidence {
        if counts == [0, 0] {
            continue;
        }
        let x = mapped
            .get(a)
            .copied()
            .flatten()
            .ok_or(MeshStitchError::InvalidSource)?;
        let y = mapped
            .get(b)
            .copied()
            .flatten()
            .ok_or(MeshStitchError::InvalidSource)?;
        if x == y {
            continue;
        }
        // Distinct private positions are injectively mapped and cannot be
        // merged by another raw edge. Only edges incident to a source ID
        // need to be accumulated under their remapped key.
        if x.min(y) >= shared_position_count {
            if counts != [1, 1] {
                return Err(MeshStitchError::BoundaryMismatch(face));
            }
        } else {
            if (x < y) != orientation {
                counts.swap(0, 1);
            }
            let target = actual.entry([x.min(y), x.max(y)]).or_default();
            target[0] += counts[0];
            target[1] += counts[1];
        }
    }
    if matches_chain(expected, &actual) {
        Ok(actual)
    } else {
        Err(MeshStitchError::BoundaryMismatch(face))
    }
}

// Resolve every local boundary vertex, plus explicitly represented
// native seam segments that already have two face-local uses. A mere
// coincident interior position is not evidence for a shared identity.
fn face_position_map(
    face: usize,
    mesh: &PolygonMesh,
    samples: &FaceSamples,
    positions: &[Point3],
    tolerance: f64,
    incidence: &Incidence,
) -> Result<Vec<Option<usize>>, MeshStitchError> {
    let mut result = vec![None; mesh.positions().len()];
    // Closed whole-surface charts have no authored edge samples. There is
    // nothing to resolve in their interior, but exposed mesh edges still
    // constitute a source-chain violation.
    if samples.candidates.is_empty() {
        if let Some(position) = incidence
            .iter()
            .filter(|(_, count)| count[0] != count[1])
            .map(|(edge, _)| edge[0])
            .min()
        {
            return Err(MeshStitchError::UnmatchedBoundary { face, position });
        }
        return Ok(result);
    }
    let candidates: Vec<_> = mesh
        .positions()
        .iter()
        .map(|&point| {
            if finite(point) {
                Ok(samples.resolve(point, positions, tolerance))
            } else {
                Err(MeshStitchError::InvalidSource)
            }
        })
        .collect();
    let mut unmatched: Option<([usize; 2], usize)> = None;
    for (&[a, b], counts) in incidence {
        let [x, y] = [a, b].map(|id| {
            candidates
                .get(id)
                .copied()
                .ok_or(MeshStitchError::InvalidSource)
                .and_then(|value| value)
        });
        let resolved = [x?, y?];
        if counts[0] != counts[1] {
            for (id, candidate) in [a, b].into_iter().zip(resolved) {
                if let Some(candidate) = candidate {
                    result[id] = Some(candidate);
                } else {
                    let failure = ([a, b], id);
                    unmatched = Some(unmatched.map_or(failure, |old| old.min(failure)));
                }
            }
        }
        if let [Some(x), Some(y)] = resolved
            && samples.expected.contains_key(&[x.min(y), x.max(y)])
        {
            result[a] = Some(x);
            result[b] = Some(y);
        }
    }
    if let Some((_, position)) = unmatched {
        return Err(MeshStitchError::UnmatchedBoundary { face, position });
    }
    Ok(result)
}

// The link of a manifold mesh vertex must be one connected cycle or
// path. Edge incidence alone accepts bow-tie vertices.
fn manifold_links(faces: &Faces) -> bool {
    const NONE: usize = usize::MAX;
    // Group vertex links in contiguous storage indexed by the already dense
    // assembled position IDs. No per-vertex allocation or global tree lookup
    // is required to gather the incident wedges.
    let Some(maximum) = faces.face_iter().flatten().map(|v| v.pos).max() else {
        return true;
    };
    let mut offsets = vec![0; maximum + 2];
    for vertex in faces.face_iter().flatten() {
        offsets[vertex.pos + 1] += 1;
    }
    for i in 1..offsets.len() {
        offsets[i] += offsets[i - 1];
    }
    let mut wedges = vec![[0; 2]; offsets[maximum + 1]];
    let mut cursor = offsets[..=maximum].to_vec();
    for polygon in faces.face_iter() {
        for (i, v) in polygon.iter().enumerate() {
            let before = polygon[(i + polygon.len() - 1) % polygon.len()].pos;
            let after = polygon[(i + 1) % polygon.len()].pos;
            wedges[cursor[v.pos]] = [before, after];
            cursor[v.pos] += 1;
        }
    }
    // A degree-two link is a path or cycle. Reuse dense adjacency rows,
    // clearing only the vertices touched by this link. This also keeps
    // subsequent small links cheap after a very high-valence pole.
    let mut neighbors = vec![[NONE; 2]; maximum + 1];
    let mut touched = Vec::new();
    offsets.windows(2).all(|range| {
        let pairs = &wedges[range[0]..range[1]];
        if pairs.is_empty() {
            return true;
        }
        for &id in &touched {
            neighbors[id] = [NONE; 2];
        }
        touched.clear();
        for &[a, b] in pairs {
            for (from, to) in [(a, b), (b, a)] {
                let row = &mut neighbors[from];
                if row[0] == NONE {
                    touched.push(from);
                    row[0] = to;
                } else if row[1] == NONE {
                    row[1] = to;
                } else {
                    return false;
                }
            }
        }
        let first = touched
            .iter()
            .copied()
            .find(|&id| neighbors[id][1] == NONE)
            .unwrap_or(touched[0]);
        let mut current = first;
        let mut previous = NONE;
        let mut visited = 0;
        loop {
            visited += 1;
            let next = neighbors[current]
                .into_iter()
                .find(|&id| id != NONE && id != previous);
            let Some(next) = next.filter(|&id| id != first) else {
                break;
            };
            if visited == touched.len() {
                return false;
            }
            previous = current;
            current = next;
        }
        visited == touched.len()
    })
}

fn regular(uses: &Incidence) -> bool { uses.values().all(|count| count[0] <= 1 && count[1] <= 1) }

fn matches_chain(expected: &Incidence, actual: &Incidence) -> bool {
    regular(expected)
        && regular(actual)
        && expected
            .iter()
            .all(|(edge, count)| actual.get(edge).is_some_and(|actual| actual == count))
        && actual
            .iter()
            .all(|(edge, count)| expected.contains_key(edge) || *count == [1, 1])
}

fn finite(p: Point3) -> bool { [p.x, p.y, p.z].iter().all(|v| v.is_finite()) }

struct SampleTable {
    positions: Vec<Point3>,
    edges: Vec<Vec<usize>>,
}
impl SampleTable {
    fn new(
        shell: &CompressedShell<Point3, PolylineCurve, Option<PolygonMesh>>,
        tolerance: f64,
    ) -> Result<Self, MeshStitchError> {
        if !tolerance.is_finite() || tolerance <= 0.0 || !shell.vertices.iter().copied().all(finite)
        {
            return Err(MeshStitchError::InvalidSource);
        }
        let mut positions = shell.vertices.clone();
        let edges = shell
            .edges
            .iter()
            .map(|edge| {
                let (a, b) = edge.vertices;
                let front = *shell
                    .vertices
                    .get(a)
                    .ok_or(MeshStitchError::InvalidSource)?;
                let back = *shell
                    .vertices
                    .get(b)
                    .ok_or(MeshStitchError::InvalidSource)?;
                let samples = &edge.curve.0;
                if samples.len() < 2
                    || !samples.iter().copied().all(finite)
                    || samples[0].distance(front) > tolerance
                    || samples[samples.len() - 1].distance(back) > tolerance
                {
                    return Err(MeshStitchError::InvalidSource);
                }
                let mut ids = vec![a];
                for &p in &samples[1..samples.len() - 1] {
                    ids.push(positions.len());
                    positions.push(p);
                }
                ids.push(b);
                Ok(ids)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self { positions, edges })
    }
}

#[derive(Clone, Copy)]
struct Candidate {
    id: usize,
    point: Point3,
}

/// Distinguish absence from contradictory evidence; repeated sightings of one
/// source identity do not make a candidate ambiguous.
#[derive(Clone, Copy)]
enum IdentityMatch {
    Absent,
    Unique(usize),
    Ambiguous,
}

impl IdentityMatch {
    const fn observe(&mut self, id: usize) {
        match *self {
            Self::Absent => *self = Self::Unique(id),
            Self::Unique(previous) if previous != id => *self = Self::Ambiguous,
            _ => {}
        }
    }

    const fn unique(self) -> Option<usize> {
        match self {
            Self::Unique(id) => Some(id),
            _ => None,
        }
    }
}

struct FaceSamples {
    candidates: Vec<Candidate>,
    hierarchy: SpatialHierarchy<3>,
    spatial_order: Vec<usize>,
    expected: Incidence,
}

impl FaceSamples {
    fn new(
        face: &CompressedFace<Option<PolygonMesh>>,
        edges: &[CompressedEdge<PolylineCurve>],
        table: &[Vec<usize>],
        positions: &[Point3],
    ) -> Option<Self> {
        let mut expected = Incidence::default();
        let mut candidates = Vec::new();
        let mut seen = BTreeSet::new();
        for edge_use in face.boundaries.iter().flatten() {
            let ids = table.get(edge_use.index)?;
            let edge = edges.get(edge_use.index)?;
            for pair in ids.windows(2) {
                let (a, b) = if edge_use.orientation == face.orientation {
                    (pair[0], pair[1])
                } else {
                    (pair[1], pair[0])
                };
                add_use(&mut expected, a, b);
            }
            if seen.insert(edge_use.index) {
                for (&id, &point) in ids.iter().zip(&edge.curve.0) {
                    candidates.push(Candidate { id, point });
                    // Include the original vertex coordinate as well as
                    // the small fitted curve endpoint residual.
                    if point != positions[id] {
                        candidates.push(Candidate {
                            id,
                            point: positions[id],
                        });
                    }
                }
            }
        }
        candidates.sort_unstable_by(|a, b| a.point.x.total_cmp(&b.point.x));
        let mut spatial_order: Vec<_> = (0..candidates.len()).collect();
        let hierarchy = SpatialHierarchy::new(&mut spatial_order, |index| {
            let p = candidates[index].point;
            Bounds::from_points([[p.x, p.y, p.z]])
        });
        Some(Self {
            candidates,
            hierarchy,
            spatial_order,
            expected,
        })
    }

    fn resolve(&self, p: Point3, positions: &[Point3], tolerance: f64) -> Option<usize> {
        const DIRECT_CANDIDATES: usize = 16;
        let low_x = p.x - tolerance;
        let high_x = p.x + tolerance;
        let start = self.candidates.partition_point(|c| c.point.x < low_x);
        let end = self.candidates.partition_point(|c| c.point.x <= high_x);
        let mut exact = IdentityMatch::Absent;
        let mut near = IdentityMatch::Absent;
        let mut consider = |candidate: &Candidate| {
            if candidate.point.x < low_x
                || candidate.point.x > high_x
                || p.distance(candidate.point) > tolerance
                || p.distance(positions[candidate.id]) > tolerance
            {
                return true;
            }
            if p == candidate.point {
                exact.observe(candidate.id);
            }
            near.observe(candidate.id);
            // Near ambiguity cannot stop the search for an exact match;
            // two exact identities can never be disambiguated.
            !matches!(exact, IdentityMatch::Ambiguous)
        };
        // The sorted interval is cheaper for sparse projections. Dense
        // intervals (e.g. a plane perpendicular to X) use the 3-D index
        // instead of scanning every candidate in the projection.
        if end - start <= DIRECT_CANDIDATES {
            self.candidates[start..end].iter().all(&mut consider);
        } else {
            self.hierarchy.all_matching(
                |bounds| {
                    if bounds.high[0] < low_x || bounds.low[0] > high_x {
                        return false;
                    }
                    // Nearest box point bounds the same metric used by the
                    // narrow phase, including very small finite tolerances.
                    let nearest = Point3::new(
                        p.x.clamp(bounds.low[0], bounds.high[0]),
                        p.y.clamp(bounds.low[1], bounds.high[1]),
                        p.z.clamp(bounds.low[2], bounds.high[2]),
                    );
                    p.distance(nearest) <= tolerance
                },
                |range| {
                    self.spatial_order[range]
                        .iter()
                        .all(|&id| consider(&self.candidates[id]))
                },
            );
        }
        match exact {
            IdentityMatch::Absent => near.unique(),
            _ => exact.unique(),
        }
    }
}

// Small polygons dominate tessellation; avoid allocating a set for triangles
// and quads while preserving the general n-gon path.
fn has_repeated_positions(polygon: &[StandardVertex]) -> bool {
    if polygon.len() <= 4 {
        polygon
            .iter()
            .enumerate()
            .any(|(i, v)| polygon[..i].iter().any(|other| other.pos == v.pos))
    } else {
        polygon.iter().map(|v| v.pos).collect::<BTreeSet<_>>().len() != polygon.len()
    }
}

/// Remove consecutive aliases of the same assembled position, including
/// the closing edge. Preserve the attributes of the retained corners.
fn collapse_polygon(polygon: &mut Vec<StandardVertex>) {
    polygon.dedup_by_key(|v| v.pos);
    if polygon
        .first()
        .zip(polygon.last())
        .is_some_and(|(a, b)| a.pos == b.pos)
    {
        polygon.pop();
    }
}

struct Assembly {
    attributes: StandardAttributes,
    shared_position_count: usize,
    faces: Faces,
    incidence: Incidence,
    face_sources: Option<[Vec<usize>; 3]>,
}

impl Assembly {
    fn append_face(
        &mut self,
        index: usize,
        face: &CompressedFace<Option<PolygonMesh>>,
        samples: &FaceSamples,
        tolerance: f64,
    ) -> Result<(), MeshStitchError> {
        let mesh = face
            .surface
            .as_ref()
            .filter(|mesh| !mesh.faces().is_empty())
            .ok_or(MeshStitchError::MissingFace(index))?;
        let mut raw_incidence = Incidence::default();
        for polygon in mesh.face_iter() {
            add_polygon(&mut raw_incidence, polygon);
        }
        let mut mapped = face_position_map(
            index,
            mesh,
            samples,
            &self.attributes.positions,
            tolerance,
            &raw_incidence,
        )?;
        let uv_offset = self.attributes.uv_coords.len();
        let normal_offset = self.attributes.normals.len();
        self.attributes
            .uv_coords
            .extend_from_slice(mesh.uv_coords());
        self.attributes.normals.extend(
            mesh.normals()
                .iter()
                .map(|&n| if face.orientation { n } else { -n }),
        );
        let mut has_area = false;
        let mut converted = Vec::new();
        for polygon in mesh.face_iter() {
            converted.clear();
            converted.reserve(polygon.len());
            for &vertex in polygon {
                let id = if let Some(id) = mapped.get(vertex.pos).copied().flatten() {
                    id
                } else {
                    let point = *mesh
                        .positions()
                        .get(vertex.pos)
                        .filter(|&&p| finite(p))
                        .ok_or(MeshStitchError::InvalidSource)?;
                    let id = self.attributes.positions.len();
                    self.attributes.positions.push(point);
                    mapped[vertex.pos] = Some(id);
                    id
                };
                converted.push(StandardVertex {
                    pos: id,
                    uv: vertex.uv.map(|u| u + uv_offset),
                    nor: vertex.nor.map(|n| n + normal_offset),
                });
            }
            if !face.orientation {
                converted.reverse();
            }
            // Certified shared identities can collapse parameter-domain
            // pole edges. Their zero-area polygon chain cancels exactly.
            collapse_polygon(&mut converted);
            if converted.len() < 3 {
                remove_polygon(&mut raw_incidence, polygon)?;
                continue;
            }
            if has_repeated_positions(&converted) {
                return Err(MeshStitchError::BoundaryMismatch(index));
            }
            // The combinatorial chain alone cannot certify a usable face.
            // Check physical area after mapping the original sample identities,
            // because snapping to a shared source vertex can collapse geometry.
            if !has_area {
                let origin = self.attributes.positions[converted[0].pos];
                has_area = converted[1..].windows(2).any(|pair| {
                    let a = self.attributes.positions[pair[0].pos] - origin;
                    let b = self.attributes.positions[pair[1].pos] - origin;
                    let area2 = a.cross(b).magnitude2();
                    area2.is_finite() && area2 > 0.0
                });
            }
            if let Some(sources) = &mut self.face_sources {
                // Faces stores triangles, quads and other polygons separately.
                sources[match converted.len() {
                    3 => 0,
                    4 => 1,
                    _ => 2,
                }]
                .push(index);
            }
            self.faces.push(converted.as_slice());
        }
        if !has_area {
            return Err(MeshStitchError::MissingFace(index));
        }
        let actual = remap_incidence(
            index,
            face.orientation,
            &mapped,
            raw_incidence,
            self.shared_position_count,
            &samples.expected,
        )?;
        self.merge_shared_incidence(actual);
        Ok(())
    }

    fn merge_shared_incidence(&mut self, actual: Incidence) {
        // Local incidence has already been checked. Only an edge whose
        // *both* endpoints are source identities can occur in another face.
        // Interior positions are appended privately for each face. Retain
        // every source-to-source edge, not just authored boundary chains:
        // two faces can otherwise accidentally share an interior diagonal.
        if self.shared_position_count != 0 {
            for (edge, counts) in actual {
                if edge[1] < self.shared_position_count {
                    let target = self.incidence.entry(edge).or_default();
                    target[0] += counts[0];
                    target[1] += counts[1];
                }
            }
        }
    }
}

/// Join an already tessellated compressed shell using its native sample IDs.
///
/// Faces must emit the same oriented sample chain as their native edge uses.
/// A boundary vertex can move by at most `tolerance` to its unique original
/// sample position (including reconciled native edge endpoints). Unrelated
/// source identities are never welded, even at identical coordinates.
/// Interior positions and face-local normal/UV indices remain independent.
/// An open source shell remains open. This verifies edge incidence and vertex links, not
/// global geometric embedding or material volume.
///
/// # Errors
/// Returns a typed refusal for missing faces, unmatched or ambiguous
/// boundary positions, inconsistent edge incidence or singular vertices. Independently
/// resampled chart boundaries without native sample identities must
/// supply that topology before they can be stitched by this route.
pub fn stitch_compressed_shell(
    shell: &CompressedShell<Point3, PolylineCurve, Option<PolygonMesh>>,
    tolerance: f64,
) -> Result<PolygonMesh, MeshStitchError> {
    stitch(shell, tolerance, false).map(|(mesh, _)| mesh)
}

/// A stitched mesh with exact polygon-to-source-face correspondence.
#[derive(Debug)]
pub struct StitchedShell {
    /// Joined polygon mesh.
    pub mesh: PolygonMesh,
    /// Compressed shell face index for each polygon in `mesh.face_iter()` order.
    pub polygon_sources: Vec<usize>,
}

/// Stitch using native edge identities and retain polygon provenance.
///
/// # Errors
/// Returns the same typed refusals as [`stitch_compressed_shell`].
pub fn stitch_compressed_shell_with_provenance(
    shell: &CompressedShell<Point3, PolylineCurve, Option<PolygonMesh>>,
    tolerance: f64,
) -> Result<StitchedShell, MeshStitchError> {
    let (mesh, polygon_sources) = stitch(shell, tolerance, true)?;
    Ok(StitchedShell {
        mesh,
        polygon_sources,
    })
}

fn stitch(
    shell: &CompressedShell<Point3, PolylineCurve, Option<PolygonMesh>>,
    tolerance: f64,
    provenance: bool,
) -> Result<(PolygonMesh, Vec<usize>), MeshStitchError> {
    let SampleTable { positions, edges } = SampleTable::new(shell, tolerance)?;
    let mut assembly = Assembly {
        shared_position_count: positions.len(),
        attributes: StandardAttributes {
            positions,
            ..Default::default()
        },
        faces: Faces::default(),
        incidence: Incidence::default(),
        face_sources: provenance.then(Default::default),
    };
    for (index, face) in shell.faces.iter().enumerate() {
        let samples = FaceSamples::new(face, &shell.edges, &edges, &assembly.attributes.positions)
            .ok_or(MeshStitchError::InvalidSource)?;
        assembly.append_face(index, face, &samples, tolerance)?;
    }
    if !regular(&assembly.incidence) || !manifold_links(&assembly.faces) {
        return Err(MeshStitchError::InvalidShell);
    }
    let mesh = PolygonMesh::new(assembly.attributes, assembly.faces)
        .map_err(|_| MeshStitchError::InvalidSource)?;
    let sources = assembly
        .face_sources
        .into_iter()
        .flatten()
        .flatten()
        .collect();
    Ok((mesh, sources))
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_topology::compress::CompressedEdgeIndex;

    fn two_triangles() -> Result<
        CompressedShell<Point3, PolylineCurve, Option<PolygonMesh>>,
        Box<dyn std::error::Error>,
    > {
        let vertices = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        ];
        let middle = Point3::new(0.5, 0.5, 0.0);
        let edges = [[0, 1], [1, 2], [2, 0], [1, 3], [3, 2]]
            .into_iter()
            .enumerate()
            .map(|(i, [a, b])| {
                let points = if i == 1 {
                    vec![vertices[a], middle, vertices[b]]
                } else {
                    vec![vertices[a], vertices[b]]
                };
                CompressedEdge {
                    vertices: (a, b),
                    curve: monstertruck_mesh::PolylineCurve(points),
                }
            })
            .collect();
        let create = |uses: &[(usize, bool)],
                      positions: Vec<Point3>,
                      polygons: &[[usize; 3]]|
         -> Result<_, Box<dyn std::error::Error>> {
            Ok(CompressedFace {
                boundaries: vec![
                    uses.iter()
                        .map(|&(index, orientation)| CompressedEdgeIndex { index, orientation })
                        .collect(),
                ],
                orientation: true,
                surface: Some(PolygonMesh::new(
                    StandardAttributes {
                        positions,
                        ..Default::default()
                    },
                    Faces::from_iter(polygons.iter().copied()),
                )?),
            })
        };
        Ok(CompressedShell {
            vertices: vertices.clone(),
            edges,
            faces: vec![
                create(
                    &[(0, true), (1, true), (2, true)],
                    vec![vertices[0], vertices[1], middle, vertices[2]],
                    &[[0, 1, 2], [0, 2, 3]],
                )?,
                create(
                    &[(3, true), (4, true), (1, false)],
                    vec![vertices[1], vertices[3], vertices[2], middle],
                    &[[0, 1, 3], [1, 2, 3]],
                )?,
            ],
            vertex_stable_ids: None,
            edge_stable_ids: None,
            face_stable_ids: None,
        })
    }

    #[test]
    fn stitched_provenance_tracks_face_reordering() -> Result<(), Box<dyn std::error::Error>> {
        let mut shell = two_triangles()?;
        shell.faces[0].surface = Some(PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    shell.vertices[0],
                    shell.vertices[1],
                    Point3::new(0.5, 0.5, 0.0),
                    shell.vertices[2],
                ],
                ..Default::default()
            },
            Faces::from_iter([[0, 1, 2, 3]]),
        )?);
        let stitched = stitch_compressed_shell_with_provenance(&shell, 1.0e-9)?;
        assert_eq!(stitched.polygon_sources, [1, 1, 0]);
        assert_eq!(stitched.mesh.face_iter().count(), 3);
        Ok(())
    }

    #[test]
    fn shares_native_samples_and_refuses_missing_boundary_segment()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut shell = two_triangles()?;
        let mesh = stitch_compressed_shell(&shell, 1.0e-9)?;
        assert_eq!(mesh.positions().len(), 5);
        assert_eq!(mesh.faces().len(), 4);
        let mut uses = Incidence::default();
        for polygon in mesh.face_iter() {
            add_polygon(&mut uses, polygon);
        }
        assert_eq!(uses[&[1, 4]], [1, 1]);
        assert_eq!(uses[&[2, 4]], [1, 1]);
        shell.faces[1].surface = Some(PolygonMesh::new(
            StandardAttributes {
                positions: shell.vertices[1..].to_vec(),
                ..Default::default()
            },
            Faces::from_iter([[0, 2, 1]]),
        )?);
        assert_eq!(
            stitch_compressed_shell(&shell, 1.0e-9),
            Err(MeshStitchError::BoundaryMismatch(1))
        );
        Ok(())
    }

    #[test]
    fn rejects_a_collinear_face_even_when_its_native_boundary_is_complete()
    -> Result<(), Box<dyn std::error::Error>> {
        let vertices = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];
        let edges = [(0, 1), (1, 2), (2, 0)]
            .into_iter()
            .map(|(a, b)| CompressedEdge {
                vertices: (a, b),
                curve: monstertruck_mesh::PolylineCurve(vec![vertices[a], vertices[b]]),
            })
            .collect();
        let face = CompressedFace {
            boundaries: vec![
                (0..3)
                    .map(|index| CompressedEdgeIndex {
                        index,
                        orientation: true,
                    })
                    .collect(),
            ],
            orientation: true,
            surface: Some(PolygonMesh::new(
                StandardAttributes {
                    positions: vertices.clone(),
                    ..Default::default()
                },
                Faces::from_iter([[0, 1, 2]]),
            )?),
        };
        let shell = CompressedShell {
            vertices,
            edges,
            faces: vec![face],
            vertex_stable_ids: None,
            edge_stable_ids: None,
            face_stable_ids: None,
        };
        assert_eq!(
            stitch_compressed_shell(&shell, 1e-9),
            Err(MeshStitchError::MissingFace(0))
        );
        Ok(())
    }

    #[test]
    fn rejects_disconnected_vertex_link() {
        let faces = Faces::from_iter([[0, 1, 2], [0, 3, 4]]);
        assert!(!manifold_links(&faces));
        let faces = Faces::from_iter([[0, 1, 2], [0, 2, 3]]);
        assert!(manifold_links(&faces));
    }

    #[test]
    fn never_welds_coincident_native_components() -> Result<(), Box<dyn std::error::Error>> {
        let mut shell = two_triangles()?;
        let second = shell.clone();
        let offset = shell.vertices.len();
        let edge_offset = shell.edges.len();
        shell.vertices.extend(second.vertices);
        shell.edges.extend(second.edges.into_iter().map(|mut e| {
            e.vertices = (e.vertices.0 + offset, e.vertices.1 + offset);
            e
        }));
        shell.faces.extend(second.faces.into_iter().map(|mut f| {
            for e in f.boundaries.iter_mut().flatten() {
                e.index += edge_offset;
            }
            f
        }));
        let mesh = stitch_compressed_shell(&shell, 1.0e-9)?;
        assert_eq!(mesh.positions().len(), 10);
        assert_eq!(mesh.faces().len(), 8);
        Ok(())
    }
}
