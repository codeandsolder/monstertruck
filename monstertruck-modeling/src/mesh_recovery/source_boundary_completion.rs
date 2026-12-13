//! Explicit source-supported completion of open polygon boundary cycles.
//!
//! A missing source patch has no original point set to approximate. Use
//! independently observed adjacent carriers to propose a finite patch;
//! keep that hypothesis and its provenance distinct from ordinary recovery.
//! A nearby boundary vertex can subdivide a long incident facet edge and
//! separate crossing projected cycles without coordinate welding.

use super::{
    AnalyticRecoveryError, MeshEvidence, NativeComponentReport, NativeMeshRecovery,
    NativeRecoveryOptions, RecoveredAnalyticMesh, SurfaceCarrier, candidate_mesh::assemble,
    edge_key, input_polygon_from_ids, recover_native_mesh, sample_fit::normal_basis,
};
use crate::{InnerSpace, KERNEL_EPSILON, Point3, Vector3};
use monstertruck_mesh::PolygonMesh;
use monstertruck_planar::{domain as planar, predicates as planar_predicates};
use robust::Coord;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeSet;

mod annular;
mod coverage;
mod remesh;
mod sector;
mod strip;
pub use annular::{
    AnnularCompletionCandidate, AnnularCompletionReport, source_annular_completion_candidates,
};
pub use strip::{
    CompletedStrip, PinchedRimCompletion, PinchedRimOptions, PinchedRimPath,
    StripCompletionCandidate, StripCompletionOptions, source_pinched_rim_completion,
    source_strip_completion_candidate,
};

/// Physical and work limits for explicit boundary completion hypotheses.
#[derive(Clone, Copy, Debug)]
pub struct BoundaryCompletionOptions {
    /// Maximum residual of boundary vertices to an independently fitted carrier.
    pub fit_tolerance: f64,
    /// Maximum change to an observed incident source facet.
    pub max_facet_displacement: f64,
    /// Maximum filled-facet deviation to the proposed carrier.
    pub chord_budget: f64,
    /// Maximum boundary vertices considered in one local proposal.
    pub max_boundary_vertices: usize,
    /// Maximum carrier/chart/topology hypotheses evaluated.
    pub max_trials: usize,
    /// Maximum distinct returned candidate meshes.
    pub max_candidates: usize,
}

/// Provenance of one output candidate polygon.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundaryPolygonOrigin {
    /// Original source polygon (possibly subdivided, with bounded displacement).
    Source(usize),
    /// Newly proposed missing surface on an adjacent fitted carrier.
    Completion,
}

/// Source-local measurements accompanying a missing-surface hypothesis.
#[derive(Clone, Debug)]
pub struct BoundaryCompletionEvidence {
    /// Original directed open boundary vertex IDs, in the recovery evidence.
    pub boundary: Vec<usize>,
    /// Independently observed adjacent region supplying the candidate carrier.
    pub supporting_region: usize,
    /// Inferred infinite surface for the missing patch.
    pub carrier: SurfaceCarrier,
    /// Existing vertex inserted into an observed source edge, if necessary.
    pub insertion: Option<(usize, [usize; 2])>,
    /// Original polygon subdivided during boundary insertion.
    pub subdivided_polygon: Option<usize>,
    /// Bidirectional displacement bound for the subdivided observed facet.
    pub observed_facet_deviation: f64,
    /// Maximum full-polygon deviation of added facets to the inferred carrier.
    pub inferred_carrier_deviation: f64,
    /// Number of source boundary edges remaining after this local transaction.
    pub remaining_boundary_edges: usize,
}

/// One explicit topology hypothesis; the original input remains unchanged.
#[derive(Debug)]
pub struct BoundaryCompletionCandidate {
    mesh: PolygonMesh,
    polygon_origins: Vec<BoundaryPolygonOrigin>,
    evidence: BoundaryCompletionEvidence,
}

impl BoundaryCompletionCandidate {
    /// Candidate geometry, including the unchanged original polygon domains.
    #[must_use = "use the candidate only as an explicit topology hypothesis"]
    pub const fn mesh(&self) -> &PolygonMesh { &self.mesh }

    /// Candidate polygon order to original source provenance.
    #[must_use = "provenance distinguishes observed and inferred faces"]
    pub fn polygon_origins(&self) -> &[BoundaryPolygonOrigin] { &self.polygon_origins }

    /// Local geometric bounds, not a proof of the original missing CAD domain.
    #[must_use = "the local bounds must be accounted for before recovery"]
    pub const fn evidence(&self) -> &BoundaryCompletionEvidence { &self.evidence }

    /// Reserve the local repair allowance before subsequent native recovery.
    ///
    /// For added facets the allowance is relative to the inferred carrier,
    /// not a missing original source point set.
    ///
    /// # Errors
    /// Missing, inconsistent or insufficient source budgets.
    pub fn remaining_recovery_options(
        &self,
        options: &NativeRecoveryOptions,
    ) -> Result<NativeRecoveryOptions, AnalyticRecoveryError> {
        options.reserve_repair_allowance(
            self.evidence
                .observed_facet_deviation
                .max(self.evidence.inferred_carrier_deviation),
        )
    }

    /// Recover this explicit hypothesis; other open cycles may still remain.
    ///
    /// # Errors
    /// Invalid or insufficient budgets, or failed source ingestion.
    pub fn recover_native(
        &self,
        options: &NativeRecoveryOptions,
        observe: impl FnMut(NativeComponentReport<'_>),
    ) -> Result<NativeMeshRecovery, AnalyticRecoveryError> {
        recover_native_mesh(
            &self.mesh,
            &self.remaining_recovery_options(options)?,
            observe,
        )
    }
}

/// Bounded enumeration outcome; no candidate is automatically committed.
#[derive(Debug)]
pub struct BoundaryCompletionReport {
    /// Distinct source-supported alternatives in deterministic trial order.
    pub candidates: Vec<BoundaryCompletionCandidate>,
    /// Number of attempted topology/chart hypotheses.
    pub trials: usize,
    /// A work limit prevented complete enumeration.
    pub limited: bool,
}

struct Source<'a> {
    evidence: &'a MeshEvidence,
    polygons: Vec<&'a [usize]>,
    incidence: &'a super::EdgeIncidence,
    loops: Vec<Vec<usize>>,
}

impl<'a> Source<'a> {
    fn new(evidence: &'a MeshEvidence) -> Option<Self> {
        Self::with_boundary(evidence, |polygons| {
            planar::boundary(polygons.iter().copied())
        })
    }

    fn with_boundary(
        evidence: &'a MeshEvidence,
        boundary: impl FnOnce(&[&[usize]]) -> Option<Vec<Vec<usize>>>,
    ) -> Option<Self> {
        let provenance = &evidence.source.provenance;
        // A geometry-only candidate must not silently collapse an earlier
        // source multiplicity or separated closed-component certificate.
        if evidence.source_planar_support.len() != evidence.source.polygon_count()
            || provenance.original_polygon_ids.len() != provenance.original_polygon_count
            || !provenance.separated_vertices.is_empty()
            || evidence.source.non_manifold_edge_count != 0
            || evidence.source.inconsistent_winding_edge_count != 0
        {
            return None;
        }
        let polygons = (0..evidence.source_planar_support.len())
            .map(|id| evidence.source_polygon_vertices(id))
            .collect::<Option<Vec<_>>>()?;
        let incidence = evidence.source.incidence();
        let loops = boundary(&polygons)?;
        Some(Self {
            evidence,
            polygons,
            incidence,
            loops,
        })
    }

    fn point(&self, id: usize) -> Point3 { self.evidence.source.positions[id] }

    fn edge_polygon(&self, a: usize, b: usize) -> Option<usize> {
        let [(id, forward)] = self.incidence.get(&edge_key(a, b).0)?.as_slice() else {
            return None;
        };
        (*forward == edge_key(a, b).1).then_some(*id)
    }

    fn adjacent_regions(
        &self,
        ring: &[usize],
        recovery: &RecoveredAnalyticMesh,
    ) -> Option<BTreeSet<usize>> {
        planar::edges(ring)
            .map(|(a, b)| {
                recovery
                    .reconciled
                    .partition
                    .region_by_polygon
                    .get(self.edge_polygon(a, b)?)
                    .copied()
            })
            .collect()
    }
}

fn triangulate_oriented(points: &[[f64; 2]], ring: &[usize]) -> Option<Vec<[usize; 3]>> {
    let positive = planar::orientation(points, ring)?;
    let mut ordered = ring.to_vec();
    if !positive {
        ordered.reverse();
    }
    let mut triangles = planar::triangulate(points, &[ordered])?;
    if !positive {
        for tri in &mut triangles {
            tri.swap(1, 2);
        }
    }
    Some(triangles)
}

fn project(points: &[Point3], origin: Point3, normal: Vector3) -> Vec<[f64; 2]> {
    let (u, v) = normal_basis(normal);
    points
        .iter()
        .map(|&p| {
            let d = p - origin;
            [d.dot(u), d.dot(v)]
        })
        .collect()
}

// The two split disks may meet only at their shared existing vertex. Check
// actual projected segment predicates, including overlapping collinear rays.
fn separate_disks(points: &[[f64; 2]], a: &[usize], b: &[usize]) -> bool {
    let coord = |id: usize| {
        let [x, y] = points[id];
        Coord { x, y }
    };
    let clear = planar::edges(a).all(|(i, j)| {
        planar::edges(b).all(|(k, l)| {
            let shared = [i, j].into_iter().find(|&x| x == k || x == l);
            shared.map_or_else(
                || !planar_predicates::intersects(coord(i), coord(j), coord(k), coord(l)),
                |x| {
                    let left = if i == x { j } else { i };
                    let right = if k == x { l } else { k };
                    left != right
                        && !planar_predicates::on_segment(coord(x), coord(left), coord(right))
                        && !planar_predicates::on_segment(coord(x), coord(right), coord(left))
                },
            )
        })
    });
    if !clear {
        return false;
    }
    let inside = |outer: &[usize], other: &[usize]| {
        let mut ring = outer.to_vec();
        if planar::orientation(points, &ring) == Some(false) {
            ring.reverse();
        }
        other.iter().any(|&id| {
            !outer.contains(&id)
                && planar::inside_domain(points, std::slice::from_ref(&ring), points[id])
        })
    };
    !inside(a, b) && !inside(b, a)
}

struct Insertion {
    polygon: usize,
    edge: [usize; 2],
    vertex: usize,
    replacement: Vec<[usize; 3]>,
    bound: f64,
}

fn subdivide_facet(
    source: &Source<'_>,
    edge: [usize; 2],
    vertex: usize,
    limit: f64,
) -> Option<Insertion> {
    let [start, end] = edge;
    let polygon = source.edge_polygon(start, end)?;
    let (replacement, bound) = subdivide_observed_facet(
        &source.evidence.source.positions,
        source.polygons[polygon],
        polygon,
        edge,
        vertex,
        limit,
    )?;
    Some(Insertion {
        polygon,
        edge,
        vertex,
        replacement,
        bound,
    })
}

// Replace one observed edge by two edges through an existing source vertex.
// Both directed distances to the original triangulated facet are bounded
// by the maximum displacement of the affine correspondence.
pub(super) fn subdivide_observed_facet(
    positions: &[Point3],
    ring: &[usize],
    polygon: usize,
    edge: [usize; 2],
    vertex: usize,
    limit: f64,
) -> Option<(Vec<[usize; 3]>, f64)> {
    let [start, end] = edge;
    if ring.contains(&vertex) {
        return None;
    }
    let [pa, pb, pv] = [start, end, vertex].map(|id| positions[id]);
    let ab = pb - pa;
    let parameter = (pv - pa).dot(ab) / ab.magnitude2();
    if !parameter.is_finite() || parameter <= 0.0 || parameter >= 1.0 {
        return None;
    }
    let displacement = super::interval::affine_segment_distance(pa, pb, pv, parameter)?;
    if !displacement.is_finite() || displacement > limit {
        return None;
    }
    let original =
        input_polygon_from_ids(positions, ring.to_vec(), polygon, KERNEL_EPSILON).ok()?;
    // The projected original polygon has a simple native planar domain.
    // Charge its complete residual range if input roundoff is nonzero.
    let points = ring.iter().map(|&id| positions[id]).collect::<Vec<_>>();
    let local = (0..ring.len()).collect::<Vec<_>>();
    let projection = project(&points, original.origin, original.normal);
    let mut replacement = triangulate_oriented(&projection, &local)?
        .into_iter()
        .map(|tri| tri.map(|id| ring[id]))
        .collect::<Vec<_>>();
    let index = replacement
        .iter()
        .position(|tri| planar::edges(tri).any(|e| e == (start, end)))?;
    let triangle = replacement.swap_remove(index);
    let opposite = *triangle.iter().find(|&&id| id != start && id != end)?;
    for child in [[start, vertex, opposite], [vertex, end, opposite]] {
        let [first, second, third] = child.map(|id| positions[id]);
        if (second - first)
            .cross(third - first)
            .dot(original.normal)
            .partial_cmp(&0.0)
            != Some(std::cmp::Ordering::Greater)
        {
            return None;
        }
        replacement.push(child);
    }
    let (lo, hi) = points
        .iter()
        .map(|&first| (first - original.origin).dot(original.normal))
        .fold((0.0_f64, 0.0_f64), |(lo, hi), h| (lo.min(h), hi.max(h)));
    let scale = points
        .iter()
        .chain([&pv])
        .flat_map(|first| [first.x, first.y, first.z])
        .map(f64::abs)
        .fold(1.0_f64, f64::max);
    let bound = (128.0 * f64::EPSILON)
        .mul_add(scale, displacement + hi - lo)
        .next_up();
    (bound.is_finite() && bound <= limit).then_some((replacement, bound))
}

// A vertex insertion replaces one directed edge by two edges incident to
// an already observed boundary vertex. The resulting two directed cycles
// have no new coordinate and must both be legitimate finite disks.
fn split_cycles(ring: &[usize], edge_index: usize, vertex: usize) -> Option<Vec<Vec<usize>>> {
    let ordered = ring[edge_index..]
        .iter()
        .chain(&ring[..edge_index])
        .copied()
        .collect::<Vec<_>>();
    let j = ordered.iter().position(|&id| id == vertex)?;
    if j < 3 || j + 1 >= ordered.len() {
        return None;
    }
    let first = std::iter::once(ordered[0])
        .chain(ordered[j..].iter().copied())
        .collect::<Vec<_>>();
    let second = ordered[1..=j].to_vec();
    Some(vec![first, second])
}

fn chart_normals(
    source: &Source<'_>,
    ring: &[usize],
    carrier: SurfaceCarrier,
    tolerance: f64,
) -> Option<Vec<Vector3>> {
    let normals = ring
        .iter()
        .map(|&id| {
            let (normal, residual) = carrier.signed_constraint(source.point(id))?;
            let length = normal.magnitude();
            (residual.is_finite()
                && residual.abs() <= tolerance
                && length.is_finite()
                && length > 0.0)
                .then(|| normal / length)
        })
        .collect::<Option<Vec<_>>>()?;
    let average = normals
        .iter()
        .copied()
        .fold(Vector3::new(0.0, 0.0, 0.0), |sum, n| sum + n);
    let length = average.magnitude();
    let mut candidates = Vec::new();
    if length.is_finite() && length > 0.0 {
        candidates.push(average / length);
    }
    // A wide curved boundary need not have an average normal which is
    // suitable for its projected domain. Try actual observed normals too.
    candidates.extend(normals.iter().copied());
    candidates.retain(|&normal| normals.iter().all(|n| n.dot(normal) > 0.0));
    Some(candidates)
}

// Reject positive-area overlap with retained facets supported by the same
// carrier on this observed chart side. This rules out filling over an
// already present planar or curved patch (including an open sheet's rim).
// It is not a global collision test against unrelated surfaces.
fn overlaps_observed(
    source: &Source<'_>,
    fills: &[[usize; 3]],
    projected: &[[f64; 2]],
    carrier: SurfaceCarrier,
    normal: Vector3,
    tolerance: f64,
    replaced: Option<usize>,
) -> bool {
    let fits = source
        .evidence
        .source
        .positions
        .iter()
        .map(|&p| {
            carrier
                .signed_constraint(p)
                .is_some_and(|(n, r)| r.abs() <= tolerance && n.dot(normal) > 0.0)
        })
        .collect::<Vec<_>>();
    let coord = |id: usize| {
        let [x, y] = projected[id];
        Coord { x, y }
    };
    let triangles = fills.iter().map(|t| t.map(coord)).collect::<Vec<_>>();
    let mut lower = [f64::INFINITY; 2];
    let mut upper = [f64::NEG_INFINITY; 2];
    for id in fills.iter().flatten() {
        for axis in 0..2 {
            lower[axis] = lower[axis].min(projected[*id][axis]);
            upper[axis] = upper[axis].max(projected[*id][axis]);
        }
    }
    source.polygons.iter().enumerate().any(|(id, ring)| {
        if replaced == Some(id) || !ring.iter().all(|&v| fits[v]) {
            return false;
        }
        if (0..2).any(|axis| {
            ring.iter().all(|&v| projected[v][axis] <= lower[axis])
                || ring.iter().all(|&v| projected[v][axis] >= upper[axis])
        }) {
            return false;
        }
        let Some(existing) = triangulate_oriented(projected, ring) else {
            return true;
        };
        existing.iter().any(|t| {
            let other = t.map(coord);
            triangles
                .iter()
                .any(|&a| planar_predicates::triangle_interiors_overlap(a, other))
        })
    })
}

fn fill_cycles(
    source: &Source<'_>,
    loops: &[Vec<usize>],
    normal: Vector3,
    carrier: SurfaceCarrier,
    insertion: Option<&Insertion>,
    options: BoundaryCompletionOptions,
) -> Option<(Vec<[usize; 3]>, f64)> {
    let origin = source.point(*loops.first()?.first()?);
    let projection = project(&source.evidence.source.positions, origin, normal);
    if let [a, b] = loops
        && !separate_disks(&projection, a, b)
    {
        return None;
    }
    let mut triangles = Vec::new();
    let mut bound = 0.0_f64;
    for ring in loops {
        let reversed = ring.iter().rev().copied().collect::<Vec<_>>();
        for triangle in triangulate_oriented(&projection, &reversed)? {
            let points = triangle.map(|id| source.point(id));
            let measured = carrier.measure_filled_polygon(&points, options.chord_budget)?;
            if measured > options.chord_budget {
                return None;
            }
            input_polygon_from_ids(
                &source.evidence.source.positions,
                triangle.to_vec(),
                0,
                KERNEL_EPSILON,
            )
            .ok()?;
            bound = bound.max(measured);
            triangles.push(triangle);
        }
    }
    if overlaps_observed(
        source,
        &triangles,
        &projection,
        carrier,
        normal,
        options.fit_tolerance,
        insertion.map(|i| i.polygon),
    ) {
        return None;
    }
    Some((triangles, bound))
}

// The local replacement must preserve one connected incident polygon fan
// at every affected vertex, rather than merely balancing edge counts.
pub(super) fn manifold_links<T>(faces: &[(Vec<usize>, T)], affected: &FxHashSet<usize>) -> bool {
    let mut links = FxHashMap::<usize, FxHashMap<usize, Vec<usize>>>::default();
    for (face, _) in faces {
        for (i, &id) in face.iter().enumerate() {
            if !affected.contains(&id) {
                continue;
            }
            let a = face[(i + face.len() - 1) % face.len()];
            let b = face[(i + 1) % face.len()];
            let link = links.entry(id).or_default();
            link.entry(a).or_default().push(b);
            link.entry(b).or_default().push(a);
        }
    }
    links.values().all(|link| {
        let Some(&start) = link.keys().next() else {
            return false;
        };
        let ends = link.values().filter(|n| n.len() == 1).count();
        if !matches!(ends, 0 | 2) || link.values().any(|n| n.is_empty() || n.len() > 2) {
            return false;
        }
        let mut seen = FxHashSet::default();
        let mut queue = vec![start];
        while let Some(id) = queue.pop() {
            if seen.insert(id) {
                queue.extend(link[&id].iter().copied());
            }
        }
        seen.len() == link.len()
    })
}

fn candidate(
    source: &Source<'_>,
    loop_id: usize,
    region: usize,
    carrier: SurfaceCarrier,
    insertion: Option<&Insertion>,
    fills: &[[usize; 3]],
    bound: f64,
) -> Option<BoundaryCompletionCandidate> {
    use BoundaryPolygonOrigin::{Completion, Source as Original};
    let mut faces = Vec::with_capacity(source.polygons.len() + fills.len());
    let mut affected = FxHashSet::default();
    for (id, &polygon) in source.polygons.iter().enumerate() {
        let original = Original(
            *source
                .evidence
                .source
                .provenance
                .original_polygon_ids
                .get(id)?,
        );
        if let Some(insert) = insertion.filter(|i| i.polygon == id) {
            for triangle in &insert.replacement {
                affected.extend(triangle);
                faces.push((triangle.to_vec(), original));
            }
        } else {
            faces.push((polygon.to_vec(), original));
        }
    }
    for triangle in fills {
        affected.extend(triangle);
        faces.push((triangle.to_vec(), Completion));
    }
    let remaining = planar::boundary(faces.iter().map(|(p, _)| p.as_slice()))?;
    let expected = source
        .loops
        .iter()
        .enumerate()
        .filter(|(id, _)| *id != loop_id)
        .map(|(_, r)| r.clone())
        .collect::<Vec<_>>();
    // Compare directed edges rather than arbitrary cyclic starting indices.
    let edges = |loops: &[Vec<usize>]| {
        loops
            .iter()
            .flat_map(|r| planar::edges(r))
            .collect::<BTreeSet<_>>()
    };
    if edges(&remaining) != edges(&expected) || !manifold_links(&faces, &affected) {
        return None;
    }
    let (mesh, polygon_origins) = assemble(&source.evidence.source.positions, faces);
    Some(BoundaryCompletionCandidate {
        mesh,
        polygon_origins,
        evidence: BoundaryCompletionEvidence {
            boundary: source.loops[loop_id].clone(),
            supporting_region: region,
            carrier,
            insertion: insertion.map(|i| (i.vertex, i.edge)),
            subdivided_polygon: insertion
                .map(|i| source.evidence.source.provenance.original_polygon_ids[i.polygon]),
            observed_facet_deviation: insertion.map_or(0.0, |i| i.bound),
            inferred_carrier_deviation: bound,
            remaining_boundary_edges: edges(&remaining).len(),
        },
    })
}

type CandidateKey = (Option<(usize, [usize; 2])>, Vec<[usize; 3]>);

struct Search<'a> {
    source: Source<'a>,
    options: BoundaryCompletionOptions,
    report: BoundaryCompletionReport,
    seen: FxHashSet<CandidateKey>,
}

impl Search<'_> {
    const fn exhausted(&mut self) -> bool {
        if self.report.trials >= self.options.max_trials
            || self.report.candidates.len() >= self.options.max_candidates
        {
            self.report.limited = true;
            true
        } else {
            false
        }
    }

    fn try_charts(
        &mut self,
        loop_id: usize,
        region: usize,
        carrier: SurfaceCarrier,
        loops: &[Vec<usize>],
        insertion: Option<&Insertion>,
        normals: &[Vector3],
    ) {
        for &normal in normals {
            if self.exhausted() {
                return;
            }
            self.report.trials += 1;
            let Some((mut fills, bound)) = fill_cycles(
                &self.source,
                loops,
                normal,
                carrier,
                insertion,
                self.options,
            ) else {
                continue;
            };
            for tri in &mut fills {
                let index = (0..3).min_by_key(|&i| tri[i]).unwrap_or(0);
                tri.rotate_left(index);
            }
            fills.sort_unstable();
            let key = (insertion.map(|i| (i.vertex, i.edge)), fills);
            if self.seen.contains(&key) {
                continue;
            }
            let Some(candidate) = candidate(
                &self.source,
                loop_id,
                region,
                carrier,
                insertion,
                &key.1,
                bound,
            ) else {
                continue;
            };
            self.seen.insert(key);
            self.report.candidates.push(candidate);
        }
    }

    fn run(&mut self, recovery: &RecoveredAnalyticMesh) {
        for loop_id in 0..self.source.loops.len() {
            if self.exhausted() {
                break;
            }
            let ring = self.source.loops[loop_id].clone();
            if ring.len() > self.options.max_boundary_vertices {
                self.report.limited = true;
                continue;
            }
            let Some(regions) = self.source.adjacent_regions(&ring, recovery) else {
                continue;
            };
            for region in regions {
                let Some(carrier) = recovery
                    .reconciled
                    .partition
                    .carriers
                    .get(region)
                    .copied()
                    .flatten()
                else {
                    continue;
                };
                let Some(normals) =
                    chart_normals(&self.source, &ring, carrier, self.options.fit_tolerance)
                else {
                    continue;
                };
                self.try_charts(
                    loop_id,
                    region,
                    carrier,
                    std::slice::from_ref(&ring),
                    None,
                    &normals,
                );
                for (i, edge) in planar::edges(&ring).enumerate() {
                    for &vertex in &ring {
                        if self.exhausted() {
                            return;
                        }
                        let Some(loops) = split_cycles(&ring, i, vertex) else {
                            continue;
                        };
                        let Some(insertion) = subdivide_facet(
                            &self.source,
                            edge.into(),
                            vertex,
                            self.options.max_facet_displacement,
                        ) else {
                            continue;
                        };
                        self.try_charts(
                            loop_id,
                            region,
                            carrier,
                            &loops,
                            Some(&insertion),
                            &normals,
                        );
                    }
                }
            }
        }
    }
}

fn validate_options(options: BoundaryCompletionOptions) -> Result<(), AnalyticRecoveryError> {
    if ![
        options.fit_tolerance,
        options.max_facet_displacement,
        options.chord_budget,
    ]
    .into_iter()
    .all(|v| v.is_finite() && v >= 0.0)
        || options.chord_budget <= 0.0
        || options.max_boundary_vertices < 3
        || options.max_trials == 0
        || options.max_candidates == 0
    {
        return Err(AnalyticRecoveryError::InvalidOptions);
    }
    Ok(())
}

/// Enumerate local missing-surface hypotheses from adjacent analytic evidence.
///
/// A successful candidate closes one source cycle, optionally subdividing
/// an observed facet at a nearby existing boundary vertex. Other loops
/// remain available for independent completion. This is deliberately not
/// automatic hole filling, nor a global self-intersection/material proof.
///
/// # Errors
/// Invalid physical/work limits.
pub fn source_boundary_completion_candidates(
    recovery: &RecoveredAnalyticMesh,
    options: BoundaryCompletionOptions,
) -> Result<BoundaryCompletionReport, AnalyticRecoveryError> {
    validate_options(options)?;
    let report = BoundaryCompletionReport {
        candidates: Vec::new(),
        trials: 0,
        limited: false,
    };
    let Some(source) = Source::new(&recovery.evidence) else {
        return Ok(report);
    };
    let mut search = Search {
        source,
        options,
        report,
        seen: FxHashSet::default(),
    };
    search.run(recovery);
    Ok(search.report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::{
        AnalyticRecoveryOptions, EvidenceOptions, PlanarRecoveryOptions, analyze_mesh_evidence,
        recover_analytic_mesh, recover_planar_mesh,
    };
    use monstertruck_mesh::{Faces, StandardAttributes};
    use monstertruck_topology::shell::ShellCondition;

    fn mesh(positions: Vec<Point3>, faces: Vec<Vec<usize>>) -> PolygonMesh {
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    const fn options() -> BoundaryCompletionOptions {
        BoundaryCompletionOptions {
            fit_tolerance: 1e-7,
            max_facet_displacement: 0.06,
            chord_budget: 0.15,
            max_boundary_vertices: 64,
            max_trials: 1024,
            max_candidates: 16,
        }
    }

    fn frame() -> PolygonMesh {
        let points = [
            [-2., -2., 0.],
            [2., -2., 0.],
            [2., 2., 0.],
            [-2., 2., 0.],
            [-1., -1., 0.],
            [1., -1., 0.],
            [1., 1., 0.],
            [-1., 1., 0.],
        ]
        .into_iter()
        .map(|[x, y, z]| Point3::new(x, y, z))
        .collect();
        let faces = (0..4)
            .map(|i| vec![i, (i + 1) % 4, (i + 1) % 4 + 4, i + 4])
            .collect();
        mesh(points, faces)
    }

    #[test]
    fn only_missing_planar_disk_is_completed_not_observed_annulus()
    -> Result<(), Box<dyn std::error::Error>> {
        let input = frame();
        let analytic = recover_analytic_mesh(&input, &AnalyticRecoveryOptions::default())?;
        let report = source_boundary_completion_candidates(&analytic, options())?;
        assert!(!report.limited);
        assert!(!report.candidates.is_empty());
        for candidate in report.candidates {
            assert_eq!(candidate.evidence().remaining_boundary_edges, 4);
            assert!(candidate.evidence().boundary.iter().all(|&id| {
                let p = analytic.evidence.source.positions[id];
                p.x.abs() <= 1.0 && p.y.abs() <= 1.0
            }));
            assert_eq!(
                candidate
                    .polygon_origins()
                    .iter()
                    .filter(|p| matches!(p, BoundaryPolygonOrigin::Completion))
                    .count(),
                2
            );
            assert_eq!(
                candidate
                    .polygon_origins()
                    .iter()
                    .filter(|p| matches!(p, BoundaryPolygonOrigin::Source(_)))
                    .count(),
                4
            );
            let planar = recover_planar_mesh(candidate.mesh(), PlanarRecoveryOptions::default())?;
            assert_eq!(planar.shell.len(), 1);
            assert_eq!(planar.shell.shell_condition(), ShellCondition::Oriented);
        }
        Ok(())
    }

    #[test]
    fn work_limit_is_explicit() -> Result<(), Box<dyn std::error::Error>> {
        let input = frame();
        let analytic = recover_analytic_mesh(&input, &AnalyticRecoveryOptions::default())?;
        let report = source_boundary_completion_candidates(
            &analytic,
            BoundaryCompletionOptions {
                max_boundary_vertices: 3,
                ..options()
            },
        )?;
        assert!(report.limited);
        assert!(report.candidates.is_empty());
        Ok(())
    }

    fn crossing_domain_fixture() -> (PolygonMesh, Vec<Point3>, usize) {
        let parameters: [(f64, f64); 7] = [
            (0.44, 0.0),
            (0.46, 0.0),
            (0.06, 1.0),
            (-0.46, 0.2),
            (-0.18, 0.2),
            (0.1, 0.2),
            (0.39, 0.2),
        ];
        let mut points = parameters
            .iter()
            .map(|&(angle, z)| Point3::new(angle.cos(), angle.sin(), z))
            .collect::<Vec<_>>();
        let count = points.len();
        // One distinct exterior vertex per boundary edge. Unlike a fan to
        // a common center, the third vertex of the split facet is not
        // already incident to the inserted source vertex.
        points.extend(
            parameters
                .iter()
                .map(|&(angle, z)| Point3::new(1.6 * angle.cos(), 1.6 * angle.sin(), z - 0.3)),
        );
        let mut faces = Vec::new();
        for i in 0..count {
            let j = (i + 1) % count;
            faces.push(vec![i, j, count + i]);
            faces.push(vec![j, count + j, count + i]);
        }
        (mesh(points.clone(), faces), points, count)
    }

    #[test]
    fn near_vertex_splits_crossing_curved_domain_without_welding()
    -> Result<(), Box<dyn std::error::Error>> {
        let (input, points, count) = crossing_domain_fixture();
        let evidence = analyze_mesh_evidence(&input, EvidenceOptions::default())?;
        let source = Source::new(&evidence).ok_or("source")?;
        let ids = points[..count]
            .iter()
            .map(|p| {
                evidence
                    .source
                    .positions
                    .iter()
                    .position(|q| q == p)
                    .ok_or("vertex")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let ring_id = source
            .loops
            .iter()
            .position(|r| r.contains(&ids[0]))
            .ok_or("ring")?;
        let ring = &source.loops[ring_id];
        let index = planar::edges(ring)
            .position(|p| p == (ids[1], ids[2]))
            .ok_or("edge")?;
        let carrier = SurfaceCarrier::LinearRevolution {
            origin: Point3::new(0., 0., 0.),
            axis: Vector3::unit_z(),
            radius_at_origin: 1.0,
            slope: 0.0,
        };
        let direction = Vector3::unit_x();
        assert!(
            fill_cycles(
                &source,
                std::slice::from_ref(ring),
                direction,
                carrier,
                None,
                options()
            )
            .is_none()
        );
        let insertion = subdivide_facet(
            &source,
            [ids[1], ids[2]],
            ids[6],
            options().max_facet_displacement,
        )
        .ok_or("insertion")?;
        assert!(insertion.bound > 0.0 && insertion.bound < options().max_facet_displacement);
        assert!(
            subdivide_facet(&source, [ids[1], ids[2]], ids[6], insertion.bound * 0.5).is_none()
        );
        let loops = split_cycles(ring, index, ids[6]).ok_or("split")?;
        let (fills, bound) = fill_cycles(
            &source,
            &loops,
            direction,
            carrier,
            Some(&insertion),
            options(),
        )
        .ok_or("fill")?;
        assert_eq!(fills.len(), 4);
        let result = candidate(
            &source,
            ring_id,
            0,
            carrier,
            Some(&insertion),
            &fills,
            bound,
        )
        .ok_or("candidate")?;
        assert_eq!(result.evidence().remaining_boundary_edges, 7);
        assert_eq!(
            result
                .polygon_origins()
                .iter()
                .filter(|p| matches!(p, BoundaryPolygonOrigin::Completion))
                .count(),
            4
        );
        let split_origin =
            BoundaryPolygonOrigin::Source(result.evidence().subdivided_polygon.ok_or("source ID")?);
        assert_eq!(
            result
                .polygon_origins()
                .iter()
                .filter(|&&p| p == split_origin)
                .count(),
            2
        );
        Ok(())
    }
}
