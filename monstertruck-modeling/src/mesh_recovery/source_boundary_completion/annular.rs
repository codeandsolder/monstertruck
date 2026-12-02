//! Recover a planar annular domain whose independent circular rims were
//! tessellated incompatibly. Preserve both radii, even when the intervening
//! planar region is much thinner than a source chord's sagitta.
use super::{
    BoundaryCompletionOptions, BoundaryPolygonOrigin, Source, manifold_links, project,
    triangulate_oriented,
};
use crate::{
    InnerSpace, KERNEL_EPSILON, Point3, Vector3,
    mesh_recovery::{
        AnalyticRecoveryError, ContactCircleEvidence, MeshCarrierEvidence, NativeRecoveryOptions,
        RecoveredAnalyticMesh, SurfaceCarrier, candidate_mesh::assemble, edge_key,
        evidence::measure_path_curves, input_polygon_from_ids, sample_fit::normal_basis,
    },
};
use monstertruck_mesh::PolygonMesh;
use monstertruck_planar::{domain as planar, predicates as planar_predicates};
use rustc_hash::FxHashSet;
use std::collections::{BTreeMap, BTreeSet};

/// Explicit replacement of an incompletely sampled planar annulus.
#[derive(Debug)]
pub struct AnnularCompletionCandidate {
    /// Candidate, with unchanged source positions wherever retained.
    mesh: PolygonMesh,
    /// Original polygon index for retained/subdivided facets; completion
    /// identifies the inferred planar domain.
    polygon_origins: Vec<BoundaryPolygonOrigin>,
    /// Original source polygons replaced by the planar domain.
    replaced_planar_polygons: Vec<usize>,
    /// Independently measured inner and outer source circles.
    rims: [ContactCircleEvidence; 2],
    /// Maximum bidirectional change to retained, subdivided facets.
    subdivision_deviation: f64,
    /// One-way distance bound from observed planar facets to the new domain.
    /// The missing part of the domain is inferred, not observed.
    observed_planar_deviation: f64,
    /// Count of remaining open source edges after the transaction.
    remaining_boundary_edges: usize,
}

impl AnnularCompletionCandidate {
    /// Read the candidate mesh.
    #[must_use = "candidate evidence must be inspected"]
    pub const fn mesh(&self) -> &PolygonMesh { &self.mesh }

    /// Read the candidate polygon origins.
    #[must_use = "candidate evidence must be inspected"]
    pub fn polygon_origins(&self) -> &[BoundaryPolygonOrigin] { &self.polygon_origins }

    /// Read the candidate replaced planar polygons.
    #[must_use = "candidate evidence must be inspected"]
    pub fn replaced_planar_polygons(&self) -> &[usize] { &self.replaced_planar_polygons }

    /// Read the candidate rims.
    #[must_use = "candidate evidence must be inspected"]
    pub const fn rims(&self) -> &[ContactCircleEvidence; 2] { &self.rims }

    /// Read the candidate subdivision deviation.
    #[must_use = "candidate evidence must be inspected"]
    pub const fn subdivision_deviation(&self) -> f64 { self.subdivision_deviation }

    /// Read the candidate observed planar deviation.
    #[must_use = "candidate evidence must be inspected"]
    pub const fn observed_planar_deviation(&self) -> f64 { self.observed_planar_deviation }

    /// Read the candidate remaining boundary edges.
    #[must_use = "candidate evidence must be inspected"]
    pub const fn remaining_boundary_edges(&self) -> usize { self.remaining_boundary_edges }

    /// Reserve local source change before applying ordinary native recovery.
    /// # Errors
    /// Missing or insufficient declared source allowance.
    pub fn remaining_recovery_options(
        &self,
        options: &NativeRecoveryOptions,
    ) -> Result<NativeRecoveryOptions, AnalyticRecoveryError> {
        options.reserve_repair_allowance(
            self.subdivision_deviation
                .max(self.observed_planar_deviation),
        )
    }
}

/// Bounded enumeration of planar annulus hypotheses.
#[derive(Debug, Default)]
pub struct AnnularCompletionReport {
    /// Distinct source-supported replacement hypotheses.
    pub candidates: Vec<AnnularCompletionCandidate>,
    /// Enumeration stopped at the trial or candidate limit.
    pub limited: bool,
}

type EdgeCuts = BTreeMap<[usize; 2], Vec<usize>>;

struct Frame {
    origin: Point3,
    normal: Vector3,
    u: Vector3,
    v: Vector3,
}

impl Frame {
    fn new(origin: Point3, normal: Vector3) -> Self {
        let (u, v) = normal_basis(normal);
        Self {
            origin,
            normal,
            u,
            v,
        }
    }
    fn uv(&self, p: Point3) -> [f64; 2] {
        let d = p - self.origin;
        [d.dot(self.u), d.dot(self.v)]
    }
    fn height(&self, p: Point3) -> f64 { (p - self.origin).dot(self.normal).abs() }
}

fn radius([x, y]: [f64; 2]) -> f64 { x.hypot(y) }

fn segment_radius(a: [f64; 2], b: [f64; 2]) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let norm = d[0].mul_add(d[0], d[1] * d[1]);
    if norm <= 0.0 {
        return radius(a);
    }
    let t = (-(a[0].mul_add(d[0], a[1] * d[1])) / norm).clamp(0.0, 1.0);
    radius([d[0].mul_add(t, a[0]), d[1].mul_add(t, a[1])])
}

fn radial_range(points: &[[f64; 2]], ring: &[usize]) -> Option<[f64; 2]> {
    let upper = ring
        .iter()
        .map(|&id| radius(points[id]))
        .fold(0.0_f64, f64::max);
    let mut lower = f64::INFINITY;
    // The projected polygon is a simple triangulated facet. Origin inside
    // implies zero minimum; otherwise a nearest point lies on an edge.
    let mut oriented = ring.to_vec();
    if !planar::orientation(points, &oriented)? {
        oriented.reverse();
    }
    if planar::inside_domain(points, std::slice::from_ref(&oriented), [0.0, 0.0]) {
        lower = 0.0;
    } else {
        for (a, b) in planar::edges(ring) {
            lower = lower.min(segment_radius(points[a], points[b]));
        }
    }
    (lower.is_finite() && upper.is_finite()).then_some([lower, upper])
}

fn loops_edges(loops: &[Vec<usize>]) -> BTreeSet<(usize, usize)> {
    loops.iter().flat_map(|r| planar::edges(r)).collect()
}

struct Domain<'a> {
    source: &'a Source<'a>,
    removed: Vec<usize>,
    rims: [Vec<usize>; 2],
    circles: [ContactCircleEvidence; 2],
    frame: Frame,
    unaffected: Vec<Vec<usize>>,
}

impl<'a> Domain<'a> {
    fn new(
        source: &'a Source<'a>,
        recovery: &RecoveredAnalyticMesh,
        region: usize,
        options: BoundaryCompletionOptions,
    ) -> Option<Self> {
        let partition = &recovery.reconciled.partition;
        let plane = partition.carriers.get(region).copied().flatten()?;
        let SurfaceCarrier::Plane { origin, normal } = plane else {
            return None;
        };
        let removed = (0..source.polygons.len())
            .filter(|&id| partition.region_by_polygon[id] == region)
            .collect::<Vec<_>>();
        let first = *removed.first()?;
        let oriented = input_polygon_from_ids(
            &source.evidence.positions,
            source.polygons[first].to_vec(),
            first,
            KERNEL_EPSILON,
        )
        .ok()?;
        let normal = if oriented.normal.dot(normal) > 0.0 {
            normal
        } else {
            -normal
        };
        let unaffected = source
            .loops
            .iter()
            .filter(|ring| {
                !planar::edges(ring).any(|(a, b)| {
                    source
                        .edge_polygon(a, b)
                        .is_some_and(|id| partition.region_by_polygon[id] == region)
                })
            })
            .cloned()
            .collect::<Vec<_>>();
        if unaffected.len() == source.loops.len() {
            return None;
        }
        let remaining = planar::boundary(
            source
                .polygons
                .iter()
                .enumerate()
                .filter(|(id, _)| removed.binary_search(id).is_err())
                .map(|(_, r)| *r),
        )?;
        let outside = loops_edges(&unaffected);
        let mut rims = remaining
            .into_iter()
            .filter(|ring| !planar::edges(ring).all(|e| outside.contains(&e)))
            .collect::<Vec<_>>();
        if rims.len() != 2 || rims.iter().any(|r| r.len() > options.max_boundary_vertices) {
            return None;
        }
        let mut measured = [
            measure_rim(source, partition, plane, &removed, &rims[0], options)?,
            measure_rim(source, partition, plane, &removed, &rims[1], options)?,
        ];
        if measured[0].radius > measured[1].radius {
            measured.swap(0, 1);
            rims.swap(0, 1);
        }
        let circles = measured;
        let center = circles[0].center;
        if (center - circles[1].center).magnitude() > options.fit_tolerance
            || circles[1].radius - circles[0].radius <= 2.0 * options.fit_tolerance
        {
            return None;
        }
        let frame = Frame::new(center - normal * (center - origin).dot(normal), normal);
        Some(Self {
            source,
            removed,
            rims: rims.try_into().ok()?,
            circles,
            frame,
            unaffected,
        })
    }
}

fn measure_rim(
    source: &Source<'_>,
    partition: &crate::mesh_recovery::SurfaceRegionPartition,
    plane: SurfaceCarrier,
    removed: &[usize],
    rim: &[usize],
    options: BoundaryCompletionOptions,
) -> Option<ContactCircleEvidence> {
    let ids = rim
        .iter()
        .copied()
        .chain(rim.first().copied())
        .collect::<Vec<_>>();
    let curves = measure_path_curves(&source.evidence.positions, &ids)?;
    let circle = curves.circle?;
    let limit = options.fit_tolerance;
    if circle.max_plane_residual > limit
        || circle.max_vertex_radial_residual > limit
        || circle.max_chord_radial_residual > options.chord_budget
        || circle.zero_angular_steps != 0
        || (circle.signed_sweep_radians.abs() - std::f64::consts::TAU).abs() > limit / circle.radius
        || (circle.unsigned_sweep_radians - circle.signed_sweep_radians.abs()).abs()
            > limit / circle.radius
        || plane.measure(&curves).circle?.upper_bound > limit
    {
        return None;
    }
    // Every rim edge must have a retained, independently fitted
    // nonplanar owner that contains the entire circle.
    for (a, b) in planar::edges(rim) {
        let uses = source.incidence.get(&edge_key(a, b).0)?;
        let (id, _) = uses.iter().find(|(id, forward)| {
            removed.binary_search(id).is_err() && *forward == edge_key(a, b).1
        })?;
        let carrier = partition.carriers[partition.region_by_polygon[*id]]?;
        if matches!(carrier, SurfaceCarrier::Plane { .. })
            || carrier.measure(&curves).circle?.upper_bound > limit
        {
            return None;
        }
    }
    Some(circle)
}

// Subdivide only as required for actual projected separation. New points
// lie on the independently observed outer circle, not a welded common rim.
fn refine_outer(
    domain: &Domain<'_>,
    positions: &mut Vec<Point3>,
    limit: usize,
) -> Option<(Vec<usize>, EdgeCuts)> {
    let frame = &domain.frame;
    let inner_max = domain.rims[0]
        .iter()
        .map(|&id| radius(frame.uv(positions[id])))
        .fold(0.0_f64, f64::max);
    let circle = domain.circles[1];
    let (u, v) = normal_basis(circle.normal);
    let mut ring = Vec::new();
    let mut cuts = EdgeCuts::new();
    for (a, b) in planar::edges(&domain.rims[1]) {
        ring.push(a);
        let angle = |p: Point3| {
            let d = p - circle.center;
            d.dot(v).atan2(d.dot(u))
        };
        let start = angle(positions[a]);
        let finish = angle(positions[b]);
        let delta = (finish - start).sin().atan2((finish - start).cos());
        if !delta.is_finite() || delta.abs() >= std::f64::consts::PI {
            return None;
        }
        let mut segments = 1usize;
        loop {
            let mut last = positions[a];
            let mut samples = Vec::new();
            for i in 1..segments {
                let t = crate::usize_to_f64(i) / crate::usize_to_f64(segments);
                let theta = delta.mul_add(t, start);
                let p = circle.center + (u * theta.cos() + v * theta.sin()) * circle.radius;
                samples.push(p);
            }
            let clear = samples.iter().copied().chain([positions[b]]).all(|p| {
                let r = segment_radius(frame.uv(last), frame.uv(p));
                last = p;
                r > inner_max
            });
            if clear {
                let ids = samples
                    .into_iter()
                    .map(|p| {
                        let id = positions.len();
                        positions.push(p);
                        id
                    })
                    .collect::<Vec<_>>();
                ring.extend(&ids);
                if !ids.is_empty() {
                    cuts.insert([a, b], ids);
                }
                break;
            }
            segments = segments.checked_mul(2)?;
            if segments > limit || ring.len().checked_add(segments)? > limit {
                return None;
            }
        }
        if ring.len() > limit {
            return None;
        }
    }
    Some((ring, cuts))
}

type Facets = Vec<(Vec<usize>, BoundaryPolygonOrigin)>;

// Split only original triangle edges. A previously split edge cannot
// remove another original edge, so sequential fans handle any number of
// subdivided sides without adding an off-carrier interior sample. Replacing
// every inserted vertex by its corresponding original chord point yields
// the same subdivision of the original triangle, hence a piecewise affine
// map with both directed distance bounds given by the largest displacement.
fn split_triangle(
    positions: &[Point3],
    triangle: [usize; 3],
    cuts: &EdgeCuts,
    normal: Vector3,
) -> Option<(Vec<[usize; 3]>, f64)> {
    let mut children = vec![triangle];
    let mut maximum = 0.0_f64;
    for (a, b) in planar::edges(&triangle) {
        let Some(new) = cuts.get(&[a, b]) else {
            continue;
        };
        let index = children
            .iter()
            .position(|t| planar::edges(t).any(|e| e == (a, b)))?;
        let old = children.swap_remove(index);
        let opposite = *old.iter().find(|&&id| id != a && id != b)?;
        let ab = positions[b] - positions[a];
        let mut previous = 0.0;
        for &p in new {
            let t = (positions[p] - positions[a]).dot(ab) / ab.magnitude2();
            if !(previous < t && t < 1.0) {
                return None;
            }
            previous = t;
            maximum = maximum.max((positions[p] - (positions[a] + ab * t)).magnitude());
        }
        let chain = std::iter::once(a)
            .chain(new.iter().copied())
            .chain([b])
            .collect::<Vec<_>>();
        children.extend(chain.windows(2).map(|p| [p[0], p[1], opposite]));
    }
    if children.iter().any(|t| {
        let [a, b, c] = t.map(|id| positions[id]);
        (b - a).cross(c - a).dot(normal) <= 0.0
    }) {
        return None;
    }
    Some((children, maximum))
}

fn add_subdivisions(
    domain: &Domain<'_>,
    positions: &[Point3],
    cuts: &EdgeCuts,
) -> Option<(Facets, f64)> {
    let mut result = Vec::new();
    let mut maximum = 0.0_f64;
    let evidence = domain.source.evidence;
    for (id, &polygon) in domain.source.polygons.iter().enumerate() {
        if domain.removed.binary_search(&id).is_ok() {
            continue;
        }
        let origin = BoundaryPolygonOrigin::Source(evidence.provenance.original_polygon_ids[id]);
        if !planar::edges(polygon).any(|edge| cuts.contains_key(&<[usize; 2]>::from(edge))) {
            result.push((polygon.to_vec(), origin));
            continue;
        }
        let source =
            input_polygon_from_ids(positions, polygon.to_vec(), id, KERNEL_EPSILON).ok()?;
        let mut polygon_deviation = 0.0_f64;
        let local = polygon.iter().map(|&i| positions[i]).collect::<Vec<_>>();
        let projection = project(&local, source.origin, source.normal);
        let ids = (0..polygon.len()).collect::<Vec<_>>();
        let triangles = triangulate_oriented(&projection, &ids)?;
        for tri in triangles {
            let tri = tri.map(|i| polygon[i]);
            let (children, displacement) = split_triangle(positions, tri, cuts, source.normal)?;
            polygon_deviation = polygon_deviation.max(displacement);
            for child in children {
                input_polygon_from_ids(positions, child.to_vec(), id, KERNEL_EPSILON).ok()?;
                result.push((child.to_vec(), origin));
            }
        }
        // Account for original polygon's planar residual when triangulated.
        let residual = local
            .iter()
            .map(|&p| (p - source.origin).dot(source.normal).abs())
            .fold(0.0_f64, f64::max);
        maximum = maximum.max(residual.mul_add(2.0, polygon_deviation));
    }
    Some((result, maximum))
}

fn observed_plane_bound(
    domain: &Domain<'_>,
    positions: &[Point3],
    projected: &[[f64; 2]],
    rings: &[Vec<usize>; 2],
) -> Option<f64> {
    // The origin lies inside both convex rims. Each ray therefore meets
    // the candidate annulus in an interval bounded by these radial extrema.
    for ring in rings {
        let mut oriented = ring.clone();
        if !planar::orientation(projected, &oriented)? {
            oriented.reverse();
        }
        if !planar::inside_domain(projected, std::slice::from_ref(&oriented), [0.0, 0.0])
            || !(0..oriented.len()).all(|i| {
                planar::turn(
                    projected[oriented[i]],
                    projected[oriented[(i + 1) % oriented.len()]],
                    projected[oriented[(i + 2) % oriented.len()]],
                ) > 0.0
            })
        {
            return None;
        }
    }
    let inner_max = rings[0]
        .iter()
        .map(|&id| radius(projected[id]))
        .fold(0.0_f64, f64::max);
    let outer_min = planar::edges(&rings[1])
        .map(|(a, b)| segment_radius(projected[a], projected[b]))
        .fold(f64::INFINITY, f64::min);
    if outer_min <= inner_max {
        return None;
    }
    let output_height = rings
        .iter()
        .flatten()
        .map(|&id| domain.frame.height(positions[id]))
        .fold(0.0_f64, f64::max);
    let mut observed = 0.0_f64;
    for &id in &domain.removed {
        let polygon = domain.source.polygons[id];
        let [lo, hi] = radial_range(projected, polygon)?;
        let height = polygon
            .iter()
            .map(|&i| domain.frame.height(positions[i]))
            .fold(0.0_f64, f64::max);
        observed =
            observed.max((inner_max - lo).max(hi - outer_min).max(0.0) + height + output_height);
    }
    Some(observed)
}

fn retained_plane_clear(
    domain: &Domain<'_>,
    positions: &[Point3],
    projected: &[[f64; 2]],
    facets: &Facets,
    triangles: &[[usize; 3]],
    fit_tolerance: f64,
) -> Option<()> {
    // The plane domain must not overlap any other retained coplanar patch.
    // These are exact projected triangle interior predicates; unrelated
    // curved surfaces are not treated as coincident plane regions.
    let coord = |id: usize| {
        let [x, y] = projected[id];
        robust::Coord { x, y }
    };
    let fills = triangles.iter().map(|t| t.map(coord)).collect::<Vec<_>>();
    for (ring, _) in facets {
        if ring
            .iter()
            .all(|&id| domain.frame.height(positions[id]) <= fit_tolerance)
        {
            let existing = triangulate_oriented(projected, ring)?;
            if existing.iter().any(|t| {
                fills
                    .iter()
                    .any(|&f| planar_predicates::triangle_interiors_overlap(t.map(coord), f))
            }) {
                return None;
            }
        }
    }
    Some(())
}

fn complete(
    domain: &Domain<'_>,
    options: BoundaryCompletionOptions,
) -> Option<AnnularCompletionCandidate> {
    let mut positions = domain.source.evidence.positions.clone();
    let limit = options.max_boundary_vertices;
    let (outer, cuts) = refine_outer(domain, &mut positions, limit)?;
    let mut rings = [domain.rims[0].clone(), outer];
    for ring in &mut rings {
        ring.reverse();
    }
    let projected = positions
        .iter()
        .map(|&p| domain.frame.uv(p))
        .collect::<Vec<_>>();
    let triangles = planar::triangulate(&projected, &rings)?;
    let observed = observed_plane_bound(domain, &positions, &projected, &rings)?;
    let (mut facets, subdivision) = add_subdivisions(domain, &positions, &cuts)?;
    retained_plane_clear(
        domain,
        &positions,
        &projected,
        &facets,
        &triangles,
        options.fit_tolerance,
    )?;
    let mut affected = FxHashSet::default();
    for tri in triangles {
        input_polygon_from_ids(&positions, tri.to_vec(), 0, KERNEL_EPSILON).ok()?;
        affected.extend(tri);
        facets.push((tri.to_vec(), BoundaryPolygonOrigin::Completion));
    }
    let remaining = planar::boundary(facets.iter().map(|(r, _)| r.as_slice()))?;
    if loops_edges(&remaining) != loops_edges(&domain.unaffected)
        || !manifold_links(&facets, &affected)
    {
        return None;
    }
    // Local numerical roundoff allowance, not a geometric recognition limit.
    let scale = positions
        .iter()
        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
        .fold(1.0_f64, f64::max);
    let pad = 128.0 * f64::EPSILON * scale;
    let subdivision = (subdivision + pad).next_up();
    let observed = (observed + pad).next_up();
    if !subdivision.is_finite()
        || !observed.is_finite()
        || subdivision > options.max_facet_displacement
        || observed > options.max_facet_displacement
        || subdivision.max(observed) >= options.chord_budget
    {
        return None;
    }
    let replaced_planar_polygons = domain
        .removed
        .iter()
        .map(|&id| domain.source.evidence.provenance.original_polygon_ids[id])
        .collect();
    let (mesh, polygon_origins) = assemble(&positions, facets);
    Some(AnnularCompletionCandidate {
        mesh,
        polygon_origins,
        replaced_planar_polygons,
        rims: domain.circles,
        subdivision_deviation: subdivision,
        observed_planar_deviation: observed,
        remaining_boundary_edges: loops_edges(&remaining).len(),
    })
}

/// Enumerate explicit incomplete annulus replacements.
///
/// The source must have
/// two complete, independently supported concentric circular rims around
/// an observed planar region adjacent to an open boundary. No reference CAD
/// or surface labels are used; non-annular domains are not guessed.
/// # Errors
/// Invalid physical or work limits.
pub fn source_annular_completion_candidates(
    recovery: &RecoveredAnalyticMesh,
    options: BoundaryCompletionOptions,
) -> Result<AnnularCompletionReport, AnalyticRecoveryError> {
    super::validate_options(options)?;
    let mut report = AnnularCompletionReport::default();
    let Some(source) = Source::new(&recovery.evidence) else {
        return Ok(report);
    };
    let regions = source
        .loops
        .iter()
        .filter_map(|r| source.adjacent_regions(r, recovery))
        .flatten()
        .collect::<BTreeSet<_>>();
    for (i, region) in regions.into_iter().enumerate() {
        if i >= options.max_trials || report.candidates.len() >= options.max_candidates {
            report.limited = true;
            break;
        }
        if let Some(domain) = Domain::new(&source, recovery, region, options)
            && let Some(candidate) = complete(&domain, options)
        {
            report.candidates.push(candidate);
        }
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::{
        AnalyticRecoveryOptions, recover_analytic_mesh, recover_native_mesh,
    };
    use monstertruck_mesh::{Faces, StandardAttributes};

    fn incomplete_step(reversed: bool) -> PolygonMesh {
        let fine = (0..32).collect::<Vec<_>>();
        let coarse = std::iter::once(0)
            .chain(std::iter::once(1))
            .chain((2..32).step_by(2))
            .collect::<Vec<_>>();
        let mut positions = Vec::new();
        let mut faces = Vec::<Vec<usize>>::new();
        let mut boundary = Vec::new();
        for (angles, r, z0, z1) in [(&fine, 1.0, -1.0, 0.0), (&coarse, 1.01, 0.0, 1.0)] {
            let start = positions.len();
            let count = angles.len();
            for z in [z0, z1] {
                for &i in angles {
                    let a = std::f64::consts::TAU * crate::usize_to_f64(i) / 32.0;
                    positions.push(Point3::new(r * a.cos(), r * a.sin(), z));
                }
            }
            for i in 0..count {
                let j = (i + 1) % count;
                faces.push(vec![start + i, start + j, start + count + j]);
                faces.push(vec![start + i, start + count + j, start + count + i]);
            }
            if z1 == 0.0 {
                faces.push((start..start + count).rev().collect());
                boundary.push([start + count, start + count + 1]);
            } else {
                faces.push((start + count..start + 2 * count).collect());
                boundary.push([start, start + 1]);
            }
        }
        let [a, b] = boundary[0];
        let [c, d] = boundary[1];
        // One observed planar strip at the shared pair of angular
        // stations; the rest of the two rims is independently open.
        faces.push(vec![a, b, d]);
        faces.push(vec![a, d, c]);
        if reversed {
            for f in &mut faces {
                f.reverse();
            }
        }
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    #[test]
    fn incompatible_circle_chords_complete_distinct_planar_annulus()
    -> Result<(), Box<dyn std::error::Error>> {
        let analytic = AnalyticRecoveryOptions {
            source_chord_budget: Some(0.1),
            ..Default::default()
        };
        let options = BoundaryCompletionOptions {
            fit_tolerance: 1e-7,
            max_facet_displacement: 0.1,
            chord_budget: 0.1,
            max_boundary_vertices: 128,
            max_trials: 128,
            max_candidates: 8,
        };
        for reversed in [false, true] {
            let mesh = incomplete_step(reversed);
            let recovery = recover_analytic_mesh(&mesh, &analytic)?;
            let report = source_annular_completion_candidates(&recovery, options)?;
            assert_eq!(report.candidates.len(), 1);
            let candidate = &report.candidates[0];
            assert_eq!(candidate.remaining_boundary_edges, 0);
            assert_eq!(candidate.replaced_planar_polygons.len(), 2);
            assert!((candidate.rims[0].radius - 1.0).abs() < 1e-7);
            assert!((candidate.rims[1].radius - 1.01).abs() < 1e-7);
            assert!(candidate.subdivision_deviation > 0.0 && candidate.subdivision_deviation < 0.1);
            let mut observed = candidate
                .polygon_origins
                .iter()
                .filter_map(|p| match p {
                    BoundaryPolygonOrigin::Source(id) => Some(*id),
                    BoundaryPolygonOrigin::Completion => None,
                })
                .collect::<Vec<_>>();
            observed.extend(&candidate.replaced_planar_polygons);
            observed.sort_unstable();
            observed.dedup();
            assert_eq!(observed, (0..mesh.face_iter().count()).collect::<Vec<_>>());
            let remaining = candidate.remaining_recovery_options(&NativeRecoveryOptions {
                analytic: analytic.clone(),
                hybrid: None,
            })?;
            let result = recover_native_mesh(&candidate.mesh, &remaining, |_| {})?;
            assert!(result.shell.is_some());
            let tighter = BoundaryCompletionOptions {
                max_facet_displacement: 1e-5,
                ..options
            };
            assert!(
                source_annular_completion_candidates(&recovery, tighter)?
                    .candidates
                    .is_empty()
            );
        }
        Ok(())
    }
}
