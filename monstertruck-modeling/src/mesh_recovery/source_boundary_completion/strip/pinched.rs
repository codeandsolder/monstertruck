//! A pinched planar rim need not have a single curved carrier on both
//! sides. Trace the actual retained face fans, remove only the connected
//! observed coplanar patch, and match the angular stations on paired
//! paths. The circular reference is independently supported by side
//! facets. The opposing path stays on its observed piecewise linear
//! locus, including straight and differently curved portions.

use super::super::{coverage, sector};
use super::{
    BoundaryPolygonOrigin, Chart, EdgeCuts, Facets, Index, NativeRecoveryOptions, PlaneFrame,
    Source, StripCompletionOptions, candidate_chains, fits, manifold_links, project,
    remesh_polygon, ribbon_triangles, sample_stations_with, triangulate_oriented,
    unique_used_positions,
};
use crate::{
    InnerSpace, KERNEL_EPSILON, Point3, Vector3,
    mesh_recovery::{
        AnalyticRecoveryError, RecoveredAnalyticMesh, SurfaceCarrier, candidate_mesh::assemble,
        edge_key, input_polygon_from_ids,
    },
};
use monstertruck_mesh::PolygonMesh;
use monstertruck_planar::{domain as planar, predicates as planar_predicates};
use rustc_hash::FxHashSet;
use std::collections::BTreeSet;

/// Physical and computational limits for pinched-rim reconstruction.
#[derive(Clone, Copy, Debug)]
pub struct PinchedRimOptions {
    /// Source fitting, facet movement, chord and strip width limits.
    pub strip: StripCompletionOptions,
    /// Maximum total adaptive source coverage cells in one hypothesis.
    pub max_coverage_cells: usize,
}

/// One paired path's original geometry and reconstruction evidence.
#[derive(Clone, Debug)]
pub struct PinchedRimPath {
    /// Reference circular rim's independently observed carrier region.
    pub reference_region: usize,
    /// Original source vertex IDs, in paired station order.
    pub source_paths: [Vec<usize>; 2],
    /// Number of synchronized stations including the shared endpoints.
    pub stations: usize,
    /// Maximum separation of the actual generated stations.
    pub max_width: f64,
}

/// A candidate for the explicit replacement of a pinched planar patch.
#[derive(Debug)]
pub struct PinchedRimCompletion {
    /// Candidate with preserved observed vertices and added rim stations.
    pub mesh: PolygonMesh,
    /// Complete observed/inferred polygon provenance.
    pub polygon_origins: Vec<BoundaryPolygonOrigin>,
    /// Original coplanar polygons replaced by the inferred domain.
    pub replaced_polygons: Vec<usize>,
    /// All paired paths, including disjoint strips in the same plane.
    pub paths: Vec<PinchedRimPath>,
    /// Bidirectional bound on retained facet subdivision.
    pub subdivision_deviation: f64,
    /// Directed continuous bound from observed removed facets to new fills.
    pub observed_planar_deviation: f64,
    /// Number of source coverage proof cells.
    pub coverage_cells: usize,
    /// Number of open edges left outside the repaired domain.
    pub remaining_boundary_edges: usize,
}

impl PinchedRimCompletion {
    /// Reserve the local repair allowance before ordinary native recovery.
    /// The inferred missing CAD domain still requires independent validation.
    /// # Errors
    /// Invalid or insufficient source allowance.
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

fn oriented_plane(source: &Source<'_>, id: usize) -> Option<PlaneFrame> {
    let polygon = input_polygon_from_ids(
        &source.evidence.source.positions,
        source.polygons[id].to_vec(),
        id,
        KERNEL_EPSILON,
    )
    .ok()?;
    Some(PlaneFrame {
        origin: polygon.origin,
        normal: polygon.normal,
    })
}

fn on_plane(source: &Source<'_>, polygon: usize, plane: PlaneFrame, tolerance: f64) -> bool {
    source.polygons[polygon]
        .iter()
        .all(|&v| plane.height(source.point(v)) <= tolerance)
        && oriented_plane(source, polygon).is_some_and(|p| p.normal.dot(plane.normal) > 0.0)
}

fn plane_hypotheses(source: &Source<'_>, tolerance: f64) -> Vec<PlaneFrame> {
    let mut planes: Vec<PlaneFrame> = Vec::new();
    // A surviving bridge can connect the two source fans and hide
    // the pinch in an otherwise simple open boundary walk. Propose
    // planes from observed boundary facets regardless of initial fan
    // multiplicity; require shared vertices only after planar exposure.
    for ring in &source.loops {
        for (a, b) in planar::edges(ring) {
            let Some(plane) = source
                .edge_polygon(a, b)
                .and_then(|id| oriented_plane(source, id))
            else {
                continue;
            };
            if ring
                .iter()
                .any(|&v| plane.height(source.point(v)) > tolerance)
            {
                continue;
            }
            if planes.iter().any(|p| {
                p.normal.dot(plane.normal) > 1.0 - 1e-10
                    && plane.height(p.origin) <= tolerance
                    && p.height(plane.origin) <= tolerance
            }) {
                continue;
            }
            planes.push(plane);
        }
    }
    planes
}

fn remove_planar_patch(
    source: &Source<'_>,
    plane: PlaneFrame,
    options: StripCompletionOptions,
) -> Option<BTreeSet<usize>> {
    let tolerance = options.boundary.fit_tolerance;
    let mut pending = sector::directed_edges(&source.loops)
        .into_iter()
        .filter_map(|(a, b)| source.edge_polygon(a, b))
        .collect::<Vec<_>>();
    let mut removed = BTreeSet::new();
    let mut examined = BTreeSet::new();
    while let Some(id) = pending.pop() {
        if !examined.insert(id) || !on_plane(source, id, plane, tolerance) {
            continue;
        }
        if removed.len() >= options.boundary.max_boundary_vertices {
            return None;
        }
        removed.insert(id);
        for (a, b) in planar::edges(source.polygons[id]) {
            if let Some(uses) = source.incidence.get(&edge_key(a, b).0) {
                pending.extend(
                    uses.iter()
                        .map(|(p, _)| *p)
                        .filter(|p| !examined.contains(p)),
                );
            }
        }
    }
    (!removed.is_empty()).then_some(removed)
}

fn split_paths(ring: &[usize], shared: &BTreeSet<usize>) -> Vec<Vec<usize>> {
    let mut indices = ring
        .iter()
        .enumerate()
        .filter_map(|(i, v)| shared.contains(v).then_some(i))
        .collect::<Vec<_>>();
    let Some(&first) = indices.first() else {
        return Vec::new();
    };
    indices.push(first + ring.len());
    indices
        .windows(2)
        .map(|p| (p[0]..=p[1]).map(|i| ring[i % ring.len()]).collect())
        .collect()
}

fn paired_paths(
    reference: &[usize],
    other: &[usize],
    common: &BTreeSet<usize>,
) -> Option<Vec<[Vec<usize>; 2]>> {
    let mut remaining = split_paths(other, common);
    let mut output = Vec::new();
    for path in split_paths(reference, common) {
        let i = remaining
            .iter()
            .position(|q| q.first() == path.last() && q.last() == path.first())?;
        let mut opposing = remaining.swap_remove(i);
        opposing.reverse();
        output.push([path, opposing]);
    }
    remaining.is_empty().then_some(output)
}

// Choose a circular reference independently observed on the retained
// side. The entire exposed rim must be explained by that carrier, not
// merely a three-point circle fitted to one short boundary path.
fn reference_chart(
    index: &Index<'_>,
    ring: &[usize],
    other: &[usize],
    removed: &BTreeSet<usize>,
    plane: PlaneFrame,
    options: StripCompletionOptions,
) -> Option<(usize, SurfaceCarrier, Chart)> {
    let points = &index.source.evidence.source.positions;
    let tolerance = options.boundary.fit_tolerance;
    let mut side_vertices = BTreeSet::new();
    let mut regions = BTreeSet::new();
    for (a, b) in planar::edges(ring) {
        let (key, forward) = edge_key(a, b);
        let mut remaining = index
            .source
            .incidence
            .get(&key)?
            .iter()
            .filter(|(p, _)| !removed.contains(p));
        let &(p, dir) = remaining.next()?;
        if dir != forward || remaining.next().is_some() {
            return None;
        }
        side_vertices.extend(index.source.polygons[p].iter().copied());
        regions.insert(index.recovery.reconciled.partition.region_by_polygon[p]);
    }
    if !side_vertices
        .iter()
        .any(|&v| plane.height(points[v]) > tolerance)
    {
        return None;
    }
    let side_vertices = side_vertices.into_iter().collect::<Vec<_>>();
    for region in regions {
        let Some(carrier @ SurfaceCarrier::LinearRevolution { axis, .. }) = index.carrier(region)
        else {
            continue;
        };
        if !fits(points, &side_vertices, carrier, tolerance) {
            continue;
        }
        let Some(chart) = Chart::fit(points, ring, plane, axis, tolerance) else {
            continue;
        };
        if options.max_strip_width >= chart.radius {
            continue;
        }
        if other.iter().all(|&v| {
            let radius = chart.radial(points[v]).magnitude();
            radius <= chart.radius + tolerance
                && radius >= chart.radius - options.max_strip_width - tolerance
        }) {
            return Some((region, carrier, chart));
        }
    }
    None
}

fn chord_station(
    chart: Chart,
    points: &[Point3],
    path: &[usize],
    next: usize,
    ray: Vector3,
) -> Option<Point3> {
    let a = points[*path.get(next.checked_sub(1)?)?];
    let b = points[*path.get(next)?];
    let start = chart.radial(a);
    let delta = chart.radial(b) - start;
    let denominator = chart.axis.dot(delta.cross(ray));
    let t = -chart.axis.dot(start.cross(ray)) / denominator;
    (t.is_finite() && t > 0.0 && t < 1.0).then(|| a + (b - a) * t)
}

struct RimEdits {
    positions: Vec<Point3>,
    cuts: EdgeCuts,
    fills: Vec<[usize; 3]>,
    paths: Vec<PinchedRimPath>,
}

impl RimEdits {
    fn new(index: &Index<'_>) -> Self {
        Self {
            positions: index.source.evidence.source.positions.as_ref().clone(),
            cuts: EdgeCuts::new(),
            fills: Vec::new(),
            paths: Vec::new(),
        }
    }

    fn pair(
        &mut self,
        index: &Index<'_>,
        rings: [&[usize]; 2],
        shared: &BTreeSet<usize>,
        removed: &BTreeSet<usize>,
        plane: PlaneFrame,
        options: StripCompletionOptions,
    ) -> Option<()> {
        for master in 0..2 {
            let reference = rings[master];
            let other = rings[1 - master];
            let Some((region, carrier, chart)) =
                reference_chart(index, reference, other, removed, plane, options)
            else {
                continue;
            };
            let paths = paired_paths(reference, other, shared)?;
            let mut trial = Self {
                positions: self.positions.clone(),
                cuts: EdgeCuts::new(),
                fills: Vec::new(),
                paths: Vec::new(),
            };
            if paths.into_iter().all(|paths| {
                trial
                    .append_path(index, paths, region, carrier, chart, options)
                    .is_some()
            }) && trial.cuts.keys().all(|k| !self.cuts.contains_key(k))
            {
                self.positions = trial.positions;
                self.cuts.extend(trial.cuts);
                self.fills.extend(trial.fills);
                self.paths.extend(trial.paths);
                return Some(());
            }
        }
        None
    }

    fn append_path(
        &mut self,
        index: &Index<'_>,
        paths: [Vec<usize>; 2],
        region: usize,
        carrier: SurfaceCarrier,
        chart: Chart,
        options: StripCompletionOptions,
    ) -> Option<()> {
        let points = &index.source.evidence.source.positions;
        let stations = sample_stations_with(points, &paths, chart, options, |id, next, ray| {
            id.map_or_else(
                || chord_station(chart, points, &paths[1], next, ray),
                |id| Some(points[id]),
            )
        })?;
        // Never move observed coordinates. Newly inserted samples on the
        // circular side must still lie on the independently observed carrier.
        let tolerance = options.boundary.fit_tolerance;
        if stations.iter().any(|s| {
            !carrier
                .signed_constraint(s.points[0])
                .is_some_and(|(_, d)| d.abs() <= tolerance)
        }) {
            return None;
        }
        if stations
            .iter()
            .flat_map(|s| s.points)
            .any(|p| chart.plane.height(p) > tolerance)
        {
            return None;
        }
        let width = stations
            .iter()
            .map(|s| (chart.radial(s.points[0]) - chart.radial(s.points[1])).magnitude())
            .fold(0.0_f64, f64::max);
        if width <= tolerance || width > options.max_strip_width {
            return None;
        }
        let (chains, moved, cuts) = candidate_chains(&paths, &stations, &mut self.positions)?;
        if !moved.is_empty() || cuts.keys().any(|k| self.cuts.contains_key(k)) {
            return None;
        }
        let triangles = ribbon_triangles(&self.positions, &chains, chart.plane, true)?;
        self.cuts.extend(cuts);
        self.fills.extend(triangles);
        self.paths.push(PinchedRimPath {
            reference_region: region,
            source_paths: paths,
            stations: stations.len(),
            max_width: width,
        });
        Some(())
    }
}

fn collect_pairs(
    index: &Index<'_>,
    removed: &BTreeSet<usize>,
    plane: PlaneFrame,
    options: StripCompletionOptions,
) -> Option<(RimEdits, BTreeSet<(usize, usize)>)> {
    let source = &index.source;
    let retained = source
        .polygons
        .iter()
        .enumerate()
        .filter_map(|(i, &r)| (!removed.contains(&i)).then_some(r))
        .collect::<Vec<_>>();
    let rings = sector::boundary(&retained)?;
    let raw = sector::directed_edges(&source.loops);
    let ids = rings
        .iter()
        .map(|r| r.iter().copied().collect::<BTreeSet<_>>())
        .collect::<Vec<_>>();
    let mut processed = BTreeSet::new();
    let mut expected = BTreeSet::new();
    let mut edits = RimEdits::new(index);
    for (i, ring) in rings.iter().enumerate() {
        if processed.contains(&i) {
            continue;
        }
        let edges = planar::edges(ring).collect::<BTreeSet<_>>();
        let planar = ring
            .iter()
            .all(|&v| plane.height(source.point(v)) <= options.boundary.fit_tolerance);
        let partners = ids
            .iter()
            .enumerate()
            .filter(|(j, other)| *j != i && !ids[i].is_disjoint(other))
            .map(|(j, _)| j)
            .collect::<Vec<_>>();
        let touches = !edges.is_subset(&raw)
            || partners
                .iter()
                .any(|&j| planar::edges(&rings[j]).any(|edge| !raw.contains(&edge)));
        if !planar || !touches {
            expected.extend(edges);
            continue;
        }
        if ids[i].len() != ring.len() || ring.len() > options.boundary.max_boundary_vertices {
            return None;
        }
        let [j] = partners.as_slice() else {
            return None;
        };
        let j = *j;
        if processed.contains(&j)
            || ids[j].len() != rings[j].len()
            || rings[j].len() > options.boundary.max_boundary_vertices
            || rings[j]
                .iter()
                .any(|&v| plane.height(source.point(v)) > options.boundary.fit_tolerance)
        {
            return None;
        }
        let common = ids[i]
            .intersection(&ids[j])
            .copied()
            .collect::<BTreeSet<_>>();
        if common.len() < 2
            || ids
                .iter()
                .enumerate()
                .any(|(k, r)| k != i && k != j && !ids[j].is_disjoint(r))
        {
            return None;
        }
        edits.pair(index, [ring, &rings[j]], &common, removed, plane, options)?;
        processed.extend([i, j]);
    }
    // A candidate must not introduce any new unfilled boundary. Preserve
    // unrelated open sectors exactly; every newly exposed edge is filled.
    (!edits.paths.is_empty() && expected.is_subset(&raw)).then_some((edits, expected))
}

fn remesh_retained(
    index: &Index<'_>,
    removed: &BTreeSet<usize>,
    edits: &RimEdits,
) -> Option<(Facets, f64, FxHashSet<usize>)> {
    let source = &index.source;
    let mut facets = Vec::new();
    let mut bound = 0.0_f64;
    let mut affected = FxHashSet::default();
    for (id, &polygon) in source.polygons.iter().enumerate() {
        if removed.contains(&id) {
            affected.extend(polygon);
            continue;
        }
        let origin = BoundaryPolygonOrigin::Source(
            source.evidence.source.provenance.original_polygon_ids[id],
        );
        if !planar::edges(polygon).any(|(a, b)| edits.cuts.contains_key(&edge_key(a, b).0)) {
            facets.push((polygon.to_vec(), origin));
            continue;
        }
        let (children, displacement) = remesh_polygon(
            &source.evidence.source.positions,
            &edits.positions,
            polygon,
            id,
            &edits.cuts,
        )?;
        bound = bound.max(displacement);
        affected.extend(children.iter().flatten().copied());
        facets.extend(children.into_iter().map(|p| (p, origin)));
    }
    Some((facets, bound, affected))
}

fn clear_planar_domain(
    edits: &RimEdits,
    facets: &Facets,
    plane: PlaneFrame,
    tolerance: f64,
) -> Option<()> {
    let projected = project(&edits.positions, plane.origin, plane.normal);
    let coord = |id: usize| {
        let [x, y] = projected[id];
        robust::Coord { x, y }
    };
    let fills = edits.fills.iter().map(|t| t.map(coord)).collect::<Vec<_>>();
    for (i, &tri) in fills.iter().enumerate() {
        if planar::turn(
            projected[edits.fills[i][0]],
            projected[edits.fills[i][1]],
            projected[edits.fills[i][2]],
        ) <= 0.0
            || fills[i + 1..]
                .iter()
                .any(|&t| planar_predicates::triangle_interiors_overlap(tri, t))
        {
            return None;
        }
    }
    for (ring, _) in facets {
        if !ring
            .iter()
            .all(|&id| plane.height(edits.positions[id]) <= tolerance)
        {
            continue;
        }
        let tris = triangulate_oriented(&projected, ring)?;
        if tris.iter().any(|t| {
            fills
                .iter()
                .any(|&f| planar_predicates::triangle_interiors_overlap(t.map(coord), f))
        }) {
            return None;
        }
    }
    Some(())
}

fn observed_coverage(
    index: &Index<'_>,
    removed: &BTreeSet<usize>,
    edits: &RimEdits,
    plane: PlaneFrame,
    options: PinchedRimOptions,
) -> Option<(f64, usize)> {
    let points = &index.source.evidence.source.positions;
    let projected = project(points, plane.origin, plane.normal);
    let mut source = Vec::new();
    for &id in removed {
        // Every removed facet is an observed polygonal domain. For a
        // nontriangle use its source planar triangulation, not samples.
        source.extend(
            triangulate_oriented(&projected, index.source.polygons[id])?
                .into_iter()
                .map(|tri| tri.map(|v| points[v])),
        );
    }
    let fills = edits
        .fills
        .iter()
        .map(|tri| tri.map(|v| edits.positions[v]))
        .collect::<Vec<_>>();
    let budget = options.strip.boundary;
    coverage::directed_bound(
        source,
        &fills,
        budget
            .max_facet_displacement
            .min(budget.chord_budget.next_down()),
        options.max_coverage_cells,
    )
}

fn complete(
    index: &Index<'_>,
    plane: PlaneFrame,
    options: PinchedRimOptions,
) -> Option<PinchedRimCompletion> {
    let removed = remove_planar_patch(&index.source, plane, options.strip)?;
    let (edits, expected) = collect_pairs(index, &removed, plane, options.strip)?;
    if edits.paths.len() > options.strip.boundary.max_candidates {
        return None;
    }
    let (mut facets, subdivision_deviation, mut affected) =
        remesh_retained(index, &removed, &edits)?;
    let limit = options
        .strip
        .boundary
        .max_facet_displacement
        .min(options.strip.boundary.chord_budget.next_down());
    if subdivision_deviation > limit {
        return None;
    }
    clear_planar_domain(&edits, &facets, plane, options.strip.boundary.fit_tolerance)?;
    let (observed_planar_deviation, coverage_cells) =
        observed_coverage(index, &removed, &edits, plane, options)?;
    for tri in &edits.fills {
        affected.extend(tri);
        facets.push((tri.to_vec(), BoundaryPolygonOrigin::Completion));
    }
    let remaining =
        sector::boundary(&facets.iter().map(|(p, _)| p.as_slice()).collect::<Vec<_>>())?;
    if sector::directed_edges(&remaining) != expected
        || !manifold_links(&facets, &affected)
        || !unique_used_positions(&edits.positions, &facets)
    {
        return None;
    }
    let replaced_polygons = removed
        .iter()
        .map(|&id| index.source.evidence.source.provenance.original_polygon_ids[id])
        .collect();
    let (mesh, polygon_origins) = assemble(&edits.positions, facets);
    Some(PinchedRimCompletion {
        mesh,
        polygon_origins,
        replaced_polygons,
        paths: edits.paths,
        subdivision_deviation,
        observed_planar_deviation,
        coverage_cells,
        remaining_boundary_edges: expected.len(),
    })
}

/// Propose a source-only pinched planar-rim replacement.
///
/// The retained circular rim has independent carrier evidence; the opposed rim may
/// be piecewise curved or straight. Every retained original vertex is
/// preserved. Final incidence, vertex links, planar embedding, and
/// observed geometric change must all pass before a candidate is returned.
///
/// # Errors
/// Invalid physical or work limits.
pub fn source_pinched_rim_completion(
    recovery: &RecoveredAnalyticMesh,
    options: PinchedRimOptions,
) -> Result<Option<PinchedRimCompletion>, AnalyticRecoveryError> {
    super::super::validate_options(options.strip.boundary)?;
    if !options.strip.max_strip_width.is_finite()
        || options.strip.max_strip_width <= 0.0
        || options.max_coverage_cells == 0
    {
        return Err(AnalyticRecoveryError::InvalidOptions);
    }
    let Some(source) = Source::with_boundary(&recovery.evidence, sector::boundary) else {
        return Ok(None);
    };
    let index = Index::with_source(recovery, source);
    let planes = plane_hypotheses(&index.source, options.strip.boundary.fit_tolerance);
    Ok(planes
        .into_iter()
        .take(options.strip.boundary.max_trials)
        .filter_map(|plane| complete(&index, plane, options))
        .min_by(|a, b| {
            a.remaining_boundary_edges
                .cmp(&b.remaining_boundary_edges)
                .then_with(|| {
                    a.observed_planar_deviation
                        .max(a.subdivision_deviation)
                        .total_cmp(&b.observed_planar_deviation.max(b.subdivision_deviation))
                })
        }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::{AnalyticRecoveryOptions, recover_analytic_mesh};
    use monstertruck_mesh::{Faces, StandardAttributes};

    // Circular outer rim and a polygonal inner rim share four vertices
    // at the top. The inner rim tapers away from the contact at the bottom,
    // where a genuine planar annulus closes the two walls. Each top sector
    // has just one incorrectly sampled observed planar bridge.
    fn mixed_rim() -> Option<PolygonMesh> {
        let n = 24usize;
        let mut points = Vec::new();
        let circle = |i: usize, z: f64| {
            let axis = i / (n / 4);
            let theta = std::f64::consts::TAU * crate::usize_to_f64(i) / crate::usize_to_f64(n);
            if i.is_multiple_of(n / 4) {
                let [x, y] = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]][axis];
                Point3::new(x, y, z)
            } else {
                Point3::new(theta.cos(), theta.sin(), z)
            }
        };
        let outer_top = (0..n)
            .inspect(|&i| points.push(circle(i, 0.0)))
            .collect::<Vec<_>>();
        let outer_bottom = (0..n)
            .map(|i| {
                let id = points.len();
                points.push(circle(i, -1.0));
                id
            })
            .collect::<Vec<_>>();
        let mut inner_top = Vec::new();
        let mut inner_bottom = Vec::new();
        for k in 0..4 {
            let first = outer_top[k * (n / 4)];
            let next = outer_top[((k + 1) % 4) * (n / 4)];
            let a = points[first];
            let b = points[next];
            inner_top.push(first);
            inner_top.push(points.len());
            points.push(a + (b - a) * 0.4);
            inner_top.push(points.len());
            points.push(a + (b - a) * 0.7);
        }
        for &id in &inner_top {
            let p = points[id];
            inner_bottom.push(points.len());
            points.push(Point3::new(p.x * 0.7, p.y * 0.7, -1.0));
        }
        let mut faces = Vec::<Vec<usize>>::new();
        for (lower, upper) in [(&outer_bottom, &outer_top), (&inner_top, &inner_bottom)] {
            for i in 0..lower.len() {
                let j = (i + 1) % lower.len();
                faces.push(vec![lower[i], lower[j], upper[j]]);
                faces.push(vec![lower[i], upper[j], upper[i]]);
            }
        }
        let mut outside = outer_bottom;
        let mut inside = inner_bottom.clone();
        inside.reverse();
        let projected = points.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>();
        let bottom = planar::triangulate(&projected, &[std::mem::take(&mut outside), inside])?;
        faces.extend(bottom.into_iter().map(|mut f| {
            f.swap(1, 2);
            f.to_vec()
        }));
        // Outer top boundary runs clockwise in the side facets. A top
        // bridge runs counterclockwise, but ends at an independent inner
        // station. The rest of the narrow planar sectors are missing.
        for k in 0..4 {
            faces.push(vec![
                outer_top[k * (n / 4)],
                outer_top[k * (n / 4) + 1],
                inner_top[3 * k + 1],
            ]);
        }
        Some(PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: points,
                ..Default::default()
            },
            Faces::from_iter(faces),
        ))
    }

    fn policy() -> PinchedRimOptions {
        PinchedRimOptions {
            strip: StripCompletionOptions {
                boundary: super::super::BoundaryCompletionOptions {
                    fit_tolerance: 1e-7,
                    max_facet_displacement: 0.1,
                    chord_budget: 0.2,
                    max_boundary_vertices: 128,
                    max_trials: 128,
                    max_candidates: 16,
                },
                max_strip_width: 0.4,
            },
            max_coverage_cells: 32768,
        }
    }

    #[test]
    fn closes_mixed_rims_without_moving_observed_vertices() -> anyhow::Result<()> {
        let mesh = mixed_rim().ok_or_else(|| anyhow::anyhow!("valid fixture"))?;
        let options = AnalyticRecoveryOptions {
            source_chord_budget: Some(0.2),
            ..Default::default()
        };
        let recovered = recover_analytic_mesh(&mesh, &options)?;
        let result = source_pinched_rim_completion(&recovered, policy())?
            .ok_or_else(|| anyhow::anyhow!("source-supported pinched completion"))?;
        assert_eq!(result.remaining_boundary_edges, 0);
        assert_eq!(result.paths.len(), 4);
        assert!(result.subdivision_deviation <= 0.1 && result.observed_planar_deviation <= 0.1);
        assert!(
            mesh.positions()
                .iter()
                .all(|p| result.mesh.positions().contains(p))
        );
        let mut restrictive = policy();
        restrictive.strip.boundary.max_facet_displacement = 1e-5;
        assert!(source_pinched_rim_completion(&recovered, restrictive)?.is_none());
        Ok(())
    }
}
