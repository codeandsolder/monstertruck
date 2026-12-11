//! Source-only completion of narrow, partially observed planar strips.
//! Opposed paths retain independent analytic carriers. Matching the angular
//! station grids refines both polygonal paths, rather than identifying their
//! distinct geometric loci. No original CAD or face labels participate.

use super::{
    BoundaryCompletionOptions, BoundaryPolygonOrigin, Source, manifold_links, project,
    remesh::{EdgeCuts, point_distance, remesh_polygon},
    triangulate_oriented,
};
use crate::{
    InnerSpace, KERNEL_EPSILON, Point3, Vector3,
    mesh_recovery::{
        AnalyticRecoveryError, NativeRecoveryOptions, RecoveredAnalyticMesh, SurfaceCarrier,
        candidate_mesh::assemble, edge_key, input_polygon_from_ids, sample_fit::fit_circle,
    },
};
use monstertruck_core::interval::Interval;
use monstertruck_mesh::PolygonMesh;
use monstertruck_planar::{domain as planar, predicates as planar_predicates};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::{BTreeMap, BTreeSet};

mod pinched;
mod terminal;
pub use pinched::{
    PinchedRimCompletion, PinchedRimOptions, PinchedRimPath, source_pinched_rim_completion,
};

/// Physical and work limits for partial planar strip completion.
#[derive(Clone, Copy, Debug)]
pub struct StripCompletionOptions {
    /// Ordinary source fit, chord, displacement and enumeration policy.
    pub boundary: BoundaryCompletionOptions,
    /// Maximum projected radial separation of independently observed paths.
    pub max_strip_width: f64,
}

/// Evidence for one completed strip. Original polygon IDs are retained
/// independently of the newly generated completion polygons.
#[derive(Clone, Debug)]
pub struct CompletedStrip {
    /// Original source polygons replaced by the inferred planar domain.
    pub replaced_polygons: Vec<usize>,
    /// Independently observed region IDs (reference and opposing carrier).
    pub carrier_regions: [usize; 2],
    /// Number of common angular stations, including shared endpoints.
    pub stations: usize,
    /// Maximum radial separation at common stations.
    pub max_width: f64,
    /// Bound from replaced original planar facets to the candidate domain.
    pub observed_planar_deviation: f64,
    /// Bound in both directions for retained, locally remeshed facets.
    pub subdivision_deviation: f64,
}

/// Combined compatible source-only completion hypotheses.
#[derive(Debug)]
pub struct StripCompletionCandidate {
    /// Candidate geometry, with all retained and generated polygon provenance.
    pub mesh: PolygonMesh,
    /// Original polygon index or explicit inferred completion.
    pub polygon_origins: Vec<BoundaryPolygonOrigin>,
    /// Each completed strip and its local source evidence.
    pub strips: Vec<CompletedStrip>,
    /// Number of open edges not addressed by these hypotheses.
    pub remaining_boundary_edges: usize,
    /// A configured work limit prevented complete enumeration.
    pub limited: bool,
}

impl StripCompletionCandidate {
    /// Reserve the maximum local source change before native reconstruction.
    /// This does not certify the missing original CAD domain.
    /// # Errors
    /// Invalid or insufficient source budgets.
    pub fn remaining_recovery_options(
        &self,
        options: &NativeRecoveryOptions,
    ) -> Result<NativeRecoveryOptions, AnalyticRecoveryError> {
        let deviation = self
            .strips
            .iter()
            .map(|strip| {
                strip
                    .observed_planar_deviation
                    .max(strip.subdivision_deviation)
            })
            .fold(0.0_f64, f64::max);
        options.reserve_repair_allowance(deviation)
    }
}

type Facets = Vec<(Vec<usize>, BoundaryPolygonOrigin)>;

struct Index<'a> {
    source: Source<'a>,
    recovery: &'a RecoveredAnalyticMesh,
    vertex_uses: Vec<Vec<usize>>,
}

impl<'a> Index<'a> {
    fn new(recovery: &'a RecoveredAnalyticMesh) -> Option<Self> {
        Some(Self::with_source(
            recovery,
            Source::new(&recovery.evidence)?,
        ))
    }

    fn with_source(recovery: &'a RecoveredAnalyticMesh, source: Source<'a>) -> Self {
        let mut vertex_uses = vec![Vec::new(); source.evidence.positions.len()];
        for (i, polygon) in source.polygons.iter().enumerate() {
            for &v in *polygon {
                vertex_uses[v].push(i);
            }
        }
        Self {
            source,
            recovery,
            vertex_uses,
        }
    }

    fn carrier(&self, region: usize) -> Option<SurfaceCarrier> {
        self.recovery
            .reconciled
            .partition
            .carriers
            .get(region)
            .copied()
            .flatten()
    }

    fn supported_regions(&self, chain: &[usize], removed: &BTreeSet<usize>) -> BTreeSet<usize> {
        let mut regions = BTreeSet::new();
        // The independently fitted carrier may own only part of a path
        // because a competing fit won the remaining individual supports.
        // Include all observed endpoint neighbors as well as path owners.
        for pair in chain.windows(2) {
            if let Some(uses) = self.source.incidence.get(&edge_key(pair[0], pair[1]).0) {
                regions.extend(
                    uses.iter()
                        .filter(|(p, _)| !removed.contains(p))
                        .map(|(p, _)| self.recovery.reconciled.partition.region_by_polygon[*p]),
                );
            }
        }
        for &v in chain.first().into_iter().chain(chain.last()) {
            regions.extend(
                self.vertex_uses[v]
                    .iter()
                    .filter(|p| !removed.contains(p))
                    .map(|&p| self.recovery.reconciled.partition.region_by_polygon[p]),
            );
        }
        regions
    }
}

#[derive(Clone, Copy)]
struct PlaneFrame {
    origin: Point3,
    normal: Vector3,
}

impl PlaneFrame {
    fn from_ring(points: &[Point3], ring: &[usize], limit: f64) -> Option<Self> {
        let origin = points[*ring.first()?];
        let axis = ring
            .iter()
            .map(|&v| points[v] - origin)
            .max_by(|a, b| a.magnitude2().total_cmp(&b.magnitude2()))?;
        let n = ring
            .iter()
            .map(|&v| axis.cross(points[v] - origin))
            .max_by(|a, b| a.magnitude2().total_cmp(&b.magnitude2()))?;
        let magnitude = n.magnitude();
        if !magnitude.is_finite() || magnitude <= 0.0 {
            return None;
        }
        let result = Self {
            origin,
            normal: n / magnitude,
        };
        ring.iter()
            .all(|&v| result.height(points[v]) <= limit)
            .then_some(result)
    }

    fn height(self, p: Point3) -> f64 { (p - self.origin).dot(self.normal).abs() }
}

// Remove only the connected observed coplanar patch touching this open
// cycle. Cancelling its reversed polygon boundaries against the original
// directed cycle reveals both retained curved paths, with no global scan.
fn expose_paths(
    index: &Index<'_>,
    ring: &[usize],
    plane: PlaneFrame,
    options: BoundaryCompletionOptions,
) -> Option<(Vec<usize>, BTreeSet<usize>)> {
    let source = &index.source;
    let coplanar = |id: usize| {
        source.polygons[id]
            .iter()
            .all(|&v| plane.height(source.point(v)) <= options.fit_tolerance)
    };
    let mut pending = planar::edges(ring)
        .map(|(a, b)| source.edge_polygon(a, b))
        .collect::<Option<Vec<_>>>()?;
    let mut removed = BTreeSet::new();
    while let Some(id) = pending.pop() {
        if removed.contains(&id) || !coplanar(id) {
            continue;
        }
        if removed.len() >= options.max_boundary_vertices {
            return None;
        }
        removed.insert(id);
        for (a, b) in planar::edges(source.polygons[id]) {
            if let Some(uses) = source.incidence.get(&edge_key(a, b).0) {
                pending.extend(
                    uses.iter()
                        .map(|&(p, _)| p)
                        .filter(|p| !removed.contains(p)),
                );
            }
        }
    }
    let reversed = removed
        .iter()
        .map(|&id| {
            source.polygons[id]
                .iter()
                .rev()
                .copied()
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let loops = planar::boundary(std::iter::once(ring).chain(reversed.iter().map(Vec::as_slice)))?;
    let [path] = loops.as_slice() else {
        return None;
    };
    if path.len() > options.max_boundary_vertices {
        return None;
    }
    // A cutout must expose exactly one retained oriented source use per edge.
    if !planar::edges(path).all(|(a, b)| {
        let (key, forward) = edge_key(a, b);
        let Some(uses) = source.incidence.get(&key) else {
            return false;
        };
        let mut remaining = uses.iter().filter(|(p, _)| !removed.contains(p));
        remaining.next().is_some_and(|(_, dir)| *dir == forward) && remaining.next().is_none()
    }) {
        return None;
    }
    Some((path.clone(), removed))
}

fn opposed_paths(points: &[Point3], ring: &[usize]) -> Option<[Vec<usize>; 2]> {
    let cusps = (0..ring.len())
        .filter(|&i| {
            let p = points[ring[i]];
            (points[ring[(i + ring.len() - 1) % ring.len()]] - p)
                .dot(points[ring[(i + 1) % ring.len()]] - p)
                > 0.0
        })
        .collect::<Vec<_>>();
    let [a, b] = cusps.as_slice() else {
        return None;
    };
    let first = ring[*a..=*b].to_vec();
    let second = ring[*b..]
        .iter()
        .chain(&ring[..=*a])
        .rev()
        .copied()
        .collect::<Vec<_>>();
    (first.len() >= 2 && second.len() >= 2).then_some([first, second])
}

#[derive(Clone, Copy)]
struct Chart {
    center: Point3,
    axis: Vector3,
    plane: PlaneFrame,
    radius: f64,
}

impl Chart {
    fn fit(
        points: &[Point3],
        ids: &[usize],
        plane: PlaneFrame,
        axis: Vector3,
        limit: f64,
    ) -> Option<Self> {
        if plane.normal.dot(axis).abs() <= 0.01 {
            return None;
        }
        let (center, radius) = fit_circle(points, ids, axis)?;
        let center =
            center + axis * ((plane.origin - center).dot(plane.normal) / axis.dot(plane.normal));
        let result = Self {
            center,
            axis,
            plane,
            radius,
        };
        (radius.is_finite()
            && radius > limit
            && ids
                .iter()
                .all(|&v| (result.radial(points[v]).magnitude() - radius).abs() <= limit))
        .then_some(result)
    }

    fn radial(self, p: Point3) -> Vector3 {
        let d = p - self.center;
        d - self.axis * d.dot(self.axis)
    }

    fn ray(self, radial: Vector3) -> Vector3 {
        let unit = radial.normalize();
        unit - self.axis * (unit.dot(self.plane.normal) / self.axis.dot(self.plane.normal))
    }

    fn step(self, a: Point3, b: Point3) -> f64 {
        let (a, b) = (self.radial(a), self.radial(b));
        self.axis.dot(a.cross(b)).atan2(a.dot(b))
    }

    fn stations(self, points: &[Point3], path: &[usize], sign: f64) -> Option<Vec<f64>> {
        let mut result = vec![0.0];
        for pair in path.windows(2) {
            let d = self.step(points[pair[0]], points[pair[1]]) * sign;
            if !(d > 0.0 && d < std::f64::consts::PI) {
                return None;
            }
            result.push(result.last()? + d);
        }
        (*result.last()? < std::f64::consts::TAU).then_some(result)
    }
}

fn dot_interval(a: [Interval; 3], b: [Interval; 3]) -> Interval {
    (0..3).fold(Interval::point(0.0), |sum, i| {
        sum.add_outward(a[i].mul_outward(b[i]))
    })
}

// Certify the sign of the radial derivative over the whole search band.
// Work directly with the represented analytic profile, including oblique
// sections. A nonzero derivative and opposite endpoint signs imply one
// and only one root in the bounded interval.
fn radial_derivative(
    carrier: SurfaceCarrier,
    center: Point3,
    ray: Vector3,
    band: Interval,
) -> Option<Interval> {
    let (origin, axis, slope, major) = match carrier {
        SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            slope,
            ..
        } => (origin, axis, Some(slope), 0.0),
        SurfaceCarrier::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            ..
        } => (axial_center, axis, None, radial_center),
        SurfaceCarrier::Plane { .. } => return None,
    };
    let direction = [ray.x, ray.y, ray.z].map(Interval::point);
    let p = std::array::from_fn(|i| {
        Interval::point(center[i])
            .sub_outward(Interval::point(origin[i]))
            .add_outward(band.scale(ray[i]))
    });
    if slope.is_none() && major.abs() == 0.0 {
        return dot_interval(p, direction).checked_div(dot_interval(p, p).sqrt()?);
    }
    let a = [axis.x, axis.y, axis.z].map(Interval::point);
    let z = dot_interval(p, a);
    let dz = dot_interval(direction, a);
    let radial = std::array::from_fn(|i| p[i].sub_outward(a[i].mul_outward(z)));
    let dr = std::array::from_fn(|i| direction[i].sub_outward(a[i].mul_outward(dz)));
    let rho = radial
        .iter()
        .fold(Interval::point(0.0), |sum, v| sum.add_outward(v.square()))
        .sqrt()?;
    let d_rho = dot_interval(radial, dr).checked_div(rho)?;
    if let Some(slope) = slope {
        // Positive normalization does not change the derivative sign.
        return Some(d_rho.sub_outward(dz.scale(slope)));
    }
    let meridian = rho.sub_outward(Interval::point(major));
    Some(meridian.mul_outward(d_rho).add_outward(z.mul_outward(dz)))
}

fn section_at(
    chart: Chart,
    carrier: SurfaceCarrier,
    ray: Vector3,
    width: f64,
    tolerance: f64,
) -> Option<Point3> {
    let mut lo = chart.radius - width;
    let mut hi = chart.radius + width;
    if lo <= 0.0
        || !radial_derivative(carrier, chart.center, ray, Interval::range(lo, hi))?.directed()
    {
        return None;
    }
    let point = |rho| chart.center + ray * rho;
    let residual = |rho| carrier.signed_constraint(point(rho)).map(|(_, f)| f);
    let first = residual(lo)?;
    let last = residual(hi)?;
    if first == 0.0 || last == 0.0 || first.signum() == last.signum() {
        return None;
    }
    for _ in 0..64 {
        let t = lo.midpoint(hi);
        // Stop only when no representable interior midpoint remains.
        if t <= lo || t >= hi {
            break;
        }
        let f = residual(t)?;
        if f.abs() <= 16.0 * f64::EPSILON * chart.radius {
            return Some(point(t));
        }
        if f.signum() == first.signum() {
            lo = t;
        } else {
            hi = t;
        }
    }
    let t = lo.midpoint(hi);
    (residual(t)?.abs() <= tolerance).then_some(point(t))
}

#[derive(Clone)]
struct Station {
    ids: [Option<usize>; 2],
    points: [Point3; 2],
}

struct Proposal {
    plane: PlaneFrame,
    paths: [Vec<usize>; 2],
    removed: BTreeSet<usize>,
    regions: [usize; 2],
    geometry: StripGeometry,
    width: f64,
}

enum StripGeometry {
    Paired(Vec<Station>),
    Terminated(terminal::Plan),
}

fn sample_stations_with(
    points: &[Point3],
    paths: &[Vec<usize>; 2],
    chart: Chart,
    options: StripCompletionOptions,
    mut opposing: impl FnMut(Option<usize>, usize, Vector3) -> Option<Point3>,
) -> Option<Vec<Station>> {
    let sign = chart
        .step(points[paths[0][0]], points[paths[0][1]])
        .signum();
    let reference_angles = chart.stations(points, &paths[0], sign)?;
    let opposing_angles = chart.stations(points, &paths[1], sign)?;
    let tolerance = options
        .boundary
        .fit_tolerance
        .min(options.max_strip_width * 0.1);
    let angle_tolerance = tolerance / chart.radius;
    if (reference_angles.last()? - opposing_angles.last()?).abs() > angle_tolerance {
        return None;
    }
    let mut reference_index = 0;
    let mut opposing_index = 0;
    let mut output = Vec::new();
    while reference_index < reference_angles.len() || opposing_index < opposing_angles.len() {
        let (reference_angle, opposing_angle) = (
            reference_angles
                .get(reference_index)
                .copied()
                .unwrap_or(f64::INFINITY),
            opposing_angles
                .get(opposing_index)
                .copied()
                .unwrap_or(f64::INFINITY),
        );
        let take_a = reference_angle <= opposing_angle + angle_tolerance;
        let take_b = opposing_angle <= reference_angle + angle_tolerance;
        let ids = [
            take_a.then(|| paths[0][reference_index]),
            take_b.then(|| paths[1][opposing_index]),
        ];
        let endpoint = ids[0].is_some() && ids[0] == ids[1];
        if ids
            .iter()
            .flatten()
            .any(|id| Some(id) == paths[0].first() || Some(id) == paths[0].last())
            && !endpoint
        {
            return None;
        }
        let sample = points[ids[0].or(ids[1])?];
        let ray = chart.ray(chart.radial(sample));
        let reference = ids[0].map_or(chart.center + ray * chart.radius, |id| points[id]);
        let opposing = if endpoint {
            reference
        } else {
            opposing(ids[1], opposing_index, ray)?
        };
        output.push(Station {
            ids,
            points: [reference, opposing],
        });
        reference_index += usize::from(take_a);
        opposing_index += usize::from(take_b);
        if output.len() > options.boundary.max_boundary_vertices {
            return None;
        }
    }
    Some(output)
}

fn sample_stations(
    points: &[Point3],
    paths: &[Vec<usize>; 2],
    chart: Chart,
    other: SurfaceCarrier,
    options: StripCompletionOptions,
) -> Option<Vec<Station>> {
    sample_stations_with(points, paths, chart, options, |id, _, ray| {
        let root = section_at(
            chart,
            other,
            ray,
            options.max_strip_width,
            options.boundary.fit_tolerance,
        )?;
        if let Some(id) = id {
            let delta = point_distance(root, points[id])?;
            if delta > options.boundary.fit_tolerance {
                return None;
            }
            // Keep an existing station when its fitted root agrees to arithmetic precision.
            let scale = [root.x, root.y, root.z, chart.radius]
                .into_iter()
                .map(f64::abs)
                .fold(1.0_f64, f64::max);
            if delta <= 128.0 * f64::EPSILON * scale {
                return Some(points[id]);
            }
        }
        Some(root)
    })
}

fn fits(points: &[Point3], ids: &[usize], carrier: SurfaceCarrier, tolerance: f64) -> bool {
    ids.iter().all(|&id| {
        carrier
            .signed_constraint(points[id])
            .is_some_and(|(_, f)| f.abs() <= tolerance)
    })
}

fn find_proposals(
    index: &Index<'_>,
    ring: &[usize],
    options: StripCompletionOptions,
    trials: &mut usize,
) -> Option<Vec<Proposal>> {
    let points = &index.source.evidence.positions;
    let tolerance = options.boundary.fit_tolerance;
    let plane = PlaneFrame::from_ring(points, ring, tolerance)?;
    let (exposed, removed) = expose_paths(index, ring, plane, options.boundary)?;
    let mut candidates = cusped_proposals(index, &exposed, &removed, plane, options, trials);
    if candidates.is_empty() && *trials < options.boundary.max_trials {
        candidates.extend(terminal::proposals(
            index, &exposed, &removed, plane, options, trials,
        ));
    }
    Some(candidates)
}

fn cusped_proposals(
    index: &Index<'_>,
    exposed: &[usize],
    removed: &BTreeSet<usize>,
    plane: PlaneFrame,
    options: StripCompletionOptions,
    trials: &mut usize,
) -> Vec<Proposal> {
    let points = &index.source.evidence.positions;
    let tolerance = options.boundary.fit_tolerance;
    let Some(paths) = opposed_paths(points, exposed) else {
        return Vec::new();
    };
    let regions = paths
        .each_ref()
        .map(|p| index.supported_regions(p, removed));
    let mut candidates = Vec::<(f64, Proposal)>::new();
    'enumerate: for master in 0..2 {
        let ordered = [paths[master].clone(), paths[1 - master].clone()];
        for &r in &regions[master] {
            let Some(carrier @ SurfaceCarrier::LinearRevolution { axis, .. }) = index.carrier(r)
            else {
                continue;
            };
            if !fits(points, &ordered[0], carrier, tolerance) {
                continue;
            }
            let Some(chart) = Chart::fit(points, &ordered[0], plane, axis, tolerance) else {
                continue;
            };
            if options.max_strip_width >= chart.radius {
                continue;
            }
            // Do not admit a narrow-gap hypothesis if the original samples
            // are already too far apart in the common transverse chart.
            if ordered[1].iter().any(|&v| {
                (chart.radial(points[v]).magnitude() - chart.radius).abs()
                    > options.max_strip_width + tolerance
            }) {
                continue;
            }
            for &s in &regions[1 - master] {
                if *trials >= options.boundary.max_trials {
                    break 'enumerate;
                }
                *trials += 1;
                if r == s {
                    continue;
                }
                let Some(other) = index.carrier(s) else {
                    continue;
                };
                if matches!(other, SurfaceCarrier::Plane { .. })
                    || !fits(points, &ordered[1], other, tolerance)
                {
                    continue;
                }
                let Some(stations) = sample_stations(points, &ordered, chart, other, options)
                else {
                    continue;
                };
                let width = stations
                    .iter()
                    .map(|s| (chart.radial(s.points[0]) - chart.radial(s.points[1])).magnitude())
                    .fold(0.0_f64, f64::max);
                // Both paths must retain a resolvable separation.
                if width <= tolerance || width > options.max_strip_width {
                    continue;
                }
                let residual = ordered[0]
                    .iter()
                    .filter_map(|&id| carrier.signed_constraint(points[id]))
                    .chain(
                        ordered[1]
                            .iter()
                            .filter_map(|&id| other.signed_constraint(points[id])),
                    )
                    .map(|(_, f)| f.abs())
                    .fold(0.0_f64, f64::max);
                candidates.push((
                    residual,
                    Proposal {
                        plane,
                        paths: ordered.clone(),
                        removed: removed.clone(),
                        regions: [r, s],
                        geometry: StripGeometry::Paired(stations),
                        width,
                    },
                ));
            }
        }
    }
    candidates.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then_with(|| a.1.regions.cmp(&b.1.regions))
    });
    candidates
        .into_iter()
        .map(|(_, proposal)| proposal)
        .collect()
}

struct Applied {
    evidence: CompletedStrip,
    plane: PlaneFrame,
    fills: Vec<[usize; 3]>,
    original_ring: usize,
}

#[derive(Default)]
struct Edits {
    cuts: EdgeCuts,
    moved: BTreeSet<usize>,
    strip_vertices: BTreeSet<usize>,
    removed: BTreeSet<usize>,
    replacements: BTreeMap<usize, Vec<Vec<usize>>>,
    bounds: BTreeMap<usize, f64>,
    affected: FxHashSet<usize>,
}

type RefinedPath = (Vec<usize>, BTreeSet<usize>, EdgeCuts);

fn candidate_path(
    path: &[usize],
    samples: impl IntoIterator<Item = (Option<usize>, Point3)>,
    positions: &mut Vec<Point3>,
) -> Option<RefinedPath> {
    let mut chain = Vec::new();
    let mut moved = BTreeSet::new();
    let mut cuts = EdgeCuts::new();
    let mut start = None;
    let mut inserted = Vec::new();
    let mut witnessed = Vec::new();
    for (original, p) in samples {
        let id = if let Some(id) = original {
            if positions[id] != p {
                positions[id] = p;
                moved.insert(id);
            }
            witnessed.push(id);
            if let Some(a) = start
                && !inserted.is_empty()
            {
                let (key, forward) = edge_key(a, id);
                if !forward {
                    inserted.reverse();
                }
                if cuts.insert(key, std::mem::take(&mut inserted)).is_some() {
                    return None;
                }
            }
            start = Some(id);
            id
        } else {
            start?;
            let id = positions.len();
            positions.push(p);
            inserted.push(id);
            id
        };
        chain.push(id);
    }
    if !inserted.is_empty() || witnessed != path {
        return None;
    }
    Some((chain, moved, cuts))
}

fn candidate_chains(
    paths: &[Vec<usize>; 2],
    stations: &[Station],
    positions: &mut Vec<Point3>,
) -> Option<([Vec<usize>; 2], BTreeSet<usize>, EdgeCuts)> {
    let [a, b] = [0, 1].map(|side| {
        candidate_path(
            &paths[side],
            stations.iter().map(|s| (s.ids[side], s.points[side])),
            positions,
        )
    });
    let (a, mut moved, mut cuts) = a?;
    let (b, other_moved, other_cuts) = b?;
    if other_cuts.keys().any(|key| cuts.contains_key(key)) {
        return None;
    }
    moved.extend(other_moved);
    cuts.extend(other_cuts);
    Some(([a, b], moved, cuts))
}

fn strip_triangles(
    index: &Index<'_>,
    proposal: &Proposal,
    positions: &[Point3],
    chains: &[Vec<usize>; 2],
) -> Option<Vec<[usize; 3]>> {
    let (key, direction) = edge_key(proposal.paths[0][0], proposal.paths[0][1]);
    let forward = index
        .source
        .incidence
        .get(&key)?
        .iter()
        .find(|(id, _)| !proposal.removed.contains(id))?
        .1
        == direction;
    ribbon_triangles(positions, chains, proposal.plane, forward)
}

fn ribbon_triangles(
    positions: &[Point3],
    chains: &[Vec<usize>; 2],
    plane: PlaneFrame,
    forward: bool,
) -> Option<Vec<[usize; 3]>> {
    let [a, b] = chains;
    if a.len() != b.len() || a.len() < 3 || a.first() != b.first() || a.last() != b.last() {
        return None;
    }
    let (a, b) = if forward { (a, b) } else { (b, a) };
    let ring = a
        .iter()
        .rev()
        .chain(&b[1..b.len() - 1])
        .copied()
        .collect::<Vec<_>>();
    let projected = project(positions, plane.origin, plane.normal);
    let positive = planar::orientation(&projected, &ring)?;
    let mut triangles = Vec::new();
    for i in 0..a.len() - 1 {
        let mut cell = vec![a[i + 1], a[i], b[i], b[i + 1]];
        cell.dedup();
        if cell.first() == cell.last() {
            cell.pop();
        }
        match *cell.as_slice() {
            [a, b, c] => triangles.push([a, b, c]),
            [a, b, c, d] => triangles.extend([[a, b, c], [a, c, d]]),
            _ => return None,
        }
    }
    for &tri in &triangles {
        let [a, b, c] = tri.map(|id| projected[id]);
        let turn = planar::turn(a, b, c);
        if !turn.is_finite() || turn == 0.0 || (turn > 0.0) != positive {
            return None;
        }
        input_polygon_from_ids(positions, tri.to_vec(), 0, KERNEL_EPSILON).ok()?;
    }
    // A consistently oriented triangulated disk with a simple projected
    // boundary has degree one in its interior; no folded strip cells.
    let boundary = planar::boundary(triangles.iter().map(<[usize; 3]>::as_slice))?;
    let [actual] = boundary.as_slice() else {
        return None;
    };
    let expected = planar::edges(&ring).collect::<BTreeSet<_>>();
    (planar::edges(actual).collect::<BTreeSet<_>>() == expected).then_some(triangles)
}

fn observed_bound(
    index: &Index<'_>,
    proposal: &Proposal,
    positions: &[Point3],
    chains: &[Vec<usize>; 2],
) -> Option<f64> {
    let mut max = 0.0_f64;
    for &id in &proposal.removed {
        let mut best = f64::INFINITY;
        for &witness in chains.iter().flatten() {
            let bound = index.source.polygons[id]
                .iter()
                .try_fold(0.0_f64, |max, &v| {
                    Some(max.max(point_distance(index.source.point(v), positions[witness])?))
                })?;
            best = best.min(bound);
        }
        max = max.max(best);
    }
    // Every point of an observed source polygon is a convex combination
    // of its vertices. Its maximum distance to a fixed retained point on
    // the new planar domain is bounded by the maximum vertex distance.
    max.is_finite().then_some(max)
}

fn affected_retained_polygons(
    index: &Index<'_>,
    moved: &BTreeSet<usize>,
    cuts: &EdgeCuts,
    edits: &Edits,
) -> Option<BTreeSet<usize>> {
    let mut affected_polygons = BTreeSet::new();
    for &v in moved {
        affected_polygons.extend(index.vertex_uses[v].iter().copied());
    }
    for key in cuts.keys() {
        affected_polygons.extend(index.source.incidence.get(key)?.iter().map(|(id, _)| *id));
    }
    if affected_polygons
        .iter()
        .any(|id| edits.removed.contains(id))
    {
        return None;
    }
    Some(affected_polygons)
}

struct PreparedStrip {
    chains: [Vec<usize>; 2],
    moved: BTreeSet<usize>,
    cuts: EdgeCuts,
    fills: Vec<[usize; 3]>,
    stations: usize,
}

fn apply_proposal(
    index: &Index<'_>,
    proposal: &Proposal,
    positions: &mut Vec<Point3>,
    edits: &mut Edits,
    options: StripCompletionOptions,
    ring: usize,
) -> Option<Applied> {
    if proposal
        .removed
        .iter()
        .any(|id| edits.removed.contains(id) || edits.replacements.contains_key(id))
        || proposal
            .paths
            .iter()
            .flatten()
            .any(|id| edits.moved.contains(id))
    {
        return None;
    }
    // A temporary position table is a local transaction. Work on one
    // global candidate at a time; no complete source remesh per proposal.
    let mut trial = positions.clone();
    let prepared = match &proposal.geometry {
        StripGeometry::Paired(stations) => {
            let (chains, moved, cuts) = candidate_chains(&proposal.paths, stations, &mut trial)?;
            let fills = strip_triangles(index, proposal, &trial, &chains)?;
            PreparedStrip {
                chains,
                moved,
                cuts,
                fills,
                stations: stations.len(),
            }
        }
        StripGeometry::Terminated(plan) => terminal::prepare(proposal, plan, &mut trial)?,
    };
    let PreparedStrip {
        chains,
        moved,
        cuts,
        fills,
        stations,
    } = prepared;
    if moved.iter().any(|id| edits.strip_vertices.contains(id)) {
        return None;
    }
    if cuts.keys().any(|key| edits.cuts.contains_key(key)) {
        return None;
    }
    let affected_polygons = affected_retained_polygons(index, &moved, &cuts, edits)?;
    let mut combined = edits.cuts.clone();
    combined.extend(cuts);
    let limit = options
        .boundary
        .max_facet_displacement
        .min(options.boundary.chord_budget);
    let observed = match &proposal.geometry {
        StripGeometry::Paired(_) => observed_bound(index, proposal, &trial, &chains)?,
        StripGeometry::Terminated(_) => {
            terminal::observed_bound(index, proposal, &trial, &fills, options)?
        }
    };
    if observed > limit || observed >= options.boundary.chord_budget {
        return None;
    }
    let mut replacements = BTreeMap::new();
    let mut bounds = BTreeMap::new();
    for id in affected_polygons {
        if proposal.removed.contains(&id) {
            continue;
        }
        let (children, bound) = remesh_polygon(
            &index.source.evidence.positions,
            &trial,
            index.source.polygons[id],
            id,
            &combined,
        )?;
        if bound > limit || bound >= options.boundary.chord_budget {
            return None;
        }
        replacements.insert(id, children);
        bounds.insert(id, bound);
    }
    let subdivision = bounds.values().copied().fold(0.0_f64, f64::max);
    edits.affected.extend(chains.iter().flatten().copied());
    edits.affected.extend(moved.iter().copied());
    edits.affected.extend(
        proposal
            .removed
            .iter()
            .flat_map(|&id| index.source.polygons[id].iter().copied()),
    );
    edits
        .affected
        .extend(replacements.values().flatten().flatten().copied());
    edits.cuts = combined;
    edits.moved.extend(moved);
    edits
        .strip_vertices
        .extend(chains.iter().flatten().copied());
    edits.removed.extend(&proposal.removed);
    edits.replacements.extend(replacements);
    edits.bounds.extend(bounds);
    *positions = trial;
    let evidence = CompletedStrip {
        replaced_polygons: proposal
            .removed
            .iter()
            .map(|&id| index.source.evidence.provenance.original_polygon_ids[id])
            .collect(),
        carrier_regions: proposal.regions,
        stations,
        max_width: proposal.width,
        observed_planar_deviation: observed,
        subdivision_deviation: subdivision,
    };
    Some(Applied {
        evidence,
        plane: proposal.plane,
        fills,
        original_ring: ring,
    })
}

fn coplanar_clear(
    positions: &[Point3],
    facets: &Facets,
    strips: &[Applied],
    tolerance: f64,
) -> Option<()> {
    for strip in strips {
        let projected = project(positions, strip.plane.origin, strip.plane.normal);
        let coord = |id: usize| {
            let [x, y] = projected[id];
            robust::Coord { x, y }
        };
        let fills = strip.fills.iter().map(|t| t.map(coord)).collect::<Vec<_>>();
        let test = |ring: &[usize]| -> Option<()> {
            if !ring
                .iter()
                .all(|&id| strip.plane.height(positions[id]) <= tolerance)
            {
                return Some(());
            }
            let tris = triangulate_oriented(&projected, ring)?;
            if tris.iter().any(|t| {
                fills
                    .iter()
                    .any(|&f| planar_predicates::triangle_interiors_overlap(t.map(coord), f))
            }) {
                return None;
            }
            Some(())
        };
        for (ring, _) in facets {
            test(ring)?;
        }
        for other in strips {
            if other.original_ring == strip.original_ring {
                continue;
            }
            for tri in &other.fills {
                test(tri)?;
            }
        }
    }
    Some(())
}

fn unique_used_positions(positions: &[Point3], facets: &Facets) -> bool {
    let mut used = FxHashSet::default();
    let mut coordinates = FxHashMap::default();
    facets.iter().flat_map(|(p, _)| p.iter()).all(|&id| {
        if !used.insert(id) {
            return true;
        }
        let p = positions[id];
        let key = [p.x, p.y, p.z].map(|x| if x == 0.0 { 0 } else { x.to_bits() });
        coordinates.insert(key, id).is_none()
    })
}

fn retained_facets(index: &Index<'_>, edits: &mut Edits) -> Facets {
    let mut facets = Vec::new();
    for (id, &polygon) in index.source.polygons.iter().enumerate() {
        if edits.removed.contains(&id) {
            continue;
        }
        let origin = BoundaryPolygonOrigin::Source(
            index.source.evidence.provenance.original_polygon_ids[id],
        );
        if let Some(replacements) = edits.replacements.remove(&id) {
            facets.extend(replacements.into_iter().map(|p| (p, origin)));
        } else {
            facets.push((polygon.to_vec(), origin));
        }
    }
    facets
}

/// Generate one compatible batch of narrow partial-strip hypotheses.
///
/// Uses only source positions, directed incidence and independently recovered
/// curved carriers. The source remains immutable. No original missing CAD
/// domain, global solid occupancy or native export validity is implied.
///
/// # Errors
/// Invalid physical or work limits.
pub fn source_strip_completion_candidate(
    recovery: &RecoveredAnalyticMesh,
    options: StripCompletionOptions,
) -> Result<Option<StripCompletionCandidate>, AnalyticRecoveryError> {
    super::validate_options(options.boundary)?;
    if !options.max_strip_width.is_finite()
        || options.max_strip_width <= 0.0
        || options.boundary.fit_tolerance <= 0.0
    {
        return Err(AnalyticRecoveryError::InvalidOptions);
    }
    let Some(index) = Index::new(recovery) else {
        return Ok(None);
    };
    let mut positions = index.source.evidence.positions.clone();
    let mut edits = Edits::default();
    let mut strips = Vec::new();
    let mut trials = 0usize;
    let mut limited = false;
    for (i, ring) in index.source.loops.iter().enumerate() {
        if trials >= options.boundary.max_trials || strips.len() >= options.boundary.max_candidates
        {
            limited = true;
            break;
        }
        if ring.len() > options.boundary.max_boundary_vertices {
            limited = true;
            continue;
        }
        if let Some(proposals) = find_proposals(&index, ring, options, &mut trials) {
            for proposal in proposals {
                if let Some(strip) =
                    apply_proposal(&index, &proposal, &mut positions, &mut edits, options, i)
                {
                    strips.push(strip);
                    break;
                }
            }
        }
    }
    if strips.is_empty() {
        return Ok(None);
    }
    limited |= trials >= options.boundary.max_trials;
    let mut facets = retained_facets(&index, &mut edits);
    if coplanar_clear(&positions, &facets, &strips, options.boundary.fit_tolerance).is_none() {
        return Ok(None);
    }
    let completed = strips
        .iter()
        .map(|s| s.original_ring)
        .collect::<BTreeSet<_>>();
    let expected = index
        .source
        .loops
        .iter()
        .enumerate()
        .filter(|(i, _)| !completed.contains(i))
        .flat_map(|(_, ring)| planar::edges(ring))
        .collect::<BTreeSet<_>>();
    for strip in &strips {
        facets.extend(
            strip
                .fills
                .iter()
                .map(|t| (t.to_vec(), BoundaryPolygonOrigin::Completion)),
        );
    }
    let Some(remaining) = planar::boundary(facets.iter().map(|(r, _)| r.as_slice())) else {
        return Ok(None);
    };
    let remaining = remaining
        .iter()
        .flat_map(|r| planar::edges(r))
        .collect::<BTreeSet<_>>();
    if remaining != expected
        || !manifold_links(&facets, &edits.affected)
        || !unique_used_positions(&positions, &facets)
    {
        return Ok(None);
    }
    // A retained facet may be affected by two strips. Charge the final
    // combined affine bound for every reported strip, not a stale local
    // value measured before the second transaction.
    let final_bound = edits.bounds.values().copied().fold(0.0_f64, f64::max);
    let strips = strips
        .into_iter()
        .map(|mut strip| {
            strip.evidence.subdivision_deviation = final_bound;
            strip.evidence
        })
        .collect();
    let (mesh, polygon_origins) = assemble(&positions, facets);
    Ok(Some(StripCompletionCandidate {
        mesh,
        polygon_origins,
        strips,
        remaining_boundary_edges: remaining.len(),
        limited,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::{AnalyticRecoveryOptions, recover_analytic_mesh};
    use monstertruck_mesh::{Faces, StandardAttributes};

    fn arc(index: u32, segments: u32, offset: f64, z: f64) -> Point3 {
        if index == 0 {
            return Point3::new(1.0, 0.0, z);
        }
        if index == segments {
            return Point3::new(-1.0, 0.0, z);
        }
        let fraction = f64::from(index) / f64::from(segments);
        let start = (-offset).atan2(1.0);
        let t = fraction.mul_add((-2.0_f64).mul_add(start, std::f64::consts::PI), start);
        let radius = 1.0_f64.hypot(offset);
        Point3::new(radius * t.cos(), radius.mul_add(t.sin(), offset), z)
    }

    fn two_cylinders() -> PolygonMesh {
        let mut positions = vec![Point3::new(1.0, 0.0, 0.0), Point3::new(-1.0, 0.0, 0.0)];
        let mut faces = Vec::<Vec<usize>>::new();
        let mut paths = Vec::new();
        for (segments, offset, z0, z1) in [(16, 0.0, -1.0, 0.0), (13, 0.001, 0.0, 1.0)] {
            let mut rows = Vec::new();
            for z in [z0, z1] {
                let mut row = Vec::new();
                for i in 0..=segments {
                    if z == 0.0 && (i == 0 || i == segments) {
                        row.push(usize::from(i != 0));
                    } else {
                        row.push(positions.len());
                        positions.push(arc(i, segments, offset, z));
                    }
                }
                rows.push(row);
            }
            let a = &rows[0];
            let b = &rows[1];
            for i in 0..a.len() - 1 {
                faces.push(vec![a[i], a[i + 1], b[i + 1]]);
                faces.push(vec![a[i], b[i + 1], b[i]]);
            }
            faces.push(vec![a[a.len() - 1], a[0], b[0], b[b.len() - 1]]);
            if z1 == 0.0 {
                faces.push(a.iter().rev().copied().collect());
                paths.push(b.clone());
            } else {
                faces.push(b.clone());
                paths.push(a.clone());
            }
        }
        // A single observed bridge at one end; the other planar domain
        // is missing and the independently sampled polygon chords cross.
        faces.push(vec![paths[0][0], paths[0][1], paths[1][1]]);
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    fn policy() -> StripCompletionOptions {
        StripCompletionOptions {
            boundary: BoundaryCompletionOptions {
                fit_tolerance: 1e-7,
                max_facet_displacement: 0.4,
                chord_budget: 0.4,
                max_boundary_vertices: 128,
                max_trials: 256,
                max_candidates: 8,
            },
            max_strip_width: 0.004,
        }
    }

    #[test]
    fn strip_completion_merges_independent_station_grids() -> Result<(), &'static str> {
        let plane = PlaneFrame {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: Vector3::unit_z(),
        };
        let mut positions = vec![arc(0, 1, 0.0, 0.0), arc(1, 1, 0.0, 0.0)];
        let mut paths = [vec![0], vec![0]];
        for (side, count, offset) in [(0, 16, 0.0), (1, 13, 0.001)] {
            for i in 1..count {
                paths[side].push(positions.len());
                positions.push(arc(i, count, offset, 0.0));
            }
            paths[side].push(1);
        }
        let chart = Chart::fit(&positions, &paths[0], plane, Vector3::unit_z(), 1e-7)
            .ok_or("circular master")?;
        let carrier = SurfaceCarrier::LinearRevolution {
            origin: Point3::new(0.0, 0.001, 0.0),
            axis: Vector3::unit_z(),
            radius_at_origin: 1.0_f64.hypot(0.001),
            slope: 0.0,
        };
        let stations = sample_stations(&positions, &paths, chart, carrier, policy())
            .ok_or("merged angular stations")?;
        assert_eq!(stations.len(), paths[0].len() + paths[1].len() - 2);
        for side in 0..2 {
            assert_eq!(
                stations
                    .iter()
                    .filter_map(|s| s.ids[side])
                    .collect::<Vec<_>>(),
                paths[side]
            );
        }
        for station in stations.iter().skip(1).take(stations.len() - 2) {
            assert!(point_distance(station.points[0], station.points[1]).ok_or("distance")? > 0.0);
            let residual = carrier
                .signed_constraint(station.points[1])
                .ok_or("carrier")?
                .1;
            assert!(residual.abs() < 1e-12);
            assert!(chart.step(station.points[0], station.points[1]).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn strip_completion_closes_observed_partial_domain_without_merging_carriers()
    -> Result<(), Box<dyn std::error::Error>> {
        let mesh = two_cylinders();
        let analytic = AnalyticRecoveryOptions {
            source_chord_budget: Some(0.4),
            ..Default::default()
        };
        let recovery = recover_analytic_mesh(&mesh, &analytic)?;
        let result = source_strip_completion_candidate(&recovery, policy())?
            .ok_or("source-backed partial strip")?;
        assert_eq!(result.strips.len(), 1);
        assert_eq!(result.remaining_boundary_edges, 0);
        assert_eq!(result.strips[0].replaced_polygons.len(), 1);
        assert!(result.strips[0].max_width > 0.001);
        assert!(result.strips[0].subdivision_deviation < 0.02);
        let expected = 2 * (result.strips[0].stations - 2);
        assert_eq!(
            result
                .polygon_origins
                .iter()
                .filter(|o| **o == BoundaryPolygonOrigin::Completion)
                .count(),
            expected
        );
        Ok(())
    }
}
