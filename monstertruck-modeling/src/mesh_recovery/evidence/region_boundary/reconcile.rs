//! Source-backed planar repair proposals and shared point reconciliation.
//! Original evidence stays immutable. An approximation is applied only if
//! every affected source vertex can meet all of its incident carriers.

use super::curve_evidence::measure_path_curves;
use super::{
    RegionBoundaryError, RegionBoundaryIndex, SharedTrimGeometry, SharedTrimOptions,
    SurfaceCarrier, SurfaceRegionPartition, trim_intersections::supplied_circles,
};
use crate::mesh_recovery::{
    MeshCarrierEvidence,
    seams::{oriented_polygon_area, scaled_area},
};
use crate::{Point3, Vector3};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::Arc;

/// Explicit policy for changing the source geometry. Independent trim-fit
/// tolerances remain separate and are never inflated by this budget.
#[derive(Clone, Copy, Debug)]
pub struct ReconciliationOptions {
    /// Maximum Euclidean displacement of each original source vertex.
    pub max_displacement: f64,
    /// Angular resolution for treating independently fitted planes as parallel.
    pub parallel_angle_tolerance: f64,
    /// Maximum deviation of original oriented planar support normals.
    pub max_normal_angle: f64,
    /// Numerical intersection residual allowed after reconciliation.
    pub intersection_tolerance: f64,
}

/// One accepted independently anchored plane and its original ownership.
#[derive(Clone, Debug)]
pub struct ReconciledPlane {
    /// Active region ID after consolidation.
    pub region: usize,
    /// Original support IDs consolidated into this region.
    pub supports: Vec<usize>,
    /// Final offset of the plane along its independently observed normal.
    pub normal_shift: f64,
    /// Maximum original point-to-plane residual over its source vertices.
    pub max_plane_residual: f64,
}

/// A reconciled partition sharing unmodified source coordinates; source IDs unchanged.
#[derive(Debug)]
pub struct ReconciledPartition {
    /// Selected carriers and regenerated exact source contact graph.
    pub partition: SurfaceRegionPartition,
    /// Reconciled source vertices indexed by original canonical ID.
    pub positions: Arc<Vec<Point3>>,
    /// Accepted planar consolidations.
    pub planes: Vec<ReconciledPlane>,
    /// Maximum source-to-reconciled point distance.
    pub max_displacement: f64,
    /// Number of rejected anchored plane candidates.
    pub rejected: usize,
}

#[derive(Clone, Copy)]
struct PlaneSeed {
    origin: Point3,
    normal: Vector3,
    region: usize,
}

impl RegionBoundaryIndex<'_> {
    /// Reconcile planar fallback regions using circular constraints from
    /// independently recovered neighboring carriers. All source ownership
    /// and winding are preserved. The result shares source positions until displacement is required.
    ///
    /// # Errors
    /// Invalid budgets or inconsistent partition data return an error.
    pub fn reconcile_planes(
        &self,
        partition: SurfaceRegionPartition,
        trim_options: SharedTrimOptions,
        options: ReconciliationOptions,
    ) -> Result<ReconciledPartition, RegionBoundaryError> {
        if !options.max_displacement.is_finite()
            || options.max_displacement <= 0.0
            || !options.parallel_angle_tolerance.is_finite()
            || options.parallel_angle_tolerance <= 0.0
            || options.parallel_angle_tolerance >= options.max_normal_angle
            || !options.max_normal_angle.is_finite()
            || !(0.0..std::f64::consts::FRAC_PI_2).contains(&options.max_normal_angle)
            || !options.intersection_tolerance.is_finite()
            || options.intersection_tolerance <= 0.0
            || partition.region_by_support.len() != self.evidence.planar_supports.len()
            || *partition.contacts != self.partition_contacts(&partition.region_by_polygon)?
            || self
                .evidence
                .source_planar_support
                .iter()
                .zip(partition.region_by_polygon.iter())
                .any(|(&support, &region)| {
                    partition.region_by_support.get(support) != Some(&region)
                })
        {
            return Err(RegionBoundaryError::InvalidPartition);
        }
        let seeds = self.plane_seeds(&partition, trim_options, options);
        let mut result = ReconciledPartition {
            partition,
            positions: self.evidence.source.positions.clone(),
            planes: Vec::new(),
            max_displacement: 0.0,
            rejected: 0,
        };
        let incidence = self.vertex_supports()?;
        for seed in seeds {
            if !matches!(
                result.partition.carriers.get(seed.region),
                Some(Some(SurfaceCarrier::Plane { .. }))
            ) {
                continue;
            }
            let Some(proposal) = self.grow_plane(&result.partition, seed, options) else {
                continue;
            };
            if !self.apply_plane(
                &mut result,
                proposal,
                seed,
                &incidence,
                trim_options,
                options,
            )? {
                result.rejected += 1;
            }
        }
        if !Arc::ptr_eq(&result.positions, &self.evidence.source.positions)
            && result.positions == self.evidence.source.positions
        {
            result.positions = self.evidence.source.positions.clone();
        }
        Ok(result)
    }

    fn plane_seeds(
        &self,
        partition: &SurfaceRegionPartition,
        trim: SharedTrimOptions,
        options: ReconciliationOptions,
    ) -> Vec<PlaneSeed> {
        let mut seeds = Vec::new();
        for path in &partition.contacts.paths {
            let Some(right) = path.regions.1 else {
                continue;
            };
            let Some(a) = partition.carriers.get(path.regions.0).copied().flatten() else {
                continue;
            };
            let Some(b) = partition.carriers.get(right).copied().flatten() else {
                continue;
            };
            let (region, normal, curved, plane) = match (a, b) {
                (SurfaceCarrier::Plane { normal, .. }, other)
                    if !matches!(other, SurfaceCarrier::Plane { .. }) =>
                {
                    (path.regions.0, normal, other, a)
                }
                (other, SurfaceCarrier::Plane { normal, .. })
                    if !matches!(other, SurfaceCarrier::Plane { .. }) =>
                {
                    (right, normal, other, b)
                }
                _ => continue,
            };
            let Some(ids) = path.ordered_vertices() else {
                continue;
            };
            // A source-supported circle, rather than an arbitrary plane
            // passing through the endpoints, anchors this candidate.
            let Some(mut fit) = measure_path_curves(&self.evidence.source.positions, &ids) else {
                continue;
            };
            for circle in supplied_circles(
                &self.evidence.source.positions,
                &ids,
                &[curved, plane],
                trim.absolute_tolerance,
            ) {
                fit.circle = Some(circle);
                if plane
                    .measure(&fit)
                    .circle
                    .is_some_and(|r| r.upper_bound <= trim.absolute_tolerance)
                {
                    continue;
                }
                if !curved
                    .measure(&fit)
                    .circle
                    .is_some_and(|r| r.upper_bound <= trim.absolute_tolerance)
                    || circle.max_step_radians
                        > std::f64::consts::FRAC_PI_2 + trim.relative_tolerance
                    || circle.normal.cross(&normal).norm() > options.max_normal_angle.sin()
                {
                    continue;
                }
                let normal = if circle.normal.dot(&normal) < 0.0 {
                    -circle.normal
                } else {
                    circle.normal
                };
                seeds.push(PlaneSeed {
                    origin: circle.center,
                    normal,
                    region,
                });
            }
        }
        seeds
    }

    fn vertex_supports(&self) -> Result<Vec<Vec<usize>>, RegionBoundaryError> {
        let mut result = vec![Vec::new(); self.evidence.source.positions.len()];
        for (id, support) in self.evidence.planar_supports.iter().enumerate() {
            for &polygon in &support.source_face_indices {
                for &vertex in self
                    .evidence
                    .source_polygon_vertices(polygon)
                    .ok_or(RegionBoundaryError::InvalidEvidence)?
                {
                    result
                        .get_mut(vertex)
                        .ok_or(RegionBoundaryError::InvalidEvidence)?
                        .push(id);
                }
            }
        }
        for row in &mut result {
            row.sort_unstable();
            row.dedup();
        }
        Ok(result)
    }

    fn grow_plane(
        &self,
        partition: &SurfaceRegionPartition,
        seed: PlaneSeed,
        options: ReconciliationOptions,
    ) -> Option<ReconciledPlane> {
        let mut groups = BTreeMap::<usize, Vec<usize>>::new();
        for (support, &region) in partition.region_by_support.iter().enumerate() {
            groups.entry(region).or_default().push(support);
        }
        let mut regions = BTreeSet::new();
        let mut visited = BTreeSet::from([seed.region]);
        let mut queue = VecDeque::from([seed.region]);
        let mut max_plane_residual = 0.0_f64;
        while let Some(region) = queue.pop_front() {
            let Some(SurfaceCarrier::Plane { origin, normal }) = partition.carriers[region] else {
                continue;
            };
            let angle = normal
                .cross(&seed.normal)
                .norm()
                .atan2(normal.dot(&seed.normal));
            if angle > options.max_normal_angle {
                continue;
            }
            // Do not absorb a separately resolved parallel plane, even
            // when its separation lies inside the displacement budget.
            if angle <= options.parallel_angle_tolerance
                && (origin - seed.origin).dot(&seed.normal).abs() > options.intersection_tolerance
            {
                continue;
            }
            let supports = &groups[&region];
            let mut residual = 0.0_f64;
            for &id in supports {
                let support = &self.evidence.planar_supports[id];
                if support
                    .normal
                    .cross(&seed.normal)
                    .norm()
                    .atan2(support.normal.dot(&seed.normal))
                    + support.max_normal_angle_radians
                    > options.max_normal_angle
                {
                    residual = f64::INFINITY;
                    break;
                }
                for &polygon in &support.source_face_indices {
                    for &v in self.evidence.source_polygon_vertices(polygon)? {
                        residual = residual.max(
                            (self.evidence.source.positions[v] - seed.origin)
                                .dot(&seed.normal)
                                .abs(),
                        );
                    }
                }
            }
            if residual > options.max_displacement {
                continue;
            }
            max_plane_residual = max_plane_residual.max(residual);
            regions.insert(region);
            for &id in supports {
                for &interface in &self.evidence.support_interface_indices[id] {
                    let [a, b] = self.evidence.support_interfaces[interface].supports;
                    let neighbor = partition.region_by_support[if a == id { b } else { a }];
                    if visited.insert(neighbor) {
                        queue.push_back(neighbor);
                    }
                }
            }
        }
        if regions.len() < 2 || max_plane_residual <= options.intersection_tolerance {
            return None;
        }
        let mut supports = regions
            .iter()
            .flat_map(|id| groups[id].iter().copied())
            .collect::<Vec<_>>();
        supports.sort_unstable();
        let boundary = self.boundary(&supports).ok()?;
        if !boundary.pinched_vertices.is_empty() {
            return None;
        }
        if !self.plane_has_anchors(partition, &regions, seed, options.intersection_tolerance) {
            return None;
        }
        Some(ReconciledPlane {
            region: supports[0],
            supports,
            max_plane_residual,
            normal_shift: 0.0,
        })
    }

    fn plane_has_anchors(
        &self,
        partition: &SurfaceRegionPartition,
        regions: &BTreeSet<usize>,
        seed: PlaneSeed,
        tolerance: f64,
    ) -> bool {
        // Require at least three noncollinear independently anchored
        // samples across the entire connected proposed plane region.
        let mut anchors = BTreeSet::new();
        for path in &partition.contacts.paths {
            let Some(right) = path.regions.1 else {
                continue;
            };
            let other = if regions.contains(&path.regions.0) {
                right
            } else if regions.contains(&right) {
                path.regions.0
            } else {
                continue;
            };
            let Some(carrier) = partition.carriers[other] else {
                continue;
            };
            if matches!(carrier, SurfaceCarrier::Plane { .. }) {
                continue;
            }
            for edge in &path.edges {
                for v in edge.vertices {
                    if (self.evidence.source.positions[v] - seed.origin)
                        .dot(&seed.normal)
                        .abs()
                        <= tolerance
                    {
                        anchors.insert(v);
                    }
                }
            }
        }
        noncollinear(&self.evidence.source.positions, &anchors, tolerance)
    }

    fn apply_plane(
        &self,
        result: &mut ReconciledPartition,
        mut proposal: ReconciledPlane,
        seed: PlaneSeed,
        incidence: &[Vec<usize>],
        trim: SharedTrimOptions,
        options: ReconciliationOptions,
    ) -> Result<bool, RegionBoundaryError> {
        let region = proposal.region;
        let old_regions = proposal
            .supports
            .iter()
            .map(|&id| result.partition.region_by_support[id])
            .collect::<BTreeSet<_>>();
        let constraints =
            self.plane_constraints(result, &proposal.supports, &old_regions, incidence)?;
        let Some(placement) = place_plane(seed, &constraints, options) else {
            return Ok(false);
        };
        let carrier = placement.carrier;
        let mut changes = placement.changes;
        proposal.normal_shift = placement.shift;
        proposal.max_plane_residual = constraints
            .iter()
            .map(|c| {
                carrier
                    .measure_segment(c.source, c.source)
                    .map_or(f64::INFINITY, |r| r.witnessed_max)
            })
            .fold(0.0_f64, f64::max);
        let mut touched = BTreeSet::new();
        let mut affected_supports = BTreeSet::new();
        for &(v, _, displacement) in &changes {
            if displacement > options.intersection_tolerance {
                touched.insert(v);
                affected_supports.extend(incidence[v].iter().copied());
            }
        }
        changes.retain(|(vertex, point, _)| result.positions[*vertex] != *point);
        let (partition, new_quality) = {
            let trial = PositionTrial::new(&mut result.positions, &mut changes);
            let positions = trial.positions();
            if !preserves_polygon_orientation(self.evidence, positions, &affected_supports) {
                return Ok(false);
            }
            let partition = self.consolidate_plane_partition(
                &result.partition,
                &proposal,
                &old_regions,
                carrier,
            )?;
            let quality = contact_quality(
                &partition,
                positions,
                &self.evidence.source.positions,
                &BTreeSet::from([region]),
                &touched,
                trim,
            );
            (partition, quality)
        };
        let old_quality = contact_quality(
            &result.partition,
            &result.positions,
            &self.evidence.source.positions,
            &old_regions,
            &touched,
            trim,
        );
        if !new_quality.improves(&old_quality) {
            return Ok(false);
        }
        if !changes.is_empty() {
            let positions = Arc::make_mut(&mut result.positions);
            for (vertex, point, _) in changes {
                positions[vertex] = point;
            }
        }
        result.partition = partition;
        result.max_displacement = result
            .positions
            .iter()
            .zip(self.evidence.source.positions.iter())
            .map(|(p, q)| (*p - *q).norm())
            .fold(0.0_f64, f64::max);
        result.planes.push(proposal);
        Ok(true)
    }

    fn plane_constraints(
        &self,
        result: &ReconciledPartition,
        supports: &[usize],
        old_regions: &BTreeSet<usize>,
        incidence: &[Vec<usize>],
    ) -> Result<Vec<VertexConstraints>, RegionBoundaryError> {
        let mut vertices = BTreeSet::new();
        for &id in supports {
            for &polygon in &self.evidence.planar_supports[id].source_face_indices {
                vertices.extend(
                    self.evidence
                        .source_polygon_vertices(polygon)
                        .ok_or(RegionBoundaryError::InvalidEvidence)?
                        .iter()
                        .copied(),
                );
            }
        }
        let mut constraints = Vec::new();
        for v in vertices {
            let neighbors = incidence[v]
                .iter()
                .map(|&id| result.partition.region_by_support[id])
                .collect::<BTreeSet<_>>();
            let other = neighbors
                .difference(old_regions)
                .map(|id| {
                    result.partition.carriers[*id].ok_or(RegionBoundaryError::InvalidPartition)
                })
                .collect::<Result<Vec<_>, _>>()?;
            constraints.push(VertexConstraints {
                vertex: v,
                source: self.evidence.source.positions[v],
                others: other,
            });
        }
        Ok(constraints)
    }

    fn consolidate_plane_partition(
        &self,
        before: &SurfaceRegionPartition,
        proposal: &ReconciledPlane,
        old_regions: &BTreeSet<usize>,
        carrier: SurfaceCarrier,
    ) -> Result<SurfaceRegionPartition, RegionBoundaryError> {
        let mut carriers = before.carriers.as_ref().clone();
        for &old in old_regions {
            carriers[old] = None;
        }
        carriers[proposal.region] = Some(carrier);
        let mut region_by_support = before.region_by_support.as_ref().clone();
        for &support in &proposal.supports {
            region_by_support[support] = proposal.region;
        }
        let region_by_polygon = self
            .evidence
            .source_planar_support
            .iter()
            .map(|&support| region_by_support[support])
            .collect::<Vec<_>>();
        let contacts = self.partition_contacts(&region_by_polygon)?;
        let consolidated_supports = carriers.len() - carriers.iter().flatten().count();
        Ok(SurfaceRegionPartition {
            selected_proposals: before.selected_proposals.clone(),
            region_by_support: region_by_support.into(),
            region_by_polygon: region_by_polygon.into(),
            carriers: carriers.into(),
            contacts: contacts.into(),
            consolidated_supports,
            exact_components: before.exact_components,
            limited_components: before.limited_components,
        })
    }
}

pub(super) fn preserves_polygon_orientation(
    evidence: &super::MeshEvidence,
    positions: &[Point3],
    supports: &BTreeSet<usize>,
) -> bool {
    preserves_polygon_orientation_with(evidence, |id| positions[id], supports)
}

pub(super) fn preserves_polygon_orientation_with(
    evidence: &super::MeshEvidence,
    point: impl Fn(usize) -> Point3,
    supports: &BTreeSet<usize>,
) -> bool {
    supports.iter().all(|&support| {
        evidence.planar_supports[support]
            .source_face_indices
            .iter()
            .all(|&polygon| {
                let Some(ids) = evidence.source_polygon_vertices(polygon) else {
                    return false;
                };
                let Some((old, _)) = scaled_area(oriented_polygon_area(
                    ids.iter().map(|&id| evidence.source.positions[id]),
                )) else {
                    return false;
                };
                let Some((new, _)) =
                    scaled_area(oriented_polygon_area(ids.iter().map(|&id| point(id))))
                else {
                    return false;
                };
                new.dot(&old) > 0.0
                    && ids
                        .iter()
                        .zip(ids.iter().cycle().skip(1))
                        .all(|(&a, &b)| point(a) != point(b))
            })
    })
}

#[derive(Default)]
struct ContactQuality {
    unresolved: BTreeSet<[usize; 2]>,
    noncircular: BTreeSet<[usize; 2]>,
}

fn contact_quality(
    partition: &SurfaceRegionPartition,
    points: &[Point3],
    source: &[Point3],
    regions: &BTreeSet<usize>,
    vertices: &BTreeSet<usize>,
    trim: SharedTrimOptions,
) -> ContactQuality {
    let mut quality = ContactQuality::default();
    for path in &partition.contacts.paths {
        if !regions.contains(&path.regions.0)
            && !path.regions.1.is_some_and(|r| regions.contains(&r))
            && !path
                .edges
                .iter()
                .any(|e| e.vertices.iter().any(|v| vertices.contains(v)))
        {
            continue;
        }
        let carriers = std::iter::once(path.regions.0)
            .chain(path.regions.1)
            .filter_map(|id| partition.carriers[id])
            .collect::<Vec<_>>();
        if let Some(fit) = path.segment_analytic_trims(points, source, &carriers, trim) {
            for piece in fit.pieces {
                let target = match piece.geometry {
                    SharedTrimGeometry::Unresolved => &mut quality.unresolved,
                    SharedTrimGeometry::Conic(_)
                    | SharedTrimGeometry::ToroidalSection(_)
                    | SharedTrimGeometry::LinearSection(_) => &mut quality.noncircular,
                    _ => continue,
                };
                for offset in 0..piece.edge_count {
                    let edge = path.edges[(piece.first_edge + offset) % path.edges.len()];
                    target.insert(super::edge_key(edge.vertices[0], edge.vertices[1]).0);
                }
            }
        } else {
            quality.unresolved.extend(
                path.edges
                    .iter()
                    .map(|e| super::edge_key(e.vertices[0], e.vertices[1]).0),
            );
        }
    }
    quality
}

impl ContactQuality {
    fn improves(&self, before: &Self) -> bool {
        // Independently circle-anchored, displacement-bounded planar repair
        // may replace an already valid noncircular trim by a simpler circular
        // ring (needed by periodic charts). Never introduce unresolved edges.
        // When unresolved coverage is unchanged, require a strict reduction
        // of noncircular edges without introducing new noncircular seams.
        self.unresolved.is_subset(&before.unresolved)
            && (self.unresolved.len() < before.unresolved.len()
                || (self.noncircular.is_subset(&before.noncircular)
                    && self.noncircular.len() < before.noncircular.len()))
    }
}

/// Temporarily apply the proposed coordinates by swapping them with the
/// current coordinates. The existing proposal buffer is also the undo log.
/// Both the current position table and proposal are restored on drop,
/// including early rejection or failure while validating the trial.
struct PositionTrial<'a> {
    positions: &'a mut Arc<Vec<Point3>>,
    changes: &'a mut [(usize, Point3, f64)],
}

impl<'a> PositionTrial<'a> {
    fn new(positions: &'a mut Arc<Vec<Point3>>, changes: &'a mut [(usize, Point3, f64)]) -> Self {
        if !changes.is_empty() {
            let buffer = Arc::make_mut(positions);
            for (vertex, point, _) in &mut *changes {
                std::mem::swap(&mut buffer[*vertex], point);
            }
        }
        Self { positions, changes }
    }

    fn positions(&self) -> &[Point3] { self.positions.as_slice() }
}

impl Drop for PositionTrial<'_> {
    fn drop(&mut self) {
        if !self.changes.is_empty() {
            let buffer = Arc::make_mut(self.positions);
            for (vertex, point, _) in self.changes.iter_mut().rev() {
                std::mem::swap(&mut buffer[*vertex], point);
            }
        }
    }
}

struct VertexConstraints {
    vertex: usize,
    source: Point3,
    others: Vec<SurfaceCarrier>,
}

struct PlanePlacement {
    carrier: SurfaceCarrier,
    shift: f64,
    changes: Vec<(usize, Point3, f64)>,
    max_displacement: f64,
    squared_displacement: f64,
}

// Exact interval for a plane to intersect the displacement ball around a
// source vertex while satisfying all *linear* neighboring constraints.
// Nonlinear surfaces are checked by the full iterative solver afterwards.
fn admissible_offsets(
    seed: PlaneSeed,
    constraints: &[VertexConstraints],
    options: ReconciliationOptions,
) -> Option<[f64; 2]> {
    let mut range = [f64::NEG_INFINITY, f64::INFINITY];
    for c in constraints {
        let mut basis = Vec::new();
        let mut offset = Vector3::new(0.0, 0.0, 0.0);
        for &carrier in &c.others {
            let SurfaceCarrier::Plane { origin, normal } = carrier else {
                continue;
            };
            let residual = (c.source + offset - origin).dot(&normal);
            let independent = orthogonal_component(normal, &basis);
            let length = independent.norm();
            if length > options.parallel_angle_tolerance {
                let direction = independent / length;
                offset -= direction * (residual / length);
                basis.push(direction);
            } else if residual.abs() > options.intersection_tolerance {
                return None;
            }
        }
        let available = options
            .max_displacement
            .mul_add(options.max_displacement, -offset.norm_squared());
        if available < 0.0 {
            return None;
        }
        let center = (c.source + offset - seed.origin).dot(&seed.normal);
        let span = available.sqrt() * orthogonal_component(seed.normal, &basis).norm();
        // Several fully constrained corner vertices may give a
        // zero-width interval. Preserve the intersection under the
        // declared numerical residual, not bitwise equality of offsets.
        range[0] = range[0].max(center - span - options.intersection_tolerance);
        range[1] = range[1].min(center + span + options.intersection_tolerance);
    }
    (range[0] <= range[1]).then_some(range)
}

fn orthogonal_component(vector: Vector3, basis: &[Vector3]) -> Vector3 {
    basis
        .iter()
        .fold(vector, |v, &axis| v - axis * v.dot(&axis))
}

fn place_plane(
    seed: PlaneSeed,
    constraints: &[VertexConstraints],
    options: ReconciliationOptions,
) -> Option<PlanePlacement> {
    let [lower, upper] = admissible_offsets(seed, constraints, options)?;
    let mut offsets = constraints
        .iter()
        .map(|c| {
            (c.source - seed.origin)
                .dot(&seed.normal)
                .clamp(lower, upper)
        })
        .collect::<Vec<_>>();
    offsets.extend([
        lower,
        upper,
        lower.midpoint(upper),
        0.0_f64.clamp(lower, upper),
    ]);
    offsets.sort_unstable_by(f64::total_cmp);
    offsets.dedup_by(|a, b| (*a - *b).abs() <= options.intersection_tolerance * 0.1);
    // Include the minimax offset for the linearized constraint system.
    // A bracket is refined only on feasible evaluations; no untested
    // approximation can be committed.
    let mut best = None;
    for shift in offsets {
        consider_placement(&mut best, seed, constraints, options, shift);
    }
    if let Some(current) = &best {
        let mut a = lower;
        let mut b = upper;
        let mut center = current.shift;
        for _ in 0..12 {
            let x = a.midpoint(center);
            let y = center.midpoint(b);
            consider_placement(&mut best, seed, constraints, options, x);
            consider_placement(&mut best, seed, constraints, options, y);
            let next = best.as_ref()?.shift;
            if next < center {
                b = center;
            } else if next > center {
                a = center;
            } else {
                a = x;
                b = y;
            }
            center = next;
        }
    }
    best
}

fn consider_placement(
    best: &mut Option<PlanePlacement>,
    seed: PlaneSeed,
    constraints: &[VertexConstraints],
    options: ReconciliationOptions,
    shift: f64,
) {
    let carrier = SurfaceCarrier::Plane {
        origin: seed.origin + seed.normal * shift,
        normal: seed.normal,
    };
    let mut changes = Vec::with_capacity(constraints.len());
    let mut maximum = 0.0_f64;
    let mut squared = 0.0_f64;
    for c in constraints {
        let mut carriers = c.others.clone();
        carriers.push(carrier);
        let Some(point) = reconcile_point(c.source, &carriers, options) else {
            return;
        };
        let displacement = (point - c.source).norm();
        maximum = maximum.max(displacement);
        squared = displacement.mul_add(displacement, squared);
        if best.as_ref().is_some_and(|b| maximum > b.max_displacement) {
            return;
        }
        changes.push((c.vertex, point, displacement));
    }
    if best.as_ref().is_none_or(|b| {
        maximum
            .total_cmp(&b.max_displacement)
            .then(squared.total_cmp(&b.squared_displacement))
            .is_lt()
    }) {
        *best = Some(PlanePlacement {
            carrier,
            shift,
            changes,
            max_displacement: maximum,
            squared_displacement: squared,
        });
    }
}

fn noncollinear(points: &[Point3], ids: &BTreeSet<usize>, tolerance: f64) -> bool {
    let Some(&first) = ids.first() else {
        return false;
    };
    let origin = points[first];
    let Some(direction) = ids
        .iter()
        .map(|&id| points[id] - origin)
        .max_by(|a, b| a.norm_squared().total_cmp(&b.norm_squared()))
    else {
        return false;
    };
    let span = direction.norm();
    span > tolerance
        && ids
            .iter()
            .any(|&id| direction.cross(&(points[id] - origin)).norm() > tolerance * span)
}

pub(super) fn reconcile_point(
    source: Point3,
    carriers: &[SurfaceCarrier],
    options: ReconciliationOptions,
) -> Option<Point3> {
    if let Some(point) = reconcile_from(source, source, carriers, options) {
        return Some(point);
    }
    // Analytic proposals escape a rank-deficient near-tangent linearization.
    // Every candidate still has to satisfy the entire incident constraint set.
    carriers
        .iter()
        .flat_map(|&curved| {
            carriers
                .iter()
                .filter_map(move |&plane| curved.plane_intersection_seeds(plane, source))
                .flatten()
        })
        .filter_map(|seed| reconcile_from(source, seed, carriers, options))
        .min_by(|a, b| {
            (a - source)
                .norm_squared()
                .total_cmp(&(b - source).norm_squared())
        })
}

// Gauss-Newton with a rank-revealing orthogonal constraint basis in R³.
// Near-dependent directions do not add unstable displacement components.
fn reconcile_from(
    source: Point3,
    mut point: Point3,
    carriers: &[SurfaceCarrier],
    options: ReconciliationOptions,
) -> Option<Point3> {
    let displacement = (point - source).norm();
    if !displacement.is_finite() || displacement > options.max_displacement {
        return None;
    }
    for _ in 0..16 {
        let mut basis = Vec::<(Vector3, f64)>::new();
        let mut maximum = 0.0_f64;
        for &carrier in carriers {
            let (normal, error) = carrier.signed_constraint(point)?;
            if !error.is_finite() {
                return None;
            }
            maximum = maximum.max(error.abs());
            let (orthogonal, rhs) =
                basis
                    .iter()
                    .fold((normal, -error), |(n, r), &(axis, value)| {
                        let projection = n.dot(&axis);
                        (n - axis * projection, (-projection).mul_add(value, r))
                    });
            let length = orthogonal.norm();
            if length > options.parallel_angle_tolerance {
                basis.push((orthogonal / length, rhs / length));
            }
        }
        if maximum <= options.intersection_tolerance {
            return Some(point);
        }
        let delta = basis
            .iter()
            .fold(Vector3::new(0.0, 0.0, 0.0), |sum, &(axis, value)| {
                sum + axis * value
            });
        point += delta;
        let displacement = (point - source).norm();
        if !displacement.is_finite() || displacement > options.max_displacement {
            return None;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn options() -> ReconciliationOptions {
        ReconciliationOptions {
            max_displacement: 0.0055,
            max_normal_angle: 0.01,
            parallel_angle_tolerance: 1.0e-8,
            intersection_tolerance: 1.0e-9,
        }
    }

    #[test]
    fn cyclic_skinny_facet_reconciliation_preserves_exact_orientation()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::{EvidenceOptions, analyze_mesh_evidence};
        use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

        // det[(0,1)-(M,M), (1,2)-(M,M)] = -1 for any integer M.
        // 10^16 is representable, but its unit offsets need subtraction tails.
        let points = [
            Point3::new(1.0e16, 1.0e16, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
        ];
        for i in 0..3 {
            for (step, twice_area) in [(1, -1.0), (2, 1.0)] {
                let cycle = [i, (i + step) % 3, (i + 2 * step) % 3];
                let area = oriented_polygon_area(cycle.map(|id| points[id]));
                assert_eq!(area, Vector3::new(0.0, 0.0, twice_area));
                let mesh = PolygonMesh::new(
                    StandardAttributes {
                        positions: points.to_vec(),
                        ..Default::default()
                    },
                    Faces::from_iter([cycle]),
                )?;
                let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
                let supports = BTreeSet::from([0]);
                let mut positions = evidence.source.positions.as_ref().clone();
                assert!(preserves_polygon_orientation(
                    &evidence, &positions, &supports
                ));
                let ids = evidence
                    .source_polygon_vertices(0)
                    .ok_or("source polygon")?;
                positions.swap(ids[1], ids[2]);
                assert!(!preserves_polygon_orientation(
                    &evidence, &positions, &supports
                ));
                positions[ids[2]] = positions[ids[1]];
                assert!(!preserves_polygon_orientation(
                    &evidence, &positions, &supports
                ));
            }
        }
        Ok(())
    }

    #[test]
    fn rejected_planar_candidate_preserves_prior_reconciliation()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::{EvidenceOptions, analyze_mesh_evidence};
        use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                ],
                ..Default::default()
            },
            Faces::from_iter([[0usize, 1, 2]]),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let index = RegionBoundaryIndex::new(&evidence)?;
        let carrier = SurfaceCarrier::Plane {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: Vector3::z(),
        };
        let partition = index.repartition_connected(&[0], |_| Some(carrier))?;
        let mut positions = evidence.source.positions.clone();
        Arc::make_mut(&mut positions)[0].z = 0.001;
        let mut result = ReconciledPartition {
            partition,
            positions: positions.clone(),
            planes: Vec::new(),
            max_displacement: 0.001,
            rejected: 0,
        };
        let contacts = result.partition.contacts.clone();
        let seed = PlaneSeed {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: Vector3::z(),
            region: 0,
        };
        let proposal = ReconciledPlane {
            region: 0,
            supports: vec![0],
            normal_shift: 0.0,
            max_plane_residual: 0.0,
        };
        assert!(!index.apply_plane(
            &mut result,
            proposal,
            seed,
            &index.vertex_supports()?,
            SharedTrimOptions {
                absolute_tolerance: 0.01,
                relative_tolerance: 0.0,
                max_interval_edges: 32,
                source_chord_budget: None,
            },
            options(),
        )?);
        assert_eq!(result.positions, positions);
        assert_eq!(result.partition.contacts, contacts);
        assert_eq!(result.partition.region_by_support.as_slice(), &[0]);
        assert!(result.planes.is_empty());
        assert!((result.max_displacement - 0.001).abs() < 1.0e-12);
        Ok(())
    }

    #[test]
    fn plane_placement_preserves_fully_constrained_bevel_corners()
    -> Result<(), Box<dyn std::error::Error>> {
        let axis = Vector3::x();
        let seed = PlaneSeed {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: axis,
            region: 0,
        };
        let corner = Point3::new(0.005, 3.0, 1.0);
        let constraints = [
            VertexConstraints {
                vertex: 0,
                source: corner,
                others: vec![
                    SurfaceCarrier::Plane {
                        origin: corner,
                        normal: Vector3::y(),
                    },
                    SurfaceCarrier::Plane {
                        origin: corner,
                        normal: Vector3::new(1.0, 0.0, 0.05).normalize(),
                    },
                    SurfaceCarrier::Plane {
                        origin: corner,
                        normal: Vector3::new(0.0, 1.0, 0.05).normalize(),
                    },
                ],
            },
            VertexConstraints {
                vertex: 1,
                source: Point3::new(0.0, 1.0, 0.0),
                others: vec![SurfaceCarrier::LinearRevolution {
                    origin: seed.origin,
                    axis,
                    radius_at_origin: 1.0,
                    slope: 0.0,
                }],
            },
        ];
        let placement = place_plane(seed, &constraints, options()).ok_or("placement")?;
        assert!((placement.shift - 0.005).abs() <= 2.0e-9);
        assert!((placement.changes[0].1 - corner).norm() < 1.0e-9);
        assert!((placement.changes[1].1 - Point3::new(0.005, 1.0, 0.0)).norm() < 2.0e-9);
        assert!(placement.max_displacement <= options().max_displacement);
        Ok(())
    }

    #[test]
    fn conflicting_fixed_corners_cannot_be_merged() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let seed = PlaneSeed {
            origin,
            normal: Vector3::x(),
            region: 0,
        };
        let constraints = [origin, Point3::new(0.005, 1.0, 0.0)]
            .into_iter()
            .enumerate()
            .map(|(vertex, source)| VertexConstraints {
                vertex,
                source,
                others: [Vector3::x(), Vector3::y(), Vector3::z()]
                    .into_iter()
                    .map(|normal| SurfaceCarrier::Plane {
                        origin: source,
                        normal,
                    })
                    .collect(),
            })
            .collect::<Vec<_>>();
        assert!(place_plane(seed, &constraints, options()).is_none());
    }

    #[test]
    fn meridian_fallback_resolves_near_tangent_junction_within_source_budget()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let height = 0.049_999_96;
        let source = Point3::new(0.600_000_000_1, 0.0, height);
        let carriers = [
            SurfaceCarrier::CircularRevolution {
                axial_center: origin,
                axis: Vector3::z(),
                radial_center: 0.6,
                profile_radius: 0.05,
            },
            SurfaceCarrier::Plane {
                origin: Point3::new(0.0, 0.0, height),
                normal: Vector3::z(),
            },
            SurfaceCarrier::Plane {
                origin,
                normal: Vector3::y(),
            },
        ];
        let policy = ReconciliationOptions {
            max_displacement: 0.0001,
            intersection_tolerance: 1.0e-12,
            ..options()
        };
        let point =
            reconcile_point(source, &carriers, policy).ok_or("near-tangent intersection")?;
        assert!(point.x > 0.6);
        assert!((point - source).norm() <= policy.max_displacement);
        for carrier in carriers {
            let (_, residual) = carrier.signed_constraint(point).ok_or("constraint")?;
            assert!(residual.abs() <= policy.intersection_tolerance);
        }
        assert!(
            reconcile_point(
                source,
                &carriers,
                ReconciliationOptions {
                    max_displacement: 0.00001,
                    ..policy
                }
            )
            .is_none()
        );
        let incompatible = [
            carriers[0],
            carriers[1],
            SurfaceCarrier::Plane {
                origin: source,
                normal: Vector3::x(),
            },
        ];
        assert!(reconcile_point(source, &incompatible, policy).is_none());
        Ok(())
    }

    #[test]
    fn reconcile_point_respects_all_nonlinear_and_linear_constraints()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let point = Point3::new(1.001, 0.0, 0.001);
        let carriers = [
            SurfaceCarrier::CircularRevolution {
                axial_center: origin,
                axis: Vector3::z(),
                radial_center: 0.0,
                profile_radius: 1.0,
            },
            SurfaceCarrier::Plane {
                origin,
                normal: Vector3::z(),
            },
            SurfaceCarrier::Plane {
                origin,
                normal: Vector3::y(),
            },
        ];
        let result = reconcile_point(point, &carriers, options()).ok_or("point")?;
        assert!((result - Point3::new(1.0, 0.0, 0.0)).norm() < 1.0e-9);
        Ok(())
    }
}
