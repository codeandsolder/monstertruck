//! Source-uncertainty-aware joint analytic reconciliation. The fitting
//! allowance is not a native incidence tolerance: the final shared vertex
//! must satisfy every incident carrier at kernel resolution.
use super::{
    MeshEvidence, ReconciliationOptions, SurfaceCarrier, SurfaceRegionPartition,
    reconcile::{preserves_polygon_orientation_with, reconcile_point},
};
use crate::{InnerSpace, KERNEL_EPSILON, Point3, Vector3};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};
mod fillet;
mod ownership;
pub(in crate::mesh_recovery) use ownership::{
    FrozenSourceFit, OwnershipGrowthOptions, fit_ownership_junctions, support_claim,
};

/// Strategy used to resolve a local analytic reconstruction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JointFitMethod {
    /// Move source junctions onto the existing fixed carriers.
    FixedCarriers,
    /// Eliminate dependent triangular planes and reconstruct them through shared vertices.
    DependentPlanes,
    /// Reconcile junctions on a competing expanded ownership partition.
    OwnershipJunctions,
    /// Anchor a toroidal fillet to adjacent independent analytic carriers.
    AnchoredFillet,
    /// Optimize independent analytic carrier parameters and junctions jointly.
    JointRefit,
}

/// Reason a source-aware fit was rejected before committing any geometry.
#[derive(Clone, Copy, Debug, thiserror::Error)]
pub enum JointFitRejection {
    /// Missing incidence or neighborhood exceeds the current work budget.
    #[error("invalid or oversized neighborhood")]
    Neighborhood,
    /// Singular or nonfinite carrier linearization.
    #[error("invalid carrier linearization")]
    Linearization,
    /// No meaningful change in the carrier or position table.
    #[error("unchanged fit")]
    Unchanged,
    /// A source sample cannot satisfy all of its applicable constraints.
    #[error("sample {vertex} exceeds its constraints (allowance {allowance:e})")]
    Sample {
        /// Original welded vertex identifier.
        vertex: usize,
        /// Immutable local displacement budget.
        allowance: f64,
    },
    /// A source polygon would reverse orientation.
    #[error("source polygon orientation")]
    Orientation,
    /// Affected trim preflight did not predict an improvement.
    #[error("trim preflight")]
    TrimPreflight,
    /// A refit or ownership change violates a declared source sampling constraint.
    #[error(transparent)]
    SourceSampling(#[from] super::SourceSamplingViolation),
    /// Native assembly moved a vertex beyond its source budget.
    #[error("native vertex {vertex} exceeds its allowance {allowance:e}")]
    NativeDisplacement {
        /// Original welded vertex identifier.
        vertex: usize,
        /// Maximum permissible displacement.
        allowance: f64,
    },
    /// Native reconstruction did not reduce failed source edges.
    #[error("no reduction in failed source edges")]
    NoImprovement,
    /// A previously accepted source edge became unresolved.
    #[error("new failed source edge {0:?}")]
    NewFailedEdge([usize; 2]),
    /// A previously accepted native region was invalidated.
    #[error("new invalid region {region}: {error:?}")]
    InvalidatedRegion {
        /// Original region identifier.
        region: usize,
        /// Native construction error, if present (otherwise pending chart cut).
        error: Option<super::NativeTrimError>,
    },
    /// Speculative ownership boundary construction failed.
    #[error("candidate boundary: {0}")]
    CandidateBoundary(super::RegionBoundaryError),
    /// Speculative native construction failed.
    #[error("candidate native construction: {0}")]
    CandidateNative(super::NativeTrimError),
    /// All local faces exist but do not form a geometrically consistent shell.
    #[error("inconsistent native shell")]
    InconsistentShell,
    /// The reconstructed source incidence changed.
    #[error("changed ambiguous incidence")]
    AmbiguousIncidence,
}

#[derive(Clone, Copy)]
pub(in crate::mesh_recovery) struct JointFitOptions {
    pub maximum_adjustment: f64,
    pub declared_uncertainty: f64,
    pub angular_resolution: f64,
}

pub(in crate::mesh_recovery) struct JointFitCandidate {
    pub partition: SurfaceRegionPartition,
    pub positions: Arc<Vec<Point3>>,
    allowances: BTreeMap<usize, f64>,
    pub maximum_displacement: f64,
    pub refitted_regions: usize,
    pub max_additional_carrier_residual: f64,
    pub carrier_changes: Vec<(usize, f64)>,
}

impl JointFitCandidate {
    pub(in crate::mesh_recovery) fn allowance(&self, id: usize) -> f64 {
        self.allowances.get(&id).copied().unwrap_or_default()
    }

    pub(in crate::mesh_recovery) fn max_allowance(&self) -> f64 {
        self.allowances.values().copied().fold(0.0, f64::max)
    }
}

/// A speculative local fit changes at most its neighborhood's vertices.
/// Rejected trials never allocate a complete model-sized position table.
struct PositionEdits<'a> {
    prior: &'a Arc<Vec<Point3>>,
    edits: BTreeMap<usize, Point3>,
}

impl<'a> PositionEdits<'a> {
    const fn new(prior: &'a Arc<Vec<Point3>>) -> Self {
        Self {
            prior,
            edits: BTreeMap::new(),
        }
    }

    fn set(&mut self, id: usize, point: Point3) {
        if self.prior[id] == point {
            self.edits.remove(&id);
        } else {
            self.edits.insert(id, point);
        }
    }

    fn preserves_orientation(&self, evidence: &MeshEvidence, supports: &BTreeSet<usize>) -> bool {
        preserves_polygon_orientation_with(evidence, |id| self[id], supports)
    }

    fn finish(self) -> Arc<Vec<Point3>> {
        if self.edits.is_empty() {
            return self.prior.clone();
        }
        let mut positions = self.prior.as_ref().clone();
        for (id, point) in self.edits {
            positions[id] = point;
        }
        Arc::new(positions)
    }
}

impl std::ops::Index<usize> for PositionEdits<'_> {
    type Output = Point3;

    fn index(&self, id: usize) -> &Point3 { self.edits.get(&id).unwrap_or(&self.prior[id]) }
}

type FittedPositions = (Arc<Vec<Point3>>, BTreeMap<usize, f64>, f64);

struct VertexSample {
    id: usize,
    regions: Vec<usize>,
    allowance: f64,
    boundary: bool,
}

// Keep the source allowance and incidence immutable across transactions.
// A previously accepted refit must not create its own new error budget.
pub(in crate::mesh_recovery) struct JointFitContext {
    samples: Vec<VertexSample>,
    vertex_supports: Vec<Vec<usize>>,
    region_vertices: Vec<Vec<usize>>,
    region_neighbors: Vec<Vec<usize>>,
    carrier_change: Vec<f64>,
    options: JointFitOptions,
}

impl JointFitContext {
    pub(in crate::mesh_recovery) fn new(
        evidence: &MeshEvidence,
        partition: &SurfaceRegionPartition,
        options: JointFitOptions,
    ) -> Option<Self> {
        Self::with_chord_witness(evidence, partition, options, |carrier, p, q| {
            carrier
                .measure_segment(p, q)
                .map_or(0.0, |r| r.witnessed_max)
        })
    }

    fn with_chord_witness(
        evidence: &MeshEvidence,
        partition: &SurfaceRegionPartition,
        options: JointFitOptions,
        witness: impl Fn(SurfaceCarrier, Point3, Point3) -> f64,
    ) -> Option<Self> {
        let mut incidence = vec![Vec::new(); evidence.source.positions.len()];
        let mut vertex_supports = vec![Vec::new(); evidence.source.positions.len()];
        let mut region_vertices = vec![Vec::new(); partition.carriers.len()];
        let mut allowances = vec![0.0_f64; evidence.source.positions.len()];
        for (support, source) in evidence.planar_supports.iter().enumerate() {
            let region = *partition.region_by_support.get(support)?;
            let carrier = partition.carriers[region]?;
            for &polygon in &source.source_face_indices {
                let ids = evidence.source_polygon_vertices(polygon)?;
                for &id in ids {
                    incidence[id].push(region);
                    vertex_supports[id].push(support);
                }
                for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                    let (p, q) = (evidence.source.positions[a], evidence.source.positions[b]);
                    let residual = witness(carrier, p, q);
                    for id in [a, b] {
                        allowances[id] = allowances[id].max(residual);
                    }
                }
            }
        }
        let mut boundary_vertices = vec![false; evidence.source.positions.len()];
        let mut region_neighbors = vec![Vec::new(); partition.carriers.len()];
        for path in &partition.contacts.paths {
            if let Some(right) = path.regions.1 {
                region_neighbors[path.regions.0].push(right);
                region_neighbors[right].push(path.regions.0);
            }
            for edge in &path.edges {
                for id in edge.vertices {
                    boundary_vertices[id] = true;
                }
            }
        }
        for neighbors in &mut region_neighbors {
            neighbors.sort_unstable();
            neighbors.dedup();
        }
        let samples = incidence
            .into_iter()
            .enumerate()
            .map(|(id, mut regions)| {
                regions.sort_unstable();
                regions.dedup();
                vertex_supports[id].sort_unstable();
                vertex_supports[id].dedup();
                for &region in &regions {
                    region_vertices[region].push(id);
                }
                let p = evidence.source.positions[id];
                let roundoff = 32.0 * f64::EPSILON * p.x.abs().max(p.y.abs()).max(p.z.abs());
                let allowance = allowances[id]
                    .max(options.declared_uncertainty)
                    .max(roundoff)
                    .max(KERNEL_EPSILON)
                    .min(options.maximum_adjustment);
                let boundary = boundary_vertices[id] || regions.len() > 1;
                VertexSample {
                    id,
                    regions,
                    allowance,
                    boundary,
                }
            })
            .collect();
        Some(Self {
            samples,
            vertex_supports,
            region_vertices,
            region_neighbors,
            carrier_change: vec![0.0; partition.carriers.len()],
            options,
        })
    }

    pub(in crate::mesh_recovery) fn anchored_fillet_possible(
        &self,
        partition: &SurfaceRegionPartition,
        region: usize,
    ) -> bool {
        fillet::eligible(
            partition,
            region,
            &self.region_neighbors[region],
            self.options.angular_resolution,
        )
    }

    pub(in crate::mesh_recovery) fn dependent_at<'a>(
        &'a self,
        vertex: usize,
        partition: &'a SurfaceRegionPartition,
    ) -> impl Iterator<Item = usize> + 'a {
        self.samples[vertex]
            .regions
            .iter()
            .copied()
            .filter(move |&id| {
                matches!(partition.carriers[id], Some(SurfaceCarrier::Plane { .. }))
                    && self.region_vertices[id].len() == 3
            })
    }

    pub(in crate::mesh_recovery) fn commit(&mut self, changes: &[(usize, f64)]) {
        for &(region, change) in changes {
            self.carrier_change[region] += change;
        }
    }
}

struct Neighborhood<'a> {
    evidence: &'a MeshEvidence,
    partition: &'a SurfaceRegionPartition,
    samples: Vec<&'a VertexSample>,
    supports: BTreeSet<usize>,
    context: &'a JointFitContext,
    options: JointFitOptions,
}

impl<'a> Neighborhood<'a> {
    fn new(
        evidence: &'a MeshEvidence,
        partition: &'a SurfaceRegionPartition,
        regions: &[usize],
        context: &'a JointFitContext,
    ) -> Option<Self> {
        let mut vertices = BTreeSet::new();
        for &region in regions {
            vertices.extend(context.region_vertices.get(region)?.iter().copied());
        }
        if vertices.is_empty() || vertices.len() > 4096 {
            return None;
        }
        let supports = vertices
            .iter()
            .flat_map(|&id| context.vertex_supports[id].iter().copied())
            .collect();
        let samples = vertices
            .into_iter()
            .map(|id| &context.samples[id])
            .collect();
        Some(Self {
            evidence,
            partition,
            samples,
            supports,
            context,
            options: context.options,
        })
    }

    fn exact_positions(
        &self,
        carriers: &[Option<SurfaceCarrier>],
        prior: &Arc<Vec<Point3>>,
    ) -> Result<FittedPositions, JointFitRejection> {
        let mut positions = PositionEdits::new(prior);
        let mut allowances = BTreeMap::new();
        let tolerance = KERNEL_EPSILON * 0.01;
        let mut max_displacement = 0.0_f64;
        for sample in &self.samples {
            let rejection = JointFitRejection::Sample {
                vertex: sample.id,
                allowance: sample.allowance,
            };
            let source = self.evidence.source.positions[sample.id];
            let local = sample
                .regions
                .iter()
                .map(|&id| carriers[id])
                .collect::<Option<Vec<_>>>()
                .ok_or(JointFitRejection::Neighborhood)?;
            // Interior source samples measure the carrier fit. They are
            // not native topological vertices and need not lie exactly
            // on the reconstructed surface. Only actual shared/open
            // boundary junctions impose exact incidence constraints.
            if !sample.boundary {
                if !local.iter().all(|carrier| {
                    carrier.signed_constraint(source).map_or_else(
                        || {
                            carrier
                                .measure_segment(source, source)
                                .is_some_and(|r| r.witnessed_max <= sample.allowance)
                        },
                        |(_, residual)| residual.abs() <= sample.allowance,
                    )
                }) {
                    return Err(rejection);
                }
                allowances.insert(sample.id, sample.allowance);
                continue;
            }
            let point = if local.iter().all(|carrier| {
                carrier
                    .measure_segment(source, source)
                    .is_some_and(|r| r.upper_bound <= tolerance)
            }) {
                // At a cone apex the implicit normal is undefined, but
                // the existing point may already satisfy every carrier.
                source
            } else {
                reconcile_point(
                    source,
                    &local,
                    ReconciliationOptions {
                        max_displacement: sample.allowance,
                        parallel_angle_tolerance: self.options.angular_resolution,
                        max_normal_angle: self.options.angular_resolution * 2.0,
                        intersection_tolerance: tolerance,
                    },
                )
                .ok_or(rejection)?
            };
            let displacement = (point - source).magnitude();
            if !displacement.is_finite() || displacement > sample.allowance {
                return Err(rejection);
            }
            positions.set(sample.id, point);
            allowances.insert(sample.id, sample.allowance);
            max_displacement = max_displacement.max(displacement);
        }
        positions
            .preserves_orientation(self.evidence, &self.supports)
            .then(|| (positions.finish(), allowances, max_displacement))
            .ok_or(JointFitRejection::Orientation)
    }
}

fn satisfies(point: Point3, carriers: &[SurfaceCarrier], tolerance: f64) -> bool {
    carriers.iter().all(|carrier| {
        carrier.signed_constraint(point).map_or_else(
            || {
                carrier
                    .measure_segment(point, point)
                    .is_some_and(|r| r.upper_bound <= tolerance)
            },
            |(_, residual)| residual.abs() <= tolerance,
        )
    })
}

fn fixed_sample_position(
    source: Point3,
    prior: Point3,
    native: Option<Point3>,
    carriers: &[SurfaceCarrier],
    allowance: f64,
    angular_resolution: f64,
) -> Option<Point3> {
    let tolerance = KERNEL_EPSILON * 0.01;
    if let Some(point) = native
        && (point - source).magnitude() <= allowance
        && satisfies(point, carriers, tolerance)
    {
        return Some(point);
    }
    if satisfies(source, carriers, tolerance) {
        return Some(source);
    }
    if (prior - source).magnitude() <= allowance && satisfies(prior, carriers, tolerance) {
        return Some(prior);
    }
    reconcile_point(
        source,
        carriers,
        ReconciliationOptions {
            max_displacement: allowance,
            parallel_angle_tolerance: angular_resolution,
            max_normal_angle: angular_resolution * 2.0,
            intersection_tolerance: tolerance,
        },
    )
}

// A plane supported by three distinct vertices has no independent fitting
// degrees of freedom after those vertices are placed. Eliminate it from
// the shared incidence constraints; reconstruct its oriented plane exactly
// through the accepted junction positions. General multi-vertex planes
// and curved carriers remain independent constraints.
fn dependent_plane_regions(
    partition: &SurfaceRegionPartition,
    regions: &[usize],
    context: &JointFitContext,
) -> Vec<usize> {
    regions
        .iter()
        .copied()
        .filter(|&id| {
            matches!(partition.carriers[id], Some(SurfaceCarrier::Plane { .. }))
                && context.region_vertices[id].len() == 3
        })
        .collect()
}

fn plane_from_junctions(
    neighborhood: &Neighborhood<'_>,
    region: usize,
    positions: &PositionEdits<'_>,
) -> Result<(SurfaceCarrier, f64), JointFitRejection> {
    let SurfaceCarrier::Plane { origin, normal } =
        neighborhood.partition.carriers[region].ok_or(JointFitRejection::Neighborhood)?
    else {
        return Err(JointFitRejection::Neighborhood);
    };
    let ids = &neighborhood.context.region_vertices[region];
    let [a, b, c] =
        <[usize; 3]>::try_from(ids.as_slice()).map_err(|_| JointFitRejection::Neighborhood)?;
    let original = SurfaceCarrier::Plane { origin, normal };
    if ids
        .iter()
        .all(|&id| satisfies(positions[id], &[original], KERNEL_EPSILON * 0.01))
    {
        return Ok((original, 0.0));
    }
    let pivot = positions[a];
    let cross = (positions[b] - pivot).cross(positions[c] - pivot);
    let magnitude = cross.magnitude();
    if magnitude == 0.0 || !magnitude.is_finite() {
        return Err(JointFitRejection::Orientation);
    }
    let mut fitted = cross / magnitude;
    if fitted.dot(normal) < 0.0 {
        fitted = -fitted;
    }
    let carrier = SurfaceCarrier::Plane {
        origin: pivot,
        normal: fitted,
    };
    // Signed plane residual differences are affine in the sample
    // coordinates: their absolute maximum over a source triangle occurs
    // at a vertex. Thus this bounds the entire original source facet,
    // rather than just the moved junction positions.
    let mut bound = 0.0_f64;
    let mut budget = 0.0_f64;
    for &id in ids {
        let p = neighborhood.evidence.source.positions[id];
        let change = ((p - pivot).dot(fitted) - (p - origin).dot(normal)).abs();
        if !change.is_finite() {
            return Err(JointFitRejection::Linearization);
        }
        bound = bound.max(change);
        budget = budget.max(neighborhood.context.samples[id].allowance);
    }
    if !bound.is_finite() || bound > (budget - neighborhood.context.carrier_change[region]).max(0.0)
    {
        return Err(JointFitRejection::Sample {
            vertex: a,
            allowance: budget,
        });
    }
    Ok((carrier, bound))
}

fn fit_dependent_planes(
    evidence: &MeshEvidence,
    partition: &SurfaceRegionPartition,
    prior: &Arc<Vec<Point3>>,
    regions: &[usize],
    context: &JointFitContext,
    native: Option<&super::NativeTrimGraph>,
) -> Result<JointFitCandidate, JointFitRejection> {
    let dependent = dependent_plane_regions(partition, regions, context);
    if dependent.is_empty() {
        return Err(JointFitRejection::Unchanged);
    }
    // Only the vertices of the eliminated planes can move. A fixed large
    // curved region may have other unrelated unresolved boundaries.
    let neighborhood = Neighborhood::new(evidence, partition, &dependent, context)
        .ok_or(JointFitRejection::Neighborhood)?;
    let mut positions = PositionEdits::new(prior);
    let mut allowances = BTreeMap::new();
    let mut maximum_displacement = 0.0_f64;
    for sample in &neighborhood.samples {
        let source = evidence.source.positions[sample.id];
        let fixed = sample
            .regions
            .iter()
            .filter(|id| !dependent.contains(id))
            .map(|&id| partition.carriers[id])
            .collect::<Option<Vec<_>>>()
            .ok_or(JointFitRejection::Neighborhood)?;
        let rejection = JointFitRejection::Sample {
            vertex: sample.id,
            allowance: sample.allowance,
        };
        let point = fixed_sample_position(
            source,
            prior[sample.id],
            native
                .and_then(|graph| graph.vertices[sample.id].as_ref())
                .map(monstertruck_topology::Vertex::point),
            &fixed,
            sample.allowance,
            context.options.angular_resolution,
        )
        .ok_or(rejection)?;
        let displacement = (point - source).magnitude();
        if !displacement.is_finite() || displacement > sample.allowance {
            return Err(rejection);
        }
        positions.set(sample.id, point);
        allowances.insert(sample.id, sample.allowance);
        maximum_displacement = maximum_displacement.max(displacement);
    }
    let mut partition = partition.clone();
    let mut carrier_changes = Vec::new();
    let mut max_additional_carrier_residual = 0.0_f64;
    for &region in &dependent {
        let (carrier, bound) = plane_from_junctions(&neighborhood, region, &positions)?;
        std::sync::Arc::make_mut(&mut partition.carriers)[region] = Some(carrier);
        if bound > 0.0 {
            carrier_changes.push((region, bound));
        }
        max_additional_carrier_residual = max_additional_carrier_residual.max(bound);
    }
    for sample in &neighborhood.samples {
        let local = sample
            .regions
            .iter()
            .map(|&id| partition.carriers[id])
            .collect::<Option<Vec<_>>>()
            .ok_or(JointFitRejection::Neighborhood)?;
        if !satisfies(positions[sample.id], &local, KERNEL_EPSILON * 0.01) {
            return Err(JointFitRejection::Sample {
                vertex: sample.id,
                allowance: sample.allowance,
            });
        }
    }
    if !positions.preserves_orientation(evidence, &neighborhood.supports) {
        return Err(JointFitRejection::Orientation);
    }
    Ok(JointFitCandidate {
        partition,
        positions: positions.finish(),
        allowances,
        maximum_displacement,
        refitted_regions: carrier_changes.len(),
        max_additional_carrier_residual,
        carrier_changes,
    })
}

// Rigid carrier placement plus independent meridian parameters. Rotations
// are scaled by the actual region span so all parameters have length units.
#[derive(Clone, Copy)]
struct CarrierModel {
    base: SurfaceCarrier,
    pivot: Point3,
    scale: f64,
    allowance: f64,
    parameters: [f64; 8],
}

impl CarrierModel {
    fn new(neighborhood: &Neighborhood<'_>, region: usize) -> Option<Self> {
        let mut samples = neighborhood
            .samples
            .iter()
            .filter(|s| s.regions.contains(&region));
        let first = samples.next()?;
        let pivot = neighborhood.evidence.source.positions[first.id];
        let (mut scale, mut allowance) = (0.0_f64, first.allowance);
        for sample in samples {
            scale =
                scale.max((neighborhood.evidence.source.positions[sample.id] - pivot).magnitude());
            allowance = allowance.max(sample.allowance);
        }
        allowance = (allowance - neighborhood.context.carrier_change[region]).max(0.0);
        let base = match neighborhood.partition.carriers[region]? {
            SurfaceCarrier::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } => {
                let z = (pivot - origin).dot(axis);
                SurfaceCarrier::LinearRevolution {
                    origin: origin + axis * z,
                    axis,
                    radius_at_origin: slope.mul_add(z, radius_at_origin),
                    slope,
                }
            }
            other => other,
        };
        Some(Self {
            base,
            pivot,
            scale: scale.max(allowance).max(KERNEL_EPSILON),
            allowance,
            parameters: [0.0; 8],
        })
    }

    fn carrier(self) -> SurfaceCarrier {
        let p = self.parameters;
        let translation = Vector3::new(p[0], p[1], p[2]);
        let rotation = Vector3::new(p[3], p[4], p[5]) / self.scale;
        let rotate = |v: Vector3| {
            let angle = rotation.magnitude();
            if angle == 0.0 {
                return v;
            }
            let axis = rotation / angle;
            let (sin, cos) = angle.sin_cos();
            v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos))
        };
        let place = |v: Point3| self.pivot + rotate(v - self.pivot) + translation;
        match self.base {
            SurfaceCarrier::Plane { origin, normal } => SurfaceCarrier::Plane {
                origin: place(origin),
                normal: rotate(normal),
            },
            SurfaceCarrier::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } => SurfaceCarrier::LinearRevolution {
                origin: place(origin),
                axis: rotate(axis),
                radius_at_origin: radius_at_origin + p[6],
                slope: slope + p[7] / self.scale,
            },
            SurfaceCarrier::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius,
            } => SurfaceCarrier::CircularRevolution {
                axial_center: place(axial_center),
                axis: rotate(axis),
                radial_center: if radial_center == 0.0 {
                    0.0
                } else {
                    radial_center + p[7]
                },
                profile_radius: profile_radius + p[6],
            },
        }
    }

    // Numerical derivatives of the normalized signed distance. The
    // carrier family and sphere/torus distinction are held fixed.
    fn derivatives(self, point: Point3) -> Option<[f64; 8]> {
        let step = (self.scale * f64::EPSILON.sqrt()).max(KERNEL_EPSILON * 0.01);
        let mut row = [0.0; 8];
        for (i, value) in row.iter_mut().enumerate() {
            let (mut plus, mut minus) = (self, self);
            plus.parameters[i] += step;
            minus.parameters[i] -= step;
            let a = plus.carrier().signed_constraint(point)?.1;
            let b = minus.carrier().signed_constraint(point)?.1;
            *value = (a - b) / (2.0 * step);
        }
        Some(row)
    }

    // Bound the change in normalized carrier residual over the entire
    // convex hull of the original region samples, not just the vertices
    // used by the optimizer. Each signed profile distance is 1-Lipschitz
    // under rigid motion (radial norm and meridian norm are contractions).
    fn additional_residual_bound(self) -> f64 {
        let p = self.parameters;
        let translation = Vector3::new(p[0], p[1], p[2]).magnitude();
        let rotation = Vector3::new(p[3], p[4], p[5]).magnitude();
        // ||R p-p|| <= angle*||p||, with all source points in the
        // pivot-centered ball of radius scale.
        let motion = translation + rotation;
        match self.base {
            SurfaceCarrier::Plane { .. } => motion,
            SurfaceCarrier::CircularRevolution { radial_center, .. } => {
                motion
                    + p[6].abs()
                    + if radial_center == 0.0 {
                        0.0
                    } else {
                        p[7].abs()
                    }
            }
            SurfaceCarrier::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } => {
                let delta_slope = p[7] / self.scale;
                let old_norm = 1.0_f64.hypot(slope);
                let new_norm = 1.0_f64.hypot(slope + delta_slope);
                // Axis reference is centered at the pivot's axial
                // coordinate; include the actual coordinate roundoff.
                let delta = self.pivot - origin;
                let z = delta.dot(axis);
                let rho = (delta - axis * z).magnitude();
                let pivot_residual = (rho - slope.mul_add(z, radius_at_origin)).abs() / old_norm;
                let extent = self.scale + motion;
                let profile = delta_slope.abs().mul_add(extent + z.abs(), p[6].abs()) / new_norm;
                let normalization = (old_norm / new_norm - 1.0).abs() * (pivot_residual + extent);
                motion + profile + normalization
            }
        }
    }

    fn bounded(self) -> bool {
        self.additional_residual_bound() <= self.allowance
            && match (self.base, self.carrier()) {
                (
                    SurfaceCarrier::CircularRevolution {
                        radial_center: original_center,
                        ..
                    },
                    SurfaceCarrier::CircularRevolution {
                        radial_center,
                        profile_radius,
                        ..
                    },
                ) => {
                    (if original_center == 0.0 {
                        radial_center == 0.0
                    } else {
                        radial_center > KERNEL_EPSILON
                    }) && profile_radius > KERNEL_EPSILON
                }
                _ => true,
            }
    }
}

// Cholesky for the small positive definite systems. All systems are
// explicitly damped; nonfinite or singular candidates are rejected.
fn solve(mut matrix: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> Option<Vec<f64>> {
    let n = rhs.len();
    for i in 0..n {
        for j in 0..=i {
            let mut value = matrix[i][j];
            for k in 0..j {
                value = matrix[i][k].mul_add(-matrix[j][k], value);
            }
            if i == j {
                if value <= 0.0 || !value.is_finite() {
                    return None;
                }
                matrix[i][j] = value.sqrt();
            } else {
                matrix[i][j] = value / matrix[j][j];
            }
        }
        for j in 0..i {
            rhs[i] = matrix[i][j].mul_add(-rhs[j], rhs[i]);
        }
        rhs[i] /= matrix[i][i];
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            rhs[i] = matrix[j][i].mul_add(-rhs[j], rhs[i]);
        }
        rhs[i] /= matrix[i][i];
    }
    rhs.iter().all(|v| v.is_finite()).then_some(rhs)
}

// The per-vertex factor is reused for every active parameter column.
// Using fixed arrays avoids allocating and factoring a 3x3 matrix dozens
// of times per source vertex.
struct Cholesky3 {
    diagonal: [f64; 3],
    lower: [f64; 3],
}

impl Cholesky3 {
    fn new(a: [[f64; 3]; 3]) -> Option<Self> {
        let d0 = a[0][0].sqrt();
        let l10 = a[1][0] / d0;
        let l20 = a[2][0] / d0;
        let d1 = l10.mul_add(-l10, a[1][1]).sqrt();
        let l21 = l20.mul_add(-l10, a[2][1]) / d1;
        let d2 = l21.mul_add(-l21, l20.mul_add(-l20, a[2][2])).sqrt();
        let diagonal = [d0, d1, d2];
        diagonal
            .iter()
            .all(|&v| v.is_finite() && v > 0.0)
            .then_some(Self {
                diagonal,
                lower: [l10, l20, l21],
            })
    }

    fn solve(&self, rhs: [f64; 3]) -> [f64; 3] {
        let [d0, d1, d2] = self.diagonal;
        let [l10, l20, l21] = self.lower;
        let y0 = rhs[0] / d0;
        let y1 = l10.mul_add(-y0, rhs[1]) / d1;
        let y2 = l21.mul_add(-y1, l20.mul_add(-y0, rhs[2])) / d2;
        let x2 = y2 / d2;
        let x1 = l21.mul_add(-x2, y1) / d1;
        let x0 = l20.mul_add(-x2, l10.mul_add(-x1, y0)) / d0;
        [x0, x1, x2]
    }
}

fn accumulate(
    normal: &mut [Vec<f64>],
    rhs: &mut [f64],
    columns: &[usize],
    jacobian: &[f64],
    error: f64,
    weight: f64,
) {
    for (&i, &value) in columns.iter().zip(jacobian) {
        rhs[i] = (weight * value).mul_add(-error, rhs[i]);
        for (&k, &other) in columns.iter().zip(jacobian) {
            normal[i][k] = (weight * value).mul_add(other, normal[i][k]);
        }
    }
}

struct ConstraintRow {
    normal: Vector3,
    residual: f64,
    jacobian: Vec<f64>,
}

fn sample_rows(
    neighborhood: &Neighborhood<'_>,
    sample: &VertexSample,
    models: &[(usize, CarrierModel)],
) -> Option<(Vec<usize>, Vec<ConstraintRow>)> {
    let point = neighborhood.evidence.source.positions[sample.id];
    let active = models
        .iter()
        .enumerate()
        .filter(|(_, m)| sample.regions.contains(&m.0))
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    let columns = active
        .iter()
        .flat_map(|&i| i * 8..(i + 1) * 8)
        .collect::<Vec<_>>();
    let mut rows = Vec::new();
    for &region in &sample.regions {
        let local = active.iter().position(|&i| models[i].0 == region);
        let carrier = local.map_or(neighborhood.partition.carriers[region]?, |i| {
            models[active[i]].1.carrier()
        });
        let Some((normal, residual)) = carrier.signed_constraint(point) else {
            continue;
        };
        let mut jacobian = vec![0.0; columns.len()];
        if let Some(i) = local {
            jacobian[i * 8..(i + 1) * 8].copy_from_slice(&models[active[i]].1.derivatives(point)?);
        }
        rows.push(ConstraintRow {
            normal,
            residual,
            jacobian,
        });
    }
    Some((columns, rows))
}

fn project_sample(
    normal: &mut [Vec<f64>],
    rhs: &mut [f64],
    columns: &[usize],
    rows: &[ConstraintRow],
    weight: f64,
    anchor_weight: f64,
) -> Option<()> {
    let mut local = [[0.0; 3]; 3];
    let mut residual = [0.0; 3];
    let mut cross = vec![[0.0; 3]; columns.len()];
    for (i, row) in local.iter_mut().enumerate() {
        row[i] = anchor_weight;
    }
    for row in rows {
        let n = row.normal;
        for (i, entries) in local.iter_mut().enumerate() {
            residual[i] = n[i].mul_add(row.residual, residual[i]);
            for (k, entry) in entries.iter_mut().enumerate() {
                *entry = n[i].mul_add(n[k], *entry);
            }
        }
        for (entry, &j) in cross.iter_mut().zip(&row.jacobian) {
            for (k, value) in entry.iter_mut().enumerate() {
                *value = j.mul_add(n[k], *value);
            }
        }
    }
    let factor = Cholesky3::new(local)?;
    let projected = factor.solve(residual);
    let inverse = cross
        .into_iter()
        .map(|row| factor.solve(row))
        .collect::<Vec<_>>();
    // Accumulate the projected Jacobian as a Gram matrix, avoiding
    // cancellation of nearly equal normal equations at constrained vertices.
    for row in rows {
        let project = |v: [f64; 3]| row.normal.dot(Vector3::new(v[0], v[1], v[2]));
        let error = row.residual - project(projected);
        let jacobian = row
            .jacobian
            .iter()
            .zip(&inverse)
            .map(|(j, &shift)| j - project(shift))
            .collect::<Vec<_>>();
        accumulate(normal, rhs, columns, &jacobian, error, weight);
    }
    for (k, &error) in projected.iter().enumerate() {
        let jacobian = inverse.iter().map(|row| row[k]).collect::<Vec<_>>();
        accumulate(
            normal,
            rhs,
            columns,
            &jacobian,
            error,
            weight * anchor_weight,
        );
    }
    Some(())
}

// Variable projection eliminates independent 3D vertex displacements;
// the dense system contains only carrier parameters. Each source vertex
// contributes only the columns of its incident adjustable carriers.
fn joint_step(
    neighborhood: &Neighborhood<'_>,
    models: &[(usize, CarrierModel)],
    anchor_weight: f64,
) -> Option<Vec<f64>> {
    let size = models.len() * 8;
    let mut normal = vec![vec![0.0; size]; size];
    let mut rhs = vec![0.0; size];
    for sample in &neighborhood.samples {
        let (columns, rows) = sample_rows(neighborhood, sample, models)?;
        let weight = (neighborhood.options.maximum_adjustment / sample.allowance).powi(2);
        if sample.boundary {
            project_sample(
                &mut normal,
                &mut rhs,
                &columns,
                &rows,
                weight,
                anchor_weight,
            )?;
        } else {
            // Source fit is a soft objective, not a native equality.
            for row in &rows {
                accumulate(
                    &mut normal,
                    &mut rhs,
                    &columns,
                    &row.jacobian,
                    row.residual,
                    weight * anchor_weight,
                );
            }
        }
    }
    for (i, (_, model)) in models.iter().enumerate() {
        for (j, p) in model.parameters.iter().enumerate() {
            let k = i * 8 + j;
            let damping = anchor_weight.mul_add(0.001, 1.0e-10) * (1.0 + normal[k][k].abs());
            normal[k][k] += damping;
            rhs[k] -= damping * p;
        }
    }
    solve(normal, rhs)
}

pub(in crate::mesh_recovery) fn fit_neighborhood(
    evidence: &MeshEvidence,
    partition: &SurfaceRegionPartition,
    prior: &Arc<Vec<Point3>>,
    regions: &[usize],
    context: &JointFitContext,
    method: JointFitMethod,
    native: Option<&super::NativeTrimGraph>,
) -> Result<JointFitCandidate, JointFitRejection> {
    if method == JointFitMethod::OwnershipJunctions {
        return Err(JointFitRejection::Neighborhood);
    }
    if method == JointFitMethod::DependentPlanes {
        return fit_dependent_planes(evidence, partition, prior, regions, context, native);
    }
    if regions.len() > 6 {
        return Err(JointFitRejection::Neighborhood);
    }
    let neighborhood = Neighborhood::new(evidence, partition, regions, context)
        .ok_or(JointFitRejection::Neighborhood)?;
    if method == JointFitMethod::AnchoredFillet {
        let [region] = regions else {
            return Err(JointFitRejection::Neighborhood);
        };
        return fillet::fit(&neighborhood, *region, prior);
    }
    let mut partition = partition.clone();
    let mut refitted_regions = 0;
    let mut carrier_changes = Vec::new();
    let mut max_additional_carrier_residual = 0.0_f64;
    if method == JointFitMethod::JointRefit {
        // Keep a bounded local system, independent of the total model size.
        let mut models = regions
            .iter()
            .map(|&id| Some((id, CarrierModel::new(&neighborhood, id)?)))
            .collect::<Option<Vec<_>>>()
            .ok_or(JointFitRejection::Linearization)?;
        for anchor_weight in [
            1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9,
        ] {
            let step = joint_step(&neighborhood, &models, anchor_weight)
                .ok_or(JointFitRejection::Linearization)?;
            if step.iter().all(|v| v.abs() <= KERNEL_EPSILON * 0.001) {
                continue;
            }
            let mut accepted = false;
            for scale in [1.0, 0.5, 0.25, 0.125] {
                let mut proposed = models.clone();
                for (i, (_, model)) in proposed.iter_mut().enumerate() {
                    for (j, p) in model.parameters.iter_mut().enumerate() {
                        *p = step[i * 8 + j].mul_add(scale, *p);
                    }
                }
                if proposed.iter().all(|(_, model)| model.bounded()) {
                    models = proposed;
                    accepted = true;
                    break;
                }
            }
            if !accepted {
                break;
            }
        }
        for (id, model) in models {
            if model
                .parameters
                .iter()
                .any(|p| p.abs() > KERNEL_EPSILON * 0.01)
            {
                std::sync::Arc::make_mut(&mut partition.carriers)[id] = Some(model.carrier());
                max_additional_carrier_residual =
                    max_additional_carrier_residual.max(model.additional_residual_bound());
                carrier_changes.push((id, model.additional_residual_bound()));
                refitted_regions += 1;
            }
        }
        if refitted_regions == 0 {
            return Err(JointFitRejection::Unchanged);
        }
    }
    let (positions, allowances, maximum_displacement) =
        neighborhood.exact_positions(&partition.carriers, prior)?;
    Ok(JointFitCandidate {
        partition,
        positions,
        allowances,
        maximum_displacement,
        refitted_regions,
        max_additional_carrier_residual,
        carrier_changes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn pyramid_evidence() -> Result<MeshEvidence, Box<dyn std::error::Error>> {
        use crate::mesh_recovery::{EvidenceOptions, analyze_mesh_evidence};
        use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(-1.0, -1.0, 0.0),
                    Point3::new(1.0, -1.0, 0.0),
                    Point3::new(1.0, 1.0, 0.0),
                    Point3::new(-1.0, 1.0, 0.0),
                    Point3::new(0.0, 0.0, 1.0),
                ],
                ..Default::default()
            },
            Faces::from_iter(vec![
                vec![0, 1, 4],
                vec![1, 2, 4],
                vec![2, 3, 4],
                vec![3, 0, 4],
                vec![3, 2, 1, 0],
            ]),
        )?;
        Ok(analyze_mesh_evidence(&mesh, EvidenceOptions::default())?)
    }

    #[test]
    fn jointly_refits_an_overconstrained_pyramid_apex() -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::RegionBoundaryIndex;
        let evidence = pyramid_evidence()?;
        let index = RegionBoundaryIndex::new(&evidence)?;
        let mut partition = index.select_surface_partition(&[], &evidence, 100)?;
        let mut regions = evidence.source_planar_support[..4].to_vec();
        regions.sort_unstable();
        regions.dedup();
        assert_eq!(regions.len(), 4);
        let bad = regions[0];
        let Some(SurfaceCarrier::Plane { origin, normal }) = partition.carriers[bad] else {
            return Err("expected source plane".into());
        };
        std::sync::Arc::make_mut(&mut partition.carriers)[bad] = Some(SurfaceCarrier::Plane {
            origin: origin + normal * 0.003,
            normal,
        });
        let options = JointFitOptions {
            maximum_adjustment: 0.01,
            declared_uncertainty: 0.01,
            angular_resolution: 1.0e-8,
        };
        let mut context =
            JointFitContext::new(&evidence, &partition, options).ok_or("source fitting context")?;
        assert!(
            fit_neighborhood(
                &evidence,
                &partition,
                &evidence.source.positions,
                &regions,
                &context,
                JointFitMethod::FixedCarriers,
                None,
            )
            .is_err()
        );
        let dependent = fit_neighborhood(
            &evidence,
            &partition,
            &evidence.source.positions,
            &regions,
            &context,
            JointFitMethod::DependentPlanes,
            None,
        )?;
        assert!(Arc::ptr_eq(
            &dependent.positions,
            &evidence.source.positions
        ));
        assert!(dependent.refitted_regions > 0);
        assert!(dependent.max_additional_carrier_residual <= options.maximum_adjustment);
        let result = fit_neighborhood(
            &evidence,
            &partition,
            &evidence.source.positions,
            &regions,
            &context,
            JointFitMethod::JointRefit,
            None,
        )?;
        assert!(result.refitted_regions > 0);
        assert!(result.maximum_displacement <= 0.01);
        let trims = index.assemble_shared_trims(
            &result.partition,
            &result.positions,
            super::super::SharedTrimOptions {
                absolute_tolerance: 1.0e-7,
                relative_tolerance: 1.0e-4,
                max_interval_edges: 128,
                source_chord_budget: None,
            },
        )?;
        let native = index.construct_native_trims(
            &result.partition,
            &trims,
            &result.positions,
            super::super::NativeTrimOptions {
                max_vertex_displacement: 1.0e-7,
                intersection_tolerance: 1.0e-8,
                angular_resolution: 1.0e-8,
            },
        )?;
        assert!(native.trims.iter().all(Result::is_ok));
        let mut shell = crate::Shell::new();
        for region in &native.regions {
            assert!(!region.requires_chart_cut);
            shell.extend(region.faces.as_ref().map_err(|e| *e)?.iter().cloned());
        }
        assert_eq!(
            shell.shell_condition(),
            monstertruck_topology::shell::ShellCondition::Closed
        );
        assert!(shell.is_geometric_consistent());

        // Accepted changes consume the original region budget. Even if
        // the changed carrier's new residual would suggest a larger
        // allowance, a second transaction cannot replenish it.
        context.commit(&result.carrier_changes);
        let neighborhood = Neighborhood::new(&evidence, &result.partition, &regions, &context)
            .ok_or("updated neighborhood")?;
        for &(region, change) in &result.carrier_changes {
            let model = CarrierModel::new(&neighborhood, region).ok_or("updated carrier")?;
            assert!(model.allowance + change <= options.maximum_adjustment + f64::EPSILON);
        }
        Ok(())
    }

    #[test]
    fn continuous_carrier_change_bound_covers_local_profile_variation() {
        let pivot = Point3::new(2.0, 0.0, 0.0);
        let scale = 3.0;
        let models = [
            SurfaceCarrier::Plane {
                origin: pivot,
                normal: Vector3::unit_x(),
            },
            SurfaceCarrier::LinearRevolution {
                origin: Point3::new(0.0, 0.0, 0.0),
                axis: Vector3::unit_z(),
                radius_at_origin: 2.0,
                slope: 0.3,
            },
            SurfaceCarrier::CircularRevolution {
                axial_center: Point3::new(0.0, 0.0, 0.0),
                axis: Vector3::unit_z(),
                radial_center: 2.0,
                profile_radius: 1.0,
            },
            SurfaceCarrier::CircularRevolution {
                axial_center: Point3::new(0.0, 0.0, 0.0),
                axis: Vector3::unit_z(),
                radial_center: 0.0,
                profile_radius: 2.0,
            },
        ];
        for base in models {
            let model = CarrierModel {
                base,
                pivot,
                scale,
                allowance: 0.01,
                parameters: [
                    0.001, -0.0004, 0.0005, 0.001, 0.0005, -0.0002, 0.0008, 0.0009,
                ],
            };
            assert!(model.bounded());
            for x in -2..=2 {
                for y in -2..=2 {
                    for z in -2..=2 {
                        let point =
                            pivot + Vector3::new(f64::from(x), f64::from(y), f64::from(z)) * 0.7;
                        let (Some((_, a)), Some((_, b))) = (
                            base.signed_constraint(point),
                            model.carrier().signed_constraint(point),
                        ) else {
                            continue;
                        };
                        assert!((a - b).abs() <= model.additional_residual_bound());
                    }
                }
            }
        }
    }

    #[test]
    fn damped_system_solves_coupled_constraints() {
        let result = solve(vec![vec![4.0, 2.0], vec![2.0, 3.0]], vec![6.0, 5.0]);
        assert!(
            result.is_some_and(|x| (x[0] - 1.0).abs() < 1.0e-12 && (x[1] - 1.0).abs() < 1.0e-12)
        );
        assert!(solve(vec![vec![0.0]], vec![0.0]).is_none());
    }
}
