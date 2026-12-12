//! Local source-support refinement for geometrically impossible hybrid seams.
//!
//! A retained analytic carrier can be farther from the middle of a source
//! chord than the patch's entire allowed deviation. Reparameterizing its
//! lifted edge cannot fix that. Release only the adjacent observed support
//! (if explicitly permitted), not the whole independently fitted region.

use super::{
    HybridInput, HybridRecovery, HybridRecoveryError, HybridSource, retained_region_error,
};
use crate::mesh_recovery::{
    MeshEvidence, NativeTrimOptions, RecoveredAnalyticMesh, RegionBoundaryEdge,
    RegionBoundaryError, RegionBoundaryGap, RegionBoundaryIndex, RegionPatchOptions,
    SharedTrimGraph, SharedTrimOptions, SurfaceCarrier, SurfaceRegionPartition,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// Original source locus proving an impossible retained carrier constraint.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PatchSupportLocus {
    /// A finite boundary chord cannot fit its permitted continuous deviation.
    Chord([usize; 2]),
    /// A shared source junction cannot fit its permitted displacement.
    Vertex(usize),
}

/// One necessary reason for enlarging an approximate patch.
#[derive(Clone, Debug)]
pub struct PatchSupportConflict {
    /// Original support whose carrier constraint had to be released.
    pub support: usize,
    /// Original fitted region containing that support.
    pub parent_region: usize,
    /// Original source locus with an impossible retained constraint.
    pub locus: PatchSupportLocus,
    /// Numerical lower witness for the maximum distance to the retained
    /// carrier, in source units, after a roundoff allowance.
    pub distance_lower_witness: f64,
}

/// Explicit policy for local support release; all geometric budgets are
/// identical to the ordinary hybrid transaction.
#[derive(Clone, Copy, Debug)]
pub struct HybridRefinementOptions {
    /// Independent approximation policy.
    pub patch: RegionPatchOptions,
    /// Native construction policy of the original strict reconstruction.
    pub strict: NativeTrimOptions,
    /// Original strict shared-curve fitting policy.
    pub trim: SharedTrimOptions,
    /// Maximum additional source polygons authorized for release.
    pub max_added_polygons: usize,
}

/// Explicit original ownership to approximate before witnessed expansion.
#[derive(Clone, Copy, Debug)]
pub enum HybridRefinementSeed<'a> {
    /// Release every support of the listed original fitted regions.
    Regions(&'a [usize]),
    /// Release only the listed original planar source supports, splitting
    /// their fitted regions when necessary.
    Supports(&'a [usize]),
}

/// The original regions are split, never refitted. New region IDs refer to
/// this partition, not the original discovery graph.
#[derive(Debug)]
pub struct RefinedHybridRecovery {
    /// Complete source ownership, including retained carrier fragments.
    pub partition: SurfaceRegionPartition,
    /// Original region of each active refined region.
    pub parent_by_region: Vec<Option<usize>>,
    /// Refined regions whose carrier constraints were relinquished.
    pub selected_regions: Vec<usize>,
    /// Source-locus witnesses for additional support releases.
    pub conflicts: Vec<PatchSupportConflict>,
    /// Number of extra original source polygons replaced.
    pub added_polygons: usize,
    /// Refined analytic graph and complete original source-edge provenance.
    /// Native lifted trims in the result replace the corresponding graph
    /// geometry; their IDs remain aligned with this graph.
    pub trims: SharedTrimGraph,
    /// Globally shared native result in refined region/trim order.
    pub recovery: HybridRecovery,
}

struct SupportSelection {
    selected: BTreeSet<usize>,
    conflicts: Vec<PatchSupportConflict>,
    added_polygons: usize,
}

fn carrier_distance_witness(
    carrier: SurfaceCarrier,
    a: crate::Point3,
    b: crate::Point3,
) -> Option<f64> {
    // Cylindrical coordinates (z, rho) are nonexpansive. Distance from
    // their image to the full meridian line/circle lower-bounds distance
    // to the represented carrier, including any restricted radial sheet.
    let witness = carrier.measure_segment(a, b)?.witnessed_max;
    let normalized = match carrier {
        SurfaceCarrier::LinearRevolution { slope, .. } => witness / 1.0_f64.hypot(slope),
        _ => witness,
    };
    let margin =
        super::junction_roundoff(a, &[carrier]).max(super::junction_roundoff(b, &[carrier])) * 8.0;
    (normalized.is_finite() && margin.is_finite()).then_some((normalized - margin).max(0.0))
}

// A closed source fan with multiple selected sectors becomes one sector
// when all but one of its bounded exterior gaps are included. Keep every
// distinct choice, including the complete fan, for independent validation.
// A missing bounded gap is not evidence that an arbitrary support can fix it.
pub(super) fn patch_gap_choices(
    vertices: &[usize],
    gaps: &[RegionBoundaryGap],
) -> Vec<Vec<Vec<usize>>> {
    vertices
        .iter()
        .map(|&vertex| {
            let fans = gaps
                .iter()
                .filter(|gap| gap.vertex == vertex)
                .collect::<Vec<_>>();
            let mut alternatives = (0..=fans.len())
                .filter_map(|outside| {
                    let supports = fans
                        .iter()
                        .enumerate()
                        .filter(|(index, _)| *index != outside)
                        .flat_map(|(_, fan)| fan.added_support_indices.iter().copied())
                        .collect::<BTreeSet<_>>();
                    (!supports.is_empty()).then(|| supports.into_iter().collect::<Vec<_>>())
                })
                .collect::<Vec<_>>();
            alternatives.sort_unstable();
            alternatives.dedup();
            alternatives
        })
        .collect()
}

// Independent vertex and chord budgets induce necessary local release
// dependencies. Index source incidence once per search, rather than scan
// the complete source mesh for every candidate support or vertex.
pub(super) struct ReleaseContext<'a> {
    evidence: &'a MeshEvidence,
    partition: &'a SurfaceRegionPartition,
    permitted: BTreeSet<usize>,
    options: HybridRefinementOptions,
    vertex_supports: Vec<Vec<usize>>,
    vertex_conflicts: Vec<Vec<PatchSupportConflict>>,
}

impl<'a> ReleaseContext<'a> {
    pub(super) fn new(
        evidence: &'a MeshEvidence,
        partition: &'a SurfaceRegionPartition,
        permitted: &[usize],
        options: HybridRefinementOptions,
    ) -> Result<Self, HybridRecoveryError> {
        let count = evidence.planar_supports.len();
        if partition.region_by_support.len() != count
            || !options.patch.budget.vertex.is_finite()
            || options.patch.budget.vertex < 0.0
            || !options.patch.budget.chord.is_finite()
            || options.patch.budget.chord <= 0.0
            || !options.patch.intersection_tolerance.is_finite()
            || options.patch.intersection_tolerance <= 0.0
            || options
                .trim
                .source_chord_budget
                .is_some_and(|budget| !budget.is_finite() || budget <= 0.0)
            || permitted.iter().any(|&id| id >= count)
        {
            return Err(HybridRecoveryError::InvalidInput);
        }
        let mut vertex_supports = vec![Vec::new(); evidence.source.positions.len()];
        let mut vertex_conflicts = vec![Vec::new(); evidence.source.positions.len()];
        for (support, plane) in evidence.planar_supports.iter().enumerate() {
            let parent_region = partition.region_by_support[support];
            let carrier = partition
                .carriers
                .get(parent_region)
                .copied()
                .flatten()
                .ok_or(HybridRecoveryError::InvalidInput)?;
            for &vertex in plane.source_vertices() {
                let point = *evidence
                    .source
                    .positions
                    .get(vertex)
                    .ok_or(HybridRecoveryError::InvalidInput)?;
                vertex_supports[vertex].push(support);
                if let Some(distance_lower_witness) = vertex_distance_witness(carrier, point)
                    && distance_lower_witness
                        > options.patch.budget.vertex + options.patch.intersection_tolerance
                {
                    vertex_conflicts[vertex].push(PatchSupportConflict {
                        support,
                        parent_region,
                        locus: PatchSupportLocus::Vertex(vertex),
                        distance_lower_witness,
                    });
                }
            }
        }
        Ok(Self {
            evidence,
            partition,
            permitted: permitted.iter().copied().collect(),
            options,
            vertex_supports,
            vertex_conflicts,
        })
    }

    // A failed junction is not proof that any particular carrier must be
    // released. Offer the complete incident support set for each retained
    // parent carrier, and a local all-carrier fallback. Releasing just one
    // of several supports of the same parent does not remove its constraint.
    pub(super) fn junction_choices(&self, vertex: usize, selected: &[usize]) -> Vec<Vec<usize>> {
        self.incident_release_choices(std::iter::once(vertex), selected)
    }

    fn incident_release_choices(
        &self,
        vertices: impl IntoIterator<Item = usize>,
        selected: &[usize],
    ) -> Vec<Vec<usize>> {
        let mut by_parent = BTreeMap::<usize, BTreeSet<usize>>::new();
        for vertex in vertices {
            let Some(incident) = self.vertex_supports.get(vertex) else {
                return Vec::new();
            };
            for &support in incident {
                if selected.binary_search(&support).is_err() {
                    by_parent
                        .entry(self.partition.region_by_support[support])
                        .or_default()
                        .insert(support);
                }
            }
        }
        let mut choices = by_parent
            .into_values()
            .map(|supports| supports.into_iter().collect::<Vec<_>>())
            .collect::<Vec<_>>();
        if choices.len() > 1 {
            let mut all = choices.iter().flatten().copied().collect::<Vec<_>>();
            all.sort_unstable();
            choices.push(all);
        }
        choices.retain(|group| group.iter().all(|id| self.permitted.contains(id)));
        choices.sort_unstable();
        choices.dedup();
        choices
    }

    // A native interval can cover several original source chords. Releasing
    // its complete support set on either side is a candidate, not an
    // assumption that the continuous certificate will then succeed.
    fn contact_choices(&self, edges: &[RegionBoundaryEdge], selected: &[usize]) -> Vec<Vec<usize>> {
        let mut sides = [BTreeSet::new(), BTreeSet::new()];
        for edge in edges {
            for (side, polygon) in [Some(edge.interior_polygon), edge.exterior_polygon]
                .into_iter()
                .enumerate()
            {
                if let Some(support) = polygon
                    .and_then(|id| self.evidence.source_planar_support.get(id))
                    .copied()
                    && selected.binary_search(&support).is_err()
                {
                    sides[side].insert(support);
                }
            }
        }
        sides
            .into_iter()
            .filter(|side| !side.is_empty())
            .map(|side| side.into_iter().collect())
            .collect()
    }

    // A failed native edge can be constrained by any retained carrier at
    // either endpoint, not just the two supports along its source chords.
    fn edge_repair_choices(
        &self,
        edges: &[RegionBoundaryEdge],
        selected: &[usize],
    ) -> Vec<Vec<usize>> {
        let mut alternatives = self.contact_choices(edges, selected);
        let vertices = edges
            .iter()
            .flat_map(|edge| edge.vertices)
            .collect::<BTreeSet<_>>();
        alternatives.extend(
            vertices
                .iter()
                .flat_map(|&vertex| self.junction_choices(vertex, selected)),
        );
        // A shared curve is constrained along its entire source path.
        // Remove a parent constraint jointly at all its path vertices,
        // including supports incident only at a vertex. Single-vertex
        // changes remain alternatives, not prerequisites for this proposal.
        alternatives.extend(self.incident_release_choices(vertices, selected));
        alternatives
    }

    // A facet's original polygon is retained even after a connected patch
    // coalesces its internal triangulation. Only its actual edge neighbors
    // and incident junction constraints are relevant local repairs.
    fn facet_choices(&self, polygon: usize, selected: &[usize]) -> Vec<Vec<usize>> {
        let Some(&support) = self.evidence.source_planar_support.get(polygon) else {
            return Vec::new();
        };
        let mut neighbors = BTreeSet::new();
        for &id in &self.evidence.support_interface_indices[support] {
            let interface = &self.evidence.support_interfaces[id];
            let side = usize::from(interface.supports[0] != support);
            let other = interface.supports[1 - side];
            if selected.binary_search(&other).is_err()
                && interface
                    .source_polygon_pairs
                    .iter()
                    .any(|pair| pair[side] == polygon)
            {
                neighbors.insert(other);
            }
        }
        let mut choices = neighbors.iter().map(|&id| vec![id]).collect::<Vec<_>>();
        if neighbors.len() > 1 {
            choices.push(neighbors.into_iter().collect());
        }
        if let Some(vertices) = self.evidence.source_polygon_vertices(polygon) {
            for &vertex in vertices {
                choices.extend(self.junction_choices(vertex, selected));
            }
        }
        choices
    }

    // A reversed native facet can result from interacting constraints at
    // several corners. Releasing one carrier at one junction may leave the
    // other end of the same collapsed edge pinned. Propose restoring all
    // affected original corners together. This is a geometric hypothesis,
    // not a necessary release: preserve ordinary localized repair choices.
    pub(super) fn facet_restoration(
        &self,
        error: &HybridRecoveryError,
        selected: &[usize],
    ) -> Vec<Vec<Vec<usize>>> {
        use crate::{InnerSpace, Point3, Vector3, mesh_recovery::BoundaryPatchError};
        let HybridRecoveryError::Patch {
            error:
                BoundaryPatchError::Facet {
                    source_vertex_ids,
                    input,
                    ..
                },
            ..
        } = error
        else {
            return Vec::new();
        };
        let normal = |points: &[Point3]| {
            let origin = points[0];
            points
                .iter()
                .zip(points.iter().cycle().skip(1))
                .map(|(&a, &b)| (a - origin).cross(b - origin))
                .sum::<Vector3>()
        };
        if input.source.len() < 3
            || input.source.len() != input.native.len()
            || source_vertex_ids.len() != input.source.len()
            || source_vertex_ids
                .iter()
                .zip(&input.source)
                .any(|(&id, point)| self.evidence.source.positions.get(id) != Some(point))
        {
            return Vec::new();
        }
        let agreement = normal(&input.source).dot(normal(&input.native));
        if !agreement.is_finite() || agreement > 0.0 {
            return Vec::new();
        }
        let tolerance = self
            .options
            .patch
            .intersection_tolerance
            .min(self.options.strict.intersection_tolerance);
        let mut blockers = BTreeSet::new();
        let mut incident = BTreeSet::new();
        for ((&vertex, &source), &native) in source_vertex_ids
            .iter()
            .zip(&input.source)
            .zip(&input.native)
        {
            if (source - native).magnitude() <= tolerance {
                continue;
            }
            for &support in &self.vertex_supports[vertex] {
                if selected.binary_search(&support).is_ok() {
                    continue;
                }
                incident.insert(support);
                let parent = self.partition.region_by_support[support];
                let Some(carrier) = self.partition.carriers[parent] else {
                    continue;
                };
                if vertex_distance_witness(carrier, source)
                    .is_some_and(|distance| distance > tolerance)
                {
                    blockers.insert(support);
                }
            }
        }
        let mut alternatives = [blockers, incident]
            .into_iter()
            .filter(|set| !set.is_empty() && set.iter().all(|id| self.permitted.contains(id)))
            .map(|set| set.into_iter().collect::<Vec<_>>())
            .collect::<Vec<_>>();
        alternatives.sort_unstable();
        alternatives.dedup();
        if alternatives.is_empty() {
            Vec::new()
        } else {
            vec![alternatives]
        }
    }

    pub(super) fn repair_choices(
        &self,
        error: &HybridRecoveryError,
        selected: &[usize],
    ) -> Vec<Vec<Vec<usize>>> {
        let mut choices = match error {
            HybridRecoveryError::UnresolvedJunctions(vertices) => vertices
                .iter()
                .map(|&id| self.junction_choices(id, selected))
                .collect(),
            HybridRecoveryError::PinchedPatchBoundary { gap_choices, .. } => gap_choices.to_vec(),
            HybridRecoveryError::PatchVertexOwnership(vertex) => {
                vec![self.junction_choices(*vertex, selected)]
            }
            HybridRecoveryError::RevolutionCrossings(crossings) => crossings
                .iter()
                .map(|crossing| {
                    crossing
                        .source_edges
                        .iter()
                        .flat_map(|edges| self.contact_choices(edges, selected))
                        .collect()
                })
                .collect(),
            HybridRecoveryError::RetainedTrim { source_edges, .. } => {
                vec![self.edge_repair_choices(source_edges, selected)]
            }
            HybridRecoveryError::LiftedEdge { edge, .. } => {
                vec![self.edge_repair_choices(std::slice::from_ref(edge), selected)]
            }
            HybridRecoveryError::Patch {
                source_polygon: Some(polygon),
                ..
            } => vec![self.facet_choices(*polygon, selected)],
            HybridRecoveryError::RetainedRegion {
                supports,
                source_paths,
                vertices,
                ..
            } => {
                let mut alternatives = vec![supports.to_vec()];
                for path in source_paths {
                    alternatives.extend(self.edge_repair_choices(path, selected));
                }
                for &vertex in vertices {
                    alternatives.extend(self.junction_choices(vertex, selected));
                }
                vec![alternatives]
            }
            _ => Vec::new(),
        };
        for alternatives in &mut choices {
            alternatives.retain(|group| {
                !group.is_empty() && group.iter().all(|id| self.permitted.contains(id))
            });
            alternatives.sort_unstable();
            alternatives.dedup();
        }
        choices.sort_unstable();
        choices.dedup();
        choices
    }

    fn initial(
        &self,
        seed: HybridRefinementSeed<'_>,
    ) -> Result<BTreeSet<usize>, HybridRecoveryError> {
        let partition = self.partition;
        let selected = match seed {
            HybridRefinementSeed::Regions(regions) => {
                if regions
                    .iter()
                    .any(|&id| partition.carriers.get(id).is_none_or(Option::is_none))
                {
                    return Err(HybridRecoveryError::InvalidInput);
                }
                let required = regions.iter().copied().collect::<BTreeSet<_>>();
                partition
                    .region_by_support
                    .iter()
                    .enumerate()
                    .filter_map(|(support, region)| required.contains(region).then_some(support))
                    .collect::<BTreeSet<_>>()
            }
            HybridRefinementSeed::Supports(supports) => {
                if supports
                    .iter()
                    .any(|&id| id >= self.evidence.planar_supports.len())
                {
                    return Err(HybridRecoveryError::InvalidInput);
                }
                supports.iter().copied().collect::<BTreeSet<_>>()
            }
        };
        if selected.is_empty() {
            return Err(HybridRecoveryError::InvalidInput);
        }
        Ok(selected)
    }

    fn chord_conflicts(
        &self,
        support: usize,
        selected: &BTreeSet<usize>,
    ) -> Vec<PatchSupportConflict> {
        self.evidence.support_interface_indices[support]
            .iter()
            .filter_map(|&id| {
                let interface = &self.evidence.support_interfaces[id];
                let [a, b] = interface.supports;
                let outside = if a == support { b } else { a };
                if selected.contains(&outside) {
                    return None;
                }
                let parent_region = self.partition.region_by_support[outside];
                let carrier = self.partition.carriers[parent_region]?;
                interface.source_edges.iter().find_map(|&edge| {
                    let [a, b] = edge.map(|id| self.evidence.source.positions[id]);
                    let distance_lower_witness = carrier_distance_witness(carrier, a, b)?;
                    (distance_lower_witness
                        > self.options.patch.budget.chord
                            + self.options.patch.intersection_tolerance)
                        .then_some(PatchSupportConflict {
                            support: outside,
                            parent_region,
                            locus: PatchSupportLocus::Chord(edge),
                            distance_lower_witness,
                        })
                })
            })
            .collect()
    }

    fn expand(
        &self,
        seed: HybridRefinementSeed<'_>,
        limit: usize,
    ) -> Result<SupportSelection, HybridRecoveryError> {
        let mut selected = self.initial(seed)?;
        let mut pending = selected.iter().copied().collect::<VecDeque<_>>();
        let mut conflicts = Vec::new();
        let mut added_polygons = 0_usize;
        while let Some(support) = pending.pop_front() {
            // Every retained support incident at an exposed source vertex
            // is constrained to the same displacement ball, even if it
            // meets the patch only at a point. Releasing another support
            // can expose new junctions; compute the transitive closure.
            let vertex_conflicts = self.evidence.planar_supports[support]
                .source_vertices()
                .iter()
                .flat_map(|&id| self.vertex_conflicts[id].iter().cloned());
            let chord_conflicts = self.chord_conflicts(support, &selected);
            for conflict in vertex_conflicts.chain(chord_conflicts) {
                let outside = conflict.support;
                if selected.contains(&outside) {
                    continue;
                }
                if !self.permitted.contains(&outside) {
                    return Err(HybridRecoveryError::ForbiddenSupport(conflict));
                }
                added_polygons = added_polygons
                    .checked_add(
                        self.evidence.planar_supports[outside]
                            .source_face_indices
                            .len(),
                    )
                    .ok_or(HybridRecoveryError::InvalidInput)?;
                if added_polygons > limit {
                    return Err(HybridRecoveryError::SupportLimit {
                        required: added_polygons,
                        limit,
                    });
                }
                selected.insert(outside);
                conflicts.push(conflict);
                pending.push_back(outside);
            }
        }
        Ok(SupportSelection {
            selected,
            conflicts,
            added_polygons,
        })
    }

    // Mandatory closure of one seed is contained in the closure of any
    // seed set containing it. The same index is used for cover costs and
    // the actual transaction, so it cannot underestimate mandatory work.
    pub(super) fn closure(&self, support: usize) -> Result<BTreeSet<usize>, HybridRecoveryError> {
        if !self.permitted.contains(&support) {
            return Err(HybridRecoveryError::NoSupportCandidate);
        }
        let cost = self
            .evidence
            .planar_supports
            .get(support)
            .ok_or(HybridRecoveryError::InvalidInput)?
            .source_face_indices
            .len();
        let limit = self.options.max_added_polygons;
        let remaining = limit
            .checked_sub(cost)
            .ok_or(HybridRecoveryError::SupportLimit {
                required: cost,
                limit,
            })?;
        self.expand(HybridRefinementSeed::Supports(&[support]), remaining)
            .map(|selection| selection.selected)
    }
}

fn vertex_distance_witness(carrier: SurfaceCarrier, point: crate::Point3) -> Option<f64> {
    // The normalized plane/meridian residual is a lower bound on distance
    // to the retained carrier, also at point-only source contacts.
    let residual = carrier.signed_constraint(point).map(|(_, r)| r.abs());
    match residual {
        Some(distance) if distance.is_finite() => Some(
            8.0_f64
                .mul_add(-super::junction_roundoff(point, &[carrier]), distance)
                .max(0.0),
        ),
        _ => carrier_distance_witness(carrier, point, point),
    }
}

#[cfg(test)]
fn expand_supports(
    evidence: &MeshEvidence,
    partition: &SurfaceRegionPartition,
    seed: HybridRefinementSeed<'_>,
    permitted: &[usize],
    options: HybridRefinementOptions,
) -> Result<SupportSelection, HybridRecoveryError> {
    ReleaseContext::new(evidence, partition, permitted, options)?
        .expand(seed, options.max_added_polygons)
}

struct RefinedPartition {
    partition: SurfaceRegionPartition,
    parents: Vec<Option<usize>>,
    selected_regions: Vec<usize>,
}

fn split_partition(
    index: &RegionBoundaryIndex<'_>,
    evidence: &MeshEvidence,
    original: &SurfaceRegionPartition,
    selected: &BTreeSet<usize>,
) -> Result<RefinedPartition, RegionBoundaryError> {
    let labels = original
        .region_by_support
        .iter()
        .enumerate()
        .map(|(support, &parent)| (parent, selected.contains(&support)))
        .collect::<Vec<_>>();
    if labels.len() != evidence.planar_supports.len() {
        return Err(RegionBoundaryError::InvalidPartition);
    }
    let partition = index.repartition_connected(&labels, |(parent, _)| {
        original.carriers.get(parent).copied().flatten()
    })?;
    let mut parents = vec![None; labels.len()];
    let mut selected_regions = Vec::new();
    for (region, carrier) in partition.carriers.iter().enumerate() {
        if carrier.is_some() {
            let (parent, approximate) = labels[region];
            parents[region] = Some(parent);
            if approximate {
                selected_regions.push(region);
            }
        }
    }
    Ok(RefinedPartition {
        partition,
        parents,
        selected_regions,
    })
}

// A retained face may fail because a crossing was already present
// in the newly split baseline, not because a patch changed either trim.
// Preserve the actual pair instead of charging an unrelated face incident
// to one of the crossing trims.
fn original_crossing_witnesses(
    region: usize,
    graph: &SharedTrimGraph,
    result: &HybridRecovery,
) -> Vec<super::HybridCrossingWitness> {
    result
        .revolution_crossings
        .iter()
        .filter(|witness| {
            witness.trims.iter().any(|&id| {
                graph
                    .trims
                    .get(id)
                    .is_some_and(|trim| trim.regions.0 == region || trim.regions.1 == Some(region))
            })
        })
        .cloned()
        .collect()
}

fn check_original_retention(
    original: &HybridSource<'_>,
    refined: &RefinedPartition,
    graph: &crate::mesh_recovery::SharedTrimGraph,
    result: &HybridRecovery,
) -> Result<(), HybridRecoveryError> {
    let selected = refined
        .selected_regions
        .iter()
        .copied()
        .collect::<BTreeSet<_>>();
    let old = original
        .native
        .regions
        .iter()
        .map(|region| (region.region, region))
        .collect::<BTreeMap<_, _>>();
    for region in &result.native.regions {
        if selected.contains(&region.region) {
            continue;
        }
        let parent = refined.parents[region.region].ok_or(HybridRecoveryError::InvalidInput)?;
        let before = old[&parent];
        if before.faces.is_ok()
            && (region.faces.is_err() || (!before.requires_chart_cut && region.requires_chart_cut))
        {
            if region.faces.as_ref().err()
                == Some(&crate::mesh_recovery::NativeTrimError::RevolutionTrimCrossing)
            {
                let witnesses = original_crossing_witnesses(region.region, graph, result);
                if !witnesses.is_empty() {
                    return Err(HybridRecoveryError::RevolutionCrossings(
                        witnesses.into_boxed_slice(),
                    ));
                }
            }
            return Err(retained_region_error(
                region,
                &refined.partition,
                graph,
                &selected,
            ));
        }
    }
    // Original valid retained-retained contacts cannot disappear or become
    // unresolved merely because a new support seam changes the segmentation.
    let key = |[a, b]: [usize; 2]| [a.min(b), a.max(b)];
    let mut valid = BTreeSet::new();
    for (trim, native) in graph.trims.iter().zip(&result.native.trims) {
        if native.is_ok() {
            valid.extend(trim.source_edges.iter().map(|edge| key(edge.vertices)));
        }
    }
    for (id, (trim, native)) in original
        .trims
        .trims
        .iter()
        .zip(&original.native.trims)
        .enumerate()
    {
        if native.is_err() {
            continue;
        }
        for edge in &trim.source_edges {
            let inside = refined.partition.region_by_polygon[edge.interior_polygon];
            let outside = edge
                .exterior_polygon
                .map(|p| refined.partition.region_by_polygon[p]);
            if selected.contains(&inside) || outside.is_some_and(|r| selected.contains(&r)) {
                continue;
            }
            if !valid.contains(&key(edge.vertices)) {
                return Err(HybridRecoveryError::RetainedTrim {
                    trim: id,
                    source_edges: Box::new([*edge]),
                    error: crate::mesh_recovery::NativeTrimError::InvalidSource,
                });
            }
        }
    }
    Ok(())
}

impl RecoveredAnalyticMesh {
    /// Extend an explicit approximation request across only those source
    /// support interfaces with a witnessed impossible retained-carrier
    /// distance. Split each affected original region into connected
    /// selected and retained fragments without refitting its carrier.
    ///
    /// Additional support IDs must be explicitly permitted and their total
    /// source polygon count must fit the separate authorization budget.
    /// All geometric approximation bounds and original evidence are unchanged.
    /// A small distance witness is not proof that a lift will succeed.
    ///
    /// # Errors
    /// Rejects unauthorized releases, excessive expansion, unresolved
    /// geometry, and regressions of previously valid retained regions/trims.
    pub fn construct_refined_hybrid(
        &self,
        seed: HybridRefinementSeed<'_>,
        permitted_supports: &[usize],
        options: HybridRefinementOptions,
    ) -> Result<RefinedHybridRecovery, HybridRecoveryError> {
        HybridSource::primary(self).construct_refined_hybrid(seed, permitted_supports, options)
    }
}

impl HybridSource<'_> {
    pub(super) fn construct_refined_hybrid(
        &self,
        seed: HybridRefinementSeed<'_>,
        permitted_supports: &[usize],
        options: HybridRefinementOptions,
    ) -> Result<RefinedHybridRecovery, HybridRecoveryError> {
        let context = ReleaseContext::new(
            self.evidence,
            &self.reconciled.partition,
            permitted_supports,
            options,
        )?;
        self.construct_refined_with_context(seed, &context, options.max_added_polygons)
    }

    pub(super) fn construct_refined_with_context(
        &self,
        seed: HybridRefinementSeed<'_>,
        context: &ReleaseContext<'_>,
        limit: usize,
    ) -> Result<RefinedHybridRecovery, HybridRecoveryError> {
        let mut options = context.options;
        options.trim.source_chord_budget = match (
            self.trims.source_chord_budget,
            options.trim.source_chord_budget,
        ) {
            (Some(original), Some(requested)) => Some(original.min(requested)),
            (original, requested) => original.or(requested),
        };
        let index = RegionBoundaryIndex::new(self.evidence)?;
        let original = &self.reconciled.partition;
        let selection = context.expand(seed, limit)?;
        let selected_parents = selection
            .selected
            .iter()
            .map(|&support| original.region_by_support[support])
            .collect::<BTreeSet<_>>();
        let whole_regions =
            original
                .region_by_support
                .iter()
                .enumerate()
                .all(|(support, region)| {
                    !selected_parents.contains(region) || selection.selected.contains(&support)
                });
        if whole_regions
            && self.trims.source_chord_budget.map(f64::to_bits)
                == options.trim.source_chord_budget.map(f64::to_bits)
        {
            // No support ownership changed. Keep the exact existing
            // recognition/trim graph and native baseline; there is no
            // reason to fit all unchanged contacts again.
            let selected_regions = selected_parents.into_iter().collect::<Vec<_>>();
            let recovery =
                self.construct_hybrid(&selected_regions, options.patch, options.strict)?;
            return Ok(RefinedHybridRecovery {
                partition: original.clone(),
                parent_by_region: original
                    .carriers
                    .iter()
                    .enumerate()
                    .map(|(id, c)| c.as_ref().map(|_| id))
                    .collect(),
                selected_regions,
                conflicts: selection.conflicts,
                added_polygons: selection.added_polygons,
                trims: self.trims.clone(),
                recovery,
            });
        }
        let refined = split_partition(&index, self.evidence, original, &selection.selected)?;
        let mut graph = index.assemble_shared_trims(
            &refined.partition,
            &self.reconciled.positions,
            options.trim,
        )?;
        let mut baseline = index.construct_native_trims(
            &refined.partition,
            &graph,
            &self.reconciled.positions,
            options.strict,
        )?;
        index.repair_planar_intersections(
            &refined.partition,
            &self.reconciled.positions,
            &mut graph,
            &mut baseline,
            options.strict,
        )?;
        let recovery = HybridInput {
            evidence: self.evidence,
            partition: &refined.partition,
            graph: &graph,
            baseline: &baseline,
            positions: &self.reconciled.positions,
            selected: refined.selected_regions.iter().copied().collect(),
            patch: options.patch,
            strict: options.strict,
        }
        .assemble()?;
        check_original_retention(self, &refined, &graph, &recovery)?;
        Ok(RefinedHybridRecovery {
            partition: refined.partition,
            parent_by_region: refined.parents,
            selected_regions: refined.selected_regions,
            conflicts: selection.conflicts,
            added_polygons: selection.added_polygons,
            trims: graph,
            recovery,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::super::patch_lift::tests::spherical_fixture;
    use super::*;
    use crate::{Point3, Vector3, mesh_recovery::SurfaceRegionBudget};

    fn options(chord: f64, limit: usize) -> HybridRefinementOptions {
        HybridRefinementOptions {
            patch: RegionPatchOptions {
                budget: SurfaceRegionBudget {
                    vertex: 1e-8,
                    chord,
                },
                intersection_tolerance: 1e-10,
                angular_resolution: 1e-8,
            },
            strict: NativeTrimOptions {
                max_vertex_displacement: 1e-7,
                intersection_tolerance: 1e-10,
                angular_resolution: 1e-8,
            },
            trim: SharedTrimOptions {
                absolute_tolerance: 1e-7,
                relative_tolerance: 1e-5,
                max_interval_edges: 100,
                source_chord_budget: None,
            },
            max_added_polygons: limit,
        }
    }

    #[test]
    fn patch_gap_choices_preserve_complete_source_fans() {
        let gap = |vertex, supports: Vec<usize>| RegionBoundaryGap {
            vertex,
            source_polygons: Vec::new(),
            added_support_indices: supports,
        };
        let gaps = [
            gap(1, vec![2, 3]),
            gap(1, vec![4]),
            gap(1, vec![5]),
            gap(7, vec![8]),
        ];
        assert_eq!(
            patch_gap_choices(&[1, 7, 9], &gaps),
            vec![
                vec![vec![2, 3, 4], vec![2, 3, 4, 5], vec![2, 3, 5], vec![4, 5]],
                vec![vec![8]],
                Vec::new(),
            ]
        );
    }

    #[test]
    fn cone_witness_is_normalized_spatial_distance() {
        let cone = SurfaceCarrier::LinearRevolution {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radius_at_origin: 1.0,
            slope: 1.0,
        };
        let a = Point3::new(1.0, 0.0, 0.0);
        let b = Point3::new(0.0, 1.0, 0.0);
        let expected = (1.0 - std::f64::consts::FRAC_1_SQRT_2) * std::f64::consts::FRAC_1_SQRT_2;
        let witness = carrier_distance_witness(cone, a, b).expect("finite meridian");
        assert!(witness <= expected + 1e-14);
        assert!(expected - witness < 1e-10);
        assert!(
            carrier_distance_witness(cone, a, Point3::new(2.0, 0.0, 1.0)).expect("generator")
                < 1e-12
        );
    }

    #[test]
    fn support_expansion_requires_permission_and_polygon_budget()
    -> Result<(), Box<dyn std::error::Error>> {
        let (evidence, partition, fallback, sphere) = spherical_fixture()?;
        let permitted = partition
            .region_by_support
            .iter()
            .enumerate()
            .filter_map(|(id, &r)| (r == sphere).then_some(id))
            .collect::<Vec<_>>();
        let unchanged = expand_supports(
            &evidence,
            &partition,
            HybridRefinementSeed::Regions(&fallback),
            &[],
            options(0.1, 0),
        )?;
        assert_eq!(unchanged.added_polygons, 0);
        assert!(matches!(
            expand_supports(
                &evidence,
                &partition,
                HybridRefinementSeed::Regions(&fallback),
                &[],
                options(0.02, 4)
            ),
            Err(HybridRecoveryError::ForbiddenSupport(_))
        ));
        assert!(matches!(
            expand_supports(
                &evidence,
                &partition,
                HybridRefinementSeed::Regions(&fallback),
                &permitted,
                options(0.02, 0)
            ),
            Err(HybridRecoveryError::SupportLimit { .. })
        ));
        let expanded = expand_supports(
            &evidence,
            &partition,
            HybridRefinementSeed::Regions(&fallback),
            &permitted,
            options(0.02, 4),
        )?;
        assert_eq!(expanded.added_polygons, 4);
        assert!(
            expanded
                .conflicts
                .iter()
                .all(|c| c.parent_region == sphere && c.distance_lower_witness > 0.02)
        );
        assert_eq!(expanded.selected.len(), evidence.planar_supports.len());
        Ok(())
    }

    #[test]
    fn vertex_budget_conflicts_propagate_independently_of_chord_budget()
    -> Result<(), Box<dyn std::error::Error>> {
        let (evidence, mut partition, fallback, sphere) = spherical_fixture()?;
        let Some(SurfaceCarrier::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            profile_radius,
        }) = partition.carriers[sphere]
        else {
            return Err("expected sphere carrier".into());
        };
        std::sync::Arc::make_mut(&mut partition.carriers)[sphere] =
            Some(SurfaceCarrier::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius: profile_radius + 1e-4,
            });
        let permitted = partition
            .region_by_support
            .iter()
            .enumerate()
            .filter_map(|(id, &region)| (region == sphere).then_some(id))
            .collect::<Vec<_>>();
        let policy = options(0.5, 4);
        assert!(matches!(
            expand_supports(
                &evidence,
                &partition,
                HybridRefinementSeed::Regions(&fallback),
                &[],
                policy
            ),
            Err(HybridRecoveryError::ForbiddenSupport(
                PatchSupportConflict {
                    locus: PatchSupportLocus::Vertex(_),
                    ..
                }
            ))
        ));
        let context = ReleaseContext::new(&evidence, &partition, &permitted, policy)?;
        let expanded = context.expand(HybridRefinementSeed::Regions(&fallback), 4)?;
        assert_eq!(expanded.added_polygons, 4);
        assert!(
            expanded
                .conflicts
                .iter()
                .all(|c| matches!(c.locus, PatchSupportLocus::Vertex(_))
                    && c.distance_lower_witness > policy.patch.budget.vertex)
        );
        let unauthorized = partition
            .region_by_support
            .iter()
            .position(|&region| region != sphere)
            .ok_or("fallback support")?;
        assert!(matches!(
            context.closure(unauthorized),
            Err(HybridRecoveryError::NoSupportCandidate)
        ));
        Ok(())
    }

    #[test]
    fn junction_release_alternatives_remove_complete_incident_carrier_groups()
    -> Result<(), Box<dyn std::error::Error>> {
        let (evidence, partition, _, sphere) = spherical_fixture()?;
        let selected = vec![evidence.source_planar_support[4]];
        let permitted = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let policy = options(0.25, 10);
        let context = ReleaseContext::new(&evidence, &partition, &permitted, policy)?;
        let (vertex, sphere_supports) = context.evidence.planar_supports[selected[0]]
            .source_vertices()
            .iter()
            .find_map(|&vertex| {
                let supports = context.vertex_supports[vertex]
                    .iter()
                    .copied()
                    .filter(|&support| partition.region_by_support[support] == sphere)
                    .collect::<Vec<_>>();
                (supports.len() > 1).then_some((vertex, supports))
            })
            .ok_or("multiple spherical supports at an exposed junction")?;
        let choices = context.junction_choices(vertex, &selected);
        assert!(choices.contains(&sphere_supports));
        assert!(choices.iter().all(|choice| {
            !choice.contains(&selected[0])
                && choice
                    .iter()
                    .all(|id| context.vertex_supports[vertex].contains(id))
        }));
        assert!(choices.iter().all(|choice| {
            let count = sphere_supports
                .iter()
                .filter(|id| choice.contains(id))
                .count();
            count == 0 || count == sphere_supports.len()
        }));
        let restricted = permitted
            .into_iter()
            .filter(|id| *id != sphere_supports[0])
            .collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &restricted, policy)?;
        assert!(
            context
                .junction_choices(vertex, &selected)
                .iter()
                .all(|choice| { sphere_supports.iter().all(|id| !choice.contains(id)) })
        );
        assert_eq!(
            context.junction_choices(evidence.source.positions.len(), &selected),
            [] as [std::vec::Vec<usize>; 0]
        );
        Ok(())
    }

    #[test]
    fn crossing_repair_uses_original_incidence_not_transaction_trim_ids()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::{HybridCrossingWitness, NativeTrimError};
        let (evidence, partition, _, _) = spherical_fixture()?;
        let interface = evidence
            .support_interfaces
            .first()
            .ok_or("source interface")?;
        let [left, right] = interface.supports;
        let [a, b] = interface.source_polygon_pairs[0];
        let edge = RegionBoundaryEdge {
            vertices: interface.source_edges[0],
            interior_polygon: a,
            exterior_polygon: Some(b),
        };
        let permitted = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &permitted, options(0.25, 10))?;
        let crossing =
            HybridRecoveryError::RevolutionCrossings(Box::new([HybridCrossingWitness {
                trims: [usize::MAX, usize::MAX - 1],
                source_edges: [Box::new([edge]), Box::new([edge])],
            }]));
        assert_eq!(
            context.repair_choices(&crossing, &[]),
            vec![vec![vec![left], vec![right]]]
        );
        assert_eq!(
            context.repair_choices(&crossing, &[left]),
            vec![vec![vec![right]]]
        );
        let trim = HybridRecoveryError::RetainedTrim {
            trim: usize::MAX,
            source_edges: Box::new([edge]),
            error: NativeTrimError::EdgeGeometry,
        };
        let choices = context.repair_choices(&trim, &[left]);
        assert_eq!(choices.len(), 1);
        assert!(choices[0].contains(&vec![right]));
        assert!(choices[0].iter().all(|ids| !ids.contains(&left)));
        let limited = ReleaseContext::new(&evidence, &partition, &[left], options(0.25, 10))?;
        assert_eq!(
            limited.repair_choices(&crossing, &[left]),
            vec![Vec::<Vec<usize>>::new()]
        );
        Ok(())
    }

    #[test]
    fn failed_trim_can_release_a_third_carrier_at_its_endpoint()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::NativeTrimError;
        let (evidence, partition, _, sphere) = spherical_fixture()?;
        let (edge, incident) = evidence
            .support_interfaces
            .iter()
            .find_map(|interface| {
                let [left, right] = interface.supports;
                if [left, right]
                    .iter()
                    .any(|&id| partition.region_by_support[id] == sphere)
                {
                    return None;
                }
                for (&vertices, &[a, b]) in interface
                    .source_edges
                    .iter()
                    .zip(&interface.source_polygon_pairs)
                {
                    for vertex in vertices {
                        let group = evidence
                            .planar_supports
                            .iter()
                            .enumerate()
                            .filter(|(id, support)| {
                                partition.region_by_support[*id] == sphere
                                    && support.source_vertices().contains(&vertex)
                            })
                            .map(|(id, _)| id)
                            .collect::<Vec<_>>();
                        if !group.is_empty() {
                            return Some((
                                RegionBoundaryEdge {
                                    vertices,
                                    interior_polygon: a,
                                    exterior_polygon: Some(b),
                                },
                                group,
                            ));
                        }
                    }
                }
                None
            })
            .ok_or("contact with third incident carrier")?;
        let permitted = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let error = HybridRecoveryError::RetainedTrim {
            trim: usize::MAX,
            source_edges: Box::new([edge]),
            error: NativeTrimError::EdgeGeometry,
        };
        let context = ReleaseContext::new(&evidence, &partition, &permitted, options(0.25, 100))?;
        assert!(context.repair_choices(&error, &[])[0].contains(&incident));
        let restricted = permitted
            .into_iter()
            .filter(|id| *id != incident[0])
            .collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &restricted, options(0.25, 100))?;
        assert!(
            context.repair_choices(&error, &[])[0]
                .iter()
                .all(|choice| !choice.iter().any(|id| incident.contains(id)))
        );
        Ok(())
    }

    #[test]
    fn failed_path_can_release_a_carrier_at_both_ends_without_unrelated_faces()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::NativeTrimError;
        let (evidence, partition, _, sphere) = spherical_fixture()?;
        let permitted = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &permitted, options(0.25, 100))?;
        let (edge, joint) = evidence
            .support_interfaces
            .iter()
            .find_map(|interface| {
                for (&vertices, &[a, b]) in interface
                    .source_edges
                    .iter()
                    .zip(&interface.source_polygon_pairs)
                {
                    let incident = vertices.map(|v| {
                        context.vertex_supports[v]
                            .iter()
                            .copied()
                            .filter(|&support| partition.region_by_support[support] == sphere)
                            .collect::<BTreeSet<_>>()
                    });
                    if !incident[0].is_subset(&incident[1]) && !incident[1].is_subset(&incident[0])
                    {
                        let joint = incident[0].union(&incident[1]).copied().collect::<Vec<_>>();
                        return Some((
                            RegionBoundaryEdge {
                                vertices,
                                interior_polygon: a,
                                exterior_polygon: Some(b),
                            },
                            joint,
                        ));
                    }
                }
                None
            })
            .ok_or("source edge with independently constrained endpoints")?;
        let error = HybridRecoveryError::RetainedTrim {
            trim: usize::MAX,
            source_edges: Box::new([edge]),
            error: NativeTrimError::EdgeGeometry,
        };
        let choices = context.repair_choices(&error, &[]);
        assert!(
            choices[0].contains(&joint),
            "whole path must be releasable in one transaction"
        );
        // Partial authorization must never silently omit one endpoint.
        let restricted = permitted
            .into_iter()
            .filter(|id| *id != joint[0])
            .collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &restricted, options(0.25, 100))?;
        assert!(
            context.repair_choices(&error, &[])[0]
                .iter()
                .all(|choice| !choice.contains(&joint[0]))
        );
        Ok(())
    }

    #[test]
    fn retained_region_repair_keeps_local_source_paths_and_whole_fallback()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::NativeTrimError;
        let (evidence, partition, _, _) = spherical_fixture()?;
        let interface = evidence
            .support_interfaces
            .first()
            .ok_or("source interface")?;
        let [left, right] = interface.supports;
        let [a, b] = interface.source_polygon_pairs[0];
        let edge = RegionBoundaryEdge {
            vertices: interface.source_edges[0],
            interior_polygon: a,
            exterior_polygon: Some(b),
        };
        let permitted = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &permitted, options(0.25, 100))?;
        let whole = permitted
            .iter()
            .copied()
            .filter(|&id| id != left)
            .collect::<Vec<_>>();
        let error = HybridRecoveryError::RetainedRegion {
            region: usize::MAX,
            supports: whole.clone().into_boxed_slice(),
            error: Some(NativeTrimError::FaceGeometry),
            requires_chart_cut: false,
            source_paths: Box::new([Box::new([edge])]),
            vertices: Box::new([]),
        };
        let choices = context.repair_choices(&error, &[left]);
        assert_eq!(choices.len(), 1);
        assert!(choices[0].contains(&vec![right]));
        assert!(choices[0].contains(&whole));
        assert!(choices[0].iter().all(|ids| !ids.contains(&left)));
        let limited = ReleaseContext::new(&evidence, &partition, &[right], options(0.25, 100))?;
        assert_eq!(
            limited.repair_choices(&error, &[left]),
            vec![vec![vec![right]]]
        );
        Ok(())
    }

    #[test]
    fn failed_facet_repair_considers_the_actual_adjacent_supports()
    -> Result<(), Box<dyn std::error::Error>> {
        let (evidence, partition, _, _) = spherical_fixture()?;
        let interface = evidence
            .support_interfaces
            .first()
            .ok_or("source interface")?;
        let [left, right] = interface.supports;
        let polygon = interface.source_polygon_pairs[0][0];
        let allowed = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &allowed, options(0.25, 10))?;
        let choices = context.facet_choices(polygon, &[left]);
        assert!(choices.contains(&vec![right]));
        let source = evidence
            .source_polygon_vertices(polygon)
            .ok_or("source polygon")?;
        assert!(choices.iter().flatten().all(|&support| {
            support != left
                && context.evidence.planar_supports[support]
                    .source_vertices()
                    .iter()
                    .any(|id| source.contains(id))
        }));
        Ok(())
    }

    #[test]
    fn reversed_facet_restoration_combines_moved_corner_constraints()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::mesh_recovery::{BoundaryFacetError, BoundaryFacetInput, BoundaryPatchError};
        let (evidence, partition, _, _) = spherical_fixture()?;
        let polygon = 0;
        let support = evidence.source_planar_support[polygon];
        let vertices = evidence
            .source_polygon_vertices(polygon)
            .ok_or("source facet")?
            .to_vec();
        let source = vertices
            .iter()
            .map(|&id| evidence.source.positions[id])
            .collect::<Vec<_>>();
        let mut native = source.clone();
        native.reverse();
        let failure = |native| HybridRecoveryError::Patch {
            region: partition.region_by_support[support],
            source_polygon: Some(polygon),
            error: BoundaryPatchError::Facet {
                polygon: 0,
                error: BoundaryFacetError::InvalidBoundary,
                source_vertex_ids: vertices.clone(),
                input: Box::new(BoundaryFacetInput {
                    source: source.clone(),
                    native,
                    curves: Vec::new(),
                    budget: 0.25,
                }),
            },
        };
        let allowed = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let context = ReleaseContext::new(&evidence, &partition, &allowed, options(0.25, 100))?;
        let expected = vertices
            .iter()
            .zip(source.iter().zip(&native))
            .filter(|&(_, (a, b))| a != b)
            .flat_map(|(&id, _)| context.vertex_supports[id].iter().copied())
            .filter(|&id| id != support)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        assert_ne!(expected, [] as [usize; 0]);
        let alternatives = context.facet_restoration(&failure(native), &[support]);
        assert_eq!(alternatives.len(), 1);
        assert!(alternatives[0].contains(&expected));
        assert_eq!(
            context.facet_restoration(&failure(source.clone()), &[support]),
            [] as [std::vec::Vec<std::vec::Vec<usize>>; 0]
        );
        let restricted =
            ReleaseContext::new(&evidence, &partition, &[support], options(0.25, 100))?;
        let mut reversed = source.clone();
        reversed.reverse();
        assert_eq!(
            restricted.facet_restoration(&failure(reversed), &[support]),
            [] as [std::vec::Vec<std::vec::Vec<usize>>; 0]
        );
        Ok(())
    }

    #[test]
    fn explicit_support_seed_does_not_release_entire_parent()
    -> Result<(), Box<dyn std::error::Error>> {
        let (evidence, partition, _, sphere) = spherical_fixture()?;
        let support = evidence.source_planar_support[0];
        assert_eq!(partition.region_by_support[support], sphere);
        let selected = expand_supports(
            &evidence,
            &partition,
            HybridRefinementSeed::Supports(&[support]),
            &[],
            options(0.5, 0),
        )?;
        assert_eq!(selected.selected, BTreeSet::from([support]));
        assert_eq!(selected.added_polygons, 0);
        assert!(matches!(
            expand_supports(
                &evidence,
                &partition,
                HybridRefinementSeed::Supports(&[evidence.planar_supports.len()]),
                &[],
                options(0.5, 0)
            ),
            Err(HybridRecoveryError::InvalidInput)
        ));
        Ok(())
    }

    #[test]
    fn partition_refinement_retains_other_supports_on_their_original_carrier()
    -> Result<(), Box<dyn std::error::Error>> {
        let (evidence, partition, _, sphere) = spherical_fixture()?;
        let index = RegionBoundaryIndex::new(&evidence)?;
        let selected = BTreeSet::from([evidence.source_planar_support[0]]);
        let refined = split_partition(&index, &evidence, &partition, &selected)?;
        assert_eq!(refined.selected_regions.len(), 1);
        let release = refined.selected_regions[0];
        assert_eq!(refined.parents[release], Some(sphere));
        for (id, &support) in evidence.source_planar_support.iter().enumerate() {
            let region = refined.partition.region_by_polygon[id];
            assert_eq!(
                refined.parents[region],
                Some(partition.region_by_polygon[id])
            );
            assert_eq!(region == release, selected.contains(&support));
        }
        assert_eq!(
            *refined.partition.contacts,
            index.partition_contacts(&refined.partition.region_by_polygon)?
        );
        assert!(
            refined
                .partition
                .carriers
                .iter()
                .enumerate()
                .filter(|(r, _)| refined.parents[*r] == Some(sphere))
                .all(|(_, c)| matches!(c, Some(SurfaceCarrier::CircularRevolution { .. })))
        );
        Ok(())
    }
}
