//! Axis-conditioned source evidence, independent of the local strip classifier.
//! Repeated observed meridian stations compress redundant azimuth samples;
//! source support connectivity is retained separately from the projection.

use super::super::sample_fit::fit_circle_2d;
use super::meridian::{
    AxialGrouping, MeridianClusters, circular_profile_normal, cluster_meridian,
    cluster_meridian_with_hint,
};
use super::{
    CarrierResidual, CircularMeridianEvidence, MeshEvidence, RegionBoundaryIndex, SurfaceCarrier,
    measure_circular_meridian,
};
use crate::mesh_recovery::MeshCarrierEvidence;
use crate::{InnerSpace, Point3, Vector3};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// Projected sample and fitting budgets, in original mesh units.
#[derive(Clone, Copy, Debug)]
pub struct MeridianGraphOptions {
    /// Coordinate resolution for seed-anchored station clustering.
    pub station_resolution: f64,
    /// Absolute source-vertex error allowed when testing a profile.
    pub vertex_tolerance: f64,
    /// Relative source error bound, also limited by observed meridian extent.
    pub relative_tolerance: f64,
    /// Maximum continuous chord residual relative to the local radial
    /// scale of an affine meridian. Sparse faceted polygons may interpolate
    /// the same circle; a local approximation envelope keeps those
    /// alternatives distinguishable from well-sampled surfaces.
    pub max_linear_relative_chord_error: f64,
    /// Maximum continuous chord error relative to the observed circular
    /// meridian scale. A separate explicit sampling envelope is needed
    /// because exact vertex interpolation cannot identify a design surface.
    pub max_circular_relative_chord_error: f64,
    /// Source-normal comparison uncertainty in radians.
    pub normal_tolerance_radians: f64,
}

impl MeridianGraphOptions {
    fn valid(self) -> bool {
        self.station_resolution.is_finite()
            && self.station_resolution > 0.0
            && self.vertex_tolerance.is_finite()
            && self.vertex_tolerance > 0.0
            && self.relative_tolerance.is_finite()
            && self.relative_tolerance > 0.0
            && self.max_linear_relative_chord_error.is_finite()
            && self.max_linear_relative_chord_error > 0.0
            && self.max_circular_relative_chord_error.is_finite()
            && self.max_circular_relative_chord_error > 0.0
            && (0.0..std::f64::consts::FRAC_PI_2).contains(&self.normal_tolerance_radians)
    }
}

/// A repeated axial/radial observation under an independently placed axis.
#[derive(Clone, Debug)]
pub struct MeridianStation {
    /// Mean axial coordinate relative to the index axis origin.
    pub axial: f64,
    /// Mean distance from the index axis.
    pub radius: f64,
    /// Observed nonparallel azimuth displacement, in length units.
    pub transverse_span: f64,
}

/// Original supports independently sampling the same meridian interval.
#[derive(Clone, Debug)]
pub struct MeridianTransition {
    /// Endpoints in canonical station order.
    pub stations: [usize; 2],
    /// Both endpoints have resolved azimuth sampling; even a single planar
    /// tangent strip can link independently repeated adjacent intervals.
    pub sampled: bool,
    /// Distinct support normals span resolved directions around the axis.
    pub repeated: bool,
}

/// A complete, source-connected circular meridian proposal.
#[derive(Clone, Debug)]
pub struct StationMeridianCandidate {
    /// Sorted original support membership, never projected connectivity alone.
    pub supports: Vec<usize>,
    /// Number of independently repeated stations in its source-connected core.
    pub repeated_stations: usize,
    /// Complete original vertex and oriented normal measurements.
    pub fit: CircularMeridianEvidence,
    /// Continuous approximation bounds on every original source chord.
    pub source_chords: CarrierResidual,
    /// Absolute continuous chord approximation budget.
    pub chord_tolerance: f64,
    /// Number of original polygons in the candidate.
    pub source_polygons: usize,
    /// Exact source boundary loop count.
    pub boundary_loops: usize,
}

/// Affine meridian candidate at an independently placed axis.
#[derive(Clone, Debug)]
pub struct StationLinearCandidate {
    /// Original whole support membership.
    pub supports: Vec<usize>,
    /// Fitted affine radial profile.
    pub carrier: SurfaceCarrier,
    /// Independently repeated stations inside the actual source core.
    pub repeated_stations: usize,
    /// Original source polygon count.
    pub source_polygons: usize,
    /// Maximum admitted source vertex error.
    pub vertex_tolerance: f64,
    /// Measured maximum source vertex error.
    pub max_vertex_residual: f64,
    /// Radial scale of the observed source domain, for chord approximation.
    pub chord_tolerance: f64,
    /// Continuous source chord measurement.
    pub source_chords: CarrierResidual,
}

/// Graph and result counts preserve the distinction between proposals and
/// an eventual globally selected B-rep.
#[derive(Debug)]
pub struct StationMeridianDiscovery {
    /// All connected three-station seed hypotheses.
    pub seed_count: usize,
    /// Distinct connected projected profiles with independent fourth stations.
    pub profile_count: usize,
    /// Complete, source-connected candidates, including competing alternatives.
    pub candidates: Vec<StationMeridianCandidate>,
}

mod packed;
use packed::PackedRows;

/// Observed meridian station graph at a fixed independently fitted axis.
///
/// A repeated station transition can seed a curved surface without first
/// identifying a conical strip. Projected adjacency is never used as actual
/// three-dimensional source connectivity.
pub struct MeridianStationGraph<'a> {
    evidence: &'a MeshEvidence,
    origin: Point3,
    axis: Vector3,
    options: MeridianGraphOptions,
    samples: Vec<(f64, f64)>,
    clusters: MeridianClusters,
    station_by_vertex: Vec<usize>,
    sampled: Vec<bool>,
    // Only stations in the sampled graph need repeated centroid access.
    // Unsampled centers used by a final connected refit are computed
    // directly from the same ordered original members, on demand.
    sampled_centers: Vec<(usize, (f64, f64))>,
    transitions: Vec<MeridianTransition>,
    transition_supports: PackedRows,
    supports_by_station: PackedRows,
    mixed_supports: Vec<usize>,
    adjacency: PackedRows,
}

/// Axis-independent source incidence reused across one support refinement pass.
pub(in crate::mesh_recovery) struct StationSourceIndex {
    by_vertex: PackedRows,
}

impl StationSourceIndex {
    pub(in crate::mesh_recovery) fn new(evidence: &MeshEvidence) -> Option<Self> {
        Some(Self {
            by_vertex: PackedRows::from_pairs(
                evidence.source.positions.len(),
                evidence
                    .planar_supports
                    .iter()
                    .enumerate()
                    .flat_map(|(support, plane)| {
                        plane
                            .source_vertices()
                            .iter()
                            .map(move |&vertex| (vertex, support))
                    }),
            )?,
        })
    }
}

impl<'a> MeridianStationGraph<'a> {
    /// Project every welded source vertex once and index whole planar supports.
    /// Returns None for invalid axis, tolerances, or source references.
    #[must_use = "the graph retains original source provenance"]
    pub fn new(
        evidence: &'a MeshEvidence,
        origin: Point3,
        axis: Vector3,
        options: MeridianGraphOptions,
    ) -> Option<Self> {
        Self::build(evidence, origin, axis, options, None, None)?.1
    }

    // Discovery requires a source interval between independently sampled
    // stations. Diagnostic construction retains all stations and intervals.
    pub(in crate::mesh_recovery) fn for_discovery(
        evidence: &'a MeshEvidence,
        origin: Point3,
        axis: Vector3,
        options: MeridianGraphOptions,
        source_index: &StationSourceIndex,
        hint: Option<&mut Option<AxialGrouping>>,
    ) -> Option<(usize, Option<Self>)> {
        Self::build(evidence, origin, axis, options, Some(source_index), hint)
    }

    fn build(
        evidence: &'a MeshEvidence,
        origin: Point3,
        axis: Vector3,
        options: MeridianGraphOptions,
        source_index: Option<&StationSourceIndex>,
        hint: Option<&mut Option<AxialGrouping>>,
    ) -> Option<(usize, Option<Self>)> {
        let skip_unsampled = source_index.is_some();
        if !options.valid()
            || !(0.0..=64.0 * f64::EPSILON).contains(&(axis.magnitude2() - 1.0).abs())
        {
            return None;
        }
        let samples = project_samples(evidence, origin, axis)?;
        let clusters = hint.map_or_else(
            || cluster_meridian(&samples, options.station_resolution),
            |hint| cluster_meridian_with_hint(&samples, options.station_resolution, hint),
        );
        let count = clusters.len();
        if skip_unsampled
            && clusters
                .ranges()
                .filter(|range| range.len() >= 3)
                .take(2)
                .count()
                < 2
        {
            return Some((count, None));
        }
        let (station_by_vertex, station_mask) = index_stations(
            evidence,
            origin,
            axis,
            &clusters,
            options.station_resolution,
        );
        let candidate_supports = if let Some(index) = source_index {
            let Some(supports) = sampled_source_supports(
                evidence,
                &clusters,
                &station_mask,
                &station_by_vertex,
                index,
            ) else {
                return Some((count, None));
            };
            Some(supports)
        } else {
            None
        };
        let sampled_centers = station_mask
            .iter()
            .enumerate()
            .filter(|&(_, sampled)| *sampled)
            .map(|(id, _)| (id, clusters.center(&samples, clusters.range(id))))
            .collect();
        let SupportIncidence {
            pairs: interval_pairs,
            by_station: supports_by_station,
            mixed: mixed_supports,
        } = index_supports(
            evidence,
            &station_by_vertex,
            &station_mask,
            candidate_supports.as_deref(),
        )?;
        let (transitions, transition_supports) =
            build_transitions(evidence, &station_mask, interval_pairs, options);
        let adjacency = PackedRows::from_pairs(
            count,
            transitions
                .iter()
                .filter(|edge| edge.sampled)
                .flat_map(|edge| {
                    let [a, b] = edge.stations;
                    [(a, b), (b, a)]
                }),
        )?;
        Some((
            count,
            Some(Self {
                evidence,
                origin,
                axis,
                options,
                samples,
                clusters,
                station_by_vertex,
                sampled: station_mask,
                sampled_centers,
                transitions,
                transition_supports,
                supports_by_station,
                mixed_supports,
                adjacency,
            }),
        ))
    }

    /// All source station observations, measured on demand.
    #[must_use = "stations include their original source vertices"]
    pub fn stations(&self) -> impl ExactSizeIterator<Item = MeridianStation> + '_ {
        (0..self.clusters.len()).map(|id| self.measure_station(id))
    }

    /// The original station observation at a canonical station ID.
    #[must_use = "the observation retains the original measured sample domain"]
    pub fn station(&self, id: usize) -> Option<MeridianStation> {
        (id < self.clusters.len()).then(|| self.measure_station(id))
    }

    fn station_center(&self, id: usize) -> (f64, f64) {
        self.sampled_centers
            .binary_search_by_key(&id, |(station, _)| *station)
            .map_or_else(
                |_| self.clusters.center(&self.samples, self.clusters.range(id)),
                |index| self.sampled_centers[index].1,
            )
    }

    fn measure_station(&self, id: usize) -> MeridianStation {
        let (axial, radius) = self.station_center(id);
        let members = &self.clusters.order[self.clusters.range(id)];
        MeridianStation {
            axial,
            radius,
            transverse_span: transverse_span(self.evidence, self.origin, self.axis, members),
        }
    }

    /// Original canonical vertex IDs within the requested station.
    #[must_use = "the returned samples preserve source provenance"]
    pub fn station_vertices(&self, id: usize) -> Option<&[usize]> {
        (id < self.clusters.len()).then(|| &self.clusters.order[self.clusters.range(id)])
    }

    /// Observed two-station intervals, including intervals without redundancy.
    #[must_use = "transition evidence must be retained"]
    pub fn transitions(&self) -> &[MeridianTransition] { &self.transitions }

    /// Complete original planar support membership of the indexed transition.
    #[must_use = "transition supports retain source provenance"]
    pub fn transition_supports(&self, id: usize) -> Option<&[usize]> {
        self.transition_supports.get(id)
    }

    /// Detect original planar groups which hide independently sampled
    /// rotational intervals. This is a refinement request, not a surface
    /// assignment. Isolate only those original facets which supply a
    /// repeated transition or link independently repeated stations. Other
    /// connected planar regions remain intact.
    #[must_use = "a refinement preserves source polygons and planar alternatives"]
    pub fn mixed_support_refinement_facets(&self) -> Vec<usize> {
        let mut pairs = BTreeMap::<[usize; 2], Vec<(usize, usize)>>::new();
        let repeated_stations = self
            .transitions
            .iter()
            .filter(|edge| edge.repeated)
            .flat_map(|edge| edge.stations)
            .collect::<BTreeSet<_>>();
        for &id in &self.mixed_supports {
            for &polygon in &self.evidence.planar_supports[id].source_face_indices {
                let Some(vertices) = self.evidence.source_polygon_vertices(polygon) else {
                    continue;
                };
                if let Some([a, b]) = two_station_ids(vertices, &self.station_by_vertex)
                    && self.sampled[a]
                    && self.sampled[b]
                {
                    pairs.entry([a, b]).or_default().push((id, polygon));
                }
            }
        }
        let mut split = BTreeSet::new();
        for (pair, members) in pairs {
            let mut parents = members
                .iter()
                .map(|&(parent, _)| parent)
                .collect::<Vec<_>>();
            parents.sort_unstable();
            parents.dedup();
            if pair.iter().all(|id| repeated_stations.contains(id))
                && self.bridge_has_independent_profile(pair)
            {
                split.extend(members.iter().map(|&(_, polygon)| polygon));
                continue;
            }
            let mut observed = parents.clone();
            if let Ok(id) = self
                .transitions
                .binary_search_by_key(&pair, |edge| edge.stations)
            {
                observed.extend(self.transition_supports[id].iter().copied());
            }
            if !distinct_normals(
                self.evidence,
                &observed,
                self.options.normal_tolerance_radians,
            ) {
                continue;
            }
            let [a, b] = pair;
            let (first_z, first_r) = self.station_center(a);
            let (second_z, second_r) = self.station_center(b);
            let span = second_z - first_z;
            if span.abs() <= self.options.station_resolution {
                continue;
            }
            let slope = (second_r - first_r) / span;
            let carrier = SurfaceCarrier::LinearRevolution {
                origin: self.origin,
                axis: self.axis,
                radius_at_origin: slope.mul_add(-first_z, first_r),
                slope,
            };
            let tolerance = first_r.min(second_r).mul_add(
                self.options.max_linear_relative_chord_error,
                self.options.vertex_tolerance,
            );
            for (_, polygon) in members {
                let Some(vertices) = self.evidence.source_polygon_vertices(polygon) else {
                    continue;
                };
                if vertices
                    .iter()
                    .zip(vertices.iter().cycle().skip(1))
                    .all(|(&a, &b)| {
                        carrier
                            .measure_segment(
                                self.evidence.source.positions[a],
                                self.evidence.source.positions[b],
                            )
                            .is_some_and(|r| r.upper_bound <= tolerance)
                    })
                {
                    split.insert(polygon);
                }
            }
        }
        split.into_iter().collect()
    }

    fn bridge_has_independent_profile(&self, [a, b]: [usize; 2]) -> bool {
        // A missing coplanar interval must connect two independently
        // observed neighboring intervals on one non-linear profile.
        for &left in &self.adjacency[a] {
            if left == b {
                continue;
            }
            let Some(profile) = self.fit_station_profile(&[left, a, b]) else {
                continue;
            };
            if self.adjacency[b].iter().any(|&right| {
                if right == a || right == left {
                    return false;
                }
                profile.error(self.station_center(right)) <= self.options.vertex_tolerance
            }) {
                return true;
            }
        }
        false
    }

    /// Discover circular profile candidates without any native CAD labels.
    ///
    /// Repeated transitions seed connected station triples; a fourth station
    /// independently tests the profile. Each source region must have a
    /// connected core spanning four resolved repeated stations and is then
    /// extended to any geometrically compatible whole support.
    #[must_use = "candidates must be checked before changing topology"]
    pub fn discover_circular(
        &self,
        boundary: &RegionBoundaryIndex<'_>,
    ) -> StationMeridianDiscovery {
        let seeds = self.seeds();
        let mut profiles = BTreeSet::new();
        let mut candidates = BTreeMap::new();
        for seed in &seeds {
            let Some(profile) = self.fit_station_profile(seed) else {
                continue;
            };
            let stations = self.connected_profile(seed, profile);
            if stations.len() < 4 || !profiles.insert(stations.clone()) {
                continue;
            }
            let Some(profile) = self.fit_station_profile(&stations) else {
                continue;
            };
            if stations
                .iter()
                .any(|&id| profile.error(self.station_center(id)) > self.options.vertex_tolerance)
            {
                continue;
            }
            for candidate in self.source_candidates(&stations, profile, boundary) {
                candidates
                    .entry(candidate.supports.clone())
                    .or_insert(candidate);
            }
        }
        let mut candidates = candidates.into_values().collect::<Vec<_>>();
        candidates.sort_unstable_by(|a, b| {
            b.source_polygons
                .cmp(&a.source_polygons)
                .then_with(|| {
                    a.fit
                        .max_vertex_residual
                        .total_cmp(&b.fit.max_vertex_residual)
                })
                .then_with(|| a.supports.cmp(&b.supports))
        });
        StationMeridianDiscovery {
            seed_count: seeds.len(),
            profile_count: profiles.len(),
            candidates,
        }
    }

    fn seeds(&self) -> BTreeSet<[usize; 3]> {
        let mut seeds = BTreeSet::new();
        for (center, neighbors) in self.adjacency.iter().enumerate() {
            for (i, &left) in neighbors.iter().enumerate() {
                for &right in &neighbors[i + 1..] {
                    let mut ids = [left, center, right];
                    ids.sort_unstable();
                    seeds.insert(ids);
                }
            }
        }
        seeds
    }

    fn fit_station_profile(&self, ids: &[usize]) -> Option<Profile> {
        let (first_z, first_r) = self.station_center(*ids.first()?);
        let local = ids
            .iter()
            .map(|&id| {
                let (z, r) = self.station_center(id);
                (z - first_z, r - first_r)
            })
            .collect::<Vec<_>>();
        let ([z, r], radius) = fit_circle_2d(&local)?;
        Some(Profile::Circular {
            z: z + first_z,
            r: r + first_r,
            radius,
        })
    }

    fn connected_profile(&self, seed: &[usize], profile: Profile) -> Vec<usize> {
        let mut visited = seed.iter().copied().collect::<BTreeSet<_>>();
        let mut queue = seed.iter().copied().collect::<VecDeque<_>>();
        while let Some(id) = queue.pop_front() {
            for &neighbor in &self.adjacency[id] {
                if profile.error(self.station_center(neighbor)) <= self.options.vertex_tolerance
                    && visited.insert(neighbor)
                {
                    queue.push_back(neighbor);
                }
            }
        }
        visited.into_iter().collect()
    }

    fn source_candidates(
        &self,
        stations: &[usize],
        profile: Profile,
        boundary: &RegionBoundaryIndex<'_>,
    ) -> Vec<StationMeridianCandidate> {
        self.source_regions(stations, profile, 4)
            .into_iter()
            .filter_map(|(core, supports)| {
                self.validate(supports, boundary)
                    .or_else(|| self.validate(core, boundary))
            })
            .collect()
    }

    fn source_regions(
        &self,
        stations: &[usize],
        profile: Profile,
        min_stations: usize,
    ) -> Vec<(Vec<usize>, Vec<usize>)> {
        let source = stations
            .iter()
            .flat_map(|&id| self.supports_by_station[id].iter().copied())
            .collect::<BTreeSet<_>>();
        let mut eligible = BTreeMap::new();
        for id in source {
            if let Some(orientation) = self.support_orientation(id, profile) {
                eligible.insert(id, orientation);
            }
        }
        // First find source-connected cores, not paths joined only in
        // projected space. A core consists of repeated station intervals.
        let mut cores = eligible
            .iter()
            .filter(|&(&id, orientation)| {
                orientation.within_sample_span
                    && self.support_interval(id).is_some_and(|ids| {
                        ids.iter().all(|id| stations.binary_search(id).is_ok())
                            && self.adjacency[ids[0]].contains(&ids[1])
                    })
            })
            .map(|(&id, orientation)| (id, orientation.positive))
            .collect::<BTreeMap<_, _>>();
        let mut candidates = Vec::new();
        let mut completed = BTreeSet::new();
        while let Some((&seed, &sign)) = cores.first_key_value() {
            let core = self.component(seed, sign, &mut cores);
            let repeated = self.local_repeated_station_count(&core);
            if repeated < min_stations || completed.contains(&seed) {
                continue;
            }
            let supports = self.grow_component(seed, sign, profile, &mut eligible);
            completed.extend(supports.iter().copied());
            candidates.push((core, supports));
        }
        candidates
    }

    // Repeated transitions elsewhere on the same placed axis are not
    // independent support for this source-connected region.
    fn local_repeated_station_count(&self, core: &[usize]) -> usize {
        let mut pairs = BTreeMap::<[usize; 2], Vec<usize>>::new();
        for &id in core {
            if let Some(pair) = self.support_interval(id) {
                pairs.entry(pair).or_default().push(id);
            }
        }
        let mut adjacency = BTreeMap::<usize, Vec<usize>>::new();
        let mut independently_sampled = BTreeSet::new();
        for ([a, b], supports) in pairs {
            if !self.adjacency[a].contains(&b) {
                continue;
            }
            adjacency.entry(a).or_default().push(b);
            adjacency.entry(b).or_default().push(a);
            if distinct_normals(
                self.evidence,
                &supports,
                self.options.normal_tolerance_radians,
            ) {
                independently_sampled.extend([a, b]);
            }
        }
        let mut seen = BTreeSet::new();
        let mut largest = 0;
        for &seed in adjacency.keys() {
            if !seen.insert(seed) {
                continue;
            }
            let mut queue = VecDeque::from([seed]);
            let mut count = 0;
            while let Some(id) = queue.pop_front() {
                count += usize::from(independently_sampled.contains(&id));
                for &other in &adjacency[&id] {
                    if seen.insert(other) {
                        queue.push_back(other);
                    }
                }
            }
            largest = largest.max(count);
        }
        largest
    }

    // Check whole supports lazily across the actual source frontier, even
    // if their stations were not repeated in the projected seed graph.
    fn grow_component(
        &self,
        seed: usize,
        sign: bool,
        profile: Profile,
        eligible: &mut BTreeMap<usize, OrientationEvidence>,
    ) -> Vec<usize> {
        let mut visited = BTreeSet::from([seed]);
        let mut queue = VecDeque::from([seed]);
        let mut selected = vec![seed];
        while let Some(id) = queue.pop_front() {
            for &interface in &self.evidence.support_interface_indices[id] {
                let [a, b] = self.evidence.support_interfaces[interface].supports;
                let other = if a == id { b } else { a };
                if !visited.insert(other) {
                    continue;
                }
                let orientation = eligible
                    .get(&other)
                    .copied()
                    .or_else(|| self.support_orientation(other, profile));
                if let Some(orientation) = orientation {
                    eligible.insert(other, orientation);
                    if orientation.positive == sign {
                        selected.push(other);
                        queue.push_back(other);
                    }
                }
            }
        }
        selected.sort_unstable();
        selected
    }

    fn component(
        &self,
        seed: usize,
        sign: bool,
        remaining: &mut BTreeMap<usize, bool>,
    ) -> Vec<usize> {
        remaining.remove(&seed);
        let mut queue = VecDeque::from([seed]);
        let mut selected = vec![seed];
        while let Some(id) = queue.pop_front() {
            for &interface in &self.evidence.support_interface_indices[id] {
                let [a, b] = self.evidence.support_interfaces[interface].supports;
                let neighbor = if a == id { b } else { a };
                if remaining.get(&neighbor) == Some(&sign) {
                    remaining.remove(&neighbor);
                    selected.push(neighbor);
                    queue.push_back(neighbor);
                }
            }
        }
        selected.sort_unstable();
        selected
    }

    // Membership is already indexed per original vertex. A support
    // interval is needed only for a connected core, so derive it from
    // the same exact two-station predicate used at graph construction.
    fn support_interval(&self, id: usize) -> Option<[usize; 2]> {
        two_station_ids(
            self.evidence.planar_supports[id].source_vertices(),
            &self.station_by_vertex,
        )
    }

    fn support_orientation(&self, id: usize, profile: Profile) -> Option<OrientationEvidence> {
        let support = &self.evidence.planar_supports[id];
        let first = self.station_by_vertex[*support.source_vertices().first()?];
        if !support
            .source_vertices()
            .iter()
            .any(|&v| self.station_by_vertex[v] != first)
            || support
                .source_vertices()
                .iter()
                .any(|&id| profile.error(self.samples[id]) > self.options.vertex_tolerance)
        {
            return None;
        }
        let mut orientation: Option<OrientationEvidence> = None;
        for &polygon in &support.source_face_indices {
            let vertices = self.evidence.source_polygon_vertices(polygon)?;
            let measured = polygon_orientation(
                self.evidence,
                vertices,
                support.normal,
                self.origin,
                self.axis,
                profile,
                self.options.normal_tolerance_radians,
            )?;
            if let Some(previous) = &mut orientation {
                if previous.positive != measured.positive {
                    return None;
                }
                previous.within_sample_span &= measured.within_sample_span;
            } else {
                orientation = Some(measured);
            }
        }
        orientation
    }

    fn validate(
        &self,
        supports: Vec<usize>,
        boundary: &RegionBoundaryIndex<'_>,
    ) -> Option<StationMeridianCandidate> {
        let fit = measure_circular_meridian(
            self.evidence,
            &supports,
            self.origin,
            self.axis,
            self.options.station_resolution,
        )?;
        let tolerance = self
            .options
            .vertex_tolerance
            .min(self.options.relative_tolerance * fit.geometric_scale());
        if !fit.resolves_curvature_within(tolerance) {
            return None;
        }
        let profile = Profile::Circular {
            z: (fit.axial_center - self.origin).dot(self.axis),
            r: fit.radial_center,
            radius: fit.profile_radius,
        };
        let repeated_stations = self.repeated_core(&supports, profile)?;
        if repeated_stations < 4 {
            return None;
        }
        let region = boundary.boundary(&supports).ok()?;
        if !region.pinched_vertices.is_empty() || fit.normal_samples != region.source_polygon_count
        {
            return None;
        }
        let chord_tolerance = fit
            .geometric_scale()
            .mul_add(self.options.max_circular_relative_chord_error, tolerance);
        let source_chords = SurfaceCarrier::from_circular_meridian(&fit).measure_source_chords(
            self.evidence,
            &supports,
            chord_tolerance,
        )?;
        Some(StationMeridianCandidate {
            supports,
            source_chords,
            chord_tolerance,
            repeated_stations,
            fit,
            source_polygons: region.source_polygon_count,
            boundary_loops: region.loops.len(),
        })
    }

    fn repeated_core(&self, supports: &[usize], profile: Profile) -> Option<usize> {
        let mut orientation = None;
        let mut cores = BTreeMap::new();
        for &id in supports {
            let measured = self.support_orientation(id, profile)?;
            if orientation.is_some_and(|other| other != measured.positive) {
                return None;
            }
            orientation = Some(measured.positive);
            if measured.within_sample_span
                && self
                    .support_interval(id)
                    .is_some_and(|ids| self.adjacency[ids[0]].contains(&ids[1]))
            {
                cores.insert(id, measured.positive);
            }
        }
        let mut repeated_stations = 0;
        while let Some((&seed, &sign)) = cores.first_key_value() {
            let core = self.component(seed, sign, &mut cores);
            repeated_stations = repeated_stations.max(self.local_repeated_station_count(&core));
        }
        Some(repeated_stations)
    }

    /// Discover affine meridian profiles using the same independent placed
    /// axis, repeated station transitions and original support connectivity.
    /// Two stations interpolate an affine profile; a third independently
    /// tests it. Both remain explicit alternatives for joint selection.
    #[must_use = "linear candidates are competing source region hypotheses"]
    pub fn discover_linear(
        &self,
        boundary: &RegionBoundaryIndex<'_>,
    ) -> Vec<StationLinearCandidate> {
        let mut profiles = BTreeSet::new();
        let mut candidates = BTreeMap::new();
        for transition in self
            .transitions
            .iter()
            .filter(|transition| transition.repeated)
        {
            let [a, b] = transition.stations;
            let (first_z, first_r) = self.station_center(a);
            let (second_z, second_r) = self.station_center(b);
            let span = second_z - first_z;
            if span.abs() <= self.options.station_resolution {
                continue;
            }
            let slope = (second_r - first_r) / span;
            let profile = Profile::Linear {
                radius: slope.mul_add(-first_z, first_r),
                slope,
            };
            let stations = self.connected_profile(&[a, b], profile);
            if !profiles.insert(stations.clone()) {
                continue;
            }
            for (core, supports) in self.source_regions(&stations, profile, 2) {
                if let Some(candidate) = self
                    .validate_linear(supports, profile, boundary)
                    .or_else(|| self.validate_linear(core, profile, boundary))
                {
                    candidates
                        .entry(candidate.supports.clone())
                        .or_insert(candidate);
                }
            }
        }
        candidates.into_values().collect()
    }

    fn validate_linear(
        &self,
        supports: Vec<usize>,
        seed: Profile,
        boundary: &RegionBoundaryIndex<'_>,
    ) -> Option<StationLinearCandidate> {
        // Refit all distinct source meridian observations at the fixed axis,
        // giving each resolved station equal weight.
        let ids = supports
            .iter()
            .flat_map(|&id| {
                self.evidence.planar_supports[id]
                    .source_vertices()
                    .iter()
                    .map(|&vertex| self.station_by_vertex[vertex])
            })
            .collect::<BTreeSet<_>>();
        let centers = ids
            .into_iter()
            .map(|id| self.station_center(id))
            .collect::<Vec<_>>();
        let &(first_z, first_r) = centers.first()?;
        let count = crate::usize_to_f64(centers.len());
        let (sum_z, sum_r) = centers.iter().fold((0.0, 0.0), |(z, r), &(axial, radial)| {
            (z + axial - first_z, r + radial - first_r)
        });
        let mean_z = sum_z / count;
        let mean_r = sum_r / count;
        let (zz, zr) = centers
            .iter()
            .fold((0.0, 0.0), |(zz, zr), &(axial, radial)| {
                let z = axial - first_z - mean_z;
                let r = radial - first_r - mean_r;
                (z.mul_add(z, zz), z.mul_add(r, zr))
            });
        if zz <= self.options.station_resolution.powi(2) {
            return None;
        }
        let slope = zr / zz;
        let radius = slope.mul_add(-(mean_z + first_z), mean_r + first_r);
        let profile = Profile::Linear { radius, slope };
        let mut min_z = f64::INFINITY;
        let mut max_z = f64::NEG_INFINITY;
        let mut min_r = f64::INFINITY;
        let mut max_error = 0.0_f64;
        for &id in &supports {
            for &vertex in self.evidence.planar_supports[id].source_vertices() {
                let (z, r) = self.samples[vertex];
                min_z = min_z.min(z);
                max_z = max_z.max(z);
                min_r = min_r.min(r);
                max_error = max_error.max(profile.error((z, r)));
                if seed.error((z, r)) > self.options.vertex_tolerance {
                    return None;
                }
            }
        }
        let scale = min_r.min(max_z - min_z);
        let tolerance = self
            .options
            .vertex_tolerance
            .min(self.options.relative_tolerance * scale);
        if scale <= 0.0 || max_error > tolerance {
            return None;
        }
        let repeated_stations = self.repeated_core(&supports, profile)?;
        if repeated_stations < 2 {
            return None;
        }
        let carrier = SurfaceCarrier::LinearRevolution {
            origin: self.origin,
            axis: self.axis,
            radius_at_origin: radius,
            slope,
        };
        let region = boundary.boundary(&supports).ok()?;
        if !region.pinched_vertices.is_empty() {
            return None;
        }
        let chord_tolerance =
            min_r.mul_add(self.options.max_linear_relative_chord_error, tolerance);
        let source_chords =
            carrier.measure_source_chords(self.evidence, &supports, chord_tolerance)?;
        Some(StationLinearCandidate {
            supports,
            carrier,
            repeated_stations,
            source_polygons: region.source_polygon_count,
            vertex_tolerance: tolerance,
            max_vertex_residual: max_error,
            chord_tolerance,
            source_chords,
        })
    }
}

#[derive(Clone, Copy)]
enum Profile {
    Circular { z: f64, r: f64, radius: f64 },
    Linear { radius: f64, slope: f64 },
}

impl Profile {
    fn error(self, (z, r): (f64, f64)) -> f64 {
        match self {
            Self::Circular {
                z: center,
                r: radial,
                radius,
            } => ((z - center).hypot(r - radial) - radius).abs(),
            Self::Linear { radius, slope } => (r - slope.mul_add(z, radius)).abs(),
        }
    }

    fn normal(self, delta: Vector3, axis: Vector3) -> Option<Vector3> {
        match self {
            Self::Circular { z, r, .. } => circular_profile_normal(delta - axis * z, axis, r),
            Self::Linear { slope, .. } => {
                let radial = delta - axis * delta.dot(axis);
                (radial.magnitude2() > 0.0).then(|| (radial.normalize() - axis * slope).normalize())
            }
        }
    }
}

// A mixed support polygon must occupy exactly two distinct stations.
// Stop as soon as a third occurs; no per-polygon allocation or sorting.
fn two_station_ids(vertices: &[usize], by_vertex: &[usize]) -> Option<[usize; 2]> {
    let a = by_vertex[*vertices.first()?];
    let mut b = None;
    for &vertex in &vertices[1..] {
        let id = by_vertex[vertex];
        if id == a {
            continue;
        }
        if b.is_some_and(|previous| previous != id) {
            return None;
        }
        b = Some(id);
    }
    let b = b?;
    Some([a.min(b), a.max(b)])
}

fn transverse_span(
    evidence: &MeshEvidence,
    origin: Point3,
    axis: Vector3,
    members: &[usize],
) -> f64 {
    // Singleton clusters have exactly zero observed transverse span.
    if members.len() <= 1 {
        return 0.0;
    }
    let first = evidence.source.positions[members[0]] - origin;
    let transverse = first - axis * first.dot(axis);
    let length = transverse.magnitude();
    if !length.is_finite() || length <= 0.0 {
        return 0.0;
    }
    let direction = transverse / length;
    members.iter().fold(0.0_f64, |span, &vertex| {
        let delta = evidence.source.positions[vertex] - origin;
        span.max(
            (delta - axis * delta.dot(axis))
                .cross(direction)
                .magnitude(),
        )
    })
}

// Every planar support is connected through original source edges. If its
// vertices occupy exactly two distinct stations, at least one member polygon
// must contain both: otherwise all member polygons would be single-station,
// and shared vertices would propagate that same station throughout the support.
// Mixed-support refinement also explicitly requires a two-station polygon.
// Therefore the absence of such a polygon rules out every sampled transition
// and refinement, even after subsequent connected support subdivision.
// This test is source-only and preserves the exact seed-anchored clustering.
fn project_samples(
    evidence: &MeshEvidence,
    origin: Point3,
    axis: Vector3,
) -> Option<Vec<(f64, f64)>> {
    let samples = evidence
        .source
        .positions
        .iter()
        .map(|&point| {
            let delta = point - origin;
            (delta.dot(axis), delta.cross(axis).magnitude())
        })
        .collect::<Vec<_>>();
    samples
        .iter()
        .all(|&(z, r)| z.is_finite() && r.is_finite())
        .then_some(samples)
}

fn sampled_source_supports(
    evidence: &MeshEvidence,
    clusters: &MeridianClusters,
    sampled: &[bool],
    by_vertex: &[usize],
    source_index: &StationSourceIndex,
) -> Option<Vec<usize>> {
    if sampled.iter().filter(|&&value| value).take(2).count() < 2 {
        return None;
    }
    let mut supports = rustc_hash::FxHashSet::default();
    for (id, range) in clusters.ranges().enumerate() {
        if sampled[id] {
            for &vertex in &clusters.order[range] {
                supports.extend(source_index.by_vertex[vertex].iter().copied());
            }
        }
    }
    // A polygon with two sampled stations necessarily belongs to a
    // support touched by sampled vertices. Screen only this indexed set,
    // preserving the exact original polygon/vertex predicate.
    let has_interval = supports.iter().any(|&support| {
        evidence.planar_supports[support]
            .source_face_indices
            .iter()
            .any(|&polygon| {
                let Some(vertices) = evidence.source_polygon_vertices(polygon) else {
                    return false;
                };
                two_station_ids(vertices, by_vertex).is_some_and(|[a, b]| sampled[a] && sampled[b])
            })
    });
    if !has_interval {
        return None;
    }
    let mut supports = supports.into_iter().collect::<Vec<_>>();
    supports.sort_unstable();
    Some(supports)
}

// Retain the exact source-to-station identity for every vertex, but
// measure only the spans that can seed a sampled transition. The
// discovery graph never needs eager records for singleton observations.
fn index_stations(
    evidence: &MeshEvidence,
    origin: Point3,
    axis: Vector3,
    clusters: &MeridianClusters,
    resolution: f64,
) -> (Vec<usize>, Vec<bool>) {
    let mut by_vertex = vec![usize::MAX; evidence.source.positions.len()];
    let sampled = clusters
        .ranges()
        .enumerate()
        .map(|(id, range)| {
            let members = &clusters.order[range];
            for &vertex in members {
                by_vertex[vertex] = id;
            }
            members.len() >= 3 && transverse_span(evidence, origin, axis, members) > resolution
        })
        .collect();
    (by_vertex, sampled)
}

struct SupportIncidence {
    pairs: Vec<([usize; 2], usize)>,
    by_station: PackedRows,
    mixed: Vec<usize>,
}

fn index_supports(
    evidence: &MeshEvidence,
    by_vertex: &[usize],
    sampled: &[bool],
    candidates: Option<&[usize]>,
) -> Option<SupportIncidence> {
    let mut reverse = Vec::new();
    let mut pairs = Vec::new();
    let mut stations = Vec::new();
    let mut mixed = Vec::new();
    let discovery = candidates.is_some();
    // In discovery mode, only supports incident to sampled stations can
    // seed a core or mixed refinement. Unrelated supports remain available
    // to lazy connected growth through the original vertex map.
    let ids = candidates.map_or(
        itertools::Either::Left(0..evidence.planar_supports.len()),
        |ids| itertools::Either::Right(ids.iter().copied()),
    );
    for id in ids {
        let support = &evidence.planar_supports[id];
        let vertices = support.source_vertices();
        stations.clear();
        for &vertex in vertices {
            let station = *by_vertex.get(vertex)?;
            if !discovery || *sampled.get(station)? {
                stations.push(station);
            }
        }
        stations.sort_unstable();
        stations.dedup();
        reverse.extend(stations.iter().map(|&station| (station, id)));
        if stations.len() < 2 {
            continue;
        }
        let pair = two_station_ids(vertices, by_vertex);
        if pair.is_none()
            && support.source_face_indices.len() >= 2
            && stations.iter().filter(|&&id| sampled[id]).take(2).count() == 2
        {
            mixed.push(id);
        }
        if let Some([a, b]) = pair
            && (!discovery || (sampled[a] && sampled[b]))
        {
            pairs.push(([a, b], id));
        }
    }
    let by_station = PackedRows::from_pairs(sampled.len(), reverse.iter().copied())?;
    Some(SupportIncidence {
        pairs,
        by_station,
        mixed,
    })
}

fn build_transitions(
    evidence: &MeshEvidence,
    sampled: &[bool],
    mut pairs: Vec<([usize; 2], usize)>,
    options: MeridianGraphOptions,
) -> (Vec<MeridianTransition>, PackedRows) {
    // The incidence pass emits only actual intervals. Sorting preserves
    // canonical pair/support order without a full-support dense table.
    pairs.sort_unstable();
    let mut transitions = Vec::new();
    let mut membership = PackedRows::with_capacity(pairs.len(), pairs.len());
    for group in pairs.chunk_by(|a, b| a.0 == b.0) {
        let ids = group[0].0;
        let rings = ids.iter().all(|&id| sampled[id]);
        membership.push(group.iter().map(|&(_, id)| id));
        let repeated = rings
            && distinct_normals(
                evidence,
                &membership[transitions.len()],
                options.normal_tolerance_radians,
            );
        transitions.push(MeridianTransition {
            stations: ids,
            sampled: rings,
            repeated,
        });
    }
    (transitions, membership)
}

fn distinct_normals(evidence: &MeshEvidence, supports: &[usize], angle_tolerance: f64) -> bool {
    let Some(&first) = supports.first() else {
        return false;
    };
    let first = evidence.planar_supports[first].normal;
    supports.iter().any(|&id| {
        first.cross(evidence.planar_supports[id].normal).magnitude() > angle_tolerance.sin()
    })
}

#[derive(Clone, Copy)]
struct OrientationEvidence {
    positive: bool,
    within_sample_span: bool,
}

fn polygon_orientation(
    evidence: &MeshEvidence,
    vertices: &[usize],
    normal: Vector3,
    center: Point3,
    axis: Vector3,
    profile: Profile,
    angle_tolerance: f64,
) -> Option<OrientationEvidence> {
    let mut centroid = Vector3::new(0.0, 0.0, 0.0);
    for &id in vertices {
        centroid += evidence.source.positions[id] - center;
    }
    centroid /= crate::usize_to_f64(vertices.len());
    let expected = profile.normal(centroid, axis)?;
    let dot = expected.dot(normal);
    if dot.abs() <= angle_tolerance.sin() {
        return None;
    }
    let deviation = expected.cross(normal).magnitude().atan2(dot.abs());
    let mut span = 0.0_f64;
    for &id in vertices {
        if let Some(vertex_normal) = profile.normal(evidence.source.positions[id] - center, axis) {
            span = span.max(
                expected
                    .cross(vertex_normal)
                    .magnitude()
                    .atan2(expected.dot(vertex_normal)),
            );
        }
    }
    Some(OrientationEvidence {
        positive: dot > 0.0,
        within_sample_span: deviation <= span + angle_tolerance,
    })
}

#[cfg(test)]
mod incidence_tests {
    use super::*;
    use crate::mesh_recovery::{EvidenceOptions, analyze_mesh_evidence};
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    #[test]
    fn sampled_reverse_incidence_and_intervals_equal_dense_membership()
    -> Result<(), Box<dyn std::error::Error>> {
        // The first two triangles form a connected planar support;
        // the others sample disconnected source supports.
        let positions = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(5.0, 1.0, 0.0),
            Point3::new(6.0, 0.0, 0.0),
            Point3::new(7.0, 0.0, 0.0),
            Point3::new(7.0, 1.0, 0.0),
        ];
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter([[0, 1, 2], [0, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]]),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let by_vertex = [0, 1, 2, 2, 0, 0, 1, 2, 2, 3, 3, 3, 3];
        let sampled = [true, true, false, false];
        let mut dense = Vec::new();
        for support in &evidence.planar_supports {
            let ids = support
                .source_vertices()
                .iter()
                .map(|&v| by_vertex[v])
                .collect::<BTreeSet<_>>();
            dense.push(ids);
        }
        for discovery in [false, true] {
            let candidates = dense
                .iter()
                .enumerate()
                .filter_map(|(id, stations)| {
                    stations
                        .iter()
                        .any(|&station| sampled[station])
                        .then_some(id)
                })
                .collect::<Vec<_>>();
            let incidence = index_supports(
                &evidence,
                &by_vertex,
                &sampled,
                discovery.then_some(candidates.as_slice()),
            )
            .ok_or("incidence")?;
            let expected_pairs = dense
                .iter()
                .enumerate()
                .filter_map(|(id, stations)| {
                    let pair: [usize; 2] = stations
                        .iter()
                        .copied()
                        .collect::<Vec<_>>()
                        .try_into()
                        .ok()?;
                    (!discovery || pair.iter().all(|&station| sampled[station]))
                        .then_some((pair, id))
                })
                .collect::<Vec<_>>();
            assert_eq!(incidence.pairs, expected_pairs);
            for (station, &is_sampled) in sampled.iter().enumerate() {
                let expected = dense
                    .iter()
                    .enumerate()
                    .filter_map(|(id, stations)| {
                        ((!discovery || is_sampled) && stations.contains(&station)).then_some(id)
                    })
                    .collect::<Vec<_>>();
                assert_eq!(incidence.by_station[station], expected);
            }
            let mixed = dense
                .iter()
                .enumerate()
                .filter_map(|(id, stations)| {
                    (stations.len() > 2
                        && evidence.planar_supports[id].source_face_indices.len() >= 2
                        && stations.iter().filter(|&&s| sampled[s]).count() >= 2)
                        .then_some(id)
                })
                .collect::<Vec<_>>();
            assert_eq!(incidence.mixed, mixed);
        }
        Ok(())
    }
}
