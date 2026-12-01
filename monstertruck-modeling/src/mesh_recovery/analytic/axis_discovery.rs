//! Direction-local axial sorting reuse. Axis placement and source
//! projection remain independent; only verified cluster membership is reused.

use super::{AnalyticRecoveryOptions, AxisDiscoverySummary, PlacedAxis, graph_options};
use crate::mesh_recovery::{
    MeridianStationGraph, MeshEvidence, RegionBoundaryIndex, StationLinearCandidate,
    StationMeridianCandidate, evidence::StationSourceIndex,
};
#[cfg(not(target_arch = "wasm32"))]
use rayon::prelude::*;
use std::{
    collections::BTreeMap,
    sync::atomic::{AtomicBool, Ordering},
};

pub(super) fn axis_groups(axes: &[PlacedAxis], resolution: f64) -> Vec<Vec<usize>> {
    let mut groups = BTreeMap::<[u64; 3], Vec<usize>>::new();
    for (id, placed) in axes.iter().enumerate() {
        let key = [placed.axis.x, placed.axis.y, placed.axis.z]
            .map(|x| ((x / resolution).round() + 0.0).to_bits());
        groups.entry(key).or_default().push(id);
    }
    groups.into_values().collect()
}

pub(super) struct AxisProposals {
    pub summary: Option<AxisDiscoverySummary>,
    pub linear: Vec<StationLinearCandidate>,
    pub circular: Vec<StationMeridianCandidate>,
}

impl AxisProposals {
    fn discover(
        placed: &PlacedAxis,
        graph: &MeridianStationGraph<'_>,
        boundary: &RegionBoundaryIndex<'_>,
    ) -> Self {
        let linear = graph.discover_linear(boundary);
        let mut summary = AxisDiscoverySummary {
            source_track: placed.source_track,
            source_circle_group: placed.source_circle_group,
            axis: placed.axis,
            origin: placed.origin,
            stations: graph.stations().len(),
            linear_candidates: linear.len(),
            circular_candidates: 0,
            repeated_transitions: 0,
            seed_count: 0,
            profile_count: 0,
        };
        let circular = if placed.circular_seed {
            let found = graph.discover_circular(boundary);
            summary.repeated_transitions =
                graph.transitions().iter().filter(|t| t.repeated).count();
            summary.seed_count = found.seed_count;
            summary.profile_count = found.profile_count;
            summary.circular_candidates = found.candidates.len();
            found.candidates
        } else {
            Vec::new()
        };
        Self {
            summary: (placed.circular_seed || !linear.is_empty()).then_some(summary),
            linear,
            circular,
        }
    }
}

pub(super) enum AxisObservation {
    Unavailable,
    Unsampled(usize),
    Sampled {
        facets: Vec<usize>,
        proposals: Option<Box<AxisProposals>>,
    },
}

struct AxisPass<'a> {
    evidence: &'a MeshEvidence,
    boundary: &'a RegionBoundaryIndex<'a>,
    axes: &'a [PlacedAxis],
    cached: &'a [Option<usize>],
    options: &'a AnalyticRecoveryOptions,
    index: &'a StationSourceIndex,
    split: AtomicBool,
}

impl AxisPass<'_> {
    fn observe_group(&self, group: &[usize]) -> Vec<(usize, AxisObservation)> {
        let mut hint = None;
        group
            .iter()
            .map(|&id| {
                let placed = &self.axes[id];
                if let Some(count) = self.cached[id] {
                    return (id, AxisObservation::Unsampled(count));
                }
                let observation = MeridianStationGraph::for_discovery(
                    self.evidence,
                    placed.origin,
                    placed.axis,
                    graph_options(self.evidence, placed, self.options),
                    self.index,
                    (group.len() > 1).then_some(&mut hint),
                )
                .map_or(AxisObservation::Unavailable, |(count, graph)| {
                    let Some(graph) = graph else {
                        return AxisObservation::Unsampled(count);
                    };
                    let facets = graph.mixed_support_refinement_facets();
                    if !facets.is_empty() {
                        self.split.store(true, Ordering::Relaxed);
                    }
                    // If any axis requests refinement, every proposal in this
                    // pass refers to obsolete support IDs and is discarded.
                    // Scheduling may change how much speculative work occurs,
                    // never the observations retained by a stable pass.
                    let proposals = (!self.split.load(Ordering::Relaxed))
                        .then(|| Box::new(AxisProposals::discover(placed, &graph, self.boundary)));
                    AxisObservation::Sampled { facets, proposals }
                });
                (id, observation)
            })
            .collect()
    }
}

pub(super) fn observe_axes(
    evidence: &MeshEvidence,
    boundary: &RegionBoundaryIndex<'_>,
    axes: &[PlacedAxis],
    groups: &[Vec<usize>],
    cached: &[Option<usize>],
    options: &AnalyticRecoveryOptions,
    index: &StationSourceIndex,
) -> Vec<(usize, AxisObservation)> {
    let pass = AxisPass {
        evidence,
        boundary,
        axes,
        cached,
        options,
        index,
        split: AtomicBool::new(false),
    };
    // Only one graph and one axial hint are retained per active group.
    // Reordering graph construction must not affect carrier ownership
    // ranking: return compact observations in the original axis order.
    #[cfg(not(target_arch = "wasm32"))]
    let mut observations = groups
        .par_iter()
        .flat_map_iter(|group| pass.observe_group(group))
        .collect::<Vec<_>>();
    #[cfg(target_arch = "wasm32")]
    let mut observations = groups
        .iter()
        .flat_map(|group| pass.observe_group(group))
        .collect::<Vec<_>>();
    observations.sort_unstable_by_key(|(id, _)| *id);
    observations
}
