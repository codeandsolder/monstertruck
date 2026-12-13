//! Exact projected-error sweep of the normalized, baked tier catalogue.

use super::{SelectedTier, Summary, Tier};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeSet, num::NonZeroU32};

/// Tier family represented by one comparison panel.
#[derive(Clone, Copy, Debug)]
pub enum CataloguePanel {
    /// Current Monstertruck tiers.
    Current,
    /// Immutable historical reference.
    External,
}

#[derive(Deserialize)]
struct Definition {
    id: usize,
    triangles: usize,
    current: Vec<Tier>,
    external: Vec<Tier>,
}

#[derive(Deserialize)]
struct Instance {
    id: u32,
    mesh: usize,
    scale: f64,
}

#[derive(Deserialize)]
struct WireCatalogue {
    mesh_catalogue: Vec<Definition>,
    instances: Vec<Instance>,
}

/// Read-only normalized catalogue shared by the native and browser viewers.
/// Instances reference definitions rather than duplicating their tier arrays.
pub struct BudgetCatalogue {
    mesh_catalogue: Vec<Definition>,
    instances: Vec<Instance>,
}

/// New projected errors for an unchanged retained geometry cut.
/// The caller keeps all geometry, identity and measurement ownership.
#[derive(Clone, Debug, Serialize)]
pub struct ReprojectedCut {
    pub errors: Vec<f64>,
    pub max_error_px: f64,
}

impl Definition {
    fn levels(&self, panel: CataloguePanel) -> &[Tier] {
        match panel {
            CataloguePanel::Current => &self.current,
            CataloguePanel::External => &self.external,
        }
    }

    fn validate(&self) -> Result<()> {
        for levels in [&self.current, &self.external] {
            let mut previous = self.triangles;
            let mut previous_error = 0.0;
            for level in levels {
                ensure!(
                    level.error_m.is_finite()
                        && level.error_m >= previous_error
                        && level.triangles <= previous,
                    "nonmonotone baked LOD tiers"
                );
                previous = level.triangles;
                previous_error = level.error_m;
            }
        }
        Ok(())
    }
}

pub fn projected_error(error: f32, scale: f64) -> f64 { f64::from(error) * scale }

pub fn tier_for<T>(levels: &[T], scale: f64, budget: f64, error: impl Fn(&T) -> f32) -> usize {
    levels.partition_point(|level| projected_error(error(level), scale) <= budget)
}

/// A transition in the exact projected-error cut.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct BudgetPoint {
    pub error: f64,
    pub current: usize,
    pub external: usize,
}

impl BudgetPoint {
    const fn count(self, panel: CataloguePanel) -> usize {
        match panel {
            CataloguePanel::Current => self.current,
            CataloguePanel::External => self.external,
        }
    }
}

/// Monotone step function over all reachable finite error thresholds.
#[derive(Clone, Debug, Serialize)]
pub struct BudgetCurve {
    source: usize,
    points: Vec<BudgetPoint>,
}

struct Event {
    error: f64,
    removed: usize,
    panel: CataloguePanel,
}

fn transitions(
    events: &mut Vec<Event>,
    levels: &[Tier],
    source: usize,
    scale: f64,
    panel: CataloguePanel,
) {
    let mut previous = source;
    for level in levels {
        let error = projected_error(level.error_m, scale);
        if !error.is_finite() {
            break;
        }
        events.push(Event {
            error: error.max(0.0),
            removed: previous - level.triangles,
            panel,
        });
        previous = level.triangles;
    }
}

impl BudgetCatalogue {
    /// Decode the same normalized catalogue emitted by the bake worker.
    /// # Errors
    /// Malformed JSON or invalid definition reference.
    pub fn from_summary(summary: &str) -> Result<Self> {
        Self::validate(serde_json::from_str(summary)?)
    }

    /// Construct directly from the baked typed catalogue, without a JSON roundtrip.
    pub(super) fn from_baked(summary: Summary<'_>) -> Result<Self> {
        Self::validate(WireCatalogue {
            mesh_catalogue: summary
                .mesh_catalogue
                .into_iter()
                .map(|mesh| Definition {
                    id: mesh.id,
                    triangles: mesh.triangles,
                    current: mesh.current,
                    external: mesh.external,
                })
                .collect(),
            instances: summary
                .instances
                .into_iter()
                .map(|instance| Instance {
                    id: instance.id,
                    mesh: instance.mesh,
                    scale: instance.scale,
                })
                .collect(),
        })
    }

    fn validate(
        WireCatalogue {
            mesh_catalogue,
            instances,
        }: WireCatalogue,
    ) -> Result<Self> {
        for (index, mesh) in mesh_catalogue.iter().enumerate() {
            ensure!(mesh.id == index, "invalid mesh definition identity");
            mesh.validate()?;
        }
        let mut ids = BTreeSet::new();
        for instance in &instances {
            ensure!(
                instance.mesh < mesh_catalogue.len(),
                "invalid mesh catalogue reference"
            );
            ensure!(
                instance.id != 0 && ids.insert(instance.id),
                "invalid or duplicate instance identity"
            );
            ensure!(
                instance.scale.is_finite() && instance.scale > 0.0,
                "invalid instance scale"
            );
        }
        Ok(Self {
            mesh_catalogue,
            instances,
        })
    }

    /// Reproject a retained geometry cut without changing its tier identities.
    /// Returns None whenever any instance or tier changes, even when aggregate
    /// triangle counts happen to match. No caller-owned state is mutated.
    /// # Errors
    /// Invalid projected scale or budget.
    pub fn reproject(
        &self,
        panel: CataloguePanel,
        scale: f64,
        budget: f64,
        selected: &[SelectedTier],
    ) -> Result<Option<ReprojectedCut>> {
        ensure!(
            scale.is_finite() && scale > 0.0 && budget.is_finite() && budget >= 0.0,
            "invalid projected cut"
        );
        if selected.len() != self.instances.len() {
            return Ok(None);
        }
        let mut errors = Vec::with_capacity(selected.len());
        let mut max_error_px = 0.0_f64;
        for (instance, previous) in self.instances.iter().zip(selected) {
            let levels = self.mesh_catalogue[instance.mesh].levels(panel);
            let projected_scale = instance.scale * scale;
            ensure!(
                projected_scale.is_finite(),
                "projected instance scale overflow"
            );
            let tier = tier_for(levels, projected_scale, budget, |level| level.error_m);
            if previous.id != instance.id || previous.tier != tier {
                return Ok(None);
            }
            let error = tier.checked_sub(1).map_or(0.0, |index| {
                projected_error(levels[index].error_m, projected_scale)
            });
            max_error_px = max_error_px.max(error);
            errors.push(error);
        }
        Ok(Some(ReprojectedCut {
            errors,
            max_error_px,
        }))
    }

    /// Sweep either all instances or one selected instance at pixels/metre.
    /// # Errors
    /// Invalid scale, missing instance, malformed tiers, or count overflow.
    pub fn curve(&self, scale: f64, selected: Option<NonZeroU32>) -> Result<BudgetCurve> {
        ensure!(scale.is_finite() && scale > 0.0, "invalid projected scale");
        let mut events = Vec::new();
        let mut source = 0_usize;
        let mut matched = false;
        for instance in &self.instances {
            if selected.is_some_and(|id| id.get() != instance.id) {
                continue;
            }
            matched = true;
            let mesh = &self.mesh_catalogue[instance.mesh];
            source = source
                .checked_add(mesh.triangles)
                .context("source triangle count overflow")?;
            let projected_scale = instance.scale * scale;
            ensure!(
                projected_scale.is_finite(),
                "projected instance scale overflow"
            );
            transitions(
                &mut events,
                &mesh.current,
                mesh.triangles,
                projected_scale,
                CataloguePanel::Current,
            );
            transitions(
                &mut events,
                &mesh.external,
                mesh.triangles,
                projected_scale,
                CataloguePanel::External,
            );
        }
        ensure!(selected.is_none() || matched, "unknown selected instance");
        events.sort_unstable_by(|a, b| a.error.total_cmp(&b.error));
        let mut point = BudgetPoint {
            error: 0.0,
            current: source,
            external: source,
        };
        let mut points = vec![point];
        for event in events {
            point.error = event.error;
            match event.panel {
                CataloguePanel::Current => point.current -= event.removed,
                CataloguePanel::External => point.external -= event.removed,
            }
            if let Some(last) = points
                .last_mut()
                .filter(|last| last.error.total_cmp(&point.error).is_eq())
            {
                *last = point;
            } else {
                points.push(point);
            }
        }
        Ok(BudgetCurve { source, points })
    }
}

impl BudgetCurve {
    /// Source triangle count including repeated instances.
    #[must_use = "Use the source count to normalize the plot"]
    pub const fn source(&self) -> usize { self.source }

    /// All unique reachable transitions, ordered by projected error.
    #[must_use = "Use the transitions for plotting and exact threshold selection"]
    pub fn points(&self) -> &[BudgetPoint] { &self.points }

    /// The selected tier counts at an arbitrary nonnegative projected error.
    #[must_use = "Use the selected cut counts"]
    pub fn cut_at(&self, error: f64) -> BudgetPoint {
        self.points[self
            .points
            .partition_point(|p| p.error <= error)
            .saturating_sub(1)]
    }

    /// Least projected error meeting the requested triangle count.
    #[must_use = "Use the minimum feasible projected error"]
    pub fn budget_for(&self, panel: CataloguePanel, count: usize) -> Option<BudgetPoint> {
        self.points
            .get(self.points.partition_point(|p| p.count(panel) > count))
            .copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cut, LodSession, demo_asset};

    #[test]
    fn exact_sweep_matches_actual_geometry_and_inverse() -> Result<()> {
        let mut session = LodSession::open(demo_asset()?.as_bytes())?;
        let config = session.default_config();
        session.bake(config.clone())?;
        for cluster in [
            None,
            Some(crate::ClusterPolicy {
                minimum_triangles: 0,
                ..Default::default()
            }),
        ] {
            let mut config = config.clone();
            config.cluster = cluster;
            session.bake(config)?;
            let catalogue = BudgetCatalogue::from_summary(&session.summary()?)?;
            let extent_px = 512.0;
            let scale = extent_px / session.frame.span_m;
            let curve = catalogue.curve(scale, None)?;
            let selected = catalogue.curve(scale, NonZeroU32::new(1))?;
            for point in &curve.points {
                let cut = Cut {
                    extent_px,
                    budget_px: point.error,
                    ordinal: None,
                };
                let current = session.stage(1, cut, None)?;
                let external = session.stage(2, cut, None)?;
                assert_eq!(
                    current
                        .info
                        .selected
                        .iter()
                        .map(|tier| tier.triangles)
                        .sum::<usize>(),
                    point.current
                );
                assert_eq!(
                    external
                        .info
                        .selected
                        .iter()
                        .map(|tier| tier.triangles)
                        .sum::<usize>(),
                    point.external
                );
                assert_eq!(curve.cut_at(point.error), *point);
                let instance = selected.cut_at(point.error);
                assert_eq!(instance.current, current.info.selected[0].triangles);
                assert_eq!(instance.external, external.info.selected[0].triangles);
            }
            for panel in [CataloguePanel::Current, CataloguePanel::External] {
                for count in 0..=curve.source {
                    assert_eq!(
                        curve.budget_for(panel, count),
                        curve
                            .points
                            .iter()
                            .copied()
                            .find(|p| p.count(panel) <= count)
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reprojected_errors_match_actual_cuts_without_rebuilding_unchanged_geometry() -> Result<()> {
        let mut session = LodSession::open(demo_asset()?.as_bytes())?;
        let config = session.default_config();
        session.bake(config)?;
        let catalogue = BudgetCatalogue::from_summary(&session.summary()?)?;
        let extent_px = 512.0;
        let base_scale = extent_px / session.frame.span_m;
        let curve = catalogue.curve(base_scale, None)?;
        for (panel, family) in [(1, CataloguePanel::Current), (2, CataloguePanel::External)] {
            for point in &curve.points {
                let initial = session.stage(
                    panel,
                    Cut {
                        extent_px,
                        budget_px: point.error,
                        ordinal: None,
                    },
                    None,
                )?;
                for ratio in [0.5, 1.0, 2.0] {
                    let extent_px = extent_px * ratio;
                    let actual = session.stage(
                        panel,
                        Cut {
                            extent_px,
                            budget_px: point.error,
                            ordinal: None,
                        },
                        None,
                    )?;
                    let retained = catalogue.reproject(
                        family,
                        extent_px / session.frame.span_m,
                        point.error,
                        &initial.info.selected,
                    )?;
                    let same = initial
                        .info
                        .selected
                        .iter()
                        .zip(&actual.info.selected)
                        .all(|(a, b)| a.id == b.id && a.tier == b.tier);
                    assert_eq!(retained.is_some(), same);
                    if let Some(retained) = retained {
                        assert_eq!(
                            retained
                                .errors
                                .iter()
                                .map(|error| error.to_bits())
                                .collect::<Vec<_>>(),
                            actual
                                .info
                                .selected
                                .iter()
                                .map(|tier| tier.error_px.to_bits())
                                .collect::<Vec<_>>()
                        );
                        assert_eq!(
                            retained.max_error_px.to_bits(),
                            actual.info.max_error_px.to_bits()
                        );
                        assert_eq!(initial.groups, actual.groups);
                    }
                }
                let mut reordered = initial.info.selected;
                reordered.swap(0, 1);
                assert!(
                    catalogue
                        .reproject(family, base_scale, point.error, &reordered)?
                        .is_none()
                );
            }
        }
        Ok(())
    }

    #[test]
    fn empty_catalogue_and_invalid_references() -> Result<()> {
        let catalogue = BudgetCatalogue::from_summary(r#"{"mesh_catalogue":[],"instances":[]}"#)?;
        let curve = catalogue.curve(1.0, None)?;
        assert_eq!(curve.source, 0);
        assert_eq!(
            curve.points,
            [BudgetPoint {
                error: 0.0,
                current: 0,
                external: 0
            }]
        );
        assert!(catalogue.curve(1.0, NonZeroU32::new(1)).is_err());
        assert!(
            BudgetCatalogue::from_summary(
                r#"{"mesh_catalogue":[],"instances":[{"id":1,"mesh":0,"scale":1.0}]}"#
            )
            .is_err()
        );
        Ok(())
    }
}
