//! Exact projected-error sweep of the normalized, baked tier catalogue.

use super::Tier;
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::num::NonZeroU32;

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

/// Read-only normalized catalogue shared by the native and browser viewers.
/// Instances reference definitions rather than duplicating their tier arrays.
#[derive(Deserialize)]
pub struct BudgetCatalogue {
    mesh_catalogue: Vec<Definition>,
    instances: Vec<Instance>,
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
#[derive(Debug, Serialize)]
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
) -> Result<()> {
    let mut previous = source;
    let mut previous_error = 0.0;
    for level in levels {
        ensure!(
            level.error_m.is_finite()
                && level.error_m >= previous_error
                && level.triangles <= previous,
            "nonmonotone baked LOD tiers"
        );
        let error = f64::from(level.error_m) * scale;
        if !error.is_finite() {
            break;
        }
        events.push(Event {
            error: error.max(0.0),
            removed: previous - level.triangles,
            panel,
        });
        previous = level.triangles;
        previous_error = level.error_m;
    }
    Ok(())
}

impl BudgetCatalogue {
    /// Decode the same normalized catalogue emitted by the bake worker.
    /// # Errors
    /// Malformed JSON or invalid definition reference.
    pub fn from_summary(summary: &str) -> Result<Self> {
        let catalogue: Self = serde_json::from_str(summary)?;
        for instance in &catalogue.instances {
            ensure!(
                catalogue
                    .mesh_catalogue
                    .get(instance.mesh)
                    .is_some_and(|mesh| mesh.id == instance.mesh),
                "invalid mesh catalogue reference"
            );
            ensure!(
                instance.scale.is_finite() && instance.scale > 0.0,
                "invalid instance scale"
            );
        }
        Ok(catalogue)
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
            )?;
            transitions(
                &mut events,
                &mesh.external,
                mesh.triangles,
                projected_scale,
                CataloguePanel::External,
            )?;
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
