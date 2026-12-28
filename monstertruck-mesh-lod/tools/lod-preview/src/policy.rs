//! Model-specific bake policies. The reference pipeline is deliberately immutable.
use super::ClusterPolicy;
use anyhow::{Result, ensure};
use monstertruck_mesh_lod::{
    PlanarPrepass,
    backend::{SimplifyOptions, SimplifySettings},
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Requested source-relative fraction or an exact per-definition triangle cap.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "kind", content = "value", rename_all = "snake_case")]
pub enum TargetSize {
    Fraction(f64),
    Triangles(usize),
}

impl TargetSize {
    fn validate(self) -> Result<()> {
        match self {
            Self::Fraction(fraction) => ensure!(
                fraction.is_finite() && fraction > 0.0 && fraction < 1.0,
                "Retained fraction must be strictly between zero and one"
            ),
            Self::Triangles(count) => ensure!(count > 0, "Triangle target must be positive"),
        }
        Ok(())
    }

    #[expect(
        clippy::cast_precision_loss,
        reason = "The triangle count is addressable in memory; f64 precision is sufficient for fractional LOD targets."
    )]
    #[expect(
        clippy::cast_possible_truncation,
        reason = "The validated fractional target is rounded down to a whole triangle."
    )]
    #[expect(
        clippy::cast_sign_loss,
        reason = "A positive validated fraction times a nonnegative triangle count cannot be negative."
    )]
    pub(crate) fn count(self, source: usize) -> usize {
        match self {
            Self::Fraction(fraction) => ((source as f64 * fraction) as usize).max(1),
            Self::Triangles(count) => count.min(source),
        }
    }

    fn precedes(self, next: Self) -> bool {
        match (self, next) {
            (Self::Fraction(previous), Self::Fraction(next)) => previous > next,
            (Self::Triangles(previous), Self::Triangles(next)) => previous > next,
            _ => true,
        }
    }
}

/// Independent topology constraints for a numeric simplification target.
#[derive(Clone, Debug, PartialEq, Eq, Deserialize, Serialize)]
pub struct TopologyOptions {
    /// Preserve geometric boundary vertices.
    pub lock_border: bool,
    /// Permit attribute seam collapse subject to the backend error metric.
    pub permissive: bool,
    /// Permit removing disconnected components.
    pub prune: bool,
}

/// One requested numeric reduction tier. Targets refer to the original mesh.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
pub struct Target {
    pub size: TargetSize,
    pub error: f32,
    pub absolute: bool,
    #[serde(flatten)]
    pub topology: TopologyOptions,
}

/// Generation settings for a mesh definition, shared by every occurrence.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
pub struct Policy {
    pub planar: bool,
    pub preserve_alpha_tested: bool,
    pub minimum_triangles: usize,
    pub targets: Vec<Target>,
}

/// A global policy and explicit overrides for individual source mesh IDs.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
pub struct BakeConfig {
    /// Select clustered generation instead of whole-mesh numeric tiers.
    #[serde(default)]
    pub cluster: Option<ClusterPolicy>,
    pub default: Policy,
    pub overrides: BTreeMap<usize, Policy>,
}

impl Policy {
    pub(super) fn preset(vessel: bool, max_triangles: usize) -> Self {
        let mut targets = vec![
            (0.5, 0.0025, false),
            (0.25, 0.0125, false),
            (0.125, 0.045, false),
        ];
        if vessel {
            let mut fraction = 0.0625;
            let mut remaining = max_triangles / 16;
            let mut error = 0.09_f32;
            loop {
                targets.push((fraction, error, true));
                if remaining <= 1 {
                    break;
                }
                remaining /= 2;
                fraction *= 0.5;
                error = (error * 2.0).min(2.0);
            }
        }
        let targets = targets
            .into_iter()
            .map(|(fraction, error, relaxed)| Target {
                size: TargetSize::Fraction(fraction),
                error,
                absolute: false,
                topology: TopologyOptions {
                    lock_border: false,
                    permissive: relaxed,
                    prune: relaxed,
                },
            })
            .collect();
        Self {
            planar: !vessel,
            preserve_alpha_tested: true,
            minimum_triangles: if vessel { 2 } else { 32 },
            targets,
        }
    }

    pub(super) fn validate(&self) -> Result<()> {
        ensure!(
            self.targets.len() <= 64,
            "A policy may contain at most 64 numeric tiers"
        );
        let mut previous = None;
        for target in &self.targets {
            target.size.validate()?;
            ensure!(
                previous.is_none_or(|size: TargetSize| size.precedes(target.size)),
                "Tier targets must strictly decrease"
            );
            ensure!(
                target.error.is_finite() && target.error >= 0.0,
                "Tier errors must be finite and nonnegative"
            );
            previous = Some(target.size);
        }
        Ok(())
    }

    pub(super) const fn prepass(&self) -> PlanarPrepass {
        if self.planar {
            PlanarPrepass::Exact
        } else {
            PlanarPrepass::Skip
        }
    }

    pub(super) fn validate_for_mesh(&self, source: usize) -> Result<()> {
        let mut previous = source;
        for target in &self.targets {
            let count = target.size.count(source);
            ensure!(
                count <= previous,
                "Mixed percentage and triangle targets must be nonincreasing for every affected mesh"
            );
            previous = count;
        }
        Ok(())
    }

    pub(super) fn settings(
        &self,
        index_count: usize,
    ) -> impl Iterator<Item = SimplifySettings> + '_ {
        self.targets.iter().map(move |target| {
            let mut options = SimplifyOptions::EMPTY;
            for (enabled, flag) in [
                (target.absolute, SimplifyOptions::ERROR_ABSOLUTE),
                (target.topology.lock_border, SimplifyOptions::LOCK_BORDER),
                (target.topology.permissive, SimplifyOptions::PERMISSIVE),
                (target.topology.prune, SimplifyOptions::PRUNE),
            ] {
                if enabled {
                    options |= flag;
                }
            }
            SimplifySettings {
                target_index_count: target.size.count(index_count / 3) * 3,
                target_error: target.error,
                options,
            }
        })
    }
}

impl BakeConfig {
    pub(super) fn validate(&self, mesh_count: usize) -> Result<()> {
        if let Some(cluster) = &self.cluster {
            cluster.validate()?;
        }
        self.default.validate()?;
        for (&mesh, policy) in &self.overrides {
            ensure!(mesh < mesh_count, "Unknown mesh definition {mesh}");
            policy.validate()?;
        }
        Ok(())
    }
    pub(super) fn policy(&self, mesh: usize) -> &Policy {
        self.overrides.get(&mesh).unwrap_or(&self.default)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_triangle_caps_and_mixed_units() -> Result<()> {
        let mut policy = Policy::preset(false, 128);
        policy.targets[0].size = TargetSize::Triangles(60);
        policy.targets[1].size = TargetSize::Fraction(0.25);
        policy.validate()?;
        policy.validate_for_mesh(128)?;
        let targets = policy
            .settings(128 * 3)
            .map(|s| s.target_index_count / 3)
            .collect::<Vec<_>>();
        assert_eq!(targets, [60, 32, 16]);
        assert!(policy.validate_for_mesh(1024).is_err());
        policy.targets[0].size = TargetSize::Triangles(0);
        assert!(policy.validate().is_err());
        Ok(())
    }
}
