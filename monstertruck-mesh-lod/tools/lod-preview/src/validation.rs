//! Native qualification of real local LOD assets.
use super::{BudgetCatalogue, BudgetCurve, Cut, LodSession, LodStageInfo};
use anyhow::{Context, Result, ensure};
use serde::Serialize;
use std::num::NonZeroU32;

const EXTENT_PX: f64 = 512.0;

/// Measured cut and storage counts for a numeric/cluster comparison.
#[derive(Debug, Serialize)]
pub struct AssetValidation {
    pub source_triangles: usize,
    pub numeric_triangles: usize,
    pub historical_triangles: usize,
    pub cluster_triangles: usize,
    pub drawn_clusters: usize,
    pub coarsest_triangles: usize,
    pub clustered_definitions: usize,
    pub stored_clusters: usize,
    pub stored_triangles: usize,
    pub transitions: usize,
    pub cluster_bake_ms: f64,
    pub sampled_rms_m: Option<f64>,
    pub sampled_max_m: Option<f64>,
}

fn stage(
    session: &LodSession,
    panel: u32,
    budget_px: f64,
    ordinal: Option<usize>,
    samples: Option<NonZeroU32>,
) -> Result<LodStageInfo> {
    Ok(session
        .stage(
            panel,
            Cut {
                extent_px: EXTENT_PX,
                budget_px,
                ordinal,
            },
            samples,
        )?
        .info)
}

fn validate_curve(session: &LodSession, curve: &BudgetCurve) -> Result<f64> {
    let points = curve.points();
    let last = points.last().context("missing budget transitions")?.error;
    // Keep asset qualification bounded even for very large catalogues. Include
    // both exact endpoints and representative transitions plus the 1 px cut.
    let mut budgets = vec![0.0, 1.0, last];
    let last_index = points.len() - 1;
    budgets.extend((0..16).map(|i| points[last_index / 15 * i + (last_index % 15) * i / 15].error));
    budgets.sort_unstable_by(f64::total_cmp);
    budgets.dedup_by(|a, b| a.total_cmp(b).is_eq());
    for budget in budgets {
        let point = curve.cut_at(budget);
        for (panel, count) in [(1, point.current), (2, point.external)] {
            let info = stage(session, panel, budget, None, None)?;
            ensure!(
                info.selected
                    .iter()
                    .map(|tier| tier.triangles)
                    .sum::<usize>()
                    == count,
                "tier triangle count differs from catalogue at {budget} px, panel {panel}"
            );
            ensure!(
                info.selected
                    .iter()
                    .filter_map(|tier| tier.clusters)
                    .sum::<usize>()
                    == info.selected_clusters,
                "selected cluster count differs from geometry at {budget} px, panel {panel}"
            );
        }
    }
    Ok(last)
}

/// Compare numeric, clustered and immutable reference cuts on a local asset.
/// # Errors
/// Invalid input, a failed bake/cut, or disagreement between predicted and
/// realized geometry. The original source and numeric policy must be recoverable.
pub fn validate_asset(bytes: &[u8]) -> Result<AssetValidation> {
    let mut session = LodSession::open(bytes)?;
    let config = session.default_config();
    session.bake(config.clone())?;
    let numeric = session.mesh_catalogue();
    let source = stage(&session, 0, 0.0, Some(0), None)?;
    let original = stage(&session, 1, 1.0, None, None)?;
    let reference = stage(&session, 2, 1.0, None, None)?;

    let mut cluster_config = config.clone();
    cluster_config.cluster = Some(super::ClusterPolicy::default());
    session.bake(cluster_config)?;
    let summary = session.summary_data()?;
    ensure!(
        summary
            .mesh_catalogue
            .iter()
            .zip(numeric)
            .all(|(clustered, numeric)| clustered.external == numeric.external),
        "cluster bake changed immutable reference tiers"
    );
    let clusters: Vec<_> = summary
        .mesh_catalogue
        .iter()
        .filter(|mesh| mesh.instances > 0)
        .filter_map(|mesh| mesh.cluster)
        .collect();
    let cluster_bake_ms = summary.bake_ms;
    let catalogue = BudgetCatalogue::from_baked(summary)?;
    let curve = catalogue.curve(EXTENT_PX / session.frame.span_m, None)?;
    ensure!(
        stage(&session, 1, 0.0, Some(0), None)?.triangles == source.triangles,
        "ordinal zero must recover the source geometry"
    );
    let last = validate_curve(&session, &curve)?;
    let cut = stage(&session, 1, 1.0, None, NonZeroU32::new(2048))?;
    let coarsest = stage(&session, 1, last, None, None)?;
    ensure!(
        stage(&session, 2, 1.0, None, None)?.triangles == reference.triangles,
        "cluster bake changed historical cut"
    );
    session.bake(config)?;
    ensure!(
        stage(&session, 1, 1.0, None, None)?.triangles == original.triangles,
        "restored numeric bake changed original cut"
    );

    Ok(AssetValidation {
        source_triangles: source.triangles,
        numeric_triangles: original.triangles,
        historical_triangles: reference.triangles,
        cluster_triangles: cut.triangles,
        drawn_clusters: cut.selected_clusters,
        coarsest_triangles: coarsest.triangles,
        clustered_definitions: clusters.len(),
        stored_clusters: clusters.iter().map(|cluster| cluster.clusters).sum(),
        stored_triangles: clusters
            .iter()
            .map(|cluster| cluster.stored_triangles)
            .sum(),
        transitions: curve.points().len(),
        cluster_bake_ms,
        sampled_rms_m: cut.sampled_rms_m,
        sampled_max_m: cut.sampled_max_m,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::demo_asset;

    #[test]
    fn procedural_asset_qualifies_numeric_cluster_and_reference_cuts() -> Result<()> {
        let asset = demo_asset()?;
        let report = validate_asset(asset.as_bytes())?;
        assert_eq!(report.source_triangles, 2048);
        assert!(report.clustered_definitions > 0);
        assert!(report.drawn_clusters > 0);
        assert!(report.coarsest_triangles <= report.cluster_triangles);
        assert!(report.transitions > 0);
        assert!(report.sampled_rms_m.is_some_and(f64::is_finite));
        assert!(report.sampled_max_m.is_some_and(f64::is_finite));
        assert!(validate_asset(b"invalid").is_err());
        Ok(())
    }
}
