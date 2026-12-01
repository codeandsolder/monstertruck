//! Compact view-independent transition catalogue for a monotone cluster DAG.
use crate::backend::clusterlod::{FlatDagCluster, FlatDagGroup, cut};
use std::collections::BTreeMap;

/// Cost of a complete cluster cut before degenerate-triangle filtering.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CutCost {
    /// Indexed triangles.
    pub triangles: usize,
    /// Drawn clusters.
    pub clusters: usize,
}
impl CutCost {
    fn add(self, other: Self) -> Result<Self, cut::CutError> {
        Ok(Self {
            triangles: self
                .triangles
                .checked_add(other.triangles)
                .ok_or(cut::CutError::InvalidTable)?,
            clusters: self
                .clusters
                .checked_add(other.clusters)
                .ok_or(cut::CutError::InvalidTable)?,
        })
    }
    fn subtract(self, removed: Self) -> Result<Self, cut::CutError> {
        Ok(Self {
            triangles: self
                .triangles
                .checked_sub(removed.triangles)
                .ok_or(cut::CutError::InvalidTable)?,
            clusters: self
                .clusters
                .checked_sub(removed.clusters)
                .ok_or(cut::CutError::InvalidTable)?,
        })
    }
}

/// A complete orthographic cut transition at a raw group error.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CutStep {
    /// Backend group error in mesh units.
    pub error: f32,
    /// Cost of the complete cut at this error.
    pub cost: CutCost,
}

/// Exact cost catalogue of a monotone cluster hierarchy. The geometry is
/// retained in the original DAG; this contains no duplicate index streams.
#[derive(Debug)]
pub struct CutCatalogue {
    /// Source clusters (the explicit finest cut).
    pub finest: CutCost,
    /// All finite coarsening transitions, including ties merged atomically.
    pub steps: Vec<CutStep>,
}

impl CutCatalogue {
    /// Sweep replacements in increasing error order. Monotonicity means
    /// every producer becomes eligible at its own threshold; equal-error
    /// ancestors and descendants must be applied as one transition.
    /// Terminal sentinel groups are never replaced at a finite physical budget.
    ///
    /// # Errors
    /// Invalid DAG tables, decreasing group errors, inconsistent costs or nontriangle streams. Spatial sphere containment is deliberately not required.
    pub fn from_dag(
        groups: &[FlatDagGroup],
        clusters: &[FlatDagCluster],
    ) -> Result<Self, cut::CutError> {
        // Spatial sphere containment is not needed for a fixed raw-error
        // cut. Validate the same flat table as the actual selector, then
        // require monotone errors on every producer edge.
        let mut scratch = vec![0; clusters.len()];
        cut::select_error_cut(groups, clusters, 0.0, &mut scratch)?;
        if groups.iter().any(|g| !g.error.is_finite() || g.error < 0.0) {
            return Err(cut::CutError::InvalidTable);
        }
        let mut own = vec![CutCost::default(); groups.len()];
        let mut replacement = vec![CutCost::default(); groups.len()];
        let mut finest = CutCost::default();
        for cluster in clusters {
            if !cluster.index_count.is_multiple_of(3) {
                return Err(cut::CutError::InvalidTable);
            }
            let cost = CutCost {
                triangles: cluster.index_count as usize / 3,
                clusters: 1,
            };
            let owner = cluster.group as usize;
            own[owner] = own[owner].add(cost)?;
            if let Ok(producer) = usize::try_from(cluster.refined) {
                if groups[owner].error < groups[producer].error {
                    return Err(cut::CutError::InvalidTable);
                }
                replacement[producer] = replacement[producer].add(cost)?;
            } else {
                finest = finest.add(cost)?;
            }
        }
        let mut events = BTreeMap::<u32, (CutCost, CutCost)>::new();
        for ((group, removed), added) in groups.iter().zip(own).zip(replacement) {
            if added.clusters == 0 || group.error.to_bits() == f32::MAX.to_bits() {
                continue;
            }
            if added.triangles > removed.triangles {
                return Err(cut::CutError::InvalidTable);
            }
            // Positive finite f32 bit patterns have their numeric ordering.
            let entry = events.entry(group.error.abs().to_bits()).or_default();
            entry.0 = entry.0.add(removed)?;
            entry.1 = entry.1.add(added)?;
        }
        let mut cost = finest;
        let mut steps = Vec::with_capacity(events.len());
        for (error, (removed, added)) in events {
            // Tied parent/child events can remove geometry added by another
            // event at that same threshold. Add first, then subtract.
            cost = cost.add(added)?.subtract(removed)?;
            steps.push(CutStep {
                error: f32::from_bits(error),
                cost,
            });
        }
        Ok(Self { finest, steps })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tied_replacements_and_pinned_regions_match_reference_cut() -> Result<(), cut::CutError> {
        let groups = (0..4)
            .map(|id| {
                let mut group = FlatDagGroup::default();
                group.error = if id < 2 { 0.5 } else { f32::MAX };
                // Parent spheres intentionally do not contain the child:
                // the orthographic selector depends only on errors.
                group.radius = 1.0;
                group.center[0] = f32::from(u16::try_from(id).unwrap_or_default()) * 10.0;
                group.first_cluster = id;
                group.cluster_count = 1;
                group
            })
            .collect::<Vec<_>>();
        let clusters = [(0, -1, 96), (1, 0, 48), (2, 1, 24), (3, -1, 12)].map(
            |(group, refined, index_count)| {
                let mut cluster = FlatDagCluster::default();
                cluster.group = group;
                cluster.refined = refined;
                cluster.index_count = index_count;
                cluster
            },
        );
        let catalogue = CutCatalogue::from_dag(&groups, &clusters)?;
        assert_eq!(
            catalogue.finest,
            CutCost {
                triangles: 36,
                clusters: 2
            }
        );
        assert_eq!(catalogue.steps.len(), 1);
        let mut selected = [0; 4];
        let count =
            cut::select_error_cut(&groups, &clusters, catalogue.steps[0].error, &mut selected)?;
        assert_eq!(
            catalogue.steps[0].cost,
            CutCost {
                triangles: selected[..count]
                    .iter()
                    .map(|&id| clusters[id as usize].index_count as usize / 3)
                    .sum(),
                clusters: count
            }
        );
        assert_eq!(catalogue.steps[0].cost.triangles, 12);
        Ok(())
    }
}
