//! Compose certified shell detail recovery using local correspondence bounds.
//!
//! A face can spend only its remaining geometric allowance. Replacements
//! inherit the maximum bound of their input region; exact lattice stitching
//! consumes no additional allowance. Coupled seam motion is limited by the
//! remaining budgets of all incident faces. This is a geometric displacement
//! certificate, not a proof of global solid embedding.
use super::{
    BilinearGridOptions, BilinearGridTransaction, FaceCertificate, FacetedCompressionOptions,
    FacetedCompressionPass, GraphOptions, PlaneCertificate, QuadrilateralPatchOptions,
    QuadrilateralPatchTransaction, Station, compress_faceted_shell,
    quadrilateral_patch::recover_quadrilateral_patches_with_budgets,
    seam_graph::recover_seam_graph_with_budgets, stitch_bilinear_grid_patches,
};
use crate::Shell;
use monstertruck_topology::shell::ShellCondition;
use std::collections::BTreeMap;

/// Explicit stages and one overall source-shell displacement allowance.
#[derive(Clone, Copy, Debug)]
pub struct ShellDetailOptions {
    /// Maximum cumulative two-sided displacement from the supplied shell.
    pub max_additional_deviation: f64,
    /// Optional faceted simplification, with an independent stage cap.
    pub compression: Option<FacetedCompressionOptions>,
    /// Optional continuous quadrilateral replacement.
    pub quadrilaterals: Option<QuadrilateralPatchOptions>,
    /// Optional exact degree-one tensor lattice stitching.
    pub grids: Option<BilinearGridOptions>,
    /// Optional coupled smooth spline and planar trim reconstruction.
    pub seams: Option<GraphOptions>,
}

/// Identifies a certified transformation stage.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ShellDetailStage {
    /// Faceted vertex-star compression.
    Compression,
    /// Bilinear quadrilateral reconstruction.
    Quadrilaterals,
    /// Exact lattice stitching.
    Grids,
    /// Coupled spline and planar trim recovery.
    Seams,
}

/// Failed detail-recovery transaction. No partial result is returned.
#[derive(Clone, Copy, Debug, Eq, PartialEq, thiserror::Error)]
pub enum ShellDetailError {
    /// Input shell or displacement allowance is invalid.
    #[error("invalid closed source shell or displacement allowance")]
    InvalidInput,
    /// A requested stage failed validation or shell construction.
    #[error("detail recovery stage {0:?} failed")]
    StageFailed(ShellDetailStage),
    /// A stage emitted inconsistent correspondence or exceeded its budget.
    #[error("invalid correspondence or displacement in {0:?}")]
    InvalidCertificate(ShellDetailStage),
}

/// Provenance of a region replacement stage.
#[derive(Debug, serde::Serialize)]
pub struct RegionDetail<T> {
    /// Original face to replacement face mapping for this stage.
    pub original_to_recovered: Vec<usize>,
    /// Accepted local replacements.
    pub transactions: Vec<T>,
}

/// Final shared seam graph and proof inventory, without a second shell.
#[derive(Debug, serde::Serialize)]
pub struct SeamDetail {
    /// Original candidate chart count.
    pub eligible_charts: usize,
    /// Original eligible station count.
    pub eligible_stations: usize,
    /// Accepted continuity stations.
    pub selected: Vec<Station>,
    /// Full surface displacement and chart certificates.
    pub charts: Vec<FaceCertificate>,
    /// Planar trim domain certificates.
    pub planes: Vec<PlaneCertificate>,
    /// Canonical edge motion bounds.
    pub edges: BTreeMap<usize, f64>,
    /// Number of attempted station bundles.
    pub trials: usize,
    /// Number of numerical proposals.
    pub proposals: usize,
    /// Failed proposal or proof stages.
    pub rejected: BTreeMap<&'static str, usize>,
}

/// Native result and certificates for every enabled stage.
#[derive(Debug)]
pub struct ShellDetailRecovery {
    /// Complete closed native shell.
    pub shell: Shell,
    /// Face-local cumulative displacement bounds in final face order.
    pub face_deviation_upper_bounds: Vec<f64>,
    /// Maximum of the final face-local cumulative bounds.
    pub deviation_upper_bound: f64,
    /// Certified faceted compression passes (empty if disabled or unchanged).
    pub compression: Vec<FacetedCompressionPass>,
    /// Quadrilateral correspondence, when enabled.
    pub quadrilaterals: Option<RegionDetail<QuadrilateralPatchTransaction>>,
    /// Exact grid correspondence, when enabled.
    pub grids: Option<RegionDetail<BilinearGridTransaction>>,
    /// Shared seam graph, when enabled.
    pub seams: Option<SeamDetail>,
}

fn valid_bound(x: f64) -> bool { x.is_finite() && x >= 0.0 }

fn add_bound(a: f64, b: f64) -> f64 {
    if a == 0.0 {
        b
    } else if b == 0.0 {
        a
    } else {
        (a + b).next_up()
    }
}

struct FaceBounds {
    limit: f64,
    values: Vec<f64>,
}
impl FaceBounds {
    fn new(count: usize, limit: f64) -> Self {
        Self {
            limit,
            values: vec![0.0; count],
        }
    }

    fn remaining(&self) -> Vec<f64> {
        // Leave room for upward-rounded composition, including the case
        // where a positive addition rounds to the exact global limit.
        self.values
            .iter()
            .map(|&spent| {
                if spent == 0.0 {
                    self.limit
                } else {
                    (self.limit.next_down() - spent).next_down().max(0.0)
                }
            })
            .collect()
    }

    fn replace(&mut self, values: Vec<f64>, count: usize) -> Option<()> {
        if values.len() != count || values.iter().any(|&x| !valid_bound(x) || x > self.limit) {
            return None;
        }
        self.values = values;
        Some(())
    }

    fn merge(&mut self, mapping: &[usize], count: usize) -> Option<()> {
        if mapping.len() != self.values.len() {
            return None;
        }
        let mut values = vec![None::<f64>; count];
        for (&output, &bound) in mapping.iter().zip(&self.values) {
            let item = values.get_mut(output)?;
            *item = Some(item.map_or(bound, |old| old.max(bound)));
        }
        self.replace(values.into_iter().collect::<Option<Vec<_>>>()?, count)
    }

    fn add_local(&mut self, face: usize, local: f64) -> Option<()> {
        let spent = self.values.get_mut(face)?;
        if !valid_bound(local) {
            return None;
        }
        let total = add_bound(*spent, local);
        if !valid_bound(total) || total > self.limit {
            return None;
        }
        *spent = total;
        Some(())
    }

    fn max(&self) -> f64 { self.values.iter().copied().fold(0.0, f64::max) }
}

fn seam_bounds(shell: &Shell, report: &super::SeamGraphRecovery) -> Option<Vec<f64>> {
    let source = shell.compress();
    if source.faces.len() != report.shell.len() {
        return None;
    }
    let mut local = vec![0.0_f64; source.faces.len()];
    for (face, deviation) in report
        .charts
        .iter()
        .map(|r| (r.face, add_bound(r.deviation, r.seam_residual)))
        .chain(
            report
                .planes
                .iter()
                .map(|r| (r.face, add_bound(r.deviation, r.plane_residual))),
        )
    {
        let value = local.get_mut(face)?;
        if !valid_bound(deviation) {
            return None;
        }
        *value = value.max(deviation);
    }
    // Boundary geometry belongs to every incident face. Its separately
    // certified motion must also fit each face's correspondence budget.
    for (face, source_face) in source.faces.iter().enumerate() {
        for edge in source_face.boundaries.iter().flatten() {
            if let Some(&deviation) = report.edges.get(&edge.index) {
                if !valid_bound(deviation) {
                    return None;
                }
                local[face] = local[face].max(deviation);
            }
        }
    }
    Some(local)
}

/// Refine a closed recovered shell with one continuous geometric budget.
///
/// Error is propagated along actual local region correspondences, not by
/// summing unrelated stage maxima. Enabled stages run in dependency order;
/// each receives the remaining allowance of every input face. The returned
/// result retains complete transaction evidence, without retaining every
/// intermediate shell. The observer receives each completed stage, including
/// unchanged stages; only a successful return certifies the whole pipeline.
/// Callers must reserve the original mesh-recovery
/// error separately, and independently validate global solid embedding.
///
/// # Errors
/// Invalid input, a failed enabled stage, or inconsistent proof inventory.
pub fn recover_shell_detail(
    shell: &Shell,
    options: ShellDetailOptions,
    mut observe: impl FnMut(ShellDetailStage, &Shell),
) -> Result<ShellDetailRecovery, ShellDetailError> {
    use ShellDetailError::{InvalidCertificate, InvalidInput, StageFailed};
    use ShellDetailStage::{Compression, Grids, Quadrilaterals, Seams};
    if !valid_bound(options.max_additional_deviation)
        || shell.is_empty()
        || shell.shell_condition() != ShellCondition::Closed
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return Err(InvalidInput);
    }
    let mut bounds = FaceBounds::new(shell.len(), options.max_additional_deviation);
    let mut shell = shell.clone();
    let mut compression = Vec::new();
    if let Some(mut policy) = options.compression {
        if !valid_bound(policy.max_additional_deviation) {
            return Err(StageFailed(Compression));
        }
        policy.max_additional_deviation = policy.max_additional_deviation.min(bounds.limit);
        let result = compress_faceted_shell(&shell, policy).ok_or(StageFailed(Compression))?;
        bounds
            .replace(result.face_deviation_upper_bounds, result.shell.len())
            .ok_or(InvalidCertificate(Compression))?;
        shell = result.shell;
        compression = result.passes;
        observe(Compression, &shell);
    }
    let quadrilaterals = if let Some(policy) = options.quadrilaterals {
        let result =
            recover_quadrilateral_patches_with_budgets(&shell, policy, Some(&bounds.remaining()))
                .ok_or(StageFailed(Quadrilaterals))?;
        bounds
            .merge(&result.original_to_recovered, result.shell.len())
            .ok_or(InvalidCertificate(Quadrilaterals))?;
        for transaction in &result.transactions {
            bounds
                .add_local(transaction.output_face, transaction.deviation_upper_bound)
                .ok_or(InvalidCertificate(Quadrilaterals))?;
        }
        shell = result.shell;
        observe(Quadrilaterals, &shell);
        Some(RegionDetail {
            original_to_recovered: result.original_to_recovered,
            transactions: result.transactions,
        })
    } else {
        None
    };
    let grids = if let Some(policy) = options.grids {
        let result = stitch_bilinear_grid_patches(&shell, policy).ok_or(StageFailed(Grids))?;
        bounds
            .merge(&result.original_to_recovered, result.shell.len())
            .ok_or(InvalidCertificate(Grids))?;
        shell = result.shell;
        observe(Grids, &shell);
        Some(RegionDetail {
            original_to_recovered: result.original_to_recovered,
            transactions: result.transactions,
        })
    } else {
        None
    };
    let seams = if let Some(policy) = options.seams {
        let result = recover_seam_graph_with_budgets(&shell, policy, &bounds.remaining())
            .ok_or(StageFailed(Seams))?;
        let local = seam_bounds(&shell, &result).ok_or(InvalidCertificate(Seams))?;
        for (face, deviation) in local.into_iter().enumerate() {
            bounds
                .add_local(face, deviation)
                .ok_or(InvalidCertificate(Seams))?;
        }
        shell = result.shell;
        observe(Seams, &shell);
        Some(SeamDetail {
            eligible_charts: result.eligible_charts,
            eligible_stations: result.eligible_stations,
            selected: result.selected,
            charts: result.charts,
            planes: result.planes,
            edges: result.edges,
            trials: result.trials,
            proposals: result.proposals,
            rejected: result.rejected,
        })
    } else {
        None
    };
    Ok(ShellDetailRecovery {
        shell,
        deviation_upper_bound: bounds.max(),
        face_deviation_upper_bounds: bounds.values,
        compression,
        quadrilaterals,
        grids,
        seams,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn disjoint_regions_do_not_spend_each_others_allowance() -> anyhow::Result<()> {
        let mut bounds = FaceBounds::new(4, 0.1);
        bounds
            .replace(vec![0.08, 0.01, 0.0, 0.0], 4)
            .ok_or_else(|| anyhow::anyhow!("valid input"))?;
        let remaining = bounds.remaining();
        assert!(remaining[0] < 0.021 && remaining[2].to_bits() == 0.1_f64.to_bits());
        bounds
            .merge(&[0, 0, 1, 1], 2)
            .ok_or_else(|| anyhow::anyhow!("region correspondence"))?;
        assert!(bounds.add_local(0, 0.021).is_none());
        bounds
            .add_local(1, 0.09)
            .ok_or_else(|| anyhow::anyhow!("independent region"))?;
        assert_eq!(bounds.values, vec![0.08, 0.09]);
        assert_eq!(bounds.max(), 0.09);
        Ok(())
    }
}

#[cfg(test)]
mod composition_tests {
    use super::*;
    use crate::Point3;
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    fn cap(mut points: Vec<Point3>, mut polygons: Vec<Vec<usize>>) -> anyhow::Result<Shell> {
        // The first four points describe the oriented top perimeter.
        // Any interior top vertices appear after those four.
        let first = points.len();
        let bottom =
            std::array::from_fn::<_, 4, _>(|i| Point3::new(points[i].x, points[i].y, -1.0));
        points.extend(bottom);
        polygons.push((first..first + 4).rev().collect());
        for i in 0..4 {
            let j = (i + 1) % 4;
            polygons.push(vec![i, first + i, first + j, j]);
        }
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: points,
                ..Default::default()
            },
            Faces::from_iter(polygons),
        )?;
        Ok(super::super::recover_planar_mesh(
            &mesh,
            super::super::PlanarRecoveryOptions::default(),
        )?
        .shell)
    }

    #[test]
    fn separate_closed_regions_reuse_the_same_geometric_allowance() -> anyhow::Result<()> {
        let mut shell = cap(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(1., 1., 0.),
                Point3::new(0., 1., 0.),
                Point3::new(0.5, 0.5, 0.08),
            ],
            (0..4).map(|i| vec![4, i, (i + 1) % 4]).collect(),
        )?;
        let mut saddle = cap(
            vec![
                Point3::new(4., 0., 0.),
                Point3::new(5., 0., 0.),
                Point3::new(5., 1., 0.08),
                Point3::new(4., 1., 0.),
            ],
            vec![vec![0, 1, 2], vec![0, 2, 3]],
        )?;
        shell.append(&mut saddle);
        let limit = 0.09;
        let mut stages = Vec::new();
        let recovered = recover_shell_detail(
            &shell,
            ShellDetailOptions {
                max_additional_deviation: limit,
                compression: Some(FacetedCompressionOptions {
                    max_additional_deviation: 0.085,
                    max_passes: 1,
                }),
                quadrilaterals: Some(QuadrilateralPatchOptions {
                    max_additional_deviation: 0.025,
                    max_subdivision_depth: 8,
                    cell_budget_per_triangle: 4096,
                }),
                grids: Some(BilinearGridOptions { max_cells: 16 }),
                seams: None,
            },
            |stage, partial| stages.push((stage, partial.len())),
        )?;
        assert_eq!(recovered.shell.connected_components().len(), 2);
        assert_eq!(recovered.shell.shell_condition(), ShellCondition::Closed);
        assert!(recovered.shell.len() < shell.len());
        let compression = recovered
            .compression
            .last()
            .ok_or_else(|| anyhow::anyhow!("center-star compression"))?;
        assert_eq!(compression.removed_vertices, 1);
        let quads = recovered
            .quadrilaterals
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("quadrilateral stage"))?;
        let quad_bound = quads
            .transactions
            .iter()
            .map(|t| t.deviation_upper_bound)
            .fold(0.0, f64::max);
        assert!(quad_bound >= 0.02);
        assert!(compression.accumulated_deviation_upper_bound + quad_bound > limit);
        assert!(recovered.deviation_upper_bound <= limit);
        assert_eq!(
            recovered.face_deviation_upper_bounds.len(),
            recovered.shell.len()
        );
        assert_eq!(
            stages.iter().map(|x| x.0).collect::<Vec<_>>(),
            [
                ShellDetailStage::Compression,
                ShellDetailStage::Quadrilaterals,
                ShellDetailStage::Grids
            ]
        );
        Ok(())
    }
}
