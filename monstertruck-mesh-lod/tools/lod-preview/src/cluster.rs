//! Retained snapped cluster geometry and compact orthographic cut catalogue.
use super::{Mesh, Policy, Tier, WEIGHTS};
use anyhow::{Context, Result, ensure};
use monstertruck_mesh_lod::{
    CompactMesh, PlanarBudget,
    backend::{
        Workspace,
        clusterlod::{self, FlatDagCluster, FlatDagGroup, cut, page::QuantGrid, v2},
    },
    boundary_vertex_locks,
    cluster_cut::CutCatalogue,
};
use serde::{Deserialize, Serialize};

/// Experimental clustered generation policy, using the KSP scenery defaults.
#[derive(Clone, Debug, PartialEq, Eq, Deserialize, Serialize)]
pub struct ClusterPolicy {
    /// Maximum triangles in each raster cluster.
    pub max_triangles: usize,
    /// Minimum source mesh size for cluster generation.
    pub minimum_triangles: usize,
    /// Position quantization precision relative to mesh bounds.
    pub quantization_bits: u32,
    /// Protect source open borders and nonmanifold junctions.
    pub lock_boundaries: bool,
    /// Preserve primary and secondary UV discontinuities.
    pub protect_uv: bool,
}
impl Default for ClusterPolicy {
    fn default() -> Self {
        Self {
            max_triangles: 128,
            minimum_triangles: 256,
            quantization_bits: 24,
            lock_boundaries: true,
            protect_uv: true,
        }
    }
}
impl ClusterPolicy {
    pub(super) fn validate(&self) -> Result<()> {
        ensure!(
            (4..=256).contains(&self.max_triangles),
            "Cluster triangle capacity must be between 4 and 256"
        );
        ensure!(
            (8..=24).contains(&self.quantization_bits),
            "Cluster quantization must be between 8 and 24 bits"
        );
        Ok(())
    }
}

#[derive(Clone, Copy, Serialize)]
pub struct ClusterInfo {
    pub groups: usize,
    pub clusters: usize,
    pub levels: i32,
    pub pinned: usize,
    pub stored_triangles: usize,
    pub snapped_vertices: usize,
    pub snap_error_m: f32,
}
pub struct ClusterMesh {
    groups: Vec<FlatDagGroup>,
    clusters: Vec<FlatDagCluster>,
    indices: Vec<u32>,
    pub vertices: Vec<[f32; 16]>,
    pub tiers: Vec<Tier>,
    raw_errors: Vec<Option<f32>>,
    pub info: ClusterInfo,
}
impl ClusterMesh {
    pub(super) fn bake(
        source: &Mesh,
        prepared: &CompactMesh<13>,
        policy: &Policy,
        config: &ClusterPolicy,
    ) -> Result<Option<Self>> {
        if source.excluded(policy) || source.indices.len() / 3 < config.minimum_triangles {
            return Ok(None);
        }
        let mut reduced;
        let locks = if config.lock_boundaries {
            Some(boundary_vertex_locks(
                prepared.indices(),
                prepared.positions(),
            )?)
        } else {
            None
        };
        let mesh = if policy.planar {
            reduced = source.prepare()?;
            reduced.reduce_planar(locks.as_deref(), PlanarBudget::EXACT)?;
            &reduced
        } else {
            prepared
        };
        let bounds = mesh.bounds();
        let grid = QuantGrid::from_bounds(bounds.min(), bounds.max(), config.quantization_bits)?;
        let mut input = mesh.cluster_input(&WEIGHTS)?;
        if config.protect_uv {
            input.attribute_protect_mask = (1 << 3) | (1 << 4) | (1 << 8) | (1 << 9);
        }
        input.vertex_lock = locks.as_deref();
        let mut workspace = Workspace::new(v2::suggested_limits(mesh.indices().len() / 3)?);
        let built = v2::build(
            clusterlod::default_config(config.max_triangles)?,
            input,
            grid,
            &mut workspace,
        )?;
        Self::from_built(source, mesh, built).map(Some)
    }

    fn from_built(source: &Mesh, mesh: &CompactMesh<13>, built: v2::Built) -> Result<Self> {
        ensure!(
            built.attribute_stride == 13
                && built.positions.len() == built.vertex_source.len()
                && built.positions.len().checked_mul(13) == Some(built.attributes.len()),
            "invalid cluster vertex streams"
        );
        let costs = CutCatalogue::from_dag(&built.groups, &built.clusters)
            .context("invalid fixed-error cluster cost catalogue")?;
        ensure!(
            costs.finest.triangles <= source.indices.len() / 3,
            "cluster finest cut increased source topology"
        );
        let mut snap_error = 0.0_f64;
        let mut vertices = Vec::with_capacity(built.positions.len());
        for ((position, &local), attributes) in built
            .positions
            .iter()
            .zip(&built.vertex_source)
            .zip(built.attributes.as_chunks::<13>().0)
        {
            let global = *mesh
                .source_indices()
                .get(local as usize)
                .context("invalid cluster provenance")?;
            let original = &source.vertices[global as usize];
            let delta =
                std::array::from_fn::<_, 3, _>(|i| f64::from(position[i]) - f64::from(original[i]));
            snap_error = snap_error.max(delta[0].hypot(delta[1]).hypot(delta[2]));
            let mut vertex = [0.0; 16];
            vertex[..3].copy_from_slice(position);
            vertex[3..].copy_from_slice(attributes);
            vertices.push(vertex);
        }
        let snap = outward_f32(snap_error)?;
        let mut tiers = vec![Tier {
            triangles: costs.finest.triangles,
            error_m: snap,
            clusters: Some(costs.finest.clusters),
        }];
        let mut raw_errors = vec![None];
        for step in costs.steps {
            tiers.push(Tier {
                triangles: step.cost.triangles,
                error_m: step.error.max(snap),
                clusters: Some(step.cost.clusters),
            });
            raw_errors.push(Some(step.error));
        }
        let info = ClusterInfo {
            groups: built.groups.len(),
            clusters: built.clusters.len(),
            levels: built.groups.iter().map(|g| g.depth).max().unwrap_or(-1) + 1,
            pinned: built.stuck_groups,
            stored_triangles: built.indices.len() / 3,
            snapped_vertices: vertices.len(),
            snap_error_m: snap,
        };
        Ok(Self {
            groups: built.groups,
            clusters: built.clusters,
            indices: built.indices,
            vertices,
            tiers,
            raw_errors,
            info,
        })
    }

    pub(super) fn select(&self, ordinal: usize, out: &mut Vec<u32>) -> Result<()> {
        let error = *self
            .raw_errors
            .get(ordinal)
            .context("cluster tier out of range")?;
        out.resize(self.clusters.len(), 0);
        let count = if let Some(error) = error {
            cut::select_error_cut(&self.groups, &self.clusters, error, out)?
        } else {
            // The source-only finest cut is exactly the clusters with no producer.
            let mut count = 0;
            for (id, cluster) in self.clusters.iter().enumerate() {
                if cluster.refined < 0 {
                    out[count] = u32::try_from(id)?;
                    count += 1;
                }
            }
            count
        };
        out.truncate(count);
        Ok(())
    }

    pub(super) fn indices(&self, cluster: u32) -> Result<&[u32]> {
        let cluster = self
            .clusters
            .get(cluster as usize)
            .context("unknown cluster")?;
        let first = cluster.first_index as usize;
        let end = first
            .checked_add(cluster.index_count as usize)
            .context("cluster index span overflow")?;
        self.indices
            .get(first..end)
            .context("invalid cluster indices")
    }
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "Round the finite measured displacement outward for the backend's f32 error representation."
)]
fn outward_f32(value: f64) -> Result<f32> {
    ensure!(
        value.is_finite() && value <= f64::from(f32::MAX),
        "nonfinite cluster displacement"
    );
    let rounded = value as f32;
    Ok(if f64::from(rounded) < value {
        rounded.next_up()
    } else {
        rounded
    })
}
