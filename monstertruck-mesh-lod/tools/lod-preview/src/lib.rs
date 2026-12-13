//! Shared LOD inspection inputs and immutable tier comparison.
use anyhow::{Context, Result, ensure};
use monstertruck_core::cgmath64::{InnerSpace, Matrix, Matrix3, Point3, SquareMatrix, Vector3};
use monstertruck_mesh_lod::{CompactMesh, IndexLod, backend::Workspace};
use monstertruck_meshing::analyzers::TriangleSurfaceIndex;
use serde::{Deserialize, Serialize};
use std::{cell::OnceCell, collections::BTreeMap, num::NonZeroU32};
use web_time::Instant;

#[cfg(target_arch = "wasm32")]
pub mod wasm;

mod budget;
pub use budget::{BudgetCatalogue, BudgetCurve, BudgetPoint, CataloguePanel, ReprojectedCut};
mod demo;
pub use demo::demo_asset;

mod validation;
pub use validation::{AssetValidation, validate_asset};

mod cluster;
pub use cluster::ClusterPolicy;
use cluster::{ClusterInfo, ClusterMesh};
mod policy;
pub use policy::{BakeConfig, Policy, Target, TargetSize, TopologyOptions};
pub mod worker_protocol;

const SCHEMA: &str = "monstertruck-lod-asset-v1";
const WEIGHTS: [f32; 13] = [
    0.35, 0.35, 0.35, 0.15, 0.15, 0.12, 0.12, 0.12, 0.08, 0.08, 0.5, 0.02, 0.02,
];

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct ExternalLevel {
    indices: Vec<u32>,
    error_m: f32,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Mesh {
    vertices: Vec<[f32; 16]>,
    indices: Vec<u32>,
    #[serde(default)]
    external_levels: Option<Vec<ExternalLevel>>,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Instance {
    mesh: usize,
    part: usize,
    reference: usize,
    submesh: usize,
    material: String,
    transform: [[f32; 4]; 4],
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
enum AssetPolicy {
    Vessel,
    Static,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Asset {
    schema: String,
    name: String,
    units: String,
    policy: AssetPolicy,
    external_backend: Option<String>,
    meshes: Vec<Mesh>,
    instances: Vec<Instance>,
}

fn validate_indices(indices: &[u32], count: usize) -> Result<()> {
    ensure!(
        !indices.is_empty() && indices.len().is_multiple_of(3),
        "expected nonempty triangles"
    );
    ensure!(
        indices.iter().all(|&id| (id as usize) < count),
        "invalid mesh index"
    );
    Ok(())
}

impl Mesh {
    fn validate(&self) -> Result<()> {
        ensure!(
            self.vertices.iter().flatten().all(|v| v.is_finite()),
            "nonfinite vertex attributes"
        );
        validate_indices(&self.indices, self.vertices.len())?;
        let mut previous_count = self.indices.len();
        let mut previous_error = 0.0;
        for level in self.external_levels.iter().flatten() {
            validate_indices(&level.indices, self.vertices.len())?;
            ensure!(
                level.indices.len() < previous_count
                    && level.error_m.is_finite()
                    && level.error_m >= previous_error,
                "invalid external LOD sequence"
            );
            previous_count = level.indices.len();
            previous_error = level.error_m;
        }
        Ok(())
    }

    fn has_alpha_test(&self) -> bool {
        self.indices
            .iter()
            .any(|&id| self.vertices[id as usize][13] > 0.0)
    }

    fn prepare(&self) -> Result<CompactMesh<13>> {
        Ok(CompactMesh::new(&self.vertices, &self.indices, |v| {
            let (position, attributes) = v.split_at(3);
            (
                std::array::from_fn(|i| position[i]),
                std::array::from_fn(|i| attributes[i]),
            )
        })?)
    }

    fn excluded(&self, policy: &Policy) -> bool {
        self.indices.len() / 3 < policy.minimum_triangles
            || (policy.preserve_alpha_tested && self.has_alpha_test())
    }

    fn bake(
        &self,
        mesh: &CompactMesh<13>,
        policy: &Policy,
        workspace: &mut Workspace,
    ) -> Result<Vec<IndexLod>> {
        if self.excluded(policy) {
            return Ok(Vec::new());
        }
        Ok(mesh.index_lods(
            &WEIGHTS,
            None,
            policy.prepass(),
            policy.settings(self.indices.len()),
            workspace,
        )?)
    }
}

const fn position(vertex: &[f32; 16]) -> [f32; 3] {
    let [x, y, z, ..] = *vertex;
    [x, y, z]
}

#[derive(Clone, Copy)]
struct Placement {
    linear: Matrix3,
    normal: Matrix3,
    translation: Vector3,
    scale: f64,
}

impl Placement {
    fn new(instance: &Instance) -> Result<Self> {
        let [a, b, c, t] = instance.transform.map(|column| column.map(f64::from));
        ensure!(
            instance.transform.iter().flatten().all(|v| v.is_finite())
                && a[3] == 0.0
                && b[3] == 0.0
                && c[3] == 0.0
                && (t[3] - 1.0).abs() <= f64::EPSILON,
            "invalid affine instance matrix"
        );
        let vector = |column: [f64; 4]| Vector3::new(column[0], column[1], column[2]);
        let linear = Matrix3::from_cols(vector(a), vector(b), vector(c));
        ensure!(
            linear.determinant() > 0.0,
            "instance must retain positive winding parity"
        );
        let normal = linear
            .invert()
            .context("singular instance transform")?
            .transpose();
        // Gershgorin bound on A^T A: exact for orthogonal columns, safe for shear.
        let gram = linear.transpose() * linear;
        let scale = (0..3)
            .map(|i| (0..3).map(|j| gram[i][j].abs()).sum::<f64>())
            .fold(0.0, f64::max)
            .sqrt();
        ensure!(scale.is_finite() && scale > 0.0, "invalid instance scale");
        Ok(Self {
            linear,
            normal,
            translation: vector(t),
            scale,
        })
    }
    fn point(self, position: &[f32; 3], origin: Vector3) -> Point3 {
        let p = self.linear
            * Vector3::new(
                f64::from(position[0]),
                f64::from(position[1]),
                f64::from(position[2]),
            )
            + (self.translation - origin);
        Point3::new(p.x, p.y, p.z)
    }
}

#[derive(Clone, Copy, Serialize)]
struct Frame {
    center_m: [f64; 3],
    span_m: f64,
    #[serde(skip)]
    origin: Vector3,
    #[serde(skip)]
    relative_center: [f64; 3],
}

impl Frame {
    fn centered(self, point: Point3) -> Point3 {
        Point3::new(
            point.x - self.relative_center[0],
            point.y - self.relative_center[1],
            point.z - self.relative_center[2],
        )
    }

    fn new(asset: &Asset, prepared: &[CompactMesh<13>], placements: &[Placement]) -> Result<Self> {
        let origin = placements
            .first()
            .context("asset has no instances")?
            .translation;
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for (instance, placement) in asset.instances.iter().zip(placements) {
            let mesh = &prepared[instance.mesh];
            for position in mesh.positions() {
                let p = placement.point(position, origin);
                for i in 0..3 {
                    min[i] = min[i].min(p[i]);
                    max[i] = max[i].max(p[i]);
                }
            }
        }
        let span_m = (0..3).map(|i| max[i] - min[i]).fold(0.0, f64::max);
        ensure!(
            span_m.is_finite() && span_m > 0.0,
            "asset has no finite extent"
        );
        let relative_center = std::array::from_fn(|i| min[i].midpoint(max[i]));
        Ok(Self {
            center_m: std::array::from_fn(|i| origin[i] + relative_center[i]),
            span_m,
            origin,
            relative_center,
        })
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
pub struct Tier {
    pub triangles: usize,
    pub error_m: f32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub clusters: Option<usize>,
}

#[derive(Serialize)]
struct InstanceInfo<'a> {
    id: u32,
    part: usize,
    reference: usize,
    submesh: usize,
    mesh: usize,
    material: &'a str,
    scale: f64,
}

enum Current {
    Numeric(Vec<IndexLod>),
    Cluster(Option<Box<ClusterMesh>>),
}
impl Current {
    fn tiers(&self) -> Vec<Tier> {
        match self {
            Self::Numeric(levels) => tiers(levels),
            Self::Cluster(mesh) => mesh.as_ref().map_or_else(Vec::new, |m| m.tiers.clone()),
        }
    }
    fn cluster_info(&self) -> Option<ClusterInfo> {
        match self {
            Self::Cluster(Some(mesh)) => Some(mesh.info),
            _ => None,
        }
    }
}
struct Baked {
    current: Current,
    external: Vec<IndexLod>,
}

fn tiers(levels: &[IndexLod]) -> Vec<Tier> {
    levels
        .iter()
        .map(|l| Tier {
            triangles: l.indices.len() / 3,
            error_m: l.error,
            clusters: None,
        })
        .collect()
}

/// A fixed projected-error cut, optionally forced to an explicit tier ordinal.
#[derive(Clone, Copy, Debug)]
pub struct Cut {
    pub extent_px: f64,
    pub budget_px: f64,
    pub ordinal: Option<usize>,
}
impl Cut {
    fn valid(self) -> bool {
        self.extent_px.is_finite()
            && self.extent_px > 0.0
            && self.budget_px.is_finite()
            && self.budget_px >= 0.0
    }
}

/// Retained asset definitions and baked tiers. Display transforms do not
/// affect simplification, and repeated instances share each baked mesh.
pub struct LodSession {
    asset: Asset,
    placements: Vec<Placement>,
    frame: Frame,
    prepared: Vec<CompactMesh<13>>,
    baked: Vec<Baked>,
    source_surface: OnceCell<Option<TriangleSurfaceIndex>>,
    config: Option<BakeConfig>,
    bake_ms: f64,
    rebaked_meshes: usize,
}

#[derive(Serialize)]
struct MeshInfo {
    id: usize,
    triangles: usize,
    referenced_vertices: usize,
    extent_m: f64,
    alpha_tested: bool,
    instances: usize,
    current: Vec<Tier>,
    external: Vec<Tier>,
    cluster: Option<ClusterInfo>,
}

#[derive(Serialize)]
struct Summary<'a> {
    name: &'a str,
    policy: AssetPolicy,
    external_backend: &'a str,
    frame: Frame,
    unique_meshes: usize,
    config: &'a BakeConfig,
    cluster_defaults: ClusterPolicy,
    mesh_catalogue: Vec<MeshInfo>,
    rebaked_meshes: usize,
    bake_ms: f64,
    instances: Vec<InstanceInfo<'a>>,
}

#[derive(Clone, Copy, Deserialize, Serialize)]
pub struct SelectedTier {
    pub id: u32,
    pub tier: usize,
    pub triangles: usize,
    pub error_px: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub clusters: Option<usize>,
}

#[derive(Serialize)]
pub struct LodStageInfo {
    pub triangles: usize,
    pub degenerate_triangles: usize,
    pub selected_clusters: usize,
    pub selected: Vec<SelectedTier>,
    pub max_error_px: f64,
    pub sampled_rms_m: Option<f64>,
    pub sampled_max_m: Option<f64>,
    pub elapsed_ms: f64,
}

pub struct LodStage {
    pub info: LodStageInfo,
    pub vertices: Vec<f32>,
    pub groups: Vec<u32>,
    measurement: Vec<[Point3; 3]>,
}

impl LodSession {
    /// Open a local render-mesh bundle, preserving original attributes.
    /// # Errors
    /// Malformed schema, topology, transforms or unsupported policy.
    pub fn open(bytes: &[u8]) -> Result<Self> {
        let asset: Asset = serde_json::from_slice(bytes)?;
        Self::from_asset(asset)
    }

    fn from_asset(asset: Asset) -> Result<Self> {
        ensure!(
            asset.schema == SCHEMA && asset.units == "m",
            "unsupported LOD asset schema, units or policy"
        );
        for mesh in &asset.meshes {
            mesh.validate()?;
            ensure!(
                mesh.external_levels.is_some() == asset.external_backend.is_some(),
                "external tiers and backend provenance must agree"
            );
        }
        ensure!(
            u32::try_from(asset.instances.len()).is_ok(),
            "too many instances"
        );
        let placements = asset
            .instances
            .iter()
            .map(|instance| {
                ensure!(instance.mesh < asset.meshes.len(), "invalid instance mesh");
                Placement::new(instance)
            })
            .collect::<Result<Vec<_>>>()?;
        let prepared = asset
            .meshes
            .iter()
            .map(Mesh::prepare)
            .collect::<Result<Vec<_>>>()?;
        let frame = Frame::new(&asset, &prepared, &placements)?;
        Ok(Self {
            asset,
            placements,
            frame,
            prepared,
            baked: Vec::new(),
            source_surface: OnceCell::new(),
            config: None,
            bake_ms: 0.0,
            rebaked_meshes: 0,
        })
    }

    /// The default targets are derived from the loaded model's largest mesh
    /// and its authored static/vessel policy.
    pub fn default_config(&self) -> BakeConfig {
        let max_triangles = self
            .asset
            .meshes
            .iter()
            .map(|mesh| mesh.indices.len() / 3)
            .max()
            .unwrap_or(0);
        BakeConfig {
            cluster: None,
            default: Policy::preset(
                matches!(self.asset.policy, AssetPolicy::Vessel),
                max_triangles,
            ),
            overrides: BTreeMap::new(),
        }
    }

    /// Build the requested current catalogue, preserving immutable historical
    /// tiers. Only definitions with changed effective policies are rebaked.
    /// # Errors
    /// Invalid policies or backend failure. A failed bake preserves the previous catalogue.
    pub fn bake(&mut self, config: BakeConfig) -> Result<()> {
        config.validate(self.asset.meshes.len())?;
        let start = Instant::now();
        let mut workspace = Workspace::default();
        let changes = self
            .asset
            .meshes
            .iter()
            .zip(&self.prepared)
            .enumerate()
            .map(|(id, (mesh, prepared))| {
                let policy = config.policy(id);
                policy
                    .validate_for_mesh(mesh.indices.len() / 3)
                    .with_context(|| format!("Mesh definition {id}"))?;
                if self.config.as_ref().is_some_and(|previous| {
                    previous.policy(id) == policy && previous.cluster == config.cluster
                }) {
                    return Ok(None);
                }
                let current = if let Some(cluster) = &config.cluster {
                    Current::Cluster(
                        ClusterMesh::bake(mesh, prepared, policy, cluster)?.map(Box::new),
                    )
                } else {
                    Current::Numeric(mesh.bake(prepared, policy, &mut workspace)?)
                };
                Ok(Some(current))
            })
            .collect::<Result<Vec<_>>>()?;
        let rebaked_meshes = changes.iter().filter(|change| change.is_some()).count();
        if self.config.is_none() {
            self.initial_bake(changes, &mut workspace)?;
        } else {
            for (baked, change) in self.baked.iter_mut().zip(changes) {
                if let Some(current) = change {
                    baked.current = current;
                }
            }
        }
        self.config = Some(config);
        self.rebaked_meshes = rebaked_meshes;
        self.bake_ms = start.elapsed().as_secs_f64() * 1000.0;
        Ok(())
    }

    // Complete all fallible work before consuming imported reference streams.
    // Once committed, every imported index allocation belongs to the baked
    // catalogue, not to both the parsed asset and the catalogue.
    fn initial_bake(
        &mut self,
        changes: Vec<Option<Current>>,
        workspace: &mut Workspace,
    ) -> Result<()> {
        let mut baseline = self.default_config().default;
        baseline.planar = false;
        let generated = self
            .asset
            .meshes
            .iter()
            .zip(&self.prepared)
            .map(|(mesh, prepared)| {
                if mesh.external_levels.is_some() {
                    Ok(Vec::new())
                } else {
                    mesh.bake(prepared, &baseline, workspace)
                }
            })
            .collect::<Result<Vec<_>>>()?;
        let currents = changes
            .into_iter()
            .map(|current| current.context("missing initial bake"))
            .collect::<Result<Vec<_>>>()?;
        self.baked = self
            .asset
            .meshes
            .iter_mut()
            .zip(currents)
            .zip(generated)
            .map(|((mesh, current), generated)| {
                let external = mesh.external_levels.take().map_or(generated, |levels| {
                    levels
                        .into_iter()
                        .map(|level| IndexLod {
                            indices: level.indices,
                            error: level.error_m,
                        })
                        .collect()
                });
                Baked { current, external }
            })
            .collect();
        Ok(())
    }

    fn mesh_catalogue(&self) -> Vec<MeshInfo> {
        let mut counts = vec![0; self.asset.meshes.len()];
        for instance in &self.asset.instances {
            counts[instance.mesh] += 1;
        }
        self.asset
            .meshes
            .iter()
            .zip(&self.prepared)
            .zip(&self.baked)
            .zip(counts)
            .enumerate()
            .map(|(id, (((mesh, prepared), baked), instances))| {
                let bounds = prepared.bounds();
                let extent_m = bounds
                    .min()
                    .into_iter()
                    .zip(bounds.max())
                    .map(|(lo, hi)| f64::from(hi) - f64::from(lo))
                    .fold(0.0, f64::max);
                MeshInfo {
                    id,
                    triangles: mesh.indices.len() / 3,
                    referenced_vertices: prepared.positions().len(),
                    extent_m,
                    alpha_tested: mesh.has_alpha_test(),
                    instances,
                    current: baked.current.tiers(),
                    external: tiers(&baked.external),
                    cluster: baked.current.cluster_info(),
                }
            })
            .collect()
    }

    /// Serialize the compact instance/tier catalogue after baking.
    /// # Errors
    /// Reports invalid instance identity or serialization failure.
    pub fn summary(&self) -> Result<String> { Ok(serde_json::to_string(&self.summary_data()?)?) }

    fn summary_data(&self) -> Result<Summary<'_>> {
        ensure!(
            self.baked.len() == self.asset.meshes.len(),
            "bake the LOD catalogue first"
        );
        let instances = self
            .asset
            .instances
            .iter()
            .zip(&self.placements)
            .enumerate()
            .map(|(i, (instance, placement))| {
                Ok(InstanceInfo {
                    id: u32::try_from(i + 1)?,
                    part: instance.part,
                    reference: instance.reference,
                    submesh: instance.submesh,
                    mesh: instance.mesh,
                    material: &instance.material,
                    scale: placement.scale,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Summary {
            name: &self.asset.name,
            policy: self.asset.policy,
            external_backend: self
                .asset
                .external_backend
                .as_deref()
                .unwrap_or("meshoptimizer-rs 0.2.20 · no planar prepass"),
            frame: self.frame,
            unique_meshes: self.asset.meshes.len(),
            config: self.config.as_ref().context("missing bake configuration")?,
            cluster_defaults: ClusterPolicy::default(),
            mesh_catalogue: self.mesh_catalogue(),
            rebaked_meshes: self.rebaked_meshes,
            bake_ms: self.bake_ms,
            instances,
        })
    }

    /// Build a deterministic orthographic error-budget cut of one tier family.
    /// # Errors
    /// Invalid panel, scale, budget or geometry.
    pub fn stage(&self, panel: u32, cut: Cut, samples: Option<NonZeroU32>) -> Result<LodStage> {
        ensure!(
            panel <= 2 && cut.valid(),
            "invalid LOD comparison parameters"
        );
        ensure!(
            self.baked.len() == self.asset.meshes.len(),
            "bake the LOD catalogue first"
        );
        let start = Instant::now();
        let mut stage = self.geometry(panel, cut, samples.is_some() && panel != 0)?;
        if panel != 0
            && let Some(samples) = samples
        {
            let source = self.source_surface.get_or_init(|| self.source_index());
            if let (Some(a), Some(b)) = (
                source.as_ref(),
                TriangleSurfaceIndex::new(std::mem::take(&mut stage.measurement)),
            ) && let (Some(ab), Some(ba)) = (
                a.sampled_distance_to(&b, samples),
                b.sampled_distance_to(a, samples),
            ) {
                stage.info.sampled_rms_m = Some(ab.rms.hypot(ba.rms) / 2.0_f64.sqrt());
                stage.info.sampled_max_m = Some(ab.maximum.max(ba.maximum));
            }
        }
        stage.info.elapsed_ms = start.elapsed().as_secs_f64() * 1000.0;
        Ok(stage)
    }

    fn source_index(&self) -> Option<TriangleSurfaceIndex> {
        TriangleSurfaceIndex::new(self.asset.instances.iter().zip(&self.placements).flat_map(
            |(instance, placement)| {
                let mesh = &self.asset.meshes[instance.mesh];
                mesh.indices.as_chunks::<3>().0.iter().map(|triangle| {
                    triangle.map(|index| {
                        self.frame.centered(
                            placement.point(
                                &position(&mesh.vertices[index as usize]),
                                self.frame.origin,
                            ),
                        )
                    })
                })
            },
        ))
    }

    fn geometry(&self, panel: u32, cut: Cut, measure: bool) -> Result<LodStage> {
        let mut stage = LodStage {
            info: LodStageInfo {
                triangles: 0,
                degenerate_triangles: 0,
                selected_clusters: 0,
                selected: Vec::with_capacity(self.asset.instances.len()),
                max_error_px: 0.0,
                sampled_rms_m: None,
                sampled_max_m: None,
                elapsed_ms: 0.0,
            },
            vertices: Vec::new(),
            groups: Vec::new(),
            measurement: Vec::new(),
        };
        let pixel_scale = cut.extent_px / self.frame.span_m;
        ensure!(pixel_scale.is_finite(), "projected scale overflow");
        let mut cluster_cuts = BTreeMap::new();
        for (i, (instance, placement)) in self
            .asset
            .instances
            .iter()
            .zip(&self.placements)
            .enumerate()
        {
            let mesh = &self.asset.meshes[instance.mesh];
            let baked = &self.baked[instance.mesh];
            let scale = placement.scale * pixel_scale;
            ensure!(scale.is_finite(), "projected instance scale overflow");
            let id = u32::try_from(i + 1)?;
            let draw = DrawContext {
                placement: *placement,
                frame: self.frame,
                id,
                measure,
                mesh_id: instance.mesh,
            };
            if panel == 1
                && let Current::Cluster(Some(cluster)) = &baked.current
                && stage.append_cluster(cluster, &draw, cut, scale, &mut cluster_cuts)?
            {
                continue;
            }
            let levels = match (panel, &baked.current) {
                (1, Current::Numeric(levels)) => levels.as_slice(),
                (2, _) => &baked.external,
                _ => &[],
            };
            let (tier, indices, error) = select(&mesh.indices, levels, scale, cut);
            ensure!(error.is_finite(), "projected error overflow");
            stage.record_selection(id, tier, indices.len() / 3, error, None);
            for triangle in indices.as_chunks::<3>().0 {
                stage.append(&mesh.vertices, *triangle, &draw);
            }
        }
        stage.info.triangles = stage.groups.len();
        Ok(stage)
    }
}

fn select<'a>(
    source: &'a [u32],
    levels: &'a [IndexLod],
    scale: f64,
    cut: Cut,
) -> (usize, &'a [u32], f64) {
    let tier = cut.ordinal.map_or_else(
        || budget::tier_for(levels, scale, cut.budget_px, |level| level.error),
        |ordinal| ordinal.min(levels.len()),
    );
    tier.checked_sub(1)
        .and_then(|index| levels.get(index))
        .map_or((0, source, 0.0), |level| {
            (
                tier,
                level.indices.as_slice(),
                budget::projected_error(level.error, scale),
            )
        })
}

#[derive(Clone, Copy)]
struct DrawContext {
    placement: Placement,
    frame: Frame,
    id: u32,
    measure: bool,
    mesh_id: usize,
}

impl LodStage {
    fn append_cluster(
        &mut self,
        cluster: &ClusterMesh,
        draw: &DrawContext,
        cut: Cut,
        scale: f64,
        cache: &mut BTreeMap<(usize, usize), Vec<u32>>,
    ) -> Result<bool> {
        let tier = cut.ordinal.map_or_else(
            || budget::tier_for(&cluster.tiers, scale, cut.budget_px, |level| level.error_m),
            |ordinal| ordinal.min(cluster.tiers.len()),
        );
        let Some(level) = tier
            .checked_sub(1)
            .and_then(|index| cluster.tiers.get(index))
        else {
            return Ok(false);
        };
        let error = budget::projected_error(level.error_m, scale);
        ensure!(error.is_finite(), "projected cluster error overflow");
        let selected = match cache.entry((draw.mesh_id, tier)) {
            std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
            std::collections::btree_map::Entry::Vacant(entry) => {
                let mut selected = Vec::new();
                cluster.select(tier - 1, &mut selected)?;
                entry.insert(selected)
            }
        };
        let mut actual_triangles = 0;
        for &cluster_id in selected.iter() {
            let indices = cluster.indices(cluster_id)?;
            actual_triangles += indices.len() / 3;
            for triangle in indices.as_chunks::<3>().0 {
                self.append(&cluster.vertices, *triangle, draw);
            }
        }
        ensure!(
            actual_triangles == level.triangles && level.clusters == Some(selected.len()),
            "cluster cut disagrees with catalogue"
        );
        self.info.selected_clusters += selected.len();
        self.record_selection(draw.id, tier, actual_triangles, error, Some(selected.len()));
        Ok(true)
    }

    fn record_selection(
        &mut self,
        id: u32,
        tier: usize,
        triangles: usize,
        error_px: f64,
        clusters: Option<usize>,
    ) {
        self.info.selected.push(SelectedTier {
            id,
            tier,
            triangles,
            error_px,
            clusters,
        });
        self.info.max_error_px = self.info.max_error_px.max(error_px);
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "Rendering narrows normalized finite positions and unit normals to f32."
    )]
    fn append(&mut self, vertices: &[[f32; 16]], indices: [u32; 3], draw: &DrawContext) {
        let DrawContext {
            placement,
            frame,
            id,
            measure,
            ..
        } = *draw;
        let points =
            indices.map(|i| placement.point(&position(&vertices[i as usize]), frame.origin));
        let cross = (points[1] - points[0]).cross(points[2] - points[0]);
        let length = cross.magnitude();
        if length == 0.0 || !length.is_finite() {
            self.info.degenerate_triangles += 1;
            return;
        }
        if measure {
            self.measurement
                .push(points.map(|point| frame.centered(point)));
        }
        for (index, p) in indices.into_iter().zip(points) {
            let v = &vertices[index as usize];
            let normal =
                placement.normal * Vector3::new(f64::from(v[3]), f64::from(v[4]), f64::from(v[5]));
            let norm = normal.magnitude();
            let normal = if norm > 0.0 && norm.is_finite() {
                normal / norm
            } else {
                cross / length
            };
            self.vertices
                .extend((0..3).map(|i| ((p[i] - frame.relative_center[i]) / frame.span_m) as f32));
            self.vertices
                .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
        }
        self.groups.push(id);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    const TRANSFORM: [[f32; 4]; 4] = [
        [1., 0., 0., 0.],
        [0., 1., 0., 0.],
        [0., 0., 1., 0.],
        [0., 0., 0., 1.],
    ];

    fn panel() -> Asset {
        let mut vertices = Vec::new();
        let mut indices = Vec::new();
        for y in 0..=8_u16 {
            for x in 0..=8_u16 {
                let (u, v) = (f32::from(x) / 8., f32::from(y) / 8.);
                vertices.push([u, v, 0., 0., 0., 1., u, v, 1., 1., 1., 0., 0., 0., 0., 0.]);
            }
        }
        for y in 0..8 {
            for x in 0..8 {
                let a = y * 9 + x;
                indices.extend([a, a + 1, a + 10, a, a + 10, a + 9]);
            }
        }
        let mut second = TRANSFORM;
        second[3][0] = 2.;
        Asset {
            schema: SCHEMA.to_owned(),
            name: "Affine panel".to_owned(),
            units: "m".to_owned(),
            policy: AssetPolicy::Static,
            external_backend: None,
            meshes: vec![Mesh {
                vertices,
                indices,
                external_levels: None,
            }],
            instances: [TRANSFORM, second]
                .into_iter()
                .enumerate()
                .map(|(part, transform)| Instance {
                    mesh: 0,
                    part,
                    reference: 0,
                    submesh: 0,
                    material: "Panel".to_owned(),
                    transform,
                })
                .collect(),
        }
    }

    #[test]
    fn exact_panel_reduction_preserves_shared_instances() -> Result<()> {
        let mut session = LodSession::open(&serde_json::to_vec(&panel())?)?;
        let mut config = session.default_config();
        config.default.planar = true;
        session.bake(config)?;
        let cut = Cut {
            extent_px: 512.,
            budget_px: 0.,
            ordinal: None,
        };
        let source = session.stage(0, cut, None)?;
        let current = session.stage(1, cut, NonZeroU32::new(1024))?;
        let external = session.stage(2, cut, None)?;
        assert_eq!(source.info.triangles, 256);
        assert!(current.info.triangles < source.info.triangles);
        assert_eq!(current.info.selected.len(), 2);
        assert!(
            current
                .info
                .selected
                .iter()
                .all(|l| l.tier > 0 && l.error_px == 0.)
        );
        assert!(current.info.sampled_max_m.context("sampled deviation")? < 1e-9);
        assert!(external.info.triangles <= source.info.triangles);
        assert!(current.groups.contains(&1) && current.groups.contains(&2));
        let ordinal = Cut {
            ordinal: Some(0),
            ..cut
        };
        assert_eq!(session.stage(1, ordinal, None)?.vertices, source.vertices);
        let catalogue: serde_json::Value = serde_json::from_str(&session.summary()?)?;
        assert_eq!(catalogue["unique_meshes"], 1);
        assert_eq!(
            catalogue["instances"][0]["mesh"],
            catalogue["instances"][1]["mesh"]
        );
        assert!(catalogue["instances"][0].get("current").is_none());
        assert_ne!(
            catalogue["mesh_catalogue"][0]["current"]
                .as_array()
                .context("missing definition tiers")?
                .as_slice(),
            [] as [serde_json::Value; 0]
        );
        Ok(())
    }

    #[test]
    fn imported_reference_levels_and_scale_are_used() -> Result<()> {
        let mut asset = panel();
        asset.external_backend = Some("historical test baseline".to_owned());
        asset.meshes[0].external_levels = Some(vec![ExternalLevel {
            indices: vec![0, 8, 80, 0, 80, 72],
            error_m: 0.01,
        }]);
        asset.instances[1].transform[0][0] = 2.;
        let mut session = LodSession::open(&serde_json::to_vec(&asset)?)?;
        let mut config = session.default_config();
        config.default.planar = false;
        let original_ptr = session.asset.meshes[0]
            .external_levels
            .as_ref()
            .context("missing reference")?[0]
            .indices
            .as_ptr();
        session.bake(config)?;
        assert!(session.asset.meshes[0].external_levels.is_none());
        assert_eq!(session.baked[0].external[0].indices.as_ptr(), original_ptr);
        let cut = Cut {
            extent_px: session.frame.span_m * 100.,
            budget_px: 1.5,
            ordinal: None,
        };
        let stage = session.stage(2, cut, None)?;
        assert_eq!(stage.info.selected[0].tier, 1);
        assert_eq!(stage.info.selected[1].tier, 0);
        let forced = session.stage(
            2,
            Cut {
                ordinal: Some(1),
                ..cut
            },
            None,
        )?;
        assert_eq!(forced.info.triangles, 4);
        let summary: serde_json::Value = serde_json::from_str(&session.summary()?)?;
        assert_eq!(
            summary["external_backend"],
            json!("historical test baseline")
        );
        Ok(())
    }

    #[test]
    fn editing_one_definition_retains_reference_and_rebakes_only_that_definition() -> Result<()> {
        let mut asset = panel();
        let copied = serde_json::from_slice(&serde_json::to_vec(&asset.meshes[0])?)?;
        asset.meshes.push(copied);
        asset.instances.push(Instance {
            mesh: 1,
            part: 2,
            reference: 0,
            submesh: 0,
            material: "Other".to_owned(),
            transform: TRANSFORM,
        });
        let mut session = LodSession::from_asset(asset)?;
        let mut config = session.default_config();
        config.default.planar = true;
        session.bake(config.clone())?;
        let reference = session.baked[0]
            .external
            .iter()
            .map(|l| l.indices.clone())
            .collect::<Vec<_>>();
        let mut override_policy = config.default.clone();
        override_policy.planar = false;
        override_policy.targets.clear();
        config.overrides.insert(0, override_policy);
        session.bake(config.clone())?;
        assert_eq!(session.rebaked_meshes, 1);
        assert_eq!(session.baked[0].current.tiers(), [] as [Tier; 0]);
        assert_ne!(session.baked[1].current.tiers(), [] as [Tier; 0]);
        assert_eq!(
            session.baked[0]
                .external
                .iter()
                .map(|l| l.indices.clone())
                .collect::<Vec<_>>(),
            reference
        );
        session.bake(config.clone())?;
        assert_eq!(session.rebaked_meshes, 0);
        config.overrides.insert(99, config.default.clone());
        assert!(session.bake(config).is_err());
        assert_eq!(session.baked[0].current.tiers(), [] as [Tier; 0]);
        Ok(())
    }

    #[test]
    fn cluster_catalogue_cuts_match_selected_geometry_and_keep_reference() -> Result<()> {
        let mut session = LodSession::from_asset(panel())?;
        let mut config = session.default_config();
        config.default.planar = false;
        session.bake(config.clone())?;
        let baseline = session.baked[0]
            .external
            .iter()
            .map(|l| l.indices.clone())
            .collect::<Vec<_>>();
        config.cluster = Some(ClusterPolicy {
            max_triangles: 16,
            minimum_triangles: 0,
            lock_boundaries: false,
            ..ClusterPolicy::default()
        });
        session.bake(config)?;
        let Current::Cluster(Some(mesh)) = &session.baked[0].current else {
            anyhow::bail!("missing cluster hierarchy")
        };
        assert!(mesh.info.groups > 0 && mesh.info.clusters > 0);
        let mut previous = 128;
        for (index, tier) in mesh.tiers.iter().enumerate() {
            let stage = session.stage(
                1,
                Cut {
                    extent_px: 512.,
                    budget_px: 0.,
                    ordinal: Some(index + 1),
                },
                None,
            )?;
            assert_eq!(stage.info.selected[0].triangles, tier.triangles);
            assert_eq!(stage.info.selected[1].triangles, tier.triangles);
            assert_eq!(
                stage.info.selected_clusters,
                2 * tier.clusters.context("missing cluster count")?
            );
            assert!(tier.triangles <= previous);
            previous = tier.triangles;
        }
        assert!(previous < 128);
        assert_eq!(
            session.baked[0]
                .external
                .iter()
                .map(|l| l.indices.clone())
                .collect::<Vec<_>>(),
            baseline
        );
        let exact = session.stage(
            1,
            Cut {
                extent_px: 512.,
                budget_px: 0.,
                ordinal: Some(0),
            },
            None,
        )?;
        assert_eq!(exact.info.triangles, 256);
        Ok(())
    }

    #[test]
    fn large_common_translation_preserves_geometry_and_sampling() -> Result<()> {
        let mut asset = panel();
        // Keep relative separation in local coordinates so it is still
        // representable in the authored f32 stream.
        asset.instances[1].transform = TRANSFORM;
        asset.instances[1].transform[0][0] = 2.0;
        let mut translated = serde_json::from_slice::<Asset>(&serde_json::to_vec(&asset)?)?;
        for instance in &mut translated.instances {
            instance.transform[3][0] = 2.0_f32.powi(80);
        }
        let mut reference = LodSession::from_asset(asset)?;
        let mut shifted = LodSession::from_asset(translated)?;
        let config = reference.default_config();
        reference.bake(config.clone())?;
        shifted.bake(config)?;
        let cut = Cut {
            extent_px: 512.,
            budget_px: 0.,
            ordinal: None,
        };
        let original = reference.stage(0, cut, None)?;
        let moved = shifted.stage(0, cut, None)?;
        assert_eq!(moved.vertices, original.vertices);
        assert_eq!(moved.groups, original.groups);
        let reduced = shifted.stage(1, cut, NonZeroU32::new(1024))?;
        assert!(
            reduced
                .info
                .sampled_max_m
                .context("sampled translated surface")?
                < 1e-9
        );
        Ok(())
    }

    #[test]
    fn rejects_bad_indices_and_mixed_reference_provenance() -> Result<()> {
        let mut asset = panel();
        asset.meshes[0].indices[0] = u32::MAX;
        assert!(LodSession::open(&serde_json::to_vec(&asset)?).is_err());
        let mut asset = panel();
        asset.external_backend = Some("missing".to_owned());
        assert!(LodSession::open(&serde_json::to_vec(&asset)?).is_err());
        Ok(())
    }
}
