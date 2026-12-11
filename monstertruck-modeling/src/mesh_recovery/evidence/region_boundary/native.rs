//! Native shared edges and provisional kernel faces. The source contact
//! graph supplies topological identity; geometry is never independently
//! rebuilt by each incident face. Periodic-domain cuts are separate from
//! the geometric consistency of the native edge and surface carriers.

use super::super::super::{planar_domain, sample_fit::normal_basis};
use super::{
    MeshEvidence, RegionBoundaryIndex, SharedAnalyticTrim, SharedTrimGeometry, SharedTrimGraph,
    SurfaceCarrier, SurfaceRegionPartition,
    reconcile::{ReconciliationOptions, reconcile_point},
    trim::SectionBranch,
    trim_locus::NativeSourceLocus,
};
use crate::{
    Curve, Edge, Face, IncludeCurve, InnerSpace, Invertible, Line, Matrix4, ParametricSurface,
    ParametricSurface3D, Plane, Point3, Processor, RevolutionSurface, Sphere, Surface,
    ToSameGeometry, Torus, TrimmedCurve, UnitCircle, Vector3, Vertex, Wire, builder,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::{PI, TAU},
};

mod band;
mod hybrid;
mod planar_repair;
mod sphere_chart;
pub use hybrid::{
    HybridConnectorOptions, HybridConnectorRecovery, HybridConnectorRelease, HybridCrossingWitness,
    HybridPatchEvidence, HybridPlanarSimplification, HybridPolygonFaces, HybridRecovery,
    HybridRecoveryError, HybridRefinementOptions, HybridRefinementSeed, HybridSupportSearchOptions,
    HybridSupportSearchRecovery, PatchSupportConflict, PatchSupportLocus, RefinedHybridRecovery,
};

/// Numerical and displacement policies for native trim vertex reconciliation.
#[derive(Clone, Copy, Debug)]
pub struct NativeTrimOptions {
    /// Maximum additional displacement from the supplied source position table.
    pub max_vertex_displacement: f64,
    /// Residual for all incident analytic constraints at a shared junction.
    pub intersection_tolerance: f64,
    /// Rank resolution of the local normalized constraint system.
    pub angular_resolution: f64,
}

/// Failure of one native construction, not a reason to discard all other
/// independently valid source-backed faces or trim geometries.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum NativeTrimError {
    /// Input membership or source references are invalid.
    #[error("inconsistent native trim source references")]
    InvalidSource,
    /// A trim has no accepted analytic curve.
    #[error("unresolved trim")]
    UnresolvedTrim,
    /// A shared vertex cannot satisfy all incident curve/surface constraints.
    #[error("unresolved shared vertex {0}")]
    UnresolvedVertex(usize),
    /// A curve cannot be represented with consistent native endpoints.
    #[error("native edge geometry inconsistent")]
    EdgeGeometry,
    /// An actual native edge exceeds or cannot prove the declared finite source-locus allowance.
    #[error("native edge exceeds finite source-locus allowance")]
    SourceLocus,
    /// An original source vertex is provably outside all finite faces by the declared allowance.
    #[error("source vertex {0} outside finite native face domain")]
    SourceDomainCoverage(usize),
    /// The region has ambiguous or invalid source boundary sectors.
    #[error("invalid region boundary")]
    InvalidBoundary,
    /// A fitted carrier has no regular native chart in the observed domain.
    #[error("unsupported or singular native carrier")]
    UnsupportedCarrier,
    /// Kernel topology construction rejected the oriented shared wires.
    #[error("invalid native face topology")]
    FaceTopology,
    /// A native planar trim crosses or exactly overlaps another trim.
    #[error("intersecting planar native trim domain")]
    PlanarTrimIntersection,
    /// Shared trims cross on a locally injective revolution chart.
    #[error("crossing shared trim on linear revolution")]
    RevolutionTrimCrossing,
    /// Native curve containment or endpoint consistency failed.
    #[error("native face geometry inconsistent")]
    FaceGeometry,
}

/// A native toroidal chart proof could not certify a particular condition.
///
/// Edge references are (shared trim ID, native edge ordinal) at planning
/// time. An unproven pair is not an assertion of a transverse crossing.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NativeChartObstacle {
    /// A complete curve span could not be placed in a regular local chart.
    Span((usize, usize)),
    /// The variable rim was not proved disjoint from its reference ring.
    RingContact((usize, usize)),
    /// Continuous disjointness of two rim edge intervals was unproven.
    RimPair([(usize, usize); 2]),
    /// The required winding or junction continuity could not be established.
    Winding,
    /// No pair of unique isoparametric cut coordinates was proved.
    CutSelection,
    /// The chart does not certify source support coverage and orientation.
    Coverage,
    /// Native shared cuts or seams could not be constructed.
    SeamConstruction,
    /// Invalid or unsupported chart evidence.
    Invalid,
}

impl NativeChartObstacle {
    /// Native intervals implicated by a localized proof obstruction.
    #[must_use = "the implicated edges identify candidate local repairs"]
    pub const fn edges(self) -> Option<[(usize, usize); 2]> {
        match self {
            Self::Span(edge) | Self::RingContact(edge) => Some([edge, edge]),
            Self::RimPair(edges) => Some(edges),
            _ => None,
        }
    }
}

/// Local witness for a native face construction failure.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NativeFaceObstacle {
    /// Multiple selected source sectors meet at this original vertex.
    PinchedVertex(usize),
    /// Original source vertex excluded from every finite native face.
    MissingSourceVertex(usize),
    /// A shared native interval fails endpoint or carrier consistency.
    SharedEdge {
        /// Shared trim identifier in this native graph.
        trim: usize,
        /// Native edge ordinal within the trim.
        ordinal: usize,
        /// Whether its geometric endpoints agree with its topological vertices.
        endpoints_consistent: bool,
        /// Whether the native surface includes the actual edge curve.
        on_carrier: bool,
    },
}

/// One native candidate with original region identity and periodic-domain evidence.
#[derive(Debug)]
pub struct NativeRegionFace {
    /// Original selected region ID.
    pub region: usize,
    /// Kernel-native face using the shared trim edges.
    pub faces: Result<Vec<Face>, NativeTrimError>,
    /// A boundary-free domain, noncontractible loop, pole or ambiguous
    /// outer/inner loop ordering requires an explicit chart decomposition.
    pub requires_chart_cut: bool,
    /// Localized proof obstacles from the attempted chart decomposition.
    pub chart_obstacles: Vec<NativeChartObstacle>,
    /// Local source/edge witnesses for unsuccessful face construction.
    pub face_obstacles: Vec<NativeFaceObstacle>,
    /// Number of applied internal chart seam sequences.
    pub chart_seams: usize,
}

/// Native graph constructed once from the reconciled global trim graph.
#[derive(Debug)]
pub struct NativeTrimGraph {
    /// Native vertices at original source junction IDs; unused or unresolved
    /// source samples have no native vertex.
    pub vertices: Vec<Option<Vertex>>,
    /// Each shared trim owns one ordered native edge sequence, split only
    /// where topology needs distinct endpoints or an arc exceeds a half turn.
    pub trims: Vec<Result<Vec<Edge>, NativeTrimError>>,
    /// Every original active region, with local failures preserved.
    pub regions: Vec<NativeRegionFace>,
    /// Maximum additional displacement introduced at native junctions.
    pub max_vertex_displacement: f64,
}

/// A witnessed pair of intersecting native edge intervals in a planar region.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PlanarTrimIntersection {
    /// Region in the current partition.
    pub region: usize,
    /// Two (shared trim ID, native edge ordinal) references.
    pub edges: [(usize, usize); 2],
}

impl NativeTrimGraph {
    /// Identify native edge pairs responsible for previously rejected
    /// planar domains. The same positive intersection evidence as face assembly
    /// is used; absence of a witness is not a simplicity certificate.
    /// # Errors
    /// The supplied source graph and partition must describe this native graph.
    #[must_use = "intersection pairs identify the offending shared native intervals"]
    pub fn planar_intersections(
        &self,
        partition: &SurfaceRegionPartition,
        graph: &SharedTrimGraph,
        tolerance: f64,
    ) -> Result<Vec<PlanarTrimIntersection>, NativeTrimError> {
        if self.trims.len() != graph.trims.len() || !tolerance.is_finite() || tolerance <= 0.0 {
            return Err(NativeTrimError::InvalidSource);
        }
        let failed = self
            .regions
            .iter()
            .filter_map(|r| {
                matches!(r.faces, Err(NativeTrimError::PlanarTrimIntersection)).then_some(r.region)
            })
            .collect::<std::collections::BTreeSet<_>>();
        if failed.is_empty() {
            return Ok(Vec::new());
        }
        let mut crossings = Vec::new();
        for region in &graph.regions {
            if !failed.contains(&region.region) {
                continue;
            }
            let Some(Some(SurfaceCarrier::Plane { origin, normal })) =
                partition.carriers.get(region.region)
            else {
                return Err(NativeTrimError::InvalidSource);
            };
            let boundary = region
                .boundary
                .as_ref()
                .map_err(|_| NativeTrimError::InvalidBoundary)?;
            let mut references = Vec::new();
            for reference in boundary.loops.iter().flatten() {
                let edges = self
                    .trims
                    .get(reference.trim)
                    .ok_or(NativeTrimError::InvalidSource)?
                    .as_ref()
                    .map_err(|&error| error)?;
                references.extend(
                    edges
                        .iter()
                        .enumerate()
                        .map(|(ordinal, edge)| ((reference.trim, ordinal), edge)),
                );
            }
            let indexed = references
                .iter()
                .enumerate()
                .map(|(i, (_, edge))| (i, *edge))
                .collect::<Vec<_>>();
            for [a, b] in
                planar_domain::planar_intersection_pairs(&indexed, *origin, *normal, tolerance)
            {
                crossings.push(PlanarTrimIntersection {
                    region: region.region,
                    edges: [references[a].0, references[b].0],
                });
            }
        }
        Ok(crossings)
    }
}

#[derive(Clone, Copy)]
struct TrimInterval {
    endpoints: [usize; 2],
    sweep: f64,
}

impl RegionBoundaryIndex<'_> {
    /// Construct native edges and provisional faces from the shared source
    /// graph. This is not a shell-level or periodic chart-domain certificate.
    ///
    /// # Errors
    /// Invalid budgets, position count or partition membership return an error.
    /// Local geometric or topological failures are retained in the result.
    pub fn construct_native_trims(
        &self,
        partition: &SurfaceRegionPartition,
        graph: &SharedTrimGraph,
        positions: &[Point3],
        options: NativeTrimOptions,
    ) -> Result<NativeTrimGraph, NativeTrimError> {
        if positions.len() != self.evidence.source.positions.len()
            || partition.region_by_support.len() != self.evidence.planar_supports.len()
            || !options.max_vertex_displacement.is_finite()
            || options.max_vertex_displacement <= 0.0
            || !options.intersection_tolerance.is_finite()
            || options.intersection_tolerance <= 0.0
            || !options.angular_resolution.is_finite()
            || options.angular_resolution <= 0.0
        {
            return Err(NativeTrimError::InvalidSource);
        }
        let intervals = graph
            .trims
            .iter()
            .map(|trim| trim_intervals(trim, positions))
            .collect::<Vec<_>>();
        let NativeEdges {
            vertices,
            mut trims,
        } = native_vertices_and_trims(
            partition,
            graph,
            positions,
            &intervals,
            options,
            graph.source_chord_budget.map(|budget| NativeSourceLocus {
                source: &self.evidence.source.positions,
                fitted: positions,
                budget,
            }),
        )?;
        let max_vertex_displacement = vertices
            .iter()
            .zip(positions)
            .filter_map(|(vertex, &source)| {
                vertex.as_ref().map(|v| (v.point() - source).magnitude())
            })
            .fold(0.0_f64, f64::max);
        let RegionAssembly { regions, .. } = RegionAssemblyInput {
            evidence: self.evidence,
            partition,
            graph,
            positions,
            options,
            approximated: &std::collections::BTreeSet::new(),
            lifted_deviations: &[],
        }
        .assemble(&mut trims)?;
        Ok(NativeTrimGraph {
            vertices,
            trims,
            regions,
            max_vertex_displacement,
        })
    }
}

struct RegionAssemblyInput<'a> {
    evidence: &'a MeshEvidence,
    partition: &'a SurfaceRegionPartition,
    graph: &'a SharedTrimGraph,
    positions: &'a [Point3],
    options: NativeTrimOptions,
    approximated: &'a std::collections::BTreeSet<usize>,
    lifted_deviations: &'a [Option<f64>],
}

// Source trim ID and native interval ordinal, before any chart subdivision.
type RevolutionCrossing = [(usize, usize); 2];

struct RegionAssembly {
    regions: Vec<NativeRegionFace>,
    revolution_crossings: Vec<RevolutionCrossing>,
}

#[derive(Clone, Copy)]
struct ChartSelection {
    carrier: SurfaceCarrier,
    compact_sphere: bool,
}

impl RegionAssemblyInput<'_> {
    fn reject_revolution_crossings(
        &self,
        trims: &mut [Result<Vec<Edge>, NativeTrimError>],
    ) -> Vec<RevolutionCrossing> {
        let mut rejected = BTreeSet::new();
        let mut crossings = BTreeSet::new();
        for region in &self.graph.regions {
            if self.approximated.contains(&region.region) {
                continue;
            }
            let Some(SurfaceCarrier::LinearRevolution { origin, axis, .. }) = self
                .partition
                .carriers
                .get(region.region)
                .copied()
                .flatten()
            else {
                continue;
            };
            let Ok(boundary) = &region.boundary else {
                continue;
            };
            let edges = boundary
                .loops
                .iter()
                .flatten()
                .flat_map(|reference| {
                    trims
                        .get(reference.trim)
                        .and_then(|t| t.as_ref().ok())
                        .into_iter()
                        .flatten()
                        .enumerate()
                        .map(move |(ordinal, edge)| ((reference.trim, ordinal), edge))
                })
                .collect::<Vec<_>>();
            let indexed = edges
                .iter()
                .enumerate()
                .map(|(index, (_, edge))| (index, *edge))
                .collect::<Vec<_>>();
            for pair in planar_domain::revolution_crossing_pairs(
                &indexed,
                origin,
                axis,
                self.options.intersection_tolerance,
            ) {
                let mut witness = pair.map(|index| edges[index].0);
                witness.sort_unstable();
                rejected.extend(witness.map(|(trim, _)| trim));
                crossings.insert(witness);
            }
        }
        for id in rejected {
            trims[id] = Err(NativeTrimError::RevolutionTrimCrossing);
        }
        crossings.into_iter().collect()
    }

    fn chart_carriers(
        &self,
        trims: &[Result<Vec<Edge>, NativeTrimError>],
        groups: &[Vec<usize>],
    ) -> Vec<Option<ChartSelection>> {
        // Select chart axes before modifying any shared trim. Face assembly
        // must use exactly the chart that planned the native seam cuts.
        self.graph
            .regions
            .iter()
            .map(|region| {
                if self.approximated.contains(&region.region) {
                    return None;
                }
                let carrier = self
                    .partition
                    .carriers
                    .get(region.region)
                    .copied()
                    .flatten()?;
                let supports = groups.get(region.region)?;
                let boundary = region.boundary.as_ref().ok()?;
                Some(chart_carrier(
                    carrier,
                    boundary,
                    ChartTrimEvidence {
                        graph: self.graph,
                        native: trims,
                    },
                    self.evidence,
                    supports,
                    self.positions,
                    self.options,
                ))
            })
            .collect()
    }

    fn plan_region(
        &self,
        region: &super::RegionTrimBoundary,
        selection: ChartSelection,
        supports: &[usize],
        trims: &mut [Result<Vec<Edge>, NativeTrimError>],
        obstacles: &mut Vec<NativeChartObstacle>,
    ) -> Option<(ChartSelection, band::BandPlan)> {
        let carrier = selection.carrier;
        let boundary = region.boundary.as_ref().ok()?;
        if !boundary.pinched_vertices.is_empty() {
            return None;
        }
        let mut plan = |carrier, obstacles: &mut Vec<NativeChartObstacle>| {
            let (surface, outward) = native_surface(
                carrier,
                self.evidence,
                supports,
                self.positions,
                self.options,
            )
            .ok()?;
            band::BandContext {
                carrier,
                surface: &surface,
                outward,
                evidence: self.evidence,
                supports,
                positions: self.positions,
                graph: self.graph,
                lifted_deviations: self.lifted_deviations,
                options: self.options,
            }
            .plan(boundary, trims, obstacles)
        };
        if let Some(result) = plan(carrier, obstacles) {
            return Some((selection, result));
        }
        // A certified compact spherical chart needs no artificial pole or
        // seam. Retrying it as a cap can subdivide otherwise valid shared
        // native edges and replace a single regular face by two chart faces.
        if selection.compact_sphere {
            return None;
        }
        let SurfaceCarrier::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            profile_radius,
        } = carrier
        else {
            return None;
        };
        if radial_center.abs() > crate::KERNEL_EPSILON {
            return None;
        }
        let alternate = sphere_chart::rim_axis(
            axial_center,
            boundary,
            self.graph,
            &self.evidence.source.positions,
        )?;
        if axis.cross(alternate).magnitude() <= self.options.angular_resolution {
            return None;
        }
        let candidate = SurfaceCarrier::CircularRevolution {
            axial_center,
            axis: alternate,
            radial_center: 0.0,
            profile_radius,
        };
        // Failure must not install a different chart for provisional face
        // assembly. Only a completed cap plan can replace the original axis.
        plan(candidate, obstacles).map(|result| {
            (
                ChartSelection {
                    carrier: candidate,
                    ..selection
                },
                result,
            )
        })
    }

    fn assemble(
        &self,
        trims: &mut [Result<Vec<Edge>, NativeTrimError>],
    ) -> Result<RegionAssembly, NativeTrimError> {
        let mut groups = vec![Vec::new(); self.partition.carriers.len()];
        for (id, &region) in self.partition.region_by_support.iter().enumerate() {
            groups
                .get_mut(region)
                .ok_or(NativeTrimError::InvalidSource)?
                .push(id);
        }
        let revolution_crossings = self.reject_revolution_crossings(trims);
        let mut carriers = self.chart_carriers(trims, &groups);
        let plans = self
            .graph
            .regions
            .iter()
            .zip(&mut carriers)
            .map(|(region, carrier)| {
                let mut obstacles = Vec::new();
                let plan = (|| {
                    if self.approximated.contains(&region.region) {
                        return None;
                    }
                    let (selected_chart, plan) = self.plan_region(
                        region,
                        (*carrier)?,
                        groups.get(region.region)?,
                        trims,
                        &mut obstacles,
                    )?;
                    *carrier = Some(selected_chart);
                    Some(plan)
                })();
                (plan, obstacles)
            })
            .collect::<Vec<_>>();
        let assembly = FaceAssembly {
            evidence: self.evidence,
            graph: self.graph,
            lifted_deviations: self.lifted_deviations,
            positions: self.positions,
            options: self.options,
            trims,
            groups: &groups,
        };
        let regions = self
            .graph
            .regions
            .iter()
            .zip(plans)
            .zip(carriers)
            .filter(|((region, _), _)| !self.approximated.contains(&region.region))
            .map(|((region, (plan, obstacles)), carrier)| {
                assembly.region(
                    region,
                    carrier.map(|selection| selection.carrier),
                    plan.as_ref(),
                    obstacles,
                )
            })
            .collect();
        Ok(RegionAssembly {
            regions,
            revolution_crossings,
        })
    }
}

struct FaceAssembly<'a> {
    evidence: &'a MeshEvidence,
    graph: &'a SharedTrimGraph,
    lifted_deviations: &'a [Option<f64>],
    positions: &'a [Point3],
    options: NativeTrimOptions,
    trims: &'a [Result<Vec<Edge>, NativeTrimError>],
    groups: &'a [Vec<usize>],
}
struct RegionWires {
    wires: Vec<Wire>,
    areas: Vec<f64>,
    unresolved_chart: bool,
}

impl FaceAssembly<'_> {
    fn region_wires(
        &self,
        boundary: &super::RegionTrimLoops,
        carrier: SurfaceCarrier,
        outward: bool,
    ) -> Result<RegionWires, NativeTrimError> {
        let mut unresolved_chart = false;
        let mut wires = Vec::new();
        let mut areas = Vec::new();
        for cycle in &boundary.loops {
            let mut edges = Vec::new();
            let mut source = Vec::new();
            for reference in cycle {
                let trim = self
                    .graph
                    .trims
                    .get(reference.trim)
                    .ok_or(NativeTrimError::InvalidSource)?;
                let native = self
                    .trims
                    .get(reference.trim)
                    .ok_or(NativeTrimError::InvalidSource)?
                    .as_ref()
                    .map_err(|&error| error)?;
                if reference.reversed {
                    edges.extend(native.iter().rev().map(Edge::inverse));
                    source.extend(trim.source_edges.iter().rev().map(|e| e.vertices[1]));
                } else {
                    edges.extend(native.iter().cloned());
                    source.extend(trim.source_edges.iter().map(|e| e.vertices[0]));
                }
            }
            let area = chart_loop_area(
                carrier,
                self.positions,
                &source,
                self.options.angular_resolution,
            );
            unresolved_chart |= area.is_none();
            areas.push(area.unwrap_or(0.0) * if outward { 1.0 } else { -1.0 });
            wires.push(Wire::from(edges));
        }
        if let SurfaceCarrier::Plane { origin, normal } = carrier
            && planar_domain::has_intersection(
                &wires,
                origin,
                normal,
                self.options.intersection_tolerance,
            )
        {
            return Err(NativeTrimError::PlanarTrimIntersection);
        }
        Ok(RegionWires {
            wires,
            areas,
            unresolved_chart,
        })
    }

    // A band may fail on an internal seam rather than a shared trim. In
    // that case this list is empty; it is not a proof of valid geometry.
    fn inconsistent_shared_edges(
        &self,
        boundary: &super::RegionTrimLoops,
        surface: &Surface,
    ) -> Vec<NativeFaceObstacle> {
        let ids = boundary
            .loops
            .iter()
            .flatten()
            .map(|reference| reference.trim)
            .collect::<BTreeSet<_>>();
        let mut obstacles = Vec::new();
        for trim in ids {
            let Some(edges) = self.trims.get(trim).and_then(|edges| edges.as_ref().ok()) else {
                continue;
            };
            for (ordinal, edge) in edges.iter().enumerate() {
                let endpoints_consistent = edge.is_geometric_consistent();
                let on_carrier = surface.include(&edge.curve());
                if !endpoints_consistent || !on_carrier {
                    obstacles.push(NativeFaceObstacle::SharedEdge {
                        trim,
                        ordinal,
                        endpoints_consistent,
                        on_carrier,
                    });
                }
            }
        }
        obstacles
    }

    fn check_boundary_pinches(
        boundary: &super::RegionTrimLoops,
        obstacles: &mut Vec<NativeFaceObstacle>,
    ) -> Result<(), NativeTrimError> {
        if boundary.pinched_vertices.is_empty() {
            return Ok(());
        }
        obstacles.extend(
            boundary
                .pinched_vertices
                .iter()
                .copied()
                .map(NativeFaceObstacle::PinchedVertex),
        );
        Err(NativeTrimError::InvalidBoundary)
    }

    fn region(
        &self,
        region: &super::RegionTrimBoundary,
        carrier: Option<SurfaceCarrier>,
        plan: Option<&band::BandPlan>,
        chart_obstacles: Vec<NativeChartObstacle>,
    ) -> NativeRegionFace {
        let mut requires_chart_cut = false;
        let mut chart_seams = 0;
        let mut face_obstacles = Vec::new();
        let faces = (|| {
            let boundary = region
                .boundary
                .as_ref()
                .map_err(|_| NativeTrimError::InvalidBoundary)?;
            let carrier = carrier.ok_or(NativeTrimError::InvalidSource)?;
            Self::check_boundary_pinches(boundary, &mut face_obstacles)?;
            let supports = self
                .groups
                .get(region.region)
                .ok_or(NativeTrimError::InvalidSource)?;
            let (surface, outward) = native_surface(
                carrier,
                self.evidence,
                supports,
                self.positions,
                self.options,
            )?;
            let context = band::BandContext {
                carrier,
                surface: &surface,
                outward,
                evidence: self.evidence,
                supports,
                positions: self.positions,
                graph: self.graph,
                lifted_deviations: self.lifted_deviations,
                options: self.options,
            };
            if boundary.loops.is_empty()
                && let Some(faces) = context.closed_torus()
            {
                chart_seams = 8;
                return Ok(faces);
            }
            let RegionWires {
                mut wires,
                areas,
                unresolved_chart,
            } = self.region_wires(boundary, carrier, outward)?;
            requires_chart_cut |= unresolved_chart;
            if let Some(plan) = plan {
                let faces = plan.faces(&wires, &surface).inspect_err(|&error| {
                    if error == NativeTrimError::FaceGeometry {
                        face_obstacles = self.inconsistent_shared_edges(boundary, &surface);
                    }
                })?;
                requires_chart_cut = false;
                chart_seams = 2;
                return validate_source_domain(&context, faces, &mut face_obstacles);
            }
            let outer = areas
                .iter()
                .enumerate()
                .filter(|(_, area)| **area > 0.0)
                .map(|(id, _)| id)
                .collect::<Vec<_>>();
            requires_chart_cut |= outer.len() != 1;
            if let [id] = outer.as_slice() {
                wires.swap(0, *id);
            }
            let face =
                Face::new(wires, surface.clone()).map_err(|_| NativeTrimError::FaceTopology)?;
            if !face.is_geometric_consistent() {
                face_obstacles = self.inconsistent_shared_edges(boundary, &face.surface());
                return Err(NativeTrimError::FaceGeometry);
            }
            if requires_chart_cut {
                Ok(vec![face])
            } else {
                validate_source_domain(&context, vec![face], &mut face_obstacles)
            }
        })();
        NativeRegionFace {
            region: region.region,
            faces,
            requires_chart_cut,
            chart_obstacles: if requires_chart_cut {
                chart_obstacles
            } else {
                Vec::new()
            },
            face_obstacles,
            chart_seams,
        }
    }
}

fn validate_source_domain(
    context: &band::BandContext<'_>,
    faces: Vec<Face>,
    obstacles: &mut Vec<NativeFaceObstacle>,
) -> Result<Vec<Face>, NativeTrimError> {
    if let Some(vertex) = context
        .graph
        .source_chord_budget
        .and_then(|budget| band::missing_source_vertex(context, &faces, budget))
    {
        obstacles.push(NativeFaceObstacle::MissingSourceVertex(vertex));
        return Err(NativeTrimError::SourceDomainCoverage(vertex));
    }
    Ok(faces)
}

fn trim_intervals(
    trim: &SharedAnalyticTrim,
    points: &[Point3],
) -> Result<Vec<TrimInterval>, NativeTrimError> {
    let start = trim
        .source_edges
        .first()
        .ok_or(NativeTrimError::InvalidSource)?
        .vertices[0];
    let end = trim
        .source_edges
        .last()
        .ok_or(NativeTrimError::InvalidSource)?
        .vertices[1];
    match trim.geometry {
        SharedTrimGeometry::Unresolved => Err(NativeTrimError::UnresolvedTrim),
        SharedTrimGeometry::Line(_) => {
            if start == end {
                return Err(NativeTrimError::EdgeGeometry);
            }
            Ok(vec![TrimInterval {
                endpoints: [start, end],
                sweep: 0.0,
            }])
        }
        SharedTrimGeometry::Conic(conic) => {
            angular_intervals(trim, points, start, conic.signed_sweep_radians, |a, b| {
                conic.angular_step(a, b)
            })
        }
        SharedTrimGeometry::ToroidalSection(section) => {
            angular_intervals(trim, points, start, section.signed_sweep_radians, |a, b| {
                section.angular_step(a, b)
            })
        }
        SharedTrimGeometry::LinearSection(section) => {
            angular_intervals(trim, points, start, section.signed_sweep_radians, |a, b| {
                section.angular_step(a, b)
            })
        }
        SharedTrimGeometry::Circle(circle) => {
            let mut result = Vec::new();
            let mut first = start;
            let mut previous = start;
            let mut sweep = 0.0;
            for edge in &trim.source_edges {
                let [a, b] = edge.vertices;
                if a != previous {
                    return Err(NativeTrimError::InvalidSource);
                }
                let left = *points.get(a).ok_or(NativeTrimError::InvalidSource)? - circle.center;
                let right = *points.get(b).ok_or(NativeTrimError::InvalidSource)? - circle.center;
                let u = left - circle.normal * left.dot(circle.normal);
                let v = right - circle.normal * right.dot(circle.normal);
                let step = circle.normal.dot(u.cross(v)).atan2(u.dot(v));
                if step * circle.signed_sweep_radians <= 0.0 {
                    return Err(NativeTrimError::EdgeGeometry);
                }
                if (sweep + step).abs() > PI && first != a {
                    result.push(TrimInterval {
                        endpoints: [first, a],
                        sweep,
                    });
                    first = a;
                    sweep = 0.0;
                }
                sweep += step;
                previous = b;
            }
            if first == end {
                return Err(NativeTrimError::EdgeGeometry);
            }
            result.push(TrimInterval {
                endpoints: [first, end],
                sweep,
            });
            Ok(result)
        }
    }
}

fn angular_intervals(
    trim: &SharedAnalyticTrim,
    points: &[Point3],
    start: usize,
    signed_sweep: f64,
    angular_step: impl Fn(Point3, Point3) -> Option<f64>,
) -> Result<Vec<TrimInterval>, NativeTrimError> {
    let mut result = Vec::with_capacity(trim.source_edges.len());
    let mut previous = start;
    for edge in &trim.source_edges {
        let [a, b] = edge.vertices;
        if a != previous {
            return Err(NativeTrimError::InvalidSource);
        }
        let sweep = angular_step(
            *points.get(a).ok_or(NativeTrimError::InvalidSource)?,
            *points.get(b).ok_or(NativeTrimError::InvalidSource)?,
        )
        .ok_or(NativeTrimError::EdgeGeometry)?;
        if sweep * signed_sweep <= 0.0 {
            return Err(NativeTrimError::EdgeGeometry);
        }
        result.push(TrimInterval {
            endpoints: [a, b],
            sweep,
        });
        previous = b;
    }
    Ok(result)
}

fn geometry_constraints(trim: &SharedAnalyticTrim) -> Vec<SurfaceCarrier> {
    match trim.geometry {
        SharedTrimGeometry::Line(line) => <[Vector3; 2]>::from(normal_basis(line.direction))
            .into_iter()
            .map(|normal| SurfaceCarrier::Plane {
                origin: line.endpoints[0],
                normal,
            })
            .collect(),
        SharedTrimGeometry::Circle(circle) => vec![
            SurfaceCarrier::Plane {
                origin: circle.center,
                normal: circle.normal,
            },
            SurfaceCarrier::CircularRevolution {
                axial_center: circle.center,
                axis: circle.normal,
                radial_center: 0.0,
                profile_radius: circle.radius,
            },
        ],
        // A derived bisector plane resolves the branch where the two
        // cylinder gradients become parallel at their intersection.
        SharedTrimGeometry::Conic(conic) => conic.auxiliary_plane().into_iter().collect(),
        SharedTrimGeometry::ToroidalSection(_)
        | SharedTrimGeometry::LinearSection(_)
        | SharedTrimGeometry::Unresolved => Vec::new(),
    }
}

struct NativeEdges {
    vertices: Vec<Option<Vertex>>,
    trims: Vec<Result<Vec<Edge>, NativeTrimError>>,
}

fn native_vertices_and_trims(
    partition: &SurfaceRegionPartition,
    graph: &SharedTrimGraph,
    positions: &[Point3],
    intervals: &[Result<Vec<TrimInterval>, NativeTrimError>],
    options: NativeTrimOptions,
    locus: Option<NativeSourceLocus<'_>>,
) -> Result<NativeEdges, NativeTrimError> {
    let mut constraints = vec![Vec::new(); positions.len()];
    let mut sections = BTreeMap::<usize, Vec<SectionBranch>>::new();
    for (trim, intervals) in graph.trims.iter().zip(intervals) {
        let Ok(intervals) = intervals else {
            continue;
        };
        let mut carriers = geometry_constraints(trim);
        for id in std::iter::once(trim.regions.0).chain(trim.regions.1) {
            carriers.push(
                partition
                    .carriers
                    .get(id)
                    .copied()
                    .flatten()
                    .ok_or(NativeTrimError::InvalidSource)?,
            );
        }
        let ids = intervals
            .iter()
            .flat_map(|i| i.endpoints)
            .collect::<std::collections::BTreeSet<_>>();
        for id in ids {
            constraints
                .get_mut(id)
                .ok_or(NativeTrimError::InvalidSource)?
                .extend(carriers.iter().copied());
            if let Some(section) = trim.geometry.section() {
                sections.entry(id).or_default().push(section);
            }
        }
    }
    let mut alternatives = BTreeMap::new();
    let mut vertices = positions
        .iter()
        .zip(constraints)
        .enumerate()
        .map(|(id, (&source, carriers))| {
            if carriers.is_empty() {
                return None;
            }
            let (initial, candidates) = junction_candidates(
                source,
                &carriers,
                sections.get(&id).map_or(&[], Vec::as_slice),
                options,
            );
            if !candidates.is_empty() {
                alternatives.insert(id, candidates);
            }
            initial.map(builder::vertex)
        })
        .collect::<Vec<_>>();
    let mut trims = graph
        .trims
        .iter()
        .zip(intervals)
        .map(|(trim, intervals)| build_trim(trim, intervals, &vertices, options, locus))
        .collect::<Vec<_>>();
    refine_native_junctions(
        graph,
        intervals,
        &mut vertices,
        &mut trims,
        alternatives,
        options,
        locus,
    );
    Ok(NativeEdges { vertices, trims })
}

fn build_trim(
    trim: &SharedAnalyticTrim,
    intervals: &Result<Vec<TrimInterval>, NativeTrimError>,
    vertices: &[Option<Vertex>],
    options: NativeTrimOptions,
    locus: Option<NativeSourceLocus<'_>>,
) -> Result<Vec<Edge>, NativeTrimError> {
    let mut remaining = trim.source_edges.as_slice();
    intervals
        .as_ref()
        .map_err(|&error| error)?
        .iter()
        .map(|&interval| {
            let native = native_edge(trim, interval, vertices, options)?;
            if let Some(locus) = locus {
                if remaining
                    .first()
                    .is_none_or(|edge| edge.vertices[0] != interval.endpoints[0])
                {
                    return Err(NativeTrimError::InvalidSource);
                }
                let end = remaining
                    .iter()
                    .position(|edge| edge.vertices[1] == interval.endpoints[1])
                    .ok_or(NativeTrimError::InvalidSource)?
                    + 1;
                let (path, rest) = remaining.split_at(end);
                if !locus.contains(trim.geometry, &native, path) {
                    return Err(NativeTrimError::SourceLocus);
                }
                remaining = rest;
            }
            Ok(native)
        })
        .collect::<Result<Vec<_>, _>>()
        .and_then(|edges| {
            if locus.is_some() && !remaining.is_empty() {
                Err(NativeTrimError::InvalidSource)
            } else {
                Ok(edges)
            }
        })
}

// Test candidate vertex changes transactionally against every incident
// trim. An improvement to one intersection must not invalidate a
// previously constructed line, circular arc, conic or section.
fn refine_native_junctions(
    graph: &SharedTrimGraph,
    intervals: &[Result<Vec<TrimInterval>, NativeTrimError>],
    vertices: &mut [Option<Vertex>],
    trims: &mut [Result<Vec<Edge>, NativeTrimError>],
    alternatives: BTreeMap<usize, Vec<Point3>>,
    options: NativeTrimOptions,
    locus: Option<NativeSourceLocus<'_>>,
) {
    if alternatives.is_empty() {
        return;
    }
    let mut incidence = alternatives
        .keys()
        .map(|&id| (id, Vec::new()))
        .collect::<BTreeMap<_, _>>();
    for (trim, intervals) in intervals.iter().enumerate() {
        if let Ok(intervals) = intervals {
            for id in intervals.iter().flat_map(|interval| interval.endpoints) {
                if let Some(incident) = incidence.get_mut(&id)
                    && incident.last() != Some(&trim)
                {
                    incident.push(trim);
                }
            }
        }
    }
    for (id, candidates) in alternatives {
        let original = vertices[id].take();
        let incident = &incidence[&id];
        for point in candidates {
            vertices[id] = Some(builder::vertex(point));
            let changed = incident
                .iter()
                .map(|&trim| {
                    (
                        trim,
                        build_trim(
                            &graph.trims[trim],
                            &intervals[trim],
                            vertices,
                            options,
                            locus,
                        ),
                    )
                })
                .collect::<Vec<_>>();
            if changed
                .iter()
                .all(|(id, result)| trims[*id].is_err() || result.is_ok())
            {
                for (id, result) in changed {
                    trims[id] = result;
                }
                break;
            }
            vertices[id] = None;
        }
        if vertices[id].is_none() {
            vertices[id] = original;
        }
    }
}

// A carrier residual by itself does not imply proximity to an
// intersection branch near parallel normals. Use the analytic sections
// as additional point candidates, not as permission to move one side
// independently. Keep the existing solution if no globally compatible
// refinement improves it.
fn junction_candidates(
    source: Point3,
    carriers: &[SurfaceCarrier],
    sections: &[SectionBranch],
    options: NativeTrimOptions,
) -> (Option<Point3>, Vec<Point3>) {
    let reconciliation = ReconciliationOptions {
        max_displacement: options.max_vertex_displacement,
        parallel_angle_tolerance: options.angular_resolution,
        intersection_tolerance: options.intersection_tolerance,
        max_normal_angle: options.angular_resolution * 2.0,
    };
    let initial = reconcile_point(source, carriers, reconciliation);
    if sections.is_empty() {
        return (initial, Vec::new());
    }
    let branch_error = |point: Point3| {
        sections
            .iter()
            .map(|section| {
                section
                    .projected(point)
                    .map_or(f64::INFINITY, |p| (p - point).magnitude())
            })
            .fold(0.0_f64, f64::max)
    };
    let seed = initial.unwrap_or(source);
    let candidates = sections.iter().filter_map(|s| s.projected(seed));
    // Do not perturb a junction whose branch constraints already agree.
    if initial.is_some_and(|p| branch_error(p) <= options.intersection_tolerance) {
        return (initial, Vec::new());
    }
    let mut candidates = candidates
        .filter(|&point| {
            (point - source).magnitude() <= options.max_vertex_displacement
                && carriers.iter().all(|carrier| {
                    carrier
                        .signed_constraint(point)
                        .is_some_and(|(_, error)| error.abs() <= options.intersection_tolerance)
                })
                && initial.is_none_or(|original| branch_error(point) < branch_error(original))
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&a, &b| {
        branch_error(a).total_cmp(&branch_error(b)).then(
            (a - source)
                .magnitude2()
                .total_cmp(&(b - source).magnitude2()),
        )
    });
    (initial, candidates)
}

fn native_edge(
    trim: &SharedAnalyticTrim,
    interval: TrimInterval,
    vertices: &[Option<Vertex>],
    options: NativeTrimOptions,
) -> Result<Edge, NativeTrimError> {
    let [a, b] = interval.endpoints;
    let front = vertices
        .get(a)
        .and_then(Option::as_ref)
        .ok_or(NativeTrimError::UnresolvedVertex(a))?;
    let back = vertices
        .get(b)
        .and_then(Option::as_ref)
        .ok_or(NativeTrimError::UnresolvedVertex(b))?;
    let edge = match trim.geometry {
        SharedTrimGeometry::Line(_) => {
            // Topological identity is not a geometric length proof. A
            // collapsed line has no STEP direction and is not a valid trim.
            let length = (back.point() - front.point()).magnitude();
            if !length.is_finite() || length <= 0.0 {
                return Err(NativeTrimError::EdgeGeometry);
            }
            builder::line(front, back)
        }
        SharedTrimGeometry::Circle(circle) => native_circle_edge(
            front,
            back,
            circle.center,
            circle.normal,
            circle.radius,
            interval.sweep,
            options.intersection_tolerance,
        )?,
        SharedTrimGeometry::Conic(conic) => {
            let curve = conic
                .native_curve(
                    front.point(),
                    back.point(),
                    interval.sweep,
                    options.intersection_tolerance,
                )
                .ok_or(NativeTrimError::EdgeGeometry)?;
            Edge::new(front, back, curve).map_err(|_| NativeTrimError::EdgeGeometry)?
        }
        SharedTrimGeometry::ToroidalSection(section) => {
            let curve = section
                .native_curve(
                    front.point(),
                    back.point(),
                    interval.sweep,
                    options.intersection_tolerance,
                )
                .ok_or(NativeTrimError::EdgeGeometry)?;
            Edge::new(front, back, curve).map_err(|_| NativeTrimError::EdgeGeometry)?
        }
        SharedTrimGeometry::LinearSection(section) => {
            let curve = section
                .native_curve(
                    front.point(),
                    back.point(),
                    interval.sweep,
                    options.intersection_tolerance,
                )
                .ok_or(NativeTrimError::EdgeGeometry)?;
            Edge::new(front, back, curve).map_err(|_| NativeTrimError::EdgeGeometry)?
        }
        SharedTrimGeometry::Unresolved => return Err(NativeTrimError::UnresolvedTrim),
    };
    if !edge.is_geometric_consistent() {
        return Err(NativeTrimError::EdgeGeometry);
    }
    Ok(edge)
}

fn native_circle_edge(
    front: &Vertex,
    back: &Vertex,
    center: Point3,
    normal: Vector3,
    radius: f64,
    sweep: f64,
    tolerance: f64,
) -> Result<Edge, NativeTrimError> {
    let delta = front.point() - center;
    let radial = delta - normal * delta.dot(normal);
    if radial.magnitude() <= 0.0 {
        return Err(NativeTrimError::EdgeGeometry);
    }
    let x = radial.normalize() * radius;
    let axis = normal * sweep.signum();
    let y = axis.cross(x);
    let delta = back.point() - center;
    let angle = delta.dot(y).atan2(delta.dot(x)).rem_euclid(TAU);
    if (angle - sweep.abs()).abs() * radius > tolerance * 4.0 {
        return Err(NativeTrimError::EdgeGeometry);
    }
    let transform = Matrix4::from_cols(
        x.extend(0.0),
        y.extend(0.0),
        axis.extend(0.0),
        center.to_homogeneous(),
    );
    let curve = Processor::with_transform(
        TrimmedCurve::new(UnitCircle::<Point3>::new(), (0.0, angle)),
        transform,
    )
    .to_same_geometry();
    Edge::new(front, back, curve).map_err(|_| NativeTrimError::EdgeGeometry)
}

#[derive(Clone, Copy)]
struct ChartTrimEvidence<'a> {
    graph: &'a SharedTrimGraph,
    native: &'a [Result<Vec<Edge>, NativeTrimError>],
}

// A sphere has no intrinsic axis. Align with a complete circular rim
// only for the cap planner; a general circular arc does not define a
// suitable chart axis for the rest of a patch.
fn chart_carrier(
    carrier: SurfaceCarrier,
    boundary: &super::RegionTrimLoops,
    chart: ChartTrimEvidence<'_>,
    evidence: &MeshEvidence,
    supports: &[usize],
    points: &[Point3],
    options: NativeTrimOptions,
) -> ChartSelection {
    let original = ChartSelection {
        carrier,
        compact_sphere: false,
    };
    let SurfaceCarrier::CircularRevolution {
        axial_center,
        radial_center,
        profile_radius,
        ..
    } = carrier
    else {
        return original;
    };
    if radial_center.abs() > crate::KERNEL_EPSILON {
        return original;
    }
    let (axis, compact_sphere) =
        if let Some(axis) = circular_rim_axis(axial_center, boundary, chart.graph, options) {
            (axis, false)
        } else if let Some(axis) = sphere_chart::compact_axis(
            axial_center,
            boundary,
            chart.native,
            evidence,
            supports,
            points,
            options.intersection_tolerance,
        ) {
            (axis, true)
        } else {
            return original;
        };
    ChartSelection {
        carrier: SurfaceCarrier::CircularRevolution {
            axial_center,
            axis,
            radial_center: 0.0,
            profile_radius,
        },
        compact_sphere,
    }
}

fn circular_rim_axis(
    center: Point3,
    boundary: &super::RegionTrimLoops,
    graph: &SharedTrimGraph,
    options: NativeTrimOptions,
) -> Option<Vector3> {
    let [cycle] = boundary.loops.as_slice() else {
        return None;
    };
    let SharedTrimGeometry::Circle(first) = graph.trims.get(cycle.first()?.trim)?.geometry else {
        return None;
    };
    let tolerance = options.intersection_tolerance;
    if (first.center - center).cross(first.normal).magnitude() > tolerance {
        return None;
    }
    let mut sweep = 0.0;
    for reference in cycle {
        let SharedTrimGeometry::Circle(circle) = graph.trims.get(reference.trim)?.geometry else {
            return None;
        };
        if !super::trim_intersections::same_circle(&first, &circle, tolerance) {
            return None;
        }
        let orientation = if reference.reversed { -1.0 } else { 1.0 };
        sweep = (circle.signed_sweep_radians * orientation)
            .mul_add(first.normal.dot(circle.normal).signum(), sweep);
    }
    ((sweep.abs() - TAU).abs() <= options.angular_resolution).then_some(first.normal)
}

fn native_surface(
    carrier: SurfaceCarrier,
    evidence: &MeshEvidence,
    supports: &[usize],
    points: &[Point3],
    options: NativeTrimOptions,
) -> Result<(Surface, bool), NativeTrimError> {
    let outward = region_outward(carrier, evidence, supports, points)?;
    let (mut surface, probe) = match carrier {
        SurfaceCarrier::Plane { origin, normal } => {
            let (u, v) = normal_basis(normal);
            (
                Surface::Plane(Plane::new(origin, origin + u, origin + v)),
                [0.0, 0.0],
            )
        }
        SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            radius_at_origin,
            slope,
        } => {
            let (lo, hi) = axial_span(evidence, supports, points, origin, axis)?;
            let (u, _) = normal_basis(axis);
            if lo >= hi {
                return Err(NativeTrimError::UnsupportedCarrier);
            }
            let front = linear_profile_point(
                origin,
                axis,
                u,
                radius_at_origin,
                slope,
                lo,
                options.intersection_tolerance,
            )
            .ok_or(NativeTrimError::UnsupportedCarrier)?;
            let back = linear_profile_point(
                origin,
                axis,
                u,
                radius_at_origin,
                slope,
                hi,
                options.intersection_tolerance,
            )
            .ok_or(NativeTrimError::UnsupportedCarrier)?;
            let surface = Surface::Revolution(Processor::new(RevolutionSurface::by_revolution(
                Curve::Line(Line(front, back)),
                origin,
                axis,
            )));
            (surface, [0.5, 0.0])
        }
        SurfaceCarrier::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            profile_radius,
        } => {
            let (u, v) = normal_basis(axis);
            let transform = Matrix4::from_cols(
                u.extend(0.0),
                v.extend(0.0),
                axis.extend(0.0),
                axial_center.to_homogeneous(),
            );
            if radial_center.abs() <= crate::KERNEL_EPSILON {
                (
                    Surface::Sphere(Processor::with_transform(
                        Sphere::new(Point3::new(0.0, 0.0, 0.0), profile_radius),
                        transform,
                    )),
                    [PI * 0.5, 0.0],
                )
            } else {
                let torus = Torus::new(Point3::new(0.0, 0.0, 0.0), radial_center, profile_radius)
                    .map_err(|_| NativeTrimError::UnsupportedCarrier)?;
                (
                    Surface::Torus(Processor::with_transform(torus, transform)),
                    [0.0, 0.0],
                )
            }
        }
    };
    let point = surface.evaluate(probe[0], probe[1]);
    let target = carrier
        .signed_constraint(point)
        .ok_or(NativeTrimError::UnsupportedCarrier)?
        .0;
    if (surface.normal(probe[0], probe[1]).dot(target) > 0.0) != outward {
        surface.invert();
    }
    Ok((surface, outward))
}

fn region_outward(
    carrier: SurfaceCarrier,
    evidence: &MeshEvidence,
    supports: &[usize],
    points: &[Point3],
) -> Result<bool, NativeTrimError> {
    let support = supports
        .iter()
        .map(|&id| &evidence.planar_supports[id])
        .max_by(|a, b| a.area.total_cmp(&b.area))
        .ok_or(NativeTrimError::InvalidSource)?;
    let ids = evidence
        .source_polygon_vertices(
            *support
                .source_face_indices
                .first()
                .ok_or(NativeTrimError::InvalidSource)?,
        )
        .ok_or(NativeTrimError::InvalidSource)?;
    let origin = points[ids[0]];
    let centroid = origin
        + ids.iter().fold(Vector3::new(0.0, 0.0, 0.0), |sum, &id| {
            sum + (points[id] - origin)
        }) / crate::usize_to_f64(ids.len());
    let normal = carrier
        .signed_constraint(centroid)
        .ok_or(NativeTrimError::UnsupportedCarrier)?
        .0;
    Ok(normal.dot(support.normal) > 0.0)
}

// Near a cone tip, roundoff can make the fitted radius slightly
// negative. Snap to the exact apex only within the intersection budget.
fn linear_profile_point(
    origin: Point3,
    axis: Vector3,
    u: Vector3,
    radius_at_origin: f64,
    slope: f64,
    z: f64,
    tolerance: f64,
) -> Option<Point3> {
    let radius = slope.mul_add(z, radius_at_origin);
    if slope != 0.0 {
        let apex_z = -radius_at_origin / slope;
        if (z - apex_z).hypot(radius) <= tolerance {
            return Some(origin + axis * apex_z);
        }
    }
    (radius >= 0.0).then_some(origin + axis * z + u * radius)
}

fn axial_span(
    evidence: &MeshEvidence,
    supports: &[usize],
    points: &[Point3],
    origin: Point3,
    axis: Vector3,
) -> Result<(f64, f64), NativeTrimError> {
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for &id in supports {
        for &polygon in &evidence.planar_supports[id].source_face_indices {
            for &v in evidence
                .source_polygon_vertices(polygon)
                .ok_or(NativeTrimError::InvalidSource)?
            {
                let z = (points[v] - origin).dot(axis);
                min = min.min(z);
                max = max.max(z);
            }
        }
    }
    Ok((min, max))
}

// Map original directed source loops to a locally unwrapped analytic chart.
// A nonzero winding in either periodic coordinate is not a contractible
// polygonal loop. It needs a topological seam, not a fake closing segment.
fn chart_loop_area(
    carrier: SurfaceCarrier,
    points: &[Point3],
    ids: &[usize],
    resolution: f64,
) -> Option<f64> {
    let first = *points.get(*ids.first()?)?;
    let mut previous = chart_point(carrier, first, resolution)?;
    let origin = previous;
    let mut area = 0.0;
    for &id in ids.iter().skip(1).chain(ids.first()) {
        let mut point = chart_point(carrier, *points.get(id)?, resolution)?;
        for axis in 0..2 {
            if periodic_coordinate(carrier, axis) {
                point[axis] =
                    previous[axis] + (point[axis] - previous[axis] + PI).rem_euclid(TAU) - PI;
            }
        }
        let [a, b] = [previous[0] - origin[0], previous[1] - origin[1]];
        let [c, d] = [point[0] - origin[0], point[1] - origin[1]];
        area += a.mul_add(d, -b * c);
        previous = point;
    }
    ((previous[0] - origin[0]).abs() <= resolution && (previous[1] - origin[1]).abs() <= resolution)
        .then_some(area * 0.5)
}

const fn periodic_coordinate(carrier: SurfaceCarrier, axis: usize) -> bool {
    match carrier {
        SurfaceCarrier::Plane { .. } => false,
        SurfaceCarrier::LinearRevolution { .. } => axis == 0,
        SurfaceCarrier::CircularRevolution { radial_center, .. } => {
            axis == 0 || radial_center > crate::KERNEL_EPSILON
        }
    }
}

fn chart_point(carrier: SurfaceCarrier, point: Point3, resolution: f64) -> Option<[f64; 2]> {
    match carrier {
        SurfaceCarrier::Plane { origin, normal } => {
            let (u, v) = normal_basis(normal);
            let delta = point - origin;
            Some([delta.dot(u), delta.dot(v)])
        }
        SurfaceCarrier::LinearRevolution { origin, axis, .. } => {
            let (u, v) = normal_basis(axis);
            let delta = point - origin;
            let (x, y) = (delta.dot(u), delta.dot(v));
            (x.hypot(y) > resolution).then(|| [y.atan2(x), delta.dot(axis)])
        }
        SurfaceCarrier::CircularRevolution {
            axial_center,
            axis,
            radial_center,
            ..
        } => {
            let (u, v) = normal_basis(axis);
            let delta = point - axial_center;
            let (x, y) = (delta.dot(u), delta.dot(v));
            let rho = x.hypot(y);
            (rho > resolution).then(|| [y.atan2(x), delta.dot(axis).atan2(rho - radial_center)])
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{SharedTrimOptions, SurfaceRegionBudget};
    use super::*;
    use crate::mesh_recovery::{EvidenceOptions, analyze_mesh_evidence};
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    fn trim_options() -> SharedTrimOptions {
        SharedTrimOptions {
            absolute_tolerance: 1.0e-8,
            relative_tolerance: 1.0e-4,
            max_interval_edges: 128,
            source_chord_budget: None,
        }
    }
    fn native_options() -> NativeTrimOptions {
        NativeTrimOptions {
            max_vertex_displacement: 1.0e-8,
            intersection_tolerance: 1.0e-10,
            angular_resolution: 1.0e-8,
        }
    }

    fn native_for_carrier(
        evidence: &MeshEvidence,
        supports: &[usize],
        carrier: SurfaceCarrier,
        chord: f64,
    ) -> Result<NativeTrimGraph, Box<dyn std::error::Error>> {
        let index = RegionBoundaryIndex::new(evidence)?;
        let proposal = index
            .measure_surface_region(
                supports,
                carrier,
                SurfaceRegionBudget {
                    vertex: 1.0e-8,
                    chord,
                },
            )
            .ok_or("carrier proposal")?;
        let partition = index.select_surface_partition(&[proposal], evidence, 100)?;
        let trims =
            index.assemble_shared_trims(&partition, &evidence.source.positions, trim_options())?;
        Ok(index.construct_native_trims(
            &partition,
            &trims,
            &evidence.source.positions,
            native_options(),
        )?)
    }
    fn cylindrical_fixture_wire(
        domain: &[[f64; 2]],
        origin: Point3,
        axis: Vector3,
        radius: f64,
    ) -> Result<Wire, Box<dyn std::error::Error>> {
        let (u, v) = normal_basis(axis);
        let vertices: Vec<_> = domain
            .iter()
            .map(|&[theta, z]| {
                builder::vertex(origin + (u * theta.cos() + v * theta.sin()) * radius + axis * z)
            })
            .collect();
        let mut edges = Vec::with_capacity(domain.len());
        for (i, &[theta, z]) in domain.iter().enumerate() {
            let j = (i + 1) % domain.len();
            let [next, height] = domain[j];
            let edge = if (theta - next).abs() < 1e-12 {
                builder::line(&vertices[i], &vertices[j])
            } else {
                if (z - height).abs() >= 1e-12 {
                    return Err("cylinder fixture edge must be axial or circular".into());
                }
                native_circle_edge(
                    &vertices[i],
                    &vertices[j],
                    origin + axis * z,
                    axis,
                    radius,
                    next - theta,
                    native_options().intersection_tolerance,
                )?
            };
            edges.push(edge);
        }
        Ok(edges.into_iter().collect())
    }

    #[test]
    fn finite_cylinder_domain_witness_distinguishes_notch_from_carrier()
    -> Result<(), Box<dyn std::error::Error>> {
        let axis = Vector3::unit_z();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let (u, v) = normal_basis(axis);
        let point = |[theta, z]: [f64; 2]| origin + u * theta.cos() + v * theta.sin() + axis * z;
        let uv = [
            [0.2, 0.0],
            [0.3, 1.0],
            [0.2, 2.0],
            [1.0, 1.5],
            [1.1, 1.5],
            [1.0, 1.6],
        ];
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: uv.map(point).to_vec(),
                ..Default::default()
            },
            Faces::from_iter([vec![0, 1, 2], vec![3, 4, 5]]),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let supports = evidence.source_planar_support.clone();
        let carrier = SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            radius_at_origin: 1.0,
            slope: 0.0,
        };
        let (surface, outward) = native_surface(
            carrier,
            &evidence,
            &supports,
            &evidence.source.positions,
            native_options(),
        )?;
        assert!(outward);
        let graph = SharedTrimGraph {
            source_chord_budget: Some(0.05),
            trims: Vec::new(),
            regions: Vec::new(),
            ambiguous_edges: Vec::new(),
            limited_paths: 0,
        };
        // This is a genuine curved wire on the native cylinder, not a
        // polygonal substitute for its UV domain. Its upper notch omits
        // the second source triangle despite an exact carrier fit.
        let domain = [
            [0., 0.],
            [2., 0.],
            [2., 2.],
            [1.2, 2.],
            [1.2, 0.8],
            [0.8, 0.8],
            [0.8, 2.],
            [0., 2.],
        ];
        let wire = cylindrical_fixture_wire(&domain, origin, axis, 1.0)?;
        let face = Face::new(vec![wire], surface.clone())?;
        assert!(face.is_geometric_consistent());
        let context = band::BandContext {
            carrier,
            surface: &surface,
            outward,
            evidence: &evidence,
            supports: &supports,
            positions: &evidence.source.positions,
            graph: &graph,
            lifted_deviations: &[],
            options: native_options(),
        };
        let faces = [face];
        let witness = band::missing_source_vertex(&context, &faces, 0.05)
            .ok_or("missing source vertex in notch")?;
        assert!(
            uv[3..]
                .iter()
                .any(|&p| (evidence.source.positions[witness] - point(p)).magnitude() < 1e-8)
        );
        assert!(
            band::missing_source_vertex(
                &band::BandContext {
                    supports: &supports[..1],
                    ..context
                },
                &faces,
                0.05
            )
            .is_none()
        );
        Ok(())
    }

    #[test]
    fn finite_planar_hole_and_union_respect_source_allowance()
    -> Result<(), Box<dyn std::error::Error>> {
        let point = |x, y| Point3::new(x, y, 0.0);
        let origin = point(0.0, 0.0);
        let normal = Vector3::unit_z();
        let carrier = SurfaceCarrier::Plane { origin, normal };
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![point(1.7, 1.7), point(2.1, 1.7), point(1.7, 2.1)],
                ..Default::default()
            },
            Faces::from_iter([[0, 1, 2]]),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let supports = evidence.source_planar_support.clone();
        let (surface, outward) = native_surface(
            carrier,
            &evidence,
            &supports,
            &evidence.source.positions,
            native_options(),
        )?;
        let wire = |coords: [[f64; 2]; 4]| {
            let vertices = coords.map(|[x, y]| builder::vertex(point(x, y)));
            (0..4)
                .map(|id| builder::line(&vertices[id], &vertices[(id + 1) % 4]))
                .collect::<Wire>()
        };
        let outer = wire([[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
        let hole = wire([[1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]]);
        let face = Face::new(vec![outer, hole], surface.clone())?;
        let fill = Face::new(
            vec![wire([[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]])],
            surface.clone(),
        )?;
        assert!(face.is_geometric_consistent() && fill.is_geometric_consistent());
        let graph = SharedTrimGraph {
            source_chord_budget: Some(0.1),
            trims: Vec::new(),
            regions: Vec::new(),
            ambiguous_edges: Vec::new(),
            limited_paths: 0,
        };
        let context = band::BandContext {
            carrier,
            surface: &surface,
            outward,
            evidence: &evidence,
            supports: &supports,
            positions: &evidence.source.positions,
            graph: &graph,
            lifted_deviations: &[],
            options: native_options(),
        };
        let witness = band::missing_source_vertex(&context, std::slice::from_ref(&face), 0.1)
            .ok_or("source inside omitted hole")?;
        let mut obstacles = Vec::new();
        assert!(
            matches!(validate_source_domain(&context, vec![face.clone()], &mut obstacles), Err(NativeTrimError::SourceDomainCoverage(id)) if id == witness)
        );
        assert_eq!(
            obstacles,
            vec![NativeFaceObstacle::MissingSourceVertex(witness)]
        );
        assert!(band::missing_source_vertex(&context, std::slice::from_ref(&face), 2.0).is_none());
        assert!(
            validate_source_domain(&context, vec![face.clone(), fill], &mut Vec::new()).is_ok()
        );
        let unbounded_graph = SharedTrimGraph {
            source_chord_budget: None,
            ..graph.clone()
        };
        let unbounded = band::BandContext {
            graph: &unbounded_graph,
            ..context
        };
        assert!(validate_source_domain(&unbounded, vec![face], &mut Vec::new()).is_ok());
        Ok(())
    }

    #[test]
    fn finite_cone_apex_domain_excludes_omitted_sector() -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let axis = Vector3::unit_z();
        let (u, v) = normal_basis(axis);
        let point = |angle: f64, z: f64| origin + (u * angle.cos() + v * angle.sin() + axis) * z;
        let points = [
            origin,
            point(PI * 0.5, 1.0),
            point(0.0, 1.0),
            point(PI, 0.8),
            point(PI + 0.2, 0.7),
            point(PI + 0.1, 0.5),
        ];
        let carrier = SurfaceCarrier::LinearRevolution {
            origin,
            axis,
            radius_at_origin: 0.0,
            slope: 1.0,
        };
        let verts = points.map(builder::vertex);
        let wire = Wire::from(vec![
            builder::line(&verts[0], &verts[1]),
            native_circle_edge(
                &verts[1],
                &verts[2],
                origin + axis,
                axis,
                1.0,
                -PI * 0.5,
                native_options().intersection_tolerance,
            )?,
            builder::line(&verts[2], &verts[0]),
        ]);
        assert_missing_projected_sector(points, carrier, wire)
    }

    fn assert_missing_projected_sector(
        points: [Point3; 6],
        carrier: SurfaceCarrier,
        wire: Wire,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: points.to_vec(),
                ..Default::default()
            },
            Faces::from_iter([vec![0, 1, 2], vec![3, 4, 5]]),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let supports = evidence.source_planar_support.clone();
        let (surface, outward) = native_surface(
            carrier,
            &evidence,
            &supports,
            &evidence.source.positions,
            native_options(),
        )?;
        let graph = SharedTrimGraph {
            source_chord_budget: Some(0.05),
            trims: Vec::new(),
            regions: Vec::new(),
            ambiguous_edges: Vec::new(),
            limited_paths: 0,
        };
        let face = Face::new(vec![wire], surface.clone())?;
        assert!(face.is_geometric_consistent());
        let context = band::BandContext {
            carrier,
            surface: &surface,
            outward,
            evidence: &evidence,
            supports: &supports,
            positions: &evidence.source.positions,
            graph: &graph,
            lifted_deviations: &[],
            options: native_options(),
        };
        let faces = [face];
        let witness =
            band::missing_source_vertex(&context, &faces, 0.05).ok_or("missing source sector")?;
        assert!(
            points[3..]
                .iter()
                .any(|&p| (evidence.source.positions[witness] - p).magnitude() < 1e-8)
        );
        assert!(
            band::missing_source_vertex(
                &band::BandContext {
                    supports: &supports[..1],
                    ..context
                },
                &faces,
                0.05
            )
            .is_none()
        );
        Ok(())
    }

    #[test]
    fn finite_sphere_pole_domain_excludes_omitted_sector() -> Result<(), Box<dyn std::error::Error>>
    {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let axis = Vector3::unit_z();
        let (u, v) = normal_basis(axis);
        let point = |angle: f64, latitude: f64| {
            origin + (u * angle.cos() + v * angle.sin()) * latitude.cos() + axis * latitude.sin()
        };
        let latitude = PI / 3.0;
        let points = [
            origin + axis,
            point(0.0, latitude),
            point(PI * 0.5, latitude),
            point(PI, latitude),
            point(PI + 0.2, latitude),
            point(PI + 0.1, latitude + 0.1),
        ];
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: origin,
            axis,
            radial_center: 0.0,
            profile_radius: 1.0,
        };
        let verts = points.map(builder::vertex);
        let tol = native_options().intersection_tolerance;
        let wire = Wire::from(vec![
            native_circle_edge(
                &verts[0],
                &verts[1],
                origin,
                v,
                1.0,
                PI.mul_add(0.5, -latitude),
                tol,
            )?,
            native_circle_edge(
                &verts[1],
                &verts[2],
                origin + axis * latitude.sin(),
                axis,
                latitude.cos(),
                PI * 0.5,
                tol,
            )?,
            native_circle_edge(
                &verts[2],
                &verts[0],
                origin,
                u,
                1.0,
                PI.mul_add(0.5, -latitude),
                tol,
            )?,
        ]);
        assert_missing_projected_sector(points, carrier, wire)
    }

    #[test]
    fn native_cube_owns_each_shared_edge_once() -> Result<(), Box<dyn std::error::Error>> {
        let positions = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(1.0, 0.0, 1.0),
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(0.0, 1.0, 1.0),
        ];
        let faces = Faces::from_iter([
            [3, 2, 1, 0],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ]);
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            faces,
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let index = RegionBoundaryIndex::new(&evidence)?;
        let partition = index.select_surface_partition(&[], &evidence, 100)?;
        let trims =
            index.assemble_shared_trims(&partition, &evidence.source.positions, trim_options())?;
        let native = index.construct_native_trims(
            &partition,
            &trims,
            &evidence.source.positions,
            native_options(),
        )?;
        assert_eq!(native.trims.len(), 12);
        assert!(
            native
                .regions
                .iter()
                .all(|r| r.faces.is_ok() && !r.requires_chart_cut)
        );
        let shell = native
            .regions
            .into_iter()
            .flat_map(|r| match r.faces {
                Ok(faces) => faces.into_iter().map(Ok).collect::<Vec<_>>(),
                Err(error) => vec![Err(error)],
            })
            .collect::<Result<crate::Shell, _>>()?;
        assert_eq!(shell.len(), 6);
        assert_eq!(
            shell.shell_condition(),
            monstertruck_topology::shell::ShellCondition::Closed
        );
        Ok(())
    }

    #[test]
    fn cylindrical_band_has_shared_native_ring_edges_and_two_chart_patches()
    -> Result<(), Box<dyn std::error::Error>> {
        let ring = 8_usize;
        let mut positions = Vec::new();
        for z in [0.0, 2.0] {
            for i in 0..ring {
                let (sin, cos) =
                    (TAU * crate::usize_to_f64(i) / crate::usize_to_f64(ring)).sin_cos();
                positions.push(Point3::new(cos, sin, z));
            }
        }
        let mut faces = Vec::new();
        for i in 0..ring {
            let next = (i + 1) % ring;
            faces.push(vec![i, next, next + ring, i + ring]);
        }
        faces.push((0..ring).rev().collect());
        faces.push((ring..2 * ring).collect());
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let mut supports = (0..ring)
            .map(|id| evidence.source_planar_support[id])
            .collect::<Vec<_>>();
        supports.sort_unstable();
        supports.dedup();
        let carrier = SurfaceCarrier::LinearRevolution {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radius_at_origin: 1.0,
            slope: 0.0,
        };
        let native = native_for_carrier(&evidence, &supports, carrier, 0.25)?;
        assert_eq!(native.regions.len(), 3);
        assert_eq!(native.trims.len(), 2);
        assert!(
            native
                .trims
                .iter()
                .all(|trim| trim.as_ref().is_ok_and(|edges| edges.len() >= 2))
        );
        assert_eq!(
            native
                .regions
                .iter()
                .filter(|r| r.requires_chart_cut)
                .count(),
            0
        );
        assert_eq!(
            native.regions.iter().map(|r| r.chart_seams).sum::<usize>(),
            2
        );
        let shell = native
            .regions
            .into_iter()
            .flat_map(|r| match r.faces {
                Ok(faces) => faces.into_iter().map(Ok).collect::<Vec<_>>(),
                Err(error) => vec![Err(error)],
            })
            .collect::<Result<crate::Shell, _>>()?;
        assert_eq!(shell.len(), 4);
        assert_eq!(
            shell.shell_condition(),
            monstertruck_topology::shell::ShellCondition::Closed
        );
        Ok(())
    }
    #[test]
    fn tilted_planes_bound_a_closed_linear_revolution_band()
    -> Result<(), Box<dyn std::error::Error>> {
        for slope in [0.0_f64, 0.1] {
            let ring = 24_usize;
            let mut positions = Vec::new();
            // Two parallel oblique planes, z = offset + 0.8*x, cut the
            // revolution into disjoint non-isoparametric rims whose axial
            // ranges overlap substantially. Neither boundary is a ring.
            for offset in [-0.4, 0.4] {
                for i in 0..ring {
                    let angle = TAU * crate::usize_to_f64(i) / crate::usize_to_f64(ring);
                    let (sin, cos) = angle.sin_cos();
                    let tilt = 0.8 * cos;
                    let z = tilt.mul_add(2.0, offset) / (-slope).mul_add(tilt, 1.0);
                    let r = slope.mul_add(z, 2.0);
                    positions.push(Point3::new(r * cos, r * sin, z));
                }
            }
            let mut faces = Vec::new();
            for i in 0..ring {
                let next = (i + 1) % ring;
                faces.push(vec![i, next, next + ring, i + ring]);
            }
            faces.push((0..ring).rev().collect());
            faces.push((ring..2 * ring).collect());
            let mesh = PolygonMesh::new(
                StandardAttributes {
                    positions,
                    ..Default::default()
                },
                Faces::from_iter(faces),
            )?;
            let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
            let mut supports = evidence.source_planar_support[..ring].to_vec();
            supports.sort_unstable();
            supports.dedup();
            let native = native_for_carrier(
                &evidence,
                &supports,
                SurfaceCarrier::LinearRevolution {
                    origin: Point3::new(0.0, 0.0, 0.0),
                    axis: Vector3::unit_z(),
                    radius_at_origin: 2.0,
                    slope,
                },
                0.2,
            )?;
            assert!(native.trims.iter().all(Result::is_ok));
            assert!(
                native
                    .regions
                    .iter()
                    .all(|r| r.faces.is_ok() && !r.requires_chart_cut)
            );
            assert_eq!(
                native.regions.iter().map(|r| r.chart_seams).sum::<usize>(),
                2
            );
            let shell = native
                .regions
                .into_iter()
                .map(|r| r.faces)
                .collect::<Result<Vec<_>, _>>()?
                .into_iter()
                .flatten()
                .collect::<crate::Shell>();
            assert_eq!(shell.len(), 4);
            assert_eq!(
                shell.shell_condition(),
                monstertruck_topology::shell::ShellCondition::Closed
            );
            assert!(shell.is_geometric_consistent());
        }
        Ok(())
    }

    #[test]
    fn toroidal_band_splits_the_periodic_meridian_into_shared_chart_seams()
    -> Result<(), Box<dyn std::error::Error>> {
        let ring = 8_usize;
        let stations = 5_usize;
        let mut positions = Vec::new();
        for i in 0..stations {
            let theta = PI * 0.5 * crate::usize_to_f64(i) / crate::usize_to_f64(stations - 1);
            let (sin, cos) = theta.sin_cos();
            for j in 0..ring {
                let (z, rho) = (TAU * crate::usize_to_f64(j) / crate::usize_to_f64(ring)).sin_cos();
                positions.push(Point3::new((3.0 + rho) * cos, (3.0 + rho) * sin, z));
            }
        }
        let mut faces = Vec::new();
        for i in 0..stations - 1 {
            for j in 0..ring {
                let next = (j + 1) % ring;
                faces.push(vec![
                    i * ring + j,
                    (i + 1) * ring + j,
                    (i + 1) * ring + next,
                    i * ring + next,
                ]);
            }
        }
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let supports = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radial_center: 3.0,
            profile_radius: 1.0,
        };
        let native = native_for_carrier(&evidence, &supports, carrier, 0.5)?;
        assert_eq!(native.regions.len(), 1);
        let region = &native.regions[0];
        assert!(!region.requires_chart_cut);
        assert_eq!(region.chart_seams, 2);
        let faces = region.faces.as_ref().map_err(|err| *err)?;
        assert_eq!(faces.len(), 2);
        let shell = faces.iter().cloned().collect::<crate::Shell>();
        assert_eq!(
            shell.shell_condition(),
            monstertruck_topology::shell::ShellCondition::Oriented
        );
        Ok(())
    }
    fn perforated_band_fixture(
        carrier: SurfaceCarrier,
        chord: f64,
        holes: bool,
        point: impl Fn(f64, f64) -> Point3,
    ) -> Result<NativeTrimGraph, Box<dyn std::error::Error>> {
        let ring_samples = 36_usize;
        let stations = 9_usize;
        let mut positions = Vec::new();
        for j in 0..stations {
            let fraction = crate::usize_to_f64(j) / crate::usize_to_f64(stations - 1);
            for i in 0..ring_samples {
                let angle = TAU * crate::usize_to_f64(i) / crate::usize_to_f64(ring_samples);
                positions.push(point(angle, fraction));
            }
        }
        let mut polygons = Vec::new();
        for j in 0..stations - 1 {
            for i in 0..ring_samples {
                if holes && (2..4).contains(&j) && ((4..8).contains(&i) || (20..24).contains(&i)) {
                    continue;
                }
                let [a, b, c, d] = [
                    j * ring_samples + i,
                    j * ring_samples + (i + 1) % ring_samples,
                    (j + 1) * ring_samples + (i + 1) % ring_samples,
                    (j + 1) * ring_samples + i,
                ];
                polygons.extend([vec![a, b, c], vec![a, c, d]]);
            }
        }
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(polygons),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let supports = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        native_for_carrier(&evidence, &supports, carrier, chord)
    }

    fn spindle_band_fixture(holes: bool) -> Result<NativeTrimGraph, Box<dyn std::error::Error>> {
        let origin = Point3::new(41.4274, -8.2296, 3.8608);
        let major = 0.0762_f64;
        let minor = 0.1778_f64;
        // A fitted carrier may differ at roundoff scale from a source
        // extremum. The existing native intersection tolerance covers it.
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: origin + Vector3::unit_z() * 1.0e-12,
            axis: Vector3::unit_z(),
            radial_center: major,
            profile_radius: minor,
        };
        perforated_band_fixture(carrier, 0.01, holes, |angle, fraction| {
            let v = -PI * 0.5 * (1.0 - fraction);
            let (z, rho) = v.sin_cos();
            let (sin, cos) = angle.sin_cos();
            let radius = minor.mul_add(rho, major);
            origin + Vector3::new(radius * cos, radius * sin, minor * z)
        })
    }

    fn assert_spindle_band(holes: bool) -> Result<(), Box<dyn std::error::Error>> {
        assert_perforated_band(&spindle_band_fixture(holes)?, holes)
    }

    fn assert_perforated_band(
        native: &NativeTrimGraph,
        holes: bool,
    ) -> Result<(), Box<dyn std::error::Error>> {
        assert_eq!(native.regions.len(), 1);
        let region = &native.regions[0];
        assert!(!region.requires_chart_cut, "{:?}", region.chart_obstacles);
        assert_eq!(region.chart_seams, 2);
        let faces = region.faces.as_ref().map_err(|err| *err)?;
        assert_eq!(faces.len(), 2);
        assert_eq!(
            faces
                .iter()
                .map(|face| face.boundaries().len())
                .sum::<usize>(),
            if holes { 4 } else { 2 }
        );
        let shell = faces.iter().cloned().collect::<crate::Shell>();
        assert_eq!(
            shell.shell_condition(),
            monstertruck_topology::shell::ShellCondition::Oriented
        );
        assert!(shell.is_geometric_consistent());
        Ok(())
    }

    #[test]
    fn spindle_band_at_meridian_extremum_has_regular_shared_chart_seams()
    -> Result<(), Box<dyn std::error::Error>> {
        assert_spindle_band(false)
    }

    #[test]
    fn spindle_band_with_two_holes_preserves_all_boundary_wires()
    -> Result<(), Box<dyn std::error::Error>> {
        assert_spindle_band(true)
    }

    #[test]
    fn linear_revolution_bands_with_holes_use_unwrapped_physical_height()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(14.0, -3.0, 27.0);
        for slope in [0.0_f64, 0.1, -0.1] {
            let carrier = SurfaceCarrier::LinearRevolution {
                origin,
                axis: Vector3::unit_z(),
                radius_at_origin: 4.0,
                slope,
            };
            // Nonperiodic axial coordinates must not be reduced modulo TAU.
            // Both holes lie more than a full turn above the lower ring.
            let native = perforated_band_fixture(carrier, 0.1, true, |angle, fraction| {
                let height = 32.0 * fraction;
                let (sin, cos) = angle.sin_cos();
                let radius = slope.mul_add(height, 4.0);
                origin + Vector3::new(radius * cos, radius * sin, height)
            })?;
            assert_perforated_band(&native, true)?;
        }
        Ok(())
    }

    #[test]
    fn regular_spherical_band_preserves_contractible_holes()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(14.0, -3.0, 27.0);
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: origin,
            axis: Vector3::unit_z(),
            radial_center: 0.0,
            profile_radius: 3.0,
        };
        let native = perforated_band_fixture(carrier, 0.1, true, |angle, fraction| {
            let elevation = 1.8_f64.mul_add(fraction, -0.9);
            let (z, rho) = elevation.sin_cos();
            let (sin, cos) = angle.sin_cos();
            origin + Vector3::new(3.0 * rho * cos, 3.0 * rho * sin, 3.0 * z)
        })?;
        assert_perforated_band(&native, true)
    }

    fn slanted_rim_cylinder_fixture(
        ring: usize,
        piecewise: bool,
    ) -> Result<PolygonMesh, Box<dyn std::error::Error>> {
        let mut positions = Vec::new();
        for top in [false, true] {
            for i in 0..ring {
                let (sin, cos) =
                    (TAU * crate::usize_to_f64(i) / crate::usize_to_f64(ring)).sin_cos();
                let z = if top {
                    0.4f64.mul_add(if piecewise { cos.abs() } else { cos }, 2.0)
                } else {
                    0.0
                };
                positions.push(Point3::new(cos, sin, z));
            }
        }
        let mut faces = Vec::new();
        for i in 0..ring {
            let next = (i + 1) % ring;
            faces.push(vec![i, next, next + ring, i + ring]);
        }
        faces.push((0..ring).rev().collect());
        if piecewise {
            faces.push((ring / 4..=3 * ring / 4).map(|i| ring + i).collect());
            faces.push(
                (3 * ring / 4..=5 * ring / 4)
                    .map(|i| ring + i % ring)
                    .collect(),
            );
        } else {
            faces.push((ring..2 * ring).collect());
        }
        Ok(PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?)
    }

    #[test]
    fn cylindrical_band_with_piecewise_slanted_rim_has_shared_chart_cuts()
    -> Result<(), Box<dyn std::error::Error>> {
        let ring = 16_usize;
        let carrier = SurfaceCarrier::LinearRevolution {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radius_at_origin: 1.0,
            slope: 0.0,
        };
        for piecewise in [false, true] {
            let mesh = slanted_rim_cylinder_fixture(ring, piecewise)?;
            let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
            let index = RegionBoundaryIndex::new(&evidence)?;
            let mut supports = (0..ring)
                .map(|id| evidence.source_planar_support[id])
                .collect::<Vec<_>>();
            supports.sort_unstable();
            supports.dedup();
            let proposal = index
                .measure_surface_region(
                    &supports,
                    carrier,
                    SurfaceRegionBudget {
                        vertex: 1.0e-8,
                        chord: 0.25,
                    },
                )
                .ok_or("cylinder")?;
            let partition = index.select_surface_partition(&[proposal], &evidence, 100)?;
            let trims = index.assemble_shared_trims(
                &partition,
                &evidence.source.positions,
                trim_options(),
            )?;
            assert!(
                trims
                    .trims
                    .iter()
                    .any(|trim| matches!(trim.geometry, SharedTrimGeometry::Conic(_)))
            );
            let native = index.construct_native_trims(
                &partition,
                &trims,
                &evidence.source.positions,
                native_options(),
            )?;
            assert!(
                native
                    .regions
                    .iter()
                    .all(|r| r.faces.is_ok() && !r.requires_chart_cut)
            );
            assert_eq!(
                native.regions.iter().map(|r| r.chart_seams).sum::<usize>(),
                2
            );
            let shell = native
                .regions
                .into_iter()
                .map(|r| r.faces)
                .collect::<Result<Vec<_>, _>>()?
                .into_iter()
                .flatten()
                .collect::<crate::Shell>();
            assert_eq!(shell.len(), if piecewise { 5 } else { 4 });
            assert_eq!(
                shell.shell_condition(),
                monstertruck_topology::shell::ShellCondition::Closed
            );
            assert!(shell.is_geometric_consistent());
        }
        Ok(())
    }

    fn complete_torus_fixture() -> (Vec<Point3>, Vec<Vec<usize>>) {
        let ring_samples = 16_usize;
        let mut positions = Vec::new();
        for i in 0..ring_samples {
            let (sin, cos) =
                (TAU * crate::usize_to_f64(i) / crate::usize_to_f64(ring_samples)).sin_cos();
            for j in 0..ring_samples {
                let (z, rho) =
                    (TAU * crate::usize_to_f64(j) / crate::usize_to_f64(ring_samples)).sin_cos();
                positions.push(Point3::new((3.0 + rho) * cos, (3.0 + rho) * sin, z));
            }
        }
        let mut polygons = Vec::new();
        for i in 0..ring_samples {
            for j in 0..ring_samples {
                let [a, b, c, d] = [
                    i * ring_samples + j,
                    ((i + 1) % ring_samples) * ring_samples + j,
                    ((i + 1) % ring_samples) * ring_samples + (j + 1) % ring_samples,
                    i * ring_samples + (j + 1) % ring_samples,
                ];
                polygons.extend([vec![a, b, c], vec![a, c, d]]);
            }
        }
        (positions, polygons)
    }

    #[test]
    fn complete_torus_is_a_degree_one_closed_four_chart_shell()
    -> Result<(), Box<dyn std::error::Error>> {
        let (positions, polygons) = complete_torus_fixture();
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radial_center: 3.0,
            profile_radius: 1.0,
        };
        for inward in [false, true] {
            let mut faces = polygons.clone();
            if inward {
                for f in &mut faces {
                    f.reverse();
                }
            }
            let mesh = PolygonMesh::new(
                StandardAttributes {
                    positions: positions.clone(),
                    ..Default::default()
                },
                Faces::from_iter(faces),
            )?;
            let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
            let source_positions = &evidence.source.positions;
            let index = RegionBoundaryIndex::new(&evidence)?;
            let supports = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
            let proposal = index
                .measure_surface_region(
                    &supports,
                    carrier,
                    SurfaceRegionBudget {
                        vertex: 1.0e-8,
                        chord: 0.5,
                    },
                )
                .ok_or("torus")?;
            let partition = index.select_surface_partition(&[proposal], &evidence, 100)?;
            let trims =
                index.assemble_shared_trims(&partition, source_positions, trim_options())?;
            let native = index.construct_native_trims(
                &partition,
                &trims,
                source_positions,
                native_options(),
            )?;
            assert_eq!(native.regions.len(), 1);
            assert!(trims.trims.is_empty());
            let region = &native.regions[0];
            assert!(!region.requires_chart_cut);
            assert_eq!(region.chart_seams, 8);
            let shell = region
                .faces
                .as_ref()
                .map_err(|err| *err)?
                .iter()
                .cloned()
                .collect::<crate::Shell>();
            assert_eq!(shell.len(), 4);
            assert_eq!(
                shell.shell_condition(),
                monstertruck_topology::shell::ShellCondition::Closed
            );
            assert_eq!(
                shell.singular_vertices(),
                [] as [monstertruck_topology::Vertex<monstertruck_core::cgmath::Point3<f64>>; 0]
            );
            assert!(shell.is_geometric_consistent());
            let (surface, outward) = native_surface(
                carrier,
                &evidence,
                &supports,
                source_positions,
                native_options(),
            )?;
            assert_eq!(outward, !inward);
            let incomplete = band::BandContext {
                carrier,
                surface: &surface,
                outward,
                evidence: &evidence,
                supports: &supports[1..],
                positions: source_positions,
                graph: &trims,
                lifted_deviations: &[],
                options: native_options(),
            };
            assert!(incomplete.closed_torus().is_none());
            let doubled = supports
                .iter()
                .chain(&supports)
                .copied()
                .collect::<Vec<_>>();
            assert!(
                band::BandContext {
                    supports: &doubled,
                    ..incomplete
                }
                .closed_torus()
                .is_none()
            );
        }
        Ok(())
    }

    #[test]
    fn distinct_vertex_identities_do_not_certify_collapsed_line() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let trim = SharedAnalyticTrim {
            contact_path: 0,
            regions: (0, Some(1)),
            source_edges: Vec::new(),
            geometry: SharedTrimGeometry::Line(super::super::ContactLineEvidence {
                endpoints: [a, b],
                direction: Vector3::unit_x(),
                chord_length: 1.0,
                max_vertex_offset: 0.0,
                max_reverse_step: 0.0,
                exactly_collinear: true,
            }),
        };
        let interval = TrimInterval {
            endpoints: [0, 1],
            sweep: 0.0,
        };
        let vertices = [Some(builder::vertex(a)), Some(builder::vertex(a))];
        assert_ne!(vertices[0], vertices[1]);
        assert!(matches!(
            native_edge(&trim, interval, &vertices, native_options()),
            Err(NativeTrimError::EdgeGeometry)
        ));
        let vertices = [Some(builder::vertex(a)), Some(builder::vertex(b))];
        assert!(native_edge(&trim, interval, &vertices, native_options()).is_ok());
    }

    #[test]
    fn native_locus_rechecks_reconciled_line_endpoints() -> Result<(), Box<dyn std::error::Error>> {
        let points = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
        let line = super::super::curve_evidence::measure_path_curves(&points, &[0, 1])
            .and_then(|curves| curves.line)
            .ok_or("line")?;
        let trim = SharedAnalyticTrim {
            contact_path: 0,
            regions: (0, Some(1)),
            source_edges: vec![crate::mesh_recovery::RegionBoundaryEdge {
                vertices: [0, 1],
                interior_polygon: 0,
                exterior_polygon: Some(1),
            }],
            geometry: SharedTrimGeometry::Line(line),
        };
        let intervals = Ok(vec![TrimInterval {
            endpoints: [0, 1],
            sweep: 0.0,
        }]);
        let locus = Some(NativeSourceLocus {
            source: &points,
            fitted: &points,
            budget: 0.01,
        });
        let original = points.map(|p| Some(builder::vertex(p)));
        assert!(build_trim(&trim, &intervals, &original, native_options(), locus).is_ok());
        let shifted = [
            Some(builder::vertex(Point3::new(-0.02, 0.0, 0.0))),
            original[1].clone(),
        ];
        assert!(matches!(
            build_trim(&trim, &intervals, &shifted, native_options(), locus),
            Err(NativeTrimError::SourceLocus)
        ));
        Ok(())
    }

    #[test]
    fn native_locus_checks_multichord_circular_arc() -> Result<(), Box<dyn std::error::Error>> {
        let points = [
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
        ];
        let circle = super::super::curve_evidence::measure_placed_circle(
            &points,
            &[0, 1, 2],
            Point3::new(0.0, 0.0, 0.0),
            Vector3::unit_z(),
            1.0,
            1.0,
        )
        .ok_or("circle")?;
        let trim = SharedAnalyticTrim {
            contact_path: 0,
            regions: (0, Some(1)),
            source_edges: vec![
                crate::mesh_recovery::RegionBoundaryEdge {
                    vertices: [0, 1],
                    interior_polygon: 0,
                    exterior_polygon: Some(1),
                },
                crate::mesh_recovery::RegionBoundaryEdge {
                    vertices: [1, 2],
                    interior_polygon: 0,
                    exterior_polygon: Some(1),
                },
            ],
            geometry: SharedTrimGeometry::Circle(circle),
        };
        let intervals = Ok(vec![TrimInterval {
            endpoints: [0, 2],
            sweep: PI,
        }]);
        let vertices = points.map(|p| Some(builder::vertex(p)));
        let locus = NativeSourceLocus {
            source: &points,
            fitted: &points,
            budget: 0.3,
        };
        let edges = build_trim(&trim, &intervals, &vertices, native_options(), Some(locus))?;
        assert_eq!(edges.len(), 1);
        assert!(matches!(
            build_trim(
                &trim,
                &intervals,
                &vertices,
                native_options(),
                Some(NativeSourceLocus {
                    budget: 0.28,
                    ..locus
                })
            ),
            Err(NativeTrimError::SourceLocus)
        ));
        Ok(())
    }

    #[test]
    fn junction_refinement_preserves_existing_native_trim() -> Result<(), Box<dyn std::error::Error>>
    {
        let points = [Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
        let circle = super::super::curve_evidence::measure_placed_circle(
            &points,
            &[0, 1],
            Point3::new(0.0, 0.0, 0.0),
            Vector3::unit_z(),
            1.0,
            1.0,
        )
        .ok_or("circle")?;
        let graph = SharedTrimGraph {
            source_chord_budget: None,
            trims: vec![SharedAnalyticTrim {
                contact_path: 0,
                regions: (0, Some(1)),
                source_edges: Vec::new(),
                geometry: SharedTrimGeometry::Circle(circle),
            }],
            regions: Vec::new(),
            ambiguous_edges: Vec::new(),
            limited_paths: 0,
        };
        let intervals = [Ok(vec![TrimInterval {
            endpoints: [0, 1],
            sweep: PI * 0.5,
        }])];
        let mut vertices = points.map(|p| Some(builder::vertex(p)));
        let mut trims = [build_trim(
            &graph.trims[0],
            &intervals[0],
            &vertices,
            native_options(),
            None,
        )];
        let original = vertices[0].clone().ok_or("vertex")?;
        let (sin, cos) = 1.0e-9_f64.sin_cos();
        let candidate = Point3::new(cos, sin, 0.0);
        assert!(
            (candidate - points[0]).magnitude() > native_options().intersection_tolerance * 4.0
        );
        refine_native_junctions(
            &graph,
            &intervals,
            &mut vertices,
            &mut trims,
            BTreeMap::from([(0, vec![candidate])]),
            native_options(),
            None,
        );
        assert_eq!(vertices[0].as_ref(), Some(&original));
        assert!(trims[0].is_ok());
        assert_eq!(
            trims[0].as_ref().map_err(|error| *error)?[0].front(),
            &original
        );
        Ok(())
    }

    fn torus_section_fixture(
        positions: Vec<Point3>,
        faces: Vec<Vec<usize>>,
        patch_facets: usize,
        radii: [f64; 2],
        chord: f64,
    ) -> Result<(NativeTrimGraph, SharedTrimGraph), Box<dyn std::error::Error>> {
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let index = RegionBoundaryIndex::new(&evidence)?;
        let supports = evidence
            .planar_supports
            .iter()
            .enumerate()
            .filter(|(_, support)| {
                support
                    .source_face_indices
                    .iter()
                    .all(|&id| id < patch_facets)
            })
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radial_center: radii[0],
            profile_radius: radii[1],
        };
        let proposal = index
            .measure_surface_region(
                &supports,
                carrier,
                SurfaceRegionBudget {
                    vertex: 1e-8,
                    chord,
                },
            )
            .ok_or("torus patch")?;
        let partition = index.select_surface_partition(&[proposal], &evidence, 100)?;
        let trims =
            index.assemble_shared_trims(&partition, &evidence.source.positions, trim_options())?;
        let native = index.construct_native_trims(
            &partition,
            &trims,
            &evidence.source.positions,
            native_options(),
        )?;
        Ok((native, trims))
    }

    #[test]
    fn tilted_planar_section_bounds_a_closed_toroidal_band()
    -> Result<(), Box<dyn std::error::Error>> {
        for both_variable in [false, true] {
            let ring_samples = 24_usize;
            let stations = 4_usize;
            let mut positions = Vec::new();
            // Both parallel tilted planes have globally overlapping meridian ranges,
            // yet they are disjoint at every azimuth. Also retain the original
            // exact lower-ring case.
            for row in 0..stations {
                for i in 0..ring_samples {
                    let azimuth = TAU * crate::usize_to_f64(i) / crate::usize_to_f64(ring_samples);
                    let (sine, cosine) = azimuth.sin_cos();
                    let slope = 0.1 * cosine;
                    let meridian_at = |height: f64| {
                        slope.atan() + (3.0f64.mul_add(slope, height) / 1.0_f64.hypot(slope)).asin()
                    };
                    let start = if both_variable {
                        meridian_at(-0.2)
                    } else {
                        0.0
                    };
                    let end = meridian_at(if both_variable { 0.2 } else { 0.45 });
                    let fraction = crate::usize_to_f64(row) / crate::usize_to_f64(stations - 1);
                    let meridian = (end - start).mul_add(fraction, start);
                    let radius = 3.0 + meridian.cos();
                    positions.push(Point3::new(radius * cosine, radius * sine, meridian.sin()));
                }
            }
            let mut faces = Vec::new();
            for row in 0..stations - 1 {
                for i in 0..ring_samples {
                    let a = row * ring_samples + i;
                    let b = row * ring_samples + (i + 1) % ring_samples;
                    let c = b + ring_samples;
                    let d = a + ring_samples;
                    faces.extend([vec![a, b, c], vec![a, c, d]]);
                }
            }
            let patch_faces = faces.len();
            faces.push((0..ring_samples).rev().collect());
            faces.push(((stations - 1) * ring_samples..stations * ring_samples).collect());
            let (native, trims) =
                torus_section_fixture(positions, faces, patch_faces, [3.0, 1.0], 0.2)?;
            assert!(
                trims
                    .trims
                    .iter()
                    .any(|trim| matches!(trim.geometry, SharedTrimGeometry::ToroidalSection(_)))
            );
            assert!(
                native
                    .regions
                    .iter()
                    .all(|r| r.faces.is_ok() && !r.requires_chart_cut),
                "{:?}",
                native
                    .regions
                    .iter()
                    .map(|r| (
                        r.region,
                        r.faces.as_ref().map(Vec::len),
                        r.requires_chart_cut
                    ))
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                native.regions.iter().map(|r| r.chart_seams).sum::<usize>(),
                2
            );
            let shell = native
                .regions
                .into_iter()
                .map(|r| r.faces)
                .collect::<Result<Vec<_>, _>>()?
                .into_iter()
                .flatten()
                .collect::<crate::Shell>();
            assert_eq!(shell.len(), 4);
            assert_eq!(
                shell.shell_condition(),
                monstertruck_topology::shell::ShellCondition::Closed
            );
            assert!(shell.is_geometric_consistent());
        }
        Ok(())
    }

    #[test]
    fn noncircular_torus_plane_section_is_shared_by_native_faces()
    -> Result<(), Box<dyn std::error::Error>> {
        // A contractible toroidal patch, bounded by two parallel circles,
        // a meridian circle and a noncircular plane intersection.
        let steps = 8;
        let width = steps + 1;
        let mut positions = Vec::new();
        for i in 0..=steps {
            let beta = 0.9 * crate::usize_to_f64(i) / crate::usize_to_f64(steps) - 0.3;
            let (sin, cos) = beta.sin_cos();
            let radius = 0.5_f64.mul_add(cos, 2.0);
            let end = (0.7 / radius).acos();
            for j in 0..=steps {
                let theta =
                    (end - 0.5).mul_add(crate::usize_to_f64(j) / crate::usize_to_f64(steps), 0.5);
                let (sine, cosine) = theta.sin_cos();
                positions.push(Point3::new(radius * cosine, radius * sine, 0.5 * sin));
            }
        }
        let mut faces = Vec::new();
        for i in 0..steps {
            for j in 0..steps {
                let a = i * width + j;
                faces.push(vec![a, a + 1, a + width + 1]);
                faces.push(vec![a, a + width + 1, a + width]);
            }
        }
        let patch_facets = faces.len();
        // Reverse the boundary traversal along the plane side.
        faces.push((0..=steps).rev().map(|i| i * width + steps).collect());
        let (native, trims) =
            torus_section_fixture(positions, faces, patch_facets, [2.0, 0.5], 0.1)?;
        let section = trims
            .trims
            .iter()
            .position(|trim| matches!(trim.geometry, SharedTrimGeometry::ToroidalSection(_)))
            .ok_or("shared torus-plane trim")?;
        assert!(trims.trims[section].regions.1.is_some());
        let edges = native.trims[section].as_ref().map_err(|error| *error)?;
        assert_eq!(edges.len(), steps);
        assert_eq!(native.regions.len(), 2);
        let shell = native
            .regions
            .into_iter()
            .flat_map(|region| match region.faces {
                Ok(faces) => faces.into_iter().map(Ok).collect::<Vec<_>>(),
                Err(error) => vec![Err(error)],
            })
            .collect::<Result<crate::Shell, _>>()?;
        assert_eq!(shell.len(), 2);
        assert_eq!(
            shell.shell_condition(),
            monstertruck_topology::shell::ShellCondition::Oriented
        );
        Ok(())
    }

    fn spherical_octant_fixture() -> Result<(PolygonMesh, usize), Box<dyn std::error::Error>> {
        // Three circular boundaries meeting at the original chart's poles:
        // the source patch is an octant, not an annulus or a complete cap.
        let steps = 6_usize;
        let width = steps + 1;
        let mut positions = Vec::new();
        for i in 0..steps {
            let elevation = PI * 0.5 * crate::usize_to_f64(i) / crate::usize_to_f64(steps);
            let (z, rho) = elevation.sin_cos();
            for j in 0..=steps {
                let angle = PI * 0.5 * crate::usize_to_f64(j) / crate::usize_to_f64(steps);
                let (sin, cos) = angle.sin_cos();
                positions.push(Point3::new(rho * cos, rho * sin, z));
            }
        }
        let pole = positions.len();
        positions.push(Point3::new(0.0, 0.0, 1.0));
        let center = positions.len();
        positions.push(Point3::new(0.0, 0.0, 0.0));
        let mut faces = Vec::new();
        for i in 0..steps {
            for j in 0..steps {
                let a = i * width + j;
                if i + 1 == steps {
                    faces.push(vec![a, a + 1, pole]);
                } else {
                    faces.push(vec![a, a + 1, a + 1 + width, a + width]);
                }
            }
        }
        let sphere_polygons = faces.len();
        faces.push(std::iter::once(center).chain((0..=steps).rev()).collect());
        faces.push(
            std::iter::once(center)
                .chain((0..steps).map(|i| i * width))
                .chain(std::iter::once(pole))
                .collect(),
        );
        faces.push(
            [center, pole]
                .into_iter()
                .chain((0..steps).rev().map(|i| i * width + steps))
                .collect(),
        );
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        Ok((mesh, sphere_polygons))
    }

    #[test]
    fn spherical_patch_with_multiple_distinct_rims_avoids_chart_poles()
    -> Result<(), Box<dyn std::error::Error>> {
        let (mesh, sphere_polygons) = spherical_octant_fixture()?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let source_positions = &evidence.source.positions;
        let mut supports = evidence.source_planar_support[..sphere_polygons].to_vec();
        supports.sort_unstable();
        supports.dedup();
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_z(),
            radial_center: 0.0,
            profile_radius: 1.0,
        };
        let index = RegionBoundaryIndex::new(&evidence)?;
        let proposal = index
            .measure_surface_region(
                &supports,
                carrier,
                SurfaceRegionBudget {
                    vertex: 1.0e-8,
                    chord: 0.1,
                },
            )
            .ok_or("carrier proposal")?;
        let partition = index.select_surface_partition(&[proposal], &evidence, 100)?;
        let trims = index.assemble_shared_trims(&partition, source_positions, trim_options())?;
        // The larger allowance exceeds the radius of the largest common
        // open-hemisphere certificate of these octant vertices. It is an
        // authorization, not evidence that the actual trims have moved.
        for displacement in [1.0e-8, 0.8] {
            let native = index.construct_native_trims(
                &partition,
                &trims,
                source_positions,
                NativeTrimOptions {
                    max_vertex_displacement: displacement,
                    ..native_options()
                },
            )?;
            assert_eq!(native.regions.len(), 4);
            assert!(
                native
                    .regions
                    .iter()
                    .all(|r| !r.requires_chart_cut && r.chart_seams == 0)
            );
            let mut shell = crate::Shell::new();
            for region in native.regions {
                shell.extend(region.faces?);
            }
            assert_eq!(shell.len(), 4);
            assert_eq!(
                shell.shell_condition(),
                monstertruck_topology::shell::ShellCondition::Closed
            );
            assert!(shell.is_geometric_consistent());
        }
        Ok(())
    }

    #[test]
    fn spherical_cap_reorients_the_arbitrary_axis_and_shares_its_pole()
    -> Result<(), Box<dyn std::error::Error>> {
        let ring = 8_usize;
        let mut positions = Vec::new();
        for elevation in [0.0, PI * 0.25] {
            let (z, rho) = elevation.sin_cos();
            for j in 0..ring {
                let (sin, cos) =
                    (TAU * crate::usize_to_f64(j) / crate::usize_to_f64(ring)).sin_cos();
                positions.push(Point3::new(rho * cos, rho * sin, z));
            }
        }
        let pole = positions.len();
        positions.push(Point3::new(0.0, 0.0, 1.0));
        let mut faces = Vec::new();
        for j in 0..ring {
            let next = (j + 1) % ring;
            faces.push(vec![j, next, next + ring, j + ring]);
            faces.push(vec![j + ring, next + ring, pole]);
        }
        faces.push((0..ring).rev().collect());
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let mut supports = evidence.source_planar_support[..2 * ring].to_vec();
        supports.sort_unstable();
        supports.dedup();
        let carrier = SurfaceCarrier::CircularRevolution {
            axial_center: Point3::new(0.0, 0.0, 0.0),
            axis: Vector3::unit_y(),
            radial_center: 0.0,
            profile_radius: 1.0,
        };
        let native = native_for_carrier(&evidence, &supports, carrier, 0.5)?;
        assert_eq!(native.regions.len(), 2);
        assert!(native.regions.iter().all(|r| !r.requires_chart_cut));
        assert_eq!(
            native.regions.iter().map(|r| r.chart_seams).sum::<usize>(),
            2
        );
        let mut shell = crate::Shell::new();
        for region in native.regions {
            shell.extend(region.faces?);
        }
        assert_eq!(shell.len(), 3);
        assert_eq!(
            shell.shell_condition(),
            monstertruck_topology::shell::ShellCondition::Closed
        );
        Ok(())
    }

    #[test]
    fn spherical_cap_with_variable_great_circle_rim_uses_shared_native_cuts()
    -> Result<(), Box<dyn std::error::Error>> {
        // A cap larger than a hemisphere cannot simply rechart into an
        // open hemisphere. Its meridional boundary varies continuously:
        // no complete latitude circle is present.
        let sides = 12_usize;
        let mut positions = Vec::new();
        for row in 0..2 {
            for j in 0..sides {
                let angle = TAU * crate::usize_to_f64(j) / crate::usize_to_f64(sides);
                let elevation = if row == 0 {
                    0.12_f64.mul_add((angle * 3.0).cos(), -0.35)
                } else {
                    0.65
                };
                let (z, rho) = elevation.sin_cos();
                let (sin, cos) = angle.sin_cos();
                positions.push(Point3::new(rho * cos, rho * sin, z));
            }
        }
        let pole = positions.len();
        positions.push(Point3::new(0.0, 0.0, 1.0));
        let center = positions.len();
        positions.push(Point3::new(0.0, 0.0, 0.0));
        let mut polygons = Vec::new();
        for j in 0..sides {
            let next = (j + 1) % sides;
            polygons.extend([
                [j, next, next + sides],
                [j, next + sides, j + sides],
                [j + sides, next + sides, pole],
            ]);
        }
        let sphere_polygons = polygons.len();
        polygons.extend((0..sides).map(|j| [center, (j + 1) % sides, j]));
        for reversed in [false, true] {
            let faces = polygons.iter().map(|p| {
                let mut p = *p;
                if reversed {
                    p.reverse();
                }
                p
            });
            let mesh = PolygonMesh::new(
                StandardAttributes {
                    positions: positions.clone(),
                    ..Default::default()
                },
                Faces::from_iter(faces),
            )?;
            let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
            let mut supports = evidence.source_planar_support[..sphere_polygons].to_vec();
            supports.sort_unstable();
            supports.dedup();
            let carrier = SurfaceCarrier::CircularRevolution {
                axial_center: Point3::new(0.0, 0.0, 0.0),
                // A spherical carrier has no intrinsic axis. The fitted
                // axis may intersect this variable rim; the cap planner
                // must find its own continuously certified chart.
                axis: Vector3::unit_x(),
                radial_center: 0.0,
                profile_radius: 1.0,
            };
            let native = native_for_carrier(&evidence, &supports, carrier, 0.5)?;
            assert!(
                native.regions.iter().all(|r| !r.requires_chart_cut),
                "variable sphere cap: {:?}",
                native
                    .regions
                    .iter()
                    .filter(|r| r.requires_chart_cut)
                    .map(|r| (&r.region, &r.chart_obstacles))
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                native.regions.iter().map(|r| r.chart_seams).sum::<usize>(),
                2
            );
            let mut shell = crate::Shell::new();
            for region in native.regions {
                shell.extend(region.faces?);
            }
            assert_eq!(
                shell.shell_condition(),
                monstertruck_topology::shell::ShellCondition::Closed
            );
            assert_eq!(
                shell.singular_vertices(),
                [] as [monstertruck_topology::Vertex<monstertruck_core::cgmath::Point3<f64>>; 0]
            );
            assert!(shell.is_geometric_consistent());
        }
        Ok(())
    }
}
