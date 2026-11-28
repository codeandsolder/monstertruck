use crate::brep::{self, BSplineSupport, CurveSupport, SplineExtrusionSupport, SurfaceSupport};
use crate::math3::{add, cross, distance, dot, mul, norm, normalize, sub};
use crate::step_graph::{build_index, entity_ref_value, simple_record};
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use num_traits::ToPrimitive;
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use step_p21::ast::{EntityInstance, Parameter};

const POINT_Q_MM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.boundary_point_quant_mm;
const DIRECTION_Q: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.boundary_direction_quant;
const SCALAR_Q_MM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.boundary_scalar_quant_mm;
const BINOMIAL_2: [f64; 3] = [1.0, 2.0, 1.0];
const BINOMIAL_4: [f64; 5] = [1.0, 4.0, 6.0, 4.0, 1.0];
pub(crate) const ANALYTIC_BOUNDARY_PROOF_TOL_MM: f64 = NATIVE_STEP_RECOVERY_MM;
#[cfg(test)]
const TEST_BOUNDARY_TOL_MM: f64 = 4.0 * SCALAR_Q_MM;

mod bounded;
mod cell_correspondence;
use cell_correspondence::{BoundaryProofContext, CellKind};
mod sphere_chart;
mod spline_strip;
pub use sphere_chart::{
    SphereChartAudit, SphereChartChange, SphereChartManifest, audit_sphere_charts,
};
#[cfg(feature = "cad-kernel-monstertruck")]
pub use spline_strip::coincidence::{
    SplineCapPrecisionAudit, SplineCapPrecisionGap, SplineCapPrecisionGapReason,
    SplineCapPrecisionWitness, audit_source_spline_cap_precision,
};
mod strip_sense;
pub use spline_strip::{SplineCurveKey, SplineStripKey};
pub use strip_sense::StripFaceSenseRepair;
pub(crate) use strip_sense::{ReconciledStripBoundary, reconcile_strip_face_senses};

type PointKey = [i64; 3];
type GroupedBoundarySegments = BTreeMap<[OrientedSupportKey; 2], Vec<(PointKey, PointKey)>>;
type GroupedCircularSegments =
    BTreeMap<([OrientedSupportKey; 2], CircleLocusKey), Vec<bounded::Arc>>;

type GroupedSplineSegments = BTreeMap<
    ([OrientedSupportKey; 2], Box<SplineCurveKey>),
    Vec<[spline_strip::ProfilePosition; 2]>,
>;

type GroupedCylinderIntersections =
    BTreeMap<([OrientedSupportKey; 2], bounded::CylinderIntersectionKey), Vec<bounded::Arc>>;

#[derive(Default)]
struct PhysicalBoundaryGroups {
    linear: GroupedBoundarySegments,
    circular: GroupedCircularSegments,
    cylinder_sections: BTreeMap<[OrientedSupportKey; 2], Vec<bounded::Arc>>,
    cylinder_intersections: GroupedCylinderIntersections,
    splines: GroupedSplineSegments,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum OrientedSupportKey {
    Plane {
        normal: [i64; 3],
        offset_mm: i64,
        outward_positive: bool,
    },
    Cylinder {
        axis: [i64; 3],
        closest_mm: [i64; 3],
        radius_mm: i64,
        radial_outward: bool,
    },
    /// One *nappe* of a cone. Opposite nappes have identical implicit
    /// quadratic equations but are different physical carriers.
    Cone {
        apex_mm: PointKey,
        axis: [i64; 3],
        slope: i64,
        positive_nappe: bool,
        radial_outward: bool,
    },
    Sphere {
        center_mm: PointKey,
        radius_mm: i64,
        radial_outward: bool,
    },
    Torus {
        center_mm: PointKey,
        axis: [i64; 3],
        major_radius_mm: i64,
        minor_radius_mm: i64,
        radial_outward: bool,
    },
    /// Complete bounded spline wall, including its two actual profile curves.
    SplineStrip {
        strip: Box<SplineStripKey>,
        outward_positive: bool,
    },
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum SupportLocusKey {
    Plane {
        normal: [i64; 3],
        offset_mm: i64,
    },
    Cylinder {
        axis: [i64; 3],
        closest_mm: [i64; 3],
        radius_mm: i64,
    },
    Cone {
        apex_mm: PointKey,
        axis: [i64; 3],
        slope: i64,
        positive_nappe: bool,
    },
    Sphere {
        center_mm: PointKey,
        radius_mm: i64,
    },
    Torus {
        center_mm: PointKey,
        axis: [i64; 3],
        major_radius_mm: i64,
        minor_radius_mm: i64,
    },
    SplineStrip {
        strip: Box<SplineStripKey>,
    },
}

/// Parameterization-independent circle carrier for a bounded physical chain.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct CircleLocusKey {
    center_mm: PointKey,
    normal: [i64; 3],
    radius_mm: i64,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum BoundaryChainKey {
    Open {
        supports: [OrientedSupportKey; 2],
        endpoints_mm: [PointKey; 2],
    },
    /// An increasing arc around the canonical circle normal. Reversed
    /// endpoints select the complementary arc, not the same geometry.
    Circular {
        supports: [OrientedSupportKey; 2],
        locus: CircleLocusKey,
        endpoints_mm: Option<[PointKey; 2]>,
    },
    /// Angular coverage of an oblique plane/cylinder ellipse. The carrier
    /// pair fixes the ellipse uniquely; endpoints remain physical 3-D points,
    /// ordered by increasing angle around the canonical cylinder axis.
    CylinderSection {
        supports: [OrientedSupportKey; 2],
        endpoints_mm: Option<[PointKey; 2]>,
    },
    /// Regular branch of two nonparallel cylindrical carriers.
    CylinderIntersection {
        supports: [OrientedSupportKey; 2],
        primary_is_second: bool,
        positive_branch: bool,
        endpoints_mm: Option<[PointKey; 2]>,
    },
    /// Complete bounded rational spline, certified on both incident carriers.
    Spline {
        supports: [OrientedSupportKey; 2],
        curve: Box<SplineCurveKey>,
    },
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct AnalyticBoundarySignature {
    /// One entry per connected same-support patch after face-partition collapse.
    pub supports: Vec<OrientedSupportKey>,
    /// Physical boundaries between distinct oriented analytic support patches.
    pub chains: Vec<BoundaryChainKey>,
}

impl AnalyticBoundarySignature {
    /// Endpoints of physical boundary chains, already proven on the source.
    pub(crate) fn boundary_vertices(&self) -> Vec<[f64; 3]> {
        self.chains
            .iter()
            .filter_map(|chain| match chain {
                BoundaryChainKey::Open { endpoints_mm, .. } => Some(*endpoints_mm),
                BoundaryChainKey::Circular { endpoints_mm, .. }
                | BoundaryChainKey::CylinderSection { endpoints_mm, .. }
                | BoundaryChainKey::CylinderIntersection { endpoints_mm, .. } => *endpoints_mm,
                BoundaryChainKey::Spline { curve, .. } => curve.ends(),
            })
            .flatten()
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .filter_map(|p| dequantize_vector(p, POINT_Q_MM))
            .collect()
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct AnalyticBoundaryDiagnostic {
    pub solid_id: u64,
    /// Effective physical recovery budget of the original source body.
    pub recovery_tolerance_mm: f64,
    pub supported: bool,
    pub reason: Option<String>,
    pub signature: Option<AnalyticBoundarySignature>,
}

#[derive(Debug, Clone, Serialize)]
pub struct AnalyticBoundaryComparison {
    pub equivalent: bool,
    pub first: AnalyticBoundaryDiagnostic,
    pub second: AnalyticBoundaryDiagnostic,
}

#[derive(Debug, Clone)]
struct FaceInfo {
    support: OrientedSupportKey,
}

#[derive(Debug, Clone)]
struct EdgeGeometry {
    start: PointKey,
    end: PointKey,
    start_vertex: u64,
    end_vertex: u64,
    parameter_forward: bool,
    curve_id: u64,
    support: CurveSupport,
}

/// One topological edge traversal, after applying `FACE_BOUND.orientation`.
///
/// The underlying `EDGE_CURVE.same_sense` relates its parameter direction to
/// the topological edge; it does not change this face-incidence direction.
#[derive(Debug, Clone, Copy)]
struct CoedgeUse {
    face_index: usize,
    oriented_edge_id: u64,
    effective_forward: bool,
}

#[derive(Debug)]
struct BoundaryGraph {
    faces: Vec<FaceInfo>,
    edge_uses: HashMap<u64, Vec<CoedgeUse>>,
    edge_geometry: HashMap<u64, EdgeGeometry>,
}

#[derive(Debug)]
struct UnionFind {
    parent: Vec<usize>,
}

impl UnionFind {
    fn new(len: usize) -> Self {
        Self {
            parent: (0..len).collect(),
        }
    }

    fn find(&mut self, index: usize) -> usize {
        let mut root = index;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        let mut cursor = index;
        while self.parent[cursor] != root {
            let next = self.parent[cursor];
            self.parent[cursor] = root;
            cursor = next;
        }
        root
    }

    fn union(&mut self, first: usize, second: usize) {
        let first = self.find(first);
        let second = self.find(second);
        if first == second {
            return;
        }
        let (keep, replace) = if first < second {
            (first, second)
        } else {
            (second, first)
        };
        self.parent[replace] = keep;
    }
}

#[must_use = "The analytic boundary comparison is returned for exact-geometry validation."]
pub fn compare_analytic_boundaries(
    first_solid_id: u64,
    first_entities: &[EntityInstance],
    second_solid_id: u64,
    second_entities: &[EntityInstance],
) -> AnalyticBoundaryComparison {
    let first =
        analytic_boundary_diagnostic(first_solid_id, first_entities, &build_index(first_entities));
    let second = analytic_boundary_diagnostic_at_accuracy(
        second_solid_id,
        second_entities,
        &build_index(second_entities),
        first.recovery_tolerance_mm,
    );
    let equivalent = compare_diagnostics(&first, first_entities, &second, second_entities);
    AnalyticBoundaryComparison {
        equivalent,
        first,
        second,
    }
}

/// Compare diagnostics that were independently derived from these exact source
/// entity sections. Reuse the original diagnostic across candidate replays.
pub(crate) fn compare_diagnostics(
    first: &AnalyticBoundaryDiagnostic,
    first_entities: &[EntityInstance],
    second: &AnalyticBoundaryDiagnostic,
    second_entities: &[EntityInstance],
) -> bool {
    match (&first.signature, &second.signature) {
        (Some(a), Some(b)) if a == b => true,
        (Some(a), Some(b))
            if a.supports.len() == b.supports.len() && a.chains.len() == b.chains.len() =>
        {
            let witnesses = |diagnostic: &AnalyticBoundaryDiagnostic,
                             entities: &[EntityInstance]| {
                let mut cells = BoundaryProofContext::tracked(diagnostic.recovery_tolerance_mm);
                let signature = analytic_boundary_signature(
                    diagnostic.solid_id,
                    entities,
                    &build_index(entities),
                    &mut cells,
                )
                .ok()?;
                (diagnostic.signature.as_ref()? == &signature).then_some(cells)
            };
            cell_correspondence::compare(
                a,
                b,
                first.recovery_tolerance_mm,
                || witnesses(first, first_entities),
                || witnesses(second, second_entities),
            )
            .unwrap_or(false)
        }
        _ => false,
    }
}

#[must_use = "The boundary diagnostic is returned for inspection of analytic recovery quality."]
pub(crate) fn analytic_boundary_diagnostic(
    solid_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> AnalyticBoundaryDiagnostic {
    let recovery_tolerance_mm =
        crate::source_accuracy::source_recovery_tolerance_mm(solid_id, entities, index);
    analytic_boundary_diagnostic_at_accuracy(solid_id, entities, index, recovery_tolerance_mm)
}

/// Qualify a candidate using the original source's budget, not the
/// uncertainty metadata of its newly exported STEP representation.
pub(crate) fn analytic_boundary_diagnostic_at_accuracy(
    solid_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    recovery_tolerance_mm: f64,
) -> AnalyticBoundaryDiagnostic {
    match analytic_boundary_signature(
        solid_id,
        entities,
        index,
        &mut BoundaryProofContext::new(recovery_tolerance_mm),
    ) {
        Ok(signature) => AnalyticBoundaryDiagnostic {
            solid_id,
            recovery_tolerance_mm,
            supported: true,
            reason: None,
            signature: Some(signature),
        },
        Err(reason) => AnalyticBoundaryDiagnostic {
            solid_id,
            recovery_tolerance_mm,
            supported: false,
            reason: Some(reason),
            signature: None,
        },
    }
}

/// The broad shape-inspection helper intentionally skips unknown shell
/// entries. A semantic boundary proof cannot do that: the shell's *entire*
/// member list must be a unique, supported set of faces, not a subset obtained
/// by silently ignoring foreign references or duplicate face instances.
fn strict_closed_shell_faces(
    solid_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Result<Vec<u64>, String> {
    let record = index
        .get(&solid_id)
        .and_then(|&position| simple_record(&entities[position]))
        .ok_or_else(|| format!("solid #{solid_id} has no MANIFOLD_SOLID_BREP record"))?;
    if record.name != "MANIFOLD_SOLID_BREP" {
        return Err(format!("solid #{solid_id} is not a MANIFOLD_SOLID_BREP"));
    }
    let Parameter::List(params) = &record.parameter else {
        return Err(format!("solid #{solid_id} has malformed parameters"));
    };
    let shell_id = params
        .get(1)
        .and_then(entity_ref_value)
        .ok_or_else(|| format!("solid #{solid_id} has no referenced shell"))?;
    let shell = index
        .get(&shell_id)
        .and_then(|&position| simple_record(&entities[position]))
        .ok_or_else(|| format!("shell #{shell_id} has no supported record"))?;
    if shell.name != "CLOSED_SHELL" {
        return Err(format!("shell #{shell_id} is not a CLOSED_SHELL"));
    }
    let Parameter::List(shell_params) = &shell.parameter else {
        return Err(format!("shell #{shell_id} has malformed parameters"));
    };
    let Some(Parameter::List(members)) = shell_params.get(1) else {
        return Err(format!("shell #{shell_id} has no face member list"));
    };
    if members.is_empty() {
        return Err(format!("shell #{shell_id} is empty"));
    }
    let mut faces = Vec::with_capacity(members.len());
    let mut seen = BTreeSet::new();
    for member in members {
        let face_id = entity_ref_value(member)
            .ok_or_else(|| format!("shell #{shell_id} has a non-reference member"))?;
        let face = index
            .get(&face_id)
            .and_then(|&position| simple_record(&entities[position]))
            .ok_or_else(|| format!("shell #{shell_id} references absent face #{face_id}"))?;
        if !matches!(face.name.as_str(), "ADVANCED_FACE" | "FACE_SURFACE") {
            return Err(format!(
                "shell #{shell_id} references non-face member #{face_id}"
            ));
        }
        if !seen.insert(face_id) {
            return Err(format!("shell #{shell_id} repeats face #{face_id}"));
        }
        faces.push(face_id);
    }
    Ok(faces)
}

fn analytic_boundary_signature(
    solid_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    cells: &mut BoundaryProofContext,
) -> Result<AnalyticBoundarySignature, String> {
    let tolerance_mm = cells.tolerance_mm();
    let face_ids = strict_closed_shell_faces(solid_id, entities, index)?;

    let graph = collect_boundary_graph(&face_ids, entities, index, cells)?;
    let (mut union_find, component_support) = merge_support_components(&graph)?;
    let groups = group_physical_boundaries(
        &graph,
        &mut union_find,
        &component_support,
        entities,
        index,
        cells,
    )?;

    let mut chains = Vec::new();
    for ((supports, curve), pieces) in groups.splines {
        spline_strip::complete_profile_cover(&curve, &pieces)
            .ok_or("incomplete or overlapping spline boundary coverage")?;
        chains.push(BoundaryChainKey::Spline { supports, curve });
    }
    for (supports, segments) in groups.linear {
        chains.extend(normalize_linear_chains(&supports, &segments, tolerance_mm)?);
    }
    for ((supports, locus), arcs) in groups.circular {
        chains.extend(
            bounded::normalize_arcs(&supports, &locus, &arcs, tolerance_mm)
                .map_err(|reason| format!("{reason}: {supports:?}, {locus:?}, {arcs:?}"))?,
        );
    }
    for (supports, arcs) in groups.cylinder_sections {
        chains.extend(bounded::normalize_cylinder_sections(
            &supports,
            &arcs,
            tolerance_mm,
        )?);
    }
    for ((supports, key), arcs) in groups.cylinder_intersections {
        chains.extend(bounded::normalize_intersections(
            &supports,
            key,
            &arcs,
            tolerance_mm,
        )?);
    }
    chains.sort();

    let mut supports = component_support.into_values().collect::<Vec<_>>();
    supports.sort();
    prove_all_supports_are_bounded(&supports, &chains)?;

    Ok(AnalyticBoundarySignature { supports, chains })
}

/// An `EDGE_LOOP` is ordered. Consecutive `ORIENTED_EDGE` uses must meet at
/// the *same topological vertex*, including the closing last-to-first pair.
/// Coincident coordinates do not repair disconnected vertex identities.
fn validate_face_loop_vertices(face_id: u64, boundary: &brep::FaceLoop) -> Result<(), String> {
    let edges = &boundary.edges;
    if edges.is_empty() {
        return Err(format!(
            "face #{face_id} boundary #{} is an empty EDGE_LOOP",
            boundary.bound_id
        ));
    }
    for (index, edge) in edges.iter().enumerate() {
        let next = &edges[(index + 1) % edges.len()];
        if edge.end_vertex != next.start_vertex {
            return Err(format!(
                "face #{face_id} boundary #{} disconnects between edges #{} and #{}",
                boundary.bound_id, edge.oriented_edge_id, next.oriented_edge_id
            ));
        }
    }
    Ok(())
}

// parameter_forward indicates agreement (XNOR) between the
// ORIENTED_EDGE orientation and EDGE_CURVE.same_sense. Recover the topological edge use,
// then apply the FACE_BOUND flag, which reverses its implicit oriented edges
// when false (ISO 10303-42, face_bound). Face_surface.same_sense sets the
// face's geometric normal; it does not independently reverse this traversal.
const fn effective_coedge_forward(edge: &brep::OrientedEdgeUse, bound_orientation: bool) -> bool {
    (edge.parameter_forward == edge.curve_same_sense) == bound_orientation
}

fn collect_boundary_graph(
    face_ids: &[u64],
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    cells: &mut BoundaryProofContext,
) -> Result<BoundaryGraph, String> {
    let mut faces = Vec::with_capacity(face_ids.len());
    let mut edge_uses = HashMap::<u64, Vec<CoedgeUse>>::new();
    // An ORIENTED_EDGE instance is a use, and may occur only once in an
    // oriented CLOSED_SHELL, even when both uses refer to the same edge.
    let mut seen_oriented_edges = BTreeSet::<u64>::new();
    let mut edge_geometry = HashMap::<u64, EdgeGeometry>::new();

    for (face_index, face_id) in face_ids.iter().copied().enumerate() {
        let support = oriented_support_key(face_id, entities, index, cells)
            .ok_or_else(|| format!("face #{face_id} has no supported oriented analytic carrier"))?;
        let loops = brep::face_loops(face_id, entities, index)
            .ok_or_else(|| format!("face #{face_id} has unsupported boundary topology"))?;
        if loops.is_empty() {
            return Err(format!("face #{face_id} has no boundary loops"));
        }

        for boundary in &loops {
            validate_face_loop_vertices(face_id, boundary)?;
        }
        for boundary in &loops {
            for edge in &boundary.edges {
                if !seen_oriented_edges.insert(edge.oriented_edge_id) {
                    return Err(format!(
                        "ORIENTED_EDGE #{} is reused in the shell",
                        edge.oriented_edge_id
                    ));
                }
                edge_uses.entry(edge.edge_id).or_default().push(CoedgeUse {
                    face_index,
                    oriented_edge_id: edge.oriented_edge_id,
                    effective_forward: effective_coedge_forward(edge, boundary.orientation),
                });
                let geometry = EdgeGeometry {
                    start: cells
                        .point(edge.start_mm)
                        .ok_or_else(|| format!("edge #{} has non-finite start", edge.edge_id))?,
                    end: cells
                        .point(edge.end_mm)
                        .ok_or_else(|| format!("edge #{} has non-finite end", edge.edge_id))?,
                    start_vertex: edge.start_vertex,
                    end_vertex: edge.end_vertex,
                    parameter_forward: edge.parameter_forward,
                    curve_id: edge.curve_id,
                    support: edge.support.clone(),
                };
                validate_or_insert_edge_geometry(edge.edge_id, geometry, &mut edge_geometry)?;
            }
        }
        faces.push(FaceInfo { support });
    }

    Ok(BoundaryGraph {
        faces,
        edge_uses,
        edge_geometry,
    })
}

fn validate_or_insert_edge_geometry(
    edge_id: u64,
    geometry: EdgeGeometry,
    edge_geometry: &mut HashMap<u64, EdgeGeometry>,
) -> Result<(), String> {
    let Some(existing) = edge_geometry.get(&edge_id) else {
        edge_geometry.insert(edge_id, geometry);
        return Ok(());
    };
    let same = existing.start == geometry.start
        && existing.end == geometry.end
        && existing.start_vertex == geometry.start_vertex
        && existing.end_vertex == geometry.end_vertex;
    let reversed = existing.start == geometry.end
        && existing.end == geometry.start
        && existing.start_vertex == geometry.end_vertex
        && existing.end_vertex == geometry.start_vertex;
    if !(same && existing.parameter_forward == geometry.parameter_forward
        || reversed && existing.parameter_forward != geometry.parameter_forward)
    {
        return Err(format!(
            "edge #{edge_id} has inconsistent endpoint geometry"
        ));
    }
    if existing.curve_id != geometry.curve_id || existing.support != geometry.support {
        return Err(format!("edge #{edge_id} has inconsistent curve geometry"));
    }
    Ok(())
}

fn merge_support_components(
    graph: &BoundaryGraph,
) -> Result<(UnionFind, HashMap<usize, OrientedSupportKey>), String> {
    let mut union_find = UnionFind::new(graph.faces.len());
    // A closed, orientable B-rep has precisely two COEDGE occurrences per
    // topological edge, including seams used twice by the same face. Checking
    // merely the number of distinct incident faces misses duplicate coedges
    // (e.g. [face0, face1, face0]), which can spuriously preserve a boundary
    // signature despite non-manifold topology. Check raw use multiplicity.
    // Sort by STEP edge id so malformed models get stable diagnostics.
    let mut edge_uses = graph.edge_uses.iter().collect::<Vec<_>>();
    edge_uses.sort_unstable_by_key(|(edge_id, _)| **edge_id);
    for (edge_id, attached) in edge_uses {
        if attached.len() != 2 {
            return Err(format!(
                "edge #{edge_id} has {} uses; a closed boundary needs exactly two",
                attached.len()
            ));
        }
        let [first, second] = [attached[0], attached[1]];
        if first.face_index >= graph.faces.len() || second.face_index >= graph.faces.len() {
            return Err(format!("edge #{edge_id} references a missing face"));
        }
        if first.oriented_edge_id == second.oriented_edge_id {
            return Err(format!(
                "edge #{edge_id} reuses ORIENTED_EDGE #{}",
                first.oriented_edge_id
            ));
        }
        if first.effective_forward == second.effective_forward {
            return Err(format!(
                "edge #{edge_id} has two coedges with the same effective orientation"
            ));
        }
        if first.face_index != second.face_index
            && graph.faces[first.face_index].support == graph.faces[second.face_index].support
        {
            union_find.union(first.face_index, second.face_index);
        }
    }

    let mut component_support = HashMap::<usize, OrientedSupportKey>::new();
    for (face_index, face) in graph.faces.iter().enumerate() {
        let root = union_find.find(face_index);
        if let Some(existing) = component_support.get(&root) {
            if existing != &face.support {
                return Err("same-support merge crossed an oriented support".to_owned());
            }
        } else {
            component_support.insert(root, face.support.clone());
        }
    }
    Ok((union_find, component_support))
}

const fn curve_description(curve: Option<&CurveSupport>) -> &'static str {
    match curve {
        Some(CurveSupport::Line(_)) => "line",
        Some(CurveSupport::Circle(_)) => "circle",
        Some(CurveSupport::BSpline(_)) => "spline",
        Some(CurveSupport::Other { .. }) | None => "other",
    }
}

fn group_physical_boundaries(
    graph: &BoundaryGraph,
    union_find: &mut UnionFind,
    component_support: &HashMap<usize, OrientedSupportKey>,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    cells: &mut BoundaryProofContext,
) -> Result<PhysicalBoundaryGroups, String> {
    let tolerance_mm = cells.tolerance_mm();
    let mut rejected = Vec::new();
    let mut groups = PhysicalBoundaryGroups::default();
    let mut edge_uses = graph.edge_uses.iter().collect::<Vec<_>>();
    edge_uses.sort_unstable_by_key(|(id, _)| **id);
    for (edge_id, attached) in edge_uses {
        let unique_faces = attached
            .iter()
            .map(|edge_use| edge_use.face_index)
            .collect::<BTreeSet<_>>();
        let roots = unique_faces
            .iter()
            .copied()
            .map(|face_index| union_find.find(face_index))
            .collect::<BTreeSet<_>>();
        if roots.len() == 1 {
            if attached.len() >= 2 {
                continue;
            }
            return Err(format!("edge #{edge_id} is open"));
        }
        if roots.len() != 2 || unique_faces.len() != 2 {
            return Err(format!("edge #{edge_id} has unsupported incidence"));
        }

        let roots = roots.into_iter().collect::<Vec<_>>();
        let first = component_support
            .get(&roots[0])
            .ok_or_else(|| "missing first component support".to_owned())?
            .clone();
        let second = component_support
            .get(&roots[1])
            .ok_or_else(|| "missing second component support".to_owned())?
            .clone();
        let supports = sorted_pair(first, second);
        let geometry = graph
            .edge_geometry
            .get(edge_id)
            .ok_or_else(|| format!("edge #{edge_id} has no geometry"))?;
        let loci = supports.each_ref().map(support_locus_key);
        let curve = resolve_geometric_curve_support(geometry.curve_id, entities, index);
        let classified = curve.as_ref().map_or_else(
            || {
                // A source exporter can declare an exact elliptical trim
                // self-intersecting. Keep ordinary recognizers strict; only
                // accept such geometry through the full angular certificate.
                let explicit =
                    brep::curve_geometry_for_incidence_proof(geometry.curve_id, entities, index);
                bounded::certify_flagged_angular_section(geometry, &explicit, &loci, tolerance_mm)
            },
            |curve| bounded::classify(geometry, curve, &loci, cells),
        );
        match classified {
            Some(bounded::BoundedEdge::Line) => groups
                .linear
                .entry(supports)
                .or_insert_with(Vec::new)
                .push((geometry.start, geometry.end)),
            Some(bounded::BoundedEdge::Circle(locus, arc)) => groups
                .circular
                .entry((supports, locus))
                .or_insert_with(Vec::new)
                .push(arc),
            Some(bounded::BoundedEdge::CylinderSection(arc)) => groups
                .cylinder_sections
                .entry(supports)
                .or_default()
                .push(arc),
            Some(bounded::BoundedEdge::CylinderIntersection(key, arc)) => groups
                .cylinder_intersections
                .entry((supports, key))
                .or_default()
                .push(arc),
            Some(bounded::BoundedEdge::Spline(piece)) => groups
                .splines
                .entry((supports, piece.profile))
                .or_default()
                .push(piece.interval),
            None if curve.is_none() => rejected.push(format!("#{edge_id}: unresolved curve")),
            None => {
                rejected.push(format!(
                    "#{edge_id}: {} on {loci:?}",
                    curve_description(curve.as_ref())
                ));
            }
        }
    }
    if !rejected.is_empty() {
        return Err(format!(
            "{} uncertified physical edges: {}",
            rejected.len(),
            rejected
                .iter()
                .take(16)
                .cloned()
                .collect::<Vec<_>>()
                .join("; ")
        ));
    }
    Ok(groups)
}

fn prove_all_supports_are_bounded(
    supports: &[OrientedSupportKey],
    chains: &[BoundaryChainKey],
) -> Result<(), String> {
    let used_supports = chains
        .iter()
        .flat_map(|chain| match chain {
            BoundaryChainKey::Open { supports, .. }
            | BoundaryChainKey::Circular { supports, .. }
            | BoundaryChainKey::CylinderSection { supports, .. }
            | BoundaryChainKey::CylinderIntersection { supports, .. }
            | BoundaryChainKey::Spline { supports, .. } => supports.iter(),
        })
        .cloned()
        .collect::<BTreeSet<_>>();
    if supports
        .iter()
        .any(|support| !used_supports.contains(support))
    {
        return Err("analytic support component has no physical boundary".to_owned());
    }
    Ok(())
}

/// A linear chain must cover one straight interval exactly once. Sorting
/// only endpoints would otherwise collapse a bent path or backtracking
/// sequence into the same signature as a single line.
fn normalize_linear_chains(
    supports: &[OrientedSupportKey; 2],
    segments: &[(PointKey, PointKey)],
    tolerance_mm: f64,
) -> Result<Vec<BoundaryChainKey>, String> {
    let mut adjacency = BTreeMap::<PointKey, Vec<usize>>::new();
    for (index, &(start, end)) in segments.iter().enumerate() {
        if start == end {
            return Err("collapsed linear edge".into());
        }
        adjacency.entry(start).or_default().push(index);
        adjacency.entry(end).or_default().push(index);
    }
    if adjacency.values().any(|edges| edges.len() > 2) {
        return Err("linear boundary graph branches".into());
    }
    let mut visited = vec![false; segments.len()];
    let mut result = Vec::new();
    let mut spans = Vec::new();
    for (&start, incident) in &adjacency {
        let [seed] = incident.as_slice() else {
            continue;
        };
        if visited[*seed] {
            continue;
        }
        let mut path = vec![start];
        let mut current = start;
        let mut index = *seed;
        loop {
            if visited[index] {
                return Err("repeated linear boundary".into());
            }
            visited[index] = true;
            let (first, second) = segments[index];
            current = if first == current { second } else { first };
            path.push(current);
            let Some(next) = adjacency[&current].iter().copied().find(|&i| i != index) else {
                break;
            };
            index = next;
        }
        let from = dequantize_vector(start, POINT_Q_MM).ok_or("invalid linear start")?;
        let to = dequantize_vector(current, POINT_Q_MM).ok_or("invalid linear end")?;
        let chord = sub(to, from);
        let direction = normalize(chord, 0.).ok_or("zero-length linear chain")?;
        let mut previous = f64::NEG_INFINITY;
        for point in path {
            let offset = sub(
                dequantize_vector(point, POINT_Q_MM).ok_or("invalid linear vertex")?,
                from,
            );
            let projection = dot(offset, direction);
            if projection <= previous || norm(cross(offset, direction)) > tolerance_mm {
                return Err("linear chain bends or backtracks".into());
            }
            previous = projection;
        }
        let length = norm(chord);
        for &(other_start, other_end) in &spans {
            let a = sub(other_start, from);
            let b = sub(other_end, from);
            if norm(cross(a, direction)) <= POINT_Q_MM && norm(cross(b, direction)) <= POINT_Q_MM {
                let first = dot(a, direction);
                let second = dot(b, direction);
                let overlap = first.max(second).min(length) - first.min(second).max(0.);
                if overlap > DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm {
                    return Err("overlapping linear boundary intervals".into());
                }
            }
        }
        spans.push((from, to));
        let mut endpoints_mm = [start, current];
        endpoints_mm.sort_unstable();
        result.push(BoundaryChainKey::Open {
            supports: supports.clone(),
            endpoints_mm,
        });
    }
    if visited.iter().any(|&value| !value) {
        return Err("closed linear boundary cycle".into());
    }
    Ok(result)
}

fn support_locus_key(support: &OrientedSupportKey) -> SupportLocusKey {
    match support {
        OrientedSupportKey::Plane {
            normal, offset_mm, ..
        } => SupportLocusKey::Plane {
            normal: *normal,
            offset_mm: *offset_mm,
        },
        OrientedSupportKey::Cylinder {
            axis,
            closest_mm,
            radius_mm,
            ..
        } => SupportLocusKey::Cylinder {
            axis: *axis,
            closest_mm: *closest_mm,
            radius_mm: *radius_mm,
        },
        OrientedSupportKey::Cone {
            apex_mm,
            axis,
            slope,
            positive_nappe,
            ..
        } => SupportLocusKey::Cone {
            apex_mm: *apex_mm,
            axis: *axis,
            slope: *slope,
            positive_nappe: *positive_nappe,
        },
        OrientedSupportKey::Sphere {
            center_mm,
            radius_mm,
            ..
        } => SupportLocusKey::Sphere {
            center_mm: *center_mm,
            radius_mm: *radius_mm,
        },
        OrientedSupportKey::Torus {
            center_mm,
            axis,
            major_radius_mm,
            minor_radius_mm,
            ..
        } => SupportLocusKey::Torus {
            center_mm: *center_mm,
            axis: *axis,
            major_radius_mm: *major_radius_mm,
            minor_radius_mm: *minor_radius_mm,
        },
        OrientedSupportKey::SplineStrip { strip, .. } => SupportLocusKey::SplineStrip {
            strip: strip.clone(),
        },
    }
}

/// A topological edge with one shared start/end vertex can represent a whole
/// periodic circle, not a zero-length segment. Admit that topology only when
/// the underlying geometry is an untrimmed circle with positive radius and the
/// vertex demonstrably lies on that circle. Arbitrary closed splines, lines,
/// and coincident endpoints do not establish a complete periodic traversal.
#[cfg(test)]
fn edge_is_proven_closed_circle(
    edge: &EdgeGeometry,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> bool {
    const LOCUS_TOLERANCE_MM: f64 = TEST_BOUNDARY_TOL_MM;
    if edge.start_vertex != edge.end_vertex {
        return false;
    }
    let circle = match &edge.support {
        CurveSupport::Circle(circle) => Some(*circle),
        CurveSupport::Other { .. } => {
            match resolve_geometric_curve_support(edge.curve_id, entities, index) {
                Some(CurveSupport::Circle(circle)) => Some(circle),
                _ => None,
            }
        }
        CurveSupport::Line(_) | CurveSupport::BSpline(_) => None,
    };
    let Some(circle) = circle else {
        return false;
    };
    let Some(point) = dequantize_vector(edge.start, POINT_Q_MM) else {
        return false;
    };
    let Some(normal) = normalize(circle.normal, 0.0) else {
        return false;
    };
    let delta = sub(point, circle.center_mm);
    dot(normal, delta).abs() <= LOCUS_TOLERANCE_MM
        && (norm(delta) - circle.radius_mm).abs() <= LOCUS_TOLERANCE_MM
}

fn resolve_geometric_curve_support(
    curve_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Option<CurveSupport> {
    let mut current = curve_id;
    let mut seen = BTreeSet::new();
    for _ in 0..8 {
        if !seen.insert(current) {
            return None;
        }
        let support = brep::curve_support(current, entities, index);
        if !matches!(support, CurveSupport::Other { .. }) {
            return Some(support);
        }
        let record = simple_record(&entities[*index.get(&current)?])?;
        if !matches!(
            record.name.as_str(),
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE"
        ) {
            return None;
        }
        let Parameter::List(params) = &record.parameter else {
            return None;
        };
        current = entity_ref_value(params.get(1)?)?;
    }
    None
}

fn bspline_line_support(spline: &BSplineSupport, tolerance_mm: f64) -> Option<brep::LineSupport> {
    if spline.control_points_mm.len() < 2 {
        return None;
    }
    match &spline.weights {
        Some(weights)
            if weights.len() == spline.control_points_mm.len()
                && weights
                    .iter()
                    .all(|weight| weight.is_finite() && *weight > 0.0) => {}
        Some(_) => return None,
        None => {}
    }
    let origin = spline.control_points_mm[0];
    let farthest = spline
        .control_points_mm
        .iter()
        .copied()
        .max_by(|first, second| distance(origin, *first).total_cmp(&distance(origin, *second)))?;
    let direction = normalize(sub(farthest, origin), POINT_Q_MM)?;
    if spline
        .control_points_mm
        .iter()
        .any(|point| norm(cross(sub(*point, origin), direction)) > tolerance_mm)
    {
        return None;
    }
    Some(brep::LineSupport {
        origin_mm: origin,
        direction,
    })
}

/// Decode the same canonical physical cone coordinates for line, circle and
/// rational spline certificates. A zero or nonfinite quantized slope cannot
/// establish a regular two-dimensional carrier.
fn dequantize_cone(
    apex_mm: PointKey,
    axis: [i64; 3],
    slope: i64,
) -> Option<([f64; 3], [f64; 3], f64)> {
    if slope <= 0 {
        return None;
    }
    let apex = dequantize_vector(apex_mm, POINT_Q_MM)?;
    let axis = dequantize_vector(axis, DIRECTION_Q)?;
    let slope = slope.to_f64()? * DIRECTION_Q;
    (slope.is_finite() && slope > 0.0).then_some((apex, axis, slope))
}

/// Return the plane's circular cross-section of either a cylinder or a
/// single cone nappe. An oblique plane is left to a different curve
/// certificate; fitting a circle from samples is not sufficient.
fn circle_section_of_plane_and_support(
    plane: &SupportLocusKey,
    other: &SupportLocusKey,
) -> Option<([f64; 3], [f64; 3], f64)> {
    const ANGULAR_TOLERANCE: f64 = 4.0 * DIRECTION_Q;
    let SupportLocusKey::Plane { normal, offset_mm } = plane else {
        return None;
    };
    let normal = dequantize_vector(*normal, DIRECTION_Q)?;
    let offset = dequantize_scalar(*offset_mm)?;
    match other {
        SupportLocusKey::Cylinder {
            axis,
            closest_mm,
            radius_mm,
        } => {
            let axis = dequantize_vector(*axis, DIRECTION_Q)?;
            if norm(cross(normal, axis)) > ANGULAR_TOLERANCE {
                return None;
            }
            let closest = dequantize_vector(*closest_mm, POINT_Q_MM)?;
            let radius = dequantize_scalar(*radius_mm)?;
            let denominator = dot(normal, axis);
            if denominator.abs() <= ANGULAR_TOLERANCE {
                return None;
            }
            let center = add(
                closest,
                mul(axis, (offset - dot(normal, closest)) / denominator),
            );
            Some((center, axis, radius))
        }
        SupportLocusKey::Cone {
            apex_mm,
            axis,
            slope,
            positive_nappe,
        } => {
            let (apex, axis, slope) = dequantize_cone(*apex_mm, *axis, *slope)?;
            if norm(cross(normal, axis)) > ANGULAR_TOLERANCE {
                return None;
            }
            let denominator = dot(normal, axis);
            if denominator.abs() <= ANGULAR_TOLERANCE {
                return None;
            }
            let axial = (offset - dot(normal, apex)) / denominator;
            let signed = if *positive_nappe { axial } else { -axial };
            let radius = axial.abs() * slope;
            if signed <= 0.0 || radius <= POINT_Q_MM || !radius.is_finite() {
                return None;
            }
            Some((add(apex, mul(axis, axial)), axis, radius))
        }
        SupportLocusKey::Plane { .. }
        | SupportLocusKey::Sphere { .. }
        | SupportLocusKey::Torus { .. }
        | SupportLocusKey::SplineStrip { .. } => None,
    }
}

#[cfg(test)]
fn bspline_is_circular_section_of_supports(
    spline: &BSplineSupport,
    loci: &[SupportLocusKey; 2],
) -> bool {
    const LOCUS_TOLERANCE_MM: f64 = TEST_BOUNDARY_TOL_MM;
    let section = circle_section_of_plane_and_support(&loci[0], &loci[1])
        .or_else(|| circle_section_of_plane_and_support(&loci[1], &loci[0]));
    let Some((center, axis, radius)) = section else {
        return false;
    };
    certify_rational_bspline_circle(spline, center, axis, radius, LOCUS_TOLERANCE_MM) == Some(true)
}

/// A point on the single physical cone nappe. Checking a quadratic cone
/// equation alone would incorrectly identify both nappes as one carrier.
fn point_lies_on_cone_nappe(point: [f64; 3], locus: &SupportLocusKey, tolerance_mm: f64) -> bool {
    let SupportLocusKey::Cone {
        apex_mm,
        axis,
        slope,
        positive_nappe,
    } = locus
    else {
        return false;
    };
    let Some((apex, axis, slope)) = dequantize_cone(*apex_mm, *axis, *slope) else {
        return false;
    };
    let delta = sub(point, apex);
    let axial = dot(delta, axis);
    let signed_axial = if *positive_nappe { axial } else { -axial };
    if !signed_axial.is_finite() || signed_axial <= 0.0 {
        return false;
    }
    let radial = sub(delta, mul(axis, axial));
    signed_axial.mul_add(-slope, norm(radial)).abs() <= tolerance_mm
}

/// A linear STEP edge is *bounded* by its two topological vertices. For cones,
/// proving that the infinite line passes through an apex is insufficient:
/// verify that both endpoints and their midpoint lie on the same nappe, and
/// that the declared geometric line actually contains those endpoints.
fn line_segment_lies_on_cone(
    line: brep::LineSupport,
    endpoints_mm: [PointKey; 2],
    locus: &SupportLocusKey,
    tolerance_mm: f64,
) -> bool {
    const ANGULAR_TOLERANCE: f64 = 4.0 * DIRECTION_Q;
    let Some(start) = dequantize_vector(endpoints_mm[0], POINT_Q_MM) else {
        return false;
    };
    let Some(end) = dequantize_vector(endpoints_mm[1], POINT_Q_MM) else {
        return false;
    };
    let Some(geometric_direction) = normalize(line.direction, 0.0) else {
        return false;
    };
    let Some(chord_direction) = normalize(sub(end, start), POINT_Q_MM) else {
        return false;
    };
    if norm(cross(chord_direction, geometric_direction)) > ANGULAR_TOLERANCE
        || norm(cross(sub(start, line.origin_mm), geometric_direction)) > tolerance_mm
    {
        return false;
    }
    point_lies_on_cone_nappe(start, locus, tolerance_mm)
        && point_lies_on_cone_nappe(end, locus, tolerance_mm)
        && point_lies_on_cone_nappe(mul(add(start, end), 0.5), locus, tolerance_mm)
}

fn support_pair_can_intersect(loci: &[SupportLocusKey; 2], tolerance_mm: f64) -> bool {
    const ANGULAR_TOLERANCE: f64 = 4.0 * DIRECTION_Q;
    match (&loci[0], &loci[1]) {
        (
            SupportLocusKey::Plane { normal: first, .. },
            SupportLocusKey::Plane { normal: second, .. },
        ) => {
            let Some(first) = dequantize_vector(*first, DIRECTION_Q) else {
                return false;
            };
            let Some(second) = dequantize_vector(*second, DIRECTION_Q) else {
                return false;
            };
            norm(cross(first, second)) > ANGULAR_TOLERANCE
        }
        (
            SupportLocusKey::Plane { normal, offset_mm },
            SupportLocusKey::Cylinder {
                axis,
                closest_mm,
                radius_mm,
            },
        )
        | (
            SupportLocusKey::Cylinder {
                axis,
                closest_mm,
                radius_mm,
            },
            SupportLocusKey::Plane { normal, offset_mm },
        ) => {
            let Some(normal) = dequantize_vector(*normal, DIRECTION_Q) else {
                return false;
            };
            let Some(axis) = dequantize_vector(*axis, DIRECTION_Q) else {
                return false;
            };
            if dot(normal, axis).abs() > ANGULAR_TOLERANCE {
                return true;
            }
            let Some(closest) = dequantize_vector(*closest_mm, POINT_Q_MM) else {
                return false;
            };
            let Some(offset) = dequantize_scalar(*offset_mm) else {
                return false;
            };
            let Some(radius) = dequantize_scalar(*radius_mm) else {
                return false;
            };
            (dot(normal, closest) - offset).abs() <= radius + tolerance_mm
        }
        (SupportLocusKey::Cone { .. }, SupportLocusKey::Plane { .. })
        | (SupportLocusKey::Plane { .. }, SupportLocusKey::Cone { .. }) => {
            // Conservative feasibility prefilter. The *actual* curve has to
            // prove global incidence on both surfaces before acceptance.
            true
        }
        (SupportLocusKey::Cylinder { .. }, SupportLocusKey::Cylinder { .. })
        | (SupportLocusKey::Cone { .. }, SupportLocusKey::Cone { .. })
        | (SupportLocusKey::Cylinder { .. }, SupportLocusKey::Cone { .. })
        | (SupportLocusKey::Cone { .. }, SupportLocusKey::Cylinder { .. })
        | (
            SupportLocusKey::Sphere { .. }
            | SupportLocusKey::Torus { .. }
            | SupportLocusKey::SplineStrip { .. },
            _,
        )
        | (
            _,
            SupportLocusKey::Sphere { .. }
            | SupportLocusKey::Torus { .. }
            | SupportLocusKey::SplineStrip { .. },
        ) => loci[0] != loci[1],
    }
}

fn line_lies_on_support(
    line: brep::LineSupport,
    support: &SupportLocusKey,
    tolerance_mm: f64,
) -> bool {
    const ANGULAR_TOLERANCE: f64 = 4.0 * DIRECTION_Q;
    let Some(direction) = normalize(line.direction, 0.0) else {
        return false;
    };
    match support {
        SupportLocusKey::Plane { normal, offset_mm } => {
            let Some(normal) = dequantize_vector(*normal, DIRECTION_Q) else {
                return false;
            };
            let Some(offset) = dequantize_scalar(*offset_mm) else {
                return false;
            };
            (dot(normal, line.origin_mm) - offset).abs() <= tolerance_mm
                && dot(normal, direction).abs() <= ANGULAR_TOLERANCE
        }
        SupportLocusKey::Cylinder {
            axis,
            closest_mm,
            radius_mm,
        } => {
            let Some(axis) = dequantize_vector(*axis, DIRECTION_Q) else {
                return false;
            };
            let Some(closest) = dequantize_vector(*closest_mm, POINT_Q_MM) else {
                return false;
            };
            let Some(radius) = dequantize_scalar(*radius_mm) else {
                return false;
            };
            let delta = sub(line.origin_mm, closest);
            let radial = sub(delta, mul(axis, dot(delta, axis)));
            norm(cross(direction, axis)) <= ANGULAR_TOLERANCE
                && (norm(radial) - radius).abs() <= tolerance_mm
        }
        SupportLocusKey::SplineStrip { strip } => {
            spline_strip::line_on_strip(line, strip, tolerance_mm)
        }
        SupportLocusKey::Cone { .. }
        | SupportLocusKey::Sphere { .. }
        | SupportLocusKey::Torus { .. } => false,
    }
}

fn circle_lies_on_support(
    circle: brep::CircleSupport,
    support: &SupportLocusKey,
    tolerance_mm: f64,
) -> bool {
    const ANGULAR_TOLERANCE: f64 = 4.0 * DIRECTION_Q;
    let Some(normal) = normalize(circle.normal, 0.0) else {
        return false;
    };
    match support {
        SupportLocusKey::Plane {
            normal: plane_normal,
            offset_mm,
        } => {
            let Some(plane_normal) = dequantize_vector(*plane_normal, DIRECTION_Q) else {
                return false;
            };
            let Some(offset) = dequantize_scalar(*offset_mm) else {
                return false;
            };
            norm(cross(normal, plane_normal)) <= ANGULAR_TOLERANCE
                && (dot(plane_normal, circle.center_mm) - offset).abs() <= tolerance_mm
        }
        SupportLocusKey::Cylinder {
            axis,
            closest_mm,
            radius_mm,
        } => {
            let Some(axis) = dequantize_vector(*axis, DIRECTION_Q) else {
                return false;
            };
            let Some(closest) = dequantize_vector(*closest_mm, POINT_Q_MM) else {
                return false;
            };
            let Some(radius) = dequantize_scalar(*radius_mm) else {
                return false;
            };
            let delta = sub(circle.center_mm, closest);
            let radial_center = sub(delta, mul(axis, dot(delta, axis)));
            norm(cross(normal, axis)) <= ANGULAR_TOLERANCE
                && norm(radial_center) <= tolerance_mm
                && (circle.radius_mm - radius).abs() <= tolerance_mm
        }
        SupportLocusKey::Cone {
            apex_mm,
            axis,
            slope,
            positive_nappe,
        } => {
            let Some((apex, axis, slope)) = dequantize_cone(*apex_mm, *axis, *slope) else {
                return false;
            };
            let delta = sub(circle.center_mm, apex);
            let axial = dot(delta, axis);
            let signed_axial = if *positive_nappe { axial } else { -axial };
            let radial_center = sub(delta, mul(axis, axial));
            signed_axial > 0.0
                && norm(cross(normal, axis)) <= ANGULAR_TOLERANCE
                && norm(radial_center) <= tolerance_mm
                && signed_axial.mul_add(-slope, circle.radius_mm).abs() <= tolerance_mm
        }
        SupportLocusKey::Sphere { .. } | SupportLocusKey::Torus { .. } => {
            bounded::circle_on_curved_support(circle, support, tolerance_mm)
        }
        SupportLocusKey::SplineStrip { .. } => false,
    }
}

fn dequantize_scalar(value: i64) -> Option<f64> { Some(value.to_f64()? * SCALAR_Q_MM) }

fn dequantize_vector(vector: [i64; 3], quantum: f64) -> Option<[f64; 3]> {
    Some([
        vector[0].to_f64()? * quantum,
        vector[1].to_f64()? * quantum,
        vector[2].to_f64()? * quantum,
    ])
}

/// The constructive surface classifier preserves exact extrusion
/// parameters, including when the spline's profile is a straight line.
/// A source-boundary certificate, instead, needs the *geometric locus*.
/// Prefer an independently certified plane for those doubly representable
/// surfaces only when the planar model explains the control net at least
/// as well as the extrusion, up to numerical noise. The physical recovery
/// allowance is not permission to discard a better-supported curved carrier.
fn boundary_surface_support(
    surface_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
) -> SurfaceSupport {
    let constructive = brep::surface_support(surface_id, entities, index, tolerance_mm);
    if let SurfaceSupport::SplineExtrusion(ref strip) = constructive
        && let Some(plane) = crate::surface_recovery::analyze_planar_surface(
            surface_id,
            entities,
            index,
            tolerance_mm,
        )
        && plane.max_residual_mm
            <= strip.max_residual_mm + DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm
    {
        return SurfaceSupport::Plane(brep::PlaneSupport {
            origin_mm: plane.origin_mm,
            normal: plane.normal,
            max_residual_mm: plane.max_residual_mm,
        });
    }
    constructive
}

/// Choose the sign in the *same quantized space* used by the boundary
/// signature. Raw floating-point dominant-component ties can flip the
/// canonical direction of a 45-degree plane under an equivalent rechart.
/// Keep the signed original vector for physical offset/axis calculations.
fn canonical_boundary_direction(raw: [f64; 3]) -> Option<([f64; 3], [i64; 3])> {
    let key = vector_key(raw, DIRECTION_Q)?;
    let dominant = key
        .iter()
        .max_by_key(|component| component.unsigned_abs())?;
    if *dominant == 0 {
        return None;
    }
    if *dominant < 0 {
        Some((mul(raw, -1.0), key.map(|component| -component)))
    } else {
        Some((raw, key))
    }
}

/// A complete nonplanar polynomial patch cannot be obtained by trimming
/// and combining only planes and elliptic cylinders. This is negative
/// evidence for analytic-only material candidates, never admission proof.
pub(crate) fn requires_nonplanar_polynomial_carrier(
    face_ids: &[u64],
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
) -> bool {
    face_ids.iter().any(|&face_id| {
        let Some(surface_id) = brep::face_surface(face_id, entities, index) else {
            return false;
        };
        let forward = match brep::face_sense(face_id, entities, index).as_deref() {
            Some("T") => true,
            Some("F") => false,
            _ => return false,
        };
        spline_strip::has_nonplanar_polynomial_patch(
            face_id,
            surface_id,
            forward,
            entities,
            index,
            tolerance_mm,
        )
    })
}

fn spline_profile_is_polynomial(surface: &SplineExtrusionSupport) -> bool {
    surface.profile.weights.as_ref().is_none_or(|weights| {
        weights
            .windows(2)
            .all(|pair| pair[0].to_bits() == pair[1].to_bits())
    })
}

fn oriented_support_key(
    face_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    cells: &mut BoundaryProofContext,
) -> Option<OrientedSupportKey> {
    let tolerance_mm = cells.tolerance_mm();
    let surface_id = brep::face_surface(face_id, entities, index)?;
    let forward = match brep::face_sense(face_id, entities, index)?.as_str() {
        "T" => true,
        "F" => false,
        _ => return None,
    };

    match boundary_surface_support(surface_id, entities, index, tolerance_mm) {
        SurfaceSupport::Plane(plane) => {
            let raw_normal = normalize(plane.normal, 0.0)?;
            let (normal, normal_key) = cells.direction(raw_normal)?;
            let outward = if forward {
                raw_normal
            } else {
                mul(raw_normal, -1.0)
            };
            Some(OrientedSupportKey::Plane {
                normal: normal_key,
                offset_mm: cells.scalar(CellKind::Offset, dot(normal, plane.origin_mm))?,
                outward_positive: dot(outward, normal) >= 0.0,
            })
        }
        SurfaceSupport::Cylinder(cylinder) => {
            let raw_axis = normalize(cylinder.axis, 0.0)?;
            let (axis, axis_key) = cells.direction(raw_axis)?;
            let closest = sub(
                cylinder.axis_origin_mm,
                mul(axis, dot(axis, cylinder.axis_origin_mm)),
            );
            Some(OrientedSupportKey::Cylinder {
                axis: axis_key,
                closest_mm: cells.point(closest)?,
                radius_mm: cells.scalar(CellKind::Radius, cylinder.radius_mm)?,
                radial_outward: forward,
            })
        }
        SurfaceSupport::Cone(cone) => {
            let raw_axis = normalize(cone.axis, 0.0)?;
            let (axis, axis_key) = cells.direction(raw_axis)?;
            let slope = cone.semi_angle_rad.tan();
            if !slope.is_finite() || slope <= 0.0 {
                return None;
            }
            let apex = sub(
                cone.reference_origin_mm,
                mul(raw_axis, cone.reference_radius_mm / slope),
            );
            let slope_key = cells.scalar(CellKind::Slope, slope)?;
            if slope_key <= 0 {
                // A positive cone angle that vanishes under key quantization
                // has no recoverable nappe geometry: refuse ambiguous keys.
                return None;
            }
            Some(OrientedSupportKey::Cone {
                apex_mm: cells.point(apex)?,
                axis: axis_key,
                slope: slope_key,
                // The original STEP chart's positive axial direction selects
                // the nappe; canonicalizing the axis must also update its sign.
                positive_nappe: dot(axis, raw_axis) >= 0.0,
                radial_outward: forward,
            })
        }
        SurfaceSupport::Sphere(sphere) => {
            let radius_mm = cells.scalar(CellKind::Radius, sphere.radius_mm)?;
            (radius_mm > 0).then_some(OrientedSupportKey::Sphere {
                center_mm: cells.point(sphere.center_mm)?,
                radius_mm,
                radial_outward: forward,
            })
        }
        SurfaceSupport::Torus(torus) => {
            let minor_radius_mm = cells.scalar(CellKind::Radius, torus.minor_radius_mm)?;
            let major_radius_mm = cells.scalar(CellKind::Radius, torus.major_radius_mm)?;
            let (_, axis) = cells.direction(normalize(torus.axis, 0.0)?)?;
            (minor_radius_mm > 0 && major_radius_mm > minor_radius_mm).then_some(
                OrientedSupportKey::Torus {
                    center_mm: cells.point(torus.center_mm)?,
                    axis,
                    major_radius_mm,
                    minor_radius_mm,
                    radial_outward: forward == torus.chart_outward,
                },
            )
        }
        SurfaceSupport::SplineExtrusion(surface) => {
            // A nonconstant polynomial cannot parameterize a circular arc.
            // Preserve its authored strip when it explains the complete trim;
            // only then consider a bounded analytic approximation.
            let polynomial = spline_profile_is_polynomial(&surface);
            let strip = |cells: &mut BoundaryProofContext| {
                spline_strip::oriented_key(face_id, surface_id, forward, entities, index, cells)
            };
            if polynomial {
                strip(cells).or_else(|| spline_extrusion_cylinder_key(&surface, forward, cells))
            } else {
                spline_extrusion_cylinder_key(&surface, forward, cells).or_else(|| strip(cells))
            }
        }
        SurfaceSupport::Other { .. } => {
            spline_strip::oriented_key(face_id, surface_id, forward, entities, index, cells)
        }
        SurfaceSupport::Revolution(_) => None,
    }
}

/// Normalize a spline-extrusion surface only when its profile is structurally
/// certified as a circular arc.
///
/// The three-point construction below only proposes a center/radius. Acceptance
/// is finite and fail-closed: the rational B-spline is Bézierized and every
/// homogeneous Bernstein coefficient is checked against the circle and axial
/// plane polynomial identities. This cannot hide a between-sample bump.
fn spline_extrusion_cylinder_key(
    surface: &SplineExtrusionSupport,
    forward: bool,
    cells: &mut BoundaryProofContext,
) -> Option<OrientedSupportKey> {
    let tolerance_mm = cells.tolerance_mm();

    if surface.max_residual_mm > tolerance_mm {
        return None;
    }
    let raw_axis = normalize(surface.extrusion_mm, 0.0)?;
    let (axis, axis_key) = cells.direction(raw_axis)?;
    let (t0, t1) = bspline_domain(&surface.profile)?;
    let p0 = evaluate_bspline(&surface.profile, t0)?;
    let p1 = evaluate_bspline(&surface.profile, t1)?;
    let pm = evaluate_bspline(&surface.profile, f64::midpoint(t0, t1))?;

    let chord = sub(p1, p0);
    let chord_in_plane = sub(chord, mul(axis, dot(chord, axis)));
    let u = normalize(chord_in_plane, POINT_Q_MM)?;
    let v = normalize(cross(axis, u), 0.0)?;
    let q1x = dot(sub(p1, p0), u);
    let q2 = sub(pm, p0);
    let q2x = dot(q2, u);
    let q2y = dot(q2, v);
    if q1x.abs() <= POINT_Q_MM || q2y.abs() <= POINT_Q_MM {
        return None;
    }
    let center_x = q1x * 0.5;
    let center_y = q1x.mul_add(-q2x, q2x.mul_add(q2x, q2y * q2y)) / (2.0 * q2y);
    if !center_y.is_finite() {
        return None;
    }
    let center = add(p0, add(mul(u, center_x), mul(v, center_y)));
    let radius = distance(center, p0);
    if !radius.is_finite() || radius <= POINT_Q_MM {
        return None;
    }

    if !certify_rational_bspline_circle(&surface.profile, center, axis, radius, tolerance_mm)? {
        return None;
    }

    let delta_t = (t1 - t0) * DEFAULT_STEP_RECOVERY_TOLERANCES.source_boundary_tangent_fraction;
    if !delta_t.is_finite() || delta_t.abs() <= f64::EPSILON {
        return None;
    }
    let middle = f64::midpoint(t0, t1);
    let before = evaluate_bspline(&surface.profile, middle - delta_t)?;
    let after = evaluate_bspline(&surface.profile, middle + delta_t)?;
    let tangent = sub(after, before);
    let natural_normal = normalize(cross(tangent, surface.extrusion_mm), 0.0)?;
    let radial = normalize(sub(pm, center), 0.0)?;
    let natural_radial_outward = dot(natural_normal, radial);
    if natural_radial_outward.abs() < 0.9 {
        return None;
    }
    let radial_outward = if forward {
        natural_radial_outward > 0.0
    } else {
        natural_radial_outward < 0.0
    };

    let closest = sub(center, mul(axis, dot(axis, center)));
    Some(OrientedSupportKey::Cylinder {
        axis: axis_key,
        closest_mm: cells.point(closest)?,
        radius_mm: cells.scalar(CellKind::Radius, radius)?,
        radial_outward,
    })
}

/// Prove that a quadratic rational B-spline lies on one circle whose plane is
/// normal to `axis`.
///
/// Each non-empty knot span of a degree-2 homogeneous B-spline is one
/// quadratic polynomial. Three homogeneous evaluations therefore recover its
/// complete Bernstein representation, after which both
/// `dot(P - C W, axis) = 0` and
/// `|P - C W|^2 - r^2 W^2 = 0` are polynomial identities. Bounding every
/// Bernstein coefficient is a bound over the whole span, not a sample test.
fn certify_rational_bspline_circle(
    spline: &BSplineSupport,
    center: [f64; 3],
    axis: [f64; 3],
    radius: f64,
    tolerance_mm: f64,
) -> Option<bool> {
    if spline.degree != 2
        || !radius.is_finite()
        || radius <= tolerance_mm
        || !tolerance_mm.is_finite()
        || tolerance_mm <= 0.0
    {
        return Some(false);
    }
    let (domain_start, domain_end) = bspline_domain(spline)?;
    let mut span_count = 0usize;

    for knots in spline.knots.windows(2) {
        let start = knots[0];
        let end = knots[1];
        if end <= start || end <= domain_start || start >= domain_end {
            continue;
        }
        if start < domain_start || end > domain_end {
            return Some(false);
        }

        let middle = f64::midpoint(start, end);
        let h0 = evaluate_homogeneous_bspline(spline, start)?;
        let hm = evaluate_homogeneous_bspline(spline, middle)?;
        let h2 = evaluate_homogeneous_bspline(spline, end)?;
        let h1 = std::array::from_fn(|coordinate| {
            f64::midpoint(h0[coordinate], h2[coordinate]).mul_add(-1.0, 2.0 * hm[coordinate])
        });
        let controls = [h0, h1, h2];
        if controls.iter().flatten().any(|value| !value.is_finite())
            || controls.iter().any(|control| control[3] <= 0.0)
        {
            return Some(false);
        }

        let min_weight = controls
            .iter()
            .map(|control| control[3])
            .fold(f64::INFINITY, f64::min);
        let centered = controls.map(|control| {
            [
                center[0].mul_add(-control[3], control[0]),
                center[1].mul_add(-control[3], control[1]),
                center[2].mul_add(-control[3], control[2]),
            ]
        });

        let axial_bound = tolerance_mm * min_weight;
        if centered
            .iter()
            .any(|point| dot(*point, axis).abs() > axial_bound)
        {
            return Some(false);
        }

        let mut circle_coefficients = [0.0_f64; 5];
        for first in 0..3 {
            for second in 0..3 {
                let degree = first + second;
                let factor = BINOMIAL_2[first] * BINOMIAL_2[second] / BINOMIAL_4[degree];
                let radial_dot = dot(centered[first], centered[second]);
                let weight_product = controls[first][3] * controls[second][3];
                let residual = (radius * radius).mul_add(-weight_product, radial_dot);
                circle_coefficients[degree] = factor.mul_add(residual, circle_coefficients[degree]);
            }
        }

        let radial_bound = tolerance_mm.mul_add(tolerance_mm, 2.0 * radius * tolerance_mm)
            * min_weight
            * min_weight;
        if circle_coefficients
            .iter()
            .any(|coefficient| coefficient.abs() > radial_bound)
        {
            return Some(false);
        }

        span_count += 1;
    }

    Some(span_count != 0)
}

fn evaluate_homogeneous_bspline(spline: &BSplineSupport, parameter: f64) -> Option<[f64; 4]> {
    let control_count = spline.control_points_mm.len();
    let (domain_start, domain_end) = bspline_domain(spline)?;
    if !parameter.is_finite() || parameter < domain_start || parameter > domain_end {
        return None;
    }

    let weights = match &spline.weights {
        Some(weights) if weights.len() == control_count => weights.clone(),
        Some(_) => return None,
        None => vec![1.0; control_count],
    };
    if weights
        .iter()
        .any(|weight| !weight.is_finite() || *weight <= 0.0)
    {
        return None;
    }
    if parameter >= domain_end {
        let point = *spline.control_points_mm.last()?;
        let weight = *weights.last()?;
        return Some([
            point[0] * weight,
            point[1] * weight,
            point[2] * weight,
            weight,
        ]);
    }

    let mut basis = vec![0.0; control_count + spline.degree];
    for (index, basis_value) in basis.iter_mut().enumerate().take(control_count) {
        if spline.knots[index] <= parameter && parameter < spline.knots[index + 1] {
            *basis_value = 1.0;
        }
    }
    for degree in 1..=spline.degree {
        let mut next = vec![0.0; basis.len()];
        for index in 0..control_count {
            let left_denominator = spline.knots[index + degree] - spline.knots[index];
            let left = if left_denominator.abs() > f64::EPSILON {
                (parameter - spline.knots[index]) / left_denominator * basis[index]
            } else {
                0.0
            };
            let right_denominator = spline.knots[index + degree + 1] - spline.knots[index + 1];
            let right = if right_denominator.abs() > f64::EPSILON {
                (spline.knots[index + degree + 1] - parameter) / right_denominator
                    * basis[index + 1]
            } else {
                0.0
            };
            next[index] = left + right;
        }
        basis = next;
    }

    let mut homogeneous = [0.0_f64; 4];
    for ((point, weight), basis) in spline
        .control_points_mm
        .iter()
        .zip(&weights)
        .zip(&basis[..control_count])
    {
        let coefficient = weight * basis;
        for coordinate in 0..3 {
            homogeneous[coordinate] =
                coefficient.mul_add(point[coordinate], homogeneous[coordinate]);
        }
        homogeneous[3] += coefficient;
    }
    homogeneous
        .iter()
        .all(|value| value.is_finite())
        .then_some(homogeneous)
}

pub(crate) fn bspline_domain(spline: &BSplineSupport) -> Option<(f64, f64)> {
    let control_count = spline.control_points_mm.len();
    if control_count == 0
        || spline.degree == 0
        || spline.knots.len() != control_count.checked_add(spline.degree)?.checked_add(1)?
    {
        return None;
    }
    let start = *spline.knots.get(spline.degree)?;
    let end = *spline.knots.get(control_count)?;
    (start.is_finite() && end.is_finite() && end > start).then_some((start, end))
}

pub(crate) fn evaluate_bspline(spline: &BSplineSupport, parameter: f64) -> Option<[f64; 3]> {
    let control_count = spline.control_points_mm.len();
    let (domain_start, domain_end) = bspline_domain(spline)?;
    if !parameter.is_finite() || parameter < domain_start || parameter > domain_end {
        return None;
    }
    if parameter >= domain_end {
        return spline.control_points_mm.last().copied();
    }

    let weights = match &spline.weights {
        Some(weights) if weights.len() == control_count => weights.clone(),
        Some(_) => return None,
        None => vec![1.0; control_count],
    };
    if weights
        .iter()
        .any(|weight| !weight.is_finite() || *weight <= 0.0)
    {
        return None;
    }

    let mut basis = vec![0.0; control_count + spline.degree];
    for (index, basis_value) in basis.iter_mut().enumerate().take(control_count) {
        if spline.knots[index] <= parameter && parameter < spline.knots[index + 1] {
            *basis_value = 1.0;
        }
    }
    for degree in 1..=spline.degree {
        let mut next = vec![0.0; basis.len()];
        for index in 0..control_count {
            let left_denominator = spline.knots[index + degree] - spline.knots[index];
            let left = if left_denominator.abs() > f64::EPSILON {
                (parameter - spline.knots[index]) / left_denominator * basis[index]
            } else {
                0.0
            };
            let right_denominator = spline.knots[index + degree + 1] - spline.knots[index + 1];
            let right = if right_denominator.abs() > f64::EPSILON {
                (spline.knots[index + degree + 1] - parameter) / right_denominator
                    * basis[index + 1]
            } else {
                0.0
            };
            next[index] = left + right;
        }
        basis = next;
    }

    let mut numerator = [0.0; 3];
    let mut denominator = 0.0;
    for ((point, weight), basis) in spline
        .control_points_mm
        .iter()
        .zip(&weights)
        .zip(&basis[..control_count])
    {
        let weighted_basis = weight * basis;
        denominator += weighted_basis;
        for axis in 0..3 {
            numerator[axis] = weighted_basis.mul_add(point[axis], numerator[axis]);
        }
    }
    if !denominator.is_finite() || denominator <= 0.0 {
        return None;
    }
    let point = numerator.map(|coordinate| coordinate / denominator);
    point.iter().all(|value| value.is_finite()).then_some(point)
}

fn sorted_pair(first: OrientedSupportKey, second: OrientedSupportKey) -> [OrientedSupportKey; 2] {
    if first <= second {
        [first, second]
    } else {
        [second, first]
    }
}

fn point_key(point: [f64; 3]) -> Option<PointKey> { vector_key(point, POINT_Q_MM) }

fn vector_key(vector: [f64; 3], quantum: f64) -> Option<[i64; 3]> {
    Some([
        quantize(vector[0], quantum)?,
        quantize(vector[1], quantum)?,
        quantize(vector[2], quantum)?,
    ])
}

fn quantize(value: f64, quantum: f64) -> Option<i64> {
    if !value.is_finite() || !quantum.is_finite() || quantum <= 0.0 {
        return None;
    }
    (value / quantum).round().to_i64()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plane(offset_mm: i64, outward_positive: bool) -> OrientedSupportKey {
        OrientedSupportKey::Plane {
            normal: [0, 0, 10_000_000_000],
            offset_mm,
            outward_positive,
        }
    }

    /// Shift only physical 3-D Cartesian points, retaining authored 2-D
    /// parameter curves, directions, incidence, rational weights and trims.
    fn shifted_entities(entities: &[EntityInstance], shift: f64) -> Vec<EntityInstance> {
        let mut shifted = entities.to_vec();
        for entity in &mut shifted {
            if let Some(record) = crate::step_graph::simple_record_mut(entity)
                && record.name == "CARTESIAN_POINT"
                && let Parameter::List(params) = &mut record.parameter
                && let Some(Parameter::List(coordinates)) = params.get_mut(1)
                && coordinates.len() == 3
                && let Some(z) = crate::step_entities::number(&coordinates[2])
            {
                coordinates[2] = Parameter::Real(z + shift);
            }
        }
        shifted
    }

    #[test]
    fn complete_boundary_cell_crossings_obey_physical_accuracy() -> anyhow::Result<()> {
        let fixtures = [
            (
                15,
                include_bytes!("../validation/fixtures/native_conical_frustum.step").as_slice(),
            ),
            (
                1202,
                include_bytes!("../validation/fixtures/native_relief_box_0b5fc9e7.step").as_slice(),
            ),
        ];
        for (solid, source) in fixtures {
            let parsed = monstertruck_io::step::load::ParsedStepSource::parse(source)?.exchange;
            let [section] = parsed.data.as_slice() else {
                anyhow::bail!("expected one DATA section");
            };
            let compare = |a, b| {
                let a = shifted_entities(&section.entities, a * POINT_Q_MM);
                let b = shifted_entities(&section.entities, b * POINT_Q_MM);
                let result = compare_analytic_boundaries(solid, &a, solid, &b);
                assert!(result.first.supported, "{:?}", result.first.reason);
                assert!(result.second.supported, "{:?}", result.second.reason);
                assert_ne!(result.first.signature, result.second.signature);
                result.equivalent
            };
            // The quantization grid is not a reconstruction tolerance.
            // Verify sub-budget and excessive translations of complete solids.
            assert!(compare(0.49, 0.51), "solid #{solid}");
            assert!(compare(0.51, 0.49), "solid #{solid}: symmetry");
            let cells = NATIVE_STEP_RECOVERY_MM / POINT_Q_MM;
            assert!(compare(-0.4 * cells, 0.4 * cells), "solid #{solid}: 8 µm");
            assert!(
                compare(0.4 * cells, -0.4 * cells),
                "solid #{solid}: 8 µm reversed"
            );
            assert!(!compare(-0.6 * cells, 0.6 * cells), "solid #{solid}: 12 µm");
        }
        Ok(())
    }

    #[test]
    fn source_uncertainty_is_a_floor_not_a_candidate_override() -> anyhow::Result<()> {
        let bytes = include_bytes!("../validation/fixtures/native_conical_frustum.step");
        let text = std::str::from_utf8(bytes)?;
        let ordinary = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let coarse_text = text.replacen("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(5.E-02)", 1);
        assert_ne!(coarse_text, text);
        let coarse =
            monstertruck_io::step::load::ParsedStepSource::parse(coarse_text.as_bytes())?.exchange;
        let original = &ordinary.data[0].entities;
        let coarse_original = &coarse.data[0].entities;
        let shifted = shifted_entities(original, 0.03);
        let coarse_candidate = shifted_entities(coarse_original, 0.03);
        let result = compare_analytic_boundaries(15, coarse_original, 15, &shifted);
        assert_eq!(result.first.recovery_tolerance_mm, 0.05);
        assert!(result.equivalent, "{result:?}");
        let result = compare_analytic_boundaries(15, original, 15, &coarse_candidate);
        assert_eq!(result.first.recovery_tolerance_mm, NATIVE_STEP_RECOVERY_MM);
        assert!(!result.equivalent, "{result:?}");
        let too_far = shifted_entities(original, 0.06);
        assert!(!compare_analytic_boundaries(15, coarse_original, 15, &too_far).equivalent);
        Ok(())
    }

    #[test]
    fn boundary_direction_sign_is_invariant_at_quantized_dominant_ties() {
        let t = std::f64::consts::FRAC_1_SQRT_2;
        // Equal analytic directions represented on opposite sides of a
        // floating-point dominant-component tie; also reverse the chart.
        let first = normalize([t, -t + f64::EPSILON, 0.0], 0.0).unwrap();
        let second = normalize([t - f64::EPSILON, -t, 0.0], 0.0).unwrap();
        let (a, a_key) = canonical_boundary_direction(first).unwrap();
        let (b, b_key) = canonical_boundary_direction(second).unwrap();
        let (reversed, reversed_key) = canonical_boundary_direction(mul(first, -1.0)).unwrap();
        assert_eq!(a_key, b_key);
        assert_eq!(a_key, reversed_key);
        assert!(dot(a, b) > 1.0 - DIRECTION_Q);
        assert!(dot(a, reversed) > 1.0 - DIRECTION_Q);
        assert!(dot(a, first) * dot(reversed, mul(first, -1.0)) < 0.0);
        assert!(canonical_boundary_direction([0.0; 3]).is_none());
    }

    #[test]
    fn line_carrier_proof_rejects_off_plane_line() {
        let support = SupportLocusKey::Plane {
            normal: [0, 0, 10_000_000_000],
            offset_mm: 0,
        };
        let on_plane = brep::LineSupport {
            origin_mm: [0.0, 0.0, 0.0],
            direction: [1.0, 0.0, 0.0],
        };
        let off_plane = brep::LineSupport {
            origin_mm: [0.0, 0.0, 1.0e-3],
            direction: [1.0, 0.0, 0.0],
        };
        assert!(line_lies_on_support(
            on_plane,
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(!line_lies_on_support(
            off_plane,
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    fn positive_cone() -> SupportLocusKey {
        SupportLocusKey::Cone {
            apex_mm: [0, 0, 0],
            axis: [0, 0, 10_000_000_000],
            slope: 5_000_000_000,
            positive_nappe: true,
        }
    }

    /// One exact rational quarter-circle shared by both cone- and cylinder-
    /// section certificates. The z coordinate alone chooses the carrier plane.
    fn rational_quarter_circle(z: f64) -> BSplineSupport {
        let weight = 0.5_f64.sqrt();
        BSplineSupport {
            degree: 2,
            control_points_mm: vec![[1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z]],
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            weights: Some(vec![1.0, weight, 1.0]),
        }
    }

    #[test]
    fn conical_circle_carrier_separates_nappes_and_radius() {
        let support = positive_cone();
        let circle = brep::CircleSupport {
            center_mm: [0.0, 0.0, 2.0],
            normal: [0.0, 0.0, 1.0],
            x_direction: [1.0, 0.0, 0.0],
            radius_mm: 1.0,
        };
        assert!(circle_lies_on_support(
            circle,
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(!circle_lies_on_support(
            brep::CircleSupport {
                radius_mm: 1.001,
                ..circle
            },
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(!circle_lies_on_support(
            brep::CircleSupport {
                center_mm: [0.0, 0.0, -2.0],
                ..circle
            },
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        let negative_nappe = SupportLocusKey::Cone {
            apex_mm: [0, 0, 0],
            axis: [0, 0, 10_000_000_000],
            slope: 5_000_000_000,
            positive_nappe: false,
        };
        assert!(!circle_lies_on_support(
            circle,
            &negative_nappe,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(circle_lies_on_support(
            brep::CircleSupport {
                center_mm: [0.0, 0.0, -2.0],
                ..circle
            },
            &negative_nappe,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    #[test]
    fn conical_generator_is_bounded_to_one_proven_nappe() {
        let support = positive_cone();
        let line = brep::LineSupport {
            origin_mm: [0.0, 0.0, 0.0],
            direction: [1.0, 0.0, 2.0],
        };
        let forward = [[10_000_000, 0, 20_000_000], [20_000_000, 0, 40_000_000]];
        assert!(line_segment_lies_on_cone(
            line,
            forward,
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        // Same quadratic cone equation but the segment crosses the singular
        // apex into the opposite nappe. It must not be accepted.
        let crossing = [[10_000_000, 0, 20_000_000], [-10_000_000, 0, -20_000_000]];
        assert!(!line_segment_lies_on_cone(
            line,
            crossing,
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(!line_segment_lies_on_cone(
            line,
            [
                [10_000_000, 0, 20_000_000],
                [20_000_000, 10_000_000, 40_000_000]
            ],
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    #[test]
    fn conical_rational_circle_requires_global_bernstein_proof() {
        let support = positive_cone();
        let plane = SupportLocusKey::Plane {
            normal: [0, 0, 10_000_000_000],
            offset_mm: 20_000_000,
        };
        let exact = rational_quarter_circle(2.0);
        assert!(bspline_is_circular_section_of_supports(
            &exact,
            &[plane.clone(), support.clone()]
        ));
        assert!(bspline_is_circular_section_of_supports(
            &exact,
            &[support.clone(), plane.clone()]
        ));
        let mut between_sample_bump = exact.clone();
        between_sample_bump.control_points_mm[1][0] += 1.0e-3;
        assert!(!bspline_is_circular_section_of_supports(
            &between_sample_bump,
            &[plane.clone(), support]
        ));
        let negative_nappe = SupportLocusKey::Cone {
            apex_mm: [0, 0, 0],
            axis: [0, 0, 10_000_000_000],
            slope: 5_000_000_000,
            positive_nappe: false,
        };
        assert!(!bspline_is_circular_section_of_supports(
            &exact,
            &[plane, negative_nappe]
        ));
    }

    #[test]
    fn native_conical_frusta_have_bounded_analytic_source_support() -> anyhow::Result<()> {
        for (name, bytes) in [
            (
                "solid cone",
                include_bytes!("../validation/fixtures/native_conical_frustum.step").as_slice(),
            ),
            (
                "hollow cone",
                include_bytes!("../validation/fixtures/native_hollow_conical_frustum.step")
                    .as_slice(),
            ),
        ] {
            let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
            let [section] = exchange.data.as_slice() else {
                anyhow::bail!("{name}: expected one DATA section");
            };
            let diagnostic = analytic_boundary_diagnostic(
                15,
                &section.entities,
                &build_index(&section.entities),
            );
            assert!(diagnostic.supported, "{name}: {diagnostic:?}");
            assert!(
                diagnostic.signature.as_ref().is_some_and(|sig| {
                    sig.supports
                        .iter()
                        .any(|s| matches!(s, OrientedSupportKey::Cone { .. }))
                }),
                "{name}"
            );
            assert!(
                compare_analytic_boundaries(15, &section.entities, 15, &section.entities)
                    .equivalent,
                "{name}"
            );
        }
        Ok(())
    }

    #[test]
    fn zero_length_topological_edge_requires_real_full_circle_carrier() {
        let point = point_key([1.0, 0.0, 0.0]).expect("finite test point");
        let mut edge = EdgeGeometry {
            start: point,
            end: point,
            start_vertex: 17,
            end_vertex: 17,
            parameter_forward: true,
            curve_id: 7,
            support: CurveSupport::Line(brep::LineSupport {
                origin_mm: [1.0, 0.0, 0.0],
                direction: [0.0, 1.0, 0.0],
            }),
        };
        let index = HashMap::new();
        assert!(!edge_is_proven_closed_circle(&edge, &[], &index));
        edge.support = CurveSupport::Other { entity_id: 7 };
        assert!(!edge_is_proven_closed_circle(&edge, &[], &index));
        edge.support = CurveSupport::Circle(brep::CircleSupport {
            center_mm: [0.0, 0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            x_direction: [1.0, 0.0, 0.0],
            radius_mm: 1.0,
        });
        assert!(edge_is_proven_closed_circle(&edge, &[], &index));
        // Distinct topological vertices that quantize to the same coordinate
        // do not establish a full periodic traversal.
        edge.end_vertex = 18;
        assert!(!edge_is_proven_closed_circle(&edge, &[], &index));
        edge.end_vertex = edge.start_vertex;
        edge.start = point_key([1.0, 0.0, 0.01]).expect("finite test point");
        edge.end = edge.start;
        assert!(!edge_is_proven_closed_circle(&edge, &[], &index));
    }

    #[test]
    fn conical_boundary_equivalence_is_parameterization_independent_and_fail_closed()
    -> anyhow::Result<()> {
        let source = std::str::from_utf8(include_bytes!(
            "../validation/fixtures/native_conical_frustum.step"
        ))?;
        let original =
            monstertruck_io::step::load::ParsedStepSource::parse(source.as_bytes())?.exchange;
        let [original_section] = original.data.as_slice() else {
            anyhow::bail!("expected one DATA section");
        };
        assert!(
            compare_analytic_boundaries(
                15,
                &original_section.entities,
                15,
                &original_section.entities,
            )
            .equivalent
        );

        let variants = [
            // Moving the cone's reference section by -1 along its axis and
            // increasing its reference radius by tan(angle) * 1 produces the
            // *same* physical cone apex and nappe.
            (
                source
                    .replace(
                        "#31 = CONICAL_SURFACE('',#32,2.,0.463647609001);",
                        "#31 = CONICAL_SURFACE('',#32,2.5,0.463647609001);",
                    )
                    .replace(
                        "#33 = CARTESIAN_POINT('',(0.,0.,0.));",
                        "#33 = CARTESIAN_POINT('',(0.,0.,-1.));",
                    ),
                true,
            ),
            (
                source.replace(
                    "#31 = CONICAL_SURFACE('',#32,2.,0.463647609001);",
                    "#31 = CONICAL_SURFACE('',#32,2.,0.5);",
                ),
                false,
            ),
            (
                source.replace(
                    "#17 = ADVANCED_FACE('',(#18),#31,.T.);",
                    "#17 = ADVANCED_FACE('',(#18),#31,.F.);",
                ),
                false,
            ),
            (
                source.replace(
                    "#57 = CARTESIAN_POINT('',(2.,-4.898587196589E-16,0.));",
                    "#57 = CARTESIAN_POINT('',(2.001,-4.898587196589E-16,0.));",
                ),
                true,
            ),
            // A vertex displaced beyond the physical recovery allowance must
            // still invalidate its bounded circular trim.
            (
                source.replace(
                    "#57 = CARTESIAN_POINT('',(2.,-4.898587196589E-16,0.));",
                    "#57 = CARTESIAN_POINT('',(2.02,-4.898587196589E-16,0.));",
                ),
                false,
            ),
        ];
        for (changed, should_match) in variants {
            assert_ne!(changed, source, "the conical test must modify source");
            let parsed =
                monstertruck_io::step::load::ParsedStepSource::parse(changed.as_bytes())?.exchange;
            let [section] = parsed.data.as_slice() else {
                anyhow::bail!("expected one DATA section");
            };
            let comparison =
                compare_analytic_boundaries(15, &original_section.entities, 15, &section.entities);
            assert_eq!(
                comparison.equivalent, should_match,
                "cone source comparison: {comparison:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn circle_carrier_proof_rejects_wrong_cylinder_radius() {
        let support = SupportLocusKey::Cylinder {
            axis: [0, 0, 10_000_000_000],
            closest_mm: [0, 0, 0],
            radius_mm: 20_000_000,
        };
        let exact = brep::CircleSupport {
            center_mm: [0.0, 0.0, 5.0],
            normal: [0.0, 0.0, 1.0],
            x_direction: [1.0, 0.0, 0.0],
            radius_mm: 2.0,
        };
        let wrong = brep::CircleSupport {
            radius_mm: 2.001,
            ..exact
        };
        assert!(circle_lies_on_support(
            exact,
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(!circle_lies_on_support(
            wrong,
            &support,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    #[test]
    fn rational_quadratic_circle_certificate_rejects_between_span_bump() {
        let exact = rational_quarter_circle(0.0);
        assert_eq!(
            certify_rational_bspline_circle(&exact, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 1.0e-7,),
            Some(true)
        );

        let mut perturbed = exact;
        perturbed.control_points_mm[1][0] += 1.0e-3;
        assert_eq!(
            certify_rational_bspline_circle(
                &perturbed,
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
                1.0,
                1.0e-7,
            ),
            Some(false)
        );
    }

    #[test]
    fn open_chain_normalization_ignores_degree_two_partitions() {
        let supports = [plane(0, true), plane(10_000_000, true)];
        let one = normalize_linear_chains(
            &supports,
            &[([0, 0, 0], [20, 0, 0])],
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
        );
        let split = normalize_linear_chains(
            &supports,
            &[([0, 0, 0], [7, 0, 0]), ([7, 0, 0], [20, 0, 0])],
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
        );
        assert!(one.is_ok());
        assert_eq!(one, split);
    }

    #[test]
    fn linear_normalization_refuses_cycles_bends_backtracking_and_overlap() {
        let supports = [plane(0, true), plane(10_000_000, true)];
        for edges in [
            vec![
                ([0, 0, 0], [10, 0, 0]),
                ([10, 0, 0], [10, 10, 0]),
                ([10, 10, 0], [0, 0, 0]),
            ],
            vec![([0, 0, 0], [10, 10, 0]), ([10, 10, 0], [20, 0, 0])],
            vec![
                ([0, 0, 0], [30, 0, 0]),
                ([30, 0, 0], [10, 0, 0]),
                ([10, 0, 0], [40, 0, 0]),
            ],
            vec![([0, 0, 0], [30, 0, 0]), ([10, 0, 0], [40, 0, 0])],
        ] {
            assert!(
                normalize_linear_chains(
                    &supports,
                    &edges,
                    crate::boundary_proof::TEST_BOUNDARY_TOL_MM
                )
                .is_err()
            );
        }
    }

    #[test]
    fn strict_boundary_proof_requires_connected_closed_oriented_edge_loops() {
        let edge = |id, start_vertex, end_vertex| brep::OrientedEdgeUse {
            oriented_edge_id: id,
            edge_id: id,
            curve_id: id,
            curve_same_sense: true,
            parameter_forward: true,
            start_vertex,
            end_vertex,
            start_mm: [0.0, 0.0, 0.0],
            end_mm: [0.0, 0.0, 0.0],
            support: CurveSupport::Other { entity_id: id },
        };
        let boundary = |edges: Vec<brep::OrientedEdgeUse>| brep::FaceLoop {
            bound_id: 42,
            loop_id: 43,
            outer: true,
            orientation: false,
            edges,
        };
        assert!(
            validate_face_loop_vertices(
                7,
                &boundary(vec![
                    edge(1, 100, 101),
                    edge(2, 101, 102),
                    edge(3, 102, 100)
                ])
            )
            .is_ok()
        );

        // Same geometric coordinate is insufficient when the STEP VERTEX_POINT
        // identity is different. Any disconnected hop or unclosed final
        // vertex invalidates the topological loop.
        for malformed in [
            vec![edge(1, 100, 101), edge(2, 999, 100)],
            vec![edge(1, 100, 101), edge(2, 101, 999)],
        ] {
            let error = validate_face_loop_vertices(7, &boundary(malformed))
                .err()
                .unwrap_or_default();
            assert!(error.contains("face #7"));
            assert!(error.contains("disconnects"));
        }
        assert!(validate_face_loop_vertices(7, &boundary(Vec::new())).is_err());
        // A valid closed circular topology may use a single edge whose
        // start and end identify the same vertex.
        assert!(validate_face_loop_vertices(7, &boundary(vec![edge(1, 100, 100)])).is_ok());
    }

    #[test]
    fn strict_boundary_proof_rejects_foreign_and_duplicate_shell_members() {
        use step_p21::ast::{Name, Record};
        let entity = |id, name: &str, params| EntityInstance::Simple {
            id,
            record: Record {
                name: name.to_owned(),
                parameter: Parameter::List(params),
            },
        };
        let reference = |id| Parameter::Ref(Name::Entity(id));
        let base = |members: Vec<Parameter>| {
            vec![
                entity(
                    1,
                    "MANIFOLD_SOLID_BREP",
                    vec![Parameter::String(String::new()), reference(2)],
                ),
                entity(
                    2,
                    "CLOSED_SHELL",
                    vec![Parameter::String(String::new()), Parameter::List(members)],
                ),
                entity(3, "ADVANCED_FACE", vec![]),
                entity(4, "FACE_SURFACE", vec![]),
                entity(5, "DIRECTION", vec![]),
            ]
        };
        let check = |members| {
            let entities = base(members);
            strict_closed_shell_faces(1, &entities, &build_index(&entities))
        };
        assert_eq!(check(vec![reference(3), reference(4)]), Ok(vec![3, 4]));
        let foreign = check(vec![reference(3), reference(5)]);
        assert!(
            foreign
                .as_ref()
                .is_err_and(|reason| reason.contains("non-face"))
        );
        let missing = check(vec![reference(3), reference(999)]);
        assert!(
            missing
                .as_ref()
                .is_err_and(|reason| reason.contains("absent face"))
        );
        let repeated = check(vec![reference(3), reference(3)]);
        assert!(
            repeated
                .as_ref()
                .is_err_and(|reason| reason.contains("repeats face"))
        );
        assert!(check(vec![reference(3), Parameter::String(String::new())]).is_err());
        assert!(check(vec![]).is_err());
    }

    #[test]
    fn effective_coedge_orientation_uses_bound_flag_not_curve_parameter_sense() {
        let edge = |parameter_forward, curve_same_sense| brep::OrientedEdgeUse {
            oriented_edge_id: 101,
            edge_id: 10,
            curve_id: 20,
            curve_same_sense,
            parameter_forward,
            start_vertex: 1,
            end_vertex: 2,
            start_mm: [0.0; 3],
            end_mm: [1.0; 3],
            support: CurveSupport::Other { entity_id: 20 },
        };
        // The intrinsic curve parameterization cancels out. Reversing the
        // FACE_BOUND flips effective topological incidence, but a matching
        // change in EDGE_CURVE.same_sense and parameter_forward does not.
        for (parameter_forward, curve_same_sense) in [(true, true), (false, false)] {
            let edge = edge(parameter_forward, curve_same_sense);
            assert!(effective_coedge_forward(&edge, true));
            assert!(!effective_coedge_forward(&edge, false));
        }
        for (parameter_forward, curve_same_sense) in [(true, false), (false, true)] {
            let edge = edge(parameter_forward, curve_same_sense);
            assert!(!effective_coedge_forward(&edge, true));
            assert!(effective_coedge_forward(&edge, false));
        }
    }

    #[test]
    fn boundary_proof_rejects_extra_coedge_uses_even_when_faces_are_not_distinct() {
        let graph_for = |uses: Vec<usize>| BoundaryGraph {
            faces: vec![
                FaceInfo {
                    support: plane(0, true),
                },
                FaceInfo {
                    support: plane(10_000_000, true),
                },
            ],
            edge_uses: HashMap::from([(
                42,
                uses.into_iter()
                    .enumerate()
                    .map(|(i, face_index)| CoedgeUse {
                        face_index,
                        oriented_edge_id: 100 + i as u64,
                        effective_forward: i % 2 == 0,
                    })
                    .collect(),
            )]),
            edge_geometry: HashMap::new(),
        };

        // A valid seam may appear twice on the same face.
        assert!(merge_support_components(&graph_for(vec![0, 0])).is_ok());
        // A regular edge may have exactly two distinct incident faces.
        assert!(merge_support_components(&graph_for(vec![0, 1])).is_ok());

        // Distinct-face cardinality alone would previously accept both,
        // allowing non-manifold coedges into a semantic equality signature.
        for uses in [vec![0, 0, 0], vec![0, 1, 0], vec![0, 1, 0, 1]] {
            let error = merge_support_components(&graph_for(uses))
                .err()
                .unwrap_or_default();
            assert!(error.contains("edge #42"));
            assert!(error.contains("exactly two"));
        }
        assert!(merge_support_components(&graph_for(vec![0])).is_err());

        let mut same_direction = graph_for(vec![0, 1]);
        let uses = same_direction.edge_uses.entry(42).or_default();
        assert_eq!(uses.len(), 2);
        uses[1].effective_forward = true;
        assert!(
            merge_support_components(&same_direction)
                .err()
                .unwrap_or_default()
                .contains("same effective orientation")
        );

        let mut same_oriented_edge_id = graph_for(vec![0, 1]);
        let uses = same_oriented_edge_id.edge_uses.entry(42).or_default();
        assert_eq!(uses.len(), 2);
        uses[1].oriented_edge_id = 100;
        assert!(
            merge_support_components(&same_oriented_edge_id)
                .err()
                .unwrap_or_default()
                .contains("reuses ORIENTED_EDGE")
        );
    }

    #[test]
    fn branch_is_rejected() {
        let supports = [plane(0, true), plane(10_000_000, true)];
        let result = normalize_linear_chains(
            &supports,
            &[
                ([0, 0, 0], [10, 0, 0]),
                ([10, 0, 0], [20, 0, 0]),
                ([10, 0, 0], [10, 10, 0]),
            ],
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
        );
        assert!(result.is_err());
    }

    #[test]
    fn parallel_distinct_planes_do_not_define_boundary_curve() {
        let loci = [
            SupportLocusKey::Plane {
                normal: [0, 0, 10_000_000_000],
                offset_mm: 0,
            },
            SupportLocusKey::Plane {
                normal: [0, 0, 10_000_000_000],
                offset_mm: 10_000_000,
            },
        ];
        assert!(!support_pair_can_intersect(
            &loci,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    #[test]
    fn plane_outside_parallel_cylinder_does_not_intersect() {
        let loci = [
            SupportLocusKey::Plane {
                normal: [10_000_000_000, 0, 0],
                offset_mm: 20_000_000,
            },
            SupportLocusKey::Cylinder {
                axis: [0, 0, 10_000_000_000],
                closest_mm: [0, 0, 0],
                radius_mm: 10_000_000,
            },
        ];
        assert!(!support_pair_can_intersect(
            &loci,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    #[test]
    fn oblique_plane_and_cylinder_have_intersection() {
        let loci = [
            SupportLocusKey::Plane {
                normal: [0, 0, 10_000_000_000],
                offset_mm: 0,
            },
            SupportLocusKey::Cylinder {
                axis: [10_000_000_000, 0, 0],
                closest_mm: [0, 0, 0],
                radius_mm: 10_000_000,
            },
        ];
        assert!(support_pair_can_intersect(
            &loci,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
    }

    #[test]
    fn rational_linear_bspline_requires_collinear_control_geometry() {
        let exact = BSplineSupport {
            degree: 1,
            control_points_mm: vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
            knots: vec![0.0, 0.0, 0.5, 1.0, 1.0],
            weights: Some(vec![1.0, 0.8, 1.0]),
        };
        assert!(
            bspline_line_support(&exact, crate::boundary_proof::TEST_BOUNDARY_TOL_MM).is_some()
        );

        let mut bent = exact;
        bent.control_points_mm[1][1] = 1.0e-3;
        assert!(bspline_line_support(&bent, crate::boundary_proof::TEST_BOUNDARY_TOL_MM).is_none());
    }
}
