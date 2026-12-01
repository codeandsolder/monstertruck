use crate::brep::{self, CurveSupport, SurfaceSupport};
use crate::math3::{
    add, canonical_direction, cross, dot, mul, norm, normalize, point_to_unit_line_distance, sub,
};
use crate::step_graph::{build_index, entity_id, simple_record};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use monstertruck_io::step::load::StepModelSpace;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use step_p21::ast::EntityInstance;

const GEOM_TOL_MM: f64 = crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
const DIR_TOL: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.edge_treatment_direction;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EdgeTreatmentKind {
    CylindricalFillet,
    PlanarChamfer,
    ToroidalFillet,
    ConicalChamfer,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EdgeTreatmentEvidenceStrength {
    AnalyticTangency,
    /// Analytic feature identity fitted within the imported-part tolerance;
    /// source supports are not asserted to coincide at numerical precision.
    FittedTangency,
    ContinuationCandidate,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EdgeTreatmentVirtualEdge {
    Segment {
        start_mm: [f64; 3],
        end_mm: [f64; 3],
    },
    Circle {
        center_mm: [f64; 3],
        normal: [f64; 3],
        radius_mm: f64,
    },
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct EdgeTreatmentCarrier {
    pub face_id: u64,
    pub support: String,
    pub shared_edge_ids: Vec<u64>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct EdgeTreatmentEvidence {
    pub solid_id: u64,
    pub treatment_face_id: u64,
    pub kind: EdgeTreatmentKind,
    pub strength: EdgeTreatmentEvidenceStrength,
    pub carrier_pair_unique: bool,
    pub treatment_support: String,
    pub carriers: [EdgeTreatmentCarrier; 2],
    pub inferred_radius_mm: Option<f64>,
    pub inferred_setbacks_mm: Option<[f64; 2]>,
    /// Unoriented normal of the carrier corresponding to the first setback.
    pub first_setback_carrier_normal: Option<[f64; 3]>,
    pub inferred_angle_rad: Option<f64>,
    pub carrier_angle_rad: f64,
    pub virtual_edge: EdgeTreatmentVirtualEdge,
    pub max_boundary_residual_mm: f64,
}

#[derive(Debug, Clone)]
struct FaceInfo {
    face_id: u64,
    surface: SurfaceSupport,
    loops: Vec<brep::FaceLoop>,
}

#[derive(Debug, Clone, Copy)]
struct MeridianLine {
    a: f64,
    b: f64,
    c: f64,
}

#[must_use = "The computed detect edge treatment evidence collection is returned and must be retained or inspected."]
pub fn detect_edge_treatment_evidence(entities: &[EntityInstance]) -> Vec<EdgeTreatmentEvidence> {
    let index = build_index(entities);
    detect_edge_treatment_evidence_with_index(entities, &index, None)
}

pub(crate) fn detect_edge_treatment_evidence_for_solids_with_index(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    solid_ids: &HashSet<u64>,
) -> Vec<EdgeTreatmentEvidence> {
    detect_edge_treatment_evidence_with_index(entities, index, Some(solid_ids))
}

fn detect_edge_treatment_evidence_with_index(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    solid_ids: Option<&HashSet<u64>>,
) -> Vec<EdgeTreatmentEvidence> {
    let mut out = Vec::new();
    for entity in entities {
        let Some(record) = simple_record(entity) else {
            continue;
        };
        if record.name != "MANIFOLD_SOLID_BREP" {
            continue;
        }
        let solid_id = entity_id(entity);
        if solid_ids.is_some_and(|ids| !ids.contains(&solid_id)) {
            continue;
        }
        let Some(face_ids) = brep::solid_face_ids(solid_id, entities, index) else {
            continue;
        };
        out.extend(detect_solid_edge_treatments(
            solid_id, &face_ids, entities, index,
        ));
    }
    out.sort_by(|a, b| {
        (
            a.solid_id,
            a.treatment_face_id,
            a.kind,
            a.carriers[0].face_id,
            a.carriers[1].face_id,
        )
            .cmp(&(
                b.solid_id,
                b.treatment_face_id,
                b.kind,
                b.carriers[0].face_id,
                b.carriers[1].face_id,
            ))
    });
    out.dedup_by(|a, b| {
        a.solid_id == b.solid_id
            && a.treatment_face_id == b.treatment_face_id
            && a.kind == b.kind
            && a.carriers == b.carriers
    });
    mark_unique_carrier_pairs(&mut out);
    out
}

/// Return faces with exactly one treatment carrier-pair interpretation.
///
/// This helper is for conservative rejection, not positive semantic recovery.
/// In particular, continuation-candidate chamfers remain non-admission-grade:
/// refusing such a face as a sharp extrusion-core cap can only drop a candidate.
pub(crate) fn unique_treatment_face_ids_for_solid(
    solid_id: u64,
    face_ids: &[u64],
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Vec<u64> {
    let mut evidence = detect_solid_edge_treatments(solid_id, face_ids, entities, index);
    mark_unique_carrier_pairs(&mut evidence);
    let mut face_ids = evidence
        .into_iter()
        .filter(|evidence| evidence.carrier_pair_unique)
        .map(|evidence| evidence.treatment_face_id)
        .collect::<Vec<_>>();
    face_ids.sort_unstable();
    face_ids.dedup();
    face_ids
}

fn detect_solid_edge_treatments(
    solid_id: u64,
    face_ids: &[u64],
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Vec<EdgeTreatmentEvidence> {
    let tolerance_mm =
        crate::source_accuracy::source_recovery_tolerance_mm(solid_id, entities, index);
    let Some(faces) = face_ids
        .iter()
        .copied()
        .map(|face_id| {
            let face = crate::reduced_brep::ReducedFace::from_step(
                face_id,
                entities,
                index,
                tolerance_mm,
                StepModelSpace::AUTHORED,
            )?;
            Some(FaceInfo {
                face_id,
                surface: face.surface,
                loops: face.loops,
            })
        })
        .collect::<Option<Vec<_>>>()
    else {
        return Vec::new();
    };

    detect_face_treatments(solid_id, &faces)
}

/// Redetect features on the current native B-rep, not stale STEP boundaries.
pub(crate) fn detect_native_edge_treatments(
    solid: &crate::reduced_brep::ReducedSolid,
) -> Vec<EdgeTreatmentEvidence> {
    let faces = solid
        .faces()
        .map(|face| FaceInfo {
            face_id: face.id,
            surface: face.surface.clone(),
            loops: face.loops.clone(),
        })
        .collect::<Vec<_>>();
    let mut evidence = detect_face_treatments(solid.solid_id(), &faces);
    mark_unique_carrier_pairs(&mut evidence);
    evidence
}

fn detect_face_treatments(solid_id: u64, faces: &[FaceInfo]) -> Vec<EdgeTreatmentEvidence> {
    let mut edge_faces = HashMap::<u64, Vec<usize>>::new();
    let mut edge_geometry = HashMap::<u64, brep::OrientedEdgeUse>::new();
    for (face_index, face) in faces.iter().enumerate() {
        for edge in face.loops.iter().flat_map(|loop_| &loop_.edges) {
            edge_faces.entry(edge.edge_id).or_default().push(face_index);
            edge_geometry
                .entry(edge.edge_id)
                .or_insert_with(|| edge.clone());
        }
    }
    if edge_faces.values().any(|attached| attached.len() != 2) {
        return Vec::new();
    }

    let mut out = Vec::new();
    for treatment_index in 0..faces.len() {
        let neighbors = neighbor_shared_edges(treatment_index, faces, &edge_faces);
        let entries = neighbors.into_iter().collect::<Vec<_>>();
        for first_index in 0..entries.len() {
            for second_index in first_index + 1..entries.len() {
                let (first_face_index, first_edges) = &entries[first_index];
                let (second_face_index, second_edges) = &entries[second_index];
                let first = &faces[*first_face_index];
                let second = &faces[*second_face_index];
                let treatment = &faces[treatment_index];
                let evidence = match &treatment.surface {
                    SurfaceSupport::Cylinder(cylinder) => prove_cylindrical_fillet(
                        solid_id,
                        treatment,
                        *cylinder,
                        first,
                        first_edges,
                        second,
                        second_edges,
                        &edge_geometry,
                        strip_terminal_planes(
                            treatment,
                            faces,
                            &entries,
                            [first_index, second_index],
                        ),
                    ),
                    SurfaceSupport::Plane(plane) => prove_planar_chamfer(
                        solid_id,
                        treatment,
                        *plane,
                        first,
                        first_edges,
                        second,
                        second_edges,
                        &edge_geometry,
                    ),
                    SurfaceSupport::Torus(torus) => prove_toroidal_fillet(
                        solid_id,
                        treatment,
                        *torus,
                        first,
                        first_edges,
                        second,
                        second_edges,
                        &edge_geometry,
                    ),
                    SurfaceSupport::Cone(cone) => prove_conical_chamfer(
                        solid_id,
                        treatment,
                        *cone,
                        first,
                        first_edges,
                        second,
                        second_edges,
                        &edge_geometry,
                    ),
                    SurfaceSupport::Sphere(_)
                    | SurfaceSupport::Revolution(_)
                    | SurfaceSupport::LinearExtrusion(_)
                    | SurfaceSupport::SplineExtrusion(_)
                    | SurfaceSupport::Other { .. } => None,
                };
                if let Some(evidence) = evidence {
                    out.push(evidence);
                }
            }
        }
    }
    out
}

fn mark_unique_carrier_pairs(out: &mut [EdgeTreatmentEvidence]) {
    let mut counts = HashMap::<(u64, u64, EdgeTreatmentKind), usize>::new();
    for evidence in out.iter() {
        *counts
            .entry((evidence.solid_id, evidence.treatment_face_id, evidence.kind))
            .or_default() += 1;
    }
    for evidence in out {
        evidence.carrier_pair_unique =
            counts[&(evidence.solid_id, evidence.treatment_face_id, evidence.kind)] == 1;
    }
}

/// Recognize closed, geometrically interchangeable rings of planar chamfer
/// *candidates*. Every member must nominate its two actual reciprocal
/// neighbors, with equal setbacks, carrier angle and axial interval. There is
/// no preferred base polygon in such a ring; retaining all profile faces
/// preserves the authored shape without inventing a feature history.
///
/// IDs are qualified by solid, and adjacency is verified by the exact shared
/// source edges. Nonuniform rings and open chains are not suppressed.
pub(crate) fn reciprocal_planar_profile_faces(
    evidence: &[EdgeTreatmentEvidence],
) -> HashSet<(u64, u64)> {
    let candidates = evidence
        .iter()
        .filter(|item| item.kind == EdgeTreatmentKind::PlanarChamfer && item.carrier_pair_unique)
        .map(|item| ((item.solid_id, item.treatment_face_id), item))
        .collect::<HashMap<_, _>>();
    let mut visited = HashSet::new();
    let mut profile = HashSet::new();
    for &start in candidates.keys() {
        if !visited.insert(start) {
            continue;
        }
        let mut component = vec![start];
        let mut cursor = 0;
        let mut closed = true;
        while cursor < component.len() {
            let key = component[cursor];
            cursor += 1;
            let item = candidates[&key];
            let (solid_id, treatment_face_id) = key;
            for carrier in &item.carriers {
                let neighbor_key = (solid_id, carrier.face_id);
                let reciprocal = candidates.get(&neighbor_key).is_some_and(|neighbor| {
                    neighbor_key != key
                        && neighbor.carriers.iter().any(|back| {
                            back.face_id == treatment_face_id
                                && back.shared_edge_ids == carrier.shared_edge_ids
                        })
                        && interchangeable_planar_candidates(item, neighbor)
                });
                if reciprocal {
                    if visited.insert(neighbor_key) {
                        component.push(neighbor_key);
                    }
                } else {
                    closed = false;
                }
            }
            closed &= item.carriers[0].face_id != item.carriers[1].face_id;
        }
        if closed && component.len() >= 3 {
            profile.extend(component);
        }
    }
    profile
}

fn interchangeable_planar_candidates(
    first: &EdgeTreatmentEvidence,
    second: &EdgeTreatmentEvidence,
) -> bool {
    let (Some(first_setbacks), Some(second_setbacks)) =
        (first.inferred_setbacks_mm, second.inferred_setbacks_mm)
    else {
        return false;
    };
    let all_setbacks = [first_setbacks, second_setbacks];
    let values = all_setbacks.iter().flatten().copied();
    let spread = values.clone().fold(f64::NEG_INFINITY, f64::max)
        - values.clone().fold(f64::INFINITY, f64::min);
    if !values
        .clone()
        .all(|value| value.is_finite() && value > GEOM_TOL_MM)
        || spread > GEOM_TOL_MM
        || !first.carrier_angle_rad.is_finite()
        || !second.carrier_angle_rad.is_finite()
        || (first.carrier_angle_rad - second.carrier_angle_rad).abs() > DIR_TOL
    {
        return false;
    }
    let (
        EdgeTreatmentVirtualEdge::Segment {
            start_mm: start,
            end_mm: end,
        },
        EdgeTreatmentVirtualEdge::Segment {
            start_mm: other_start,
            end_mm: other_end,
        },
    ) = (&first.virtual_edge, &second.virtual_edge)
    else {
        return false;
    };
    let Some(axis) = normalize(sub(*end, *start), DIR_TOL) else {
        return false;
    };
    let Some(other_axis) = normalize(sub(*other_end, *other_start), DIR_TOL) else {
        return false;
    };
    if norm(cross(axis, other_axis)) > DIR_TOL {
        return false;
    }
    let same_span = |origin, end, axis, other_start, other_end| {
        let length = norm(sub(end, origin));
        let a = dot(sub(other_start, origin), axis);
        let b = dot(sub(other_end, origin), axis);
        a.min(b).abs() <= GEOM_TOL_MM && (a.max(b) - length).abs() <= GEOM_TOL_MM
    };
    same_span(*start, *end, axis, *other_start, *other_end)
        && same_span(*other_start, *other_end, other_axis, *start, *end)
}

fn neighbor_shared_edges(
    treatment_index: usize,
    faces: &[FaceInfo],
    edge_faces: &HashMap<u64, Vec<usize>>,
) -> BTreeMap<usize, Vec<u64>> {
    let mut neighbors = BTreeMap::<usize, Vec<u64>>::new();
    for edge in faces[treatment_index]
        .loops
        .iter()
        .flat_map(|loop_| &loop_.edges)
    {
        let Some(attached) = edge_faces.get(&edge.edge_id) else {
            continue;
        };
        for &neighbor in attached {
            if neighbor != treatment_index {
                neighbors.entry(neighbor).or_default().push(edge.edge_id);
            }
        }
    }
    for edges in neighbors.values_mut() {
        edges.sort_unstable();
        edges.dedup();
    }
    neighbors
}

#[expect(
    clippy::too_many_arguments,
    reason = "proof helpers keep carrier evidence explicit"
)]
fn prove_cylindrical_fillet(
    solid_id: u64,
    treatment: &FaceInfo,
    cylinder: brep::CylinderSupport,
    first: &FaceInfo,
    first_edges: &[u64],
    second: &FaceInfo,
    second_edges: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
    terminal_planes: Option<[brep::PlaneSupport; 2]>,
) -> Option<EdgeTreatmentEvidence> {
    let (SurfaceSupport::Plane(first_plane), SurfaceSupport::Plane(second_plane)) =
        (&first.surface, &second.surface)
    else {
        return None;
    };
    let axis = normalize(cylinder.axis, DIR_TOL)?;
    let first_normal = normalize(first_plane.normal, DIR_TOL)?;
    let second_normal = normalize(second_plane.normal, DIR_TOL)?;
    let virtual_direction = normalize(cross(first_normal, second_normal), DIR_TOL)?;
    if !parallel(axis, virtual_direction)
        || dot(first_normal, axis).abs() > DIR_TOL
        || dot(second_normal, axis).abs() > DIR_TOL
    {
        return None;
    }

    let first_tangent_residual = (dot(
        first_normal,
        sub(cylinder.axis_origin_mm, first_plane.origin_mm),
    )
    .abs()
        - cylinder.radius_mm)
        .abs();
    let second_tangent_residual = (dot(
        second_normal,
        sub(cylinder.axis_origin_mm, second_plane.origin_mm),
    )
    .abs()
        - cylinder.radius_mm)
        .abs();
    let mut max_boundary_residual_mm = first_tangent_residual.max(second_tangent_residual);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }

    max_boundary_residual_mm = max_boundary_residual_mm.max(prove_line_boundary(
        first_edges,
        edge_geometry,
        axis,
        &treatment.surface,
        &first.surface,
    )?);
    max_boundary_residual_mm = max_boundary_residual_mm.max(prove_line_boundary(
        second_edges,
        edge_geometry,
        axis,
        &treatment.surface,
        &second.surface,
    )?);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }
    let virtual_edge = if let Some(terminals) = terminal_planes {
        terminal_plane_segment(*first_plane, *second_plane, axis, terminals)?
    } else {
        plane_intersection_segment(
            *first_plane,
            *second_plane,
            axis,
            cylinder.axis_origin_mm,
            first_edges,
            second_edges,
            edge_geometry,
        )?
    };

    Some(evidence(
        solid_id,
        treatment,
        EdgeTreatmentKind::CylindricalFillet,
        first,
        first_edges,
        second,
        second_edges,
        Some(cylinder.radius_mm),
        None,
        plane_angle(first_normal, second_normal),
        virtual_edge,
        max_boundary_residual_mm,
    ))
}

/// Recognize the four complete boundary runs of a treatment strip. Each
/// terminal plane must own one entire run between the two carrier runs;
/// a plane touching only a corner does not determine a treatment endpoint.
fn strip_terminal_planes(
    treatment: &FaceInfo,
    faces: &[FaceInfo],
    neighbors: &[(usize, Vec<u64>)],
    carriers: [usize; 2],
) -> Option<[brep::PlaneSupport; 2]> {
    let [boundary] = treatment.loops.as_slice() else {
        return None;
    };
    if neighbors.len() != 4 || boundary.edges.len() < 4 {
        return None;
    }
    let states = boundary
        .edges
        .iter()
        .map(|edge| {
            neighbors
                .iter()
                .position(|(_, edges)| edges.contains(&edge.edge_id))
        })
        .collect::<Option<Vec<_>>>()?;
    let runs = (0..states.len())
        .filter(|&i| states[i] != states[(i + states.len() - 1) % states.len()])
        .map(|i| states[i])
        .collect::<Vec<_>>();
    let [a, b, c, d] = runs.as_slice() else {
        return None;
    };
    if runs.iter().copied().collect::<HashSet<_>>().len() != 4 {
        return None;
    }
    let terminals = if carriers.contains(a) && carriers.contains(c) {
        [*b, *d]
    } else if carriers.contains(b) && carriers.contains(d) {
        [*a, *c]
    } else {
        return None;
    };
    let plane = |index: usize| {
        let (face_index, edges) = &neighbors[index];
        let SurfaceSupport::Plane(plane) = faces[*face_index].surface else {
            return None;
        };
        let normal = normalize(plane.normal, DIR_TOL)?;
        for edge in boundary
            .edges
            .iter()
            .filter(|edge| edges.contains(&edge.edge_id))
        {
            for point in [edge.start_mm, edge.end_mm] {
                if dot(normal, sub(point, plane.origin_mm)).abs() > GEOM_TOL_MM {
                    return None;
                }
            }
        }
        Some(plane)
    };
    Some([plane(terminals[0])?, plane(terminals[1])?])
}

/// The sharp edge is the intersection of the tangent planes, bounded by
/// the actual terminal planes (which need not be normal to the edge).
fn terminal_plane_segment(
    first: brep::PlaneSupport,
    second: brep::PlaneSupport,
    direction: [f64; 3],
    terminals: [brep::PlaneSupport; 2],
) -> Option<EdgeTreatmentVirtualEdge> {
    let first_normal = normalize(first.normal, DIR_TOL)?;
    let second_normal = normalize(second.normal, DIR_TOL)?;
    let direction = canonical_direction(normalize(direction, DIR_TOL)?);
    let endpoint = |terminal: brep::PlaneSupport| {
        let normal = normalize(terminal.normal, DIR_TOL)?;
        three_plane_intersection(
            first_normal,
            dot(first_normal, first.origin_mm),
            second_normal,
            dot(second_normal, second.origin_mm),
            normal,
            dot(normal, terminal.origin_mm),
        )
    };
    let mut start_mm = endpoint(terminals[0])?;
    let mut end_mm = endpoint(terminals[1])?;
    if dot(direction, sub(end_mm, start_mm)) < 0.0 {
        std::mem::swap(&mut start_mm, &mut end_mm);
    }
    if !start_mm.into_iter().chain(end_mm).all(f64::is_finite)
        || norm(sub(end_mm, start_mm)) <= GEOM_TOL_MM
    {
        return None;
    }
    Some(EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm })
}

/// A whole planar face can be removed as one edge chamfer only when its
/// complete boundary is a strip: one loop, two opposite carrier runs, and
/// two terminal runs joining them. A cutout or extra boundary component
/// belongs to the host geometry and cannot disappear with the chamfer.
fn is_complete_planar_chamfer_strip(
    treatment: &FaceInfo,
    first_edges: &[u64],
    second_edges: &[u64],
) -> bool {
    let [boundary] = treatment.loops.as_slice() else {
        return false;
    };
    let first = first_edges.iter().copied().collect::<HashSet<_>>();
    let second = second_edges.iter().copied().collect::<HashSet<_>>();
    if first.is_empty() || second.is_empty() || !first.is_disjoint(&second) {
        return false;
    }
    let states = boundary
        .edges
        .iter()
        .map(|edge| {
            if first.contains(&edge.edge_id) {
                1
            } else if second.contains(&edge.edge_id) {
                2
            } else {
                0
            }
        })
        .collect::<Vec<_>>();
    if states.len() < 4
        || states.iter().filter(|&&state| state == 1).count() != first.len()
        || states.iter().filter(|&&state| state == 2).count() != second.len()
    {
        return false;
    }
    let runs = (0..states.len())
        .filter(|&i| states[i] != states[(i + states.len() - 1) % states.len()])
        .map(|i| states[i])
        .collect::<Vec<_>>();
    runs.len() == 4
        && (runs == [1, 0, 2, 0]
            || runs == [0, 2, 0, 1]
            || runs == [2, 0, 1, 0]
            || runs == [0, 1, 0, 2])
}

#[expect(
    clippy::too_many_arguments,
    reason = "proof helpers keep carrier evidence explicit"
)]
fn prove_planar_chamfer(
    solid_id: u64,
    treatment: &FaceInfo,
    treatment_plane: brep::PlaneSupport,
    first: &FaceInfo,
    first_edges: &[u64],
    second: &FaceInfo,
    second_edges: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
) -> Option<EdgeTreatmentEvidence> {
    let (SurfaceSupport::Plane(first_plane), SurfaceSupport::Plane(second_plane)) =
        (&first.surface, &second.surface)
    else {
        return None;
    };
    if !is_complete_planar_chamfer_strip(treatment, first_edges, second_edges) {
        return None;
    }
    let treatment_normal = normalize(treatment_plane.normal, DIR_TOL)?;
    let first_normal = normalize(first_plane.normal, DIR_TOL)?;
    let second_normal = normalize(second_plane.normal, DIR_TOL)?;
    let virtual_direction = normalize(cross(first_normal, second_normal), DIR_TOL)?;
    if dot(treatment_normal, virtual_direction).abs() > DIR_TOL {
        return None;
    }

    let mut max_boundary_residual_mm = prove_line_boundary(
        first_edges,
        edge_geometry,
        virtual_direction,
        &treatment.surface,
        &first.surface,
    )?;
    max_boundary_residual_mm = max_boundary_residual_mm.max(prove_line_boundary(
        second_edges,
        edge_geometry,
        virtual_direction,
        &treatment.surface,
        &second.surface,
    )?);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }
    let reference_origin = first_edges
        .first()
        .and_then(|edge_id| edge_geometry.get(edge_id))?
        .start_mm;
    let setbacks = planar_chamfer_setbacks(
        *first_plane,
        *second_plane,
        treatment_plane,
        virtual_direction,
        reference_origin,
    )?;
    let virtual_edge = plane_intersection_segment(
        *first_plane,
        *second_plane,
        virtual_direction,
        reference_origin,
        first_edges,
        second_edges,
        edge_geometry,
    )?;

    let mut result = evidence(
        solid_id,
        treatment,
        EdgeTreatmentKind::PlanarChamfer,
        first,
        first_edges,
        second,
        second_edges,
        None,
        Some(plane_angle(treatment_normal, first_normal)),
        plane_angle(first_normal, second_normal),
        virtual_edge,
        max_boundary_residual_mm,
    );
    result.inferred_setbacks_mm = Some(if result.carriers[0].face_id == first.face_id {
        setbacks
    } else {
        [setbacks[1], setbacks[0]]
    });
    result.first_setback_carrier_normal = Some(if result.carriers[0].face_id == first.face_id {
        first_normal
    } else {
        second_normal
    });
    Some(result)
}

#[expect(
    clippy::too_many_arguments,
    reason = "proof helpers keep carrier evidence explicit"
)]
fn prove_toroidal_fillet(
    solid_id: u64,
    treatment: &FaceInfo,
    torus: brep::TorusSupport,
    first: &FaceInfo,
    first_edges: &[u64],
    second: &FaceInfo,
    second_edges: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
) -> Option<EdgeTreatmentEvidence> {
    let axis = canonical_direction(normalize(torus.axis, DIR_TOL)?);
    let first_line = axisymmetric_meridian_line(&first.surface, torus.center_mm, axis)?;
    let second_line = axisymmetric_meridian_line(&second.surface, torus.center_mm, axis)?;
    let (virtual_t, virtual_radius) = meridian_line_intersection(first_line, second_line)?;
    if virtual_radius <= GEOM_TOL_MM {
        return None;
    }

    let first_tangent_residual =
        meridian_point_line_distance([0.0, torus.major_radius_mm], first_line);
    let second_tangent_residual =
        meridian_point_line_distance([0.0, torus.major_radius_mm], second_line);
    let mut max_boundary_residual_mm = (first_tangent_residual - torus.minor_radius_mm)
        .abs()
        .max((second_tangent_residual - torus.minor_radius_mm).abs());
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }

    max_boundary_residual_mm = max_boundary_residual_mm.max(prove_circle_boundary(
        first_edges,
        edge_geometry,
        axis,
        &treatment.surface,
        &first.surface,
    )?);
    max_boundary_residual_mm = max_boundary_residual_mm.max(prove_circle_boundary(
        second_edges,
        edge_geometry,
        axis,
        &treatment.surface,
        &second.surface,
    )?);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }
    let virtual_edge = EdgeTreatmentVirtualEdge::Circle {
        center_mm: add(torus.center_mm, mul(axis, virtual_t)),
        normal: axis,
        radius_mm: virtual_radius,
    };

    Some(evidence(
        solid_id,
        treatment,
        EdgeTreatmentKind::ToroidalFillet,
        first,
        first_edges,
        second,
        second_edges,
        Some(torus.minor_radius_mm),
        None,
        meridian_line_angle(first_line, second_line),
        virtual_edge,
        max_boundary_residual_mm,
    ))
}

#[expect(
    clippy::too_many_arguments,
    reason = "proof helpers keep carrier evidence explicit"
)]
fn prove_conical_chamfer(
    solid_id: u64,
    treatment: &FaceInfo,
    cone: brep::ConeSupport,
    first: &FaceInfo,
    first_edges: &[u64],
    second: &FaceInfo,
    second_edges: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
) -> Option<EdgeTreatmentEvidence> {
    let axis = canonical_direction(normalize(cone.axis, DIR_TOL)?);
    let origin = cone.reference_origin_mm;
    let treatment_line = axisymmetric_meridian_line(&treatment.surface, origin, axis)?;
    let first_line = axisymmetric_meridian_line(&first.surface, origin, axis)?;
    let second_line = axisymmetric_meridian_line(&second.surface, origin, axis)?;
    let (virtual_t, virtual_radius) = meridian_line_intersection(first_line, second_line)?;
    if virtual_radius <= GEOM_TOL_MM
        || meridian_lines_parallel(treatment_line, first_line)
        || meridian_lines_parallel(treatment_line, second_line)
    {
        return None;
    }

    let mut max_boundary_residual_mm = prove_circle_boundary(
        first_edges,
        edge_geometry,
        axis,
        &treatment.surface,
        &first.surface,
    )?;
    max_boundary_residual_mm = max_boundary_residual_mm.max(prove_circle_boundary(
        second_edges,
        edge_geometry,
        axis,
        &treatment.surface,
        &second.surface,
    )?);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }
    let virtual_edge = EdgeTreatmentVirtualEdge::Circle {
        center_mm: add(origin, mul(axis, virtual_t)),
        normal: axis,
        radius_mm: virtual_radius,
    };

    Some(evidence(
        solid_id,
        treatment,
        EdgeTreatmentKind::ConicalChamfer,
        first,
        first_edges,
        second,
        second_edges,
        None,
        Some(cone.semi_angle_rad),
        meridian_line_angle(first_line, second_line),
        virtual_edge,
        max_boundary_residual_mm,
    ))
}

#[expect(
    clippy::too_many_arguments,
    reason = "proof helpers keep carrier evidence explicit"
)]
fn evidence(
    solid_id: u64,
    treatment: &FaceInfo,
    kind: EdgeTreatmentKind,
    first: &FaceInfo,
    first_edges: &[u64],
    second: &FaceInfo,
    second_edges: &[u64],
    inferred_radius_mm: Option<f64>,
    inferred_angle_rad: Option<f64>,
    carrier_angle_rad: f64,
    virtual_edge: EdgeTreatmentVirtualEdge,
    max_boundary_residual_mm: f64,
) -> EdgeTreatmentEvidence {
    let mut carriers = [
        EdgeTreatmentCarrier {
            face_id: first.face_id,
            support: support_name(&first.surface).to_owned(),
            shared_edge_ids: first_edges.to_vec(),
        },
        EdgeTreatmentCarrier {
            face_id: second.face_id,
            support: support_name(&second.surface).to_owned(),
            shared_edge_ids: second_edges.to_vec(),
        },
    ];
    carriers.sort_by_key(|carrier| carrier.face_id);
    EdgeTreatmentEvidence {
        solid_id,
        treatment_face_id: treatment.face_id,
        kind,
        strength: match kind {
            EdgeTreatmentKind::CylindricalFillet | EdgeTreatmentKind::ToroidalFillet
                if max_boundary_residual_mm > crate::numeric::NUMERICAL_GEOMETRY_TOL_MM =>
            {
                EdgeTreatmentEvidenceStrength::FittedTangency
            }
            EdgeTreatmentKind::CylindricalFillet | EdgeTreatmentKind::ToroidalFillet => {
                EdgeTreatmentEvidenceStrength::AnalyticTangency
            }
            EdgeTreatmentKind::PlanarChamfer | EdgeTreatmentKind::ConicalChamfer => {
                EdgeTreatmentEvidenceStrength::ContinuationCandidate
            }
        },
        carrier_pair_unique: false,
        treatment_support: support_name(&treatment.surface).to_owned(),
        carriers,
        inferred_radius_mm,
        inferred_setbacks_mm: None,
        first_setback_carrier_normal: None,
        inferred_angle_rad,
        carrier_angle_rad,
        virtual_edge,
        max_boundary_residual_mm,
    }
}

fn planar_chamfer_setbacks(
    first: brep::PlaneSupport,
    second: brep::PlaneSupport,
    treatment: brep::PlaneSupport,
    direction: [f64; 3],
    reference_origin: [f64; 3],
) -> Option<[f64; 2]> {
    let first_normal = normalize(first.normal, DIR_TOL)?;
    let second_normal = normalize(second.normal, DIR_TOL)?;
    let treatment_normal = normalize(treatment.normal, DIR_TOL)?;
    let direction = normalize(direction, DIR_TOL)?;
    let cross_section_offset = dot(direction, reference_origin);
    let virtual_point = three_plane_intersection(
        first_normal,
        dot(first_normal, first.origin_mm),
        second_normal,
        dot(second_normal, second.origin_mm),
        direction,
        cross_section_offset,
    )?;
    let first_contact = three_plane_intersection(
        first_normal,
        dot(first_normal, first.origin_mm),
        treatment_normal,
        dot(treatment_normal, treatment.origin_mm),
        direction,
        cross_section_offset,
    )?;
    let second_contact = three_plane_intersection(
        second_normal,
        dot(second_normal, second.origin_mm),
        treatment_normal,
        dot(treatment_normal, treatment.origin_mm),
        direction,
        cross_section_offset,
    )?;
    let first_setback = norm(sub(first_contact, virtual_point));
    let second_setback = norm(sub(second_contact, virtual_point));
    if !first_setback.is_finite()
        || !second_setback.is_finite()
        || first_setback <= GEOM_TOL_MM
        || second_setback <= GEOM_TOL_MM
    {
        return None;
    }
    Some([first_setback, second_setback])
}

fn plane_intersection_segment(
    first: brep::PlaneSupport,
    second: brep::PlaneSupport,
    direction: [f64; 3],
    reference_origin: [f64; 3],
    first_edges: &[u64],
    second_edges: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
) -> Option<EdgeTreatmentVirtualEdge> {
    let first_normal = normalize(first.normal, DIR_TOL)?;
    let second_normal = normalize(second.normal, DIR_TOL)?;
    let direction = canonical_direction(normalize(direction, DIR_TOL)?);
    let point = three_plane_intersection(
        first_normal,
        dot(first_normal, first.origin_mm),
        second_normal,
        dot(second_normal, second.origin_mm),
        direction,
        dot(direction, reference_origin),
    )?;
    let first_range =
        boundary_axial_range(first_edges, edge_geometry, reference_origin, direction)?;
    let second_range =
        boundary_axial_range(second_edges, edge_geometry, reference_origin, direction)?;
    if !crate::numeric::near_imported_feature_mm((first_range.0 - second_range.0).abs())
        || !crate::numeric::near_imported_feature_mm((first_range.1 - second_range.1).abs())
    {
        return None;
    }
    let start_t = first_range.0.midpoint(second_range.0);
    let end_t = first_range.1.midpoint(second_range.1);
    if end_t - start_t <= GEOM_TOL_MM {
        return None;
    }
    Some(EdgeTreatmentVirtualEdge::Segment {
        start_mm: add(point, mul(direction, start_t)),
        end_mm: add(point, mul(direction, end_t)),
    })
}

fn boundary_axial_range(
    edge_ids: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
    origin: [f64; 3],
    direction: [f64; 3],
) -> Option<(f64, f64)> {
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    for edge_id in edge_ids {
        let edge = edge_geometry.get(edge_id)?;
        for point in [edge.start_mm, edge.end_mm] {
            let parameter = dot(sub(point, origin), direction);
            minimum = minimum.min(parameter);
            maximum = maximum.max(parameter);
        }
    }
    (minimum.is_finite() && maximum.is_finite()).then_some((minimum, maximum))
}

fn three_plane_intersection(
    first_normal: [f64; 3],
    first_offset: f64,
    second_normal: [f64; 3],
    second_offset: f64,
    third_normal: [f64; 3],
    third_offset: f64,
) -> Option<[f64; 3]> {
    let second_cross_third = cross(second_normal, third_normal);
    let third_cross_first = cross(third_normal, first_normal);
    let first_cross_second = cross(first_normal, second_normal);
    let determinant = dot(first_normal, second_cross_third);
    if !determinant.is_finite() || determinant.abs() <= DIR_TOL {
        return None;
    }
    let numerator = add(
        add(
            mul(second_cross_third, first_offset),
            mul(third_cross_first, second_offset),
        ),
        mul(first_cross_second, third_offset),
    );
    Some(mul(numerator, determinant.recip()))
}

fn prove_line_boundary(
    edge_ids: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
    expected_direction: [f64; 3],
    first_surface: &SurfaceSupport,
    second_surface: &SurfaceSupport,
) -> Option<f64> {
    if edge_ids.is_empty() {
        return None;
    }
    let mut max_residual = 0.0_f64;
    for edge_id in edge_ids {
        let edge = edge_geometry.get(edge_id)?;
        let CurveSupport::Line(line) = edge.support else {
            return None;
        };
        let direction = normalize(line.direction, DIR_TOL)?;
        if !parallel(direction, expected_direction) {
            return None;
        }
        for point in [edge.start_mm, edge.end_mm] {
            max_residual = max_residual
                .max(surface_point_residual(point, first_surface)?)
                .max(surface_point_residual(point, second_surface)?);
        }
    }
    Some(max_residual)
}

fn prove_circle_boundary(
    edge_ids: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
    axis: [f64; 3],
    first_surface: &SurfaceSupport,
    second_surface: &SurfaceSupport,
) -> Option<f64> {
    if edge_ids.is_empty() {
        return None;
    }
    let mut max_residual = 0.0_f64;
    for edge_id in edge_ids {
        let edge = edge_geometry.get(edge_id)?;
        let CurveSupport::Circle(circle) = edge.support else {
            return None;
        };
        if !parallel(normalize(circle.normal, DIR_TOL)?, axis) {
            return None;
        }
        for point in [edge.start_mm, edge.end_mm] {
            max_residual = max_residual
                .max(surface_point_residual(point, first_surface)?)
                .max(surface_point_residual(point, second_surface)?);
        }
    }
    Some(max_residual)
}

fn surface_point_residual(point: [f64; 3], surface: &SurfaceSupport) -> Option<f64> {
    match surface {
        SurfaceSupport::Plane(plane) => {
            let normal = normalize(plane.normal, DIR_TOL)?;
            Some(dot(normal, sub(point, plane.origin_mm)).abs())
        }
        SurfaceSupport::Cylinder(cylinder) => {
            let axis = normalize(cylinder.axis, DIR_TOL)?;
            Some(
                (point_to_unit_line_distance(point, cylinder.axis_origin_mm, axis)
                    - cylinder.radius_mm)
                    .abs(),
            )
        }
        SurfaceSupport::Cone(cone) => {
            let axis = normalize(cone.axis, DIR_TOL)?;
            let axial = dot(sub(point, cone.reference_origin_mm), axis);
            let radial = point_to_unit_line_distance(point, cone.reference_origin_mm, axis);
            let expected = cone
                .semi_angle_rad
                .tan()
                .mul_add(axial, cone.reference_radius_mm);
            expected.is_finite().then_some((radial - expected).abs())
        }
        SurfaceSupport::Sphere(sphere) => {
            Some((norm(sub(point, sphere.center_mm)) - sphere.radius_mm).abs())
        }
        SurfaceSupport::Torus(torus) => {
            let axis = normalize(torus.axis, DIR_TOL)?;
            let relative = sub(point, torus.center_mm);
            let axial = dot(relative, axis);
            let radial_vector = sub(relative, axis.map(|component| component * axial));
            let radial = norm(radial_vector);
            Some(((radial - torus.major_radius_mm).hypot(axial) - torus.minor_radius_mm).abs())
        }
        SurfaceSupport::Revolution(_)
        | SurfaceSupport::LinearExtrusion(_)
        | SurfaceSupport::SplineExtrusion(_)
        | SurfaceSupport::Other { .. } => None,
    }
}

fn axisymmetric_meridian_line(
    surface: &SurfaceSupport,
    origin: [f64; 3],
    axis: [f64; 3],
) -> Option<MeridianLine> {
    match surface {
        SurfaceSupport::Plane(plane) => {
            let normal = normalize(plane.normal, DIR_TOL)?;
            if !parallel(normal, axis) {
                return None;
            }
            let t = dot(sub(plane.origin_mm, origin), axis);
            Some(MeridianLine {
                a: 1.0,
                b: 0.0,
                c: -t,
            })
        }
        SurfaceSupport::Cylinder(cylinder) => {
            let source_axis = normalize(cylinder.axis, DIR_TOL)?;
            if !parallel(source_axis, axis)
                || !crate::numeric::near_imported_feature_mm(point_to_unit_line_distance(
                    cylinder.axis_origin_mm,
                    origin,
                    axis,
                ))
            {
                return None;
            }
            Some(MeridianLine {
                a: 0.0,
                b: 1.0,
                c: -cylinder.radius_mm,
            })
        }
        SurfaceSupport::Cone(cone) => {
            let source_axis = normalize(cone.axis, DIR_TOL)?;
            let alignment = dot(source_axis, axis);
            if 1.0 - alignment.abs() > DIR_TOL
                || !crate::numeric::near_imported_feature_mm(point_to_unit_line_distance(
                    cone.reference_origin_mm,
                    origin,
                    axis,
                ))
            {
                return None;
            }
            let reference_t = dot(sub(cone.reference_origin_mm, origin), axis);
            let slope = alignment.signum() * cone.semi_angle_rad.tan();
            let intercept = slope.mul_add(-reference_t, cone.reference_radius_mm);
            if !slope.is_finite() || !intercept.is_finite() {
                return None;
            }
            Some(MeridianLine {
                a: -slope,
                b: 1.0,
                c: -intercept,
            })
        }
        SurfaceSupport::Sphere(_)
        | SurfaceSupport::Torus(_)
        | SurfaceSupport::Revolution(_)
        | SurfaceSupport::LinearExtrusion(_)
        | SurfaceSupport::SplineExtrusion(_)
        | SurfaceSupport::Other { .. } => None,
    }
}

fn meridian_line_intersection(first: MeridianLine, second: MeridianLine) -> Option<(f64, f64)> {
    let determinant = first.a.mul_add(second.b, -second.a * first.b);
    if !determinant.is_finite() || determinant.abs() <= DIR_TOL {
        return None;
    }
    let t = (first.b.mul_add(second.c, -second.b * first.c)) / determinant;
    let radius = (first.c.mul_add(second.a, -second.c * first.a)) / determinant;
    (t.is_finite() && radius.is_finite()).then_some((t, radius))
}

fn meridian_point_line_distance(point: [f64; 2], line: MeridianLine) -> f64 {
    line.a
        .mul_add(point[0], line.b.mul_add(point[1], line.c))
        .abs()
        / line.a.hypot(line.b)
}

fn meridian_lines_parallel(first: MeridianLine, second: MeridianLine) -> bool {
    first.a.mul_add(second.b, -second.a * first.b).abs() <= DIR_TOL
}

fn meridian_line_angle(first: MeridianLine, second: MeridianLine) -> f64 {
    let first_norm = first.a.hypot(first.b);
    let second_norm = second.a.hypot(second.b);
    let cosine = (first.a.mul_add(second.a, first.b * second.b) / (first_norm * second_norm))
        .abs()
        .clamp(-1.0, 1.0);
    cosine.acos()
}

fn plane_angle(first: [f64; 3], second: [f64; 3]) -> f64 {
    dot(first, second).abs().clamp(-1.0, 1.0).acos()
}

fn parallel(first: [f64; 3], second: [f64; 3]) -> bool {
    let Some(first) = normalize(first, DIR_TOL) else {
        return false;
    };
    let Some(second) = normalize(second, DIR_TOL) else {
        return false;
    };
    1.0 - dot(first, second).abs() <= DIR_TOL
}

const fn support_name(surface: &SurfaceSupport) -> &'static str {
    match surface {
        SurfaceSupport::Plane(_) => "plane",
        SurfaceSupport::Cylinder(_) => "cylinder",
        SurfaceSupport::Cone(_) => "cone",
        SurfaceSupport::Sphere(_) => "sphere",
        SurfaceSupport::Torus(_) => "torus",
        SurfaceSupport::Revolution(_) => "revolution",
        SurfaceSupport::LinearExtrusion(_) => "linear_extrusion",
        SurfaceSupport::SplineExtrusion(_) => "spline_extrusion",
        SurfaceSupport::Other { .. } => "other",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn real_multiwire_host_face_is_not_a_removable_chamfer_strip() -> anyhow::Result<()> {
        let source =
            include_bytes!("../validation/fixtures/native_mixed_carrier_chamfer_06d018ae.step");
        let evidence = crate::detect_edge_treatment_evidence_bytes(source)?;
        assert!(
            evidence.iter().all(|item| item.treatment_face_id != 268),
            "source face #268 has both a 12-edge external boundary and a circular hole; it cannot be one removable chamfer strip"
        );
        Ok(())
    }

    #[test]
    fn meridian_lines_intersect_deterministically() {
        let plane = MeridianLine {
            a: 1.0,
            b: 0.0,
            c: -2.0,
        };
        let cylinder = MeridianLine {
            a: 0.0,
            b: 1.0,
            c: -3.0,
        };
        assert_eq!(
            meridian_line_intersection(plane, cylinder),
            Some((2.0, 3.0))
        );
        assert!((meridian_line_angle(plane, cylinder) - std::f64::consts::FRAC_PI_2).abs() < 1e-15);
    }

    #[test]
    fn oblique_terminal_planes_bound_the_sharp_edge() -> anyhow::Result<()> {
        let plane = |origin_mm, normal| brep::PlaneSupport {
            origin_mm,
            normal,
            max_residual_mm: 0.0,
        };
        let first = plane([1., 0., 0.], [1., 0., 0.]);
        let second = plane([0., 2., 0.], [0., 1., 0.]);
        let low = plane([0., 0., -1.], [0., 0., 1.]);
        let high = plane([0., 0., 4.], [-1., -1., 1.]);
        let Some(EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm }) =
            terminal_plane_segment(first, second, [0., 0., 1.], [high, low])
        else {
            anyhow::bail!("nonparallel terminal planes must bound an edge");
        };
        assert!(norm(sub(start_mm, [1., 2., -1.])) < 1e-12);
        assert!(norm(sub(end_mm, [1., 2., 7.])) < 1e-12);
        assert!(terminal_plane_segment(first, second, [0., 0., 1.], [first, low]).is_none());
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn obliquely_terminated_native_fillet_recovers_sharp_edge() -> anyhow::Result<()> {
        use crate::cad_ir::{
            CadModel, CadNode, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile, Profile2d,
            RigidTransform,
        };
        use crate::cad_kernel::{CadKernel, monstertruck::MonstertruckKernel};

        let mut model = CadModel::new();
        let wedge = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![[0., 0.], [4., 0.], [4., 3.6], [0., 2.4]])?,
            vector_mm: [0., 0., 3.],
        });
        let child = model.add_node(CadNode::Transform {
            child: wedge,
            transform: RigidTransform {
                matrix: [
                    [1., 0., 0., 0.],
                    [0., 0., -1., 3.],
                    [0., 1., 0., 0.],
                    [0., 0., 0., 1.],
                ],
            },
        });
        let start = [0., 0., 0.];
        let end = [0., 0., 2.4];
        let root = model.add_node(CadNode::EdgeTreatment {
            child,
            profile: EdgeTreatmentProfile::Round,
            edges: vec![EdgeTreatmentEdge {
                selector: EdgeSelector::Segment {
                    start_mm: start,
                    end_mm: end,
                },
                radius_mm: 0.25,
            }],
        });
        model.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&model, root)?;
        let source = kernel.to_step(&evaluated)?;
        let evidence = crate::detect_edge_treatment_evidence_bytes(source.as_bytes())?;
        let evidence = evidence
            .iter()
            .filter(|item| item.kind == EdgeTreatmentKind::CylindricalFillet)
            .collect::<Vec<_>>();
        let [fillet] = evidence.as_slice() else {
            anyhow::bail!("expected one cylindrical treatment, got {evidence:?}");
        };
        assert!(fillet.carrier_pair_unique);
        let EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } = fillet.virtual_edge else {
            anyhow::bail!("expected a sharp segment");
        };
        assert!(norm(sub(start_mm, start)) <= GEOM_TOL_MM);
        assert!(norm(sub(end_mm, end)) <= GEOM_TOL_MM);
        Ok(())
    }

    #[test]
    fn planar_chamfer_setbacks_preserve_asymmetry() -> anyhow::Result<()> {
        let first = brep::PlaneSupport {
            origin_mm: [0.0, 0.0, 0.0],
            normal: [1.0, 0.0, 0.0],
            max_residual_mm: 0.0,
        };
        let second = brep::PlaneSupport {
            origin_mm: [0.0, 0.0, 0.0],
            normal: [0.0, 1.0, 0.0],
            max_residual_mm: 0.0,
        };
        let treatment = brep::PlaneSupport {
            origin_mm: [0.2, 0.0, 0.0],
            normal: [5.0, 1.0 / 0.35, 0.0],
            max_residual_mm: 0.0,
        };
        let Some(setbacks) =
            planar_chamfer_setbacks(first, second, treatment, [0.0, 0.0, 1.0], [0.0, 0.0, 0.0])
        else {
            anyhow::bail!("orthogonal asymmetric chamfer should have exact setbacks");
        };
        assert!((setbacks[0] - 0.35).abs() < 1.0e-12);
        assert!((setbacks[1] - 0.2).abs() < 1.0e-12);
        Ok(())
    }

    #[test]
    fn supplier_axisymmetric_carriers_with_six_micron_axis_drift_still_match() {
        let mut carrier = brep::CylinderSupport {
            axis_origin_mm: [0.006_7, 0.0, 0.0],
            axis: [0.0, 0.0, 1.0],
            x_direction: [1.0, 0.0, 0.0],
            radius_mm: 2.37,
        };
        let origin = [0.0, 0.0, 0.0];
        let axis = [0.0, 0.0, 1.0];
        let inferred = axisymmetric_meridian_line(&SurfaceSupport::Cylinder(carrier), origin, axis);
        assert!(inferred.is_some());
        carrier.axis_origin_mm[0] = 0.010_1;
        assert!(
            axisymmetric_meridian_line(&SurfaceSupport::Cylinder(carrier), origin, axis,).is_none()
        );
    }

    #[test]
    fn torus_meridian_tangency_has_exact_radius() {
        let plane = MeridianLine {
            a: 1.0,
            b: 0.0,
            c: -1.0,
        };
        let cylinder = MeridianLine {
            a: 0.0,
            b: 1.0,
            c: -4.0,
        };
        let center = [0.75, 3.75];
        assert!((meridian_point_line_distance(center, plane) - 0.25).abs() < 1e-15);
        assert!((meridian_point_line_distance(center, cylinder) - 0.25).abs() < 1e-15);
    }
}
