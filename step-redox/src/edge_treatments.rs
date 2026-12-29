use crate::brep::{self, CurveSupport, SurfaceSupport};
use crate::math3::{
    add, canonical_direction, cross, dot, mul, norm, normalize, point_to_unit_line_distance, sub,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use monstertruck_io::step::load::units::SourceLengthUnits;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use step_p21::ast::EntityInstance;
use step_p21::graph::build_index;

mod miter;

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

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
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
    let units = SourceLengthUnits::new(entities, index);
    let ids = brep::manifold_solid_ids(entities)
        .into_iter()
        .filter(|id| solid_ids.is_none_or(|selected| selected.contains(id)))
        .collect::<Vec<_>>();
    let mut out = crate::reduced_brep::physical_step_solids(entities, index, &units, &ids)
        .flat_map(|solid| detect_reduced_edge_treatments(&solid))
        .collect::<Vec<_>>();
    canonicalize_treatment_evidence(&mut out);
    out
}

fn canonicalize_treatment_evidence(out: &mut Vec<EdgeTreatmentEvidence>) {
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
    mark_unique_carrier_pairs(out);
}

/// Recognize treatments on the current typed B-rep, whether source or edited.
pub(crate) fn detect_reduced_edge_treatments(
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
    canonicalize_treatment_evidence(&mut evidence);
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
                let proof = TreatmentProof {
                    solid_id,
                    treatment,
                    carriers: [
                        CarrierBoundary {
                            face: first,
                            edges: first_edges,
                        },
                        CarrierBoundary {
                            face: second,
                            edges: second_edges,
                        },
                    ],
                    edge_geometry: &edge_geometry,
                };
                let evidence = match &treatment.surface {
                    SurfaceSupport::Cylinder(cylinder) => {
                        prove_cylindrical_fillet(&proof, *cylinder, || {
                            strip_terminal_planes(
                                treatment,
                                faces,
                                &entries,
                                [first_index, second_index],
                            )
                            .or_else(|| {
                                miter::terminal_planes(
                                    &proof,
                                    faces,
                                    &entries,
                                    [first_index, second_index],
                                    &edge_faces,
                                )
                            })
                        })
                    }
                    SurfaceSupport::Plane(plane) => prove_planar_chamfer(&proof, *plane),
                    SurfaceSupport::Torus(torus) => prove_toroidal_fillet(&proof, *torus),
                    SurfaceSupport::Cone(cone) => prove_conical_chamfer(&proof, *cone),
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

#[derive(Clone, Copy)]
struct CarrierBoundary<'a> {
    face: &'a FaceInfo,
    edges: &'a [u64],
}

struct TreatmentProof<'a> {
    solid_id: u64,
    treatment: &'a FaceInfo,
    carriers: [CarrierBoundary<'a>; 2],
    edge_geometry: &'a HashMap<u64, brep::OrientedEdgeUse>,
}

#[derive(Clone, Copy)]
enum BoundaryKind {
    Line,
    Circle,
}

impl TreatmentProof<'_> {
    fn boundary_residual(&self, axis: [f64; 3], kind: BoundaryKind) -> Option<f64> {
        self.carriers.iter().try_fold(0.0_f64, |maximum, carrier| {
            let residual = prove_boundary(
                carrier.edges,
                self.edge_geometry,
                axis,
                &self.treatment.surface,
                &carrier.face.surface,
                kind,
            )?;
            Some(maximum.max(residual))
        })
    }
}

/// A sphere/round seam is a bounded circle in the plane normal to the
/// cylinder axis through the rolling-ball center. Accept exact rational
/// representations only after whole-curve circular coverage is certified.
pub(crate) fn certified_rolling_ball_seam(
    edge: &brep::OrientedEdgeUse,
    cylinder: brep::CylinderSupport,
    sphere: brep::SphereSupport,
) -> Option<()> {
    let axis = normalize(cylinder.axis, DIR_TOL)?;
    if (cylinder.radius_mm - sphere.radius_mm).abs() > GEOM_TOL_MM
        || crate::math3::point_to_unit_line_distance(
            sphere.center_mm,
            cylinder.axis_origin_mm,
            axis,
        ) > GEOM_TOL_MM
    {
        return None;
    }
    let expected = brep::CircleSupport {
        center_mm: sphere.center_mm,
        normal: axis,
        radius_mm: sphere.radius_mm,
        x_direction: normalize(sub(edge.start_mm, sphere.center_mm), DIR_TOL)?,
    };
    let normalized =
        crate::circular_edges::normalize_circular_edge(edge, Some(expected), GEOM_TOL_MM)?;
    let CurveSupport::Circle(circle) = normalized.support else {
        return None;
    };
    if (circle.radius_mm - expected.radius_mm).abs() > GEOM_TOL_MM
        || crate::math3::distance(circle.center_mm, expected.center_mm) > GEOM_TOL_MM
        || !parallel(circle.normal, axis)
    {
        return None;
    }
    crate::circular_edges::circle_edge_sweep(&normalized, circle, GEOM_TOL_MM)?;
    Some(())
}

fn prove_cylindrical_fillet(
    proof: &TreatmentProof<'_>,
    cylinder: brep::CylinderSupport,
    terminal_planes: impl FnOnce() -> Option<[brep::PlaneSupport; 2]>,
) -> Option<EdgeTreatmentEvidence> {
    let [
        CarrierBoundary {
            face: first,
            edges: first_edges,
        },
        CarrierBoundary {
            face: second,
            edges: second_edges,
        },
    ] = proof.carriers;
    let edge_geometry = proof.edge_geometry;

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
    if !first_tangent_residual.is_finite() || !second_tangent_residual.is_finite() {
        return None;
    }
    let mut max_boundary_residual_mm = first_tangent_residual.max(second_tangent_residual);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }

    max_boundary_residual_mm =
        max_boundary_residual_mm.max(proof.boundary_residual(axis, BoundaryKind::Line)?);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }
    let virtual_edge = if let Some(terminals) = terminal_planes() {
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

    Some(proof.evidence(
        EdgeTreatmentKind::CylindricalFillet,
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
fn strip_terminal_runs(
    treatment: &FaceInfo,
    neighbors: &[(usize, Vec<u64>)],
    carriers: [usize; 2],
) -> Option<[usize; 2]> {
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
    if carriers.contains(a) && carriers.contains(c) {
        Some([*b, *d])
    } else if carriers.contains(b) && carriers.contains(d) {
        Some([*a, *c])
    } else {
        None
    }
}

fn strip_terminal_planes(
    treatment: &FaceInfo,
    faces: &[FaceInfo],
    neighbors: &[(usize, Vec<u64>)],
    carriers: [usize; 2],
) -> Option<[brep::PlaneSupport; 2]> {
    let [boundary] = treatment.loops.as_slice() else {
        return None;
    };
    let terminals = strip_terminal_runs(treatment, neighbors, carriers)?;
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

fn prove_planar_chamfer(
    proof: &TreatmentProof<'_>,
    treatment_plane: brep::PlaneSupport,
) -> Option<EdgeTreatmentEvidence> {
    let [
        CarrierBoundary {
            face: first,
            edges: first_edges,
        },
        CarrierBoundary {
            face: second,
            edges: second_edges,
        },
    ] = proof.carriers;
    let edge_geometry = proof.edge_geometry;
    let treatment = proof.treatment;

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

    let max_boundary_residual_mm =
        proof.boundary_residual(virtual_direction, BoundaryKind::Line)?;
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

    let mut result = proof.evidence(
        EdgeTreatmentKind::PlanarChamfer,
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

fn prove_toroidal_fillet(
    proof: &TreatmentProof<'_>,
    torus: brep::TorusSupport,
) -> Option<EdgeTreatmentEvidence> {
    let [first, second] = proof.carriers.map(|carrier| carrier.face);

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
    if !first_tangent_residual.is_finite() || !second_tangent_residual.is_finite() {
        return None;
    }
    let mut max_boundary_residual_mm = (first_tangent_residual - torus.minor_radius_mm)
        .abs()
        .max((second_tangent_residual - torus.minor_radius_mm).abs());
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }

    max_boundary_residual_mm =
        max_boundary_residual_mm.max(proof.boundary_residual(axis, BoundaryKind::Circle)?);
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }
    let virtual_edge = EdgeTreatmentVirtualEdge::Circle {
        center_mm: add(torus.center_mm, mul(axis, virtual_t)),
        normal: axis,
        radius_mm: virtual_radius,
    };

    Some(proof.evidence(
        EdgeTreatmentKind::ToroidalFillet,
        Some(torus.minor_radius_mm),
        None,
        meridian_line_angle(first_line, second_line),
        virtual_edge,
        max_boundary_residual_mm,
    ))
}

/// Return the authored meridian contact only when all of this carrier's
/// circle trims agree. Keep the analytic intersection for non-coaxial or
/// independently rounded split circles instead of choosing one arbitrarily.
fn common_contact_circle(
    proof: &TreatmentProof<'_>,
    carrier: CarrierBoundary<'_>,
    origin: [f64; 3],
    axis: [f64; 3],
) -> Option<(f64, f64)> {
    let station = |id| {
        let CurveSupport::Circle(circle) = proof.edge_geometry.get(id)?.support else {
            return None;
        };
        let offset = point_to_unit_line_distance(circle.center_mm, origin, axis);
        let t = dot(sub(circle.center_mm, origin), axis);
        (offset <= GEOM_TOL_MM && t.is_finite() && circle.radius_mm.is_finite())
            .then_some((t, circle.radius_mm))
    };
    let (first, rest) = carrier.edges.split_first()?;
    let (t, r) = station(first)?;
    rest.iter()
        .all(|id| {
            station(id).is_some_and(|(other_t, other_r)| {
                other_t.to_bits() == t.to_bits() && other_r.to_bits() == r.to_bits()
            })
        })
        .then_some((t, r))
}

fn prove_conical_chamfer(
    proof: &TreatmentProof<'_>,
    cone: brep::ConeSupport,
) -> Option<EdgeTreatmentEvidence> {
    let [first, second] = proof.carriers.map(|carrier| carrier.face);
    let treatment = proof.treatment;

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

    let max_boundary_residual_mm = proof.boundary_residual(axis, BoundaryKind::Circle)?;
    if !crate::numeric::near_imported_feature_mm(max_boundary_residual_mm) {
        return None;
    }
    let virtual_edge = EdgeTreatmentVirtualEdge::Circle {
        center_mm: add(origin, mul(axis, virtual_t)),
        normal: axis,
        radius_mm: virtual_radius,
    };

    // Measure physical setbacks along the two meridian carriers, not
    // the cone's reference radius or its semi-angle. A reference station
    // can lie anywhere on the same cone. Keep the dimensions associated
    // with their sorted carrier identities, as for planar chamfers.
    let contact_setback = |line, carrier| {
        let predicted = meridian_line_intersection(line, treatment_line)?;
        let (contact, residual) = common_contact_circle(proof, carrier, origin, axis)
            .and_then(|measured| {
                let difference = (measured.0 - predicted.0).hypot(measured.1 - predicted.1);
                // Only use trims that independently agree with the carrier
                // intersection to numerical precision. This is not a new
                // fitted-feature tolerance or a rule that forces symmetry.
                (difference <= GEOM_TOL_MM).then_some((measured, difference))
            })
            .unwrap_or((predicted, 0.0));
        let setback = (contact.0 - virtual_t).hypot(contact.1 - virtual_radius);
        (contact.1 >= 0.0 && setback.is_finite() && setback > GEOM_TOL_MM)
            .then_some((setback, residual))
    };
    let (first_setback, first_residual) = contact_setback(first_line, proof.carriers[0])?;
    let (second_setback, second_residual) = contact_setback(second_line, proof.carriers[1])?;
    let setbacks = [first_setback, second_setback];
    let max_boundary_residual_mm = max_boundary_residual_mm
        .max(first_residual)
        .max(second_residual);
    let mut result = proof.evidence(
        EdgeTreatmentKind::ConicalChamfer,
        None,
        Some(cone.semi_angle_rad),
        meridian_line_angle(first_line, second_line),
        virtual_edge,
        max_boundary_residual_mm,
    );
    result.inferred_setbacks_mm = Some(if result.carriers[0].face_id == first.face_id {
        setbacks
    } else {
        [setbacks[1], setbacks[0]]
    });
    Some(result)
}

impl TreatmentProof<'_> {
    fn evidence(
        &self,
        kind: EdgeTreatmentKind,
        inferred_radius_mm: Option<f64>,
        inferred_angle_rad: Option<f64>,
        carrier_angle_rad: f64,
        virtual_edge: EdgeTreatmentVirtualEdge,
        max_boundary_residual_mm: f64,
    ) -> EdgeTreatmentEvidence {
        let mut carriers = self.carriers.map(|carrier| EdgeTreatmentCarrier {
            face_id: carrier.face.face_id,
            support: carrier.face.surface.kind().to_owned(),
            shared_edge_ids: carrier.edges.to_vec(),
        });
        carriers.sort_by_key(|carrier| carrier.face_id);
        EdgeTreatmentEvidence {
            solid_id: self.solid_id,
            treatment_face_id: self.treatment.face_id,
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
            treatment_support: self.treatment.surface.kind().to_owned(),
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

fn prove_boundary(
    edge_ids: &[u64],
    edge_geometry: &HashMap<u64, brep::OrientedEdgeUse>,
    expected_direction: [f64; 3],
    first_surface: &SurfaceSupport,
    second_surface: &SurfaceSupport,
    kind: BoundaryKind,
) -> Option<f64> {
    if edge_ids.is_empty() {
        return None;
    }
    let mut max_residual = 0.0_f64;
    for edge_id in edge_ids {
        let edge = edge_geometry.get(edge_id)?;
        let direction = match (kind, &edge.support) {
            (BoundaryKind::Line, CurveSupport::Line(line)) => line.direction,
            (BoundaryKind::Circle, CurveSupport::Circle(circle)) => circle.normal,
            _ => return None,
        };
        if !parallel(normalize(direction, DIR_TOL)?, expected_direction) {
            return None;
        }
        for point in [edge.start_mm, edge.end_mm] {
            for surface in [first_surface, second_surface] {
                let residual = surface_point_residual(point, surface)?;
                if !residual.is_finite() {
                    return None;
                }
                max_residual = max_residual.max(residual);
            }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn authored_multiwire_caps_are_not_removable_chamfer_strips() -> anyhow::Result<()> {
        let source = crate::test_fixtures::MIXED_CARRIER_CHAMFERS;
        let (_, caps) = crate::test_fixtures::authored_mixed_chamfer_caps()?;
        let evidence = crate::detect_edge_treatment_evidence_bytes(source)?;
        let corners = crate::test_fixtures::authored_corner_chamfers()?;
        assert_eq!(corners.len(), 4);
        let parsed = monstertruck_io::step::load::ParsedStepSource::parse(source)?.exchange;
        let entities = &parsed.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        for cap in caps {
            let loops = brep::face_loops(
                cap,
                entities,
                &index,
                monstertruck_io::step::load::StepModelSpace::AUTHORED,
            )
            .ok_or_else(|| anyhow::anyhow!("authored multiwire cap absent"))?;
            assert_eq!(loops.len(), 2);
            // STEP permits FACE_BOUND for both wires. Identify the
            // independently authored outer octagon and inner circular bore
            // by their geometry, not an optional FACE_OUTER_BOUND marker.
            assert!(loops.iter().any(|ring| {
                ring.edges.len() == 8
                    && ring
                        .edges
                        .iter()
                        .all(|edge| matches!(edge.support, CurveSupport::Line(_)))
            }));
            assert!(
                loops
                    .iter()
                    .any(|ring| matches!(ring.edges.as_slice(), [edge]
                if matches!(edge.support, CurveSupport::Circle(circle)
                    if (circle.radius_mm - 0.6).abs() <= 1e-10
                        && (circle.center_mm[0] - 3.).abs() <= 1e-10
                        && (circle.center_mm[1] - 2.).abs() <= 1e-10)))
            );
            assert!(evidence.iter().all(|item| item.treatment_face_id != cap));
        }
        Ok(())
    }

    #[test]
    fn boundary_proof_requires_finite_residuals_and_matching_curve_kind() {
        let plane = SurfaceSupport::Plane(brep::PlaneSupport {
            origin_mm: [0.0; 3],
            normal: [0.0, 0.0, 1.0],
            max_residual_mm: 0.0,
        });
        let invalid_plane = SurfaceSupport::Plane(brep::PlaneSupport {
            origin_mm: [f64::NAN, 0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            max_residual_mm: 0.0,
        });
        let axis = [1.0, 0.0, 0.0];
        let edge = brep::OrientedEdgeUse {
            oriented_edge_id: 1,
            edge_id: 2,
            curve_id: 3,
            curve_same_sense: true,
            parameter_forward: true,
            start_vertex: 4,
            end_vertex: 5,
            start_mm: [0.0; 3],
            end_mm: axis,
            support: CurveSupport::Line(brep::LineSupport {
                origin_mm: [0.0; 3],
                direction: axis,
            }),
        };
        let mut edges = HashMap::from([(edge.edge_id, edge)]);
        assert_eq!(
            prove_boundary(&[2], &edges, axis, &plane, &plane, BoundaryKind::Line),
            Some(0.0)
        );
        assert!(
            prove_boundary(
                &[2],
                &edges,
                axis,
                &plane,
                &invalid_plane,
                BoundaryKind::Line
            )
            .is_none()
        );
        assert!(prove_boundary(&[2], &edges, axis, &plane, &plane, BoundaryKind::Circle).is_none());
        assert!(prove_boundary(&[], &edges, axis, &plane, &plane, BoundaryKind::Line).is_none());
        assert!(prove_boundary(&[9], &edges, axis, &plane, &plane, BoundaryKind::Line).is_none());
        if let Some(edge) = edges.get_mut(&2) {
            edge.end_mm[0] = f64::NAN;
        }
        assert!(prove_boundary(&[2], &edges, axis, &plane, &plane, BoundaryKind::Line).is_none());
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
    fn authored_split_ring_chamfers_and_round_preserve_physical_dimensions() -> anyhow::Result<()> {
        let families = crate::test_fixtures::authored_ring_families(
            crate::test_fixtures::MULTI_SPLIT_RINGS,
            2,
        )?;
        assert_eq!(families.into_iter().flatten().count(), 6);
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
            chart_outward: true,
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
