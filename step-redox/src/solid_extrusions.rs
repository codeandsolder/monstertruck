use crate::brep::{
    self, BSplineSupport, CurveSupport, OrientedEdgeUse, PlaneSupport, SurfaceSupport,
};
use crate::circular_edges::{circle_angle_3d, circle_edge_sweep, directional_sweep};
use crate::math2::{
    cross as cross2, distance as distance2, dot as dot2, norm as norm2, normalize as normalize2,
    sub as sub2,
};
use crate::math3::{
    add, canonical_direction, cross, distance, dot, mul, norm, normalize as normalize3,
    point_to_unit_line_distance, sub,
};
pub use crate::profile_curves::RecoveredProfileCurve;
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use crate::step_graph::build_index;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
#[cfg(test)]
use monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
#[cfg(test)]
use monstertruck_io::step::load::StepModelSpace;
use monstertruck_io::step::load::units::SourceLengthUnits;
use serde::Serialize;
use std::collections::{HashMap, HashSet};
use std::f64::consts::{PI, TAU};
use step_p21::ast::EntityInstance;

mod loop_containment;
mod side_chains;
mod signed_cap_pairs;
pub(crate) use signed_cap_pairs::detect_signed_cap_pairs_from_reduced;
pub use signed_cap_pairs::{CapInterval, SignedCapPairProposal, detect_signed_cap_pairs};

const NUMERICAL_GEOMETRY_MM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm;
#[cfg(test)]
const GEOM_TOL_MM: f64 = NATIVE_STEP_RECOVERY_MM;
const DIR_TOL: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;
const ANGLE_TOL_RAD: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_extrusion_angle_rad;

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct RecoveredSolidExtrusion {
    pub solid_id: u64,
    /// Effective physical accuracy of the original source.
    pub source_tolerance_mm: f64,
    pub cap_face_ids: [u64; 2],
    pub side_face_ids: Vec<u64>,
    /// Canonical outer profile loop. Kept as the historical field for single-loop API/JSON compatibility.
    pub profile_curves: Vec<RecoveredProfileCurve>,
    /// Canonical hole loops. Empty for the historical single-loop case and omitted from JSON then.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub inner_profile_loops: Vec<Vec<RecoveredProfileCurve>>,
    pub origin_mm: [f64; 3],
    pub x_axis: [f64; 3],
    pub y_axis: [f64; 3],
    pub z_axis: [f64; 3],
    pub height_mm: f64,
    pub max_residual_mm: f64,
}

impl RecoveredSolidExtrusion {
    pub fn profile_loops(&self) -> impl Iterator<Item = &[RecoveredProfileCurve]> {
        std::iter::once(self.profile_curves.as_slice())
            .chain(self.inner_profile_loops.iter().map(Vec::as_slice))
    }

    fn profile_complexity(&self) -> usize {
        self.profile_loops()
            .flatten()
            .map(RecoveredProfileCurve::complexity)
            .sum()
    }

    fn profile_curve_count(&self) -> usize {
        self.profile_loops()
            .map(<[RecoveredProfileCurve]>::len)
            .sum()
    }
}

#[derive(Debug, Clone)]
struct FaceInfo {
    id: u64,
    tolerance_mm: f64,
    surface: SurfaceSupport,
    surface_forward: bool,
    loops: Vec<brep::FaceLoop>,
}

impl FaceInfo {
    fn loop_edges(&self) -> impl Iterator<Item = &OrientedEdgeUse> {
        self.loops.iter().flat_map(|wire| &wire.edges)
    }

    fn edge_count(&self) -> usize { self.loops.iter().map(|wire| wire.edges.len()).sum() }
}

#[derive(Debug, Clone)]
struct CanonicalProfile {
    origin_mm: [f64; 3],
    x_axis: [f64; 3],
    y_axis: [f64; 3],
    curves: Vec<RecoveredProfileCurve>,
    inner_loops: Vec<Vec<RecoveredProfileCurve>>,
}

#[must_use = "The computed detect solid extrusions collection is returned and must be retained or inspected."]
pub fn detect_solid_extrusions(entities: &[EntityInstance]) -> Vec<RecoveredSolidExtrusion> {
    let index = build_index(entities);
    detect_solid_extrusions_with_units(
        entities,
        &index,
        &SourceLengthUnits::new(entities, &index),
        &brep::manifold_solid_ids(entities),
    )
}

/// Detect sharp extrusion cores implied by translated planar cap pairs.
///
/// These candidates deliberately prove only the cap-to-cap translation and
/// canonical profile. They do not claim the source side faces are ruled
/// extrusion walls, so callers must separately explain every residual source
/// face before treating a candidate as whole-solid recovery.
#[must_use = "Detected extrusion core candidates are returned for the recovery decision."]
pub fn detect_extrusion_core_candidates(
    entities: &[EntityInstance],
) -> Vec<RecoveredSolidExtrusion> {
    let index = build_index(entities);
    detect_extrusion_core_candidates_with_index(entities, &index)
}

pub(crate) fn detect_extrusion_core_candidates_with_index(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Vec<RecoveredSolidExtrusion> {
    let units = SourceLengthUnits::new(entities, index);
    let mut out = crate::reduced_brep::physical_step_solids(
        entities,
        index,
        &units,
        &brep::manifold_solid_ids(entities),
    )
    .flat_map(|solid| detect_extrusion_core_candidates_from_reduced(&solid))
    .collect::<Vec<_>>();
    out.sort_by_key(|candidate| candidate.solid_id);
    out
}

/// Retain the canonical per-solid ordering of the section-wide detector.
pub(crate) fn detect_extrusion_core_candidates_from_reduced(
    solid: &ReducedSolid,
) -> Vec<RecoveredSolidExtrusion> {
    let mut out = discover_extrusion_core_candidates(solid);
    out.sort_by(candidate_order);
    out
}

/// Discover two-cap and open-cap candidates from the same immutable face
/// geometry. Neither proposal reopens the STEP entity table.
pub(crate) fn discover_extrusion_core_candidates(
    solid: &ReducedSolid,
) -> Vec<RecoveredSolidExtrusion> {
    let Some(faces) = complete_extrusion_faces(solid) else {
        return Vec::new();
    };
    let mut out = extrusion_core_candidates_from_faces(solid, &faces);
    out.extend(open_cap_side_extrusion_candidates(solid.solid_id(), &faces));
    out
}

/// A single source-cap extrusion station, not a claimed two-cap solid.
///
/// This proposal is *not* an independently recovered body. Only a complete
/// composition whose native output matches the source boundary can be admitted.
#[derive(Debug, Clone)]
pub(crate) struct RecoveredSourceCapExtrusion {
    pub solid_id: u64,
    pub source_tolerance_mm: f64,
    pub cap_face_id: u64,
    pub profile_curves: Vec<RecoveredProfileCurve>,
    pub inner_profile_loops: Vec<Vec<RecoveredProfileCurve>>,
    pub origin_mm: [f64; 3],
    pub x_axis: [f64; 3],
    pub y_axis: [f64; 3],
    pub z_axis: [f64; 3],
    pub height_mm: f64,
    pub max_residual_mm: f64,
}

/// The first source-witnessed station shared by independent axial generators.
fn source_cap_generator_station(
    cap: &FaceInfo,
    side_indices: &HashSet<usize>,
    faces: &[FaceInfo],
    inward: [f64; 3],
) -> Option<f64> {
    let mut heights = Vec::new();
    for edge in cap.loop_edges() {
        for (vertex, at) in [
            (edge.start_vertex, edge.start_mm),
            (edge.end_vertex, edge.end_mm),
        ] {
            for &side_index in side_indices {
                for wall_edge in faces[side_index].loop_edges() {
                    if !matches!(wall_edge.support, CurveSupport::Line(_)) {
                        continue;
                    }
                    let beyond = if wall_edge.start_vertex == vertex {
                        Some(wall_edge.end_mm)
                    } else if wall_edge.end_vertex == vertex {
                        Some(wall_edge.start_mm)
                    } else {
                        None
                    };
                    let Some(other) = beyond else {
                        continue;
                    };
                    let delta = sub(other, at);
                    let height = dot(delta, inward);
                    if height > NUMERICAL_GEOMETRY_MM
                        && norm(sub(delta, mul(inward, height))) <= cap.tolerance_mm
                    {
                        heights.push(height);
                    }
                }
            }
        }
    }
    heights.sort_by(f64::total_cmp);
    let &height = heights.first()?;
    // One accidental line-edge is insufficient evidence of a material core.
    (heights
        .iter()
        .filter(|value| (**value - height).abs() <= cap.tolerance_mm)
        .count()
        >= 2)
        .then_some(height)
}

/// Recover a transverse face's oriented profile in an already established
/// extrusion frame. Unlike a cap proposal, this deliberately retains its
/// absolute in-plane location rather than choosing a new local origin.
pub(crate) fn source_cap_loops_in_frame(
    face: &ReducedFace,
    origin: [f64; 3],
    axes: [[f64; 3]; 3],
    tolerance_mm: f64,
) -> Option<Vec<Vec<RecoveredProfileCurve>>> {
    let face = face_info_from_reduced(face, tolerance_mm)?;
    let [x, y, z] = axes;
    let roles = cap_loop_roles(&face, z)?;
    face.loops
        .iter()
        .zip(roles)
        .map(|(loop_, outer)| {
            canonical_profile_loop(&loop_.edges, origin, x, y, z, outer, face.tolerance_mm)
        })
        .collect()
}

/// Form a cap-derived extrusion proposal for an explicitly given axial station.
///
/// This does not assert that the positive source solid occupies the candidate.
/// In particular, a source cap can bound an *empty* channel: such a proposal
/// must only become a Boolean cutter after complete-source verification.
pub(crate) fn source_cap_extrusion_proposal_at_station(
    solid: &ReducedSolid,
    cap_face_id: u64,
    axis: [f64; 3],
    height_mm: f64,
) -> Option<RecoveredSourceCapExtrusion> {
    let cap = face_info_from_reduced(solid.face(cap_face_id)?, solid.recovery_tolerance_mm())?;
    source_cap_proposal_from_face(solid.solid_id(), &cap, axis, height_mm)
}

fn source_cap_proposal_from_face(
    solid_id: u64,
    cap: &FaceInfo,
    axis: [f64; 3],
    height_mm: f64,
) -> Option<RecoveredSourceCapExtrusion> {
    if !height_mm.is_finite() || height_mm <= NUMERICAL_GEOMETRY_MM {
        return None;
    }
    let SurfaceSupport::Plane(plane) = cap.surface else {
        return None;
    };
    let z_axis = normalize3(axis, DIR_TOL)?;
    if dot(z_axis, normalize3(plane.normal, DIR_TOL)?).abs() < 1.0 - DIR_TOL
        || !face_lies_on_plane(cap, plane)
    {
        return None;
    }
    let roles = cap_loop_roles(cap, z_axis)?;
    let profile = canonical_profile(cap, z_axis, &roles)?;
    Some(RecoveredSourceCapExtrusion {
        solid_id,
        source_tolerance_mm: cap.tolerance_mm,
        cap_face_id: cap.id,
        profile_curves: profile.curves,
        inner_profile_loops: profile.inner_loops,
        origin_mm: profile.origin_mm,
        x_axis: profile.x_axis,
        y_axis: profile.y_axis,
        z_axis,
        height_mm,
        max_residual_mm: plane.max_residual_mm,
    })
}

/// Recover a source cap as a *partial* extrusion, stopping at the earliest
/// source-witnessed axial generator station. The opposite cap need not be
/// exposed: this remains an unverified proposal until a union is independently
/// matched against the original solid's complete oriented boundary.
pub(crate) fn partial_source_cap_extrusion_candidates(
    solid: &ReducedSolid,
) -> Vec<RecoveredSourceCapExtrusion> {
    let faces = solid
        .faces()
        .filter_map(|face| face_info_from_reduced(face, solid.recovery_tolerance_mm()))
        .collect::<Vec<_>>();
    let mut edge_faces = HashMap::<u64, Vec<usize>>::new();
    for (face_index, face) in faces.iter().enumerate() {
        for edge in face.loop_edges() {
            edge_faces.entry(edge.edge_id).or_default().push(face_index);
        }
    }
    let mut candidates = Vec::new();
    for (cap_index, cap) in faces.iter().enumerate() {
        let SurfaceSupport::Plane(plane) = cap.surface else {
            continue;
        };
        if !face_lies_on_plane(cap, plane) {
            continue;
        }
        let Some(normal) = normalize3(plane.normal, DIR_TOL) else {
            continue;
        };
        let inward = mul(normal, if cap.surface_forward { -1.0 } else { 1.0 });
        let mut side_indices = HashSet::new();
        let mut all_edges_attached = true;
        for edge in cap.loop_edges() {
            let Some(attached) = edge_faces.get(&edge.edge_id) else {
                all_edges_attached = false;
                break;
            };
            let [first, second] = attached.as_slice() else {
                all_edges_attached = false;
                break;
            };
            let neighbor = if *first == cap_index { *second } else { *first };
            if neighbor == cap_index {
                all_edges_attached = false;
                break;
            }
            side_indices.insert(neighbor);
        }
        if !all_edges_attached {
            continue;
        }
        let Some(height) = source_cap_generator_station(cap, &side_indices, &faces, inward) else {
            continue;
        };
        if let Some(proposal) = source_cap_proposal_from_face(solid.solid_id(), cap, inward, height)
        {
            candidates.push(proposal);
        }
    }
    candidates.sort_by(|a, b| {
        a.height_mm
            .total_cmp(&b.height_mm)
            .then_with(|| a.cap_face_id.cmp(&b.cap_face_id))
    });
    candidates
}

/// Recover the sharp extrusion core implied by one explicit planar cap pair.
///
/// Unlike [`detect_solid_extrusions`], this proves the two cap loops are exact
/// translations directly from their analytic boundary curves and deliberately
/// does not claim that the source side faces are extrusion walls. It is only a
/// core for a higher-level reconstruction that separately proves and replays
/// every source-side treatment.
#[must_use = "The optional recover extrusion core from cap faces outcome must be inspected to distinguish a value from absence."]
pub fn recover_extrusion_core_from_cap_faces(
    solid_id: u64,
    cap_face_ids: [u64; 2],
    entities: &[EntityInstance],
) -> Option<RecoveredSolidExtrusion> {
    let index = build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let solid =
        crate::reduced_brep::physical_step_solids(entities, &index, &units, &[solid_id]).next()?;
    let faces = complete_extrusion_faces(&solid)?;
    extrusion_core_candidates_from_faces(&solid, &faces)
        .into_iter()
        .find(|candidate| {
            candidate.cap_face_ids == cap_face_ids
                || candidate.cap_face_ids == [cap_face_ids[1], cap_face_ids[0]]
        })
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TreatmentHealedExtrusionCoreCandidate {
    pub core: RecoveredSolidExtrusion,
    pub healed_treatment_face_ids: Vec<u64>,
}

/// Recover an extrusion core after analytically undoing uniquely proven local
/// edge treatments that trim the two requested source caps.
///
/// This is still only a host candidate: treatment replay and whole-solid
/// source/rebuild boundary equivalence are required before semantic admission.
#[must_use = "The optional recover treatment healed extrusion core from cap faces outcome must be inspected to distinguish a value from absence."]
pub fn recover_treatment_healed_extrusion_core_from_cap_faces(
    solid_id: u64,
    cap_face_ids: [u64; 2],
    entities: &[EntityInstance],
) -> Option<TreatmentHealedExtrusionCoreCandidate> {
    let index = build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let mut reduced =
        crate::reduced_brep::physical_step_solids(entities, &index, &units, &[solid_id]).next()?;
    let evidence = crate::edge_treatments::detect_reduced_edge_treatments(&reduced);
    let cap_set = cap_face_ids.into_iter().collect::<HashSet<_>>();
    let profile_faces = crate::edge_treatments::reciprocal_planar_profile_faces(&evidence);
    let mut reductions = evidence
        .iter()
        .filter(|item| {
            item.solid_id == solid_id
                && item.carrier_pair_unique
                && !profile_faces.contains(&(item.solid_id, item.treatment_face_id))
                && item
                    .carriers
                    .iter()
                    .any(|carrier| cap_set.contains(&carrier.face_id))
        })
        .collect::<Vec<_>>();
    reductions.sort_by_key(|item| item.treatment_face_id);
    reductions.dedup_by_key(|item| item.treatment_face_id);

    let mut healed_treatment_face_ids = Vec::new();
    let mut max_treatment_residual_mm = 0.0_f64;
    for item in reductions {
        reduced.remove_edge_treatment(item)?;
        healed_treatment_face_ids.push(item.treatment_face_id);
        max_treatment_residual_mm = max_treatment_residual_mm.max(item.max_boundary_residual_mm);
    }
    if healed_treatment_face_ids.is_empty() {
        return None;
    }

    let mut faces = Vec::new();
    let mut unreadable_planes = Vec::<PlaneSupport>::new();
    for face in reduced.faces() {
        if let Some(face) = face_info_from_reduced(face, reduced.recovery_tolerance_mm()) {
            faces.push(face);
        } else if let SurfaceSupport::Plane(plane) = face.surface {
            unreadable_planes.push(plane);
        }
    }
    let first_index = faces.iter().position(|face| face.id == cap_face_ids[0])?;
    let second_index = faces.iter().position(|face| face.id == cap_face_ids[1])?;
    let pair = ordered_cap_pair(first_index, second_index, &faces)?;
    let translated_residual = prove_translated_caps(&pair)?;
    if has_intervening_translated_boundary(&pair, &faces)
        || unreadable_planes
            .iter()
            .copied()
            .any(|plane| unreadable_parallel_plane_may_intervene(&pair, plane))
    {
        return None;
    }
    let profile = canonical_profile(pair.bottom, pair.z_axis, &pair.bottom_loop_roles)?;
    Some(TreatmentHealedExtrusionCoreCandidate {
        core: RecoveredSolidExtrusion {
            solid_id,
            source_tolerance_mm: pair.bottom.tolerance_mm,
            cap_face_ids: [pair.bottom.id, pair.top.id],
            side_face_ids: Vec::new(),
            profile_curves: profile.curves,
            inner_profile_loops: profile.inner_loops,
            origin_mm: profile.origin_mm,
            x_axis: profile.x_axis,
            y_axis: profile.y_axis,
            z_axis: pair.z_axis,
            height_mm: pair.height_mm,
            max_residual_mm: translated_residual.max(max_treatment_residual_mm),
        },
        healed_treatment_face_ids,
    })
}

fn unreadable_parallel_plane_may_intervene(pair: &CapPairProof<'_>, plane: PlaneSupport) -> bool {
    let SurfaceSupport::Plane(bottom_plane) = pair.bottom.surface else {
        return true;
    };
    if !parallel(plane.normal, bottom_plane.normal) {
        return false;
    }
    let offset = dot(pair.z_axis, sub(plane.origin_mm, bottom_plane.origin_mm));
    offset > NUMERICAL_GEOMETRY_MM && offset < pair.height_mm - NUMERICAL_GEOMETRY_MM
}

fn face_info_from_reduced(face: &ReducedFace, tolerance_mm: f64) -> Option<FaceInfo> {
    if matches!(face.surface, SurfaceSupport::Other { .. })
        || face.loops.is_empty()
        || face.loops.iter().any(|loop_| {
            loop_.edges.is_empty()
                || loop_
                    .edges
                    .iter()
                    .any(|edge| matches!(edge.support, CurveSupport::Other { .. }))
        })
    {
        return None;
    }
    let loops = brep::normalize_straight_spline_loops(face.loops.clone());
    Some(FaceInfo {
        id: face.id,
        tolerance_mm,
        surface: face.surface.clone(),
        surface_forward: face.surface_forward,
        loops,
    })
}

/// Recover an extrusion from one complete source cap and its adjacent
/// generator edges. The opposite source cap may be partly obscured by an
/// attached feature, so its *support plane*, not its trimmed outline, fixes
/// the extrusion height. An eventual union must prove the complete source
/// boundary independently before this is admitted as CAD.
fn open_cap_side_extrusion_candidates(
    solid_id: u64,
    faces: &[FaceInfo],
) -> Vec<RecoveredSolidExtrusion> {
    let mut adjacent = HashMap::<u64, Vec<usize>>::new();
    for (face_index, face) in faces.iter().enumerate() {
        for edge in face.loop_edges() {
            adjacent.entry(edge.edge_id).or_default().push(face_index);
        }
    }
    (0..faces.len())
        .filter_map(|index| open_cap_side_extrusion_candidate(solid_id, index, faces, &adjacent))
        .collect()
}

fn cap_side_generator_length(
    cap: &FaceInfo,
    side_indices: &HashSet<usize>,
    faces: &[FaceInfo],
    vertex: u64,
    inward: [f64; 3],
) -> Option<f64> {
    let source_point = cap.loop_edges().find_map(|edge| {
        if edge.start_vertex == vertex {
            Some(edge.start_mm)
        } else if edge.end_vertex == vertex {
            Some(edge.end_mm)
        } else {
            None
        }
    })?;
    let mut connector = None;
    for &side_index in side_indices {
        for edge in faces[side_index].loop_edges() {
            if !matches!(edge.support, CurveSupport::Line(_)) {
                continue;
            }
            let other = if edge.start_vertex == vertex {
                Some(edge.end_mm)
            } else if edge.end_vertex == vertex {
                Some(edge.start_mm)
            } else {
                None
            };
            let Some(other) = other else { continue };
            let delta = sub(other, source_point);
            let height = dot(delta, inward);
            if height <= DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm
                || norm(sub(delta, mul(inward, height))) > cap.tolerance_mm
            {
                continue;
            }
            if connector.is_some_and(|old: f64| (old - height).abs() > cap.tolerance_mm) {
                return None;
            }
            connector = Some(height);
        }
    }
    connector
}

fn open_cap_side_extrusion_candidate(
    solid_id: u64,
    cap_index: usize,
    faces: &[FaceInfo],
    edge_faces: &HashMap<u64, Vec<usize>>,
) -> Option<RecoveredSolidExtrusion> {
    let cap = &faces[cap_index];
    let SurfaceSupport::Plane(cap_plane) = cap.surface else {
        return None;
    };
    if !face_lies_on_plane(cap, cap_plane) {
        return None;
    }
    let normal = normalize3(cap_plane.normal, DIR_TOL)?;
    let inward = mul(normal, if cap.surface_forward { -1.0 } else { 1.0 });
    let profile = canonical_profile(cap, inward, &cap_loop_roles(cap, inward)?)?;
    let mut side_indices = HashSet::new();
    let mut lengths = Vec::<f64>::new();
    let mut top_vertices = HashSet::<u64>::new();
    for edge in cap.loop_edges() {
        top_vertices.insert(edge.start_vertex);
        top_vertices.insert(edge.end_vertex);
        let [first, second] = edge_faces.get(&edge.edge_id)?.as_slice() else {
            return None;
        };
        let side_index = if *first == cap_index {
            *second
        } else if *second == cap_index {
            *first
        } else {
            return None;
        };
        let side = &faces[side_index];
        let SurfaceSupport::Plane(side_plane) = side.surface else {
            return None;
        };
        if dot(normal, side_plane.normal).abs() > DIR_TOL
            || !edge_lies_on_plane(edge, side_plane, cap.tolerance_mm)
            || !face_lies_on_plane(side, side_plane)
        {
            return None;
        }
        side_indices.insert(side_index);
    }
    for vertex in top_vertices {
        lengths.push(cap_side_generator_length(
            cap,
            &side_indices,
            faces,
            vertex,
            inward,
        )?);
    }
    let first_height = *lengths.first()?;
    if lengths
        .iter()
        .any(|height| (height - first_height).abs() > cap.tolerance_mm)
    {
        return None;
    }
    let mut matching_bottom_faces = faces.iter().filter(|f| {
        if f.id == cap.id {
            return false;
        }
        let SurfaceSupport::Plane(other) = f.surface else {
            return false;
        };
        if !parallel(other.normal, cap_plane.normal) {
            return false;
        }
        let height = dot(sub(other.origin_mm, cap_plane.origin_mm), inward);
        (height - first_height).abs() <= cap.tolerance_mm && face_lies_on_plane(f, other)
    });
    let bottom = matching_bottom_faces.next()?;
    if matching_bottom_faces.next().is_some() {
        return None;
    }
    let mut side_face_ids = side_indices
        .into_iter()
        .map(|index| faces[index].id)
        .collect::<Vec<_>>();
    side_face_ids.sort_unstable();
    Some(RecoveredSolidExtrusion {
        solid_id,
        source_tolerance_mm: cap.tolerance_mm,
        cap_face_ids: [bottom.id, cap.id],
        side_face_ids,
        profile_curves: profile.curves,
        inner_profile_loops: profile.inner_loops,
        origin_mm: profile.origin_mm,
        x_axis: profile.x_axis,
        y_axis: profile.y_axis,
        z_axis: inward,
        height_mm: first_height,
        max_residual_mm: cap_plane.max_residual_mm.max(
            lengths
                .iter()
                .map(|length| (length - first_height).abs())
                .fold(0.0_f64, f64::max),
        ),
    })
}

/// The source B-rep boundary cannot pass through the *strict interior* of
/// any material-only extrusion core. Such a core necessarily invents material
/// across an original void or exterior boundary.
///
/// STEP lines and circles supply exact analytic boundary witnesses. Full-span
/// B-splines can also supply evaluated witnesses when both source endpoints
/// match the corresponding curve endpoints. The inside predicate supports
/// planar line and circular-arc profiles (including cavities and nonconvex
/// loops). Unsupported or ambiguous geometry supplies no pruning evidence. This is
/// a candidate filter, *not* a source-equivalence proof: the final evaluated
/// union must still pass the complete analytic boundary comparison.
pub(crate) fn discard_boundary_penetrating_extrusion_cores(
    solid: &ReducedSolid,
    candidates: Vec<RecoveredSolidExtrusion>,
) -> Vec<RecoveredSolidExtrusion> {
    let mut seen_edges = HashSet::new();
    let mut witness_points = Vec::<[f64; 3]>::new();
    for face in solid
        .faces()
        .filter_map(|face| face_info_from_reduced(face, solid.recovery_tolerance_mm()))
    {
        for edge in face.loop_edges() {
            if seen_edges.insert(edge.edge_id) {
                witness_points.extend(source_boundary_edge_witness_points(edge));
            }
        }
    }
    candidates
        .into_iter()
        .filter(|core| {
            !witness_points
                .iter()
                .any(|point| core_strictly_contains_source_boundary_point(core, *point))
        })
        .collect()
}

/// Exact locations on a STEP edge, not approximations of its mesh.
/// A B-spline edge may be a proper trim of its parent spline; without a
/// proven parameter interval we deliberately skip those interior samples.
pub(crate) fn source_boundary_edge_witness_points(edge: &OrientedEdgeUse) -> Vec<[f64; 3]> {
    const FRACTIONS: [f64; 3] = [0.25, 0.5, 0.75];
    match &edge.support {
        CurveSupport::Line(_) => FRACTIONS
            .map(|fraction| {
                add(
                    edge.start_mm,
                    mul(sub(edge.end_mm, edge.start_mm), fraction),
                )
            })
            .into(),
        CurveSupport::Circle(circle) => {
            let Some(start) = circle_angle_3d(edge.start_mm, *circle, NUMERICAL_GEOMETRY_MM) else {
                return Vec::new();
            };
            let Some(sweep) = circle_edge_sweep(edge, *circle, NUMERICAL_GEOMETRY_MM) else {
                return Vec::new();
            };
            let Some(y_axis) = normalize(cross(circle.normal, circle.x_direction)) else {
                return Vec::new();
            };
            if !sweep.is_finite()
                || sweep.abs() <= DIR_TOL
                || circle.radius_mm <= DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm
            {
                return Vec::new();
            }
            FRACTIONS
                .map(|fraction| {
                    let theta = sweep.mul_add(fraction, start);
                    add(
                        circle.center_mm,
                        add(
                            mul(circle.x_direction, circle.radius_mm * theta.cos()),
                            mul(y_axis, circle.radius_mm * theta.sin()),
                        ),
                    )
                })
                .into()
        }
        CurveSupport::BSpline(spline) => {
            let Some((start, end)) = crate::boundary_proof::bspline_domain(spline) else {
                return Vec::new();
            };
            let Some(first) = crate::boundary_proof::evaluate_bspline(spline, start) else {
                return Vec::new();
            };
            let Some(last) = crate::boundary_proof::evaluate_bspline(spline, end) else {
                return Vec::new();
            };
            let endpoints_match = (distance(first, edge.start_mm) <= NUMERICAL_GEOMETRY_MM
                && distance(last, edge.end_mm) <= NUMERICAL_GEOMETRY_MM)
                || (distance(first, edge.end_mm) <= NUMERICAL_GEOMETRY_MM
                    && distance(last, edge.start_mm) <= NUMERICAL_GEOMETRY_MM);
            if !endpoints_match {
                return Vec::new();
            }
            FRACTIONS
                .into_iter()
                .filter_map(|fraction| {
                    crate::boundary_proof::evaluate_bspline(
                        spline,
                        (end - start).mul_add(fraction, start),
                    )
                })
                .collect()
        }
        CurveSupport::Other { .. } => Vec::new(),
    }
}

fn core_strictly_contains_source_boundary_point(
    core: &RecoveredSolidExtrusion,
    point: [f64; 3],
) -> bool {
    // Strict geometric contradiction requires separation from *all* core
    // boundary faces, not numerical equality on a common cap or cavity wall.
    let margin = 4.0 * core.source_tolerance_mm;
    let relative = sub(point, core.origin_mm);
    let depth = dot(relative, core.z_axis);
    if depth <= margin || depth >= core.height_mm - margin {
        return false;
    }
    let local = [dot(relative, core.x_axis), dot(relative, core.y_axis)];
    if strict_profile_contains(&core.profile_curves, local, margin) != Some(true) {
        return false;
    }
    core.inner_profile_loops
        .iter()
        .all(|hole| strict_profile_contains(hole, local, margin) == Some(false))
}

fn point_on_curve(curve: &RecoveredProfileCurve, point: [f64; 2], tolerance_mm: f64) -> bool {
    match curve {
        RecoveredProfileCurve::Line {
            start_mm, end_mm, ..
        } => {
            let delta = sub2(*end_mm, *start_mm);
            let length2 = dot2(delta, delta);
            if length2
                <= DEFAULT_STEP_RECOVERY_TOLERANCES
                    .numerical_geometry_mm
                    .powi(2)
            {
                return false;
            }
            let t = (dot2(sub2(point, *start_mm), delta) / length2).clamp(0.0, 1.0);
            distance2(
                point,
                [
                    t.mul_add(delta[0], start_mm[0]),
                    t.mul_add(delta[1], start_mm[1]),
                ],
            ) <= tolerance_mm
        }
        RecoveredProfileCurve::CircleArc {
            center_mm,
            radius_mm,
            start_angle_rad,
            end_angle_rad,
            ..
        } => {
            let d = sub2(point, *center_mm);
            (d[0].hypot(d[1]) - radius_mm).abs() <= tolerance_mm
                && angle_on_arc(
                    d[1].atan2(d[0]),
                    *start_angle_rad,
                    *end_angle_rad,
                    tolerance_mm / radius_mm,
                )
        }
        _ => false,
    }
}

/// Immutable ray-selection evidence shared across queries on one profile.
/// Preserve exact coordinates; coincident endpoints contribute the same
/// forbidden angle and cannot change the largest open angular interval.
struct PreparedRayRing<'a> {
    ring: &'a [RecoveredProfileCurve],
    obstacles: Option<Vec<RayObstacle>>,
}

#[derive(Clone, Copy)]
enum RayObstacle {
    Vertex([f64; 2]),
    Circle([f64; 2], f64),
}

impl RayObstacle {
    fn key(self) -> [u64; 4] {
        match self {
            Self::Vertex([x, y]) => [0, x.to_bits(), y.to_bits(), 0],
            Self::Circle([x, y], r) => [1, x.to_bits(), y.to_bits(), r.to_bits()],
        }
    }
}

fn ray_obstacles(ring: &[RecoveredProfileCurve]) -> impl Iterator<Item = Option<RayObstacle>> + '_ {
    ring.iter().flat_map(|curve| {
        let circle = match curve {
            RecoveredProfileCurve::CircleArc {
                center_mm,
                radius_mm,
                ..
            } => Some(RayObstacle::Circle(*center_mm, *radius_mm)),
            _ => None,
        };
        [
            curve.start_point().map(RayObstacle::Vertex),
            curve.end_point().map(RayObstacle::Vertex),
        ]
        .into_iter()
        .chain(circle.map(Some))
    })
}

impl<'a> PreparedRayRing<'a> {
    fn new(ring: &'a [RecoveredProfileCurve]) -> Self {
        let obstacles = (|| {
            let mut seen = rustc_hash::FxHashSet::default();
            let mut unique = Vec::new();
            for obstacle in ray_obstacles(ring) {
                let obstacle = obstacle?;
                if seen.insert(obstacle.key()) {
                    unique.push(obstacle);
                }
            }
            Some(unique)
        })();
        Self { ring, obstacles }
    }

    fn on_boundary(&self, point: [f64; 2], margin: f64) -> bool {
        self.ring
            .iter()
            .any(|curve| point_on_curve(curve, point, margin))
    }

    fn contains(&self, point: [f64; 2], margin: f64) -> Option<bool> {
        rotated_ray_inclusion(
            self.ring,
            point,
            margin,
            self.obstacles.as_ref()?.iter().copied().map(Some),
        )
    }
}

/// The same borrowed analytic containment evaluator for both recovered prism
/// kinds. The cap geometry is immutable while a family selects witnesses.
pub(crate) struct PreparedCap<'a> {
    origin: [f64; 3],
    axes: [[f64; 3]; 3],
    height: f64,
    tolerance: f64,
    outer: PreparedRayRing<'a>,
    holes: Vec<PreparedRayRing<'a>>,
}

impl<'a> PreparedCap<'a> {
    pub(crate) fn from_cap(cap: &'a RecoveredSourceCapExtrusion) -> Self {
        Self::new(
            cap.origin_mm,
            [cap.x_axis, cap.y_axis, cap.z_axis],
            cap.height_mm,
            cap.source_tolerance_mm,
            &cap.profile_curves,
            &cap.inner_profile_loops,
        )
    }

    pub(crate) fn from_prism(prism: &'a RecoveredSolidExtrusion) -> Self {
        Self::new(
            prism.origin_mm,
            [prism.x_axis, prism.y_axis, prism.z_axis],
            prism.height_mm,
            prism.source_tolerance_mm,
            &prism.profile_curves,
            &prism.inner_profile_loops,
        )
    }

    fn new(
        origin: [f64; 3],
        axes: [[f64; 3]; 3],
        height: f64,
        tolerance: f64,
        outer: &'a [RecoveredProfileCurve],
        holes: &'a [Vec<RecoveredProfileCurve>],
    ) -> Self {
        Self {
            origin,
            axes,
            height,
            tolerance,
            outer: PreparedRayRing::new(outer),
            holes: holes
                .iter()
                .map(|ring| PreparedRayRing::new(ring))
                .collect(),
        }
    }

    pub(crate) fn contains(&self, point: [f64; 3]) -> bool {
        let relative = sub(point, self.origin);
        let z = dot(relative, self.axes[2]);
        let margin = self.tolerance;
        if z < -margin || z > self.height + margin {
            return false;
        }
        let p = [dot(relative, self.axes[0]), dot(relative, self.axes[1])];
        (self.outer.on_boundary(p, margin) || self.outer.contains(p, margin) == Some(true))
            && self
                .holes
                .iter()
                .all(|ring| ring.on_boundary(p, margin) || ring.contains(p, margin) == Some(false))
    }

    pub(crate) fn strictly_contains(&self, point: [f64; 3], margin: f64) -> bool {
        let relative = sub(point, self.origin);
        let z = dot(relative, self.axes[2]);
        if z <= margin || z >= self.height - margin {
            return false;
        }
        let p = [dot(relative, self.axes[0]), dot(relative, self.axes[1])];
        self.outer.contains(p, margin) == Some(true)
            && self
                .holes
                .iter()
                .all(|ring| ring.contains(p, margin) == Some(false))
    }
}

/// Pick a ray separated from all endpoints and circular tangencies, then use
/// the same analytic strict inclusion test as the extrusion-core recognizer.
/// No perturbed sample point or polygonal approximation is involved.
pub(crate) fn profile_contains_with_rotated_ray(
    ring: &[RecoveredProfileCurve],
    point: [f64; 2],
    margin: f64,
) -> Option<bool> {
    rotated_ray_inclusion(ring, point, margin, ray_obstacles(ring))
}

fn rotated_ray_inclusion(
    ring: &[RecoveredProfileCurve],
    point: [f64; 2],
    margin: f64,
    obstacles: impl Iterator<Item = Option<RayObstacle>>,
) -> Option<bool> {
    let mut forbidden = smallvec::SmallVec::<[f64; 16]>::new();
    for obstacle in obstacles {
        match obstacle? {
            RayObstacle::Vertex(vertex) => {
                let relative = sub2(vertex, point);
                if relative[0].hypot(relative[1]) <= margin {
                    return None;
                }
                forbidden.push(relative[1].atan2(relative[0]).rem_euclid(PI));
            }
            RayObstacle::Circle(center, radius) => {
                let relative = sub2(center, point);
                let distance = relative[0].hypot(relative[1]);
                if distance >= radius {
                    let bearing = relative[1].atan2(relative[0]);
                    let tangent = (radius / distance).asin();
                    forbidden.extend([
                        (bearing - tangent).rem_euclid(PI),
                        (bearing + tangent).rem_euclid(PI),
                    ]);
                }
            }
        }
    }
    forbidden.sort_by(f64::total_cmp);
    let first = *forbidden.first()?;
    forbidden.push(first + PI);
    let interval = forbidden
        .windows(2)
        .max_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))?;
    let angle = interval[0].midpoint(interval[1]);
    let (sin, cos) = angle.sin_cos();
    let rotate = |p| {
        let [x, y] = sub2(p, point);
        [x.mul_add(cos, y * sin), y.mul_add(cos, -x * sin)]
    };
    // The inclusion predicate only consumes curve geometry. Stream the
    // rotated curves through it without copying provenance or allocating a
    // second ring. Keep the same rotation and endpoint arithmetic.
    let rotated = ring.iter().map(|curve| match curve {
        RecoveredProfileCurve::Line {
            start_mm, end_mm, ..
        } => Some(RecoveredProfileCurve::Line {
            source_edge_ids: Vec::new(),
            start_mm: rotate(*start_mm),
            end_mm: rotate(*end_mm),
        }),
        RecoveredProfileCurve::CircleArc {
            center_mm,
            radius_mm,
            start_angle_rad,
            end_angle_rad,
            ..
        } => Some(RecoveredProfileCurve::CircleArc {
            source_edge_ids: Vec::new(),
            center_mm: rotate(*center_mm),
            radius_mm: *radius_mm,
            start_angle_rad: start_angle_rad - angle,
            end_angle_rad: end_angle_rad - angle,
        }),
        _ => None,
    });
    strict_profile_contains_iter(rotated, ring.len(), [0.0; 2], margin)
}

/// Strict odd-even inclusion for closed line/circular-arc profiles. This
/// rejects uncertain ray crossings, tangencies and boundary proximity rather
/// than interpreting a numerical tie as inside. Spline profiles are not
/// classified by this filter until their true trim interval is represented.
pub(crate) fn strict_profile_contains(
    loop_: &[RecoveredProfileCurve],
    point: [f64; 2],
    margin: f64,
) -> Option<bool> {
    strict_profile_contains_iter(loop_.iter().map(Some), loop_.len(), point, margin)
}

fn strict_profile_contains_iter<C: std::borrow::Borrow<RecoveredProfileCurve>>(
    curves: impl Iterator<Item = Option<C>>,
    count: usize,
    point: [f64; 2],
    margin: f64,
) -> Option<bool> {
    if count == 0 || !point.iter().all(|v| v.is_finite()) {
        return None;
    }
    let mut first = None;
    let mut previous = None;
    let mut crossings = 0_usize;
    for curve in curves {
        let curve = curve?;
        let curve = curve.borrow();
        let start = curve.start_point()?;
        let end = curve.end_point()?;
        if previous.is_some_and(|p| distance2(p, start) > margin) {
            return None;
        }
        first.get_or_insert(start);
        previous = Some(end);
        if count == 1 {
            if distance2(start, end) > margin {
                return None;
            }
            if let RecoveredProfileCurve::CircleArc {
                center_mm,
                radius_mm,
                start_angle_rad,
                end_angle_rad,
                ..
            } = curve
                && (*end_angle_rad - *start_angle_rad).abs() >= TAU - DIR_TOL
            {
                let radial = distance2(point, *center_mm);
                return ((radial - radius_mm).abs() > margin).then_some(radial < *radius_mm);
            }
        }
        match curve {
            RecoveredProfileCurve::Line {
                start_mm: a,
                end_mm: b,
                ..
            } => {
                let edge = sub2(*b, *a);
                let length2 = dot2(edge, edge);
                if !length2.is_finite()
                    || length2
                        <= DEFAULT_STEP_RECOVERY_TOLERANCES
                            .numerical_geometry_mm
                            .powi(2)
                {
                    return None;
                }
                let t = (dot2(sub2(point, *a), edge) / length2).clamp(0.0, 1.0);
                let nearest = [t.mul_add(edge[0], a[0]), t.mul_add(edge[1], a[1])];
                if distance2(point, nearest) <= margin {
                    return None;
                }
                // Intersections at an endpoint are uncertain unless they lie
                // strictly to the left of the ray origin (no contribution).
                if (point[1] - a[1]).abs() <= margin || (point[1] - b[1]).abs() <= margin {
                    return None;
                }
                if (a[1] > point[1]) != (b[1] > point[1])
                    && point[0] < a[0] + (point[1] - a[1]) * edge[0] / edge[1]
                {
                    crossings += 1;
                }
            }
            RecoveredProfileCurve::CircleArc {
                center_mm: center,
                radius_mm: radius,
                start_angle_rad: start,
                end_angle_rad: end,
                ..
            } => {
                if *radius <= DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm
                    || !radius.is_finite()
                {
                    return None;
                }
                crossings +=
                    circle_arc_ray_crossings(*center, *radius, *start, *end, point, margin)?;
            }
            RecoveredProfileCurve::Bezier { .. } | RecoveredProfileCurve::BSpline { .. } => {
                return None;
            }
        }
    }
    if distance2(previous?, first?) > margin {
        return None;
    }
    Some(crossings % 2 == 1)
}

/// Analytic intersections of an arc with the positive horizontal ray.
/// Refuse endpoint, tangent and boundary ambiguity instead of guessing.
fn circle_arc_ray_crossings(
    center: [f64; 2],
    radius: f64,
    start: f64,
    end: f64,
    point: [f64; 2],
    margin: f64,
) -> Option<usize> {
    if !start.is_finite()
        || !end.is_finite()
        || (end - start).abs() <= DIR_TOL
        || (end - start).abs() > TAU + DIR_TOL
    {
        return None;
    }
    let relative = sub2(point, center);
    let radial = norm2(relative);
    let full_circle = (end - start).abs() >= TAU - DIR_TOL;
    let angle = relative[1].atan2(relative[0]);
    if (radial - radius).abs() <= margin && (full_circle || angle_on_arc(angle, start, end, 0.0)) {
        return None;
    }
    if !full_circle {
        let a = [
            radius.mul_add(start.cos(), center[0]),
            radius.mul_add(start.sin(), center[1]),
        ];
        let b = [
            radius.mul_add(end.cos(), center[0]),
            radius.mul_add(end.sin(), center[1]),
        ];
        if distance2(point, a) <= margin
            || distance2(point, b) <= margin
            || (point[1] - a[1]).abs() <= margin
            || (point[1] - b[1]).abs() <= margin
        {
            return None;
        }
    }
    let dy = relative[1];
    if dy.abs() >= radius - margin {
        return ((dy.abs() - radius).abs() > margin).then_some(0);
    }
    let dx = dy.mul_add(-dy, radius * radius).sqrt();
    Some(
        [
            (dy.atan2(dx), center[0] + dx),
            (dy.atan2(-dx), center[0] - dx),
        ]
        .into_iter()
        .filter(|&(theta, x)| x > point[0] && (full_circle || angle_on_arc(theta, start, end, 0.0)))
        .count(),
    )
}

pub(crate) fn angle_on_arc(angle: f64, start: f64, end: f64, tolerance: f64) -> bool {
    let sweep = end - start;
    if sweep >= 0.0 {
        (angle - start).rem_euclid(TAU) <= sweep + tolerance
    } else {
        (start - angle).rem_euclid(TAU) <= -sweep + tolerance
    }
}

fn complete_extrusion_faces(solid: &ReducedSolid) -> Option<Vec<FaceInfo>> {
    solid
        .faces()
        .map(|face| face_info_from_reduced(face, solid.recovery_tolerance_mm()))
        .collect()
}

fn extrusion_core_candidates_from_faces(
    solid: &ReducedSolid,
    faces: &[FaceInfo],
) -> Vec<RecoveredSolidExtrusion> {
    // Declining a sharp core through a uniquely interpreted treatment is
    // negative evidence only; it does not admit a treatment on its own.
    let treatment_face_ids = crate::edge_treatments::detect_reduced_edge_treatments(solid)
        .into_iter()
        .filter(|evidence| evidence.carrier_pair_unique)
        .map(|evidence| evidence.treatment_face_id)
        .collect::<HashSet<_>>();
    let mut out = Vec::new();
    for first_index in 0..faces.len() {
        for second_index in first_index + 1..faces.len() {
            if let Some(candidate) = extrusion_core_candidate(
                solid.solid_id(),
                first_index,
                second_index,
                faces,
                &treatment_face_ids,
            ) {
                out.push(candidate);
            }
        }
    }
    out
}

fn extrusion_core_candidate(
    solid_id: u64,
    first_index: usize,
    second_index: usize,
    faces: &[FaceInfo],
    treatment_face_ids: &HashSet<u64>,
) -> Option<RecoveredSolidExtrusion> {
    if treatment_face_ids.contains(&faces[first_index].id)
        || treatment_face_ids.contains(&faces[second_index].id)
    {
        return None;
    }
    let pair = ordered_cap_pair(first_index, second_index, faces)?;
    let max_residual_mm = prove_translated_caps(&pair)?;
    if has_intervening_translated_boundary(&pair, faces) {
        return None;
    }
    let profile = canonical_profile(pair.bottom, pair.z_axis, &pair.bottom_loop_roles)?;
    Some(RecoveredSolidExtrusion {
        solid_id,
        source_tolerance_mm: pair.bottom.tolerance_mm,
        cap_face_ids: [pair.bottom.id, pair.top.id],
        side_face_ids: Vec::new(),
        profile_curves: profile.curves,
        inner_profile_loops: profile.inner_loops,
        origin_mm: profile.origin_mm,
        x_axis: profile.x_axis,
        y_axis: profile.y_axis,
        z_axis: pair.z_axis,
        height_mm: pair.height_mm,
        max_residual_mm,
    })
}

pub(crate) fn detect_solid_extrusions_with_units(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    units: &SourceLengthUnits,
    solid_ids: &[u64],
) -> Vec<RecoveredSolidExtrusion> {
    let mut out = crate::reduced_brep::physical_step_solids(entities, index, units, solid_ids)
        .filter_map(|solid| detect_solid_extrusion_from_reduced(&solid))
        .collect::<Vec<_>>();
    out.sort_by_key(|candidate| candidate.solid_id);
    out
}

pub(crate) fn detect_solid_extrusion_from_reduced(
    solid: &ReducedSolid,
) -> Option<RecoveredSolidExtrusion> {
    let faces = complete_extrusion_faces(solid)?;
    detect_one_solid_from_faces(solid.solid_id(), &faces)
}

fn detect_one_solid_from_faces(
    solid_id: u64,
    faces: &[FaceInfo],
) -> Option<RecoveredSolidExtrusion> {
    if faces.len() < 3 {
        return None;
    }
    let mut edge_faces = HashMap::<u64, Vec<usize>>::new();
    for (face_index, face) in faces.iter().enumerate() {
        for edge in face.loop_edges() {
            edge_faces.entry(edge.edge_id).or_default().push(face_index);
        }
    }
    if edge_faces.values().any(|attached| attached.len() != 2) {
        return None;
    }

    let mut candidates = Vec::new();
    for first in 0..faces.len() {
        for second in first + 1..faces.len() {
            if let Some(candidate) = cap_pair_candidate(solid_id, first, second, faces, &edge_faces)
            {
                candidates.push(candidate);
            }
        }
    }
    candidates.into_iter().min_by(candidate_order)
}

fn candidate_order(
    first: &RecoveredSolidExtrusion,
    second: &RecoveredSolidExtrusion,
) -> std::cmp::Ordering {
    first
        .profile_complexity()
        .cmp(&second.profile_complexity())
        .then_with(|| {
            first
                .profile_curve_count()
                .cmp(&second.profile_curve_count())
        })
        .then_with(|| first.z_axis[0].total_cmp(&second.z_axis[0]))
        .then_with(|| first.z_axis[1].total_cmp(&second.z_axis[1]))
        .then_with(|| first.z_axis[2].total_cmp(&second.z_axis[2]))
        .then_with(|| first.height_mm.total_cmp(&second.height_mm))
}

struct CapPairProof<'a> {
    bottom_index: usize,
    top_index: usize,
    bottom: &'a FaceInfo,
    top: &'a FaceInfo,
    z_axis: [f64; 3],
    height_mm: f64,
    extrusion: [f64; 3],
    bottom_loop_roles: Vec<bool>,
    top_loop_roles: Vec<bool>,
    max_residual_mm: f64,
}

struct SideProof {
    side_indices: Vec<usize>,
    max_residual_mm: f64,
}

fn cap_pair_candidate(
    solid_id: u64,
    first_index: usize,
    second_index: usize,
    faces: &[FaceInfo],
    edge_faces: &HashMap<u64, Vec<usize>>,
) -> Option<RecoveredSolidExtrusion> {
    let pair = ordered_cap_pair(first_index, second_index, faces)?;
    let side_proof = prove_extrusion_sides(&pair, faces, edge_faces)?;
    let profile = canonical_profile(pair.bottom, pair.z_axis, &pair.bottom_loop_roles)?;

    Some(RecoveredSolidExtrusion {
        solid_id,
        source_tolerance_mm: pair.bottom.tolerance_mm,
        cap_face_ids: [pair.bottom.id, pair.top.id],
        side_face_ids: side_proof
            .side_indices
            .iter()
            .map(|&index| faces[index].id)
            .collect(),
        profile_curves: profile.curves,
        inner_profile_loops: profile.inner_loops,
        origin_mm: profile.origin_mm,
        x_axis: profile.x_axis,
        y_axis: profile.y_axis,
        z_axis: pair.z_axis,
        height_mm: pair.height_mm,
        max_residual_mm: side_proof.max_residual_mm,
    })
}

fn ordered_cap_pair(
    first_index: usize,
    second_index: usize,
    faces: &[FaceInfo],
) -> Option<CapPairProof<'_>> {
    let first = &faces[first_index];
    let second = &faces[second_index];
    let (SurfaceSupport::Plane(first_plane), SurfaceSupport::Plane(second_plane)) =
        (&first.surface, &second.surface)
    else {
        return None;
    };
    if first.edge_count() == 0
        || first.edge_count() != second.edge_count()
        || first.loops.len() != second.loops.len()
        || !parallel(first_plane.normal, second_plane.normal)
    {
        return None;
    }

    let z_axis = canonical_direction(first_plane.normal);
    let separation = dot(z_axis, second_plane.origin_mm) - dot(z_axis, first_plane.origin_mm);
    if !separation.is_finite()
        || separation.abs() <= DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm
    {
        return None;
    }
    let (bottom_index, top_index, height_mm) = if separation > 0.0 {
        (first_index, second_index, separation)
    } else {
        (second_index, first_index, -separation)
    };
    let bottom = &faces[bottom_index];
    let top = &faces[top_index];
    let SurfaceSupport::Plane(bottom_plane) = &bottom.surface else {
        return None;
    };
    let SurfaceSupport::Plane(top_plane) = &top.surface else {
        return None;
    };
    if !face_lies_on_plane(bottom, *bottom_plane) || !face_lies_on_plane(top, *top_plane) {
        return None;
    }

    // A cap-derived core can only occupy source material when the two source
    // faces bound the interval from the outside: the lower cap must face
    // opposite the extrusion direction and the upper cap must face along it.
    // This is necessary, not sufficient, for containment (an hourglass-shaped
    // side wall can still cut into the prism), but it rejects translated planar
    // pairs that geometrically match while bounding empty/outside space.
    if !cap_faces_bound_material_interval(
        *bottom_plane,
        bottom.surface_forward,
        *top_plane,
        top.surface_forward,
        z_axis,
    ) {
        return None;
    }

    Some(CapPairProof {
        bottom_index,
        top_index,
        bottom,
        top,
        z_axis,
        height_mm,
        extrusion: mul(z_axis, height_mm),
        bottom_loop_roles: cap_loop_roles(bottom, z_axis)?,
        top_loop_roles: cap_loop_roles(top, z_axis)?,
        max_residual_mm: bottom_plane.max_residual_mm.max(top_plane.max_residual_mm),
    })
}

fn cap_faces_bound_material_interval(
    bottom: PlaneSupport,
    bottom_forward: bool,
    top: PlaneSupport,
    top_forward: bool,
    z_axis: [f64; 3],
) -> bool {
    let bottom_outward = if bottom_forward {
        bottom.normal
    } else {
        mul(bottom.normal, -1.0)
    };
    let top_outward = if top_forward {
        top.normal
    } else {
        mul(top.normal, -1.0)
    };
    dot(bottom_outward, z_axis) <= -1.0 + DIR_TOL && dot(top_outward, z_axis) >= 1.0 - DIR_TOL
}

fn prove_translated_caps(pair: &CapPairProof<'_>) -> Option<f64> {
    let mut translated_edges = HashMap::<u64, u64>::new();
    let mut used_top_edges = HashSet::<u64>::new();
    let mut max_residual_mm = pair.max_residual_mm;

    for bottom_edge in pair.bottom.loop_edges() {
        let matches = pair
            .top
            .loop_edges()
            .filter(|top_edge| !used_top_edges.contains(&top_edge.edge_id))
            .filter_map(|top_edge| {
                let residual = translated_profile_edge_residual(
                    bottom_edge,
                    top_edge,
                    pair.extrusion,
                    pair.bottom.tolerance_mm,
                )?;
                (residual <= pair.bottom.tolerance_mm).then_some((top_edge.edge_id, residual))
            })
            .collect::<Vec<_>>();
        let [(top_edge_id, residual)] = matches.as_slice() else {
            return None;
        };
        used_top_edges.insert(*top_edge_id);
        translated_edges.insert(bottom_edge.edge_id, *top_edge_id);
        max_residual_mm = max_residual_mm.max(*residual);
    }
    if used_top_edges.len() != pair.top.edge_count()
        || !translated_cap_loops_match(
            pair.bottom,
            pair.top,
            &translated_edges,
            &pair.bottom_loop_roles,
            &pair.top_loop_roles,
        )
    {
        return None;
    }
    Some(max_residual_mm)
}

fn has_intervening_translated_boundary(pair: &CapPairProof<'_>, faces: &[FaceInfo]) -> bool {
    let SurfaceSupport::Plane(bottom_plane) = pair.bottom.surface else {
        return true;
    };

    faces.iter().enumerate().any(|(face_index, face)| {
        if face_index == pair.bottom_index || face_index == pair.top_index {
            return false;
        }
        let SurfaceSupport::Plane(plane) = face.surface else {
            return false;
        };
        if !parallel(plane.normal, bottom_plane.normal) || !face_lies_on_plane(face, plane) {
            return false;
        }

        let offset = dot(pair.z_axis, sub(plane.origin_mm, bottom_plane.origin_mm));
        if offset <= NUMERICAL_GEOMETRY_MM || offset >= pair.height_mm - NUMERICAL_GEOMETRY_MM {
            return false;
        }
        if face.loops.len() != pair.bottom.loops.len()
            || face.edge_count() != pair.bottom.edge_count()
        {
            return false;
        }
        let Some(top_loop_roles) = cap_loop_roles(face, pair.z_axis) else {
            return false;
        };
        let intermediate = CapPairProof {
            bottom_index: pair.bottom_index,
            top_index: face_index,
            bottom: pair.bottom,
            top: face,
            z_axis: pair.z_axis,
            height_mm: offset,
            extrusion: mul(pair.z_axis, offset),
            bottom_loop_roles: pair.bottom_loop_roles.clone(),
            top_loop_roles,
            max_residual_mm: pair.max_residual_mm.max(plane.max_residual_mm),
        };
        prove_translated_caps(&intermediate).is_some()
    })
}

/// Prove all source side faces themselves are the exact ruled walls of an extrusion.
fn prove_extrusion_sides(
    pair: &CapPairProof<'_>,
    faces: &[FaceInfo],
    edge_faces: &HashMap<u64, Vec<usize>>,
) -> Option<SideProof> {
    if pair.max_residual_mm > pair.bottom.tolerance_mm {
        return None;
    }
    let bottom_edges = pair
        .bottom
        .loop_edges()
        .map(|edge| edge.edge_id)
        .collect::<HashSet<_>>();
    let top_edges = pair
        .top
        .loop_edges()
        .map(|edge| edge.edge_id)
        .collect::<HashSet<_>>();
    if !bottom_edges.is_disjoint(&top_edges) {
        return None;
    }

    let side_indices = (0..faces.len())
        .filter(|&index| index != pair.bottom_index && index != pair.top_index)
        .collect::<Vec<_>>();
    let mut context = side_chains::SideProofContext::new(
        pair.bottom,
        pair.top,
        &bottom_edges,
        &top_edges,
        pair.extrusion,
        &pair.bottom_loop_roles,
        &pair.top_loop_roles,
    )?;
    let mut used_bottom_edges = HashSet::new();
    let mut used_top_edges = HashSet::new();
    let mut max_residual_mm = pair.max_residual_mm;
    for &side_index in &side_indices {
        let residual = side_chains::prove_side_face(
            &faces[side_index],
            &mut context,
            &mut used_bottom_edges,
            &mut used_top_edges,
        )?;
        max_residual_mm = max_residual_mm.max(residual);
    }

    if used_bottom_edges != bottom_edges
        || used_top_edges != top_edges
        || !context.complete()
        || edge_faces.iter().any(|(edge, attached)| {
            (bottom_edges.contains(edge) || top_edges.contains(edge)) && attached.len() != 2
        })
    {
        return None;
    }

    Some(SideProof {
        side_indices,
        max_residual_mm,
    })
}

fn cap_loop_roles(face: &FaceInfo, z_axis: [f64; 3]) -> Option<Vec<bool>> {
    if face.loops.is_empty() {
        return None;
    }
    if face.loops.len() == 1 {
        return Some(vec![true]);
    }

    let explicit_outer = face
        .loops
        .iter()
        .enumerate()
        .filter_map(|(index, loop_)| loop_.outer.then_some(index))
        .collect::<Vec<_>>();
    if explicit_outer.len() > 1 {
        return None;
    }
    if let [outer_index] = explicit_outer.as_slice() {
        let mut roles = vec![false; face.loops.len()];
        roles[*outer_index] = true;
        return Some(roles);
    }

    // Some exporters emit every boundary as FACE_BOUND. Recover that case only
    // when the geometry itself proves one unambiguous outer loop.
    let loops = projected_cap_loops(face, z_axis)?;
    convex_polygon_outer_roles(&loops)
        .or_else(|| loop_containment::prove_loop_roles(&loops, NUMERICAL_GEOMETRY_MM))
}

/// Recover the outer bound of an unlabelled planar face without assuming
/// that STEP bound-list order conveys topology.
pub(crate) fn unlabelled_planar_outer_bound(face: &ReducedFace, tolerance_mm: f64) -> Option<u64> {
    let face = face_info_from_reduced(face, tolerance_mm)?;
    let SurfaceSupport::Plane(plane) = face.surface else {
        return None;
    };
    if !face_lies_on_plane(&face, plane)
        || face
            .loops
            .iter()
            .any(|loop_| !raw_loop_is_continuous(&loop_.edges))
    {
        return None;
    }
    let outward = mul(plane.normal, if face.surface_forward { 1.0 } else { -1.0 });
    let curves = projected_cap_loops(&face, outward)?;
    let roles = convex_polygon_outer_roles(&curves)
        .or_else(|| loop_containment::prove_loop_roles(&curves, NUMERICAL_GEOMETRY_MM))?;
    face.loops
        .iter()
        .zip(roles)
        .find_map(|(wire, outer)| outer.then_some(wire.bound_id))
}

fn projected_cap_loops(
    face: &FaceInfo,
    z_axis: [f64; 3],
) -> Option<Vec<Vec<RecoveredProfileCurve>>> {
    let (x_axis, y_axis) = profile_axes(z_axis)?;
    let origin_mm = face.loop_edges().next()?.start_mm;
    face.loops
        .iter()
        .map(|loop_| {
            loop_
                .edges
                .iter()
                .map(|edge| {
                    recovered_profile_curve(
                        edge,
                        origin_mm,
                        x_axis,
                        y_axis,
                        z_axis,
                        face.tolerance_mm,
                    )
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect()
}

fn convex_polygon_outer_roles(loops: &[Vec<RecoveredProfileCurve>]) -> Option<Vec<bool>> {
    let candidates = loops
        .iter()
        .enumerate()
        .filter_map(|(index, curves)| {
            let (polygon, orientation) = convex_line_polygon(curves)?;
            loops
                .iter()
                .enumerate()
                .all(|(other_index, other)| {
                    other_index == index || loop_inside_convex_polygon(other, &polygon, orientation)
                })
                .then_some(index)
        })
        .collect::<Vec<_>>();
    let [outer_index] = candidates.as_slice() else {
        return None;
    };

    let hole_boxes = loops
        .iter()
        .enumerate()
        .filter(|(index, _)| index != outer_index)
        .map(|(_, curves)| loop_conservative_bbox(curves))
        .collect::<Option<Vec<_>>>()?;
    for first in 0..hole_boxes.len() {
        for second in first + 1..hole_boxes.len() {
            if !bbox_disjoint(hole_boxes[first], hole_boxes[second]) {
                return None;
            }
        }
    }

    let mut roles = vec![false; loops.len()];
    roles[*outer_index] = true;
    Some(roles)
}

fn convex_line_polygon(curves: &[RecoveredProfileCurve]) -> Option<(Vec<[f64; 2]>, f64)> {
    if curves.len() < 3 {
        return None;
    }
    let mut points = Vec::with_capacity(curves.len());
    for (index, curve) in curves.iter().enumerate() {
        let RecoveredProfileCurve::Line {
            start_mm, end_mm, ..
        } = curve
        else {
            return None;
        };
        let next_start = curves[(index + 1) % curves.len()].start_point()?;
        if distance2(*end_mm, next_start) > NUMERICAL_GEOMETRY_MM {
            return None;
        }
        points.push(*start_mm);
    }

    let area = signed_area_curves(curves);
    if !area.is_finite() || area.abs() <= NUMERICAL_GEOMETRY_MM * NUMERICAL_GEOMETRY_MM {
        return None;
    }
    let orientation = area.signum();
    let mut has_turn = false;
    for index in 0..points.len() {
        let a = points[index];
        let b = points[(index + 1) % points.len()];
        let c = points[(index + 2) % points.len()];
        let first = normalize2(sub2(b, a), DIR_TOL)?;
        let second = normalize2(sub2(c, b), DIR_TOL)?;
        let turn = cross2(first, second) * orientation;
        if turn < -DIR_TOL {
            return None;
        }
        has_turn |= turn > DIR_TOL;
    }
    has_turn.then_some((points, orientation))
}

fn loop_inside_convex_polygon(
    curves: &[RecoveredProfileCurve],
    polygon: &[[f64; 2]],
    orientation: f64,
) -> bool {
    curves.iter().all(|curve| match curve {
        RecoveredProfileCurve::Line {
            start_mm, end_mm, ..
        } => {
            point_inside_convex_polygon(*start_mm, polygon, orientation)
                && point_inside_convex_polygon(*end_mm, polygon, orientation)
        }
        RecoveredProfileCurve::CircleArc {
            center_mm,
            radius_mm,
            ..
        } => circle_inside_convex_polygon(*center_mm, *radius_mm, polygon, orientation),
        RecoveredProfileCurve::Bezier {
            control_points_mm, ..
        }
        | RecoveredProfileCurve::BSpline {
            control_points_mm, ..
        } => control_points_mm
            .iter()
            .all(|point| point_inside_convex_polygon(*point, polygon, orientation)),
    })
}

fn point_inside_convex_polygon(point: [f64; 2], polygon: &[[f64; 2]], orientation: f64) -> bool {
    polygon.iter().enumerate().all(|(index, &a)| {
        let b = polygon[(index + 1) % polygon.len()];
        let edge = sub2(b, a);
        let Some(direction) = normalize2(edge, DIR_TOL) else {
            return false;
        };
        orientation * cross2(direction, sub2(point, a)) > NUMERICAL_GEOMETRY_MM
    })
}

fn circle_inside_convex_polygon(
    center: [f64; 2],
    radius: f64,
    polygon: &[[f64; 2]],
    orientation: f64,
) -> bool {
    radius.is_finite()
        && radius > 0.0
        && polygon.iter().enumerate().all(|(index, &a)| {
            let b = polygon[(index + 1) % polygon.len()];
            let edge = sub2(b, a);
            let Some(direction) = normalize2(edge, DIR_TOL) else {
                return false;
            };
            orientation.mul_add(cross2(direction, sub2(center, a)), -radius) > NUMERICAL_GEOMETRY_MM
        })
}

fn loop_conservative_bbox(curves: &[RecoveredProfileCurve]) -> Option<([f64; 2], [f64; 2])> {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    let mut include = |point: [f64; 2]| {
        min[0] = min[0].min(point[0]);
        min[1] = min[1].min(point[1]);
        max[0] = max[0].max(point[0]);
        max[1] = max[1].max(point[1]);
    };

    for curve in curves {
        match curve {
            RecoveredProfileCurve::Line {
                start_mm, end_mm, ..
            } => {
                include(*start_mm);
                include(*end_mm);
            }
            RecoveredProfileCurve::CircleArc {
                center_mm,
                radius_mm,
                ..
            } => {
                if !radius_mm.is_finite() || *radius_mm <= 0.0 {
                    return None;
                }
                include([center_mm[0] - radius_mm, center_mm[1] - radius_mm]);
                include([center_mm[0] + radius_mm, center_mm[1] + radius_mm]);
            }
            RecoveredProfileCurve::Bezier {
                control_points_mm, ..
            }
            | RecoveredProfileCurve::BSpline {
                control_points_mm, ..
            } => {
                if control_points_mm.is_empty() {
                    return None;
                }
                for &point in control_points_mm {
                    include(point);
                }
            }
        }
    }
    min[0].is_finite().then_some((min, max))
}

fn bbox_disjoint(first: ([f64; 2], [f64; 2]), second: ([f64; 2], [f64; 2])) -> bool {
    first.1[0] + NUMERICAL_GEOMETRY_MM < second.0[0]
        || second.1[0] + NUMERICAL_GEOMETRY_MM < first.0[0]
        || first.1[1] + NUMERICAL_GEOMETRY_MM < second.0[1]
        || second.1[1] + NUMERICAL_GEOMETRY_MM < first.0[1]
}

fn profile_axes(z_axis: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
    let reference = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        .into_iter()
        .min_by(|a, b| dot(*a, z_axis).abs().total_cmp(&dot(*b, z_axis).abs()))?;
    let x_axis = normalize(sub(reference, mul(z_axis, dot(reference, z_axis))))?;
    let y_axis = normalize(cross(z_axis, x_axis))?;
    Some((x_axis, y_axis))
}

fn translated_cap_loops_match(
    bottom: &FaceInfo,
    top: &FaceInfo,
    translated_edges: &HashMap<u64, u64>,
    bottom_roles: &[bool],
    top_roles: &[bool],
) -> bool {
    if bottom.loops.len() != top.loops.len()
        || bottom_roles.len() != bottom.loops.len()
        || top_roles.len() != top.loops.len()
    {
        return false;
    }
    if bottom.loops.len() <= 1 {
        return true;
    }

    let top_sets = top
        .loops
        .iter()
        .zip(top_roles.iter().copied())
        .map(|(loop_, outer)| {
            (
                outer,
                loop_
                    .edges
                    .iter()
                    .map(|edge| edge.edge_id)
                    .collect::<HashSet<_>>(),
            )
        })
        .collect::<Vec<_>>();
    let mut used_top_loops = HashSet::new();

    for (bottom_loop, bottom_outer) in bottom.loops.iter().zip(bottom_roles.iter().copied()) {
        let mapped = bottom_loop
            .edges
            .iter()
            .map(|edge| translated_edges.get(&edge.edge_id).copied())
            .collect::<Option<HashSet<_>>>();
        let Some(mapped) = mapped else {
            return false;
        };
        let matches = top_sets
            .iter()
            .enumerate()
            .filter(|(index, (outer, edges))| {
                !used_top_loops.contains(index) && *outer == bottom_outer && *edges == mapped
            })
            .map(|(index, _)| index)
            .collect::<Vec<_>>();
        let [top_index] = matches.as_slice() else {
            return false;
        };
        used_top_loops.insert(*top_index);
    }

    used_top_loops.len() == top.loops.len()
}
fn face_lies_on_plane(face: &FaceInfo, plane: PlaneSupport) -> bool {
    face.loop_edges()
        .all(|edge| edge_lies_on_plane(edge, plane, face.tolerance_mm))
}

fn edge_lies_on_plane(edge: &OrientedEdgeUse, plane: PlaneSupport, tolerance_mm: f64) -> bool {
    if point_plane_distance(edge.start_mm, plane) > tolerance_mm
        || point_plane_distance(edge.end_mm, plane) > tolerance_mm
    {
        return false;
    }
    match &edge.support {
        CurveSupport::Line(_) => true,
        CurveSupport::Circle(circle) => {
            point_plane_distance(circle.center_mm, plane) <= tolerance_mm
                && parallel(circle.normal, plane.normal)
        }
        CurveSupport::BSpline(spline) => spline
            .control_points_mm
            .iter()
            .all(|&point| point_plane_distance(point, plane) <= tolerance_mm),
        CurveSupport::Other { .. } => false,
    }
}

fn translated_profile_edge_residual(
    bottom: &OrientedEdgeUse,
    top: &OrientedEdgeUse,
    extrusion: [f64; 3],
    tolerance_mm: f64,
) -> Option<f64> {
    let endpoint_residual = translated_endpoints_residual(bottom, top, extrusion);
    match (&bottom.support, &top.support) {
        (CurveSupport::Line(_), CurveSupport::Line(_)) => Some(endpoint_residual),
        (CurveSupport::Circle(bottom_circle), CurveSupport::Circle(top_circle)) => {
            if !parallel(bottom_circle.normal, top_circle.normal) {
                return None;
            }
            if (bottom_circle.radius_mm - top_circle.radius_mm).abs() > tolerance_mm {
                return None;
            }
            let bottom_sweep = circle_edge_sweep(bottom, *bottom_circle, tolerance_mm)?;
            let top_sweep = circle_edge_sweep(top, *top_circle, tolerance_mm)?;
            if (bottom_sweep.abs() - top_sweep.abs()).abs() > ANGLE_TOL_RAD {
                return None;
            }
            // Equal endpoints and sweep magnitude do not suffice for a
            // semicircle: its complementary half has those same values.
            // Compare the endpoint correspondence selected by the physical
            // angular orientation (the authored circle axes may be reversed).
            let same_direction =
                dot(bottom_circle.normal, top_circle.normal) * bottom_sweep * top_sweep > 0.0;
            let (top_start, top_end) = if same_direction {
                (top.start_mm, top.end_mm)
            } else {
                (top.end_mm, top.start_mm)
            };
            let directed_residual = distance(add(bottom.start_mm, extrusion), top_start)
                .max(distance(add(bottom.end_mm, extrusion), top_end));
            Some(
                directed_residual
                    .max(distance(
                        add(bottom_circle.center_mm, extrusion),
                        top_circle.center_mm,
                    ))
                    .max((bottom_circle.radius_mm - top_circle.radius_mm).abs()),
            )
        }
        (CurveSupport::BSpline(bottom_spline), CurveSupport::BSpline(top_spline)) => {
            let spline_residual =
                translated_bspline_residual(bottom_spline, top_spline, extrusion)?;
            Some(endpoint_residual.max(spline_residual))
        }
        _ => None,
    }
}

fn translated_endpoints_residual(
    bottom: &OrientedEdgeUse,
    top: &OrientedEdgeUse,
    extrusion: [f64; 3],
) -> f64 {
    let direct = distance(add(bottom.start_mm, extrusion), top.start_mm)
        .max(distance(add(bottom.end_mm, extrusion), top.end_mm));
    let reverse = distance(add(bottom.start_mm, extrusion), top.end_mm)
        .max(distance(add(bottom.end_mm, extrusion), top.start_mm));
    direct.min(reverse)
}

fn translated_bspline_residual(
    bottom: &BSplineSupport,
    top: &BSplineSupport,
    extrusion: [f64; 3],
) -> Option<f64> {
    let direct = bspline_control_residual(bottom, top, extrusion);
    let reversed_top = reverse_bspline_support(top);
    let reversed = bspline_control_residual(bottom, &reversed_top, extrusion);
    match (direct, reversed) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (Some(value), None) | (None, Some(value)) => Some(value),
        (None, None) => None,
    }
}

fn bspline_control_residual(
    source: &BSplineSupport,
    target: &BSplineSupport,
    translation: [f64; 3],
) -> Option<f64> {
    if !bspline_parameterization_matches(source, target)
        || source.control_points_mm.len() != target.control_points_mm.len()
    {
        return None;
    }
    Some(
        source
            .control_points_mm
            .iter()
            .zip(&target.control_points_mm)
            .map(|(&source_point, &target_point)| {
                distance(add(source_point, translation), target_point)
            })
            .fold(0.0_f64, f64::max),
    )
}

fn bspline_parameterization_matches(first: &BSplineSupport, second: &BSplineSupport) -> bool {
    if first.degree != second.degree
        || first.knots.len() != second.knots.len()
        || first.knots.iter().zip(&second.knots).any(|(a, b)| {
            (a - b).abs() > DEFAULT_STEP_RECOVERY_TOLERANCES.source_sweep_knot_residual
        })
    {
        return false;
    }
    match (&first.weights, &second.weights) {
        (None, None) => true,
        (Some(a), Some(b)) if a.len() == b.len() => a.iter().zip(b).all(|(a, b)| {
            (a - b).abs() <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_sweep_knot_residual
        }),
        _ => false,
    }
}

fn reverse_bspline_support(spline: &BSplineSupport) -> BSplineSupport {
    // Reversing a spline maps its *actual* knot interval [a,b] by
    // t -> a+b-t. Native STEP carriers are not necessarily normalized to
    // [0,1], unlike some parser-only normalization paths.
    let interval_sum =
        spline.knots.first().copied().unwrap_or(0.0) + spline.knots.last().copied().unwrap_or(1.0);
    BSplineSupport {
        degree: spline.degree,
        control_points_mm: spline.control_points_mm.iter().rev().copied().collect(),
        knots: spline
            .knots
            .iter()
            .rev()
            .map(|knot| interval_sum - knot)
            .collect(),
        weights: spline
            .weights
            .as_ref()
            .map(|weights| weights.iter().rev().copied().collect()),
    }
}

fn cylindrical_side_residual(
    circle: &brep::CircleSupport,
    cylinder: &brep::CylinderSupport,
    extrusion: [f64; 3],
    tolerance_mm: f64,
) -> Option<f64> {
    let z_axis = normalize(extrusion)?;
    if !parallel(circle.normal, z_axis)
        || !parallel(cylinder.axis, z_axis)
        || (circle.radius_mm - cylinder.radius_mm).abs() > tolerance_mm
    {
        return None;
    }
    let residual =
        point_to_unit_line_distance(circle.center_mm, cylinder.axis_origin_mm, cylinder.axis)
            .max((circle.radius_mm - cylinder.radius_mm).abs());
    (residual <= tolerance_mm).then_some(residual)
}

fn side_support_residual(
    side: &FaceInfo,
    profile_edge: &OrientedEdgeUse,
    extrusion: [f64; 3],
) -> Option<f64> {
    let z_axis = normalize(extrusion)?;
    match (&profile_edge.support, &side.surface) {
        (_, SurfaceSupport::Plane(plane)) => {
            // A profile edge that lies on both the cap and this side plane is
            // geometrically linear even when STEP encodes it as a B-spline.
            // Prove the side directly from its plane instead of requiring a
            // LINE entity spelling.
            (dot(z_axis, plane.normal).abs() <= DIR_TOL
                && edge_lies_on_plane(profile_edge, *plane, side.tolerance_mm)
                && side
                    .loop_edges()
                    .all(|edge| edge_lies_on_plane(edge, *plane, side.tolerance_mm)))
            .then_some(plane.max_residual_mm)
        }
        (CurveSupport::Circle(circle), SurfaceSupport::Cylinder(cylinder)) => {
            cylindrical_side_residual(circle, cylinder, extrusion, side.tolerance_mm)
        }
        (_, SurfaceSupport::SplineExtrusion(surface)) => {
            // The side topology already proves one boundary edge from each
            // cap, plus two straight connectors along the extrusion. For a
            // native exactly ruled surface, its generating curve need not have
            // the same B-spline control net as either *trimmed* cap edge:
            // knot insertion/removal and non-affine rational parameterization
            // can represent the identical geometric arc differently.
            //
            // Therefore prove the axis of the entire side carrier rather
            // than comparing unrelated parameter-domain control polygons.
            // The adjacent edges are checked separately against the two
            // cap loops in prove_side_face.
            let axis = normalize(extrusion)?;
            let surface_axis = normalize(surface.extrusion_mm)?;
            let sweep_residual = norm(cross(axis, surface_axis)) * norm(extrusion);
            (sweep_residual <= side.tolerance_mm && surface.max_residual_mm <= side.tolerance_mm)
                .then_some(sweep_residual.max(surface.max_residual_mm))
        }
        _ => None,
    }
}

fn canonical_profile(
    cap: &FaceInfo,
    z_axis: [f64; 3],
    loop_roles: &[bool],
) -> Option<CanonicalProfile> {
    if loop_roles.len() != cap.loops.len() || loop_roles.iter().filter(|outer| **outer).count() != 1
    {
        return None;
    }
    if cap.loops.len() > 1 {
        return canonical_multi_loop_profile(cap, z_axis, loop_roles);
    }

    let outer = cap.loops.first()?;
    if !raw_loop_is_continuous(&outer.edges) {
        return None;
    }
    let (x_axis, y_axis) = profile_axes(z_axis)?;
    let origin_mm = canonical_outer_origin(outer, x_axis, y_axis, z_axis)?;
    let curves = canonical_profile_loop(
        &outer.edges,
        origin_mm,
        x_axis,
        y_axis,
        z_axis,
        true,
        cap.tolerance_mm,
    )?;

    Some(CanonicalProfile {
        origin_mm,
        x_axis,
        y_axis,
        curves,
        inner_loops: Vec::new(),
    })
}

fn canonical_multi_loop_profile(
    cap: &FaceInfo,
    z_axis: [f64; 3],
    loop_roles: &[bool],
) -> Option<CanonicalProfile> {
    let outer_index = loop_roles.iter().position(|outer| *outer)?;
    let outer = cap.loops.get(outer_index)?;
    if cap
        .loops
        .iter()
        .any(|loop_| !raw_loop_is_continuous(&loop_.edges))
    {
        return None;
    }

    let (x_axis, y_axis) = profile_axes(z_axis)?;
    let origin_mm = canonical_outer_origin(outer, x_axis, y_axis, z_axis)?;

    let curves = canonical_profile_loop(
        &outer.edges,
        origin_mm,
        x_axis,
        y_axis,
        z_axis,
        true,
        cap.tolerance_mm,
    )?;
    let mut inner_loops = cap
        .loops
        .iter()
        .zip(loop_roles.iter().copied())
        .filter(|(_, outer)| !*outer)
        .map(|(loop_, _)| {
            canonical_profile_loop(
                &loop_.edges,
                origin_mm,
                x_axis,
                y_axis,
                z_axis,
                false,
                cap.tolerance_mm,
            )
        })
        .collect::<Option<Vec<_>>>()?;
    inner_loops.sort_by(|first, second| profile_loop_order(first, second));

    Some(CanonicalProfile {
        origin_mm,
        x_axis,
        y_axis,
        curves,
        inner_loops,
    })
}
fn canonical_outer_origin(
    outer: &brep::FaceLoop,
    x_axis: [f64; 3],
    y_axis: [f64; 3],
    z_axis: [f64; 3],
) -> Option<[f64; 3]> {
    if outer.edges.len() == 1
        && let CurveSupport::Circle(circle) = &outer.edges[0].support
        && distance(outer.edges[0].start_mm, outer.edges[0].end_mm) <= NUMERICAL_GEOMETRY_MM
        && parallel(circle.normal, z_axis)
    {
        return Some(circle.center_mm);
    }

    outer
        .edges
        .iter()
        .flat_map(|edge| [edge.start_mm, edge.end_mm])
        .min_by(|a, b| {
            let aa = [dot(*a, x_axis), dot(*a, y_axis)];
            let bb = [dot(*b, x_axis), dot(*b, y_axis)];
            aa[0]
                .total_cmp(&bb[0])
                .then_with(|| aa[1].total_cmp(&bb[1]))
        })
}

fn raw_loop_is_continuous(edges: &[OrientedEdgeUse]) -> bool {
    !edges.is_empty()
        && edges.iter().enumerate().all(|(index, current)| {
            let next = &edges[(index + 1) % edges.len()];
            current.end_vertex == next.start_vertex
                && distance(current.end_mm, next.start_mm) <= NUMERICAL_GEOMETRY_MM
        })
}

fn canonical_profile_loop(
    edges: &[OrientedEdgeUse],
    origin_mm: [f64; 3],
    x_axis: [f64; 3],
    y_axis: [f64; 3],
    z_axis: [f64; 3],
    outer: bool,
    tolerance_mm: f64,
) -> Option<Vec<RecoveredProfileCurve>> {
    if !raw_loop_is_continuous(edges) {
        return None;
    }
    let mut curves = edges
        .iter()
        .map(|edge| recovered_profile_curve(edge, origin_mm, x_axis, y_axis, z_axis, tolerance_mm))
        .collect::<Option<Vec<_>>>()?;

    if !curves.iter().any(RecoveredProfileCurve::is_spline) {
        let area = signed_area_curves(&curves);
        let wrong_winding = if outer { area < 0.0 } else { area > 0.0 };
        if wrong_winding {
            curves = curves
                .iter()
                .rev()
                .map(RecoveredProfileCurve::reversed)
                .collect();
        }
    }
    curves = simplify_profile_curves(curves);

    if curves.len() == 1
        && let RecoveredProfileCurve::CircleArc {
            source_edge_ids,
            center_mm,
            radius_mm,
            start_angle_rad,
            end_angle_rad,
        } = &curves[0]
        && ((end_angle_rad - start_angle_rad).abs() - TAU).abs() <= ANGLE_TOL_RAD
    {
        curves = vec![RecoveredProfileCurve::CircleArc {
            source_edge_ids: source_edge_ids.clone(),
            center_mm: *center_mm,
            radius_mm: *radius_mm,
            start_angle_rad: 0.0,
            end_angle_rad: if outer { TAU } else { -TAU },
        }];
    }

    let endpoints = curves
        .iter()
        .map(|curve| Some((curve.start_point()?, curve.end_point()?)))
        .collect::<Option<Vec<_>>>()?;
    let start_index = (0..curves.len()).min_by(|&a, &b| {
        let aa = endpoints[a].0;
        let bb = endpoints[b].0;
        aa[0]
            .total_cmp(&bb[0])
            .then_with(|| aa[1].total_cmp(&bb[1]))
            .then_with(|| {
                curves[a]
                    .first_source_edge_id()
                    .cmp(&curves[b].first_source_edge_id())
            })
    })?;
    curves.rotate_left(start_index);

    let endpoints = curves
        .iter()
        .map(|curve| Some((curve.start_point()?, curve.end_point()?)))
        .collect::<Option<Vec<_>>>()?;
    if endpoints.iter().enumerate().any(|(index, (_, end))| {
        distance2(*end, endpoints[(index + 1) % endpoints.len()].0) > tolerance_mm
    }) {
        return None;
    }
    Some(curves)
}

fn profile_loop_order(
    first: &[RecoveredProfileCurve],
    second: &[RecoveredProfileCurve],
) -> std::cmp::Ordering {
    let first_point = first
        .iter()
        .filter_map(RecoveredProfileCurve::start_point)
        .min_by(|a, b| a[0].total_cmp(&b[0]).then_with(|| a[1].total_cmp(&b[1])));
    let second_point = second
        .iter()
        .filter_map(RecoveredProfileCurve::start_point)
        .min_by(|a, b| a[0].total_cmp(&b[0]).then_with(|| a[1].total_cmp(&b[1])));
    first_point
        .cmp_by_total(second_point)
        .then_with(|| first.len().cmp(&second.len()))
        .then_with(|| {
            first
                .first()
                .map(RecoveredProfileCurve::first_source_edge_id)
                .cmp(
                    &second
                        .first()
                        .map(RecoveredProfileCurve::first_source_edge_id),
                )
        })
}

trait TotalPointOrder {
    fn cmp_by_total(self, other: Self) -> std::cmp::Ordering;
}

impl TotalPointOrder for Option<[f64; 2]> {
    fn cmp_by_total(self, other: Self) -> std::cmp::Ordering {
        match (self, other) {
            (Some(a), Some(b)) => a[0].total_cmp(&b[0]).then_with(|| a[1].total_cmp(&b[1])),
            (None, None) => std::cmp::Ordering::Equal,
            (None, Some(_)) => std::cmp::Ordering::Less,
            (Some(_), None) => std::cmp::Ordering::Greater,
        }
    }
}

pub(crate) fn recovered_profile_curve(
    edge: &OrientedEdgeUse,
    origin_mm: [f64; 3],
    x_axis: [f64; 3],
    y_axis: [f64; 3],
    z_axis: [f64; 3],
    tolerance_mm: f64,
) -> Option<RecoveredProfileCurve> {
    let start_mm = project2(edge.start_mm, origin_mm, x_axis, y_axis);
    let end_mm = project2(edge.end_mm, origin_mm, x_axis, y_axis);
    match &edge.support {
        CurveSupport::Line(_) => Some(RecoveredProfileCurve::Line {
            source_edge_ids: vec![edge.edge_id],
            start_mm,
            end_mm,
        }),
        CurveSupport::Circle(circle) => {
            if !parallel(circle.normal, z_axis) {
                return None;
            }
            let center_mm = project2(circle.center_mm, origin_mm, x_axis, y_axis);
            let start_angle = point_angle_2d(start_mm, center_mm)?;
            let end_angle = point_angle_2d(end_mm, center_mm)?;
            let increasing = if dot(circle.normal, z_axis) >= 0.0 {
                edge.parameter_forward
            } else {
                !edge.parameter_forward
            };
            let closed = edge.start_vertex == edge.end_vertex;
            let sweep = directional_sweep(start_angle, end_angle, increasing, closed);
            Some(RecoveredProfileCurve::CircleArc {
                source_edge_ids: vec![edge.edge_id],
                center_mm,
                radius_mm: circle.radius_mm,
                start_angle_rad: start_angle,
                end_angle_rad: start_angle + sweep,
            })
        }
        CurveSupport::BSpline(spline) => {
            let oriented = if edge.parameter_forward {
                spline.clone()
            } else {
                reverse_bspline_support(spline)
            };
            let support_start = *oriented.control_points_mm.first()?;
            let support_end = *oriented.control_points_mm.last()?;
            if distance(support_start, edge.start_mm) > tolerance_mm
                || distance(support_end, edge.end_mm) > tolerance_mm
            {
                return None;
            }
            let control_points_mm = oriented
                .control_points_mm
                .iter()
                .map(|&point| project2(point, origin_mm, x_axis, y_axis))
                .collect::<Vec<_>>();

            if oriented.weights.is_none() && is_bezier_support(&oriented) {
                Some(RecoveredProfileCurve::Bezier {
                    source_edge_ids: vec![edge.edge_id],
                    control_points_mm,
                })
            } else {
                Some(RecoveredProfileCurve::BSpline {
                    source_edge_ids: vec![edge.edge_id],
                    degree: oriented.degree,
                    control_points_mm,
                    knots: oriented.knots,
                    weights: oriented.weights,
                })
            }
        }
        CurveSupport::Other { .. } => None,
    }
}

fn is_bezier_support(spline: &BSplineSupport) -> bool {
    let Some(order) = spline.degree.checked_add(1) else {
        return false;
    };
    let Some(expected_knots) = order.checked_mul(2) else {
        return false;
    };
    if spline.control_points_mm.len() != order || spline.knots.len() != expected_knots {
        return false;
    }
    spline.knots[..order]
        .iter()
        .all(|knot| knot.abs() <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_sweep_knot_residual)
        && spline.knots[order..].iter().all(|knot| {
            (*knot - 1.0).abs() <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_sweep_knot_residual
        })
}

pub(crate) fn simplify_profile_curves(
    mut curves: Vec<RecoveredProfileCurve>,
) -> Vec<RecoveredProfileCurve> {
    if curves.len() <= 1 {
        return curves;
    }

    loop {
        let mut changed = false;
        let mut linear = Vec::with_capacity(curves.len());
        let mut index = 0;
        while index < curves.len() {
            if index + 1 < curves.len()
                && let Some(merged) = merge_profile_curves(&curves[index], &curves[index + 1])
            {
                linear.push(merged);
                index += 2;
                changed = true;
                continue;
            }
            linear.push(curves[index].clone());
            index += 1;
        }
        curves = linear;

        if curves.len() > 1 {
            let last = curves.len() - 1;
            if let Some(merged) = merge_profile_curves(&curves[last], &curves[0]) {
                let mut wrapped = Vec::with_capacity(curves.len() - 1);
                wrapped.push(merged);
                wrapped.extend(curves[1..last].iter().cloned());
                curves = wrapped;
                changed = true;
            }
        }

        if !changed || curves.len() <= 1 {
            return curves;
        }
    }
}

fn merge_profile_curves(
    first: &RecoveredProfileCurve,
    second: &RecoveredProfileCurve,
) -> Option<RecoveredProfileCurve> {
    if distance2(first.end_point()?, second.start_point()?) > NUMERICAL_GEOMETRY_MM {
        return None;
    }

    match (first, second) {
        (
            RecoveredProfileCurve::Line {
                source_edge_ids: first_ids,
                start_mm,
                end_mm: first_end,
            },
            RecoveredProfileCurve::Line {
                source_edge_ids: second_ids,
                start_mm: second_start,
                end_mm,
            },
        ) => {
            let first_direction = normalize2(sub2(*first_end, *start_mm), DIR_TOL)?;
            let second_direction = normalize2(sub2(*end_mm, *second_start), DIR_TOL)?;
            if cross2(first_direction, second_direction).abs() > DIR_TOL
                || dot2(first_direction, second_direction) < 1.0 - DIR_TOL
            {
                return None;
            }
            Some(RecoveredProfileCurve::Line {
                source_edge_ids: merged_source_ids(first_ids, second_ids),
                start_mm: *start_mm,
                end_mm: *end_mm,
            })
        }
        (
            RecoveredProfileCurve::CircleArc {
                source_edge_ids: first_ids,
                center_mm: first_center,
                radius_mm: first_radius,
                start_angle_rad,
                end_angle_rad: first_end,
            },
            RecoveredProfileCurve::CircleArc {
                source_edge_ids: second_ids,
                center_mm: second_center,
                radius_mm: second_radius,
                start_angle_rad: second_start,
                end_angle_rad: second_end,
            },
        ) => {
            if distance2(*first_center, *second_center) > NUMERICAL_GEOMETRY_MM
                || (first_radius - second_radius).abs() > NUMERICAL_GEOMETRY_MM
            {
                return None;
            }
            let first_sweep = first_end - start_angle_rad;
            let second_sweep = second_end - second_start;
            if first_sweep.signum() != second_sweep.signum() {
                return None;
            }
            let sweep = first_sweep + second_sweep;
            if sweep.abs() > TAU + ANGLE_TOL_RAD {
                return None;
            }
            Some(RecoveredProfileCurve::CircleArc {
                source_edge_ids: merged_source_ids(first_ids, second_ids),
                center_mm: *first_center,
                radius_mm: f64::midpoint(*first_radius, *second_radius),
                start_angle_rad: *start_angle_rad,
                end_angle_rad: *start_angle_rad + sweep,
            })
        }
        _ => None,
    }
}

fn merged_source_ids(first: &[u64], second: &[u64]) -> Vec<u64> {
    let mut ids = first.iter().chain(second).copied().collect::<Vec<_>>();
    ids.sort_unstable();
    ids.dedup();
    ids
}

fn point_angle_2d(point: [f64; 2], center: [f64; 2]) -> Option<f64> {
    let dx = point[0] - center[0];
    let dy = point[1] - center[1];
    let radius = dx.hypot(dy);
    if !radius.is_finite() || radius <= DIR_TOL {
        return None;
    }
    Some(dy.atan2(dx))
}

/// Ordering hint only: the exact swept volume of a source-derived core
/// whose profile contains only lines and circular arcs. This is *not* an
/// admission criterion; every candidate is still independently checked
/// against the whole source boundary.
pub(crate) fn analytic_extrusion_volume(core: &RecoveredSolidExtrusion) -> Option<f64> {
    if core.profile_loops().flatten().any(|curve| {
        !matches!(
            curve,
            RecoveredProfileCurve::Line { .. } | RecoveredProfileCurve::CircleArc { .. }
        )
    }) {
        return None;
    }
    let outer = signed_area_curves(&core.profile_curves).abs();
    let holes: f64 = core
        .inner_profile_loops
        .iter()
        .map(|loop_| signed_area_curves(loop_).abs())
        .sum();
    let volume = (outer - holes) * core.height_mm;
    (volume.is_finite() && volume > 0.0).then_some(volume)
}

pub(crate) fn signed_area_curves(curves: &[RecoveredProfileCurve]) -> f64 {
    curves
        .iter()
        .map(|curve| match curve {
            RecoveredProfileCurve::Line {
                start_mm, end_mm, ..
            } => 0.5 * f64::mul_add(end_mm[0], -start_mm[1], start_mm[0] * end_mm[1]),
            RecoveredProfileCurve::CircleArc {
                center_mm,
                radius_mm,
                start_angle_rad,
                end_angle_rad,
                ..
            } => {
                let theta0 = *start_angle_rad;
                let theta1 = *end_angle_rad;
                let r = *radius_mm;
                0.5 * f64::mul_add(
                    r * r,
                    theta1 - theta0,
                    f64::mul_add(
                        r * center_mm[1],
                        -(theta1.cos() - theta0.cos()),
                        r * center_mm[0] * (theta1.sin() - theta0.sin()),
                    ),
                )
            }
            RecoveredProfileCurve::Bezier { .. } | RecoveredProfileCurve::BSpline { .. } => 0.0,
        })
        .sum()
}

fn project2(point: [f64; 3], origin: [f64; 3], x_axis: [f64; 3], y_axis: [f64; 3]) -> [f64; 2] {
    let relative = sub(point, origin);
    let mut result = [dot(relative, x_axis), dot(relative, y_axis)];
    for value in &mut result {
        if value.abs() <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_sweep_small_weight {
            *value = 0.0;
        }
    }
    result
}

fn point_plane_distance(point: [f64; 3], plane: PlaneSupport) -> f64 {
    dot(plane.normal, sub(point, plane.origin_mm)).abs()
}

fn parallel(a: [f64; 3], b: [f64; 3]) -> bool { (dot(a, b).abs() - 1.0).abs() <= DIR_TOL }

fn normalize(vector: [f64; 3]) -> Option<[f64; 3]> { normalize3(vector, DIR_TOL) }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::CircleSupport;

    #[test]
    fn declared_source_accuracy_survives_reduced_extrusion_and_lowering() -> anyhow::Result<()> {
        let source = include_str!("../validation/fixtures/native_body_corpus_box.step");
        let source = source.replace("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(5.E-02)");
        let exchange = step_p21::parser::parse(&source)?;
        let entities = &exchange.data[0].entities;
        let index = build_index(entities);
        let solid = ReducedSolid::from_step(
            15,
            entities,
            &index,
            StepModelSpace::AUTHORED,
            crate::source_accuracy::source_recovery_tolerance_mm(15, entities, &index),
        )
        .ok_or_else(|| anyhow::anyhow!("source box"))?;
        assert_eq!(solid.recovery_tolerance_mm(), 0.05);
        assert_eq!(solid.recovery_tolerance_mm(), 0.05);
        let extrusions = detect_solid_extrusions(entities);
        let extrusion = extrusions
            .iter()
            .find(|candidate| candidate.solid_id == 15)
            .ok_or_else(|| anyhow::anyhow!("source box extrusion"))?;
        assert_eq!(extrusion.source_tolerance_mm, 0.05);
        crate::cad_recovery::recover_solid_extrusion_fragment(extrusion)?;
        Ok(())
    }

    #[test]
    fn real_hooked_tube_proposes_top_cap_with_attached_partial_bottom() -> anyhow::Result<()> {
        let bytes = include_bytes!("../validation/fixtures/native_open_cap_hook_union.step");
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        let section = &exchange.data[0];
        let index = build_index(&section.entities);
        let candidates = detect_extrusion_core_candidates_with_index(&section.entities, &index);
        assert!(
            candidates.iter().any(|c| c.solid_id == 30
                && c.cap_face_ids.contains(&168)
                && c.profile_curves.len() == 4
                && c.inner_profile_loops.len() == 1
                && (c.height_mm - 2.5).abs() < GEOM_TOL_MM),
            "a complete annular cap and all eight ruled side generators imply one 2.5 mm extrusion"
        );
        assert!(
            candidates.iter().any(|c| c.solid_id == 30
                && c.cap_face_ids.contains(&116)
                && c.cap_face_ids.contains(&199)),
            "the attached hook also has two matching nonconvex end caps"
        );
        let units = SourceLengthUnits::new(&section.entities, &index);
        let solid =
            crate::reduced_brep::physical_step_solids(&section.entities, &index, &units, &[30])
                .next()
                .ok_or_else(|| anyhow::anyhow!("hooked tube source solid"))?;
        let admissible = discard_boundary_penetrating_extrusion_cores(
            &solid,
            candidates
                .into_iter()
                .filter(|core| core.solid_id == 30)
                .collect(),
        );
        let mut accepted = admissible
            .iter()
            .map(|core| {
                let mut pair = core.cap_face_ids;
                pair.sort_unstable();
                pair
            })
            .collect::<Vec<_>>();
        accepted.sort_unstable();
        assert_eq!(accepted, vec![[65, 168], [116, 199]]);
        Ok(())
    }

    #[test]
    fn exact_circular_profiles_support_full_circle_and_both_arc_directions() {
        use std::f64::consts::PI;
        let full = vec![RecoveredProfileCurve::CircleArc {
            source_edge_ids: vec![90],
            center_mm: [0.0, 0.0],
            radius_mm: 2.0,
            start_angle_rad: 0.0,
            end_angle_rad: TAU,
        }];
        assert_eq!(
            strict_profile_contains(&full, [0.0, 0.0], 1.0e-7),
            Some(true)
        );
        assert_eq!(
            strict_profile_contains(&full, [3.0, 0.0], 1.0e-7),
            Some(false)
        );
        assert_eq!(strict_profile_contains(&full, [2.0, 0.0], 1.0e-7), None);

        for clockwise in [false, true] {
            let segment = vec![
                if clockwise {
                    profile_line(91, [1.0, 0.0], [-1.0, 0.0])
                } else {
                    profile_line(91, [-1.0, 0.0], [1.0, 0.0])
                },
                RecoveredProfileCurve::CircleArc {
                    source_edge_ids: vec![92],
                    center_mm: [0.0, 0.0],
                    radius_mm: 1.0,
                    start_angle_rad: if clockwise { PI } else { 0.0 },
                    end_angle_rad: if clockwise { 0.0 } else { PI },
                },
            ];
            assert_eq!(
                strict_profile_contains(&segment, [0.0, 0.5], 1.0e-7),
                Some(true),
            );
            assert_eq!(
                strict_profile_contains(&segment, [0.0, -0.5], 1.0e-7),
                Some(false),
            );
            assert_eq!(strict_profile_contains(&segment, [0.0, 1.0], 1.0e-7), None);
        }
    }

    #[test]
    fn rotated_ray_classifies_axis_aligned_vertices_and_rejects_open_rings() {
        let rect = rectangle_loop(1, [0.0, 0.0], [4.0, 4.0]);
        assert_eq!(
            profile_contains_with_rotated_ray(&rect, [2.0, 2.0], 1e-6),
            Some(true)
        );
        assert_eq!(
            profile_contains_with_rotated_ray(&rect, [6.0, 0.0], 1e-6),
            Some(false)
        );
        assert_eq!(
            profile_contains_with_rotated_ray(&rect, [0.0, 2.0], 1e-6),
            None
        );
        assert_eq!(
            profile_contains_with_rotated_ray(&rect[..3], [2.0, 2.0], 1e-6),
            None
        );
    }

    #[test]
    fn source_curves_supply_only_genuine_boundary_witnesses() {
        use std::f64::consts::FRAC_PI_2;
        let circle = CircleSupport {
            center_mm: [0.0, 0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            x_direction: [1.0, 0.0, 0.0],
            radius_mm: 2.0,
        };
        let mut edge = OrientedEdgeUse {
            oriented_edge_id: 2,
            edge_id: 1,
            curve_id: 1,
            curve_same_sense: true,
            parameter_forward: true,
            start_vertex: 10,
            end_vertex: 11,
            start_mm: [2.0, 0.0, 0.0],
            end_mm: [0.0, 2.0, 0.0],
            support: CurveSupport::Circle(circle),
        };
        let points = source_boundary_edge_witness_points(&edge);
        assert_eq!(points.len(), 3);
        for (fraction, point) in [0.25, 0.5, 0.75].into_iter().zip(&points) {
            let theta = FRAC_PI_2 * fraction;
            assert!(distance(*point, [2.0 * theta.cos(), 2.0 * theta.sin(), 0.0]) < 1.0e-8);
        }
        edge.start_mm = [0.0, 2.0, 0.0];
        edge.end_mm = [2.0, 0.0, 0.0];
        edge.parameter_forward = false;
        let reverse = source_boundary_edge_witness_points(&edge);
        assert_eq!(reverse.len(), 3);
        assert!(distance(reverse[0], points[2]) < 1.0e-8);

        let spline = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            weights: None,
        };
        edge.start_mm = [0.0, 0.0, 0.0];
        edge.end_mm = [2.0, 0.0, 0.0];
        edge.support = CurveSupport::BSpline(spline);
        let sampled = source_boundary_edge_witness_points(&edge);
        assert_eq!(sampled.len(), 3);
        assert!(distance(sampled[1], [1.0, 0.5, 0.0]) < 1.0e-8);

        // STEP edges can trim their parent B-spline. Sampling its complete
        // parameter domain then would produce points *not on that edge*.
        edge.start_mm = [0.5, 0.375, 0.0];
        edge.end_mm = [1.5, 0.375, 0.0];
        assert_eq!(
            source_boundary_edge_witness_points(&edge),
            Vec::<[f64; 3]>::new()
        );
    }

    #[test]
    fn strict_core_interior_observes_nonconvex_profiles_and_holes() {
        let rectangle = rectangle_loop(1, [0.0, 0.0], [4.0, 4.0]);
        let hole = rectangle_loop(10, [1.0, 1.0], [3.0, 3.0]);
        assert_eq!(
            strict_profile_contains(&rectangle, [0.5, 0.5], 1.0e-6),
            Some(true)
        );
        assert_eq!(
            strict_profile_contains(&hole, [0.5, 0.5], 1.0e-6),
            Some(false)
        );
        assert_eq!(
            strict_profile_contains(&rectangle, [0.0, 1.0], 1.0e-6),
            None
        );
        assert_eq!(
            strict_profile_contains(&rectangle, [5.0, 1.0], 1.0e-6),
            Some(false)
        );
        let concave = vec![
            profile_line(20, [0.0, 0.0], [4.0, 0.0]),
            profile_line(21, [4.0, 0.0], [4.0, 1.0]),
            profile_line(22, [4.0, 1.0], [1.0, 1.0]),
            profile_line(23, [1.0, 1.0], [1.0, 4.0]),
            profile_line(24, [1.0, 4.0], [0.0, 4.0]),
            profile_line(25, [0.0, 4.0], [0.0, 0.0]),
        ];
        assert_eq!(
            strict_profile_contains(&concave, [0.5, 3.5], 1.0e-6),
            Some(true)
        );
        assert_eq!(
            strict_profile_contains(&concave, [3.5, 3.5], 1.0e-6),
            Some(false)
        );
    }

    fn line_edge(
        edge_id: u64,
        start_vertex: u64,
        end_vertex: u64,
        start_mm: [f64; 3],
        end_mm: [f64; 3],
    ) -> OrientedEdgeUse {
        let delta = sub(end_mm, start_mm);
        let length = norm(delta);
        assert!(length > 1.0e-12, "test edge must have nonzero length");
        let direction = mul(delta, 1.0 / length);
        OrientedEdgeUse {
            oriented_edge_id: edge_id + 100,
            edge_id,
            curve_id: edge_id + 200,
            curve_same_sense: true,
            parameter_forward: true,
            start_vertex,
            end_vertex,
            start_mm,
            end_mm,
            support: CurveSupport::Line(brep::LineSupport {
                origin_mm: start_mm,
                direction,
            }),
        }
    }

    fn square_face_info(id: u64, edge_base: u64, z: f64, surface_forward: bool) -> FaceInfo {
        let points = [[0.0, 0.0, z], [1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z]];
        let edges = (0..4)
            .map(|index| {
                line_edge(
                    edge_base + index as u64,
                    edge_base + 100 + index as u64,
                    edge_base + 100 + ((index + 1) % 4) as u64,
                    points[index],
                    points[(index + 1) % 4],
                )
            })
            .collect::<Vec<_>>();
        let loop_ = brep::FaceLoop {
            bound_id: id + 1_000,
            loop_id: id + 2_000,
            outer: true,
            orientation: true,
            edges,
        };
        FaceInfo {
            id,
            tolerance_mm: NATIVE_STEP_RECOVERY_MM,
            surface: SurfaceSupport::Plane(PlaneSupport {
                origin_mm: [0.0, 0.0, z],
                normal: [0.0, 0.0, 1.0],
                max_residual_mm: 0.0,
            }),
            surface_forward,
            loops: vec![loop_],
        }
    }

    #[test]
    fn intervening_translated_boundary_rejects_spanning_core() -> anyhow::Result<()> {
        let bottom = square_face_info(1, 10, 0.0, false);
        let middle = square_face_info(2, 20, 0.5, true);
        let top = square_face_info(3, 30, 1.0, true);
        let faces = vec![bottom.clone(), middle, top.clone()];
        let pair = ordered_cap_pair(0, 2, &faces)
            .ok_or_else(|| anyhow::anyhow!("outer caps must form a candidate"))?;
        assert!(prove_translated_caps(&pair).is_some());
        assert!(has_intervening_translated_boundary(&pair, &faces));

        let faces_without_middle = vec![bottom, top];
        let pair = ordered_cap_pair(0, 1, &faces_without_middle)
            .ok_or_else(|| anyhow::anyhow!("outer caps must still match"))?;
        assert!(!has_intervening_translated_boundary(
            &pair,
            &faces_without_middle
        ));
        Ok(())
    }

    #[test]
    fn canonical_axis_has_deterministic_sign() {
        assert_eq!(canonical_direction([-1.0, 0.0, 0.0]), [1.0, 0.0, 0.0]);
        assert_eq!(canonical_direction([0.0, -1.0, 0.0]), [0.0, 1.0, 0.0]);
    }

    #[test]
    fn cap_pair_requires_opposite_outward_normals() {
        let down = PlaneSupport {
            origin_mm: [0.0, 0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            max_residual_mm: 0.0,
        };
        let up = PlaneSupport {
            origin_mm: [0.0, 0.0, 1.0],
            normal: [0.0, 0.0, 1.0],
            max_residual_mm: 0.0,
        };
        let z = [0.0, 0.0, 1.0];

        assert!(cap_faces_bound_material_interval(down, false, up, true, z));
        assert!(!cap_faces_bound_material_interval(down, true, up, false, z));
        assert!(!cap_faces_bound_material_interval(
            down, false, up, false, z
        ));
        assert!(!cap_faces_bound_material_interval(down, true, up, true, z));
    }

    #[test]
    fn translated_line_residual_ignores_edge_orientation() {
        let bottom = line_edge(1, 10, 11, [0.0, 0.0, 0.0], [2.0, 0.0, 0.0]);
        let mut top = line_edge(2, 21, 20, [2.0, 0.0, 3.0], [0.0, 0.0, 3.0]);
        top.parameter_forward = false;
        assert_eq!(
            translated_profile_edge_residual(&bottom, &top, [0.0, 0.0, 3.0], GEOM_TOL_MM,),
            Some(0.0)
        );
    }

    #[test]
    fn translated_semicircles_must_cover_the_same_half() -> anyhow::Result<()> {
        let mut bottom = line_edge(1, 10, 11, [1., 0., 0.], [-1., 0., 0.]);
        bottom.support = CurveSupport::Circle(CircleSupport {
            center_mm: [0., 0., 0.],
            normal: [0., 0., 1.],
            x_direction: [1., 0., 0.],
            radius_mm: 1.,
        });
        let extrusion = [0., 0., 1.];
        let mut top = line_edge(2, 20, 21, [-1., 0., 1.], [1., 0., 1.]);
        top.support = CurveSupport::Circle(CircleSupport {
            center_mm: extrusion,
            normal: [0., 0., 1.],
            x_direction: [1., 0., 0.],
            radius_mm: 1.,
        });
        top.parameter_forward = false;
        assert!(
            translated_profile_edge_residual(&bottom, &top, extrusion, GEOM_TOL_MM,)
                .is_some_and(|residual| residual <= GEOM_TOL_MM)
        );
        top.parameter_forward = true;
        assert!(
            translated_profile_edge_residual(&bottom, &top, extrusion, GEOM_TOL_MM,)
                .is_none_or(|residual| residual > GEOM_TOL_MM)
        );
        let CurveSupport::Circle(circle) = &mut top.support else {
            anyhow::bail!("missing test circle");
        };
        circle.normal = [0., 0., -1.];
        assert!(
            translated_profile_edge_residual(&bottom, &top, extrusion, GEOM_TOL_MM,)
                .is_some_and(|residual| residual <= GEOM_TOL_MM)
        );
        Ok(())
    }

    #[test]
    fn coalesces_two_semicircles_into_full_circle() -> anyhow::Result<()> {
        let curves = vec![
            RecoveredProfileCurve::CircleArc {
                source_edge_ids: vec![10],
                center_mm: [0.0, 0.0],
                radius_mm: 2.0,
                start_angle_rad: 0.0,
                end_angle_rad: std::f64::consts::PI,
            },
            RecoveredProfileCurve::CircleArc {
                source_edge_ids: vec![11],
                center_mm: [0.0, 0.0],
                radius_mm: 2.0,
                start_angle_rad: std::f64::consts::PI,
                end_angle_rad: TAU,
            },
        ];
        let simplified = simplify_profile_curves(curves);
        assert_eq!(simplified.len(), 1);
        let RecoveredProfileCurve::CircleArc {
            source_edge_ids,
            start_angle_rad,
            end_angle_rad,
            ..
        } = &simplified[0]
        else {
            anyhow::bail!("expected circle");
        };
        assert_eq!(source_edge_ids, &vec![10, 11]);
        assert!((*start_angle_rad).abs() < 1.0e-12);
        assert!((*end_angle_rad - TAU).abs() < 1.0e-12);
        Ok(())
    }

    fn profile_line(id: u64, start_mm: [f64; 2], end_mm: [f64; 2]) -> RecoveredProfileCurve {
        RecoveredProfileCurve::Line {
            source_edge_ids: vec![id],
            start_mm,
            end_mm,
        }
    }

    fn rectangle_loop(id: u64, min: [f64; 2], max: [f64; 2]) -> Vec<RecoveredProfileCurve> {
        vec![
            profile_line(id, [min[0], min[1]], [max[0], min[1]]),
            profile_line(id + 1, [max[0], min[1]], [max[0], max[1]]),
            profile_line(id + 2, [max[0], max[1]], [min[0], max[1]]),
            profile_line(id + 3, [min[0], max[1]], [min[0], min[1]]),
        ]
    }

    #[test]
    fn prepared_cap_preserves_boundary_holes_and_strict_inclusion() {
        let cap = RecoveredSourceCapExtrusion {
            solid_id: 1,
            source_tolerance_mm: 1e-6,
            cap_face_id: 2,
            profile_curves: rectangle_loop(10, [0., 0.], [10., 10.]),
            inner_profile_loops: vec![vec![RecoveredProfileCurve::CircleArc {
                source_edge_ids: vec![30],
                center_mm: [5., 5.],
                radius_mm: 1.,
                start_angle_rad: 0.,
                end_angle_rad: TAU,
            }]],
            origin_mm: [0., 0., 0.],
            x_axis: [1., 0., 0.],
            y_axis: [0., 1., 0.],
            z_axis: [0., 0., 1.],
            height_mm: 2.,
            max_residual_mm: 0.,
        };
        let prepared = PreparedCap::from_cap(&cap);
        assert!(prepared.contains([2., 2., 1.]));
        assert!(prepared.strictly_contains([2., 2., 1.], 1e-6));
        assert!(!prepared.contains([5., 5., 1.]));
        assert!(prepared.contains([6., 5., 1.]));
        assert!(!prepared.strictly_contains([6., 5., 1.], 1e-6));
        assert!(prepared.contains([0., 2., 1.]));
        assert!(!prepared.strictly_contains([0., 2., 1.], 1e-6));
        assert!(prepared.contains([2., 2., 0.]));
        assert!(!prepared.strictly_contains([2., 2., 0.], 1e-6));
        assert!(!prepared.contains([2., 2., 3.]));
    }

    #[test]
    fn inferred_outer_requires_geometric_containment() {
        let outer = rectangle_loop(1, [0.0, 0.0], [10.0, 10.0]);
        let spline_hole = vec![RecoveredProfileCurve::BSpline {
            source_edge_ids: vec![10],
            degree: 3,
            control_points_mm: vec![[3.0, 3.0], [4.0, 3.0], [4.0, 4.0], [3.0, 4.0]],
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            weights: Some(vec![1.0, 0.8, 0.8, 1.0]),
        }];
        assert_eq!(
            convex_polygon_outer_roles(&[outer, spline_hole]),
            Some(vec![true, false])
        );

        let first = rectangle_loop(20, [0.0, 0.0], [2.0, 2.0]);
        let second = rectangle_loop(30, [4.0, 0.0], [6.0, 2.0]);
        assert_eq!(convex_polygon_outer_roles(&[first, second]), None);
    }

    #[test]
    fn inferred_outer_rejects_overlapping_hole_bounds() {
        let outer = rectangle_loop(1, [0.0, 0.0], [10.0, 10.0]);
        let first_hole = rectangle_loop(10, [2.0, 2.0], [5.0, 5.0]);
        let second_hole = rectangle_loop(20, [4.0, 4.0], [7.0, 7.0]);
        assert_eq!(
            convex_polygon_outer_roles(&[outer, first_hole, second_hole]),
            None
        );
    }

    #[test]
    fn signed_area_handles_semicircle() {
        let curves = vec![
            RecoveredProfileCurve::Line {
                source_edge_ids: vec![1],
                start_mm: [-1.0, 0.0],
                end_mm: [1.0, 0.0],
            },
            RecoveredProfileCurve::CircleArc {
                source_edge_ids: vec![2],
                center_mm: [0.0, 0.0],
                radius_mm: 1.0,
                start_angle_rad: 0.0,
                end_angle_rad: std::f64::consts::PI,
            },
        ];
        assert!((signed_area_curves(&curves) - std::f64::consts::FRAC_PI_2).abs() < 1.0e-12);
    }
}
