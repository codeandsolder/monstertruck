use crate::brep::{self, CurveSupport, FaceLoop, OrientedEdgeUse, SurfaceSupport};
use crate::edge_treatments::{EdgeTreatmentEvidence, EdgeTreatmentVirtualEdge};
use crate::math3::{
    add, deterministic_perpendicular, distance, dot, mul, normalize as normalize3,
    point_to_unit_line_distance, sub,
};
use crate::step_graph::entity_id;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
#[cfg(test)]
use monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
use monstertruck_io::step::load::StepModelSpace;
use monstertruck_io::step::load::source::EntityRecords;
use monstertruck_io::step::load::units::SourceLengthUnits;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

const GEOM_TOL_MM: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm;
const DIR_TOL: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.reduced_brep_direction;

/// Geometry/topology view used by inverse-feature reducers.
///
/// This is intentionally independent of any recovered CAD primitive. Reducers
/// simplify this representation; primitive recognizers are consumers of the
/// simplified result rather than owners of the simplification rules.
#[derive(Debug, Clone)]
pub struct ReducedFace {
    pub id: u64,
    pub surface: SurfaceSupport,
    pub surface_forward: bool,
    pub loops: Vec<FaceLoop>,
}

impl ReducedFace {
    pub(crate) fn from_step(
        face_id: u64,
        entities: &(impl EntityRecords + ?Sized),
        index: &HashMap<u64, usize>,
        tolerance_mm: f64,
        space: StepModelSpace,
    ) -> Option<Self> {
        let surface_id = brep::face_surface(face_id, entities, index)?;
        let surface = brep::surface_support(surface_id, entities, index, tolerance_mm, space);
        let loops = brep::face_loops(face_id, entities, index, space)?;
        let surface_forward = match brep::face_sense(face_id, entities, index)?.as_str() {
            "T" => true,
            "F" => false,
            _ => return None,
        };
        Some(Self {
            id: face_id,
            surface,
            surface_forward,
            loops,
        })
    }

    /// Cylindrical material support, independent of the authored chart's
    /// direction. Retain the original swept chart for other recognizers and
    /// for the independent boundary proof.
    pub(crate) fn oriented_cylinder(
        &self,
        tolerance_mm: f64,
    ) -> Option<(brep::CylinderSupport, bool)> {
        if let SurfaceSupport::Cylinder(cylinder) = self.surface {
            return Some((cylinder, self.surface_forward == cylinder.chart_outward));
        }
        let certificate = self.surface.certified_swept_cylinder(tolerance_mm)?;
        Some((
            certificate.support,
            self.surface_forward == certificate.support.chart_outward,
        ))
    }

    pub fn loop_edges(&self) -> impl Iterator<Item = &OrientedEdgeUse> {
        self.loops.iter().flat_map(|loop_| loop_.edges.iter())
    }
}

#[derive(Debug, Clone)]
pub struct ReducedSolid {
    solid_id: u64,
    recovery_tolerance_mm: f64,
    faces: BTreeMap<u64, ReducedFace>,
    next_virtual_id: u64,
}

/// Pure proof result for one representation-only coplanar face merge.
#[derive(Debug, Clone, PartialEq)]
pub struct CoplanarFaceMergePlan {
    pub canonical_face_id: u64,
    pub remove_face_ids: Vec<u64>,
    pub boundary: Vec<OrientedEdgeUse>,
    pub internal_edge_ids: Vec<u64>,
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone, Copy)]
struct VirtualSegmentIds {
    start_vertex: u64,
    end_vertex: u64,
    curve: u64,
    edge: u64,
    oriented: [u64; 2],
}

#[derive(Debug, Clone, Copy)]
struct EndpointEdit {
    edge_id: u64,
    old_vertex: u64,
    new_vertex: u64,
    new_point: [f64; 3],
}

/// Load complete source bodies in physical millimetres. Resolve the length
/// context once per DATA section, not separately for each recognizer or face.
/// Invalid or ambiguous representation units cannot produce metric geometry.
pub fn physical_step_solids<'a>(
    entities: &'a (impl EntityRecords + ?Sized),
    index: &'a HashMap<u64, usize>,
    units: &'a SourceLengthUnits,
    solid_ids: &'a [u64],
) -> impl Iterator<Item = ReducedSolid> + 'a {
    let next_virtual_id = next_source_id(entities);
    solid_ids.iter().filter_map(move |&id| {
        let space = units.model_space(id).ok()?;
        let tolerance = crate::source_accuracy::recovery_tolerance_for_units(units, id);
        ReducedSolid::from_step_with_next_id(
            id,
            entities,
            index,
            space,
            tolerance,
            next_virtual_id?,
        )
    })
}

fn next_source_id(entities: &(impl EntityRecords + ?Sized)) -> Option<u64> {
    entities
        .iter()
        .map(entity_id)
        .max()
        .unwrap_or(0)
        .checked_add(1)
}

impl ReducedSolid {
    pub fn from_step(
        solid_id: u64,
        entities: &(impl EntityRecords + ?Sized),
        index: &HashMap<u64, usize>,
        space: StepModelSpace,
        recovery_tolerance_mm: f64,
    ) -> Option<Self> {
        Self::from_step_with_next_id(
            solid_id,
            entities,
            index,
            space,
            recovery_tolerance_mm,
            next_source_id(entities)?,
        )
    }

    fn from_step_with_next_id(
        solid_id: u64,
        entities: &(impl EntityRecords + ?Sized),
        index: &HashMap<u64, usize>,
        space: StepModelSpace,
        recovery_tolerance_mm: f64,
        next_virtual_id: u64,
    ) -> Option<Self> {
        if !recovery_tolerance_mm.is_finite() || recovery_tolerance_mm <= 0.0 {
            return None;
        }
        let face_ids = brep::strict_closed_shell_faces(solid_id, entities, index).ok()?;
        let faces = face_ids
            .into_iter()
            .map(|face_id| {
                Some((
                    face_id,
                    ReducedFace::from_step(face_id, entities, index, recovery_tolerance_mm, space)?,
                ))
            })
            .collect::<Option<BTreeMap<_, _>>>()?;
        Some(Self {
            solid_id,
            recovery_tolerance_mm,
            faces,
            next_virtual_id,
        })
    }

    pub const fn solid_id(&self) -> u64 { self.solid_id }

    /// Physical accuracy of the original source, retained through topology edits.
    pub const fn recovery_tolerance_mm(&self) -> f64 { self.recovery_tolerance_mm }

    /// Build a semantic B-rep view directly from a kernel-owned native solid.
    ///
    /// The caller supplies its already ordered, exact-trim faces. Native
    /// topology identities belong to the current native solid and never
    /// masquerade as STEP source provenance.
    #[cfg(feature = "cad-kernel-monstertruck")]
    pub(crate) fn from_native_faces(
        solid_id: u64,
        faces: Vec<ReducedFace>,
        recovery_tolerance_mm: f64,
    ) -> Self {
        let max_id = faces
            .iter()
            .flat_map(|face| {
                std::iter::once(face.id).chain(face.loops.iter().flat_map(|wire| {
                    [wire.bound_id, wire.loop_id]
                        .into_iter()
                        .chain(wire.edges.iter().flat_map(|edge| {
                            [
                                edge.oriented_edge_id,
                                edge.curve_id,
                                edge.edge_id,
                                edge.start_vertex,
                                edge.end_vertex,
                            ]
                        }))
                }))
            })
            .max()
            .unwrap_or(0);
        Self {
            solid_id,
            recovery_tolerance_mm,
            faces: faces.into_iter().map(|face| (face.id, face)).collect(),
            next_virtual_id: max_id.saturating_add(1),
        }
    }

    #[cfg(test)]
    pub(crate) fn from_test_faces(solid_id: u64, faces: Vec<ReducedFace>) -> Self {
        Self {
            solid_id,
            recovery_tolerance_mm: NATIVE_STEP_RECOVERY_MM,
            faces: faces.into_iter().map(|face| (face.id, face)).collect(),
            next_virtual_id: 1,
        }
    }

    pub(crate) fn face(&self, id: u64) -> Option<&ReducedFace> { self.faces.get(&id) }

    pub fn faces(&self) -> impl Iterator<Item = &ReducedFace> { self.faces.values() }

    /// Remove representation-only seams between coplanar faces.
    ///
    /// This is a geometry-preserving normalization, not a CAD feature replay:
    /// two adjacent planar patches with the same oriented support become one
    /// patch when their union has one unambiguous boundary loop.
    pub fn coalesce_coplanar_faces(&mut self) -> bool {
        let Some((candidate, _)) = self.coalesced_planar_view() else {
            return false;
        };
        *self = candidate;
        true
    }

    /// Build a separate semantic view for recognition, retaining the complete
    /// authored membership of each merged face. No source topology is edited.
    pub(crate) fn coalesced_planar_view(&self) -> Option<(Self, BTreeMap<u64, Vec<u64>>)> {
        let plans = self.plan_coplanar_face_merges();
        if plans.is_empty() {
            return None;
        }
        let mut candidate = self.clone();
        let members = candidate.apply_coplanar_merge_plans(plans);
        if members.is_empty() {
            return None;
        }
        candidate.validate_closed_topology()?;
        Some((candidate, members))
    }

    /// Prove every representation-only coplanar face merge available in this solid.
    ///
    /// The returned plans are read-only: they describe the canonical retained face, the complete
    /// merged boundary, redundant faces, and internal shared seams. Mutation is deliberately left
    /// to the caller so kernel-backed recovery can execute the same proof on authoritative topology.
    pub fn plan_coplanar_face_merges(&self) -> Vec<CoplanarFaceMergePlan> {
        let mut edge_faces = HashMap::<u64, BTreeSet<u64>>::new();
        for face in self.faces.values() {
            for edge in face.loop_edges() {
                edge_faces.entry(edge.edge_id).or_default().insert(face.id);
            }
        }

        let mut adjacency = BTreeMap::<u64, BTreeSet<u64>>::new();
        for users in edge_faces.values() {
            if users.len() != 2 {
                continue;
            }
            let mut users = users.iter().copied();
            let (Some(first_id), Some(second_id)) = (users.next(), users.next()) else {
                continue;
            };
            let (Some(first), Some(second)) =
                (self.faces.get(&first_id), self.faces.get(&second_id))
            else {
                continue;
            };
            if !coplanar_same_orientation(first, second) {
                continue;
            }
            adjacency.entry(first_id).or_default().insert(second_id);
            adjacency.entry(second_id).or_default().insert(first_id);
        }

        let mut seen = BTreeSet::new();
        let mut merge_plans = Vec::new();
        for &root in adjacency.keys() {
            if seen.contains(&root) {
                continue;
            }
            let mut stack = vec![root];
            let mut component = BTreeSet::new();
            while let Some(face_id) = stack.pop() {
                if !component.insert(face_id) {
                    continue;
                }
                seen.insert(face_id);
                if let Some(neighbors) = adjacency.get(&face_id) {
                    stack.extend(neighbors.iter().copied());
                }
            }
            if component.len() <= 1 {
                continue;
            }
            let Some((canonical_face_id, boundary)) =
                coplanar_component_boundary(&component, &self.faces, &edge_faces)
            else {
                continue;
            };
            let mut internal_edge_ids = edge_faces
                .iter()
                .filter_map(|(&edge_id, users)| {
                    (users.len() == 2 && users.iter().all(|user| component.contains(user)))
                        .then_some(edge_id)
                })
                .collect::<Vec<_>>();
            internal_edge_ids.sort_unstable();
            let max_residual_mm = component
                .iter()
                .filter_map(|face_id| match self.faces.get(face_id)?.surface {
                    SurfaceSupport::Plane(plane) => Some(plane.max_residual_mm),
                    _ => None,
                })
                .fold(0.0_f64, f64::max);
            merge_plans.push(CoplanarFaceMergePlan {
                canonical_face_id,
                remove_face_ids: component
                    .iter()
                    .copied()
                    .filter(|&face_id| face_id != canonical_face_id)
                    .collect(),
                boundary,
                internal_edge_ids,
                max_residual_mm,
            });
        }
        merge_plans
    }

    fn apply_coplanar_merge_plans(
        &mut self,
        plans: Vec<CoplanarFaceMergePlan>,
    ) -> BTreeMap<u64, Vec<u64>> {
        let mut members = BTreeMap::new();
        for plan in plans {
            let Some((bound_id, loop_id)) = self.allocate_loop_ids() else {
                continue;
            };
            let Some(canonical) = self.faces.get_mut(&plan.canonical_face_id) else {
                continue;
            };
            if let SurfaceSupport::Plane(ref mut plane) = canonical.surface {
                plane.max_residual_mm = plane.max_residual_mm.max(plan.max_residual_mm);
            }
            canonical.loops = vec![FaceLoop {
                bound_id,
                loop_id,
                outer: true,
                orientation: canonical.surface_forward,
                edges: plan.boundary,
            }];
            let mut ids = vec![plan.canonical_face_id];
            for face_id in plan.remove_face_ids {
                self.faces.remove(&face_id);
                ids.push(face_id);
            }
            ids.sort_unstable();
            members.insert(plan.canonical_face_id, ids);
        }
        members
    }

    fn allocate_loop_ids(&mut self) -> Option<(u64, u64)> {
        let bound_id = self.next_virtual_id;
        let loop_id = bound_id.checked_add(1)?;
        self.next_virtual_id = bound_id.checked_add(2)?;
        Some((bound_id, loop_id))
    }

    /// Undo one proven edge treatment as a topology operation.
    ///
    /// The evidence determines *why* the treatment may be removed. The actual
    /// reduction is generic: delete the treatment face, extend both carrier
    /// boundaries to their inferred intersection, and make that virtual edge a
    /// shared topological edge of the carriers. The operation is transactional.
    pub fn remove_edge_treatment(&mut self, evidence: &EdgeTreatmentEvidence) -> Option<()> {
        if evidence.solid_id != self.solid_id || !evidence.carrier_pair_unique {
            return None;
        }
        if !self.faces.contains_key(&evidence.treatment_face_id)
            || evidence
                .carriers
                .iter()
                .any(|carrier| !self.faces.contains_key(&carrier.face_id))
        {
            return None;
        }

        let mut candidate = self.clone();
        match evidence.virtual_edge {
            EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } => {
                candidate.remove_segment_treatment_inner(evidence, start_mm, end_mm)?;
            }
            EdgeTreatmentVirtualEdge::Circle {
                center_mm,
                normal,
                radius_mm,
            } => {
                candidate.remove_circle_treatment_inner(evidence, center_mm, normal, radius_mm)?;
            }
        }
        candidate.validate_closed_topology()?;
        *self = candidate;
        Some(())
    }

    fn remove_segment_treatment_inner(
        &mut self,
        evidence: &EdgeTreatmentEvidence,
        start_mm: [f64; 3],
        end_mm: [f64; 3],
    ) -> Option<()> {
        let ids = self.allocate_virtual_segment_ids()?;
        let mut edits = Vec::new();
        for (carrier_index, carrier) in evidence.carriers.iter().enumerate() {
            let face = self.faces.get_mut(&carrier.face_id)?;
            edits.extend(splice_face_virtual_segment(
                face,
                &carrier.shared_edge_ids,
                start_mm,
                end_mm,
                ids,
                ids.oriented[carrier_index],
            )?);
        }
        self.propagate_endpoint_edits(&edits)?;
        self.faces.remove(&evidence.treatment_face_id)?;
        Some(())
    }

    fn remove_circle_treatment_inner(
        &mut self,
        evidence: &EdgeTreatmentEvidence,
        center_mm: [f64; 3],
        normal: [f64; 3],
        radius_mm: f64,
    ) -> Option<()> {
        if !radius_mm.is_finite() || radius_mm <= GEOM_TOL_MM {
            return None;
        }
        let normal = normalize3(normal, DIR_TOL)?;
        let x_direction = deterministic_perpendicular(normal, DIR_TOL)?;
        let circle = brep::CircleSupport {
            center_mm,
            normal,
            x_direction,
            radius_mm,
        };
        let ids = self.allocate_virtual_segment_ids()?;
        for (carrier_index, carrier) in evidence.carriers.iter().enumerate() {
            let face = self.faces.get_mut(&carrier.face_id)?;
            splice_face_virtual_circle(
                face,
                &carrier.shared_edge_ids,
                circle,
                ids,
                ids.oriented[carrier_index],
            )?;
        }
        self.faces.remove(&evidence.treatment_face_id)?;
        Some(())
    }

    fn allocate_virtual_segment_ids(&mut self) -> Option<VirtualSegmentIds> {
        let first = self.next_virtual_id;
        self.next_virtual_id = self.next_virtual_id.checked_add(6)?;
        Some(VirtualSegmentIds {
            start_vertex: first,
            end_vertex: first + 1,
            curve: first + 2,
            edge: first + 3,
            oriented: [first + 4, first + 5],
        })
    }

    fn propagate_endpoint_edits(&mut self, edits: &[EndpointEdit]) -> Option<()> {
        for edit in edits {
            let mut matched = false;
            for face in self.faces.values_mut() {
                for edge in face
                    .loops
                    .iter_mut()
                    .flat_map(|loop_| loop_.edges.iter_mut())
                {
                    if edge.edge_id != edit.edge_id {
                        continue;
                    }
                    if edge.start_vertex == edit.old_vertex {
                        edge.start_vertex = edit.new_vertex;
                        edge.start_mm = edit.new_point;
                        matched = true;
                    }
                    if edge.end_vertex == edit.old_vertex {
                        edge.end_vertex = edit.new_vertex;
                        edge.end_mm = edit.new_point;
                        matched = true;
                    }
                }
            }
            if !matched {
                return None;
            }
        }
        Some(())
    }

    pub fn validate_closed_topology(&self) -> Option<()> {
        let first = *self.faces.keys().next()?;
        let mut uses = HashMap::<u64, Vec<(u64, (u64, u64))>>::new();
        for face in self.faces.values() {
            if face.loops.is_empty() {
                return None;
            }
            for loop_ in &face.loops {
                if loop_.edges.is_empty() {
                    return None;
                }
                for (index, edge) in loop_.edges.iter().enumerate() {
                    let next = &loop_.edges[(index + 1) % loop_.edges.len()];
                    if edge.end_vertex != next.start_vertex
                        || distance(edge.end_mm, next.start_mm) > GEOM_TOL_MM
                    {
                        return None;
                    }
                    uses.entry(edge.edge_id).or_default().push((
                        face.id,
                        unordered_pair((edge.start_vertex, edge.end_vertex)),
                    ));
                }
            }
        }
        let mut neighbors = HashMap::<u64, Vec<u64>>::new();
        for pair in uses.values() {
            let [(a, first_edge), (b, second_edge)] = pair.as_slice() else {
                return None;
            };
            if first_edge != second_edge {
                return None;
            }
            neighbors.entry(*a).or_default().push(*b);
            neighbors.entry(*b).or_default().push(*a);
        }
        let mut seen = HashSet::from([first]);
        let mut queue = VecDeque::from([first]);
        while let Some(face) = queue.pop_front() {
            for &neighbor in neighbors.get(&face)? {
                if seen.insert(neighbor) {
                    queue.push_back(neighbor);
                }
            }
        }
        (seen.len() == self.faces.len()).then_some(())
    }
}

fn coplanar_same_orientation(first: &ReducedFace, second: &ReducedFace) -> bool {
    let (SurfaceSupport::Plane(first_plane), SurfaceSupport::Plane(second_plane)) =
        (&first.surface, &second.surface)
    else {
        return false;
    };
    let Some(first_normal) = normalize3(first_plane.normal, DIR_TOL) else {
        return false;
    };
    let Some(second_normal) = normalize3(second_plane.normal, DIR_TOL) else {
        return false;
    };
    let first_outward = if first.surface_forward {
        first_normal
    } else {
        mul(first_normal, -1.0)
    };
    let second_outward = if second.surface_forward {
        second_normal
    } else {
        mul(second_normal, -1.0)
    };
    if dot(first_outward, second_outward) < 1.0 - DIR_TOL {
        return false;
    }
    dot(
        first_normal,
        sub(second_plane.origin_mm, first_plane.origin_mm),
    )
    .abs()
        <= GEOM_TOL_MM
}

fn coplanar_component_boundary(
    component: &BTreeSet<u64>,
    faces: &BTreeMap<u64, ReducedFace>,
    edge_faces: &HashMap<u64, BTreeSet<u64>>,
) -> Option<(u64, Vec<OrientedEdgeUse>)> {
    let canonical_id = *component.iter().next()?;
    let canonical = faces.get(&canonical_id)?;
    let mut boundary = Vec::new();
    let mut internal_uses = HashMap::<u64, Vec<OrientedEdgeUse>>::new();
    for face_id in component {
        let face = faces.get(face_id)?;
        // Pairwise adjacency is not sufficient: the entire connected
        // component must share the retained plane, not drift transitively.
        if !coplanar_same_orientation(canonical, face)
            || !coplanar_same_orientation(face, canonical)
        {
            return None;
        }
        for wire in &face.loops {
            for edge in &wire.edges {
                let mut edge = edge.clone();
                // Convert raw STEP coedges to the retained plane's local
                // traversal, accounting for the authored bound sense.
                if wire.orientation != canonical.surface_forward {
                    std::mem::swap(&mut edge.start_vertex, &mut edge.end_vertex);
                    std::mem::swap(&mut edge.start_mm, &mut edge.end_mm);
                    edge.parameter_forward = !edge.parameter_forward;
                }
                let users = edge_faces.get(&edge.edge_id)?;
                if users.len() == 2 && users.iter().all(|user| component.contains(user)) {
                    internal_uses.entry(edge.edge_id).or_default().push(edge);
                } else {
                    boundary.push(edge);
                }
            }
        }
    }
    // A canceled seam must have exactly two opposite coedges. A duplicate
    // same-direction patch or repeated seam cannot prove a planar union.
    for uses in internal_uses.values() {
        let [a, b] = uses.as_slice() else {
            return None;
        };
        if a.start_vertex != b.end_vertex
            || a.end_vertex != b.start_vertex
            || distance(a.start_mm, b.end_mm) > GEOM_TOL_MM
            || distance(a.end_mm, b.start_mm) > GEOM_TOL_MM
        {
            return None;
        }
    }
    if boundary.is_empty() {
        return None;
    }
    let mut edge_counts = HashMap::<u64, usize>::new();
    for edge in &boundary {
        *edge_counts.entry(edge.edge_id).or_default() += 1;
    }
    if edge_counts.values().any(|&count| count != 1) {
        return None;
    }
    Some((canonical_id, trace_single_boundary_loop(boundary)?))
}

fn trace_single_boundary_loop(edges: Vec<OrientedEdgeUse>) -> Option<Vec<OrientedEdgeUse>> {
    let mut by_start = BTreeMap::<u64, OrientedEdgeUse>::new();
    for edge in edges {
        if by_start.insert(edge.start_vertex, edge).is_some() {
            return None;
        }
    }
    let start_vertex = *by_start.keys().next()?;
    let mut current_vertex = start_vertex;
    let edge_count = by_start.len();
    let mut out = Vec::with_capacity(edge_count);
    for _ in 0..edge_count {
        let edge = by_start.remove(&current_vertex)?;
        current_vertex = edge.end_vertex;
        out.push(edge);
        if current_vertex == start_vertex {
            break;
        }
    }
    if current_vertex != start_vertex || !by_start.is_empty() {
        return None;
    }
    Some(out)
}

fn splice_face_virtual_circle(
    face: &mut ReducedFace,
    shared_edge_ids: &[u64],
    circle: brep::CircleSupport,
    ids: VirtualSegmentIds,
    oriented_edge_id: u64,
) -> Option<()> {
    if shared_edge_ids.is_empty() {
        return None;
    }
    let shared = shared_edge_ids.iter().copied().collect::<HashSet<_>>();
    if shared.len() != shared_edge_ids.len() {
        return None;
    }
    let matches = face
        .loops
        .iter()
        .enumerate()
        .filter_map(|(loop_index, loop_)| {
            let count = loop_
                .edges
                .iter()
                .filter(|edge| shared.contains(&edge.edge_id))
                .count();
            (count != 0).then_some((loop_index, count, loop_.edges.len()))
        })
        .collect::<Vec<_>>();
    let [(loop_index, count, edge_count)] = matches.as_slice() else {
        return None;
    };
    if *count != shared.len() || *count != *edge_count {
        return None;
    }

    let seam = add(circle.center_mm, mul(circle.x_direction, circle.radius_mm));
    let source_forward = face.loops[*loop_index]
        .edges
        .first()
        .is_none_or(|edge| edge.parameter_forward);
    face.loops[*loop_index].edges = vec![OrientedEdgeUse {
        oriented_edge_id,
        edge_id: ids.edge,
        curve_id: ids.curve,
        curve_same_sense: true,
        parameter_forward: source_forward,
        start_vertex: ids.start_vertex,
        end_vertex: ids.start_vertex,
        start_mm: seam,
        end_mm: seam,
        support: CurveSupport::Circle(circle),
    }];
    Some(())
}

const fn unordered_pair(pair: (u64, u64)) -> (u64, u64) {
    if pair.0 <= pair.1 {
        pair
    } else {
        (pair.1, pair.0)
    }
}

#[expect(
    clippy::too_many_lines,
    reason = "virtual-edge splicing keeps loop matching, endpoint edits, and topology reconstruction in one transactional reducer"
)]
fn splice_face_virtual_segment(
    face: &mut ReducedFace,
    shared_edge_ids: &[u64],
    virtual_start: [f64; 3],
    virtual_end: [f64; 3],
    ids: VirtualSegmentIds,
    oriented_edge_id: u64,
) -> Option<Vec<EndpointEdit>> {
    if shared_edge_ids.is_empty() {
        return None;
    }
    let shared = shared_edge_ids.iter().copied().collect::<HashSet<_>>();
    if shared.len() != shared_edge_ids.len() {
        return None;
    }
    let mut matches = face
        .loops
        .iter()
        .enumerate()
        .filter_map(|(loop_index, loop_)| {
            let count = loop_
                .edges
                .iter()
                .filter(|edge| shared.contains(&edge.edge_id))
                .count();
            (count != 0).then_some((loop_index, count))
        })
        .collect::<Vec<_>>();
    if matches.len() != 1 || matches[0].1 != shared.len() {
        return None;
    }
    let loop_index = matches.pop()?.0;
    let loop_ = &mut face.loops[loop_index];
    let edge_count = loop_.edges.len();
    if shared.len() >= edge_count.saturating_sub(1) {
        return None;
    }

    let starts = (0..edge_count)
        .filter(|&index| {
            shared.contains(&loop_.edges[index].edge_id)
                && !shared.contains(&loop_.edges[(index + edge_count - 1) % edge_count].edge_id)
        })
        .collect::<Vec<_>>();
    let [run_start] = starts.as_slice() else {
        return None;
    };
    let mut run_len = 0;
    while run_len < edge_count
        && shared.contains(&loop_.edges[(run_start + run_len) % edge_count].edge_id)
    {
        run_len += 1;
    }
    if run_len != shared.len() {
        return None;
    }
    let previous_index = (run_start + edge_count - 1) % edge_count;
    let next_index = (run_start + run_len) % edge_count;
    let previous = loop_.edges[previous_index].clone();
    let next = loop_.edges[next_index].clone();
    let previous_old_vertex = previous.end_vertex;
    let next_old_vertex = next.start_vertex;
    let previous_edge_id = previous.edge_id;
    let next_edge_id = next.edge_id;
    let CurveSupport::Line(previous_line) = previous.support else {
        return None;
    };
    let CurveSupport::Line(next_line) = next.support else {
        return None;
    };
    let previous_direction = normalize3(previous_line.direction, DIR_TOL)?;
    let next_direction = normalize3(next_line.direction, DIR_TOL)?;
    let (healed_start, healed_end) = [(virtual_start, virtual_end), (virtual_end, virtual_start)]
        .into_iter()
        .find(|(previous_point, next_point)| {
            point_to_unit_line_distance(
                *previous_point,
                previous_line.origin_mm,
                previous_direction,
            ) <= GEOM_TOL_MM
                && point_to_unit_line_distance(*next_point, next_line.origin_mm, next_direction)
                    <= GEOM_TOL_MM
        })?;

    let forward = distance(healed_start, virtual_start) <= GEOM_TOL_MM
        && distance(healed_end, virtual_end) <= GEOM_TOL_MM;
    let (start_vertex, end_vertex) = if forward {
        (ids.start_vertex, ids.end_vertex)
    } else {
        (ids.end_vertex, ids.start_vertex)
    };
    let direction = normalize3(sub(virtual_end, virtual_start), DIR_TOL)?;
    let replacement = OrientedEdgeUse {
        oriented_edge_id,
        edge_id: ids.edge,
        curve_id: ids.curve,
        curve_same_sense: true,
        parameter_forward: forward,
        start_vertex,
        end_vertex,
        start_mm: healed_start,
        end_mm: healed_end,
        support: CurveSupport::Line(brep::LineSupport {
            origin_mm: virtual_start,
            direction,
        }),
    };

    let mut rebuilt = Vec::with_capacity(edge_count - run_len + 1);
    let mut previous = previous;
    previous.end_vertex = start_vertex;
    previous.end_mm = healed_start;
    rebuilt.push(previous);
    rebuilt.push(replacement);
    let mut index = next_index;
    while index != previous_index {
        let mut edge = loop_.edges[index].clone();
        if index == next_index {
            edge.start_vertex = end_vertex;
            edge.start_mm = healed_end;
        }
        rebuilt.push(edge);
        index = (index + 1) % edge_count;
    }
    if rebuilt.iter().enumerate().any(|(index, edge)| {
        let next = &rebuilt[(index + 1) % rebuilt.len()];
        edge.end_vertex != next.start_vertex || distance(edge.end_mm, next.start_mm) > GEOM_TOL_MM
    }) {
        return None;
    }
    loop_.edges = rebuilt;

    Some(vec![
        EndpointEdit {
            edge_id: previous_edge_id,
            old_vertex: previous_old_vertex,
            new_vertex: start_vertex,
            new_point: healed_start,
        },
        EndpointEdit {
            edge_id: next_edge_id,
            old_vertex: next_old_vertex,
            new_vertex: end_vertex,
            new_point: healed_end,
        },
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::{LineSupport, PlaneSupport};

    fn line_edge(
        id: u64,
        start_vertex: u64,
        end_vertex: u64,
        start: [f64; 3],
        end: [f64; 3],
    ) -> OrientedEdgeUse {
        OrientedEdgeUse {
            oriented_edge_id: id + 100,
            edge_id: id,
            curve_id: id + 200,
            curve_same_sense: true,
            parameter_forward: true,
            start_vertex,
            end_vertex,
            start_mm: start,
            end_mm: end,
            support: CurveSupport::Line(LineSupport {
                origin_mm: start,
                direction: sub(end, start),
            }),
        }
    }

    fn trimmed_face() -> ReducedFace {
        let edges = vec![
            line_edge(10, 1, 2, [0.0, 0.25, 0.0], [0.4, 0.25, 0.0]),
            line_edge(11, 2, 3, [0.4, 0.25, 0.0], [0.6, 0.25, 0.0]),
            line_edge(12, 3, 4, [0.6, 0.25, 0.0], [1.0, 0.25, 0.0]),
            line_edge(13, 4, 5, [1.0, 0.25, 0.0], [1.0, 1.0, 0.0]),
            line_edge(14, 5, 6, [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]),
            line_edge(15, 6, 1, [0.0, 1.0, 0.0], [0.0, 0.25, 0.0]),
        ];
        ReducedFace {
            id: 1,
            surface: SurfaceSupport::Plane(PlaneSupport {
                origin_mm: [0.0, 0.0, 0.0],
                normal: [0.0, 0.0, 1.0],
                max_residual_mm: 0.0,
            }),
            surface_forward: true,
            loops: vec![FaceLoop {
                bound_id: 20,
                loop_id: 21,
                outer: true,
                orientation: true,
                edges,
            }],
        }
    }

    fn virtual_ids() -> VirtualSegmentIds {
        VirtualSegmentIds {
            start_vertex: 1000,
            end_vertex: 1001,
            curve: 1002,
            edge: 1003,
            oriented: [1004, 1005],
        }
    }

    fn circular_carrier_face(face_id: u64, edge_id: u64, vertex_id: u64) -> ReducedFace {
        let seam = [1.0, 0.0, 0.0];
        ReducedFace {
            id: face_id,
            surface: SurfaceSupport::Plane(PlaneSupport {
                origin_mm: [0.0, 0.0, 0.0],
                normal: [0.0, 0.0, 1.0],
                max_residual_mm: 0.0,
            }),
            surface_forward: true,
            loops: vec![FaceLoop {
                bound_id: face_id + 100,
                loop_id: face_id + 200,
                outer: true,
                orientation: true,
                edges: vec![OrientedEdgeUse {
                    oriented_edge_id: edge_id + 1000,
                    edge_id,
                    curve_id: edge_id + 2000,
                    curve_same_sense: true,
                    parameter_forward: true,
                    start_vertex: vertex_id,
                    end_vertex: vertex_id,
                    start_mm: seam,
                    end_mm: seam,
                    support: CurveSupport::Circle(brep::CircleSupport {
                        center_mm: [0.0, 0.0, 0.0],
                        normal: [0.0, 0.0, 1.0],
                        x_direction: [1.0, 0.0, 0.0],
                        radius_mm: 1.0,
                    }),
                }],
            }],
        }
    }

    #[test]
    fn virtual_segment_splice_collapses_contiguous_edge_run() -> anyhow::Result<()> {
        let mut face = trimmed_face();
        let edits = splice_face_virtual_segment(
            &mut face,
            &[10, 11, 12],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            virtual_ids(),
            1004,
        )
        .ok_or_else(|| anyhow::anyhow!("contiguous treatment boundary should reduce"))?;

        let edges = &face.loops[0].edges;
        assert_eq!(edges.len(), 4);
        assert_eq!(edges[1].edge_id, 1003);
        assert_eq!(edges[1].start_mm, [0.0, 0.0, 0.0]);
        assert_eq!(edges[1].end_mm, [1.0, 0.0, 0.0]);
        assert_eq!(edges[0].end_mm, [0.0, 0.0, 0.0]);
        assert_eq!(edges[2].start_mm, [1.0, 0.0, 0.0]);
        assert_eq!(edits.len(), 2);
        Ok(())
    }

    #[test]
    fn coplanar_partition_seam_collapses_to_one_face() {
        let plane = SurfaceSupport::Plane(PlaneSupport {
            origin_mm: [0.0, 0.0, 0.0],
            normal: [0.0, 0.0, 1.0],
            max_residual_mm: 0.0,
        });
        let first = ReducedFace {
            id: 1,
            surface: plane.clone(),
            surface_forward: true,
            loops: vec![FaceLoop {
                bound_id: 101,
                loop_id: 201,
                outer: true,
                orientation: true,
                edges: vec![
                    line_edge(10, 1, 2, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
                    line_edge(11, 2, 3, [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]),
                    line_edge(12, 3, 1, [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]),
                ],
            }],
        };
        let second = ReducedFace {
            id: 2,
            surface: plane,
            surface_forward: true,
            loops: vec![FaceLoop {
                bound_id: 102,
                loop_id: 202,
                outer: true,
                orientation: true,
                edges: vec![
                    line_edge(12, 1, 3, [0.0, 0.0, 0.0], [1.0, 1.0, 0.0]),
                    line_edge(13, 3, 4, [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]),
                    line_edge(14, 4, 1, [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]),
                ],
            }],
        };
        let mut solid = ReducedSolid {
            solid_id: 100,
            recovery_tolerance_mm: NATIVE_STEP_RECOVERY_MM,
            faces: BTreeMap::from([(1, first), (2, second)]),
            next_virtual_id: 1000,
        };

        let seam_removals = solid.plan_coplanar_face_merges();
        assert_eq!(
            solid.apply_coplanar_merge_plans(seam_removals),
            BTreeMap::from([(1, vec![1, 2])])
        );
        assert_eq!(solid.faces.len(), 1);
        let merged = &solid.faces[&1];
        assert_eq!(merged.loops.len(), 1);
        assert_eq!(merged.loops[0].edges.len(), 4);
        assert!(merged.loops[0].edges.iter().all(|edge| edge.edge_id != 12));
    }

    #[test]
    fn circular_treatment_reduction_reconnects_carriers_with_one_shared_edge() -> anyhow::Result<()>
    {
        let first = circular_carrier_face(1, 10, 1);
        let second = circular_carrier_face(2, 20, 2);
        let treatment = ReducedFace {
            id: 99,
            surface: SurfaceSupport::Other { entity_id: 9999 },
            surface_forward: true,
            loops: Vec::new(),
        };
        let mut solid = ReducedSolid {
            solid_id: 100,
            recovery_tolerance_mm: NATIVE_STEP_RECOVERY_MM,
            faces: BTreeMap::from([(1, first), (2, second), (99, treatment)]),
            next_virtual_id: 1000,
        };
        let evidence = EdgeTreatmentEvidence {
            solid_id: 100,
            treatment_face_id: 99,
            kind: crate::edge_treatments::EdgeTreatmentKind::ToroidalFillet,
            strength: crate::edge_treatments::EdgeTreatmentEvidenceStrength::AnalyticTangency,
            carrier_pair_unique: true,
            treatment_support: "torus".to_owned(),
            carriers: [
                crate::edge_treatments::EdgeTreatmentCarrier {
                    face_id: 1,
                    support: "plane".to_owned(),
                    shared_edge_ids: vec![10],
                },
                crate::edge_treatments::EdgeTreatmentCarrier {
                    face_id: 2,
                    support: "cylinder".to_owned(),
                    shared_edge_ids: vec![20],
                },
            ],
            inferred_radius_mm: Some(0.1),
            inferred_setbacks_mm: None,
            first_setback_carrier_normal: None,
            inferred_angle_rad: None,
            carrier_angle_rad: std::f64::consts::FRAC_PI_2,
            virtual_edge: EdgeTreatmentVirtualEdge::Circle {
                center_mm: [0.0, 0.0, 0.0],
                normal: [0.0, 0.0, 1.0],
                radius_mm: 1.0,
            },
            max_boundary_residual_mm: 0.0,
        };

        solid
            .remove_edge_treatment(&evidence)
            .ok_or_else(|| anyhow::anyhow!("circular inverse treatment should reduce"))?;
        assert!(!solid.faces.contains_key(&99));
        let first_edge = &solid.faces[&1].loops[0].edges[0];
        let second_edge = &solid.faces[&2].loops[0].edges[0];
        assert_eq!(first_edge.edge_id, second_edge.edge_id);
        assert_eq!(first_edge.start_vertex, first_edge.end_vertex);
        assert_eq!(first_edge.start_vertex, second_edge.start_vertex);
        assert!(matches!(first_edge.support, CurveSupport::Circle(_)));
        Ok(())
    }

    #[test]
    fn virtual_segment_splice_rejects_disconnected_shared_edges() {
        let mut face = trimmed_face();
        assert!(
            splice_face_virtual_segment(
                &mut face,
                &[10, 12],
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                virtual_ids(),
                1004,
            )
            .is_none()
        );
    }
}
