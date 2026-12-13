//! Assemble a constant-thickness formed sheet from its paired material
//! skins and actual sidewall carriers. Unlike common-transverse-cap
//! recognition, local components may have independent oblique end trims.
//! Artificial interfaces are derived from both source skin boundaries and
//! shared between adjacent components. Whole-source replay is mandatory.

use super::{
    CadFragment, CadFragmentSource, SourceRecovery,
    bounded_clips::{ClipSet, HalfSpace, basis},
    clipped_coaxial::propose_bend,
    compose_union_models,
    solid::{local_frame_transform, recover_source_cap_extrusion_model},
    source_incidence::{FaceIncidence, edge_extent, face_witnesses},
};
use crate::{
    brep::{CurveSupport, PlaneSupport, SurfaceSupport},
    cad_ir::{CadModel, CadNode, NodeId, Primitive},
    cad_kernel::CadKernel,
    formed_sheet::{self, FormedSheetEvidence, SheetPatchAdjacency, SheetPatchId, SheetPlanePair},
    math3::{add, cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
    reduced_brep::{ReducedFace, ReducedSolid},
    solid_extrusions::translated_source_cap_proposal,
};
use anyhow::Result;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;
type Interfaces = BTreeMap<u64, PlaneSupport>;

fn skin_ids(evidence: &FormedSheetEvidence, patch: SheetPatchId) -> [u64; 2] {
    match patch {
        SheetPatchId::Plane(index) => {
            let pair = &evidence.plane_pairs[index];
            [pair.negative_face_id, pair.positive_face_id]
        }
        SheetPatchId::Cylinder(index) => {
            let pair = &evidence.cylinder_pairs[index];
            [pair.inner_face_id, pair.outer_face_id]
        }
    }
}

const fn patch_index(evidence: &FormedSheetEvidence, patch: SheetPatchId) -> usize {
    match patch {
        SheetPatchId::Plane(index) => index,
        SheetPatchId::Cylinder(index) => evidence.plane_pairs.len() + index,
    }
}

fn patches(evidence: &FormedSheetEvidence) -> Vec<SheetPatchId> {
    (0..evidence.plane_pairs.len())
        .map(SheetPatchId::Plane)
        .chain((0..evidence.cylinder_pairs.len()).map(SheetPatchId::Cylinder))
        .collect()
}

/// Incidental same-thickness sidewall pairs need not be connected to the
/// actual sheet skin. Consider every maximal connected paired component;
/// only a complete source-equivalent union can be admitted.
fn components(evidence: &FormedSheetEvidence) -> Vec<Vec<SheetPatchId>> {
    let patches = patches(evidence);
    let mut adjacency = vec![BTreeSet::new(); patches.len()];
    for edge in &evidence.patch_adjacencies {
        let a = patch_index(evidence, edge.patch_a);
        let b = patch_index(evidence, edge.patch_b);
        adjacency[a].insert(b);
        adjacency[b].insert(a);
    }
    let mut unseen = (0..patches.len()).collect::<BTreeSet<_>>();
    let mut groups = Vec::new();
    while let Some(seed) = unseen.pop_first() {
        let mut todo = VecDeque::from([seed]);
        let mut group = Vec::new();
        while let Some(i) = todo.pop_front() {
            group.push(patches[i]);
            for &j in &adjacency[i] {
                if unseen.remove(&j) {
                    todo.push_back(j);
                }
            }
        }
        if group
            .iter()
            .any(|id| matches!(id, SheetPatchId::Cylinder(_)))
            && group.iter().any(|id| matches!(id, SheetPatchId::Plane(_)))
        {
            groups.push(group);
        }
    }
    groups
}

fn skin_faces(solid: &ReducedSolid, ids: [u64; 2]) -> Option<[&ReducedFace; 2]> {
    Some([solid.face(ids[0])?, solid.face(ids[1])?])
}

/// Both skin seams must lie on one actual plane. A plane from just one
/// generator would leave its rotation undetermined at a non-tangent joint.
fn interface_support(
    solid: &ReducedSolid,
    evidence: &FormedSheetEvidence,
    adjacency: &SheetPatchAdjacency,
) -> Option<PlaneSupport> {
    let faces = skin_faces(solid, skin_ids(evidence, adjacency.patch_a))?;
    let edges = faces
        .iter()
        .flat_map(|face| face.loop_edges())
        .filter(|edge| adjacency.source_edge_ids.contains(&edge.edge_id))
        .collect::<Vec<_>>();
    if edges.len() != adjacency.source_edge_ids.len()
        || edges
            .iter()
            .any(|edge| !matches!(edge.support, CurveSupport::Line(_)))
    {
        return None;
    }
    let first = *edges.first()?;
    let origin = first.start_mm;
    let direction = normalize(sub(first.end_mm, origin), LENGTH)?;
    let points = edges
        .iter()
        .flat_map(|edge| [edge.start_mm, edge.end_mm])
        .collect::<Vec<_>>();
    let normal = points
        .iter()
        .map(|&point| cross(direction, sub(point, origin)))
        .max_by(|a, b| norm(*a).total_cmp(&norm(*b)))?;
    let normal = normalize(normal, LENGTH)?;
    let residual = points
        .iter()
        .map(|&point| dot(sub(point, origin), normal).abs())
        .fold(0., f64::max);
    (residual <= solid.recovery_tolerance_mm()).then_some(PlaneSupport {
        origin_mm: origin,
        normal,
        max_residual_mm: residual,
    })
}

fn orient_interface(
    solid: &ReducedSolid,
    faces: [&ReducedFace; 2],
    plane: PlaneSupport,
) -> Option<PlaneSupport> {
    let tolerance = solid.recovery_tolerance_mm();
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for point in faces.into_iter().flat_map(face_witnesses) {
        let at = dot(sub(point, plane.origin_mm), plane.normal);
        lo = lo.min(at);
        hi = hi.max(at);
    }
    if hi <= tolerance && lo < -tolerance {
        Some(plane)
    } else if lo >= -tolerance && hi > tolerance {
        Some(PlaneSupport {
            normal: mul(plane.normal, -1.),
            ..plane
        })
    } else {
        None
    }
}

/// Orient a planar joint by the material-side conormal of the actual
/// seam coedge, not by distant portions of a potentially re-entrant face.
fn orient_planar_seam(
    faces: [&ReducedFace; 2],
    support: PlaneSupport,
    edge_ids: &[u64],
) -> Option<PlaneSupport> {
    let mut sign = None;
    for face in faces {
        let SurfaceSupport::Plane(plane) = face.surface else {
            return None;
        };
        let face_normal = outward(face, plane)?;
        let mut found = false;
        for wire in &face.loops {
            for edge in wire
                .edges
                .iter()
                .filter(|edge| edge_ids.contains(&edge.edge_id))
            {
                let direction = normalize(sub(edge.end_mm, edge.start_mm), LENGTH)?;
                let tangent = mul(direction, if wire.orientation { 1. } else { -1. });
                let inward = normalize(cross(face_normal, tangent), DIRECTION)?;
                let side = dot(inward, support.normal);
                if side.abs() <= DIRECTION {
                    return None;
                }
                let reverse = side > 0.;
                if sign.is_some_and(|previous| previous != reverse) {
                    return None;
                }
                sign = Some(reverse);
                found = true;
            }
        }
        if !found {
            return None;
        }
    }
    Some(PlaneSupport {
        normal: if sign? {
            mul(support.normal, -1.)
        } else {
            support.normal
        },
        ..support
    })
}

fn orient_joint(
    solid: &ReducedSolid,
    faces: [&ReducedFace; 2],
    support: PlaneSupport,
    edge_ids: &[u64],
) -> Option<PlaneSupport> {
    // The global test is sufficient for a convex component. A lanced
    // tab or re-entrant flange instead needs the local seam conormal.
    orient_interface(solid, faces, support).or_else(|| orient_planar_seam(faces, support, edge_ids))
}

/// A tangent generator can be partitioned where the adjoining flange
/// changes thickness or terminates. The whole connected collinear generator
/// is still the radial boundary of this bend. Only extend along actual
/// straight coedges on the same skin, through shared source vertices.
fn extend_generator_interface(
    face: &ReducedFace,
    plane: PlaneSupport,
    seeds: &[u64],
    tolerance: f64,
) -> BTreeSet<u64> {
    let edges = face.loop_edges().collect::<Vec<_>>();
    let mut selected = edges
        .iter()
        .filter(|edge| seeds.contains(&edge.edge_id))
        .map(|edge| edge.edge_id)
        .collect::<BTreeSet<_>>();
    loop {
        let mut added = Vec::new();
        for edge in &edges {
            if selected.contains(&edge.edge_id)
                || !matches!(edge.support, CurveSupport::Line(_))
                || [edge.start_mm, edge.end_mm]
                    .into_iter()
                    .any(|point| dot(sub(point, plane.origin_mm), plane.normal).abs() > tolerance)
            {
                continue;
            }
            if edges.iter().any(|prior| {
                if !selected.contains(&prior.edge_id)
                    || !matches!(prior.support, CurveSupport::Line(_))
                    || ![edge.start_vertex, edge.end_vertex]
                        .into_iter()
                        .any(|vertex| vertex == prior.start_vertex || vertex == prior.end_vertex)
                {
                    return false;
                }
                let Some(direction) = normalize(sub(prior.end_mm, prior.start_mm), LENGTH) else {
                    return false;
                };
                [edge.start_mm, edge.end_mm]
                    .into_iter()
                    .all(|point| norm(cross(sub(point, prior.start_mm), direction)) <= tolerance)
            }) {
                added.push(edge.edge_id);
            }
        }
        if added.is_empty() {
            return selected;
        }
        selected.extend(added);
    }
}

fn interfaces(
    solid: &ReducedSolid,
    evidence: &FormedSheetEvidence,
    component: &[SheetPatchId],
) -> Option<Vec<Interfaces>> {
    let mut interfaces = vec![Interfaces::new(); patches(evidence).len()];
    for adjacency in &evidence.patch_adjacencies {
        if !component.contains(&adjacency.patch_a) || !component.contains(&adjacency.patch_b) {
            continue;
        }
        let support = interface_support(solid, evidence, adjacency)?;
        let a = orient_joint(
            solid,
            skin_faces(solid, skin_ids(evidence, adjacency.patch_a))?,
            support,
            &adjacency.source_edge_ids,
        )?;
        let b = orient_joint(
            solid,
            skin_faces(solid, skin_ids(evidence, adjacency.patch_b))?,
            support,
            &adjacency.source_edge_ids,
        )?;
        if dot(a.normal, b.normal) > -1. + DIRECTION {
            return None;
        }
        for (patch, plane) in [(adjacency.patch_a, a), (adjacency.patch_b, b)] {
            let entries = &mut interfaces[patch_index(evidence, patch)];
            let mut ids = adjacency
                .source_edge_ids
                .iter()
                .copied()
                .collect::<BTreeSet<_>>();
            if matches!(patch, SheetPatchId::Cylinder(_)) {
                for face in skin_faces(solid, skin_ids(evidence, patch))? {
                    ids.extend(extend_generator_interface(
                        face,
                        plane,
                        &adjacency.source_edge_ids,
                        solid.recovery_tolerance_mm(),
                    ));
                }
            }
            for edge in ids {
                if entries.insert(edge, plane).is_some() {
                    return None;
                }
            }
        }
    }
    Some(interfaces)
}

fn outward(face: &ReducedFace, plane: PlaneSupport) -> Option<[f64; 3]> {
    Some(mul(
        normalize(plane.normal, DIRECTION)?,
        if face.surface_forward { 1. } else { -1. },
    ))
}

fn face_extent(
    face: &ReducedFace,
    origin: [f64; 3],
    axis: [f64; 3],
    tolerance: f64,
) -> Option<[f64; 2]> {
    let range = |direction| {
        face.loop_edges()
            .try_fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], edge| {
                let [a, b] = edge_extent(edge, origin, direction)?;
                Some([lo.min(a), hi.max(b)])
            })
    };
    if matches!(face.surface, SurfaceSupport::Plane(_)) {
        return range(axis);
    }
    let (cylinder, _) = face.oriented_cylinder(tolerance.min(LENGTH))?;
    let axial = normalize(cylinder.axis, DIRECTION)?;
    let [lo, hi] = range(axial)?;
    let axial_projection = dot(axial, axis);
    let offset = sub(cylinder.axis_origin_mm, origin);
    let center = dot(sub(offset, mul(axial, dot(offset, axial))), axis);
    let radial = cylinder.radius_mm * norm(cross(axial, axis));
    let a = axial_projection * lo;
    let b = axial_projection * hi;
    Some([center + a.min(b) - radial, center + a.max(b) + radial])
}

struct PatchClips {
    clips: ClipSet,
    neighbors: BTreeSet<u64>,
    axial_sides: bool,
}

fn incident_patch_clips(
    solid: &ReducedSolid,
    faces: [&ReducedFace; 2],
    interfaces: &Interfaces,
    origin: [f64; 3],
    normal: [f64; 3],
    skin_planes: [HalfSpace; 2],
) -> Option<PatchClips> {
    let graph = FaceIncidence::new(solid);
    let tolerance = solid.recovery_tolerance_mm();
    let mut neighbors = BTreeSet::new();
    let mut axial_sides = true;
    let mut cylindrical_sidewalls = BTreeMap::new();
    let mut clips = ClipSet::new(origin, tolerance);
    for plane in skin_planes {
        clips.add_plane(plane)?;
    }

    for face in faces {
        for edge in face.loop_edges() {
            if let Some(plane) = interfaces.get(&edge.edge_id) {
                clips.add_source_plane(*plane, true)?;
                axial_sides &= dot(plane.normal, normal).abs() <= DIRECTION;
                continue;
            }
            let neighbor = graph.neighbor(face.id, edge.edge_id)?;
            neighbors.insert(neighbor.id);
            if let SurfaceSupport::Plane(plane) = neighbor.surface {
                clips.add_source_plane(plane, neighbor.surface_forward)?;
                axial_sides &= dot(plane.normal, normal).abs() <= DIRECTION;
            } else {
                let (cylinder, outward) = neighbor.oriented_cylinder(tolerance.min(LENGTH))?;
                axial_sides &= norm(cross(cylinder.axis, normal)) <= DIRECTION;
                cylindrical_sidewalls.insert(neighbor.id, (neighbor, cylinder, outward));
            }
        }
    }
    for (_, (face, cylinder, outward)) in cylindrical_sidewalls {
        clips.add_incident_cylinder(face, &graph, cylinder, outward)?;
    }
    Some(PatchClips {
        clips,
        neighbors,
        axial_sides,
    })
}

#[derive(Clone, Copy)]
struct PatchBounds {
    planar: [f64; 4],
    thickness: f64,
    clearance: f64,
}

fn clipped_patch_bounds(
    solid: &ReducedSolid,
    faces: [&ReducedFace; 2],
    neighbors: &BTreeSet<u64>,
    origin: [f64; 3],
    axes: [[f64; 3]; 2],
    thickness: f64,
) -> Option<PatchBounds> {
    let [x, y] = axes;
    let tolerance = solid.recovery_tolerance_mm();
    let extent = |axis| {
        faces
            .into_iter()
            .chain(neighbors.iter().filter_map(|&id| solid.face(id)))
            .try_fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], face| {
                let [minimum, maximum] = face_extent(face, origin, axis, tolerance)?;
                Some([lo.min(minimum), hi.max(maximum)])
            })
    };
    let [xmin, xmax] = extent(x)?;
    let [ymin, ymax] = extent(y)?;
    let clearance = 0.1 * (xmax - xmin).max(ymax - ymin).max(thickness);
    let [xmin, xmax, ymin, ymax] = [
        xmin - clearance,
        xmax + clearance,
        ymin - clearance,
        ymax + clearance,
    ];
    if ![xmin, xmax, ymin, ymax].into_iter().all(f64::is_finite)
        || xmax - xmin <= LENGTH
        || ymax - ymin <= LENGTH
    {
        return None;
    }
    Some(PatchBounds {
        planar: [xmin, xmax, ymin, ymax],
        thickness,
        clearance,
    })
}

/// Construct the enclosing slab and its conservative clipping span.
fn bounded_patch_slab(
    model: &mut CadModel,
    clips: &ClipSet,
    skin_planes: [HalfSpace; 2],
    origin: [f64; 3],
    [x, y, z]: [[f64; 3]; 3],
    bounds: PatchBounds,
) -> (NodeId, f64) {
    let PatchBounds {
        planar: [xmin, xmax, ymin, ymax],
        thickness,
        clearance,
    } = bounds;
    // When a single tangent tool owns a skin plane, let that tool
    // create the entire finite planar/curved boundary. Otherwise the
    // slab's coincident cap would introduce an extra Boolean seam.
    let zmin = if clips.plane_is_delegated(&skin_planes[0]) {
        -clearance
    } else {
        0.
    };
    let zmax = if clips.plane_is_delegated(&skin_planes[1]) {
        thickness + clearance
    } else {
        thickness
    };
    let child = model.add_node(CadNode::Primitive(Primitive::Box {
        size_mm: [xmax - xmin, ymax - ymin, zmax - zmin],
    }));
    let root = model.add_node(CadNode::Transform {
        child,
        transform: local_frame_transform(
            add(origin, add(add(mul(x, xmin), mul(y, ymin)), mul(z, zmin))),
            x,
            y,
            z,
        ),
    });
    let span = xmin
        .abs()
        .max(xmax.abs())
        .hypot(ymin.abs().max(ymax.abs()))
        .hypot(zmin.abs().max(zmax.abs()));
    (root, span)
}

/// A planar paired patch may itself have oblique side walls. Bound a
/// finite source-thickness slab and clip by the actual incident supports.
/// A translated nonconvex or holed patch uses its exact cap sketch instead.
fn clipped_flat_patch(
    solid: &ReducedSolid,
    pair: &SheetPlanePair,
    interfaces: &Interfaces,
) -> Result<Option<(CadModel, NodeId)>> {
    let ids = [pair.negative_face_id, pair.positive_face_id];
    let Some(faces) = skin_faces(solid, ids) else {
        return Ok(None);
    };
    let (SurfaceSupport::Plane(low), SurfaceSupport::Plane(high)) =
        (faces[0].surface.clone(), faces[1].surface.clone())
    else {
        return Ok(None);
    };
    let Some(z) = normalize(pair.normal, DIRECTION) else {
        return Ok(None);
    };
    let Some(lower_normal) = outward(faces[0], low) else {
        return Ok(None);
    };
    let Some(upper_normal) = outward(faces[1], high) else {
        return Ok(None);
    };
    if dot(lower_normal, z) > -1. + DIRECTION || dot(upper_normal, z) < 1. - DIRECTION {
        return Ok(None);
    }
    let thickness = dot(sub(high.origin_mm, low.origin_mm), z);
    if !thickness.is_finite() || thickness <= LENGTH {
        return Ok(None);
    }
    // A translated cap pair gives the full exact planar sketch, including
    // nonconvex loops and holes. Require axial side carriers; otherwise a
    // sidewall can cut into the apparent prism between the matching caps.
    let Some(point) = faces[0].loop_edges().next().map(|edge| edge.start_mm) else {
        return Ok(None);
    };
    let origin = sub(point, mul(z, dot(sub(point, low.origin_mm), z)));
    // Skin planes are already intrinsic slab boundaries, but they are
    // also actual tangent continuations of a rounded terminal wall.
    // Include them in finite-domain discovery and witness qualification.
    let skin_planes = [
        HalfSpace {
            normal: lower_normal,
            offset: dot(sub(low.origin_mm, origin), lower_normal),
        },
        HalfSpace {
            normal: upper_normal,
            offset: dot(sub(high.origin_mm, origin), upper_normal),
        },
    ];
    let Some(PatchClips {
        clips,
        neighbors,
        axial_sides,
    }) = incident_patch_clips(solid, faces, interfaces, origin, z, skin_planes)
    else {
        return Ok(None);
    };
    if axial_sides && let Some(cap) = translated_source_cap_proposal(solid, ids) {
        return recover_source_cap_extrusion_model(&cap).map(Some);
    }
    if !clips.contains_witnesses(faces.into_iter().flat_map(face_witnesses)) {
        return Ok(None);
    }
    let Some((x, y)) = basis(z) else {
        return Ok(None);
    };
    let Some(bounds) = clipped_patch_bounds(solid, faces, &neighbors, origin, [x, y], thickness)
    else {
        return Ok(None);
    };
    let mut model = CadModel::new();
    let (mut root, span) =
        bounded_patch_slab(&mut model, &clips, skin_planes, origin, [x, y, z], bounds);
    for &plane in clips.planes.iter().filter(|plane| {
        !clips.plane_is_delegated(plane)
            && !skin_planes
                .iter()
                .any(|&skin| ClipSet::same_plane(**plane, skin))
    }) {
        let Some(clipped) = clips.intersect_plane(&mut model, root, plane, span) else {
            return Ok(None);
        };
        root = clipped;
    }
    let Some(root) = clips.clip_cylinders(&mut model, root, span) else {
        return Ok(None);
    };
    model.add_root(root)?;
    model.validate()?;
    Ok(Some((model, root)))
}

fn flat_patch(
    solid: &ReducedSolid,
    pair: &SheetPlanePair,
    interfaces: &Interfaces,
) -> Result<Option<(CadModel, NodeId)>> {
    if let Some(model) = clipped_flat_patch(solid, pair, interfaces)? {
        return Ok(Some(model));
    }
    if let Some(model) = super::sheet_planar_loft::propose(solid, pair, interfaces)? {
        return Ok(Some(model));
    }
    super::sectional::propose_local_patch(solid, pair, interfaces)
}

fn component_proposal(
    solid: &ReducedSolid,
    evidence: &FormedSheetEvidence,
    component: &[SheetPatchId],
) -> Result<Option<CadFragment>> {
    let Some(interfaces) = interfaces(solid, evidence, component) else {
        return Ok(None);
    };
    let mut parts = Vec::new();
    for &patch in component {
        let interface = &interfaces[patch_index(evidence, patch)];
        let proposal = match patch {
            SheetPatchId::Plane(index) => {
                flat_patch(solid, &evidence.plane_pairs[index], interface)?
            }
            SheetPatchId::Cylinder(index) => {
                propose_bend(solid, &evidence.cylinder_pairs[index], interface)?
            }
        };
        let Some(part) = proposal else {
            return Ok(None);
        };
        parts.push(part);
    }
    let refs = parts
        .iter()
        .map(|(model, root)| (model, *root))
        .collect::<Vec<_>>();
    let (model, root) = compose_union_models(&refs)?;
    Ok(Some(CadFragment {
        source: CadFragmentSource::FormedSheetPatchUnion {
            solid_id: solid.solid_id(),
            face_ids: solid.faces().map(|face| face.id).collect(),
            skin_face_pairs: component
                .iter()
                .map(|&patch| skin_ids(evidence, patch))
                .collect(),
        },
        model,
        root,
    }))
}

pub fn propose(solid: &ReducedSolid) -> Result<Vec<CadFragment>> {
    if solid.validate_closed_topology().is_none() {
        return Ok(Vec::new());
    }
    let Some(evidence) = formed_sheet::detect_from_reduced(solid, 1, 1) else {
        return Ok(Vec::new());
    };
    let mut proposals = Vec::new();
    for component in components(&evidence) {
        if let Some(proposal) = component_proposal(solid, &evidence, &component)? {
            proposals.push(proposal);
        }
    }
    Ok(proposals)
}

pub(super) fn recover<K: CadKernel>(
    source: &SourceRecovery<'_, K>,
    ceiling: Option<u64>,
) -> Result<Option<CadFragment>> {
    let Some(solid) = source.reduced_solid() else {
        return Ok(None);
    };
    source.first_proven_fragment(solid, propose(solid)?.into_iter().map(Ok), ceiling)
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        cad_ir::{BooleanOp, Curve2d, Profile2d, ProfileLoop},
        cad_kernel::monstertruck::MonstertruckKernel,
        cad_recovery::test_source::SourceFixture,
        kernel_topology::SourceTopologyEditor,
    };
    use std::f64::consts::FRAC_PI_2;

    /// A continuous swept source profile, not a reconstruction of its
    /// individual material patches. The independently constructed taper
    /// crosses the bend and flange, so the two flange skins are not
    /// translations and the cylindrical end trim is not transverse.
    fn reference_sheet() -> Result<(CadModel, NodeId)> {
        let arc = |radius_mm, start_angle_rad, end_angle_rad| Curve2d::CircleArc {
            center_mm: [0., 0.],
            radius_mm,
            start_angle_rad,
            end_angle_rad,
        };
        let line = |start_mm, end_mm| Curve2d::Line { start_mm, end_mm };
        let mut model = CadModel::new();
        let sheet = model.add_node(CadNode::Extrude {
            profile: Profile2d {
                loops: vec![ProfileLoop {
                    curves: vec![
                        arc(2., 0., FRAC_PI_2),
                        line([0., 2.], [-1., 2.]),
                        line([-1., 2.], [-1., 1.5]),
                        line([-1., 1.5], [0., 1.5]),
                        arc(1.5, FRAC_PI_2, 0.),
                        line([1.5, 0.], [2., 0.]),
                    ],
                }],
            },
            vector_mm: [0., 0., 5.],
        });
        let taper = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![[-1., -1.], [3., -1.], [3., 2.], [-1., 4.]])?,
            vector_mm: [0., 0., 5.],
        });
        let taper = model.add_node(CadNode::Transform {
            child: taper,
            transform: local_frame_transform(
                [-2., 0., 0.],
                [0., 1., 0.],
                [0., 0., 1.],
                [1., 0., 0.],
            ),
        });
        let root = model.add_node(CadNode::Boolean {
            op: BooleanOp::Intersection,
            children: vec![sheet, taper],
        });
        model.add_root(root)?;
        Ok((model, root))
    }

    fn assert_reconstructed<K: CadKernel>(
        source: &SourceRecovery<'_, K>,
        reduced: &ReducedSolid,
        kernel: &K,
    ) -> Result<()> {
        let candidates = propose(reduced)?;
        anyhow::ensure!(
            !candidates.is_empty(),
            "no local patch proposal; paired evidence: {:?}; faces: {:?}",
            formed_sheet::detect_from_reduced(reduced, 1, 1),
            reduced
                .faces()
                .map(|face| (face.id, face.surface_forward, &face.surface))
                .collect::<Vec<_>>()
        );
        let mut failures = Vec::new();
        for candidate in candidates {
            let CadFragmentSource::FormedSheetPatchUnion {
                skin_face_pairs, ..
            } = &candidate.source
            else {
                anyhow::bail!("unexpected material family");
            };
            assert_eq!(skin_face_pairs.len(), 2);
            match kernel.evaluate(&candidate.model, candidate.root) {
                Ok(rebuilt) => {
                    if kernel.summarize(&rebuilt).is_single_solid()
                        && source.matches_evaluated_boundary(&rebuilt)?
                    {
                        return Ok(());
                    }
                    failures.push(format!("original boundary mismatch: {:?}", candidate.model));
                }
                Err(error) => failures.push(format!("evaluation: {error:#}")),
            }
        }
        anyhow::bail!("local sheet assembly did not recover original boundary: {failures:?}")
    }

    #[test]
    fn split_bend_generator_retains_the_complete_interface() {
        use crate::brep::{CircleSupport, CylinderSupport, FaceLoop, LineSupport, OrientedEdgeUse};

        // An independently specified half-cylinder skin of radius 1 mm.
        // Its right generator is divided at two flange boundaries; its
        // left generator and both circular rims also meet the radial
        // plane y=0 but are not part of the selected connected interval.
        let vertices = [
            (1, [1., 0., 0.]),
            (2, [1., 0., 1.]),
            (3, [1., 0., 2.]),
            (4, [1., 0., 3.]),
            (5, [-1., 0., 3.]),
            (6, [-1., 0., 0.]),
        ];
        let coedge = |edge_id,
                      (start_vertex, start_mm),
                      (end_vertex, end_mm),
                      support,
                      parameter_forward| OrientedEdgeUse {
            oriented_edge_id: edge_id,
            edge_id,
            curve_id: edge_id,
            curve_same_sense: parameter_forward,
            parameter_forward,
            start_vertex,
            end_vertex,
            start_mm,
            end_mm,
            support,
        };
        let line = |id, from: usize, to: usize, direction| {
            coedge(
                id,
                vertices[from],
                vertices[to],
                CurveSupport::Line(LineSupport {
                    origin_mm: vertices[from].1,
                    direction,
                }),
                true,
            )
        };
        let rim = |id, from: usize, to: usize, z, forward| {
            coedge(
                id,
                vertices[from],
                vertices[to],
                CurveSupport::Circle(CircleSupport {
                    center_mm: [0., 0., z],
                    normal: [0., 0., 1.],
                    x_direction: [1., 0., 0.],
                    radius_mm: 1.,
                }),
                forward,
            )
        };
        let face = ReducedFace {
            id: 1,
            surface: SurfaceSupport::Cylinder(CylinderSupport {
                axis_origin_mm: [0.; 3],
                axis: [0., 0., 1.],
                x_direction: [1., 0., 0.],
                radius_mm: 1.,
                chart_outward: true,
            }),
            surface_forward: true,
            loops: vec![FaceLoop {
                bound_id: 1,
                loop_id: 1,
                outer: true,
                orientation: true,
                edges: vec![
                    line(1, 0, 1, [0., 0., 1.]),
                    line(2, 1, 2, [0., 0., 1.]),
                    line(3, 2, 3, [0., 0., 1.]),
                    rim(4, 3, 4, 3., true),
                    line(5, 4, 5, [0., 0., -1.]),
                    rim(6, 5, 0, 0., false),
                ],
            }],
        };
        let plane = PlaneSupport {
            origin_mm: [1., 0., 0.],
            normal: [0., -1., 0.],
            max_residual_mm: 0.,
        };
        for seed in [1, 2, 3] {
            assert_eq!(
                extend_generator_interface(&face, plane, &[seed], LENGTH),
                BTreeSet::from([1, 2, 3])
            );
        }
        assert_eq!(
            extend_generator_interface(&face, plane, &[5], LENGTH),
            BTreeSet::from([5])
        );
    }

    #[test]
    fn rounded_terminal_tangent_to_sheet_skin_preserves_both_skin_domains() -> Result<()> {
        // Independent source: a single extrusion of an exact planar
        // cross-section. The thin sheet has a convex cylindrical terminal
        // tangent to its top skin and cut by its bottom skin.
        let line = |start_mm, end_mm| Curve2d::Line { start_mm, end_mm };
        let center = [3.5, -0.2];
        let radius: f64 = 0.5;
        let thickness = 0.3;
        let angle = (0.2 / radius).asin();
        let lower_tip = [radius.mul_add(angle.cos(), center[0]), 0.];
        let upper_tip = [center[0], thickness];
        let mut original = CadModel::new();
        let root = original.add_node(CadNode::Extrude {
            profile: Profile2d {
                loops: vec![ProfileLoop {
                    curves: vec![
                        line([0., 0.], lower_tip),
                        Curve2d::CircleArc {
                            center_mm: center,
                            radius_mm: radius,
                            start_angle_rad: angle,
                            end_angle_rad: FRAC_PI_2,
                        },
                        line(upper_tip, [0., thickness]),
                        line([0., thickness], [0., 0.]),
                    ],
                }],
            },
            vector_mm: [0., 0., 1.2],
        });
        original.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&original, root)?;
        assert!(kernel.summarize(&evaluated).is_single_solid());
        let fixture = SourceFixture::from_evaluated(&kernel, &evaluated)?;
        let source = fixture.proof(&kernel)?;
        let edited = fixture.edited(&kernel)?;
        let native = kernel.edited_source_reduced_brep(&edited)?;
        for solid in [
            source
                .reduced_solid()
                .ok_or_else(|| anyhow::anyhow!("missing source reduction"))?,
            &native,
        ] {
            let mut skins = solid
                .faces()
                .filter_map(|face| {
                    let SurfaceSupport::Plane(plane) = face.surface else {
                        return None;
                    };
                    (plane.normal[1].abs() > 1. - DIRECTION)
                        .then_some((face.id, plane.origin_mm[1]))
                })
                .collect::<Vec<_>>();
            skins.sort_by(|a, b| a.1.total_cmp(&b.1));
            let [(low, _), (high, _)] = skins.as_slice() else {
                anyhow::bail!("expected two planar skins");
            };
            let pair = SheetPlanePair {
                negative_face_id: *low,
                positive_face_id: *high,
                normal: [0., 1., 0.],
                mid_offset_mm: thickness * 0.5,
                separation_mm: thickness,
                projected_overlap_ratio: 1.,
            };
            let (model, root) = clipped_flat_patch(solid, &pair, &Interfaces::new())?
                .ok_or_else(|| anyhow::anyhow!("no locally rounded planar patch"))?;
            let result = kernel.evaluate(&model, root).map_err(|error| {
                anyhow::anyhow!("rounded skin terminal evaluation failed: {error:#}")
            })?;
            anyhow::ensure!(
                source.matches_evaluated_boundary(&result)?,
                "rounded terminal changed material boundary"
            );
        }
        Ok(())
    }

    #[test]
    fn oblique_folded_sheet_recovers_from_local_material_patches() -> Result<()> {
        let kernel = MonstertruckKernel::project_standard();
        let (model, root) = reference_sheet()?;
        let evaluated = kernel.evaluate(&model, root)?;
        assert!(kernel.summarize(&evaluated).is_single_solid());
        let fixture = SourceFixture::from_evaluated(&kernel, &evaluated)?;
        let source = fixture.proof(&kernel)?;
        let reduced = source
            .reduced_solid()
            .ok_or_else(|| anyhow::anyhow!("source reduced B-rep unsupported"))?;
        assert_reconstructed(&source, reduced, &kernel)?;
        assert!(recover(&source, None)?.is_some());

        // The native proposal consumes the kernel's own edited-B-rep view,
        // never a temporary STEP snapshot of that view.
        let edited = fixture.edited(&kernel)?;
        let reduced = kernel.edited_source_reduced_brep(&edited)?;
        assert_reconstructed(&source, &reduced, &kernel)?;
        Ok(())
    }
}
