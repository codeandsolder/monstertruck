//! Trace finite prismatic sections of a local material patch, without
//! requiring unrelated parts of the solid to share its extrusion axis.
//! Each directed interval follows actual source-edge incidence. Unrelated
//! curved trims on a larger same-domain planar wall cannot participate
//! unless they are certified not to cross the selected finite interval.

use super::super::{
    add_bounded_union_tree,
    source_incidence::{FaceIncidence, edge_extent},
};
use super::{
    DIRECTION, Frame, IDENTITY_MM, SliceGraph, circular, extrusion_node, ruled, section_profiles,
    valid_line,
};
use crate::{
    brep::{CurveSupport, PlaneSupport, SurfaceSupport},
    cad_ir::{CadModel, NodeId, Profile2d},
    formed_sheet::SheetPlanePair,
    math3::{canonical_unit_direction, cross, dot, mul, norm, normalize, sub},
    profile_curves::RecoveredProfileCurve,
    reduced_brep::{ReducedFace, ReducedSolid},
};
use anyhow::Result;
use std::collections::{BTreeMap, BTreeSet};

type Segments = BTreeMap<u64, (u64, RecoveredProfileCurve)>;

struct Hit {
    order: f64,
    edge: u64,
    point: [f64; 2],
    entry: bool,
}

fn overlaps_open(a: [f64; 2], b: [f64; 2]) -> bool {
    a[0].max(b[0]) < a[1].min(b[1]) - IDENTITY_MM
        || (a[1] - a[0]).abs() <= IDENTITY_MM
            && a[0] > b[0] + IDENTITY_MM
            && a[0] < b[1] - IDENTITY_MM
}

/// Only a straight, axis-parallel edge spanning the entire open slab
/// can define a constant section vertex. Other trim loci are blockers
/// if their conservative support range overlaps the selected interval.
fn plane_segments(face: &ReducedFace, frame: Frame, limits: [f64; 2]) -> Option<Segments> {
    let SurfaceSupport::Plane(plane) = face.surface else {
        return None;
    };
    let normal = normalize(plane.normal, DIRECTION)?;
    if dot(normal, frame.axis).abs() > DIRECTION {
        return None;
    }
    let tangent = cross(
        frame.axis,
        mul(normal, if face.surface_forward { 1. } else { -1. }),
    );
    let mut hits = Vec::new();
    let mut blockers = Vec::new();
    let level = limits[0].midpoint(limits[1]);
    let loops = crate::brep::normalize_straight_spline_loops(face.loops.clone());
    for wire in &loops {
        for edge in &wire.edges {
            let a = frame.axial(edge.start_mm);
            let b = frame.axial(edge.end_mm);
            let range = edge_extent(edge, frame.origin, frame.axis)?;
            if !overlaps_open(range, limits) {
                continue;
            }
            let generator = matches!(edge.support, CurveSupport::Line(line)
                if normalize(line.direction, DIRECTION).is_some_and(|axis| norm(cross(axis, frame.axis)) <= DIRECTION))
                && valid_line(edge, frame.tolerance_mm)
                && a.min(b) <= limits[0] + IDENTITY_MM
                && a.max(b) >= limits[1] - IDENTITY_MM
                && a.min(b) < level
                && level < a.max(b);
            if !generator {
                blockers.push(edge_extent(edge, frame.origin, tangent)?);
                continue;
            }
            if [edge.start_mm, edge.end_mm]
                .into_iter()
                .any(|point| dot(sub(point, plane.origin_mm), normal).abs() > frame.tolerance_mm)
            {
                return None;
            }
            // The section tangent already uses the physical outward
            // normal. FACE_BOUND orientation alone determines the
            // physical edge traversal; composing the surface sense
            // again reverses intervals on reversed carriers.
            let entry = if wire.orientation { b < a } else { a < b };
            hits.push(Hit {
                order: dot(sub(edge.start_mm, frame.origin), tangent),
                edge: edge.edge_id,
                point: frame.project(edge.start_mm),
                entry,
            });
        }
    }
    hits.sort_by(|a, b| a.order.total_cmp(&b.order));
    let mut segments = BTreeMap::new();
    for adjacent in hits.windows(2) {
        let [a, b] = [&adjacent[0], &adjacent[1]];
        if !a.entry
            || b.entry
            || b.order - a.order <= IDENTITY_MM
            || blockers
                .iter()
                .any(|&range| overlaps_open(range, [a.order, b.order]))
        {
            continue;
        }
        let curve = RecoveredProfileCurve::Line {
            source_edge_ids: vec![a.edge, b.edge],
            start_mm: a.point,
            end_mm: b.point,
        };
        if segments.insert(a.edge, (b.edge, curve)).is_some() {
            return None;
        }
    }
    Some(segments)
}

fn segments(face: &ReducedFace, frame: Frame, limits: [f64; 2]) -> Option<Segments> {
    if matches!(face.surface, SurfaceSupport::Plane(_)) {
        return plane_segments(face, frame, limits);
    }
    let (support, outward) = face.oriented_cylinder(frame.tolerance_mm.min(IDENTITY_MM))?;
    let mut analytic = face.clone();
    analytic.loops = crate::brep::normalize_straight_spline_loops(analytic.loops);
    analytic.surface = SurfaceSupport::Cylinder(support);
    analytic.surface_forward = outward == support.chart_outward;
    for edge in analytic.loops.iter_mut().flat_map(|wire| &mut wire.edges) {
        if matches!(edge.support, CurveSupport::BSpline(_)) {
            let a = dot(sub(edge.start_mm, support.axis_origin_mm), support.axis);
            let b = dot(sub(edge.end_mm, support.axis_origin_mm), support.axis);
            if (a - b).abs() <= frame.tolerance_mm {
                let center_mm = crate::math3::add(support.axis_origin_mm, mul(support.axis, a));
                let x_direction = normalize(sub(edge.start_mm, center_mm), DIRECTION)?;
                let expected = crate::brep::CircleSupport {
                    center_mm,
                    normal: support.axis,
                    radius_mm: support.radius_mm,
                    x_direction,
                };
                *edge = crate::circular_edges::normalize_circular_edge(
                    edge,
                    Some(expected),
                    frame.tolerance_mm,
                )?;
            }
        }
    }
    let trim = circular::CylinderTrim::new(&analytic, frame).or_else(|| {
        #[cfg(test)]
        eprintln!(
            "LOCAL invalid cylinder face={} support={:?}, edges={:?}",
            face.id, face.surface, face.loops
        );
        None
    })?;
    let mut graph = SliceGraph::default();
    trim.add_slice(&mut graph, limits[0].midpoint(limits[1]))?;
    // The local trace enters and leaves through actual finite generators.
    // A standalone periodic ring is not connected to either seed skin.
    if !graph.closed.is_empty() {
        return None;
    }
    Some(graph.next)
}

fn local_profiles(
    incidence: &FaceIncidence<'_>,
    seeds: [u64; 2],
    frame: Frame,
    limits: [f64; 2],
) -> Option<Vec<Profile2d>> {
    let mut cache = BTreeMap::<u64, Segments>::new();
    let mut starts = Vec::new();
    for id in seeds {
        let map = plane_segments(incidence.face(id)?, frame, limits)?;
        #[cfg(test)]
        eprintln!("LOCAL seed={id} limits={limits:?} segments={map:?}");
        starts.extend(map.keys().map(|&edge| (id, edge)));
        cache.insert(id, map);
    }
    if starts.is_empty() {
        return None;
    }
    let mut visited = BTreeSet::new();
    let mut rings = Vec::new();
    for start in starts {
        if visited.contains(&start) {
            continue;
        }
        let mut current = start;
        let mut ring = Vec::new();
        loop {
            if !visited.insert(current) {
                return None;
            }
            let (face, edge) = current;
            if let std::collections::btree_map::Entry::Vacant(entry) = cache.entry(face) {
                entry.insert(segments(incidence.face(face)?, frame, limits)?);
            }
            let (end, curve) = cache.get(&face)?.get(&edge).or_else(|| {
                #[cfg(test)]
                eprintln!("LOCAL missing segment face={face} edge={edge}; available={:?}; face geometry={:?}", cache.get(&face), incidence.face(face));
                None
            })?;
            if let Some(previous) = ring.last()
                && super::distance2(
                    RecoveredProfileCurve::end_point(previous)?,
                    curve.start_point()?,
                ) > IDENTITY_MM
            {
                return None;
            }
            ring.push(curve.clone());
            current = (incidence.neighbor(face, *end)?.id, *end);
            if current == start {
                break;
            }
        }
        if super::distance2(ring.last()?.end_point()?, ring.first()?.start_point()?) > IDENTITY_MM {
            return None;
        }
        rings.push(ring);
    }
    #[cfg(test)]
    eprintln!("LOCAL rings={rings:?}");
    section_profiles(&rings)
}

fn same_sections(a: &[Profile2d], b: &[Profile2d]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(a, b)| ruled::same_profiles(a, b))
}

pub(in crate::cad_recovery) fn propose_local_patch(
    solid: &ReducedSolid,
    pair: &SheetPlanePair,
    interfaces: &BTreeMap<u64, PlaneSupport>,
) -> Result<Option<(CadModel, NodeId)>> {
    let ids = [pair.negative_face_id, pair.positive_face_id];
    let Some(axis) = interfaces
        .values()
        .next()
        .and_then(|plane| canonical_unit_direction(plane.normal, DIRECTION))
    else {
        return Ok(None);
    };
    if interfaces
        .values()
        .any(|plane| norm(cross(plane.normal, axis)) > DIRECTION)
        || dot(pair.normal, axis).abs() > DIRECTION
    {
        return Ok(None);
    }
    let Some(faces) = ids
        .map(|id| solid.face(id))
        .into_iter()
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    let Some(origin) = faces[0].loop_edges().next().map(|edge| edge.start_mm) else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(origin, axis, solid.recovery_tolerance_mm()) else {
        return Ok(None);
    };
    let Some([low, high]) = faces.iter().flat_map(|face| face.loop_edges()).try_fold(
        [f64::INFINITY, f64::NEG_INFINITY],
        |[lo, hi], edge| {
            let [a, b] = edge_extent(edge, origin, axis)?;
            Some([lo.min(a), hi.max(b)])
        },
    ) else {
        return Ok(None);
    };
    if high - low <= 2. * IDENTITY_MM
        || interfaces.values().any(|plane| {
            let level = frame.axial(plane.origin_mm);
            (level - low).abs().min((level - high).abs()) > frame.tolerance_mm
        })
    {
        return Ok(None);
    }
    let mut levels = vec![low, high];
    levels.extend(
        solid
            .faces()
            .flat_map(ReducedFace::loop_edges)
            .flat_map(|edge| [frame.axial(edge.start_mm), frame.axial(edge.end_mm)])
            .filter(|&level| level > low + IDENTITY_MM && level < high - IDENTITY_MM),
    );
    levels.sort_by(f64::total_cmp);
    levels.dedup_by(|a, b| (*a - *b).abs() <= IDENTITY_MM);
    #[cfg(test)]
    eprintln!("LOCAL frame axis={axis:?}, seeds={ids:?}, levels={levels:?}");
    let incidence = FaceIncidence::new(solid);
    let mut spans: Vec<(f64, f64, Vec<Profile2d>)> = Vec::new();
    for bounds in levels.windows(2) {
        let [a, b] = [bounds[0], bounds[1]];
        if b - a <= 2. * IDENTITY_MM {
            return Ok(None);
        }
        let Some(profiles) = local_profiles(&incidence, ids, frame, [a, b]) else {
            return Ok(None);
        };
        if let Some((_, end, previous)) = spans.last_mut()
            && same_sections(previous, &profiles)
        {
            *end = b;
        } else {
            spans.push((a, b, profiles));
        }
    }
    let mut model = CadModel::new();
    let mut children = Vec::new();
    for (a, b, profiles) in spans {
        for profile in profiles {
            children.push(extrusion_node(&mut model, frame, a, b, profile));
        }
    }
    if children.is_empty() {
        return Ok(None);
    }
    let root = add_bounded_union_tree(&mut model, children);
    model.add_root(root)?;
    model.validate()?;
    Ok(Some((model, root)))
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        cad_ir::{BooleanOp, CadNode, Curve2d, Primitive, ProfileLoop, RigidTransform},
        cad_kernel::{CadKernel, monstertruck::MonstertruckKernel},
        cad_recovery::{SourceRecovery, solid::local_frame_transform},
        kernel_source_load::{SourceScope, SourceStepLoadInspector},
        kernel_topology::SourceTopologyEditor,
    };

    #[test]
    fn local_prismatic_terminal_recovers_raised_round_and_offset_recess() -> Result<()> {
        // Independent source: a single extruded rounded outline with an
        // underside rectangular pocket. The paired skins do not bound all
        // material, and the pocket introduces an internal axial station.
        let line = |start_mm, end_mm| Curve2d::Line { start_mm, end_mm };
        let mut original = CadModel::new();
        let body = original.add_node(CadNode::Extrude {
            profile: Profile2d {
                loops: vec![ProfileLoop {
                    curves: vec![
                        line([0., 0.], [4., 0.]),
                        line([4., 0.], [4., 0.3]),
                        line([4., 0.3], [3., 0.3]),
                        Curve2d::CircleArc {
                            center_mm: [2.7, 0.3],
                            radius_mm: 0.3,
                            start_angle_rad: 0.,
                            end_angle_rad: std::f64::consts::FRAC_PI_2,
                        },
                        line([2.7, 0.6], [0., 0.6]),
                        line([0., 0.6], [0., 0.]),
                    ],
                }],
            },
            vector_mm: [0., 0., 1.],
        });
        let body = original.add_node(CadNode::Transform {
            child: body,
            transform: local_frame_transform(
                [0., 1., 0.],
                [1., 0., 0.],
                [0., 0., 1.],
                [0., -1., 0.],
            ),
        });
        let recess = original.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [2.5, 0.6, 0.32],
        }));
        let recess = original.add_node(CadNode::Transform {
            child: recess,
            transform: RigidTransform::translation_mm([-1., -0.2, -0.2]),
        });
        let root = original.add_node(CadNode::Boolean {
            op: BooleanOp::Difference,
            children: vec![body, recess],
        });
        original.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&original, root)?;
        assert!(kernel.summarize(&evaluated).is_single_solid());
        let bytes = kernel.to_step(&evaluated)?;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes.as_bytes())?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one terminal");
        };
        let entities = &document.as_ref().data[loaded.source.data_section].entities;
        let index = crate::step_graph::build_index(entities);
        let source = SourceRecovery::from_physical(loaded.source.id, entities, &index, &kernel)
            .ok_or_else(|| anyhow::anyhow!("source terminal lacks original proof"))?;
        let mut edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        kernel.normalize_edited_source(&mut edited)?;
        let native = kernel.edited_source_reduced_brep(&edited)?;
        for solid in [
            source
                .reduced_solid()
                .ok_or_else(|| anyhow::anyhow!("source reduction unavailable"))?,
            &native,
        ] {
            let skin = |z: f64| {
                solid.faces().filter(|face| {
                matches!(face.surface, SurfaceSupport::Plane(plane)
                    if plane.normal[2].abs() > 1. - DIRECTION && (plane.origin_mm[2] - z).abs() <= IDENTITY_MM)
            }).max_by_key(|face| face.loop_edges().count())
            };
            let low = skin(0.).ok_or_else(|| anyhow::anyhow!("missing low skin"))?;
            let high = skin(0.3).ok_or_else(|| anyhow::anyhow!("missing high skin"))?;
            let pair = SheetPlanePair {
                negative_face_id: low.id,
                positive_face_id: high.id,
                normal: [0., 0., 1.],
                mid_offset_mm: 0.15,
                separation_mm: 0.3,
                projected_overlap_ratio: 1.,
            };
            let edge = low
                .loop_edges()
                .find(|edge| {
                    (edge.start_mm[1] - 1.).abs() <= IDENTITY_MM
                        && (edge.end_mm[1] - 1.).abs() <= IDENTITY_MM
                })
                .ok_or_else(|| anyhow::anyhow!("missing transverse end edge"))?;
            let interfaces = BTreeMap::from([(
                edge.edge_id,
                PlaneSupport {
                    origin_mm: [0., 1., 0.],
                    normal: [0., 1., 0.],
                    max_residual_mm: 0.,
                },
            )]);
            let (model, root) = propose_local_patch(solid, &pair, &interfaces)?
                .ok_or_else(|| anyhow::anyhow!("missing local prismatic terminal"))?;
            let rebuilt = kernel.evaluate(&model, root)?;
            anyhow::ensure!(
                source.matches_evaluated_boundary(&rebuilt)?,
                "terminal section changed original material"
            );
        }
        Ok(())
    }
}
