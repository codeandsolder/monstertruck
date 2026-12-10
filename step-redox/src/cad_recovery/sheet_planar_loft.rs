//! Recover a local planar sheet volume using paired finite skin loops.
//! The corresponding side carriers determine the ruled wall slots,
//! including artificial seam closures at adjoining sheet patches.
//! Unlike halfspace intersection, this construction preserves re-entrant
//! outlines and holes. The complete original boundary is still the oracle.

use super::{
    bounded_clips::basis,
    solid::{local_frame_transform, recovered_profile_curve_to_ir},
    source_incidence::FaceIncidence,
};
use crate::{
    brep::{CylinderSupport, PlaneSupport, SurfaceSupport},
    cad_ir::{CadModel, CadNode, LoftSection, NodeId, Profile2d, ProfileLoop},
    formed_sheet::SheetPlanePair,
    math2::distance,
    math3::{cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
    profile_curves::RecoveredProfileCurve,
    reduced_brep::{ReducedFace, ReducedSolid},
    solid_extrusions::{
        recovered_profile_curve, signed_area_curves, unlabelled_planar_outer_bound,
    },
};
use anyhow::Result;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::collections::BTreeMap;

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

#[derive(Clone, Copy)]
enum Wall {
    Plane(PlaneSupport, bool),
    Cylinder(CylinderSupport, bool),
}

impl Wall {
    fn same(self, other: Self, tolerance: f64) -> bool {
        match (self, other) {
            (Self::Plane(a, af), Self::Plane(b, bf)) => {
                let (Some(a_normal), Some(b_normal)) = (
                    normalize(mul(a.normal, if af { 1. } else { -1. }), DIRECTION),
                    normalize(mul(b.normal, if bf { 1. } else { -1. }), DIRECTION),
                ) else {
                    return false;
                };
                norm(sub(a_normal, b_normal)) <= DIRECTION
                    && dot(sub(a.origin_mm, b.origin_mm), a_normal).abs() <= tolerance
            }
            (Self::Cylinder(a, af), Self::Cylinder(b, bf)) => {
                af == bf
                    && (a.radius_mm - b.radius_mm).abs() <= tolerance
                    && norm(cross(a.axis, b.axis)) <= DIRECTION
                    && norm(cross(sub(a.axis_origin_mm, b.axis_origin_mm), a.axis)) <= tolerance
            }
            _ => false,
        }
    }
}

struct Slot {
    wall: Wall,
    curve: RecoveredProfileCurve,
}

struct Ring {
    outer: bool,
    slots: Vec<Slot>,
}

#[derive(Clone, Copy)]
struct Frame {
    origin: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
}

fn physical_normal(face: &ReducedFace) -> Option<[f64; 3]> {
    let SurfaceSupport::Plane(plane) = face.surface else {
        return None;
    };
    normalize(
        mul(plane.normal, if face.surface_forward { 1. } else { -1. }),
        DIRECTION,
    )
}

fn merge_line_slots(first: &mut Slot, second: &Slot, tolerance: f64) -> bool {
    if !first.wall.same(second.wall, tolerance) {
        return false;
    }
    let (
        RecoveredProfileCurve::Line {
            source_edge_ids,
            start_mm: a,
            end_mm: b,
        },
        RecoveredProfileCurve::Line {
            source_edge_ids: other_ids,
            start_mm: c,
            end_mm: d,
        },
    ) = (&mut first.curve, &second.curve)
    else {
        return false;
    };
    if distance(*b, *c) > tolerance {
        return false;
    }
    let u = [b[0] - a[0], b[1] - a[1]];
    let v = [d[0] - c[0], d[1] - c[1]];
    let product = u[0].hypot(u[1]) * v[0].hypot(v[1]);
    if product <= LENGTH * LENGTH
        || u[0].mul_add(v[1], -u[1] * v[0]).abs() > DIRECTION * product
        || u[0].mul_add(v[0], u[1] * v[1]) <= 0.
    {
        return false;
    }
    *b = *d;
    source_edge_ids.extend(other_ids);
    true
}

fn simplify_slots(slots: Vec<Slot>, tolerance: f64) -> Option<Vec<Slot>> {
    let mut out: Vec<Slot> = Vec::new();
    for slot in slots {
        if out
            .last_mut()
            .is_some_and(|last| merge_line_slots(last, &slot, tolerance))
        {
            continue;
        }
        out.push(slot);
    }
    if out.len() > 1 {
        let mut last = out.pop()?;
        if merge_line_slots(&mut last, &out[0], tolerance) {
            out[0] = last;
        } else {
            out.push(last);
        }
    }
    (!out.is_empty()).then_some(out)
}

fn wall(
    graph: &FaceIncidence<'_>,
    face: u64,
    edge: u64,
    interfaces: &BTreeMap<u64, PlaneSupport>,
    tolerance: f64,
) -> Option<Wall> {
    if let Some(plane) = interfaces.get(&edge) {
        return Some(Wall::Plane(*plane, true));
    }
    let neighbor = graph.neighbor(face, edge)?;
    if let SurfaceSupport::Plane(plane) = neighbor.surface {
        return Some(Wall::Plane(plane, neighbor.surface_forward));
    }
    let (cylinder, outward) = neighbor.oriented_cylinder(tolerance.min(LENGTH))?;
    Some(Wall::Cylinder(cylinder, outward))
}

fn rings(
    face: &ReducedFace,
    graph: &FaceIncidence<'_>,
    frame: Frame,
    interfaces: &BTreeMap<u64, PlaneSupport>,
    tolerance: f64,
) -> Option<Vec<Ring>> {
    let outward = physical_normal(face)?;
    let forward = dot(outward, frame.z) > 0.;
    let outer = if face.loops.len() == 1 {
        face.loops[0].bound_id
    } else {
        unlabelled_planar_outer_bound(face, tolerance)?
    };
    let loops = crate::brep::normalize_straight_spline_loops(face.loops.clone());
    let mut rings = loops
        .iter()
        .map(|wire| {
            let outer = wire.bound_id == outer;
            let mut slots = wire
                .edges
                .iter()
                .map(|edge| {
                    let curve = recovered_profile_curve(
                        edge,
                        frame.origin,
                        frame.x,
                        frame.y,
                        frame.z,
                        tolerance,
                    )?;
                    Some(Slot {
                        wall: wall(graph, face.id, edge.edge_id, interfaces, tolerance)?,
                        curve,
                    })
                })
                .collect::<Option<Vec<_>>>()?;
            // Raw loop traversal composed with the bound flag is the actual
            // material boundary. View both sections along the same +z axis.
            if wire.orientation != forward {
                slots.reverse();
                for slot in &mut slots {
                    slot.curve = slot.curve.reversed();
                }
            }
            let curves = slots
                .iter()
                .map(|slot| slot.curve.clone())
                .collect::<Vec<_>>();
            if !curves.iter().any(RecoveredProfileCurve::is_spline) {
                let area = signed_area_curves(&curves);
                if area.abs() <= LENGTH * LENGTH || (area > 0.) != outer {
                    return None;
                }
            }
            let slots = simplify_slots(slots, tolerance)?;
            Some(Ring { outer, slots })
        })
        .collect::<Option<Vec<_>>>()?;
    rings.sort_by_key(|ring| !ring.outer);
    Some(rings)
}

fn offset(first: &Ring, second: &Ring, tolerance: f64) -> Option<usize> {
    let n = first.slots.len();
    if first.outer != second.outer || n == 0 || n != second.slots.len() {
        return None;
    }
    let mut candidates = (0..n).filter(|&offset| {
        first.slots.iter().enumerate().all(|(i, a)| {
            let b = &second.slots[(i + offset) % n];
            a.wall.same(b.wall, tolerance)
                && std::mem::discriminant(&a.curve) == std::mem::discriminant(&b.curve)
        })
    });
    let candidate = candidates.next()?;
    candidates.next().is_none().then_some(candidate)
}

fn align(first: &[Ring], second: Vec<Ring>, tolerance: f64) -> Option<Vec<Ring>> {
    let mut unused = second.into_iter().map(Some).collect::<Vec<_>>();
    let mut aligned = Vec::with_capacity(first.len());
    for a in first {
        let mut matches = unused
            .iter()
            .enumerate()
            .filter_map(|(i, b)| Some((i, offset(a, b.as_ref()?, tolerance)?)));
        let (i, offset) = matches.next()?;
        if matches.next().is_some() {
            return None;
        }
        let mut b = unused[i].take()?;
        b.slots.rotate_left(offset);
        aligned.push(b);
    }
    unused.iter().all(Option::is_none).then_some(aligned)
}

fn profile(rings: &[Ring]) -> Profile2d {
    Profile2d {
        loops: rings
            .iter()
            .map(|ring| ProfileLoop {
                curves: ring
                    .slots
                    .iter()
                    .map(|slot| recovered_profile_curve_to_ir(&slot.curve))
                    .collect(),
            })
            .collect(),
    }
}

pub(super) fn propose(
    solid: &ReducedSolid,
    pair: &SheetPlanePair,
    interfaces: &BTreeMap<u64, PlaneSupport>,
) -> Result<Option<(CadModel, NodeId)>> {
    let Some(low) = solid.face(pair.negative_face_id) else {
        return Ok(None);
    };
    let Some(high) = solid.face(pair.positive_face_id) else {
        return Ok(None);
    };
    let Some(z) = normalize(pair.normal, DIRECTION) else {
        return Ok(None);
    };
    let Some((x, y)) = basis(z) else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (physical_normal(low), physical_normal(high)) else {
        return Ok(None);
    };
    if dot(a, z) > -1. + DIRECTION || dot(b, z) < 1. - DIRECTION {
        return Ok(None);
    }
    let Some(origin) = low.loop_edges().next().map(|edge| edge.start_mm) else {
        return Ok(None);
    };
    let Some(top) = high.loop_edges().next().map(|edge| edge.start_mm) else {
        return Ok(None);
    };
    let height = dot(sub(top, origin), z);
    if !height.is_finite() || height <= LENGTH {
        return Ok(None);
    }
    let frame = Frame { origin, x, y, z };
    let high_frame = Frame {
        origin: crate::math3::add(origin, mul(z, height)),
        ..frame
    };
    let graph = FaceIncidence::new(solid);
    let tolerance = solid.recovery_tolerance_mm();
    let (Some(first), Some(second)) = (
        rings(low, &graph, frame, interfaces, tolerance),
        rings(high, &graph, high_frame, interfaces, tolerance),
    ) else {
        return Ok(None);
    };
    let Some(second) = align(&first, second, tolerance.min(LENGTH)) else {
        return Ok(None);
    };
    let mut model = CadModel::new();
    let root = model.add_node(CadNode::Loft {
        sections: [(&first, frame), (&second, high_frame)]
            .into_iter()
            .map(|(rings, frame)| LoftSection {
                profile: profile(rings),
                transform: local_frame_transform(frame.origin, frame.x, frame.y, frame.z),
            })
            .collect(),
    });
    model.add_root(root)?;
    model.validate()?;
    Ok(Some((model, root)))
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        cad_ir::{BooleanOp, Primitive},
        cad_kernel::{CadKernel, monstertruck::MonstertruckKernel},
        cad_recovery::SourceRecovery,
        kernel_source_load::{SourceScope, SourceStepLoadInspector},
        kernel_topology::SourceTopologyEditor,
    };

    #[test]
    fn tapered_interior_opening_preserves_the_surrounding_planar_sheet() -> Result<()> {
        // Independent source: subtract a sloping rectangular punch from a
        // constant-thickness panel. Its hole's sidewalls are oblique, while
        // surrounding panel material lies on both sides of their planes.
        let mut original = CadModel::new();
        let panel = original.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [6., 5., 0.4],
        }));
        let cutter = original.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![[1., -1.], [4., -1.], [3., 1.], [2., 1.]])?,
            vector_mm: [0., 0., 3.],
        });
        let cutter = original.add_node(CadNode::Transform {
            child: cutter,
            transform: local_frame_transform(
                [0., 4., 0.],
                [1., 0., 0.],
                [0., 0., 1.],
                [0., -1., 0.],
            ),
        });
        let root = original.add_node(CadNode::Boolean {
            op: BooleanOp::Difference,
            children: vec![panel, cutter],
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
            anyhow::bail!("expected one panel");
        };
        let entities = &document.as_ref().data[loaded.source.data_section].entities;
        let index = crate::step_graph::build_index(entities);
        let source = SourceRecovery::from_physical(loaded.source.id, entities, &index, &kernel)
            .ok_or_else(|| anyhow::anyhow!("source panel lacks original proof"))?;
        let edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        let native = kernel.edited_source_reduced_brep(&edited)?;
        for solid in [
            source
                .reduced_solid()
                .ok_or_else(|| anyhow::anyhow!("source reduction unavailable"))?,
            &native,
        ] {
            let mut caps = solid
                .faces()
                .filter(|face| face.loops.len() == 2)
                .collect::<Vec<_>>();
            caps.sort_by(|a, b| {
                let z = |face: &ReducedFace| {
                    face.loop_edges()
                        .next()
                        .map_or(f64::NAN, |edge| edge.start_mm[2])
                };
                z(a).total_cmp(&z(b))
            });
            let [low, high] = caps.as_slice() else {
                anyhow::bail!("expected paired panel skins");
            };
            let pair = SheetPlanePair {
                negative_face_id: low.id,
                positive_face_id: high.id,
                normal: [0., 0., 1.],
                mid_offset_mm: 0.2,
                separation_mm: 0.4,
                projected_overlap_ratio: 1.,
            };
            let (model, root) = propose(solid, &pair, &BTreeMap::new())?
                .ok_or_else(|| anyhow::anyhow!("missing carrier-corresponded holed panel loft"))?;
            let CadNode::Loft { sections } = model.node(root)? else {
                anyhow::bail!("expected editable loft");
            };
            assert!(
                sections
                    .iter()
                    .all(|section| section.profile.loops.len() == 2)
            );
            let rebuilt = kernel.evaluate(&model, root)?;
            anyhow::ensure!(
                source.matches_evaluated_boundary(&rebuilt)?,
                "rebuilt panel lost valid material around opening"
            );
        }
        Ok(())
    }
}
