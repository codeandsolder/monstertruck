//! Reconstruct a constant extrusion host with material changes at witnessed
//! transverse stations.  Unlike a slab union, this preserves continuous
//! analytic side faces across station boundaries.
use super::{
    DIRECTION, Frame, IDENTITY_MM, continuity::same_region, extrusion_node, section_profiles,
};
use crate::brep::SurfaceSupport;
use crate::cad_ir::{BooleanOp, CadModel, CadNode, NodeId, Profile2d};
use crate::math3::{cross, dot, norm, normalize};
use crate::profile_curves::RecoveredProfileCurve;
use crate::reduced_brep::ReducedSolid;
use crate::solid_extrusions::source_cap_loops_in_frame;
use anyhow::Result;

#[derive(Clone)]
struct Event {
    face_id: u64,
    station_index: usize,
    removes: bool,
    loops: Vec<Vec<RecoveredProfileCurve>>,
}

fn events(solid: &ReducedSolid, frame: Frame, levels: &[f64]) -> Option<Vec<Event>> {
    let mut events = Vec::new();
    for face in solid.faces() {
        let SurfaceSupport::Plane(plane) = face.surface else {
            continue;
        };
        let normal = normalize(plane.normal, DIRECTION)?;
        if norm(cross(normal, frame.axis)) > DIRECTION {
            continue;
        }
        let at = frame.axial(plane.origin_mm);
        let station_index = levels
            .iter()
            .position(|level| (at - level).abs() <= IDENTITY_MM)?;
        if station_index == 0 || station_index + 1 == levels.len() {
            continue;
        }
        let removes = (dot(normal, frame.axis) > 0.0) == face.surface_forward;
        let loops = source_cap_loops_in_frame(
            face,
            frame.origin,
            [frame.x, frame.y, frame.axis],
            solid.recovery_tolerance_mm(),
        )?;
        events.push(Event {
            face_id: face.id,
            station_index,
            removes,
            loops,
        });
    }
    events.sort_by_key(|event| (event.station_index, event.face_id));
    (!events.is_empty()).then_some(events)
}

/// Every interior transverse face is a signed occupancy change. Extrude the
/// initial material section for the entire axial span, then replay those
/// changes. Opposite matching faces at adjacent stations form a single
/// bounded change rather than a remove-and-restore pair of suffix operations.
/// Final source-boundary equality is independently checked by the caller.
pub(super) fn model(
    solid: &ReducedSolid,
    frame: Frame,
    levels: &[f64],
    initial: &[Profile2d],
) -> Result<Option<(CadModel, NodeId)>> {
    let Some(events) = events(solid, frame, levels) else {
        return Ok(None);
    };
    let mut model = CadModel::new();
    let mut roots = Vec::new();
    let [first, .., last] = levels else {
        return Ok(None);
    };
    let (first, last) = (*first, *last);
    for profile in initial {
        roots.push(extrusion_node(
            &mut model,
            frame,
            first,
            last,
            profile.clone(),
        ));
    }
    if roots.is_empty() {
        return Ok(None);
    }
    let mut root = super::add_bounded_union_tree(&mut model, roots);
    let mut consumed = vec![false; events.len()];
    for (i, event) in events.iter().enumerate() {
        if consumed[i] {
            continue;
        }
        let matches = events
            .iter()
            .enumerate()
            .skip(i + 1)
            .filter(|(j, other)| {
                !consumed[*j]
                    && other.station_index == event.station_index + 1
                    && event.removes != other.removes
                    && same_region(&event.loops, &other.loops)
            })
            .map(|(j, _)| j)
            .collect::<Vec<_>>();
        let end = if let [j] = matches.as_slice() {
            // The inverse event at the next station is paired only if no
            // competing event claims that same region. Same-station faces
            // are disjoint material patches of the original boundary.
            let inverse = &events[*j];
            if events[..*j]
                .iter()
                .enumerate()
                .filter(|(k, other)| {
                    !consumed[*k]
                        && other.station_index == event.station_index
                        && other.removes != inverse.removes
                        && same_region(&other.loops, &inverse.loops)
                })
                .count()
                == 1
            {
                consumed[*j] = true;
                levels[inverse.station_index]
            } else {
                last
            }
        } else {
            last
        };
        let Some(profiles) = section_profiles(&event.loops) else {
            return Ok(None);
        };
        for profile in profiles {
            let change =
                extrusion_node(&mut model, frame, levels[event.station_index], end, profile);
            root = model.add_node(CadNode::Boolean {
                op: if event.removes {
                    BooleanOp::Difference
                } else {
                    BooleanOp::Union
                },
                children: vec![root, change],
            });
        }
    }
    model.add_root(root)?;
    model.validate()?;
    Ok(Some((model, root)))
}
