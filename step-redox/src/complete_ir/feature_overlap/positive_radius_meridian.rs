//! Local certificate for a complete oriented revolution with a literal
//! spindle-torus trim entirely on the positive-radius meridian branch.
//! The general torus boundary matcher deliberately remains ring-only.

use crate::{
    brep::{CircleSupport, CurveSupport, OrientedEdgeUse, SurfaceSupport},
    cad_kernel::CadKernel,
    cad_recovery::{CadFragment, CadFragmentSource},
    circular_edges::{certify_circular_ring, circle_angle_3d, circle_edge_sweep},
    math3::{add, cross, dot, mul, norm, normalize, sub},
    profile_curves::RecoveredProfileCurve,
    reduced_brep::{ReducedFace, ReducedSolid},
    solid_revolutions::{RecoveredSolidRevolution, detect_solid_revolution_from_reduced},
};
use monstertruck_core::{scalar::angle_on_arc, tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES};
use monstertruck_io::step::load::units::SourceLengthUnits;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::{PI, TAU};
use step_p21::ast::EntityInstance;

const EPS: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm;
const DIR: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.source_brep_direction;

fn same_point(a: [f64; 2], b: [f64; 2]) -> bool { (a[0] - b[0]).hypot(a[1] - b[1]) <= EPS }

fn coordinates(rev: &RecoveredSolidRevolution, point: [f64; 3]) -> [f64; 2] {
    let v = sub(point, rev.axis_origin_mm);
    let z = dot(v, rev.axis_direction);
    [norm(sub(v, mul(rev.axis_direction, z))), z]
}

fn radial_vector(rev: &RecoveredSolidRevolution, point: [f64; 3]) -> [f64; 3] {
    let v = sub(point, rev.axis_origin_mm);
    sub(v, mul(rev.axis_direction, dot(v, rev.axis_direction)))
}

fn parallel(a: [f64; 3], b: [f64; 3]) -> bool { norm(cross(a, b)) <= DIR }

fn oriented_closed_shell(solid: &ReducedSolid) -> Option<()> {
    solid.validate_closed_topology()?;
    let mut uses = BTreeMap::<u64, Vec<bool>>::new();
    let mut oriented = BTreeSet::new();
    for face in solid.faces() {
        for ring in &face.loops {
            for edge in &ring.edges {
                if !oriented.insert(edge.oriented_edge_id) {
                    return None;
                }
                uses.entry(edge.edge_id)
                    .or_default()
                    .push((edge.parameter_forward == edge.curve_same_sense) == ring.orientation);
            }
        }
    }
    uses.values()
        .all(|v| matches!(v.as_slice(),[a,b] if a!=b))
        .then_some(())
}

// Identify a unique meridian segment on the actual support, and compare
// its canonical outward side with the authored face normal. The positive
// area meridian has material to the left of every directed segment.
fn face_curve(face: &ReducedFace, rev: &RecoveredSolidRevolution) -> Option<usize> {
    let mut candidates = rev
        .profile_curves
        .iter()
        .enumerate()
        .filter_map(|(index, c)| {
            let outward = match (&face.surface, c) {
                (
                    SurfaceSupport::Plane(plane),
                    RecoveredProfileCurve::Line {
                        start_mm: a,
                        end_mm: b,
                        ..
                    },
                ) if parallel(plane.normal, rev.axis_direction) && plane.max_residual_mm <= EPS => {
                    let t = coordinates(rev, plane.origin_mm)[1];
                    if (a[1] - t).abs() > EPS
                        || (b[1] - t).abs() > EPS
                        || (b[0] - a[0]).abs() <= EPS
                    {
                        return None;
                    }
                    (face.surface_forward == (dot(plane.normal, rev.axis_direction) > 0.))
                        == (b[0] < a[0])
                }
                (
                    SurfaceSupport::Cylinder(cylinder),
                    RecoveredProfileCurve::Line {
                        start_mm: a,
                        end_mm: b,
                        ..
                    },
                ) if parallel(cylinder.axis, rev.axis_direction)
                    && coordinates(rev, cylinder.axis_origin_mm)[0] <= EPS =>
                {
                    if (a[0] - cylinder.radius_mm).abs() > EPS
                        || (b[0] - cylinder.radius_mm).abs() > EPS
                        || (b[1] - a[1]).abs() <= EPS
                    {
                        return None;
                    }
                    let chart_matches_face = face.surface_forward == cylinder.chart_outward;
                    chart_matches_face == (b[1] > a[1])
                }
                (
                    SurfaceSupport::Torus(torus),
                    RecoveredProfileCurve::CircleArc {
                        center_mm,
                        radius_mm,
                        start_angle_rad,
                        end_angle_rad,
                        ..
                    },
                ) if parallel(torus.axis, rev.axis_direction)
                    && torus.max_residual_mm <= EPS
                    && coordinates(rev, torus.center_mm)[0] <= EPS =>
                {
                    let center = [torus.major_radius_mm, coordinates(rev, torus.center_mm)[1]];
                    if !same_point(*center_mm, center)
                        || (radius_mm - torus.minor_radius_mm).abs() > EPS
                    {
                        return None;
                    }
                    let min_r = if angle_on_arc(PI, *start_angle_rad, *end_angle_rad, DIR) {
                        center_mm[0] - radius_mm
                    } else {
                        radius_mm
                            .mul_add(start_angle_rad.cos().min(end_angle_rad.cos()), center_mm[0])
                    };
                    let chart_matches_face = face.surface_forward == torus.chart_outward;
                    min_r > EPS && chart_matches_face == (end_angle_rad > start_angle_rad)
                }
                _ => return None,
            };
            Some((index, outward))
        });
    // First establish the unique geometric carrier. A contradictory
    // orientation cannot select another segment of the same carrier.
    let (index, correct) = candidates.next()?;
    (correct && candidates.next().is_none()).then_some(index)
}
fn azimuth(rev: &RecoveredSolidRevolution, point: [f64; 3]) -> Option<f64> {
    let radial = normalize(radial_vector(rev, point), EPS)?;
    let y = cross(rev.axis_direction, rev.radial_direction);
    Some(dot(radial, y).atan2(dot(radial, rev.radial_direction)))
}

fn angle_distance(a: f64, b: f64) -> f64 { ((a - b + PI).rem_euclid(TAU) - PI).abs() }

// Return the directed physical azimuth interval independent of the authored
// circle axes and coedge sense.
fn azimuth_interval(
    rev: &RecoveredSolidRevolution,
    edge: &OrientedEdgeUse,
    circle: CircleSupport,
) -> Option<[f64; 2]> {
    let sweep =
        circle_edge_sweep(edge, circle, EPS)? * dot(circle.normal, rev.axis_direction).signum();
    let start = if sweep > 0. {
        edge.start_mm
    } else {
        edge.end_mm
    };
    Some([azimuth(rev, start)?, sweep.abs()])
}

// An actual circular seam must traverse precisely the selected positive-r
// meridian arc, not the alternative spindle sheet. Check its complete
// directed radial minimum, not only endpoints and a sampled midpoint.
fn seam_matches(
    rev: &RecoveredSolidRevolution,
    edge: &OrientedEdgeUse,
    circle: CircleSupport,
    curve: &RecoveredProfileCurve,
) -> Option<()> {
    let RecoveredProfileCurve::CircleArc {
        center_mm,
        radius_mm,
        start_angle_rad,
        end_angle_rad,
        ..
    } = curve
    else {
        return None;
    };
    if dot(circle.normal, rev.axis_direction).abs() > DIR
        || (circle.radius_mm - radius_mm).abs() > EPS
    {
        return None;
    }
    let radial = normalize(radial_vector(rev, circle.center_mm), EPS)?;
    if dot(radial, circle.normal).abs() > DIR
        || !same_point(coordinates(rev, circle.center_mm), *center_mm)
    {
        return None;
    }
    let signed_coordinates = |p| {
        let v = sub(p, rev.axis_origin_mm);
        [dot(v, radial), dot(v, rev.axis_direction)]
    };
    let (curve_start, curve_end) = (curve.start_point()?, curve.end_point()?);
    let (edge_start, edge_end) = (
        signed_coordinates(edge.start_mm),
        signed_coordinates(edge.end_mm),
    );
    if !(same_point(curve_start, edge_start) && same_point(curve_end, edge_end)
        || same_point(curve_start, edge_end) && same_point(curve_end, edge_start))
    {
        return None;
    }
    let start = circle_angle_3d(edge.start_mm, circle, EPS)?;
    let sweep = circle_edge_sweep(edge, circle, EPS)?;
    if (sweep.abs() - (end_angle_rad - start_angle_rad).abs()).abs() * radius_mm > EPS {
        return None;
    }
    let circle_y = normalize(cross(circle.normal, circle.x_direction), DIR)?;
    let radial_x = dot(circle.x_direction, radial);
    let radial_y = dot(circle_y, radial);
    let phase = radial_y.atan2(radial_x);
    let low = if angle_on_arc(phase + PI, start, start + sweep, DIR) {
        center_mm[0] - radius_mm * radial_x.hypot(radial_y)
    } else {
        edge_start[0].min(edge_end[0])
    };
    if low <= EPS {
        return None;
    }
    let middle = sweep.mul_add(0.5, start);
    let world = add(
        circle.center_mm,
        add(
            mul(circle.x_direction, circle.radius_mm * middle.cos()),
            mul(circle_y, circle.radius_mm * middle.sin()),
        ),
    );
    let midpoint = signed_coordinates(world);
    let angle = (midpoint[1] - center_mm[1]).atan2(midpoint[0] - center_mm[0]);
    angle_on_arc(angle, *start_angle_rad, *end_angle_rad, DIR).then_some(())
}

fn torus_trim(
    face: &ReducedFace,
    rev: &RecoveredSolidRevolution,
    curve: &RecoveredProfileCurve,
) -> Option<()> {
    let [wire] = face.loops.as_slice() else {
        return None;
    };
    let (a, b) = (curve.start_point()?, curve.end_point()?);
    let mut intervals = [None, None];
    let mut seams = 0;
    for edge in &wire.edges {
        let CurveSupport::Circle(circle) = edge.support else {
            return None;
        };
        if parallel(circle.normal, rev.axis_direction) {
            let [r, z] = coordinates(rev, circle.center_mm);
            if r > EPS {
                return None;
            }
            let point = [circle.radius_mm, z];
            let slot = if same_point(point, a) {
                0
            } else if same_point(point, b) {
                1
            } else {
                return None;
            };
            if intervals[slot].is_some() {
                return None;
            }
            intervals[slot] = Some(azimuth_interval(rev, edge, circle)?);
        } else {
            seam_matches(rev, edge, circle, curve)?;
            seams += 1;
        }
    }
    let [Some(a), Some(b)] = intervals else {
        return None;
    };
    (seams == 2 && angle_distance(a[0], b[0]) <= DIR + EPS && (a[1] - b[1]).abs() <= DIR + EPS)
        .then_some(())
}

fn complete_rings(solid: &ReducedSolid, rev: &RecoveredSolidRevolution) -> Option<()> {
    for curve in &rev.profile_curves {
        let p = curve.start_point()?;
        if p[0] <= EPS {
            continue;
        }
        let mut edges = BTreeMap::new();
        for edge in solid.faces().flat_map(ReducedFace::loop_edges) {
            if let CurveSupport::Circle(circle) = edge.support {
                let [r, z] = coordinates(rev, circle.center_mm);
                if r <= EPS
                    && parallel(circle.normal, rev.axis_direction)
                    && same_point(p, [circle.radius_mm, z])
                {
                    edges.entry(edge.edge_id).or_insert(edge);
                }
            }
        }
        let ring = certify_circular_ring(edges.into_values().collect(), EPS)?;
        if ring.max_curve_deviation_mm > EPS {
            return None;
        }
    }
    Some(())
}

fn certify(
    entities: &[EntityInstance],
    index_map: &HashMap<u64, usize>,
    id: u64,
) -> Option<RecoveredSolidRevolution> {
    let units = SourceLengthUnits::new(entities, index_map);
    let solid = ReducedSolid::from_step(id, entities, index_map, units.model_space(id).ok()?, EPS)?;
    oriented_closed_shell(&solid)?;
    let rev = detect_solid_revolution_from_reduced(&solid)?;
    if rev.max_residual_mm > EPS
        || !solid.faces().any(
            |f| matches!(f.surface,SurfaceSupport::Torus(t) if t.major_radius_mm<t.minor_radius_mm),
        )
    {
        return None;
    }
    // The local fallback covers the exact oriented meridian of a literal
    // positive-radius spindle patch only; no general torus rule is changed.
    let mut used = BTreeSet::new();
    for face in solid.faces() {
        let index = face_curve(face, &rev)?;
        if let SurfaceSupport::Torus(torus) = face.surface {
            if torus.major_radius_mm < torus.minor_radius_mm {
                // The fallback admits only a literal spindle support, not a
                // fitted approximation or a different surface class.
                let surface_id = crate::brep::face_surface(face.id, entities, index_map)?;
                let record = step_p21::graph::indexed_entity(surface_id, entities, index_map)
                    .and_then(step_p21::graph::simple_record)?;
                if record.name != "TOROIDAL_SURFACE" {
                    return None;
                }
            }
            torus_trim(face, &rev, &rev.profile_curves[index])?;
        }
        used.insert(index);
    }
    // The artificial meridian edge on the rotation axis is not a face.
    if rev.profile_curves.iter().enumerate().any(|(i,c)| !used.contains(&i)
        && !matches!(c,RecoveredProfileCurve::Line {start_mm,end_mm,..} if start_mm[0].abs()<=EPS && end_mm[0].abs()<=EPS)) {return None;}
    complete_rings(&solid, &rev)?;
    Some(rev)
}

// The strict certificate uses numerical geometry tolerance, while the
// existing CAD lowering validates the body's declared recovery budget.
// Carry that ordinary source metadata into lowering only after the tighter
// independent certificate; never rerun fitting at the broader budget.
fn lower_certified_meridian(
    mut source: RecoveredSolidRevolution,
    declared_budget_mm: f64,
) -> anyhow::Result<CadFragment> {
    anyhow::ensure!(
        source.max_residual_mm.is_finite()
            && source.max_residual_mm >= 0.0
            && source.max_residual_mm <= EPS,
        "strict spindle meridian residual exceeds numerical geometry tolerance"
    );
    source.source_tolerance_mm = declared_budget_mm;
    crate::cad_recovery::recover_solid_revolution_fragment(&source)
}

/// Source-local exact constructive proof. A proved oriented complete
/// positive-radius meridian defines the occupied revolved solid. Require
/// the actual recovered tool to be exactly its direct CAD lowering; do
/// not fit or coerce an unsupported evaluated surface representation.
/// Native evaluation must still produce a valid nonempty single solid,
/// and the caller independently qualifies both net Boolean remainders.
pub(super) fn proves<K: CadKernel>(
    kernel: &K,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    tool: &CadFragment,
    interface_plane: Option<super::host_order::InterfacePlane>,
) -> anyhow::Result<(bool, bool)> {
    let CadFragmentSource::SolidRevolution { solid_id, .. } = tool.source else {
        return Ok((false, false));
    };
    let Some(source) = certify(entities, index, solid_id) else {
        return Ok((false, false));
    };
    let outside = interface_plane.is_some_and(|plane| plane.meridian_outside(&source));
    let units = SourceLengthUnits::new(entities, index);
    let direct = lower_certified_meridian(
        source,
        crate::source_accuracy::recovery_tolerance_for_units(&units, solid_id),
    )?;
    if direct.model.nodes != tool.model.nodes
        || direct.root != tool.root
        || direct.model.roots != tool.model.roots
    {
        return Ok((false, false));
    }
    let evaluated = kernel.evaluate(&tool.model, tool.root)?;
    let proven = kernel.summarize(&evaluated).is_single_solid();
    Ok((proven, proven && outside))
}

#[cfg(test)]
mod tests;
