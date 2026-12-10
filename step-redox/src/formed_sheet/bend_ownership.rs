//! Distinguish a material bend from a fillet that may be inverted in
//! isolation. Coaxial radii alone are insufficient: both physical skins
//! must continue into the same two opposing tangent flange planes.

use super::{SheetCylinderPair, coaxial_radius_differences, collect_skin_supports};
use crate::{
    brep::{CurveSupport, SurfaceSupport},
    math3::{cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
    reduced_brep::{ReducedFace, ReducedSolid},
    solid_extrusions::source_boundary_edge_witness_points,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::collections::{BTreeMap, BTreeSet};

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

struct Generator {
    ray: [f64; 3],
    axial: [f64; 2],
}

fn radial_ray(point: [f64; 3], pair: &SheetCylinderPair) -> Option<[f64; 3]> {
    let delta = sub(point, pair.axis_origin_mm);
    normalize(sub(delta, mul(pair.axis, dot(delta, pair.axis))), LENGTH)
}

fn tangent_generators(
    face: &ReducedFace,
    pair: &SheetCylinderPair,
    radius: f64,
    outward: bool,
    owners: &BTreeMap<u64, Vec<&ReducedFace>>,
) -> Option<Vec<Generator>> {
    let mut generators = Vec::new();
    for edge in face.loop_edges() {
        let CurveSupport::Line(line) = edge.support else {
            continue;
        };
        let direction = normalize(line.direction, DIRECTION)?;
        if norm(cross(direction, pair.axis)) > DIRECTION {
            continue;
        }
        let [first, second] = owners.get(&edge.edge_id)?.as_slice() else {
            return None;
        };
        let neighbor = match (first.id == face.id, second.id == face.id) {
            (true, false) => second,
            (false, true) => first,
            _ => continue,
        };
        let SurfaceSupport::Plane(plane) = neighbor.surface else {
            continue;
        };
        let normal = mul(
            normalize(plane.normal, DIRECTION)?,
            if neighbor.surface_forward { 1. } else { -1. },
        );
        let ray = radial_ray(edge.start_mm, pair)?;
        let other_ray = radial_ray(edge.end_mm, pair)?;
        let expected = mul(ray, if outward { 1. } else { -1. });
        if norm(sub(ray, other_ray)) > DIRECTION
            || norm(sub(normal, expected)) > DIRECTION
            || (dot(sub(plane.origin_mm, pair.axis_origin_mm), ray) - radius).abs() > LENGTH
            || [edge.start_mm, edge.end_mm].into_iter().any(|point| {
                let delta = sub(point, pair.axis_origin_mm);
                (norm(cross(delta, pair.axis)) - radius).abs() > LENGTH
                    || dot(sub(point, plane.origin_mm), normal).abs() > LENGTH
            })
        {
            continue;
        }
        let a = dot(sub(edge.start_mm, pair.axis_origin_mm), pair.axis);
        let b = dot(sub(edge.end_mm, pair.axis_origin_mm), pair.axis);
        if (b - a).abs() <= LENGTH {
            continue;
        }
        generators.push(Generator {
            ray,
            axial: [a.min(b), a.max(b)],
        });
    }
    Some(generators)
}

/// Distinguish complementary angular sectors with identical endpoint
/// rays. Every finite trim witness must occupy the same side of the
/// chord, with some witness strictly inside that side.
fn angular_side(face: &ReducedFace, pair: &SheetCylinderPair, rays: [[f64; 3]; 2]) -> Option<bool> {
    let normal = normalize(cross(pair.axis, sub(rays[1], rays[0])), DIRECTION)?;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for point in face.loop_edges().flat_map(|edge| {
        [edge.start_mm, edge.end_mm]
            .into_iter()
            .chain(source_boundary_edge_witness_points(edge))
    }) {
        let ray = radial_ray(point, pair)?;
        let side = dot(sub(ray, rays[0]), normal);
        lo = lo.min(side);
        hi = hi.max(side);
    }
    if lo >= -DIRECTION && hi > DIRECTION {
        Some(true)
    } else if hi <= DIRECTION && lo < -DIRECTION {
        Some(false)
    } else {
        None
    }
}

fn is_material_bend(
    solid: &ReducedSolid,
    pair: &SheetCylinderPair,
    owners: &BTreeMap<u64, Vec<&ReducedFace>>,
) -> Option<()> {
    let inner = solid.face(pair.inner_face_id)?;
    let outer = solid.face(pair.outer_face_id)?;
    let (_, inner_outward) = inner.oriented_cylinder(LENGTH)?;
    let (_, outer_outward) = outer.oriented_cylinder(LENGTH)?;
    if inner_outward || !outer_outward {
        return None;
    }
    let inside = tangent_generators(inner, pair, pair.inner_radius_mm, false, owners)?;
    let outside = tangent_generators(outer, pair, pair.outer_radius_mm, true, owners)?;
    let mut rays = Vec::new();
    for a in &inside {
        for b in &outside {
            // Different trim partitions on the two skins may cover only
            // part of the same generator. Require genuine positive-length
            // overlap, not just touching endpoints or nearby planes.
            if norm(sub(a.ray, b.ray)) <= DIRECTION
                && a.axial[1].min(b.axial[1]) - a.axial[0].max(b.axial[0]) > LENGTH
                && !rays.iter().any(|&ray| norm(sub(ray, a.ray)) <= DIRECTION)
            {
                rays.push(a.ray);
            }
        }
    }
    let [a, b] = rays.as_slice() else {
        return None;
    };
    (angular_side(inner, pair, [*a, *b])? == angular_side(outer, pair, [*a, *b])?).then_some(())
}

/// Face identities of intact material bends. No global greedy thickness
/// pairing is involved; both actual skins independently qualify the
/// same finite tangent transitions. The complete recovered material is
/// still subject to the original-boundary replay oracle.
pub(crate) fn retained_bend_faces(solid: &ReducedSolid) -> BTreeSet<u64> {
    let (_, cylinders) = collect_skin_supports(solid);
    let mut owners = BTreeMap::<u64, Vec<&ReducedFace>>::new();
    for face in solid.faces() {
        for edge in face.loop_edges() {
            owners.entry(edge.edge_id).or_default().push(face);
        }
    }
    coaxial_radius_differences(&cylinders, LENGTH)
        .into_iter()
        .filter(|pair| is_material_bend(solid, pair, &owners).is_some())
        .flat_map(|pair| [pair.inner_face_id, pair.outer_face_id])
        .collect()
}
