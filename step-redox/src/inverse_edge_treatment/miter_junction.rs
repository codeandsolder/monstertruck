//! Atomic inversion of directly intersecting cylindrical fillet chains.
//! Each shared terminal owns one sharp vertex determined by three tangent
//! carrier planes. Unrelated source vertices are never welded by proximity.
use super::{
    DIR_TOL, EdgeTreatmentEvidence, GEOM_TOL_MM, ReducedSolid, SurfaceSupport, edge_face_users,
    face,
    spherical_junction::{plane, triple_intersection},
};
use crate::math3::{cross, dot, norm, normalize, sub};
use anyhow::{Context, Result, ensure};
use std::collections::{BTreeMap, BTreeSet};

pub(super) type Miters = BTreeMap<(u64, u64), [f64; 3]>;

fn certify(
    solid: &ReducedSolid,
    a: &EdgeTreatmentEvidence,
    b: &EdgeTreatmentEvidence,
) -> Result<[f64; 3]> {
    let first = face(solid, a.treatment_face_id)?;
    let second = face(solid, b.treatment_face_id)?;
    let (SurfaceSupport::Cylinder(ca), SurfaceSupport::Cylinder(cb)) =
        (&first.surface, &second.surface)
    else {
        anyhow::bail!("miter needs two cylindrical supports");
    };
    ensure!(
        (ca.radius_mm - cb.radius_mm).abs() <= GEOM_TOL_MM
            && norm(cross(
                normalize(ca.axis, DIR_TOL).context("invalid cylinder axis")?,
                normalize(cb.axis, DIR_TOL).context("invalid cylinder axis")?
            )) > DIR_TOL,
        "miter cylinders must be nonparallel and have the same radius"
    );
    let carriers_a = a.carriers.each_ref().map(|c| c.face_id);
    let carriers_b = b.carriers.each_ref().map(|c| c.face_id);
    let common = carriers_a
        .into_iter()
        .filter(|id| carriers_b.contains(id))
        .collect::<Vec<_>>();
    let [common] = common.as_slice() else {
        anyhow::bail!("miter needs one common carrier")
    };
    let other_a = carriers_a
        .into_iter()
        .find(|id| id != common)
        .context("missing side carrier")?;
    let other_b = carriers_b
        .into_iter()
        .find(|id| id != common)
        .context("missing side carrier")?;
    let planes = [
        plane(solid, *common)?,
        plane(solid, other_a)?,
        plane(solid, other_b)?,
    ];
    let point = triple_intersection(planes)?;
    let terminals = first
        .loop_edges()
        .filter(|edge| {
            edge_face_users(solid, edge.edge_id) == BTreeSet::from([first.id, second.id])
        })
        .collect::<Vec<_>>();
    ensure!(!terminals.is_empty(), "miter has no shared source terminal");
    // Its endpoints must be the common rail contact and the contact
    // on the surviving side-side intersection. The complete bounded
    // curves will also be checked by the original-source replay proof.
    let on = |p, i: usize| dot(planes[i].normal, sub(p, planes[i].origin_mm)).abs() <= GEOM_TOL_MM;
    let points = terminals
        .iter()
        .flat_map(|edge| [edge.start_mm, edge.end_mm]);
    ensure!(
        points.clone().any(|p| on(p, 0)) && points.clone().any(|p| on(p, 1) && on(p, 2)),
        "miter does not join common and side carrier rails"
    );
    Ok(point)
}

/// Discover direct terminal adjacency in one pass over candidate coedges.
/// Only certified nonparallel miter links enter the shared round graph.
pub(super) fn links(
    solid: &ReducedSolid,
    candidates: &BTreeMap<u64, &EdgeTreatmentEvidence>,
) -> Miters {
    let mut owners = BTreeMap::<u64, Vec<u64>>::new();
    for (&id, item) in candidates {
        let Some(face) = solid.face(id) else { continue };
        let interface = item
            .carriers
            .iter()
            .flat_map(|c| c.shared_edge_ids.iter().copied())
            .collect::<BTreeSet<_>>();
        for edge in face
            .loop_edges()
            .filter(|e| !interface.contains(&e.edge_id))
        {
            owners.entry(edge.edge_id).or_default().push(id);
        }
    }
    let mut result = Miters::new();
    for ids in owners.values() {
        let &[a, b] = ids.as_slice() else { continue };
        if a == b || result.contains_key(&(a, b)) {
            continue;
        }
        if let Ok(point) = certify(solid, candidates[&a], candidates[&b]) {
            result.insert((a, b), point);
            result.insert((b, a), point);
        }
    }
    result
}
