//! Replace a polygonal through-hole with an analytic cylindrical void inside
//! a mixed planar/cylindrical B-rep, preserving the exterior planar patches.
//!
//! The recognition operates on topology and geometry together: two planar
//! annular cap faces, a connected faceted wall between their inner boundaries,
//! and the remaining planar exterior. All face/edge reconstruction uses native
//! Monstertruck topology, with circular trims shared by both carriers.

use super::cylinder::{
    CylinderFeature, CylinderFit, CylinderRecoveryOptions, CylinderWallRecovery,
    build_cylinder_side,
};
use super::{
    EdgeIncidence, HashMap, MeshRecoveryError, PlanarPatch, PreparedPlanarMesh,
    RecoveredPlanarMesh, edge_key, seams::SeamChains,
};
use crate::{Face, InnerSpace, KERNEL_EPSILON, Point3, Shell, Solid, Vector3, Wire};
use std::collections::{HashSet, VecDeque};

/// The wall is a connected portion of the source closed manifold. Validate
/// that every boundary edge of the removed portion is adjacent to exactly
/// one of the two inner cap loops and that both loops are fully covered.
fn wall_has_exact_cap_boundary(
    incidence: &EdgeIncidence,
    seam_chains: &SeamChains,
    selected: &HashSet<usize>,
    caps: [&PlanarPatch; 2],
) -> bool {
    let mut expected = HashSet::new();
    for cap in caps {
        let cycle = &cap.boundary_loops[1];
        for (&a, &b) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
            expected.extend(seam_chains.source_edges(&edge_key(a, b).0).iter().copied());
        }
    }
    let cap_polygons = caps
        .iter()
        .flat_map(|cap| cap.source_face_indices.iter().copied())
        .collect::<HashSet<_>>();
    let mut found = HashSet::new();
    let mut wall_adjacency = HashMap::<usize, Vec<usize>>::default();
    for (key, uses) in incidence {
        let adjacent = uses
            .iter()
            .filter_map(|(face, _)| selected.contains(face).then_some(*face))
            .collect::<Vec<_>>();
        match adjacent.as_slice() {
            [a, b] => {
                wall_adjacency.entry(*a).or_default().push(*b);
                wall_adjacency.entry(*b).or_default().push(*a);
            }
            [_wall] => {
                if uses.len() != 2
                    || !uses.iter().any(|(face, _)| cap_polygons.contains(face))
                    || !expected.contains(key)
                {
                    return false;
                }
                found.insert(*key);
            }
            [] => {}
            _ => return false,
        }
    }
    if found != expected {
        return false;
    }
    // A second internally closed faceted component with the same fitted
    // radius must not silently disappear when replacing the source wall.
    let Some(&first) = selected.iter().min() else {
        return false;
    };
    let mut reached = HashSet::from([first]);
    let mut pending = VecDeque::from([first]);
    while let Some(face) = pending.pop_front() {
        for &neighbor in wall_adjacency.get(&face).into_iter().flatten() {
            if reached.insert(neighbor) {
                pending.push_back(neighbor);
            }
        }
    }
    reached == *selected
}

fn reconstruct_shell(
    planar: &RecoveredPlanarMesh,
    cap_indices: [usize; 2],
    removed: &HashSet<usize>,
    side: Shell,
    centers: [Point3; 2],
    axis: Vector3,
    height: f64,
) -> Result<Option<Solid>, MeshRecoveryError> {
    let mut circular_wires: [Option<Wire>; 2] = [None, None];
    for wire in side.extract_boundaries() {
        let Some(point) = wire
            .front_vertex()
            .map(monstertruck_topology::Vertex::point)
        else {
            return Ok(None);
        };
        let axial = (point - centers[0]).dot(axis);
        let idx = if axial.abs() <= KERNEL_EPSILON {
            0
        } else if (axial - height).abs() <= KERNEL_EPSILON {
            1
        } else {
            return Ok(None);
        };
        if circular_wires[idx].replace(wire.inverse()).is_some() {
            return Ok(None);
        }
    }
    let [Some(first_wire), Some(second_wire)] = circular_wires else {
        return Ok(None);
    };
    let circular_wires = [first_wire, second_wire];
    let mut result_faces = Vec::new();
    for (index, face) in planar.shell.iter().enumerate() {
        if index == cap_indices[0] || index == cap_indices[1] {
            let cap_number = usize::from(index == cap_indices[1]);
            let outer = face.boundaries()[0].clone();
            let replaced = Face::new(
                vec![outer, circular_wires[cap_number].clone()],
                face.oriented_surface(),
            )?;
            result_faces.push(replaced);
        } else if !removed.contains(&index) {
            result_faces.push(face.clone());
        }
    }
    result_faces.extend(side);
    let solid = Solid::new(vec![result_faces.into_iter().collect()])?;
    if !solid.is_geometric_consistent() {
        return Ok(None);
    }
    Ok(Some(solid))
}

pub(super) fn recover_hole(
    source: &PreparedPlanarMesh,
    fit: &CylinderFit,
    options: CylinderRecoveryOptions,
) -> Result<Option<CylinderWallRecovery>, MeshRecoveryError> {
    let planar = &source.planar;
    let caps = fit.patch_indices;
    let Some(wall) = fit.select_wall(source, options, CylinderFeature::ThroughHole) else {
        return Ok(None);
    };
    let selected = wall.faces.iter().copied().collect::<HashSet<_>>();
    if !wall_has_exact_cap_boundary(
        &source.incidence,
        &source.seam_chains,
        &selected,
        [&planar.patches[caps[0]], &planar.patches[caps[1]]],
    ) {
        return Ok(None);
    }
    let max_surface_deviation = wall.max_deviation.max(fit.ring_deviation()) + fit.cap_offset();
    if !max_surface_deviation.is_finite() || max_surface_deviation > options.max_surface_deviation {
        return Ok(None);
    }
    let side = build_cylinder_side(
        fit.centers[0],
        fit.axis,
        fit.radial_start,
        fit.radius,
        fit.height,
        false,
    )?;
    let Some(solid) = reconstruct_shell(
        planar,
        caps,
        &wall.patches,
        side,
        fit.centers,
        fit.axis,
        fit.height,
    )?
    else {
        return Ok(None);
    };
    Ok(Some(CylinderWallRecovery {
        solid,
        source_faces: wall.faces,
        max_radial_residual: wall.max_radial_residual,
        max_surface_deviation,
    }))
}

#[cfg(test)]
mod tests;
