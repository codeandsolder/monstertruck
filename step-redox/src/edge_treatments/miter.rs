//! Terminal planes for equal-radius cylindrical rounds meeting along
//! a miter. The terminal is a neighboring round, not a physical cap.
//! Its other tangent carrier determines the sharp endpoint.
use super::{
    BoundaryKind, DIR_TOL, FaceInfo, GEOM_TOL_MM, TreatmentProof, brep, neighbor_shared_edges,
    parallel, prove_boundary, strip_terminal_runs,
};
use crate::{
    brep::SurfaceSupport,
    math3::{dot, normalize, sub},
};
use std::collections::{BTreeMap, HashMap};

fn tangent_plane(
    cylinder: brep::CylinderSupport,
    face: &FaceInfo,
    edges: &[u64],
    geometry: &HashMap<u64, brep::OrientedEdgeUse>,
) -> Option<brep::PlaneSupport> {
    let SurfaceSupport::Plane(plane) = face.surface else {
        return None;
    };
    let axis = normalize(cylinder.axis, DIR_TOL)?;
    let normal = normalize(plane.normal, DIR_TOL)?;
    if dot(axis, normal).abs() > DIR_TOL
        || (dot(normal, sub(cylinder.axis_origin_mm, plane.origin_mm)).abs() - cylinder.radius_mm)
            .abs()
            > GEOM_TOL_MM
        || prove_boundary(
            edges,
            geometry,
            axis,
            &SurfaceSupport::Cylinder(cylinder),
            &face.surface,
            BoundaryKind::Line,
        )? > GEOM_TOL_MM
    {
        return None;
    }
    Some(plane)
}

struct TerminalContext<'a> {
    proof: &'a TreatmentProof<'a>,
    faces: &'a [FaceInfo],
    edge_faces: &'a HashMap<u64, Vec<usize>>,
    carriers: [usize; 2],
}

impl TerminalContext<'_> {
    fn tangent_carriers(
        &self,
        neighbor: usize,
        cylinder: brep::CylinderSupport,
    ) -> Vec<(usize, brep::PlaneSupport)> {
        neighbor_shared_edges(neighbor, self.faces, self.edge_faces)
            .into_iter()
            .filter_map(|(id, shared)| {
                tangent_plane(cylinder, &self.faces[id], &shared, self.proof.edge_geometry)
                    .map(|plane| (id, plane))
            })
            .collect()
    }

    /// A strip may meet a miter at one end and a three-way rolling ball
    /// at the other. The spherical junction's third tangent plane also
    /// bounds the sharp line, even when it is oblique to that line.
    fn sphere_plane(
        &self,
        neighbor: usize,
        sphere: brep::SphereSupport,
    ) -> Option<brep::PlaneSupport> {
        let neighbors = neighbor_shared_edges(neighbor, self.faces, self.edge_faces);
        if neighbors.len() != 3 {
            return None;
        }
        let mut carriers = BTreeMap::new();
        for (id, edges) in neighbors {
            let SurfaceSupport::Cylinder(cylinder) = self.faces[id].surface else {
                return None;
            };
            for edge in edges {
                super::certified_rolling_ball_seam(
                    self.proof.edge_geometry.get(&edge)?,
                    cylinder,
                    sphere,
                )?;
            }
            let tangent = self.tangent_carriers(id, cylinder);
            if tangent.len() != 2 {
                return None;
            }
            carriers.extend(tangent);
        }
        if carriers.len() != 3 || !self.carriers.iter().all(|id| carriers.contains_key(id)) {
            return None;
        }
        carriers
            .into_iter()
            .find(|(id, _)| !self.carriers.contains(id))
            .map(|(_, plane)| plane)
    }

    fn plane(&self, neighbor: usize, edges: &[u64]) -> Option<(brep::PlaneSupport, bool)> {
        let face = &self.faces[neighbor];
        let SurfaceSupport::Cylinder(own) = self.proof.treatment.surface else {
            return None;
        };
        match face.surface {
            SurfaceSupport::Plane(plane) => {
                let normal = normalize(plane.normal, DIR_TOL)?;
                edges
                    .iter()
                    .all(|id| {
                        self.proof.edge_geometry.get(id).is_some_and(|edge| {
                            [edge.start_mm, edge.end_mm].into_iter().all(|point| {
                                dot(normal, sub(point, plane.origin_mm)).abs() <= GEOM_TOL_MM
                            })
                        })
                    })
                    .then_some((plane, false))
            }
            SurfaceSupport::Cylinder(other) => {
                if (own.radius_mm - other.radius_mm).abs() > GEOM_TOL_MM
                    || parallel(
                        normalize(own.axis, DIR_TOL)?,
                        normalize(other.axis, DIR_TOL)?,
                    )
                {
                    return None;
                }
                let tangent = self.tangent_carriers(neighbor, other);
                let [a, b] = tangent.as_slice() else {
                    return None;
                };
                let (common, terminal) =
                    match (self.carriers.contains(&a.0), self.carriers.contains(&b.0)) {
                        (true, false) => (a, b),
                        (false, true) => (b, a),
                        _ => return None,
                    };
                // Both cylinders must be tangent to the same planar side.
                // Source incidence, not spatial proximity, establishes that
                // the other carrier belongs to this sharp junction.
                let current = self.carriers.iter().position(|&id| id == common.0)?;
                tangent_plane(
                    own,
                    &self.faces[common.0],
                    self.proof.carriers[current].edges,
                    self.proof.edge_geometry,
                )?;
                Some((terminal.1, true))
            }
            SurfaceSupport::Sphere(sphere) => {
                self.sphere_plane(neighbor, sphere).map(|p| (p, false))
            }
            _ => None,
        }
    }
}

pub(super) fn terminal_planes(
    proof: &TreatmentProof<'_>,
    faces: &[FaceInfo],
    neighbors: &[(usize, Vec<u64>)],
    carriers: [usize; 2],
    edge_faces: &HashMap<u64, Vec<usize>>,
) -> Option<[brep::PlaneSupport; 2]> {
    let ends = strip_terminal_runs(proof.treatment, neighbors, carriers)?;
    let carrier_ids = carriers.map(|i| neighbors[i].0);
    let context = TerminalContext {
        proof,
        faces,
        edge_faces,
        carriers: carrier_ids,
    };
    let (a, miter_a) = context.plane(neighbors[ends[0]].0, &neighbors[ends[0]].1)?;
    let (b, miter_b) = context.plane(neighbors[ends[1]].0, &neighbors[ends[1]].1)?;
    (miter_a || miter_b).then_some([a, b])
}
