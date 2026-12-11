//! Two equal-radius rounds on a shared planar carrier meet on a bisector
//! plane, not a spherical patch. Preserve one actual edge identity for
//! the elliptical cylinder/cylinder seam.
use super::{
    ANGULAR, Corner, CornerKind, Edge, EdgeId, Incidence, Map, Section, SelectedEdge, Vertex,
    VertexId, intersection_displacement, line_axis, projected_radial,
};
use monstertruck_geometry::prelude::*;

pub(super) fn corner(
    incidence: &Incidence,
    vertex: &Vertex,
    faces: [usize; 3],
    normals: [Vector3; 3],
    a: &SelectedEdge,
    b: &SelectedEdge,
) -> Option<Corner> {
    if a.setbacks.is_some()
        || b.setbacks.is_some()
        || !a.radius.near(&b.radius)
        || a.convex != b.convex
    {
        return None;
    }
    let common = a
        .faces
        .iter()
        .find(|u| b.faces.iter().any(|v| v.face == u.face))?
        .face;
    let side_a = a.faces.iter().find(|u| u.face != common)?.face;
    let side_b = b.faces.iter().find(|u| u.face != common)?.face;
    if side_a == side_b {
        return None;
    }
    let normal = |face| faces.iter().position(|&id| id == face).map(|i| normals[i]);
    let nc = normal(common)?;
    let na = normal(side_a)?;
    let nb = normal(side_b)?;
    // Equal dihedral angles make the cylinders mirror images. This
    // includes non-orthogonal corners, but not skew or unequal-radius
    // intersections that require a nonplanar seam.
    if (nc.dot(na) - nc.dot(nb)).abs() > ANGULAR {
        return None;
    }
    let difference = na - nb;
    if difference.magnitude() <= ANGULAR {
        return None;
    }
    let normal = difference.normalize();
    if [a.axis, b.axis]
        .iter()
        .any(|axis| normal.dot(*axis).abs() <= ANGULAR)
    {
        return None;
    }
    let sense = if a.convex { 1.0 } else { -1.0 };
    let radius = a.radius;
    let point = vertex.point();
    let center = point + intersection_displacement(normals, [-sense * radius; 3])?;
    let kind = CornerKind::Miter { normal, common };
    let contact =
        |edge: &SelectedEdge, n| center + projected_radial(sense * radius * n, &kind, edge.axis);
    let common_contact = contact(a, nc);
    let side_contact = contact(a, na);
    if common_contact.distance(contact(b, nc)) > KERNEL_EPSILON
        || side_contact.distance(contact(b, nb)) > KERNEL_EPSILON
        || nc.dot(common_contact - point).abs() > KERNEL_EPSILON
        || [na, nb]
            .iter()
            .any(|n| n.dot(side_contact - point).abs() > KERNEL_EPSILON)
    {
        return None;
    }
    // A reentrant in-plane turn need not lie within both side halfspaces.
    // Instead require the remaining original edge to own the shared side
    // contact, and leave bounded interval certification to retained_trims.
    let incident = incidence.at_vertex.get(&vertex.id())?;
    let retained = incident.iter().find(|&&id| id != a.id && id != b.id)?;
    let retained = incidence.edges.get(retained)?;
    let [u, v] = retained.uses.as_slice() else {
        return None;
    };
    if u.forward == v.forward
        || ![u.face, v.face].contains(&side_a)
        || ![u.face, v.face].contains(&side_b)
    {
        return None;
    }
    let axis = line_axis(&retained.edge)?;
    if (side_contact - point).cross(axis).magnitude() > KERNEL_EPSILON {
        return None;
    }
    let common_vertex = Vertex::new(common_contact);
    let side_vertex = Vertex::new(side_contact);
    let contacts = [
        (common, common_vertex),
        (side_a, side_vertex.clone()),
        (side_b, side_vertex),
    ]
    .into_iter()
    .collect();
    Some(Corner {
        center,
        radius,
        kind,
        contacts,
    })
}

pub(super) fn shared_seams(
    incidence: &Incidence,
    selected: &Map<EdgeId, SelectedEdge>,
    corners: &Map<VertexId, Corner>,
) -> Option<Map<VertexId, Edge>> {
    let mut seams = Map::default();
    for (&id, corner) in corners {
        if !matches!(corner.kind, CornerKind::Miter { .. }) {
            continue;
        }
        let edge = incidence
            .at_vertex
            .get(&id)?
            .iter()
            .find_map(|e| selected.get(e))?;
        let section = Section::new(corner, edge)?;
        let seam = section.edge(corner, edge)?;
        seams.insert(id, seam);
    }
    Some(seams)
}

pub(super) fn section_edge(
    section: &Section,
    corner: &Corner,
    edge: &SelectedEdge,
    vertex: VertexId,
    seams: &Map<VertexId, Edge>,
) -> Option<Edge> {
    if let Some(seam) = seams.get(&vertex) {
        let start = corner.contacts.get(&edge.faces[0].face)?.id();
        let end = corner.contacts.get(&edge.faces[1].face)?.id();
        if seam.front().id() == start && seam.back().id() == end {
            Some(seam.clone())
        } else if seam.front().id() == end && seam.back().id() == start {
            Some(seam.inverse())
        } else {
            None
        }
    } else {
        section.edge(corner, edge)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Face, Solid, Wire, builder};

    #[test]
    fn exact_miter_rounds_follow_convex_and_reentrant_profile_corners() -> crate::Result<()> {
        let vertices = [[0., 0.], [5., 0.], [5., 2.], [2., 2.], [2., 5.], [0., 5.]]
            .map(|[x, y]| Vertex::new(Point3::new(x, y, 0.)));
        let cap: Face = builder::try_attach_plane([Wire::from(
            (0..vertices.len())
                .map(|i| builder::line(&vertices[i], &vertices[(i + 1) % vertices.len()]))
                .collect::<Vec<_>>(),
        )])?;
        let body: Solid = builder::extrude(&cap, Vector3::new(0., 0., 3.));
        let shell = &body.boundaries()[0];
        let mut seen = super::super::Set::default();
        let mut edges = shell
            .edge_iter()
            .filter(|edge| seen.insert(edge.id()))
            .filter(|edge| {
                let ends = [edge.front().point(), edge.back().point()];
                ends.iter().all(|p| (p.z - 3.).abs() <= KERNEL_EPSILON)
                    && ends.iter().any(|p| {
                        (p.x - 2.).abs() <= KERNEL_EPSILON && (p.y - 2.).abs() <= KERNEL_EPSILON
                    })
            })
            .collect::<Vec<_>>();
        assert_eq!(edges.len(), 2);
        // Add one more edge at the convex corner of the open chain.
        let third = shell
            .edge_iter()
            .find(|edge| {
                let ends = [edge.front().point(), edge.back().point()];
                ends.iter().all(|p| {
                    (p.z - 3.).abs() <= KERNEL_EPSILON && (p.y - 5.).abs() <= KERNEL_EPSILON
                })
            })
            .expect("third rim edge");
        edges.push(third);
        let rounded = super::super::try_round_planar_network(shell, &edges, &[0.2; 3])
            .expect("exact convex and reentrant mitered open rim");
        rounded.check_solid_boundary()?;
        assert!(rounded.is_geometric_consistent());
        assert_eq!(rounded.len(), shell.len() + 3, "no synthetic corner face");
        assert!(rounded.iter().all(super::super::certify_generated_face));
        edges.reverse();
        let reversed = super::super::try_round_planar_network(shell, &edges, &[0.2; 3])
            .expect("reversed selection order");
        reversed.check_solid_boundary()?;
        assert!(reversed.is_geometric_consistent());
        assert_eq!(reversed.len(), rounded.len());
        assert!(super::super::try_round_planar_network(shell, &edges, &[0.2, 0.3, 0.2]).is_none());
        Ok(())
    }
}
