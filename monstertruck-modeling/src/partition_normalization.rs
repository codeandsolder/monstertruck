//! Remove artificial planar face partitions and redundant straight-edge vertices
//! from an already valid native shell. Used when a constructive selector spans
//! several exact Boolean-generated sections.
use crate::{Curve, Edge, EdgeId, Point3, Shell, Surface, VertexId, builder};
use monstertruck_core::tolerance::{DEFAULT_NUMERICAL_TOLERANCES, KERNEL_EPSILON};
use monstertruck_geometry::{
    analytic_carrier::CarrierDomainRelation, analytic_line_segment::SegmentLocus, prelude::*,
};
use monstertruck_topology::{
    compress::CompressedTrimmedShell,
    repair::{SurfaceDomainRelation, unify_same_domain_compressed_trimmed_faces},
    trimmed::TrimmedShell,
};
use rustc_hash::{FxHashMap as Map, FxHashSet as Set};

/// Connected, consistently oriented native analytic patches in shell face order.
///
/// Chart cuts (including the two halves of a periodic revolution) are not
/// distinct geometric selection targets. Only shared topological edges can
/// join patches; disconnected or merely coaxial but different supports remain
/// distinct. Unsupported carriers remain individual faces. This is a read-only
/// partition, not a trim rewrite or a source-boundary equivalence proof.
#[must_use = "selection must retain the complete native face partition"]
pub fn analytic_face_components(shell: &Shell) -> Vec<Vec<usize>> {
    let carriers = shell
        .iter()
        .map(|face| crate::geometry::analytic_carrier(&face.oriented_surface()))
        .collect::<Vec<_>>();
    let mut edge_faces = Map::<EdgeId, Vec<usize>>::default();
    for (index, face) in shell.iter().enumerate() {
        for edge in face.edge_iter() {
            edge_faces.entry(edge.id()).or_default().push(index);
        }
    }
    let mut neighbors = vec![Vec::new(); shell.len()];
    for faces in edge_faces.values() {
        if let &[a, b] = faces.as_slice()
            && a != b
        {
            neighbors[a].push(b);
            neighbors[b].push(a);
        }
    }
    for adjacent in &mut neighbors {
        adjacent.sort_unstable();
        adjacent.dedup();
    }
    let mut visited = vec![false; shell.len()];
    let mut components = Vec::new();
    for seed in 0..shell.len() {
        if visited[seed] {
            continue;
        }
        visited[seed] = true;
        let mut component = vec![seed];
        if let Some(anchor) = carriers[seed] {
            let mut cursor = 0;
            while let Some(&face) = component.get(cursor) {
                for &neighbor in &neighbors[face] {
                    if !visited[neighbor]
                        && carriers[neighbor].is_some_and(|candidate| {
                            anchor.same_domain(
                                candidate,
                                KERNEL_EPSILON,
                                DEFAULT_NUMERICAL_TOLERANCES.same_domain_similarity,
                            ) == Some(CarrierDomainRelation::SameOrientation)
                        })
                    {
                        visited[neighbor] = true;
                        component.push(neighbor);
                    }
                }
                cursor += 1;
            }
        }
        component.sort_unstable();
        components.push(component);
    }
    components
}

fn same_plane(a: &Surface, b: &Surface) -> Option<SurfaceDomainRelation> {
    if !matches!((a, b), (Surface::Plane(_), Surface::Plane(_))) {
        return None;
    }
    match crate::same_analytic_surface_domain(
        a,
        b,
        KERNEL_EPSILON,
        DEFAULT_NUMERICAL_TOLERANCES.same_domain_similarity,
    )? {
        CarrierDomainRelation::SameOrientation => Some(SurfaceDomainRelation::SameOrientation),
        CarrierDomainRelation::ReversedOrientation => {
            Some(SurfaceDomainRelation::ReversedOrientation)
        }
    }
}

fn certified_segment(edge: &Edge) -> bool {
    crate::certify_native_curve_segment_locus(
        &edge.curve(),
        edge.absolute_front().point(),
        edge.absolute_back().point(),
        KERNEL_EPSILON,
    ) == SegmentLocus::WithinTolerance
}

fn join_straight(a: &Edge, b: &Edge) -> Option<Edge> {
    let start = a.front().point();
    let middle = a.back().point();
    let end = b.back().point();
    let first = middle - start;
    let second = end - middle;
    let span = end - start;
    let length = span.magnitude();
    if !length.is_finite()
        || length <= KERNEL_EPSILON
        || first.dot(second) <= 0.0
        || first.cross(span / length).magnitude() > KERNEL_EPSILON
        || !certified_segment(a)
        || !certified_segment(b)
    {
        return None;
    }
    Some(builder::line(a.front(), b.back()))
}

fn collapse_line_vertices(shell: &mut Shell) {
    let mut incidence = Map::<VertexId, Vec<EdgeId>>::default();
    let mut seen = Set::default();
    for edge in shell.edge_iter() {
        if !seen.insert(edge.id()) {
            continue;
        }
        for vertex in [edge.front(), edge.back()] {
            incidence.entry(vertex.id()).or_default().push(edge.id());
        }
    }
    for (vertex, edges) in incidence {
        if edges.len() == 2 {
            shell.remove_vertex_by_join_edges(vertex, join_straight);
        }
    }
}

/// Normalize only certified coplanar face partitions and degree-two straight
/// seams. The complete result must remain a geometrically consistent closed shell.
/// # Errors
/// Returns a topology error if normalization cannot preserve the shell invariant.
pub fn normalize_planar_partitions(shell: &Shell) -> crate::Result<Shell> {
    let trimmed = TrimmedShell::<
        Point3,
        Curve,
        Surface,
        <Curve as ExactParameterBoundary2D<Surface>>::BoundaryCurve,
    >::from(shell.clone());
    let mut compressed = CompressedTrimmedShell::from(&trimmed);
    unify_same_domain_compressed_trimmed_faces(
        &mut compressed,
        same_plane,
        ExactParameterBoundary2D::exact_parameter_boundary_2d,
    )?;
    let trimmed = TrimmedShell::try_from(compressed)?;
    let mut normalized = trimmed.erase_trims();
    collapse_line_vertices(&mut normalized);
    normalized.check_solid_boundary()?;
    if normalized.is_geometric_consistent() {
        Ok(normalized)
    } else {
        Ok(shell.clone())
    }
}

#[cfg(test)]
mod analytic_face_component_tests {
    use super::*;
    use crate::Wire;

    fn revolved_band(y: f64) -> crate::Result<Shell> {
        let start = builder::vertex(Point3::new(2.0, y, 0.0));
        let shoulder = builder::vertex(Point3::new(2.0, y + 1.0, 0.0));
        let end = builder::vertex(Point3::new(3.0, y + 2.0, 0.0));
        let wire: Wire = vec![
            builder::line(&start, &shoulder),
            builder::line(&shoulder, &end),
        ]
        .into();
        builder::revolve(
            &wire,
            Point3::origin(),
            Vector3::unit_y(),
            builder::SweepAngle::Closed,
            2,
        )
    }

    #[test]
    fn periodic_chart_halves_share_selection_but_distinct_carriers_do_not() -> crate::Result<()> {
        let first = revolved_band(0.0)?;
        assert_eq!(first.len(), 4);
        let groups = analytic_face_components(&first);
        assert_eq!(groups, vec![vec![0, 2], vec![1, 3]]);
        let second = revolved_band(4.0)?;
        let combined: Shell = first.into_iter().chain(second).collect();
        assert_eq!(
            analytic_face_components(&combined),
            vec![vec![0, 2], vec![1, 3], vec![4, 6], vec![5, 7]]
        );
        Ok(())
    }
}
