//! Bounded contraction of a short straight edge in an already recovered shell.
//!
//! Only the moved endpoint's incident straight edges may change. The retained
//! endpoint can have arbitrary curved incidence; those curves are not edited.
//! Every affected face must have a planar carrier, and its replacement trim
//! domain must have a complete projected-domain certificate.
use super::certify_projected_planar_domain;
use crate::{Curve, InnerSpace, KERNEL_EPSILON, Line, NurbsCurve, Point3, Shell, Surface};
use monstertruck_core::interval::Interval;
use monstertruck_geometry::{
    analytic_carrier::AnalyticSupport, analytic_curve_incidence::certify_nurbs_curve_on_support,
    prelude::TryIntoHomogeneousBsplineCurve,
};
use monstertruck_topology::{
    compress::{CompressedEdge, CompressedShell},
    shell::ShellCondition,
};

type Compressed = CompressedShell<Point3, Curve, Surface>;

/// Independent physical limits for a planar edge contraction.
#[derive(Clone, Copy, Debug)]
pub struct MicroscopicEdgeOptions {
    /// Maximum length of a line eligible for contraction; additionally capped
    /// at the kernel's numerical consistency tolerance.
    pub max_edge_length: f64,
    /// Maximum additional geometric allowance for the affected planar domains.
    pub max_additional_deviation: f64,
}

/// One topology transaction with evidence in the input compressed index space.
#[derive(Debug)]
pub struct MicroscopicEdgeContraction {
    /// Validated replacement shell, leaving the input unchanged.
    pub shell: Shell,
    /// Original shared edge removed from every incident wire.
    pub removed_edge: usize,
    /// Original vertex retained in the contraction.
    pub retained_vertex: usize,
    /// Original vertex removed.
    pub removed_vertex: usize,
    /// Original shared edges whose endpoint and line geometry were updated.
    pub rewritten_edges: Vec<usize>,
    /// Original face indices with changed trim wires or line geometry.
    pub affected_faces: Vec<usize>,
    /// Outward-rounded bound on the single endpoint displacement.
    pub displacement_upper_bound: f64,
    /// Additional allowance including the planar projection and endpoint
    /// alignment certificate. Applies to the local endpoint-aligned winding
    /// domains, not a proof of global solid occupancy or source fidelity.
    pub deviation_upper_bound: f64,
}

fn distance(a: Point3, b: Point3) -> Option<f64> {
    (0..3)
        .fold(Interval::point(0.0), |sum, axis| {
            sum.add_outward(
                Interval::point(a[axis])
                    .sub_outward(Interval::point(b[axis]))
                    .square(),
            )
        })
        .sqrt()
        .map(|r| r.hi)
}

fn exact_line(edge: &CompressedEdge<Curve>, points: &[Point3]) -> bool {
    matches!(&edge.curve, Curve::Line(line)
        if line.0 == points[edge.vertices.0] && line.1 == points[edge.vertices.1])
}

const fn incident(edge: &CompressedEdge<Curve>, vertex: usize) -> bool {
    edge.vertices.0 == vertex || edge.vertices.1 == vertex
}

// The original and replacement endpoint-aligned curves are identical except
// for straight segments swept by moving one vertex. For each changed line,
// linear interpolation gives a homotopy with displacement <= that vertex's
// displacement (including the removed line, mapped to a point). A planar
// winding number cannot change outside the swept segments. A point in that
// sweep is within the displacement of BOTH corresponding boundaries. Charge
// the local plane-incidence and endpoint-alignment bounds in addition to the
// displacement, rather than treating geometric consistency as exact equality.
fn face_allowance(face: &crate::Face, limit: f64, displacement: f64) -> Option<f64> {
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    let normal = plane.normal();
    if !normal.magnitude2().is_finite() {
        return None;
    }
    let support = AnalyticSupport::Plane {
        origin: plane.origin(),
        normal,
    };
    let mut residual = 0.0_f64;
    for edge in face.edge_iter() {
        let net = edge.curve().try_into_homogeneous_bspline_curve()?;
        let bound =
            certify_nurbs_curve_on_support(&NurbsCurve::new(net), support, limit).deviation_mm()?;
        residual = residual.max(bound);
    }
    let normal = if face.orientation() { normal } else { -normal };
    let certificate =
        certify_projected_planar_domain(&face.boundaries(), plane.origin(), normal, limit)?;
    // The old straight endpoints differ by at most displacement from
    // the new ones. The old retained curves have the same control nets
    // and aligned endpoints as the replacement.
    let bound = Interval::point(displacement)
        .scale(2.0)
        .add_outward(Interval::point(residual).scale(2.0))
        .add_outward(Interval::point(certificate.seam_displacement_upper_bound).scale(2.0))
        .hi;
    (bound.is_finite() && bound <= limit).then_some(bound)
}

fn contract(
    original: &Compressed,
    drop_edge: usize,
    keep: usize,
    remove: usize,
    displacement: f64,
    options: MicroscopicEdgeOptions,
    components: usize,
) -> Option<MicroscopicEdgeContraction> {
    let rewritten_edges = original
        .edges
        .iter()
        .enumerate()
        .filter_map(|(i, e)| (i != drop_edge && incident(e, remove)).then_some(i))
        .collect::<Vec<_>>();
    // All the remaining curves incident to the moved endpoint must be
    // exact straight segments, not merely sampled approximations.
    if rewritten_edges.is_empty()
        || rewritten_edges.iter().any(|&i| {
            let e = &original.edges[i];
            !exact_line(e, &original.vertices) || incident(e, keep)
        })
    {
        return None;
    }
    let affected_faces = original
        .faces
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.boundaries
                .iter()
                .flatten()
                .any(|e| e.index == drop_edge || rewritten_edges.contains(&e.index))
                .then_some(i)
        })
        .collect::<Vec<_>>();
    if affected_faces
        .iter()
        .any(|&i| !matches!(original.faces[i].surface, Surface::Plane(_)))
    {
        return None;
    }
    let mut candidate = original.clone();
    for &i in &rewritten_edges {
        let edge = &mut candidate.edges[i];
        let remap = |v| if v == remove { keep } else { v };
        edge.vertices = (remap(edge.vertices.0), remap(edge.vertices.1));
        let a = candidate.vertices[edge.vertices.0];
        let b = candidate.vertices[edge.vertices.1];
        // Do not exchange one microscopic edge for another.
        if a == b || distance(a, b)? <= options.max_edge_length.min(KERNEL_EPSILON) {
            return None;
        }
        edge.curve = Curve::Line(Line(a, b));
    }
    for &i in &affected_faces {
        for wire in &mut candidate.faces[i].boundaries {
            wire.retain(|e| e.index != drop_edge);
            if wire.len() < 2 {
                return None;
            }
        }
    }
    candidate.compact_unused_topology().ok()?;
    // No implicit deletion or merging of any other entity.
    if candidate.edges.len().checked_add(1)? != original.edges.len()
        || candidate.vertices.len().checked_add(1)? != original.vertices.len()
        || candidate.faces.len() != original.faces.len()
    {
        return None;
    }
    let shell = Shell::extract(candidate).ok()?;
    if shell.shell_condition() != ShellCondition::Closed
        || !shell.singular_vertices().is_empty()
        || shell.connected_components().len() != components
    {
        return None;
    }
    let mut bound = displacement;
    for &i in &affected_faces {
        let face = &shell[i];
        if !face.is_geometric_consistent() {
            return None;
        }
        bound = bound.max(face_allowance(
            face,
            options.max_additional_deviation,
            displacement,
        )?);
    }
    Some(MicroscopicEdgeContraction {
        shell,
        removed_edge: drop_edge,
        retained_vertex: keep,
        removed_vertex: remove,
        rewritten_edges,
        affected_faces,
        displacement_upper_bound: displacement,
        deviation_upper_bound: bound,
    })
}

/// Contract one eligible microscopic straight edge without removing faces.
///
/// Retain each native carrier and orientation. All coedges of the removed
/// edge are updated together, including third faces incident to the moved vertex.
///
/// Candidates are ordered by length, then original compressed edge index;
/// each endpoint is tried as the retained vertex. Ambiguous or unprovable
/// transactions are left unchanged. To contract more edges, repeat on the
/// returned shell, reserving the sum of the reported additional allowances.
/// No tolerance is changed and no coordinate-wide welding is performed.
#[must_use = "inspect the contraction and its local geometric allowance"]
pub fn contract_microscopic_planar_edge(
    shell: &Shell,
    options: MicroscopicEdgeOptions,
) -> Option<MicroscopicEdgeContraction> {
    if !options.max_edge_length.is_finite()
        || options.max_edge_length <= 0.0
        || !options.max_additional_deviation.is_finite()
        || options.max_additional_deviation <= 0.0
        || shell.shell_condition() != ShellCondition::Closed
        || !shell.singular_vertices().is_empty()
    {
        return None;
    }
    let original = shell.compress();
    let limit = options
        .max_edge_length
        .min(KERNEL_EPSILON)
        .min(options.max_additional_deviation);
    let mut candidates = original
        .edges
        .iter()
        .enumerate()
        .filter_map(|(i, e)| {
            if !exact_line(e, &original.vertices) {
                return None;
            }
            let d = distance(
                original.vertices[e.vertices.0],
                original.vertices[e.vertices.1],
            )?;
            (d <= limit).then_some((d, i))
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|(a, i), (b, j)| a.total_cmp(b).then(i.cmp(j)));
    let components = shell.connected_components().len();
    for (d, i) in candidates {
        let (a, b) = original.edges[i].vertices;
        for (keep, remove) in [(a, b), (b, a)] {
            if let Some(result) = contract(&original, i, keep, remove, d, options, components) {
                return Some(result);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Edge, Face, Plane, Wire, builder};
    use rustc_hash::FxHashMap;

    fn split_tetrahedron() -> Option<Shell> {
        let p = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(1e-10, 0.0, 0.0),
        ];
        let vertices = p.map(builder::vertex);
        let mut edges = FxHashMap::<(usize, usize), Edge>::default();
        let mut faces = Vec::new();
        for (polygon, plane) in [
            (vec![0, 2, 1, 4], Plane::new(p[0], p[2], p[1])),
            (vec![0, 4, 1, 3], Plane::new(p[0], p[1], p[3])),
            (vec![0, 3, 2], Plane::new(p[0], p[3], p[2])),
            (vec![1, 2, 3], Plane::new(p[1], p[2], p[3])),
        ] {
            let wire = polygon
                .iter()
                .zip(polygon.iter().cycle().skip(1))
                .map(|(&a, &b)| {
                    let key = (a.min(b), a.max(b));
                    let e = edges
                        .entry(key)
                        .or_insert_with(|| builder::line(&vertices[key.0], &vertices[key.1]));
                    if a < b { e.clone() } else { e.inverse() }
                })
                .collect::<Wire>();
            faces.push(Face::new(vec![wire], Surface::Plane(plane)).ok()?);
        }
        Some(faces.into_iter().collect())
    }

    #[test]
    fn contraction_retains_closed_tetrahedron_and_every_face() -> Result<(), &'static str> {
        let shell = split_tetrahedron().ok_or("tetrahedron")?;
        let before = shell.compress();
        let result = contract_microscopic_planar_edge(
            &shell,
            MicroscopicEdgeOptions {
                max_edge_length: 1e-8,
                max_additional_deviation: 1e-7,
            },
        )
        .ok_or("certified contraction")?;
        let after = result.shell.compress();
        assert_eq!(after.faces.len(), 4);
        assert_eq!(after.edges.len(), 6);
        assert_eq!(after.vertices.len(), 4);
        assert_eq!(result.shell.shell_condition(), ShellCondition::Closed);
        assert_eq!(
            result.shell.singular_vertices(),
            [] as [monstertruck_topology::Vertex<Point3>; 0]
        );
        assert_eq!(result.affected_faces.len(), 2);
        assert!(result.displacement_upper_bound >= 1e-10);
        assert!(result.deviation_upper_bound <= 1e-7);
        assert_eq!(shell.compress().vertices, before.vertices);
        for (a, b) in before.faces.iter().zip(after.faces) {
            assert_eq!(a.orientation, b.orientation);
            match (&a.surface, b.surface) {
                (Surface::Plane(a), Surface::Plane(b)) => assert_eq!(*a, b),
                _ => return Err("plane changed"),
            }
        }
        Ok(())
    }

    #[test]
    fn insufficient_allowance_does_not_contract() -> Result<(), &'static str> {
        let shell = split_tetrahedron().ok_or("tetrahedron")?;
        assert!(
            contract_microscopic_planar_edge(
                &shell,
                MicroscopicEdgeOptions {
                    max_edge_length: 1e-8,
                    max_additional_deviation: 1e-12,
                }
            )
            .is_none()
        );
        Ok(())
    }
}
