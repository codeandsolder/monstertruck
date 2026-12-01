//! Independent bounded geometry correspondence for an observed repeat unit.
//! Shape cells and equal face counts only propose matches. This proof checks
//! oriented carriers, complete curve domains, loop cycles and shared topology
//! under one physical displacement. It does not certify the stretch or end
//! regions of a complete chain.
use crate::brep::{
    BSplineSupport, CurveSupport, FaceLoop, LinearExtrusionSupport, OrientedEdgeUse, SurfaceSupport,
};
use crate::math3::{add, cross, distance, dot, mul, norm, normalize, sub};
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES as TOL;
use serde::Serialize;
use std::collections::BTreeMap;

use super::PeriodicChainPattern;

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct PeriodicRepeatBoundaryProof {
    /// Number of translated face correspondences (excluding the exemplars).
    pub matched_faces: usize,
    /// Maximum certified physical deviation among the compared bounded
    /// curves and support carriers; never a claim about the full solid.
    pub max_residual_mm: f64,
}

#[derive(Default, Debug, PartialEq, Eq)]
pub(super) struct Bijection {
    pub(super) forward: BTreeMap<u64, u64>,
    reverse: BTreeMap<u64, u64>,
}

impl Bijection {
    pub(super) fn insert(&mut self, a: u64, b: u64) -> Option<()> {
        if self.forward.get(&a).is_some_and(|&old| old != b)
            || self.reverse.get(&b).is_some_and(|&old| old != a)
        {
            return None;
        }
        self.forward.insert(a, b);
        self.reverse.insert(b, a);
        Some(())
    }

    fn extend(&mut self, other: Self) -> Option<()> {
        for (a, b) in other.forward {
            self.insert(a, b)?;
        }
        Some(())
    }
}

#[derive(Default, Debug)]
pub(super) struct Correspondence {
    pub(super) faces: Bijection,
    loops: Bijection,
    pub(super) edges: Bijection,
    pub(super) vertices: Bijection,
    pub(super) residual: f64,
    endpoint_residual: f64,
}

impl Correspondence {
    pub(super) fn extend(&mut self, other: Self) -> Option<()> {
        self.faces.extend(other.faces)?;
        self.loops.extend(other.loops)?;
        self.edges.extend(other.edges)?;
        self.vertices.extend(other.vertices)?;
        self.residual = self.residual.max(other.residual);
        self.endpoint_residual = self.endpoint_residual.max(other.endpoint_residual);
        Some(())
    }

    fn same_topology(&self, other: &Self) -> bool {
        self.faces == other.faces
            && self.loops == other.loops
            && self.edges == other.edges
            && self.vertices == other.vertices
    }
}

/// Prefer a unique numerical endpoint correspondence among physically
/// admissible geometric matches. The source fit budget is not a vertex
/// identity radius: a complete tiny face can lie inside that budget.
/// Never break ties between distinct numerically coincident topologies.
pub(super) fn unique_correspondence(
    matches: impl IntoIterator<Item = Correspondence>,
) -> Option<Correspondence> {
    let mut precise = None::<Correspondence>;
    let mut approximate = None::<Correspondence>;
    let mut precise_ambiguous = false;
    let mut approximate_ambiguous = false;
    for candidate in matches {
        let (slot, ambiguous) = if candidate.endpoint_residual <= TOL.periodic_resize_mm {
            (&mut precise, &mut precise_ambiguous)
        } else {
            (&mut approximate, &mut approximate_ambiguous)
        };
        if let Some(previous) = slot {
            *ambiguous |= !previous.same_topology(&candidate);
            // Keep the conservative bound if both paths name the same map.
            previous.residual = previous.residual.max(candidate.residual);
        } else {
            *slot = Some(candidate);
        }
    }
    if precise.is_some() {
        (!precise_ambiguous).then_some(precise).flatten()
    } else {
        (!approximate_ambiguous).then_some(approximate).flatten()
    }
}

fn endpoint_residual(a: &OrientedEdgeUse, b: &OrientedEdgeUse, delta: [f64; 3]) -> f64 {
    distance(add(a.start_mm, delta), b.start_mm).max(distance(add(a.end_mm, delta), b.end_mm))
}

/// A common affine reparameterization of the entire knot vector preserves
/// the basis. Compare normalized knots exactly; no approximate knot equality
/// is used as a geometric error bound.
fn normalized_knots(spline: &BSplineSupport, reverse: bool) -> Option<Vec<f64>> {
    let first = *spline.knots.first()?;
    let last = *spline.knots.last()?;
    let span = last - first;
    if !span.is_finite() || span <= 0. {
        return None;
    }
    let normalize = |knot: f64| {
        if reverse {
            (last - knot) / span
        } else {
            (knot - first) / span
        }
    };
    let mut knots = spline
        .knots
        .iter()
        .copied()
        .map(normalize)
        .collect::<Vec<_>>();
    // Affine normalization must not collapse any authored nonzero span.
    if spline
        .knots
        .windows(2)
        .zip(knots.windows(2))
        .any(|(source, normalized)| {
            source[0].total_cmp(&source[1]).is_eq()
                != normalized[0].total_cmp(&normalized[1]).is_eq()
        })
    {
        return None;
    }
    if reverse {
        knots.reverse();
    }
    Some(knots)
}

/// Positive rational weights and the same basis give a whole-domain bound.
/// Let `r_i = target_weight_i/source_weight_i`. Changing the normalized basis
/// probabilities costs at most diameter * (max(r)-min(r))/min(r), in addition
/// to the largest translated control-point error. Common homogeneous scaling
/// therefore costs exactly zero.
fn spline_residual(
    a: &BSplineSupport,
    b: &BSplineSupport,
    delta: [f64; 3],
    reverse: bool,
) -> Option<f64> {
    a.rational_curve()?;
    b.rational_curve()?;
    let count = a.control_points_mm.len();
    if a.degree != b.degree
        || count != b.control_points_mm.len()
        || normalized_knots(a, false)? != normalized_knots(b, reverse)?
    {
        return None;
    }
    let origin = *a.control_points_mm.first()?;
    let mut radius = 0.0_f64;
    let mut pole_residual = 0.0_f64;
    let mut min_ratio = f64::INFINITY;
    let mut max_ratio = 0.0_f64;
    for (i, &point) in a.control_points_mm.iter().enumerate() {
        let j = if reverse { count - 1 - i } else { i };
        let ratio =
            b.weights.as_ref().map_or(1., |w| w[j]) / a.weights.as_ref().map_or(1., |w| w[i]);
        if !ratio.is_finite() || ratio <= 0. {
            return None;
        }
        min_ratio = min_ratio.min(ratio);
        max_ratio = max_ratio.max(ratio);
        pole_residual = pole_residual.max(distance(add(point, delta), b.control_points_mm[j]));
        radius = radius.max(distance(point, origin));
    }
    let residual = (2. * radius).mul_add((max_ratio - min_ratio) / min_ratio, pole_residual);
    residual.is_finite().then_some(residual)
}

fn line_incidence(edge: &OrientedEdgeUse, origin: [f64; 3], direction: [f64; 3]) -> Option<f64> {
    let axis = normalize(direction, 0.)?;
    Some(
        [edge.start_mm, edge.end_mm]
            .into_iter()
            .map(|p| norm(cross(sub(p, origin), axis)))
            .fold(0., f64::max),
    )
}

fn directed_circle_residual(
    a: &OrientedEdgeUse,
    ca: crate::brep::CircleSupport,
    b: &OrientedEdgeUse,
    cb: crate::brep::CircleSupport,
    delta: [f64; 3],
    tolerance: f64,
) -> Option<f64> {
    use crate::circular_edges::circle_edge_sweep;
    let sa = circle_edge_sweep(a, ca, tolerance)?;
    let sb = circle_edge_sweep(b, cb, tolerance)?;
    let frame = |edge: &OrientedEdgeUse, circle: crate::brep::CircleSupport, sweep: f64| {
        let radial = sub(edge.start_mm, circle.center_mm);
        let x = normalize(
            sub(radial, mul(circle.normal, dot(radial, circle.normal))),
            0.,
        )?;
        let y = mul(normalize(cross(circle.normal, x), 0.)?, sweep.signum());
        Some((x, y))
    };
    let (xa, ya) = frame(a, ca, sa)?;
    let (xb, yb) = frame(b, cb, sb)?;
    // Compare the entire arc at the same normalized traversal fraction. A
    // complementary semicircle has opposite tangent and cannot pass this bound.
    let angle_error = distance(xa, xb) + distance(ya, yb) + (sa.abs() - sb.abs()).abs();
    let center_radius_error =
        distance(add(ca.center_mm, delta), cb.center_mm) + (ca.radius_mm - cb.radius_mm).abs();
    Some(
        ca.radius_mm
            .max(cb.radius_mm)
            .mul_add(angle_error, center_radius_error),
    )
}

fn spline_edge_domain(
    edge: &OrientedEdgeUse,
    spline: &BSplineSupport,
    tolerance: f64,
) -> Option<f64> {
    if edge.start_vertex == edge.end_vertex {
        return None;
    }
    crate::source_edge_locus::directed_spline_trim_residual(
        spline,
        [edge.start_mm, edge.end_mm],
        edge.parameter_forward,
        tolerance,
    )
}

pub(super) fn edge_residual(
    a: &OrientedEdgeUse,
    b: &OrientedEdgeUse,
    delta: [f64; 3],
    tolerance: f64,
) -> Option<f64> {
    let endpoint = endpoint_residual(a, b, delta);
    if endpoint > tolerance || (a.start_vertex == a.end_vertex) != (b.start_vertex == b.end_vertex)
    {
        return None;
    }
    let residual = match (&a.support, &b.support) {
        (CurveSupport::Line(la), CurveSupport::Line(lb)) => {
            endpoint
                + line_incidence(a, la.origin_mm, la.direction)?
                + line_incidence(b, lb.origin_mm, lb.direction)?
        }
        (CurveSupport::Circle(ca), CurveSupport::Circle(cb)) => {
            directed_circle_residual(a, *ca, b, *cb, delta, tolerance)?
        }
        (CurveSupport::BSpline(sa), CurveSupport::BSpline(sb)) => {
            let trim_error =
                spline_edge_domain(a, sa, tolerance)? + spline_edge_domain(b, sb, tolerance)?;
            spline_residual(sa, sb, delta, a.parameter_forward != b.parameter_forward)? + trim_error
        }
        _ => return None,
    }
    .max(endpoint);
    (residual.is_finite() && residual <= tolerance).then_some(residual)
}

fn face_extent(face: &ReducedFace, anchor: [f64; 3]) -> f64 {
    face.loop_edges()
        .map(|edge| {
            let endpoints = distance(anchor, edge.start_mm).max(distance(anchor, edge.end_mm));
            match &edge.support {
                CurveSupport::Circle(c) => {
                    endpoints.max(distance(anchor, c.center_mm) + c.radius_mm)
                }
                CurveSupport::BSpline(s) => s
                    .control_points_mm
                    .iter()
                    .map(|&point| distance(anchor, point))
                    .fold(endpoints, f64::max),
                _ => endpoints,
            }
        })
        .fold(0., f64::max)
}

fn axis_error(a: [f64; 3], b: [f64; 3], allow_reverse: bool) -> Option<f64> {
    let a = normalize(a, 0.)?;
    let b = normalize(b, 0.)?;
    let error = if allow_reverse {
        distance(a, b).min(norm(add(a, b)))
    } else {
        distance(a, b)
    };
    (error <= TOL.solid_direction).then_some(error)
}

fn axis_origin_residual(
    a: [f64; 3],
    ax: [f64; 3],
    b: [f64; 3],
    bx: [f64; 3],
    anchor: [f64; 3],
    delta: [f64; 3],
) -> f64 {
    // Placement origins may slide along an infinite cylinder axis.
    let nearest = |origin, axis, p| add(origin, mul(axis, dot(sub(p, origin), axis)));
    distance(
        add(nearest(a, ax, anchor), delta),
        nearest(b, bx, add(anchor, delta)),
    )
}

/// The geometric carrier is invariant under arbitrary displacement of its
/// generating profile along the sweep. Project into the plane through the
/// comparison anchor; do not compare the author's arbitrary V=0 chart.
fn projected_profile(spline: &BSplineSupport, axis: [f64; 3], anchor: [f64; 3]) -> BSplineSupport {
    let mut profile = spline.clone();
    for point in &mut profile.control_points_mm {
        let local = sub(*point, anchor);
        *point = sub(local, mul(axis, dot(local, axis)));
    }
    profile
}

/// Symmetric square root of the projected circle's transverse shape
/// tensor. For unit sweep axis d, projected normal n_t, and cos=|n·d|,
/// this map is r*(I-dd^T-n_t n_t^T/(1+cos)). Its restriction to the unit
/// circle in d's plane traces the exact projected ellipse. This avoids
/// unstable major-axis selection as the ellipse approaches a circle,
/// and is invariant when the original circle plane is tilted to the
/// opposite side of the sweep.
fn projected_circle_map(
    circle: &crate::brep::CircleSupport,
    axis: [f64; 3],
) -> Option<[[f64; 3]; 3]> {
    let normal = normalize(circle.normal, 0.)?;
    let alignment = dot(normal, axis);
    let radius = circle.radius_mm;
    if alignment.abs() <= TOL.solid_direction || !radius.is_finite() || radius <= 0. {
        return None;
    }
    let transverse = sub(normal, mul(axis, alignment));
    Some(std::array::from_fn(|i| {
        let mut unit = [0.; 3];
        unit[i] = 1.;
        mul(
            sub(
                sub(unit, mul(axis, axis[i])),
                mul(transverse, transverse[i] / (1. + alignment.abs())),
            ),
            radius,
        )
    }))
}

fn projected_circle_residual(
    a: &crate::brep::CircleSupport,
    b: &crate::brep::CircleSupport,
    axes: [[f64; 3]; 2],
    anchors: [[f64; 3]; 2],
    direction: f64,
) -> Option<f64> {
    let [ax, bx] = axes;
    let [origin_a, origin_b] = anchors;
    let center = |p, origin, axis| {
        let local = sub(p, origin);
        sub(local, mul(axis, dot(local, axis)))
    };
    let center_error = distance(
        center(a.center_mm, origin_a, ax),
        center(b.center_mm, origin_b, bx),
    );
    let maps = [projected_circle_map(a, ax)?, projected_circle_map(b, bx)?];
    // Frobenius norm bounds the operator norm of the matrix difference.
    // The shortest rotation mapping the two unit-axis planes costs at
    // most |ax-bx| times the maximum singular value of the target map (r).
    let map_error = maps[0]
        .into_iter()
        .zip(maps[1])
        .map(|(a, b)| distance(a, b))
        .fold(0.0_f64, f64::hypot);
    let error = b.radius_mm.mul_add(direction, center_error + map_error);
    error.is_finite().then_some(error)
}

/// Match complete transverse generating geometry with the same physical
/// outward orientation. A reversal of U or V reverses the chart normal;
/// reversing both preserves it. A common shift of the generating curve
/// along V, including a different shift at each spline pole, does not
/// change the carrier at all.
fn linear_extrusion_residual(
    a: &LinearExtrusionSupport,
    b: &LinearExtrusionSupport,
    anchor: [f64; 3],
    extent: f64,
    delta: [f64; 3],
    same_sense: bool,
) -> Option<f64> {
    let ax = normalize(a.vector_mm, 0.)?;
    let raw_bx = normalize(b.vector_mm, 0.)?;
    let reverse_axis = dot(ax, raw_bx) < 0.;
    let bx = if reverse_axis {
        mul(raw_bx, -1.)
    } else {
        raw_bx
    };
    let direction = axis_error(ax, bx, false)?;
    let target_anchor = add(anchor, delta);
    let profile_error = match (&a.profile, &b.profile) {
        (CurveSupport::BSpline(a), CurveSupport::BSpline(b)) => {
            let a = projected_profile(a, ax, anchor);
            let b = projected_profile(b, bx, target_anchor);
            spline_residual(&a, &b, [0.; 3], reverse_axis ^ !same_sense)?
        }
        (CurveSupport::Circle(a), CurveSupport::Circle(b)) => {
            let positive_a = dot(a.normal, ax) > 0.;
            let positive_b = dot(b.normal, raw_bx) > 0.;
            if (positive_a == positive_b) != same_sense {
                return None;
            }
            projected_circle_residual(a, b, [ax, bx], [anchor, target_anchor], direction)?
        }
        _ => return None,
    };
    // Match the projected profiles at their certified common parameters
    // and the same physical axial station measured from the anchor. All
    // bounded face points have |station| <= extent. No authored profile
    // origin or VECTOR magnitude appears in the carrier-error budget.
    let residual = extent.mul_add(direction, profile_error);
    residual.is_finite().then_some(residual)
}

pub(super) fn carrier_residual(
    a: &ReducedFace,
    b: &ReducedFace,
    delta: [f64; 3],
    tolerance: f64,
) -> Option<f64> {
    let same_sense = a.surface_forward == b.surface_forward;
    if !same_sense
        && !matches!(
            (&a.surface, &b.surface),
            (
                SurfaceSupport::LinearExtrusion(_),
                SurfaceSupport::LinearExtrusion(_)
            )
        )
    {
        return None;
    }
    let anchor = a.loop_edges().next()?.start_mm;
    let extent = face_extent(a, anchor).max(face_extent(b, add(anchor, delta)));
    let residual = match (&a.surface, &b.surface) {
        (SurfaceSupport::Plane(a), SurfaceSupport::Plane(b)) => {
            let direction = axis_error(a.normal, b.normal, false)?;
            let offset = (dot(sub(anchor, a.origin_mm), a.normal)
                - dot(sub(add(anchor, delta), b.origin_mm), b.normal))
            .abs();
            extent.mul_add(direction, offset) + a.max_residual_mm + b.max_residual_mm
        }
        (SurfaceSupport::Cylinder(a), SurfaceSupport::Cylinder(b)) => {
            let direction = axis_error(a.axis, b.axis, true)?;
            let offset = axis_origin_residual(
                a.axis_origin_mm,
                a.axis,
                b.axis_origin_mm,
                b.axis,
                anchor,
                delta,
            );
            (2. * (extent + a.radius_mm)).mul_add(direction, offset)
                + (a.radius_mm - b.radius_mm).abs()
        }
        (SurfaceSupport::Cone(a), SurfaceSupport::Cone(b)) => {
            let direction = axis_error(a.axis, b.axis, false)?;
            let apex = |c: &crate::brep::ConeSupport| {
                sub(
                    c.reference_origin_mm,
                    mul(c.axis, c.reference_radius_mm / c.semi_angle_rad.tan()),
                )
            };
            let length = extent + distance(anchor, apex(a));
            let angle = 2.0_f64.mul_add(direction, (a.semi_angle_rad - b.semi_angle_rad).abs());
            length.mul_add(angle, distance(add(apex(a), delta), apex(b)))
        }
        (SurfaceSupport::Sphere(a), SurfaceSupport::Sphere(b)) => {
            distance(add(a.center_mm, delta), b.center_mm) + (a.radius_mm - b.radius_mm).abs()
        }
        (SurfaceSupport::Torus(a), SurfaceSupport::Torus(b))
            if a.chart_outward == b.chart_outward =>
        {
            let direction = axis_error(a.axis, b.axis, true)?;
            let center_radius_error = distance(add(a.center_mm, delta), b.center_mm)
                + (a.major_radius_mm - b.major_radius_mm).abs()
                + (a.minor_radius_mm - b.minor_radius_mm).abs();
            (2. * (a.major_radius_mm + a.minor_radius_mm)).mul_add(direction, center_radius_error)
                + a.max_residual_mm
                + b.max_residual_mm
        }
        (SurfaceSupport::LinearExtrusion(a), SurfaceSupport::LinearExtrusion(b)) => {
            linear_extrusion_residual(a, b, anchor, extent, delta, same_sense)?
        }
        (SurfaceSupport::SplineExtrusion(a), SurfaceSupport::SplineExtrusion(b)) => {
            spline_residual(&a.profile, &b.profile, delta, false)?
                + distance(a.extrusion_mm, b.extrusion_mm)
                + a.max_residual_mm
                + b.max_residual_mm
        }
        _ => return None,
    };
    (residual.is_finite() && residual <= tolerance).then_some(residual)
}

pub(super) fn oriented_loop(wire: &FaceLoop) -> Vec<OrientedEdgeUse> {
    let mut edges = wire.edges.clone();
    if !wire.orientation {
        edges.reverse();
        for edge in &mut edges {
            std::mem::swap(&mut edge.start_mm, &mut edge.end_mm);
            std::mem::swap(&mut edge.start_vertex, &mut edge.end_vertex);
            edge.parameter_forward = !edge.parameter_forward;
        }
    }
    edges
}

fn loop_correspondence(
    a: &FaceLoop,
    b: &FaceLoop,
    delta: [f64; 3],
    tolerance: f64,
) -> Option<Correspondence> {
    if a.outer != b.outer || a.edges.len() != b.edges.len() || a.edges.is_empty() {
        return None;
    }
    let (a_id, b_id) = (a.bound_id, b.bound_id);
    let a = oriented_loop(a);
    let b = oriented_loop(b);
    unique_correspondence((0..b.len()).filter_map(|offset| {
        let mut proof = Correspondence::default();
        proof.loops.insert(a_id, b_id)?;
        for (i, edge) in a.iter().enumerate() {
            let target = &b[(offset + i) % b.len()];
            let residual = edge_residual(edge, target, delta, tolerance)?;
            proof.residual = proof.residual.max(residual);
            proof.endpoint_residual = proof
                .endpoint_residual
                .max(endpoint_residual(edge, target, delta));
            proof.edges.insert(edge.edge_id, target.edge_id)?;
            proof
                .vertices
                .insert(edge.start_vertex, target.start_vertex)?;
            proof.vertices.insert(edge.end_vertex, target.end_vertex)?;
        }
        Some(proof)
    }))
}

fn face_correspondence(
    a: &ReducedFace,
    b: &ReducedFace,
    delta: [f64; 3],
    tolerance: f64,
) -> Option<Correspondence> {
    if a.loops.len() != b.loops.len() {
        return None;
    }
    let anchor = add(a.loop_edges().next()?.start_mm, delta);
    if !b.loop_edges().any(|edge| {
        distance(edge.start_mm, anchor) <= tolerance || distance(edge.end_mm, anchor) <= tolerance
    }) {
        return None;
    }
    let mut proof = Correspondence {
        residual: carrier_residual(a, b, delta, tolerance)?,
        ..Default::default()
    };
    proof.faces.insert(a.id, b.id)?;
    for wire in &a.loops {
        let candidate = unique_correspondence(
            b.loops
                .iter()
                .filter_map(|target| loop_correspondence(wire, target, delta, tolerance)),
        )?;
        proof.extend(candidate)?;
    }
    Some(proof)
}

pub(super) fn patch_correspondence(
    solid: &ReducedSolid,
    a: &[u64],
    b: &[u64],
    delta: [f64; 3],
    tolerance: f64,
) -> Option<f64> {
    Some(match_patch(solid, solid, a, b, delta, tolerance)?.residual)
}

pub(super) fn match_patch(
    source: &ReducedSolid,
    target: &ReducedSolid,
    a: &[u64],
    b: &[u64],
    delta: [f64; 3],
    tolerance: f64,
) -> Option<Correspondence> {
    if a.len() != b.len() {
        return None;
    }
    let mut proof = Correspondence::default();
    for &id in a {
        let face = source.face(id)?;
        let candidate = unique_correspondence(
            b.iter()
                .filter_map(|&id| face_correspondence(face, target.face(id)?, delta, tolerance)),
        )?;
        proof.extend(candidate)?;
    }
    (proof.faces.forward.len() == a.len()).then_some(proof)
}

pub(super) fn prove_repeat(
    solid: &ReducedSolid,
    chain: &PeriodicChainPattern,
) -> Option<PeriodicRepeatBoundaryProof> {
    let tolerance = solid.recovery_tolerance_mm();
    let sites = &chain.site_face_ids;
    let interior = if sites.len() > 4 {
        &sites[2..sites.len() - 2]
    } else {
        sites.as_slice()
    };
    let mut proof = PeriodicRepeatBoundaryProof {
        matched_faces: 0,
        max_residual_mm: 0.,
    };
    for groups in [interior, chain.gap_face_ids.as_slice()] {
        let (reference, others) = groups.split_first()?;
        for (i, target) in others.iter().enumerate() {
            let shift = chain.pitch_mm * crate::numeric::exact_usize_to_f64(i + 1)?;
            let residual =
                patch_correspondence(solid, reference, target, mul(chain.axis, shift), tolerance)?;
            proof.matched_faces += reference.len();
            proof.max_residual_mm = proof.max_residual_mm.max(residual);
        }
    }
    // A site and its neighboring gap may be individually isomorphic while
    // naming different weld partners on their common seam. Certify the
    // combined two-site window as one graph, at the same lattice displacement.
    // These are overlapping checks, not additional distinct face matches.
    let first = sites.len().saturating_sub(interior.len()) / 2;
    let window = |i: usize| {
        sites[i]
            .iter()
            .chain(&chain.gap_face_ids[i])
            .chain(&sites[i + 1])
            .copied()
            .collect::<Vec<_>>()
    };
    if interior.len() >= 3 {
        let reference = window(first);
        for i in 1..interior.len() - 1 {
            let shift = chain.pitch_mm * crate::numeric::exact_usize_to_f64(i)?;
            let residual = patch_correspondence(
                solid,
                &reference,
                &window(first + i),
                mul(chain.axis, shift),
                tolerance,
            )?;
            proof.max_residual_mm = proof.max_residual_mm.max(residual);
        }
    }
    (proof.matched_faces > 0).then_some(proof)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::CircleSupport;

    fn edge(
        support: CurveSupport,
        start: [f64; 3],
        end: [f64; 3],
        forward: bool,
    ) -> OrientedEdgeUse {
        OrientedEdgeUse {
            oriented_edge_id: 1,
            edge_id: 2,
            curve_id: 3,
            curve_same_sense: forward,
            parameter_forward: forward,
            start_vertex: 4,
            end_vertex: 5,
            start_mm: start,
            end_mm: end,
            support,
        }
    }

    #[test]
    fn small_loop_identity_is_not_the_source_fit_allowance() -> anyhow::Result<()> {
        use crate::brep::LineSupport;
        let points = [
            [0., 0., 0.],
            [0.004, 0., 0.],
            [0.004, 0.003, 0.],
            [0., 0.003, 0.],
        ];
        let mut edges = Vec::new();
        for (i, &start) in points.iter().enumerate() {
            let j = (i + 1) % points.len();
            let end = points[j];
            let direction = normalize(sub(end, start), 0.)
                .ok_or_else(|| anyhow::anyhow!("nonzero test side"))?;
            let mut item = edge(
                CurveSupport::Line(LineSupport {
                    origin_mm: start,
                    direction,
                }),
                start,
                end,
                true,
            );
            item.edge_id = u64::try_from(i)? + 10;
            item.start_vertex = u64::try_from(i)? + 20;
            item.end_vertex = u64::try_from(j)? + 20;
            edges.push(item);
        }
        let source = FaceLoop {
            bound_id: 1,
            loop_id: 2,
            outer: true,
            orientation: true,
            edges,
        };
        let mut target = source.clone();
        let delta = [50., 10., 2.];
        target.bound_id += 100;
        for item in &mut target.edges {
            item.edge_id += 100;
            item.start_vertex += 100;
            item.end_vertex += 100;
            item.start_mm = add(item.start_mm, delta);
            item.end_mm = add(item.end_mm, delta);
            if let CurveSupport::Line(line) = &mut item.support {
                line.origin_mm = add(line.origin_mm, delta);
            }
        }
        target.edges.rotate_left(2);
        let proof = loop_correspondence(&source, &target, delta, 0.01)
            .ok_or_else(|| anyhow::anyhow!("tiny loop correspondence refused"))?;
        assert_eq!(proof.edges.forward.get(&10), Some(&110));
        assert!(proof.endpoint_residual <= 1e-12);
        let mut other = proof;
        other
            .faces
            .insert(1, 2)
            .ok_or_else(|| anyhow::anyhow!("first map"))?;
        let mut conflicting = Correspondence::default();
        conflicting
            .faces
            .insert(1, 3)
            .ok_or_else(|| anyhow::anyhow!("second map"))?;
        assert!(unique_correspondence([other, conflicting]).is_none());
        Ok(())
    }

    #[test]
    fn directed_arc_certificate_rejects_complementary_semicircle() -> anyhow::Result<()> {
        let delta = [3., 4., 5.];
        let circle = CircleSupport {
            center_mm: [0.; 3],
            radius_mm: 2.,
            normal: [0., 0., 1.],
            x_direction: [1., 0., 0.],
        };
        let a = edge(
            CurveSupport::Circle(circle),
            [2., 0., 0.],
            [-2., 0., 0.],
            true,
        );
        let mut b = edge(
            CurveSupport::Circle(CircleSupport {
                center_mm: delta,
                ..circle
            }),
            add(a.start_mm, delta),
            add(a.end_mm, delta),
            true,
        );
        let residual = edge_residual(&a, &b, delta, 0.01)
            .ok_or_else(|| anyhow::anyhow!("translated semicircle refused"))?;
        assert!(residual <= 1e-12);
        b.parameter_forward = false;
        assert!(edge_residual(&a, &b, delta, 0.01).is_none());
        Ok(())
    }

    #[test]
    fn linear_extrusion_carrier_uses_direction_not_parameter_scale() -> anyhow::Result<()> {
        let delta = [3., 4., 5.];
        let spline = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [1., 1., 0.], [2., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1., 0.7, 1.]),
        };
        let source = LinearExtrusionSupport {
            profile: CurveSupport::BSpline(spline.clone()),
            vector_mm: [0., 0., 0.1],
            swept_curve_id: 1,
        };
        let mut profile = spline;
        profile
            .control_points_mm
            .iter_mut()
            .for_each(|p| *p = add(*p, delta));
        let mut target = LinearExtrusionSupport {
            profile: CurveSupport::BSpline(profile.clone()),
            vector_mm: [0., 0., 100.],
            swept_curve_id: 2,
        };
        let residual = linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, true)
            .ok_or_else(|| anyhow::anyhow!("translated linear sweep refused"))?;
        assert!(residual <= 1e-12);
        // A different V=0 profile may vary along the sweep at every
        // pole. It represents the same infinite carrier.
        for (point, z) in profile.control_points_mm.iter_mut().zip([11., -7., 3.]) {
            point[2] += z;
        }
        target.profile = CurveSupport::BSpline(profile.clone());
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, true)
                .is_some_and(|r| r <= 1e-12)
        );
        target.vector_mm[2] = -100.;
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, true)
                .is_none_or(|r| r > 0.01)
        );
        // Reversing V and FACE_SURFACE.same_sense preserves orientation.
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, false)
                .is_some_and(|r| r <= 1e-12)
        );
        // Reversing both parameter directions also preserves orientation.
        let mut reversed = profile.clone();
        reversed.control_points_mm.reverse();
        if let Some(weights) = &mut reversed.weights {
            weights.reverse();
        }
        target.profile = CurveSupport::BSpline(reversed);
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, true)
                .is_some_and(|r| r <= 1e-12)
        );
        target.vector_mm[2] = 100.;
        profile.control_points_mm[1][1] += 0.1;
        target.profile = CurveSupport::BSpline(profile);
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, true)
                .is_some_and(|r| r > 0.01)
        );
        Ok(())
    }

    #[test]
    fn native_circle_sweep_compares_projected_ellipse_not_authored_plane() -> anyhow::Result<()> {
        let delta = [3., 4., 5.];
        let circle = CircleSupport {
            center_mm: [1., 2., 3.],
            normal: [0.6, 0., 0.8],
            x_direction: [0., 1., 0.],
            radius_mm: 2.,
        };
        let source = LinearExtrusionSupport {
            profile: CurveSupport::Circle(circle),
            vector_mm: [0., 0., 1.],
            swept_curve_id: 1,
        };
        let mut target_circle = circle;
        target_circle.center_mm = add(add(circle.center_mm, delta), [0., 0., -37.]);
        target_circle.normal[0] = -0.6;
        let mut target = LinearExtrusionSupport {
            profile: CurveSupport::Circle(target_circle),
            vector_mm: [0., 0., 100.],
            swept_curve_id: 2,
        };
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, true)
                .is_some_and(|r| r <= 1e-12)
        );
        target.vector_mm[2] = -100.;
        assert!(linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, true).is_none());
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, false)
                .is_some_and(|r| r <= 1e-12)
        );
        target_circle.normal = [0., 0., 1.];
        target.profile = CurveSupport::Circle(target_circle);
        assert!(
            linear_extrusion_residual(&source, &target, [0.; 3], 10., delta, false)
                .is_some_and(|r| r >= 0.39)
        );
        Ok(())
    }

    #[test]
    fn rational_curve_certificate_checks_the_entire_domain() -> anyhow::Result<()> {
        let delta = [3., 4., 5.];
        let spline = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[0., 0., 0.], [1., 1., 0.], [2., 0., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1., 0.7, 1.]),
        };
        let a = edge(
            CurveSupport::BSpline(spline.clone()),
            [0.; 3],
            [2., 0., 0.],
            true,
        );
        let mut translated = spline;
        translated
            .control_points_mm
            .iter_mut()
            .for_each(|p| *p = add(*p, delta));
        translated.knots = vec![2., 2., 2., 5., 5., 5.];
        translated.weights = Some(vec![2., 1.4, 2.]);
        let mut b = edge(
            CurveSupport::BSpline(translated.clone()),
            add(a.start_mm, delta),
            add(a.end_mm, delta),
            true,
        );
        let residual = edge_residual(&a, &b, delta, 0.01)
            .ok_or_else(|| anyhow::anyhow!("translated rational curve refused"))?;
        assert!(residual <= 1e-12);
        translated.control_points_mm[1][1] += 0.1;
        b.support = CurveSupport::BSpline(translated);
        assert!(edge_residual(&a, &b, delta, 0.01).is_none());
        Ok(())
    }
}
