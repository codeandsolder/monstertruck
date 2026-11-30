use super::{
    DIR_TOL, SheetCylinderPair, SheetPatchAdjacency, SheetPatchId, SheetPlanePair, normalize,
    patch_linear_index,
};
use crate::brep::{CurveSupport, OrientedEdgeUse};
use crate::circular_edges::{circle_edge_sweep, directional_sweep, normalize_circular_edge};
use crate::math3::{add, cross, distance, dot, mul, norm, sub};
use crate::reduced_brep::ReducedSolid;
use monstertruck_geometry::{
    analytic_curve_incidence::{CircularArcFrame, certify_circular_arc_coverage},
    prelude::{BoundedCurve, Point3, Vector3},
};
use serde::Serialize;
use std::collections::{BTreeSet, HashMap, VecDeque};

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct SheetReferenceSkin {
    pub face_ids: Vec<u64>,
    pub patches: Vec<SheetReferencePatch>,
    pub unique_edges: usize,
    pub boundary_loops: Vec<SheetReferenceLoop>,
    pub internal_seams: Vec<SheetReferenceCurve>,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct SheetReferencePatch {
    pub patch: SheetPatchId,
    pub source_face_id: u64,
    pub paired_face_id: u64,
    pub surface: SheetReferenceSurface,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SheetReferenceSurface {
    Plane {
        normal: [f64; 3],
        offset_mm: f64,
        paired_offset_mm: f64,
    },
    Cylinder {
        axis_origin_mm: [f64; 3],
        axis: [f64; 3],
        radius_mm: f64,
        paired_radius_mm: f64,
    },
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct SheetReferenceLoop {
    pub curves: Vec<SheetReferenceCurve>,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SheetReferenceCurve {
    Line {
        source_edge_id: u64,
        patches: Vec<SheetPatchId>,
        start_mm: [f64; 3],
        end_mm: [f64; 3],
    },
    CircleArc {
        source_edge_id: u64,
        patches: Vec<SheetPatchId>,
        center_mm: [f64; 3],
        normal: [f64; 3],
        radius_mm: f64,
        start_mm: [f64; 3],
        end_mm: [f64; 3],
        sweep_angle_rad: f64,
    },
    EllipseArc {
        source_edge_id: u64,
        patches: Vec<SheetPatchId>,
        center_mm: [f64; 3],
        u_axis_mm: [f64; 3],
        v_axis_mm: [f64; 3],
        start_angle_rad: f64,
        sweep_angle_rad: f64,
        start_mm: [f64; 3],
        end_mm: [f64; 3],
    },
}

pub(super) fn recover_reference_skin(
    plane_pairs: &[SheetPlanePair],
    cylinder_pairs: &[SheetCylinderPair],
    adjacency: &[SheetPatchAdjacency],
    face_edges: &HashMap<u64, Vec<u64>>,
    solid: &ReducedSolid,
) -> Option<SheetReferenceSkin> {
    let first = select_skin_faces(plane_pairs, cylinder_pairs, adjacency)?;
    let second = complementary_skin(&first, plane_pairs, cylinder_pairs)?;

    [first, second]
        .into_iter()
        .filter_map(|skin| {
            build_reference_skin(&skin, plane_pairs, cylinder_pairs, face_edges, solid)
        })
        .min_by_key(|skin| {
            (
                skin.unique_edges,
                skin.boundary_loops
                    .iter()
                    .map(|loop_| loop_.curves.len())
                    .sum::<usize>(),
                skin.internal_seams.len(),
            )
        })
}

fn complementary_skin(
    skin: &[(SheetPatchId, usize, u64)],
    plane_pairs: &[SheetPlanePair],
    cylinder_pairs: &[SheetCylinderPair],
) -> Option<Vec<(SheetPatchId, usize, u64)>> {
    skin.iter()
        .map(|&(patch, side, _)| {
            if side > 1 {
                return None;
            }
            let other_side = 1 - side;
            let face = match patch {
                SheetPatchId::Plane(index) => {
                    let pair = plane_pairs.get(index)?;
                    [pair.negative_face_id, pair.positive_face_id][other_side]
                }
                SheetPatchId::Cylinder(index) => {
                    let pair = cylinder_pairs.get(index)?;
                    [pair.inner_face_id, pair.outer_face_id][other_side]
                }
            };
            Some((patch, other_side, face))
        })
        .collect()
}

#[expect(
    clippy::too_many_lines,
    reason = "topology recovery keeps sequential fail-closed proof stages explicit for auditability"
)]
fn build_reference_skin(
    skin: &[(SheetPatchId, usize, u64)],
    plane_pairs: &[SheetPlanePair],
    cylinder_pairs: &[SheetCylinderPair],
    face_edges: &HashMap<u64, Vec<u64>>,
    solid: &ReducedSolid,
) -> Option<SheetReferenceSkin> {
    let mut face_to_patch = HashMap::<u64, (SheetPatchId, usize)>::new();
    let mut patch_side = HashMap::<SheetPatchId, usize>::new();
    let mut patches = Vec::with_capacity(skin.len());
    let mut face_ids = Vec::with_capacity(skin.len());

    for &(patch, side, face_id) in skin {
        if side > 1
            || face_to_patch.insert(face_id, (patch, side)).is_some()
            || patch_side.insert(patch, side).is_some()
        {
            return None;
        }
        face_ids.push(face_id);
        let (paired_face_id, surface) = match patch {
            SheetPatchId::Plane(patch_index) => {
                let pair = plane_pairs.get(patch_index)?;
                let offsets = [
                    f64::mul_add(pair.separation_mm, -0.5, pair.mid_offset_mm),
                    f64::mul_add(pair.separation_mm, 0.5, pair.mid_offset_mm),
                ];
                let faces = [pair.negative_face_id, pair.positive_face_id];
                (
                    faces[1 - side],
                    SheetReferenceSurface::Plane {
                        normal: pair.normal,
                        offset_mm: offsets[side],
                        paired_offset_mm: offsets[1 - side],
                    },
                )
            }
            SheetPatchId::Cylinder(patch_index) => {
                let pair = cylinder_pairs.get(patch_index)?;
                let faces = [pair.inner_face_id, pair.outer_face_id];
                let radii = [pair.inner_radius_mm, pair.outer_radius_mm];
                (
                    faces[1 - side],
                    SheetReferenceSurface::Cylinder {
                        axis_origin_mm: pair.axis_origin_mm,
                        axis: pair.axis,
                        radius_mm: radii[side],
                        paired_radius_mm: radii[1 - side],
                    },
                )
            }
        };
        patches.push(SheetReferencePatch {
            patch,
            source_face_id: face_id,
            paired_face_id,
            surface,
        });
    }

    let edges: HashMap<_, _> = skin
        .iter()
        .flat_map(|&(_, _, id)| solid.face(id).into_iter())
        .flat_map(|face| face.loop_edges())
        .map(|edge| (edge.edge_id, edge))
        .collect();
    let mut edge_patches = HashMap::<u64, Vec<SheetPatchId>>::new();
    for &(patch, _, face_id) in skin {
        for &edge in face_edges.get(&face_id)? {
            edge_patches.entry(edge).or_default().push(patch);
        }
    }
    if edge_patches
        .values()
        .any(|patches| patches.is_empty() || patches.len() > 2)
    {
        return None;
    }

    let boundary_edges = edge_patches
        .iter()
        .filter_map(|(&edge, patches)| (patches.len() == 1).then_some(edge))
        .collect::<BTreeSet<_>>();
    let internal_edges = edge_patches
        .iter()
        .filter_map(|(&edge, patches)| (patches.len() == 2).then_some(edge))
        .collect::<BTreeSet<_>>();
    if boundary_edges.is_empty() {
        return None;
    }

    let mut vertex_edges = HashMap::<u64, Vec<u64>>::new();
    for &edge in &boundary_edges {
        let record = edges.get(&edge)?;
        let (start, end) = (record.start_vertex, record.end_vertex);
        vertex_edges.entry(start).or_default().push(edge);
        vertex_edges.entry(end).or_default().push(edge);
    }
    if vertex_edges.values().any(|edges| edges.len() != 2) {
        return None;
    }

    let mut unused = boundary_edges;
    let mut boundary_loops = Vec::new();
    while let Some(&first_edge) = unused.iter().next() {
        let first = edges.get(&first_edge)?;
        let (first_start, first_end) = (first.start_vertex, first.end_vertex);
        let start_vertex = first_start.min(first_end);
        let mut current_vertex = start_vertex;
        let mut current_edge = first_edge;
        let mut curves = Vec::new();

        loop {
            if !unused.remove(&current_edge) {
                return None;
            }
            let record = edges.get(&current_edge)?;
            let (edge_start, edge_end) = (record.start_vertex, record.end_vertex);
            let next_vertex = if edge_start == current_vertex {
                edge_end
            } else if edge_end == current_vertex {
                edge_start
            } else {
                return None;
            };
            curves.push(reference_curve(
                record,
                current_vertex,
                next_vertex,
                edge_patches.get(&current_edge)?,
                &patch_side,
                cylinder_pairs,
                solid.recovery_tolerance_mm(),
            )?);

            current_vertex = next_vertex;
            if current_vertex == start_vertex {
                break;
            }
            let next = vertex_edges
                .get(&current_vertex)?
                .iter()
                .copied()
                .filter(|edge| unused.contains(edge))
                .collect::<Vec<_>>();
            if next.len() != 1 {
                return None;
            }
            current_edge = next[0];
        }
        boundary_loops.push(SheetReferenceLoop { curves });
    }
    boundary_loops.sort_by_key(|loop_| std::cmp::Reverse(loop_.curves.len()));

    let mut internal_seams = Vec::with_capacity(internal_edges.len());
    for edge in internal_edges {
        let record = edges.get(&edge)?;
        let (start, end) = (record.start_vertex, record.end_vertex);
        internal_seams.push(reference_curve(
            record,
            start,
            end,
            edge_patches.get(&edge)?,
            &patch_side,
            cylinder_pairs,
            solid.recovery_tolerance_mm(),
        )?);
    }
    internal_seams.sort_by_key(reference_curve_source_edge);

    Some(SheetReferenceSkin {
        face_ids,
        patches,
        unique_edges: edge_patches.len(),
        boundary_loops,
        internal_seams,
    })
}

const fn reference_curve_source_edge(curve: &SheetReferenceCurve) -> u64 {
    match curve {
        SheetReferenceCurve::Line { source_edge_id, .. }
        | SheetReferenceCurve::CircleArc { source_edge_id, .. }
        | SheetReferenceCurve::EllipseArc { source_edge_id, .. } => *source_edge_id,
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "topology recovery keeps sequential fail-closed proof stages explicit for auditability"
)]
fn reference_curve(
    record: &OrientedEdgeUse,
    traversal_start: u64,
    traversal_end: u64,
    patches: &[SheetPatchId],
    patch_side: &HashMap<SheetPatchId, usize>,
    cylinder_pairs: &[SheetCylinderPair],
    tolerance_mm: f64,
) -> Option<SheetReferenceCurve> {
    let mut edge = record.clone();
    if traversal_start != edge.start_vertex || traversal_end != edge.end_vertex {
        if traversal_start != edge.end_vertex || traversal_end != edge.start_vertex {
            return None;
        }
        std::mem::swap(&mut edge.start_vertex, &mut edge.end_vertex);
        std::mem::swap(&mut edge.start_mm, &mut edge.end_mm);
        edge.parameter_forward = !edge.parameter_forward;
    }
    if matches!(edge.support, CurveSupport::Line(_)) {
        return Some(SheetReferenceCurve::Line {
            source_edge_id: edge.edge_id,
            patches: patches.to_vec(),
            start_mm: edge.start_mm,
            end_mm: edge.end_mm,
        });
    }
    if let Some(circle_edge) = normalize_circular_edge(&edge, None, tolerance_mm)
        && let CurveSupport::Circle(circle) = circle_edge.support
    {
        return Some(SheetReferenceCurve::CircleArc {
            source_edge_id: edge.edge_id,
            patches: patches.to_vec(),
            center_mm: circle.center_mm,
            normal: circle.normal,
            radius_mm: circle.radius_mm,
            start_mm: edge.start_mm,
            end_mm: edge.end_mm,
            sweep_angle_rad: circle_edge_sweep(&circle_edge, circle, tolerance_mm)?,
        });
    }
    reference_ellipse_seam(&edge, patches, patch_side, cylinder_pairs, tolerance_mm)
}

/// Equal-radius intersecting cylinder carriers have planar elliptical
/// intersection branches, including oblique angles. Prove the whole source
/// spline on a proposed branch by reducing it to the common circle proof.
fn reference_ellipse_seam(
    edge: &OrientedEdgeUse,
    patches: &[SheetPatchId],
    patch_side: &HashMap<SheetPatchId, usize>,
    cylinder_pairs: &[SheetCylinderPair],
    tolerance_mm: f64,
) -> Option<SheetReferenceCurve> {
    let [
        SheetPatchId::Cylinder(first),
        SheetPatchId::Cylinder(second),
    ] = patches
    else {
        return None;
    };
    let pairs = [cylinder_pairs.get(*first)?, cylinder_pairs.get(*second)?];
    let sides = [*patch_side.get(&patches[0])?, *patch_side.get(&patches[1])?];
    let [a, b] = pairs.map(|pair| pair.axis);
    let radii = std::array::from_fn::<_, 2, _>(|i| {
        [pairs[i].inner_radius_mm, pairs[i].outer_radius_mm][sides[i]]
    });
    let radius = f64::midpoint(radii[0], radii[1]);
    let (center, gap) =
        closest_axis_intersection(pairs[0].axis_origin_mm, a, pairs[1].axis_origin_mm, b)?;
    let carrier_error = 0.5 * (gap + (radii[0] - radii[1]).abs());
    let budget = tolerance_mm - carrier_error;
    if budget <= 0.0 || radius <= 0.0 {
        return None;
    }
    let transverse = normalize(cross(a, b))?;
    let mut candidates = [-1.0, 1.0].into_iter().filter_map(|sign| {
        let major_direction = normalize(add(a, mul(b, sign)))?;
        let amplification = 1.0 / norm(cross(major_direction, a));
        let major = radius * amplification;
        let ellipse = EllipseFrame {
            center,
            major_direction,
            transverse,
            radius,
            amplification,
        };
        let (start_angle_rad, sweep_angle_rad) = ellipse.prove(edge, budget)?;
        Some(SheetReferenceCurve::EllipseArc {
            source_edge_id: edge.edge_id,
            patches: patches.to_vec(),
            center_mm: center,
            u_axis_mm: mul(major_direction, major),
            v_axis_mm: mul(transverse, radius),
            start_angle_rad,
            sweep_angle_rad,
            start_mm: edge.start_mm,
            end_mm: edge.end_mm,
        })
    });
    let candidate = candidates.next()?;
    candidates.next().is_none().then_some(candidate)
}

struct EllipseFrame {
    center: [f64; 3],
    major_direction: [f64; 3],
    transverse: [f64; 3],
    radius: f64,
    amplification: f64,
}

impl EllipseFrame {
    fn prove(&self, edge: &OrientedEdgeUse, budget: f64) -> Option<(f64, f64)> {
        let CurveSupport::BSpline(spline) = &edge.support else {
            return None;
        };
        let normal = normalize(cross(self.major_direction, self.transverse))?;
        let to_circle = |p: [f64; 3]| {
            let delta = sub(p, self.center);
            [
                dot(delta, self.major_direction) / self.amplification,
                dot(delta, self.transverse),
                dot(delta, normal),
            ]
        };
        let mut mapped = spline.clone();
        mapped
            .control_points_mm
            .iter_mut()
            .for_each(|p| *p = to_circle(*p));
        let curve = mapped.rational_curve()?;
        let tolerance = budget / self.amplification;
        let front = curve.front();
        let back = curve.back();
        let start = to_circle(edge.start_mm);
        let end = to_circle(edge.end_mm);
        let endpoints = if edge.parameter_forward {
            [front, back]
        } else {
            [back, front]
        };
        let endpoint_error = endpoints
            .into_iter()
            .zip([start, end])
            .map(|(p, q)| distance([p.x, p.y, p.z], q))
            .fold(0.0, f64::max);
        if endpoint_error > tolerance {
            return None;
        }
        let frame = CircularArcFrame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vector3::unit_z(),
            self.radius,
            front,
            tolerance,
        )?;
        let coverage = certify_circular_arc_coverage(&curve, frame)?;
        let start_angle = start[1].atan2(start[0]);
        let end_angle = end[1].atan2(end[0]);
        let sweep = directional_sweep(
            start_angle,
            end_angle,
            coverage.forward == edge.parameter_forward,
            edge.start_vertex == edge.end_vertex,
        );
        let source_phase = endpoints[0].y.atan2(endpoints[0].x);
        let phase_chord = 2.0 * self.radius * ((source_phase - start_angle) * 0.5).sin().abs();
        let trim_error = phase_chord + (sweep.abs() - coverage.sweep_rad).abs() * self.radius;
        let registered_endpoint_error = [start, end]
            .into_iter()
            .zip([start_angle, end_angle])
            .map(|(p, angle)| {
                distance(
                    p,
                    [self.radius * angle.cos(), self.radius * angle.sin(), 0.0],
                )
            })
            .fold(0.0, f64::max);
        (coverage.max_deviation_mm + trim_error <= tolerance
            && registered_endpoint_error <= tolerance)
            .then_some((start_angle, sweep))
    }
}

pub(super) fn closest_axis_intersection(
    first_origin: [f64; 3],
    first_axis: [f64; 3],
    second_origin: [f64; 3],
    second_axis: [f64; 3],
) -> Option<([f64; 3], f64)> {
    let b = dot(first_axis, second_axis);
    let cross_axis = cross(first_axis, second_axis);
    let denominator = dot(cross_axis, cross_axis);
    if !denominator.is_finite() || denominator <= DIR_TOL {
        return None;
    }
    let delta = sub(first_origin, second_origin);
    let d = dot(first_axis, delta);
    let e = dot(second_axis, delta);
    let first_t = b.mul_add(e, -d) / denominator;
    let second_t = (-b).mul_add(d, e) / denominator;
    let first_point = add(first_origin, mul(first_axis, first_t));
    let second_point = add(second_origin, mul(second_axis, second_t));
    let midpoint = [
        f64::midpoint(first_point[0], second_point[0]),
        f64::midpoint(first_point[1], second_point[1]),
        f64::midpoint(first_point[2], second_point[2]),
    ];
    Some((midpoint, distance(first_point, second_point)))
}

fn select_skin_faces(
    plane_pairs: &[SheetPlanePair],
    cylinder_pairs: &[SheetCylinderPair],
    adjacency: &[SheetPatchAdjacency],
) -> Option<Vec<(SheetPatchId, usize, u64)>> {
    let plane_count = plane_pairs.len();
    let patch_count = plane_count + cylinder_pairs.len();
    if patch_count == 0 {
        return None;
    }
    let mut graph = vec![Vec::<(usize, bool)>::new(); patch_count];
    for edge in adjacency {
        let a = patch_linear_index(edge.patch_a, plane_count);
        let b = patch_linear_index(edge.patch_b, plane_count);
        if a >= patch_count || b >= patch_count {
            return None;
        }
        graph[a].push((b, edge.crossed_source_sides));
        graph[b].push((a, edge.crossed_source_sides));
    }

    let mut side = vec![None::<usize>; patch_count];
    side[0] = Some(0);
    let mut queue = VecDeque::from([0usize]);
    while let Some(patch) = queue.pop_front() {
        let current = side[patch]?;
        for &(neighbor, crossed) in &graph[patch] {
            let expected = current ^ usize::from(crossed);
            match side[neighbor] {
                Some(existing) if existing != expected => return None,
                Some(_) => {}
                None => {
                    side[neighbor] = Some(expected);
                    queue.push_back(neighbor);
                }
            }
        }
    }
    if side.iter().any(Option::is_none) {
        return None;
    }

    let mut out = Vec::with_capacity(patch_count);
    for (index, selected) in side.into_iter().enumerate() {
        let selected = selected?;
        if index < plane_count {
            let pair = &plane_pairs[index];
            let faces = [pair.negative_face_id, pair.positive_face_id];
            out.push((SheetPatchId::Plane(index), selected, faces[selected]));
        } else {
            let cylinder_index = index - plane_count;
            let pair = &cylinder_pairs[cylinder_index];
            let faces = [pair.inner_face_id, pair.outer_face_id];
            out.push((
                SheetPatchId::Cylinder(cylinder_index),
                selected,
                faces[selected],
            ));
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::BSplineSupport;
    use std::f64::consts::{FRAC_1_SQRT_2, PI};

    /// Construct two rational quadratic spans from the exact oblique ellipse.
    /// Source geometry, direction and trim endpoints are independent of recovery.
    fn ellipse_edge(
        axis_angle: f64,
        sign: f64,
    ) -> anyhow::Result<([SheetCylinderPair; 2], OrientedEdgeUse)> {
        let a = [1., 0., 0.];
        let b = [axis_angle.cos(), axis_angle.sin(), 0.];
        let center = [3., -2., 5.];
        let radius = 2.;
        let direction =
            normalize(add(a, mul(b, sign))).ok_or_else(|| anyhow::anyhow!("axis bisector"))?;
        let u = mul(direction, radius / norm(cross(direction, a)));
        let v = [0., 0., radius];
        let poles = [u, add(u, v), v, sub(v, u), mul(u, -1.)].map(|p| add(center, p));
        let pair = |axis| SheetCylinderPair {
            inner_face_id: 1,
            outer_face_id: 2,
            inner_radius_mm: radius,
            outer_radius_mm: radius + 0.3,
            mid_radius_mm: radius + 0.15,
            axis_origin_mm: center,
            axis,
        };
        Ok((
            [pair(a), pair(b)],
            OrientedEdgeUse {
                oriented_edge_id: 4,
                edge_id: 3,
                curve_id: 5,
                curve_same_sense: true,
                parameter_forward: true,
                start_vertex: 6,
                end_vertex: 7,
                start_mm: poles[0],
                end_mm: poles[4],
                support: CurveSupport::BSpline(BSplineSupport {
                    degree: 2,
                    control_points_mm: poles.to_vec(),
                    knots: vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.],
                    weights: Some(vec![1., FRAC_1_SQRT_2, 1., FRAC_1_SQRT_2, 1.]),
                }),
            },
        ))
    }

    #[test]
    fn oblique_ellipse_seams_prove_full_multispan_curve_and_direction() -> anyhow::Result<()> {
        let patches = [SheetPatchId::Cylinder(0), SheetPatchId::Cylinder(1)];
        let sides = HashMap::from([(patches[0], 0), (patches[1], 0)]);
        let tol = super::super::GEOM_TOL_MM;
        for angle in [PI / 5., PI / 2., PI * 0.8] {
            for sign in [-1., 1.] {
                let (pairs, mut edge) = ellipse_edge(angle, sign)?;
                let proof = reference_ellipse_seam(&edge, &patches, &sides, &pairs, tol)
                    .ok_or_else(|| anyhow::anyhow!("oblique seam not recovered: {angle} {sign}"))?;
                let SheetReferenceCurve::EllipseArc {
                    sweep_angle_rad, ..
                } = proof
                else {
                    anyhow::bail!("expected ellipse")
                };
                assert!((sweep_angle_rad.abs() - PI).abs() < 1e-10);
                std::mem::swap(&mut edge.start_vertex, &mut edge.end_vertex);
                std::mem::swap(&mut edge.start_mm, &mut edge.end_mm);
                edge.parameter_forward = false;
                let Some(SheetReferenceCurve::EllipseArc {
                    sweep_angle_rad: reversed,
                    ..
                }) = reference_ellipse_seam(&edge, &patches, &sides, &pairs, tol)
                else {
                    anyhow::bail!("reversed seam not recovered")
                };
                assert!((reversed + sweep_angle_rad).abs() < 1e-10);
                let CurveSupport::BSpline(spline) = &mut edge.support else {
                    anyhow::bail!("spline expected")
                };
                spline.control_points_mm[3][0] += 0.2;
                assert!(reference_ellipse_seam(&edge, &patches, &sides, &pairs, tol).is_none());
            }
        }
        Ok(())
    }
}
