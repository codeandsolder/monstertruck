//! Finite constructive tools for exact oriented carrier halfspaces. The
//! auxiliary tool boundaries lie strictly outside a conservative enclosing
//! sphere of the base solid; only the source support can affect the result.

use super::{
    solid::local_frame_transform,
    source_incidence::{FaceIncidence, face_witnesses},
};
use crate::{
    brep::{CurveSupport, CylinderSupport, PlaneSupport, SurfaceSupport},
    cad_ir::{BooleanOp, CadModel, CadNode, Curve2d, NodeId, Primitive, Profile2d, ProfileLoop},
    math3::{add, cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
    reduced_brep::ReducedFace,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::f64::consts::{FRAC_PI_2, TAU};

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

#[derive(Clone, Copy)]
pub(super) struct HalfSpace {
    pub normal: [f64; 3],
    /// Signed offset relative to the clip set's origin.
    pub offset: f64,
}

#[derive(Clone)]
pub(super) struct CylinderClip {
    pub support: CylinderSupport,
    pub outward: bool,
    /// The cylinder is not a material constraint in any of these
    /// halfspaces. A tangent continuation can therefore be retained.
    pub inactive: Vec<HalfSpace>,
}

pub(super) fn basis(axis: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
    let x = crate::math3::deterministic_perpendicular(axis, DIRECTION)?;
    Some((x, cross(axis, x)))
}

pub(super) struct ClipSet {
    pub origin: [f64; 3],
    pub tolerance: f64,
    pub planes: Vec<HalfSpace>,
    pub cylinders: Vec<CylinderClip>,
}

impl ClipSet {
    pub(super) const fn new(origin: [f64; 3], tolerance: f64) -> Self {
        Self {
            origin,
            tolerance,
            planes: Vec::new(),
            cylinders: Vec::new(),
        }
    }

    pub(super) fn add_plane(&mut self, plane: HalfSpace) -> Option<()> {
        if !plane.offset.is_finite() || !plane.normal.iter().all(|v| v.is_finite()) {
            return None;
        }
        if !self.planes.iter().any(|other| {
            norm(sub(other.normal, plane.normal)) <= DIRECTION
                && (other.offset - plane.offset).abs() <= LENGTH
        }) {
            self.planes.push(plane);
        }
        Some(())
    }

    pub(super) fn add_source_plane(&mut self, plane: PlaneSupport, forward: bool) -> Option<()> {
        let normal = mul(
            normalize(plane.normal, DIRECTION)?,
            if forward { 1. } else { -1. },
        );
        self.add_plane(HalfSpace {
            normal,
            offset: dot(sub(plane.origin_mm, self.origin), normal),
        })
    }

    fn same_plane(a: HalfSpace, b: HalfSpace) -> bool {
        norm(sub(a.normal, b.normal)) <= DIRECTION && (a.offset - b.offset).abs() <= LENGTH
    }

    fn add_cylinder_with_gates(
        &mut self,
        mut support: CylinderSupport,
        outward: bool,
        inactive: Vec<HalfSpace>,
    ) -> Option<()> {
        support.axis = normalize(support.axis, DIRECTION)?;
        if !support.radius_mm.is_finite()
            || support.radius_mm <= LENGTH
            || !support.axis_origin_mm.iter().all(|v| v.is_finite())
        {
            return None;
        }
        if !self.cylinders.iter().any(|old| {
            old.outward == outward
                && (old.support.radius_mm - support.radius_mm).abs() <= LENGTH
                && norm(cross(old.support.axis, support.axis)) <= DIRECTION
                && norm(cross(
                    sub(old.support.axis_origin_mm, support.axis_origin_mm),
                    support.axis,
                )) <= LENGTH
                && old.inactive.len() == inactive.len()
                && inactive.iter().all(|&gate| {
                    old.inactive
                        .iter()
                        .any(|&other| Self::same_plane(gate, other))
                })
        }) {
            self.cylinders.push(CylinderClip {
                support,
                outward,
                inactive,
            });
        }
        Some(())
    }

    /// Identify inactive cylinder domains from a real tangent generator
    /// and its adjacent planar continuation. Do not globalize a finite
    /// convex cylindrical sidewall over the rest of the sheet.
    pub(super) fn add_incident_cylinder(
        &mut self,
        face: &ReducedFace,
        graph: &FaceIncidence<'_>,
        mut support: CylinderSupport,
        outward: bool,
    ) -> Option<()> {
        support.axis = normalize(support.axis, DIRECTION)?;
        let mut inactive = Vec::new();
        if outward {
            for edge in face.loop_edges() {
                let Some(neighbor) = graph.neighbor(face.id, edge.edge_id) else {
                    continue;
                };
                let SurfaceSupport::Plane(plane) = neighbor.surface else {
                    continue;
                };
                let CurveSupport::Line(line) = edge.support else {
                    continue;
                };
                let normal = mul(
                    normalize(plane.normal, DIRECTION)?,
                    if neighbor.surface_forward { 1. } else { -1. },
                );
                let tangent = HalfSpace {
                    normal,
                    offset: dot(sub(plane.origin_mm, self.origin), normal),
                };
                if !self
                    .planes
                    .iter()
                    .any(|&clip| Self::same_plane(clip, tangent))
                    || dot(normal, support.axis).abs() > DIRECTION
                    || norm(cross(normalize(line.direction, DIRECTION)?, support.axis)) > DIRECTION
                    || (dot(sub(support.axis_origin_mm, plane.origin_mm), normal)
                        + support.radius_mm)
                        .abs()
                        > LENGTH
                    || [edge.start_mm, edge.end_mm].into_iter().any(|point| {
                        dot(sub(point, plane.origin_mm), normal).abs() > LENGTH
                            || (norm(cross(sub(point, support.axis_origin_mm), support.axis))
                                - support.radius_mm)
                                .abs()
                                > LENGTH
                    })
                {
                    continue;
                }
                let separator = normalize(cross(support.axis, normal), DIRECTION)?;
                let range = |face: &ReducedFace| {
                    face_witnesses(face).fold(
                        [f64::INFINITY, f64::NEG_INFINITY],
                        |[lo, hi], point| {
                            let t = dot(sub(point, support.axis_origin_mm), separator);
                            [lo.min(t), hi.max(t)]
                        },
                    )
                };
                let [plane_lo, plane_hi] = range(neighbor);
                let [round_lo, round_hi] = range(face);
                let side = if plane_hi <= self.tolerance
                    && plane_lo < -self.tolerance
                    && round_lo >= -self.tolerance
                    && round_hi > self.tolerance
                {
                    separator
                } else if plane_lo >= -self.tolerance
                    && plane_hi > self.tolerance
                    && round_hi <= self.tolerance
                    && round_lo < -self.tolerance
                {
                    mul(separator, -1.)
                } else {
                    continue;
                };
                let gate = HalfSpace {
                    normal: side,
                    offset: dot(sub(support.axis_origin_mm, self.origin), side),
                };
                if !inactive.iter().any(|&other| Self::same_plane(gate, other)) {
                    inactive.push(gate);
                }
            }
        }
        self.add_cylinder_with_gates(support, outward, inactive)
    }

    pub(super) fn contains_witnesses(&self, points: impl Iterator<Item = [f64; 3]>) -> bool {
        points.into_iter().all(|point| {
            self.planes.iter().all(|plane| {
                dot(sub(point, self.origin), plane.normal) <= plane.offset + self.tolerance
            }) && self.cylinders.iter().all(|clip| {
                if clip.inactive.iter().any(|gate| {
                    dot(sub(point, self.origin), gate.normal) <= gate.offset + self.tolerance
                }) {
                    return true;
                }
                let radial = norm(cross(
                    sub(point, clip.support.axis_origin_mm),
                    clip.support.axis,
                ));
                if clip.outward {
                    radial <= clip.support.radius_mm + self.tolerance
                } else {
                    radial >= clip.support.radius_mm - self.tolerance
                }
            })
        })
    }

    fn plane_tool(&self, model: &mut CadModel, plane: HalfSpace, span: f64) -> Option<NodeId> {
        let (x, y) = basis(plane.normal)?;
        let size = span + plane.offset.abs() + 0.1 * span.max(LENGTH);
        if !size.is_finite() || size <= LENGTH {
            return None;
        }
        let point = add(self.origin, mul(plane.normal, plane.offset));
        let origin = sub(
            sub(sub(point, mul(x, size)), mul(y, size)),
            mul(plane.normal, size),
        );
        let child = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [2. * size, 2. * size, size],
        }));
        Some(model.add_node(CadNode::Transform {
            child,
            transform: local_frame_transform(origin, x, y, plane.normal),
        }))
    }

    pub(super) fn intersect_plane(
        &self,
        model: &mut CadModel,
        root: NodeId,
        plane: HalfSpace,
        span: f64,
    ) -> Option<NodeId> {
        let cutter = self.plane_tool(model, plane, span)?;
        Some(model.add_node(CadNode::Boolean {
            op: BooleanOp::Intersection,
            children: vec![root, cutter],
        }))
    }

    /// The common single-gate case is one exact semicircular profile with
    /// a rectangular continuation, avoiding a separate Boolean union.
    fn cylinder_tool(
        &self,
        model: &mut CadModel,
        clip: &CylinderClip,
        span: f64,
    ) -> Option<NodeId> {
        let extent = span + 0.1 * span.max(LENGTH);
        if !extent.is_finite() || extent <= LENGTH {
            return None;
        }
        let c = clip.support;
        let origin = add(
            c.axis_origin_mm,
            mul(c.axis, dot(sub(self.origin, c.axis_origin_mm), c.axis)),
        );
        let radius = c.radius_mm;
        let arc = |start_angle_rad, end_angle_rad| Curve2d::CircleArc {
            center_mm: [0., 0.],
            radius_mm: radius,
            start_angle_rad,
            end_angle_rad,
        };
        let line = |start_mm, end_mm| Curve2d::Line { start_mm, end_mm };
        let (x, y, profile, direct_gate) = if let [gate] = clip.inactive.as_slice()
            && clip.outward
            && dot(gate.normal, c.axis).abs() <= DIRECTION
            && (dot(sub(origin, self.origin), gate.normal) - gate.offset).abs() <= LENGTH
        {
            let x = gate.normal;
            let y = cross(c.axis, x);
            let size = span + norm(sub(origin, self.origin)) + radius + 0.1 * span.max(LENGTH);
            let curves = vec![
                line([-size, -size], [0., -size]),
                line([0., -size], [0., -radius]),
                arc(-FRAC_PI_2, FRAC_PI_2),
                line([0., radius], [0., size]),
                line([0., size], [-size, size]),
                line([-size, size], [-size, -size]),
            ];
            (
                x,
                y,
                Profile2d {
                    loops: vec![ProfileLoop { curves }],
                },
                true,
            )
        } else {
            let (x, y) = basis(c.axis)?;
            (
                x,
                y,
                Profile2d {
                    loops: vec![ProfileLoop {
                        curves: vec![arc(0., TAU)],
                    }],
                },
                false,
            )
        };
        let child = model.add_node(CadNode::Extrude {
            profile,
            vector_mm: [0., 0., 2. * extent],
        });
        let mut tool = model.add_node(CadNode::Transform {
            child,
            transform: local_frame_transform(sub(origin, mul(c.axis, extent)), x, y, c.axis),
        });
        if !direct_gate {
            for &gate in &clip.inactive {
                let (op, plane) = if clip.outward {
                    (BooleanOp::Union, gate)
                } else {
                    (
                        BooleanOp::Intersection,
                        HalfSpace {
                            normal: mul(gate.normal, -1.),
                            offset: -gate.offset,
                        },
                    )
                };
                let halfspace = self.plane_tool(model, plane, span)?;
                tool = model.add_node(CadNode::Boolean {
                    op,
                    children: vec![tool, halfspace],
                });
            }
        }
        Some(tool)
    }

    pub(super) fn clip_cylinders(
        &self,
        model: &mut CadModel,
        mut root: NodeId,
        span: f64,
    ) -> Option<NodeId> {
        for clip in &self.cylinders {
            let tool = self.cylinder_tool(model, clip, span)?;
            root = model.add_node(CadNode::Boolean {
                op: if clip.outward {
                    BooleanOp::Intersection
                } else {
                    BooleanOp::Difference
                },
                children: vec![root, tool],
            });
        }
        Some(root)
    }
}
