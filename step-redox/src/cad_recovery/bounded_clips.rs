//! Finite constructive tools for exact oriented carrier halfspaces. The
//! auxiliary tool boundaries lie strictly outside a conservative enclosing
//! sphere of the base solid; only the source support can affect the result.

use super::solid::local_frame_transform;
use crate::{
    brep::{CylinderSupport, PlaneSupport},
    cad_ir::{BooleanOp, CadModel, CadNode, Curve2d, NodeId, Primitive, Profile2d, ProfileLoop},
    math3::{add, cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::f64::consts::TAU;

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

#[derive(Clone, Copy)]
pub(super) struct HalfSpace {
    pub normal: [f64; 3],
    /// Signed offset relative to the clip set's origin.
    pub offset: f64,
}

#[derive(Clone, Copy)]
pub(super) struct CylinderClip {
    pub support: CylinderSupport,
    pub outward: bool,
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

    pub(super) fn add_cylinder(
        &mut self,
        mut support: CylinderSupport,
        outward: bool,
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
        }) {
            self.cylinders.push(CylinderClip { support, outward });
        }
        Some(())
    }

    pub(super) fn contains_witnesses(&self, points: impl Iterator<Item = [f64; 3]>) -> bool {
        points.into_iter().all(|point| {
            self.planes.iter().all(|plane| {
                dot(sub(point, self.origin), plane.normal) <= plane.offset + self.tolerance
            }) && self.cylinders.iter().all(|clip| {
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

    pub(super) fn intersect_plane(
        &self,
        model: &mut CadModel,
        root: NodeId,
        plane: HalfSpace,
        span: f64,
    ) -> Option<NodeId> {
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
        let cutter = model.add_node(CadNode::Transform {
            child,
            transform: local_frame_transform(origin, x, y, plane.normal),
        });
        Some(model.add_node(CadNode::Boolean {
            op: BooleanOp::Intersection,
            children: vec![root, cutter],
        }))
    }

    pub(super) fn clip_cylinders(
        &self,
        model: &mut CadModel,
        mut root: NodeId,
        span: f64,
    ) -> Option<NodeId> {
        let extent = span + 0.1 * span.max(LENGTH);
        if !extent.is_finite() || extent <= LENGTH {
            return None;
        }
        for clip in &self.cylinders {
            let c = clip.support;
            let (x, y) = basis(c.axis)?;
            let origin = add(
                c.axis_origin_mm,
                mul(c.axis, dot(sub(self.origin, c.axis_origin_mm), c.axis)),
            );
            let profile = Profile2d {
                loops: vec![ProfileLoop {
                    curves: vec![Curve2d::CircleArc {
                        center_mm: [0., 0.],
                        radius_mm: c.radius_mm,
                        start_angle_rad: 0.,
                        end_angle_rad: TAU,
                    }],
                }],
            };
            let child = model.add_node(CadNode::Extrude {
                profile,
                vector_mm: [0., 0., 2. * extent],
            });
            let tool = model.add_node(CadNode::Transform {
                child,
                transform: local_frame_transform(sub(origin, mul(c.axis, extent)), x, y, c.axis),
            });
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
