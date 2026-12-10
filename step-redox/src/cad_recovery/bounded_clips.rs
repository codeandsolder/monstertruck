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

#[derive(Clone, Copy)]
struct TangentGate {
    inactive: HalfSpace,
    tangent: HalfSpace,
    /// A finite convex round wholly on the outward radial side also
    /// leaves the opposite radial halfspace unconstrained.
    quadrant_only: bool,
}

#[derive(Clone)]
pub(super) struct CylinderClip {
    pub support: CylinderSupport,
    pub outward: bool,
    /// The cylinder is not a material constraint in any of these
    /// halfspaces. A tangent continuation can therefore be retained.
    inactive: Vec<TangentGate>,
}

impl CylinderClip {
    pub(super) fn is_global(&self) -> bool { self.inactive.is_empty() }

    fn single_gate(&self) -> Option<(TangentGate, [f64; 3], [f64; 3], bool)> {
        let [gate] = self.inactive.as_slice() else {
            return None;
        };
        if !self.outward {
            return None;
        }
        let x = gate.inactive.normal;
        let y = cross(self.support.axis, x);
        let direction = dot(y, gate.tangent.normal);
        (direction.abs() > 1. - DIRECTION).then_some((*gate, x, y, direction > 0.))
    }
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

    pub(super) fn same_plane(a: HalfSpace, b: HalfSpace) -> bool {
        norm(sub(a.normal, b.normal)) <= DIRECTION && (a.offset - b.offset).abs() <= LENGTH
    }

    fn add_cylinder_with_gates(
        &mut self,
        mut support: CylinderSupport,
        outward: bool,
        inactive: Vec<TangentGate>,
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
                    old.inactive.iter().any(|&other| {
                        Self::same_plane(gate.inactive, other.inactive)
                            && Self::same_plane(gate.tangent, other.tangent)
                            && gate.quadrant_only == other.quadrant_only
                    })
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
                let quadrant_only = face_witnesses(face).all(|point| {
                    dot(sub(point, support.axis_origin_mm), normal) >= -self.tolerance
                });
                if !inactive.iter().any(|other: &TangentGate| {
                    Self::same_plane(gate, other.inactive)
                        && Self::same_plane(tangent, other.tangent)
                }) {
                    inactive.push(TangentGate {
                        inactive: gate,
                        tangent,
                        quadrant_only,
                    });
                }
            }
        }
        self.add_cylinder_with_gates(support, outward, inactive)
    }

    /// The one-gate cylinder tool owns its actual tangent plane, so the
    /// caller must not make a separate coincident planar Boolean cut.
    pub(super) fn plane_is_delegated(&self, plane: &HalfSpace) -> bool {
        self.cylinders.iter().any(|clip| {
            clip.single_gate()
                .is_some_and(|(gate, _, _, _)| Self::same_plane(*plane, gate.tangent))
        })
    }

    pub(super) fn contains_witnesses(&self, points: impl Iterator<Item = [f64; 3]>) -> bool {
        points.into_iter().all(|point| {
            self.planes.iter().all(|plane| {
                dot(sub(point, self.origin), plane.normal) <= plane.offset + self.tolerance
            }) && self.cylinders.iter().all(|clip| {
                if clip.inactive.iter().any(|gate| {
                    dot(sub(point, self.origin), gate.inactive.normal)
                        <= gate.inactive.offset + self.tolerance
                        || (gate.quadrant_only
                            && dot(sub(point, clip.support.axis_origin_mm), gate.tangent.normal)
                                <= self.tolerance)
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
        let (x, y, profile, direct_gate) = if let Some((gate, x, y, positive)) = clip.single_gate()
        {
            let size = span + norm(sub(origin, self.origin)) + radius + 0.1 * span.max(LENGTH);
            let curves = if gate.quadrant_only {
                // Inactive negative x and negative outward radial halfspaces
                // meet the actual quarter circle. The remote edges lie outside
                // the entire base's enclosing sphere, not just its vertices.
                if positive {
                    vec![
                        line([-size, -size], [size, -size]),
                        line([size, -size], [size, 0.]),
                        line([size, 0.], [radius, 0.]),
                        arc(0., FRAC_PI_2),
                        line([0., radius], [-size, radius]),
                        line([-size, radius], [-size, -size]),
                    ]
                } else {
                    vec![
                        line([-size, -radius], [0., -radius]),
                        arc(-FRAC_PI_2, 0.),
                        line([radius, 0.], [size, 0.]),
                        line([size, 0.], [size, size]),
                        line([size, size], [-size, size]),
                        line([-size, size], [-size, -radius]),
                    ]
                }
            } else {
                let low = if positive { -size } else { -radius };
                let high = if positive { radius } else { size };
                let mut curves = vec![line([-size, low], [0., low])];
                if positive {
                    curves.push(line([0., low], [0., -radius]));
                }
                curves.push(arc(-FRAC_PI_2, FRAC_PI_2));
                if !positive {
                    curves.push(line([0., radius], [0., high]));
                }
                curves.push(line([0., high], [-size, high]));
                curves.push(line([-size, high], [-size, low]));
                curves
            };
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
            for gate in &clip.inactive {
                let extra = HalfSpace {
                    normal: gate.tangent.normal,
                    offset: dot(sub(c.axis_origin_mm, self.origin), gate.tangent.normal),
                };
                for inactive in [Some(gate.inactive), gate.quadrant_only.then_some(extra)]
                    .into_iter()
                    .flatten()
                {
                    let (op, plane) = if clip.outward {
                        (BooleanOp::Union, inactive)
                    } else {
                        (
                            BooleanOp::Intersection,
                            HalfSpace {
                                normal: mul(inactive.normal, -1.),
                                offset: -inactive.offset,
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

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        cad_kernel::{CadKernel, monstertruck::MonstertruckKernel},
        cad_recovery::SourceRecovery,
        kernel_source_load::{SourceScope, SourceStepLoadInspector},
        kernel_topology::SourceTopologyEditor,
    };

    #[test]
    fn tangent_sidewall_tool_preserves_unrounded_planar_material() -> anyhow::Result<()> {
        // Independent source is one extrusion of a finite profile, with
        // a tangent continuation and a non-tangent terminal side.
        let line = |start_mm, end_mm| Curve2d::Line { start_mm, end_mm };
        let shoulder = 2. + 3_f64.sqrt();
        let profile = Profile2d {
            loops: vec![ProfileLoop {
                curves: vec![
                    line([0., 0.], [3., 0.]),
                    line([3., 0.], [3., shoulder]),
                    Curve2d::CircleArc {
                        center_mm: [2., 2.],
                        radius_mm: 2.,
                        start_angle_rad: std::f64::consts::FRAC_PI_3,
                        end_angle_rad: FRAC_PI_2,
                    },
                    line([2., 4.], [0., 4.]),
                    line([0., 4.], [0., 0.]),
                ],
            }],
        };
        let mut original = CadModel::new();
        let root = original.add_node(CadNode::Extrude {
            profile,
            vector_mm: [0., 0., 0.5],
        });
        original.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&original, root)?;
        let bytes = kernel.to_step(&evaluated)?;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes.as_bytes())?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one rounded extrusion");
        };
        let entities = &document.as_ref().data[loaded.source.data_section].entities;
        let index = crate::step_graph::build_index(entities);
        let source = SourceRecovery::from_physical(loaded.source.id, entities, &index, &kernel)
            .ok_or_else(|| anyhow::anyhow!("source rounded profile lacks original proof"))?;
        let edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        let native = kernel.edited_source_reduced_brep(&edited)?;
        for solid in [
            source
                .reduced_solid()
                .ok_or_else(|| anyhow::anyhow!("source reduction unavailable"))?,
            &native,
        ] {
            let graph = FaceIncidence::new(solid);
            let mut clips = ClipSet::new([0.; 3], solid.recovery_tolerance_mm());
            let mut round = None;
            for face in solid.faces() {
                if let Some((cylinder, outward)) =
                    face.oriented_cylinder(solid.recovery_tolerance_mm().min(LENGTH))
                {
                    anyhow::ensure!(
                        outward && round.is_none(),
                        "expected one convex rounded sidewall"
                    );
                    round = Some((face, cylinder));
                } else if let SurfaceSupport::Plane(plane) = face.surface
                    && (plane.normal[1].abs() - 1.).abs() <= DIRECTION
                    && (plane.origin_mm[1] - 4.).abs() <= LENGTH
                {
                    clips
                        .add_source_plane(plane, face.surface_forward)
                        .ok_or_else(|| anyhow::anyhow!("invalid tangent plane"))?;
                }
            }
            let (face, cylinder) =
                round.ok_or_else(|| anyhow::anyhow!("missing exact rounded sidewall"))?;
            clips
                .add_incident_cylinder(face, &graph, cylinder, true)
                .ok_or_else(|| anyhow::anyhow!("missing incident cylinder clip"))?;
            let [plane] = clips.planes.as_slice() else {
                anyhow::bail!("expected one tangent plane");
            };
            anyhow::ensure!(
                clips.plane_is_delegated(plane),
                "the tangent continuation was not recognized"
            );
            anyhow::ensure!(
                clips.contains_witnesses(solid.faces().flat_map(face_witnesses)),
                "local clip excludes authored material"
            );
            let mut model = CadModel::new();
            let base = model.add_node(CadNode::Primitive(Primitive::Box {
                size_mm: [3., 4.5, 0.5],
            }));
            let root = clips
                .clip_cylinders(&mut model, base, 6.)
                .ok_or_else(|| anyhow::anyhow!("missing bounded tangent tool"))?;
            model.add_root(root)?;
            let rebuilt = kernel.evaluate(&model, root)?;
            anyhow::ensure!(
                source.matches_evaluated_boundary(&rebuilt)?,
                "local tangent clip changed the source's complete boundary"
            );
        }
        Ok(())
    }
}
