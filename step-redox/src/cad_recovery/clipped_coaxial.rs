//! Exact editable reconstruction of a bounded coaxial disk or annulus
//! intersected by oriented planar supports. The carrier equations determine
//! the construction; bounded source incidence is only proposal evidence.
//! The caller must independently certify the entire oriented boundary.
//!
//! In particular, an oblique terminal ellipse is not a transverse circle
//! and must not be used as an extrusion sketch.

use super::{CadFragment, CadFragmentSource, SourceRecovery, solid::local_frame_transform};
use crate::{
    brep::{CylinderSupport, SurfaceSupport},
    cad_ir::{BooleanOp, CadModel, CadNode, Curve2d, NodeId, Primitive, Profile2d, ProfileLoop},
    cad_kernel::CadKernel,
    math3::{add, cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
    reduced_brep::ReducedSolid,
};
use anyhow::Result;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::f64::consts::{PI, TAU};

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

#[derive(Clone, Copy)]
struct Plane {
    normal: [f64; 3],
    offset: f64,
}

struct Band {
    origin: [f64; 3],
    axis: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    outer: f64,
    inner: Option<f64>,
    planes: Vec<Plane>,
    tolerance: f64,
}

fn basis(axis: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
    let i = (0..3).min_by(|&a, &b| axis[a].abs().total_cmp(&axis[b].abs()))?;
    let mut seed = [0.; 3];
    seed[i] = 1.;
    let x = normalize(cross(seed, axis), DIRECTION)?;
    Some((x, cross(axis, x)))
}

impl Band {
    fn from_solid(solid: &ReducedSolid) -> Option<Self> {
        solid.validate_closed_topology()?;
        let reference = solid.faces().find_map(|face| match face.surface {
            SurfaceSupport::Cylinder(c) if face.surface_forward => Some(c),
            _ => None,
        })?;
        let axis = normalize(reference.axis, DIRECTION)?;
        let (x, y) = basis(axis)?;
        // Condition the coordinate frame near the actual bounded material.
        let point = solid
            .faces()
            .flat_map(|face| face.loop_edges())
            .next()?
            .start_mm;
        let origin = add(
            reference.axis_origin_mm,
            mul(axis, dot(sub(point, reference.axis_origin_mm), axis)),
        );
        let mut band = Self {
            origin,
            axis,
            x,
            y,
            outer: reference.radius_mm,
            inner: None,
            planes: Vec::new(),
            tolerance: solid.recovery_tolerance_mm(),
        };
        if !band.outer.is_finite() || band.outer <= LENGTH {
            return None;
        }
        for face in solid.faces() {
            match face.surface {
                SurfaceSupport::Cylinder(cylinder) => {
                    band.add_cylinder(cylinder, face.surface_forward)?
                }
                SurfaceSupport::Plane(plane) => {
                    let normal = mul(
                        normalize(plane.normal, DIRECTION)?,
                        if face.surface_forward { 1. } else { -1. },
                    );
                    let offset = dot(sub(plane.origin_mm, origin), normal);
                    if !offset.is_finite() {
                        return None;
                    }
                    if !band.planes.iter().any(|other| {
                        norm(sub(other.normal, normal)) <= DIRECTION
                            && (other.offset - offset).abs() <= LENGTH
                    }) {
                        band.planes.push(Plane { normal, offset });
                    }
                }
                _ => return None,
            }
        }
        // A global half-space intersection cannot describe a re-entrant
        // planar wall. Refuse those hypotheses before invoking the solver.
        if solid
            .faces()
            .flat_map(|face| face.loop_edges())
            .flat_map(|edge| [edge.start_mm, edge.end_mm])
            .any(|point| {
                band.planes.iter().any(|plane| {
                    dot(sub(point, origin), plane.normal) > plane.offset + band.tolerance
                })
            })
        {
            return None;
        }
        Some(band)
    }

    fn add_cylinder(&mut self, cylinder: CylinderSupport, outward: bool) -> Option<()> {
        let axis = normalize(cylinder.axis, DIRECTION)?;
        let radius = cylinder.radius_mm;
        if !radius.is_finite()
            || radius <= LENGTH
            || norm(cross(axis, self.axis)) > DIRECTION
            || norm(cross(sub(cylinder.axis_origin_mm, self.origin), self.axis)) > self.tolerance
        {
            return None;
        }
        if outward {
            ((radius - self.outer).abs() <= self.tolerance).then_some(())
        } else {
            if radius >= self.outer - LENGTH
                || self
                    .inner
                    .is_some_and(|inner| (inner - radius).abs() > self.tolerance)
            {
                return None;
            }
            self.inner.get_or_insert(radius);
            Some(())
        }
    }

    fn axial_bounds(&self) -> Option<[f64; 2]> {
        let mut low = f64::NEG_INFINITY;
        let mut high = f64::INFINITY;
        for plane in &self.planes {
            let a = dot(plane.normal, self.axis);
            if a.abs() <= DIRECTION {
                continue;
            }
            // Conservative support of the *entire* outer disk, not sampled
            // vertices of its elliptical or spline boundary.
            let radial = norm(cross(plane.normal, self.axis)) * self.outer;
            let bound = (plane.offset + radial) / a;
            if a > 0. {
                high = high.min(bound);
            } else {
                low = low.max(bound);
            }
        }
        (low.is_finite() && high.is_finite() && high - low > LENGTH).then_some([low, high])
    }

    fn radial_plane(&self, plane: &Plane) -> bool {
        dot(plane.normal, self.axis).abs() <= DIRECTION && plane.offset.abs() <= LENGTH
    }

    fn angular_interval(&self) -> Option<[f64; 2]> {
        let normals = self
            .planes
            .iter()
            .filter(|plane| self.radial_plane(plane))
            .map(|plane| [dot(plane.normal, self.x), dot(plane.normal, self.y)])
            .collect::<Vec<_>>();
        if normals.is_empty() {
            return Some([0., TAU]);
        }
        let mut cuts = normals
            .iter()
            .flat_map(|[x, y]| {
                let a = y.atan2(*x) + PI * 0.5;
                [a.rem_euclid(TAU), (a + PI).rem_euclid(TAU)]
            })
            .collect::<Vec<_>>();
        cuts.sort_by(f64::total_cmp);
        let angle_tol = LENGTH / self.outer;
        cuts.dedup_by(|a, b| (*a - *b).abs() <= angle_tol);
        if cuts.len() < 2 {
            return None;
        }
        let n = cuts.len();
        let angle = |i: usize| cuts[i % n] + if i >= n { TAU } else { 0. };
        let occupied = (0..n)
            .map(|i| {
                let midpoint = angle(i).midpoint(angle(i + 1));
                normals
                    .iter()
                    .all(|[x, y]| x.mul_add(midpoint.cos(), y * midpoint.sin()) <= 0.)
            })
            .collect::<Vec<_>>();
        let mut starts = (0..n).filter(|&i| occupied[i] && !occupied[(i + n - 1) % n]);
        let start = starts.next()?;
        if starts.next().is_some() {
            return None;
        }
        let count = (0..n).take_while(|i| occupied[(start + i) % n]).count();
        let end = angle(start + count);
        (end - angle(start) > angle_tol).then_some([angle(start), end])
    }

    fn axial_plane(&self, plane: &Plane) -> bool {
        norm(cross(plane.normal, self.axis)) <= DIRECTION
    }

    fn profile(&self) -> Option<Profile2d> {
        let [start, end] = self.angular_interval()?;
        let arc = |radius_mm, start_angle_rad, end_angle_rad| Curve2d::CircleArc {
            center_mm: [0., 0.],
            radius_mm,
            start_angle_rad,
            end_angle_rad,
        };
        if end - start >= TAU - LENGTH / self.outer {
            let mut loops = vec![ProfileLoop {
                curves: vec![arc(self.outer, 0., TAU)],
            }];
            if let Some(inner) = self.inner {
                loops.push(ProfileLoop {
                    curves: vec![arc(inner, 0., -TAU)],
                });
            }
            return Some(Profile2d { loops });
        }
        let point = |radius: f64, angle: f64| [radius * angle.cos(), radius * angle.sin()];
        let line = |start_mm, end_mm| Curve2d::Line { start_mm, end_mm };
        let inner = self.inner.unwrap_or(0.);
        let mut curves = vec![
            arc(self.outer, start, end),
            line(point(self.outer, end), point(inner, end)),
        ];
        if let Some(inner) = self.inner {
            curves.push(arc(inner, end, start));
        }
        curves.push(line(point(inner, start), point(self.outer, start)));
        Some(Profile2d {
            loops: vec![ProfileLoop { curves }],
        })
    }

    fn model(&self) -> Result<Option<(CadModel, NodeId)>> {
        let Some([low, high]) = self.axial_bounds() else {
            return Ok(None);
        };
        let Some(profile) = self.profile() else {
            return Ok(None);
        };
        // Leave non-source auxiliary end faces outside every possible
        // retained point. Exact transverse caps can instead be built directly.
        let clearance = 0.1 * (high - low).max(self.outer);
        let mut start = low - clearance;
        let mut end = high + clearance;
        for plane in self.planes.iter().filter(|plane| self.axial_plane(plane)) {
            let a = dot(plane.normal, self.axis);
            let at = plane.offset / a;
            if a > 0. {
                end = end.min(at);
            } else {
                start = start.max(at);
            }
        }
        if end - start <= LENGTH {
            return Ok(None);
        }
        let mut model = CadModel::new();
        let child = model.add_node(CadNode::Extrude {
            profile,
            vector_mm: [0., 0., end - start],
        });
        let mut root = model.add_node(CadNode::Transform {
            child,
            transform: local_frame_transform(
                add(self.origin, mul(self.axis, start)),
                self.x,
                self.y,
                self.axis,
            ),
        });
        // Non-radial planes cut the disk in arbitrary directions, including
        // oblique cylinder/plane intersections. Do not fit their elliptical
        // trims to circular sketches.
        let span = self.outer.hypot(start.abs().max(end.abs()));
        for plane in self
            .planes
            .iter()
            .filter(|plane| !self.radial_plane(plane) && !self.axial_plane(plane))
        {
            let Some((x, y)) = basis(plane.normal) else {
                return Ok(None);
            };
            let size = span + plane.offset.abs() + clearance;
            if !size.is_finite() || size <= LENGTH {
                return Ok(None);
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
            root = model.add_node(CadNode::Boolean {
                op: BooleanOp::Intersection,
                children: vec![root, cutter],
            });
        }
        model.add_root(root)?;
        model.validate()?;
        Ok(Some((model, root)))
    }
}

pub(crate) fn propose(solid: &ReducedSolid) -> Result<Vec<CadFragment>> {
    let Some(band) = Band::from_solid(solid) else {
        return Ok(Vec::new());
    };
    // A transverse sector or complete tube is already handled by ordinary
    // extrusion/revolution. This tier addresses nontrivial clipping.
    if !band
        .planes
        .iter()
        .any(|plane| !band.radial_plane(plane) && !band.axial_plane(plane))
    {
        return Ok(Vec::new());
    }
    let Some((model, root)) = band.model()? else {
        return Ok(Vec::new());
    };
    Ok(vec![CadFragment {
        source: CadFragmentSource::ClippedCoaxialExtrusion {
            solid_id: solid.solid_id(),
            face_ids: solid.faces().map(|face| face.id).collect(),
        },
        model,
        root,
    }])
}

pub(super) fn recover<K: CadKernel>(
    source: &SourceRecovery<'_, K>,
    ceiling: Option<u64>,
) -> Result<Option<CadFragment>> {
    let Some(solid) = source.reduced_solid() else {
        return Ok(None);
    };
    for mut proposal in propose(solid)? {
        if source
            .proves(&proposal.model, proposal.root, ceiling)
            .unwrap_or(false)
        {
            super::set_proven_source_boundary(&mut proposal.model, proposal.root, solid)?;
            return Ok(Some(proposal));
        }
    }
    Ok(None)
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::cad_kernel::monstertruck::MonstertruckKernel;

    #[test]
    fn oblique_annular_sector_recovers_from_original_carrier_equations() -> Result<()> {
        // Independent source construction: a quarter annular extrusion
        // intersected with a trapezoidal prism. The oblique upper cap has
        // elliptical trim arcs; the original transverse lower cap remains.
        let mut original = CadModel::new();
        let arc = |radius_mm, start_angle_rad, end_angle_rad| Curve2d::CircleArc {
            center_mm: [0., 0.],
            radius_mm,
            start_angle_rad,
            end_angle_rad,
        };
        let sector = original.add_node(CadNode::Extrude {
            profile: Profile2d {
                loops: vec![ProfileLoop {
                    curves: vec![
                        arc(2., 0., PI * 0.5),
                        Curve2d::Line {
                            start_mm: [0., 2.],
                            end_mm: [0., 1.5],
                        },
                        arc(1.5, PI * 0.5, 0.),
                        Curve2d::Line {
                            start_mm: [1.5, 0.],
                            end_mm: [2., 0.],
                        },
                    ],
                }],
            },
            vector_mm: [0., 0., 5.],
        });
        let trapezoid = original.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![[-1., -1.], [3., -1.], [3., 2.], [-1., 4.]])?,
            vector_mm: [0., 0., 4.],
        });
        let trapezoid = original.add_node(CadNode::Transform {
            child: trapezoid,
            transform: local_frame_transform(
                [0., 3., 0.],
                [1., 0., 0.],
                [0., 0., 1.],
                [0., -1., 0.],
            ),
        });
        let root = original.add_node(CadNode::Boolean {
            op: BooleanOp::Intersection,
            children: vec![sector, trapezoid],
        });
        original.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&original, root)?;
        anyhow::ensure!(
            kernel.summarize(&evaluated).is_single_solid(),
            "reference sector must be a single solid"
        );
        let (id, entities) = super::super::evaluated_step_solid(&kernel, &evaluated)?
            .ok_or_else(|| anyhow::anyhow!("reference did not emit one STEP solid"))?;
        let index = crate::step_graph::build_index(&entities);
        let source = SourceRecovery::from_physical(id, &entities, &index, &kernel)
            .ok_or_else(|| anyhow::anyhow!("missing original oblique boundary proof"))?;
        let reduced = source
            .reduced_solid()
            .ok_or_else(|| anyhow::anyhow!("source reduction unavailable"))?;
        let candidates = propose(reduced)?;
        anyhow::ensure!(
            !candidates.is_empty(),
            "no coaxial proposal; source faces: {:?}",
            reduced
                .faces()
                .map(|f| (f.id, f.surface_forward, &f.surface))
                .collect::<Vec<_>>()
        );
        let [fragment] = candidates.as_slice() else {
            anyhow::bail!("expected one canonical clipped sector proposal");
        };
        let rebuilt = kernel
            .evaluate(&fragment.model, fragment.root)
            .map_err(|error| {
                anyhow::anyhow!(
                    "clipped proposal evaluation failed: {error:#}; model={:?}",
                    fragment.model
                )
            })?;
        anyhow::ensure!(
            kernel.summarize(&rebuilt).is_single_solid(),
            "clipped sector not one solid"
        );
        anyhow::ensure!(
            source.matches_evaluated_boundary(&rebuilt)?,
            "clipped sector boundary mismatch; model={:?}",
            fragment.model
        );
        anyhow::ensure!(
            recover(&source, None)?.is_some(),
            "clipped sector material admission failed"
        );
        assert!(matches!(
            fragment.source,
            CadFragmentSource::ClippedCoaxialExtrusion { .. }
        ));
        assert!(source.proves(&fragment.model, fragment.root, None)?);
        Ok(())
    }
}
