//! Exact editable reconstruction of a bounded coaxial disk or annulus
//! intersected by oriented planar supports. The carrier equations determine
//! the construction; bounded source incidence is only proposal evidence.
//! The caller must independently certify the entire oriented boundary.
//!
//! In particular, an oblique terminal ellipse is not a transverse circle
//! and must not be used as an extrusion sketch.

use super::{
    CadFragment, CadFragmentSource, SourceRecovery,
    axial_envelope::AxialEnvelope,
    bounded_clips::{ClipSet, HalfSpace, basis},
    solid::local_frame_transform,
    source_incidence::{FaceIncidence, face_witnesses},
};
use crate::{
    brep::{CylinderSupport, PlaneSupport, SurfaceSupport},
    cad_ir::{CadModel, CadNode, Curve2d, NodeId, Profile2d, ProfileLoop},
    cad_kernel::CadKernel,
    formed_sheet::SheetCylinderPair,
    math3::{add, cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
    reduced_brep::{ReducedFace, ReducedSolid},
};
use anyhow::Result;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use std::f64::consts::{PI, TAU};

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

struct Band {
    origin: [f64; 3],
    axis: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    outer: f64,
    inner: Option<f64>,
    clips: ClipSet,
    envelopes: Vec<AxialEnvelope>,
}

impl Band {
    fn new(reference: CylinderSupport, point: [f64; 3], tolerance: f64) -> Option<Self> {
        let axis = normalize(reference.axis, DIRECTION)?;
        let (x, y) = basis(axis)?;
        // Condition the coordinate frame near the actual bounded material.
        let origin = add(
            reference.axis_origin_mm,
            mul(axis, dot(sub(point, reference.axis_origin_mm), axis)),
        );
        let band = Self {
            origin,
            axis,
            x,
            y,
            outer: reference.radius_mm,
            inner: None,
            clips: ClipSet::new(origin, tolerance),
            envelopes: Vec::new(),
        };
        (band.outer.is_finite() && band.outer > LENGTH).then_some(band)
    }

    fn from_solid(solid: &ReducedSolid) -> Option<Self> {
        solid.validate_closed_topology()?;
        let tolerance = solid.recovery_tolerance_mm();
        let reference = solid.faces().find_map(|face| {
            let (cylinder, outward) = face.oriented_cylinder(tolerance.min(LENGTH))?;
            outward.then_some(cylinder)
        })?;
        let point = solid
            .faces()
            .flat_map(ReducedFace::loop_edges)
            .next()?
            .start_mm;
        let mut band = Self::new(reference, point, tolerance)?;
        for face in solid.faces() {
            if let Some((cylinder, outward)) = face.oriented_cylinder(tolerance.min(LENGTH)) {
                band.add_cylinder(cylinder, outward)?;
            } else if let SurfaceSupport::Plane(plane) = face.surface {
                band.clips.add_source_plane(plane, face.surface_forward)?;
            } else {
                return None;
            }
        }
        let planes = solid
            .faces()
            .filter(|face| matches!(face.surface, SurfaceSupport::Plane(_)))
            .collect::<Vec<_>>();
        let points = solid.faces().flat_map(face_witnesses).collect::<Vec<_>>();
        band.qualify_axial_envelopes(&planes, &points)?;
        band.clips
            .contains_witnesses(points.into_iter())
            .then_some(band)
    }

    /// Build a local bend material proposal from the two actual skin
    /// patches. Tangent flange interfaces close the bend radially; they
    /// are not physical side walls and their tangent planes must not clip
    /// the annulus. All other adjacent carriers preserve their material side.
    fn from_bend_pair(
        solid: &ReducedSolid,
        pair: &SheetCylinderPair,
        interfaces: &std::collections::BTreeMap<u64, PlaneSupport>,
    ) -> Option<Self> {
        let tolerance = solid.recovery_tolerance_mm();
        let inner = solid.face(pair.inner_face_id)?;
        let outer = solid.face(pair.outer_face_id)?;
        let (inside, inner_outward) = inner.oriented_cylinder(tolerance.min(LENGTH))?;
        let (outside, outer_outward) = outer.oriented_cylinder(tolerance.min(LENGTH))?;
        if inner_outward || !outer_outward {
            return None;
        }
        let point = outer.loop_edges().next()?.start_mm;
        let mut band = Self::new(outside, point, tolerance)?;
        band.add_cylinder(inside, false)?;
        let graph = FaceIncidence::new(solid);
        let points = [inner, outer]
            .into_iter()
            .flat_map(face_witnesses)
            .collect::<Vec<_>>();
        let mut cylindrical_sidewalls = std::collections::BTreeMap::new();
        let mut planar_sidewalls = std::collections::BTreeMap::new();
        for skin in [inner, outer] {
            for edge in skin.loop_edges() {
                if let Some(plane) = interfaces.get(&edge.edge_id) {
                    band.clips.add_source_plane(*plane, true)?;
                    continue;
                }
                let owners = graph.owners(edge.edge_id)?;
                if owners.len() == 2 && owners.iter().all(|owner| owner.id == skin.id) {
                    continue; // authored periodic seam, not a physical wall
                }
                let neighbor = graph.neighbor(skin.id, edge.edge_id)?;
                match neighbor.surface {
                    SurfaceSupport::Plane(plane) => {
                        band.clips
                            .add_source_plane(plane, neighbor.surface_forward)?;
                        planar_sidewalls.insert(neighbor.id, neighbor);
                    }
                    _ => {
                        let (mut clip, outward) =
                            neighbor.oriented_cylinder(tolerance.min(LENGTH))?;
                        clip.axis = normalize(clip.axis, DIRECTION)?;
                        // Same-axis partitions belong to the skin, not the
                        // sidewall. Require their normalization first.
                        if norm(cross(clip.axis, band.axis)) <= DIRECTION
                            && norm(cross(sub(clip.axis_origin_mm, band.origin), band.axis))
                                <= tolerance
                        {
                            return None;
                        }
                        cylindrical_sidewalls.insert(neighbor.id, (neighbor, clip, outward));
                    }
                }
            }
        }
        let planes = planar_sidewalls.into_values().collect::<Vec<_>>();
        band.qualify_axial_envelopes(&planes, &points)?;
        for (_, (face, clip, outward)) in cylindrical_sidewalls {
            band.clips
                .add_incident_cylinder(face, &graph, clip, outward)?;
        }
        band.clips
            .contains_witnesses(points.into_iter())
            .then_some(band)
    }

    fn qualify_axial_envelopes(
        &mut self,
        faces: &[&ReducedFace],
        points: &[[f64; 3]],
    ) -> Option<()> {
        for upper in [false, true] {
            let violated = self.clips.planes.iter().any(|plane| {
                let axial = dot(plane.normal, self.axis);
                axial.abs() > DIRECTION
                    && (axial > 0.) == upper
                    && points.iter().any(|&point| {
                        dot(sub(point, self.origin), plane.normal)
                            > plane.offset + self.clips.tolerance
                    })
            });
            if !violated {
                continue;
            }
            let (envelope, replaced) = AxialEnvelope::from_faces(
                self.origin,
                self.axis,
                self.outer,
                upper,
                faces,
                self.clips.tolerance,
            )?;
            if !points
                .iter()
                .all(|&point| envelope.contains(point, self.clips.tolerance))
            {
                return None;
            }
            self.clips.planes.retain(|plane| {
                !replaced.iter().any(|other| {
                    norm(sub(plane.normal, other.normal)) <= DIRECTION
                        && (plane.offset - other.offset).abs() <= LENGTH
                })
            });
            self.envelopes.push(envelope);
        }
        Some(())
    }

    fn add_cylinder(&mut self, cylinder: CylinderSupport, outward: bool) -> Option<()> {
        let axis = normalize(cylinder.axis, DIRECTION)?;
        let radius = cylinder.radius_mm;
        if !radius.is_finite()
            || radius <= LENGTH
            || norm(cross(axis, self.axis)) > DIRECTION
            || norm(cross(sub(cylinder.axis_origin_mm, self.origin), self.axis))
                > self.clips.tolerance
        {
            return None;
        }
        if outward {
            ((radius - self.outer).abs() <= self.clips.tolerance).then_some(())
        } else {
            if radius >= self.outer - LENGTH
                || self
                    .inner
                    .is_some_and(|inner| (inner - radius).abs() > self.clips.tolerance)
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
        for plane in &self.clips.planes {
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
        for envelope in &self.envelopes {
            let (upper, bound) = envelope.bound();
            if upper {
                high = high.min(bound);
            } else {
                low = low.max(bound);
            }
        }
        for clip in self
            .clips
            .cylinders
            .iter()
            .filter(|clip| clip.outward && clip.is_global())
        {
            let axis = clip.support.axis;
            let transverse = sub(self.axis, mul(axis, dot(self.axis, axis)));
            let scale = norm(transverse);
            if scale <= DIRECTION {
                continue;
            }
            let normal = mul(transverse, scale.recip());
            let center = dot(sub(clip.support.axis_origin_mm, self.origin), normal);
            // Projection of the entire outer disk is at most R. The
            // intersecting cylinder supplies a finite transverse strip.
            let radius = clip.support.radius_mm + self.outer;
            low = low.max((center - radius) / scale);
            high = high.min((center + radius) / scale);
        }
        (low.is_finite() && high.is_finite() && high - low > LENGTH).then_some([low, high])
    }

    fn radial_plane(&self, plane: &HalfSpace) -> bool {
        dot(plane.normal, self.axis).abs() <= DIRECTION && plane.offset.abs() <= LENGTH
    }

    fn angular_interval(&self) -> Option<[f64; 2]> {
        let normals = self
            .clips
            .planes
            .iter()
            .filter(|plane| self.radial_plane(plane) && !self.clips.plane_is_delegated(plane))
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

    fn axial_plane(&self, plane: &HalfSpace) -> bool {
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
        for plane in self
            .clips
            .planes
            .iter()
            .filter(|plane| self.axial_plane(plane) && !self.clips.plane_is_delegated(plane))
        {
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
        // Clip the bounded base without fitting elliptical trims to circles.
        let span = self.outer.hypot(start.abs().max(end.abs()));
        for &plane in self.clips.planes.iter().filter(|plane| {
            !self.radial_plane(plane)
                && !self.axial_plane(plane)
                && !self.clips.plane_is_delegated(plane)
        }) {
            let Some(clipped) = self.clips.intersect_plane(&mut model, root, plane, span) else {
                return Ok(None);
            };
            root = clipped;
        }
        for envelope in &self.envelopes {
            root = envelope.intersect(&mut model, root, start, end)?;
        }
        let Some(clipped) = self.clips.clip_cylinders(&mut model, root, span) else {
            return Ok(None);
        };
        root = clipped;
        model.add_root(root)?;
        model.validate()?;
        Ok(Some((model, root)))
    }
}

/// Local component proposal, not a separately certified source solid.
/// The assembly's complete oriented source boundary is the acceptance oracle.
pub(super) fn propose_bend(
    solid: &ReducedSolid,
    pair: &SheetCylinderPair,
    interfaces: &std::collections::BTreeMap<u64, PlaneSupport>,
) -> Result<Option<(CadModel, NodeId)>> {
    let Some(band) = Band::from_bend_pair(solid, pair, interfaces) else {
        return Ok(None);
    };
    band.model()
}

pub(crate) fn propose(solid: &ReducedSolid) -> Result<Vec<CadFragment>> {
    let Some(band) = Band::from_solid(solid) else {
        return Ok(Vec::new());
    };
    // A transverse sector or complete tube is already handled by ordinary
    // extrusion/revolution. This tier addresses nontrivial clipping.
    if band.envelopes.is_empty()
        && !band
            .clips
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
    use crate::{cad_ir::BooleanOp, cad_kernel::monstertruck::MonstertruckKernel};

    #[test]
    fn boolean_tangent_transition_closes_annular_sector() -> Result<()> {
        // Independent source: intersect a quarter-annular solid with one
        // rounded profile extruded sideways. Its top remains planar on
        // one side of the tangent generator and cylindrical on the other.
        let mut original = CadModel::new();
        let arc = |radius_mm, start_angle_rad, end_angle_rad| Curve2d::CircleArc {
            center_mm: [0., 0.],
            radius_mm,
            start_angle_rad,
            end_angle_rad,
        };
        let line = |start_mm, end_mm| Curve2d::Line { start_mm, end_mm };
        let sector = original.add_node(CadNode::Extrude {
            profile: Profile2d {
                loops: vec![ProfileLoop {
                    curves: vec![
                        arc(2., 0., PI * 0.5),
                        line([0., 2.], [0., 1.5]),
                        arc(1.5, PI * 0.5, 0.),
                        line([1.5, 0.], [2., 0.]),
                    ],
                }],
            },
            vector_mm: [0., 0., 5.],
        });
        let clip = original.add_node(CadNode::Extrude {
            profile: Profile2d {
                loops: vec![ProfileLoop {
                    curves: vec![
                        line([-1., -1.], [2.4, -1.]),
                        line([2.4, -1.], [2.4, 1.8]),
                        Curve2d::CircleArc {
                            center_mm: [1.2, 1.8],
                            radius_mm: 1.2,
                            start_angle_rad: 0.,
                            end_angle_rad: PI * 0.5,
                        },
                        line([1.2, 3.], [-1., 3.]),
                        line([-1., 3.], [-1., -1.]),
                    ],
                }],
            },
            vector_mm: [0., 0., 4.],
        });
        let clip = original.add_node(CadNode::Transform {
            child: clip,
            transform: local_frame_transform(
                [0., 3., 0.],
                [1., 0., 0.],
                [0., 0., 1.],
                [0., -1., 0.],
            ),
        });
        let root = original.add_node(CadNode::Boolean {
            op: BooleanOp::Intersection,
            children: vec![sector, clip],
        });
        original.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&original, root).map_err(|error| {
            anyhow::anyhow!("independent rounded-sector reference Boolean failed: {error:#}")
        })?;
        assert!(kernel.summarize(&evaluated).is_single_solid());
        // A closed shell alone is insufficient: the planar cap must meet
        // both annular skins at the exact tangent generator x=1.2, z=3.
        let bytes = kernel.to_step(&evaluated)?;
        use crate::kernel_source_load::{SourceScope, SourceStepLoadInspector};
        use crate::kernel_topology::SourceTopologyEditor;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes.as_bytes())?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one rounded sector");
        };
        let edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        let native = kernel.edited_source_reduced_brep(&edited)?;
        let tolerance = native.recovery_tolerance_mm();
        let top = native
            .faces()
            .filter(|face| {
                matches!(face.surface, crate::brep::SurfaceSupport::Plane(plane)
                if (plane.origin_mm[2] - 3.).abs() <= tolerance
                    && (plane.normal[2].abs() - 1.).abs() <= tolerance)
            })
            .collect::<Vec<_>>();
        assert_eq!(
            top.len(),
            1,
            "the planar cap must survive the tangent transition"
        );
        for expected in [[1.2, 0.9, 3.], [1.2, 1.6, 3.]] {
            assert!(
                top[0].loop_edges().any(|edge| {
                    [edge.start_mm, edge.end_mm].into_iter().any(|point| {
                        crate::math3::norm(crate::math3::sub(point, expected)) <= tolerance
                    })
                }),
                "missing exact tangent generator endpoint {expected:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn stepped_axial_end_preserves_the_complete_annular_material() -> Result<()> {
        // Independent source: intersect a single swept quarter-annulus
        // with a prism whose axial height has two flat stations joined
        // by an oblique transition. Neither flat cap is a global constraint.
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
        let clip = original.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(vec![
                [-1., -1.],
                [3., -1.],
                [3., 3.],
                [1.3, 3.],
                [0.7, 2.],
                [-1., 2.],
            ])?,
            vector_mm: [0., 0., 4.],
        });
        let clip = original.add_node(CadNode::Transform {
            child: clip,
            transform: local_frame_transform(
                [0., 3., 0.],
                [1., 0., 0.],
                [0., 0., 1.],
                [0., -1., 0.],
            ),
        });
        let root = original.add_node(CadNode::Boolean {
            op: BooleanOp::Intersection,
            children: vec![sector, clip],
        });
        original.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        let evaluated = kernel.evaluate(&original, root).map_err(|error| {
            anyhow::anyhow!("independent stepped sector evaluation failed: {error:#}")
        })?;
        assert!(kernel.summarize(&evaluated).is_single_solid());
        let bytes = kernel.to_step(&evaluated)?;
        use crate::kernel_source_load::{SourceScope, SourceStepLoadInspector};
        use crate::kernel_topology::SourceTopologyEditor;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes.as_bytes())?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one stepped sector");
        };
        let entities = &document.as_ref().data[loaded.source.data_section].entities;
        let index = crate::step_graph::build_index(entities);
        let source = SourceRecovery::from_physical(loaded.source.id, entities, &index, &kernel)
            .ok_or_else(|| anyhow::anyhow!("missing original stepped-sector proof"))?;
        let edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        let native = kernel.edited_source_reduced_brep(&edited)?;
        for solid in [
            source
                .reduced_solid()
                .ok_or_else(|| anyhow::anyhow!("missing source reduction"))?,
            &native,
        ] {
            let proposals = propose(solid)?;
            let [proposal] = proposals.as_slice() else {
                anyhow::bail!("missing continuous axial envelope");
            };
            let result = kernel
                .evaluate(&proposal.model, proposal.root)
                .map_err(|error| {
                    anyhow::anyhow!("reconstructed stepped sector evaluation failed: {error:#}")
                })?;
            anyhow::ensure!(
                source.matches_evaluated_boundary(&result)?,
                "axial envelope changed the complete oriented source boundary"
            );
        }
        Ok(())
    }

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
        use crate::kernel_source_load::{SourceScope, SourceStepLoadInspector};
        use crate::kernel_topology::SourceTopologyEditor;
        let bytes = kernel.to_step(&evaluated)?;
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes.as_bytes())?.exchange,
        )?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one native sector");
        };
        let edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
        let native = kernel.edited_source_reduced_brep(&edited)?;
        let mut sides = native
            .faces()
            .filter_map(|face| {
                let (cylinder, outward) =
                    face.oriented_cylinder(native.recovery_tolerance_mm().min(LENGTH))?;
                Some((cylinder.radius_mm, outward))
            })
            .collect::<Vec<_>>();
        sides.sort_by(|a, b| a.0.total_cmp(&b.0));
        anyhow::ensure!(
            sides.len() == 2 && !sides[0].1 && sides[1].1,
            "native chart orientation lost material-side identity: {sides:?}"
        );
        let candidates = propose(&native)?;
        let [native] = candidates.as_slice() else {
            anyhow::bail!("expected one native clipped sector proposal");
        };
        let rebuilt = kernel.evaluate(&native.model, native.root)?;
        anyhow::ensure!(
            source.matches_evaluated_boundary(&rebuilt)?,
            "native clipped sector boundary mismatch"
        );

        Ok(())
    }
}
