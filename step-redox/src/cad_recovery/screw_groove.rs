//! Reconstruct source-connected screw strip families as editable cutting tools.
//! These are material hypotheses: carrier identity and a common meridian do
//! not establish the trimmed occupied boundary of the original solid.

use super::solid::local_frame_transform;
use crate::{
    brep::{self, SurfaceSupport},
    cad_ir::{
        Axis3, CadModel, CadNode, NodeId, Profile2d, ProofStatus, Provenance, SweepPath3d,
        SweepSegment3d,
    },
    reduced_brep::{ReducedFace, ReducedSolid},
};
use anyhow::{Result, ensure};
use monstertruck_geometry::{
    prelude::*,
    rational_screw::{RationalScrewMotion, RationalScrewStrip},
};
use monstertruck_io::step::load::{StepModelSpace, units::SourceLengthUnits};
use std::collections::{BTreeSet, HashMap};
use step_p21::ast::EntityInstance;

mod restore;
mod stock;
mod trim;
pub use stock::{ScrewStockBand, ScrewStockEnvelope};
pub use trim::ScrewGrooveTrimCertificate;
pub use trim::{CertifiedScrewBoundary, CertifiedScrewChain, CertifiedScrewStrip};

/// A connected external screw groove, with the original authored sweep
/// domain (which can extend beyond the actual trimmed groove at both ends).
#[derive(Debug, Clone)]
pub struct RationalScrewGroove {
    pub solid_id: u64,
    pub strip_face_ids: Vec<u64>,
    /// Source faces in the same order as the open meridian segments.
    pub meridian_face_ids: Vec<u64>,
    pub mouth_cylinder_face_ids: Vec<u64>,
    pub motion: RationalScrewMotion,
    /// Ordered open meridian profile, from one mouth edge to the other.
    /// Coordinates are radial distance and axial station relative to the motion origin.
    pub meridian_mm: Vec<[f64; 2]>,
    pub radial_direction: Vector3,
    pub mouth_radius_mm: f64,
    pub max_chart_residual_mm: f64,
    /// Witnessed local outer stock; absent when the source interfaces do not suffice.
    pub stock: Option<ScrewStockEnvelope>,
}

impl RationalScrewGroove {
    /// Certify the complete authored local screw trim against independently
    /// constructed bounded curves. This does not certify the whole solid.
    ///
    /// # Errors
    /// Refuses incomplete or ambiguous local trim coverage.
    pub fn certify_local_trim(
        &self,
        exchange: &step_p21::ast::Exchange,
        source: crate::SourceEntity,
    ) -> Result<ScrewGrooveTrimCertificate> {
        let solid = crate::kernel_topology::source_reduced_solid(exchange, source)?;
        let entities = &exchange.data[source.data_section].entities;
        let index = crate::step_graph::build_index(entities);
        let units = SourceLengthUnits::new(entities, &index);
        let space = units.model_space(source.id)?;
        Ok(trim::certify_geometry(&solid, self, entities, &index, space)?.certificate)
    }

    /// Plan an atomic restoration of the pre-groove outer stock, retaining all
    /// unaffected source topology. This is a material hypothesis: callers
    /// must qualify the complete forward subtraction before admission.
    ///
    /// # Errors
    /// Incomplete rim coverage, inconsistent identities or unsupported charts
    /// cannot produce a native restoration transaction.
    pub fn restoration_patch(
        &self,
        exchange: &step_p21::ast::Exchange,
        source: crate::SourceEntity,
        provenance: &crate::kernel_source_load::KernelTopologyProvenance,
    ) -> Result<crate::kernel_topology::KernelTopologyPatch> {
        let solid = crate::kernel_topology::source_reduced_solid(exchange, source)?;
        restore::plan(&solid, self, source.data_section, provenance)
    }

    /// Build an independently editable candidate cutting tool. The
    /// clearance extends only the unobserved closure, not the authored
    /// flank segments. The caller must independently verify a difference
    /// operation against the original bounded solid before accepting it.
    ///
    /// # Errors
    /// Invalid profiles or clearance cannot be lowered to a sweep.
    pub fn tool_model(&self, radial_clearance_mm: f64) -> Result<(CadModel, NodeId)> {
        ensure!(
            radial_clearance_mm.is_finite() && radial_clearance_mm >= 0.0,
            "invalid screw tool clearance"
        );
        ensure!(self.meridian_mm.len() >= 3, "missing screw groove profile");
        let mut points = self.meridian_mm.clone();
        if radial_clearance_mm > 0.0 {
            let outer = self.mouth_radius_mm + radial_clearance_mm;
            points.push([
                outer,
                points
                    .last()
                    .ok_or_else(|| anyhow::anyhow!("missing screw groove profile"))?[1],
            ]);
            points.push([outer, points[0][1]]);
        }
        // Choose a right-handed profile frame facing the sweep motion.
        let axis = self.motion.axis();
        let radial = self.radial_direction;
        let y_axis = -axis * self.motion.angle_rad().signum();
        let z_axis = radial.cross(&(y_axis));
        for point in &mut points {
            point[1] *= -self.motion.angle_rad().signum();
        }
        let area = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(a, b)| a[1].mul_add(-b[0], a[0] * b[1]))
            .sum::<f64>();
        ensure!(
            area.is_finite() && area.abs() > 0.0,
            "degenerate screw groove profile"
        );
        if area < 0.0 {
            points.reverse();
        }
        let origin = self.motion.origin();
        let mut model = CadModel::new();
        let root = model.add_node(CadNode::Sweep {
            profile: Profile2d::polygon(points)?,
            path: SweepPath3d {
                initial_transform: local_frame_transform(
                    origin.into(),
                    radial.into(),
                    y_axis.into(),
                    z_axis.into(),
                ),
                segments: vec![SweepSegment3d::Screw {
                    axis: Axis3 {
                        origin_mm: origin.into(),
                        direction: axis.into(),
                    },
                    angle_rad: self.motion.angle_rad(),
                    axial_travel_mm: self.motion.axial_travel_mm(),
                    spans: self.motion.spans(),
                }],
                closed: false,
            },
        });
        let mut source_entity_ids = vec![self.solid_id];
        source_entity_ids.extend(&self.strip_face_ids);
        source_entity_ids.extend(&self.mouth_cylinder_face_ids);
        source_entity_ids.sort_unstable();
        source_entity_ids.dedup();
        model.set_provenance(
            root,
            Provenance {
                source_entity_ids,
                proof: ProofStatus::HeuristicCandidate,
                max_residual_mm: None,
            },
        )?;
        model.add_root(root)?;
        model.validate()?;
        Ok((model, root))
    }
}

struct Strip<'a> {
    face: &'a ReducedFace,
    chart: RationalScrewStrip,
    edges: BTreeSet<u64>,
}

#[derive(Clone, Copy)]
struct AlignedStrip {
    section: [Point3; 2],
    residual: f64,
    reversed_motion: bool,
}

fn aligned_strip(
    reference: RationalScrewMotion,
    chart: RationalScrewStrip,
    tolerance: f64,
) -> Option<AlignedStrip> {
    let motion = chart.motion;
    if motion.spans() != reference.spans() {
        return None;
    }
    let count = motion.spans().checked_mul(2)?.checked_add(1)?;
    [false, true]
        .into_iter()
        .filter_map(|reverse| {
            let section = if reverse {
                chart
                    .section
                    .map(|p| motion.end_transform().transform_point(&(p)))
            } else {
                chart.section
            };
            let mut error = 0.0_f64;
            let mut weight_error = 0.0_f64;
            let mut extent = 0.0_f64;
            for (start, authored_start) in section.into_iter().zip(chart.section) {
                for i in 0..count {
                    let (p, w) = reference.control(start, i)?;
                    let (q, v) =
                        motion.control(authored_start, if reverse { count - 1 - i } else { i })?;
                    error = error.max(p.distance(q));
                    weight_error = weight_error.max((v / w - 1.0).abs());
                    extent = extent.max(p.distance(section[0]));
                }
            }
            if weight_error >= 1.0 {
                return None;
            }
            let residual =
                chart.max_deviation_mm + error + 4.0 * extent * weight_error / (1.0 - weight_error);
            (residual <= tolerance).then_some(AlignedStrip {
                section,
                residual,
                reversed_motion: reverse,
            })
        })
        .min_by(|a, b| a.residual.total_cmp(&b.residual))
}

fn common_rail(
    first: &Strip<'_>,
    second: &Strip<'_>,
    a: AlignedStrip,
    b: AlignedStrip,
    tolerance: f64,
) -> bool {
    if first.edges.is_disjoint(&second.edges) {
        return false;
    }
    // A shared authored edge and a unique matching full-motion rail are
    // both necessary. Merely having coincident carrier axes is not enough.
    a.section
        .iter()
        .flat_map(|p| b.section.iter().map(move |q| p.distance(*q)))
        .filter(|&distance| distance <= tolerance)
        .count()
        == 1
}

fn coaxial_mouth(
    face: &ReducedFace,
    motion: RationalScrewMotion,
    radius: f64,
    tolerance: f64,
) -> bool {
    let SurfaceSupport::Cylinder(cylinder) = face.surface else {
        return false;
    };
    let axis = Vector3::from(cylinder.axis);
    let origin = Point3::from(cylinder.axis_origin_mm);
    face.surface_forward
        && axis.cross(&(motion.axis())).norm()
            <= monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.angular
        && (origin - motion.origin()).cross(&(motion.axis())).norm() <= tolerance
        && (cylinder.radius_mm - radius).abs() <= tolerance
}

#[expect(
    clippy::too_many_lines,
    reason = "Traverse the complete shared-edge-connected meridian and validate its physical mouth."
)]
fn connected_profile(
    solid: &ReducedSolid,
    strips: &[Strip<'_>],
    family: &[(usize, AlignedStrip)],
    motion: RationalScrewMotion,
) -> Option<RationalScrewGroove> {
    let tolerance = solid.recovery_tolerance_mm();
    // Build the open cross-section graph from actual incident strip faces.
    // Unrelated coincident vertices are not silently welded.
    let mut links = vec![[None; 2]; family.len()];
    for (i, &(a, x)) in family.iter().enumerate() {
        for (j, &(b, y)) in family.iter().enumerate().skip(i + 1) {
            if !common_rail(&strips[a], &strips[b], x, y, tolerance) {
                continue;
            }
            for (p, point) in x.section.iter().enumerate() {
                for (q, other) in y.section.iter().enumerate() {
                    if point.distance(*other) <= tolerance
                        && (links[i][p].replace((j, q)).is_some()
                            || links[j][q].replace((i, p)).is_some())
                    {
                        return None;
                    }
                }
            }
        }
    }
    let ends = links
        .iter()
        .enumerate()
        .flat_map(|(i, sides)| {
            sides
                .iter()
                .enumerate()
                .filter_map(move |(j, side)| side.is_none().then_some((i, j)))
        })
        .collect::<Vec<_>>();
    let [start, end] = ends.as_slice() else {
        return None;
    };
    let mut cursor = *start;
    let mut visited = BTreeSet::new();
    let mut points = vec![family[cursor.0].1.section[cursor.1]];
    let mut residual = 0.0_f64;
    let mut meridian_face_ids = Vec::new();
    loop {
        if !visited.insert(cursor.0) {
            return None;
        }
        let strip = family[cursor.0].1;
        meridian_face_ids.push(strips[family[cursor.0].0].face.id);
        residual = residual
            .max(strip.residual)
            .max(points.last()?.distance(strip.section[cursor.1]));
        let exit = 1 - cursor.1;
        points.push(strip.section[exit]);
        if let Some(next) = links[cursor.0][exit] {
            cursor = next;
        } else {
            if (cursor.0, exit) != *end {
                return None;
            }
            break;
        }
    }
    if visited.len() != family.len() || family.len() < 2 {
        return None;
    }

    let origin = motion.origin();
    let axis = motion.axis();
    let first = points[0] - origin;
    let radial = first - axis * axis.dot(&(first));
    let radius = radial.norm();
    if radius <= tolerance {
        return None;
    }
    let radial_direction = radial / radius;
    let normal = axis.cross(&(radial_direction));
    let meridian_mm = points
        .iter()
        .map(|point| {
            let local = *point - origin;
            let r = radial_direction.dot(&(local));
            (r > tolerance && normal.dot(&(local)).abs() <= tolerance)
                .then_some([r, axis.dot(&(local))])
        })
        .collect::<Option<Vec<_>>>()?;
    let last = *meridian_mm.last()?;
    if (last[0] - radius).abs() > tolerance
        || meridian_mm[1..meridian_mm.len() - 1]
            .iter()
            .any(|p| p[0] >= radius - tolerance)
        || (last[1] - meridian_mm[0][1]).abs() <= tolerance
        || residual > tolerance
    {
        return None;
    }
    // Both open sides must be actually incident to outward cylindrical
    // material at the recovered mouth radius. This distinguishes a groove
    // from a free screw-swept rib or an unrelated connected ruled strip.
    let mut mouth_faces = BTreeSet::new();
    for (i, _) in ends {
        let strip = &strips[family[i].0];
        let incident = solid
            .faces()
            .filter(|face| {
                coaxial_mouth(face, motion, radius, tolerance)
                    && face
                        .loop_edges()
                        .any(|edge| strip.edges.contains(&edge.edge_id))
            })
            .map(|face| face.id)
            .collect::<Vec<_>>();
        if incident.is_empty() {
            return None;
        }
        mouth_faces.extend(incident);
    }
    let mut strip_face_ids = family
        .iter()
        .map(|(i, _)| strips[*i].face.id)
        .collect::<Vec<_>>();
    strip_face_ids.sort_unstable();
    Some(RationalScrewGroove {
        solid_id: solid.solid_id(),
        strip_face_ids,
        meridian_face_ids,
        mouth_cylinder_face_ids: mouth_faces.into_iter().collect(),
        motion,
        meridian_mm,
        radial_direction,
        mouth_radius_mm: radius,
        max_chart_residual_mm: residual,
        stock: None,
    })
}

pub(super) fn detect_in_solid(
    solid: &ReducedSolid,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Vec<RationalScrewGroove> {
    let tolerance = solid.recovery_tolerance_mm();
    let strips = solid
        .faces()
        .filter_map(|face| {
            let surface_id = brep::face_surface(face.id, entities, index)?;
            let chart = crate::surface_recovery::analyze_rational_screw_strip(
                surface_id, entities, index, tolerance, space,
            )?;
            Some(Strip {
                face,
                chart,
                edges: face.loop_edges().map(|edge| edge.edge_id).collect(),
            })
        })
        .collect::<Vec<_>>();
    let mut used = BTreeSet::new();
    let mut result = Vec::new();
    for (seed, strip) in strips.iter().enumerate() {
        if used.contains(&seed) {
            continue;
        }
        let motion = strip.chart.motion;
        let aligned = strips
            .iter()
            .map(|strip| aligned_strip(motion, strip.chart, tolerance))
            .collect::<Vec<_>>();
        let Some(first) = aligned[seed] else {
            continue;
        };
        let mut family = vec![(seed, first)];
        used.insert(seed);
        let mut cursor = 0;
        while cursor < family.len() {
            let (i, a) = family[cursor];
            cursor += 1;
            for (j, b) in aligned.iter().enumerate() {
                if used.contains(&j) {
                    continue;
                }
                if let Some(b) = *b
                    && common_rail(&strips[i], &strips[j], a, b, tolerance)
                {
                    used.insert(j);
                    family.push((j, b));
                }
            }
        }
        if let Some(mut candidate) = connected_profile(solid, &strips, &family, motion) {
            candidate.stock = stock::recover(solid, &candidate);
            result.push(candidate);
        }
    }
    result
}

/// Discover and prove screw families under the caller's physical boundary
/// comparison budget. Only independently qualified families contribute
/// witnesses. Unsupported regions still fail the ordinary boundary proof.
pub fn certified_screw_boundaries(
    solid_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
    tolerance_mm: f64,
) -> Vec<CertifiedScrewBoundary> {
    let Some(solid) = ReducedSolid::from_step(solid_id, entities, index, space, tolerance_mm)
    else {
        return Vec::new();
    };
    if solid.validate_closed_topology().is_none() {
        return Vec::new();
    }
    detect_in_solid(&solid, entities, index, space)
        .into_iter()
        .filter_map(|groove| trim::certify_geometry(&solid, &groove, entities, index, space).ok())
        .collect()
}

/// Discover connected screw groove tool candidates in physical millimetres.
///
/// The authored rational sweep and the mouth support are retained separately
/// from the trim: no source solid is admitted by this detector alone.
#[must_use = "The returned candidates must be independently qualified before recovery."]
pub fn detect_rational_screw_grooves(entities: &[EntityInstance]) -> Vec<RationalScrewGroove> {
    let index = crate::step_graph::build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let ids = brep::manifold_solid_ids(entities);
    crate::reduced_brep::physical_step_solids(entities, &index, &units, &ids)
        .filter_map(|solid| {
            let space = units.model_space(solid.solid_id()).ok()?;
            Some(detect_in_solid(&solid, entities, &index, space))
        })
        .flatten()
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_io::step::load::ParsedStepSource;

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_antenna_screw_groove_restores_stock_topology() -> Result<()> {
        use crate::{
            cad_kernel::{CadKernel, monstertruck::MonstertruckKernel},
            kernel_source_load::{SourceScope, SourceStepLoadInspector},
            kernel_topology::SourceTopologyEditor,
        };
        let parsed = ParsedStepSource::parse(include_bytes!(
            "../../validation/fixtures/native_split_ring_antenna.step"
        ))?;
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(parsed.exchange)?;
        let load = kernel.inspect_source_document(&document, SourceScope::Document)?;
        let source = load
            .solids
            .iter()
            .find(|solid| solid.source.id == 4570)
            .ok_or_else(|| anyhow::anyhow!("missing antenna solid"))?;
        let provenance = source
            .topology_provenance
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("missing antenna topology provenance"))?;
        let exchange = document.as_ref();
        let entities = &exchange.data[source.source.data_section].entities;
        let candidates = detect_rational_screw_grooves(entities);
        let [groove] = candidates.as_slice() else {
            anyhow::bail!("expected one groove");
        };
        let original = crate::kernel_topology::source_reduced_solid(exchange, source.source)?;
        let stock = groove
            .stock
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("missing stock envelope"))?;
        let patch = groove.restoration_patch(exchange, source.source, provenance)?;
        let kernel = kernel.for_source_recovery(original.recovery_tolerance_mm());
        let edited = kernel.edit_source_topology(&document, source.source, &[patch])?;
        let evidence = kernel.inspect_edited_source(&edited)?;
        assert_eq!(evidence.boundary_shells, 1);
        let neighborhood = groove
            .strip_face_ids
            .iter()
            .copied()
            .chain(
                stock
                    .bands
                    .iter()
                    .flat_map(|band| band.face_ids.iter().copied()),
            )
            .collect::<BTreeSet<_>>();
        assert_eq!(
            evidence.faces,
            original.faces().count() - neighborhood.len() + 2 * stock.bands.len()
        );
        let retained = &evidence.retained_source_topology;
        for face in original.faces() {
            let id = retained.face_for_source_id(source.source.data_section, face.id);
            if !neighborhood.contains(&face.id) {
                assert_eq!(
                    id,
                    provenance.face_for_source_id(source.source.data_section, face.id),
                    "unrelated source face #{} lost native identity",
                    face.id
                );
            }
            if groove.strip_face_ids.contains(&face.id) {
                assert!(id.is_none());
            }
        }
        let reduced = kernel.edited_source_reduced_brep(&edited)?;
        let restored = stock
            .bands
            .iter()
            .flat_map(|band| {
                band.face_ids
                    .iter()
                    .filter_map(|&id| retained.face_for_source_id(source.source.data_section, id))
            })
            .collect::<Vec<_>>();
        assert_eq!(restored.len(), 2 * stock.bands.len());
        for id in restored {
            let face = reduced
                .face(id.raw())
                .ok_or_else(|| anyhow::anyhow!("missing restored face"))?;
            assert!(matches!(
                face.surface,
                SurfaceSupport::Cone(_) | SurfaceSupport::Cylinder(_)
            ));
            assert_eq!(face.loops.len(), 1);
            assert!(face.loop_edges().all(|edge| matches!(
                edge.support,
                brep::CurveSupport::Circle(_) | brep::CurveSupport::Line(_)
            )));
        }
        Ok(())
    }

    #[test]
    fn native_antenna_screw_groove_trim_covers_authored_curves() -> Result<()> {
        let parsed = ParsedStepSource::parse(include_bytes!(
            "../../validation/fixtures/native_split_ring_antenna.step"
        ))?;
        let entities = &parsed.exchange.data[0].entities;
        let index = crate::step_graph::build_index(entities);
        let source = monstertruck_io::step::load::source::StepSection::new(0, entities, &index)
            .entity(4570)
            .ok_or_else(|| anyhow::anyhow!("missing antenna solid"))?
            .source();
        let grooves = detect_rational_screw_grooves(entities);
        let [groove] = grooves.as_slice() else {
            anyhow::bail!("expected one screw groove");
        };
        let proof = groove.certify_local_trim(&parsed.exchange, source)?;
        assert_eq!(proof.face_ids, [467, 1504, 2174]);
        let solid = crate::kernel_topology::source_reduced_solid(&parsed.exchange, source)?;
        let expected = solid
            .faces()
            .filter(|face| proof.face_ids.contains(&face.id))
            .flat_map(|face| face.loop_edges().map(|edge| edge.edge_id))
            .collect::<BTreeSet<_>>();
        assert_eq!(
            proof.edge_ids.into_iter().collect::<BTreeSet<_>>(),
            expected
        );
        assert!(proof.max_residual_mm <= solid.recovery_tolerance_mm());
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn native_antenna_screw_groove_boolean_partitions() -> Result<()> {
        use crate::cad_ir::BooleanOp;
        use crate::cad_kernel::{CadKernel, ReplayMode, monstertruck::MonstertruckKernel};
        use crate::cad_recovery::{ConstructiveStep, compose_constructive_sequence_model};

        let parsed = ParsedStepSource::parse(include_bytes!(
            "../../validation/fixtures/native_split_ring_antenna.step"
        ))?;
        let candidates = detect_rational_screw_grooves(&parsed.exchange.data[0].entities);
        let [groove] = candidates.as_slice() else {
            anyhow::bail!("expected one screw groove");
        };
        let (stock, stock_root) = groove.stock_model()?;
        let (tool, tool_root) = groove.tool_model(0.1)?;
        let kernel = MonstertruckKernel::project_standard();
        for operation in [BooleanOp::Difference, BooleanOp::Intersection] {
            let (model, root) = compose_constructive_sequence_model(&[
                ConstructiveStep {
                    model: &stock,
                    root: stock_root,
                    operation: None,
                },
                ConstructiveStep {
                    model: &tool,
                    root: tool_root,
                    operation: Some(operation),
                },
            ])?;
            // AnalyticOnly excludes the generic intersection marcher.
            let evaluated = kernel.evaluate_replay(&model, root, None, ReplayMode::AnalyticOnly)?;
            let [shell] = evaluated.solid().boundaries().as_slice() else {
                anyhow::bail!("expected one regularized material partition");
            };
            shell.check_solid_boundary()?;
            assert!(shell.edge_iter().all(|edge| edge.is_geometric_consistent()));
            assert_eq!(
                shell
                    .iter()
                    .filter(|face| matches!(
                        face.surface(),
                        monstertruck_modeling::Surface::NurbsSurface(_)
                    ))
                    .count(),
                3
            );
            assert!(
                kernel.summarize(&evaluated).is_single_solid(),
                "native {operation:?} must have geometrically consistent bounded faces"
            );
            if operation == BooleanOp::Difference {
                let export = kernel.to_step(&evaluated)?;
                let parsed = ParsedStepSource::parse(export.as_bytes())?;
                let entities = &parsed.exchange.data[0].entities;
                let recovered = detect_rational_screw_grooves(entities);
                let [recovered] = recovered.as_slice() else {
                    anyhow::bail!("native Boolean export lost its screw family");
                };
                let index = crate::step_graph::build_index(entities);
                let source =
                    monstertruck_io::step::load::source::StepSection::new(0, entities, &index)
                        .entity(recovered.solid_id)
                        .ok_or_else(|| anyhow::anyhow!("replayed source missing"))?
                        .source();
                let certificate = recovered.certify_local_trim(&parsed.exchange, source)?;
                assert_eq!(certificate.face_ids.len(), 3);
            }
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "Check reversed and perturbed groove charts against the same physical-boundary oracle."
    )]
    fn native_antenna_screw_groove_whole_boundary_comparison() -> Result<()> {
        use crate::boundary_proof::{
            OrientedSupportKey, compare_diagnostics, physical_boundary_diagnostic,
        };
        use crate::cad_ir::BooleanOp;
        use crate::cad_kernel::{CadKernel, ReplayMode, monstertruck::MonstertruckKernel};
        use crate::cad_recovery::{ConstructiveStep, compose_constructive_sequence_model};

        let parsed = ParsedStepSource::parse(include_bytes!(
            "../../validation/fixtures/native_split_ring_antenna.step"
        ))?;
        let entities = &parsed.exchange.data[0].entities;
        let candidates = detect_rational_screw_grooves(entities);
        let [groove] = candidates.as_slice() else {
            anyhow::bail!("expected one groove");
        };
        let diagnostic = |id, entities: &[EntityInstance]| {
            let index = crate::step_graph::build_index(entities);
            let units = SourceLengthUnits::new(entities, &index);
            physical_boundary_diagnostic(id, entities, &index, &units, 0.01, false)
        };
        let authored = diagnostic(groove.solid_id, entities);
        assert!(
            authored.supported,
            "original antenna: {:?}",
            authored.reason
        );
        assert_eq!(
            authored
                .signature
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("missing authored signature"))?
                .supports
                .iter()
                .filter(|key| matches!(key, OrientedSupportKey::ScrewStrip { .. }))
                .count(),
            3
        );
        let kernel = MonstertruckKernel::project_standard();
        let generate = |groove: &RationalScrewGroove| -> Result<_> {
            let (stock, stock_root) = groove.stock_model()?;
            let (tool, tool_root) = groove.tool_model(0.1)?;
            let (model, root) = compose_constructive_sequence_model(&[
                ConstructiveStep {
                    model: &stock,
                    root: stock_root,
                    operation: None,
                },
                ConstructiveStep {
                    model: &tool,
                    root: tool_root,
                    operation: Some(BooleanOp::Difference),
                },
            ])?;
            let evaluated = kernel.evaluate_replay(&model, root, None, ReplayMode::AnalyticOnly)?;
            let parsed = ParsedStepSource::parse(kernel.to_step(&evaluated)?.as_bytes())?;
            let entities = &parsed.exchange.data[0].entities;
            let ids = brep::manifold_solid_ids(entities);
            let [id] = ids.as_slice() else {
                anyhow::bail!("expected one solid");
            };
            let boundary = diagnostic(*id, entities);
            ensure!(
                boundary.supported,
                "generated screw boundary: {:?}",
                boundary.reason
            );
            Ok(boundary)
        };
        let forward = generate(groove)?;
        let mut reversed = groove.clone();
        let motion = groove.motion;
        reversed.motion = RationalScrewMotion::new(
            motion.origin(),
            motion.axis(),
            -motion.angle_rad(),
            -motion.axial_travel_mm(),
            motion.spans(),
        )
        .ok_or_else(|| anyhow::anyhow!("invalid reversed screw motion"))?;
        reversed.radial_direction = motion
            .end_transform()
            .transform_vector(&(groove.radial_direction));
        for point in &mut reversed.meridian_mm {
            point[1] += motion.axial_travel_mm();
        }
        let reverse = generate(&reversed)?;
        assert!(
            compare_diagnostics(&forward, &reverse),
            "reversed screw chart must retain its physical boundary"
        );
        let mut changed = groove.clone();
        for point in &mut changed.meridian_mm {
            if point[0] < changed.mouth_radius_mm - 0.1 {
                point[0] += 0.02;
            }
        }
        let changed = generate(&changed)?;
        assert!(
            !compare_diagnostics(&forward, &changed),
            "a different groove depth must change the boundary"
        );
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "Exercise disjoint, rounded and interfering bores with the same independently generated stock."
    )]
    fn native_screw_cut_retains_hollow_host_and_unaffected_edges() -> Result<()> {
        use crate::cad_ir::{BooleanOp, EdgeSelector, EdgeTreatmentEdge, EdgeTreatmentProfile};
        use crate::cad_kernel::{CadKernel, ReplayMode, monstertruck::MonstertruckKernel};
        use crate::cad_recovery::{ConstructiveStep, compose_constructive_sequence_model};
        use anyhow::Context;
        use monstertruck_modeling::builder::{ScrewStockError, rational_screw_stock_cut_host};

        let parsed = ParsedStepSource::parse(include_bytes!(
            "../../validation/fixtures/native_split_ring_antenna.step"
        ))?;
        let candidates = detect_rational_screw_grooves(&parsed.exchange.data[0].entities);
        let [groove] = candidates.as_slice() else {
            anyhow::bail!("expected one screw groove");
        };
        let bands = &groove.stock.as_ref().context("missing local stock")?.bands;
        let mut envelope = vec![bands[0].endpoints_mm[0]];
        envelope.extend(bands.iter().map(|b| b.endpoints_mm[1]));
        let first = envelope[0];
        let last = *envelope.last().context("empty envelope")?;
        // A hollow turned host with shoulders extending beyond both stock
        // ends. Neither the bore nor these additional shoulders belongs
        // to the local screw tool's synthetic envelope.
        let middle = first[1].midpoint(last[1]);
        let make_host = |bore: f64, pocket: Option<f64>| -> Result<(CadModel, NodeId)> {
            let mut profile = vec![[bore, first[1] - 1.0], [first[0], first[1] - 1.0]];
            profile.extend_from_slice(&envelope);
            profile.extend([[last[0], last[1] + 1.0], [bore, last[1] + 1.0]]);
            if let Some(radius) = pocket {
                profile.extend([
                    [bore, middle + 0.4],
                    [radius, middle + 0.4],
                    [radius, middle - 0.4],
                    [bore, middle - 0.4],
                ]);
            }
            let mut model = CadModel::new();
            let revolve = model.add_node(CadNode::Revolve {
                profile: Profile2d::polygon(profile)?,
                axis: Axis3 {
                    origin_mm: [0.0; 3],
                    direction: [0.0, 1.0, 0.0],
                },
                angle_rad: std::f64::consts::TAU,
            });
            let radial = groove.radial_direction;
            let axis = groove.motion.axis();
            let root = model.add_node(CadNode::Transform {
                transform: local_frame_transform(
                    groove.motion.origin().into(),
                    radial.into(),
                    axis.into(),
                    radial.cross(&(axis)).into(),
                ),
                child: revolve,
            });
            model.add_root(root)?;
            model.validate()?;
            Ok((model, root))
        };
        let (host, root) = make_host(2.0, None)?;
        let kernel = MonstertruckKernel::project_standard();
        let original = kernel.evaluate(&host, root)?;
        let solid = original.solid();
        let mut cutter = groove.meridian_mm.clone();
        cutter.push([
            groove.mouth_radius_mm + 0.1,
            cutter.last().context("empty cutter")?[1],
        ]);
        cutter.push([groove.mouth_radius_mm + 0.1, cutter[0][1]]);
        let cut = rational_screw_stock_cut_host(
            solid,
            groove.motion,
            groove.radial_direction,
            &cutter,
            &envelope,
        )?;
        assert!(cut.is_geometric_consistent());
        // Require actual untouched bore identities, not merely a count
        // of regenerated faces or a volume near the expected result.
        let origin = groove.motion.origin();
        let axis = groove.motion.axis();
        let p = origin + groove.radial_direction * 2.0;
        let bore_surface = monstertruck_modeling::Surface::Revolution(Processor::new(
            RevolutionSurface::by_revolution(
                monstertruck_modeling::Curve::Line(Line(p, p + axis)),
                origin,
                axis,
            ),
        ));
        let bore_faces = solid
            .face_iter()
            .filter(|face| {
                monstertruck_modeling::same_analytic_surface_domain(
                    &face.surface(),
                    &bore_surface,
                    KERNEL_EPSILON,
                    1e-8,
                )
                .is_some()
            })
            .map(monstertruck_topology::Face::id)
            .collect::<Vec<_>>();
        ensure!(!bore_faces.is_empty(), "fixture bore faces missing");
        assert!(
            bore_faces
                .iter()
                .all(|id| cut.face_iter().any(|f| f.id() == *id))
        );
        let (clipped, clipped_root) = groove.clipped_tool_model(0.1)?;
        let (model, result) = compose_constructive_sequence_model(&[
            ConstructiveStep {
                model: &host,
                root,
                operation: None,
            },
            ConstructiveStep {
                model: &clipped,
                root: clipped_root,
                operation: Some(BooleanOp::Difference),
            },
        ])?;
        let replay = kernel.evaluate_replay(&model, result, None, ReplayMode::AnalyticOnly)?;
        assert!(kernel.summarize(&replay).is_single_solid());
        // A near-root bore remains disjoint and must also survive.
        let (bad, bad_root) = make_host(2.64, None)?;
        let bad = kernel.evaluate(&bad, bad_root)?;
        assert!(
            rational_screw_stock_cut_host(
                bad.solid(),
                groove.motion,
                groove.radial_direction,
                &cutter,
                &envelope
            )
            .is_ok()
        );
        // A turned internal pocket with a rounded shoulder lies entirely
        // inside the groove root. Its toroidal face and circular annular
        // cap can have Cartesian boxes (and rational control polygons)
        // that extend well past the root, despite disjoint actual material.
        let (mut rounded, child) = make_host(2.0, Some(2.35))?;
        rounded.roots.clear();
        let rounded_root = rounded.add_node(CadNode::EdgeTreatment {
            child,
            profile: EdgeTreatmentProfile::Round,
            edges: vec![EdgeTreatmentEdge {
                selector: EdgeSelector::Circle {
                    center_mm: (origin + axis * (middle - 0.4)).into(),
                    normal: axis.into(),
                    radius_mm: 2.0,
                },
                radius_mm: 0.1,
            }],
        });
        rounded.add_root(rounded_root)?;
        let rounded =
            kernel.evaluate_replay(&rounded, rounded_root, None, ReplayMode::AnalyticOnly)?;
        let tori = rounded
            .solid()
            .face_iter()
            .filter(|f| matches!(f.surface(), monstertruck_modeling::Surface::Torus(_)))
            .map(monstertruck_topology::Face::id)
            .collect::<Vec<_>>();
        ensure!(!tori.is_empty(), "fixture toroidal round missing");
        let cut = rational_screw_stock_cut_host(
            rounded.solid(),
            groove.motion,
            groove.radial_direction,
            &cutter,
            &envelope,
        )?;
        assert!(cut.is_geometric_consistent());
        assert!(
            tori.iter().all(|id| cut.face_iter().any(|f| f.id() == *id)),
            "disjoint internal rounded shoulder must retain original face identity"
        );
        // Conversely a pocket genuinely extending past the groove root
        // cannot be accepted by the disjoint-outer-band transaction.
        let (interfering, interfering_root) = make_host(2.0, Some(2.8))?;
        let interfering = kernel.evaluate(&interfering, interfering_root)?;
        assert!(matches!(
            rational_screw_stock_cut_host(
                interfering.solid(),
                groove.motion,
                groove.radial_direction,
                &cutter,
                &envelope
            ),
            Err(ScrewStockError::HostMismatch(_))
        ));
        // An explicit altered stock cannot be silently matched by the
        // original host's different carrier.
        let mut incorrect = envelope.clone();
        incorrect[1][0] += 0.01;
        assert!(matches!(
            rational_screw_stock_cut_host(
                solid,
                groove.motion,
                groove.radial_direction,
                &cutter,
                &incorrect
            ),
            Err(ScrewStockError::UnsupportedDomain | ScrewStockError::HostMismatch(_))
        ));
        Ok(())
    }

    #[test]
    fn native_antenna_screw_groove_has_authored_meridian_and_editable_tool() -> Result<()> {
        let document = ParsedStepSource::parse(include_bytes!(
            "../../validation/fixtures/native_split_ring_antenna.step"
        ))?;
        let candidates = detect_rational_screw_grooves(&document.exchange.data[0].entities);
        let [groove] = candidates.as_slice() else {
            anyhow::bail!("expected one screw groove, got {}", candidates.len());
        };
        assert_eq!(groove.strip_face_ids, [467, 1504, 2174]);
        assert!((groove.mouth_radius_mm - 3.1).abs() < 1e-8);
        assert!((groove.motion.pitch_mm() - 0.8).abs() < 1e-8);
        let points = &groove.meridian_mm;
        assert_eq!(points.len(), 4);
        assert!((points[1][0] - 2.666_987_3).abs() < 1e-8);
        assert!((points[2][0] - 2.666_987_3).abs() < 1e-8);
        assert!(((points[1][1] - points[2][1]).abs() - 0.2).abs() < 1e-8);
        assert!(((points[0][1] - points[3][1]).abs() - 0.7).abs() < 1e-8);
        let stock = groove
            .stock
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("source stock bands missing"))?;
        assert_eq!(stock.bands.len(), 3);
        let [first, middle, last] = stock.bands.as_slice() else {
            unreachable!()
        };
        for (band, expected_radii, height) in [
            (first, [2.65, 3.1], 0.45),
            (middle, [3.1, 3.1], 3.304_748_580_499_4),
            (last, [3.1, 2.65], 0.45),
        ] {
            for (p, r) in band.endpoints_mm.iter().zip(expected_radii) {
                assert!((p[0] - r).abs() < 1e-8);
            }
            assert!((band.endpoints_mm[1][1] - band.endpoints_mm[0][1] - height).abs() < 1e-7);
        }
        #[cfg(feature = "cad-kernel-monstertruck")]
        let (stock_model, stock_root) = groove.stock_model()?;
        let (clipped_model, clipped_root) = groove.clipped_tool_model(0.01)?;
        assert!(matches!(
            clipped_model.node(clipped_root)?,
            CadNode::Boolean {
                op: crate::cad_ir::BooleanOp::Intersection,
                ..
            }
        ));
        let (model, root) = groove.tool_model(0.01)?;
        assert!(matches!(model.node(root)?, CadNode::Sweep { .. }));
        #[cfg(feature = "cad-kernel-monstertruck")]
        {
            use crate::cad_kernel::{CadKernel, monstertruck::MonstertruckKernel};
            let kernel = MonstertruckKernel::project_standard();
            let stock = kernel.evaluate(&stock_model, stock_root)?;
            assert!(kernel.summarize(&stock).is_single_solid());
            let evaluated = kernel.evaluate(&model, root)?;
            assert!(kernel.summarize(&evaluated).is_single_solid());
        }
        Ok(())
    }
}
