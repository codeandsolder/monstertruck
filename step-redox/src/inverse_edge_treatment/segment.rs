//! Invert a straight edge treatment, retaining bounded neighboring edges.
//! At a terminal shoulder a tangent contact is also an existing corner of
//! a third face. Preserve that corner and connect it to the sharp edge in
//! the intersection of the carrier and terminal planes. If the sharp point
//! is inside a retained edge shared with an additional face, partition that
//! edge instead of disconnecting the additional face's boundary.
use super::{
    CurveSupport, DIR_TOL, EdgeTreatmentEvidence, EndpointEdit, GEOM_TOL_MM, KernelFaceSplice,
    KernelNewEdge, KernelPatchCurve, KernelPatchEdgeRef, KernelPatchEdgeUse, KernelPatchVertexRef,
    KernelTopologyPatch, OrientedEdgeUse, ReducedFace, ReducedSolid, SurfaceSupport,
    TreatmentTopology, carrier_run_neighbors, curved_segment, distance, dot, edge_face_users,
    edges_form_one_cyclic_run, face, native_oriented_face_edges, normalize,
    point_to_unit_line_distance, segment_contraction::finish, sub, terminal_run_edges,
    topology_edge, topology_edges, topology_face, topology_vertex, unique_face_edges,
};
use anyhow::{Context, Result, ensure};
use std::collections::{BTreeMap, BTreeSet};

struct SharpSegment<'a> {
    solid: &'a ReducedSolid,
    points: [[f64; 3]; 2],
    terminals: BTreeMap<u64, BTreeSet<u64>>,
}

struct Contact {
    edit: EndpointEdit,
    action: ContactAction,
}

enum ContactAction {
    Rewrite,
    Bridge {
        terminal_face: u64,
        split_neighbor: Option<SplitNeighbor>,
    },
}

/// The other incident face keeps the entire original edge locus. It must
/// acquire both the shortened retained edge and the complementary segment.
struct SplitNeighbor {
    face_id: u64,
    coedge: OrientedEdgeUse,
}

struct CarrierPlan {
    splice: KernelFaceSplice,
    contacts: [Contact; 2],
}

struct Connector {
    terminal_face: u64,
    old_vertex: u64,
    new_vertex: usize,
    edge_index: usize,
}

impl SharpSegment<'_> {
    /// A mismatch with a retained line is admissible only when the actual
    /// treatment terminal meets that line's endpoint, both endpoints of the
    /// new connector lie on both incident planes, and the retained line is
    /// shared with a different face. No extrapolation of that line is allowed.
    fn shoulder_terminal(
        &self,
        carrier: &ReducedFace,
        edge: &OrientedEdgeUse,
        old_vertex: u64,
        old_point: [f64; 3],
        target: [f64; 3],
    ) -> Option<u64> {
        let SurfaceSupport::Plane(carrier_plane) = carrier.surface else {
            return None;
        };
        let carrier_normal = normalize(carrier_plane.normal, DIR_TOL)?;
        let axis = normalize(sub(self.points[1], self.points[0]), DIR_TOL)?;
        let retained_users = edge_face_users(self.solid, edge.edge_id);
        if retained_users.len() != 2 || !retained_users.contains(&carrier.id) {
            return None;
        }
        if distance(old_point, target) <= GEOM_TOL_MM
            || [old_point, target].into_iter().any(|point| {
                dot(carrier_normal, sub(point, carrier_plane.origin_mm)).abs() > GEOM_TOL_MM
            })
        {
            return None;
        }
        let mut candidates = self.terminals.iter().filter_map(|(&id, edges)| {
            if retained_users.contains(&id) {
                return None;
            }
            let terminal = face(self.solid, id).ok()?;
            let SurfaceSupport::Plane(plane) = terminal.surface else {
                return None;
            };
            let normal = normalize(plane.normal, DIR_TOL)?;
            if dot(normal, axis).abs() <= DIR_TOL
                || [old_point, target]
                    .into_iter()
                    .any(|point| dot(normal, sub(point, plane.origin_mm)).abs() > GEOM_TOL_MM)
            {
                return None;
            }
            let (before, after) = carrier_run_neighbors(terminal, edges).ok()?;
            [before.end_vertex, after.start_vertex]
                .contains(&old_vertex)
                .then_some(id)
        });
        let selected = candidates.next()?;
        candidates.next().is_none().then_some(selected)
    }

    fn contact(
        &self,
        carrier: &ReducedFace,
        edge: &OrientedEdgeUse,
        previous: bool,
        target: usize,
    ) -> Option<Contact> {
        let CurveSupport::Line(line) = edge.support else {
            return None;
        };
        let direction = normalize(line.direction, DIR_TOL)?;
        let (old_vertex, old_point, other_point) = if previous {
            (edge.end_vertex, edge.end_mm, edge.start_mm)
        } else {
            (edge.start_vertex, edge.start_mm, edge.end_mm)
        };
        let new_point = self.points[target];
        let users = edge_face_users(self.solid, edge.edge_id);
        let other_id = *users.iter().find(|id| **id != carrier.id)?;
        if users.len() != 2 || !users.contains(&carrier.id) {
            return None;
        }
        let on_line =
            point_to_unit_line_distance(new_point, line.origin_mm, direction) <= GEOM_TOL_MM;
        let old_to_other = sub(other_point, old_point);
        let length = distance(old_point, other_point);
        let inward = normalize(old_to_other, DIR_TOL)?;
        let projected = dot(sub(new_point, old_point), inward);
        // If the retained edge is also on the terminal boundary run, its
        // rewrite closes both incident faces directly.
        let directly_shared = self.terminals.get(&other_id).is_some_and(|run| {
            let Ok(terminal) = face(self.solid, other_id) else {
                return false;
            };
            let Ok((before, after)) = carrier_run_neighbors(terminal, run) else {
                return false;
            };
            (before.edge_id == edge.edge_id && before.end_vertex == old_vertex)
                || (after.edge_id == edge.edge_id && after.start_vertex == old_vertex)
        });

        let shoulder = if on_line && directly_shared {
            None
        } else {
            self.shoulder_terminal(carrier, edge, old_vertex, old_point, new_point)
        };
        let action = if let Some(terminal_face) = shoulder {
            // A bridge which preserves another face must partition the
            // original bounded edge, not consume or reverse its interval.
            // Direct shared terminal rewrites are different: the retained
            // line belongs to two edited faces and its new endpoints may
            // cross the old interval. The complete transaction checks the
            // resulting edge length, closed wires and source replay.
            if on_line && projected >= length - GEOM_TOL_MM {
                return None;
            }
            // The new endpoint lies in the existing retained line, not in
            // an extension. Preserve its other incident face by splitting
            // that line into a carrier interval and a terminal interval.
            let split_neighbor = if on_line && projected > GEOM_TOL_MM {
                let other = face(self.solid, other_id).ok()?;
                let mut coedges = other
                    .loops
                    .iter()
                    .flat_map(|wire| native_oriented_face_edges(other, wire))
                    .filter(|coedge| coedge.edge_id == edge.edge_id);
                let coedge = coedges.next()?;
                if coedges.next().is_some()
                    || ![coedge.start_vertex, coedge.end_vertex].contains(&old_vertex)
                    || distance(
                        old_point,
                        if coedge.start_vertex == old_vertex {
                            coedge.start_mm
                        } else {
                            coedge.end_mm
                        },
                    ) > GEOM_TOL_MM
                {
                    return None;
                }
                Some(SplitNeighbor {
                    face_id: other_id,
                    coedge,
                })
            } else {
                None
            };
            ContactAction::Bridge {
                terminal_face,
                split_neighbor,
            }
        } else if on_line {
            // The retained line itself already reaches the sharp endpoint.
            // If there is no distinct shoulder sector, this is a shared
            // endpoint rewrite, possibly coupled to other inverse edits at
            // the same vertex. The layer transaction must close every
            // incident wire and preserve geometric consistency; an
            // independent incomplete rewrite cannot commit.
            ContactAction::Rewrite
        } else {
            return None;
        };
        Some(Contact {
            edit: EndpointEdit {
                carrier_face_id: carrier.id,
                old_vertex,
                edge: edge.clone(),
                new_vertex: target,
                new_point,
                replacement_curve: None,
            },
            action,
        })
    }

    fn carrier(
        &self,
        carrier: &ReducedFace,
        shared: &BTreeSet<u64>,
        section: usize,
        provenance: &impl TreatmentTopology,
    ) -> Result<CarrierPlan> {
        let (previous, next) = carrier_run_neighbors(carrier, shared)?;
        let mut candidates = [[0, 1], [1, 0]].into_iter().filter_map(|[a, b]| {
            Some([
                self.contact(carrier, &previous, true, a)?,
                self.contact(carrier, &next, false, b)?,
            ])
        });
        let contacts = candidates.next().with_context(|| {
            format!(
                "proven inverse segment does not meet retained neighbors on carrier face #{}",
                carrier.id
            )
        })?;
        ensure!(
            candidates.next().is_none(),
            "ambiguous inverse segment direction on carrier face #{}",
            carrier.id
        );
        Ok(CarrierPlan {
            splice: KernelFaceSplice {
                face: topology_face(provenance, section, carrier.id)?,
                remove_edges: topology_edges(provenance, section, shared.iter().copied())?,
                replacement: vec![KernelPatchEdgeUse {
                    edge: KernelPatchEdgeRef::New(0),
                    orientation: contacts[0].edit.new_vertex == 0,
                }],
            },
            contacts,
        })
    }

    fn terminal_splices(
        &self,
        connectors: &[Connector],
        section: usize,
        provenance: &impl TreatmentTopology,
    ) -> Result<Vec<KernelFaceSplice>> {
        self.terminals
            .iter()
            .map(|(&id, edges)| {
                let terminal = face(self.solid, id)?;
                ensure!(
                    edges_form_one_cyclic_run(terminal, edges),
                    "terminal edges {edges:?} are not one contiguous run on face #{id}"
                );
                let local = connectors
                    .iter()
                    .filter(|connector| connector.terminal_face == id)
                    .collect::<Vec<_>>();
                let mut replacement = Vec::new();
                if !local.is_empty() {
                    let (before, after) = carrier_run_neighbors(terminal, edges)?;
                    let mut shared_target = None;
                    let mut consumed = 0;
                    for (vertex, orientation) in
                        [(before.end_vertex, true), (after.start_vertex, false)]
                    {
                        let matches = local
                            .iter()
                            .filter(|connector| connector.old_vertex == vertex)
                            .collect::<Vec<_>>();
                        let Some(connector) = matches.first() else {
                            continue;
                        };
                        ensure!(
                            matches.len() == 1,
                            "multiple connectors at terminal vertex #{vertex}"
                        );
                        ensure!(
                            shared_target.is_none_or(|target| target == connector.new_vertex),
                            "terminal connectors disagree on sharp vertex"
                        );
                        shared_target = Some(connector.new_vertex);
                        consumed += 1;
                        replacement.push(KernelPatchEdgeUse {
                            edge: KernelPatchEdgeRef::New(connector.edge_index),
                            orientation,
                        });
                    }
                    ensure!(
                        consumed == local.len(),
                        "connector does not belong to either end of terminal run on face #{id}"
                    );
                }
                Ok(KernelFaceSplice {
                    face: topology_face(provenance, section, id)?,
                    remove_edges: topology_edges(provenance, section, edges.iter().copied())?,
                    replacement,
                })
            })
            .collect()
    }
}

struct SegmentEdits {
    edges: Vec<KernelNewEdge>,
    rewrites: Vec<EndpointEdit>,
    splices: Vec<KernelFaceSplice>,
    connectors: Vec<Connector>,
}

impl SegmentEdits {
    fn new(points: [[f64; 3]; 2]) -> Self {
        Self {
            edges: vec![KernelNewEdge {
                vertices: (KernelPatchVertexRef::New(0), KernelPatchVertexRef::New(1)),
                curve: KernelPatchCurve::Line {
                    start_mm: points[0],
                    end_mm: points[1],
                },
            }],
            rewrites: Vec::new(),
            splices: Vec::new(),
            connectors: Vec::new(),
        }
    }

    fn add_carrier(
        &mut self,
        plan: CarrierPlan,
        section: usize,
        provenance: &impl TreatmentTopology,
    ) -> Result<()> {
        let mut splice = plan.splice;
        for (i, contact) in plan.contacts.into_iter().enumerate() {
            let edit = contact.edit;
            let ContactAction::Bridge {
                terminal_face,
                split_neighbor,
            } = contact.action
            else {
                self.rewrites.push(edit);
                continue;
            };
            let old_point = if i == 0 {
                edit.edge.end_mm
            } else {
                edit.edge.start_mm
            };
            let edge_index = self.edges.len();
            self.edges.push(KernelNewEdge {
                vertices: (
                    KernelPatchVertexRef::Existing(topology_vertex(
                        provenance,
                        section,
                        edit.old_vertex,
                    )?),
                    KernelPatchVertexRef::New(edit.new_vertex),
                ),
                curve: KernelPatchCurve::Line {
                    start_mm: old_point,
                    end_mm: edit.new_point,
                },
            });
            self.connectors.push(Connector {
                terminal_face,
                old_vertex: edit.old_vertex,
                new_vertex: edit.new_vertex,
                edge_index,
            });
            if let Some(neighbor) = split_neighbor {
                let retained = topology_edge(provenance, section, edit.edge.edge_id)?;
                let retained_use = KernelPatchEdgeUse {
                    edge: KernelPatchEdgeRef::Existing(retained),
                    orientation: neighbor.coedge.parameter_forward
                        == neighbor.coedge.curve_same_sense,
                };
                let starts_at_old = neighbor.coedge.start_vertex == edit.old_vertex;
                let connector_use = KernelPatchEdgeUse {
                    edge: KernelPatchEdgeRef::New(edge_index),
                    orientation: starts_at_old,
                };
                let replacement = if starts_at_old {
                    vec![connector_use, retained_use]
                } else {
                    vec![retained_use, connector_use]
                };
                self.splices.push(KernelFaceSplice {
                    face: topology_face(provenance, section, neighbor.face_id)?,
                    remove_edges: vec![retained],
                    replacement,
                });
                self.rewrites.push(edit);
            } else {
                let use_ = KernelPatchEdgeUse {
                    edge: KernelPatchEdgeRef::New(edge_index),
                    orientation: i == 0,
                };
                if i == 0 {
                    splice.replacement.insert(0, use_);
                } else {
                    splice.replacement.push(use_);
                }
            }
        }
        self.splices.push(splice);
        Ok(())
    }
}

pub(super) fn plan_segment_patch(
    solid: &ReducedSolid,
    evidence: &EdgeTreatmentEvidence,
    section: usize,
    provenance: &impl TreatmentTopology,
    virtual_start: [f64; 3],
    virtual_end: [f64; 3],
) -> Result<KernelTopologyPatch> {
    ensure!(
        distance(virtual_start, virtual_end) > GEOM_TOL_MM,
        "inverse segment for treatment face #{} is degenerate",
        evidence.treatment_face_id
    );
    if let Some(patch) = curved_segment::plan_curved_segment_patch(
        solid,
        evidence,
        section,
        provenance,
        virtual_start,
        virtual_end,
    )? {
        return Ok(patch);
    }
    let treatment = face(solid, evidence.treatment_face_id)?;
    let treatment_edges = unique_face_edges(treatment)?;
    let mut interfaces = BTreeSet::new();
    for carrier in &evidence.carriers {
        for &id in &carrier.shared_edge_ids {
            ensure!(
                interfaces.insert(id),
                "treatment face #{} assigns source edge #{id} to both carriers",
                evidence.treatment_face_id
            );
        }
    }
    ensure!(
        interfaces.is_subset(&treatment_edges),
        "carrier interface contains an edge absent from treatment face #{}",
        evidence.treatment_face_id
    );
    let terminal_edges = treatment_edges
        .difference(&interfaces)
        .copied()
        .collect::<BTreeSet<_>>();
    ensure!(
        !terminal_edges.is_empty(),
        "segment treatment face #{} has no terminal boundary",
        evidence.treatment_face_id
    );
    let bounds = SharpSegment {
        solid,
        points: [virtual_start, virtual_end],
        terminals: terminal_run_edges(solid, evidence, &terminal_edges)?,
    };
    let mut edits = SegmentEdits::new(bounds.points);
    for carrier in &evidence.carriers {
        let shared = carrier
            .shared_edge_ids
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        ensure!(
            !shared.is_empty() && shared.len() == carrier.shared_edge_ids.len(),
            "carrier face #{} has empty or repeated treatment edges",
            carrier.face_id
        );
        let plan = bounds.carrier(face(solid, carrier.face_id)?, &shared, section, provenance)?;
        edits.add_carrier(plan, section, provenance)?;
    }
    edits
        .splices
        .extend(bounds.terminal_splices(&edits.connectors, section, provenance)?);
    finish(
        solid,
        &edits.rewrites,
        section,
        provenance,
        KernelTopologyPatch {
            remove_faces: vec![topology_face(
                provenance,
                section,
                evidence.treatment_face_id,
            )?],
            new_vertices: bounds.points.to_vec(),
            new_edges: edits.edges,
            rewrite_edges: Vec::new(),
            face_splices: edits.splices,
            face_boundary_replacements: Vec::new(),
            require_unused_edges: topology_edges(provenance, section, treatment_edges)?,
        },
    )
}

#[cfg(all(test, feature = "cad-kernel-monstertruck"))]
mod tests {
    use super::*;
    use crate::{
        cad_kernel::monstertruck::MonstertruckKernel,
        edge_treatments::detect_reduced_edge_treatments,
        kernel_source_load::SourceStepLoadInspector,
        kernel_topology::{KernelEditedSourceEvidence, SourceTopologyEditor},
    };

    fn source_face(state: &KernelEditedSourceEvidence, authored: u64) -> Result<u64> {
        let ids = state
            .source_face_lineage
            .iter()
            .filter_map(|(id, members)| {
                members
                    .iter()
                    .any(|member| member.id == authored)
                    .then_some(id.raw())
            })
            .collect::<Vec<_>>();
        let [id] = ids.as_slice() else {
            anyhow::bail!("source face #{authored} has no unique current native face");
        };
        Ok(*id)
    }

    /// The extra incident face must retain its entire original oriented
    /// planar boundary. New line intervals may split old ones, but cannot
    /// shorten, extend, reverse, or double-cover any part of the old wire.
    fn assert_same_line_boundary(before: &ReducedFace, after: &ReducedFace) -> Result<()> {
        assert_eq!(before.surface, after.surface);
        assert_eq!(before.surface_forward, after.surface_forward);
        let [old] = before.loops.as_slice() else {
            anyhow::bail!("expected a single source wire");
        };
        let [new] = after.loops.as_slice() else {
            anyhow::bail!("expected a single edited wire");
        };
        let old = native_oriented_face_edges(before, old);
        let new = native_oriented_face_edges(after, new);
        let mut intervals = vec![Vec::<(f64, f64)>::new(); old.len()];
        for edge in new {
            ensure!(
                matches!(edge.support, CurveSupport::Line(_)),
                "nonlinear retained face edge"
            );
            let mut candidates = old.iter().enumerate().filter_map(|(i, original)| {
                let direction = normalize(sub(original.end_mm, original.start_mm), DIR_TOL)?;
                let length = distance(original.start_mm, original.end_mm);
                let params = [edge.start_mm, edge.end_mm].map(|point| {
                    let parameter = dot(sub(point, original.start_mm), direction);
                    (point_to_unit_line_distance(point, original.start_mm, direction)
                        <= GEOM_TOL_MM
                        && parameter >= -GEOM_TOL_MM
                        && parameter <= length + GEOM_TOL_MM)
                        .then_some(parameter)
                });
                let [Some(a), Some(b)] = params else {
                    return None;
                };
                (b > a).then_some((i, a, b))
            });
            let (i, a, b) = candidates
                .next()
                .context("edited boundary left original line interval")?;
            ensure!(candidates.next().is_none(), "ambiguous original interval");
            intervals[i].push((a, b));
        }
        for (original, mut spans) in old.iter().zip(intervals) {
            spans.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut at = 0.;
            for (a, b) in spans {
                assert!(
                    (a - at).abs() <= GEOM_TOL_MM,
                    "retained interval gap or overlap"
                );
                at = b;
            }
            assert!((at - distance(original.start_mm, original.end_mm)).abs() <= GEOM_TOL_MM);
        }
        Ok(())
    }

    #[test]
    fn authored_terminal_sectors_preserve_adjacent_planar_material() -> Result<()> {
        // A finite plate with a lanced tab attached at one end of a
        // rectangular slot. The two concentric bends meet planar slot
        // walls that oppose their coplanar terminal caps. Removing either
        // round must preserve both original 4 x 1 mm slot wall domains.
        // The independently authored 3-4-5 bend has sharp intersections
        // at x=radius/3 and z=0,2 mm.
        let bytes = include_bytes!("../../validation/fixtures/synthetic_lanced_tab.step");
        let kernel = MonstertruckKernel::project_standard();
        let document = kernel.resolve_source_exchange(
            monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange,
        )?;
        let load = kernel
            .inspect_source_document(&document, crate::kernel_source_load::SourceScope::Document)?;
        let [loaded] = load.solids.as_slice() else {
            anyhow::bail!("expected one authored lanced tab");
        };
        let authored_face = |name: &str| -> Result<u64> {
            use step_p21::ast::Parameter;
            let ids = document.as_ref().data[loaded.source.data_section]
                .entities
                .iter()
                .filter_map(|entity| {
                    let record = crate::step_graph::simple_record(entity)?;
                    let Parameter::List(params) = &record.parameter else {
                        return None;
                    };
                    (record.name == "ADVANCED_FACE"
                        && matches!(params.first(), Some(Parameter::String(value)) if value == name))
                    .then(|| crate::step_graph::entity_id(entity))
                })
                .collect::<Vec<_>>();
            let [id] = ids.as_slice() else {
                anyhow::bail!("missing or ambiguous authored face {name}");
            };
            Ok(*id)
        };
        let neighbors = [authored_face("slot wall 0")?, authored_face("slot wall 1")?];
        for (name, radius) in [("bend 0", 2.), ("bend 1", 1.)] {
            let source_round = authored_face(name)?;
            let mut edited = kernel.edit_source_topology(&document, loaded.source, &[])?;
            kernel.normalize_edited_source(&mut edited)?;
            let before = kernel.inspect_edited_source(&edited)?;
            let reduced = kernel.edited_source_reduced_brep(&edited)?;
            let target = source_face(&before, source_round)?;
            let selected = detect_reduced_edge_treatments(&reduced)
                .into_iter()
                .filter(|item| item.treatment_face_id == target && item.carrier_pair_unique)
                .collect::<Vec<_>>();
            let [item] = selected.as_slice() else {
                anyhow::bail!("expected one certified round for {name}: {selected:?}");
            };
            let crate::edge_treatments::EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } =
                &item.virtual_edge
            else {
                anyhow::bail!("expected a straight virtual bend edge");
            };
            for z in [0., 2.] {
                let expected = [radius / 3., 2. - radius, z];
                assert!(
                    [*start_mm, *end_mm]
                        .into_iter()
                        .any(|actual| distance(actual, expected) <= GEOM_TOL_MM),
                    "wrong sharp bend intersection: {item:?}"
                );
            }
            let lookup = super::super::NativeTreatmentTopology::new(&reduced);
            let patch = super::super::plan_edge_treatment_patch(
                &reduced,
                item,
                loaded.source.data_section,
                &lookup,
            )?;
            kernel
                .apply_edited_source_patches(&mut edited, &[patch])
                .with_context(|| format!("{name} did not preserve the closed native shell"))?;
            let after = kernel.inspect_edited_source(&edited)?;
            assert_eq!(after.boundary_shells, 1);
            assert_eq!(after.faces + 1, before.faces);
            let rebuilt = kernel.edited_source_reduced_brep(&edited)?;
            for neighbor in neighbors {
                let id = source_face(&before, neighbor)?;
                assert_eq!(source_face(&after, neighbor)?, id);
                assert_same_line_boundary(face(&reduced, id)?, face(&rebuilt, id)?)?;
            }
        }
        Ok(())
    }
}
