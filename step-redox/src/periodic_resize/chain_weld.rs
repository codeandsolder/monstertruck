use super::graph_editor::GraphEditor;
use super::{COORD_TOL_MM, entity_ref, entity_ref_list, list_params};
use crate::brep::OrientedEdgeUse;
use crate::periodic_chains::PeriodicChainPattern;
use crate::periodic_chains::coincident_edge_residual;
use crate::step_graph::entity_ref_value;
use anyhow::{Result, anyhow, bail};
use std::collections::{HashMap, HashSet};
use step_p21::ast::Parameter;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct EdgeWeld {
    pub(super) canonical: u64,
    reversed: bool,
}

#[derive(Debug, Clone, Copy)]
struct SeamPair {
    duplicate: u64,
    weld: EdgeWeld,
}

pub(super) struct ChainWeldPlan {
    pub(super) seam_pairs: usize,
    pub(super) vertex_map: HashMap<u64, u64>,
    pub(super) edge_map: HashMap<u64, EdgeWeld>,
}

impl ChainWeldPlan {
    fn from_pairs(graph: &GraphEditor<'_>, seam_pairs: Vec<SeamPair>) -> Result<Self> {
        let (vertex_map, edge_map) = chain_build_weld_maps(graph, &seam_pairs)?;
        Ok(Self {
            seam_pairs: seam_pairs.len(),
            vertex_map,
            edge_map,
        })
    }

    pub(super) fn seed_prune_roots(&self, prune_roots: &mut HashSet<u64>) {
        prune_roots.extend(self.edge_map.keys().copied());
        // Welding rewrites duplicate EDGE_CURVE endpoints to canonical vertices.
        // Seed detached duplicate vertices explicitly: after the rewrite they
        // are no longer descendants of duplicate seam-edge roots.
        prune_roots.extend(self.vertex_map.keys().copied());
    }
}

fn mapped_seam_edges(mapping: &HashMap<u64, u64>, edges: &[u64], label: &str) -> Result<Vec<u64>> {
    edges
        .iter()
        .map(|edge| {
            mapping
                .get(edge)
                .copied()
                .ok_or_else(|| anyhow!("{label} missing seam edge #{edge}"))
        })
        .collect()
}

#[expect(
    clippy::too_many_lines,
    reason = "topology recovery keeps sequential fail-closed proof stages explicit for auditability"
)]
pub(super) fn plan_chain_expansion_welds(
    graph: &GraphEditor<'_>,
    chain: &PeriodicChainPattern,
    source_edge_faces: &HashMap<u64, Vec<u64>>,
    unit_maps: &[HashMap<u64, u64>],
    tail_map: &HashMap<u64, u64>,
) -> Result<ChainWeldPlan> {
    let old_sites = chain.sites;
    let unit_gap_index = old_sites - 4;
    let unit_site_index = old_sites - 3;
    let tail_gap0 = old_sites - 3;
    let tail_site0 = old_sites - 2;

    let left_site = chain.site_face_ids[unit_gap_index]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let unit_gap = chain.gap_face_ids[unit_gap_index]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let unit_site = chain.site_face_ids[unit_site_index]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let first_tail_gap = chain.gap_face_ids[tail_gap0]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let overlay_left_site = chain.site_face_ids[unit_site_index - 1]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let overlay_tail_site = chain.site_face_ids[tail_site0]
        .iter()
        .copied()
        .collect::<HashSet<_>>();

    let source_unit_left = chain_interface_edges(source_edge_faces, &unit_gap, &left_site);
    let source_unit_right = chain_interface_edges(source_edge_faces, &unit_site, &first_tail_gap);
    if source_unit_left.is_empty() || source_unit_right.is_empty() {
        bail!(
            "periodic-chain site/gap seam is empty: left={} right={}",
            source_unit_left.len(),
            source_unit_right.len()
        );
    }
    chain_require_supported_seam_edges(
        graph,
        source_unit_left
            .iter()
            .chain(source_unit_right.iter())
            .copied(),
    )?;

    let overlay_edges_per_boundary = chain.adjacent_site_edge_counts[0];
    let source_overlay_left =
        chain_interface_edges(source_edge_faces, &overlay_left_site, &unit_site);
    let source_overlay_right =
        chain_interface_edges(source_edge_faces, &unit_site, &overlay_tail_site);
    if source_overlay_left.len() != overlay_edges_per_boundary
        || source_overlay_right.len() != overlay_edges_per_boundary
    {
        bail!(
            "periodic-chain adjacent-site overlay seam differs from proof: expected={overlay_edges_per_boundary} left={} right={}",
            source_overlay_left.len(),
            source_overlay_right.len()
        );
    }
    chain_require_supported_seam_edges(
        graph,
        source_overlay_left
            .iter()
            .chain(source_overlay_right.iter())
            .copied(),
    )?;

    let first_unit = unit_maps
        .first()
        .ok_or_else(|| anyhow!("periodic-chain expansion has no inserted unit map"))?;
    let last_unit = unit_maps
        .last()
        .ok_or_else(|| anyhow!("periodic-chain expansion has no inserted unit map"))?;
    let mut seam_pairs = Vec::new();

    let first_left = mapped_seam_edges(first_unit, &source_unit_left, "first inserted unit")?;
    seam_pairs.extend(chain_pair_edges_by_geometry(
        graph,
        &source_unit_right,
        &first_left,
    )?);

    for pair in unit_maps.windows(2) {
        let left = mapped_seam_edges(&pair[0], &source_unit_right, "inserted unit right")?;
        let right = mapped_seam_edges(&pair[1], &source_unit_left, "inserted unit left")?;
        seam_pairs.extend(chain_pair_edges_by_geometry(graph, &left, &right)?);
    }

    let final_right = mapped_seam_edges(last_unit, &source_unit_right, "last inserted unit")?;
    let tail_left = mapped_seam_edges(tail_map, &source_unit_right, "translated tail")?;
    seam_pairs.extend(chain_pair_edges_by_geometry(
        graph,
        &final_right,
        &tail_left,
    )?);

    if overlay_edges_per_boundary > 0 {
        let first_overlay_left = mapped_seam_edges(
            first_unit,
            &source_overlay_left,
            "first inserted unit overlay-left",
        )?;
        seam_pairs.extend(chain_pair_edges_by_geometry(
            graph,
            &source_overlay_right,
            &first_overlay_left,
        )?);

        for pair in unit_maps.windows(2) {
            let left = mapped_seam_edges(
                &pair[0],
                &source_overlay_right,
                "inserted unit overlay-right",
            )?;
            let right =
                mapped_seam_edges(&pair[1], &source_overlay_left, "inserted unit overlay-left")?;
            seam_pairs.extend(chain_pair_edges_by_geometry(graph, &left, &right)?);
        }

        let final_overlay_right = mapped_seam_edges(
            last_unit,
            &source_overlay_right,
            "last inserted unit overlay-right",
        )?;
        let tail_overlay_left = mapped_seam_edges(
            tail_map,
            &source_overlay_right,
            "translated tail overlay-left",
        )?;
        seam_pairs.extend(chain_pair_edges_by_geometry(
            graph,
            &final_overlay_right,
            &tail_overlay_left,
        )?);
    }

    ChainWeldPlan::from_pairs(graph, seam_pairs)
}

pub(super) fn plan_chain_shrink_welds(
    graph: &GraphEditor<'_>,
    chain: &PeriodicChainPattern,
    source_edge_faces: &HashMap<u64, Vec<u64>>,
    tail_map: &HashMap<u64, u64>,
    new_sites: usize,
) -> Result<ChainWeldPlan> {
    let old_sites = chain.sites;
    let kept_last_site = new_sites - 3;
    let remove_site_start = new_sites - 2;
    let remove_gap_start = new_sites - 3;
    let tail_gap0 = old_sites - 3;
    let tail_site0 = old_sites - 2;

    let kept_site = chain.site_face_ids[kept_last_site]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let first_removed_site = chain.site_face_ids[remove_site_start]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let first_removed_gap = chain.gap_face_ids[remove_gap_start]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let last_removed_site = chain.site_face_ids[tail_gap0]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let first_tail_gap = chain.gap_face_ids[tail_gap0]
        .iter()
        .copied()
        .collect::<HashSet<_>>();
    let tail_site = chain.site_face_ids[tail_site0]
        .iter()
        .copied()
        .collect::<HashSet<_>>();

    let source_kept_right =
        chain_interface_edges(source_edge_faces, &kept_site, &first_removed_gap);
    let source_tail_left =
        chain_interface_edges(source_edge_faces, &last_removed_site, &first_tail_gap);
    if source_kept_right.is_empty() || source_tail_left.is_empty() {
        bail!(
            "periodic-chain shrink seam is empty: kept={} tail={}",
            source_kept_right.len(),
            source_tail_left.len()
        );
    }
    chain_require_supported_seam_edges(
        graph,
        source_kept_right
            .iter()
            .chain(source_tail_left.iter())
            .copied(),
    )?;

    let mapped_tail_left = mapped_seam_edges(tail_map, &source_tail_left, "translated tail")?;
    let mut seam_pairs =
        chain_pair_edges_by_geometry(graph, &source_kept_right, &mapped_tail_left)?;

    let overlay_edges_per_boundary = chain.adjacent_site_edge_counts[0];
    let source_kept_overlay =
        chain_interface_edges(source_edge_faces, &kept_site, &first_removed_site);
    let source_tail_overlay =
        chain_interface_edges(source_edge_faces, &last_removed_site, &tail_site);
    if source_kept_overlay.len() != overlay_edges_per_boundary
        || source_tail_overlay.len() != overlay_edges_per_boundary
    {
        bail!(
            "periodic-chain shrink overlay seam differs from proof: expected={overlay_edges_per_boundary} kept={} tail={}",
            source_kept_overlay.len(),
            source_tail_overlay.len()
        );
    }
    chain_require_supported_seam_edges(
        graph,
        source_kept_overlay
            .iter()
            .chain(source_tail_overlay.iter())
            .copied(),
    )?;
    if overlay_edges_per_boundary > 0 {
        let mapped_tail_overlay =
            mapped_seam_edges(tail_map, &source_tail_overlay, "translated tail overlay")?;
        seam_pairs.extend(chain_pair_edges_by_geometry(
            graph,
            &source_kept_overlay,
            &mapped_tail_overlay,
        )?);
    }

    ChainWeldPlan::from_pairs(graph, seam_pairs)
}

fn chain_interface_edges(
    edge_faces: &HashMap<u64, Vec<u64>>,
    left: &HashSet<u64>,
    right: &HashSet<u64>,
) -> Vec<u64> {
    let mut out = edge_faces
        .iter()
        .filter_map(|(&edge, faces)| {
            (faces.iter().any(|face| left.contains(face))
                && faces.iter().any(|face| right.contains(face)))
            .then_some(edge)
        })
        .collect::<Vec<_>>();
    out.sort_unstable();
    out
}

fn chain_require_supported_seam_edges(
    graph: &GraphEditor<'_>,
    edges: impl IntoIterator<Item = u64>,
) -> Result<()> {
    for id in edges {
        let edge = graph.bounded_edge(id)?;
        if coincident_edge_residual(&edge, &edge, COORD_TOL_MM).is_none() {
            bail!("periodic seam edge #{id} lacks bounded curve evidence");
        }
    }
    Ok(())
}

/// Compare both directed traversals using the shared bounded curve proof.
/// The result is a unique orientation mapping, including closed edges whose
/// endpoint identity alone cannot determine traversal.
pub(super) fn seam_orientation(a: &OrientedEdgeUse, b: &OrientedEdgeUse) -> Option<bool> {
    let same = coincident_edge_residual(a, b, COORD_TOL_MM).is_some();
    let mut reversed = b.clone();
    std::mem::swap(&mut reversed.start_mm, &mut reversed.end_mm);
    std::mem::swap(&mut reversed.start_vertex, &mut reversed.end_vertex);
    reversed.parameter_forward = !reversed.parameter_forward;
    let opposite = coincident_edge_residual(a, &reversed, COORD_TOL_MM).is_some();
    match (same, opposite) {
        (true, false) => Some(false),
        (false, true) => Some(true),
        _ => None,
    }
}

fn chain_pair_edges_by_geometry(
    graph: &GraphEditor<'_>,
    canonical: &[u64],
    duplicate: &[u64],
) -> Result<Vec<SeamPair>> {
    if canonical.len() != duplicate.len() {
        bail!("periodic-chain seam edge counts differ");
    }
    let right = duplicate
        .iter()
        .map(|&id| graph.bounded_edge(id))
        .collect::<Result<Vec<_>>>()?;
    let mut used = HashSet::new();
    let mut out = Vec::with_capacity(canonical.len());
    for &id in canonical {
        let edge = graph.bounded_edge(id)?;
        let mut matches = right
            .iter()
            .filter_map(|other| Some((other.edge_id, seam_orientation(&edge, other)?)));
        let Some((duplicate, reversed)) = matches.next() else {
            bail!("periodic-chain seam edge #{id} has no bounded correspondence");
        };
        if matches.next().is_some() || !used.insert(duplicate) {
            bail!("periodic-chain seam edge #{id} has ambiguous correspondence");
        }
        out.push(SeamPair {
            duplicate,
            weld: EdgeWeld {
                canonical: id,
                reversed,
            },
        });
    }
    Ok(out)
}

fn chain_build_weld_maps(
    graph: &GraphEditor<'_>,
    pairs: &[SeamPair],
) -> Result<(HashMap<u64, u64>, HashMap<u64, EdgeWeld>)> {
    let mut vertex_map = HashMap::<u64, u64>::new();
    let mut edge_map = HashMap::<u64, EdgeWeld>::new();
    for &SeamPair { duplicate, weld } in pairs {
        if let Some(previous) = edge_map.insert(duplicate, weld)
            && previous != weld
        {
            bail!("conflicting periodic-chain edge weld for #{duplicate}");
        }
        let mut canonical_vertices = graph.edge_vertices(weld.canonical)?;
        if weld.reversed {
            canonical_vertices.reverse();
        }
        for (duplicate_vertex, canonical_vertex) in graph
            .edge_vertices(duplicate)?
            .into_iter()
            .zip(canonical_vertices)
        {
            if let Some(existing) = vertex_map.insert(duplicate_vertex, canonical_vertex)
                && existing != canonical_vertex
            {
                bail!(
                    "conflicting periodic-chain vertex weld for #{duplicate_vertex}: #{existing} / #{canonical_vertex}"
                );
            }
        }
    }
    Ok((vertex_map, edge_map))
}

fn chain_face_oriented_edges(graph: &GraphEditor<'_>, face: u64) -> Result<Vec<u64>> {
    let record = graph
        .simple_record(face)
        .ok_or_else(|| anyhow!("missing face #{face}"))?;
    let params = list_params(record).ok_or_else(|| anyhow!("face params invalid"))?;
    let bounds = params
        .get(1)
        .and_then(entity_ref_list)
        .ok_or_else(|| anyhow!("face #{face} has no bounds"))?;
    let mut out = Vec::new();
    for bound in bounds {
        let bound_record = graph
            .simple_record(bound)
            .ok_or_else(|| anyhow!("missing bound #{bound}"))?;
        let bparams = list_params(bound_record).ok_or_else(|| anyhow!("bound params invalid"))?;
        let loop_id = bparams
            .get(1)
            .and_then(entity_ref_value)
            .ok_or_else(|| anyhow!("bound #{bound} missing EDGE_LOOP"))?;
        let loop_record = graph
            .simple_record(loop_id)
            .ok_or_else(|| anyhow!("missing loop #{loop_id}"))?;
        let lparams = list_params(loop_record).ok_or_else(|| anyhow!("loop params invalid"))?;
        out.extend(
            lparams
                .get(1)
                .and_then(entity_ref_list)
                .ok_or_else(|| anyhow!("loop #{loop_id} has no oriented edges"))?,
        );
    }
    Ok(out)
}

fn chain_oriented_edge_info(graph: &GraphEditor<'_>, oe: u64) -> Result<(u64, bool)> {
    let record = graph
        .simple_record(oe)
        .ok_or_else(|| anyhow!("missing ORIENTED_EDGE #{oe}"))?;
    if record.name != "ORIENTED_EDGE" {
        bail!("#{oe} is not ORIENTED_EDGE");
    }
    let params = list_params(record).ok_or_else(|| anyhow!("ORIENTED_EDGE params invalid"))?;
    let edge = params
        .get(3)
        .and_then(entity_ref_value)
        .ok_or_else(|| anyhow!("ORIENTED_EDGE #{oe} missing EDGE_CURVE"))?;
    let forward = matches!(
        params.get(4),
        Some(Parameter::Enumeration(value)) if value == "T"
    );
    Ok((edge, forward))
}

fn chain_set_edge_vertices(graph: &mut GraphEditor<'_>, edge: u64, va: u64, vb: u64) -> Result<()> {
    let record = graph
        .simple_record_mut(edge)
        .ok_or_else(|| anyhow!("missing EDGE_CURVE #{edge}"))?;
    if record.name != "EDGE_CURVE" {
        bail!("#{edge} is not EDGE_CURVE");
    }
    let Parameter::List(params) = &mut record.parameter else {
        bail!("EDGE_CURVE #{edge} params invalid");
    };
    if params.len() < 5 {
        bail!("EDGE_CURVE #{edge} params incomplete");
    }
    params[1] = entity_ref(va);
    params[2] = entity_ref(vb);
    Ok(())
}

fn chain_set_oriented_edge(
    graph: &mut GraphEditor<'_>,
    oe: u64,
    edge: u64,
    forward: bool,
) -> Result<()> {
    let record = graph
        .simple_record_mut(oe)
        .ok_or_else(|| anyhow!("missing ORIENTED_EDGE #{oe}"))?;
    if record.name != "ORIENTED_EDGE" {
        bail!("#{oe} is not ORIENTED_EDGE");
    }
    let Parameter::List(params) = &mut record.parameter else {
        bail!("ORIENTED_EDGE #{oe} params invalid");
    };
    if params.len() < 5 {
        bail!("ORIENTED_EDGE #{oe} params incomplete");
    }
    params[3] = entity_ref(edge);
    params[4] = Parameter::Enumeration(if forward { "T" } else { "F" }.to_string());
    Ok(())
}

pub(super) fn chain_apply_weld(
    graph: &mut GraphEditor<'_>,
    faces: &HashSet<u64>,
    vertex_map: &HashMap<u64, u64>,
    edge_map: &HashMap<u64, EdgeWeld>,
) -> Result<()> {
    let mut edges = HashSet::<u64>::new();
    let mut oriented = HashSet::<u64>::new();
    for &face in faces {
        edges.extend(graph.face_edges_ordered(face)?);
        oriented.extend(chain_face_oriented_edges(graph, face)?);
    }

    for edge in edges {
        let [va, vb] = graph.edge_vertices(edge)?;
        let nva = vertex_map.get(&va).copied().unwrap_or(va);
        let nvb = vertex_map.get(&vb).copied().unwrap_or(vb);
        if (nva, nvb) != (va, vb) {
            chain_set_edge_vertices(graph, edge, nva, nvb)?;
        }
    }

    for oe in oriented {
        let (old_edge, forward) = chain_oriented_edge_info(graph, oe)?;
        let Some(weld) = edge_map.get(&old_edge) else {
            continue;
        };
        // Use the independently proven traversal mapping rather than
        // inferring direction from coincident endpoints after mutation.
        chain_set_oriented_edge(graph, oe, weld.canonical, forward != weld.reversed)?;
    }
    Ok(())
}
