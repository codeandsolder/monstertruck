//! A straight inverse treatment may end exactly at a surviving source corner.
//! Removing its zero-length retained edges is a topology contraction, not a
//! curve rewrite. The contraction can also consume an entire terminal face.
use super::{
    CollapsedLine, EndpointEdit, GEOM_TOL_MM, KernelFaceSplice, KernelPatchCurve,
    KernelPatchVertexRef, KernelTopologyId, KernelTopologyPatch, ReducedSolid, SurfaceSupport,
    TreatmentTopology, distance, face, retained_edge_edits, topology_edge, topology_face,
};
use anyhow::{Context, Result, ensure};
use std::collections::{BTreeMap, BTreeSet};

type Aliases = BTreeMap<usize, (KernelTopologyId, [f64; 3])>;

fn aliases(lines: &[CollapsedLine], points: &[[f64; 3]]) -> Result<Aliases> {
    let mut aliases = Aliases::new();
    for line in lines {
        use KernelPatchVertexRef::{Existing, New};
        let (index, id, fixed) = match line.vertices {
            (New(i), Existing(id)) => (i, id, line.points[1]),
            (Existing(id), New(i)) => (i, id, line.points[0]),
            (New(i), New(j)) if i == j => continue,
            _ => anyhow::bail!(
                "line #{} cannot contract onto one proven vertex",
                line.source_edge_id
            ),
        };
        let target = points.get(index).context("missing inverse vertex")?;
        ensure!(
            distance(*target, fixed) <= GEOM_TOL_MM,
            "contraction changes the inverse point"
        );
        if let Some((prior, p)) = aliases.insert(index, (id, fixed)) {
            ensure!(
                prior == id && distance(p, fixed) <= GEOM_TOL_MM,
                "contraction would merge distinct existing vertices"
            );
        }
    }
    Ok(aliases)
}

fn resolved(reference: KernelPatchVertexRef, aliases: &Aliases) -> KernelPatchVertexRef {
    match reference {
        KernelPatchVertexRef::New(index) if aliases.contains_key(&index) => {
            KernelPatchVertexRef::Existing(aliases[&index].0)
        }
        _ => reference,
    }
}

fn remap_edge(
    vertices: &mut (KernelPatchVertexRef, KernelPatchVertexRef),
    curve: &mut KernelPatchCurve,
    aliases: &Aliases,
) {
    // The existing vertex is the exact authoritative location. For straight
    // curves, regenerate the bound at that point rather than leave a
    // near-coincident endpoint. Conic geometry remains on its proven carrier.
    let point = |reference| match reference {
        KernelPatchVertexRef::New(index) => aliases.get(&index).map(|(_, p)| *p),
        KernelPatchVertexRef::Existing(_) => None,
    };
    if let KernelPatchCurve::Line { start_mm, end_mm } = curve {
        if let Some(p) = point(vertices.0) {
            *start_mm = p;
        }
        if let Some(p) = point(vertices.1) {
            *end_mm = p;
        }
    }
    vertices.0 = resolved(vertices.0, aliases);
    vertices.1 = resolved(vertices.1, aliases);
}

struct FaceContraction {
    source_face_id: u64,
    lines: Vec<(KernelTopologyId, KernelPatchVertexRef)>,
}

fn collect_faces(
    solid: &ReducedSolid,
    lines: &[CollapsedLine],
    aliases: &Aliases,
    section: usize,
    provenance: &impl TreatmentTopology,
) -> Result<BTreeMap<KernelTopologyId, FaceContraction>> {
    let mut faces = BTreeMap::<_, FaceContraction>::new();
    for line in lines {
        let target = resolved(line.vertices.0, aliases);
        ensure!(
            target == resolved(line.vertices.1, aliases),
            "contraction has distinct final vertices"
        );
        let edge = topology_edge(provenance, section, line.source_edge_id)?;
        let mut users = 0;
        for face in solid.faces() {
            let count = face
                .loop_edges()
                .filter(|e| e.edge_id == line.source_edge_id)
                .count();
            if count == 0 {
                continue;
            }
            ensure!(
                count == 1,
                "collapsed line has repeated coedges on one face"
            );
            users += count;
            faces
                .entry(topology_face(provenance, section, face.id)?)
                .or_insert_with(|| FaceContraction {
                    source_face_id: face.id,
                    lines: Vec::new(),
                })
                .lines
                .push((edge, target));
        }
        ensure!(users == 2, "collapsed line is not manifold");
    }
    Ok(faces)
}

fn contract_faces(
    solid: &ReducedSolid,
    patch: &mut KernelTopologyPatch,
    faces: BTreeMap<KernelTopologyId, FaceContraction>,
    section: usize,
    provenance: &impl TreatmentTopology,
) -> Result<()> {
    for (id, contraction) in faces {
        patch
            .require_unused_edges
            .extend(contraction.lines.iter().map(|(edge, _)| *edge));
        if patch.remove_faces.contains(&id) {
            continue;
        }
        ensure!(
            !patch
                .face_boundary_replacements
                .iter()
                .any(|r| r.face == id),
            "contraction overlaps a complete boundary replacement"
        );
        let source = face(solid, contraction.source_face_id)?;
        let mut removed = contraction
            .lines
            .iter()
            .map(|(edge, _)| *edge)
            .collect::<BTreeSet<_>>();
        let mut empty_replacement = true;
        for splice in patch.face_splices.iter().filter(|s| s.face == id) {
            removed.extend(&splice.remove_edges);
            empty_replacement &= splice.replacement.is_empty();
        }
        let source_edges = source
            .loop_edges()
            .map(|e| topology_edge(provenance, section, e.edge_id))
            .collect::<Result<BTreeSet<_>>>()?;
        if empty_replacement && source_edges == removed {
            // A terminal whose complete boundary is consumed may disappear
            // only when its remaining line intervals all end at one vertex.
            ensure!(
                source.loops.len() == 1 && matches!(source.surface, SurfaceSupport::Plane(_)),
                "fully contracted terminal is not a single planar domain"
            );
            let target = contraction.lines[0].1;
            ensure!(
                contraction.lines.iter().all(|(_, v)| *v == target),
                "terminal contraction has more than one limiting vertex"
            );
            patch.remove_faces.push(id);
            patch.face_splices.retain(|splice| splice.face != id);
        } else {
            for (edge, _) in contraction.lines {
                ensure!(
                    !patch
                        .face_splices
                        .iter()
                        .any(|s| s.face == id && s.remove_edges.contains(&edge)),
                    "collapsed line overlaps a removed treatment run"
                );
                patch.face_splices.push(KernelFaceSplice {
                    face: id,
                    remove_edges: vec![edge],
                    replacement: Vec::new(),
                });
            }
        }
    }
    patch.require_unused_edges.sort_unstable();
    patch.require_unused_edges.dedup();
    Ok(())
}

pub(super) fn finish(
    solid: &ReducedSolid,
    edits: &[EndpointEdit],
    section: usize,
    provenance: &impl TreatmentTopology,
    mut patch: KernelTopologyPatch,
) -> Result<KernelTopologyPatch> {
    let retained = retained_edge_edits(edits, section, provenance)?;
    patch.rewrite_edges = retained.rewrites;
    if retained.collapsed.is_empty() {
        return Ok(patch);
    }
    let aliases = aliases(&retained.collapsed, &patch.new_vertices)?;
    let faces = collect_faces(solid, &retained.collapsed, &aliases, section, provenance)?;
    for edge in &mut patch.new_edges {
        remap_edge(&mut edge.vertices, &mut edge.curve, &aliases);
    }
    for edge in &mut patch.rewrite_edges {
        remap_edge(&mut edge.vertices, &mut edge.curve, &aliases);
    }
    contract_faces(solid, &mut patch, faces, section, provenance)?;
    Ok(patch)
}
