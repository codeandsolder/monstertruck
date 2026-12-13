//! Conforming completion of an all-quadrilateral shell.

use super::{
    EuclideanSpace, MeshedCompressedShell, MeshedShell, PolygonMesh, PolylineCurve,
    TessellationPrimitiveMode, TessellationPrimitiveOptions, mesh::subdivide_polygons_to_quads,
};
use itertools::Itertools;
use monstertruck_topology::GeometryAccess;

/// Delay the subdivision decision until all faces have been tessellated.
pub(super) const fn initial_primitives(
    mut options: TessellationPrimitiveOptions,
) -> TessellationPrimitiveOptions {
    if matches!(options.mode, TessellationPrimitiveMode::AllQuads) {
        options.mode = TessellationPrimitiveMode::PreferQuads;
    }
    options
}

const fn needs_completion(mesh: &PolygonMesh) -> bool {
    !mesh.tri_faces().is_empty() || !mesh.other_faces().is_empty()
}

// The new vertices subdivide the original approximation, rather than
// independently resampling either incident surface or the source curve.
fn subdivide_edge(curve: &PolylineCurve) -> PolylineCurve {
    curve
        .windows(2)
        .flat_map(|pair| [pair[0], pair[0].midpoint(pair[1])])
        .chain(curve.last().copied())
        .collect()
}

pub(super) fn complete_compressed(
    mut shell: MeshedCompressedShell,
    options: TessellationPrimitiveOptions,
) -> MeshedCompressedShell {
    if options.mode == TessellationPrimitiveMode::AllQuads
        && shell
            .faces
            .iter()
            .filter_map(|face| face.surface.as_ref())
            .any(needs_completion)
    {
        shell
            .edges
            .iter_mut()
            .for_each(|edge| edge.curve = subdivide_edge(&edge.curve));
        shell
            .faces
            .iter_mut()
            .filter_map(|face| face.surface.as_mut())
            .for_each(|mesh| subdivide_polygons_to_quads(mesh, options));
    }
    shell
}

pub(super) fn complete_live(
    shell: MeshedShell,
    options: TessellationPrimitiveOptions,
) -> MeshedShell {
    if options.mode == TessellationPrimitiveMode::AllQuads
        && shell
            .face_iter()
            .any(|face| face.with_geometry(|mesh| mesh.as_ref().is_some_and(needs_completion)))
    {
        shell
            .edge_iter()
            .unique_by(monstertruck_topology::Edge::id)
            .for_each(|edge| {
                let curve = edge.with_geometry(subdivide_edge);
                edge.set_curve(curve);
            });
        shell
            .face_iter()
            .unique_by(|face| face.id())
            .for_each(|face| {
                if let Some(mut mesh) = face.surface() {
                    subdivide_polygons_to_quads(&mut mesh, options);
                    face.set_surface(Some(mesh));
                }
            });
    }
    shell
}
