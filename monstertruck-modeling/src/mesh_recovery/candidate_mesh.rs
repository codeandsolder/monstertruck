//! Build a geometry-only candidate while preserving polygon provenance.
use crate::Point3;
use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};
use rustc_hash::FxHashMap;
use std::collections::BTreeSet;

pub(super) fn assemble<T>(
    positions: &[Point3],
    mut faces: Vec<(Vec<usize>, T)>,
) -> (PolygonMesh, Vec<T>) {
    // Faces stores triangles, quads and general polygons separately. Match
    // that order explicitly before collecting provenance.
    faces.sort_by_key(|(p, _)| p.len().min(5));
    let members = faces
        .iter()
        .flat_map(|(p, _)| p.iter().copied())
        .collect::<BTreeSet<_>>();
    let remap = members
        .iter()
        .enumerate()
        .map(|(i, &id)| (id, i))
        .collect::<FxHashMap<_, _>>();
    let points = members.iter().map(|&id| positions[id]).collect();
    let (polygons, origins): (Vec<_>, Vec<_>) = faces
        .into_iter()
        .map(|(p, origin)| {
            (
                p.into_iter().map(|id| remap[&id]).collect::<Vec<_>>(),
                origin,
            )
        })
        .unzip();
    (
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: points,
                ..Default::default()
            },
            Faces::from_iter(polygons),
        ),
        origins,
    )
}
