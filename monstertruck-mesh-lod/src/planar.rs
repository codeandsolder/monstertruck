//! Exact affine region reduction with unchanged source boundaries.

use super::{CompactMesh, Error, VertexFlags};
use monstertruck_planar::{domain, edge_key, predicates::affine_samples};
use rustc_hash::FxHashMap;

type Triangle = [usize; 3];

#[derive(Clone, Copy)]
struct Chart {
    axes: [usize; 2],
    height: usize,
    seed: Triangle,
}

impl Chart {
    fn new(positions: &[[f32; 3]], seed: Triangle) -> Option<Self> {
        let [a, b, c] = seed.map(|id| positions[id].map(f64::from));
        let height = (0..3).max_by(|&left, &right| {
            let turn = |axis| {
                let project = |p: [f64; 3]| [p[(axis + 1) % 3], p[(axis + 2) % 3]];
                domain::turn(project(a), project(b), project(c)).abs()
            };
            turn(left).total_cmp(&turn(right))
        })?;
        let mut axes = [(height + 1) % 3, (height + 2) % 3];
        let project = |p: [f64; 3]| axes.map(|axis| p[axis]);
        let turn = domain::turn(project(a), project(b), project(c));
        if !turn.is_finite() || turn == 0.0 {
            return None;
        }
        if turn < 0.0 {
            axes.swap(0, 1);
        }
        Some(Self { axes, height, seed })
    }

    fn project(self, p: [f32; 3]) -> [f64; 2] { self.axes.map(|axis| f64::from(p[axis])) }

    fn includes<const N: usize>(self, mesh: &CompactMesh<N>, triangle: Triangle) -> bool {
        let [a, b, c] = triangle.map(|id| self.project(mesh.positions[id]));
        let turn = domain::turn(a, b, c);
        if !turn.is_finite() || turn <= 0.0 {
            return false;
        }
        let affine = |value: &dyn Fn(usize) -> f32| {
            let lift = |id| {
                let p: [f32; 3] = mesh.positions[id];
                [p[self.axes[0]], p[self.axes[1]], value(id)]
            };
            let reference = self.seed.map(lift);
            triangle
                .into_iter()
                .all(|id| affine_samples(reference, lift(id)))
        };
        affine(&|id| mesh.positions[id][self.height])
            && (0..N).all(|attribute| affine(&|id| mesh.attributes[id][attribute]))
    }
}

#[derive(Default)]
struct EdgeUse {
    first: Option<(usize, usize, bool)>,
    second: Option<(usize, usize, bool)>,
    nonmanifold: bool,
}

fn adjacency(triangles: &[Triangle]) -> Vec<[Option<usize>; 3]> {
    let mut edges = FxHashMap::<[usize; 2], EdgeUse>::default();
    for (face, triangle) in triangles.iter().enumerate() {
        for (side, (a, b)) in domain::edges(triangle).take(3).enumerate() {
            let (key, forward) = edge_key(a, b);
            let edge = edges.entry(key).or_default();
            if edge.first.is_none() {
                edge.first = Some((face, side, forward));
            } else if edge.second.is_none() {
                edge.second = Some((face, side, forward));
            } else {
                edge.nonmanifold = true;
            }
        }
    }
    let mut neighbors = vec![[None; 3]; triangles.len()];
    for edge in edges.into_values() {
        if let (Some((a, side_a, forward_a)), Some((b, side_b, forward_b))) =
            (edge.first, edge.second)
            && !edge.nonmanifold
            && a != b
            && forward_a != forward_b
        {
            neighbors[a][side_a] = Some(b);
            neighbors[b][side_b] = Some(a);
        }
    }
    neighbors
}

fn replacement<const N: usize>(
    mesh: &CompactMesh<N>,
    chart: Chart,
    triangles: &[Triangle],
    region: &[usize],
    vertex_uses: &[usize],
    flags: Option<&[VertexFlags]>,
) -> Option<Vec<Triangle>> {
    let mut map = FxHashMap::<usize, usize>::default();
    let mut source = Vec::new();
    let mut points = Vec::new();
    let mut counts = Vec::<usize>::new();
    let mut local = Vec::with_capacity(region.len());
    for &face in region {
        local.push(triangles[face].map(|id| {
            let index = *map.entry(id).or_insert_with(|| {
                let next = source.len();
                source.push(id);
                points.push(chart.project(mesh.positions[id]));
                counts.push(0);
                next
            });
            counts[index] += 1;
            index
        }));
    }
    // Keep vertices referenced outside this patch and every caller-protected
    // identity as explicit triangulation vertices, rather than discarding
    // an otherwise reducible region.
    let retained: Vec<_> = source
        .iter()
        .enumerate()
        .filter_map(|(local, &id)| {
            (counts[local] != vertex_uses[id]
                || flags.is_some_and(|flags| flags[id] != VertexFlags::EMPTY))
            .then_some(local)
        })
        .collect();
    let result = domain::retriangulate_patch(&points, &local, &retained)?;
    Some(
        result
            .into_iter()
            .map(|tri| tri.map(|id| source[id]))
            .collect(),
    )
}

#[expect(
    clippy::redundant_pub_crate,
    reason = "Reduction is internal to CompactMesh; the private module must not export an unreachable public API."
)]
pub(super) fn reduce<const N: usize>(
    mesh: &CompactMesh<N>,
    flags: Option<&[VertexFlags]>,
) -> Result<Vec<u32>, Error> {
    if flags.is_some_and(|flags| flags.len() != mesh.positions.len()) {
        return Err(Error::InvalidLayout);
    }
    let triangles: Vec<_> = mesh
        .indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|triangle| triangle.map(|id| id as usize))
        .collect();
    let neighbors = adjacency(&triangles);
    let mut vertex_uses = vec![0_usize; mesh.positions.len()];
    for &id in &mesh.indices {
        vertex_uses[id as usize] += 1;
    }
    let mut assigned = vec![false; triangles.len()];
    let mut output = Vec::with_capacity(mesh.indices.len());
    let mut region = Vec::new();
    for (seed, &triangle) in triangles.iter().enumerate() {
        if assigned[seed] {
            continue;
        }
        assigned[seed] = true;
        region.clear();
        region.push(seed);
        if let Some(chart) = Chart::new(&mesh.positions, triangle) {
            let mut cursor = 0;
            while let Some(&face) = region.get(cursor) {
                for &neighbor in neighbors[face].iter().flatten() {
                    if !assigned[neighbor] && chart.includes(mesh, triangles[neighbor]) {
                        assigned[neighbor] = true;
                        region.push(neighbor);
                    }
                }
                cursor += 1;
            }
            if region.len() > 2
                && let Some(reduced) =
                    replacement(mesh, chart, &triangles, &region, &vertex_uses, flags)
            {
                for &id in reduced.iter().flatten() {
                    output.push(u32::try_from(id).map_err(|_| Error::IndexOverflow)?);
                }
                continue;
            }
        }
        for &face in &region {
            for &id in &triangles[face] {
                output.push(u32::try_from(id).map_err(|_| Error::IndexOverflow)?);
            }
        }
    }
    // Preserve original triangle order when there was no certified reduction.
    if output.len() == mesh.indices.len() {
        return Ok(mesh.indices.clone());
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::backend::{SimplifyOptions, SimplifySettings, Workspace};

    const FAN: [u32; 12] = [0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4];
    const POINTS: [[f32; 3]; 5] = [
        [0., 0., 0.],
        [2., 0., 2.],
        [2., 2., 4.],
        [0., 2., 2.],
        [1., 1., 2.],
    ];

    #[test]
    fn affine_tilted_patch_reduces_at_zero_error() -> Result<(), Error> {
        let mesh = CompactMesh::new(&POINTS, &FAN, |p| (*p, [p[0], p[1], p[2] * 2.]))?;
        let lods = mesh.index_lods(&[1.; 3], None, [], &mut Workspace::default())?;
        assert_eq!(
            lods.len(),
            1,
            "certified reduction is available independently of approximate targets"
        );
        assert_eq!(lods[0].indices.len(), 6, "fan becomes two triangles");
        assert_eq!(
            lods[0].error.to_bits(),
            0.0_f32.to_bits(),
            "same affine geometry"
        );
        assert!(
            lods[0].indices.iter().all(|&id| id < 4),
            "only original boundary IDs"
        );
        Ok(())
    }

    #[test]
    fn nonaffine_channels_and_height_are_not_erased() -> Result<(), Error> {
        let mut mesh = CompactMesh::new(&POINTS, &FAN, |p| (*p, [p[0] * p[1]]))?;
        assert_eq!(
            mesh.reduce_planar(None)?,
            0,
            "nonaffine interpolation needs a separate error allowance"
        );
        let mut points = POINTS;
        points[4][2] = points[4][2].next_up();
        let mut mesh = CompactMesh::<0>::new(&points, &FAN, |p| (*p, []))?;
        assert_eq!(
            mesh.reduce_planar(None)?,
            0,
            "one ulp of nonplanarity must not be reported as zero error"
        );
        Ok(())
    }

    #[test]
    fn protected_and_externally_incident_vertices_survive() -> Result<(), Error> {
        let mut mesh = CompactMesh::<0>::new(&POINTS, &FAN, |p| (*p, []))?;
        let mut flags = vec![VertexFlags::EMPTY; mesh.positions.len()];
        let center = mesh
            .source_indices()
            .iter()
            .position(|&id| id == 4)
            .ok_or(Error::InvalidTopology)?;
        flags[center] = VertexFlags::LOCK;
        assert_eq!(
            mesh.reduce_planar(Some(&flags))?,
            0,
            "locked interior vertex cannot disappear"
        );
        let mut points = POINTS.to_vec();
        points.extend([[1., 1., 3.], [1., 2., 3.]]);
        let mut indices = FAN.to_vec();
        indices.extend([4, 5, 6]);
        let mut mesh = CompactMesh::<0>::new(&points, &indices, |p| (*p, []))?;
        assert_eq!(
            mesh.reduce_planar(None)?,
            0,
            "vertex incident on another region must survive"
        );
        Ok(())
    }

    #[test]
    fn protected_interior_vertex_does_not_prevent_reducing_dense_patch() -> Result<(), Error> {
        let points: Vec<_> = (0_u16..5)
            .flat_map(|y| {
                (0_u16..5).map(move |x| {
                    let (x, y) = (f32::from(x), f32::from(y));
                    [x, y, x + y]
                })
            })
            .collect();
        let indices: Vec<_> = (0_u32..4)
            .flat_map(|y| {
                (0_u32..4).flat_map(move |x| {
                    let a = y * 5 + x;
                    [a, a + 1, a + 6, a, a + 6, a + 5]
                })
            })
            .collect();
        let mut mesh = CompactMesh::new(&points, &indices, |p| (*p, [p[0], p[1]]))?;
        let mut flags = vec![VertexFlags::EMPTY; mesh.positions.len()];
        let center = mesh
            .source_indices()
            .iter()
            .position(|&id| id == 12)
            .ok_or(Error::InvalidTopology)?;
        flags[center] = VertexFlags::LOCK;
        let removed = mesh.reduce_planar(Some(&flags))?;
        assert_eq!(
            removed, 48,
            "32 triangles become 16 with boundary and center retained"
        );
        assert_eq!(
            mesh.indices().len(),
            48,
            "all unlocked interior vertices can disappear"
        );
        assert!(
            mesh.indices().iter().any(|&id| id as usize == center),
            "protected interior vertex must survive"
        );
        Ok(())
    }

    #[test]
    fn numeric_simplification_can_follow_certified_reduction() -> Result<(), Error> {
        let mesh = CompactMesh::<0>::new(&POINTS, &FAN, |p| (*p, []))?;
        let lods = mesh.index_lods(
            &[],
            None,
            [SimplifySettings {
                target_index_count: 3,
                target_error: 0.01,
                options: SimplifyOptions::LOCK_BORDER,
            }],
            &mut Workspace::default(),
        )?;
        assert_eq!(
            lods.first().map(|lod| lod.indices.len()),
            Some(6),
            "certified tier precedes approximate levels"
        );
        Ok(())
    }
}
