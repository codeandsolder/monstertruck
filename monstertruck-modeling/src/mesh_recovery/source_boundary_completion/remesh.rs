//! Piecewise affine source-domain correspondence for local edge refinement.
//! Source points and edge parameters define the complete old domain; moved
//! and inserted vertices define the new one. Adjacent faces reuse the same
//! canonical indices and cuts, including when several sides are refined.

use super::{project, triangulate_oriented};
use crate::{
    InnerSpace, KERNEL_EPSILON, Point3,
    mesh_recovery::{edge_key, input_polygon_from_ids, interval::affine_segment_distance},
};
use monstertruck_core::interval::Interval;
use monstertruck_planar::domain as planar;
use std::collections::BTreeMap;

pub(super) type EdgeCuts = BTreeMap<[usize; 2], Vec<usize>>;

pub(super) fn point_distance(a: Point3, b: Point3) -> Option<f64> {
    if a == b {
        return Some(0.0);
    }
    (0..3)
        .fold(Interval::point(0.0), |sum, i| {
            sum.add_outward(
                Interval::point(a[i])
                    .sub_outward(Interval::point(b[i]))
                    .square(),
            )
        })
        .sqrt()
        .map(|x| x.hi)
}

fn oriented_cuts(cuts: &EdgeCuts, a: usize, b: usize) -> impl Iterator<Item = usize> + '_ {
    let (key, forward) = edge_key(a, b);
    let slice = cuts.get(&key).map_or(&[][..], Vec::as_slice);
    (0..slice.len()).map(move |i| slice[if forward { i } else { slice.len() - 1 - i }])
}

/// Refine a source polygon against a separate candidate position table.
/// Every inserted point is associated with a strictly ordered interior
/// point of the original chord. The original triangulation is split in the
/// same way, so the resulting piecewise affine correspondence bounds BOTH
/// directed distances over whole filled facets, not just sampled vertices.
pub(super) fn remesh_polygon(
    original: &[Point3],
    candidate: &[Point3],
    polygon: &[usize],
    id: usize,
    cuts: &EdgeCuts,
) -> Option<(Vec<Vec<usize>>, f64)> {
    let source = input_polygon_from_ids(original, polygon.to_vec(), id, KERNEL_EPSILON).ok()?;
    let local = polygon.iter().map(|&v| original[v]).collect::<Vec<_>>();
    let projection = project(&local, source.origin, source.normal);
    let ids = (0..polygon.len()).collect::<Vec<_>>();
    let triangles = triangulate_oriented(&projection, &ids)?;
    let mut maximum = 0.0_f64;
    let mut changed = false;
    for &v in polygon {
        let delta = point_distance(original[v], candidate[v])?;
        changed |= original[v] != candidate[v];
        maximum = maximum.max(delta);
    }
    for (a, b) in planar::edges(polygon) {
        let (key, _) = edge_key(a, b);
        let Some(inserted) = cuts.get(&key) else {
            continue;
        };
        let [a, b] = key;
        let ab = original[b] - original[a];
        let mut previous = 0.0;
        // Always compute the parameter in canonical edge order. The
        // affine correspondence is shared even by opposite edge uses.
        for &v in inserted {
            changed = true;
            let t = (candidate[v] - original[a]).dot(ab) / ab.magnitude2();
            if !(previous < t && t < 1.0) {
                return None;
            }
            previous = t;
            maximum = maximum.max(affine_segment_distance(
                original[a],
                original[b],
                candidate[v],
                t,
            )?);
        }
    }
    if !changed {
        return Some((vec![polygon.to_vec()], 0.0));
    }
    let boundary = planar::edges(polygon)
        .flat_map(|(a, b)| std::iter::once(a).chain(oriented_cuts(cuts, a, b)))
        .map(|v| candidate[v])
        .collect::<Vec<_>>();
    let boundary_projection = project(&boundary, source.origin, source.normal);
    let boundary_ids = (0..boundary.len()).collect::<Vec<_>>();
    // Reject a folded projected patch, not merely a reversed child.
    // Consistent child orientation plus a simple original-oriented
    // boundary gives a degree-one projected domain.
    if planar::orientation(&boundary_projection, &boundary_ids)?
        != planar::orientation(&projection, &ids)?
    {
        return None;
    }
    let mut children = triangles
        .into_iter()
        .map(|tri| tri.map(|v| polygon[v]))
        .collect::<Vec<_>>();
    for (a, b) in planar::edges(polygon) {
        let inserted = oriented_cuts(cuts, a, b).collect::<Vec<_>>();
        if inserted.is_empty() {
            continue;
        }
        let index = children
            .iter()
            .position(|t| planar::edges(t).any(|e| e == (a, b)))?;
        let old = children.swap_remove(index);
        let opposite = *old.iter().find(|&&v| v != a && v != b)?;
        let chain = std::iter::once(a)
            .chain(inserted)
            .chain([b])
            .collect::<Vec<_>>();
        children.extend(chain.windows(2).map(|p| [p[0], p[1], opposite]));
    }
    let output = children
        .into_iter()
        .map(|tri| {
            let child = input_polygon_from_ids(candidate, tri.to_vec(), id, KERNEL_EPSILON).ok()?;
            (child.normal.dot(source.normal) > 0.0).then_some(child.vertices)
        })
        .collect::<Option<Vec<_>>>()?;
    // The projected original n-gon defines a simple domain. Charge the
    // complete original height interval when selecting a triangulation.
    let mut height = Interval::point(0.0);
    for p in &local {
        let h = (0..3).fold(Interval::point(0.0), |sum, i| {
            sum.add_outward(
                Interval::point(p[i])
                    .sub_outward(Interval::point(source.origin[i]))
                    .scale(source.normal[i]),
            )
        });
        height = height.union(h);
    }
    let bound = if polygon.len() == 3 {
        maximum
    } else {
        Interval::point(maximum)
            .add_outward(Interval::point(height.width()))
            .hi
    };
    bound.is_finite().then_some((output, bound))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_remesh_refines_multiple_sides_and_moves_shared_vertices() -> Result<(), &'static str>
    {
        let original = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ];
        let mut candidate = original.to_vec();
        candidate[0].z = 0.03;
        candidate.extend([Point3::new(1.0, 0.0, 0.02), Point3::new(1.0, 1.0, -0.01)]);
        let cuts = EdgeCuts::from([([0, 1], vec![3]), ([1, 2], vec![4])]);
        let (children, bound) = remesh_polygon(&original, &candidate, &[0, 1, 2], 0, &cuts)
            .ok_or("valid source correspondence")?;
        assert_eq!(children.len(), 3);
        assert!((0.03..0.030_000_000_001).contains(&bound));
        let boundary = planar::boundary(children.iter().map(Vec::as_slice)).ok_or("one disk")?;
        assert_eq!(boundary.len(), 1);
        assert_eq!(boundary[0].len(), 5);
        let expected = [(0, 3), (3, 1), (1, 4), (4, 2), (2, 0)];
        assert!(planar::edges(&boundary[0]).all(|e| expected.contains(&e)));
        let reversed = EdgeCuts::from([([0, 1], vec![3, 4])]);
        // The second sample projects onto the same original station.
        assert!(remesh_polygon(&original, &candidate, &[0, 1, 2], 0, &reversed).is_none());
        Ok(())
    }
}
