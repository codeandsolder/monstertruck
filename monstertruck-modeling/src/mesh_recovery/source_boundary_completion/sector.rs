//! Oriented boundary walks through incident polygon fans. Unlike a planar
//! domain boundary, an open mesh may have several distinct fans at one
//! coordinate vertex. Preserve those sectors until a repair proves that
//! the final vertex link is connected.

use crate::mesh_recovery::source_edge_incidence;
use monstertruck_planar::domain::edges;
use std::collections::{BTreeMap, BTreeSet};

pub(super) fn boundary(polygons: &[&[usize]]) -> Option<Vec<Vec<usize>>> {
    let incidence = source_edge_incidence(polygons.iter().copied());
    let mut open = BTreeSet::new();
    for (&[a, b], uses) in &incidence {
        match uses.as_slice() {
            [(_, forward)] => {
                open.insert(if *forward { (a, b) } else { (b, a) });
            }
            [(_, first), (_, second)] if first != second => {}
            _ => return None,
        }
    }
    // A directed corner at v identifies the next edge around its fan.
    let mut corners = BTreeMap::new();
    for &polygon in polygons {
        if polygon.len() < 3 {
            return None;
        }
        for (i, &v) in polygon.iter().enumerate() {
            let prev = polygon[(i + polygon.len() - 1) % polygon.len()];
            let next = polygon[(i + 1) % polygon.len()];
            if prev == v || v == next || prev == next || corners.insert((v, prev), next).is_some() {
                return None;
            }
        }
    }
    let mut successors = BTreeMap::new();
    let mut used = BTreeSet::new();
    for &(a, b) in &open {
        let mut v = a;
        let mut visited = BTreeSet::new();
        while let Some(&next) = corners.get(&(b, v)) {
            if !visited.insert(v) {
                return None;
            }
            v = next;
        }
        let next = (b, v);
        if !open.contains(&next) || !used.insert(next) {
            return None;
        }
        successors.insert((a, b), next);
    }
    let mut loops = Vec::new();
    while let Some(start) = open.pop_first() {
        let mut ring = vec![start.0];
        let mut edge = *successors.get(&start)?;
        while edge != start {
            if !open.remove(&edge) {
                return None;
            }
            ring.push(edge.0);
            edge = *successors.get(&edge)?;
        }
        if ring.len() < 3 {
            return None;
        }
        loops.push(ring);
    }
    Some(loops)
}

pub(super) fn directed_edges(rings: &[Vec<usize>]) -> BTreeSet<(usize, usize)> {
    rings.iter().flat_map(|ring| edges(ring)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn separate_fans_at_one_vertex_keep_distinct_boundary_sectors() -> anyhow::Result<()> {
        // Two disks share vertex 0, but not an incident edge or polygon fan.
        // Each has two triangles; the walk must cross its internal diagonal
        // and not choose a different outgoing edge at the pinch.
        let polygons: &[&[usize]] = &[&[0, 1, 2], &[0, 2, 3], &[0, 4, 5], &[0, 5, 6]];
        let loops = boundary(polygons).ok_or_else(|| anyhow::anyhow!("valid sector walks"))?;
        assert_eq!(loops.len(), 2);
        assert!(loops.iter().any(|r| r.iter().copied().collect::<BTreeSet<_>>() == BTreeSet::from([0,1,2,3])));
        assert!(loops.iter().any(|r| r.iter().copied().collect::<BTreeSet<_>>() == BTreeSet::from([0,4,5,6])));
        assert_eq!(directed_edges(&loops).len(), 8);
        // Same-direction interior uses are not a pinched boundary.
        assert!(boundary(&[&[0, 1, 2], &[0, 1, 3]]).is_none());
        Ok(())
    }
}
