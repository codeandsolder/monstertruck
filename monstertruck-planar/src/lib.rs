//! Robust polygonal planar charts, without CAD or render dependencies.

use std::{collections::HashMap, hash::BuildHasher};

/// Closed-box spatial index shared by planar and rational chart certificates.
pub mod spatial;

/// Affine graph residual certificates.
pub mod affine;
/// Oriented domain verification and constrained triangulation.
pub mod domain;
/// Outward-rounded interval arithmetic for geometry certificates.
pub mod interval;
/// Overlay witnesses for two triangulations of a common domain.
pub mod overlay;
/// Robust planar orientation and intersection predicates.
pub mod predicates;

/// Canonical unordered edge key and whether the supplied edge follows it.
#[must_use = "Use the direction when accumulating edge incidence"]
pub const fn edge_key(a: usize, b: usize) -> ([usize; 2], bool) {
    if a < b {
        ([a, b], true)
    } else {
        ([b, a], false)
    }
}

/// Decompose a one-successor source edge graph into deterministic oriented
/// cycles.
///
/// No planar geometry or outer/inner classification is assumed.
#[must_use = "Use the ordered boundary cycles only when tracing succeeds"]
pub fn trace_oriented_boundary_cycles<S: BuildHasher>(
    mut next: HashMap<usize, usize, S>,
) -> Option<Vec<Vec<usize>>> {
    let mut starts = next.keys().copied().collect::<Vec<_>>();
    starts.sort_unstable();
    let mut loops = Vec::new();
    for start in starts {
        if !next.contains_key(&start) {
            continue;
        }
        let mut cycle = Vec::new();
        let mut current = start;
        loop {
            cycle.push(current);
            current = next.remove(&current)?;
            if current == start {
                break;
            }
        }
        if cycle.len() < 3 {
            return None;
        }
        loops.push(cycle);
    }
    Some(loops)
}
