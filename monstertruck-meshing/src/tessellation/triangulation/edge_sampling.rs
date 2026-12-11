//! Preserve the spatial rank of boundary loops in the shared edge sample table.
//!
//! A chord error bound alone permits a small curved loop to collapse into a
//! line or point. Refining a face's private trim would introduce T-junctions;
//! refine the common topological edges before any incident face is meshed.

use super::{
    CompressedEdge, Edge, HashMap, InnerSpace, KERNEL_EPSILON, Point3, PolylineCurve,
    PolylineableCurve, Shell, Vector3, sample_curve_with_min_points,
};
use itertools::Itertools;
use monstertruck_topology::EdgeId;

#[derive(Default)]
struct BoundaryRank {
    origin: Option<Point3>,
    axis: Option<Vector3>,
}

impl BoundaryRank {
    fn spans_area(&mut self, polyline: &PolylineCurve) -> bool {
        polyline.iter().any(|&point| {
            let origin = *self.origin.get_or_insert(point);
            let delta = point - origin;
            let epsilon2 = KERNEL_EPSILON * KERNEL_EPSILON;
            if let Some(axis) = self.axis {
                axis.cross(delta).magnitude2() > epsilon2 * axis.magnitude2()
            } else {
                if delta.magnitude2() > epsilon2 {
                    self.axis = Some(delta);
                }
                false
            }
        })
    }
}

/// Find a finer common sample chain with non-collinear spatial points. A
/// genuinely degenerate loop (for example a collapsed pole) is left alone.
fn refine_wire<'a, C: PolylineableCurve + 'a>(
    curves: impl Iterator<Item = (&'a C, usize)> + Clone,
    tolerance: f64,
) -> Option<Vec<PolylineCurve>> {
    if !tolerance.is_finite() {
        return None;
    }
    let mut chord = tolerance;
    loop {
        let samples = curves
            .clone()
            .map(|(curve, count)| {
                let minimum = count.saturating_mul(2).saturating_sub(1).max(3);
                sample_curve_with_min_points(curve, chord, minimum)
            })
            .collect::<Vec<_>>();
        let mut rank = BoundaryRank::default();
        if samples.iter().any(|polyline| rank.spans_area(polyline)) {
            return Some(samples);
        }
        if chord <= KERNEL_EPSILON {
            return None;
        }
        chord = (chord * 0.5).max(KERNEL_EPSILON);
    }
}

/// Refine rank-deficient indexed loops using their shared edge identities.
/// Return changed indices so authored-trim tessellation can use the same
/// refined chains, including when a source edge has no authored pcurve.
pub(super) fn refine_indexed_boundaries<'a, C, E: 'a>(
    original: &[CompressedEdge<C>],
    sampled: &mut [CompressedEdge<PolylineCurve>],
    wires: impl Iterator<Item = &'a [E]>,
    index: impl Fn(&E) -> usize,
    tolerance: f64,
) -> Vec<usize>
where
    C: PolylineableCurve,
{
    let mut refined = Vec::new();
    for wire in wires.filter(|wire| !wire.is_empty()) {
        if wire.iter().any(|edge| index(edge) >= sampled.len()) {
            continue;
        }
        let mut rank = BoundaryRank::default();
        if wire
            .iter()
            .any(|edge| rank.spans_area(&sampled[index(edge)].curve))
        {
            continue;
        }
        let indices = wire.iter().map(&index).unique().collect::<Vec<_>>();
        let curves = indices
            .iter()
            .map(|&i| (&original[i].curve, sampled[i].curve.len()));
        if let Some(replacements) = refine_wire(curves, tolerance) {
            for (i, curve) in indices.into_iter().zip(replacements) {
                sampled[i].curve = curve;
                refined.push(i);
            }
        }
    }
    refined
}

/// The live topology uses the same rule as compressed and imported topology.
pub(super) fn refine_live_boundaries<C: PolylineableCurve, S>(
    shell: &Shell<Point3, C, S>,
    sampled: &HashMap<EdgeId<C>, Edge<Point3, PolylineCurve>>,
    tolerance: f64,
) {
    for wire in shell
        .face_iter()
        .flat_map(|face| face.absolute_boundaries())
    {
        if wire.is_empty() || wire.iter().any(|edge| !sampled.contains_key(&edge.id())) {
            continue;
        }
        let mut rank = BoundaryRank::default();
        if wire
            .iter()
            .any(|edge| sampled[&edge.id()].with_curve(|polyline| rank.spans_area(polyline)))
        {
            continue;
        }
        let edges = wire.iter().unique_by(|edge| edge.id()).collect::<Vec<_>>();
        let curves = edges
            .iter()
            .map(|edge| {
                (
                    edge.curve(),
                    sampled[&edge.id()].with_curve(|polyline| polyline.len()),
                )
            })
            .collect::<Vec<_>>();
        if let Some(replacements) = refine_wire(
            curves.iter().map(|(curve, count)| (curve, *count)),
            tolerance,
        ) {
            for (edge, curve) in edges.into_iter().zip(replacements) {
                sampled[&edge.id()].set_curve(curve);
            }
        }
    }
}
