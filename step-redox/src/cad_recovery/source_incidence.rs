//! Section-local adjacency of actual source face and edge identities.
use crate::{
    brep::{CurveSupport, OrientedEdgeUse},
    math3::{cross, dot, norm, normalize, sub},
    reduced_brep::{ReducedFace, ReducedSolid},
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;
use std::collections::BTreeMap;

pub(super) struct FaceIncidence<'a> {
    faces: BTreeMap<u64, &'a ReducedFace>,
    edge_faces: BTreeMap<u64, Vec<&'a ReducedFace>>,
}

impl<'a> FaceIncidence<'a> {
    pub(super) fn new(solid: &'a ReducedSolid) -> Self {
        let mut edge_faces = BTreeMap::<_, Vec<_>>::new();
        let mut faces = BTreeMap::new();
        for face in solid.faces() {
            faces.insert(face.id, face);
            for edge in face.loop_edges() {
                edge_faces.entry(edge.edge_id).or_default().push(face);
            }
        }
        Self { faces, edge_faces }
    }

    pub(super) fn face(&self, id: u64) -> Option<&'a ReducedFace> { self.faces.get(&id).copied() }

    pub(super) fn owners(&self, edge: u64) -> Option<&[&'a ReducedFace]> {
        Some(self.edge_faces.get(&edge)?.as_slice())
    }

    pub(super) fn neighbor(&self, face: u64, edge: u64) -> Option<&'a ReducedFace> {
        let [first, second] = self.owners(edge)? else {
            return None;
        };
        match (first.id == face, second.id == face) {
            (true, false) => Some(second),
            (false, true) => Some(first),
            _ => None,
        }
    }
}

/// Endpoint and finite trim witnesses for proposal screening, not proof.
pub(super) fn face_witnesses(face: &ReducedFace) -> impl Iterator<Item = [f64; 3]> + '_ {
    face.loop_edges().flat_map(|edge| {
        [edge.start_mm, edge.end_mm]
            .into_iter()
            .chain(crate::solid_extrusions::source_boundary_edge_witness_points(edge))
    })
}

/// Conservative support range of the entire edge, not its sampled trim.
/// Positive rational weights place the complete curve in its control hull.
pub(super) fn edge_extent(
    edge: &OrientedEdgeUse,
    origin: [f64; 3],
    axis: [f64; 3],
) -> Option<[f64; 2]> {
    let parameter = |point| dot(sub(point, origin), axis);
    let mut low = parameter(edge.start_mm).min(parameter(edge.end_mm));
    let mut high = parameter(edge.start_mm).max(parameter(edge.end_mm));
    match &edge.support {
        CurveSupport::Line(_) => {}
        CurveSupport::Circle(circle) => {
            let center = parameter(circle.center_mm);
            let extent = circle.radius_mm * norm(cross(normalize(circle.normal, DIRECTION)?, axis));
            low = low.min(center - extent);
            high = high.max(center + extent);
        }
        CurveSupport::BSpline(spline) => {
            if spline
                .weights
                .as_ref()
                .is_some_and(|weights| weights.iter().any(|w| !w.is_finite() || *w <= 0.))
            {
                return None;
            }
            for &point in &spline.control_points_mm {
                let t = parameter(point);
                low = low.min(t);
                high = high.max(t);
            }
        }
        CurveSupport::Other { .. } => return None,
    }
    (low.is_finite() && high.is_finite()).then_some([low, high])
}
