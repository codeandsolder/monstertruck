//! Boolean arrangement-region classification.
//!
//! Divider output is allowed to contain non-simple intermediate boundary walks.
//! Those are arrangement regions, not valid B-rep [`Face`]s. Keep them as an
//! explicit private type until ownership is known; only the final selected
//! regions are welded/repaired into valid topology.

use super::{PartitionOutput, loops_store::ShapesOpStatus};
use monstertruck_geometry::prelude::Invertible;
use monstertruck_topology::{
    Edge, EdgeId, Face, Shell, Vertex, VertexId, Wire,
    compress::{CompressedEdge, CompressedEdgeIndex, CompressedFace, CompressedShell},
    repair,
};
use rustc_hash::{FxHashMap as HashMap, FxHashSet as HashSet};
use std::{borrow::Cow, sync::Arc};

#[derive(Clone, Debug)]
pub(super) struct BooleanRegion<P, C, S> {
    boundaries: Vec<Wire<P, C>>,
    surface: Arc<S>,
    orientation: bool,
    key: usize,
    source_face: usize,
}

impl<P, C, S> BooleanRegion<P, C, S> {
    pub(super) fn new(
        boundaries: Vec<Wire<P, C>>,
        surface: S,
        orientation: bool,
        key: usize,
        source_face: usize,
    ) -> Self {
        Self::from_shared(boundaries, Arc::new(surface), orientation, key, source_face)
    }

    pub(super) const fn from_shared(
        boundaries: Vec<Wire<P, C>>,
        surface: Arc<S>,
        orientation: bool,
        key: usize,
        source_face: usize,
    ) -> Self {
        Self {
            boundaries,
            surface,
            orientation,
            key,
            source_face,
        }
    }

    pub(super) const fn key(&self) -> usize { self.key }
    pub(super) const fn source_face(&self) -> usize { self.source_face }
    pub(super) const fn absolute_boundaries(&self) -> &Vec<Wire<P, C>> { &self.boundaries }
    pub(super) const fn orientation(&self) -> bool { self.orientation }
    pub(super) const fn invert(&mut self) { self.orientation = !self.orientation; }

    pub(super) fn surface(&self) -> &S { &self.surface }

    pub(super) fn shared_surface(&self) -> Arc<S> { Arc::clone(&self.surface) }

    /// Keep the absolute chart for forward uses, and preserve the original
    /// inverse-chart behavior for reversed uses that require orientation.
    pub(super) fn oriented_surface(&self) -> Cow<'_, S>
    where S: Clone + Invertible {
        if self.orientation {
            Cow::Borrowed(self.surface())
        } else {
            Cow::Owned(self.surface().inverse())
        }
    }

    pub(super) fn with_boundaries(&self, boundaries: Vec<Wire<P, C>>) -> Self {
        Self::from_shared(
            boundaries,
            self.shared_surface(),
            self.orientation,
            self.key,
            self.source_face,
        )
    }

    pub(super) fn is_materializable(&self) -> bool {
        Face::<P, C, S>::validate_boundaries(&self.boundaries).is_ok()
    }

    pub(super) fn try_face(&self) -> Option<Face<P, C, S>>
    where
        P: Clone,
        C: Clone,
        S: Clone, {
        self.is_materializable()
            .then(|| self.materialize_validated_face())
    }

    fn materialize_validated_face(&self) -> Face<P, C, S>
    where
        P: Clone,
        C: Clone,
        S: Clone, {
        // The caller has established the same boundary invariants as Face::new.
        let mut face = Face::new_unchecked(self.boundaries.clone(), self.surface().clone());
        if !self.orientation {
            face.invert();
        }
        face
    }
}

pub(super) fn cancel_retraced_edge_uses<P: Clone, C: Clone>(
    boundaries: &[Wire<P, C>],
) -> Option<Cow<'_, [Wire<P, C>]>> {
    let uses = boundaries
        .iter()
        .flat_map(|wire| wire.iter())
        .collect::<Vec<_>>();
    let mut by_edge = HashMap::<EdgeId<C>, (Vec<usize>, Vec<usize>)>::default();
    for (index, edge) in uses.iter().enumerate() {
        let entry = by_edge.entry(edge.id()).or_default();
        if edge.orientation() {
            entry.0.push(index);
        } else {
            entry.1.push(index);
        }
    }
    let mut cancelled = vec![false; uses.len()];
    for (forward, reverse) in by_edge.values() {
        for (&lhs, &rhs) in forward.iter().zip(reverse) {
            cancelled[lhs] = true;
            cancelled[rhs] = true;
        }
    }
    if !cancelled.iter().any(|cancelled| *cancelled) {
        return Some(Cow::Borrowed(boundaries));
    }
    let mut remaining = uses
        .into_iter()
        .enumerate()
        .filter_map(|(index, edge)| (!cancelled[index]).then_some(edge))
        .collect::<Vec<_>>();
    let mut wires = Vec::new();
    while !remaining.is_empty() {
        let first = remaining.remove(0);
        let start = first.front().id();
        let mut chain = vec![first];
        loop {
            let back = chain.last()?.back().id();
            if back == start {
                break;
            }
            let mut next = None;
            for (index, edge) in remaining.iter().enumerate() {
                if edge.front().id() != back {
                    continue;
                }
                if next.is_some() {
                    return None;
                }
                next = Some(index);
            }
            chain.push(remaining.remove(next?));
        }
        wires.push(chain.into_iter().cloned().collect());
    }
    Some(Cow::Owned(wires))
}

fn materialize_region_set<P: Clone, C: Clone, S: Clone>(
    regions: &[BooleanRegion<P, C, S>],
) -> Option<Shell<P, C, S>> {
    if regions.iter().all(BooleanRegion::is_materializable) {
        return Some(Shell::from(
            regions
                .iter()
                .map(BooleanRegion::materialize_validated_face)
                .collect::<Vec<_>>(),
        ));
    }

    // These compressed repairs inspect only incidence and edge-use orientation.
    // Keep unit geometry placeholders and borrowed surfaces; the original edge
    // objects remain available to construct the final repaired faces.
    let mut vertices = Vec::<()>::new();
    let mut vertex_map = HashMap::<VertexId<P>, usize>::default();
    let mut edges = Vec::<CompressedEdge<()>>::new();
    let mut edge_objects = Vec::<&Edge<P, C>>::new();
    let mut edge_map = HashMap::<EdgeId<C>, usize>::default();
    let mut faces = Vec::<CompressedFace<&S>>::with_capacity(regions.len());

    for region in regions {
        let mut vertex_index = |vertex: &Vertex<P>| {
            vertex_map.get(&vertex.id()).copied().unwrap_or_else(|| {
                let index = vertices.len();
                vertices.push(());
                vertex_map.insert(vertex.id(), index);
                index
            })
        };
        let boundaries = region
            .absolute_boundaries()
            .iter()
            .map(|wire| {
                wire.iter()
                    .map(|edge| {
                        let index = edge_map.get(&edge.id()).copied().unwrap_or_else(|| {
                            let index = edges.len();
                            edges.push(CompressedEdge {
                                vertices: (
                                    vertex_index(edge.absolute_front()),
                                    vertex_index(edge.absolute_back()),
                                ),
                                curve: (),
                            });
                            edge_objects.push(edge);
                            edge_map.insert(edge.id(), index);
                            index
                        });
                        CompressedEdgeIndex {
                            index,
                            orientation: edge.orientation(),
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        faces.push(CompressedFace {
            boundaries,
            orientation: region.orientation(),
            surface: region.surface(),
        });
    }

    let mut compressed = CompressedShell {
        vertices,
        edges,
        faces,
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };
    repair::split_non_simple_compressed_wires(&mut compressed);
    repair::split_pinched_compressed_faces(&mut compressed);

    let faces = compressed
        .faces
        .into_iter()
        .map(|compressed_face| {
            let boundaries = compressed_face
                .boundaries
                .into_iter()
                .map(|wire| {
                    wire.into_iter()
                        .map(|edge_use| {
                            let mut edge = edge_objects.get(edge_use.index)?.absolute_clone();
                            if !edge_use.orientation {
                                edge.invert();
                            }
                            Some(edge)
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(Wire::from)
                })
                .collect::<Option<Vec<_>>>()?;
            let mut face = Face::new(boundaries, compressed_face.surface.clone()).ok()?;
            if !compressed_face.orientation {
                face.invert();
            }
            Some(face)
        })
        .collect::<Option<Vec<_>>>()?;
    Some(Shell::from(faces))
}

pub(super) fn materialize_regions<P: Clone, C: Clone, S: Clone>(
    regions: &[BooleanRegion<P, C, S>],
) -> Option<Shell<P, C, S>> {
    let mut normalized = None;
    for (index, region) in regions.iter().enumerate() {
        let Some(boundaries) = cancel_retraced_edge_uses(region.absolute_boundaries()) else {
            // A real retrace can still leave several valid ways to stitch the
            // surviving directed edges. Leave this to global repair.
            return materialize_region_set(regions);
        };
        match boundaries {
            Cow::Owned(boundaries) => {
                let output = normalized.get_or_insert_with(|| {
                    regions[..index]
                        .iter()
                        .filter(|r| !r.absolute_boundaries().is_empty())
                        .cloned()
                        .collect::<Vec<_>>()
                });
                if !boundaries.is_empty() {
                    output.push(region.with_boundaries(boundaries));
                }
            }
            Cow::Borrowed(boundaries) => {
                if !boundaries.is_empty()
                    && let Some(output) = &mut normalized
                {
                    output.push(region.clone());
                }
            }
        }
    }
    materialize_region_set(normalized.as_deref().unwrap_or(regions))
}

#[derive(Clone, Debug)]
pub(super) struct FacesClassification<P, C, S> {
    regions: Vec<BooleanRegion<P, C, S>>,
    status: Vec<ShapesOpStatus>,
}

impl<P, C, S> Default for FacesClassification<P, C, S> {
    fn default() -> Self {
        Self {
            regions: Vec::new(),
            status: Vec::new(),
        }
    }
}

impl<P, C, S> FacesClassification<P, C, S> {
    pub(super) fn push_region(
        &mut self,
        boundaries: Vec<Wire<P, C>>,
        surface: Arc<S>,
        orientation: bool,
        status: ShapesOpStatus,
        source_face: usize,
    ) {
        let key = self.regions.len();
        self.regions.push(BooleanRegion::from_shared(
            boundaries,
            surface,
            orientation,
            key,
            source_face,
        ));
        self.status.push(status);
    }

    pub(super) fn push(
        &mut self,
        face: &Face<P, C, S>,
        status: ShapesOpStatus,
        source_face: usize,
    ) where
        P: Clone,
        C: Clone,
        S: Clone,
    {
        self.push_region(
            face.absolute_boundaries().clone(),
            Arc::new(face.surface()),
            face.orientation(),
            status,
            source_face,
        );
    }

    pub(super) fn and_or_unknown(&self) -> [Vec<BooleanRegion<P, C, S>>; 3]
    where
        P: Clone,
        C: Clone,
        S: Clone, {
        let [mut and, mut or, mut unknown] = [Vec::new(), Vec::new(), Vec::new()];
        for (region, status) in self.regions.iter().zip(&self.status) {
            match status {
                ShapesOpStatus::And => and.push(region.clone()),
                ShapesOpStatus::Or => or.push(region.clone()),
                ShapesOpStatus::Unknown => unknown.push(region.clone()),
            }
        }
        [and, or, unknown]
    }

    /// Consume only the requested known partition and its unresolved regions.
    pub(super) fn into_selected(self, output: PartitionOutput) -> [Vec<BooleanRegion<P, C, S>>; 2] {
        let wanted = output.select([ShapesOpStatus::And, ShapesOpStatus::Or]);
        let mut selected = Vec::new();
        let mut unknown = Vec::new();
        for (region, status) in self.regions.into_iter().zip(self.status) {
            if status == wanted {
                selected.push(region);
            } else if status == ShapesOpStatus::Unknown {
                unknown.push(region);
            }
        }
        [selected, unknown]
    }

    pub(super) fn all_regions(&self) -> Vec<BooleanRegion<P, C, S>>
    where
        P: Clone,
        C: Clone,
        S: Clone, {
        self.regions.clone()
    }

    pub(super) fn integrate_by_component(&mut self) {
        let boundary_edges_for = |wanted: ShapesOpStatus| {
            let mut counts = HashMap::<EdgeId<C>, usize>::default();
            for (region, status) in self.regions.iter().zip(&self.status) {
                if *status != wanted {
                    continue;
                }
                for edge in region.boundaries.iter().flat_map(|wire| wire.iter()) {
                    *counts.entry(edge.id()).or_insert(0) += 1;
                }
            }
            counts
                .into_iter()
                .filter_map(|(edge, count)| (count == 1).then_some(edge))
                .collect::<HashSet<_>>()
        };
        let and_boundary = boundary_edges_for(ShapesOpStatus::And);
        let or_boundary = boundary_edges_for(ShapesOpStatus::Or);

        let unknown_indices = self
            .status
            .iter()
            .enumerate()
            .filter_map(|(index, status)| (*status == ShapesOpStatus::Unknown).then_some(index))
            .collect::<Vec<_>>();
        let mut edge_to_unknown = HashMap::<EdgeId<C>, Vec<usize>>::default();
        for &index in &unknown_indices {
            for edge in self.regions[index]
                .boundaries
                .iter()
                .flat_map(|wire| wire.iter())
            {
                edge_to_unknown.entry(edge.id()).or_default().push(index);
            }
        }

        let mut unseen = unknown_indices.into_iter().collect::<HashSet<_>>();
        while let Some(&start) = unseen.iter().next() {
            let mut stack = vec![start];
            let mut component = Vec::new();
            unseen.remove(&start);
            while let Some(index) = stack.pop() {
                component.push(index);
                for edge in self.regions[index]
                    .boundaries
                    .iter()
                    .flat_map(|wire| wire.iter())
                {
                    if let Some(neighbors) = edge_to_unknown.get(&edge.id()) {
                        for &neighbor in neighbors {
                            if unseen.remove(&neighbor) {
                                stack.push(neighbor);
                            }
                        }
                    }
                }
            }

            let mut component_edges = HashMap::<EdgeId<C>, usize>::default();
            for &index in &component {
                for edge in self.regions[index]
                    .boundaries
                    .iter()
                    .flat_map(|wire| wire.iter())
                {
                    *component_edges.entry(edge.id()).or_insert(0) += 1;
                }
            }
            let component_boundary = component_edges
                .into_iter()
                .filter_map(|(edge, count)| (count == 1).then_some(edge))
                .collect::<HashSet<_>>();
            let touches_and = component_boundary
                .iter()
                .any(|edge| and_boundary.contains(edge));
            let touches_or = component_boundary
                .iter()
                .any(|edge| or_boundary.contains(edge));
            let status = match (touches_and, touches_or) {
                (true, false) => ShapesOpStatus::And,
                (false, true) => ShapesOpStatus::Or,
                _ => continue,
            };
            for index in component {
                if let Some(current) = self.status.get_mut(index) {
                    *current = status;
                }
            }
        }
    }
}

#[cfg(test)]
mod materialization_tests {
    use super::*;

    #[test]
    fn arrangement_surface_snapshots_are_shared_but_materialized_faces_are_independent()
    -> Result<(), Box<dyn std::error::Error>> {
        let a = Vertex::new(());
        let b = Vertex::new(());
        let wire = Wire::from(vec![
            Edge::new_unchecked(&a, &b, ()),
            Edge::new_unchecked(&b, &a, ()),
        ]);
        let region = BooleanRegion::new(vec![wire], vec![1, 2, 3], true, 0, 0);
        let sibling = region.with_boundaries(region.absolute_boundaries().clone());
        assert!(std::ptr::eq(region.surface(), sibling.surface()));
        let face = sibling.try_face().ok_or("valid sibling")?;
        face.set_surface(vec![4, 5, 6]);
        assert_eq!(region.surface(), &[1, 2, 3]);
        assert_eq!(sibling.surface(), &[1, 2, 3]);
        assert_eq!(face.surface(), [4, 5, 6]);
        Ok(())
    }

    #[test]
    fn retrace_normalization_borrows_regular_wires_and_discards_exact_cancellation()
    -> Result<(), Box<dyn std::error::Error>> {
        let a = Vertex::new(());
        let b = Vertex::new(());
        let edge = Edge::new_unchecked(&a, &b, ());
        let regular = [Wire::from(vec![
            edge.clone(),
            Edge::new_unchecked(&b, &a, ()),
        ])];
        let normal = cancel_retraced_edge_uses(&regular).ok_or("valid wire")?;
        assert!(matches!(normal, Cow::Borrowed(wires) if std::ptr::eq(wires, regular.as_slice())));
        let retraced = [Wire::from(vec![edge.clone(), edge.inverse()])];
        assert!(
            matches!(cancel_retraced_edge_uses(&retraced), Some(Cow::Owned(wires)) if wires.is_empty())
        );
        Ok(())
    }

    #[test]
    fn pinched_region_repair_does_not_copy_geometry_until_face_ownership()
    -> Result<(), Box<dyn std::error::Error>> {
        use std::sync::atomic::{AtomicUsize, Ordering};

        struct CloneProbe<'a>(&'a AtomicUsize);
        impl Clone for CloneProbe<'_> {
            fn clone(&self) -> Self {
                self.0.fetch_add(1, Ordering::Relaxed);
                Self(self.0)
            }
        }
        let vertex_copies = AtomicUsize::new(0);
        let edge_copies = AtomicUsize::new(0);
        let surface_copies = AtomicUsize::new(0);
        let vertices = [0, 1, 2, 3, 4].map(|_| Vertex::new(CloneProbe(&vertex_copies)));
        let edge = |from: usize, to: usize| {
            Edge::new_unchecked(&vertices[from], &vertices[to], CloneProbe(&edge_copies))
        };
        let valid_edges = [edge(3, 4), edge(4, 3)];
        let pinched_edges = [edge(0, 1), edge(1, 0), edge(0, 2), edge(2, 0)];
        let expected_ids = valid_edges
            .iter()
            .chain(&pinched_edges)
            .map(Edge::id)
            .collect::<HashSet<_>>();
        let regions = [
            BooleanRegion::new(
                vec![valid_edges.into_iter().collect()],
                CloneProbe(&surface_copies),
                true,
                0,
                0,
            ),
            BooleanRegion::new(
                vec![pinched_edges.into_iter().collect()],
                CloneProbe(&surface_copies),
                false,
                1,
                1,
            ),
        ];
        assert!(regions[0].is_materializable());
        assert!(!regions[1].is_materializable());
        let shell = materialize_regions(&regions).ok_or("pinched digons can be repaired")?;
        assert_eq!(shell.len(), 3);
        assert_eq!(shell.iter().filter(|face| !face.orientation()).count(), 2);
        let actual_ids = shell
            .iter()
            .flat_map(Face::edge_iter)
            .map(|edge| edge.id())
            .collect::<HashSet<_>>();
        assert_eq!(actual_ids, expected_ids);
        assert_eq!(vertex_copies.load(Ordering::Relaxed), 0);
        assert_eq!(edge_copies.load(Ordering::Relaxed), 0);
        assert_eq!(surface_copies.load(Ordering::Relaxed), shell.len());
        Ok(())
    }

    #[test]
    fn distinct_edge_digon_is_not_treated_as_retrace() {
        let front = Vertex::new(());
        let back = Vertex::new(());
        let edge0 = Edge::new_unchecked(&front, &back, ());
        let edge1 = Edge::new_unchecked(&back, &front, ());
        let region = BooleanRegion::new(vec![Wire::from(vec![edge0, edge1])], (), true, 0, 0);

        let materialized = materialize_regions(&[region]);
        assert!(materialized.is_some());
        let shell = materialized.unwrap_or_default();
        assert_eq!(shell.len(), 1);
        assert_eq!(shell[0].absolute_boundaries()[0].len(), 2);
    }
}
