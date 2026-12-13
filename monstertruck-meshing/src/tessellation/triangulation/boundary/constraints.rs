//! Query existing boundary vertices when splitting CDT constraints.
//! Both authored trim insertion and interior grid insertion use the same
//! immutable snapshot and exact narrow-phase predicate.

use super::{Cdt, FixedVertexHandle, InnerSpace, MetricSpace, Origin, Point2, Triangulation};
use crate::spatial_hierarchy::{Bounds, SpatialHierarchy};
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use std::iter;

type Vertex = (FixedVertexHandle, Point2);

pub(in crate::tessellation::triangulation) struct ConstraintVertices {
    vertices: Vec<Vertex>,
    hierarchy: SpatialHierarchy<2>,
    intermediate: Vec<(f64, FixedVertexHandle)>,
}

impl ConstraintVertices {
    pub(in crate::tessellation::triangulation) fn new(triangulation: &Cdt) -> Self {
        let mut vertices = triangulation
            .vertices()
            .map(|vertex| {
                let point = vertex.position();
                (vertex.fix(), Point2::new(point.x, point.y))
            })
            .collect::<Vec<_>>();
        let hierarchy = SpatialHierarchy::new(&mut vertices, |(_, point)| {
            Bounds::from_points([[point.x, point.y]])
        });
        Self {
            vertices,
            hierarchy,
            intermediate: Vec::new(),
        }
    }

    /// Reuse the intermediate-vertex buffer for each segment. Only the exact
    /// narrow-phase test admits vertices; bounds are a conservative broad phase.
    pub(in crate::tessellation::triangulation) fn chain(
        &mut self,
        front: Vertex,
        back: Vertex,
    ) -> impl Iterator<Item = FixedVertexHandle> + '_ {
        self.intermediate.clear();
        let segment = back.1 - front.1;
        let denom = segment.dot(segment);
        if !denom.so_small() {
            let bounds = Bounds::from_points([[front.1.x, front.1.y], [back.1.x, back.1.y]]);
            let slack: [f64; 2] = std::array::from_fn(|axis| {
                DEFAULT_NUMERICAL_TOLERANCES.parameter_projection
                    + 8.0 * f64::EPSILON * bounds.low[axis].abs().max(bounds.high[axis].abs())
            });
            let overlaps = |candidate: Bounds<2>| {
                (0..2).all(|axis| {
                    candidate.low[axis] <= bounds.high[axis] + slack[axis]
                        && candidate.high[axis] >= bounds.low[axis] - slack[axis]
                })
            };
            self.hierarchy.all_matching(overlaps, |range| {
                self.intermediate
                    .extend(self.vertices[range].iter().filter_map(|&(handle, point)| {
                        if handle == front.0 || handle == back.0 {
                            return None;
                        }
                        let parameter = (point - front.1).dot(segment) / denom;
                        if !(parameter > 0.0 && parameter < 1.0) {
                            return None;
                        }
                        let projected = front.1 + segment * parameter;
                        (projected.distance(point)
                            <= DEFAULT_NUMERICAL_TOLERANCES.parameter_projection)
                            .then_some((parameter, handle))
                    }));
                true
            });
            self.intermediate.sort_unstable_by(|lhs, rhs| {
                lhs.0
                    .total_cmp(&rhs.0)
                    .then_with(|| lhs.1.index().cmp(&rhs.1.index()))
            });
        }
        iter::once(front.0)
            .chain(self.intermediate.iter().map(|&(_, handle)| handle))
            .chain(iter::once(back.0))
    }
}

#[cfg(test)]
mod tests {
    use super::super::SPoint2;
    use super::*;

    #[test]
    fn splits_only_at_intermediate_vertices_within_projection_slack() -> anyhow::Result<()> {
        let mut triangulation = Cdt::new();
        let mut insert = |x, y| triangulation.insert(SPoint2::new(x, y));
        let front = insert(1.0, 2.0)?;
        let back = insert(11.0, 2.0)?;
        let middle = insert(6.0, 2.0)?;
        let near = insert(8.0, 2.0 + 0.5e-9)?;
        let early = insert(3.0, 2.0)?;
        insert(7.0, 2.0 + 2.0e-9)?;
        insert(0.0, 2.0)?;
        insert(12.0, 2.0)?;
        for i in 0..64 {
            insert(f64::from(i), 5.0 + f64::from(i % 3))?;
        }
        let mut vertices = ConstraintVertices::new(&triangulation);
        let start = (front, Point2::new(1.0, 2.0));
        let end = (back, Point2::new(11.0, 2.0));
        assert_eq!(
            vertices.chain(start, end).collect::<Vec<_>>(),
            [front, early, middle, near, back]
        );
        assert_eq!(
            vertices.chain(end, start).collect::<Vec<_>>(),
            [back, near, middle, early, front]
        );
        // A shorter subsequent query must not retain prior intermediate vertices.
        assert_eq!(
            vertices
                .chain(start, (early, Point2::new(3.0, 2.0)))
                .collect::<Vec<_>>(),
            [front, early]
        );
        Ok(())
    }
}
