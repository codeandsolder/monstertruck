//! Query existing boundary vertices when splitting CDT constraints.
//! Both authored trim insertion and interior grid insertion use the same
//! immutable snapshot and exact narrow-phase predicate.

use super::{Cdt, FixedVertexHandle, InnerSpace, MetricSpace, Origin, Point2, Triangulation};
use crate::spatial_hierarchy::{Bounds, SpatialHierarchy};
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use std::iter;

fn boundary_segment_parameter(point: Point2, front: Point2, back: Point2) -> Option<f64> {
    let segment = back - front;
    let denom = segment.dot(segment);
    if denom.so_small() {
        None
    } else {
        let offset = point - front;
        let parameter = offset.dot(segment) / denom;
        let projected = front + segment * parameter;
        (parameter > 0.0
            && parameter < 1.0
            && projected.distance(point) <= DEFAULT_NUMERICAL_TOLERANCES.parameter_projection)
            .then_some(parameter)
    }
}

type Vertex = (FixedVertexHandle, Point2);

pub(in crate::tessellation::triangulation) struct ConstraintVertices {
    vertices: Vec<Vertex>,
    hierarchy: SpatialHierarchy<2>,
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
        }
    }

    /// Retain the original projected-distance test, querying only leaves
    /// overlapping the segment's tolerance-expanded bounding box.
    pub(in crate::tessellation::triangulation) fn chain(
        &self,
        front: Vertex,
        back: Vertex,
    ) -> Vec<FixedVertexHandle> {
        let bounds = Bounds::from_points([[front.1.x, front.1.y], [back.1.x, back.1.y]]);
        let overlaps = |candidate: Bounds<2>| {
            (0..2).all(|axis| {
                // A projected point lies between the endpoints, up to
                // arithmetic roundoff, and is within the existing UV slack.
                let roundoff =
                    8.0 * f64::EPSILON * bounds.low[axis].abs().max(bounds.high[axis].abs());
                let slack = DEFAULT_NUMERICAL_TOLERANCES.parameter_projection + roundoff;
                candidate.low[axis] <= bounds.high[axis] + slack
                    && candidate.high[axis] >= bounds.low[axis] - slack
            })
        };
        let mut chain = Vec::new();
        self.hierarchy.all_matching(overlaps, |range| {
            chain.extend(self.vertices[range].iter().filter_map(|&(handle, point)| {
                if handle == front.0 || handle == back.0 {
                    None
                } else {
                    boundary_segment_parameter(point, front.1, back.1)
                        .map(|parameter| (parameter, handle))
                }
            }));
            true
        });
        // Preserve the original handle order for equal projections even when
        // spatial partitioning changes traversal order.
        chain.sort_unstable_by(|lhs, rhs| {
            lhs.0
                .total_cmp(&rhs.0)
                .then_with(|| lhs.1.index().cmp(&rhs.1.index()))
        });
        iter::once(front.0)
            .chain(chain.into_iter().map(|(_, handle)| handle))
            .chain(iter::once(back.0))
            .collect()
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
        let vertices = ConstraintVertices::new(&triangulation);
        let start = (front, Point2::new(1.0, 2.0));
        let end = (back, Point2::new(11.0, 2.0));
        assert_eq!(
            vertices.chain(start, end),
            [front, early, middle, near, back]
        );
        assert_eq!(
            vertices.chain(end, start),
            [back, near, middle, early, front]
        );
        Ok(())
    }
}
