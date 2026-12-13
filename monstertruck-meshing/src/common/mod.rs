use crate::{EuclideanSpace, Faces, InnerSpace, Point3, Vector3, Vertex, Zero};

// The closest point on a zero-length segment is its sole endpoint. Dividing
// by the squared length would otherwise produce NaN for collapsed mesh edges.
#[cfg(any(feature = "analyzers", feature = "tessellation"))]
pub fn point_segment_distance2(point: Point3, front: Point3, back: Point3) -> f64 {
    monstertruck_core::point_segment_distance_squared(point, front, back)
}

mod adjacency;
mod face_normal;
pub use adjacency::Adjacency;
pub use face_normal::face_normal;
