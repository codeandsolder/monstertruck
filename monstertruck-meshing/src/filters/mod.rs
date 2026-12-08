use crate::{
    Adjacency, BoundingBox, ElementWise, EuclideanSpace, Faces, InnerSpace, Matrix3, MetricSpace,
    Point3, PolygonMesh, SquareMatrix, StandardAttributes, StandardVertex, Tolerance, Vector2,
    Vector3, Vertex, Zero, face_normal, nonpositive_tolerance, polygon_mesh,
};
use polygon_mesh::PolygonMeshEditor;

mod normal_filters;
mod optimizing;
mod structuring;
mod subdivision;

pub use normal_filters::NormalFilters;
pub use optimizing::OptimizingFilter;
pub use structuring::StructuringFilter;
pub use subdivision::Subdivision;
