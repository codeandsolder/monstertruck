//! Polygon mesh data structures and algorithms.
//!
//! # Examples
//!
//! ```
//! use monstertruck_mesh::*;
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//!
//! let positions = vec![
//!     Point3::new(0.0, 0.0, 0.0),
//!     Point3::new(1.0, 0.0, 0.0),
//!     Point3::new(0.0, 1.0, 0.0),
//! ];
//! let faces = Faces::from_iter(&[[0, 1, 2]]);
//! let mesh = PolygonMesh::new(
//!     StandardAttributes { positions, ..Default::default() },
//!     faces,
//! ).expect("mesh is valid");
//!
//! assert_eq!(mesh.positions().len(), 3);
//! assert_eq!(mesh.tri_faces().len(), 1);
//! # Ok(())
//! # }
//! ```

#![cfg_attr(not(debug_assertions), deny(warnings))]
#![deny(clippy::all, rust_2018_idioms)]

use array_macro::array;
use serde::{Deserialize, Serialize};

/// re-export `monstertruck_core`.
pub mod base {
    pub use monstertruck_core::{
        assert_near, assert_near2, bounding_box::BoundingBox, cgmath64::*, hash, hash::HashGen,
        prop_assert_near, prop_assert_near2, tolerance::*,
    };
    pub use monstertruck_traits::*;
}
pub use base::*;

/// Attribution container for polygon mesh
pub trait Attributes<V> {
    /// attribution
    type Output;
    /// get attribution corresponding to vertex
    fn get(&self, vertex: V) -> Option<Self::Output>;
    /// Whether the vertex references existing attributes, without retrieving them.
    fn has_vertex(&self, vertex: V) -> bool;
}

/// transform attributions
pub trait TransformedAttributes: Clone {
    /// transform by `trans`.
    fn transform_by(&mut self, trans: Matrix4);
    /// transformed attributions by `trans`.
    #[must_use = "This operation returns a new transformed value; it does not replace the original."]
    fn transformed(&self, trans: Matrix4) -> Self;
}

/// standard attributions
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StandardAttributes {
    /// positions
    pub positions: Vec<Point3>,
    /// texture uv coordinates
    pub uv_coords: Vec<Vector2>,
    /// normals at vertices
    pub normals: Vec<Vector3>,
}

/// standard attribution
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct StandardAttribute {
    /// position
    pub position: Point3,
    /// texture uv coordinate
    pub uv_coord: Option<Vector2>,
    /// normal at vertex
    pub normal: Option<Vector3>,
}

/// Index vertex of a face of the polygon mesh
#[derive(Clone, Copy, Hash, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct StandardVertex {
    /// index of vertex's position
    pub pos: usize,
    /// index of vertex's texture coordinate
    pub uv: Option<usize>,
    /// index of vertex's normal
    pub nor: Option<usize>,
}

/// Faces of polygon mesh
///
/// To optimize for the case where the polygon mesh consists only triangles and quadrangle,
/// there are vectors which consist by each triangles and quadrilaterals, internally.
#[expect(
    clippy::struct_field_names,
    reason = "field names are part of the serialized Faces representation and match the public accessors"
)]
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct Faces<V = StandardVertex> {
    tri_faces: Vec<[V; 3]>,
    quad_faces: Vec<[V; 4]>,
    other_faces: Vec<Vec<V>>,
}

impl<'de, V: Deserialize<'de>> Deserialize<'de> for Faces<V> {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where D: serde::Deserializer<'de> {
        #[derive(Deserialize)]
        #[serde(rename = "Faces")]
        struct FacesRepr<V> {
            #[serde(rename = "tri_faces")]
            triangles: Vec<[V; 3]>,
            #[serde(rename = "quad_faces")]
            quads: Vec<[V; 4]>,
            #[serde(rename = "other_faces")]
            other: Vec<Vec<V>>,
        }

        let FacesRepr {
            triangles: mut tri_faces,
            quads: mut quad_faces,
            other: other_faces,
        } = FacesRepr::deserialize(deserializer)?;
        let mut ngons = Vec::with_capacity(other_faces.len());
        for face in other_faces {
            match face.len() {
                0..=2 => {
                    return Err(serde::de::Error::custom(format!(
                        "faces must contain at least 3 vertices, got {}",
                        face.len()
                    )));
                }
                3 => tri_faces.push(face.try_into().map_err(|_| {
                    serde::de::Error::custom("three-vertex face had an inconsistent length")
                })?),
                4 => quad_faces.push(face.try_into().map_err(|_| {
                    serde::de::Error::custom("four-vertex face had an inconsistent length")
                })?),
                _ => ngons.push(face),
            }
        }
        Ok(Self {
            tri_faces,
            quad_faces,
            other_faces: ngons,
        })
    }
}

/// Polygon mesh
///
/// The polygon data is held in a method compliant with wavefront obj.
/// Position, uv (texture) coordinates, and normal vectors are held in separate arrays,
/// and each face vertex accesses those values by an indices triple.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct PolygonMesh<V = StandardVertex, A = StandardAttributes> {
    attributes: A,
    faces: Faces<V>,
}

/// structured quadrangle mesh
#[derive(Clone, Debug, Serialize)]
pub struct StructuredMesh {
    positions: Vec<Vec<Point3>>,
    uv_division: Option<(Vec<f64>, Vec<f64>)>,
    normals: Option<Vec<Vec<Vector3>>>,
}

/// polyline curve
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PolylineCurve<P>(pub Vec<P>);

impl<S> ParameterBoundary2D<S> for PolylineCurve<Point3> {}

impl<P: monstertruck_core::DeterministicContentHash> monstertruck_core::DeterministicContentHash
    for PolylineCurve<P>
{
    fn content_hash<H: std::hash::Hasher>(&self, state: &mut H) { self.0.content_hash(state); }
}

mod attribute_update;
mod attributes;
/// Defines errors
pub mod errors;
mod expand;
pub use expand::TriangleBuffers;
/// Defines triangle
pub mod faces;
mod meshing_shape;
mod normal_update;
pub use normal_update::NormalUpdate;
/// wavefront obj I/O
pub mod obj;
/// Defines [`PolygonMeshEditor`](./polygon_mesh/struct.PolygonMeshEditor.html).
pub mod polygon_mesh;
/// Defines generalized polyline curve.
pub mod polyline_curve;
/// STL I/O
pub mod stl;
mod structured_mesh;
