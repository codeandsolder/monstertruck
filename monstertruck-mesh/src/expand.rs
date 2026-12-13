use crate::{Attributes, Faces, PolygonMesh, StandardAttribute, errors};
use rustc_hash::FxHashMap;
use std::collections::hash_map::Entry;
use std::fmt::Debug;
use std::hash::Hash;

impl<V: Copy + Hash + Debug + Eq, A: Attributes<V>> PolygonMesh<V, A> {
    /// Contract attributes and expand polygon.
    ///
    /// # Examples
    /// ```
    /// use monstertruck_mesh::*;
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// let polygon = PolygonMesh::new(
    ///     StandardAttributes {
    ///         positions: vec![
    ///             Point3::new(0.0, 0.0, 0.0),
    ///             Point3::new(1.0, 0.0, 0.0),
    ///             Point3::new(0.0, 1.0, 0.0),
    ///             Point3::new(1.0, 1.0, 0.0),
    ///         ],
    ///         normals: vec![
    ///             Vector3::new(0.0, 0.0, 1.0),
    ///             Vector3::new(0.0, 0.0, -1.0),
    ///         ],
    ///         ..Default::default()
    ///     },
    ///     Faces::from_iter(&[
    ///         &[(0, None, Some(0)), (1, None, Some(0)), (2, None, Some(0))],
    ///         &[(3, None, Some(1)), (1, None, Some(1)), (2, None, Some(1))],
    ///     ])
    /// )?;
    /// let expands = polygon
    ///     .expands(|attr| (attr.position, attr.normal.unwrap()))?;
    /// assert_eq!(
    ///     expands,
    ///     PolygonMesh::<usize, Vec<(Point3, Vector3)>>::new(
    ///         vec![
    ///            (Point3::new(0.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0)),
    ///            (Point3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0)),
    ///            (Point3::new(0.0, 1.0, 0.0), Vector3::new(0.0, 0.0, 1.0)),
    ///            (Point3::new(1.0, 1.0, 0.0), Vector3::new(0.0, 0.0, -1.0)),
    ///            (Point3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, -1.0)),
    ///            (Point3::new(0.0, 1.0, 0.0), Vector3::new(0.0, 0.0, -1.0)),
    ///         ],
    ///         Faces::from_iter(&[[0, 1, 2], [3, 4, 5]]),
    ///     )?
    /// );
    /// # Ok(())
    /// # }
    /// ```
    /// # Errors
    /// Returns an out-of-range error if a face references an attribute that is not present.
    pub fn expands<T: Copy>(
        &self,
        contraction: impl Fn(A::Output) -> T,
    ) -> Result<PolygonMesh<usize, Vec<T>>, errors::Error<V>> {
        let mut attributes = Vec::<T>::new();
        let mut vertex_map = FxHashMap::<V, usize>::default();
        let mut faces = Faces::<usize>::default();
        let mut index = |vertex| {
            expand_vertex(
                vertex,
                &self.attributes,
                &mut attributes,
                &mut vertex_map,
                &contraction,
            )
        };
        for face in self.face_iter() {
            match *face {
                [a, b, c] => faces.tri_faces.push([index(a)?, index(b)?, index(c)?]),
                [a, b, c, d] => faces
                    .quad_faces
                    .push([index(a)?, index(b)?, index(c)?, index(d)?]),
                _ if face.len() >= 5 => faces.other_faces.push(
                    face.iter()
                        .copied()
                        .map(&mut index)
                        .collect::<Result<Vec<_>, _>>()?,
                ),
                _ => {
                    for &vertex in face {
                        index(vertex)?;
                    }
                }
            }
        }
        Ok(PolygonMesh::new_unchecked(attributes, faces))
    }
}

fn expand_vertex<V, A, T, I>(
    vertex: V,
    source: &A,
    vertices: &mut Vec<T>,
    map: &mut FxHashMap<V, I>,
    contraction: &impl Fn(A::Output) -> T,
) -> Result<I, errors::Error<V>>
where
    V: Copy + Hash + Eq + Debug,
    A: Attributes<V>,
    I: Copy + TryFrom<usize>,
{
    match map.entry(vertex) {
        Entry::Occupied(entry) => Ok(*entry.get()),
        Entry::Vacant(entry) => {
            let attribute = source
                .get(vertex)
                .ok_or(errors::Error::OutOfRange(vertex))?;
            let index = I::try_from(vertices.len())
                .map_err(|_| errors::Error::ExpandedIndexTooLarge(vertices.len()))?;
            vertices.push(contraction(attribute));
            entry.insert(index);
            Ok(index)
        }
    }
}

/// Interleaved GPU vertex attributes and triangle indices.
///
/// Each vertex contains position (3), UV (2), and normal (3) in this order.
/// Distinct original position/UV/normal index tuples remain distinct vertices.
#[derive(Debug, Default)]
pub struct TriangleBuffers {
    /// Final packed vertex data; absent UVs and normals are represented by zero.
    pub vertices: Vec<[f32; 8]>,
    /// Triangle-fan indices in the original face traversal and winding order.
    pub indices: Vec<u32>,
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "the GPU vertex format deliberately narrows geometry to f32"
)]
fn pack_attribute(attribute: StandardAttribute) -> [f32; 8] {
    let position = attribute.position;
    let uv = attribute.uv_coord;
    let normal = attribute.normal;
    [
        position.x as f32,
        position.y as f32,
        position.z as f32,
        uv.map_or(0.0, |v| v.x as f32),
        uv.map_or(0.0, |v| v.y as f32),
        normal.map_or(0.0, |v| v.x as f32),
        normal.map_or(0.0, |v| v.y as f32),
        normal.map_or(0.0, |v| v.z as f32),
    ]
}

impl PolygonMesh {
    /// Pack directly into the rendering vertex and index buffers.
    ///
    /// Each source corner is remapped once; polygon fans are emitted directly,
    /// without constructing a temporary expanded mesh or per-face index vectors.
    ///
    /// # Errors
    /// Returns an error for invalid source references or an index outside the
    /// u32 GPU index range.
    pub fn triangle_buffers(&self) -> Result<TriangleBuffers, errors::Error> {
        let mut vertices = Vec::new();
        let mut map = FxHashMap::<_, u32>::default();
        let mut indices = Vec::with_capacity(self.faces.triangle_iter().len() * 3);
        for face in self.face_iter() {
            let mut corners = face.iter().copied().map(|vertex| {
                expand_vertex(
                    vertex,
                    &self.attributes,
                    &mut vertices,
                    &mut map,
                    &pack_attribute,
                )
            });
            let Some(first) = corners.next().transpose()? else {
                continue;
            };
            let Some(mut previous) = corners.next().transpose()? else {
                continue;
            };
            for corner in corners {
                let current = corner?;
                indices.extend([first, previous, current]);
                previous = current;
            }
        }
        Ok(TriangleBuffers { vertices, indices })
    }
}

#[cfg(test)]
mod totality_tests {
    use super::*;
    use crate::{Point3, StandardAttributes, StandardVertex};

    #[test]
    fn packed_triangles_keep_seams_attributes_and_fan_winding() -> Result<(), errors::Error> {
        use crate::{Vector2, Vector3};
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions: (0..5)
                    .map(|x| Point3::new(f64::from(x), 2.0, 3.0))
                    .collect(),
                uv_coords: vec![Vector2::new(0.5, 0.25)],
                normals: vec![Vector3::unit_z(), -Vector3::unit_z()],
            },
            Faces::from_iter([
                vec![(0, Some(0), Some(0)), (1, None, None), (2, None, Some(0))],
                vec![
                    (0, None, Some(1)),
                    (2, None, Some(0)),
                    (3, None, None),
                    (4, None, None),
                ],
                vec![
                    (4, None, None),
                    (3, None, None),
                    (2, None, Some(0)),
                    (1, None, None),
                    (0, Some(0), Some(0)),
                ],
            ]),
        )?;
        let packed = mesh.triangle_buffers()?;
        assert_eq!(
            packed.vertices,
            [
                [0., 2., 3., 0.5, 0.25, 0., 0., 1.],
                [1., 2., 3., 0., 0., 0., 0., 0.],
                [2., 2., 3., 0., 0., 0., 0., 1.],
                [0., 2., 3., 0., 0., 0., 0., -1.],
                [3., 2., 3., 0., 0., 0., 0., 0.],
                [4., 2., 3., 0., 0., 0., 0., 0.],
            ]
        );
        assert_eq!(
            packed.indices,
            [0, 1, 2, 3, 2, 4, 3, 4, 5, 5, 4, 2, 5, 2, 1, 5, 1, 0]
        );
        let empty = PolygonMesh::default().triangle_buffers()?;
        assert_eq!(empty.vertices, Vec::<[f32; 8]>::new());
        assert_eq!(empty.indices, Vec::<u32>::new());
        Ok(())
    }

    #[test]
    fn expansion_reports_invalid_source_indices() {
        let mesh = PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: vec![Point3::new(0.0, 0.0, 0.0)],
                ..Default::default()
            },
            Faces::from_iter([[
                StandardVertex::from(0usize),
                StandardVertex::from(1usize),
                StandardVertex::from(0usize),
            ]]),
        );
        let result = mesh.expands(|attribute| attribute);
        assert!(matches!(result, Err(errors::Error::OutOfRange(vertex)) if vertex.pos == 1));
        assert!(
            matches!(mesh.triangle_buffers(), Err(errors::Error::OutOfRange(vertex)) if vertex.pos == 1)
        );
    }
}
