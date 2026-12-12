use crate::errors::Error;
use crate::{
    Attributes, BoundingBox, Deserialize, Faces, Invertible, Matrix4, Point3, PolygonMesh,
    StandardAttributes, StandardVertex, Transformed, TransformedAttributes, Vector2, Vector3,
};
use std::fmt::Debug;

impl<V: Copy + Debug, A: Attributes<V>> PolygonMesh<V, A> {
    /// Complete checked constructor.
    /// # Errors
    /// Returns [`Error::OutOfRange`] if an attribute index is out of range.
    ///
    /// [`Error::OutOfRange`]: ./errors/enum.Error.html#variant.OutOfRange
    ///
    /// # Remarks
    /// This method does not check whether the normal is normalized or not.
    pub fn new(attributes: A, faces: Faces<V>) -> Result<Self, Error<V>> {
        faces
            .is_compatible(&attributes)
            .map(|()| Self::new_unchecked(attributes, faces))
    }

    /// constructor without boundary check
    #[inline]
    pub const fn new_unchecked(attributes: A, faces: Faces<V>) -> Self {
        Self { attributes, faces }
    }

    /// Returns attributes
    #[inline]
    pub const fn attributes(&self) -> &A { &self.attributes }

    /// Returns the faces of the polygon.
    #[inline]
    pub const fn faces(&self) -> &Faces<V> { &self.faces }

    /// Returns the vector of all triangles of the polygon.
    #[inline]
    pub const fn tri_faces(&self) -> &[[V; 3]] { self.faces.tri_faces.as_slice() }

    /// Returns the vector of all quadrangles.
    #[inline]
    pub const fn quad_faces(&self) -> &[[V; 4]] { self.faces.quad_faces.as_slice() }

    /// Returns the vector of n-gons (n > 4).
    #[inline]
    pub const fn other_faces(&self) -> &[Vec<V>] { self.faces.other_faces.as_slice() }

    /// Returns the iterator of the slice.
    ///
    /// By the internal optimization, this iterator does not runs in the simple order
    /// in which they are registered, but runs order: triangle, square, and the others.
    /// cf: [`Faces::face_iter`](./struct.Faces.html#method.face_iter)
    #[inline]
    pub fn face_iter(&self) -> impl Iterator<Item = &[V]> { self.faces.face_iter() }

    /// Returns the iterator of the slice.
    ///
    /// By the internal optimization, this iterator does not runs in the simple order
    /// in which they are registered, but runs order: triangle, square, and the others.
    /// cf: [`Faces::face_iter`](./struct.Faces.html#method.face_iter)
    #[inline]
    pub fn face_iter_mut(&mut self) -> impl Iterator<Item = &mut [V]> { self.faces.face_iter_mut() }
    /// Replaces the face collection after validating it against the current attributes.
    ///
    /// # Errors
    /// Returns an out-of-range error without changing the mesh if a face is invalid.
    pub fn replace_faces(&mut self, faces: Faces<V>) -> Result<(), Error<V>> {
        faces.is_compatible(&self.attributes)?;
        self.faces = faces;
        Ok(())
    }

    /// Reverses selected faces after validating all existing attribute references.
    ///
    /// # Errors
    /// Returns an out-of-range error without changing the mesh if a reference is invalid.
    pub fn reverse_faces_where(
        &mut self,
        mut reverse: impl FnMut(&A, &[V]) -> bool,
    ) -> Result<(), Error<V>> {
        self.faces.is_compatible(&self.attributes)?;
        for face in self.faces.face_iter_mut() {
            if reverse(&self.attributes, face) {
                face.reverse();
            }
        }
        Ok(())
    }

    /// Creates an editor that performs boundary checking on dropped.
    #[inline]
    pub fn editor(&mut self) -> PolygonMeshEditor<'_, V, A>
    where A: Clone {
        let backup = Some((self.attributes.clone(), self.faces.clone()));
        PolygonMeshEditor {
            attributes: &mut self.attributes,
            faces: &mut self.faces,
            backup,
            bound_check: true,
        }
    }
    /// Creates an editor that does NOT perform boundary checking on dropped.
    #[inline]
    pub const fn uncheck_editor(&mut self) -> PolygonMeshEditor<'_, V, A> {
        PolygonMeshEditor {
            attributes: &mut self.attributes,
            faces: &mut self.faces,
            backup: None,
            bound_check: false,
        }
    }
}

impl PolygonMesh {
    /// Returns a polygon mesh merged `self` and `mesh`.
    pub fn merge(&mut self, mut mesh: Self) {
        if self.attributes.positions.is_empty()
            && self.attributes.uv_coords.is_empty()
            && self.attributes.normals.is_empty()
            && self.faces.is_empty()
        {
            *self = mesh;
            return;
        }
        let n_pos = self.positions().len();
        let n_uv = self.uv_coords().len();
        let n_nor = self.normals().len();
        for face in mesh.faces.face_iter_mut() {
            for vertex in face {
                vertex.pos += n_pos;
                vertex.uv = vertex.uv.map(|uv| uv + n_uv);
                vertex.nor = vertex.nor.map(|nor| nor + n_nor);
            }
        }
        self.attributes.positions.extend(mesh.attributes.positions);
        self.attributes.uv_coords.extend(mesh.attributes.uv_coords);
        self.attributes.normals.extend(mesh.attributes.normals);
        self.faces.naive_concat(mesh.faces);
    }
    /// Appends a borrowed mesh, applying its topological orientation.
    ///
    /// A reversed orientation reverses each face and negates its normals.
    /// Attribute indices are offset directly into the destination.
    pub fn append_oriented(&mut self, mesh: &Self, forward: bool) {
        let n_pos = self.positions().len();
        let n_uv = self.uv_coords().len();
        let n_nor = self.normals().len();
        let offset = |mut vertex: StandardVertex| {
            vertex.pos += n_pos;
            vertex.uv = vertex.uv.map(|uv| uv + n_uv);
            vertex.nor = vertex.nor.map(|nor| nor + n_nor);
            vertex
        };
        self.attributes
            .positions
            .extend_from_slice(mesh.positions());
        self.attributes
            .uv_coords
            .extend_from_slice(mesh.uv_coords());
        self.attributes.normals.extend(
            mesh.normals()
                .iter()
                .map(|&normal| if forward { normal } else { -normal }),
        );
        self.faces
            .tri_faces
            .extend(mesh.tri_faces().iter().map(|face| {
                let mut face = face.map(offset);
                if !forward {
                    face.reverse();
                }
                face
            }));
        self.faces
            .quad_faces
            .extend(mesh.quad_faces().iter().map(|face| {
                let mut face = face.map(offset);
                if !forward {
                    face.reverse();
                }
                face
            }));
        self.faces
            .other_faces
            .extend(mesh.other_faces().iter().map(|face| {
                let mut face = face.iter().copied().map(offset).collect::<Vec<_>>();
                if !forward {
                    face.reverse();
                }
                face
            }));
    }

    /// Creates the bounding box of the polygon mesh.
    #[inline]
    #[must_use = "The constructed bounding box of the polygon mesh is returned rather than stored."]
    pub fn bounding_box(&self) -> BoundingBox<Point3> { self.positions().iter().collect() }
    /// Returns a polygon mesh with only positions information.
    #[inline]
    #[must_use = "The converted representation is returned; ignoring it discards the conversion."]
    pub fn to_positions_mesh(&self) -> PolygonMesh<usize, Vec<Point3>> {
        let faces = self.faces();
        let tri_faces = faces
            .tri_faces()
            .iter()
            .map(|face| [face[0].pos, face[1].pos, face[2].pos])
            .collect::<Vec<_>>();
        let quad_faces = faces
            .quad_faces()
            .iter()
            .map(|face| [face[0].pos, face[1].pos, face[2].pos, face[3].pos])
            .collect::<Vec<_>>();
        let other_faces = faces
            .other_faces()
            .iter()
            .map(|face| face.iter().map(|x| x.pos).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        PolygonMesh {
            attributes: self.positions().to_vec(),
            faces: Faces {
                tri_faces,
                quad_faces,
                other_faces,
            },
        }
    }
}

impl Invertible for PolygonMesh {
    #[inline]
    fn invert(&mut self) {
        self.attributes.normals.iter_mut().for_each(|n| *n = -*n);
        self.faces.invert();
    }
    #[inline]
    fn inverse(&self) -> Self {
        Self {
            attributes: StandardAttributes {
                positions: self.attributes.positions.clone(),
                uv_coords: self.attributes.uv_coords.clone(),
                normals: self.attributes.normals.iter().map(|n| -*n).collect(),
            },
            faces: self.faces.inverse(),
        }
    }
}

impl PolygonMesh {
    /// Returns the vector of all positions.
    #[inline]
    #[must_use = "Ignoring this result discards the vector of all positions."]
    pub const fn positions(&self) -> &[Point3] { self.attributes.positions.as_slice() }

    /// Returns the mutable slice of all positions.
    #[inline]
    pub fn positions_mut(&mut self) -> &mut [Point3] { &mut self.attributes.positions }

    /// Adds a position.
    #[inline]
    pub fn push_position(&mut self, position: Point3) { self.attributes.positions.push(position) }

    /// Extend positions by iterator.
    #[inline]
    pub fn extend_positions<I: IntoIterator<Item = Point3>>(&mut self, iter: I) {
        self.attributes.positions.extend(iter);
    }

    /// Returns the vector of all uv (texture) coordinates.
    #[inline]
    #[must_use = "Ignoring this result discards the vector of all uv (texture) coordinates."]
    pub const fn uv_coords(&self) -> &[Vector2] { self.attributes.uv_coords.as_slice() }

    /// Returns the mutable slice of all uv (texture) coordinates.
    #[inline]
    pub fn uv_coords_mut(&mut self) -> &mut [Vector2] { &mut self.attributes.uv_coords }

    /// Adds a uv (texture) coordinate.
    #[inline]
    pub fn push_uv_coord(&mut self, uv_coord: Vector2) { self.attributes.uv_coords.push(uv_coord) }

    /// Extend uv (texture) coordinates by iterator.
    #[inline]
    pub fn extend_uv_coords<I: IntoIterator<Item = Vector2>>(&mut self, iter: I) {
        self.attributes.uv_coords.extend(iter);
    }

    /// Returns the vector of all normals.
    #[inline]
    #[must_use = "Ignoring this result discards the vector of all normals."]
    pub const fn normals(&self) -> &[Vector3] { self.attributes.normals.as_slice() }

    /// Returns the mutable slice of all normals.
    #[inline]
    pub fn normals_mut(&mut self) -> &mut [Vector3] { &mut self.attributes.normals }

    /// Extend normals by iterator
    #[inline]
    pub fn extend_normals<I: IntoIterator<Item = Vector3>>(&mut self, iter: I) {
        self.attributes.normals.extend(iter);
    }
}

impl<V, A: Default> Default for PolygonMesh<V, A> {
    fn default() -> Self {
        Self {
            attributes: A::default(),
            faces: Faces::default(),
        }
    }
}

impl<'de, V, A> Deserialize<'de> for PolygonMesh<V, A>
where
    V: Copy + Debug + Deserialize<'de>,
    A: Attributes<V> + Deserialize<'de>,
{
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where D: serde::Deserializer<'de> {
        #[derive(Deserialize)]
        struct PolygonMesh_<V, A> {
            attributes: A,
            faces: Faces<V>,
        }
        let PolygonMesh_ { attributes, faces } = PolygonMesh_::<V, A>::deserialize(deserializer)?;
        Self::new(attributes, faces).map_err(serde::de::Error::custom)
    }
}

impl<V: Clone, A: TransformedAttributes> Transformed<Matrix4> for PolygonMesh<V, A> {
    #[inline]
    fn transform_by(&mut self, trans: Matrix4) { self.attributes.transform_by(trans); }
    #[inline]
    fn transformed(&self, trans: Matrix4) -> Self {
        Self {
            attributes: self.attributes.transformed(trans),
            faces: self.faces.clone(),
        }
    }
}

/// Editor of polygon mesh
///
/// It has mutable references to all member variables of the polygon mesh as public variables,
/// allowing for destructive changes for optimization.
/// A checked editor validates on drop. Invalid edits are rolled back to the mesh state
/// captured when the editor was created. Use [`PolygonMeshEditor::try_drop`] to observe
/// the validation error explicitly.
///
/// # Examples
/// ```
/// use monstertruck_mesh::*;
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
///
/// let positions = vec![
///     Point3::new(1.0, 0.0, 0.0),
///     Point3::new(0.0, 1.0, 0.0),
///     Point3::new(0.0, 0.0, 1.0),
/// ];
/// let faces = Faces::from_iter(&[[0, 1, 2]]);
/// let mut mesh = PolygonMesh::new(
///     StandardAttributes {
///         positions,
///         ..Default::default()
///     },
///     faces,
/// )?;
///
/// // create editor
/// let editor = mesh.editor();
///
/// // destructive changes
/// editor.attributes.uv_coords.push(Vector2::new(0.0, 0.0));
/// editor.faces.tri_faces_mut()[0][0].uv = Some(0);
/// # Ok(())
/// # }
/// ```
/// ```
/// use monstertruck_mesh::*;
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
///
/// let positions = vec![
///     Point3::new(1.0, 0.0, 0.0),
///     Point3::new(0.0, 1.0, 0.0),
///     Point3::new(0.0, 0.0, 1.0),
/// ];
/// let faces = Faces::from_iter(&[[0, 1, 2]]);
/// let mut mesh = PolygonMesh::new(
///     StandardAttributes {
///         positions,
///         ..Default::default()    
///     },
///     faces,
/// )?;
///
/// // create editor
/// let editor = mesh.editor();
///
/// // destructive changes
/// editor.faces.tri_faces_mut()[0][0].uv = Some(0);
///
/// // The invalid edit is rolled back when the editor is dropped.
/// # Ok(())
/// # }
/// ```
#[derive(Debug)]
pub struct PolygonMeshEditor<'a, V: Copy + Debug, A: Attributes<V>> {
    /// attributions
    pub attributes: &'a mut A,
    /// mutable reference to the faces of the polygon mesh
    pub faces: &'a mut Faces<V>,
    backup: Option<(A, Faces<V>)>,
    bound_check: bool,
}

impl<V: Copy + Debug, A: Attributes<V>> PolygonMeshEditor<'_, V, A> {
    #[inline]
    fn is_compatible(&self) -> Result<(), Error<V>> { self.faces.is_compatible(&*self.attributes) }

    fn rollback(&mut self) {
        if let Some((attributes, faces)) = self.backup.take() {
            *self.attributes = attributes;
            *self.faces = faces;
        }
    }

    /// Finishes editing with boundary validation.
    ///
    /// Invalid edits are rolled back before the validation error is returned.
    #[inline]
    /// # Errors
    /// Returns an out-of-range error when edited faces reference missing attributes; the edit is rolled back first.
    pub fn try_drop(mut self) -> Result<(), Error<V>> {
        self.bound_check = false;
        match self.is_compatible() {
            Ok(()) => {
                self.backup = None;
                Ok(())
            }
            Err(error) => {
                self.rollback();
                Err(error)
            }
        }
    }
}

impl<V: Copy + Debug, A: Attributes<V>> Drop for PolygonMeshEditor<'_, V, A> {
    #[inline]
    fn drop(&mut self) {
        if self.bound_check && self.is_compatible().is_err() {
            self.rollback();
        }
    }
}

/// Map an original attribute index to its first occurrence in the extracted
/// mesh. The map scales with selected attributes, not source table lengths.
fn select_attribute<T: Copy>(
    source: &[T],
    output: &mut Vec<T>,
    indices: &mut rustc_hash::FxHashMap<usize, usize>,
    id: usize,
) -> Option<usize> {
    let value = source.get(id)?;
    Some(*indices.entry(id).or_insert_with(|| {
        let local = output.len();
        output.push(*value);
        local
    }))
}

impl PolygonMesh {
    /// Extract an owned compact submesh from the selected face ordinals.
    ///
    /// Copies only referenced positions, UVs and normals. Distinct original
    /// attribute identities and missing attributes are preserved. Repeated
    /// face selections remain repeated. The usual triangle/quad/n-gon
    /// storage grouping is retained, with selection order within each group.
    ///
    /// # Errors
    /// An invalid face ordinal or referenced attribute index is reported.
    pub fn select_faces(&self, indices: &[usize]) -> Result<Self, Error> {
        let mut faces = Faces::<StandardVertex>::default();
        for &id in indices {
            faces.push(self.faces().get(id).ok_or(Error::FaceOutOfRange(id))?);
        }
        let mut attributes = StandardAttributes::default();
        let mut positions = rustc_hash::FxHashMap::default();
        let mut uvs = rustc_hash::FxHashMap::default();
        let mut normals = rustc_hash::FxHashMap::default();
        for vertex in faces.face_iter_mut().flatten() {
            let original = *vertex;
            vertex.pos = select_attribute(
                self.positions(),
                &mut attributes.positions,
                &mut positions,
                original.pos,
            )
            .ok_or(Error::OutOfRange(original))?;
            if let Some(id) = original.uv {
                vertex.uv = Some(
                    select_attribute(self.uv_coords(), &mut attributes.uv_coords, &mut uvs, id)
                        .ok_or(Error::OutOfRange(original))?,
                );
            }
            if let Some(id) = original.nor {
                vertex.nor = Some(
                    select_attribute(self.normals(), &mut attributes.normals, &mut normals, id)
                        .ok_or(Error::OutOfRange(original))?,
                );
            }
        }
        Ok(Self::new_unchecked(attributes, faces))
    }
}

#[cfg(test)]
mod totality_tests {
    use super::*;

    fn triangle() -> PolygonMesh {
        PolygonMesh::new(
            StandardAttributes {
                positions: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                ],
                ..Default::default()
            },
            Faces::from_iter([[0usize, 1, 2]]),
        )
        .expect("fixture mesh is valid")
    }

    #[test]
    fn oriented_append_preserves_source_and_offsets_every_attribute() {
        let mut destination = triangle();
        let source = PolygonMesh::new(
            StandardAttributes {
                positions: vec![Point3::new(0.0, 0.0, 1.0); 5],
                uv_coords: vec![Vector2::new(0.25, 0.75)],
                normals: vec![Vector3::new(0.0, 0.0, 1.0)],
            },
            Faces::from_iter([
                vec![
                    (0, Some(0), Some(0)),
                    (1, None, Some(0)),
                    (2, Some(0), None),
                ],
                vec![
                    (0, None, None),
                    (1, None, None),
                    (2, None, None),
                    (3, None, None),
                ],
                vec![
                    (0, None, None),
                    (1, None, None),
                    (2, None, None),
                    (3, None, None),
                    (4, None, None),
                ],
            ]),
        )
        .expect("fixture mesh is valid");
        destination.append_oriented(&source, true);
        destination.append_oriented(&source, false);
        assert_eq!(destination.positions().len(), 13);
        assert_eq!(
            destination.normals(),
            &[Vector3::new(0.0, 0.0, 1.0), Vector3::new(0.0, 0.0, -1.0)]
        );
        assert_eq!(destination.uv_coords(), &[Vector2::new(0.25, 0.75); 2]);
        assert_eq!(
            destination.tri_faces()[1],
            [
                (3, Some(0), Some(0)).into(),
                (4, None, Some(0)).into(),
                (5, Some(0), None).into()
            ]
        );
        assert_eq!(
            destination.tri_faces()[2],
            [
                (10, Some(1), None).into(),
                (9, None, Some(1)).into(),
                (8, Some(1), Some(1)).into()
            ]
        );
        assert_eq!(destination.quad_faces()[1].map(|v| v.pos), [11, 10, 9, 8]);
        assert_eq!(
            destination.other_faces()[1]
                .iter()
                .map(|v| v.pos)
                .collect::<Vec<_>>(),
            [12, 11, 10, 9, 8]
        );
        assert_eq!(source.tri_faces()[0][0].pos, 0);
        assert_eq!(source.normals(), &[Vector3::new(0.0, 0.0, 1.0)]);
    }

    #[test]
    fn face_replacement_rejects_invalid_indices_without_mutating_mesh() {
        let mut mesh = triangle();
        let result = mesh.replace_faces(Faces::from_iter([[0usize, 1, 3]]));
        assert!(matches!(result, Err(Error::OutOfRange(vertex)) if vertex.pos == 3));
        assert_eq!(mesh, triangle());
        mesh.replace_faces(Faces::from_iter([[2usize, 1, 0]]))
            .expect("valid face");
        assert_eq!(mesh.tri_faces()[0].map(|v| v.pos), [2, 1, 0]);
        assert_eq!(mesh.positions(), triangle().positions());
    }

    #[test]
    fn checked_constructor_rejects_out_of_range_vertex() {
        let result = PolygonMesh::new(
            StandardAttributes {
                positions: vec![Point3::new(0.0, 0.0, 0.0)],
                ..Default::default()
            },
            Faces::from_iter([[0usize, 1, 2]]),
        );
        assert!(matches!(result, Err(Error::OutOfRange(vertex)) if vertex.pos == 1));
    }

    #[test]
    fn checked_editor_rolls_back_invalid_indices_on_drop() {
        let mut mesh = triangle();
        let original = mesh.clone();
        {
            let editor = mesh.editor();
            editor.faces.tri_faces_mut()[0][0].uv = Some(7);
        }
        assert_eq!(mesh, original);
    }

    #[test]
    fn checked_editor_reports_and_rolls_back_invalid_indices() {
        let mut mesh = triangle();
        let original = mesh.clone();
        let result = {
            let editor = mesh.editor();
            editor.faces.tri_faces_mut()[0][0].nor = Some(9);
            editor.try_drop()
        };
        assert!(matches!(result, Err(Error::OutOfRange(vertex)) if vertex.nor == Some(9)));
        assert_eq!(mesh, original);
    }
}

#[cfg(test)]
mod selected_submesh_tests {
    use crate::{
        Attributes, Faces, Point3, PolygonMesh, StandardAttributes, Vector2, Vector3, errors::Error,
    };

    #[test]
    fn selected_faces_reject_invalid_attributes_only_when_referenced() -> Result<(), Error> {
        let mesh = PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: vec![Point3::new(0.0, 0.0, 0.0); 3],
                ..Default::default()
            },
            Faces::from_iter([
                [(0usize, None, None), (1, None, None), (2, None, None)],
                [(0, None, Some(7)), (1, None, None), (2, None, None)],
            ]),
        );
        let valid = mesh.select_faces(&[0])?;
        assert_eq!(valid.faces().len(), 1);
        assert!(
            matches!(mesh.select_faces(&[1]), Err(Error::OutOfRange(vertex)) if vertex.nor == Some(7))
        );
        assert_eq!(mesh.faces()[1][0].nor, Some(7));
        Ok(())
    }

    #[test]
    fn selected_faces_preserve_attribute_identity_winding_and_repetition() -> Result<(), Error> {
        let mut points = vec![Point3::new(0.0, 0.0, 0.0); 1000];
        points[999] = Point3::new(2.0, 0.0, 0.0);
        points[998] = Point3::new(1.0, 0.0, 0.0);
        let source = PolygonMesh::new(
            StandardAttributes {
                positions: points,
                uv_coords: vec![
                    Vector2::new(0.0, 0.0),
                    Vector2::new(0.0, 0.0),
                    Vector2::new(8.0, 8.0),
                ],
                normals: vec![Vector3::unit_z(), Vector3::unit_x()],
            },
            Faces::from_iter([
                vec![(1usize, None, None), (2, None, None), (3, None, None)],
                vec![
                    (999, Some(0), Some(0)),
                    (998, Some(1), Some(0)),
                    (0, None, None),
                ],
                vec![
                    (999, Some(1), Some(0)),
                    (998, None, None),
                    (5, Some(0), None),
                    (0, None, None),
                ],
                vec![
                    (999, None, None),
                    (998, None, None),
                    (5, None, None),
                    (0, None, None),
                    (6, None, None),
                ],
            ]),
        )?;
        let selected = source.select_faces(&[3, 1, 2, 1])?;
        assert_eq!(selected.faces().len(), 4);
        assert_eq!(selected.positions().len(), 5);
        assert_eq!(selected.uv_coords().len(), 2);
        assert_eq!(selected.normals().len(), 1);
        for (face, source_id) in selected.face_iter().zip([1, 1, 2, 3]) {
            assert_eq!(face.len(), source.faces()[source_id].len());
            for (&local, &original) in face.iter().zip(&source.faces()[source_id]) {
                assert_eq!(
                    selected.attributes.get(local),
                    source.attributes.get(original)
                );
            }
        }
        assert_ne!(selected.faces()[0][0].uv, selected.faces()[0][1].uv);
        assert_ne!(selected.faces()[2][2].pos, selected.faces()[2][3].pos);
        let empty = source.select_faces(&[])?;
        assert!(empty.positions().is_empty());
        assert!(empty.faces().is_empty());
        assert!(matches!(
            source.select_faces(&[4]),
            Err(Error::FaceOutOfRange(4))
        ));
        Ok(())
    }
}
