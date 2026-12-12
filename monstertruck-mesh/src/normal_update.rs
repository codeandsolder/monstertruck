use crate::{Faces, Point3, PolygonMesh, StandardVertex, Vector3, errors::Error};

/// A normal-only transaction on a polygon mesh.
///
/// Existing normal values are borrowed in append mode; new values and
/// corner normal indices are staged separately from positions and UVs.
pub struct NormalUpdate<'a> {
    existing: &'a [Vector3],
    added: Vec<Vector3>,
    indices: Vec<Option<usize>>,
    offsets: Vec<usize>,
}

impl<'a> NormalUpdate<'a> {
    fn new(existing: &'a [Vector3], faces: &Faces) -> Self {
        let mut offsets = Vec::with_capacity(faces.len() + 1);
        let mut indices = Vec::with_capacity(faces.face_iter().map(<[_]>::len).sum());
        for face in faces.face_iter() {
            offsets.push(indices.len());
            indices.extend(face.iter().map(|vertex| vertex.nor));
        }
        offsets.push(indices.len());
        Self {
            existing,
            added: Vec::new(),
            indices,
            offsets,
        }
    }

    /// Returns a staged or existing normal by index.
    #[must_use = "the normal lookup result must be observed"]
    pub fn normal(&self, index: usize) -> Option<Vector3> {
        index.checked_sub(self.existing.len()).map_or_else(
            || self.existing.get(index).copied(),
            |index| self.added.get(index).copied(),
        )
    }

    /// Returns the last normal and its index, if present.
    #[must_use = "the last normal lookup result must be observed"]
    pub fn last_normal(&self) -> Option<(usize, Vector3)> {
        self.len()
            .checked_sub(1)
            .and_then(|index| self.normal(index).map(|normal| (index, normal)))
    }

    const fn len(&self) -> usize { self.existing.len() + self.added.len() }

    /// Adds a new normal and returns its final index.
    pub fn push(&mut self, normal: Vector3) -> usize {
        let index = self.len();
        self.added.push(normal);
        index
    }

    /// Returns staged normal indices for the selected face.
    ///
    /// # Panics
    /// Panics if the face index is out of range.
    #[must_use = "the returned indices describe the staged normal references"]
    pub fn face_indices(&self, face: usize) -> &[Option<usize>] {
        &self.indices[self.offsets[face]..self.offsets[face + 1]]
    }

    /// Updates the normal indices of an existing face without changing its topology.
    ///
    /// # Panics
    /// Panics if the face index is out of range.
    pub fn face_indices_mut(&mut self, face: usize) -> &mut [Option<usize>] {
        &mut self.indices[self.offsets[face]..self.offsets[face + 1]]
    }
}

impl PolygonMesh {
    fn validate_non_normal_indices(&self) -> Result<(), Error> {
        for &vertex in self.face_iter().flatten() {
            if !crate::Attributes::has_vertex(
                &self.attributes,
                StandardVertex {
                    nor: None,
                    ..vertex
                },
            ) {
                return Err(Error::OutOfRange(vertex));
            }
        }
        Ok(())
    }

    /// Transforms existing normal values in place and clears references rejected by `keep`.
    ///
    /// Invalid normal indices are cleared. Position and UV references are unchanged.
    ///
    /// # Errors
    /// Returns an out-of-range error without editing if a position or UV reference is invalid.
    pub fn transform_normals(
        &mut self,
        mut transform: impl FnMut(Vector3) -> Vector3,
        keep: impl Fn(&Vector3) -> bool,
    ) -> Result<(), Error> {
        self.validate_non_normal_indices()?;
        for normal in &mut self.attributes.normals {
            *normal = transform(*normal);
        }
        for vertex in self.faces.face_iter_mut().flatten() {
            vertex.nor = vertex
                .nor
                .filter(|&index| self.attributes.normals.get(index).is_some_and(&keep));
        }
        Ok(())
    }

    /// Generates one normal per face and assigns it to the selected corners.
    ///
    /// In append mode only missing normal references are filled; in overwrite
    /// mode all corners of a face with a generated normal are replaced.
    /// Faces for which the callback returns `None` retain their references.
    /// The plan stores only one flag per face and the generated normals.
    ///
    /// # Errors
    /// Returns an out-of-range error without editing if a retained reference
    /// would be invalid in the resulting mesh, or a position or UV is invalid.
    pub fn assign_face_normals(
        &mut self,
        overwrite: bool,
        mut generate: impl FnMut(&[Point3], &[StandardVertex]) -> Option<Vector3>,
    ) -> Result<(), Error> {
        self.validate_non_normal_indices()?;
        let base = if overwrite { 0 } else { self.normals().len() };
        let mut assigned = Vec::with_capacity(self.faces.len());
        let mut added = if overwrite || base == 0 {
            Vec::with_capacity(self.faces.len())
        } else {
            Vec::new()
        };
        let mut highest_retained = None::<StandardVertex>;
        for face in self.face_iter() {
            let needs_normal = overwrite || face.iter().any(|vertex| vertex.nor.is_none());
            let normal = if needs_normal {
                generate(self.positions(), face)
            } else {
                None
            };
            assigned.push(normal.is_some());
            if let Some(normal) = normal {
                added.push(normal);
                if overwrite {
                    continue;
                }
            }
            for &vertex in face {
                if vertex.nor.is_some()
                    && highest_retained.is_none_or(|highest| vertex.nor > highest.nor)
                {
                    highest_retained = Some(vertex);
                }
            }
        }
        let final_len = base + added.len();
        if let Some(vertex) =
            highest_retained.filter(|vertex| vertex.nor.is_some_and(|index| index >= final_len))
        {
            return Err(Error::OutOfRange(vertex));
        }
        if overwrite {
            self.attributes.normals = added;
        } else {
            self.attributes.normals.extend(added);
        }
        let mut index = base;
        for (face, assigned) in self.faces.face_iter_mut().zip(assigned) {
            if assigned {
                for vertex in face {
                    if overwrite || vertex.nor.is_none() {
                        vertex.nor = Some(index);
                    }
                }
                index += 1;
            }
        }
        Ok(())
    }

    /// Updates only the normal values and face normal indices in a transaction.
    ///
    /// The callback sees the unchanged positions and faces, and stages new normal
    /// values and normal references. With `overwrite`, existing normal values
    /// are replaced; otherwise only the appended normal values are staged.
    /// No positions, UVs or complete faces are cloned.
    ///
    /// # Errors
    /// Returns an out-of-range error without changing the mesh if the resulting
    /// references are invalid.
    pub fn update_normals(
        &mut self,
        overwrite: bool,
        update: impl FnOnce(&[Point3], &Faces, &mut NormalUpdate<'_>),
    ) -> Result<(), Error> {
        self.validate_non_normal_indices()?;
        let existing = if overwrite { &[][..] } else { self.normals() };
        let mut plan = NormalUpdate::new(existing, &self.faces);
        update(self.positions(), &self.faces, &mut plan);
        let len = plan.len();
        for (&vertex, &nor) in self.face_iter().flatten().zip(&plan.indices) {
            if nor.is_some_and(|index| index >= len) {
                return Err(Error::OutOfRange(StandardVertex { nor, ..vertex }));
            }
        }
        let NormalUpdate { added, indices, .. } = plan;
        if overwrite {
            self.attributes.normals = added;
        } else {
            self.attributes.normals.extend(added);
        }
        for (vertex, index) in self.faces.face_iter_mut().flatten().zip(indices) {
            vertex.nor = index;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{StandardAttributes, Vector2};

    fn mesh() -> PolygonMesh {
        PolygonMesh::new(
            StandardAttributes {
                positions: vec![Point3::new(0.0, 0.0, 0.0); 3],
                uv_coords: vec![Vector2::new(0.0, 0.0)],
                normals: vec![Vector3::new(0.0, 0.0, 1.0)],
            },
            Faces::from_iter([[(0, Some(0), Some(0)), (1, None, None), (2, None, Some(0))]]),
        )
        .expect("valid fixture")
    }

    #[test]
    fn normal_transaction_appends_and_preserves_other_attributes() {
        let mut mesh = mesh();
        mesh.update_normals(false, |_, _, edit| {
            let index = edit.push(Vector3::new(1.0, 0.0, 0.0));
            edit.face_indices_mut(0)[1] = Some(index);
        })
        .expect("valid normal update");
        assert_eq!(
            mesh.normals(),
            &[Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0)]
        );
        assert_eq!(
            mesh.tri_faces()[0].map(|v| v.nor),
            [Some(0), Some(1), Some(0)]
        );
        assert_eq!(
            mesh.tri_faces()[0].map(|v| (v.pos, v.uv)),
            [(0, Some(0)), (1, None), (2, None)]
        );
        assert_eq!(mesh.positions(), &[Point3::new(0.0, 0.0, 0.0); 3]);
        assert_eq!(mesh.uv_coords(), &[Vector2::new(0.0, 0.0)]);
    }

    #[test]
    fn normal_transaction_rejects_dangling_indices_before_replacement() {
        let mut mesh = mesh();
        assert!(matches!(
            mesh.update_normals(true, |_, _, _| {}),
            Err(Error::OutOfRange(_))
        ));
        assert_eq!(mesh, self::mesh());
        mesh.update_normals(true, |_, _, edit| {
            let index = edit.push(Vector3::new(0.0, 1.0, 0.0));
            edit.face_indices_mut(0).fill(Some(index));
        })
        .expect("valid replacement");
        assert_eq!(mesh.normals(), &[Vector3::new(0.0, 1.0, 0.0)]);
        assert_eq!(mesh.tri_faces()[0].map(|v| v.nor), [Some(0); 3]);
    }
}
