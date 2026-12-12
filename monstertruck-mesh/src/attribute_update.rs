use crate::{Faces, Point3, PolygonMesh, StandardVertex, errors::Error};

/// A partial permutation from original attribute indices to first-use order.
struct Compaction {
    destinations: Vec<usize>,
    used: usize,
}

impl Compaction {
    fn new(len: usize) -> Self {
        Self {
            destinations: vec![usize::MAX; len],
            used: 0,
        }
    }

    fn record(&mut self, index: usize) -> usize {
        let destination = &mut self.destinations[index];
        if *destination == usize::MAX {
            *destination = self.used;
            self.used += 1;
        }
        *destination
    }

    fn compact<T>(mut self, values: &mut Vec<T>) {
        // Each swap places one referenced value at its final destination.
        // Track the permutation alongside the values, including unused holes.
        for source in 0..self.destinations.len() {
            loop {
                let destination = self.destinations[source];
                if destination == usize::MAX || destination == source {
                    break;
                }
                values.swap(source, destination);
                self.destinations.swap(source, destination);
            }
        }
        if self.used < values.len() {
            values.truncate(self.used);
            values.shrink_to_fit();
        }
    }
}

fn mapped_vertex(vertex: StandardVertex, maps: [&[usize]; 3]) -> Option<StandardVertex> {
    Some(StandardVertex {
        pos: *maps[0].get(vertex.pos)?,
        uv: match vertex.uv {
            Some(index) => Some(*maps[1].get(index)?),
            None => None,
        },
        nor: match vertex.nor {
            Some(index) => Some(*maps[2].get(index)?),
            None => None,
        },
    })
}

fn valid_indices(vertex: StandardVertex, lengths: [usize; 3]) -> bool {
    vertex.pos < lengths[0]
        && vertex.uv.is_none_or(|index| index < lengths[1])
        && vertex.nor.is_none_or(|index| index < lengths[2])
}

impl PolygonMesh {
    /// Removes unused position, UV and normal values in first-reference order.
    ///
    /// The attribute vectors are permuted in place; only index maps are staged.
    ///
    /// # Errors
    /// Returns an out-of-range error without editing if an original reference is invalid.
    pub fn compact_attributes(&mut self) -> Result<(), Error> {
        self.faces.is_compatible(&self.attributes)?;
        let mut positions = Compaction::new(self.positions().len());
        let mut uvs = Compaction::new(self.uv_coords().len());
        let mut normals = Compaction::new(self.normals().len());
        for vertex in self.faces.face_iter_mut().flatten() {
            vertex.pos = positions.record(vertex.pos);
            vertex.uv = vertex.uv.map(|index| uvs.record(index));
            vertex.nor = vertex.nor.map(|index| normals.record(index));
        }
        positions.compact(&mut self.attributes.positions);
        uvs.compact(&mut self.attributes.uv_coords);
        normals.compact(&mut self.attributes.normals);
        Ok(())
    }

    /// Remaps face references while retaining all attribute values.
    ///
    /// Maps contain the destination index for each referenced original index,
    /// in position, UV, and normal order. Validation precedes mutation.
    ///
    /// # Errors
    /// Returns an out-of-range error without editing if a mapping is missing
    /// or points outside the attribute array.
    pub fn remap_attribute_indices(&mut self, maps: [&[usize]; 3]) -> Result<(), Error> {
        let lengths = [
            self.positions().len(),
            self.uv_coords().len(),
            self.normals().len(),
        ];
        for &vertex in self.face_iter().flatten() {
            let mapped = mapped_vertex(vertex, maps).ok_or(Error::OutOfRange(vertex))?;
            if !valid_indices(mapped, lengths) {
                return Err(Error::OutOfRange(mapped));
            }
        }
        for vertex in self.faces.face_iter_mut().flatten() {
            if let Some(mapped) = mapped_vertex(*vertex, maps) {
                *vertex = mapped;
            }
        }
        Ok(())
    }

    /// Replaces positions and faces together, retaining UVs and normals.
    ///
    /// # Errors
    /// Returns an out-of-range error without editing if a new face reference is invalid.
    pub fn replace_positions_and_faces(
        &mut self,
        positions: Vec<Point3>,
        faces: Faces,
    ) -> Result<(), Error> {
        let lengths = [
            positions.len(),
            self.uv_coords().len(),
            self.normals().len(),
        ];
        for &vertex in faces.face_iter().flatten() {
            if !valid_indices(vertex, lengths) {
                return Err(Error::OutOfRange(vertex));
            }
        }
        self.attributes.positions = positions;
        self.faces = faces;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{StandardAttributes, Vector2, Vector3};

    #[test]
    fn compaction_preserves_values_and_first_reference_order() {
        let positions = [0., 1., 2., 3., 4.].map(|x| Point3::new(x, 0., 0.));
        let uvs = [0., 1., 2., 3.].map(|x| Vector2::new(x, 0.));
        let normals = [0., 1., 2.].map(|x| Vector3::new(x, 0., 0.));
        let mut mesh = PolygonMesh::new(
            StandardAttributes {
                positions: positions.to_vec(),
                uv_coords: uvs.to_vec(),
                normals: normals.to_vec(),
            },
            Faces::from_iter([
                [
                    (3, Some(2), Some(1)),
                    (0, None, Some(0)),
                    (1, Some(0), None),
                ],
                [
                    (1, Some(3), Some(1)),
                    (3, Some(2), None),
                    (4, None, Some(0)),
                ],
            ]),
        )
        .expect("valid mesh");
        mesh.compact_attributes().expect("valid compaction");
        assert_eq!(
            mesh.positions(),
            &[positions[3], positions[0], positions[1], positions[4]]
        );
        assert_eq!(mesh.uv_coords(), &[uvs[2], uvs[0], uvs[3]]);
        assert_eq!(mesh.normals(), &[normals[1], normals[0]]);
        assert_eq!(
            mesh.tri_faces()[0].map(|v| (v.pos, v.uv, v.nor)),
            [
                (0, Some(0), Some(0)),
                (1, None, Some(1)),
                (2, Some(1), None)
            ]
        );
        assert_eq!(
            mesh.tri_faces()[1].map(|v| (v.pos, v.uv, v.nor)),
            [
                (2, Some(2), Some(0)),
                (0, Some(0), None),
                (3, None, Some(1))
            ]
        );
        let compacted = mesh.clone();
        mesh.compact_attributes().expect("idempotent compaction");
        assert_eq!(mesh, compacted);
    }

    #[test]
    fn invalid_attribute_edit_leaves_mesh_unchanged() {
        let mut mesh = PolygonMesh::new(
            StandardAttributes {
                positions: vec![Point3::new(0., 0., 0.); 3],
                ..Default::default()
            },
            Faces::from_iter([[0usize, 1, 2]]),
        )
        .expect("valid mesh");
        let before = mesh.clone();
        assert!(
            mesh.remap_attribute_indices([&[0, 3, 2], &[], &[]])
                .is_err()
        );
        assert_eq!(mesh, before);
        assert!(
            mesh.replace_positions_and_faces(Vec::new(), before.faces().clone())
                .is_err()
        );
        assert_eq!(mesh, before);
        let mut invalid =
            PolygonMesh::new_unchecked(StandardAttributes::default(), before.faces().clone());
        let invalid_before = invalid.clone();
        assert!(invalid.compact_attributes().is_err());
        assert_eq!(invalid, invalid_before);
    }
}
