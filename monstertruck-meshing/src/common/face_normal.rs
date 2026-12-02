use super::{EuclideanSpace, InnerSpace, Point3, Vector3, Vertex, Zero};
use monstertruck_mesh::Origin;

pub fn face_normal(positions: &[Point3], face: &[Vertex]) -> Option<Vector3> {
    if face.len() < 3 || face.iter().any(|vertex| vertex.pos >= positions.len()) {
        return None;
    }
    let center = face.iter().fold(Vector3::zero(), |sum, vertex| {
        sum + positions[vertex.pos].to_vec()
    }) / crate::count_as_f64(face.len());
    let first = face[0];
    let last = face[face.len() - 1];
    let normal = face
        .windows(2)
        .chain(std::iter::once([last, first].as_ref()))
        .fold(Vector3::zero(), |sum, edge| {
            let vec0 = positions[edge[0].pos].to_vec() - center;
            let vec1 = positions[edge[1].pos].to_vec() - center;
            sum + vec0.cross(vec1)
        });
    if normal.magnitude2().so_small() || !normal.magnitude2().is_finite() {
        return None;
    }
    Some(normal.normalize())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normal_preserves_winding_and_rejects_invalid_faces() {
        let positions = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let face = [0, 1, 2].map(|pos| Vertex {
            pos,
            uv: None,
            nor: None,
        });
        assert_eq!(face_normal(&positions, &face), Some(Vector3::unit_z()));
        let reversed = [face[0], face[2], face[1]];
        assert_eq!(face_normal(&positions, &reversed), Some(-Vector3::unit_z()));
        assert!(face_normal(&positions, &face[..2]).is_none());
        assert!(face_normal(&positions[..2], &face).is_none());
        assert!(face_normal(&positions, &[face[0]; 3]).is_none());
    }
}
