use super::{Adjacency, Faces, InnerSpace, PolygonMesh, Vector3, Vertex, nonpositive_tolerance};

/// triangulation, quadrangulation, give a structure
pub trait StructuringFilter {
    /// triangulate all n-gons
    /// # Examples
    /// ```
    /// use monstertruck_mesh::*;
    /// use monstertruck_meshing::filters::*;
    ///
    /// // cube consisting quad faces
    /// let mut mesh = PolygonMesh::new(
    ///     StandardAttributes {
    ///         positions: vec![
    ///             Point3::new(0.0, 0.0, 0.0),
    ///             Point3::new(1.0, 0.0, 0.0),
    ///             Point3::new(1.0, 1.0, 0.0),
    ///             Point3::new(0.0, 1.0, 0.0),
    ///             Point3::new(0.0, 0.0, 1.0),
    ///             Point3::new(1.0, 0.0, 1.0),
    ///             Point3::new(1.0, 1.0, 1.0),
    ///             Point3::new(0.0, 1.0, 1.0),
    ///         ],
    ///         ..Default::default()
    ///     },
    ///     Faces::from_iter(&[
    ///         &[3, 2, 1, 0], &[0, 1, 5, 4], &[1, 2, 6, 5],
    ///         &[2, 3, 7, 6], &[3, 0, 4, 7], &[4, 5, 6, 7],
    ///     ]),
    /// ).expect("valid example mesh");
    ///
    /// // the number of face becomes twice since each quadrangle decompose into two triangles.
    /// assert_eq!(mesh.faces().len(), 6);
    /// mesh.triangulate();
    /// assert_eq!(mesh.faces().len(), 12);
    /// ```
    fn triangulate(&mut self) -> &mut Self;
    /// join two triangles into one quadrangle.
    /// # Arguments
    /// * `plane_tol` - the tolerance for determining that four points are in the same plane
    /// * `score_tol` - The upper limit of the score to determine if the four points form an uncrushed rectangle
    /// # Details
    /// The overview of the algorithm is the following:
    /// 1. make the list of pairs of triangles satisfying the following conditions:
    ///   * two faces are adjacent by one edge,
    ///   * the pair of faces consists four vertices in the same plane
    /// 1. for each joined quadrangle, calculate the score by the sum of the absolute value of
    ///    the cosine for each angles,
    /// 1. sort the list of the pairs of triangles by the score
    /// 1. take a pair of triangles in order from the top of the list and register a new one
    ///    if it doesn't conflict with the one has been already registered.
    /// # Panics
    /// `plane_tol` and `score_tol` must be greater than or equal to `0.0`.
    /// # Examples
    /// ```
    /// use monstertruck_mesh::*;
    /// use monstertruck_meshing::filters::*;
    ///
    /// // cube consisting tri_faces
    /// let mut mesh = PolygonMesh::new(
    ///     StandardAttributes {
    ///         positions: vec![
    ///             Point3::new(0.0, 0.0, 0.0),
    ///             Point3::new(1.0, 0.0, 0.0),
    ///             Point3::new(1.0, 1.0, 0.0),
    ///             Point3::new(0.0, 1.0, 0.0),
    ///             Point3::new(0.0, 0.0, 1.0),
    ///             Point3::new(1.0, 0.0, 1.0),
    ///             Point3::new(1.0, 1.0, 1.0),
    ///             Point3::new(0.0, 1.0, 1.0),
    ///         ],
    ///         ..Default::default()
    ///     },
    ///     Faces::from_iter(&[
    ///         &[3, 2, 0], &[1, 0, 2], &[0, 1, 4], &[5, 4, 1],
    ///             &[1, 2, 5], &[6, 5, 2], &[2, 3, 6], &[7, 6, 3],
    ///         &[3, 0, 7], &[4, 7, 0], &[4, 5, 7], &[6, 7, 5],
    ///     ]),
    /// ).expect("valid example mesh");
    ///
    /// // The number of faces becomes a half since each pair of triangles is combined.
    /// assert_eq!(mesh.faces().len(), 12);
    /// mesh.quadrangulate(0.01, 0.1);
    /// assert_eq!(mesh.faces().len(), 6);
    /// ```
    fn quadrangulate(&mut self, plane_tol: f64, score_tol: f64) -> &mut Self;
}

impl StructuringFilter for PolygonMesh {
    fn triangulate(&mut self) -> &mut Self {
        let tri_faces = self.faces().triangle_iter().collect::<Vec<_>>();
        let _ = self.replace_faces(Faces::from_tri_and_quad_faces(tri_faces, Vec::new()));
        self
    }
    fn quadrangulate(&mut self, plane_tol: f64, score_tol: f64) -> &mut Self {
        nonpositive_tolerance!(plane_tol, 0.0);
        nonpositive_tolerance!(score_tol, 0.0);
        let list = self.create_face_edge_list(plane_tol, score_tol);
        self.reflect_face_edge_list(list);
        self
    }
}

trait SubStructureFilter {
    fn create_face_edge_list(&self, plane_tol: f64, score_tol: f64) -> Vec<FaceEdge>;
    fn reflect_face_edge_list(&mut self, list: Vec<FaceEdge>);
    fn get_face_edge(
        &self,
        face0_id: usize,
        face1_id: usize,
        plane_tol: f64,
        score_tol: f64,
    ) -> Option<FaceEdge>;
}

impl SubStructureFilter for PolygonMesh {
    fn create_face_edge_list(&self, plane_tol: f64, score_tol: f64) -> Vec<FaceEdge> {
        let face_adjacency = self.faces().face_adjacency(true);
        let mut passed = Vec::new();
        let tri_len = self.faces().tri_faces().len();
        for (i, face) in face_adjacency.iter().enumerate().take(tri_len) {
            for j in face {
                if i >= *j || *j >= tri_len {
                    continue;
                }
                if let Some(face_edge) = self.get_face_edge(i, *j, plane_tol, score_tol) {
                    passed.push(face_edge);
                }
            }
        }
        passed.sort_by(|x, y| {
            x.score
                .partial_cmp(&y.score)
                .unwrap_or(std::cmp::Ordering::Greater)
        });
        passed
    }

    fn reflect_face_edge_list(&mut self, list: Vec<FaceEdge>) {
        let mut used = vec![false; self.faces().tri_faces().len()];
        let mut quad_faces = self.faces().quad_faces().clone();
        quad_faces.extend(list.into_iter().filter_map(|face_edge| {
            let (i, j) = face_edge.faces;
            if used[i] || used[j] {
                None
            } else {
                used[i] = true;
                used[j] = true;
                Some(face_edge.positions)
            }
        }));
        let tri_faces = self.faces().tri_faces();
        let tri_faces = used
            .into_iter()
            .enumerate()
            .filter_map(move |(i, flag)| if flag { None } else { Some(tri_faces[i]) })
            .collect::<Vec<_>>();
        let mut faces = Faces::from_tri_and_quad_faces(tri_faces, quad_faces);
        faces.extend(self.faces().other_faces());
        let _ = self.replace_faces(faces);
    }
    fn get_face_edge(
        &self,
        face0_id: usize,
        face1_id: usize,
        plane_tol: f64,
        score_tol: f64,
    ) -> Option<FaceEdge> {
        let face0 = self.faces().tri_faces()[face0_id];
        let face1 = self.faces().tri_faces()[face1_id];

        // Find the actual oppositely oriented shared edge, including its
        // attributes. A geometric projection alone cannot identify which
        // diagonal must cancel on a curved or folded patch.
        let (shared0, shared1) = (0..3).find_map(|i| {
            (0..3)
                .find(|&j| face0[i] == face1[(j + 1) % 3] && face0[(i + 1) % 3] == face1[j])
                .map(|j| (i, j))
        })?;
        let vertices = [
            face0[shared0],
            face1[(shared1 + 2) % 3],
            face0[(shared0 + 1) % 3],
            face0[(shared0 + 2) % 3],
        ];
        if (0..4).any(|i| (0..i).any(|j| vertices[i].pos == vertices[j].pos)) {
            return None;
        }
        let [a, b, c, d] = vertices.map(|v| self.positions()[v.pos]);
        let normal = (c - a).cross(d - a).normalize();
        let distance = (b - a).dot(normal).abs();
        if !distance.is_finite() || distance > plane_tol {
            return None;
        }
        let edges = [b - a, c - b, d - c, a - d];
        if !(0..4).all(|i| edges[i].cross(edges[(i + 1) % 4]).dot(normal) > 0.0) {
            return None;
        }
        let [e0, e1, e2, e3] = edges;
        let score = calc_score(e0, e1, e2, e3);
        // Keep the original shared edge at indices 0 and 2, so subsequent
        // triangulation and quad subdivision preserve the original facets.
        (score < score_tol).then_some(FaceEdge {
            faces: (face0_id, face1_id),
            positions: vertices,
            score,
        })
    }
}

struct FaceEdge {
    faces: (usize, usize),
    positions: [Vertex; 4],
    score: f64,
}

#[inline]
fn calc_score(edge0: Vector3, edge1: Vector3, edge2: Vector3, edge3: Vector3) -> f64 {
    edge0.cos_angle(edge1).abs()
        + edge1.cos_angle(edge2).abs()
        + edge2.cos_angle(edge3).abs()
        + edge3.cos_angle(edge0).abs()
}

trait CosAngle {
    fn cos_angle(self, other: Self) -> f64;
}

impl CosAngle for Vector3 {
    fn cos_angle(self, other: Self) -> f64 {
        self.dot(other) / (self.magnitude() * other.magnitude())
    }
}
