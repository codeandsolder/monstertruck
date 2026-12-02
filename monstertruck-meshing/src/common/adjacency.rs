use super::{Faces, Vertex};
use rustc_hash::FxHashMap as HashMap;

pub trait Adjacency {
    /// create the adjacency list of the faces
    fn face_adjacency(&self, use_normal: bool) -> Vec<Vec<usize>>;
}

impl Adjacency for Faces {
    fn face_adjacency(&self, use_normal: bool) -> Vec<Vec<usize>> {
        let len = self.len();
        let mut face_adjacency = vec![Vec::<usize>::new(); len];
        let mut edge_face_map = HashMap::default();
        for (i, face) in self.face_iter().enumerate() {
            let Some((&first, rest)) = face.split_first() else {
                continue;
            };
            let Some(&last) = face.last() else {
                continue;
            };
            rest.iter()
                .scan(first, |previous, &current| {
                    let edge = [*previous, current];
                    *previous = current;
                    Some(edge)
                })
                .chain(std::iter::once([last, first]))
                .for_each(|edge| {
                    signup_adjacency(
                        i,
                        edge[0],
                        edge[1],
                        &mut face_adjacency,
                        &mut edge_face_map,
                        use_normal,
                    );
                });
        }
        face_adjacency
    }
}

fn signup_adjacency(
    i: usize,
    v0: Vertex,
    v1: Vertex,
    face_adjacency: &mut [Vec<usize>],
    edge_face_map: &mut HashMap<[(usize, Option<usize>); 2], usize>,
    use_normal: bool,
) {
    let edge = match (v0.pos < v1.pos, use_normal) {
        (true, true) => [(v0.pos, v0.nor), (v1.pos, v1.nor)],
        (false, true) => [(v1.pos, v1.nor), (v0.pos, v0.nor)],
        (true, false) => [(v0.pos, None), (v1.pos, None)],
        (false, false) => [(v1.pos, None), (v0.pos, None)],
    };
    match edge_face_map.get(&edge) {
        Some(j) => {
            face_adjacency[i].push(*j);
            face_adjacency[*j].push(i);
        }
        None => {
            edge_face_map.insert(edge, i);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn malformed_deserialized_faces_are_rejected_before_adjacency_building() {
        let faces = serde_json::from_value::<Faces>(serde_json::json!({
            "tri_faces": [],
            "quad_faces": [],
            "other_faces": [
                [],
                [
                    {"pos": 0, "uv": null, "nor": null},
                    {"pos": 9, "uv": null, "nor": null},
                    {"pos": 1, "uv": null, "nor": null}
                ]
            ]
        }));

        assert!(faces.is_err());
    }

    #[test]
    fn valid_deserialized_faces_keep_adjacency_total_over_bad_vertex_indices() {
        let faces: Faces = serde_json::from_value(serde_json::json!({
            "tri_faces": [[
                {"pos": 0, "uv": null, "nor": null},
                {"pos": 9, "uv": null, "nor": null},
                {"pos": 1, "uv": null, "nor": null}
            ]],
            "quad_faces": [],
            "other_faces": []
        }))
        .expect("three-vertex face representation is valid");

        assert_eq!(faces.face_adjacency(false), vec![Vec::<usize>::new()]);
    }
}
