use super::{EuclideanSpace, Point3, PolygonMesh, PolylineCurve, Vector4};
use array_macro::array;
use itertools::Either;
use monstertruck_topology::{GeometryAccess, Shell};

/// Calculate the volume and the center of gravity of mesh.
pub trait CalcVolume {
    /// Returns the volume of the mesh if the mesh is closed.
    ///
    /// # Details
    /// More strictly, it returns the integral value of `xdydz`. Because of the linearity of this operation,
    /// if multiple meshes represent a single closed geometry, the overall volume can be calculated by computing
    /// this value for each and adding them together.
    ///
    /// # Examples
    /// ```
    /// // The regular trihedron in the unit sphere.
    /// use monstertruck_meshing::prelude::*;
    /// let a = 1.0 / f64::sqrt(3.0);
    /// let positions = vec![
    ///     Point3::new(-a, -a, -a),    
    ///     Point3::new(a, a, -a),    
    ///     Point3::new(a, -a, a),    
    ///     Point3::new(-a, a, a),    
    /// ];
    /// let attrs = StandardAttributes {
    ///     positions,
    ///     ..Default::default()
    /// };
    /// let faces = Faces::from_iter(&[
    ///     [0, 1, 2],
    ///     [1, 3, 2],
    ///     [1, 0, 3],
    ///     [0, 2, 3],
    /// ]);
    /// let polygon = PolygonMesh::new(attrs, faces).expect("valid example mesh");
    /// assert_near!(polygon.volume(), 8.0 * f64::sqrt(3.0) / 27.0);
    /// ```
    /// ```
    /// // Cube with a hollow inside, defined by two boundaries.
    /// use monstertruck_meshing::prelude::*;
    /// let positions0 = vec![
    ///     Point3::new(0.0, 0.0, 0.0),
    ///     Point3::new(3.0, 0.0, 0.0),
    ///     Point3::new(0.0, 3.0, 0.0),
    ///     Point3::new(0.0, 0.0, 3.0),
    ///     Point3::new(0.0, 3.0, 3.0),
    ///     Point3::new(3.0, 0.0, 3.0),
    ///     Point3::new(3.0, 3.0, 0.0),
    ///     Point3::new(3.0, 3.0, 3.0),
    /// ];
    /// let attrs0 = StandardAttributes {
    ///     positions: positions0,
    ///     ..Default::default()
    /// };
    /// let faces0 = Faces::from_iter(&[
    ///     [0, 2, 6, 1],
    ///     [0, 1, 5, 3],
    ///     [1, 6, 7, 5],
    ///     [6, 2, 4, 7],
    ///     [2, 0, 3, 4],
    ///     [3, 5, 7, 4],
    /// ]);
    /// let polygon0 = PolygonMesh::new(attrs0, faces0).expect("valid example mesh");
    /// let positions1 = vec![
    ///     Point3::new(1.0, 1.0, 1.0),
    ///     Point3::new(2.0, 1.0, 1.0),
    ///     Point3::new(1.0, 2.0, 1.0),
    ///     Point3::new(1.0, 1.0, 2.0),
    ///     Point3::new(1.0, 2.0, 2.0),
    ///     Point3::new(2.0, 1.0, 2.0),
    ///     Point3::new(2.0, 2.0, 1.0),
    ///     Point3::new(2.0, 2.0, 2.0),
    /// ];
    /// let attrs1 = StandardAttributes {
    ///     positions: positions1,
    ///     ..Default::default()
    /// };
    /// let faces1 = Faces::from_iter(&[
    ///     [1, 6, 2, 0],
    ///     [3, 5, 1, 0],
    ///     [5, 7, 6, 1],
    ///     [7, 4, 2, 6],
    ///     [4, 3, 0, 2],
    ///     [4, 7, 5, 3],
    /// ]);
    /// let polygon1 = PolygonMesh::new(attrs1, faces1).expect("valid example mesh");
    /// // We consider the solid defined by two boundaries(polygon0 and polygon1).
    /// // The volume will be calculated by `position0.volume() + position1.volume()`.
    /// assert_near!(polygon0.volume() + polygon1.volume(), 26.0);
    /// ```
    fn volume(&self) -> f64;
    /// Returns the center of gravity of the mesh by homogeneous coordinate if the mesh is closed.
    ///
    /// # Details
    /// More strictly, it returns the integral value of `(1/2 x^2 dydz, 1/2 y^2dzdx, 1/2 z^2 dxdy, xdydz)`.
    /// Because of the linearity of this operation, if multiple meshes represent a single closed geometry,
    /// the overall volume can be calculated by computing this value for each and adding them together.
    ///
    /// # Examples
    /// ```
    /// // The triangular prism
    /// use monstertruck_meshing::prelude::*;
    /// let positions = vec![
    ///     Point3::new(0.0, 0.0, 0.0),    
    ///     Point3::new(2.0, 5.0, 0.0),    
    ///     Point3::new(-5.0, 1.0, 0.0),    
    ///     Point3::new(0.0, 0.0, 2.0),    
    ///     Point3::new(2.0, 5.0, 2.0),    
    ///     Point3::new(-5.0, 1.0, 2.0),    
    /// ];
    /// let attrs = StandardAttributes {
    ///     positions,
    ///     ..Default::default()
    /// };
    /// let faces = Faces::from_iter(&[
    ///     [2, 1, 0].as_slice(),
    ///     &[0, 1, 4, 3],
    ///     &[1, 2, 5, 4],
    ///     &[2, 0, 3, 5],
    ///     &[3, 4, 5],
    /// ]);
    /// let polygon = PolygonMesh::new(attrs, faces).expect("valid example mesh");
    /// let homog = polygon.center_of_gravity();
    /// assert_near!(homog.to_point(), Point3::new(-1.0, 2.0, 1.0));
    /// ```
    fn center_of_gravity(&self) -> Vector4;
}

impl CalcVolume for PolygonMesh {
    fn volume(&self) -> f64 { point_triangles(self).fold(0.0, volume_integral) / 6.0 }
    fn center_of_gravity(&self) -> Vector4 {
        let arr = point_triangles(self).fold([0.0; 4], |sum, [p, q, r]| {
            let det = array![i => {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                f64::mul_add(r[j] - p[j], -(q[k] - p[k]), (q[j] - p[j]) * (r[k] - p[k]))
            }; 3];
            let vals = array![i => {
                let s = p[i] + q[i] + r[i];
                f64::mul_add(r[i], -p[i], f64::mul_add(q[i], -r[i], f64::mul_add(p[i], -q[i], s * s)))
            }; 3];
            let res = array![i => f64::mul_add(vals[i], det[i], sum[i]); 3];
            let res3 = f64::mul_add(p.x + q.x + r.x, det[0], sum[3]);
            [res[0], res[1], res[2], res3]
        });
        Vector4::new(arr[0] / 24.0, arr[1] / 24.0, arr[2] / 24.0, arr[3] / 6.0)
    }
}

fn point_triangles(poly: &PolygonMesh) -> impl Iterator<Item = [Point3; 3]> + '_ {
    poly.faces()
        .triangle_iter()
        .map(|faces| array![i => poly.positions()[faces[i].pos]; 3])
}

fn volume_integral(sum: f64, [p, q, r]: [Point3; 3]) -> f64 {
    f64::mul_add(
        p.x + q.x + r.x,
        f64::mul_add(r.y - p.y, -(q.z - p.z), (q.y - p.y) * (r.z - p.z)),
        sum,
    )
}

// Traverse exactly the same fan as an oriented mesh, including reversed
// n-gons: simply negating the forward fan could change a nonplanar quad's
// triangulation. Translate each point without building a translated mesh.
fn accumulate_oriented_volume(
    mesh: &PolygonMesh,
    origin: Point3,
    forward: bool,
    mut sum: f64,
) -> Option<f64> {
    for face in mesh.face_iter() {
        let corners = if forward {
            Either::Left(face.iter())
        } else {
            Either::Right(face.iter().rev())
        };
        let mut points = corners.map(|vertex| {
            mesh.positions()
                .get(vertex.pos)
                .map(|point| *point - origin.to_vec())
        });
        let Some(first) = points.next() else {
            continue;
        };
        let Some(previous) = points.next() else {
            continue;
        };
        let first = first?;
        let mut previous = previous?;
        for next in points {
            let next = next?;
            sum = volume_integral(sum, [first, previous, next]);
            previous = next;
        }
    }
    Some(sum)
}

/// Signed volume integral of a complete tessellated shell in a local coordinate
/// frame, without aggregating its face meshes or copying vertex attributes.
///
/// Returns no value for a missing tessellation, an invalid position reference,
/// or a shell without positions. As with `CalcVolume`, the result is a volume
/// only for a closed shell.
#[must_use = "the signed shell volume or missing-mesh indication must be observed"]
pub fn signed_shell_volume<C>(shell: &Shell<Point3, C, Option<PolygonMesh>>) -> Option<f64> {
    let mut origin = None;
    let mut sum = 0.0;
    for face in shell {
        sum = face.with_geometry(|mesh| {
            let mesh = mesh.as_ref()?;
            if origin.is_none() {
                origin = mesh.positions().first().copied();
            }
            if let Some(origin) = origin {
                accumulate_oriented_volume(mesh, origin, face.orientation(), sum)
            } else {
                mesh.faces().is_empty().then_some(sum)
            }
        })?;
    }
    origin.map(|_| sum / 6.0)
}

impl CalcVolume for monstertruck_topology::Solid<Point3, PolylineCurve<Point3>, PolygonMesh> {
    fn volume(&self) -> f64 {
        self.face_iter()
            .map(|face| {
                let volume = face.with_geometry(CalcVolume::volume);
                if face.orientation() { volume } else { -volume }
            })
            .sum::<f64>()
    }
    fn center_of_gravity(&self) -> Vector4 {
        self.face_iter()
            .map(|face| {
                let center = face.with_geometry(CalcVolume::center_of_gravity);
                if face.orientation() { center } else { -center }
            })
            .sum::<Vector4>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_mesh::{Faces, StandardAttributes};
    use monstertruck_topology::Face;

    fn patch(
        positions: Vec<Point3>,
        faces: Faces,
    ) -> Result<Face<Point3, (), Option<PolygonMesh>>, Box<dyn std::error::Error>> {
        Ok(Face::new(
            Vec::new(),
            Some(PolygonMesh::new(
                StandardAttributes {
                    positions,
                    ..Default::default()
                },
                faces,
            )?),
        )?)
    }

    #[test]
    fn signed_shell_volume_preserves_closed_shell_winding_at_large_translation()
    -> Result<(), Box<dyn std::error::Error>> {
        let origin = Point3::new(1.0e12, -1.0e12, 1.0e12);
        let positions = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
            .map(|[x, y, z]| Point3::new(origin.x + x, origin.y + y, origin.z + z));
        let faces = [[0usize, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
        let mut shell = Shell::new();
        for indices in faces {
            shell.push(patch(positions.to_vec(), Faces::from_iter([indices]))?);
        }
        let volume = signed_shell_volume(&shell).ok_or("complete shell")?;
        assert!((volume - 1.0 / 6.0).abs() < 1.0e-12);
        for face in &mut *shell {
            face.invert();
        }
        let volume = signed_shell_volume(&shell).ok_or("complete reversed shell")?;
        assert!((volume + 1.0 / 6.0).abs() < 1.0e-12);
        shell.push(Face::new(Vec::new(), None)?);
        assert!(signed_shell_volume(&shell).is_none());
        Ok(())
    }

    #[test]
    fn reversed_nonplanar_quad_uses_reversed_fan_not_forward_fan()
    -> Result<(), Box<dyn std::error::Error>> {
        let positions = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 1.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 1.0),
        ];
        let mut face = patch(positions, Faces::from_iter([[0usize, 1, 2, 3]]))?;
        let forward = face
            .with_geometry(|mesh| mesh.as_ref().map(CalcVolume::volume))
            .ok_or("mesh")?;
        face.invert();
        let expected = face
            .with_geometry(|mesh| {
                mesh.as_ref().map(|mesh| {
                    use monstertruck_mesh::Invertible;
                    mesh.inverse().volume()
                })
            })
            .ok_or("mesh")?;
        let actual = signed_shell_volume(&Shell::from(vec![face])).ok_or("shell")?;
        assert!((actual - expected).abs() < 1.0e-12);
        assert!((actual + forward).abs() > 1.0e-12);
        Ok(())
    }
}
