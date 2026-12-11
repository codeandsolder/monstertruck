use super::{Point3, PolygonMesh, Vector3, hash};
use crate::spatial_hierarchy::{Bounds, SpatialHierarchy};
use derive_more::{Deref, DerefMut};
use monstertruck_topology::{GeometryAccess, Shell};
use robust::{Coord, Coord3D, orient2d, orient3d};
use std::borrow::Borrow;

#[cfg(test)]
use crate::{Faces, StandardAttributes};

#[derive(Clone, Copy, Debug)]
struct Ray {
    origin: Point3,
    direction: Vector3,
}

impl Ray {
    fn new(origin: Point3, direction: Vector3) -> Option<Self> {
        if ![origin.x, origin.y, origin.z]
            .into_iter()
            .all(f64::is_finite)
        {
            return None;
        }
        let d = normalized(direction)?;
        Some(Self {
            origin,
            direction: Vector3::new(d.x, d.y, d.z),
        })
    }

    /// The half-open projected edge convention resolves a ray through a
    /// shared trim without dropping both triangles or counting both. The
    /// cyclic projection basis is oriented toward the positive ray.
    fn includes_edge(self, start: Point3, end: Point3, sign: isize) -> bool {
        let direction = [self.direction.x, self.direction.y, self.direction.z];
        let major = [1, 2].into_iter().fold(0, |best, axis| {
            if direction[axis].abs() >= direction[best].abs() {
                axis
            } else {
                best
            }
        });
        let (mut horizontal, mut vertical) = ((major + 1) % 3, (major + 2) % 3);
        if direction[major] < 0.0 {
            std::mem::swap(&mut horizontal, &mut vertical);
        }
        let (start, end) = if sign > 0 { (start, end) } else { (end, start) };
        let Some(edge) = relative(end, start) else {
            return false;
        };
        let edge = [edge.x, edge.y, edge.z];
        let projected_sign = |axis| {
            orient2d(
                Coord { x: 0.0, y: 0.0 },
                Coord {
                    x: direction[major],
                    y: direction[axis],
                },
                Coord {
                    x: edge[major],
                    y: edge[axis],
                },
            ) * direction[major].signum()
        };
        let height = projected_sign(vertical);
        height > 0.0 || (height == 0.0 && projected_sign(horizontal) < 0.0)
    }
}

#[derive(Clone, Copy, Debug, Deref, DerefMut)]
struct Triangle([Point3; 3]);

/// Positive power-of-two normalization preserves determinant signs without
/// introducing a modeling length scale. Normalize each vector independently:
/// the signs of its homogeneous triple products do not depend on its length.
fn normalized(v: Vector3) -> Option<Coord3D<f64>> {
    const EXPONENT_MASK: u64 = 0x7ff0_0000_0000_0000;
    let magnitude = [v.x, v.y, v.z]
        .into_iter()
        .map(f64::abs)
        .try_fold(0.0_f64, |maximum, value| {
            value.is_finite().then_some(maximum.max(value))
        })?;
    if magnitude == 0.0 {
        return None;
    }
    let scale = f64::from_bits(magnitude.to_bits() & EXPONENT_MASK).max(f64::MIN_POSITIVE);
    Some(Coord3D {
        x: v.x / scale,
        y: v.y / scale,
        z: v.z / scale,
    })
}

fn relative(point: Point3, origin: Point3) -> Option<Coord3D<f64>> {
    let delta = point - origin;
    if [delta.x, delta.y, delta.z].into_iter().all(f64::is_finite) {
        normalized(delta)
    } else {
        // Subtracting two finite but opposite extreme coordinates can
        // overflow. Halving first preserves the homogeneous direction.
        normalized(point * 0.5 - origin * 0.5)
    }
}

impl Triangle {
    fn signed_crossing(self, ray: Ray) -> isize {
        let direction = Coord3D {
            x: ray.direction.x,
            y: ray.direction.y,
            z: ray.direction.z,
        };
        let [Some(a), Some(b), Some(c)] = self.0.map(|point| relative(point, ray.origin)) else {
            return 0;
        };
        let zero = Coord3D {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        };
        // Barycentric numerators of the line/triangle intersection. Their
        // common sign is also the signed crossing orientation. Testing
        // signs avoids an ill-conditioned inverse and never discards a
        // small triangle simply because its area is below a length epsilon.
        let weights = [
            orient3d(b, c, direction, zero),
            orient3d(c, a, direction, zero),
            orient3d(a, b, direction, zero),
        ];
        let sign = if weights.iter().all(|&w| w.is_finite() && w >= 0.0)
            && weights.iter().any(|&w| w > 0.0)
        {
            1
        } else if weights.iter().all(|&w| w.is_finite() && w <= 0.0)
            && weights.iter().any(|&w| w < 0.0)
        {
            -1
        } else {
            return 0;
        };
        // Orient all projected triangles consistently for the half-open
        // rule. Transverse neighbors include a shared edge exactly once;
        // tangent neighbors include both or neither and cancel by sign.
        for (index, &weight) in weights.iter().enumerate() {
            if weight == 0.0
                && !ray.includes_edge(self[(index + 1) % 3], self[(index + 2) % 3], sign)
            {
                return 0;
            }
        }
        let distance_numerator = orient3d(a, b, c, zero);
        if distance_numerator.is_finite()
            && ((sign > 0 && distance_numerator > 0.0) || (sign < 0 && distance_numerator < 0.0))
        {
            sign
        } else {
            0
        }
    }
}

// Preserve the polygon fan of the original crossing implementation, rather
// than substituting a different triangulation for nontriangular faces.
fn triangles(mesh: &PolygonMesh) -> impl Iterator<Item = Triangle> + '_ {
    mesh.face_iter().flat_map(move |face| {
        (2..face.len()).map(move |index| {
            Triangle([
                mesh.positions()[face[0].pos],
                mesh.positions()[face[index - 1].pos],
                mesh.positions()[face[index].pos],
            ])
        })
    })
}

type RayBounds = Bounds<3>;

impl RayBounds {
    // Conservatively round each subtraction and division outward. Do not
    // add a geometric tolerance or exclude tangent/parallel boundary rays:
    // the unchanged triangle intersection test makes the final decision.
    fn intersects(self, ray: Ray) -> bool {
        let mut enter = 0.0_f64;
        let mut exit = f64::INFINITY;
        for axis in 0..3 {
            let origin = ray.origin[axis];
            let direction = ray.direction[axis];
            if direction == 0.0 {
                if origin < self.low[axis] || origin > self.high[axis] {
                    return false;
                }
                continue;
            }
            let low = (self.low[axis] - origin).next_down();
            let high = (self.high[axis] - origin).next_up();
            let (near, far) = if direction > 0.0 {
                (low / direction, high / direction)
            } else {
                (high / direction, low / direction)
            };
            enter = enter.max(near.next_down());
            exit = exit.min(far.next_up());
            if enter > exit {
                return false;
            }
        }
        true
    }
}

#[derive(Clone, Copy, Debug)]
struct OrientedTriangle {
    triangle: Triangle,
    sign: isize,
    bounds: RayBounds,
}

/// Immutable spatial index for repeated signed ray queries.
///
/// Each input mesh contributes its original fan triangles and topological
/// orientation. The index changes only candidate discovery; crossing and
/// winding use the same narrow-phase test as `PolygonMesh`.
#[derive(Clone, Debug)]
pub struct SignedRayIndex {
    triangles: Vec<OrientedTriangle>,
    hierarchy: Option<SpatialHierarchy<3>>,
}

impl SignedRayIndex {
    /// Build an owned index from oriented meshes. A false orientation
    /// subtracts that mesh's original winding contribution.
    #[must_use = "retain the spatial ray index before querying signed mesh crossings"]
    pub fn new<M: Borrow<PolygonMesh>>(meshes: impl IntoIterator<Item = (M, bool)>) -> Self {
        let mut entries = Vec::new();
        let mut finite = true;
        for (mesh, forward) in meshes {
            Self::append_mesh(&mut entries, &mut finite, mesh.borrow(), forward);
        }
        Self::from_entries(entries, finite)
    }

    /// Builds the index directly from a tessellated shell without cloning its meshes.
    ///
    /// Returns `None` if any face lacks a tessellation.
    #[must_use = "retain the spatial ray index before querying signed mesh crossings"]
    pub fn from_shell<C>(shell: &Shell<Point3, C, Option<PolygonMesh>>) -> Option<Self> {
        let mut entries = Vec::new();
        let mut finite = true;
        for face in shell {
            face.with_geometry(|surface| {
                let mesh = surface.as_ref()?;
                Self::append_mesh(&mut entries, &mut finite, mesh, face.orientation());
                Some(())
            })?;
        }
        Some(Self::from_entries(entries, finite))
    }

    fn append_mesh(
        entries: &mut Vec<OrientedTriangle>,
        finite: &mut bool,
        mesh: &PolygonMesh,
        forward: bool,
    ) {
        let sign = if forward { 1 } else { -1 };
        for triangle in triangles(mesh) {
            *finite &= triangle
                .iter()
                .all(|p| (0..3).all(|axis| p[axis].is_finite()));
            entries.push(OrientedTriangle {
                triangle,
                sign,
                bounds: RayBounds::from_points(triangle.0.map(|p| [p.x, p.y, p.z])),
            });
        }
    }

    fn from_entries(mut entries: Vec<OrientedTriangle>, finite: bool) -> Self {
        let hierarchy = finite.then(|| SpatialHierarchy::new(&mut entries, |entry| entry.bounds));
        Self {
            triangles: entries,
            hierarchy,
        }
    }

    fn sum_triangles(entries: &[OrientedTriangle], ray: Ray) -> isize {
        entries
            .iter()
            .map(|entry| entry.sign * entry.triangle.signed_crossing(ray))
            .sum()
    }

    /// Count signed crossings of a positive ray. A zero or nonfinite ray
    /// cannot produce a crossing; nonfinite mesh bounds disable indexing.
    #[must_use = "use the signed crossing count when classifying a point against the mesh"]
    pub fn signed_crossing_faces(&self, point: Point3, ray_direction: Vector3) -> isize {
        let Some(ray) = Ray::new(point, ray_direction) else {
            return 0;
        };
        let Some(hierarchy) = self.hierarchy.as_ref() else {
            return Self::sum_triangles(&self.triangles, ray);
        };
        let mut total = 0;
        hierarchy.all_matching(
            |bounds| bounds.intersects(ray),
            |range| {
                total += Self::sum_triangles(&self.triangles[range], ray);
                true
            },
        );
        total
    }
}

/// whether a point is in a domain rounded by a closed polygon.
pub trait IncludingPointInDomain {
    /// Count signed number of faces crossing ray with origin `point` and direction `ray_direction`.
    /// Counter increase if the dot product of the ray and the normal of a face is positive,
    /// and decrease if it is negative.
    ///
    /// # Examples
    /// ```
    /// use monstertruck_meshing::prelude::*;
    /// let simplex = PolygonMesh::new(
    ///     StandardAttributes {
    ///         positions: vec![
    ///             Point3::new(0.0, 0.0, 0.0),
    ///             Point3::new(1.0, 0.0, 0.0),
    ///             Point3::new(0.0, 1.0, 0.0),
    ///             Point3::new(0.0, 0.0, 1.0),
    ///         ],
    ///         ..Default::default()
    ///     },
    ///     Faces::from_iter(vec![
    ///         [0, 2, 1],
    ///         [0, 1, 3],
    ///         [0, 3, 2],
    ///         [1, 2, 3],
    ///     ]),
    /// ).expect("fixture mesh is valid");
    ///
    /// assert_eq!(simplex.signed_crossing_faces(Point3::new(0.1, 0.1, 0.1), Vector3::unit_x()), 1);
    /// assert_eq!(simplex.signed_crossing_faces(Point3::new(-0.1, 0.1, 0.1), Vector3::unit_x()), 0);
    /// ```
    fn signed_crossing_faces(&self, point: Point3, ray_direction: Vector3) -> isize;
    /// whether `point` is in a domain rounded by a closed polygon.
    ///
    /// # Examples
    /// ```
    /// use monstertruck_meshing::prelude::*;
    /// let simplex = PolygonMesh::new(
    ///     StandardAttributes {
    ///         positions: vec![
    ///             Point3::new(0.0, 0.0, 0.0),
    ///             Point3::new(1.0, 0.0, 0.0),
    ///             Point3::new(0.0, 1.0, 0.0),
    ///             Point3::new(0.0, 0.0, 1.0),
    ///         ],
    ///         ..Default::default()
    ///     },
    ///     Faces::from_iter(vec![
    ///         [0, 2, 1],
    ///         [0, 1, 3],
    ///         [0, 3, 2],
    ///         [1, 2, 3],
    ///     ]),
    /// ).expect("fixture mesh is valid");
    ///
    /// assert!(simplex.inside(Point3::new(0.1, 0.1, 0.1)));
    /// assert!(!simplex.inside(Point3::new(-0.1, 0.1, 0.1)));
    /// ```
    fn inside(&self, point: Point3) -> bool;
}

impl IncludingPointInDomain for PolygonMesh {
    fn signed_crossing_faces(&self, point: Point3, ray_direction: Vector3) -> isize {
        let Some(ray) = Ray::new(point, ray_direction) else {
            return 0;
        };
        triangles(self)
            .map(|triangle| triangle.signed_crossing(ray))
            .sum()
    }
    fn inside(&self, point: Point3) -> bool {
        let dir = hash::take_one_unit(point);
        self.signed_crossing_faces(point, dir) >= 1
    }
}

#[test]
fn inside100() {
    let positions = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    let faces: Faces = vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        .into_iter()
        .collect();
    let simplex = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        faces,
    )
    .expect("fixture mesh is valid");

    for _ in 0..100 {
        assert!(simplex.inside(Point3::new(0.1, 0.1, 0.1)));
        assert!(!simplex.inside(Point3::new(-0.1, 0.1, 0.1)));
    }
}

#[test]
fn signed_winding_is_invariant_under_length_and_ray_scaling() {
    // All four triangles are below the historical fixed determinant cutoff
    // at small scale. The topology and winding nevertheless remain the same.
    for scale in [1.0e-150, 1.0e-12, 1.0e-3, 1.0, 1.0e12, 1.0e150] {
        let positions = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(scale, 0.0, 0.0),
            Point3::new(0.0, scale, 0.0),
            Point3::new(0.0, 0.0, scale),
        ]
        .to_vec();
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]),
        )
        .expect("closed tetrahedron");
        let index = SignedRayIndex::new([(&mesh, true)]);
        let reversed = SignedRayIndex::new([(&mesh, false)]);
        let inside = Point3::new(0.1 * scale, 0.2 * scale, 0.3 * scale);
        let outside = Point3::new(-0.2 * scale, 0.2 * scale, 0.3 * scale);
        for direction_scale in [1.0e-150, 1.0, 1.0e150] {
            for axis in [
                Vector3::new(1.0, 0.17, -0.23),
                Vector3::new(-1.0, 0.0, 0.0),
                Vector3::new(0.0, 0.0, 1.0),
            ] {
                let direction = axis * direction_scale;
                assert_eq!(
                    mesh.signed_crossing_faces(inside, direction),
                    1,
                    "inside scale={scale} direction={direction:?}"
                );
                assert_eq!(index.signed_crossing_faces(inside, direction), 1);
                assert_eq!(reversed.signed_crossing_faces(inside, direction), -1);
                assert_eq!(index.signed_crossing_faces(outside, direction), 0);
            }
        }
    }
}

#[test]
fn shared_edges_and_vertices_contribute_exactly_one_transverse_crossing() {
    let positions = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    let mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        Faces::from_iter([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]),
    )
    .expect("closed tetrahedron");
    let index = SignedRayIndex::new([(&mesh, true)]);
    let inside = Point3::new(0.25, 0.25, 0.25);
    for direction in [
        Vector3::new(-1.0, -1.0, 0.0),  // shared edge
        Vector3::new(-1.0, -1.0, -1.0), // shared vertex
        Vector3::new(3.0, -1.0, -1.0),  // opposite vertex
    ] {
        assert_eq!(
            mesh.signed_crossing_faces(inside, direction),
            1,
            "direction={direction:?}"
        );
        assert_eq!(index.signed_crossing_faces(inside, direction), 1);
    }
    let through_vertex = Point3::new(-0.25, -0.25, -0.25);
    assert_eq!(
        index.signed_crossing_faces(through_vertex, Vector3::new(1.0, 1.0, 1.0)),
        0
    );
    // A tangent touches the edge x=y=0 without entering the tetrahedron.
    assert_eq!(
        index.signed_crossing_faces(Point3::new(-0.25, 0.25, 0.25), Vector3::new(1.0, -1.0, 0.0)),
        0
    );
}

#[test]
fn indexed_winding_matches_exhaustive_polygon_fans() {
    let cube = |origin: Point3, scale: f64| {
        let positions = [
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [1., 0., 1.],
            [1., 1., 1.],
            [0., 1., 1.],
        ]
        .map(|[x, y, z]| origin + Vector3::new(x, y, z) * scale)
        .to_vec();
        let faces = Faces::from_iter([
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ]);
        PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            faces,
        )
        .expect("quad faces")
    };
    let meshes = (0..12)
        .map(|i| {
            let x = f64::from(i);
            (cube(Point3::new(2. * x, x.sin(), 0.), 1.0), i % 3 != 0)
        })
        .collect::<Vec<_>>();
    let index = SignedRayIndex::new(meshes.iter().map(|(mesh, forward)| (mesh, *forward)));
    assert!(index.hierarchy.is_some());
    let directions = [
        Vector3::unit_x(),
        -Vector3::unit_x(),
        Vector3::unit_y(),
        -Vector3::unit_z(),
        Vector3::new(1., 0.17, -0.29),
        Vector3::new(-0.75, 0.5, 0.21),
        Vector3::new(1e-300, 0., 1.),
        Vector3::new(0., 0., 0.),
    ];
    let origins = (-12..=72)
        .flat_map(|i| {
            let x = f64::from(i) * 0.4;
            [
                Point3::new(x, 0.23, 0.45),
                Point3::new(x, -0.3, 0.),
                Point3::new(x, 0.81, 1.0),
            ]
        })
        .chain([
            Point3::new(1e150, 1e150, 1e150),
            Point3::new(f64::NAN, 0., 0.),
        ]);
    for point in origins {
        for direction in directions {
            let expected = meshes
                .iter()
                .map(|(mesh, forward)| {
                    mesh.signed_crossing_faces(point, direction) * if *forward { 1 } else { -1 }
                })
                .sum::<isize>();
            assert_eq!(
                index.signed_crossing_faces(point, direction),
                expected,
                "{point:?} {direction:?}"
            );
        }
    }
    let empty = SignedRayIndex::new(std::iter::empty::<(&PolygonMesh, bool)>());
    assert_eq!(
        empty.signed_crossing_faces(Point3::new(0., 0., 0.), Vector3::unit_x()),
        0
    );
}

/// Benchmark the complete public index build, including gathering its native
/// triangle records. The same fixture can be run against previous revisions.
#[test]
#[ignore = "release-only signed ray index timing"]
fn benchmark_signed_ray_hierarchy_build() -> anyhow::Result<()> {
    use std::{hint::black_box, time::Instant};
    let mut positions = Vec::new();
    let mut faces = Vec::new();
    for layer in 0..64 {
        for row in 0..64 {
            for col in 0..64 {
                let x = f64::mul_add(f64::from(row).sin(), 0.25, f64::from(col));
                let y = f64::mul_add(f64::from(layer).cos(), 0.25, f64::from(row));
                let z = f64::mul_add(f64::from(col).sin(), 0.25, f64::from(layer));
                let start = positions.len();
                positions.extend([
                    Point3::new(x, y, z),
                    Point3::new(x + 0.4, y, z + 0.2),
                    Point3::new(x, y + 0.4, z + 0.1),
                ]);
                faces.push([start, start + 1, start + 2]);
            }
        }
    }
    // Deterministic permutation makes build measurements independent of
    // trivially sorted input; the actual narrow phase keeps original fans.
    let count = faces.len();
    for i in 0..count {
        faces.swap(
            i,
            (i.wrapping_mul(2_654_435_761_usize).wrapping_add(17)) % count,
        );
    }
    let mesh = PolygonMesh::new(
        StandardAttributes {
            positions,
            ..Default::default()
        },
        Faces::from_iter(faces),
    )?;
    for round in 0..4 {
        let start = Instant::now();
        let index = SignedRayIndex::new([(black_box(&mesh), true)]);
        let build = start.elapsed();
        let start = Instant::now();
        let checksum = (0..128)
            .map(|i| {
                let p = Point3::new(f64::from(i % 64) + 0.1, f64::from(i / 2) + 0.12, -1.0);
                index.signed_crossing_faces(black_box(p), Vector3::new(0.013, 0.029, 1.0))
            })
            .sum::<isize>();
        eprintln!(
            "triangles={count} round={round} build={build:?} queries={:?} checksum={checksum}",
            start.elapsed()
        );
        black_box(index);
    }
    Ok(())
}
