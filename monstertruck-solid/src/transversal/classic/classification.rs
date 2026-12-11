//! Geometric inside/outside and coincident-face classification.

use super::{
    AltRegion, BooleanTolerance, EuclideanSpace, Face, InnerSpace, Invertible, MeshableShape,
    MeshableSurface, MetricSpace, ParametricSurface3D, Point2, Point3, PolyShell, PolygonMesh,
    PolylineableCurve, SearchNearestParameter, ShapeOpsCurve, ShapeOpsSurface, Shell,
    SignedRayIndex, SurfaceParameter, Vector3, divide_face, hash, loops_store,
};

/// Snapshot the tessellated operand once for every repeated ray query.
#[derive(Clone, Debug)]
pub(super) struct WindingClassifier(Option<SignedRayIndex>);

impl WindingClassifier {
    pub(super) fn new(poly_shell: &PolyShell) -> Self {
        // Retain failure on any missing polygon, as in the exhaustive scan.
        let meshes = poly_shell
            .iter()
            .map(|face| Some((face.surface()?, face.orientation())))
            .collect::<Option<Vec<_>>>();
        Self(meshes.map(SignedRayIndex::new))
    }

    /// Several deterministic ray directions avoid a single degenerate ray
    /// deciding the classification, preserving signed material winding.
    pub(super) fn inside(&self, point: Point3) -> Option<bool> {
        let index = self.0.as_ref()?;
        let offsets = [
            Vector3::new(0.0, 0.0, 0.0),
            Vector3::new(0.613, -0.271, 0.149),
            Vector3::new(-0.347, 0.509, -0.221),
            Vector3::new(0.193, 0.401, 0.577),
            Vector3::new(-0.433, -0.127, 0.389),
        ];
        let inside = offsets
            .into_iter()
            .filter(|offset| {
                let direction = hash::take_one_unit(point + *offset);
                index.signed_crossing_faces(point, direction) >= 1
            })
            .count();
        Some(inside > offsets.len() / 2)
    }
}

/// Select the UV centroids of existing tessellation triangles. These
/// coordinates belong to the original absolute surface, even on an inverted
/// face; a 3D chord centroid need not lie on a curved carrier.
pub(super) fn sample_parameters_on_polygon(polygon: &PolygonMesh, tol: f64) -> Vec<Point2> {
    const MAX_CLASSIFICATION_SAMPLES: usize = 9;
    let positions = polygon.positions();
    let coordinates = polygon.uv_coords();
    let minimum_triangle_area = BooleanTolerance::new(tol).area_floor;
    let mut candidates = polygon
        .faces()
        .triangle_iter()
        .filter_map(|triangle| {
            let [a, b, c] = triangle.map(|vertex| positions[vertex.pos]);
            let area2 = (b - a).cross(c - a).magnitude();
            if !area2.is_finite() || area2 <= minimum_triangle_area {
                return None;
            }
            let uv = |vertex: super::StandardVertex| coordinates.get(vertex.uv?).copied();
            let uv = (uv(triangle[0])? + uv(triangle[1])? + uv(triangle[2])?) / 3.0;
            if !uv.x.is_finite() || !uv.y.is_finite() {
                return None;
            }
            let chord_centroid = Point3::from_vec((a.to_vec() + b.to_vec() + c.to_vec()) / 3.0);
            Some((area2, chord_centroid, Point2::new(uv.x, uv.y)))
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|lhs, rhs| rhs.0.total_cmp(&lhs.0));
    if candidates.is_empty() {
        return Vec::new();
    }
    let mut selected = vec![candidates.swap_remove(0)];
    while selected.len() < MAX_CLASSIFICATION_SAMPLES && !candidates.is_empty() {
        let Some(next) = candidates
            .iter()
            .enumerate()
            .map(|(index, (_, point, _))| {
                let distance2 = selected
                    .iter()
                    .map(|(_, sample, _)| sample.distance2(*point))
                    .fold(f64::INFINITY, f64::min);
                (index, distance2)
            })
            .max_by(|lhs, rhs| lhs.1.total_cmp(&rhs.1))
            .map(|(index, _)| index)
        else {
            break;
        };
        selected.push(candidates.swap_remove(next));
    }
    selected.into_iter().map(|(_, _, uv)| uv).collect()
}

#[derive(Clone, Copy, Debug)]
pub(super) struct ClassificationWitness {
    pub(super) point: Point3,
    /// Unit normal toward the original face's exterior, if regular.
    pub(super) outward: Option<Vector3>,
}

fn evaluate_witnesses<S: ParametricSurface3D>(
    surface: &S,
    orientation: bool,
    parameters: &[Point2],
) -> Vec<ClassificationWitness> {
    parameters
        .iter()
        .filter_map(|uv| {
            let point = surface.evaluate(uv.x, uv.y);
            if !point.x.is_finite() || !point.y.is_finite() || !point.z.is_finite() {
                return None;
            }
            let normal = surface.normal(uv.x, uv.y);
            let length = normal.magnitude();
            let outward = (length.is_finite() && length > f64::EPSILON)
                .then(|| normal / length * if orientation { 1.0 } else { -1.0 });
            Some(ClassificationWitness { point, outward })
        })
        .collect()
}

fn sample_face_parameters<C, S>(face: &Face<Point3, C, S>, tol: f64) -> Option<Vec<Point2>>
where
    C: PolylineableCurve + Clone,
    S: MeshableSurface + Clone + SearchNearestParameter<SurfaceParameter, Point = Point3>, {
    let shell = Shell::from(vec![face.clone()]);
    let triangulated = shell.triangulation(BooleanTolerance::new(tol).mesh_seed);
    let parameters = triangulated
        .first()
        .and_then(Face::surface)
        .map_or_else(Vec::new, |polygon| {
            sample_parameters_on_polygon(&polygon, tol)
        });
    if parameters.is_empty() {
        // Missing polygons and zero-triangle meshes have the same meaning:
        // neither supplies an interior witness. The exact trim chart can
        // still describe a valid thin or two-edge region.
        return divide_face::sample_parameters_on_region(
            face.absolute_boundaries(),
            &face.surface(),
            tol,
        );
    }
    Some(parameters)
}

#[cfg(test)]
pub(super) fn sample_points_on_face<C, S>(
    face: &Face<Point3, C, S>,
    tol: f64,
) -> Option<Vec<Point3>>
where
    C: PolylineableCurve + Clone,
    S: MeshableSurface + Clone + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    Some(
        evaluate_witnesses(
            &face.surface(),
            face.orientation(),
            &sample_face_parameters(face, tol)?,
        )
        .into_iter()
        .map(|witness| witness.point)
        .collect(),
    )
}

/// Classify a divided cell in its original chart without re-tessellating
/// its intersection curves or re-inverting already known surface points.
pub(super) fn sample_region<C, S>(
    region: &super::faces_classification::BooleanRegion<Point3, C, S>,
    tol: f64,
) -> Option<Vec<ClassificationWitness>>
where
    C: PolylineableCurve + Clone,
    S: MeshableSurface + Clone + SearchNearestParameter<SurfaceParameter, Point = Point3>,
{
    let surface = region.surface();
    let existing = region.witness_parameters();
    let samples = if !existing.is_empty() {
        evaluate_witnesses(&surface, region.orientation(), existing)
    } else {
        let parameters = if let Some(face) = region.try_face() {
            sample_face_parameters(&face, tol)?
        } else {
            divide_face::sample_parameters_on_region(region.absolute_boundaries(), &surface, tol)?
        };
        evaluate_witnesses(&surface, region.orientation(), &parameters)
    };
    (!samples.is_empty()).then_some(samples)
}

fn strict_majority(inside: usize, outside: usize) -> Option<bool> {
    match inside.cmp(&outside) {
        std::cmp::Ordering::Greater => Some(true),
        std::cmp::Ordering::Less => Some(false),
        std::cmp::Ordering::Equal => None,
    }
}

pub(super) fn classify_points_inside(
    winding: &WindingClassifier,
    points: impl IntoIterator<Item = Point3>,
) -> Option<bool> {
    let (inside, outside) =
        points
            .into_iter()
            .try_fold((0usize, 0usize), |(inside, outside), point| {
                if winding.inside(point)? {
                    Some((inside + 1, outside))
                } else {
                    Some((inside, outside + 1))
                }
            })?;
    strict_majority(inside, outside)
}

/// For a face coincident with the other solid's boundary, unshifted ray
/// winding is undefined. Accept only witnesses that all prove the *same*
/// opposing inside/outside states on the two material sides of this face.
/// Independently require stability at two offsets; a missed SSI partition
/// remains inconclusive when its witnesses have different side relations.
/// The returned pair is (source exterior, source interior).
pub(super) fn unanimous_boundary_contact_sides(
    winding: &WindingClassifier,
    samples: &[ClassificationWitness],
    tol: f64,
) -> Option<[bool; 2]> {
    let shift = BooleanTolerance::new(tol).classifier_offset;
    if !shift.is_finite() || shift <= 0.0 || samples.is_empty() {
        return None;
    }
    let sides = samples.iter().map(|sample| {
        let outward = sample.outward?;
        let point = sample.point;
        let classify_pair = |scale| {
            let delta = outward * (shift * scale);
            Some([
                winding.inside(point + delta)?,
                winding.inside(point - delta)?,
            ])
        };
        let first = classify_pair(1.0)?;
        (classify_pair(2.0)? == first).then_some(first)
    });
    unanimous_opposing_sides(sides)
}

/// Reject mixed witnesses, missing ray votes, and points that do not straddle
/// the target boundary. A contact is not certified by a majority.
fn unanimous_opposing_sides(
    votes: impl IntoIterator<Item = Option<[bool; 2]>>,
) -> Option<[bool; 2]> {
    let mut votes = votes.into_iter();
    let first = votes.next()??;
    if first[0] == first[1] {
        return None;
    }
    votes.try_fold(first, |expected, current| {
        (current? == expected).then_some(expected)
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum FaceRelation {
    Inside,
    Outside,
    CoincidentSameFacing,
}

fn unique_relation(inside: usize, outside: usize, coincident: usize) -> Option<FaceRelation> {
    let max = inside.max(outside).max(coincident);
    let winners =
        usize::from(inside == max) + usize::from(outside == max) + usize::from(coincident == max);
    if max == 0 || winners != 1 {
        return None;
    }
    Some(if inside == max {
        FaceRelation::Inside
    } else if outside == max {
        FaceRelation::Outside
    } else {
        FaceRelation::CoincidentSameFacing
    })
}

pub(super) fn classify_samples_relation(
    winding: &WindingClassifier,
    samples: &[ClassificationWitness],
    tol: f64,
) -> Option<FaceRelation> {
    let offset = BooleanTolerance::new(tol).classifier_offset;
    let (inside, outside, coincident) = samples.iter().try_fold(
        (0usize, 0usize, 0usize),
        |(inside, outside, coincident), sample| {
            let point = sample.point;
            let Some(normal) = sample.outward else {
                let is_inside = winding.inside(point)?;
                return Some((
                    inside + usize::from(is_inside),
                    outside + usize::from(!is_inside),
                    coincident,
                ));
            };
            let outward_inside = winding.inside(point + normal * offset)?;
            let inward_inside = winding.inside(point - normal * offset)?;
            if outward_inside {
                Some((inside + 1, outside, coincident))
            } else if inward_inside {
                Some((inside, outside, coincident + 1))
            } else {
                Some((inside, outside + 1, coincident))
            }
        },
    )?;
    unique_relation(inside, outside, coincident)
}

pub(super) fn planar_partition_same_facing<C: ShapeOpsCurve<S>, S: ShapeOpsSurface>(
    region: &AltRegion<C, S>,
    candidate: &loops_store::PlanarMesh<'_>,
    other_regions: &[AltRegion<C, S>],
    other_poly: &[Option<loops_store::PlanarMesh<'_>>],
    tol: f64,
) -> Option<bool> {
    let representative =
        match loops_store::direct_planar_face_match(candidate, other_poly, tol).ok()? {
            Some(index) => index,
            None => {
                loops_store::single_face_matches_planar_partition(candidate, other_poly, tol)
                    .ok()??
                    .representative
            }
        };
    let other = other_regions.get(representative)?;
    let point = other
        .absolute_boundaries()
        .first()?
        .vertex_iter()
        .next()?
        .point();
    let mut lhs = region.surface();
    if !region.orientation() {
        lhs.invert();
    }
    let mut rhs = other.surface();
    if !other.orientation() {
        rhs.invert();
    }
    let (lhs_u, lhs_v) = lhs
        .search_parameter(point, None, 100)
        .or_else(|| lhs.search_nearest_parameter(point, None, 100))?;
    let (rhs_u, rhs_v) = rhs
        .search_parameter(point, None, 100)
        .or_else(|| rhs.search_nearest_parameter(point, None, 100))?;
    Some(lhs.normal(lhs_u, lhs_v).dot(rhs.normal(rhs_u, rhs_v)) > 0.0)
}

#[cfg(test)]
mod vote_tests {
    use super::*;

    #[test]
    fn curved_two_edge_face_samples_from_its_trimmed_interior() {
        use monstertruck_geometry::prelude::Plane;
        use monstertruck_modeling::{Curve, Surface, builder};

        // A closed circular lens has only two topological vertices. Meshers
        // need not emit any triangles at a given tolerance, but its trimmed
        // surface has a well-defined interior for Boolean classification.
        let left = builder::vertex(Point3::new(-1.0, 0.0, 0.0));
        let right = builder::vertex(Point3::new(1.0, 0.0, 0.0));
        let upper = builder::circle_arc::<Curve>(&left, &right, Point3::new(0.0, 1.0, 0.0))
            .expect("upper semicircle");
        let lower = builder::circle_arc::<Curve>(&right, &left, Point3::new(0.0, -1.0, 0.0))
            .expect("lower semicircle");
        let face = Face::new(vec![vec![upper, lower].into()], Surface::Plane(Plane::xy()))
            .expect("two-edge face is topologically valid");

        let samples = sample_points_on_face(&face, 1.0e-6)
            .expect("a trimmed two-edge face must admit interior samples");
        assert_ne!(samples, [] as [monstertruck_core::cgmath::Point3<f64>; 0]);
        assert!(samples.iter().all(|p| p.x.is_finite()
            && p.y.is_finite()
            && p.z.abs() < 1.0e-8
            && f64::mul_add(p.y, p.y, p.x * p.x) < 1.0));
        // The no-mesh direct-UV path is exercised by the nine-core
        // STEP regression; it is not universally necessary when the
        // tessellator already provides valid samples for a curved face.
    }

    #[test]
    fn boundary_contact_requires_two_stable_unanimous_sides() {
        assert_eq!(
            unanimous_opposing_sides([Some([false, true]), Some([false, true])]),
            Some([false, true])
        );
        assert_eq!(
            unanimous_opposing_sides([Some([true, false]), Some([true, false])]),
            Some([true, false])
        );
        for votes in [
            vec![],
            vec![Some([true, true])],
            vec![Some([false, false])],
            vec![Some([true, false]), Some([false, true])],
            vec![Some([true, false]), None],
        ] {
            assert_eq!(unanimous_opposing_sides(votes), None);
        }
    }

    #[test]
    fn binary_ties_are_inconclusive() {
        assert_eq!(strict_majority(2, 2), None);
        assert_eq!(strict_majority(3, 2), Some(true));
        assert_eq!(strict_majority(2, 3), Some(false));
    }

    #[test]
    fn relation_ties_are_inconclusive() {
        assert_eq!(unique_relation(2, 2, 0), None);
        assert_eq!(unique_relation(2, 0, 2), None);
        assert_eq!(unique_relation(0, 2, 2), None);
        assert_eq!(unique_relation(0, 0, 0), None);
        assert_eq!(unique_relation(3, 2, 1), Some(FaceRelation::Inside));
        assert_eq!(unique_relation(1, 3, 2), Some(FaceRelation::Outside));
        assert_eq!(
            unique_relation(1, 2, 3),
            Some(FaceRelation::CoincidentSameFacing)
        );
    }
}
