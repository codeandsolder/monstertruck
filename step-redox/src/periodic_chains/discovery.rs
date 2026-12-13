//! Continuous proposal geometry. These groups are discovery hypotheses;
//! only the bounded source-surface and topology proof authorizes a repeat.
use super::{EvidenceFloor, FaceGeom, Row, noncartesian_frame};
use crate::math3::{add, cross, distance, dot, mul, norm, normalize, sub};
use crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES as TOL;
use rustc_hash::FxHashMap;
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct FaceClass {
    surface: &'static str,
    edges: usize,
    bounds: usize,
    forward: bool,
}

impl From<&FaceGeom> for FaceClass {
    fn from(face: &FaceGeom) -> Self {
        Self {
            surface: face.surface_type,
            edges: face.edges.len(),
            bounds: face.bounds,
            forward: face.same_sense,
        }
    }
}

/// A symmetric continuous neighborhood test, not a vertex-identity map.
/// Unlike sorting rounded local coordinates it tolerates permutations of
/// nearly equal points, and never drops a face on a quantization boundary.
fn local_shape_agrees(a: &FaceGeom, b: &FaceGeom, tolerance: f64) -> bool {
    if distance(a.support_axis, b.support_axis) > TOL.solid_direction {
        return false;
    }
    let within = |a: &[[f64; 3]], b: &[[f64; 3]]| {
        a.iter()
            .all(|&point| b.iter().any(|&other| distance(point, other) <= tolerance))
    };
    within(&a.local_points, &b.local_points) && within(&b.local_points, &a.local_points)
}

/// Deterministic complete-link groups: closeness is not transitive, so
/// never let a chain of individually near observations bridge two distant
/// shapes or transverse rows. Multiple discovery scales are tried by the
/// caller; no choice here can authorize an edit.
fn bounded_groups<T>(
    observations: impl IntoIterator<Item = T>,
    mut compatible: impl FnMut(&T, &T) -> bool,
) -> Vec<Vec<T>> {
    let mut groups = Vec::<Vec<T>>::new();
    for observation in observations {
        if let Some(group) = groups
            .iter_mut()
            .find(|group| group.iter().all(|other| compatible(&observation, other)))
        {
            group.push(observation);
        } else {
            groups.push(vec![observation]);
        }
    }
    groups
}

/// Shape comparisons do not depend on the candidate axis, pitch or selected
/// subset: projection changes only world-space bounds, centers and spans.
/// Cache the original continuous predicate, not a quantized shape signature
/// or a group membership (complete-link groups depend on the subset).
#[derive(Default)]
pub(super) struct ShapeAgreementCache {
    pairs: FxHashMap<(u64, u64, u64), bool>,
}

impl ShapeAgreementCache {
    fn agrees(&mut self, a: &FaceGeom, b: &FaceGeom, tolerance: f64) -> bool {
        let key = (a.id.min(b.id), a.id.max(b.id), tolerance.to_bits());
        *self
            .pairs
            .entry(key)
            .or_insert_with(|| local_shape_agrees(a, b, tolerance))
    }
}

pub(super) fn intrinsic_groups<'a>(
    faces: impl Iterator<Item = &'a FaceGeom>,
    tolerance: f64,
    min_instances: usize,
    cache: &mut ShapeAgreementCache,
) -> Vec<Vec<u64>> {
    let mut classes = BTreeMap::<FaceClass, Vec<&FaceGeom>>::new();
    for face in faces {
        classes.entry(face.into()).or_default().push(face);
    }
    let mut groups = Vec::new();
    for mut faces in classes.into_values() {
        faces.sort_unstable_by_key(|face| face.id);
        groups.extend(
            bounded_groups(faces, |a, b| cache.agrees(a, b, tolerance))
                .into_iter()
                .filter(|group| group.len() >= min_instances)
                .map(|group| group.into_iter().map(|face| face.id).collect::<Vec<_>>()),
        );
    }
    groups.sort_unstable();
    groups
}

/// A translated bounding box center commutes with the translation in
/// every frame. Project just these centers for axis voting; only the
/// selected lattice needs a fully reprojected boundary extent.
pub(super) fn translation_rows(
    geoms: &FxHashMap<u64, FaceGeom>,
    groups: &[Vec<u64>],
    frame: [[f64; 3]; 3],
    tolerance: f64,
    min_instances: usize,
) -> Vec<Row> {
    let mut rows = Vec::new();
    for group in groups {
        let mut points = group
            .iter()
            .filter_map(|&id| {
                let projected = frame.map(|axis| dot(geoms[&id].center, axis));
                projected
                    .iter()
                    .all(|value| value.is_finite())
                    .then_some((id, projected))
            })
            .collect::<Vec<_>>();
        points.sort_unstable_by(|a, b| {
            a.1[1]
                .total_cmp(&b.1[1])
                .then_with(|| a.1[2].total_cmp(&b.1[2]))
                .then_with(|| a.0.cmp(&b.0))
        });
        for family in bounded_groups(points, |a, b| {
            (a.1[1] - b.1[1]).hypot(a.1[2] - b.1[2]) <= tolerance
        }) {
            if family.len() < min_instances {
                continue;
            }
            let mut row = family
                .into_iter()
                .map(|(id, center)| (center[0], id))
                .collect::<Row>();
            row.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            rows.push(row);
        }
    }
    rows.sort_unstable_by_key(|row| row[0].1);
    rows
}

#[derive(Clone, Copy)]
struct Displacement {
    delta: [f64; 3],
    length: f64,
    axis: [f64; 3],
}

fn canonical_axis(mut axis: [f64; 3]) -> [f64; 3] {
    if axis
        .iter()
        .find(|v| v.abs() > TOL.solid_direction)
        .is_some_and(|&v| v < 0.)
    {
        axis = mul(axis, -1.);
    }
    axis
}

struct AxisVotes {
    seed: [f64; 3],
    sum: [f64; 3],
    count: usize,
}

// IEEE total order index, preserving every representable coordinate.
const fn ordered_coordinate(value: f64) -> u64 {
    let bits = value.to_bits();
    if value.is_sign_negative() {
        !bits
    } else {
        bits ^ (1 << 63)
    }
}

fn collect_displacements(
    geoms: &FxHashMap<u64, FaceGeom>,
    groups: &[Vec<u64>],
    tolerance: f64,
) -> Vec<Displacement> {
    let mut observations = Vec::new();
    for family in groups {
        for (i, &first) in family.iter().enumerate() {
            for second in &family[i + 1..] {
                let delta = sub(geoms[second].center, geoms[&first].center);
                let length = norm(delta);
                if let Some(axis) = normalize(delta, tolerance) {
                    observations.push(Displacement {
                        delta,
                        length,
                        axis: canonical_axis(axis),
                    });
                }
            }
        }
    }
    observations.sort_unstable_by(|a, b| {
        b.length
            .total_cmp(&a.length)
            .then_with(|| a.axis.map(f64::to_bits).cmp(&b.axis.map(f64::to_bits)))
    });
    observations
}

/// Vote with measured displacement vectors, not quantized angles. Process
/// longest observations first, since their directions have the smallest
/// angular uncertainty. A sorted coordinate range only prunes candidates;
/// the actual test is the transverse error of the original displacement.
/// Both signs are searched to avoid any hemisphere-boundary discontinuity.
pub(super) fn proposed_axes(
    geoms: &FxHashMap<u64, FaceGeom>,
    groups: &[Vec<u64>],
    tolerance: f64,
    floor: EvidenceFloor,
) -> Vec<[f64; 3]> {
    let mut votes = Vec::<AxisVotes>::new();
    let mut index = BTreeMap::<u64, Vec<usize>>::new();
    for observation in collect_displacements(geoms, groups, tolerance) {
        let radius = (2. * tolerance / observation.length).min(2.);
        let best = [observation.axis[0], -observation.axis[0]]
            .into_iter()
            .flat_map(|x| {
                index.range(ordered_coordinate(x - radius)..=ordered_coordinate(x + radius))
            })
            .flat_map(|(_, indices)| indices.iter().copied())
            .filter_map(|i| {
                let error = norm(cross(votes[i].seed, observation.delta));
                (error <= tolerance).then_some((i, error))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
        if let Some((i, _)) = best {
            let vote = &mut votes[i];
            let sign = if dot(vote.seed, observation.delta) < 0. {
                -1.
            } else {
                1.
            };
            vote.sum = add(vote.sum, mul(observation.delta, sign));
            vote.count += 1;
        } else {
            let i = votes.len();
            index
                .entry(ordered_coordinate(observation.axis[0]))
                .or_default()
                .push(i);
            votes.push(AxisVotes {
                seed: observation.axis,
                sum: mul(observation.axis, observation.length),
                count: 1,
            });
        }
    }
    let mut axes = Vec::new();
    for vote in votes {
        if vote.count < floor.families * (floor.instances - 1) {
            continue;
        }
        let fitted = normalize(vote.sum, 0.).map(canonical_axis);
        for axis in std::iter::once(vote.seed).chain(fitted) {
            if noncartesian_frame(axis).is_some()
                && !axes
                    .iter()
                    .any(|&other| norm(cross(axis, other)) <= TOL.solid_direction)
            {
                axes.push(axis);
            }
        }
    }
    axes
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct GapClass {
    surface: &'static str,
    edges: usize,
}

type Census = BTreeMap<GapClass, Vec<(f64, u64)>>;

fn census(geoms: &FxHashMap<u64, FaceGeom>, ids: &[u64], axis: usize) -> Census {
    let mut out = Census::new();
    for id in ids {
        let face = &geoms[id];
        out.entry(GapClass {
            surface: face.surface_type,
            edges: face.edges.len(),
        })
        .or_default()
        .push((face.span[axis], *id));
    }
    for row in out.values_mut() {
        row.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    }
    out
}

/// Maximum deviation across aligned census members. A single comparison
/// supplies both numerical and source-accuracy votes; mismatched classes
/// or nonfinite differences cannot support either census.
fn census_deviation(a: &Census, b: &Census) -> Option<f64> {
    if a.len() != b.len() {
        return None;
    }
    let mut maximum = 0.0_f64;
    for ((ak, av), (bk, bv)) in a.iter().zip(b) {
        if ak != bk || av.len() != bv.len() {
            return None;
        }
        for (a, b) in av.iter().zip(bv) {
            let difference = (a.0 - b.0).abs();
            if difference.is_nan() {
                return None;
            }
            maximum = maximum.max(difference);
        }
    }
    Some(maximum)
}

/// Pick the most-supported continuous gap census, then select matching
/// members from every gap. Geometry near the translated source position
/// wins over unrelated same-span faces. The complete bounded proof still
/// checks the selected patch, including its shared site seams.
pub(super) fn gap_membership(
    geoms: &FxHashMap<u64, FaceGeom>,
    candidates: &[Vec<u64>],
    axis: usize,
    pitch: f64,
    tolerance: f64,
) -> Vec<Vec<u64>> {
    let censuses = candidates
        .iter()
        .map(|ids| census(geoms, ids, axis))
        .collect::<Vec<_>>();
    let mut votes = vec![(0usize, 0usize); censuses.len()];
    // Census agreement is symmetric. Compare each unordered pair once,
    // retaining self-votes and the original earliest-index tie break.
    for (i, a) in censuses.iter().enumerate() {
        for (j, b) in censuses.iter().enumerate().skip(i) {
            let Some(deviation) = census_deviation(a, b) else {
                continue;
            };
            let within = usize::from(deviation <= tolerance);
            let exact = usize::from(deviation <= NUMERICAL_GEOMETRY_TOL_MM);
            votes[i].0 += within;
            votes[i].1 += exact;
            if i != j {
                votes[j].0 += within;
                votes[j].1 += exact;
            }
        }
    }
    let Some((reference_index, _)) = votes
        .into_iter()
        .enumerate()
        .max_by_key(|&(i, (within, exact))| (within, exact, std::cmp::Reverse(i)))
    else {
        return Vec::new();
    };
    let reference = &censuses[reference_index];
    censuses
        .iter()
        .enumerate()
        .map(|(i, target)| {
            let Some(steps) = crate::numeric::exact_usize_to_f64(i)
                .zip(crate::numeric::exact_usize_to_f64(reference_index))
                .map(|(a, b)| a - b)
            else {
                return Vec::new();
            };
            let mut shift = [0.; 3];
            shift[axis] = steps * pitch;
            let mut selected = Vec::new();
            for (class, source) in reference {
                let Some(row) = target.get(class) else {
                    continue;
                };
                let mut used = vec![false; row.len()];
                for &(span, id) in source {
                    let expected = add(geoms[&id].center, shift);
                    // Census rows are sorted by span. Use the same subtraction
                    // as the narrow-phase tolerance check to preserve endpoints.
                    let lo = row.partition_point(|&(other, _)| span - other > tolerance);
                    let hi = row.partition_point(|&(other, _)| other - span <= tolerance);
                    let candidate = (lo..hi)
                        .filter(|&j| !used[j])
                        .filter_map(|j| {
                            let (other_span, other_id) = row[j];
                            let error = (span - other_span).abs();
                            (error <= tolerance).then(|| {
                                (
                                    j,
                                    other_id,
                                    distance(expected, geoms[&other_id].center),
                                    error,
                                )
                            })
                        })
                        .min_by(|a, b| {
                            a.2.total_cmp(&b.2)
                                .then_with(|| a.3.total_cmp(&b.3))
                                .then_with(|| a.1.cmp(&b.1))
                        });
                    if let Some((j, id, _, _)) = candidate {
                        used[j] = true;
                        selected.push(id);
                    }
                }
            }
            selected.sort_unstable();
            selected
        })
        .collect()
}
