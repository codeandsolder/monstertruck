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

/// Candidate-invariant gap evidence in the exact class/span/ID order used
/// by the census. Every trial then sorts only compact indices, not whole
/// geometry records or independently allocated class maps.
struct CensusFace {
    class: usize,
    span: f64,
    id: u64,
    center: [f64; 3],
}

pub(super) struct GapCensus {
    faces: Vec<CensusFace>,
    by_id: FxHashMap<u64, usize>,
    rows: Vec<Vec<usize>>,
}

impl GapCensus {
    pub(super) fn new(
        geoms: &FxHashMap<u64, FaceGeom>,
        ids: impl Iterator<Item = u64>,
        axis: usize,
    ) -> Self {
        let mut ordered = ids
            .map(|id| {
                let face = &geoms[&id];
                (
                    GapClass {
                        surface: face.surface_type,
                        edges: face.edges.len(),
                    },
                    face.span[axis],
                    id,
                    face.center,
                )
            })
            .collect::<Vec<_>>();
        ordered.sort_unstable_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| a.1.total_cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
        });
        // Intern the ordered class key once. All subsequent vote and
        // membership comparisons use integer ranks, not surface strings.
        let mut faces = Vec::with_capacity(ordered.len());
        let mut previous = None;
        let mut class = 0usize;
        for (key, span, id, center) in ordered {
            if previous.as_ref().is_some_and(|old| *old != key) {
                class += 1;
            }
            previous = Some(key);
            faces.push(CensusFace {
                class,
                span,
                id,
                center,
            });
        }
        let by_id = faces
            .iter()
            .enumerate()
            .map(|(index, face)| (face.id, index))
            .collect();
        Self {
            faces,
            by_id,
            rows: Vec::new(),
        }
    }

    /// Maximum deviation across aligned classes and spans. The flat sorted
    /// sequence also encodes every class's cardinality.
    fn deviation(&self, a: &[usize], b: &[usize]) -> Option<f64> {
        if a.len() != b.len() {
            return None;
        }
        let mut maximum = 0.0_f64;
        for (&a, &b) in a.iter().zip(b) {
            let a = &self.faces[a];
            let b = &self.faces[b];
            if a.class != b.class {
                return None;
            }
            let difference = (a.span - b.span).abs();
            if difference.is_nan() {
                return None;
            }
            maximum = maximum.max(difference);
        }
        Some(maximum)
    }

    /// Refresh only rows whose exact candidate lists changed. This retains
    /// the original class order, span ordering, vote ranking and tie policy.
    pub(super) fn membership(
        &mut self,
        candidates: &[Vec<u64>],
        previous: Option<&[Vec<u64>]>,
        axis: usize,
        pitch: f64,
        tolerance: f64,
    ) -> Vec<Vec<u64>> {
        let old_len = self.rows.len();
        self.rows.resize_with(candidates.len(), Vec::new);
        for (index, (row, ids)) in self.rows.iter_mut().zip(candidates).enumerate() {
            if index < old_len && previous.and_then(|rows| rows.get(index)) == Some(ids) {
                continue;
            }
            row.clear();
            row.extend(ids.iter().map(|id| self.by_id[id]));
            row.sort_unstable();
        }
        let mut votes = vec![(0usize, 0usize); self.rows.len()];
        for (i, a) in self.rows.iter().enumerate() {
            for (j, b) in self.rows.iter().enumerate().skip(i) {
                let Some(deviation) = self.deviation(a, b) else {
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
        let reference = &self.rows[reference_index];
        let mut used = Vec::new();
        self.rows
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
                let mut target_start = 0;
                for source in
                    reference.chunk_by(|&a, &b| self.faces[a].class == self.faces[b].class)
                {
                    let class = self.faces[source[0]].class;
                    // Both sequences are ordered by class rank. Advance
                    // the target cursor monotonically through class groups.
                    while target_start < target.len()
                        && self.faces[target[target_start]].class < class
                    {
                        target_start += 1;
                    }
                    let mut end = target_start;
                    while end < target.len() && self.faces[target[end]].class == class {
                        end += 1;
                    }
                    let row = &target[target_start..end];
                    target_start = end;
                    if row.is_empty() {
                        continue;
                    }
                    used.clear();
                    used.resize(row.len(), false);
                    for &index in source {
                        let source = &self.faces[index];
                        let expected = add(source.center, shift);
                        let lo = row.partition_point(|&index| {
                            source.span - self.faces[index].span > tolerance
                        });
                        let hi = row.partition_point(|&index| {
                            self.faces[index].span - source.span <= tolerance
                        });
                        let candidate = (lo..hi)
                            .filter(|&j| !used[j])
                            .filter_map(|j| {
                                let target = &self.faces[row[j]];
                                let error = (source.span - target.span).abs();
                                (error <= tolerance).then(|| {
                                    (j, target.id, distance(expected, target.center), error)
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
}
