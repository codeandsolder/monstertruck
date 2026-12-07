use crate::brep::{self, CurveSupport, SurfaceSupport};
use crate::numeric::{exact_usize_to_f64, floored_f64_to_i64, quantize_vec3, rounded_f64_to_i64};
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use crate::step_graph::build_index;
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use monstertruck_io::step::load::StepModelSpace;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use step_p21::ast::EntityInstance;

const GEOM_TOL_MM: f64 = NATIVE_STEP_RECOVERY_MM;
const MIN_FAMILY_INSTANCES: usize = 4;
const MIN_LATTICE_FAMILY_VOTES: usize = 4;

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct PeriodicChainPattern {
    pub solid_id: u64,
    pub axis: [f64; 3],
    pub pitch_mm: f64,
    pub sites: usize,
    pub site_centers_mm: Vec<f64>,
    pub lattice_face_family_votes: usize,
    pub complete_partition: bool,
    pub read_only_proven: bool,
    pub faces_without_geometry: usize,
    pub nonmanifold_edges: usize,
    pub cross_site_edges: usize,
    pub nonlocal_cross_site_edges: usize,
    pub adjacent_site_edge_counts: Vec<usize>,
    pub site_face_counts: Vec<usize>,
    pub interior_site_face_count: usize,
    pub gap_face_counts: Vec<usize>,
    pub interior_gap_face_count: usize,
    pub site_face_ids: Vec<Vec<u64>>,
    pub gap_face_ids: Vec<Vec<u64>>,
    pub stretch_face_ids: Vec<u64>,
    pub fixed_negative_face_ids: Vec<u64>,
    pub fixed_middle_face_ids: Vec<u64>,
    pub fixed_positive_face_ids: Vec<u64>,
    pub repeat_coverage_ratio: f64,
    pub edge_category_counts: BTreeMap<String, usize>,
    pub site_adjacency_signatures: Vec<BTreeMap<String, usize>>,
    pub gap_adjacency_signatures: Vec<BTreeMap<String, usize>>,
}

#[derive(Debug, Clone)]
struct FaceGeom {
    id: u64,
    lo: [f64; 3],
    hi: [f64; 3],
    center: [f64; 3],
    span: [f64; 3],
    surface_type: &'static str,
    edges: Vec<u64>,
    bounds: usize,
    same_sense: bool,
    support_axis: [i64; 3],
    local_points: Vec<[i64; 3]>,
}

#[derive(Debug, Clone, Hash, PartialEq, Eq)]
struct IntrinsicFaceKey<'a> {
    surface_type: &'static str,
    edges: usize,
    bounds: usize,
    same_sense: bool,
    support_axis: [i64; 3],
    local_points: &'a [[i64; 3]],
}

#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq, PartialOrd, Ord)]
struct CoarseFaceKey {
    span_ticks: i64,
    surface_type: &'static str,
    edges: usize,
}

#[derive(Debug, Clone)]
struct LatticeCandidate {
    axis_index: usize,
    pitch_mm: f64,
    tolerance_mm: f64,
    residual_mm: f64,
    sites: usize,
    votes: usize,
    site_family_rows: Vec<Vec<(f64, u64)>>,
}

#[derive(Debug, Clone)]
struct Partition {
    centers: Vec<f64>,
    site_of: HashMap<u64, usize>,
    sites: Vec<Vec<u64>>,
    gap_of: HashMap<u64, usize>,
    gaps: Vec<Vec<u64>>,
    stretch: HashSet<u64>,
    fixed: HashSet<u64>,
    score: [i64; 8],
}

#[must_use = "The computed detect periodic chains collection is returned and must be retained or inspected."]
pub fn detect_periodic_chains(entities: &[EntityInstance]) -> Vec<PeriodicChainPattern> {
    let index = build_index(entities);
    detect_periodic_chains_with_index(entities, &index)
}

pub(crate) fn detect_periodic_chains_with_index(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> Vec<PeriodicChainPattern> {
    let tolerances =
        crate::source_accuracy::source_tolerance_by_representation_item(entities, index);
    let mut out = brep::manifold_solid_ids(entities)
        .into_iter()
        .filter_map(|id| {
            let tolerance = tolerances.get(&id).copied().unwrap_or(GEOM_TOL_MM);
            let solid =
                ReducedSolid::from_step(id, entities, index, StepModelSpace::AUTHORED, tolerance)?;
            detect_from_reduced(&solid)
        })
        .collect::<Vec<_>>();
    out.sort_by(|a, b| {
        b.read_only_proven
            .cmp(&a.read_only_proven)
            .then_with(|| b.repeat_coverage_ratio.total_cmp(&a.repeat_coverage_ratio))
            .then_with(|| b.sites.cmp(&a.sites))
            .then_with(|| a.solid_id.cmp(&b.solid_id))
    });
    out
}

/// Discover the repeat grammar from the same bounded source topology used
/// by the other constructive families. The result remains structural evidence,
/// not a full geometric replay of the chain.
pub(crate) fn detect_from_reduced(solid: &ReducedSolid) -> Option<PeriodicChainPattern> {
    let face_ids = solid.faces().map(|face| face.id).collect::<Vec<_>>();
    let geoms = solid
        .faces()
        .filter_map(|face| Some((face.id, face_geometry(face, solid.recovery_tolerance_mm())?)))
        .collect::<HashMap<_, _>>();
    let missing = face_ids.len().saturating_sub(geoms.len());
    let candidate = infer_lattice(&geoms, solid.recovery_tolerance_mm())?;
    if candidate.votes < MIN_LATTICE_FAMILY_VOTES {
        return None;
    }
    let partition = choose_partition(&geoms, &candidate)?;
    let mut pattern = build_pattern(
        solid.solid_id(),
        &face_ids,
        &geoms,
        &candidate,
        partition,
        missing,
    )?;
    pattern.read_only_proven &= solid.validate_closed_topology().is_some();
    Some(pattern)
}

type Row = Vec<(f64, u64)>;

/// Shape cells are a proposal index only. The axial stations remain continuous
/// measurements in the explicitly selected source space.
fn translation_rows<'a>(
    faces: impl Iterator<Item = &'a FaceGeom>,
    axis: usize,
    tolerance_mm: f64,
) -> Vec<Row> {
    let other = other_axes(axis);
    let mut rows = HashMap::<(IntrinsicFaceKey<'_>, i64, i64), Row>::new();
    for geom in faces {
        let key = IntrinsicFaceKey {
            surface_type: geom.surface_type,
            edges: geom.edges.len(),
            bounds: geom.bounds,
            same_sense: geom.same_sense,
            support_axis: geom.support_axis,
            local_points: &geom.local_points,
        };
        let (Some(transverse_a), Some(transverse_b)) = (
            quantize_mm(geom.center[other[0]], tolerance_mm),
            quantize_mm(geom.center[other[1]], tolerance_mm),
        ) else {
            continue;
        };
        rows.entry((key, transverse_a, transverse_b))
            .or_default()
            .push((geom.center[axis], geom.id));
    }
    let mut rows = rows.into_values().collect::<Vec<_>>();
    for row in &mut rows {
        row.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    }
    rows.sort_unstable_by(|a, b| a[0].1.cmp(&b[0].1));
    rows
}

/// Least-squares pitch is derived from the actual source stations, never a
/// rounded length. Check every station against the common fitted phase.
fn fit_dense_row(row: &[(f64, u64)], tolerance_mm: f64) -> Option<(f64, f64)> {
    let count = exact_usize_to_f64(row.len())?;
    if row.len() < 2 || row.windows(2).any(|p| p[0].0 >= p[1].0) {
        return None;
    }
    let origin = row.first()?.0;
    let mid = (count - 1.0) * 0.5;
    let mut numerator = 0.0;
    let mut denominator = 0.0;
    for (i, &(x, _)) in row.iter().enumerate() {
        let t = exact_usize_to_f64(i)? - mid;
        numerator = t.mul_add(x - origin, numerator);
        denominator = t.mul_add(t, denominator);
    }
    let pitch = numerator / denominator;
    if !pitch.is_finite() || pitch <= 0.0 {
        return None;
    }
    let residual = row_residual(row, pitch)?;
    (residual <= tolerance_mm).then_some((pitch, residual))
}

/// The best constant phase for a prescribed pitch is the midpoint of the
/// extremal residuals. Every observed station must fit; no pairwise drift.
fn row_residual(row: &[(f64, u64)], pitch: f64) -> Option<f64> {
    let origin = row.first()?.0;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for (i, &(x, _)) in row.iter().enumerate() {
        let residual = (-pitch).mul_add(exact_usize_to_f64(i)?, x - origin);
        if !residual.is_finite() {
            return None;
        }
        lo = lo.min(residual);
        hi = hi.max(residual);
    }
    let residual = (hi - lo) * 0.5;
    residual.is_finite().then_some(residual)
}

fn infer_lattice(geoms: &HashMap<u64, FaceGeom>, tolerance_mm: f64) -> Option<LatticeCandidate> {
    let mut best: Option<LatticeCandidate> = None;
    for axis_index in 0..3 {
        let rows = translation_rows(geoms.values(), axis_index, tolerance_mm);
        let mut by_count = BTreeMap::<usize, Vec<(Row, f64)>>::new();
        for row in rows {
            if row.len() >= MIN_FAMILY_INSTANCES
                && let Some((pitch, _)) = fit_dense_row(&row, tolerance_mm)
            {
                by_count.entry(row.len()).or_default().push((row, pitch));
            }
        }
        for (sites, rows) in by_count {
            for (_, pitch_mm) in &rows {
                let mut matched = Vec::new();
                let mut residual_mm = 0.0_f64;
                for (row, _) in &rows {
                    let residual = row_residual(row, *pitch_mm)?;
                    if residual <= tolerance_mm {
                        matched.push(row.clone());
                        residual_mm = residual_mm.max(residual);
                    }
                }
                let candidate = LatticeCandidate {
                    axis_index,
                    pitch_mm: *pitch_mm,
                    tolerance_mm,
                    residual_mm,
                    sites,
                    votes: matched.len(),
                    site_family_rows: matched,
                };
                if best
                    .as_ref()
                    .is_none_or(|current| better_lattice(&candidate, current))
                {
                    best = Some(candidate);
                }
            }
        }
    }
    best
}

fn better_lattice(a: &LatticeCandidate, b: &LatticeCandidate) -> bool {
    a.votes
        .cmp(&b.votes)
        .then_with(|| a.sites.cmp(&b.sites))
        // Numerical roundoff must not make an otherwise symmetric grid choose
        // a different axis. Use physical residual only outside numeric noise.
        .then_with(|| {
            if (a.residual_mm - b.residual_mm).abs() <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM {
                std::cmp::Ordering::Equal
            } else {
                b.residual_mm.total_cmp(&a.residual_mm)
            }
        })
        .then_with(|| b.pitch_mm.total_cmp(&a.pitch_mm))
        .then_with(|| b.axis_index.cmp(&a.axis_index))
        .is_gt()
}

fn choose_partition(
    geoms: &HashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
) -> Option<Partition> {
    let axis = candidate.axis_index;
    let pitch = candidate.pitch_mm;
    let tolerance = candidate.tolerance_mm;
    let mut observations = geoms
        .values()
        .filter(|g| g.span[axis] <= pitch + tolerance)
        .map(|g| g.center[axis])
        .collect::<Vec<_>>();
    observations.sort_by(f64::total_cmp);
    let mut starts = observations.clone();
    starts.dedup_by(|a, b| (*a - *b).abs() <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM);
    let mut best: Option<Partition> = None;
    for start in starts {
        let centers = (0..candidate.sites)
            .map(|site| Some(pitch.mul_add(exact_usize_to_f64(site)?, start)))
            .collect::<Option<Vec<_>>>()?;
        if centers
            .iter()
            .any(|&center| !has_station(&observations, center, tolerance))
        {
            continue;
        }
        let observation_score = observations
            .iter()
            .filter(|&&value| {
                centers
                    .iter()
                    .any(|&center| (center - value).abs() <= tolerance)
            })
            .count();
        let mut partition = classify_faces(geoms, &centers, axis, pitch, candidate)?;
        promote_periodic_overlays(geoms, candidate, &mut partition);
        partition.score = partition_score(
            geoms,
            &partition,
            axis,
            i64::try_from(observation_score).ok()?,
            tolerance,
        );
        if best.as_ref().is_none_or(|old| {
            partition.score > old.score
                || partition.score == old.score && partition.centers[0] > old.centers[0]
        }) {
            best = Some(partition);
        }
    }
    best
}

fn has_station(sorted: &[f64], target: f64, tolerance: f64) -> bool {
    let pos = sorted.partition_point(|&value| value < target);
    sorted
        .get(pos)
        .is_some_and(|&x| (x - target).abs() <= tolerance)
        || pos
            .checked_sub(1)
            .and_then(|i| sorted.get(i))
            .is_some_and(|&x| (x - target).abs() <= tolerance)
}

fn promote_periodic_overlays(
    geoms: &HashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
    partition: &mut Partition,
) {
    let sites = partition.centers.len();
    let min_run = sites.saturating_sub(2).max(MIN_FAMILY_INSTANCES);
    if sites < MIN_FAMILY_INSTANCES || candidate.pitch_mm <= 0.0 {
        return;
    }
    let pitch = candidate.pitch_mm;
    let tolerance = candidate.tolerance_mm;
    let axis = candidate.axis_index;
    let rows = translation_rows(
        partition
            .fixed
            .iter()
            .map(|id| &geoms[id])
            .filter(|geom| geom.span[axis] <= pitch + tolerance),
        axis,
        tolerance,
    );
    let mut promote = Vec::<(u64, usize)>::new();
    for row in rows {
        for run in periodic_runs(&row, pitch, tolerance) {
            if run.len() >= min_run
                && run.len() <= sites
                && let Some(site_start) =
                    overlay_site_alignment(&run, &partition.centers, pitch, tolerance)
            {
                for (index, &(_, face)) in run.iter().enumerate() {
                    promote.push((face, site_start + index));
                }
            }
        }
    }

    promote.sort_unstable();
    if promote.windows(2).any(|pair| pair[0].0 == pair[1].0) {
        return;
    }
    for (face, site) in promote {
        if !partition.fixed.remove(&face) {
            continue;
        }
        partition.site_of.insert(face, site);
        partition.sites[site].push(face);
    }
    for site in &mut partition.sites {
        site.sort_unstable();
    }
}

/// Follow distinct observed stations at a common pitch. This handles
/// interleaved phases without modulo bins or silently discarding duplicates.
fn periodic_runs(row: &[(f64, u64)], pitch: f64, tolerance: f64) -> Vec<Row> {
    let mut runs = Vec::new();
    for (start, &entry) in row.iter().enumerate() {
        if closest_station(row, entry.0 - pitch, tolerance).is_some_and(|i| i < start) {
            continue;
        }
        let mut run = vec![entry];
        let mut previous = start;
        while let Some(step) = exact_usize_to_f64(run.len()) {
            let target = pitch.mul_add(step, entry.0);
            let Some(next) = closest_station(row, target, tolerance).filter(|&i| i > previous)
            else {
                break;
            };
            run.push(row[next]);
            previous = next;
        }
        runs.push(run);
    }
    runs
}

fn closest_station(row: &[(f64, u64)], target: f64, tolerance: f64) -> Option<usize> {
    let pos = row.partition_point(|&(x, _)| x < target);
    let mut candidates = [pos.checked_sub(1), Some(pos)]
        .into_iter()
        .flatten()
        .filter_map(|i| Some((i, (row.get(i)?.0 - target).abs())))
        .filter(|(_, error)| *error <= tolerance)
        .collect::<Vec<_>>();
    candidates.sort_by(|a, b| a.1.total_cmp(&b.1));
    let &(index, error) = candidates.first()?;
    if candidates.get(1).is_some_and(|(_, other)| {
        (other - error).abs() <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM
    }) {
        return None;
    }
    if row.get(index + 1).is_some_and(|next| {
        (next.0 - row[index].0).abs() <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM
    }) {
        return None;
    }
    Some(index)
}

fn overlay_site_alignment(
    run: &[(f64, u64)],
    centers: &[f64],
    pitch: f64,
    tolerance: f64,
) -> Option<usize> {
    let mut candidates = centers
        .iter()
        .take(centers.len().checked_sub(run.len())? + 1)
        .enumerate()
        .map(|(i, &center)| (i, (run[0].0 - center).abs()))
        .filter(|(_, error)| *error <= pitch.mul_add(0.5, tolerance))
        .collect::<Vec<_>>();
    candidates.sort_by(|a, b| a.1.total_cmp(&b.1));
    let &(best, error) = candidates.first()?;
    if candidates
        .get(1)
        .is_some_and(|(_, other)| (other - error).abs() <= tolerance)
    {
        return None;
    }
    Some(best)
}

fn classify_faces(
    geoms: &HashMap<u64, FaceGeom>,
    centers: &[f64],
    axis: usize,
    pitch: f64,
    candidate: &LatticeCandidate,
) -> Option<Partition> {
    let sites_count = centers.len();
    if sites_count < 2 {
        return None;
    }

    let mut site_of = HashMap::<u64, usize>::new();
    let mut sites = vec![Vec::<u64>::new(); sites_count];
    let mut stretch = HashSet::<u64>::new();
    let mut remaining = geoms.keys().copied().collect::<HashSet<_>>();

    // The lattice inference already proved exact translated face families. Use
    // those families as site membership instead of treating every face that
    // happens to fit inside a site window as periodic. The latter swallows
    // unique connector end-cap/housing geometry into the end sites.
    let tolerance = candidate.tolerance_mm;
    for row in &candidate.site_family_rows {
        if row.len() != sites_count {
            continue;
        }
        if row_residual(row, pitch)? > tolerance {
            continue;
        }
        for (site, &(_, face)) in row.iter().enumerate() {
            if site_of.insert(face, site).is_some() {
                return None;
            }
            sites[site].push(face);
            remaining.remove(&face);
        }
    }

    for geom in geoms.values() {
        if remaining.contains(&geom.id) && geom.span[axis] > pitch + tolerance {
            stretch.insert(geom.id);
            remaining.remove(&geom.id);
        }
    }

    let mids = centers
        .windows(2)
        .map(|pair| f64::midpoint(pair[0], pair[1]))
        .collect::<Vec<_>>();
    let mut gap_candidates = vec![Vec::<u64>::new(); mids.len()];

    for &face in &remaining {
        let geom = &geoms[&face];
        let (gap_index, distance) = mids
            .iter()
            .enumerate()
            .map(|(index, &mid)| (index, (geom.center[axis] - mid).abs()))
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        if distance > pitch {
            continue;
        }
        if geom.lo[axis] < mids[gap_index] + tolerance
            && geom.hi[axis] > mids[gap_index] - tolerance
            && geom.lo[axis] >= centers[gap_index] - tolerance
            && geom.hi[axis] <= centers[gap_index + 1] + tolerance
        {
            gap_candidates[gap_index].push(face);
        }
    }

    let gaps = select_gap_faces(geoms, gap_candidates, axis, tolerance)?;
    let mut gap_of = HashMap::<u64, usize>::new();
    for (index, faces) in gaps.iter().enumerate() {
        for &face in faces {
            gap_of.insert(face, index);
            remaining.remove(&face);
        }
    }

    for site in &mut sites {
        site.sort_unstable();
    }

    Some(Partition {
        centers: centers.to_vec(),
        site_of,
        sites,
        gap_of,
        gaps,
        stretch,
        fixed: remaining,
        score: [0; 8],
    })
}

/// Use the most common coarse gap census, with the original deterministic
/// tie break. Compute each face key once, then select in entity-ID order.
fn select_gap_faces(
    geoms: &HashMap<u64, FaceGeom>,
    gap_candidates: Vec<Vec<u64>>,
    axis: usize,
    tolerance: f64,
) -> Option<Vec<Vec<u64>>> {
    let mut census_hist = HashMap::<Vec<(CoarseFaceKey, usize)>, usize>::new();
    let mut keyed_gaps = Vec::with_capacity(gap_candidates.len());
    for faces in gap_candidates {
        let mut census = BTreeMap::<CoarseFaceKey, usize>::new();
        let mut keyed = Vec::with_capacity(faces.len());
        for face in faces {
            let key = coarse_key(geoms.get(&face)?, axis, tolerance)?;
            *census.entry(key).or_insert(0) += 1;
            keyed.push((face, key));
        }
        *census_hist.entry(census.into_iter().collect()).or_insert(0) += 1;
        keyed_gaps.push(keyed);
    }

    let generic = census_hist
        .into_iter()
        .max_by(|(left_census, left_count), (right_census, right_count)| {
            left_count
                .cmp(right_count)
                .then_with(|| right_census.cmp(left_census))
        })
        .map_or_else(Vec::new, |(census, _)| census);
    let generic_map = generic.into_iter().collect::<HashMap<_, _>>();

    Some(
        keyed_gaps
            .into_iter()
            .map(|mut keyed| {
                let mut need = generic_map.clone();
                keyed.sort_unstable_by_key(|(face, _)| *face);
                keyed
                    .into_iter()
                    .filter_map(|(face, key)| {
                        let count = need.get_mut(&key)?;
                        if *count == 0 {
                            return None;
                        }
                        *count -= 1;
                        Some(face)
                    })
                    .collect()
            })
            .collect(),
    )
}

fn partition_score(
    geoms: &HashMap<u64, FaceGeom>,
    partition: &Partition,
    axis: usize,
    observation_score: i64,
    tolerance: f64,
) -> [i64; 8] {
    let site_counts = partition.sites.iter().map(Vec::len).collect::<Vec<_>>();
    let gap_counts = partition.gaps.iter().map(Vec::len).collect::<Vec<_>>();

    let site_mode_n = i64::try_from(mode_frequency(&site_counts)).unwrap_or(i64::MAX);
    let gap_mode_n = i64::try_from(mode_frequency(&gap_counts)).unwrap_or(i64::MAX);
    let site_sym = i64::try_from(symmetric_abs_difference(&site_counts)).unwrap_or(i64::MAX);
    let gap_sym = i64::try_from(symmetric_abs_difference(&gap_counts)).unwrap_or(i64::MAX);

    let midpoint = f64::midpoint(
        partition.centers[0],
        partition.centers[partition.centers.len() - 1],
    );
    let mut negative = 0usize;
    let mut positive = 0usize;
    let mut middle = 0usize;
    for face in &partition.fixed {
        let x = geoms[face].center[axis];
        if x < midpoint - tolerance {
            negative += 1;
        } else if x > midpoint + tolerance {
            positive += 1;
        } else {
            middle += 1;
        }
    }

    [
        -i64::try_from(negative.abs_diff(positive)).unwrap_or(i64::MAX),
        -site_sym,
        -gap_sym,
        gap_mode_n,
        site_mode_n,
        -i64::try_from(partition.fixed.len()).unwrap_or(i64::MAX),
        -i64::try_from(middle).unwrap_or(i64::MAX),
        observation_score,
    ]
}

fn classify_fixed_faces(
    geoms: &HashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
    partition: &Partition,
) -> Option<[Vec<u64>; 3]> {
    // Positive-end editing preserves the prefix through site N-3 and moves
    // the tail beginning at the gap before site N-2. Classify fixed geometry
    // against that actual edit seam, not the whole-chain midpoint: a central
    // key/housing feature must remain stationary even if it happens to lie on
    // the positive half of the model.
    let tail_split = f64::midpoint(
        partition.centers[partition.centers.len().checked_sub(3)?],
        partition.centers[partition.centers.len().checked_sub(2)?],
    );
    let mut fixed_negative = Vec::new();
    let mut fixed_middle = Vec::new();
    let mut fixed_positive = Vec::new();
    for &face in &partition.fixed {
        let x = geoms[&face].center[candidate.axis_index];
        if x > tail_split + candidate.tolerance_mm {
            fixed_positive.push(face);
        } else if x < tail_split - candidate.tolerance_mm {
            fixed_negative.push(face);
        } else {
            fixed_middle.push(face);
        }
    }
    fixed_negative.sort_unstable();
    fixed_middle.sort_unstable();
    fixed_positive.sort_unstable();

    Some([fixed_negative, fixed_middle, fixed_positive])
}

struct EdgeTopologyCensus {
    nonmanifold_edges: usize,
    cross_site_edges: usize,
    nonlocal_cross_site_edges: usize,
    adjacent_site_edge_counts: Vec<usize>,
    edge_category_counts: BTreeMap<String, usize>,
    site_adj: Vec<BTreeMap<String, usize>>,
    gap_adj: Vec<BTreeMap<String, usize>>,
}

fn edge_topology_census(
    geoms: &HashMap<u64, FaceGeom>,
    partition: &Partition,
) -> EdgeTopologyCensus {
    let mut edge_faces = HashMap::<u64, Vec<u64>>::new();
    for geom in geoms.values() {
        for &edge in &geom.edges {
            edge_faces.entry(edge).or_default().push(geom.id);
        }
    }

    let mut edge_category_counts = BTreeMap::<String, usize>::new();
    let mut site_adj = vec![BTreeMap::<String, usize>::new(); partition.sites.len()];
    let mut gap_adj = vec![BTreeMap::<String, usize>::new(); partition.gaps.len()];
    let mut nonmanifold_edges = 0usize;
    let mut cross_site_edges = 0usize;
    let mut nonlocal_cross_site_edges = 0usize;
    let mut adjacent_site_edge_counts = vec![0usize; partition.sites.len().saturating_sub(1)];

    for faces in edge_faces.values() {
        if faces.len() != 2 {
            nonmanifold_edges += 1;
            continue;
        }
        let a = faces[0];
        let b = faces[1];
        let ca = face_category(a, partition);
        let cb = face_category(b, partition);

        let mut names = [ca.0, cb.0];
        names.sort_unstable();
        *edge_category_counts
            .entry(format!("{}|{}", names[0], names[1]))
            .or_insert(0) += 1;

        if ca.0 == "site" && cb.0 == "site" && ca.1 != cb.1 {
            cross_site_edges += 1;
            if let (Some(a_site), Some(b_site)) = (ca.1, cb.1) {
                if a_site.abs_diff(b_site) == 1 {
                    adjacent_site_edge_counts[a_site.min(b_site)] += 1;
                } else {
                    nonlocal_cross_site_edges += 1;
                }
            } else {
                nonlocal_cross_site_edges += 1;
            }
        }

        add_adjacency(&mut site_adj, &mut gap_adj, ca, cb);
        add_adjacency(&mut site_adj, &mut gap_adj, cb, ca);
    }

    EdgeTopologyCensus {
        nonmanifold_edges,
        cross_site_edges,
        nonlocal_cross_site_edges,
        adjacent_site_edge_counts,
        edge_category_counts,
        site_adj,
        gap_adj,
    }
}

fn build_pattern(
    solid_id: u64,
    all_face_ids: &[u64],
    geoms: &HashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
    partition: Partition,
    faces_without_geometry: usize,
) -> Option<PeriodicChainPattern> {
    let axis_index = candidate.axis_index;
    let mut axis = [0.0; 3];
    axis[axis_index] = 1.0;

    let site_face_counts = partition.sites.iter().map(Vec::len).collect::<Vec<_>>();
    let gap_face_counts = partition.gaps.iter().map(Vec::len).collect::<Vec<_>>();
    let interior_site_face_count = mode_value(&site_face_counts).unwrap_or(0);
    let interior_gap_face_count = mode_value(&gap_face_counts).unwrap_or(0);

    let [fixed_negative, fixed_middle, fixed_positive] =
        classify_fixed_faces(geoms, candidate, &partition)?;
    let census = edge_topology_census(geoms, &partition);
    let periodic_faces = partition.site_of.len() + partition.gap_of.len();
    let repeat_coverage_ratio =
        exact_usize_to_f64(periodic_faces)? / exact_usize_to_f64(all_face_ids.len().max(1))?;

    // The editor preserves both terminal regions and clones only an interior
    // (gap + site) unit. Terminal site/end-cap geometry may therefore be
    // intentionally asymmetric; requiring whole-chain mirror symmetry rejects
    // valid counted parts such as keyed or end-featured connector headers.
    let gap_symmetric = symmetric_abs_difference(&gap_face_counts) == 0;
    let gap_consistent = gap_face_counts
        .iter()
        .all(|&count| count == interior_gap_face_count);
    let interior_consistent = if partition.sites.len() > 4 {
        partition.sites[2..partition.sites.len() - 2]
            .iter()
            .all(|faces| faces.len() == interior_site_face_count)
    } else {
        site_face_counts
            .iter()
            .all(|&count| count == interior_site_face_count)
    };

    let adjacent_site_consistent = census
        .adjacent_site_edge_counts
        .first()
        .is_none_or(|first| {
            census
                .adjacent_site_edge_counts
                .iter()
                .all(|count| count == first)
        });

    let complete_partition = faces_without_geometry == 0
        && partition.site_of.len()
            + partition.gap_of.len()
            + partition.stretch.len()
            + partition.fixed.len()
            == all_face_ids.len();

    let read_only_proven = candidate.votes >= MIN_LATTICE_FAMILY_VOTES
        && complete_partition
        && census.nonmanifold_edges == 0
        && census.nonlocal_cross_site_edges == 0
        && adjacent_site_consistent
        && gap_symmetric
        && fixed_middle.is_empty()
        && gap_consistent
        && interior_consistent
        && repeat_coverage_ratio >= 0.5;

    let mut stretch_face_ids = partition.stretch.into_iter().collect::<Vec<_>>();
    stretch_face_ids.sort_unstable();

    Some(PeriodicChainPattern {
        solid_id,
        axis,
        pitch_mm: candidate.pitch_mm,
        sites: candidate.sites,
        site_centers_mm: partition.centers,
        lattice_face_family_votes: candidate.votes,
        complete_partition,
        read_only_proven,
        faces_without_geometry,
        nonmanifold_edges: census.nonmanifold_edges,
        cross_site_edges: census.cross_site_edges,
        nonlocal_cross_site_edges: census.nonlocal_cross_site_edges,
        adjacent_site_edge_counts: census.adjacent_site_edge_counts,
        site_face_counts,
        interior_site_face_count,
        gap_face_counts,
        interior_gap_face_count,
        site_face_ids: partition.sites,
        gap_face_ids: partition.gaps,
        stretch_face_ids,
        fixed_negative_face_ids: fixed_negative,
        fixed_middle_face_ids: fixed_middle,
        fixed_positive_face_ids: fixed_positive,
        repeat_coverage_ratio,
        edge_category_counts: census.edge_category_counts,
        site_adjacency_signatures: census.site_adj,
        gap_adjacency_signatures: census.gap_adj,
    })
}

fn add_adjacency(
    site_adj: &mut [BTreeMap<String, usize>],
    gap_adj: &mut [BTreeMap<String, usize>],
    source: (&'static str, Option<usize>),
    target: (&'static str, Option<usize>),
) {
    match source {
        ("site", Some(site)) => {
            let label = match target {
                ("site", Some(other)) => {
                    format!("site:{:+}", other.cast_signed() - site.cast_signed())
                }
                ("gap", Some(other)) => {
                    format!("gap:{:+}", other.cast_signed() - site.cast_signed())
                }
                (name, _) => name.to_string(),
            };
            *site_adj[site].entry(label).or_insert(0) += 1;
        }
        ("gap", Some(gap)) => {
            let label = match target {
                ("site", Some(other)) => {
                    format!("site:{:+}", other.cast_signed() - gap.cast_signed())
                }
                ("gap", Some(other)) => {
                    format!("gap:{:+}", other.cast_signed() - gap.cast_signed())
                }
                (name, _) => name.to_string(),
            };
            *gap_adj[gap].entry(label).or_insert(0) += 1;
        }
        _ => {}
    }
}

fn face_category(face: u64, partition: &Partition) -> (&'static str, Option<usize>) {
    if let Some(&site) = partition.site_of.get(&face) {
        ("site", Some(site))
    } else if let Some(&gap) = partition.gap_of.get(&face) {
        ("gap", Some(gap))
    } else if partition.stretch.contains(&face) {
        ("stretch", None)
    } else if partition.fixed.contains(&face) {
        ("fixed", None)
    } else {
        ("unknown", None)
    }
}

fn face_geometry(face: &ReducedFace, tolerance: f64) -> Option<FaceGeom> {
    let (surface_type, support_axis) = match &face.surface {
        SurfaceSupport::Plane(plane) => ("PLANE", plane.normal),
        SurfaceSupport::Cylinder(cylinder) => ("CYLINDRICAL_SURFACE", cylinder.axis),
        SurfaceSupport::Cone(cone) => ("CONICAL_SURFACE", cone.axis),
        SurfaceSupport::Sphere(sphere) => ("SPHERICAL_SURFACE", sphere.axis),
        SurfaceSupport::Torus(torus) => ("TOROIDAL_SURFACE", torus.axis),
        SurfaceSupport::Revolution(revolution) => ("SURFACE_OF_REVOLUTION", revolution.axis),
        SurfaceSupport::SplineExtrusion(extrusion) => ("SPLINE_EXTRUSION", extrusion.extrusion_mm),
        SurfaceSupport::Other { .. } => return None,
    };
    let mut edges = face
        .loop_edges()
        .map(|edge| edge.edge_id)
        .collect::<Vec<_>>();
    edges.sort_unstable();
    edges.dedup();
    if edges.is_empty() {
        return None;
    }
    let coords = face_coordinates(face, tolerance)?;
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for point in &coords {
        for axis in 0..3 {
            lo[axis] = lo[axis].min(point[axis]);
            hi[axis] = hi[axis].max(point[axis]);
        }
    }
    let center = std::array::from_fn(|i| f64::midpoint(lo[i], hi[i]));
    let span = std::array::from_fn(|i| hi[i] - lo[i]);
    if span.iter().any(|value| !value.is_finite()) {
        return None;
    }
    let mut local_points = coords
        .iter()
        .map(|point| {
            Some([
                quantize_mm(point[0] - center[0], tolerance)?,
                quantize_mm(point[1] - center[1], tolerance)?,
                quantize_mm(point[2] - center[2], tolerance)?,
            ])
        })
        .collect::<Option<Vec<_>>>()?;
    local_points.sort_unstable();
    local_points.dedup();
    Some(FaceGeom {
        id: face.id,
        lo,
        hi,
        center,
        span,
        surface_type,
        edges,
        bounds: face.loops.len(),
        same_sense: face.surface_forward,
        support_axis: quantize_vec3(
            support_axis,
            DEFAULT_STEP_RECOVERY_TOLERANCES.source_periodic_direction_quant,
        )?,
        local_points,
    })
}

fn face_coordinates(face: &ReducedFace, tolerance: f64) -> Option<Vec<[f64; 3]>> {
    let mut coords = face
        .loop_edges()
        .flat_map(|edge| [edge.start_mm, edge.end_mm])
        .collect::<Vec<_>>();
    if coords.iter().flatten().any(|value| !value.is_finite()) {
        return None;
    }
    coords.sort_by(|a, b| {
        a.iter()
            .zip(b)
            .find_map(|(a, b)| {
                let order = a.total_cmp(b);
                order.is_ne().then_some(order)
            })
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    coords.dedup_by(|a, b| a.iter().zip(b.iter()).all(|(a, b)| a.total_cmp(b).is_eq()));
    // A one-vertex circular trim still has a nondegenerate locus. Include its
    // exact coordinate extrema, rather than discarding the entire face.
    if coords.len() < 2 {
        for edge in face.loop_edges() {
            let edge = crate::circular_edges::normalize_circular_edge(edge, None, tolerance)?;
            let CurveSupport::Circle(circle) = edge.support else {
                return None;
            };
            if edge.start_vertex != edge.end_vertex
                || crate::circular_edges::circle_edge_sweep(&edge, circle, tolerance)?.abs()
                    < std::f64::consts::TAU - tolerance / circle.radius_mm
            {
                return None;
            }
            for i in 0..3 {
                let mut direction = [0.; 3];
                direction[i] = 1.;
                let projected = crate::math3::sub(
                    direction,
                    crate::math3::mul(circle.normal, circle.normal[i]),
                );
                if let Some(unit) = crate::math3::normalize(projected, 0.) {
                    let radial = crate::math3::mul(unit, circle.radius_mm);
                    coords.push(crate::math3::add(circle.center_mm, radial));
                    coords.push(crate::math3::sub(circle.center_mm, radial));
                }
            }
        }
    }
    if coords.len() < 2 || coords.iter().flatten().any(|value| !value.is_finite()) {
        return None;
    }
    Some(coords)
}

fn coarse_key(geom: &FaceGeom, axis: usize, tolerance: f64) -> Option<CoarseFaceKey> {
    Some(CoarseFaceKey {
        span_ticks: quantize_mm(geom.span[axis], tolerance)?,
        surface_type: geom.surface_type,
        edges: geom.edges.len(),
    })
}

fn mode_frequency(values: &[usize]) -> usize {
    let mut counts = HashMap::<usize, usize>::new();
    for &value in values {
        *counts.entry(value).or_insert(0) += 1;
    }
    counts.into_values().max().unwrap_or(0)
}

fn mode_value(values: &[usize]) -> Option<usize> {
    let mut counts = HashMap::<usize, usize>::new();
    for &value in values {
        *counts.entry(value).or_insert(0) += 1;
    }
    counts
        .into_iter()
        .max_by_key(|&(value, count)| (count, value))
        .map(|(value, _)| value)
}

fn symmetric_abs_difference(values: &[usize]) -> usize {
    (0..values.len() / 2)
        .map(|index| values[index].abs_diff(values[values.len() - 1 - index]))
        .sum()
}

const fn other_axes(axis: usize) -> [usize; 2] {
    match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn quantize_mm(value: f64, tolerance: f64) -> Option<i64> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return None;
    }
    // Half-open cells commute with integer translations, unlike ties-away-
    // from-zero rounding. Snap only arithmetic noise at the cell boundary;
    // this is a numerical identity key, not a feature-deviation allowance.
    let shifted = value / tolerance + 0.5;
    let boundary = shifted.round();
    let roundoff = DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm / tolerance;
    if (shifted - boundary).abs() <= roundoff {
        rounded_f64_to_i64(boundary)
    } else {
        floored_f64_to_i64(shifted)
    }
}

#[cfg(test)]
mod tests {
    #![expect(
        clippy::unnecessary_wraps,
        reason = "legacy test fixture code is allowed narrow lint exceptions; production paths remain strict"
    )]
    use super::*;

    #[test]
    fn typed_chain_recovers_real_te_connector_and_resizes() -> anyhow::Result<()> {
        use sha2::{Digest, Sha256};
        use std::io::{Cursor, Read};
        let archive = include_bytes!("../validation/fixtures/bundled/te-3-353293-4.zip");
        let mut zip = zip::ZipArchive::new(Cursor::new(archive))?;
        let mut bytes = Vec::new();
        zip.by_name("c-3-353293-4-k-3d.stp")?
            .read_to_end(&mut bytes)?;
        assert_eq!(
            hex::encode(Sha256::digest(&bytes)),
            "e4c88f74302a2e4cf076df9b78bca605087bb33ef7efe526a4deec5be31d3904"
        );
        let patterns = crate::detect_periodic_chains_bytes(&bytes)?;
        let (index, chain) = patterns
            .iter()
            .enumerate()
            .find(|(_, chain)| chain.sites == 14 && chain.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("TE chain missing: {patterns:?}"))?;
        assert!((chain.pitch_mm - 1.5).abs() <= 1e-9);
        assert_eq!(chain.interior_site_face_count, 70);
        assert_eq!(chain.interior_gap_face_count, 3);
        assert_eq!(chain.stretch_face_ids.len(), 6);
        assert_eq!(chain.faces_without_geometry, 0);
        let result = crate::resize_periodic_chain_bytes(&bytes, index, 15)?;
        assert_eq!(result.resize.new_sites, 15);
        Ok(())
    }

    fn test_face(id: u64, center: [f64; 3]) -> FaceGeom {
        FaceGeom {
            id,
            lo: [center[0] - 1.12, center[1], center[2]],
            hi: [center[0] + 1.12, center[1], center[2]],
            center,
            span: [2.24, 0.0, 0.0],
            surface_type: "PLANE",
            edges: vec![id * 10, id * 10 + 1, id * 10 + 2, id * 10 + 3],
            bounds: 1,
            same_sense: true,
            support_axis: quantize_vec3(
                [0.0, 0.0, 1.0],
                DEFAULT_STEP_RECOVERY_TOLERANCES.source_periodic_direction_quant,
            )
            .expect("finite fixture direction"),
            local_points: vec![
                [
                    quantize_mm(-1.12, GEOM_TOL_MM).expect("finite fixture point"),
                    0,
                    0,
                ],
                [
                    quantize_mm(1.12, GEOM_TOL_MM).expect("finite fixture point"),
                    0,
                    0,
                ],
            ],
        }
    }

    #[test]
    fn chain_quantization_preserves_half_open_cells_and_rejects_bad_keys() {
        for (coordinate, expected) in [(-1.5, -1), (-0.5, 0), (0.5, 1), (1.5, 2)] {
            assert_eq!(quantize_mm(coordinate, 1.0), Some(expected));
            assert_eq!(quantize_mm(coordinate - 1.0e-12, 1.0), Some(expected));
        }
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1.0e30, -1.0e30] {
            assert!(quantize_mm(value, 1.0).is_none());
        }
        for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(quantize_mm(1.0, tolerance).is_none());
        }
    }

    #[test]
    fn rows_exclude_unrepresentable_transverse_keys() {
        let valid = test_face(1, [1.0, 0.0, 0.0]);
        let invalid = test_face(2, [1.0, 1.0e30, 0.0]);
        assert_eq!(
            translation_rows([&valid, &invalid].into_iter(), 0, GEOM_TOL_MM),
            vec![vec![(1.0, 1)]]
        );
    }

    #[test]
    fn lattice_ties_choose_a_stable_axis() -> anyhow::Result<()> {
        let pitch = 2.54;
        let mut geoms = HashMap::new();
        let mut id = 1_u64;
        for x in 0_i32..4 {
            for y in 0_i32..4 {
                geoms.insert(
                    id,
                    test_face(id, [f64::from(x) * pitch, f64::from(y) * pitch, 0.0]),
                );
                id += 1;
            }
        }

        let candidate =
            infer_lattice(&geoms, GEOM_TOL_MM).ok_or_else(|| anyhow::anyhow!("missing lattice"))?;
        assert_eq!(candidate.axis_index, 0);
        assert!((candidate.pitch_mm - pitch).abs() < 1e-12);
        assert_eq!(candidate.sites, 4);
        assert_eq!(candidate.votes, 4);
        Ok(())
    }

    #[test]
    fn pitch_is_measured_independently_of_source_tolerance_grid() -> anyhow::Result<()> {
        let pitch = 1.537;
        for tolerance in [0.01, 0.03, 0.05] {
            let mut geoms = HashMap::new();
            for row in 0..4_u32 {
                for site in 0..9_u32 {
                    let id = u64::from(row * 9 + site + 1);
                    let x = f64::from(site).mul_add(pitch, -7.123);
                    // Uneven transverse spacing leaves only the axial periodic family.
                    let y = [0.0, 3.81, 8.29, 15.07][row as usize];
                    geoms.insert(id, test_face(id, [x, y, 0.]));
                }
            }
            let candidate = infer_lattice(&geoms, tolerance)
                .ok_or_else(|| anyhow::anyhow!("missing measured lattice"))?;
            assert_eq!(candidate.axis_index, 0);
            assert_eq!(candidate.votes, 4);
            assert_eq!(candidate.sites, 9);
            assert!((candidate.pitch_mm - pitch).abs() < 1e-12);
        }
        let observations = [
            (0., 1),
            (pitch + 0.006, 2),
            (pitch * 2. - 0.003, 3),
            (pitch * 3., 4),
        ];
        let (_, residual) = fit_dense_row(&observations, 0.01)
            .ok_or_else(|| anyhow::anyhow!("bounded source deviations"))?;
        assert!(residual <= 0.01);
        Ok(())
    }

    fn overlay_partition(offsets: &[f64]) -> (Partition, HashSet<u64>) {
        let pitch = 2.54;
        let centers = (0_i32..6).map(|i| f64::from(i) * pitch).collect::<Vec<_>>();
        let mut geoms = HashMap::new();
        let mut fixed = HashSet::new();
        let mut id = 1_u64;
        for &offset in offsets {
            for &center in centers.iter().take(4) {
                geoms.insert(id, test_face(id, [center + offset, 3.81, 8.5]));
                fixed.insert(id);
                id += 1;
            }
        }
        let candidate = LatticeCandidate {
            axis_index: 0,
            pitch_mm: pitch,
            tolerance_mm: GEOM_TOL_MM,
            residual_mm: 0.0,
            sites: centers.len(),
            votes: MIN_LATTICE_FAMILY_VOTES,
            site_family_rows: Vec::new(),
        };
        let mut partition = Partition {
            centers,
            site_of: HashMap::new(),
            sites: vec![Vec::new(); 6],
            gap_of: HashMap::new(),
            gaps: vec![Vec::new(); 5],
            stretch: HashSet::new(),
            fixed: fixed.clone(),
            score: [0; 8],
        };
        promote_periodic_overlays(&geoms, &candidate, &mut partition);
        (partition, fixed)
    }

    #[test]
    fn promotes_long_exact_overlay_row_into_sites() -> anyhow::Result<()> {
        let (partition, _) = overlay_partition(&[0.4]);
        assert!(partition.fixed.is_empty());
        assert_eq!(
            partition.sites.iter().map(Vec::len).collect::<Vec<_>>(),
            [1, 1, 1, 1, 0, 0]
        );
        Ok(())
    }

    #[test]
    fn promotes_interleaved_exact_overlay_phases() -> anyhow::Result<()> {
        let (partition, _) = overlay_partition(&[0.4, 1.0]);
        assert!(partition.fixed.is_empty());
        assert_eq!(
            partition.sites.iter().map(Vec::len).collect::<Vec<_>>(),
            [2, 2, 2, 2, 0, 0]
        );
        Ok(())
    }

    #[test]
    fn ambiguous_half_pitch_overlay_row_stays_fixed() -> anyhow::Result<()> {
        let (partition, fixed) = overlay_partition(&[2.54 * 0.5]);
        assert_eq!(partition.fixed, fixed);
        assert!(partition.sites.iter().all(Vec::is_empty));
        Ok(())
    }

    #[test]
    fn symmetry_metric_is_zero_for_palindrome() {
        assert_eq!(symmetric_abs_difference(&[74, 71, 70, 71, 74]), 0);
    }

    #[test]
    fn symmetry_metric_detects_shifted_origin() {
        assert!(symmetric_abs_difference(&[78, 71, 70, 71, 74]) > 0);
    }
}
