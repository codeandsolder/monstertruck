use crate::brep::{self, CircleSupport, CurveSupport, SurfaceSupport};
#[cfg(test)]
use crate::math3::mul;
use crate::math3::{cross, dot, normalize, sub};
use crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use crate::step_graph::build_index;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
#[cfg(test)]
use monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
use monstertruck_io::step::load::units::SourceLengthUnits;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;
use std::collections::BTreeMap;
use step_p21::ast::EntityInstance;

mod discovery;
pub(crate) mod resize_proof;
use discovery::{
    GapCensus, ShapeAgreementCache, intrinsic_groups, proposed_axes, translation_rows,
};
mod translation;
pub use resize_proof::PeriodicResizeBoundaryProof;
pub use translation::PeriodicRepeatBoundaryProof;

pub(crate) fn coincident_edge_residual(
    a: &brep::OrientedEdgeUse,
    b: &brep::OrientedEdgeUse,
    tolerance_mm: f64,
) -> Option<f64> {
    translation::edge_residual(a, b, [0.; 3], tolerance_mm)
}

pub(crate) fn translated_patch_residual(
    solid: &ReducedSolid,
    source: &[u64],
    target: &[u64],
    displacement: [f64; 3],
) -> Option<f64> {
    translation::patch_correspondence(
        solid,
        source,
        target,
        displacement,
        solid.recovery_tolerance_mm(),
    )
}

#[cfg(test)]
const GEOM_TOL_MM: f64 = NATIVE_STEP_RECOVERY_MM;
// The old four-by-four evidence floor is only a search priority. A
// single family with two distinct stations already determines a translation.
const PREFERRED_FAMILY_INSTANCES: usize = 4;
const PREFERRED_FAMILY_VOTES: usize = 4;

#[derive(Clone, Copy)]
struct EvidenceFloor {
    instances: usize,
    families: usize,
}

impl EvidenceFloor {
    const PREFERRED: Self = Self {
        instances: PREFERRED_FAMILY_INSTANCES,
        families: PREFERRED_FAMILY_VOTES,
    };
    const MINIMAL: Self = Self {
        instances: 2,
        families: 1,
    };
}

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
    pub repeat_boundary_proof: Option<PeriodicRepeatBoundaryProof>,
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
    support_axis: [f64; 3],
    local_points: Vec<[f64; 3]>,
    points: Vec<[f64; 3]>,
    full_circles: Vec<CircleSupport>,
}

#[derive(Debug, Clone)]
struct LatticeCandidate {
    axis_index: usize,
    axis: [f64; 3],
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
    site_of: FxHashMap<u64, usize>,
    sites: Vec<Vec<u64>>,
    gap_of: FxHashMap<u64, usize>,
    gaps: Vec<Vec<u64>>,
    stretch: FxHashSet<u64>,
    fixed: FxHashSet<u64>,
    score: [i64; 8],
}

#[must_use = "The computed detect periodic chains collection is returned and must be retained or inspected."]
pub fn detect_periodic_chains(entities: &[EntityInstance]) -> Vec<PeriodicChainPattern> {
    let index = build_index(entities);
    detect_periodic_chains_with_index(entities, &index)
}

pub(crate) fn detect_periodic_chains_with_index(
    entities: &[EntityInstance],
    index: &std::collections::HashMap<u64, usize>,
) -> Vec<PeriodicChainPattern> {
    let units = SourceLengthUnits::new(entities, index);
    let mut out = brep::manifold_solid_ids(entities)
        .into_iter()
        .filter_map(|id| {
            let space = units.model_space(id).ok()?;
            let tolerance = monstertruck_core::tolerance::native_step_recovery_mm(
                units.declared_uncertainties_mm().get(&id).copied(),
            );
            let solid = ReducedSolid::from_step(id, entities, index, space, tolerance)?;
            detect_from_reduced(&solid, true)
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
pub(crate) fn detect_proven_from_reduced(solid: &ReducedSolid) -> Option<PeriodicChainPattern> {
    detect_from_reduced(solid, false)
}

/// The diagnostic API also retains the first plausible unproven partition.
/// Recovery requests only a proof and need not materialize diagnostics.
fn detect_from_reduced(
    solid: &ReducedSolid,
    retain_diagnostic: bool,
) -> Option<PeriodicChainPattern> {
    let face_ids = solid.faces().map(|face| face.id).collect::<Vec<_>>();
    let geoms = solid
        .faces()
        .filter_map(|face| Some((face.id, face_geometry(face, solid.recovery_tolerance_mm())?)))
        .collect::<FxHashMap<_, _>>();
    let missing = face_ids.len().saturating_sub(geoms.len());
    let mut diagnostic = None;
    let closed = solid.validate_closed_topology().is_some();
    if !retain_diagnostic && (missing != 0 || !closed) {
        return None;
    }
    let mut shape_cache = ShapeAgreementCache::default();
    // Geometry evidence is invariant across projections. Reuse a single
    // scratch map rather than cloning every face and its boundary per pitch.
    let mut projected = None;
    let mut projected_frame = None;
    let mut source_edges = None;
    // Try the most strongly supported proposals before enumerating weaker
    // alternatives. The second tier is not a weaker geometric proof.
    let preferred = infer_lattices(
        &geoms,
        solid.recovery_tolerance_mm(),
        EvidenceFloor::PREFERRED,
        &mut shape_cache,
    );
    for floor in [EvidenceFloor::PREFERRED, EvidenceFloor::MINIMAL] {
        let alternatives;
        let candidates = if floor.instances == EvidenceFloor::PREFERRED.instances {
            &preferred
        } else {
            alternatives = infer_lattices(
                &geoms,
                solid.recovery_tolerance_mm(),
                floor,
                &mut shape_cache,
            );
            &alternatives
        };
        for candidate in candidates {
            if floor.instances == EvidenceFloor::MINIMAL.instances
                && preferred
                    .iter()
                    .any(|previous| same_lattice(previous, candidate))
            {
                continue;
            }
            let geometry = if let Some(frame) = noncartesian_frame(candidate.axis) {
                let scratch = projected.get_or_insert_with(|| geoms.clone());
                if projected_frame != Some(frame) {
                    project_geometries(scratch, frame);
                    projected_frame = Some(frame);
                }
                scratch
            } else {
                &geoms
            };
            let need_diagnostic = retain_diagnostic && diagnostic.is_none();
            // Stretch faces are never reassigned by the partition or overlay
            // search. Even granting every other face to the repeat, this
            // candidate cannot meet the existing proof coverage requirement.
            if !need_diagnostic && !can_cover_half(geometry, candidate, face_ids.len()) {
                continue;
            }
            let Some(partition) = choose_partition(geometry, candidate, &mut shape_cache) else {
                continue;
            };
            if !need_diagnostic
                && !covers_half(
                    partition.site_of.len() + partition.gap_of.len(),
                    face_ids.len(),
                )
            {
                continue;
            }
            let Some(mut pattern) = build_pattern(
                solid.solid_id(),
                &face_ids,
                geometry,
                candidate,
                partition,
                missing,
                &mut source_edges,
                need_diagnostic,
            ) else {
                continue;
            };
            pattern.read_only_proven &= closed;
            if pattern.read_only_proven {
                pattern.repeat_boundary_proof = translation::prove_repeat(solid, &pattern);
                if pattern.repeat_boundary_proof.is_some() {
                    return Some(pattern);
                }
                // A plausible partition without bounded translated patch
                // correspondence is diagnostic evidence, not a proven chain.
                pattern.read_only_proven = false;
            }
            if need_diagnostic {
                // Missing face geometry or an open source makes a complete
                // repeat proof impossible for every partition. Preserve the
                // same first diagnostic without exhaustively ranking further
                // proposals that cannot be promoted.
                if missing != 0 || !closed {
                    return Some(pattern);
                }
                diagnostic = Some(pattern);
            }
        }
    }
    diagnostic
}

type Row = Vec<(f64, u64)>;

const CARTESIAN_AXES: [[f64; 3]; 3] = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];

/// The local coordinate frame is used only for station and interval tests.
/// World-space support and boundary geometry stay unchanged.
fn noncartesian_frame(axis: [f64; 3]) -> Option<[[f64; 3]; 3]> {
    if CARTESIAN_AXES.iter().any(|&a| {
        crate::math3::distance(a, axis) <= DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction
    }) {
        return None;
    }
    let reference = CARTESIAN_AXES
        .into_iter()
        .min_by(|&a, &b| dot(a, axis).abs().total_cmp(&dot(b, axis).abs()))?;
    let transverse = normalize(cross(axis, reference), 0.)?;
    Some([axis, transverse, cross(axis, transverse)])
}

fn project_geometries(geoms: &mut FxHashMap<u64, FaceGeom>, frame: [[f64; 3]; 3]) {
    for geom in geoms.values_mut() {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for i in 0..3 {
            for &point in &geom.points {
                let value = dot(point, frame[i]);
                lo[i] = lo[i].min(value);
                hi[i] = hi[i].max(value);
            }
            for circle in &geom.full_circles {
                let center = dot(circle.center_mm, frame[i]);
                let radius = circle.radius_mm * crate::math3::norm(cross(circle.normal, frame[i]));
                lo[i] = lo[i].min(center - radius);
                hi[i] = hi[i].max(center + radius);
            }
        }
        geom.lo = lo;
        geom.hi = hi;
        geom.center = std::array::from_fn(|i| f64::midpoint(lo[i], hi[i]));
        geom.span = std::array::from_fn(|i| hi[i] - lo[i]);
    }
}

#[derive(Clone, Copy)]
struct DenseRowFit {
    least_squares_pitch: f64,
    lower: f64,
    upper: f64,
}

/// A row fits a common pitch iff the intervals for its constant phase
/// intersect. Eliminate that phase analytically: for every pair i < j,
/// the displacement (j-i)*pitch must agree within twice the fit allowance.
/// The intersection of these continuous slope intervals is necessary and
/// sufficient, including rows whose unconstrained LS pitch is inadmissible.
fn dense_row_fit(row: &[(f64, u64)], tolerance_mm: f64) -> Option<DenseRowFit> {
    let count = crate::numeric::exact_usize_to_f64(row.len())?;
    if row.len() < 2
        || !tolerance_mm.is_finite()
        || tolerance_mm < 0.0
        || row.iter().any(|(station, _)| !station.is_finite())
        || row.windows(2).any(|p| p[0].0 >= p[1].0)
    {
        return None;
    }
    let origin = row.first()?.0;
    let mid = (count - 1.) * 0.5;
    let mut numerator = 0.;
    let mut denominator = 0.;
    let mut lower = 0.0_f64;
    let mut upper = f64::INFINITY;
    for (i, &(x, _)) in row.iter().enumerate() {
        let t = crate::numeric::exact_usize_to_f64(i)? - mid;
        numerator = t.mul_add(x - origin, numerator);
        denominator = t.mul_add(t, denominator);
        for (j, &(y, _)) in row[i + 1..].iter().enumerate() {
            let steps = crate::numeric::exact_usize_to_f64(j + 1)?;
            let displacement = y - x;
            lower = lower.max(2.0_f64.mul_add(-tolerance_mm, displacement) / steps);
            upper = upper.min(2.0_f64.mul_add(tolerance_mm, displacement) / steps);
            // Every additional pair can only narrow the feasible interval.
            // A contradicted row cannot become valid by considering more pairs.
            if lower > upper || upper <= 0.0 {
                return None;
            }
        }
    }
    let least_squares_pitch = numerator / denominator;
    (least_squares_pitch.is_finite() && upper.is_finite() && upper > 0. && lower <= upper)
        .then_some(DenseRowFit {
            least_squares_pitch,
            lower,
            upper,
        })
}

#[cfg(test)]
fn fit_dense_row(row: &[(f64, u64)], tolerance_mm: f64) -> Option<(f64, f64)> {
    let fit = dense_row_fit(row, tolerance_mm)?;
    let pitch = fit.least_squares_pitch.clamp(fit.lower, fit.upper);
    let residual = row_residual(row, pitch)?;
    (pitch > 0. && residual <= tolerance_mm).then_some((pitch, residual))
}

/// The maximum-support common pitch lies in the overlap of closed row
/// intervals. Each maximal overlap starts at a lower endpoint; evaluate
/// those instead of testing only the individual least-squares estimates.
fn common_pitches(
    rows: &[(Row, DenseRowFit)],
    tolerance_mm: f64,
    min_families: usize,
) -> Vec<(Vec<Row>, f64, f64)> {
    let mut starts = rows.iter().map(|(_, fit)| fit.lower).collect::<Vec<_>>();
    starts.sort_unstable_by(f64::total_cmp);
    starts.dedup_by(|a, b| a.total_cmp(b).is_eq());
    let mut out = Vec::new();
    for start in starts {
        let matched = rows
            .iter()
            .filter(|(_, fit)| fit.lower <= start && start <= fit.upper)
            .collect::<Vec<_>>();
        if matched.len() < min_families {
            continue;
        }
        let Some(count) = crate::numeric::exact_usize_to_f64(matched.len()) else {
            continue;
        };
        let upper = matched
            .iter()
            .map(|(_, fit)| fit.upper)
            .fold(f64::INFINITY, f64::min);
        // All rows have the same station count, hence equal LS weight.
        let reference = matched[0].1.least_squares_pitch;
        let mean = reference
            + matched
                .iter()
                .map(|(_, fit)| fit.least_squares_pitch - reference)
                .sum::<f64>()
                / count;
        let pitch = mean.clamp(start, upper);
        if pitch <= 0. || !pitch.is_finite() {
            continue;
        }
        let Some(residual) = matched.iter().try_fold(0.0_f64, |max, (row, _)| {
            Some(max.max(row_residual(row, pitch)?))
        }) else {
            continue;
        };
        if residual <= tolerance_mm {
            out.push((
                matched.into_iter().map(|(row, _)| row.clone()).collect(),
                pitch,
                residual,
            ));
        }
    }
    out
}

/// The best constant phase for a prescribed pitch is the midpoint of the
/// extremal residuals. Every observed station must fit; no pairwise drift.
fn row_residual(row: &[(f64, u64)], pitch: f64) -> Option<f64> {
    if !pitch.is_finite() || pitch <= 0.0 {
        return None;
    }
    let origin = row.first()?.0;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for (i, &(x, _)) in row.iter().enumerate() {
        let residual = (-pitch).mul_add(crate::numeric::exact_usize_to_f64(i)?, x - origin);
        if !residual.is_finite() {
            return None;
        }
        lo = lo.min(residual);
        hi = hi.max(residual);
    }
    let residual = (hi - lo) * 0.5;
    residual.is_finite().then_some(residual)
}

#[cfg(test)]
fn infer_lattice(geoms: &FxHashMap<u64, FaceGeom>, tolerance_mm: f64) -> Option<LatticeCandidate> {
    let mut shape_cache = ShapeAgreementCache::default();
    infer_lattices(
        geoms,
        tolerance_mm,
        EvidenceFloor::PREFERRED,
        &mut shape_cache,
    )
    .into_iter()
    .next()
    .or_else(|| {
        infer_lattices(
            geoms,
            tolerance_mm,
            EvidenceFloor::MINIMAL,
            &mut shape_cache,
        )
        .into_iter()
        .next()
    })
}

/// Try the precise and source-accuracy proposal scales independently. A
/// nearby distinct face must not suppress a valid exact repeat family, and
/// a noisy repeat family must not require exact numerical coincidence.
fn infer_lattices(
    geoms: &FxHashMap<u64, FaceGeom>,
    tolerance_mm: f64,
    floor: EvidenceFloor,
    shape_cache: &mut ShapeAgreementCache,
) -> Vec<LatticeCandidate> {
    let mut candidates = Vec::new();
    for grouping_tolerance in [NUMERICAL_GEOMETRY_TOL_MM.min(tolerance_mm), tolerance_mm] {
        let groups = intrinsic_groups(
            geoms.values(),
            grouping_tolerance,
            floor.instances,
            shape_cache,
        );
        let mut scale_candidates = Vec::new();
        for (axis_index, axis) in CARTESIAN_AXES.into_iter().enumerate() {
            infer_axis_lattice(
                geoms,
                &groups,
                (axis_index, axis),
                grouping_tolerance,
                tolerance_mm,
                floor,
                &mut scale_candidates,
            );
        }
        for axis in proposed_axes(geoms, &groups, grouping_tolerance, floor) {
            infer_axis_lattice(
                geoms,
                &groups,
                (0, axis),
                grouping_tolerance,
                tolerance_mm,
                floor,
                &mut scale_candidates,
            );
        }
        // Select the strongest candidate using the existing numerical tie
        // policy. Keep every other candidate for later proof rather than
        // silently dropping alternate axes, counts and pitch intervals.
        if let Some(best) = scale_candidates
            .iter()
            .enumerate()
            .fold(
                None::<(usize, &LatticeCandidate)>,
                |best, (index, candidate)| {
                    if best.is_none_or(|(_, current)| better_lattice(candidate, current)) {
                        Some((index, candidate))
                    } else {
                        best
                    }
                },
            )
            .map(|(index, _)| index)
        {
            candidates.push(scale_candidates.swap_remove(best));
        }
        if floor.instances == EvidenceFloor::MINIMAL.instances {
            candidates.extend(scale_candidates);
        }
    }
    // A total order (unlike a tolerance comparator) is necessary for sorting
    // the exhaustive tier. Preserve the existing preferred-tier tie policy.
    if floor.instances == EvidenceFloor::PREFERRED.instances {
        if candidates.len() == 2 && better_lattice(&candidates[1], &candidates[0]) {
            candidates.swap(0, 1);
        }
    } else {
        candidates.sort_by(|a, b| {
            b.votes
                .cmp(&a.votes)
                .then_with(|| b.sites.cmp(&a.sites))
                .then_with(|| a.residual_mm.total_cmp(&b.residual_mm))
                .then_with(|| a.pitch_mm.total_cmp(&b.pitch_mm))
                .then_with(|| a.axis_index.cmp(&b.axis_index))
        });
    }
    candidates.dedup_by(|a, b| same_lattice(a, b));
    candidates
}

fn same_lattice(a: &LatticeCandidate, b: &LatticeCandidate) -> bool {
    crate::math3::distance(a.axis, b.axis) <= DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction
        && (a.pitch_mm - b.pitch_mm).abs() <= NUMERICAL_GEOMETRY_TOL_MM
        && a.site_family_rows == b.site_family_rows
}

fn infer_axis_lattice(
    geoms: &FxHashMap<u64, FaceGeom>,
    groups: &[Vec<u64>],
    (axis_index, axis): (usize, [f64; 3]),
    grouping_tolerance: f64,
    tolerance_mm: f64,
    floor: EvidenceFloor,
    candidates: &mut Vec<LatticeCandidate>,
) {
    let frame = noncartesian_frame(axis).unwrap_or_else(|| cartesian_frame(axis_index));
    let rows = translation_rows(geoms, groups, frame, grouping_tolerance, floor.instances);
    let mut by_count = BTreeMap::<usize, Vec<(Row, DenseRowFit)>>::new();
    for row in rows {
        if let Some(fit) = dense_row_fit(&row, tolerance_mm) {
            by_count.entry(row.len()).or_default().push((row, fit));
        }
    }
    for (sites, rows) in by_count {
        for (matched, pitch_mm, residual_mm) in common_pitches(&rows, tolerance_mm, floor.families)
        {
            candidates.push(LatticeCandidate {
                axis_index,
                axis,
                pitch_mm,
                tolerance_mm,
                residual_mm,
                sites,
                votes: matched.len(),
                site_family_rows: matched,
            });
        }
    }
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
        .then_with(|| {
            if (a.pitch_mm - b.pitch_mm).abs() <= NUMERICAL_GEOMETRY_TOL_MM {
                std::cmp::Ordering::Equal
            } else {
                b.pitch_mm.total_cmp(&a.pitch_mm)
            }
        })
        .then_with(|| {
            noncartesian_frame(b.axis)
                .is_some()
                .cmp(&noncartesian_frame(a.axis).is_some())
        })
        .then_with(|| b.axis_index.cmp(&a.axis_index))
        .is_gt()
}

/// The required 50% coverage is exact for integral face counts. Retain the
/// same f64 conversion boundary used by the final proof.
fn covers_half(periodic: usize, total: usize) -> bool {
    crate::numeric::exact_usize_to_f64(periodic)
        .zip(crate::numeric::exact_usize_to_f64(total.max(1)))
        .is_some_and(|(periodic, total)| periodic / total >= 0.5)
}

fn can_cover_half(
    geoms: &FxHashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
    total: usize,
) -> bool {
    let axis = candidate.axis_index;
    let limit = candidate.pitch_mm + candidate.tolerance_mm;
    let short_faces = geoms
        .values()
        .filter(|face| face.span[axis].partial_cmp(&limit) != Some(std::cmp::Ordering::Greater))
        .count();
    if covers_half(short_faces, total) {
        return true;
    }
    // Site-family assignment precedes stretch classification. Count those
    // long faces as well, even if a later consistency check rejects the row.
    let assigned_long = candidate
        .site_family_rows
        .iter()
        .flatten()
        .filter_map(|&(_, id)| geoms.get(&id))
        .filter(|face| face.span[axis] > limit)
        .map(|face| face.id)
        .collect::<FxHashSet<_>>();
    covers_half(short_faces + assigned_long.len(), total)
}

fn choose_partition(
    geoms: &FxHashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
    shape_cache: &mut ShapeAgreementCache,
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
    let mut overlays = None;
    let mut seed = None;
    let mut gap_memo = None;
    let mut promotions = Vec::new();
    let stations = (0..candidate.sites)
        .map(crate::numeric::exact_usize_to_f64)
        .collect::<Option<Vec<_>>>()?;
    let &last_station = stations.last()?;
    let mut centers = Vec::with_capacity(stations.len());
    let mut gap_candidates = vec![Vec::new(); stations.len().saturating_sub(1)];
    for start in starts {
        if !has_station(&observations, pitch.mul_add(last_station, start), tolerance) {
            continue;
        }
        centers.clear();
        centers.extend(stations.iter().map(|&site| pitch.mul_add(site, start)));
        if centers
            .iter()
            .any(|&center| !has_station(&observations, center, tolerance))
        {
            continue;
        }
        let observation_score = i64::try_from(count_station_observations(
            &observations,
            &centers,
            tolerance,
        ))
        .ok()?;
        if seed.is_none() {
            seed = Some(PartitionSeed::new(geoms, candidate)?);
        }
        let seed = seed.as_mut()?;
        let memo = classify_gaps(
            geoms,
            &centers,
            candidate,
            seed,
            &mut gap_candidates,
            &mut gap_memo,
        )?;
        let overlay_rows =
            overlays.get_or_insert_with(|| overlay_rows(geoms, candidate, shape_cache));
        let runs = memo
            .overlay_runs
            .get_or_init(|| eligible_overlay_runs(overlay_rows, candidate, &memo.fixed));
        overlay_promotions(runs, candidate, &centers, &mut promotions);
        promotions.retain(|(face, _)| memo.fixed.contains(face));
        let score = phase_score(
            geoms,
            seed,
            memo,
            &centers,
            &promotions,
            candidate,
            observation_score,
        );
        if best.as_ref().is_none_or(|old| {
            score > old.score || score == old.score && centers[0] > old.centers[0]
        }) {
            // Only a new winner needs its complete provenance materialized.
            let mut partition = Partition {
                centers: centers.clone(),
                site_of: seed.site_of.clone(),
                sites: seed.sites.clone(),
                gap_of: memo.gap_of.clone(),
                gaps: memo.gaps.clone(),
                stretch: seed.stretch.clone(),
                fixed: memo.fixed.clone(),
                score,
            };
            apply_promotions(&mut partition, &promotions);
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

/// Count the union of closed station windows on the ordered observations.
/// Compare differences directly, rather than rounding a center +/- tolerance
/// endpoint, so boundary membership is identical to `has_station`.
fn count_station_observations(observations: &[f64], centers: &[f64], tolerance: f64) -> usize {
    if !tolerance.is_finite()
        || tolerance < 0.0
        || centers.iter().any(|c| !c.is_finite())
        || observations.first().is_some_and(|x| !x.is_finite())
        || observations.last().is_some_and(|x| !x.is_finite())
    {
        return observations
            .iter()
            .filter(|&&x| has_station(centers, x, tolerance))
            .count();
    }
    let mut end = 0;
    let mut count = 0;
    for &center in centers {
        let lo = observations.partition_point(|&x| center - x > tolerance);
        let hi = observations.partition_point(|&x| x - center <= tolerance);
        count += hi.saturating_sub(lo.max(end));
        end = end.max(hi);
    }
    count
}

fn overlay_rows(
    geoms: &FxHashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
    shape_cache: &mut ShapeAgreementCache,
) -> Vec<Row> {
    let axis = candidate.axis_index;
    let tolerance = candidate.tolerance_mm;
    let assigned = candidate
        .site_family_rows
        .iter()
        .flatten()
        .map(|&(_, id)| id)
        .collect::<FxHashSet<_>>();
    let mut rows = Vec::new();
    for grouping_tolerance in [NUMERICAL_GEOMETRY_TOL_MM.min(tolerance), tolerance] {
        let groups = intrinsic_groups(
            geoms.values().filter(|face| {
                !assigned.contains(&face.id) && face.span[axis] <= candidate.pitch_mm + tolerance
            }),
            grouping_tolerance,
            2,
            shape_cache,
        );
        rows.extend(translation_rows(
            geoms,
            &groups,
            cartesian_frame(axis),
            grouping_tolerance,
            2,
        ));
    }
    rows
}

/// Run discovery depends on the fixed face membership and the pitch, not
/// on the trial phase. Reuse it until gap classification changes.
fn eligible_overlay_runs(
    rows: &[Row],
    candidate: &LatticeCandidate,
    fixed: &FxHashSet<u64>,
) -> Vec<Row> {
    let sites = candidate.sites;
    let min_run = sites.saturating_sub(2).max(2);
    if sites < 2 || candidate.pitch_mm <= 0.0 {
        return Vec::new();
    }
    let mut runs = Vec::new();
    let mut remaining = Row::new();
    for row in rows {
        if row.len() < min_run {
            continue;
        }
        remaining.clear();
        remaining.extend(row.iter().copied().filter(|&(_, id)| fixed.contains(&id)));
        if remaining.len() >= min_run {
            runs.extend(
                periodic_runs(&remaining, candidate.pitch_mm, candidate.tolerance_mm)
                    .into_iter()
                    .filter(|run| (min_run..=sites).contains(&run.len())),
            );
        }
    }
    runs
}

fn overlay_promotions(
    runs: &[Row],
    candidate: &LatticeCandidate,
    centers: &[f64],
    promote: &mut Vec<(u64, usize)>,
) {
    promote.clear();
    for run in runs {
        if let Some(site_start) =
            overlay_site_alignment(run, centers, candidate.pitch_mm, candidate.tolerance_mm)
        {
            promote.extend(
                run.iter()
                    .enumerate()
                    .map(|(index, &(_, face))| (face, site_start + index)),
            );
        }
    }
    promote.sort_unstable();
    promote.dedup();
    if promote.windows(2).any(|pair| pair[0].0 == pair[1].0) {
        promote.clear();
    }
}

fn apply_promotions(partition: &mut Partition, promote: &[(u64, usize)]) {
    for &(face, site) in promote {
        if partition.fixed.remove(&face) {
            partition.site_of.insert(face, site);
            partition.sites[site].push(face);
        }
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
        while let Some(step) = crate::numeric::exact_usize_to_f64(run.len()) {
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
    let candidate = |i: usize| {
        let error = (row.get(i)?.0 - target).abs();
        (error <= tolerance).then_some((i, error))
    };
    let left = pos.checked_sub(1).and_then(candidate);
    let right = candidate(pos);
    let (index, _) = match (left, right) {
        (Some(a), Some(b)) => {
            if (a.1 - b.1).abs() <= NUMERICAL_GEOMETRY_TOL_MM {
                return None;
            }
            if a.1.total_cmp(&b.1).is_le() { a } else { b }
        }
        (Some(item), None) | (None, Some(item)) => item,
        (None, None) => return None,
    };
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
    let limit = pitch.mul_add(0.5, tolerance);
    let mut best: Option<(usize, f64)> = None;
    let mut second: Option<f64> = None;
    for (i, &center) in centers
        .iter()
        .take(centers.len().checked_sub(run.len())? + 1)
        .enumerate()
    {
        let error = (run[0].0 - center).abs();
        if error.partial_cmp(&limit).is_none_or(|order| order.is_gt()) {
            continue;
        }
        if best.is_none_or(|(_, previous)| error.total_cmp(&previous).is_lt()) {
            second = best.map(|(_, previous)| previous);
            best = Some((i, error));
        } else if second.is_none_or(|previous| error.total_cmp(&previous).is_lt()) {
            second = Some(error);
        }
    }
    let (index, error) = best?;
    if second.is_some_and(|other| (other - error).abs() <= tolerance) {
        return None;
    }
    Some(index)
}

/// The proven family assignment and stretch classification depend on the
/// candidate pitch, not on the trial phase. Build them once per candidate.
/// Contiguous, candidate-invariant evidence for the hot gap loop. The
/// source `FaceGeom` map is only needed to construct it once, not once per
/// face and phase. Retain the original remaining-set traversal order.
struct AxialFace {
    id: u64,
    center: f64,
    lo: f64,
    hi: f64,
}

struct PartitionSeed {
    site_of: FxHashMap<u64, usize>,
    sites: Vec<Vec<u64>>,
    stretch: FxHashSet<u64>,
    remaining: FxHashSet<u64>,
    axial: Vec<AxialFace>,
    ordered_centers: std::cell::OnceCell<Vec<f64>>,
    gap_census: Option<GapCensus>,
}

impl PartitionSeed {
    fn new(geoms: &FxHashMap<u64, FaceGeom>, candidate: &LatticeCandidate) -> Option<Self> {
        let sites_count = candidate.sites;
        let axis = candidate.axis_index;
        let pitch = candidate.pitch_mm;
        if sites_count < 2 {
            return None;
        }
        let mut site_of = FxHashMap::<u64, usize>::default();
        let mut sites = vec![Vec::<u64>::new(); sites_count];
        let mut stretch = FxHashSet::<u64>::default();
        let mut remaining = geoms.keys().copied().collect::<FxHashSet<_>>();

        // The lattice inference already proved exact translated face families.
        // Assign these before identifying long, nonperiodic stretch faces.
        let tolerance = candidate.tolerance_mm;
        for row in &candidate.site_family_rows {
            if row.len() != sites_count || row_residual(row, pitch)? > tolerance {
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
        for site in &mut sites {
            site.sort_unstable();
        }
        let axial = remaining
            .iter()
            .map(|&id| {
                let geom = &geoms[&id];
                AxialFace {
                    id,
                    center: geom.center[axis],
                    lo: geom.lo[axis],
                    hi: geom.hi[axis],
                }
            })
            .collect();
        Some(Self {
            site_of,
            sites,
            stretch,
            remaining,
            axial,
            ordered_centers: std::cell::OnceCell::new(),
            gap_census: None,
        })
    }
}

/// Count negative and positive fixed-end evidence using the original strict
/// inequalities. Unordered coordinates remain middle observations.
fn side_counts(centers: &[f64], lower: f64, upper: f64) -> (usize, usize) {
    let mut negative = 0;
    let mut positive = 0;
    for &center in centers {
        if center < lower {
            negative += 1;
        } else if center > upper {
            positive += 1;
        }
    }
    (negative, positive)
}

impl PartitionSeed {
    fn remaining_sides(&self, lower: f64, upper: f64) -> (usize, usize) {
        let ordered = self.ordered_centers.get_or_init(|| {
            let mut centers = self
                .axial
                .iter()
                .map(|face| face.center)
                .filter(|center| !center.is_nan())
                .collect::<Vec<_>>();
            centers.sort_unstable_by(f64::total_cmp);
            centers
        });
        if lower <= upper {
            let negative = ordered.partition_point(|&center| center < lower);
            let positive = ordered.len() - ordered.partition_point(|&center| center <= upper);
            (negative, positive)
        } else {
            // Preserve the first-branch priority even for unordered or
            // reversed bounds rather than subtract overlapping intervals.
            side_counts(ordered, lower, upper)
        }
    }
}

/// Keep evidence only for the smaller side of the gap/fixed partition.
/// A sparse gap subtracts its members from the unchanged candidate census;
/// a dense gap directly counts the remaining fixed centers.
enum FixedCenterCensus {
    Fixed(Vec<f64>),
    Excluded(Vec<f64>),
}

impl FixedCenterCensus {
    fn sides(&self, seed: &PartitionSeed, lower: f64, upper: f64) -> (usize, usize) {
        match self {
            Self::Fixed(centers) => side_counts(centers, lower, upper),
            Self::Excluded(centers) => {
                let (negative, positive) = seed.remaining_sides(lower, upper);
                let (excluded_negative, excluded_positive) = side_counts(centers, lower, upper);
                (negative - excluded_negative, positive - excluded_positive)
            }
        }
    }
}

fn nearest_gap(mids: &[f64], center: f64) -> Option<(usize, f64)> {
    if !center.is_finite() {
        return mids
            .iter()
            .enumerate()
            .map(|(i, &mid)| (i, (center - mid).abs()))
            .min_by(|a, b| a.1.total_cmp(&b.1));
    }
    let pos = mids.partition_point(|&mid| mid < center);
    let left = pos.checked_sub(1).map(|i| (i, (center - mids[i]).abs()));
    let right = mids.get(pos).map(|&mid| (pos, (center - mid).abs()));
    let (index, error) = left
        .into_iter()
        .chain(right)
        .min_by(|a, b| a.1.total_cmp(&b.1))?;
    // Rounding can give the same distance to several earlier midpoints.
    // The original exhaustive minimum selects the first such midpoint.
    let first = mids[..index].partition_point(|&mid| (center - mid).abs() > error);
    Some((first, error))
}

/// Adjacent phase candidates often classify exactly the same gap members.
/// Keep only the previous correspondence, not an unbounded cache of phases.
struct GapMemo {
    candidates: Vec<Vec<u64>>,
    gaps: Vec<Vec<u64>>,
    gap_of: FxHashMap<u64, usize>,
    fixed: FxHashSet<u64>,
    fixed_centers: FixedCenterCensus,
    gap_mode: i64,
    gap_symmetry: i64,
    overlay_runs: std::cell::OnceCell<Vec<Row>>,
}

fn classify_gaps<'a>(
    geoms: &FxHashMap<u64, FaceGeom>,
    centers: &[f64],
    candidate: &LatticeCandidate,
    seed: &mut PartitionSeed,
    gap_candidates: &mut [Vec<u64>],
    gap_memo: &'a mut Option<GapMemo>,
) -> Option<&'a mut GapMemo> {
    let axis = candidate.axis_index;
    let pitch = candidate.pitch_mm;
    let tolerance = candidate.tolerance_mm;
    let mids = centers
        .windows(2)
        .map(|pair| f64::midpoint(pair[0], pair[1]))
        .collect::<smallvec::SmallVec<[f64; 16]>>();
    for gap in gap_candidates.iter_mut() {
        gap.clear();
    }
    // A single gap needs no nearest-neighbor search at all. The interval
    // tests still use exactly the same midpoint and rounding operations.
    if let [mid] = mids.as_slice() {
        let mid_hi = *mid + tolerance;
        let mid_lo = *mid - tolerance;
        let lo = centers[0] - tolerance;
        let hi = centers[1] + tolerance;
        for face in &seed.axial {
            if (face.center - mid).abs().partial_cmp(&pitch) != Some(std::cmp::Ordering::Greater)
                && face.lo < mid_hi
                && face.hi > mid_lo
                && face.lo >= lo
                && face.hi <= hi
            {
                gap_candidates[0].push(face.id);
            }
        }
    } else {
        for face in &seed.axial {
            let (gap_index, distance) = nearest_gap(&mids, face.center)?;
            if distance > pitch {
                continue;
            }
            if face.lo < mids[gap_index] + tolerance
                && face.hi > mids[gap_index] - tolerance
                && face.lo >= centers[gap_index] - tolerance
                && face.hi <= centers[gap_index + 1] + tolerance
            {
                gap_candidates[gap_index].push(face.id);
            }
        }
    }
    if gap_memo
        .as_ref()
        .is_none_or(|memo| memo.candidates.as_slice() != &*gap_candidates)
    {
        let remaining = &seed.remaining;
        let census = seed
            .gap_census
            .get_or_insert_with(|| GapCensus::new(geoms, remaining.iter().copied(), axis));
        let gaps = census.membership(
            gap_candidates,
            gap_memo.as_ref().map(|memo| memo.candidates.as_slice()),
            axis,
            pitch,
            tolerance,
        );
        let mut gap_of = FxHashMap::<u64, usize>::default();
        let mut fixed = seed.remaining.clone();
        for (index, faces) in gaps.iter().enumerate() {
            for &face in faces.iter() {
                gap_of.insert(face, index);
                fixed.remove(&face);
            }
        }
        let fixed_centers = if gap_of.len() <= fixed.len() {
            FixedCenterCensus::Excluded(
                gap_of.keys().map(|face| geoms[face].center[axis]).collect(),
            )
        } else {
            FixedCenterCensus::Fixed(fixed.iter().map(|face| geoms[face].center[axis]).collect())
        };
        let gap_counts = gaps
            .iter()
            .map(Vec::len)
            .collect::<smallvec::SmallVec<[usize; 16]>>();
        *gap_memo = Some(GapMemo {
            candidates: gap_candidates.to_vec(),
            gaps,
            gap_of,
            fixed,
            fixed_centers,
            gap_mode: i64::try_from(mode_frequency(&gap_counts)).unwrap_or(i64::MAX),
            gap_symmetry: i64::try_from(symmetric_abs_difference(&gap_counts)).unwrap_or(i64::MAX),
            overlay_runs: std::cell::OnceCell::new(),
        });
    }
    gap_memo.as_mut()
}

fn phase_score(
    geoms: &FxHashMap<u64, FaceGeom>,
    seed: &PartitionSeed,
    memo: &GapMemo,
    centers: &[f64],
    promotions: &[(u64, usize)],
    candidate: &LatticeCandidate,
    observation_score: i64,
) -> [i64; 8] {
    let mut site_counts = seed
        .sites
        .iter()
        .map(Vec::len)
        .collect::<smallvec::SmallVec<[usize; 16]>>();
    let midpoint = f64::midpoint(centers[0], centers[centers.len() - 1]);
    let lower = midpoint - candidate.tolerance_mm;
    let upper = midpoint + candidate.tolerance_mm;
    let (mut negative, mut positive) = memo.fixed_centers.sides(seed, lower, upper);
    for &(face, site) in promotions {
        site_counts[site] += 1;
        let center = geoms[&face].center[candidate.axis_index];
        if center < lower {
            negative -= 1;
        } else if center > upper {
            positive -= 1;
        }
    }
    let fixed = memo.fixed.len() - promotions.len();
    let middle = fixed - negative - positive;
    [
        -i64::try_from(negative.abs_diff(positive)).unwrap_or(i64::MAX),
        -i64::try_from(symmetric_abs_difference(&site_counts)).unwrap_or(i64::MAX),
        -memo.gap_symmetry,
        memo.gap_mode,
        i64::try_from(mode_frequency(&site_counts)).unwrap_or(i64::MAX),
        -i64::try_from(fixed).unwrap_or(i64::MAX),
        -i64::try_from(middle).unwrap_or(i64::MAX),
        observation_score,
    ]
}

#[expect(
    clippy::too_many_lines,
    reason = "topology recovery keeps sequential fail-closed proof stages explicit for auditability"
)]
fn build_pattern(
    solid_id: u64,
    all_face_ids: &[u64],
    geoms: &FxHashMap<u64, FaceGeom>,
    candidate: &LatticeCandidate,
    partition: Partition,
    faces_without_geometry: usize,
    source_edges: &mut Option<FxHashMap<u64, Vec<u64>>>,
    retain_unproven: bool,
) -> Option<PeriodicChainPattern> {
    let axis_index = candidate.axis_index;
    let axis = candidate.axis;

    let site_face_counts = partition.sites.iter().map(Vec::len).collect::<Vec<_>>();
    let gap_face_counts = partition.gaps.iter().map(Vec::len).collect::<Vec<_>>();
    let interior_site_face_count = mode_value(&site_face_counts).unwrap_or(0);
    let interior_gap_face_count = mode_value(&gap_face_counts).unwrap_or(0);

    // Positive-end editing preserves the prefix through site N-3 and moves
    // the tail beginning at the gap before site N-2. Classify fixed geometry
    // against that actual edit seam, not the whole-chain midpoint: a central
    // key/housing feature must remain stationary even if it happens to lie on
    // the positive half of the model.
    let seam = partition.centers.len().saturating_sub(3);
    let tail_split = f64::midpoint(
        *partition.centers.get(seam)?,
        *partition.centers.get(seam + 1)?,
    );
    let mut fixed_negative = Vec::new();
    let mut fixed_middle = Vec::new();
    let mut fixed_positive = Vec::new();
    for &face in &partition.fixed {
        let x = geoms[&face].center[axis_index];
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

    let periodic_faces = partition.site_of.len() + partition.gap_of.len();
    let repeat_coverage_ratio = crate::numeric::exact_usize_to_f64(periodic_faces)?
        / crate::numeric::exact_usize_to_f64(all_face_ids.len().max(1))?;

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

    let complete_partition = faces_without_geometry == 0
        && partition.site_of.len()
            + partition.gap_of.len()
            + partition.stretch.len()
            + partition.fixed.len()
            == all_face_ids.len();

    let partition_eligible = complete_partition
        && gap_symmetric
        && fixed_middle.is_empty()
        && gap_consistent
        && interior_consistent
        && repeat_coverage_ratio >= 0.5;
    if !retain_unproven && !partition_eligible {
        return None;
    }

    let edge_faces = source_edges.get_or_insert_with(|| {
        let mut edge_faces = FxHashMap::<u64, Vec<u64>>::default();
        for geom in geoms.values() {
            for &edge in &geom.edges {
                edge_faces.entry(edge).or_default().push(geom.id);
            }
        }
        edge_faces
    });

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
        let ca = face_category(a, &partition);
        let cb = face_category(b, &partition);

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
    }

    let adjacent_site_consistent = adjacent_site_edge_counts
        .first()
        .is_none_or(|first| adjacent_site_edge_counts.iter().all(|count| count == first));
    let read_only_proven = partition_eligible
        && nonmanifold_edges == 0
        && nonlocal_cross_site_edges == 0
        && adjacent_site_consistent;
    if !retain_unproven && !read_only_proven {
        return None;
    }

    let mut edge_category_counts = BTreeMap::<String, usize>::new();
    let mut site_adj = vec![BTreeMap::<String, usize>::new(); partition.sites.len()];
    let mut gap_adj = vec![BTreeMap::<String, usize>::new(); partition.gaps.len()];
    for faces in edge_faces.values() {
        let [a, b] = faces.as_slice() else { continue };
        let ca = face_category(*a, &partition);
        let cb = face_category(*b, &partition);
        let mut names = [ca.0, cb.0];
        names.sort_unstable();
        *edge_category_counts
            .entry(format!("{}|{}", names[0], names[1]))
            .or_insert(0) += 1;
        add_adjacency(&mut site_adj, &mut gap_adj, ca, cb);
        add_adjacency(&mut site_adj, &mut gap_adj, cb, ca);
    }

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
        repeat_boundary_proof: None,
        faces_without_geometry,
        nonmanifold_edges,
        cross_site_edges,
        nonlocal_cross_site_edges,
        adjacent_site_edge_counts,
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
        edge_category_counts,
        site_adjacency_signatures: site_adj,
        gap_adjacency_signatures: gap_adj,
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
    let support_axis = match &face.surface {
        SurfaceSupport::Plane(plane) => plane.normal,
        SurfaceSupport::Cylinder(cylinder) => cylinder.axis,
        SurfaceSupport::Cone(cone) => cone.axis,
        SurfaceSupport::Sphere(sphere) => sphere.axis,
        SurfaceSupport::Torus(torus) => torus.axis,
        SurfaceSupport::Revolution(revolution) => revolution.axis,
        SurfaceSupport::SplineExtrusion(extrusion) => extrusion.extrusion_mm,
        SurfaceSupport::LinearExtrusion(extrusion) => extrusion.vector_mm,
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
    let mut coords = face
        .loop_edges()
        .flat_map(|edge| [edge.start_mm, edge.end_mm])
        .collect::<Vec<_>>();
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
    let mut full_circles = Vec::new();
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
            full_circles.push(circle);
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
    let local_points = coords.iter().map(|&p| sub(p, center)).collect::<Vec<_>>();
    Some(FaceGeom {
        id: face.id,
        lo,
        hi,
        center,
        span,
        surface_type: face.surface.kind(),
        edges,
        bounds: face.loops.len(),
        same_sense: face.surface_forward,
        support_axis: normalize(support_axis, 0.)?,
        local_points,
        points: coords,
        full_circles,
    })
}

fn mode_frequency(values: &[usize]) -> usize {
    let mut counts = FxHashMap::<usize, usize>::default();
    for &value in values {
        *counts.entry(value).or_insert(0) += 1;
    }
    counts.into_values().max().unwrap_or(0)
}

fn mode_value(values: &[usize]) -> Option<usize> {
    let mut counts = FxHashMap::<usize, usize>::default();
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

const fn cartesian_frame(axis: usize) -> [[f64; 3]; 3] {
    let [x, y, z] = CARTESIAN_AXES;
    match axis {
        0 => [x, y, z],
        1 => [y, x, z],
        _ => [z, x, y],
    }
}

#[cfg(test)]
mod tests {
    #![expect(
        clippy::unnecessary_wraps,
        reason = "legacy test fixture code is allowed narrow lint exceptions; production paths remain strict"
    )]
    use super::*;

    fn te_fixture(sites: usize) -> anyhow::Result<Vec<u8>> {
        use sha2::{Digest, Sha256};
        use std::io::{Cursor, Read};
        let (archive, member, hash): (&[u8], _, _) = match sites {
            14 => (
                include_bytes!("../validation/fixtures/bundled/te-3-353293-4.zip"),
                "c-3-353293-4-k-3d.stp",
                "e4c88f74302a2e4cf076df9b78bca605087bb33ef7efe526a4deec5be31d3904",
            ),
            15 => (
                include_bytes!("../validation/fixtures/bundled/te-3-353293-5.zip"),
                "c-3-353293-5-k-3d.stp",
                "86cfe5bd5af83cb675bb13c6764b19560b753093cfb83681a49399d25416eba8",
            ),
            18 => (
                include_bytes!("../validation/fixtures/bundled/te-3-353293-8.zip"),
                "c-3-353293-8-k-3d.stp",
                "72a7f9c144a4d0383bdf6cd4067f1f32767a6b84a64329f68d79d8d5066005f5",
            ),
            _ => anyhow::bail!("no TE vendor fixture for {sites} sites"),
        };
        let mut zip = zip::ZipArchive::new(Cursor::new(archive))?;
        let mut bytes = Vec::new();
        zip.by_name(member)?.read_to_end(&mut bytes)?;
        assert_eq!(hex::encode(Sha256::digest(&bytes)), hash);
        Ok(bytes)
    }

    #[test]
    fn proof_only_recovery_preserves_real_connector_chain() -> anyhow::Result<()> {
        let bytes = te_fixture(14)?;
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(&bytes)?.exchange;
        let mut found = false;
        for section in &exchange.data {
            let index = build_index(&section.entities);
            let units = SourceLengthUnits::new(&section.entities, &index);
            let ids = brep::manifold_solid_ids(&section.entities);
            for solid in
                crate::reduced_brep::physical_step_solids(&section.entities, &index, &units, &ids)
            {
                if let Some(chain) = detect_proven_from_reduced(&solid) {
                    assert!(chain.read_only_proven);
                    assert!(chain.repeat_boundary_proof.is_some());
                    if chain.sites == 14 {
                        assert!((chain.pitch_mm - 1.5).abs() <= 1e-9);
                        assert_eq!(chain.interior_site_face_count, 70);
                        found = true;
                    }
                }
            }
        }
        assert!(
            found,
            "the known 14-site connector must remain constructively recoverable"
        );
        Ok(())
    }

    #[test]
    fn typed_chain_recovers_real_te_connector_and_resizes() -> anyhow::Result<()> {
        let bytes = te_fixture(14)?;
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
        assert_te_boundary_proof(chain, 666)?;

        let result = crate::resize_periodic_chain_bytes(&bytes, index, 15)?;
        assert_eq!(result.resize.new_sites, 15);
        let output = result
            .periodic_chains
            .iter()
            .find(|c| c.sites == 15 && c.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("resized TE chain missing"))?;
        assert_te_boundary_proof(output, 739)?;
        assert_resize_boundary_proof(&result, output)?;
        let parsed_source = monstertruck_io::step::load::ParsedStepSource::parse(&bytes)?;
        let parsed_target = monstertruck_io::step::load::ParsedStepSource::parse(&result.bytes)?;
        let source =
            resize_proof::read_solid(&parsed_source.exchange.data[0].entities, chain.solid_id)?;
        let target =
            resize_proof::read_solid(&parsed_target.exchange.data[0].entities, output.solid_id)?;
        reject_changed_carrier(
            &source,
            &target,
            chain,
            output,
            &output.fixed_positive_face_ids,
        )?;
        reject_changed_carrier(&source, &target, chain, output, &output.stretch_face_ids)?;
        let index = result
            .periodic_chains
            .iter()
            .position(|c| c.solid_id == output.solid_id)
            .ok_or_else(|| anyhow::anyhow!("target chain index missing"))?;
        let shrunk = crate::resize_periodic_chain_bytes(&result.bytes, index, 14)?;
        let recovered = shrunk
            .periodic_chains
            .iter()
            .find(|c| c.sites == 14 && c.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("round trip TE chain missing"))?;
        assert_resize_boundary_proof(&shrunk, recovered)?;
        let parsed = monstertruck_io::step::load::ParsedStepSource::parse(&shrunk.bytes)?;
        let round_trip =
            resize_proof::read_solid(&parsed.exchange.data[0].entities, recovered.solid_id)?;
        let proof = resize_proof::prove_resize(&source, &round_trip, chain, recovered)?;
        assert!(proof.max_residual_mm <= 1e-8, "{proof:?}");
        Ok(())
    }

    fn assert_resize_boundary_proof(
        result: &crate::PeriodicChainEditOutput,
        pattern: &PeriodicChainPattern,
    ) -> anyhow::Result<()> {
        let [proof] = result.boundary_proofs.as_slice() else {
            anyhow::bail!("one-sided edit must have one independent boundary certificate");
        };
        let placed_faces = pattern.site_face_counts.iter().sum::<usize>()
            + pattern.gap_face_counts.iter().sum::<usize>()
            + pattern.fixed_negative_face_ids.len()
            + pattern.fixed_positive_face_ids.len();
        assert_eq!(proof.placed_faces, placed_faces);
        assert_eq!(proof.spanning_faces, pattern.stretch_face_ids.len());
        assert!(proof.spanning_edge_uses > 0);
        assert!(proof.max_residual_mm <= 1e-8, "{proof:?}");
        Ok(())
    }

    fn reject_changed_carrier(
        source: &ReducedSolid,
        target: &ReducedSolid,
        a: &PeriodicChainPattern,
        b: &PeriodicChainPattern,
        ids: &[u64],
    ) -> anyhow::Result<()> {
        let mut faces = target.faces().cloned().collect::<Vec<_>>();
        let face = faces
            .iter_mut()
            .find(|face| ids.contains(&face.id) && matches!(face.surface, SurfaceSupport::Plane(_)))
            .ok_or_else(|| anyhow::anyhow!("fixture lacks planar carrier"))?;
        let SurfaceSupport::Plane(plane) = &mut face.surface else {
            anyhow::bail!("expected plane");
        };
        plane.origin_mm = crate::math3::add(plane.origin_mm, mul(plane.normal, 0.1));
        let changed = ReducedSolid::from_test_faces(target.solid_id(), faces);
        assert!(changed.validate_closed_topology().is_some());
        assert!(resize_proof::prove_resize(source, &changed, a, b).is_err());
        Ok(())
    }

    fn assert_te_boundary_proof(
        chain: &PeriodicChainPattern,
        matches: usize,
    ) -> anyhow::Result<()> {
        let proof = chain.repeat_boundary_proof.as_ref().ok_or_else(|| {
            anyhow::anyhow!("TE chain lacks a complete translated repeat boundary proof")
        })?;
        assert_eq!(proof.matched_faces, matches);
        assert!(proof.max_residual_mm <= 1e-8, "{proof:?}");
        Ok(())
    }

    #[test]
    fn rotated_te_connector_recovers_same_physical_chain() -> anyhow::Result<()> {
        use step_p21::ast::Parameter;
        let bytes = te_fixture(14)?;
        let original = crate::detect_periodic_chains_bytes(&bytes)?;
        let chain = original
            .iter()
            .find(|chain| chain.sites == 14 && chain.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("original TE chain missing"))?;
        let mut exchange = monstertruck_io::step::load::ParsedStepSource::parse(&bytes)?.exchange;
        // Exact proper orthonormal rotation, with no axis preserved. Rotate
        // spatial points and directions, not two-dimensional pcurve data.
        let rotate = |point: [f64; 3]| {
            [
                dot([0.6, -0.48, 0.64], point),
                dot([0.8, 0.36, -0.48], point),
                dot([0., 0.8, 0.6], point),
            ]
        };
        for section in &mut exchange.data {
            for entity in &mut section.entities {
                let Some(record) = crate::step_graph::simple_record_mut(entity) else {
                    continue;
                };
                if !matches!(record.name.as_str(), "CARTESIAN_POINT" | "DIRECTION") {
                    continue;
                }
                let Parameter::List(params) = &mut record.parameter else {
                    continue;
                };
                let Some(Parameter::List(coords)) = params.get_mut(1) else {
                    continue;
                };
                let [x, y, z] = coords.as_slice() else {
                    continue;
                };
                let point = [x, y, z].map(crate::step_entities::number);
                let [Some(x), Some(y), Some(z)] = point else {
                    continue;
                };
                *coords = rotate([x, y, z]).map(Parameter::Real).to_vec();
            }
        }
        let rotated = detect_periodic_chains(&exchange.data[0].entities);
        let (index, recovered) = rotated
            .iter()
            .enumerate()
            .find(|(_, c)| c.sites == chain.sites && c.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("rotated TE chain missing: {rotated:?}"))?;
        assert!((dot(recovered.axis, rotate(chain.axis)).abs() - 1.).abs() <= 1e-10);
        assert!((recovered.pitch_mm - chain.pitch_mm).abs() <= 1e-9);
        assert_eq!(
            recovered.interior_site_face_count,
            chain.interior_site_face_count
        );
        assert_eq!(
            recovered.interior_gap_face_count,
            chain.interior_gap_face_count
        );
        assert_eq!(
            recovered.stretch_face_ids.len(),
            chain.stretch_face_ids.len()
        );
        assert_te_boundary_proof(recovered, 666)?;
        let bytes = crate::write_exchange(&exchange)?;
        let edit = crate::resize_periodic_chain_bytes(bytes.as_bytes(), index, 15)?;
        assert_eq!(edit.resize.new_sites, 15);
        let output = edit
            .periodic_chains
            .iter()
            .find(|c| c.sites == 15 && c.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("rotated output chain missing"))?;
        assert_te_boundary_proof(output, 739)?;
        assert_resize_boundary_proof(&edit, output)?;
        Ok(())
    }

    #[test]
    fn centimetre_authored_te_chain_uses_physical_pitch_for_editing() -> anyhow::Result<()> {
        let bytes = String::from_utf8(te_fixture(14)?)?;
        let source = bytes.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT(.CENTI.,.METRE.)");
        let patterns = crate::detect_periodic_chains_bytes(source.as_bytes())?;
        let (index, chain) = patterns
            .iter()
            .enumerate()
            .find(|(_, chain)| chain.sites == 14 && chain.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("centimetre TE chain missing: {patterns:?}"))?;
        assert!((chain.pitch_mm - 15.).abs() <= 1e-8);
        assert_te_boundary_proof(chain, 666)?;
        let result = crate::resize_periodic_chain_bytes(source.as_bytes(), index, 15)?;
        assert_eq!(result.resize.new_sites, 15);
        let output = result
            .periodic_chains
            .iter()
            .find(|c| c.sites == 15 && c.read_only_proven)
            .ok_or_else(|| anyhow::anyhow!("scaled output chain missing"))?;
        assert!((output.pitch_mm - 15.).abs() <= 1e-8);
        assert_te_boundary_proof(output, 739)?;
        assert_resize_boundary_proof(&result, output)?;
        assert_eq!(
            output.interior_site_face_count,
            chain.interior_site_face_count
        );
        Ok(())
    }

    #[test]
    fn manufacturer_count_variants_cover_anchored_expansion_and_shrinkage() -> anyhow::Result<()> {
        use crate::CountAnchor::{Center, End, Start};
        // These are the distinct manufacturer-pair cases in the validation
        // manifest, plus a direct end-anchored growth. No generated fixture
        // serves as the source for these tests.
        for (old, new, anchor) in [
            (14, 18, Start),
            (18, 15, Start),
            (18, 14, Start),
            (15, 14, Start),
            (14, 18, Center),
            (18, 14, Center),
            (14, 15, End),
        ] {
            let bytes = te_fixture(old)?;
            let chains = crate::detect_periodic_chains_bytes(&bytes)?;
            let (index, original) = chains
                .iter()
                .enumerate()
                .find(|(_, chain)| chain.sites == old && chain.read_only_proven)
                .ok_or_else(|| anyhow::anyhow!("source {old}-site chain missing"))?;
            let edited = crate::resize_periodic_chain_bytes_with_anchor(&bytes, index, new, anchor)
                .map_err(|error| error.context(format!("TE {old} -> {new}, {anchor:?}")))?;
            let target = edited
                .periodic_chains
                .iter()
                .find(|chain| chain.sites == new && chain.read_only_proven)
                .ok_or_else(|| anyhow::anyhow!("output {new}-site chain missing"))?;
            assert_eq!(
                edited.boundary_proofs.len(),
                if anchor == Center { 2 } else { 1 }
            );
            assert!(
                edited
                    .boundary_proofs
                    .iter()
                    .all(|proof| proof.spanning_faces == 6 && proof.max_residual_mm <= 1e-8),
                "{:?}",
                edited.boundary_proofs
            );
            let before = original.site_centers_mm.as_slice();
            let after = target.site_centers_mm.as_slice();
            let position_error = match anchor {
                Start => (before[0] - after[0]).abs(),
                End => (before[old - 1] - after[new - 1]).abs(),
                Center => (f64::midpoint(before[0], before[old - 1])
                    - f64::midpoint(after[0], after[new - 1]))
                .abs(),
            };
            assert!(
                position_error <= 1e-8,
                "{old} -> {new} {anchor:?}: {position_error}"
            );
            eprintln!(
                "TE {old} -> {new}, {anchor:?}: {:?}",
                edited.boundary_proofs
            );
        }
        Ok(())
    }

    fn test_face(id: u64, center: [f64; 3]) -> FaceGeom {
        FaceGeom {
            id,
            lo: [center[0] - 1.12, center[1], center[2]],
            hi: [center[0] + 1.12, center[1], center[2]],
            center,
            span: [2.24, 0.0, 0.0],
            surface_type: "plane",
            edges: vec![id * 10, id * 10 + 1, id * 10 + 2, id * 10 + 3],
            bounds: 1,
            same_sense: true,
            support_axis: [0., 0., 1.],
            local_points: vec![[-1.12, 0., 0.], [1.12, 0., 0.]],
            points: vec![
                [center[0] - 1.12, center[1], center[2]],
                [center[0] + 1.12, center[1], center[2]],
            ],
            full_circles: Vec::new(),
        }
    }

    #[test]
    fn small_oblique_repeat_is_not_rejected_by_vote_counts() -> anyhow::Result<()> {
        let pitch = 5.0;
        let axis = [0.6, 0.8, 0.];
        for sites in [2_u32, 3] {
            let geoms = (0..sites)
                .map(|site| {
                    let id = u64::from(site) + 1;
                    (id, test_face(id, mul(axis, f64::from(site) * pitch)))
                })
                .collect::<FxHashMap<_, _>>();
            let candidate = infer_lattice(&geoms, GEOM_TOL_MM)
                .ok_or_else(|| anyhow::anyhow!("small repeat missing"))?;
            assert_eq!(candidate.votes, 1);
            assert_eq!(candidate.sites, usize::try_from(sites)?);
            assert!(crate::math3::norm(cross(candidate.axis, axis)) < 1e-10);
            assert!((candidate.pitch_mm - pitch).abs() < 1e-10);
        }
        Ok(())
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn small_fused_tooth_chains_have_bounded_repeat_proof() -> anyhow::Result<()> {
        use crate::cad_ir::{CadModel, CadNode, Profile2d};
        use crate::cad_kernel::{CadKernel, monstertruck::MonstertruckKernel};
        let pitch = 5.0;
        let kernel = MonstertruckKernel::project_standard();
        for sites in [2_u32, 3] {
            // Extrude an actual connected polygonal rack, not synthetic face
            // census records. The repeated three-wall tooth is separated by
            // a real gap and the two ends are independent terminal faces.
            let mut outline = vec![
                [0., 0.],
                [f64::from(sites) * pitch, 0.],
                [f64::from(sites) * pitch, 2.],
            ];
            for site in (0..sites).rev() {
                let x = f64::from(site) * pitch;
                outline.extend([[x + 3.8, 2.], [x + 3.4, 3.8], [x + 1.4, 3.8], [x + 1., 2.]]);
            }
            outline.push([0., 2.]);
            let mut model = CadModel::new();
            let root = model.add_node(CadNode::Extrude {
                profile: Profile2d::polygon(outline)?,
                vector_mm: [0., 0., 1.],
            });
            model.add_root(root)?;
            let evaluated = kernel.evaluate(&model, root)?;
            let bytes = kernel.to_step(&evaluated)?;
            let patterns = crate::detect_periodic_chains_bytes(bytes.as_bytes())?;
            let chain = patterns
                .iter()
                .find(|chain| {
                    chain.read_only_proven
                        && chain.sites == sites as usize
                        && (chain.pitch_mm - pitch).abs() < 1e-8
                })
                .ok_or_else(|| anyhow::anyhow!("small fused chain missing: {patterns:?}"))?;
            let proof = chain
                .repeat_boundary_proof
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("chain lacks bounded translation proof"))?;
            assert!(proof.matched_faces >= 3);
            assert!(chain.complete_partition);
        }
        Ok(())
    }

    #[test]
    fn lattice_ties_choose_a_stable_axis() -> anyhow::Result<()> {
        let pitch = 2.54;
        let mut geoms = FxHashMap::default();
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
            let mut geoms = FxHashMap::default();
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
            (f64::mul_add(pitch, 2., -0.003), 3),
            (pitch * 3., 4),
        ];
        let (_, residual) = fit_dense_row(&observations, 0.01)
            .ok_or_else(|| anyhow::anyhow!("bounded source deviations"))?;
        assert!(residual <= 0.01);
        Ok(())
    }

    #[test]
    fn common_pitch_between_disjoint_row_estimates() -> anyhow::Result<()> {
        let mut geoms = FxHashMap::default();
        let pitches = [2.54, 2.54, 2.551, 2.551];
        for (row, &pitch) in pitches.iter().enumerate() {
            for site in 0..4_u32 {
                let id = u64::try_from(row)? * 4 + u64::from(site) + 1;
                let center = [f64::from(site) * pitch, [0., 3.81, 8.29, 15.07][row], 0.];
                geoms.insert(id, test_face(id, center));
            }
        }
        let candidate =
            infer_lattice(&geoms, 0.01).ok_or_else(|| anyhow::anyhow!("common pitch missing"))?;
        assert_eq!(candidate.votes, 4);
        assert_eq!(candidate.sites, 4);
        assert!(
            (candidate.pitch_mm - 2.5455).abs() <= 1e-12,
            "{candidate:?}"
        );
        assert!(candidate.residual_mm <= 0.01);
        Ok(())
    }

    #[test]
    fn noisy_oblique_lattice_crosses_old_shape_and_row_cells() -> anyhow::Result<()> {
        let pitch = 2.537;
        let axis = [0.6, 0.8, 0.];
        let normal = [-0.8, 0.6, 0.];
        let mut geoms = FxHashMap::default();
        for row in 0..4_u32 {
            for site in 0..9_u32 {
                let id = u64::from(row * 9 + site + 1);
                let noise = f64::mul_add(
                    f64::from(row),
                    0.00003,
                    [
                        -0.0007, 0.0003, -0.0001, 0.00065, -0.0004, 0.0002, 0.0001, -0.0006, 0.0004,
                    ][usize::try_from(site)?],
                );
                let center = crate::math3::add(
                    mul(axis, f64::from(site).mul_add(pitch, -7.123)),
                    mul(
                        normal,
                        [0.005, 3.815, 8.295, 15.075][usize::try_from(row)?] + noise,
                    ),
                );
                let mut geom = test_face(id, center);
                // Both local shape and transverse center cross the previous
                // rounded-cell boundaries. No two-direction bins are equal.
                let half = 1.125 + noise;
                geom.lo[0] = center[0] - half;
                geom.hi[0] = center[0] + half;
                geom.span[0] = 2. * half;
                geom.local_points = vec![[-half, 0., 0.], [half, 0., 0.]];
                geom.points = vec![geom.lo, geom.hi];
                geoms.insert(id, geom);
            }
        }
        let candidate = infer_lattice(&geoms, GEOM_TOL_MM)
            .ok_or_else(|| anyhow::anyhow!("noisy oblique lattice missing"))?;
        assert_eq!(candidate.votes, 4, "{candidate:?}");
        assert_eq!(candidate.sites, 9);
        assert!(crate::math3::norm(cross(candidate.axis, axis)) < 0.001);
        assert!((candidate.pitch_mm - pitch).abs() < 0.001);
        Ok(())
    }

    #[test]
    fn station_union_counts_duplicates_once_and_includes_exact_boundaries() {
        let observations = [-2., -1., -1., 0., 0.5, 1., 1., 2., 3., 4.];
        assert_eq!(count_station_observations(&observations, &[0., 2.], 1.), 8);
        assert_eq!(count_station_observations(&observations, &[0., 0.5], 0.), 2);
        assert_eq!(count_station_observations(&observations, &[], 1.), 0);
        let values = [1., 2., 3.];
        assert_eq!(count_station_observations(&values, &[1e30], 1e30), 3);
    }

    #[test]
    fn ordered_gap_search_preserves_first_nearest_station() {
        let mids = [-10.0, -3.0, -3.0, 0.0, 4.0, 10.0];
        assert_eq!(nearest_gap(&mids, -100.0), Some((0, 90.0)));
        assert_eq!(nearest_gap(&mids, -3.0), Some((1, 0.0)));
        assert_eq!(nearest_gap(&mids, -1.5), Some((1, 1.5)));
        assert_eq!(nearest_gap(&mids, 2.0), Some((3, 2.0)));
        assert_eq!(nearest_gap(&mids, 100.0), Some((5, 90.0)));
        assert_eq!(nearest_gap(&[], 0.0), None);
        assert_eq!(nearest_gap(&[1.0, 2.0, 3.0], 1e30), Some((0, 1e30)));
    }

    #[test]
    fn uneven_station_row_cannot_fit_a_single_pitch() {
        let row = [(0.0, 1), (2.0, 2), (4.0, 3), (9.0, 4), (11.0, 5)];
        assert!(fit_dense_row(&row, 0.01).is_none());
        let row = [(0.0, 1), (2.001, 2), (3.999, 3), (6.0, 4), (8.001, 5)];
        let (pitch, residual) = fit_dense_row(&row, 0.01).expect("consistent noisy station row");
        assert!((pitch - 2.0).abs() < 0.002);
        assert!(residual <= 0.01);
    }

    #[test]
    fn closest_station_requires_unambiguous_observation() {
        let row = [(0.0, 1), (2.0, 2), (4.0, 3)];
        assert_eq!(closest_station(&row, -0.1, 0.2), Some(0));
        assert_eq!(closest_station(&row, 4.1, 0.2), Some(2));
        assert_eq!(closest_station(&row, 2.1, 0.2), Some(1));
        assert_eq!(closest_station(&row, 1.0, 1.1), None);
        assert_eq!(closest_station(&row, 1.0, 0.9), None);
        assert_eq!(closest_station(&[], 0.0, 1.0), None);
        assert_eq!(closest_station(&[(1.0, 1), (1.0, 2)], 1.0, 0.1), None);
    }

    #[test]
    fn row_groups_do_not_bridge_a_chain_of_nearby_faces() -> anyhow::Result<()> {
        let mut geoms = FxHashMap::default();
        for row in 0..3_u32 {
            for site in 0..4_u32 {
                let id = u64::from(row * 4 + site + 1);
                geoms.insert(
                    id,
                    test_face(id, [f64::from(site) * 2.54, f64::from(row) * 0.0075, 0.]),
                );
            }
        }
        let groups = intrinsic_groups(
            geoms.values(),
            GEOM_TOL_MM,
            2,
            &mut ShapeAgreementCache::default(),
        );
        let rows = translation_rows(&geoms, &groups, cartesian_frame(0), GEOM_TOL_MM, 2);
        assert!(rows.iter().all(|row| row.len() <= 8));
        assert_eq!(rows.iter().map(Vec::len).sum::<usize>(), 12);
        Ok(())
    }

    #[test]
    fn gap_census_matches_continuous_spans_across_cell_boundaries() -> anyhow::Result<()> {
        let mut geoms = FxHashMap::default();
        let mut candidates = Vec::new();
        for i in 0..5_u32 {
            let id = u64::from(i) + 1;
            let mut face = test_face(id, [f64::from(i) * 2.54, 0., 0.]);
            face.span[0] = if i % 2 == 0 { 2.2449 } else { 2.2451 };
            geoms.insert(id, face);
            candidates.push(vec![id]);
        }
        assert_eq!(
            GapCensus::new(&geoms, geoms.keys().copied(), 0).membership(
                &candidates,
                None,
                0,
                2.54,
                GEOM_TOL_MM
            ),
            candidates
        );
        Ok(())
    }

    #[test]
    fn gap_census_reuses_unchanged_rows_but_reselects_changed_membership() {
        let mut geoms = FxHashMap::default();
        for (id, center) in [
            (1, [0., 0., 0.]),
            (2, [0., 1., 0.]),
            (3, [5., 0., 0.]),
            (4, [5., 1., 0.]),
            (5, [10., 0., 0.]),
            (6, [10., 1., 0.]),
            (7, [10., 10., 0.]),
        ] {
            geoms.insert(id, test_face(id, center));
        }
        let mut census = GapCensus::new(&geoms, geoms.keys().copied(), 0);
        let before = vec![vec![2, 1], vec![3, 4], vec![7, 6, 5]];
        assert_eq!(
            census.membership(&before, None, 0, 5., GEOM_TOL_MM),
            [vec![1, 2], vec![3, 4], vec![5, 6]]
        );
        let changed = vec![vec![2, 1], vec![3, 4], vec![7, 6]];
        assert_eq!(
            census.membership(&changed, Some(&before), 0, 5., GEOM_TOL_MM),
            [vec![1, 2], vec![3, 4], vec![6, 7]]
        );
    }

    #[test]
    fn gap_census_matches_shared_classes_across_missing_and_extra_faces() {
        let mut geoms = FxHashMap::default();
        for (id, center, kind) in [
            (1, [0., 0., 0.], "cylinder"),
            (2, [0., 1., 0.], "plane"),
            (3, [5., 0., 0.], "cone"),
            (4, [5., 1., 0.], "plane"),
            (5, [5., 2., 0.], "torus"),
            (6, [10., 0., 0.], "cylinder"),
            (7, [10., 1., 0.], "plane"),
            (8, [5., 0., 0.], "cylinder"),
        ] {
            let mut face = test_face(id, center);
            face.surface_type = kind;
            geoms.insert(id, face);
        }
        let mut census = GapCensus::new(&geoms, geoms.keys().copied(), 0);
        // Gaps 0 and 2 support the same two-class reference. Neither
        // unrelated curved face in gap 1 may substitute for its missing cylinder.
        let before = vec![vec![2, 1], vec![5, 4, 3], vec![7, 6]];
        assert_eq!(
            census.membership(&before, None, 0, 5., GEOM_TOL_MM),
            [vec![1, 2], vec![4], vec![6, 7]]
        );
        let changed = vec![vec![2, 1], vec![8, 5, 4, 3], vec![7, 6]];
        assert_eq!(
            census.membership(&changed, Some(&before), 0, 5., GEOM_TOL_MM),
            [vec![1, 2], vec![4, 8], vec![6, 7]]
        );
    }

    fn overlay_partition(offsets: &[f64]) -> (Partition, FxHashSet<u64>) {
        let pitch = 2.54;
        let centers = (0_i32..6).map(|i| f64::from(i) * pitch).collect::<Vec<_>>();
        let mut geoms = FxHashMap::default();
        let mut fixed = FxHashSet::default();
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
            axis: CARTESIAN_AXES[0],
            pitch_mm: pitch,
            tolerance_mm: GEOM_TOL_MM,
            residual_mm: 0.0,
            sites: centers.len(),
            votes: PREFERRED_FAMILY_VOTES,
            site_family_rows: Vec::new(),
        };
        let mut partition = Partition {
            centers,
            site_of: FxHashMap::default(),
            sites: vec![Vec::new(); 6],
            gap_of: FxHashMap::default(),
            gaps: vec![Vec::new(); 5],
            stretch: FxHashSet::default(),
            fixed: fixed.clone(),
            score: [0; 8],
        };
        let rows = overlay_rows(&geoms, &candidate, &mut ShapeAgreementCache::default());
        let runs = eligible_overlay_runs(&rows, &candidate, &partition.fixed);
        let mut promotions = Vec::new();
        overlay_promotions(&runs, &candidate, &partition.centers, &mut promotions);
        apply_promotions(&mut partition, &promotions);
        (partition, fixed)
    }

    #[test]
    fn fixed_center_census_handles_exact_end_boundaries_and_changing_gaps() {
        let seed = PartitionSeed {
            site_of: FxHashMap::default(),
            sites: Vec::new(),
            stretch: FxHashSet::default(),
            remaining: FxHashSet::default(),
            axial: [-3.0, -1.0, 0.0, 1.0, 3.0, f64::NAN]
                .into_iter()
                .enumerate()
                .map(|(i, center)| AxialFace {
                    id: u64::try_from(i).unwrap_or_default(),
                    center,
                    lo: center,
                    hi: center,
                })
                .collect(),
            ordered_centers: std::cell::OnceCell::new(),
            gap_census: None,
        };
        // Removing the two extreme gap faces leaves the exact endpoints
        // inside the middle interval, along with the unordered observation.
        let sparse = FixedCenterCensus::Excluded(vec![-3.0, 3.0]);
        assert_eq!(sparse.sides(&seed, -1.0, 1.0), (0, 0));
        assert_eq!(sparse.sides(&seed, 0.0, 1.0), (1, 0));
        // A different gap assignment removes interior material, retaining
        // both exterior ends and their strict boundary convention.
        let dense = FixedCenterCensus::Fixed(vec![-3.0, 3.0]);
        assert_eq!(dense.sides(&seed, -1.0, 1.0), (1, 1));
        assert_eq!(dense.sides(&seed, -3.0, 3.0), (0, 0));
    }

    #[test]
    fn phase_search_prefers_balanced_fixed_ends_and_retains_site_membership() -> anyhow::Result<()>
    {
        let mut geoms = FxHashMap::default();
        // Two sites with a transverse overlay and isolated fixed end faces.
        for (id, center) in [
            (1, [0., 0., 0.]),
            (2, [5., 0., 0.]),
            (3, [0.3, 1., 0.]),
            (4, [5.3, 1., 0.]),
            (5, [-5., 3., 0.]),
            (6, [10., 4., 0.]),
        ] {
            geoms.insert(id, test_face(id, center));
        }
        let candidate = LatticeCandidate {
            axis_index: 0,
            axis: CARTESIAN_AXES[0],
            pitch_mm: 5.,
            tolerance_mm: GEOM_TOL_MM,
            residual_mm: 0.,
            sites: 2,
            votes: 1,
            site_family_rows: vec![vec![(0., 1), (5., 2)]],
        };
        let partition = choose_partition(&geoms, &candidate, &mut ShapeAgreementCache::default())
            .ok_or_else(|| anyhow::anyhow!("two exact repeat stations"))?;
        assert_eq!(partition.sites, [vec![1, 3], vec![2, 4]]);
        assert_eq!(partition.fixed, FxHashSet::from_iter([5, 6]));
        assert!(partition.gaps.iter().all(Vec::is_empty));
        // Both actual station phases have the same material evidence;
        // the deterministic existing tie preference is the later phase.
        assert!((partition.centers[0] - 0.3).abs() <= GEOM_TOL_MM);
        Ok(())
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
