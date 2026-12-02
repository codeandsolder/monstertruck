use crate::brep::{self, CurveSupport, SurfaceSupport};
use crate::math3::{canonical_direction, cross, dot, norm, normalize as normalize3};
use crate::numeric::{exact_i64_to_f64, exact_usize_to_f64, quantize_vec3, rounded_f64_to_i64};
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use crate::step_graph::build_index;
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use monstertruck_io::step::load::StepModelSpace;
use serde::Serialize;
use std::collections::{HashMap, HashSet};
use step_p21::ast::EntityInstance;

use crate::patterns::{InstancePattern, linear_pattern_sites};

const GEOM_TOL_MM: f64 = NATIVE_STEP_RECOVERY_MM;
const DIR_TOL: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct PeriodicFaceFamily {
    pub face_ids: Vec<u64>,
    pub phase_mm: f64,
    pub span_mm: f64,
    pub orthogonal_center_mm: [f64; 2],
    pub bounds: usize,
    pub edges: usize,
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct PeriodicBodyPattern {
    pub solid_id: u64,
    pub axis: [f64; 3],
    pub pitch_mm: f64,
    pub sites: usize,
    pub coupled_instance_patterns: Vec<usize>,
    pub repeat_face_families: Vec<PeriodicFaceFamily>,
    pub repeat_faces: usize,
    pub faces_per_site: usize,
    pub stretch_face_ids: Vec<u64>,
    pub fixed_face_ids: Vec<u64>,
    pub repeat_coverage_ratio: f64,
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone)]
struct LatticeCandidate {
    axis: [f64; 3],
    pitch: f64,
    sites: usize,
    pattern_indices: Vec<usize>,
}

#[derive(Debug, Clone, Copy)]
struct FaceInfo {
    id: u64,
    projected: f64,
    span: f64,
}

#[derive(Debug, Clone, Hash, PartialEq, Eq)]
struct FaceKey {
    orthogonal_center: [i64; 2],
    normal: [i64; 3],
    bounds: usize,
    edges: usize,
    same_sense: bool,
    local_points: Vec<[i64; 3]>,
}

#[must_use = "The computed detect periodic bodies collection is returned and must be retained or inspected."]
pub fn detect_periodic_bodies(
    entities: &[EntityInstance],
    instance_patterns: &[InstancePattern],
) -> Vec<PeriodicBodyPattern> {
    let index = build_index(entities);
    detect_periodic_bodies_with_index(entities, &index, instance_patterns)
}

pub(crate) fn detect_periodic_bodies_with_index(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    instance_patterns: &[InstancePattern],
) -> Vec<PeriodicBodyPattern> {
    let candidates = lattice_candidates(instance_patterns);
    if candidates.is_empty() {
        return Vec::new();
    }

    let tolerances =
        crate::source_accuracy::source_tolerance_by_representation_item(entities, index);
    let solids = brep::manifold_solid_ids(entities)
        .into_iter()
        .filter_map(|id| {
            let tolerance = tolerances.get(&id).copied().unwrap_or(GEOM_TOL_MM);
            ReducedSolid::from_step(id, entities, index, StepModelSpace::AUTHORED, tolerance)
        })
        .collect::<Vec<_>>();

    let mut out = Vec::new();
    for candidate in candidates {
        let Some(basis) = orthogonal_basis(candidate.axis) else {
            continue;
        };
        let Some(pitch_ticks) = quantize_mm(candidate.pitch).filter(|&ticks| ticks > 0) else {
            continue;
        };
        out.extend(
            solids
                .iter()
                .filter_map(|solid| detect_body(solid, &candidate, basis.into(), pitch_ticks)),
        );
    }

    out.sort_by(|a, b| {
        b.repeat_faces
            .cmp(&a.repeat_faces)
            .then_with(|| a.solid_id.cmp(&b.solid_id))
    });
    out.dedup_by(|a, b| {
        a.solid_id == b.solid_id
            && a.sites == b.sites
            && (a.pitch_mm - b.pitch_mm).abs() <= GEOM_TOL_MM
            && parallel(a.axis, b.axis)
    });
    out
}

/// Accept a complete face family only if its actual continuous projections
/// and spans agree with the proposed lattice, not just its rounded keys.
fn qualify_face_family(
    key: &FaceKey,
    phase_ticks: i64,
    mut group: Vec<FaceInfo>,
    candidate: &LatticeCandidate,
) -> Option<PeriodicFaceFamily> {
    if group.len() != candidate.sites {
        return None;
    }
    group.sort_by(|a, b| a.projected.total_cmp(&b.projected));
    let first = *group.first()?;
    let mut residual = 0.0_f64;
    for (site, face) in group.iter().enumerate() {
        let expected = exact_usize_to_f64(site)?.mul_add(candidate.pitch, first.projected);
        let error = (face.projected - expected).abs();
        if !error.is_finite()
            || error > GEOM_TOL_MM
            || !face.span.is_finite()
            || (face.span - first.span).abs() > GEOM_TOL_MM
        {
            return None;
        }
        residual = residual.max(error);
    }
    let orthogonal_center_mm = [
        exact_i64_to_f64(key.orthogonal_center[0])? * GEOM_TOL_MM,
        exact_i64_to_f64(key.orthogonal_center[1])? * GEOM_TOL_MM,
    ];
    Some(PeriodicFaceFamily {
        face_ids: group.into_iter().map(|face| face.id).collect(),
        phase_mm: exact_i64_to_f64(phase_ticks)? * GEOM_TOL_MM,
        span_mm: first.span,
        orthogonal_center_mm,
        bounds: key.bounds,
        edges: key.edges,
        max_residual_mm: residual,
    })
}

fn detect_body(
    solid: &ReducedSolid,
    candidate: &LatticeCandidate,
    transverse: [[f64; 3]; 2],
    pitch_ticks: i64,
) -> Option<PeriodicBodyPattern> {
    let face_ids = solid.faces().map(|face| face.id).collect::<Vec<_>>();
    let minimum_repeated_faces = candidate.sites.checked_mul(4)?;
    if candidate.sites == 0 || face_ids.len() < minimum_repeated_faces {
        return None;
    }

    let mut grouped: HashMap<(FaceKey, i64), Vec<FaceInfo>> = HashMap::new();
    let mut spans = HashMap::<u64, f64>::new();
    for face in solid.faces() {
        let Some((key, info)) =
            analyze_planar_line_face(face, candidate.axis, transverse[0], transverse[1])
        else {
            continue;
        };
        spans.insert(face.id, info.span);
        let Some(projected_ticks) = quantize_mm(info.projected) else {
            continue;
        };
        let phase = projected_ticks.rem_euclid(pitch_ticks);
        grouped.entry((key, phase)).or_default().push(info);
    }

    let mut families = grouped
        .into_iter()
        .filter_map(|((key, phase), group)| qualify_face_family(&key, phase, group, candidate))
        .collect::<Vec<_>>();
    let repeat_set = families
        .iter()
        .flat_map(|family| family.face_ids.iter().copied())
        .collect::<HashSet<_>>();
    let repeat_faces = repeat_set.len();
    if families.len() < 4
        || repeat_faces < minimum_repeated_faces
        || !repeat_faces.is_multiple_of(candidate.sites)
    {
        return None;
    }

    let min_stretch =
        exact_usize_to_f64(candidate.sites.checked_sub(1)?)?.mul_add(candidate.pitch, -GEOM_TOL_MM);
    if !min_stretch.is_finite() {
        return None;
    }
    let (mut stretch, mut fixed): (Vec<_>, Vec<_>) = face_ids
        .iter()
        .copied()
        .filter(|face| !repeat_set.contains(face))
        .partition(|face| spans.get(face).is_some_and(|&span| span >= min_stretch));
    families.sort_by(|a, b| {
        a.phase_mm
            .total_cmp(&b.phase_mm)
            .then_with(|| a.orthogonal_center_mm[0].total_cmp(&b.orthogonal_center_mm[0]))
            .then_with(|| a.orthogonal_center_mm[1].total_cmp(&b.orthogonal_center_mm[1]))
            .then_with(|| a.span_mm.total_cmp(&b.span_mm))
    });
    stretch.sort_unstable();
    fixed.sort_unstable();
    let max_residual_mm = families
        .iter()
        .map(|family| family.max_residual_mm)
        .fold(0.0_f64, f64::max);
    Some(PeriodicBodyPattern {
        solid_id: solid.solid_id(),
        axis: candidate.axis,
        pitch_mm: candidate.pitch,
        sites: candidate.sites,
        coupled_instance_patterns: candidate.pattern_indices.clone(),
        repeat_face_families: families,
        repeat_faces,
        faces_per_site: repeat_faces / candidate.sites,
        stretch_face_ids: stretch,
        fixed_face_ids: fixed,
        repeat_coverage_ratio: exact_usize_to_f64(repeat_faces)?
            / exact_usize_to_f64(face_ids.len())?,
        max_residual_mm,
    })
}

fn lattice_candidates(patterns: &[InstancePattern]) -> Vec<LatticeCandidate> {
    let mut out = Vec::<LatticeCandidate>::new();
    for (index, pattern) in patterns.iter().enumerate() {
        let Some(sites) = linear_pattern_sites(pattern) else {
            continue;
        };
        if sites < 4 {
            continue;
        }
        let Some(axis) = normalize(pattern.basis[0]) else {
            continue;
        };
        let axis = canonical_direction(axis);
        let pitch = norm(pattern.basis[0]);
        if !pitch.is_finite() || pitch <= GEOM_TOL_MM {
            continue;
        }

        if let Some(existing) = out.iter_mut().find(|existing| {
            existing.sites == sites
                && (existing.pitch - pitch).abs() <= GEOM_TOL_MM
                && parallel(existing.axis, axis)
        }) {
            existing.pattern_indices.push(index);
        } else {
            out.push(LatticeCandidate {
                axis,
                pitch,
                sites,
                pattern_indices: vec![index],
            });
        }
    }
    out
}

fn analyze_planar_line_face(
    face: &ReducedFace,
    axis: [f64; 3],
    v: [f64; 3],
    w: [f64; 3],
) -> Option<(FaceKey, FaceInfo)> {
    let SurfaceSupport::Plane(plane) = face.surface else {
        return None;
    };
    let normal_q = quantize_vec3(plane.normal, DIR_TOL)?;
    let mut edge_ids = HashSet::new();
    let mut points = Vec::new();
    let mut vertices = HashSet::new();
    for edge in face.loop_edges() {
        if !matches!(edge.support, CurveSupport::Line(_)) {
            return None;
        }
        edge_ids.insert(edge.edge_id);
        for (id, point) in [
            (edge.start_vertex, edge.start_mm),
            (edge.end_vertex, edge.end_mm),
        ] {
            if vertices.insert(id) {
                points.push(point);
            }
        }
    }
    if edge_ids.is_empty()
        || points.len() < 3
        || points.iter().flatten().any(|value| !value.is_finite())
    {
        return None;
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for point in &points {
        for k in 0..3 {
            lo[k] = lo[k].min(point[k]);
            hi[k] = hi[k].max(point[k]);
        }
    }
    let center = [
        f64::midpoint(lo[0], hi[0]),
        f64::midpoint(lo[1], hi[1]),
        f64::midpoint(lo[2], hi[2]),
    ];
    let mut min_projected = f64::INFINITY;
    let mut max_projected = f64::NEG_INFINITY;
    for &point in &points {
        let station = dot(point, axis);
        if !station.is_finite() {
            return None;
        }
        min_projected = min_projected.min(station);
        max_projected = max_projected.max(station);
    }
    let projected = dot(center, axis);
    let span = max_projected - min_projected;
    if !projected.is_finite() || !span.is_finite() {
        return None;
    }

    let mut local_points = points
        .iter()
        .map(|point| quantize_vec3(crate::math3::sub(*point, center), GEOM_TOL_MM))
        .collect::<Option<Vec<_>>>()?;
    local_points.sort_unstable();
    local_points.dedup();

    let key = FaceKey {
        orthogonal_center: [quantize_mm(dot(center, v))?, quantize_mm(dot(center, w))?],
        normal: normal_q,
        bounds: face.loops.len(),
        edges: edge_ids.len(),
        same_sense: face.surface_forward,
        local_points,
    };
    Some((
        key,
        FaceInfo {
            id: face.id,
            projected,
            span,
        },
    ))
}

fn orthogonal_basis(axis: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
    let reference = if axis[0].abs() < 0.8 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let v = normalize(cross(axis, reference))?;
    let w = normalize(cross(axis, v))?;
    Some((v, w))
}

fn quantize_mm(value: f64) -> Option<i64> { rounded_f64_to_i64(value / GEOM_TOL_MM) }

fn parallel(a: [f64; 3], b: [f64; 3]) -> bool {
    norm(cross(a, b)) <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_axis_direction_cosine
}

fn normalize(v: [f64; 3]) -> Option<[f64; 3]> {
    normalize3(v, DEFAULT_STEP_RECOVERY_TOLERANCES.source_brep_direction)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn body_identity_quantization_rejects_nonfinite_and_overflowing_values() {
        assert_eq!(quantize_mm(GEOM_TOL_MM), Some(1));
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1.0e30, -1.0e30] {
            assert!(quantize_mm(value).is_none());
        }
    }

    #[test]
    fn face_family_requires_continuous_lattice_evidence() {
        let key = FaceKey {
            orthogonal_center: [0; 2],
            normal: [0, 0, 1],
            bounds: 1,
            edges: 4,
            same_sense: true,
            local_points: Vec::new(),
        };
        let candidate = LatticeCandidate {
            axis: [1.0, 0.0, 0.0],
            pitch: 2.0,
            sites: 4,
            pattern_indices: Vec::new(),
        };
        let mut group = (0_u32..4)
            .map(|site| FaceInfo {
                id: u64::from(site),
                projected: f64::from(site) * candidate.pitch,
                span: 1.0,
            })
            .collect::<Vec<_>>();
        assert!(qualify_face_family(&key, 0, group.clone(), &candidate).is_some());
        group[2].projected += 2.0 * GEOM_TOL_MM;
        assert!(qualify_face_family(&key, 0, group.clone(), &candidate).is_none());
        group[2].projected = f64::NAN;
        assert!(qualify_face_family(&key, 0, group, &candidate).is_none());
    }

    #[test]
    fn canonical_axis_has_stable_sign() {
        assert_eq!(canonical_direction([-1.0, 0.0, 0.0]), [1.0, 0.0, 0.0]);
    }

    #[test]
    fn orthogonal_basis_is_perpendicular() -> anyhow::Result<()> {
        let axis =
            normalize([1.0, 2.0, 3.0]).ok_or_else(|| anyhow::anyhow!("expected test value"))?;
        let (v, w) =
            orthogonal_basis(axis).ok_or_else(|| anyhow::anyhow!("expected test value"))?;
        assert!(dot(axis, v).abs() < 1e-12);
        assert!(dot(axis, w).abs() < 1e-12);
        assert!(dot(v, w).abs() < 1e-12);
        Ok(())
    }
}
