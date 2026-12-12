use crate::brep::{self, CurveSupport, SurfaceSupport};
use crate::math3::{canonical_direction, cross, dot, norm, normalize as normalize3, scale};
use crate::numeric::exact_usize_to_f64;
use crate::reduced_brep::{ReducedFace, ReducedSolid};
use crate::step_graph::build_index;
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use monstertruck_io::step::load::units::SourceLengthUnits;
use serde::Serialize;
use std::collections::{HashMap, HashSet};
use step_p21::ast::EntityInstance;

use crate::patterns::{InstancePattern, linear_pattern_sites, shape_item_parents};

const GEOM_TOL_MM: f64 = NATIVE_STEP_RECOVERY_MM;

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
    parent_representation: u64,
    axis: [f64; 3],
    pitch: f64,
    sites: usize,
    pattern_indices: Vec<usize>,
}

#[derive(Debug, Clone)]
struct FaceInfo {
    projected: f64,
    span: f64,
    orthogonal_center: [f64; 2],
    key: FaceKey,
}

#[derive(Debug, Clone, Hash, PartialEq, Eq)]
struct FaceKey {
    bounds: usize,
    edges: usize,
    same_sense: bool,
    vertices: usize,
}

#[must_use = "The computed detect periodic bodies collection is returned and must be retained or inspected."]
pub fn detect_periodic_bodies(
    entities: &[EntityInstance],
    instance_patterns: &[InstancePattern],
) -> Vec<PeriodicBodyPattern> {
    let index = build_index(entities);
    detect_periodic_bodies_with_index(entities, &index, instance_patterns)
}

#[expect(
    clippy::too_many_lines,
    reason = "topology recovery keeps sequential fail-closed proof stages explicit for auditability"
)]
pub(crate) fn detect_periodic_bodies_with_index(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    instance_patterns: &[InstancePattern],
) -> Vec<PeriodicBodyPattern> {
    let candidates = lattice_candidates(instance_patterns);
    if candidates.is_empty() {
        return Vec::new();
    }

    let units = SourceLengthUnits::new(entities, index);
    let parents = shape_item_parents(entities);
    let solids = brep::manifold_solid_ids(entities)
        .into_iter()
        .filter_map(|id| {
            let tolerance = monstertruck_core::tolerance::native_step_recovery_mm(
                units.declared_uncertainties_mm().get(&id).copied(),
            );
            let space = units.model_space(id).ok()?;
            ReducedSolid::from_step(id, entities, index, space, tolerance)
        })
        .collect::<Vec<_>>();

    let mut out = Vec::new();
    for candidate in candidates {
        let Some((v, w)) = orthogonal_basis(candidate.axis) else {
            continue;
        };
        for solid in &solids {
            if !parents
                .get(&solid.solid_id())
                .is_some_and(|p| p.contains(&candidate.parent_representation))
            {
                continue;
            }
            if solid.validate_closed_topology().is_none()
                || !crate::periodic_chains::resize_proof::has_oriented_boundary(solid)
            {
                continue;
            }
            let tolerance = solid.recovery_tolerance_mm();
            let face_ids = solid.faces().map(|face| face.id).collect::<Vec<_>>();
            if face_ids.len() < candidate.sites.saturating_mul(4) {
                continue;
            }

            let mut grouped: HashMap<FaceKey, Vec<(f64, u64)>> = HashMap::new();
            let mut all_face_ids = Vec::with_capacity(face_ids.len());
            let mut analyzable = HashMap::<u64, FaceInfo>::new();

            for face in face_ids.iter().copied() {
                all_face_ids.push(face);
                let Some(info) = solid
                    .face(face)
                    .and_then(|face| analyze_planar_line_face(face, candidate.axis, v, w))
                else {
                    continue;
                };
                grouped
                    .entry(info.key.clone())
                    .or_default()
                    .push((info.projected, face));
                analyzable.insert(face, info);
            }

            let mut families = Vec::new();
            let mut repeat_set = HashSet::new();
            let mut max_residual = 0.0f64;

            for mut row in grouped.into_values() {
                row.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
                let candidates = translated_families(solid, &row, &analyzable, &candidate);
                let mut uses = HashMap::<u64, usize>::new();
                for face in candidates.iter().flat_map(|family| &family.face_ids) {
                    *uses.entry(*face).or_default() += 1;
                }
                for family in candidates {
                    if family.face_ids.iter().any(|id| uses[id] != 1) {
                        continue;
                    }
                    repeat_set.extend(family.face_ids.iter().copied());
                    max_residual = max_residual.max(family.max_residual_mm);
                    families.push(family);
                }
            }

            if families.len() < 4 || repeat_set.len() < candidate.sites.saturating_mul(4) {
                continue;
            }
            if repeat_set.len() % candidate.sites != 0 {
                continue;
            }

            let Some(intervals) = exact_usize_to_f64(candidate.sites - 1) else {
                continue;
            };
            let min_stretch = intervals.mul_add(candidate.pitch, -tolerance);
            if !min_stretch.is_finite() {
                continue;
            }
            let mut stretch = Vec::new();
            let mut fixed = Vec::new();
            for face in all_face_ids {
                if repeat_set.contains(&face) {
                    continue;
                }
                if let Some(info) = analyzable.get(&face)
                    && info.span >= min_stretch
                {
                    stretch.push(face);
                    continue;
                }
                fixed.push(face);
            }

            let Some(patch_residual) =
                prove_repeat_partition(solid, &families, &stretch, &candidate)
            else {
                continue;
            };
            max_residual = max_residual.max(patch_residual);
            families.sort_by(|a, b| {
                a.phase_mm
                    .total_cmp(&b.phase_mm)
                    .then_with(|| a.orthogonal_center_mm[0].total_cmp(&b.orthogonal_center_mm[0]))
                    .then_with(|| a.orthogonal_center_mm[1].total_cmp(&b.orthogonal_center_mm[1]))
                    .then_with(|| a.span_mm.total_cmp(&b.span_mm))
            });
            stretch.sort_unstable();
            fixed.sort_unstable();

            let repeat_faces = repeat_set.len();
            let (Some(repeat_count), Some(face_count)) = (
                exact_usize_to_f64(repeat_faces),
                exact_usize_to_f64(face_ids.len()),
            ) else {
                continue;
            };
            out.push(PeriodicBodyPattern {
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
                repeat_coverage_ratio: repeat_count / face_count,
                max_residual_mm: max_residual,
            });
        }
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

/// The sorted axial window is only a spatial index. Membership requires a
/// bounded translated-face correspondence, not equal rounded coordinates.
fn translated_families(
    solid: &ReducedSolid,
    row: &[(f64, u64)],
    faces: &HashMap<u64, FaceInfo>,
    candidate: &LatticeCandidate,
) -> Vec<PeriodicFaceFamily> {
    let tolerance = solid.recovery_tolerance_mm();
    let mut families = Vec::new();
    for &(position, id) in row {
        let find = |step: f64| {
            let shift = step * candidate.pitch;
            let target = position + shift;
            let start = row.partition_point(|entry| entry.0 < target - tolerance);
            let end = row.partition_point(|entry| entry.0 <= target + tolerance);
            row[start..end].iter().filter_map(move |&(_, other)| {
                let residual = crate::periodic_chains::translated_patch_residual(
                    solid,
                    &[id],
                    &[other],
                    scale(candidate.axis, shift),
                )?;
                Some((other, residual))
            })
        };
        // A complete family starts at a site with no translated predecessor.
        if find(-1.0).next().is_some() {
            continue;
        }
        let mut ids = vec![id];
        let mut residual = 0.0_f64;
        for site in 1..candidate.sites {
            let Some(step) = crate::numeric::exact_usize_to_f64(site) else {
                break;
            };
            let mut matches = find(step);
            let Some((other, error)) = matches.next() else {
                break;
            };
            if matches.next().is_some() || ids.contains(&other) {
                break;
            }
            ids.push(other);
            residual = residual.max(error);
        }
        if ids.len() != candidate.sites {
            continue;
        }
        let Some(next) = crate::numeric::exact_usize_to_f64(candidate.sites) else {
            continue;
        };
        if find(next).next().is_some() {
            continue;
        }
        let first = &faces[&id];
        families.push(PeriodicFaceFamily {
            face_ids: ids,
            phase_mm: position.rem_euclid(candidate.pitch),
            span_mm: first.span,
            orthogonal_center_mm: first.orthogonal_center,
            bounds: first.key.bounds,
            edges: first.key.edges,
            max_residual_mm: residual,
        });
    }
    families
}

/// The housing editor copies independent site patches and reconstructs their
/// interfaces on spanning faces. Every repeat edge must therefore meet either
/// its own site or a spanning face, never a fixed face or another site.
fn prove_repeat_partition(
    solid: &ReducedSolid,
    families: &[PeriodicFaceFamily],
    stretch: &[u64],
    candidate: &LatticeCandidate,
) -> Option<f64> {
    let mut membership = HashMap::new();
    for family in families {
        for (site, &face) in family.face_ids.iter().enumerate() {
            if membership.insert(face, site).is_some() {
                return None;
            }
        }
    }
    let stretch = stretch.iter().copied().collect::<HashSet<_>>();
    let mut edges = HashMap::<u64, Vec<u64>>::new();
    for face in solid.faces() {
        for edge in face.loop_edges() {
            edges.entry(edge.edge_id).or_default().push(face.id);
        }
    }
    for faces in edges.values() {
        let &[a, b] = faces.as_slice() else {
            return None;
        };
        match (membership.get(&a), membership.get(&b)) {
            (Some(x), Some(y)) if x == y => {}
            (Some(_), None) if stretch.contains(&b) => {}
            (None, Some(_)) if stretch.contains(&a) => {}
            (None, None) => {}
            _ => return None,
        }
    }

    let reference = families
        .iter()
        .map(|family| family.face_ids[0])
        .collect::<Vec<_>>();
    let mut residual = 0.0_f64;
    for site in 1..candidate.sites {
        let target = families
            .iter()
            .map(|family| family.face_ids[site])
            .collect::<Vec<_>>();
        let shift = crate::numeric::exact_usize_to_f64(site)? * candidate.pitch;
        residual = residual.max(crate::periodic_chains::translated_patch_residual(
            solid,
            &reference,
            &target,
            scale(candidate.axis, shift),
        )?);
    }
    Some(residual)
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
            existing.parent_representation == pattern.parent_representation
                && existing.sites == sites
                && (existing.pitch - pitch).abs() <= GEOM_TOL_MM
                && parallel(existing.axis, axis)
        }) {
            existing.pattern_indices.push(index);
        } else {
            out.push(LatticeCandidate {
                parent_representation: pattern.parent_representation,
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
) -> Option<FaceInfo> {
    let SurfaceSupport::Plane(_) = face.surface else {
        return None;
    };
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
    if edge_ids.is_empty() || points.len() < 3 || points.iter().flatten().any(|x| !x.is_finite()) {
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
    let projected_values = points
        .iter()
        .map(|&point| dot(point, axis))
        .collect::<Vec<_>>();
    let min_projected = projected_values
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let max_projected = projected_values
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let projected = dot(center, axis);
    let span = max_projected - min_projected;

    let orthogonal_center = [dot(center, v), dot(center, w)];
    if [projected, span]
        .into_iter()
        .chain(orthogonal_center)
        .any(|x| !x.is_finite())
    {
        return None;
    }
    Some(FaceInfo {
        projected,
        span,
        orthogonal_center,
        key: FaceKey {
            bounds: face.loops.len(),
            edges: edge_ids.len(),
            same_sense: face.surface_forward,
            vertices: points.len(),
        },
    })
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
    fn authored_header_resize_keeps_housing_and_both_pin_rows() -> anyhow::Result<()> {
        let bytes = include_bytes!("../validation/fixtures/synthetic_coupled_header_6.step");
        let mut options = crate::Options::for_profile(crate::OutputProfile::Compact);
        options.experimental_instance_translated_bspline_curves = false;
        let source = crate::clean_bytes(bytes, &options)?;
        let (index, parameter) = source
            .count_parameters
            .iter()
            .enumerate()
            .find(|(_, p)| p.sites == 6 && p.body_grammar_proven && p.instances_per_site == 2)
            .ok_or_else(|| anyhow::anyhow!("source count parameter missing"))?;
        let body = &source.periodic_bodies[parameter.periodic_bodies[0]];
        assert_eq!(body.faces_per_site, 8);
        assert_eq!(body.repeat_faces, 48);
        let result = crate::resize_count_parameter_bytes_with_anchor(
            &source.bytes,
            index,
            8,
            crate::CountAnchor::Center,
        )?;
        verify_header_edit(&result, 8)?;
        let (index, _) = result
            .count_parameters
            .iter()
            .enumerate()
            .find(|(_, p)| p.sites == 8 && p.body_grammar_proven && p.instances_per_site == 2)
            .ok_or_else(|| anyhow::anyhow!("expanded count parameter missing"))?;
        let restored = crate::resize_count_parameter_bytes_with_anchor(
            &result.bytes,
            index,
            6,
            crate::CountAnchor::Center,
        )?;
        verify_header_edit(&restored, 6)?;

        // Independently certify the round trip in the original physical
        // placement, without relying on identities in either edit graph.
        let original_solid = read_header_solid(&source.bytes, body.solid_id)?;
        let restored_body = restored
            .periodic_bodies
            .iter()
            .find(|b| b.sites == 6)
            .ok_or_else(|| anyhow::anyhow!("restored housing missing"))?;
        let restored_solid = read_header_solid(&restored.bytes, restored_body.solid_id)?;
        let proof = crate::periodic_chains::resize_proof::prove_body_resize(
            &original_solid,
            &restored_solid,
            body,
            6,
        )?;
        assert_eq!(proof.placed_faces + proof.spanning_faces, 54);
        assert!(proof.max_residual_mm <= 1e-8, "{proof:?}");
        eprintln!("Authored housing centered round trip: {proof:?}");

        let mut incomplete = body.clone();
        assert!(incomplete.fixed_face_ids.pop().is_some());
        assert!(
            crate::periodic_chains::resize_proof::prove_body_resize(
                &original_solid,
                &restored_solid,
                &incomplete,
                6,
            )
            .is_err()
        );

        // Closed topology alone does not establish a correct carrier.
        // Shift a fixed face support while preserving every edge and ID.
        let mut faces = restored_solid.faces().cloned().collect::<Vec<_>>();
        let fixed = faces
            .iter_mut()
            .find(|face| {
                restored_body.fixed_face_ids.contains(&face.id)
                    && matches!(face.surface, crate::brep::SurfaceSupport::Plane(_))
            })
            .ok_or_else(|| anyhow::anyhow!("fixed planar housing face missing"))?;
        let crate::brep::SurfaceSupport::Plane(ref mut plane) = fixed.surface else {
            anyhow::bail!("fixed housing carrier is not planar");
        };
        plane.origin_mm = crate::math3::add(plane.origin_mm, crate::math3::mul(plane.normal, 0.1));
        let damaged = ReducedSolid::from_test_faces(restored_body.solid_id, faces);
        assert!(damaged.validate_closed_topology().is_some());
        assert!(
            crate::periodic_chains::resize_proof::prove_body_resize(
                &original_solid,
                &damaged,
                body,
                6,
            )
            .is_err()
        );
        Ok(())
    }

    fn read_header_solid(bytes: &[u8], id: u64) -> anyhow::Result<ReducedSolid> {
        let exchange = monstertruck_io::step::load::ParsedStepSource::parse(bytes)?.exchange;
        crate::periodic_chains::resize_proof::read_solid(&exchange.data[0].entities, id)
    }

    fn verify_header_edit(result: &crate::CountEditOutput, new_sites: usize) -> anyhow::Result<()> {
        let body = result
            .periodic_bodies
            .iter()
            .find(|b| b.sites == new_sites)
            .ok_or_else(|| anyhow::anyhow!("edited housing missing"))?;
        assert_eq!(result.resize.body_resizes.len(), 2);
        assert_eq!(result.resize.pattern_resizes.len(), 4);
        let parameter = result
            .count_parameters
            .iter()
            .find(|p| p.sites == new_sites && p.body_grammar_proven && p.instances_per_site == 2)
            .ok_or_else(|| anyhow::anyhow!("edited coupled parameter missing"))?;
        assert_eq!(parameter.total_instances, 2 * new_sites);
        assert_eq!(parameter.instance_patterns.len(), 2);
        for &index in &parameter.instance_patterns {
            assert_eq!(result.patterns[index].item_ids.len(), new_sites);
        }
        for stage in &result.resize.body_resizes {
            let proof = &stage.boundary_proof;
            assert_eq!(proof.spanning_faces, 4);
            assert_eq!(proof.placed_faces, 2 + 8 * stage.new_sites);
            assert!(proof.spanning_edge_uses > 0);
            assert!(proof.max_residual_mm <= 1e-8, "{proof:?}");
            eprintln!("Authored housing {} sites: {proof:?}", stage.new_sites);
        }
        assert_eq!(body.faces_per_site, 8);
        assert_eq!(body.repeat_faces, 8 * new_sites);
        let solid = read_header_solid(&result.bytes, body.solid_id)?;
        assert_eq!(solid.faces().count(), 6 + 8 * new_sites);
        assert!(solid.validate_closed_topology().is_some());
        assert!(crate::periodic_chains::resize_proof::has_oriented_boundary(
            &solid
        ));
        Ok(())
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
