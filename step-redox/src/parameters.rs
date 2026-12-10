use crate::math3::{canonical_unit_direction, cross, norm};
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use serde::Serialize;

use crate::patterns::{InstancePattern, linear_pattern_sites};
use crate::periodic_bodies::PeriodicBodyPattern;

const TOL_MM: f64 = NATIVE_STEP_RECOVERY_MM;

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct RecoveredCountParameter {
    pub sites: usize,
    pub pitch_mm: f64,
    pub axis: [f64; 3],
    pub parent_representation: u64,
    pub instance_patterns: Vec<usize>,
    pub periodic_bodies: Vec<usize>,
    pub instances_per_site: usize,
    pub total_instances: usize,
    pub body_grammar_proven: bool,
    pub max_residual_mm: f64,
}

#[derive(Clone, Copy)]
struct LinearEvidence {
    sites: usize,
    pitch_mm: f64,
    axis: [f64; 3],
    parent: u64,
    residual_mm: f64,
}

impl LinearEvidence {
    fn from_pattern(pattern: &InstancePattern) -> Option<Self> {
        let sites = linear_pattern_sites(pattern)?;
        let pitch_mm = norm(pattern.basis[0]);
        let axis = canonical_unit_direction(
            pattern.basis[0],
            DEFAULT_STEP_RECOVERY_TOLERANCES.source_brep_direction,
        )?;
        let residual_mm = pattern.max_residual_mm;
        if !residual_mm.is_finite() || residual_mm < 0.0 {
            return None;
        }
        Some(Self {
            sites,
            pitch_mm,
            axis,
            parent: pattern.parent_representation,
            residual_mm,
        })
    }

    fn same_lattice(self, sites: usize, pitch: f64, axis: [f64; 3]) -> bool {
        self.sites == sites
            && (self.pitch_mm - pitch).abs() <= TOL_MM
            && norm(cross(self.axis, axis))
                <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_axis_direction_cosine
    }

    fn parameter(
        self,
        indices: Vec<usize>,
        bodies: Vec<usize>,
        residual: f64,
    ) -> Option<RecoveredCountParameter> {
        let instances_per_site = indices.len();
        let total_instances = self.sites.checked_mul(instances_per_site)?;
        Some(RecoveredCountParameter {
            sites: self.sites,
            pitch_mm: self.pitch_mm,
            axis: self.axis,
            parent_representation: self.parent,
            instance_patterns: indices,
            body_grammar_proven: !bodies.is_empty(),
            periodic_bodies: bodies,
            instances_per_site,
            total_instances,
            max_residual_mm: residual,
        })
    }
}

/// A coupled body is admitted only when every claimed row has complete,
/// compatible linear evidence. A malformed index cannot be silently dropped.
fn body_parameter(
    body_index: usize,
    body: &PeriodicBodyPattern,
    rows: &[Option<LinearEvidence>],
) -> Option<RecoveredCountParameter> {
    let mut indices = body.coupled_instance_patterns.clone();
    indices.sort_unstable();
    indices.dedup();
    let first = rows.get(*indices.first()?)?.as_ref()?;
    let axis = canonical_unit_direction(
        body.axis,
        DEFAULT_STEP_RECOVERY_TOLERANCES.source_brep_direction,
    )?;
    if !body.pitch_mm.is_finite()
        || body.pitch_mm <= 0.0
        || !body.max_residual_mm.is_finite()
        || body.max_residual_mm < 0.0
    {
        return None;
    }
    let residual = indices
        .iter()
        .try_fold(body.max_residual_mm, |residual, &index| {
            let row = rows.get(index)?.as_ref()?;
            row.same_lattice(body.sites, body.pitch_mm, axis)
                .then_some(residual.max(row.residual_mm))
        })?;
    LinearEvidence {
        sites: body.sites,
        pitch_mm: body.pitch_mm,
        axis,
        ..*first
    }
    .parameter(indices, vec![body_index], residual)
}

fn group_body_parameters(
    bodies: &[PeriodicBodyPattern],
    rows: &[Option<LinearEvidence>],
    used: &mut [bool],
) -> Vec<RecoveredCountParameter> {
    let mut out = Vec::<RecoveredCountParameter>::new();
    for (body_index, body) in bodies.iter().enumerate() {
        let Some(mut candidate) = body_parameter(body_index, body, rows) else {
            continue;
        };
        for &index in &candidate.instance_patterns {
            used[index] = true;
        }
        if let Some(existing) = out.iter_mut().find(|parameter| {
            parameter.instance_patterns == candidate.instance_patterns
                && parameter.sites == candidate.sites
                && (parameter.pitch_mm - candidate.pitch_mm).abs() <= TOL_MM
                && norm(cross(parameter.axis, candidate.axis))
                    <= DEFAULT_STEP_RECOVERY_TOLERANCES.source_axis_direction_cosine
        }) {
            existing
                .periodic_bodies
                .append(&mut candidate.periodic_bodies);
            existing.max_residual_mm = existing.max_residual_mm.max(candidate.max_residual_mm);
        } else {
            out.push(candidate);
        }
    }
    out
}

fn group_unbound_rows(
    rows: &[Option<LinearEvidence>],
    used: &mut [bool],
    out: &mut Vec<RecoveredCountParameter>,
) {
    for index in 0..rows.len() {
        let Some(row) = rows[index].filter(|_| !used[index]) else {
            continue;
        };
        let mut residual = row.residual_mm;
        let mut indices = Vec::new();
        for (other, evidence) in rows.iter().enumerate().skip(index) {
            let Some(evidence) = evidence.filter(|_| !used[other]) else {
                continue;
            };
            if evidence.parent == row.parent
                && evidence.same_lattice(row.sites, row.pitch_mm, row.axis)
            {
                indices.push(other);
                residual = residual.max(evidence.residual_mm);
            }
        }
        if let Some(parameter) = row.parameter(indices, Vec::new(), residual) {
            for &other in &parameter.instance_patterns {
                used[other] = true;
            }
            out.push(parameter);
        }
    }
}

pub fn detect_count_parameters(
    patterns: &[InstancePattern],
    bodies: &[PeriodicBodyPattern],
) -> Vec<RecoveredCountParameter> {
    // Validate occupancy and normalize directions only once per row.
    let rows = patterns
        .iter()
        .map(LinearEvidence::from_pattern)
        .collect::<Vec<_>>();
    let mut used = vec![false; rows.len()];
    let mut out = group_body_parameters(bodies, &rows, &mut used);
    group_unbound_rows(&rows, &mut used, &mut out);
    out.sort_by(|a, b| {
        b.body_grammar_proven
            .cmp(&a.body_grammar_proven)
            .then_with(|| b.total_instances.cmp(&a.total_instances))
            .then_with(|| a.parent_representation.cmp(&b.parent_representation))
    });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pattern(axis: [f64; 3], parent: u64) -> InstancePattern {
        InstancePattern {
            parent_representation: parent,
            representation_map: 2,
            item_ids: vec![10, 11, 12, 13],
            style_signature: Vec::new(),
            dimension: 1,
            origin: [0.0; 3],
            basis: vec![axis],
            pitch: vec![1.0],
            occupancy: vec![[0, 0], [1, 0], [2, 0], [3, 0]],
            grid_shape: vec![4],
            fill_ratio: 1.0,
            implicit_identity_site: None,
            tolerance_mm: TOL_MM,
            max_residual_mm: 0.0,
        }
    }

    fn body(indices: Vec<usize>) -> PeriodicBodyPattern {
        PeriodicBodyPattern {
            solid_id: 3,
            axis: [1.0, 0.0, 0.0],
            pitch_mm: 1.0,
            sites: 4,
            coupled_instance_patterns: indices,
            repeat_face_families: Vec::new(),
            repeat_faces: 16,
            faces_per_site: 4,
            stretch_face_ids: Vec::new(),
            fixed_face_ids: Vec::new(),
            repeat_coverage_ratio: 1.0,
            max_residual_mm: 0.0,
        }
    }

    #[test]
    fn complete_body_evidence_merges_only_compatible_rows() {
        let patterns = [
            pattern([1.0, 0.0, 0.0], 1),
            pattern([-1.0, 0.0, 0.0], 1),
            pattern([0.0, 1.0, 0.0], 1),
        ];
        let bodies = [
            body(vec![0, 1, 0]),
            body(vec![1, 0]),
            body(vec![0, 2]),
            body(vec![0, 99]),
        ];
        let parameters = detect_count_parameters(&patterns, &bodies);
        assert_eq!(parameters.len(), 2);
        let coupled = &parameters[0];
        assert_eq!(coupled.instance_patterns, vec![0, 1]);
        assert_eq!(coupled.periodic_bodies, vec![0, 1]);
        assert_eq!(coupled.total_instances, 8);
        assert_eq!(coupled.instances_per_site, 2);
        assert!(coupled.body_grammar_proven);
        assert!(!parameters[1].body_grammar_proven);
        assert_eq!(parameters[1].instance_patterns, vec![2]);
    }

    #[test]
    fn invalid_row_evidence_never_becomes_a_parameter() {
        let mut bad_fill = pattern([1.0, 0.0, 0.0], 1);
        bad_fill.fill_ratio = f64::NAN;
        let mut bad_residual = pattern([1.0, 0.0, 0.0], 1);
        bad_residual.max_residual_mm = f64::INFINITY;
        let rows = [
            bad_fill,
            bad_residual,
            pattern([0.0; 3], 1),
            pattern([f64::NAN, 0.0, 0.0], 1),
        ];
        assert_eq!(detect_count_parameters(&rows, &[body(vec![0])]).len(), 0);
    }
}
