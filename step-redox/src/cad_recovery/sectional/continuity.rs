//! Compact prismatic recovery without requiring identical source edge partitions.
//! Slice topology is established before simplification, and complete-source
//! boundary qualification remains the caller's responsibility.
use super::{Frame, IDENTITY_MM, extrusion_node, section_groups, section_profiles};
use crate::{
    cad_ir::{CadModel, NodeId},
    cad_recovery::add_bounded_union_tree,
    math2::distance,
    profile_curves::RecoveredProfileCurve,
    solid_extrusions::simplify_profile_curves,
};
use anyhow::Result;
use std::f64::consts::TAU;

type Ring = Vec<RecoveredProfileCurve>;
type Region = Vec<Ring>;

fn same_curve(first: &RecoveredProfileCurve, second: &RecoveredProfileCurve) -> bool {
    match (first, second) {
        (
            RecoveredProfileCurve::Line {
                start_mm: a,
                end_mm: ae,
                ..
            },
            RecoveredProfileCurve::Line {
                start_mm: b,
                end_mm: be,
                ..
            },
        ) => distance(*a, *b) <= IDENTITY_MM && distance(*ae, *be) <= IDENTITY_MM,
        (
            RecoveredProfileCurve::CircleArc {
                center_mm: a,
                radius_mm: ar,
                start_angle_rad: start,
                end_angle_rad: end,
                ..
            },
            RecoveredProfileCurve::CircleArc {
                center_mm: b,
                radius_mm: br,
                start_angle_rad: other_start,
                end_angle_rad: other_end,
                ..
            },
        ) => {
            distance(*a, *b) <= IDENTITY_MM
                && (ar - br).abs() <= IDENTITY_MM
                && ((end - start) - (other_end - other_start)).abs() * ar.max(*br) <= IDENTITY_MM
                && first
                    .start_point()
                    .zip(second.start_point())
                    .is_some_and(|(a, b)| distance(a, b) <= IDENTITY_MM)
                && first
                    .end_point()
                    .zip(second.end_point())
                    .is_some_and(|(a, b)| distance(a, b) <= IDENTITY_MM)
        }
        _ => false,
    }
}

fn full_circle(ring: &[RecoveredProfileCurve]) -> Option<([f64; 2], f64, bool)> {
    let [
        RecoveredProfileCurve::CircleArc {
            center_mm,
            radius_mm,
            start_angle_rad,
            end_angle_rad,
            ..
        },
    ] = ring
    else {
        return None;
    };
    let sweep = end_angle_rad - start_angle_rad;
    (*radius_mm > IDENTITY_MM && (sweep.abs() - TAU).abs() * radius_mm <= IDENTITY_MM).then_some((
        *center_mm,
        *radius_mm,
        sweep.is_sign_positive(),
    ))
}

fn same_ring(first: &[RecoveredProfileCurve], second: &[RecoveredProfileCurve]) -> bool {
    if let (Some((a, ar, sense)), Some((b, br, other_sense))) =
        (full_circle(first), full_circle(second))
    {
        return sense == other_sense
            && distance(a, b) <= IDENTITY_MM
            && (ar - br).abs() <= IDENTITY_MM;
    }
    first.len() == second.len()
        && (0..first.len()).any(|offset| {
            first
                .iter()
                .zip(second.iter().cycle().skip(offset))
                .all(|(a, b)| same_curve(a, b))
        })
}

/// Compare whole oriented regions, independently of cyclic start and hole ordering.
/// Every ring must have exactly one counterpart in both directions.
pub(super) fn same_region(first: &[Ring], second: &[Ring]) -> bool {
    first.len() == second.len()
        && !first.is_empty()
        && first
            .iter()
            .all(|ring| second.iter().filter(|other| same_ring(ring, other)).count() == 1)
        && second
            .iter()
            .all(|ring| first.iter().filter(|other| same_ring(ring, other)).count() == 1)
}

struct Run {
    start: usize,
    end: usize,
    region: Region,
}

fn regions(rings: &[Ring]) -> Option<Vec<Region>> {
    Some(
        section_groups(rings)?
            .into_iter()
            .map(|group| {
                group
                    .into_iter()
                    .map(|i| simplify_profile_curves(rings[i].clone()))
                    .collect()
            })
            .collect(),
    )
}

/// Join only unambiguous, immediately adjacent continuations. Compare with
/// the first section of the run, rather than chaining approximate equality
/// and allowing numerical drift over multiple stations.
fn runs(sections: &[Vec<Region>]) -> Vec<Run> {
    let mut active: Vec<Run> = Vec::new();
    let mut finished = Vec::new();
    for (station, section) in sections.iter().enumerate() {
        let matches = section
            .iter()
            .map(|region| {
                active
                    .iter()
                    .enumerate()
                    .filter_map(|(i, run)| same_region(&run.region, region).then_some(i))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut counts = vec![0; active.len()];
        matches.iter().flatten().for_each(|&i| counts[i] += 1);
        let mut previous = active.into_iter().map(Some).collect::<Vec<_>>();
        active = section
            .iter()
            .zip(matches)
            .map(|(region, candidates)| {
                if let [i] = candidates.as_slice()
                    && counts[*i] == 1
                    && let Some(mut run) = previous[*i].take()
                {
                    run.end = station + 1;
                    run
                } else {
                    Run {
                        start: station,
                        end: station + 1,
                        region: region.clone(),
                    }
                }
            })
            .collect();
        finished.extend(previous.into_iter().flatten());
    }
    finished.extend(active);
    finished.sort_by_key(|run| (run.start, run.end));
    finished
}

/// Emit the compact candidate only when it eliminates an interface or a
/// redundant analytic curve partition. The original slab model is still
/// offered independently by sectional recovery.
pub(super) fn model(
    frame: Frame,
    levels: &[f64],
    sections: &[Vec<Ring>],
) -> Result<Option<(CadModel, NodeId)>> {
    let Some(regions) = sections
        .iter()
        .map(|rings| regions(rings))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    let runs = runs(&regions);
    let original_curve_count = sections.iter().flatten().map(Vec::len).sum::<usize>();
    let compact_curve_count = runs
        .iter()
        .flat_map(|run| &run.region)
        .map(Vec::len)
        .sum::<usize>();
    if runs.is_empty() || compact_curve_count >= original_curve_count {
        return Ok(None);
    }
    let mut model = CadModel::new();
    let mut children = Vec::with_capacity(runs.len());
    for run in runs {
        let Some(profiles) = section_profiles(&run.region) else {
            return Ok(None);
        };
        let [profile] = profiles.as_slice() else {
            return Ok(None);
        };
        children.push(extrusion_node(
            &mut model,
            frame,
            levels[run.start],
            levels[run.end],
            profile.clone(),
        ));
    }
    let root = add_bounded_union_tree(&mut model, children);
    model.add_root(root)?;
    model.validate()?;
    Ok(Some((model, root)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cad_ir::CadNode;

    fn polygon(points: &[[f64; 2]]) -> Ring {
        points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(&start_mm, &end_mm)| RecoveredProfileCurve::Line {
                source_edge_ids: Vec::new(),
                start_mm,
                end_mm,
            })
            .collect()
    }

    fn rectangle(x: f64, width: f64) -> Ring {
        polygon(&[[x, 0.0], [x + width, 0.0], [x + width, 2.0], [x, 2.0]])
    }

    fn circle(
        center_mm: [f64; 2],
        radius_mm: f64,
        start_angle_rad: f64,
        sweep: f64,
    ) -> RecoveredProfileCurve {
        RecoveredProfileCurve::CircleArc {
            source_edge_ids: Vec::new(),
            center_mm,
            radius_mm,
            start_angle_rad,
            end_angle_rad: start_angle_rad + sweep,
        }
    }

    #[test]
    fn unchanged_island_is_extruded_once_across_other_material_changes() -> Result<()> {
        let sections = vec![
            vec![rectangle(0.0, 6.0)],
            vec![rectangle(0.0, 2.0), rectangle(4.0, 2.0)],
            vec![
                rectangle(4.0, 1.0),
                polygon(&[[2.0, 2.0], [0.0, 2.0], [0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]),
            ],
        ];
        let frame = Frame::new([0.0; 3], [0.0, 0.0, 1.0], IDENTITY_MM)
            .ok_or_else(|| anyhow::anyhow!("valid axial frame"))?;
        let (model, _) = model(frame, &[0.0, 1.0, 2.0, 3.0], &sections)?
            .ok_or_else(|| anyhow::anyhow!("expected compact section model"))?;
        let mut heights = model
            .nodes
            .iter()
            .filter_map(|node| match node {
                CadNode::Extrude { profile, vector_mm } => {
                    Some((vector_mm[2], profile.loops[0].curves.len()))
                }
                _ => None,
            })
            .collect::<Vec<_>>();
        heights.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(heights, [(1.0, 4), (1.0, 4), (1.0, 4), (2.0, 4)]);
        Ok(())
    }

    #[test]
    fn annular_section_ignores_circle_seam_and_partition_but_not_void_size_or_sense() -> Result<()>
    {
        let center = [2.0, 2.0];
        let first = vec![
            vec![circle(center, 2.0, 0.0, TAU)],
            vec![circle(center, 1.0, 0.0, -TAU)],
        ];
        let second = vec![
            vec![
                circle(center, 1.0, 0.5, -TAU / 2.0),
                circle(center, 1.0, 0.5 - TAU / 2.0, -TAU / 2.0),
            ],
            vec![circle(center, 2.0, 1.2, TAU)],
        ];
        let sections = [regions(&first), regions(&second)];
        let [Some(a), Some(b)] = sections else {
            anyhow::bail!("annular section must be recognized")
        };
        assert_eq!(runs(&[a, b]).len(), 1);
        let different_hole = vec![
            vec![circle(center, 2.0, 0.0, TAU)],
            vec![circle(center, 0.9, 0.0, -TAU)],
        ];
        let reversed_hole = vec![
            vec![circle(center, 2.0, 0.0, TAU)],
            vec![circle(center, 1.0, 0.0, TAU)],
        ];
        assert!(!same_region(&first, &different_hole));
        assert!(!same_region(&first, &reversed_hole));
        Ok(())
    }

    #[test]
    fn run_cannot_drift_or_bridge_an_absent_or_ambiguous_section() {
        let region = |x| vec![rectangle(x, 2.0)];
        let sections = vec![
            vec![region(0.0)],
            vec![region(IDENTITY_MM * 0.75)],
            vec![region(IDENTITY_MM * 1.5)],
            vec![],
            vec![region(0.0)],
        ];
        assert_eq!(
            runs(&sections)
                .iter()
                .map(|run| (run.start, run.end))
                .collect::<Vec<_>>(),
            [(0, 2), (2, 3), (4, 5)]
        );
        let ambiguous = vec![
            vec![region(0.0)],
            vec![region(0.0), region(IDENTITY_MM * 0.5)],
        ];
        assert_eq!(runs(&ambiguous).len(), 3);
    }

    #[cfg(feature = "cad-kernel-monstertruck")]
    #[test]
    fn compact_sectional_union_preserves_source_boundary() -> Result<()> {
        use crate::cad_kernel::{CadKernel, monstertruck::MonstertruckKernel};
        use crate::cad_recovery::rebuilt_kernel_boundary_matches_source;
        let sections = vec![
            vec![rectangle(0.0, 6.0)],
            vec![rectangle(0.0, 2.0), rectangle(4.0, 2.0)],
            vec![
                rectangle(4.0, 1.0),
                polygon(&[[2.0, 2.0], [0.0, 2.0], [0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]),
            ],
        ];
        let frame = Frame::new([0.0; 3], [0.0, 0.0, 1.0], IDENTITY_MM)
            .ok_or_else(|| anyhow::anyhow!("valid axial frame"))?;
        let levels = [0.0, 1.0, 2.0, 3.0];
        let (model, root) = model(frame, &levels, &sections)?
            .ok_or_else(|| anyhow::anyhow!("expected compact section model"))?;

        // Independently author the same shape as three full-height columns
        // attached to the common base plate, not as the discovered sections.
        let mut reference = CadModel::new();
        let children = [
            (0.0, 6.0, 0.0, 1.0),
            (0.0, 2.0, 1.0, 3.0),
            (4.0, 1.0, 1.0, 3.0),
            (5.0, 1.0, 1.0, 2.0),
        ]
        .into_iter()
        .map(|(x, width, lo, hi)| {
            let profile = crate::cad_ir::Profile2d::polygon(vec![
                [x, 0.0],
                [x + width, 0.0],
                [x + width, 2.0],
                [x, 2.0],
            ])?;
            Ok(extrusion_node(&mut reference, frame, lo, hi, profile))
        })
        .collect::<Result<Vec<_>>>()?;
        let reference_root = add_bounded_union_tree(&mut reference, children);
        reference.add_root(reference_root)?;
        let kernel = MonstertruckKernel::project_standard();
        let expected = kernel.evaluate(&reference, reference_root)?;
        let actual = kernel.evaluate(&model, root)?;
        assert!(kernel.summarize(&actual).is_single_solid());
        let step = kernel.to_step(&expected)?;
        let source =
            monstertruck_io::step::load::ParsedStepSource::parse(step.as_bytes())?.exchange;
        let entities = &source.data[0].entities;
        let ids = entities
            .iter()
            .filter(|entity| {
                crate::step_graph::simple_record(entity)
                    .is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
            })
            .map(crate::step_graph::entity_id)
            .collect::<Vec<_>>();
        let [id] = ids.as_slice() else {
            anyhow::bail!("expected one source solid")
        };
        assert!(rebuilt_kernel_boundary_matches_source(
            &kernel, &actual, *id, entities
        )?);
        Ok(())
    }
}
