//! Canonical physical trim chains on the two separated branches of a
//! regular plane/ring-torus intersection.

use super::{
    Arc, BoundaryChainKey, BoundaryProofContext, BoundedEdge, EdgeGeometry, OrientedSupportKey,
    PointKey, SupportLocusKey, analytic_support, decode, directed_curve_endpoints,
    normalize_angular_chains, point, support_locus_key,
};
use monstertruck_geometry::{
    analytic_carrier::AnalyticSupport,
    analytic_torus_plane_section::TorusPlaneSection,
    prelude::{InnerSpace, NurbsCurve, Vector4},
};
use std::f64::consts::{PI, TAU};

fn chart(loci: &[SupportLocusKey; 2]) -> Option<TorusPlaneSection> {
    let (a, b) = (analytic_support(&loci[0])?, analytic_support(&loci[1])?);
    let (
        AnalyticSupport::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        },
        AnalyticSupport::Plane { origin, normal },
    ) = (if matches!(a, AnalyticSupport::Torus { .. }) {
        (a, b)
    } else {
        (b, a)
    })
    else {
        return None;
    };
    let section = TorusPlaneSection::new(center, axis, origin, normal, major_radius, minor_radius)?;
    // True meridian circles retain the ordinary circular signature.
    (!section.is_meridian_circle()).then_some(section)
}

pub(super) fn certify_torus_section(
    edge: &EdgeGeometry,
    curve: &NurbsCurve<Vector4>,
    loci: &[SupportLocusKey; 2],
    tolerance: f64,
) -> Option<BoundedEdge> {
    let chart = chart(loci)?;
    // Reserve room for endpoint registration in the common source budget.
    // Retry a tighter whole-domain bound if the initial certificate leaves
    // insufficient allowance. No tolerance is widened.
    let mut budget = tolerance * 0.75;
    for _ in 0..3 {
        if let Some(coverage) = chart.certify(curve, budget) {
            directed_curve_endpoints(edge, curve, tolerance)?;
            let forward = coverage.sweep_rad > 0.0;
            let mut ends = [edge.start, edge.end];
            if forward != edge.parameter_forward {
                ends.reverse();
            }
            let (start, branch) = chart.angle_and_branch(point(decode(ends[0])?))?;
            let (end, last_branch) = chart.angle_and_branch(point(decode(ends[1])?))?;
            if branch != coverage.positive_branch || branch != last_branch {
                return None;
            }
            let sweep = if ends[0] == ends[1] {
                if edge.start_vertex != edge.end_vertex {
                    return None;
                }
                TAU
            } else {
                (end - start).rem_euclid(TAU)
            };
            if sweep <= 0.0 {
                return None;
            }
            let authored_start = if forward {
                coverage.start_rad
            } else {
                coverage.start_rad + coverage.sweep_rad
            };
            let shift = (start - authored_start + PI).rem_euclid(TAU) - PI;
            let last_shift = shift + sweep - coverage.sweep_rad.abs();
            let delta = shift.abs().max(last_shift.abs());
            if delta >= PI {
                return None;
            }
            let fit = coverage.max_deviation_mm + chart.speed_bound() * delta;
            let endpoints_fit = [(ends[0], start), (ends[1], end)].into_iter().try_fold(
                0.0_f64,
                |acc, (key, angle)| {
                    Some(acc.max((chart.evaluate(angle, branch) - point(decode(key)?)).magnitude()))
                },
            )?;
            let fit = fit.max(endpoints_fit);
            if fit <= tolerance {
                return Some(BoundedEdge::TorusSection(
                    branch,
                    Arc {
                        start: ends[0],
                        end: ends[1],
                        sweep,
                        fit_mm: fit,
                    },
                ));
            }
        }
        budget *= 0.5;
    }
    None
}

pub(in crate::boundary_proof) fn normalize_torus_sections(
    supports: &[OrientedSupportKey; 2],
    positive_branch: bool,
    arcs: &[Arc],
    cells: &mut BoundaryProofContext,
) -> Result<Vec<BoundaryChainKey>, String> {
    let chart =
        chart(&supports.each_ref().map(support_locus_key)).ok_or("invalid torus section chart")?;
    normalize_angular_chains(
        arcs,
        cells.tolerance_mm() / chart.speed_bound(),
        [0.0, 0.0, 1.0],
        |p| {
            chart
                .angle_and_branch(point(p))
                .filter(|(_, branch)| *branch == positive_branch)
                .map_or([f64::NAN; 3], |(angle, _)| [angle.cos(), angle.sin(), 0.0])
        },
    )?
    .into_iter()
    .map(|chain| {
        cells
            .record_chain_fit(
                BoundaryChainKey::TorusSection {
                    supports: supports.clone(),
                    positive_branch,
                    endpoints_mm: chain.endpoints_mm,
                },
                chain.fit_mm,
            )
            .ok_or_else(|| "invalid torus section fit".into())
    })
    .collect()
}

fn registered(key: &BoundaryChainKey) -> Option<(TorusPlaneSection, bool, f64, f64)> {
    let BoundaryChainKey::TorusSection {
        supports,
        positive_branch,
        endpoints_mm,
    } = key
    else {
        return None;
    };
    let chart = chart(&supports.each_ref().map(support_locus_key))?;
    let (start, sweep) = if let Some([a, b]) = endpoints_mm {
        let (a, branch_a) = chart.angle_and_branch(point(decode(*a)?))?;
        let (b, branch_b) = chart.angle_and_branch(point(decode(*b)?))?;
        if branch_a != *positive_branch || branch_b != *positive_branch {
            return None;
        }
        (a, (b - a).rem_euclid(TAU))
    } else {
        (0.0, TAU)
    };
    (sweep > 0.0).then_some((chart, *positive_branch, start, sweep))
}

pub(in crate::boundary_proof) fn torus_section_correspondence(
    target: &BoundaryChainKey,
    source: &BoundaryChainKey,
) -> Option<f64> {
    if target == source {
        return Some(0.0);
    }
    let (a, branch_a, start_a, sweep_a) = registered(target)?;
    let (b, branch_b, start_b, sweep_b) = registered(source)?;
    if branch_a != branch_b {
        return None;
    }
    let shift = (start_b - start_a + PI).rem_euclid(TAU) - PI;
    let delta = shift.abs().max((shift + sweep_b - sweep_a).abs());
    let bound = a.same_angle_correspondence(b)? + b.speed_bound() * delta;
    bound.is_finite().then_some(bound)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boundary_proof::point_key;
    use crate::brep::CurveSupport;
    use anyhow::{Context, Result, bail};
    #[test]
    fn antenna_plane_torus_slot_curves() -> Result<()> {
        use crate::boundary_proof::oriented_support_key;
        use crate::brep;
        use monstertruck_io::step::load::{ParsedStepSource, units::SourceLengthUnits};

        let input = include_bytes!("../../../validation/fixtures/native_split_ring_antenna.step");
        let exchange = ParsedStepSource::parse(input)?.exchange;
        let entities = &exchange.data.first().context("DATA section")?.entities;
        let index = crate::step_graph::build_index(entities);
        let units = SourceLengthUnits::new(entities, &index);
        let space = units.model_space(4570)?;
        let tolerance = crate::source_accuracy::recovery_tolerance_for_units(&units, 4570);
        let faces =
            brep::strict_closed_shell_faces(4570, entities, &index).map_err(anyhow::Error::msg)?;
        let mut cells = BoundaryProofContext::new(tolerance, space);
        let mut shared = std::collections::BTreeMap::new();
        for face_id in faces {
            let loops = brep::face_loops(face_id, entities, &index, space).context("face trim")?;
            for edge in loops.into_iter().flat_map(|boundary| boundary.edges) {
                if ![3365, 4275, 2875, 2341].contains(&edge.edge_id) {
                    continue;
                }
                let support = oriented_support_key(face_id, entities, &index, &mut cells)
                    .context("incident carrier")?;
                let entries: &mut Vec<_> = shared.entry(edge.edge_id).or_default();
                entries.push((edge, support_locus_key(&support)));
            }
        }
        assert_eq!(shared.len(), 4);
        for (id, uses) in shared {
            let [(source, a), (_, b)] = uses.as_slice() else {
                bail!("edge #{id} needs two incident carriers");
            };
            let edge = EdgeGeometry {
                start: point_key(source.start_mm).context("start key")?,
                end: point_key(source.end_mm).context("end key")?,
                start_vertex: source.start_vertex,
                end_vertex: source.end_vertex,
                parameter_forward: source.parameter_forward,
                curve_id: source.curve_id,
                support: source.support.clone(),
            };
            let CurveSupport::BSpline(spline) = &source.support else {
                bail!("edge #{id} source spline");
            };
            let curve = spline.rational_curve().context("positive rational curve")?;
            let mut loci = [a.clone(), b.clone()];
            loci.sort_unstable();
            let Some(BoundedEdge::TorusSection(_, arc)) =
                certify_torus_section(&edge, &curve, &loci, tolerance)
            else {
                bail!("manufacturer edge #{id} lacks whole-locus intersection proof");
            };
            assert!(arc.fit_mm <= tolerance);
            eprintln!(
                "manufacturer torus section #{id}: certified fit {:.9} mm",
                arc.fit_mm
            );
        }
        Ok(())
    }
}
