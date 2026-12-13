//! Canonical physical trim chains on the two separated branches of a
//! regular plane/ring-torus intersection.

use super::{
    Arc, BoundaryChainKey, BoundaryProofContext, BoundedEdge, EdgeGeometry, OrientedSupportKey,
    SupportLocusKey, analytic_support, decode, directed_curve_endpoints, normalize_angular_chains,
    point, support_locus_key,
};
use monstertruck_geometry::{
    analytic_carrier::AnalyticSupport,
    analytic_torus_plane_section::TorusPlaneSection,
    prelude::{InnerSpace, NurbsCurve, Vector4},
};
use std::f64::consts::{PI, TAU};

pub(super) fn chart(loci: &[SupportLocusKey; 2]) -> Option<TorusPlaneSection> {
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
    TorusPlaneSection::new(center, axis, origin, normal, major_radius, minor_radius)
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
            let fit = chart
                .speed_bound()
                .mul_add(delta, coverage.max_deviation_mm);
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
    let bound = b
        .speed_bound()
        .mul_add(delta, a.same_angle_correspondence(b)?);
    bound.is_finite().then_some(bound)
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::{Result, bail};

    #[test]
    fn authored_slot_planes_intersect_both_toroidal_shoulders() -> Result<()> {
        use crate::brep::{self, CurveSupport, SurfaceSupport};
        use anyhow::Context;
        use monstertruck_geometry::prelude::{BoundedCurve, ParametricCurve};
        use monstertruck_io::step::load::{ParsedStepSource, StepModelSpace};
        let input = include_bytes!("../../../validation/fixtures/synthetic_torus_slot.step");
        let exchange = ParsedStepSource::parse(input)?.exchange;
        let entities = &exchange.data[0].entities;
        let solid_id = crate::test_fixtures::authored_solid_id(entities)?;
        let index = crate::step_graph::build_index(entities);
        let faces = brep::solid_face_ids(solid_id, entities, &index).context("authored shell")?;
        assert_eq!(faces.len(), 8);
        let mut edges = Vec::new();
        // Locate four independent physical quarter-meridian intersections
        // using the authored slot planes, not their serialized entity IDs.
        for face in faces {
            let surface = brep::face_surface(face, entities, &index).context("carrier")?;
            let SurfaceSupport::Plane(plane) =
                brep::surface_support(surface, entities, &index, 1e-8, StepModelSpace::AUTHORED)
            else {
                continue;
            };
            if (plane.origin_mm[1].abs() - 0.4).abs() > 1e-9
                || (plane.normal[1].abs() - 1.).abs() > 1e-9
            {
                continue;
            }
            let loops = brep::face_loops(face, entities, &index, StepModelSpace::AUTHORED)
                .context("slot face trim")?;
            for edge in loops.iter().flat_map(|wire| &wire.edges) {
                if matches!(edge.support, CurveSupport::BSpline(_)) {
                    edges.push(edge.edge_id);
                }
            }
        }
        edges.sort_unstable();
        edges.dedup();
        assert_eq!(edges.len(), 4);
        super::super::certify_authored_intersection_edges(
            input,
            solid_id,
            &edges,
            |edge, curve, loci, tolerance| {
                let Some(BoundedEdge::TorusSection(_, arc)) =
                    certify_torus_section(edge, curve, loci, tolerance)
                else {
                    bail!("missing whole-locus torus section proof");
                };
                assert!((arc.sweep - PI / 2.).abs() < 1e-6);
                // Independent direct torus equation, evaluated at source
                // curve parameters. The lower and upper shoulders differ.
                let lower = edge.points_mm.iter().all(|p| p[2] <= 0.25 + 1e-8);
                let (major, minor, height) = if lower {
                    (3.75, 0.25, 0.25)
                } else {
                    (3.65, 0.35, 3.65)
                };
                let (start, end) = curve.range_tuple();
                for i in 0..=64 {
                    let p = curve.evaluate((end - start).mul_add(f64::from(i) / 64., start));
                    assert!((p.y.abs() - 0.4).abs() < 1e-6);
                    assert!(((p.x.hypot(p.y) - major).hypot(p.z - height) - minor).abs() < 1e-6);
                }
                Ok(arc)
            },
        )
    }
}
