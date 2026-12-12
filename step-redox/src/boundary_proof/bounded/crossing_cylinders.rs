//! Boundary signature for regular intersections of two cylinders.
//!
//! Carrier identity, the transverse root sign, and the increasing angular
//! interval define the physical locus. The polynomial curve must be proven
//! close to that locus over its full domain, not just at endpoint samples.

use super::super::CylinderIntersectionBranch;
use super::{
    Arc, BoundaryChainKey, BoundaryProofContext, BoundedEdge, CylinderSectionChart, DIRECTION_Q,
    EdgeGeometry, OrientedSupportKey, POINT_Q_MM, PointKey, SupportLocusKey, analytic_support,
    decode, dequantize_scalar, dequantize_vector, directed_curve_endpoints, ellipse_correspondence,
    normalize_angular_chains, point, positive_angle, stable_radial_direction, support_locus_key,
    vector,
};
use crate::math3::{add, cross, distance, dot, mul, normalize, sub};
use monstertruck_geometry::analytic_curve_incidence::certify_nurbs_curve_on_support;
use monstertruck_geometry::{
    analytic_cylinder_intersection::{
        BoundedSourceIntersection, CylinderCarrier, CylinderIntersectionArc, IntersectionBranch,
    },
    prelude::{NurbsCurve, Vector4},
};
use std::f64::consts::TAU;

/// Chart selection and root are part of the canonical chain identity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(in crate::boundary_proof) struct CylinderIntersectionKey {
    pub primary_is_second: bool,
    pub branch: CylinderIntersectionBranch,
}

#[derive(Clone, Copy)]
struct CylinderChart {
    origin: [f64; 3],
    axis: [f64; 3],
    radius: f64,
    carrier: CylinderCarrier,
}

impl CylinderChart {
    fn new(locus: &SupportLocusKey) -> Option<Self> {
        let SupportLocusKey::Cylinder {
            axis,
            closest_mm,
            radius_mm,
        } = locus
        else {
            return None;
        };
        let origin = decode(*closest_mm)?;
        let axis = normalize(dequantize_vector(*axis, DIRECTION_Q)?, 0.0)?;
        let radius = dequantize_scalar(*radius_mm)?;
        if radius <= POINT_Q_MM {
            return None;
        }
        let carrier = CylinderCarrier::new(point(origin), vector(axis), radius)?;
        Some(Self {
            origin,
            axis,
            radius,
            carrier,
        })
    }

    fn radial(self, p: [f64; 3]) -> [f64; 3] {
        let delta = sub(p, self.origin);
        sub(delta, mul(self.axis, dot(delta, self.axis)))
    }
}

struct IntersectionChart {
    primary: CylinderChart,
    secondary: CylinderChart,
    primary_is_second: bool,
}

impl IntersectionChart {
    fn new(loci: &[SupportLocusKey; 2]) -> Option<Self> {
        let first = CylinderChart::new(&loci[0])?;
        let second = CylinderChart::new(&loci[1])?;
        // A deterministic primary chart is needed across edge subdivision.
        // Smaller radius usually gives a better separated transverse root.
        let primary_is_second = second.radius < first.radius;
        let (primary, secondary) = if primary_is_second {
            (second, first)
        } else {
            (first, second)
        };
        Some(Self {
            primary,
            secondary,
            primary_is_second,
        })
    }

    /// Equal-radius cylinders with intersecting axes factor into two
    /// planar ellipse loci. The axial root sign is not a valid invariant at
    /// their double-root crossings, but the bisector plane is.
    fn miter_center(&self) -> Option<[f64; 3]> {
        if self.primary.radius.to_bits() != self.secondary.radius.to_bits() {
            return None;
        }
        let a = self.primary.axis;
        let b = self.secondary.axis;
        let delta = sub(self.primary.origin, self.secondary.origin);
        let cosine = dot(a, b);
        let normal = cross(a, b);
        let denominator = dot(normal, normal);
        if denominator <= 16.0 * DIRECTION_Q {
            return None;
        }
        let d = dot(a, delta);
        let e = dot(b, delta);
        let first = add(
            self.primary.origin,
            mul(a, cosine.mul_add(e, -d) / denominator),
        );
        let second = add(
            self.secondary.origin,
            mul(b, (-cosine).mul_add(d, e) / denominator),
        );
        (distance(first, second) <= 4.0 * POINT_Q_MM).then_some(first)
    }

    fn miter_section(&self, branch: CylinderIntersectionBranch) -> Option<CylinderSectionChart> {
        let center = self.miter_center()?;
        let sum = match branch {
            CylinderIntersectionBranch::MiterSum => 1.0,
            CylinderIntersectionBranch::MiterDifference => -1.0,
            _ => return None,
        };
        let plane_normal = normalize(add(self.primary.axis, mul(self.secondary.axis, sum)), 0.0)?;
        if dot(plane_normal, self.primary.axis).abs() <= 4.0 * DIRECTION_Q {
            return None;
        }
        Some(CylinderSectionChart {
            origin: self.primary.origin,
            axis: self.primary.axis,
            radius: self.primary.radius,
            plane_origin: center,
            plane_normal,
        })
    }

    fn certify_miter(
        &self,
        edge: &EdgeGeometry,
        curve: &NurbsCurve<Vector4>,
        loci: &[SupportLocusKey; 2],
        tolerance_mm: f64,
    ) -> Option<BoundedEdge> {
        let secondary = analytic_support(&loci[usize::from(!self.primary_is_second)])?;
        certify_nurbs_curve_on_support(curve, secondary, tolerance_mm).deviation_mm()?;
        let mut branches = [
            CylinderIntersectionBranch::MiterSum,
            CylinderIntersectionBranch::MiterDifference,
        ]
        .into_iter()
        .filter_map(|branch| {
            let arc = self
                .miter_section(branch)?
                .certify(edge, curve, tolerance_mm)?;
            Some(BoundedEdge::CylinderIntersection(
                CylinderIntersectionKey {
                    primary_is_second: self.primary_is_second,
                    branch,
                },
                arc,
            ))
        });
        let candidate = branches.next()?;
        branches.next().is_none().then_some(candidate)
    }

    fn registered_arc(
        &self,
        ends: Option<[PointKey; 2]>,
        reference_direction: [f64; 3],
        branch: IntersectionBranch,
        tolerance_mm: f64,
    ) -> Option<CylinderIntersectionArc> {
        let (reference, sweep) = if let Some([start, end]) = ends {
            let start = decode(start)?;
            let end = decode(end)?;
            (
                start,
                positive_angle(
                    self.primary.radial(start),
                    self.primary.radial(end),
                    self.primary.axis,
                ),
            )
        } else {
            (add(self.primary.origin, reference_direction), TAU)
        };
        CylinderIntersectionArc::from_angular_origin(
            self.primary.carrier,
            self.secondary.carrier,
            point(reference),
            sweep,
            branch,
            tolerance_mm,
        )
    }

    fn certify(
        &self,
        edge: &EdgeGeometry,
        curve: &NurbsCurve<Vector4>,
        tolerance_mm: f64,
    ) -> Option<BoundedEdge> {
        // Most exact intersections need only the coarse radial bracket.
        // Refine that numerical bracket when a near-limit source may still
        // fit. This does not change the physical tolerance or branch.
        let mut gap = tolerance_mm / 64.;
        for _ in 0..3 {
            let bound = BoundedSourceIntersection::from_spline(
                self.primary.carrier,
                self.secondary.carrier,
                curve,
                tolerance_mm,
                gap,
            )?;
            if bound.separation_lower > tolerance_mm {
                return None;
            }
            if let Some(certified) = self.certify_registered(edge, curve, &bound, tolerance_mm) {
                return Some(certified);
            }
            gap /= 8.;
        }
        None
    }

    fn certify_registered(
        &self,
        edge: &EdgeGeometry,
        curve: &NurbsCurve<Vector4>,
        bound: &BoundedSourceIntersection,
        tolerance_mm: f64,
    ) -> Option<BoundedEdge> {
        // The bidirectional separation includes the amplification of both
        // carrier deviations by the transverse intersection conditioning.
        // Independent incidence within tolerance_mm alone is not enough near tangency.
        if bound.separation_upper > tolerance_mm {
            return None;
        }
        let mut arc = bound.proposal.arc;
        directed_curve_endpoints(edge, curve, tolerance_mm)?;
        let mut ends = [edge.start, edge.end];
        if (arc.sweep() > 0.0) != edge.parameter_forward {
            ends.reverse();
        }
        let sweep = arc.sweep().abs();
        if (ends[0] == ends[1] && edge.start_vertex != edge.end_vertex)
            || (ends[0] != ends[1] && sweep >= TAU)
        {
            return None;
        }
        if arc.sweep() < 0.0 {
            arc = arc.reversed(tolerance_mm)?;
        }
        let reference = decode(ends[0])?;
        let expected = if ends[0] == ends[1] {
            TAU
        } else {
            positive_angle(
                self.primary.radial(reference),
                self.primary.radial(decode(ends[1])?),
                self.primary.axis,
            )
        };
        // A registered arc must keep its winding, even when the carrier
        // radius is small compared with the permitted physical deviation.
        if (expected - sweep).abs() >= std::f64::consts::PI {
            return None;
        }
        let registered = CylinderIntersectionArc::from_angular_origin(
            self.primary.carrier,
            self.secondary.carrier,
            point(reference),
            expected,
            arc.branch(),
            tolerance_mm,
        )?;
        let fit_mm = bound.separation_upper
            + arc.bound_correspondence(registered, tolerance_mm - bound.separation_upper)?;
        Some(BoundedEdge::CylinderIntersection(
            CylinderIntersectionKey {
                primary_is_second: self.primary_is_second,
                branch: if arc.branch() == IntersectionBranch::Positive {
                    CylinderIntersectionBranch::RegularPositive
                } else {
                    CylinderIntersectionBranch::RegularNegative
                },
            },
            Arc {
                start: ends[0],
                end: ends[1],
                sweep,
                fit_mm,
            },
        ))
    }
}

pub(super) fn certify_crossing_cylinders(
    edge: &EdgeGeometry,
    curve: &NurbsCurve<Vector4>,
    loci: &[SupportLocusKey; 2],
    tolerance_mm: f64,
) -> Option<BoundedEdge> {
    let chart = IntersectionChart::new(loci)?;
    if chart.miter_center().is_some() {
        chart.certify_miter(edge, curve, loci, tolerance_mm)
    } else {
        chart.certify(edge, curve, tolerance_mm)
    }
}

pub(in crate::boundary_proof) fn normalize_intersections(
    supports: &[OrientedSupportKey; 2],
    key: CylinderIntersectionKey,
    arcs: &[Arc],
    cells: &mut BoundaryProofContext,
) -> Result<Vec<BoundaryChainKey>, String> {
    let chart = IntersectionChart::new(&supports.each_ref().map(support_locus_key))
        .ok_or("invalid cylinder intersection chart")?;
    if chart.primary_is_second != key.primary_is_second {
        return Err("inconsistent primary cylinder chart".into());
    }
    normalize_angular_chains(
        arcs,
        cells.tolerance_mm() / chart.primary.radius,
        chart.primary.axis,
        |p| chart.primary.radial(p),
    )?
    .into_iter()
    .map(|chain| {
        cells
            .record_chain_fit(
                BoundaryChainKey::CylinderIntersection {
                    supports: supports.clone(),
                    primary_is_second: key.primary_is_second,
                    branch: key.branch,
                    endpoints_mm: chain.endpoints_mm,
                },
                chain.fit_mm,
            )
            .ok_or_else(|| "invalid intersection fit".into())
    })
    .collect()
}

fn chain_chart(
    key: &BoundaryChainKey,
) -> Option<(
    IntersectionChart,
    Option<[PointKey; 2]>,
    CylinderIntersectionBranch,
)> {
    let BoundaryChainKey::CylinderIntersection {
        supports,
        primary_is_second,
        branch,
        endpoints_mm,
    } = key
    else {
        return None;
    };
    let chart = IntersectionChart::new(&supports.each_ref().map(support_locus_key))?;
    if chart.primary_is_second != *primary_is_second {
        return None;
    }
    Some((chart, *endpoints_mm, *branch))
}

/// Compare complete registered curves, not just the two cylinder parameters.
pub(in crate::boundary_proof) fn intersection_correspondence(
    target: &BoundaryChainKey,
    source: &BoundaryChainKey,
    tolerance_mm: f64,
) -> Option<f64> {
    if target == source {
        return Some(0.0);
    }
    let (a, ea, ba) = chain_chart(target)?;
    let (b, eb, bb) = chain_chart(source)?;
    if ba != bb {
        return None;
    }
    let branch = match ba {
        CylinderIntersectionBranch::MiterSum | CylinderIntersectionBranch::MiterDifference => {
            return ellipse_correspondence(&a.miter_section(ba)?, ea, &b.miter_section(bb)?, eb);
        }
        CylinderIntersectionBranch::RegularPositive => IntersectionBranch::Positive,
        CylinderIntersectionBranch::RegularNegative => IntersectionBranch::Negative,
    };
    let reference = stable_radial_direction(a.primary.axis)?;
    a.registered_arc(ea, reference, branch, tolerance_mm)?
        .bound_correspondence(
            b.registered_arc(eb, reference, branch, tolerance_mm)?,
            tolerance_mm,
        )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boundary_proof::point_key;
    use crate::brep::CurveSupport;
    use anyhow::{Context, Result, bail};
    use monstertruck_geometry::prelude::{InnerSpace, Point3, Vector3};
    use std::f64::consts::PI;

    fn supports() -> [OrientedSupportKey; 2] {
        [
            OrientedSupportKey::Cylinder {
                axis: [10_000_000_000, 0, 0],
                closest_mm: [0; 3],
                radius_mm: 5_000_000,
                radial_outward: true,
            },
            OrientedSupportKey::Cylinder {
                axis: [0, 0, 10_000_000_000],
                closest_mm: [0; 3],
                radius_mm: 2_000_000,
                radial_outward: false,
            },
        ]
    }

    fn certify(
        arc: CylinderIntersectionArc,
        loci: &[SupportLocusKey; 2],
        id: u64,
    ) -> Result<(CylinderIntersectionKey, Arc)> {
        let leader = arc.bounded_leader(1e-9, 8192).context("bounded leader")?;
        let key =
            |point: Point3| point_key([point.x, point.y, point.z]).context("invalid point key");
        let start = arc.evaluate(0.0).context("start")?;
        let end = arc.evaluate(arc.sweep()).context("end")?;
        let e = EdgeGeometry {
            points_mm: [[start.x, start.y, start.z], [end.x, end.y, end.z]],
            start: key(start)?,
            end: key(end)?,
            start_vertex: id,
            end_vertex: id + 1,
            parameter_forward: true,
            curve_id: id,
            support: CurveSupport::Other { entity_id: id },
        };
        let rational = NurbsCurve::from(leader.curve);
        let Some(BoundedEdge::CylinderIntersection(branch, arc)) = certify_crossing_cylinders(
            &e,
            &rational,
            loci,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
        ) else {
            bail!("analytical crossing-cylinder locus was not certified");
        };
        Ok((branch, arc))
    }

    #[test]
    fn manufacturer_intersection_edges_fit_original_physical_precision() -> Result<()> {
        use crate::boundary_proof::oriented_support_key;
        use crate::brep;
        use monstertruck_io::step::load::{ParsedStepSource, units::SourceLengthUnits};

        let input =
            include_bytes!("../../../validation/fixtures/native_split_ring_hollow_cylinder.step");
        let exchange = ParsedStepSource::parse(input)?.exchange;
        let entities = &exchange.data.first().context("DATA section")?.entities;
        let index = crate::step_graph::build_index(entities);
        let units = SourceLengthUnits::new(entities, &index);
        let space = units.model_space(7849)?;
        let tolerance = crate::source_accuracy::recovery_tolerance_for_units(&units, 7849);
        let faces =
            brep::strict_closed_shell_faces(7849, entities, &index).map_err(anyhow::Error::msg)?;
        let mut cells = BoundaryProofContext::new(tolerance, space);
        let mut shared = std::collections::BTreeMap::new();
        for face_id in faces {
            let loops = brep::face_loops(face_id, entities, &index, space).context("face trim")?;
            for edge in loops.into_iter().flat_map(|boundary| boundary.edges) {
                if ![4055, 5470].contains(&edge.edge_id) {
                    continue;
                }
                let support = oriented_support_key(face_id, entities, &index, &mut cells)
                    .context("incident cylinder")?;
                let entries: &mut Vec<_> = shared.entry(edge.edge_id).or_default();
                entries.push((edge, support_locus_key(&support)));
            }
        }
        assert_eq!(shared.len(), 2);
        for (id, uses) in shared {
            let [(source, a), (_, b)] = uses.as_slice() else {
                bail!("edge #{id} needs two incident carriers");
            };
            let edge = EdgeGeometry {
                points_mm: [source.start_mm, source.end_mm],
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
            let Some(BoundedEdge::CylinderIntersection(_, arc)) =
                certify_crossing_cylinders(&edge, &curve, &loci, tolerance)
            else {
                bail!("manufacturer edge #{id} lacks whole-locus intersection proof");
            };
            assert!(arc.fit_mm <= tolerance);
            eprintln!(
                "manufacturer cylinder intersection #{id}: certified fit {:.9} mm",
                arc.fit_mm
            );
            assert!(certify_crossing_cylinders(&edge, &curve, &loci, tolerance * 0.9).is_none());
        }
        Ok(())
    }

    #[test]
    fn partition_and_reversal_preserve_crossing_cylinder_locus() -> Result<()> {
        let supports = supports();
        let loci = supports.each_ref().map(support_locus_key);
        let chart = IntersectionChart::new(&loci).context("chart")?;
        let new_arc = |start, sweep, branch| {
            CylinderIntersectionArc::new(
                chart.primary.carrier,
                chart.secondary.carrier,
                start,
                sweep,
                branch,
                1e-8,
            )
            .context("arc")
        };
        let origin = Point3::new(0.2, 0.0, 0.5);
        let whole = new_arc(origin, PI, IntersectionBranch::Positive)?;
        let mid = whole.evaluate(PI / 2.0).context("mid")?;
        let end = whole.evaluate(PI).context("end")?;
        let half_a = new_arc(origin, PI / 2.0, IntersectionBranch::Positive)?;
        let half_b = new_arc(mid, PI / 2.0, IntersectionBranch::Positive)?;
        let reversed = new_arc(end, -PI, IntersectionBranch::Positive)?;
        let complement = new_arc(origin, -PI, IntersectionBranch::Positive)?;
        let (key, arc) = certify(whole, &loci, 1)?;
        let (key_a, first_half) = certify(half_a, &loci, 2)?;
        let (key_b, second_half) = certify(half_b, &loci, 3)?;
        let (key_r, reverse_arc) = certify(reversed, &loci, 4)?;
        let (key_c, complement_arc) = certify(complement, &loci, 5)?;
        assert_eq!(key, key_a);
        assert_eq!(key, key_b);
        assert_eq!(key, key_r);
        assert_eq!(key, key_c);
        let normalize = |key, arcs: &[_]| {
            normalize_intersections(&supports, key, arcs, &mut BoundaryProofContext::default())
                .map_err(anyhow::Error::msg)
        };
        let expected = normalize(key, &[arc])?;
        assert_eq!(normalize(key, &[second_half, first_half])?, expected);
        assert_eq!(normalize(key, &[reverse_arc])?, expected);
        assert_ne!(normalize(key, &[complement_arc])?, expected);
        assert!(
            normalize_intersections(
                &supports,
                key,
                &[arc, first_half, second_half],
                &mut BoundaryProofContext::default()
            )
            .is_err()
        );
        // Same angular domain, different transverse root.
        let negative = new_arc(
            Point3::new(0.2, 0.0, -0.5),
            PI,
            IntersectionBranch::Negative,
        )?;
        let (negative_key, negative_arc) = certify(negative, &loci, 6)?;
        assert_ne!(key, negative_key);
        assert_ne!(normalize(negative_key, &[negative_arc])?, expected);
        // Endpoints match, but an off-carrier interior must not qualify.
        let mut leader = whole.bounded_leader(1e-9, 8192).context("leader")?.curve;
        let mid_control = leader.control_points().len() / 2;
        *leader.control_point_mut(mid_control) += Vector3::unit_z() * 0.001;
        let deformed_edge = EdgeGeometry {
            points_mm: [
                decode(arc.start).context("start")?,
                decode(arc.end).context("end")?,
            ],
            start: arc.start,
            end: arc.end,
            start_vertex: 1,
            end_vertex: 2,
            parameter_forward: true,
            curve_id: 1,
            support: CurveSupport::Other { entity_id: 1 },
        };
        assert!(
            certify_crossing_cylinders(
                &deformed_edge,
                &NurbsCurve::from(leader),
                &loci,
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_none()
        );
        assert!((end - origin).magnitude() > 0.3);
        Ok(())
    }
}
