//! Compose the displacement of corresponding geometric carriers. The cell
//! comparisons only establish possible identities; they do not give each
//! parameter an independent physical error allowance.
use super::{BoundaryProofContext, CellKey, CellKind, map_support, point_cell, structural_match};
use crate::boundary_proof::{
    BoundaryChainKey, CircleLocusKey, OrientedSupportKey, POINT_Q_MM, PointKey, dequantize_vector,
};
use crate::math3::{cross, dot, norm, normalize, scale, sub};
use std::f64::consts::TAU;

/// Representative of the increasing angular interval, with the uncertainty
/// introduced by the raw carrier witnesses sharing its canonical cells.
struct ArcFrame {
    start: [f64; 3],
    transverse: [f64; 3],
    sweep: f64,
    frame_error: f64,
    sweep_error: f64,
}

fn representative(context: &BoundaryProofContext, key: CellKey) -> Option<([f64; 3], f64)> {
    let (lo, hi) = context.bounds.as_ref()?.get(&key)?;
    let center = std::array::from_fn(|i| lo[i].midpoint(hi[i]));
    let error = norm(std::array::from_fn(|i| {
        (center[i] - lo[i]).abs().max((hi[i] - center[i]).abs())
    }));
    error.is_finite().then_some((center, error))
}

impl ArcFrame {
    fn new(
        context: &BoundaryProofContext,
        locus: &CircleLocusKey,
        ends: [PointKey; 2],
    ) -> Option<Self> {
        let (center, center_error) = representative(context, point_cell(locus.center_mm))?;
        let (axis, axis_error) = representative(
            context,
            CellKey {
                kind: CellKind::Direction,
                components: locus.normal,
            },
        )?;
        let normal = normalize(axis, 0.0)?;
        let axis_error = axis_error + norm(sub(axis, normal));
        let ray = |key| {
            // The independently proven curve has already been registered
            // to these decoded trim endpoints, not its raw spline ends.
            let delta = sub(dequantize_vector(key, POINT_Q_MM)?, center);
            let projected = sub(delta, scale(normal, dot(delta, normal)));
            let length = norm(projected);
            // Difference of orthogonal plane projectors is bounded by
            // twice the difference of the corresponding unit normals.
            let error = (2.0 * norm(delta)).mul_add(axis_error, center_error);
            if !error.is_finite() || length <= error {
                return None;
            }
            Some((normalize(projected, 0.0)?, (error / length).asin()))
        };
        let (start, start_error) = ray(ends[0])?;
        let (end, end_error) = ray(ends[1])?;
        let sweep = dot(normal, cross(start, end))
            .atan2(dot(start, end))
            .rem_euclid(TAU);
        let sweep_error = start_error + end_error;
        // A cell with unresolved winding cannot establish an interval.
        if sweep <= sweep_error || TAU - sweep <= sweep_error {
            return None;
        }
        let start_chord = 2.0 * (0.5 * start_error).sin();
        Some(Self {
            start,
            transverse: cross(normal, start),
            sweep,
            frame_error: start_chord.hypot(axis_error + start_chord),
            sweep_error,
        })
    }

    fn displacement(&self, other: &Self) -> f64 {
        // Correspond at the same normalized angular fraction. The norm
        // of a two-column frame difference is bounded by its Frobenius
        // norm, and unit-circle motion is bounded by angular displacement.
        let frame =
            norm(sub(self.start, other.start)).hypot(norm(sub(self.transverse, other.transverse)));
        let angle = (self.sweep - other.sweep).abs();
        (frame
            + self.frame_error
            + other.frame_error
            + angle
            + self.sweep_error
            + other.sweep_error)
            .min(2.0)
    }
}

pub(super) struct Metric<'a> {
    pub(super) target: &'a BoundaryProofContext,
    pub(super) source: &'a BoundaryProofContext,
    pub(super) tolerance_mm: f64,
}

impl Metric<'_> {
    pub(super) fn fits(&self, a: CellKey, b: CellKey) -> bool {
        if matches!(a.kind, CellKind::Direction | CellKind::Slope) {
            return self.delta(a, b).is_some();
        }
        a.possibly_matches(b, self.tolerance_mm)
            && self
                .delta(a, b)
                .is_some_and(|delta| delta <= self.tolerance_mm)
    }

    fn delta(&self, a: CellKey, b: CellKey) -> Option<f64> {
        if a.kind != b.kind {
            return None;
        }
        let (alo, ahi) = self.target.bounds.as_ref()?.get(&a)?;
        let (blo, bhi) = self.source.bounds.as_ref()?.get(&b)?;
        let spread = std::array::from_fn(|i| (ahi[i] - blo[i]).abs().max((bhi[i] - alo[i]).abs()));
        let value = norm(spread);
        value.is_finite().then_some(value)
    }

    fn scalar_delta(&self, kind: CellKind, a: i64, b: i64) -> Option<f64> {
        self.delta(
            CellKey {
                kind,
                components: [a, 0, 0],
            },
            CellKey {
                kind,
                components: [b, 0, 0],
            },
        )
    }

    fn point_delta(&self, a: [i64; 3], b: [i64; 3]) -> Option<f64> {
        self.delta(point_cell(a), point_cell(b))
    }

    fn axis_delta(&self, a: [i64; 3], b: [i64; 3]) -> Option<f64> {
        self.delta(
            CellKey {
                kind: CellKind::Direction,
                components: a,
            },
            CellKey {
                kind: CellKind::Direction,
                components: b,
            },
        )
    }

    fn magnitude(&self, a: CellKey, b: CellKey) -> Option<f64> {
        let (alo, ahi) = self.target.bounds.as_ref()?.get(&a)?;
        let (blo, bhi) = self.source.bounds.as_ref()?.get(&b)?;
        let bound = norm(std::array::from_fn(|i| {
            alo[i]
                .abs()
                .max(ahi[i].abs())
                .max(blo[i].abs())
                .max(bhi[i].abs())
        }));
        bound.is_finite().then_some(bound)
    }

    fn radius(&self, a: i64, b: i64) -> Option<f64> {
        self.magnitude(
            CellKey {
                kind: CellKind::Radius,
                components: [a, 0, 0],
            },
            CellKey {
                kind: CellKind::Radius,
                components: [b, 0, 0],
            },
        )
    }

    fn extent(&self) -> f64 {
        // Every bounded axial or planar extremum occurs on a trim. The
        // witness hull covers the authored line, circle and spline trims,
        // not just their vertices.
        self.target.trim_radius_mm.max(self.source.trim_radius_mm) + self.tolerance_mm
    }

    fn support_displacement(&self, a: &OrientedSupportKey, b: &OrientedSupportKey) -> Option<f64> {
        use OrientedSupportKey as Support;
        match (a, b) {
            (
                Support::Plane {
                    normal: na,
                    offset_mm: da,
                    ..
                },
                Support::Plane {
                    normal: nb,
                    offset_mm: db,
                    ..
                },
            ) => Some(self.extent().mul_add(
                self.axis_delta(*na, *nb)?,
                self.scalar_delta(CellKind::Offset, *da, *db)?,
            )),
            (
                Support::Sphere {
                    center_mm: ca,
                    radius_mm: ra,
                    ..
                },
                Support::Sphere {
                    center_mm: cb,
                    radius_mm: rb,
                    ..
                },
            ) => Some(self.point_delta(*ca, *cb)? + self.scalar_delta(CellKind::Radius, *ra, *rb)?),
            (Support::Cylinder { .. }, Support::Cylinder { .. })
            | (Support::Cone { .. }, Support::Cone { .. })
            | (Support::Torus { .. }, Support::Torus { .. }) => {
                self.radial_support_displacement(a, b)
            }
            (Support::SplineStrip { strip: a, .. }, Support::SplineStrip { strip: b, .. }) => {
                self.strip_displacement(a, b)
            }
            (
                Support::ScrewStrip {
                    strip: a,
                    outward_positive: af,
                },
                Support::ScrewStrip {
                    strip: b,
                    outward_positive: bf,
                },
            ) => a.displacement_mm(b, *af, *bf),
            _ => None,
        }
    }

    fn radial_support_displacement(
        &self,
        a: &OrientedSupportKey,
        b: &OrientedSupportKey,
    ) -> Option<f64> {
        use OrientedSupportKey as Support;
        match (a, b) {
            (
                Support::Cylinder {
                    closest_mm: ca,
                    axis: aa,
                    radius_mm: ra,
                    ..
                },
                Support::Cylinder {
                    closest_mm: cb,
                    axis: ab,
                    radius_mm: rb,
                    ..
                },
            ) => {
                let height = self.extent();
                Some(height.hypot(self.radius(*ra, *rb)?).mul_add(
                    self.axis_delta(*aa, *ab)?,
                    self.point_delta(*ca, *cb)? + self.scalar_delta(CellKind::Radius, *ra, *rb)?,
                ))
            }
            (
                Support::Cone {
                    apex_mm: ca,
                    axis: aa,
                    slope: sa,
                    ..
                },
                Support::Cone {
                    apex_mm: cb,
                    axis: ab,
                    slope: sb,
                    ..
                },
            ) => {
                let slope = self.magnitude(
                    CellKey {
                        kind: CellKind::Slope,
                        components: [*sa, 0, 0],
                    },
                    CellKey {
                        kind: CellKind::Slope,
                        components: [*sb, 0, 0],
                    },
                )?;
                let height = self.extent() + self.magnitude(point_cell(*ca), point_cell(*cb))?;
                Some(height.hypot(height * slope).mul_add(
                    self.axis_delta(*aa, *ab)?,
                    height.mul_add(
                        self.scalar_delta(CellKind::Slope, *sa, *sb)?,
                        self.point_delta(*ca, *cb)?,
                    ),
                ))
            }
            (
                Support::Torus {
                    center_mm: ca,
                    axis: aa,
                    major_radius_mm: ma,
                    minor_radius_mm: ra,
                    ..
                },
                Support::Torus {
                    center_mm: cb,
                    axis: ab,
                    major_radius_mm: mb,
                    minor_radius_mm: rb,
                    ..
                },
            ) => Some((self.radius(*ma, *mb)? + self.radius(*ra, *rb)?).mul_add(
                self.axis_delta(*aa, *ab)?,
                self.point_delta(*ca, *cb)?
                    + self.scalar_delta(CellKind::Radius, *ma, *mb)?
                    + self.scalar_delta(CellKind::Radius, *ra, *rb)?,
            )),
            _ => None,
        }
    }

    fn strip_displacement(
        &self,
        a: &crate::boundary_proof::spline_strip::SplineStripKey,
        b: &crate::boundary_proof::spline_strip::SplineStripKey,
    ) -> Option<f64> {
        // With identical normalized rational basis weights, the
        // corresponding surface is a convex combination of the
        // pole displacements. Keep their largest actual distance.
        let mut first = Vec::new();
        let mut second = Vec::new();
        a.clone().map_points(|point| first.push(*point));
        b.clone().map_points(|point| second.push(*point));
        if first.len() != second.len() {
            return None;
        }
        first
            .into_iter()
            .zip(second)
            .try_fold(0.0_f64, |bound, (a, b)| {
                Some(bound.max(self.point_delta(a, b)?))
            })
    }

    pub(super) fn support_matches(&self, a: &OrientedSupportKey, b: &OrientedSupportKey) -> bool {
        (matches!(
            (a, b),
            (
                OrientedSupportKey::ScrewStrip { .. },
                OrientedSupportKey::ScrewStrip { .. }
            )
        ) || structural_match(a, b, map_support, &|x, y| self.fits(x, y)))
            && self
                .support_displacement(a, b)
                .zip(
                    self.target
                        .support_fit_mm
                        .get(a)
                        .zip(self.source.support_fit_mm.get(b)),
                )
                .is_some_and(|(error, (first, second))| error + first + second <= self.tolerance_mm)
    }

    fn circle_displacement(
        &self,
        a: &CircleLocusKey,
        b: &CircleLocusKey,
        ends_a: Option<[PointKey; 2]>,
        ends_b: Option<[PointKey; 2]>,
    ) -> Option<f64> {
        let radius = self.radius(a.radius_mm, b.radius_mm)?;
        let angular = match (ends_a, ends_b) {
            (None, None) => self.axis_delta(a.normal, b.normal)?,
            (Some(first), Some(second)) => ArcFrame::new(self.target, a, first)?
                .displacement(&ArcFrame::new(self.source, b, second)?),
            _ => return None,
        };
        Some(
            radius.mul_add(
                angular,
                self.point_delta(a.center_mm, b.center_mm)?
                    + self.scalar_delta(CellKind::Radius, a.radius_mm, b.radius_mm)?,
            ) + self.target.circle_fit_mm.get(a)?
                + self.source.circle_fit_mm.get(b)?,
        )
    }

    fn intersection_matches(&self, a: &BoundaryChainKey, b: &BoundaryChainKey) -> bool {
        let Some((first, second)) = self
            .target
            .chain_fit_mm
            .get(a)
            .zip(self.source.chain_fit_mm.get(b))
        else {
            return false;
        };
        let remaining = self.tolerance_mm - first - second;
        if remaining < 0.0 {
            return false;
        }
        let distance = match a {
            BoundaryChainKey::CylinderSection { .. } => {
                crate::boundary_proof::bounded::section_correspondence(a, b)
            }
            BoundaryChainKey::CylinderIntersection { .. } => {
                crate::boundary_proof::bounded::intersection_correspondence(a, b, remaining)
            }
            BoundaryChainKey::TorusSection { .. } => {
                crate::boundary_proof::bounded::torus_section_correspondence(a, b)
            }
            _ => None,
        };
        distance.is_some_and(|error| error <= remaining)
    }

    fn spline_matches(&self, a: &BoundaryChainKey, b: &BoundaryChainKey) -> bool {
        let (
            BoundaryChainKey::Spline { curve: first, .. },
            BoundaryChainKey::Spline { curve: second, .. },
        ) = (a, b)
        else {
            return false;
        };
        first
            .displacement_mm(second)
            .zip(
                self.target
                    .chain_fit_mm
                    .get(a)
                    .zip(self.source.chain_fit_mm.get(b)),
            )
            .is_some_and(|(error, (first, second))| error + first + second <= self.tolerance_mm)
    }

    pub(super) fn chain_matches(
        &self,
        a: &BoundaryChainKey,
        b: &BoundaryChainKey,
        reverse: bool,
    ) -> bool {
        match (a, b) {
            (
                BoundaryChainKey::Open {
                    endpoints_mm: a, ..
                },
                BoundaryChainKey::Open {
                    endpoints_mm: b, ..
                },
            ) => {
                let mut ordered = *b;
                if reverse {
                    ordered.reverse();
                }
                let bound = || {
                    let endpoint_distance = |x, y| {
                        Some(norm(sub(
                            dequantize_vector(x, POINT_Q_MM)?,
                            dequantize_vector(y, POINT_Q_MM)?,
                        )))
                    };
                    Some(
                        endpoint_distance(a[0], ordered[0])?
                            .max(endpoint_distance(a[1], ordered[1])?)
                            + self.target.line_fit(*a)?
                            + self.source.line_fit(*b)?,
                    )
                };
                bound().is_some_and(|error| error <= self.tolerance_mm)
            }
            (
                BoundaryChainKey::Circular {
                    locus: a,
                    endpoints_mm: ends_a,
                    ..
                },
                BoundaryChainKey::Circular {
                    locus: b,
                    endpoints_mm: ends_b,
                    ..
                },
            ) => self
                .circle_displacement(a, b, *ends_a, *ends_b)
                .is_some_and(|error| error <= self.tolerance_mm),
            (
                BoundaryChainKey::CylinderSection { .. },
                BoundaryChainKey::CylinderSection { .. },
            )
            | (
                BoundaryChainKey::CylinderIntersection { .. },
                BoundaryChainKey::CylinderIntersection { .. },
            )
            | (BoundaryChainKey::TorusSection { .. }, BoundaryChainKey::TorusSection { .. }) => {
                self.intersection_matches(a, b)
            }
            (BoundaryChainKey::Spline { .. }, BoundaryChainKey::Spline { .. }) => {
                self.spline_matches(a, b)
            }
            (
                BoundaryChainKey::ScrewTrim { curve: first, .. },
                BoundaryChainKey::ScrewTrim { curve: second, .. },
            ) => {
                let Some((&af, &bf)) = self
                    .target
                    .chain_fit_mm
                    .get(a)
                    .zip(self.source.chain_fit_mm.get(b))
                else {
                    return false;
                };
                let budget = self.tolerance_mm - af - bf;
                budget > 0.
                    && first
                        .displacement_mm(second, reverse, budget)
                        .is_some_and(|fit| fit <= budget)
            }
            _ => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boundary_proof::SCALAR_Q_MM;

    #[test]
    fn circle_fit_and_complementary_arc_use_one_budget() -> anyhow::Result<()> {
        let tolerance = 0.01;
        let circle = |x: f64, fit: f64| {
            let mut cells = BoundaryProofContext::tracked(
                tolerance,
                monstertruck_io::step::load::StepModelSpace::AUTHORED,
            );
            let locus = CircleLocusKey {
                center_mm: cells.point([x, 0.0, 0.0])?,
                normal: cells.direction([0.0, 0.0, 1.0])?.1,
                radius_mm: cells.scalar(CellKind::Radius, 1.0)?,
            };
            cells.record_circle_fit(&locus, fit)?;
            let ends = [
                cells.point([x + 1.0, 0.0, 0.0])?,
                cells.point([x + 0.999_998, 0.002, 0.0])?,
            ];
            Some((cells, locus, ends))
        };
        let (a, first, ends_a) =
            circle(0.0, 0.003).ok_or_else(|| anyhow::anyhow!("first circle"))?;
        let (b, second, _) =
            circle(0.006, 0.003).ok_or_else(|| anyhow::anyhow!("second circle"))?;
        let metric = Metric {
            target: &a,
            source: &b,
            tolerance_mm: tolerance,
        };
        assert!(
            metric
                .circle_displacement(&first, &second, None, None)
                .is_some_and(|d| d > tolerance)
        );
        let (b, second, ends_b) =
            circle(0.002, 0.003).ok_or_else(|| anyhow::anyhow!("third circle"))?;
        let metric = Metric {
            target: &a,
            source: &b,
            tolerance_mm: tolerance,
        };
        assert!(
            metric
                .circle_displacement(&first, &second, Some(ends_a), Some(ends_b))
                .is_some_and(|d| d <= tolerance)
        );
        assert!(
            metric
                .circle_displacement(&first, &second, Some(ends_a), Some([ends_b[1], ends_b[0]]))
                .is_some_and(|d| d > tolerance)
        );
        Ok(())
    }

    #[test]
    fn center_and_radius_must_share_one_distance_budget() -> anyhow::Result<()> {
        let tolerance = 0.01;
        let sphere = |x: f64, radius: f64| {
            let mut cells = BoundaryProofContext::tracked(
                tolerance,
                monstertruck_io::step::load::StepModelSpace::AUTHORED,
            );
            let carrier = OrientedSupportKey::Sphere {
                center_mm: cells.point([x, 0.0, 0.0])?,
                radius_mm: cells.scalar(CellKind::Radius, radius)?,
                radial_outward: true,
            };
            cells.support_with_fit(carrier.clone(), 0.0)?;
            Some((cells, carrier))
        };
        let (a, first) = sphere(0.0, 1.0).ok_or_else(|| anyhow::anyhow!("first sphere"))?;
        let (b, second) = sphere(0.006, 1.006).ok_or_else(|| anyhow::anyhow!("second sphere"))?;
        let metric = Metric {
            target: &a,
            source: &b,
            tolerance_mm: tolerance,
        };
        assert!(!metric.support_matches(&first, &second));
        let (b, second) = sphere(0.006, 1.003).ok_or_else(|| anyhow::anyhow!("third sphere"))?;
        let metric = Metric {
            target: &a,
            source: &b,
            tolerance_mm: tolerance,
        };
        assert!(metric.support_matches(&first, &second));
        assert!(
            metric
                .support_displacement(&first, &second)
                .is_some_and(|bound| (bound - 0.009).abs() < SCALAR_Q_MM)
        );
        Ok(())
    }
}
