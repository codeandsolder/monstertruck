//! Compose the displacement of corresponding geometric carriers. The cell
//! comparisons only establish possible identities; they do not give each
//! parameter an independent physical error allowance.
use super::{BoundaryProofContext, CellKey, CellKind, map_support, point_cell, structural_match};
use crate::boundary_proof::{BoundaryChainKey, CircleLocusKey, OrientedSupportKey};
use crate::math3::norm;

pub(super) struct Metric<'a> {
    pub(super) target: &'a BoundaryProofContext,
    pub(super) source: &'a BoundaryProofContext,
    pub(super) tolerance_mm: f64,
}

impl Metric<'_> {
    pub(super) fn fits(&self, a: CellKey, b: CellKey) -> bool {
        a.possibly_matches(b, self.tolerance_mm)
            && self.delta(a, b).is_some_and(|delta| {
                delta
                    <= a.kind.comparison_limit(self.tolerance_mm)
                        * if a.kind == CellKind::Direction {
                            3.0_f64.sqrt()
                        } else {
                            1.0
                        }
            })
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
            ) => Some(
                self.scalar_delta(CellKind::Offset, *da, *db)?
                    + self.extent() * self.axis_delta(*na, *nb)?,
            ),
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
                Some(
                    self.point_delta(*ca, *cb)?
                        + self.scalar_delta(CellKind::Radius, *ra, *rb)?
                        + height.hypot(self.radius(*ra, *rb)?) * self.axis_delta(*aa, *ab)?,
                )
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
                Some(
                    self.point_delta(*ca, *cb)?
                        + height * self.scalar_delta(CellKind::Slope, *sa, *sb)?
                        + height.hypot(height * slope) * self.axis_delta(*aa, *ab)?,
                )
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
            ) => Some(
                self.point_delta(*ca, *cb)?
                    + self.scalar_delta(CellKind::Radius, *ma, *mb)?
                    + self.scalar_delta(CellKind::Radius, *ra, *rb)?
                    + (self.radius(*ma, *mb)? + self.radius(*ra, *rb)?)
                        * self.axis_delta(*aa, *ab)?,
            ),
            (Support::SplineStrip { .. }, Support::SplineStrip { .. }) => {
                // With identical normalized rational basis weights, the
                // corresponding surface is a convex combination of the
                // pole displacements. The existing typed point checks
                // bound every pole by the same budget.
                Some(0.0)
            }
            _ => None,
        }
    }

    pub(super) fn support_matches(&self, a: &OrientedSupportKey, b: &OrientedSupportKey) -> bool {
        structural_match(a, b, map_support, &|x, y| self.fits(x, y))
            && self
                .support_displacement(a, b)
                .is_some_and(|error| error <= self.tolerance_mm)
    }

    fn circle_displacement(&self, a: &CircleLocusKey, b: &CircleLocusKey) -> Option<f64> {
        Some(
            self.point_delta(a.center_mm, b.center_mm)?
                + self.scalar_delta(CellKind::Radius, a.radius_mm, b.radius_mm)?
                + self.radius(a.radius_mm, b.radius_mm)? * self.axis_delta(a.normal, b.normal)?,
        )
    }

    pub(super) fn chain_matches(&self, a: &BoundaryChainKey, b: &BoundaryChainKey) -> bool {
        // This is a carrier bound, not a proof of trim correspondence:
        // the complete directed endpoint and chain incidence checks remain
        // mandatory in the caller.
        match (a, b) {
            (
                BoundaryChainKey::Circular { locus: a, .. },
                BoundaryChainKey::Circular { locus: b, .. },
            ) => self
                .circle_displacement(a, b)
                .is_some_and(|error| error <= self.tolerance_mm),
            _ => true,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boundary_proof::SCALAR_Q_MM;

    #[test]
    fn center_and_radius_must_share_one_distance_budget() -> anyhow::Result<()> {
        let tolerance = 0.01;
        let sphere = |x: f64, radius: f64| {
            let mut cells = BoundaryProofContext::tracked(tolerance);
            let carrier = OrientedSupportKey::Sphere {
                center_mm: cells.point([x, 0.0, 0.0])?,
                radius_mm: cells.scalar(CellKind::Radius, radius)?,
                radial_outward: true,
            };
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
