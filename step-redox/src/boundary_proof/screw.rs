//! Finite screw carrier and trim witnesses for the ordinary complete
//! oriented boundary graph. The local certificate establishes both the
//! physical strip domains and every source screw trim; other carriers
//! and edges still use the ordinary analytic proof.

use super::{BoundaryChainKey, BoundaryProofContext, OrientedSupportKey};
use crate::cad_recovery::{CertifiedScrewChain, CertifiedScrewStrip, certified_screw_boundaries};
use monstertruck_geometry::prelude::*;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap};
use step_p21::ast::EntityInstance;

/// Exact generated rational curve and finite parameter interval.
///
/// IEEE coefficient bits are retained rather than quantizing rational weights.
/// Geometric comparison uses a continuous ordered Bernstein certificate,
/// not equality of these representation keys.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct ScrewTrimKey {
    knots: Vec<u64>,
    poles: Vec<[u64; 4]>,
    range: [u64; 2],
    forward: bool,
}

impl ScrewTrimKey {
    fn new(curve: &NurbsCurve<Vector4>, range: [f64; 2], forward: bool) -> Option<Self> {
        let knots = curve.knot_vector().iter().map(|x| x.to_bits()).collect();
        let poles = curve
            .control_points()
            .iter()
            .map(|p| {
                let values = [p.x, p.y, p.z, p.w];
                (p.w > 0. && values.iter().all(|v| v.is_finite())).then(|| values.map(f64::to_bits))
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Self {
            knots,
            poles,
            range: range.map(f64::to_bits),
            forward,
        })
    }

    fn curve(&self) -> Option<NurbsCurve<Vector4>> {
        Some(NurbsCurve::new(
            BsplineCurve::new(
                KnotVector::try_from(
                    self.knots
                        .iter()
                        .copied()
                        .map(f64::from_bits)
                        .collect::<Vec<_>>(),
                )
                .ok()?,
                self.poles
                    .iter()
                    .map(|p| Vector4::from(p.map(f64::from_bits)))
                    .collect(),
            )
            .ok()?,
        ))
    }

    pub(super) fn displacement_mm(
        &self,
        other: &Self,
        reverse: bool,
        tolerance: f64,
    ) -> Option<f64> {
        super::spline_strip::certified_rational_curve_pair(
            &self.curve()?,
            self.range.map(f64::from_bits),
            self.forward,
            &other.curve()?,
            other.range.map(f64::from_bits),
            other.forward != reverse,
            tolerance,
        )
    }
}

/// The two complete control rows of a finite rational screw surface.
///
/// Corresponding spans share the same rational motion basis; comparison
/// tries both profile orderings and motion directions, including their
/// exact effect on the material-side orientation.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct ScrewStripKey {
    rows: [Vec<[u64; 4]>; 2],
}

impl ScrewStripKey {
    fn new(strip: &CertifiedScrewStrip) -> Option<Self> {
        let row = |curve: &NurbsCurve<Vector4>| {
            curve
                .control_points()
                .iter()
                .map(|p| {
                    let values = [p.x, p.y, p.z, p.w];
                    (p.w > 0. && values.iter().all(|v| v.is_finite()))
                        .then(|| values.map(f64::to_bits))
                })
                .collect::<Option<Vec<_>>>()
        };
        let rows = [row(&strip.rows[0])?, row(&strip.rows[1])?];
        (rows[0].len() == rows[1].len() && rows[0].len() >= 3 && rows[0].len() % 2 == 1)
            .then_some(Self { rows })
    }

    /// Positive rational weights and the shared tensor basis bound the
    /// entire surface correspondence by the largest pole displacement
    /// plus the perturbation of normalized rational weights. Compare
    /// Bernstein span by span (same span count, arbitrary knot duration).
    pub(super) fn displacement_mm(
        &self,
        other: &Self,
        first_forward: bool,
        second_forward: bool,
    ) -> Option<f64> {
        let pole_count = self.rows[0].len();
        if self
            .rows
            .iter()
            .chain(&other.rows)
            .any(|row| row.len() != pole_count)
        {
            return None;
        }
        let mut best = f64::INFINITY;
        for swap in [false, true] {
            for reverse in [false, true] {
                if first_forward != (second_forward ^ swap ^ reverse) {
                    continue;
                }
                let mut pole_error = 0.0_f64;
                let mut extent = 0.0_f64;
                let mut lo = f64::INFINITY;
                let mut hi = 0.0_f64;
                for (i, row) in self.rows.iter().enumerate() {
                    let other_row = &other.rows[if swap { 1 - i } else { i }];
                    for (j, pole) in row.iter().enumerate() {
                        let first_pole = Vector4::from(pole.map(f64::from_bits));
                        let second_pole = Vector4::from(
                            other_row[if reverse { pole_count - 1 - j } else { j }]
                                .map(f64::from_bits),
                        );
                        if first_pole.w <= 0. || second_pole.w <= 0. {
                            return None;
                        }
                        let first_position =
                            first_pole.fixed_rows::<3>(0).into_owned() / first_pole.w;
                        let second_position =
                            second_pole.fixed_rows::<3>(0).into_owned() / second_pole.w;
                        pole_error = pole_error.max((first_position - second_position).norm());
                        extent = extent
                            .max(first_position.norm())
                            .max(second_position.norm());
                        let ratio = second_pole.w / first_pole.w;
                        lo = lo.min(ratio);
                        hi = hi.max(ratio);
                    }
                }
                // For common nonnegative basis B, renormalizing weights
                // changes the expectation of the projected control points
                // by no more than diameter*(max ratio-min ratio)/min ratio.
                if lo > 0. && hi.is_finite() {
                    let bound = (4096. * f64::EPSILON)
                        .mul_add(extent.max(1.), pole_error + 2. * extent * (hi - lo) / lo);
                    best = best.min(bound);
                }
            }
        }
        best.is_finite().then_some(best)
    }
}

pub(super) struct Chain {
    pub key: ScrewTrimKey,
    pub endpoints_mm: [super::PointKey; 2],
    pub residual_mm: f64,
    pub edge_count: usize,
}

#[derive(Default)]
pub(super) struct Boundary {
    pub faces: BTreeMap<u64, OrientedSupportKey>,
    pub chains: Vec<Chain>,
    pub edge_chains: BTreeMap<u64, usize>,
}

impl Boundary {
    fn insert_strip(
        &mut self,
        strip: &CertifiedScrewStrip,
        cells: &mut BoundaryProofContext,
    ) -> Option<()> {
        let key = OrientedSupportKey::ScrewStrip {
            strip: Box::new(ScrewStripKey::new(strip)?),
            outward_positive: strip.forward,
        };
        let key = cells.support_with_fit(key, strip.residual_mm)?;
        self.faces
            .insert(strip.face_id, key)
            .is_none()
            .then_some(())
    }

    fn insert_chain(
        &mut self,
        chain: &CertifiedScrewChain,
        cells: &mut BoundaryProofContext,
    ) -> Option<()> {
        let mut endpoints_mm = chain.endpoints_mm.map(|p| cells.point(p));
        let [Some(a), Some(b)] = endpoints_mm else {
            return None;
        };
        if a == b || chain.edge_ids.is_empty() {
            return None;
        }
        let forward = a < b;
        if !forward {
            endpoints_mm.reverse();
        }
        let [Some(a), Some(b)] = endpoints_mm else {
            return None;
        };
        let key = ScrewTrimKey::new(&chain.curve, chain.range, forward)?;
        let index = self.chains.len();
        for edge in &chain.edge_ids {
            if self.edge_chains.insert(*edge, index).is_some() {
                return None;
            }
        }
        self.chains.push(Chain {
            key,
            endpoints_mm: [a, b],
            residual_mm: chain.residual_mm,
            edge_count: chain.edge_ids.len(),
        });
        Some(())
    }

    pub fn collect(
        solid_id: u64,
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
        cells: &mut BoundaryProofContext,
    ) -> Option<Self> {
        let mut result = Self::default();
        for boundary in certified_screw_boundaries(
            solid_id,
            entities,
            index,
            cells.space(),
            cells.tolerance_mm(),
        ) {
            for strip in &boundary.strips {
                result.insert_strip(strip, cells)?;
            }
            for chain in &boundary.chains {
                result.insert_chain(chain, cells)?;
            }
        }
        Some(result)
    }

    /// The physical boundary graph independently checks all coedge uses.
    /// Each certified curve must cover exactly its complete source edge
    /// chain with one and the same incident support pair.
    pub fn emit(
        &self,
        observed: &[Vec<[OrientedSupportKey; 2]>],
        cells: &mut BoundaryProofContext,
    ) -> Option<Vec<BoundaryChainKey>> {
        if observed.len() != self.chains.len() {
            return None;
        }
        self.chains
            .iter()
            .zip(observed)
            .map(|(chain, uses)| {
                let supports = uses.first()?.clone();
                if uses.len() != chain.edge_count
                    || uses.iter().any(|pair| pair != &supports)
                    || !supports
                        .iter()
                        .any(|key| matches!(key, OrientedSupportKey::ScrewStrip { .. }))
                {
                    return None;
                }
                cells.record_chain_fit(
                    BoundaryChainKey::ScrewTrim {
                        supports,
                        endpoints_mm: chain.endpoints_mm,
                        curve: Box::new(chain.key.clone()),
                    },
                    chain.residual_mm,
                )
            })
            .collect()
    }
}
