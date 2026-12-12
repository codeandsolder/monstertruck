//! Canonical cells are a representation, not geometric discontinuities.
//! Only independently certified signatures may be compared here. A cell
//! crossing requires unrounded witnesses within the physical recovery
//! budget and a complete incidence-preserving bijection. Local geometric
//! ambiguity is resolved by the complete oriented boundary graph.
use super::{
    AnalyticBoundarySignature, BoundaryChainKey, DIRECTION_Q, OrientedSupportKey, POINT_Q_MM,
    PointKey, SCALAR_Q_MM, canonical_boundary_direction, point_key, quantize,
};
use monstertruck_io::step::load::StepModelSpace;
use num_traits::ToPrimitive;
use std::collections::{BTreeMap, BTreeSet};

mod matching;
mod metric;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum CellKind {
    Point,
    Direction,
    Offset,
    Radius,
    Slope,
}

impl CellKind {
    const fn comparison_limit(self, tolerance_mm: f64) -> f64 {
        match self {
            Self::Point | Self::Offset | Self::Radius => tolerance_mm,
            Self::Direction | Self::Slope => DIRECTION_Q,
        }
    }

    const fn quantum(self) -> f64 {
        match self {
            Self::Point => POINT_Q_MM,
            Self::Direction | Self::Slope => DIRECTION_Q,
            Self::Offset | Self::Radius => SCALAR_Q_MM,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct CellKey {
    kind: CellKind,
    components: [i64; 3],
}

impl CellKey {
    fn possibly_matches(self, other: Self, tolerance_mm: f64) -> bool {
        self.kind == other.kind
            && self.components.iter().zip(other.components).all(|(a, b)| {
                a.abs_diff(b).to_f64().is_some_and(|delta| {
                    delta <= self.kind.comparison_limit(tolerance_mm) / self.kind.quantum() + 1.0
                })
            })
    }
}

type RawBounds = ([f64; 3], [f64; 3]);
type BoundsByCell = BTreeMap<CellKey, RawBounds>;

/// Track the actual values used to construct cells, not their decoded centres.
/// Ordinary equal-signature proofs do not allocate this map; it is collected
/// only when a complete geometric correspondence could be relevant.
#[derive(Debug)]
pub(super) struct BoundaryProofContext {
    bounds: Option<BoundsByCell>,
    tolerance_mm: f64,
    space: StepModelSpace,
    trim_radius_mm: f64,
    support_fit_mm: BTreeMap<OrientedSupportKey, f64>,
    circle_fit_mm: BTreeMap<super::CircleLocusKey, f64>,
    line_fit_mm: BTreeMap<[PointKey; 2], f64>,
    chain_fit_mm: BTreeMap<BoundaryChainKey, f64>,
    pub(super) face_groups: Option<BTreeMap<OrientedSupportKey, Vec<u64>>>,
}

impl BoundaryProofContext {
    pub(super) const fn new(tolerance_mm: f64, space: StepModelSpace) -> Self {
        Self {
            bounds: None,
            tolerance_mm,
            space,
            trim_radius_mm: 0.0,
            support_fit_mm: BTreeMap::new(),
            circle_fit_mm: BTreeMap::new(),
            line_fit_mm: BTreeMap::new(),
            chain_fit_mm: BTreeMap::new(),
            face_groups: None,
        }
    }

    pub(super) const fn tracked(tolerance_mm: f64, space: StepModelSpace) -> Self {
        Self {
            bounds: Some(BTreeMap::new()),
            tolerance_mm,
            space,
            trim_radius_mm: 0.0,
            support_fit_mm: BTreeMap::new(),
            circle_fit_mm: BTreeMap::new(),
            line_fit_mm: BTreeMap::new(),
            chain_fit_mm: BTreeMap::new(),
            face_groups: None,
        }
    }

    pub(super) const fn tolerance_mm(&self) -> f64 { self.tolerance_mm }

    pub(super) const fn space(&self) -> StepModelSpace { self.space }

    pub(super) const fn enabled(&self) -> bool { self.bounds.is_some() }

    fn record(&mut self, kind: CellKind, components: [i64; 3], raw: [f64; 3]) {
        if let Some(bounds) = &mut self.bounds {
            let (lo, hi) = bounds
                .entry(CellKey { kind, components })
                .or_insert((raw, raw));
            for i in 0..3 {
                lo[i] = lo[i].min(raw[i]);
                hi[i] = hi[i].max(raw[i]);
            }
        }
    }

    pub(super) fn record_point(&mut self, key: PointKey, point: [f64; 3]) {
        self.trim_radius_mm = self.trim_radius_mm.max(crate::math3::norm(point));
        self.record(CellKind::Point, key, point);
    }

    pub(super) fn point(&mut self, point: [f64; 3]) -> Option<PointKey> {
        let key = point_key(point)?;
        self.record_point(key, point);
        Some(key)
    }

    pub(super) fn record_direction(&mut self, key: [i64; 3], direction: [f64; 3]) {
        self.record(CellKind::Direction, key, direction);
    }

    pub(super) fn direction(&mut self, raw: [f64; 3]) -> Option<([f64; 3], [i64; 3])> {
        let (direction, key) = canonical_boundary_direction(raw)?;
        self.record_direction(key, direction);
        Some((direction, key))
    }

    pub(super) fn scalar(&mut self, kind: CellKind, value: f64) -> Option<i64> {
        let key = quantize(value, kind.quantum())?;
        self.record(kind, [key, 0, 0], [value, 0., 0.]);
        Some(key)
    }

    pub(super) fn support_with_fit(
        &mut self,
        key: OrientedSupportKey,
        bound_mm: f64,
    ) -> Option<OrientedSupportKey> {
        if !bound_mm.is_finite() || bound_mm < 0.0 || bound_mm > self.tolerance_mm {
            return None;
        }
        if self.enabled() {
            self.support_fit_mm
                .entry(key.clone())
                .and_modify(|previous| *previous = previous.max(bound_mm))
                .or_insert(bound_mm);
        }
        Some(key)
    }

    pub(super) fn record_line_fit(
        &mut self,
        mut endpoints: [PointKey; 2],
        bound_mm: f64,
    ) -> Option<()> {
        if !bound_mm.is_finite() || bound_mm < 0.0 || bound_mm > self.tolerance_mm {
            return None;
        }
        endpoints.sort_unstable();
        self.line_fit_mm
            .entry(endpoints)
            .and_modify(|previous| *previous = previous.max(bound_mm))
            .or_insert(bound_mm);
        Some(())
    }

    pub(super) fn line_fit(&self, mut endpoints: [PointKey; 2]) -> Option<f64> {
        endpoints.sort_unstable();
        self.line_fit_mm.get(&endpoints).copied()
    }

    pub(super) fn record_chain_fit(
        &mut self,
        chain: BoundaryChainKey,
        fit_mm: f64,
    ) -> Option<BoundaryChainKey> {
        if !fit_mm.is_finite() || fit_mm < 0.0 || fit_mm > self.tolerance_mm {
            return None;
        }
        if self.enabled() {
            self.chain_fit_mm
                .entry(chain.clone())
                .and_modify(|previous| *previous = previous.max(fit_mm))
                .or_insert(fit_mm);
        }
        Some(chain)
    }

    pub(super) fn record_circle_fit(
        &mut self,
        key: &super::CircleLocusKey,
        bound_mm: f64,
    ) -> Option<()> {
        if !bound_mm.is_finite() || bound_mm < 0.0 || bound_mm > self.tolerance_mm {
            return None;
        }
        if self.enabled() {
            self.circle_fit_mm
                .entry(key.clone())
                .and_modify(|previous| *previous = previous.max(bound_mm))
                .or_insert(bound_mm);
        }
        Some(())
    }

    /// Enclose the actual authored trim, including all positive-weight
    /// control points and the entire carrier circle. Used to scale angular
    /// differences into spatial distances on bounded faces.
    pub(super) fn enclose_curve(&mut self, curve: &crate::brep::CurveSupport) {
        use crate::brep::CurveSupport;
        use crate::math3::norm;
        if !self.enabled() {
            return;
        }
        match curve {
            CurveSupport::Circle(circle) => {
                self.trim_radius_mm = self
                    .trim_radius_mm
                    .max(norm(circle.center_mm) + circle.radius_mm);
            }
            CurveSupport::BSpline(spline) => {
                for &point in &spline.control_points_mm {
                    self.trim_radius_mm = self.trim_radius_mm.max(norm(point));
                }
            }
            CurveSupport::Line(_) | CurveSupport::Other { .. } => {}
        }
    }
}

#[cfg(test)]
impl Default for BoundaryProofContext {
    fn default() -> Self { Self::new(super::TEST_BOUNDARY_TOL_MM, StepModelSpace::AUTHORED) }
}

fn map_vector(key: &mut [i64; 3], kind: CellKind, map: &mut dyn FnMut(CellKey) -> CellKey) {
    *key = map(CellKey {
        kind,
        components: *key,
    })
    .components;
}
fn map_scalar(key: &mut i64, kind: CellKind, map: &mut dyn FnMut(CellKey) -> CellKey) {
    *key = map(CellKey {
        kind,
        components: [*key, 0, 0],
    })
    .components[0];
}

fn map_support(key: &mut OrientedSupportKey, map: &mut dyn FnMut(CellKey) -> CellKey) {
    use CellKind::{Direction, Offset, Point, Radius, Slope};
    match key {
        OrientedSupportKey::Plane {
            normal, offset_mm, ..
        } => {
            map_vector(normal, Direction, map);
            map_scalar(offset_mm, Offset, map);
        }
        OrientedSupportKey::Cylinder {
            axis,
            closest_mm,
            radius_mm,
            ..
        } => {
            map_vector(axis, Direction, map);
            map_vector(closest_mm, Point, map);
            map_scalar(radius_mm, Radius, map);
        }
        OrientedSupportKey::Cone {
            apex_mm,
            axis,
            slope,
            ..
        } => {
            map_vector(apex_mm, Point, map);
            map_vector(axis, Direction, map);
            map_scalar(slope, Slope, map);
        }
        OrientedSupportKey::Sphere {
            center_mm,
            radius_mm,
            ..
        } => {
            map_vector(center_mm, Point, map);
            map_scalar(radius_mm, Radius, map);
        }
        OrientedSupportKey::Torus {
            center_mm,
            axis,
            major_radius_mm,
            minor_radius_mm,
            ..
        } => {
            map_vector(center_mm, Point, map);
            map_vector(axis, Direction, map);
            map_scalar(major_radius_mm, Radius, map);
            map_scalar(minor_radius_mm, Radius, map);
        }
        OrientedSupportKey::SplineStrip { strip, .. } => {
            strip.map_points(|key| map_vector(key, Point, map));
        }
        // Exact pole bits are compared by a full rational metric, not cell remapping.
        OrientedSupportKey::ScrewStrip { .. } => {}
    }
}

const fn chain_support_keys(chain: &BoundaryChainKey) -> &[OrientedSupportKey; 2] {
    match chain {
        BoundaryChainKey::Open { supports, .. }
        | BoundaryChainKey::Circular { supports, .. }
        | BoundaryChainKey::CylinderSection { supports, .. }
        | BoundaryChainKey::CylinderIntersection { supports, .. }
        | BoundaryChainKey::TorusSection { supports, .. }
        | BoundaryChainKey::Spline { supports, .. }
        | BoundaryChainKey::ScrewTrim { supports, .. } => supports,
    }
}

const fn chain_supports(chain: &mut BoundaryChainKey) -> &mut [OrientedSupportKey; 2] {
    match chain {
        BoundaryChainKey::Open { supports, .. }
        | BoundaryChainKey::Circular { supports, .. }
        | BoundaryChainKey::CylinderSection { supports, .. }
        | BoundaryChainKey::CylinderIntersection { supports, .. }
        | BoundaryChainKey::TorusSection { supports, .. }
        | BoundaryChainKey::Spline { supports, .. }
        | BoundaryChainKey::ScrewTrim { supports, .. } => supports,
    }
}

fn map_chain_geometry(chain: &mut BoundaryChainKey, map: &mut dyn FnMut(CellKey) -> CellKey) {
    match chain {
        BoundaryChainKey::Open { endpoints_mm, .. }
        | BoundaryChainKey::ScrewTrim { endpoints_mm, .. } => {
            for key in endpoints_mm {
                map_vector(key, CellKind::Point, map);
            }
        }
        BoundaryChainKey::Circular {
            locus,
            endpoints_mm,
            ..
        } => {
            map_vector(&mut locus.center_mm, CellKind::Point, map);
            map_vector(&mut locus.normal, CellKind::Direction, map);
            map_scalar(&mut locus.radius_mm, CellKind::Radius, map);
            for key in endpoints_mm.iter_mut().flatten() {
                map_vector(key, CellKind::Point, map);
            }
        }
        BoundaryChainKey::CylinderSection { endpoints_mm, .. }
        | BoundaryChainKey::CylinderIntersection { endpoints_mm, .. }
        | BoundaryChainKey::TorusSection { endpoints_mm, .. } => {
            for key in endpoints_mm.iter_mut().flatten() {
                map_vector(key, CellKind::Point, map);
            }
        }
        BoundaryChainKey::Spline { curve, .. } => {
            curve.map_points(|key| map_vector(key, CellKind::Point, map));
        }
    }
}

fn chain_endpoints(chain: &BoundaryChainKey) -> Option<[PointKey; 2]> {
    match chain {
        BoundaryChainKey::Open { endpoints_mm, .. }
        | BoundaryChainKey::ScrewTrim { endpoints_mm, .. } => Some(*endpoints_mm),
        BoundaryChainKey::Circular { endpoints_mm, .. }
        | BoundaryChainKey::CylinderSection { endpoints_mm, .. }
        | BoundaryChainKey::CylinderIntersection { endpoints_mm, .. }
        | BoundaryChainKey::TorusSection { endpoints_mm, .. } => *endpoints_mm,
        BoundaryChainKey::Spline { curve, .. } => Some(curve.ends()),
    }
}

fn endpoints(signature: &AnalyticBoundarySignature) -> BTreeSet<PointKey> {
    let mut points = BTreeSet::new();
    for chain in &signature.chains {
        points.extend(chain_endpoints(chain).into_iter().flatten());
    }
    points
}

/// Check corresponding typed fields in structural order, then require exact
/// equality of the complete record. Rational weights, orientation, nappe,
/// span structure and all other non-cell fields are never rewritten.
fn structural_match<T: Clone + Eq>(
    a: &T,
    b: &T,
    walk: impl Fn(&mut T, &mut dyn FnMut(CellKey) -> CellKey),
    fits: &impl Fn(CellKey, CellKey) -> bool,
) -> bool {
    let mut fields = Vec::new();
    walk(&mut a.clone(), &mut |key| {
        fields.push(key);
        key
    });
    let mut fields = fields.into_iter();
    let mut remapped = b.clone();
    let mut matched = true;
    walk(&mut remapped, &mut |key| {
        if let Some(target) = fields.next()
            && fits(target, key)
        {
            target
        } else {
            matched = false;
            key
        }
    });
    matched && fields.next().is_none() && a == &remapped
}

fn counts<T: Ord>(items: &[T]) -> BTreeMap<&T, usize> {
    let mut counts = BTreeMap::new();
    for key in items {
        *counts.entry(key).or_insert(0) += 1;
    }
    counts
}

const fn point_cell(components: PointKey) -> CellKey {
    CellKey {
        kind: CellKind::Point,
        components,
    }
}

pub(super) fn compare(
    a: &AnalyticBoundarySignature,
    b: &AnalyticBoundarySignature,
    tolerance_mm: f64,
    raw_a: &BoundaryProofContext,
    raw_b: &BoundaryProofContext,
) -> Option<bool> {
    if a.supports.len() != b.supports.len() || a.chains.len() != b.chains.len() {
        return Some(false);
    }
    let metric = metric::Metric {
        target: raw_a,
        source: raw_b,
        tolerance_mm,
    };
    matching::match_supports(a, b, &metric)
        .map(|witness| witness != matching::SupportMatch::Different)
}

/// Extract the same full-boundary proof's support bijection. The keys
/// correspond to all authored faces on each oriented carrier, including
/// a change of face partition. No nearest-face assignment is involved.
pub(super) fn face_correspondence(
    a: &AnalyticBoundarySignature,
    b: &AnalyticBoundarySignature,
    tolerance_mm: f64,
    raw_a: &BoundaryProofContext,
    raw_b: &BoundaryProofContext,
    same_authored_boundary: bool,
) -> Option<Vec<super::BoundaryFaceGroup>> {
    if a.supports.len() != b.supports.len() || a.chains.len() != b.chains.len() {
        return None;
    }
    let metric = metric::Metric {
        target: raw_a,
        source: raw_b,
        tolerance_mm,
    };
    let first = raw_a.face_groups.as_ref()?;
    let second = raw_b.face_groups.as_ref()?;
    let first_groups = first.values().collect::<Vec<_>>();
    let mapping = if same_authored_boundary && first.keys().eq(second.keys()) {
        (0..second.len()).collect()
    } else {
        match matching::match_supports(a, b, &metric)? {
            matching::SupportMatch::Identity => (0..second.len()).collect(),
            matching::SupportMatch::Mapped(mapping) => mapping,
            matching::SupportMatch::Different => return None,
        }
    };
    if mapping.len() != second.len() || first.len() != second.len() {
        return None;
    }
    second
        .iter()
        .zip(mapping)
        .map(|((support, faces), target)| {
            Some(super::BoundaryFaceGroup {
                first_faces: (*first_groups.get(target)?).clone(),
                second_faces: faces.clone(),
                support: support.clone(),
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plane_signature(
        normal: [i64; 3],
        offset: i64,
        endpoint: PointKey,
    ) -> AnalyticBoundarySignature {
        let key = OrientedSupportKey::Plane {
            normal,
            offset_mm: offset,
            outward_positive: true,
        };
        AnalyticBoundarySignature {
            supports: vec![key.clone()],
            chains: vec![BoundaryChainKey::Open {
                supports: [key.clone(), key],
                endpoints_mm: [[0, 0, 0], endpoint],
            }],
        }
    }

    #[test]
    fn raw_direction_offset_and_point_cells_match_together() -> anyhow::Result<()> {
        let a = plane_signature([10, 1, 0], 20, [30, 0, 0]);
        let b = plane_signature([11, 1, 0], 21, [31, 0, 0]);
        let raw = |delta: f64| {
            let mut cells = BoundaryProofContext::tracked(POINT_Q_MM, StepModelSpace::AUTHORED);
            cells.record(
                CellKind::Direction,
                [quantize((10. + delta) * DIRECTION_Q, DIRECTION_Q)?, 1, 0],
                [(10. + delta) * DIRECTION_Q, DIRECTION_Q, 0.],
            );
            cells.point([0.0; 3])?;
            cells.scalar(CellKind::Offset, (20. + delta) * SCALAR_Q_MM)?;
            let end = cells.point([(30. + delta) * POINT_Q_MM, 0., 0.])?;
            cells.record_line_fit([[0; 3], end], 0.0)?;
            Some(cells)
        };
        let mut target = raw(0.49).ok_or_else(|| anyhow::anyhow!("target"))?;
        let mut source = raw(0.51).ok_or_else(|| anyhow::anyhow!("source"))?;
        assert!(
            target
                .support_with_fit(a.supports[0].clone(), 0.0)
                .is_some()
        );
        assert!(
            source
                .support_with_fit(b.supports[0].clone(), 0.0)
                .is_some()
        );
        assert_eq!(compare(&a, &b, POINT_Q_MM, &target, &source), Some(true));
        assert_ne!(
            compare(
                &a,
                &b,
                POINT_Q_MM,
                &raw(-0.4).ok_or_else(|| anyhow::anyhow!("far target"))?,
                &raw(1.4).ok_or_else(|| anyhow::anyhow!("far source"))?
            ),
            Some(true)
        );
        let mut changed = b.clone();
        changed.chains.clear();
        assert_eq!(
            compare(&a, &changed, POINT_Q_MM, &target, &source),
            Some(false)
        );
        assert_ne!(
            compare(
                &a,
                &b,
                POINT_Q_MM,
                &BoundaryProofContext::tracked(POINT_Q_MM, StepModelSpace::AUTHORED),
                &source
            ),
            Some(true)
        );
        Ok(())
    }

    #[test]
    fn distinct_carriers_may_share_direction_cells() -> anyhow::Result<()> {
        let mut a = plane_signature([10, 1, 0], 20, [30, 0, 0]);
        let mut b = plane_signature([11, 1, 0], 20, [30, 0, 0]);
        let common = plane_signature([11, 1, 0], 50, [60, 0, 0]);
        for signature in [&mut a, &mut b] {
            signature.supports.extend(common.supports.clone());
            signature.chains.extend(common.chains.clone());
        }
        let raw = |key, x: f64| {
            let mut cells = BoundaryProofContext::tracked(POINT_Q_MM, StepModelSpace::AUTHORED);
            cells.record(
                CellKind::Direction,
                [key, 1, 0],
                [x * DIRECTION_Q, DIRECTION_Q, 0.],
            );
            cells.record(
                CellKind::Direction,
                [11, 1, 0],
                [10.51 * DIRECTION_Q, DIRECTION_Q, 0.],
            );
            for offset in [20., 50.] {
                cells.scalar(CellKind::Offset, offset * SCALAR_Q_MM)?;
            }
            for point in [0., 30., 60.] {
                let end = cells.point([point * POINT_Q_MM, 0.0, 0.0])?;
                cells.record_line_fit([[0; 3], end], 0.0)?;
            }
            Some(cells)
        };
        let mut target = raw(10, 10.49).ok_or_else(|| anyhow::anyhow!("target"))?;
        let mut source = raw(11, 10.51).ok_or_else(|| anyhow::anyhow!("source"))?;
        for key in &a.supports {
            assert!(target.support_with_fit(key.clone(), 0.0).is_some());
        }
        for key in &b.supports {
            assert!(source.support_with_fit(key.clone(), 0.0).is_some());
        }
        assert_eq!(compare(&a, &b, POINT_Q_MM, &target, &source), Some(true));
        Ok(())
    }
}
