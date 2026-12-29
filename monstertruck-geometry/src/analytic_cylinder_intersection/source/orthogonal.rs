//! Correlated separation on exactly Cartesian perpendicular cylinder axes.
//! Other frames retain the general angle-conditioned bound. No near-right
//! angle or almost-axis-aligned direction is rounded to a Cartesian axis.

use super::{CylinderCarrier, IntersectionBranch};
use crate::{IntervalBezierSpan, IntervalControl, prelude::*, proof_interval_bezier_spans};
use monstertruck_core::interval::Interval;

fn axis_index(axis: Vector3) -> Option<usize> {
    let v = [axis.x, axis.y, axis.z];
    let index = v
        .iter()
        .position(|x| x.abs().to_bits() == 1.0_f64.to_bits())?;
    v.iter()
        .enumerate()
        .all(|(i, x)| i == index || x.abs().to_bits() == 0)
        .then_some(index)
}

struct Chart {
    primary: CylinderCarrier,
    secondary: CylinderCarrier,
    axial: usize,
    transverse: usize,
    common: usize,
    root_sign: f64,
}

fn cartesian(control: &IntervalControl) -> Option<[Interval; 3]> {
    if control[3].lo <= 0.0 {
        return None;
    }
    Some([
        control[0].checked_div(control[3])?,
        control[1].checked_div(control[3])?,
        control[2].checked_div(control[3])?,
    ])
}

impl Chart {
    /// At each angle first project radially onto the primary radius.
    /// On that ray the secondary root sets just the primary axial coordinate.
    /// Its sign was already certified over the original ordered angular span.
    fn span_upper(&self, span: &IntervalBezierSpan) -> Option<f64> {
        let (first, rest) = span.values.split_first()?;
        let p = rest.iter().try_fold(cartesian(first)?, |hull, control| {
            let q = cartesian(control)?;
            Some(std::array::from_fn(|i| hull[i].union(q[i])))
        })?;
        let relative =
            |index: usize| p[index].sub_outward(Interval::point(self.primary.origin[index]));
        let r = relative(self.common)
            .square()
            .add_outward(relative(self.transverse).square())
            .sqrt()?;
        let r0 = Interval::point(self.primary.radius);
        let q = relative(self.common)
            .mul_outward(r0.checked_div(r)?)
            .add_outward(Interval::point(self.primary.origin[self.common]))
            .sub_outward(Interval::point(self.secondary.origin[self.common]));
        let radicand = Interval::point(self.secondary.radius)
            .square()
            .sub_outward(q.square());
        if radicand.lo <= 0.0 {
            return None;
        }
        let dz = p[self.axial]
            .sub_outward(Interval::point(self.secondary.origin[self.axial]))
            .sub_outward(radicand.sqrt()?.scale(self.root_sign));
        Some(
            r.sub_outward(r0)
                .square()
                .add_outward(dz.square())
                .sqrt()?
                .hi,
        )
    }
}

/// A finite budget only limits whether this refinement returns a proof.
/// Every original positive-weight knot span and both halves of each split
/// must pass. The caller has already established bidirectional angular coverage.
pub(super) fn separation_upper(
    primary: CylinderCarrier,
    secondary: CylinderCarrier,
    source: &NurbsCurve<Vector4>,
    branch: IntersectionBranch,
    target: f64,
) -> Option<f64> {
    let axial = axis_index(primary.axis)?;
    let transverse = axis_index(secondary.axis)?;
    if axial == transverse || !target.is_finite() || target <= 0.0 {
        return None;
    }
    let chart = Chart {
        primary,
        secondary,
        axial,
        transverse,
        common: 3 - axial - transverse,
        root_sign: primary.axis[axial] * branch.sign(),
    };
    let mut pending = proof_interval_bezier_spans(source.non_rationalized())?
        .into_iter()
        .map(|span| (span, 0_u8))
        .collect::<Vec<_>>();
    let mut maximum = 0.0_f64;
    let mut budget = 8192_usize;
    while let Some((span, depth)) = pending.pop() {
        budget = budget.checked_sub(1)?;
        if let Some(upper) = chart.span_upper(&span)
            && upper <= target
        {
            maximum = maximum.max(upper);
        } else {
            if depth >= 24 {
                return None;
            }
            pending.extend(span.split()?.map(|child| (child, depth + 1)));
        }
    }
    Some(maximum)
}
