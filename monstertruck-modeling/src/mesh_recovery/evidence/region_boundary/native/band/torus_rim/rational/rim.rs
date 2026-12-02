//! One actual native rim, lifted into a regular longitude/latitude or
//! revolution chart. Shared by annulus and singular-cap planning.
use super::super::super::chart_point;
use super::super::OrientedRim;
use super::{BandContext, Frame, Interval, Piece, Rejection, lift_cycle, near, unique_cut};
use crate::{InnerSpace, ParametricCurve, Point3};
use std::f64::consts::TAU;

pub(super) struct LiftedRim {
    pub(super) rim: OrientedRim,
    pub(super) pieces: Vec<Piece>,
    pub(super) height: Interval,
}

impl LiftedRim {
    pub(super) fn new(
        context: &BandContext<'_>,
        frame: Frame,
        rim: OrientedRim,
    ) -> Result<Self, Rejection> {
        let uv = chart_point(
            context.carrier,
            rim.edges.first().ok_or(Rejection::Invalid)?.front().point(),
            context.options.angular_resolution,
        )
        .ok_or(Rejection::Invalid)?;
        let start = [uv[frame.varying], uv[1 - frame.varying]].map(Interval::point);
        let (pieces, end) = lift_cycle(frame, &rim.edges, start)?;
        if !frame.junction(end, start, TAU) {
            return Err(Rejection::Winding);
        }
        let height = pieces
            .iter()
            .map(|p| p.bounds[1])
            .reduce(Interval::union)
            .ok_or(Rejection::Invalid)?;
        if frame.periodic_height() && height.width() >= TAU - frame.height_resolution {
            return Err(Rejection::Invalid);
        }
        Ok(Self {
            rim,
            pieces,
            height,
        })
    }

    pub(super) fn shift_height(&mut self, shift: f64) {
        let shift = Interval::point(shift);
        self.height = self.height.add_outward(shift);
        for piece in &mut self.pieces {
            piece.start[1] = piece.start[1].add_outward(shift);
            piece.end[1] = piece.end[1].add_outward(shift);
            piece.bounds[1] = piece.bounds[1].add_outward(shift);
        }
    }

    fn point_phase(
        &self,
        context: &BandContext<'_>,
        frame: Frame,
        index: usize,
        t: f64,
    ) -> Option<(Point3, [f64; 2])> {
        let piece = &self.pieces[index];
        let point = self.rim.edges[piece.edge].oriented_curve().evaluate(t);
        let uv = chart_point(context.carrier, point, context.options.angular_resolution)?;
        let phase = [uv[frame.varying], uv[1 - frame.varying]];
        Some((
            point,
            std::array::from_fn(|i| {
                frame
                    .unwrap(i, Interval::point(phase[i]), piece.bounds[i].mid())
                    .mid()
            }),
        ))
    }

    fn interior(&self, context: &BandContext<'_>, piece: &Piece, point: Point3) -> bool {
        let edge = &self.rim.edges[piece.edge];
        let clearance = 4.0 * context.options.intersection_tolerance;
        (point - edge.front().point()).magnitude() > clearance
            && (point - edge.back().point()).magnitude() > clearance
    }

    pub(super) fn candidate(
        &self,
        context: &BandContext<'_>,
        frame: Frame,
        index: usize,
    ) -> Option<(Point3, [f64; 2])> {
        let piece = &self.pieces[index];
        if piece.rates[0].lo <= 0.0 {
            return None;
        }
        let (point, phase) = self.point_phase(
            context,
            frame,
            index,
            piece.controls.parameter[0].midpoint(piece.controls.parameter[1]),
        )?;
        (self.interior(context, piece, point)
            && phase[0] > piece.start[0].hi + frame.resolution
            && phase[0] < piece.end[0].lo - frame.resolution
            && unique_cut(&self.pieces, index, phase[0], frame.resolution))
        .then_some((point, phase))
    }

    // The target phase has exactly one intersection with the entire cycle,
    // inside a continuously certified strictly advancing rational span.
    // Bisection only locates that already proved root on its actual curve.
    pub(super) fn cut_at(
        &self,
        context: &BandContext<'_>,
        frame: Frame,
        angle: f64,
    ) -> Option<(Point3, f64)> {
        let mut matches = self.pieces.iter().enumerate().filter_map(|(i, p)| {
            let target = near(Interval::point(angle), p.bounds[0].mid()).mid();
            (p.rates[0].lo > 0.0
                && target > p.start[0].hi + frame.resolution
                && target < p.end[0].lo - frame.resolution)
                .then_some((i, target))
        });
        let (index, target) = matches.next()?;
        if matches.next().is_some() || !unique_cut(&self.pieces, index, target, frame.resolution) {
            return None;
        }
        let piece = &self.pieces[index];
        let [mut lo, mut hi] = piece.controls.parameter;
        for _ in 0..64 {
            let mid = lo.midpoint(hi);
            if mid <= lo || mid >= hi {
                break;
            }
            let (_, phase) = self.point_phase(context, frame, index, mid)?;
            if phase[0] < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (point, phase) = self.point_phase(context, frame, index, lo.midpoint(hi))?;
        (self.interior(context, piece, point) && (phase[0] - target).abs() <= frame.resolution)
            .then_some((point, phase[1]))
    }
}
