//! Lift independently charted cap heights onto the exact source carrier.
//!
//! Only the scalar axial numerator is interpolated. The original positive
//! transverse Bernstein controls and rational weights remain unchanged.
//! Each paired interval is independently certified over both complete trim
//! curves; adaptive exact carrier restriction provides additional freedom
//! where an original span cannot represent the height graph.

use super::crop::{CroppedProfile, bezier_controls, reassemble, transverse, transverse_controls};
use super::{BSplineSupport, CurveSupport, FaceLoop, Generators, OrientedEdgeUse, cap_runs};
use crate::boundary_proof::spline_strip::{
    POINT_Q_MM, certified_bspline_extraction_error_mm,
    coincidence::certified_ordered_span_loci,
    restriction::{
        blossom,
        parameter::{Position, parameter_positions, restriction_controls},
        projected, restrict_span,
    },
};
use crate::math3::{distance, dot, sub};
use monstertruck_geometry::prelude::{BsplineCurve, KnotVector, Point2, Vector4};
use num_traits::ToPrimitive;

// A proof-work limit, not a feature-size threshold.
const MAX_LIFT_INTERVALS: usize = 1024;
const MAX_LIFT_DEPTH: usize = 16;

type Point = [f64; 3];
type Controls = Vec<Vector4>;
type Rows = [Controls; 2];
type Limits = [[Position; 2]; 2];

struct CapGraph {
    actual: Vec<Controls>,
    transverse: Vec<Controls>,
    extraction_mm: f64,
}

impl CapGraph {
    fn new(
        run: &[&OrientedEdgeUse],
        first_vertex: u64,
        anchor: Point,
        axis: Point,
    ) -> Option<Self> {
        let first = run.first()?;
        let last = run.last()?;
        let direct = first.start_vertex == first_vertex;
        if !direct && last.end_vertex != first_vertex {
            return None;
        }
        let mut actual = Vec::new();
        let mut extraction_mm = 0.0_f64;
        for i in 0..run.len() {
            let edge = run[if direct { i } else { run.len() - 1 - i }];
            let CurveSupport::BSpline(spline) = &edge.support else {
                return None;
            };
            extraction_mm = extraction_mm.max(certified_bspline_extraction_error_mm(spline)?);
            let mut pieces = bezier_controls(spline)?;
            if edge.parameter_forward != direct {
                pieces.reverse();
                for piece in &mut pieces {
                    piece.reverse();
                }
            }
            actual.extend(pieces);
        }
        for pair in actual.windows(2) {
            if distance(projected(*pair[0].last()?), projected(*pair[1].first()?)) > POINT_Q_MM {
                return None;
            }
        }
        let transverse = actual
            .iter()
            .map(|piece| transverse_controls(piece, anchor, axis))
            .collect();
        Some(Self {
            actual,
            transverse,
            extraction_mm,
        })
    }

    fn limits(&self) -> Option<[Position; 2]> {
        Some([Position::first(), Position::last(self.actual.len())?])
    }

    fn point(&self, position: Position) -> Option<Point> {
        let controls = self.actual.get(position.span)?;
        Some(projected(blossom(
            controls,
            position.fraction,
            position.fraction,
            0,
        )))
    }

    fn locate(&self, target: Point, limits: [Position; 2], tolerance: f64) -> Option<Position> {
        parameter_positions(&self.transverse, target, tolerance)?
            .into_iter()
            .filter(|&p| limits[0].cmp(p).is_lt() && p.cmp(limits[1]).is_lt())
            .min_by(|a, b| a.residual_mm.total_cmp(&b.residual_mm).then(a.cmp(*b)))
    }
}

struct Lift {
    caps: [CapGraph; 2],
    anchor: Point,
    axis: Point,
    source_error: f64,
    tolerance: f64,
    work: usize,
    pieces: [Vec<Controls>; 2],
}

impl Lift {
    fn locate(&self, point: Point, limits: Limits) -> Option<[Position; 2]> {
        let target = transverse(point, self.anchor, self.axis);
        Some([
            self.caps[0].locate(target, limits[0], self.tolerance)?,
            self.caps[1].locate(target, limits[1], self.tolerance)?,
        ])
    }

    /// Interpolate the two scalar homogeneous numerators in the source
    /// span's existing basis. These are proposals only; the coefficient
    /// net and actual restricted caps are certified below.
    fn interpolate(&self, carrier: &[Vector4], limits: Limits) -> Option<Rows> {
        let order = carrier.len();
        let degree = order.checked_sub(1)?.to_f64()?;
        if degree <= 0. {
            return None;
        }
        let mut positions = limits.map(|pair| pair[0]);
        let mut samples = Vec::with_capacity(order);
        for i in 0..order {
            let t = i.to_f64()? / degree;
            let source = blossom(carrier, t, t, 0);
            let point = projected(source);
            positions = if i == 0 {
                positions
            } else if i + 1 == order {
                limits.map(|pair| pair[1])
            } else {
                self.locate(
                    point,
                    std::array::from_fn(|side| [positions[side], limits[side][1]]),
                )?
            };
            let first = dot(sub(self.caps[0].point(positions[0])?, point), self.axis) * source.w;
            let second = dot(sub(self.caps[1].point(positions[1])?, point), self.axis) * source.w;
            if !first.is_finite() || !second.is_finite() {
                return None;
            }
            samples.push((t, Point2::new(first, second)));
        }
        let knots = KnotVector::from(
            std::iter::repeat_n(0., order)
                .chain(std::iter::repeat_n(1., order))
                .collect::<Vec<_>>(),
        );
        let numerators = BsplineCurve::try_interpolate(knots, samples).ok()?;
        Some(std::array::from_fn(|side| {
            carrier
                .iter()
                .zip(numerators.control_points())
                .map(|(&pole, height)| {
                    let h = if side == 0 { height.x } else { height.y };
                    pole + Vector4::new(self.axis[0] * h, self.axis[1] * h, self.axis[2] * h, 0.)
                })
                .collect()
        }))
    }

    fn fit(&self, carrier: &[Vector4], limits: Limits) -> Option<Rows> {
        let rows = self.interpolate(carrier, limits)?;
        // A shared positive rational basis bounds the height below by
        // its smallest axial pole difference. The two actual cap
        // correspondences must leave positive separation at every source
        // station, not merely make a noncrossing fitted control net.
        let height = rows[0]
            .iter()
            .zip(&rows[1])
            .map(|(&a, &b)| dot(sub(projected(b), projected(a)), self.axis))
            .reduce(f64::min)?;
        let budget = self
            .tolerance
            .min(2.0_f64.mul_add(-self.source_error, height) * 0.5);
        if !budget.is_finite() || budget <= 0. {
            return None;
        }
        let mut fit_sum = 0.;
        for (side, row) in rows.iter().enumerate() {
            let cap = &self.caps[side];
            let [first, last] = limits[side];
            let actual = restriction_controls(&cap.actual, first, last)?;
            fit_sum += certified_ordered_span_loci(
                std::slice::from_ref(row),
                &actual,
                self.source_error,
                cap.extraction_mm,
                budget,
                Some(self.axis),
            )?;
        }
        if 2.0_f64.mul_add(self.source_error, fit_sum) >= height {
            return None;
        }
        Some(rows)
    }

    fn lift(&mut self, carrier: &[Vector4], limits: Limits, depth: usize) -> Option<()> {
        self.work = self.work.checked_sub(1)?;
        if let Some([low, high]) = self.fit(carrier, limits) {
            self.pieces[0].push(low);
            self.pieces[1].push(high);
            return Some(());
        }
        if depth >= MAX_LIFT_DEPTH {
            return None;
        }
        let middle = projected(blossom(carrier, 0.5, 0.5, 0));
        let stations = self.locate(middle, limits)?;
        let left = std::array::from_fn(|side| [limits[side][0], stations[side]]);
        let right = std::array::from_fn(|side| [stations[side], limits[side][1]]);
        self.lift(&restrict_span(carrier, 0., 0.5), left, depth + 1)?;
        self.lift(&restrict_span(carrier, 0.5, 1.), right, depth + 1)
    }
}

/// Both cap rows use the same exact, adaptively restricted carrier basis.
/// Complete directed face coverage and positive-height/embedding checks
/// remain the responsibility of the common strip certificate.
pub(super) fn lift_rows(
    source: &BSplineSupport,
    boundary: &FaceLoop,
    generators: &Generators,
    axis: Point,
    tolerance: f64,
) -> Option<[CroppedProfile; 2]> {
    if !tolerance.is_finite() || tolerance <= 0. {
        return None;
    }
    let source_error = certified_bspline_extraction_error_mm(source)?;
    let anchor = *source.control_points_mm.first()?;
    let spans = bezier_controls(source)?;
    let mut caps: [Option<CapGraph>; 2] = [None, None];
    for (side, run) in cap_runs(boundary, generators) {
        if caps[side].is_some() {
            return None;
        }
        caps[side] = Some(CapGraph::new(
            &run,
            generators.stations[0][side].vertex,
            anchor,
            axis,
        )?);
    }
    let [low, high] = caps;
    let caps = [low?, high?];
    let whole = [caps[0].limits()?, caps[1].limits()?];
    let mut current = whole.map(|limits| limits[0]);
    let mut lift = Lift {
        caps,
        anchor,
        axis,
        source_error,
        tolerance,
        work: MAX_LIFT_INTERVALS,
        pieces: [Vec::new(), Vec::new()],
    };
    for (i, span) in spans.iter().enumerate() {
        let allowed = std::array::from_fn(|side| [current[side], whole[side][1]]);
        let next = if i + 1 == spans.len() {
            whole.map(|limits| limits[1])
        } else {
            lift.locate(projected(*span.last()?), allowed)?
        };
        let limits = std::array::from_fn(|side| [current[side], next[side]]);
        lift.lift(span, limits, 0)?;
        current = next;
    }
    let [low, high] = lift.pieces;
    Some([
        reassemble(source, low, source_error)?,
        reassemble(source, high, source_error)?,
    ])
}
