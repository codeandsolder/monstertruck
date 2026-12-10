//! Continuous certificate for the actual rational native rim, including
//! polynomial approximations of regular analytic intersection branches.
//! At shared native vertices, enclose both the original rational curve and
//! its endpoint-aligned reference within the existing physical kernel
//! incidence allowance. No actual edge geometry or source budget changes.
//! No tensor-circle assumption is made for a general section spline.
mod cap;
mod controls;
mod domain;
pub(in super::super::super) use domain::missing_source_vertex;
mod halfspace;
pub(in super::super::super) use halfspace::{curve_inside_halfspace, point_inside_halfspace};
mod holes;
pub(in super::super) use holes::hole_bounds;
mod paired;
mod rim;
mod simplicity;
#[cfg(test)]
mod tests;

use super::{BandContext, Ring, signed_delta};
use crate::mesh_recovery::SurfaceCarrier;
use crate::mesh_recovery::interval::angle;
use crate::{Edge, InnerSpace, ParametricCurve, Point3, Vector3};
use controls::{Control, Controls};
use monstertruck_geometry::prelude::TryIntoHomogeneousBsplineCurve;
use monstertruck_planar::interval::Interval;
use std::f64::consts::{PI, TAU};

const MAX_PIECES: usize = 8192;
const MAX_DEPTH: usize = 16;

#[derive(Clone, Copy)]
enum Chart {
    Revolution,
    Orthographic { hemisphere: bool },
}

#[derive(Clone, Copy)]
struct Frame {
    chart: Chart,
    center: Point3,
    basis: [Vector3; 3],
    major: Option<f64>,
    varying: usize,
    direction: f64,
    side: f64,
    resolution: f64,
    height_resolution: f64,
}

impl Frame {
    fn new(context: &BandContext<'_>, ring: Ring, side: f64) -> Option<Self> {
        let (center, axis, major, height_resolution) = match context.carrier {
            SurfaceCarrier::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                ..
            } => (
                axial_center,
                axis,
                Some(radial_center),
                context.options.angular_resolution,
            ),
            SurfaceCarrier::LinearRevolution { origin, axis, .. } if ring.axis == 0 => {
                (origin, axis, None, context.options.intersection_tolerance)
            }
            _ => return None,
        };
        let (u, v) = super::super::normal_basis(axis);
        Some(Self {
            chart: Chart::Revolution,
            center,
            basis: [u, v, axis],
            major,
            varying: ring.axis,
            direction: if ring.positive { -1.0 } else { 1.0 },
            side,
            resolution: context.options.angular_resolution,
            height_resolution,
        })
    }
    const fn periodic(self, axis: usize) -> bool {
        matches!(self.chart, Chart::Revolution)
            && (axis == 0 || matches!(self.major, Some(major) if major > crate::KERNEL_EPSILON))
    }
    const fn periodic_height(self) -> bool { self.periodic(1) }
    const fn tolerance(self, axis: usize) -> f64 {
        if axis == 0 {
            self.resolution
        } else {
            self.height_resolution
        }
    }
    // The aligned reference curves share an exact topological vertex.
    // The actual curves are enclosed by the same intervals. A chart
    // resolution limits numerical branch selection, not the physical
    // endpoint discrepancy (which was checked in world coordinates).
    fn junction(self, a: [Interval; 2], b: [Interval; 2], shift: f64) -> bool {
        (0..2).all(|i| {
            let other = if i == 0 {
                b[i].add_outward(Interval::point(shift))
            } else {
                b[i]
            };
            let gap = a[i].sub_outward(other);
            let resolution = self.tolerance(i);
            gap.finite()
                && gap.lo <= resolution
                && gap.hi >= -resolution
                && (!self.periodic(i) || gap.width() < PI * 0.5)
        })
    }

    fn unwrap(self, axis: usize, value: Interval, reference: f64) -> Interval {
        if self.periodic(axis) {
            near(value, reference)
        } else {
            value
        }
    }
    fn local(self, value: Control) -> Control {
        let centered: [Interval; 3] =
            std::array::from_fn(|i| value[i].sub_outward(value[3].scale(self.center[i])));
        let mut result = value;
        for (i, basis) in self.basis.iter().enumerate() {
            result[i] = (0..3)
                .map(|j| centered[j].scale(basis[j]))
                .fold(Interval::point(0.0), Interval::add_outward);
        }
        result
    }
    fn orient(self, coordinates: [Interval; 2]) -> [Interval; 2] {
        [
            coordinates[self.varying].scale(self.direction),
            coordinates[1 - self.varying].scale(self.side),
        ]
    }
    fn endpoint(self, control: Control) -> Option<[Interval; 2]> {
        let [x, y, z, w] = control;
        let [x, y, z] = [x.checked_div(w)?, y.checked_div(w)?, z.checked_div(w)?];
        if matches!(self.chart, Chart::Orthographic { .. }) {
            return Some(self.orient([x, y]));
        }
        let rho = x.square().add_outward(y.square()).sqrt()?;
        let height = match self.major {
            Some(major) => angle(rho.sub_outward(Interval::point(major)), z)?,
            None => z,
        };
        Some(self.orient([angle(x, y)?, height]))
    }
    fn rates(self, controls: &[Control]) -> Option<[Interval; 2]> {
        let hull = |i: usize| controls.iter().map(|p| p[i]).reduce(Interval::union);
        let weight = hull(3)?;
        if weight.lo <= 0.0 {
            return None;
        }
        let degree = crate::usize_to_f64(controls.len() - 1);
        let derivative = |i: usize| {
            controls
                .windows(2)
                .map(|p| p[1][i].sub_outward(p[0][i]).scale(degree))
                .reduce(Interval::union)
        };
        let weight_rate = derivative(3)?;
        let cartesian = |i: usize| -> Option<Interval> {
            let mut bounds = controls
                .first()?
                .get(i)?
                .checked_div(controls.first()?[3])?;
            for point in &controls[1..] {
                bounds = bounds.union(point[i].checked_div(point[3])?);
            }
            Some(bounds)
        };
        let [x, y, z] = [cartesian(0)?, cartesian(1)?, cartesian(2)?];
        let rate = |i: usize, p: Interval| {
            derivative(i)?
                .sub_outward(p.mul_outward(weight_rate))
                .checked_div(weight)
        };
        let [dx, dy, dz] = [rate(0, x)?, rate(1, y)?, rate(2, z)?];
        if let Chart::Orthographic { hemisphere } = self.chart {
            if hemisphere && z.lo <= self.height_resolution {
                return None;
            }
            return Some(self.orient([dx, dy]));
        }
        let radius_squared = x.square().add_outward(y.square());
        let radius = radius_squared.sqrt()?;
        if radius.lo <= self.resolution {
            return None;
        }
        let angular_rate = x
            .mul_outward(dy)
            .sub_outward(y.mul_outward(dx))
            .checked_div(radius_squared)?;
        let height_rate = if let Some(major) = self.major {
            let radial_rate = x
                .mul_outward(dx)
                .add_outward(y.mul_outward(dy))
                .checked_div(radius)?;
            let profile_radial = radius.sub_outward(Interval::point(major));
            let meridian2 = profile_radial.square().add_outward(z.square());
            if meridian2.lo <= self.resolution * self.resolution {
                return None;
            }
            profile_radial
                .mul_outward(dz)
                .sub_outward(z.mul_outward(radial_rate))
                .checked_div(meridian2)?
        } else {
            dz
        };
        Some(self.orient([angular_rate, height_rate]))
    }
}

// Unwrap only within a proved short local chart. The winding accumulator
// uses absolute angular lifts rather than summing approximate increments.
fn near(angle: Interval, reference: f64) -> Interval {
    let shift = ((reference - angle.mid()) / TAU).round() * TAU;
    angle.add_outward(Interval::point(shift))
}

struct Piece {
    controls: Controls,
    start: [Interval; 2],
    end: [Interval; 2],
    bounds: [Interval; 2],
    rates: [Interval; 2],
    edge: usize,
}

impl Piece {
    fn new(
        frame: Frame,
        controls: Controls,
        reference: [Interval; 2],
        edge: usize,
    ) -> Option<Self> {
        let rates = frame.rates(&controls.values)?;
        if rates
            .iter()
            .enumerate()
            .any(|(i, r)| !r.finite() || (frame.periodic(i) && r.magnitude() >= PI * 0.5))
            || !rates.iter().any(|r| r.directed())
        {
            return None;
        }
        let raw_start = frame.endpoint(*controls.values.first()?)?;
        let start = std::array::from_fn(|i| frame.unwrap(i, raw_start[i], reference[i].mid()));
        if !frame.junction(start, reference, 0.0) {
            return None;
        }
        let raw_end = frame.endpoint(*controls.values.last()?)?;
        let end = std::array::from_fn(|i| frame.unwrap(i, raw_end[i], start[i].mid()));
        let extent = |i: usize| {
            let step = Interval::point(0.0).union(rates[i]);
            start[i]
                .add_outward(step)
                .intersection(end[i].sub_outward(step))
        };
        let bounds = [extent(0)?, extent(1)?];
        Some(Self {
            controls,
            start,
            end,
            bounds,
            rates,
            edge,
        })
    }
    fn shifted_bounds(&self, shift: f64) -> [Interval; 2] {
        [
            self.bounds[0].add_outward(Interval::point(shift)),
            self.bounds[1],
        ]
    }
    fn split(&self, frame: Frame) -> Option<[Self; 2]> {
        let [a, b] = self.controls.split();
        let first = Self::new(frame, a, self.start, self.edge)?;
        let second = Self::new(frame, b, first.end, self.edge)?;
        Some([first, second])
    }
}

fn append(
    frame: Frame,
    controls: &Controls,
    reference: [Interval; 2],
    edge: usize,
    depth: usize,
    pieces: &mut Vec<Piece>,
) -> Option<[Interval; 2]> {
    if pieces.len() >= MAX_PIECES {
        return None;
    }
    // Retain the interval polynomial for fallback subdivision.
    let copy = Controls {
        values: controls.values.clone(),
        parameter: controls.parameter,
    };
    if let Some(piece) = Piece::new(frame, copy, reference, edge) {
        let end = piece.end;
        pieces.push(piece);
        return Some(end);
    }
    if depth == 0 {
        return None;
    }
    let [a, b] = controls.split();
    let mid = append(frame, &a, reference, edge, depth - 1, pieces)?;
    append(frame, &b, mid, edge, depth - 1, pieces)
}

pub(super) struct RimProof {
    pub(super) extent: f64,
    pub(super) cuts: [([f64; 2], Point3); 2],
}

fn unique_cut(pieces: &[Piece], index: usize, angle: f64, resolution: f64) -> bool {
    pieces.iter().enumerate().all(|(i, p)| {
        if i == index {
            return true;
        }
        let phase = near(Interval::point(angle), p.bounds[0].mid());
        p.bounds[0].sub_outward(phase).lo > resolution
            || p.bounds[0].sub_outward(phase).hi < -resolution
    })
}

#[derive(Debug)]
pub(in super::super) enum Rejection {
    Span(usize),
    Winding,
    Ring(usize),
    Pair(Vec<[usize; 2]>),
    Cuts,
    Invalid,
}

// Keep the original rational Bernstein endpoint AND its topological
// counterpart inside one interval. With positive weights, replacing the
// endpoint numerator by vertex * weight is a continuous local reference
// correction bounded by the endpoint's world-space displacement. The
// derivatives and all chart boxes below enclose both curves and their
// control-point homotopy, including the complete interior of each span.
fn enclose_endpoint(control: &mut Control, vertex: Point3) -> Option<()> {
    let weight = control[3];
    if !weight.finite() || weight.lo <= 0.0 {
        return None;
    }
    let mut distance = Interval::point(0.0);
    for i in 0..3 {
        let residual = control[i]
            .checked_div(weight)?
            .sub_outward(Interval::point(vertex[i]));
        distance = distance.add_outward(residual.square());
    }
    if distance.sqrt()?.hi > crate::KERNEL_EPSILON {
        return None;
    }
    for i in 0..3 {
        control[i] = control[i].union(weight.scale(vertex[i]));
    }
    Some(())
}

fn lift_cycle(
    frame: Frame,
    rim: &[Edge],
    first: [Interval; 2],
) -> Result<(Vec<Piece>, [Interval; 2]), Rejection> {
    if rim.is_empty()
        || rim
            .iter()
            .zip(rim.iter().cycle().skip(1))
            .any(|(a, b)| a.back() != b.front())
    {
        return Err(Rejection::Invalid);
    }
    let mut reference = first;
    let mut pieces = Vec::new();
    for (edge_id, edge) in rim.iter().enumerate() {
        let curve = edge
            .oriented_curve()
            .try_into_homogeneous_bspline_curve()
            .ok_or(Rejection::Span(edge_id))?;
        let mut spans = controls::spans(&curve).ok_or(Rejection::Span(edge_id))?;
        let first = spans
            .first_mut()
            .and_then(|span| span.values.first_mut())
            .ok_or(Rejection::Span(edge_id))?;
        enclose_endpoint(first, edge.front().point()).ok_or(Rejection::Span(edge_id))?;
        let last = spans
            .last_mut()
            .and_then(|span| span.values.last_mut())
            .ok_or(Rejection::Span(edge_id))?;
        enclose_endpoint(last, edge.back().point()).ok_or(Rejection::Span(edge_id))?;
        for mut span in spans {
            for control in &mut span.values {
                *control = frame.local(*control);
            }
            reference = append(frame, &span, reference, edge_id, MAX_DEPTH, &mut pieces)
                .ok_or(Rejection::Span(edge_id))?;
        }
    }
    Ok((pieces, reference))
}

pub(super) fn prove(
    context: &BandContext<'_>,
    rim: &[Edge],
    ring: Ring,
    side: f64,
) -> Result<RimProof, Rejection> {
    let frame = Frame::new(context, ring, side).ok_or(Rejection::Invalid)?;
    let uv = context
        .torus_chart(rim.first().ok_or(Rejection::Invalid)?.front().point())
        .ok_or(Rejection::Invalid)?;
    let first_height = (side * (uv[1 - ring.axis] - ring.fixed)).rem_euclid(TAU);
    let first = [
        Interval::point(frame.direction * uv[ring.axis]),
        Interval::point(side.mul_add(ring.fixed, first_height)),
    ];
    let (pieces, reference) = lift_cycle(frame, rim, first)?;
    let resolution = frame.resolution;
    if !frame.junction(reference, first, TAU) {
        return Err(Rejection::Winding);
    }
    let height_origin = side * ring.fixed;
    let mut extent = 0.0_f64;
    for piece in &pieces {
        let height = piece.bounds[1].sub_outward(Interval::point(height_origin));
        if height.lo <= resolution || height.hi >= TAU - resolution {
            return Err(Rejection::Ring(piece.edge));
        }
        extent = extent.max(height.hi);
    }
    simplicity::cycle(frame, &pieces, true).map_err(Rejection::Pair)?;
    let mut candidates = Vec::new();
    for (i, piece) in pieces.iter().enumerate() {
        if piece.rates[0].lo <= 0.0 {
            continue;
        }
        let curve = rim[piece.edge].oriented_curve();
        let point =
            curve.evaluate(piece.controls.parameter[0].midpoint(piece.controls.parameter[1]));
        let clearance = 4.0 * context.options.intersection_tolerance;
        if (point - rim[piece.edge].front().point()).magnitude() <= clearance
            || (point - rim[piece.edge].back().point()).magnitude() <= clearance
        {
            continue;
        }
        let uv = context.torus_chart(point).ok_or(Rejection::Cuts)?;
        let phase = near(
            Interval::point(frame.direction * uv[ring.axis]),
            piece.bounds[0].mid(),
        )
        .mid();
        if phase <= piece.start[0].hi + resolution
            || phase >= piece.end[0].lo - resolution
            || !unique_cut(&pieces, i, phase, resolution)
        {
            continue;
        }
        candidates.push((uv, point));
    }
    let first = *candidates.first().ok_or(Rejection::Cuts)?;
    let distance = |p: &([f64; 2], Point3)| signed_delta(first.0[ring.axis], p.0[ring.axis]).abs();
    let second = *candidates
        .iter()
        .max_by(|a, b| distance(a).total_cmp(&distance(b)))
        .ok_or(Rejection::Cuts)?;
    (distance(&second) > resolution)
        .then_some(RimProof {
            extent,
            cuts: [first, second],
        })
        .ok_or(Rejection::Cuts)
}
