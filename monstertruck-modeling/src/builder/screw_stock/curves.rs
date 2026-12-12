//! Shared exact finite edge geometry and the angular event vertex table.

use super::domain::{Domain, Rail};
use crate::{Curve, Edge, Vertex};
use monstertruck_geometry::{prelude::*, proof_bezier_spans};
use std::f64::consts::TAU;

fn restricted(poles: &[Vector4], lo: f64, hi: f64) -> Vec<Vector4> {
    (0..poles.len())
        .map(|right| {
            let mut work = poles.to_vec();
            let degree = poles.len() - 1;
            for round in 0..degree {
                let t = if round < degree - right { lo } else { hi };
                for i in 0..degree - round {
                    work[i] = work[i] * (1.0 - t) + work[i + 1] * t;
                }
            }
            work[0]
        })
        .collect()
}

/// Extract all positive rational spans in the finite requested interval.
/// Do not use the modeling-tolerance knot grouping of a generic curve cut.
#[expect(
    clippy::float_cmp,
    reason = "Every original positive knot span must be covered exactly, including narrow spans."
)]
pub(super) fn restrict_curve(
    curve: &NurbsCurve<Vector4>,
    range: [f64; 2],
) -> Option<NurbsCurve<Vector4>> {
    let [lo, hi] = range;
    let spans = proof_bezier_spans(curve.non_rationalized())?;
    if lo < spans.first()?.start || hi > spans.last()?.end || lo >= hi {
        return None;
    }
    let mut knots = Vec::new();
    let mut controls = Vec::<Vector4>::new();
    let mut last = None::<f64>;
    let degree = curve.non_rationalized().degree();
    for span in spans {
        let start = lo.max(span.start);
        let end = hi.min(span.end);
        if start >= end {
            continue;
        }
        let width = span.end - span.start;
        let poles = span
            .controls
            .into_iter()
            .map(Vector4::from)
            .collect::<Vec<_>>();
        let mut poles = restricted(
            &poles,
            (start - span.start) / width,
            (end - span.start) / width,
        );
        if let Some(previous) = last {
            if previous != start {
                return None;
            }
            let end_control = *controls.last()?;
            let first = poles[0];
            let scale = end_control.magnitude().max(first.magnitude()).max(1.0);
            if (end_control - first).magnitude() > 1024.0 * f64::EPSILON * scale {
                return None;
            }
            poles.remove(0);
            knots.extend(std::iter::repeat_n(start, degree));
        } else {
            knots.extend(std::iter::repeat_n(start, degree + 1));
        }
        controls.extend(poles);
        last = Some(end);
    }
    if last? != hi {
        return None;
    }
    knots.extend(std::iter::repeat_n(hi, degree + 1));
    Some(NurbsCurve::new(
        BsplineCurve::new(KnotVector::try_from(knots).ok()?, controls).ok()?,
    ))
}

pub(super) struct Vertices {
    pub phases: Vec<Vec<Vertex>>,
    tolerance: f64,
}

impl Vertices {
    pub fn new(domain: &Domain) -> Option<Self> {
        let scale = domain.motion.origin().to_vec().magnitude().max(
            domain
                .stock
                .iter()
                .flatten()
                .map(|x| x.abs())
                .fold(1.0, f64::max),
        );
        let tolerance = (2048.0 * f64::EPSILON * scale).max(domain.angular_roundoff * scale * 4.0);
        if !tolerance.is_finite() || tolerance >= KERNEL_EPSILON / 16.0 {
            return None;
        }
        Some(Self {
            phases: vec![Vec::new(); domain.sectors()],
            tolerance,
        })
    }

    pub const fn tolerance(&self) -> f64 { self.tolerance }

    /// Reuse an existing native rim vertex, not merely its coordinates.
    pub fn register(&mut self, phase: usize, vertex: &Vertex) -> Option<()> {
        let vertices = self.phases.get_mut(phase)?;
        let mut matches = vertices
            .iter()
            .filter(|v| v.point().distance(vertex.point()) <= self.tolerance);
        if let Some(existing) = matches.next() {
            return (existing == vertex && matches.next().is_none()).then_some(());
        }
        vertices.push(vertex.clone());
        Some(())
    }

    pub fn vertex(&mut self, phase: usize, point: Point3) -> Option<Vertex> {
        let vertices = self.phases.get_mut(phase)?;
        let mut matches = vertices
            .iter()
            .filter(|v| v.point().distance(point) <= self.tolerance);
        if let Some(vertex) = matches.next() {
            if matches.next().is_some() {
                return None;
            }
            return Some(vertex.clone());
        }
        let vertex = Vertex::new(point);
        vertices.push(vertex.clone());
        Some(vertex)
    }

    pub fn rational_edge(&mut self, domain: &Domain, rail: &Rail, range: [f64; 2]) -> Option<Edge> {
        let curve = restrict_curve(&rail.curve, range)?;
        let from = self.vertex(domain.phase_index(range[0])?, curve.front())?;
        let to = self.vertex(domain.phase_index(range[1])?, curve.back())?;
        let edge = Edge::new(&from, &to, Curve::NurbsCurve(curve)).ok()?;
        edge.is_geometric_consistent().then_some(edge)
    }
}

/// Split a finite intersection at every angular arrangement event in every
/// visited turn. Each piece spans exactly one global sector; the original
/// endpoint parameters are retained rather than re-inverting them.
#[expect(
    clippy::float_cmp,
    reason = "The final sector must reach the original finite parameter endpoint without gaps."
)]
pub(super) fn sector_ranges(domain: &Domain, range: [f64; 2]) -> Option<Vec<(usize, [f64; 2])>> {
    let [start, end] = [
        domain.motion.azimuth_at_parameter(range[0])?,
        domain.motion.azimuth_at_parameter(range[1])?,
    ];
    let mut pieces = Vec::new();
    let mut cursor = range[0];
    for turn in 0..domain.turns {
        let offset = num_traits::ToPrimitive::to_f64(&turn)? * TAU;
        for (sector, pair) in domain.phases.windows(2).enumerate() {
            let a = offset + pair[0];
            let b = offset + pair[1];
            if b <= start + domain.angular_roundoff || a >= end - domain.angular_roundoff {
                continue;
            }
            // All true finite endpoints were inserted in the global event
            // set. Any partially covered sector signals a missing event.
            if a < start - domain.angular_roundoff || b > end + domain.angular_roundoff {
                return None;
            }
            let to = if (b - end).abs() <= domain.angular_roundoff {
                range[1]
            } else {
                domain
                    .motion
                    .parameter_at_azimuth(b.min(domain.motion.angle_rad().abs()))?
            };
            if to <= cursor
                || domain.phase_index(cursor)? != sector
                || domain.phase_index(to)? != (sector + 1) % domain.sectors()
            {
                return None;
            }
            pieces.push((sector, [cursor, to]));
            cursor = to;
        }
    }
    (cursor == range[1] && !pieces.is_empty()).then_some(pieces)
}

/// Exact circular arc in the common stock frame. Its rational control net
/// is built from the known angular interval, avoiding a three-point fit at
/// very narrow but physically distinct arrangement events.
pub(super) fn rim_edge(
    domain: &Domain,
    vertices: &mut Vertices,
    station: usize,
    sector: usize,
) -> Option<Edge> {
    let [a, b] = [domain.phases[sector], domain.phases[sector + 1]];
    let [radius, z] = domain.stock[station];
    let start = domain.point([radius, z], a);
    let end = domain.point([radius, z], b);
    let mid = domain.point([radius / ((b - a) * 0.5).cos(), z], f64::midpoint(a, b));
    let weight = ((b - a) * 0.5).cos();
    let control = vec![
        start.to_homogeneous(),
        mid.to_homogeneous() * weight,
        end.to_homogeneous(),
    ];
    let curve = NurbsCurve::new(BsplineCurve::new(KnotVector::bezier_knot(2), control).ok()?);
    let v0 = vertices.vertex(sector, start)?;
    let v1 = vertices.vertex((sector + 1) % domain.sectors(), end)?;
    let edge = Edge::new(&v0, &v1, Curve::NurbsCurve(curve)).ok()?;
    edge.is_geometric_consistent().then_some(edge)
}
