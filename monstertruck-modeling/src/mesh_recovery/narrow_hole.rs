//! Bounded cancellation of a cap and its matching interior host wire.
//!
//! The surviving carrier is unchanged. The bounds apply to the local
//! winding domains of the rim, not to global solid occupancy.
use crate::{BoundedCurve, Curve, Plane, Point3, Shell, Surface, Vector3};
use monstertruck_core::interval::Interval as I;
use monstertruck_geometry::{
    IntervalBezierSpan, RationalControlBounds, prelude::TryIntoHomogeneousBsplineCurve,
    proof_interval_bezier_spans,
};
use monstertruck_topology::{compress::CompressedShell, shell::ShellCondition};
use std::collections::BTreeMap;

type Triple = [I; 3];
type Compressed = CompressedShell<Point3, Curve, Surface>;

/// A local cap cancellation with explicit geometric and topological evidence.
#[derive(Debug)]
pub struct NarrowHoleClosure {
    /// Shell with the cap and exactly one host interior wire removed.
    pub shell: Shell,
    /// Original cap face index.
    pub cap_face: usize,
    /// Original host face index.
    pub host_face: usize,
    /// Original interior wire index on the host.
    pub host_wire: usize,
    /// Original shared rim edges removed.
    pub removed_edges: Vec<usize>,
    /// Bound for the cap's projected winding domain relative to the rim.
    pub cap_bound: f64,
    /// Bound for the host's filled winding domain relative to the rim.
    pub host_bound: f64,
    /// Conservative bidirectional local domain allowance.
    pub deviation_upper_bound: f64,
}

fn point(p: Point3) -> Triple { [p.x, p.y, p.z].map(I::point) }
fn vector(v: Vector3) -> Triple { [v.x, v.y, v.z].map(I::point) }
fn dot(a: Triple, b: Triple) -> I {
    (0..3).fold(I::point(0.0), |s, i| s.add_outward(a[i].mul_outward(b[i])))
}
fn cross(a: Triple, b: Triple) -> Triple {
    std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        a[j].mul_outward(b[k]).sub_outward(a[k].mul_outward(b[j]))
    })
}
fn norm(v: Triple) -> Option<f64> {
    v.into_iter()
        .fold(I::point(0.0), |s, x| s.add_outward(x.square()))
        .sqrt()
        .map(|x| x.hi)
}

struct Frame {
    origin: Triple,
    inverse: [Triple; 3],
    axis_lengths: [f64; 3],
    scale: f64,
}

impl Frame {
    fn new(origin: Point3, axes: [Vector3; 3]) -> Option<Self> {
        let [a, b, c] = axes.map(vector);
        let rows = [cross(b, c), cross(c, a), cross(a, b)];
        let det = dot(a, rows[0]);
        let mut inverse = rows;
        for row in &mut inverse {
            for x in row {
                *x = x.checked_div(det)?;
            }
        }
        let axis_lengths = [norm(a)?, norm(b)?, norm(c)?];
        let scale = norm(axis_lengths.map(I::point))?;
        Some(Self {
            origin: point(origin),
            inverse,
            axis_lengths,
            scale,
        })
    }

    fn local(&self, p: Triple) -> Triple {
        let relative = std::array::from_fn(|i| p[i].sub_outward(self.origin[i]));
        self.inverse.map(|row| dot(row, relative))
    }
}

fn subdivide(
    span: &IntervalBezierSpan,
    frame: &Frame,
    step: f64,
    depth: usize,
    boxes: &mut Vec<Triple>,
) -> Option<()> {
    let hull = RationalControlBounds::from_controls(&span.values)?.position;
    let local = frame.local(hull);
    if local.iter().any(|x| !x.finite()) {
        return None;
    }
    if local
        .iter()
        .zip(frame.axis_lengths)
        .all(|(x, l)| I::point(x.width()).scale(l).hi <= step)
    {
        if boxes.len() >= 32768 {
            return None;
        }
        boxes.push(local);
    } else {
        if depth == 0 {
            return None;
        }
        for half in span.split()? {
            subdivide(&half, frame, step, depth - 1, boxes)?;
        }
    }
    Some(())
}

fn chart_boxes(spans: &[IntervalBezierSpan], frame: &Frame, limit: f64) -> Option<Vec<Triple>> {
    let mut boxes = Vec::new();
    for span in spans {
        subdivide(span, frame, limit / 64.0, 16, &mut boxes)?;
    }
    (!boxes.is_empty()).then_some(boxes)
}

// At any longitudinal coordinate of a bounded winding domain, the domain
// lies between intersections with its boundary. Every such intersection is
// enclosed by a box containing that coordinate. The maximum transverse
// separation over overlapping boxes therefore bounds all of those slices.
fn slice_width(mut boxes: Vec<Triple>, axis: usize) -> f64 {
    boxes.sort_by(|a, b| a[axis].lo.total_cmp(&b[axis].lo));
    let transverse = 1 - axis;
    let mut width: f64 = 0.0;
    for (i, a) in boxes.iter().enumerate() {
        for b in &boxes[i..] {
            if b[axis].lo > a[axis].hi {
                break;
            }
            width = width.max(a[transverse].union(b[transverse]).width());
        }
    }
    width
}

fn planar_bound(spans: &[IntervalBezierSpan], plane: &Plane, limit: f64) -> Option<f64> {
    let frame = Frame::new(
        plane.origin(),
        [plane.axis_u(), plane.axis_v(), plane.normal()],
    )?;
    let boxes = chart_boxes(spans, &frame, limit)?;
    let residual = boxes.iter().map(|x| x[2].magnitude()).fold(0.0, f64::max);
    let u = I::point(slice_width(boxes.clone(), 1)).scale(frame.axis_lengths[0]);
    let v = I::point(slice_width(boxes, 0)).scale(frame.axis_lengths[1]);
    // The projected rim and original rim can differ along the third axis.
    let bound = I::point(u.hi.min(v.hi))
        .add_outward(I::point(residual).scale(frame.axis_lengths[2]))
        .hi;
    (bound.is_finite() && bound <= limit).then_some(bound)
}

fn toroidal_bound(spans: &[IntervalBezierSpan], surface: &Surface, limit: f64) -> Option<f64> {
    let Surface::Torus(torus) = surface else {
        return None;
    };
    let t = torus.transform();
    // Require the exact affine homogeneous row; signed zero is valid.
    if [t[(3, 0)], t[(3, 1)], t[(3, 2)]]
        .into_iter()
        .any(|w| w != 0.0)
        || (t[(3, 3)] - 1.0) != 0.0
    {
        return None;
    }
    let frame = Frame::new(
        Point3::new(t[(0, 3)], t[(1, 3)], t[(2, 3)]),
        [
            t.fixed_view::<3, 1>(0, 0).into_owned(),
            t.fixed_view::<3, 1>(0, 1).into_owned(),
            t.fixed_view::<3, 1>(0, 2).into_owned(),
        ],
    )?;
    let center = point(torus.entity().center());
    let major = I::point(torus.entity().large_radius());
    let minor = I::point(torus.entity().small_radius());
    if !major.finite() || !minor.finite() || major.lo <= 0.0 || minor.lo <= 0.0 {
        return None;
    }
    let boxes = chart_boxes(spans, &frame, limit)?;
    let boxes: Vec<_> = boxes
        .into_iter()
        .map(|p| std::array::from_fn::<_, 3, _>(|i| p[i].sub_outward(center[i])))
        .collect();
    let reference = [boxes[0][0].mid(), boxes[0][1].mid()];
    let mut sin_range = None::<I>;
    let mut residual: f64 = 0.0;
    for [x, y, z] in boxes {
        // A common open angular half-plane excludes periodic wrapping.
        if x.scale(reference[0]).add_outward(y.scale(reference[1])).lo <= 0.0 {
            return None;
        }
        let rho = x.square().add_outward(y.square()).sqrt()?;
        // Work only on the unique outward meridian chart. In particular
        // reject the reflected branch of a spindle torus.
        if rho.lo <= major.hi || rho.lo <= minor.sub_outward(major).hi {
            return None;
        }
        let d = rho
            .sub_outward(major)
            .square()
            .add_outward(z.square())
            .sqrt()?;
        let sin = z.checked_div(d)?;
        sin_range = Some(sin_range.map_or(sin, |r| r.union(sin)));
        residual = residual.max(d.sub_outward(minor).magnitude());
    }
    let sin = sin_range?;
    if sin.magnitude() >= 1.0 {
        return None;
    }
    // asin is Lipschitz on this interval with constant 1/min(cos v).
    let min_cos = I::point(1.0)
        .sub_outward(I::point(sin.magnitude()).square())
        .sqrt()?
        .lo;
    let v_span = I::point(sin.width()).checked_div(I::point(min_cos))?;
    // At fixed longitude, the meridian derivative has length minor radius.
    // The affine frame's Frobenius norm bounds all transformed distances.
    let bound = v_span
        .mul_outward(minor)
        .add_outward(I::point(residual))
        .scale(frame.scale)
        .hi;
    (bound.is_finite() && bound <= limit).then_some(bound)
}

fn rim_spans(original: &Compressed, edges: &[usize]) -> Option<Vec<IntervalBezierSpan>> {
    let mut spans = Vec::new();
    for &i in edges {
        let edge = original.edges.get(i)?;
        if edge.curve.front() != original.vertices[edge.vertices.0]
            || edge.curve.back() != original.vertices[edge.vertices.1]
        {
            return None;
        }
        let net = edge.curve.try_into_homogeneous_bspline_curve()?;
        spans.extend(proof_interval_bezier_spans(&net)?);
    }
    Some(spans)
}

type EdgeUses = BTreeMap<usize, Vec<(usize, usize, bool)>>;

fn edge_uses(original: &Compressed) -> EdgeUses {
    let mut uses = BTreeMap::<usize, Vec<(usize, usize, bool)>>::new();
    for (fi, face) in original.faces.iter().enumerate() {
        for (wi, wire) in face.boundaries.iter().enumerate() {
            for edge in wire {
                uses.entry(edge.index).or_default().push((
                    fi,
                    wi,
                    edge.orientation == face.orientation,
                ));
            }
        }
    }
    uses
}

/// Cancel a planar cap sharing an entire interior host wire.
///
/// The host is a plane or locally nonwrapping torus chart. The input must
/// use the native recovery convention of exterior wire first. No other curves,
/// carriers or vertices are modified. Both winding domains must fit inside
/// the explicit additional deviation budget relative to their common rim.
///
/// This is a local repair hypothesis, not a proof of global solid occupancy.
/// Independently validate the repaired solid and reserve the reported budget.
#[must_use = "inspect the repaired shell and reserve its geometric allowance"]
pub fn close_narrow_host_hole(shell: &Shell, limit: f64) -> Option<NarrowHoleClosure> {
    if !limit.is_finite()
        || limit <= 0.0
        || shell.shell_condition() != ShellCondition::Closed
        || !shell.singular_vertices().is_empty()
    {
        return None;
    }
    let original = shell.compress();
    let components = shell.connected_components().len();
    let uses = edge_uses(&original);
    for (cap, face) in original.faces.iter().enumerate() {
        let Surface::Plane(plane) = &face.surface else {
            continue;
        };
        let [wire] = face.boundaries.as_slice() else {
            continue;
        };
        let Some(first) = wire.first() else {
            continue;
        };
        let Some(&(host, inner, _)) = uses.get(&first.index)?.iter().find(|x| x.0 != cap) else {
            continue;
        };
        if inner == 0
            || !matches!(
                original.faces[host].surface,
                Surface::Plane(_) | Surface::Torus(_)
            )
        {
            continue;
        }
        let host_wire = &original.faces[host].boundaries[inner];
        let mut removed_edges: Vec<_> = wire.iter().map(|e| e.index).collect();
        removed_edges.sort_unstable();
        let mut other: Vec<_> = host_wire.iter().map(|e| e.index).collect();
        other.sort_unstable();
        if removed_edges != other
            || removed_edges.windows(2).any(|w| w[0] == w[1])
            || !removed_edges.iter().all(|i| {
                let u = &uses[i];
                u.len() == 2
                    && u[0].2 != u[1].2
                    && u.iter().any(|x| x.0 == cap && x.1 == 0)
                    && u.iter().any(|x| x.0 == host && x.1 == inner)
            })
        {
            continue;
        }
        let Some(spans) = rim_spans(&original, &removed_edges) else {
            continue;
        };
        let Some(cap_bound) = planar_bound(&spans, plane, limit) else {
            continue;
        };
        let host_bound = match &original.faces[host].surface {
            Surface::Plane(p) => planar_bound(&spans, p, limit),
            s => toroidal_bound(&spans, s, limit),
        };
        let Some(host_bound) = host_bound else {
            continue;
        };
        let bound = I::point(cap_bound).add_outward(I::point(host_bound)).hi;
        if bound > limit {
            continue;
        }
        let mut candidate = original.clone();
        candidate.faces[host].boundaries.remove(inner);
        candidate.faces.remove(cap);
        if let Some(ids) = &mut candidate.face_stable_ids {
            ids.remove(cap);
        }
        candidate.compact_unused_topology().ok()?;
        if candidate.edges.len().checked_add(removed_edges.len())? != original.edges.len() {
            continue;
        }
        let Ok(repaired) = Shell::extract(candidate) else {
            continue;
        };
        if repaired.shell_condition() != ShellCondition::Closed
            || !repaired.singular_vertices().is_empty()
            || repaired.connected_components().len() != components
            || !repaired[host - usize::from(cap < host)].is_geometric_consistent()
        {
            continue;
        }
        return Some(NarrowHoleClosure {
            shell: repaired,
            cap_face: cap,
            host_face: host,
            host_wire: inner,
            removed_edges,
            cap_bound,
            host_bound,
            deviation_upper_bound: bound,
        });
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Line;

    fn rectangle(width: f64) -> Vec<IntervalBezierSpan> {
        let p = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, width, 0.0),
            Point3::new(0.0, width, 0.0),
        ];
        (0..4)
            .flat_map(|i| {
                let curve = Curve::Line(Line(p[i], p[(i + 1) % 4]));
                proof_interval_bezier_spans(&curve.try_into_homogeneous_bspline_curve().unwrap())
                    .unwrap()
            })
            .collect()
    }

    #[test]
    fn narrow_domain_bound_depends_on_width_not_length() {
        let plane = Plane::new(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        );
        let bound = planar_bound(&rectangle(0.001), &plane, 0.01).unwrap();
        assert!((0.001..0.002).contains(&bound));
        assert!(planar_bound(&rectangle(0.02), &plane, 0.01).is_none());
    }
}
