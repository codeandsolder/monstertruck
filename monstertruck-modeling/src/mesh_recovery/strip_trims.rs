//! Synchronize the segmentation of independently sampled, narrow planar
//! strips. A shared angular station is a subdivision instruction, not a
//! weld: the two curves retain separate positions, carriers and topology.
use super::sample_fit::fit_circle;
use crate::{
    BoundedCurve, Curve, Cut, Edge, Face, InnerSpace, KERNEL_EPSILON, NurbsCurve, ParametricCurve,
    Point3, Shell, Surface, Vector3, Wire, builder, geometry::analytic_carrier,
};
use monstertruck_core::interval::Interval;
use monstertruck_geometry::{
    IntervalBezierSpan, analytic_carrier::AnalyticSupport,
    analytic_curve_incidence::certify_nurbs_curve_on_support, certify_rational_curve_subdivision,
    prelude::TryIntoHomogeneousBsplineCurve, proof_interval_bezier_spans,
};
use monstertruck_topology::{EdgeId, shell::ShellCondition};
use rustc_hash::FxHashMap;

// The roundoff allowance is an exact power-of-two multiple of epsilon.
const PARALLEL_DOT_SLACK: f64 = 64.0 * f64::EPSILON;
const PARALLEL_DOT_MIN: f64 = 1.0 - PARALLEL_DOT_SLACK;

/// Independent physical and work limits for synchronizing narrow native strips.
#[derive(Clone, Copy, Debug)]
pub struct StripTrimOptions {
    /// Maximum radial deviation of the opposed curve from the reference circle.
    pub max_strip_width: f64,
    /// Maximum roundoff-induced two-sided change to any subdivided native curve.
    pub displacement_budget: f64,
    /// Maximum number of additional shared edges across the shell.
    pub max_added_edges: usize,
}

/// Complete native shell with the same faces and subdivided shared edges.
#[derive(Debug)]
pub struct SynchronizedStripTrims {
    /// New shell; the original is never edited.
    pub shell: Shell,
    /// Original face indices whose opposed chains have synchronized stations.
    pub faces: Vec<usize>,
    /// Number of original edges subdivided.
    pub split_edges: usize,
    /// Number of additional shared edges and vertices.
    pub added_edges: usize,
    /// Outward-rounded bound on the locus change, maximum over original edges.
    pub deviation_upper_bound: f64,
}

#[derive(Clone, Copy)]
struct Chart {
    center: Point3,
    axis: Vector3,
    radius: f64,
}

impl Chart {
    fn radial(self, p: Point3) -> Vector3 {
        let d = p - self.center;
        d - self.axis * d.dot(self.axis)
    }

    fn step(self, a: Point3, b: Point3) -> f64 {
        let (a, b) = (self.radial(a), self.radial(b));
        self.axis.dot(a.cross(b)).atan2(a.dot(b))
    }

    const fn support(self) -> AnalyticSupport {
        AnalyticSupport::Cylinder {
            origin: self.center,
            axis: self.axis,
            radius: self.radius,
        }
    }

    fn fit(chain: &[Edge], axis: Vector3) -> Option<Self> {
        let mut points = Vec::new();
        for edge in chain {
            let curve = edge.oriented_curve();
            let (a, b) = curve.range_tuple();
            points.extend([edge.front().point(), curve.evaluate(a.midpoint(b))]);
        }
        points.push(chain.last()?.back().point());
        let ids = (0..points.len()).collect::<Vec<_>>();
        let (center, radius) = fit_circle(&points, &ids, axis)?;
        let result = Self {
            center,
            axis,
            radius,
        };
        points
            .iter()
            .all(|&p| (result.radial(p).magnitude() - radius).abs() <= KERNEL_EPSILON)
            .then_some(result)
    }
}

fn cross(a: [Interval; 2], b: [Interval; 2]) -> Interval {
    a[0].mul_outward(b[1]).sub_outward(a[1].mul_outward(b[0]))
}

// For positive rational weights, angular derivative has the sign of
// cross((X,Y), (X',Y')) in homogeneous planar coordinates. Each term is
// bounded by the Bernstein convex hull of all coefficient pairings. Also
// keep the entire edge in the open hemisphere of its endpoint bisector;
// otherwise an endpoint angle difference could conceal a full revolution.
fn monotone_span(
    span: &IntervalBezierSpan,
    chart: Chart,
    axes: [Vector3; 2],
    depth: usize,
) -> bool {
    let controls = span
        .values
        .iter()
        .map(|p| {
            axes.map(|axis| {
                (0..3).fold(Interval::point(0.0), |sum, i| {
                    sum.add_outward(p[i].sub_outward(p[3].scale(chart.center[i])).scale(axis[i]))
                })
            })
        })
        .collect::<Vec<_>>();
    let positive = controls.iter().all(|p| p[0].lo > 0.0)
        && controls.windows(2).all(|pair| {
            let derivative = std::array::from_fn(|i| pair[1][i].sub_outward(pair[0][i]));
            controls.iter().all(|&p| cross(p, derivative).lo > 0.0)
        });
    positive
        || depth > 0
            && span.split().is_some_and(|children| {
                children
                    .iter()
                    .all(|child| monotone_span(child, chart, axes, depth - 1))
            })
}

fn certify_edge(edge: &Edge, chart: Chart, width: f64) -> Option<f64> {
    let a = edge.front().point();
    let b = edge.back().point();
    let step = chart.step(a, b);
    if !(0.0 < step && step < std::f64::consts::PI) {
        return None;
    }
    let bisector = (chart.radial(a).normalize() + chart.radial(b).normalize()).normalize();
    let axes = [bisector, chart.axis.cross(bisector)];
    let net = edge.oriented_curve().try_into_homogeneous_bspline_curve()?;
    if !certify_nurbs_curve_on_support(&NurbsCurve::new(net.clone()), chart.support(), width)
        .is_proven()
    {
        return None;
    }
    proof_interval_bezier_spans(&net)?
        .iter()
        .all(|span| monotone_span(span, chart, axes, 8))
        .then_some(step)
}

fn stations(chain: &[Edge], chart: Chart, width: f64) -> Option<Vec<f64>> {
    let mut result = vec![0.0];
    for edge in chain {
        let step = certify_edge(edge, chart, width)?;
        let next = *result.last()? + step;
        result.push(next);
    }
    (*result.last()? < std::f64::consts::TAU).then_some(result)
}

fn parameter_at_station(edge: &Edge, chart: Chart, station: f64) -> Option<f64> {
    let curve = edge.curve();
    let (a, b) = curve.range_tuple();
    let (mut lo, mut hi) = if edge.orientation() { (a, b) } else { (b, a) };
    let start = edge.front().point();
    for _ in 0..64 {
        let t = lo.midpoint(hi);
        if t <= lo.min(hi) || t >= lo.max(hi) {
            break;
        }
        if chart.step(start, curve.evaluate(t)) < station {
            lo = t;
        } else {
            hi = t;
        }
    }
    let t = lo.midpoint(hi);
    let error = (chart.step(start, curve.evaluate(t)) - station).abs() * chart.radius;
    (t > a && t < b && error <= KERNEL_EPSILON * 0.01).then_some(t)
}

type EdgeCuts = Vec<(Edge, Vec<f64>)>;

fn plan_chain(chain: &[Edge], own: &[f64], other: &[f64], chart: Chart) -> Option<EdgeCuts> {
    let margin = KERNEL_EPSILON / chart.radius;
    let mut result = Vec::with_capacity(chain.len());
    for (edge, range) in chain.iter().zip(own.windows(2)) {
        let mut cuts = Vec::new();
        for &station in other {
            if station > range[0] + margin && station < range[1] - margin {
                cuts.push(parameter_at_station(edge, chart, station - range[0])?);
            }
        }
        cuts.sort_by(f64::total_cmp);
        result.push((edge.absolute_clone(), cuts));
    }
    Some(result)
}

fn two_chains(face: &Face) -> Option<[Vec<Edge>; 2]> {
    let [wire] = face.absolute_boundaries().as_slice() else {
        return None;
    };
    let edges = wire.edge_iter().cloned().collect::<Vec<_>>();
    if edges.len() < 3 || edges.len() > 1024 {
        return None;
    }
    // A long curved segment can turn through a right angle without a
    // corner at its endpoint. Chord directions therefore depend on the
    // existing segmentation and cannot classify the two turnarounds.
    // Use oriented one-sided derivatives instead.
    let tangents = edges
        .iter()
        .map(|edge| {
            let curve = edge.oriented_curve();
            let (a, b) = curve.range_tuple();
            let first = curve.derivative(a);
            let last = curve.derivative(b);
            let lengths = [first.magnitude(), last.magnitude()];
            lengths
                .iter()
                .all(|l| l.is_finite() && *l > 0.0)
                .then(|| [first / lengths[0], last / lengths[1]])
        })
        .collect::<Option<Vec<_>>>()?;
    let cusps = (0..edges.len())
        .filter(|&i| {
            let incoming = tangents[(i + edges.len() - 1) % edges.len()][1];
            let outgoing = tangents[i][0];
            incoming.dot(outgoing) < 0.0
        })
        .collect::<Vec<_>>();
    let [a, b] = cusps.as_slice() else {
        return None;
    };
    let first = edges[*a..*b].to_vec();
    let second = edges[*b..]
        .iter()
        .chain(&edges[..*a])
        .rev()
        .map(Edge::inverse)
        .collect::<Vec<_>>();
    // Both paths retain the same existing endpoints; no new contact is inferred.
    (first.first()?.front() == second.first()?.front()
        && first.last()?.back() == second.last()?.back())
    .then_some([first, second])
}

type CylinderAxes = FxHashMap<EdgeId<Curve>, Vec<Vector3>>;

// The section of a cylinder by an oblique plane is generally an ellipse.
// Its circular chart is transverse to the cylinder axis, not the plane
// normal. Obtain that axis from the actual incident analytic surface.
fn adjacent_cylinder_axes(shell: &Shell) -> CylinderAxes {
    let mut result = CylinderAxes::default();
    for face in shell {
        let Some(carrier) = analytic_carrier(&face.surface()) else {
            continue;
        };
        let AnalyticSupport::Cylinder { axis, .. } = carrier.support() else {
            continue;
        };
        for edge in face.edge_iter() {
            let axes = result.entry(edge.id()).or_default();
            if !axes.iter().any(|a| a.dot(axis).abs() >= PARALLEL_DOT_MIN) {
                axes.push(axis);
            }
        }
    }
    result
}

fn plan_face(face: &Face, width: f64, adjacent: &CylinderAxes) -> Option<EdgeCuts> {
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    let chains = two_chains(face)?;
    for master in 0..2 {
        let mut axes = Vec::<Vector3>::new();
        for edge in &chains[master] {
            for &axis in adjacent.get(&edge.id()).into_iter().flatten() {
                if !axes.iter().any(|a| a.dot(axis).abs() >= PARALLEL_DOT_MIN) {
                    axes.push(axis);
                }
            }
        }
        // An actual planar circle is also an independent chart candidate.
        // Every proposed chart is checked against the entire master curve.
        if !axes
            .iter()
            .any(|a| a.dot(plane.normal()).abs() >= PARALLEL_DOT_MIN)
        {
            axes.push(plane.normal());
        }
        for axis in axes {
            let Some(mut chart) = Chart::fit(&chains[master], axis) else {
                continue;
            };
            let first = chains[master].first()?;
            if chart.step(first.front().point(), first.back().point()) < 0.0 {
                chart.axis = -chart.axis;
            }
            if width >= chart.radius || chart.radius <= KERNEL_EPSILON {
                continue;
            }
            if chains
                .iter()
                .flatten()
                .any(|e| (chart.radial(e.front().point()).magnitude() - chart.radius).abs() > width)
            {
                continue;
            }
            let Some(a) = stations(&chains[master], chart, KERNEL_EPSILON) else {
                continue;
            };
            let Some(b) = stations(&chains[1 - master], chart, width) else {
                continue;
            };
            if (a.last()? - b.last()?).abs() * chart.radius > KERNEL_EPSILON {
                continue;
            }
            let Some(mut cuts) = plan_chain(&chains[master], &a, &b, chart) else {
                continue;
            };
            let Some(other) = plan_chain(&chains[1 - master], &b, &a, chart) else {
                continue;
            };
            cuts.extend(other);
            if cuts.iter().any(|(_, cuts)| !cuts.is_empty()) {
                return Some(cuts);
            }
        }
    }
    None
}

fn split_edge(edge: &Edge, cuts: &[f64], budget: f64) -> Option<(Vec<Edge>, f64)> {
    let original = edge.curve().try_into_homogeneous_bspline_curve()?;
    let mut remainder = edge.curve();
    // A native line's Cut reparameterizes the child to [0,1]. Represent
    // that exact line as a degree-one NURBS for the same-domain proof.
    if matches!(remainder, Curve::Line(_)) {
        remainder = Curve::NurbsCurve(NurbsCurve::new(original.clone()));
    }
    let mut front = edge.absolute_front().clone();
    let mut pieces = Vec::new();
    for &t in cuts {
        let (a, b) = remainder.range_tuple();
        if !(a < t && t < b) {
            return None;
        }
        let vertex = builder::vertex(remainder.evaluate(t));
        let next = remainder.cut(t);
        let child = Edge::new(&front, &vertex, remainder).ok()?;
        if !child.is_geometric_consistent() {
            return None;
        }
        pieces.push(child);
        front = vertex;
        remainder = next;
    }
    let last = Edge::new(&front, edge.absolute_back(), remainder).ok()?;
    if !last.is_geometric_consistent() {
        return None;
    }
    pieces.push(last);
    let nets = pieces
        .iter()
        .map(|e| e.curve().try_into_homogeneous_bspline_curve())
        .collect::<Option<Vec<_>>>()?;
    let bound = certify_rational_curve_subdivision(&original, &nets)?;
    (bound <= budget).then_some((pieces, bound))
}

fn replace_face(face: &Face, replacements: &FxHashMap<EdgeId<Curve>, Vec<Edge>>) -> Option<Face> {
    if !face
        .edge_iter()
        .any(|edge| replacements.contains_key(&edge.id()))
    {
        return Some(face.clone());
    }
    let mut wires = Vec::new();
    for wire in face.absolute_boundaries() {
        let mut new = Vec::new();
        for edge in wire.edge_iter() {
            match replacements.get(&edge.id()) {
                Some(pieces) if edge.orientation() => new.extend(pieces.iter().cloned()),
                Some(pieces) => new.extend(pieces.iter().rev().map(Edge::inverse)),
                None => new.push(edge.clone()),
            }
        }
        wires.push(Wire::from(new));
    }
    let mut result = Face::new(wires, face.surface()).ok()?;
    result.set_stable_id(face.stable_id());
    if !face.orientation() {
        result.invert();
    }
    result.is_geometric_consistent().then_some(result)
}

/// Propose a topology-only resegmentation of narrow, radially monotone
/// planar strips.
///
/// Both opposed chains must lie on independently retained
/// curves in a common angular chart. Every cut is propagated to every
/// incident face, and the complete replacement curve partition is checked
/// by an outward-rounded rational subdivision certificate. Original
/// positions, face surfaces and orientation are retained. This is not a
/// solid or missing-domain proof.
///
/// A face with conflicting shared subdivision constraints is not claimed
/// synchronized. None indicates invalid limits, no eligible changes, or
/// a failed complete shell transaction.
#[must_use = "inspect the explicit resegmentation evidence"]
pub fn synchronize_planar_strip_trims(
    shell: &Shell,
    options: StripTrimOptions,
) -> Option<SynchronizedStripTrims> {
    if !options.max_strip_width.is_finite()
        || options.max_strip_width <= 0.0
        || !options.displacement_budget.is_finite()
        || options.displacement_budget <= 0.0
        || options.max_added_edges == 0
        || shell.shell_condition() != ShellCondition::Closed
    {
        return None;
    }
    let adjacent = adjacent_cylinder_axes(shell);
    let mut assigned = FxHashMap::<EdgeId<Curve>, Vec<f64>>::default();
    let mut replacements = FxHashMap::default();
    let mut faces = Vec::new();
    let mut added = 0usize;
    let mut deviation = 0.0_f64;
    for (index, face) in shell.iter().enumerate() {
        let Some(plan) = plan_face(face, options.max_strip_width, &adjacent) else {
            continue;
        };
        // Include unsplit edges in the assignment: another face may not
        // introduce an unmatched station into an accepted strip.
        if plan.iter().any(|(edge, cuts)| {
            assigned.get(&edge.id()).is_some_and(|old| {
                old.len() != cuts.len()
                    || old.iter().zip(cuts).any(|(&a, &b)| {
                        (edge.curve().evaluate(a) - edge.curve().evaluate(b)).magnitude()
                            > KERNEL_EPSILON * 0.01
                    })
            })
        }) {
            continue;
        }
        let mut pending = Vec::new();
        let mut count = 0usize;
        let mut bound = 0.0_f64;
        let mut valid = true;
        for (edge, cuts) in &plan {
            if cuts.is_empty() || assigned.contains_key(&edge.id()) {
                continue;
            }
            count = count.checked_add(cuts.len())?;
            if added.checked_add(count)? > options.max_added_edges {
                valid = false;
                break;
            }
            let Some((pieces, delta)) = split_edge(edge, cuts, options.displacement_budget) else {
                valid = false;
                break;
            };
            pending.push((edge.id(), pieces));
            bound = bound.max(delta);
        }
        if !valid {
            continue;
        }
        for (edge, cuts) in plan {
            assigned.entry(edge.id()).or_insert(cuts);
        }
        replacements.extend(pending);
        added += count;
        deviation = deviation.max(bound);
        faces.push(index);
    }
    if replacements.is_empty() {
        return None;
    }
    let output: Shell = shell
        .iter()
        .map(|f| replace_face(f, &replacements))
        .collect::<Option<Vec<_>>>()?
        .into_iter()
        .collect();
    if output.shell_condition() != ShellCondition::Closed || !output.singular_vertices().is_empty()
    {
        return None;
    }
    Some(SynchronizedStripTrims {
        shell: output,
        faces,
        split_edges: replacements.len(),
        added_edges: added,
        deviation_upper_bound: deviation,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Plane;

    fn point(theta: f64, height: f64) -> Point3 {
        // Circle through (-1,0) and (1,0), centered at (0,height).
        let radius = 1.0_f64.hypot(height);
        let alpha = (-height).atan2(1.0);
        let t = alpha + theta * (std::f64::consts::PI - 2.0 * alpha);
        Point3::new(radius * t.cos(), height + radius * t.sin(), 0.0)
    }

    fn strip_face() -> Result<(Face, [crate::Vertex; 4]), Box<dyn std::error::Error>> {
        let a = builder::vertex(Point3::new(1.0, 0.0, 0.0));
        let b = builder::vertex(Point3::new(-1.0, 0.0, 0.0));
        let c = builder::vertex(point(0.4, 0.0));
        let d = builder::vertex(point(0.6, 0.001));
        let wire = Wire::from(vec![
            builder::circle_arc::<Curve>(&a, &c, point(0.2, 0.0))?,
            builder::circle_arc::<Curve>(&c, &b, point(0.7, 0.0))?,
            builder::circle_arc::<Curve>(&b, &d, point(0.8, 0.001))?,
            builder::circle_arc::<Curve>(&d, &a, point(0.3, 0.001))?,
        ]);
        let face = Face::new(
            vec![wire],
            Surface::Plane(Plane::new(
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            )),
        )?;
        Ok((face, [a, b, c, d]))
    }

    #[test]
    fn subdivision_matches_oblique_sections_using_incident_cylinder_axis()
    -> Result<(), Box<dyn std::error::Error>> {
        use crate::{Matrix4, Transform, Transformed};
        let (face, _) = strip_face()?;
        // Shear the circular sections onto an oblique plane while
        // preserving their original transverse cylindrical coordinates.
        let shear = Matrix4::new(
            1.0, 0.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
        );
        let oblique = face.mapped(
            |p| shear.transform_point(*p),
            |c| {
                let mut c = c.clone();
                c.transform_by(shear);
                c
            },
            |s| {
                let mut s = s.clone();
                s.transform_by(shear);
                s
            },
        );
        let adjacent = oblique
            .edge_iter()
            .map(|edge| (edge.id(), vec![Vector3::unit_z()]))
            .collect::<CylinderAxes>();
        let plan = plan_face(&oblique, 0.01, &adjacent).ok_or("cylinder transverse chart")?;
        assert_eq!(plan.iter().map(|(_, cuts)| cuts.len()).sum::<usize>(), 2);
        for (edge, cuts) in plan {
            if !cuts.is_empty() {
                let (_, bound) =
                    split_edge(&edge, &cuts, 1.0e-9).ok_or("certified subdivisions")?;
                assert!(bound < 1.0e-9);
            }
        }
        Ok(())
    }

    #[test]
    fn subdivision_preserves_distinct_shared_trim_curves_at_matched_radial_stations()
    -> Result<(), Box<dyn std::error::Error>> {
        let (face, [a, b, c, d]) = strip_face()?;
        let shell: Shell = [face.clone(), face.inverse()].into_iter().collect();
        assert_eq!(shell.shell_condition(), ShellCondition::Closed);
        let result = synchronize_planar_strip_trims(
            &shell,
            StripTrimOptions {
                max_strip_width: 0.01,
                displacement_budget: 1.0e-9,
                max_added_edges: 16,
            },
        )
        .ok_or("synchronized strip")?;
        assert_eq!(result.split_edges, 2);
        assert_eq!(result.added_edges, 2);
        assert_eq!(result.shell.len(), 2);
        assert_eq!(result.shell.shell_condition(), ShellCondition::Closed);
        assert!(result.deviation_upper_bound < 1.0e-9);
        let wire = result.shell[0].boundaries().remove(0);
        let vertices = wire.vertex_iter().map(|v| v.point()).collect::<Vec<_>>();
        assert_eq!(vertices.len(), 6);
        for original in [a, c, b, d] {
            assert!(wire.vertex_iter().any(|v| v == original));
        }
        let edge_uses = result
            .shell
            .edge_iter()
            .fold(FxHashMap::default(), |mut m, e| {
                *m.entry(e.id()).or_insert(0usize) += 1;
                m
            });
        assert_eq!(edge_uses.len(), 6);
        assert!(edge_uses.values().all(|&count| count == 2));
        Ok(())
    }
}
