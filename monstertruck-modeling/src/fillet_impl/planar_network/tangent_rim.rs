//! Orthogonal tangent cap-rim treatments: exact straight cylinders and
//! circular tori for rounds, planes and cones for chamfers. Each original
//! wire vertex owns one shared meridian.
//! This is a local analytic construction; full solid interference and source
//! equivalence are separate admission obligations.
use super::{ANGULAR, Incidence, certify_generated_face, line_axis, orient};
use crate::{Curve, Edge, EdgeId, Face, Shell, Surface, Vertex, VertexId, Wire, builder};
use monstertruck_geometry::{
    analytic_carrier::{AnalyticSupport, CarrierDomainRelation},
    analytic_curve_incidence::{CircularArcFrame, certify_circular_arc_coverage},
    prelude::*,
};
use rustc_hash::{FxHashMap as Map, FxHashSet as Set};

mod open_rim;

#[derive(Clone, Copy)]
enum Side {
    Planar {
        outward: Vector3,
    },
    Circular {
        center: Point3,
        radius: f64,
        sense: f64,
    },
}

impl Side {
    fn outward(self, point: Point3) -> Vector3 {
        match self {
            Self::Planar { outward } => outward,
            Self::Circular {
                center,
                radius,
                sense,
            } => (point - center) * (sense / radius),
        }
    }

    fn cap_curve(self, edge: &Edge, radius: f64) -> Curve {
        let transform = match self {
            Self::Planar { outward } => Matrix4::from_translation(-outward * radius),
            Self::Circular {
                center,
                radius: original,
                sense,
            } => {
                Matrix4::from_translation(center.to_vec())
                    * Matrix4::from_scale((sense.mul_add(-radius, original)) / original)
                    * Matrix4::from_translation(-center.to_vec())
            }
        };
        edge.oriented_curve().transformed(transform)
    }

    fn round_surface(self, cap: &Edge, normal: Vector3, offset: f64) -> Option<Surface> {
        match self {
            Self::Planar { .. } => {
                let start = cap.front().point();
                let end = cap.back().point();
                let axis = (end - start).normalize();
                let mut surface =
                    Surface::Revolution(Processor::new(RevolutionSurface::by_revolution(
                        Curve::Line(Line(start, end)),
                        start - normal * offset,
                        axis,
                    )));
                if surface.normal(0.5, 0.0).dot(normal) < 0.0 {
                    surface.invert();
                }
                Some(surface)
            }
            Self::Circular {
                center,
                radius: original,
                sense,
            } => {
                let radius = offset.abs();
                let major = sense.mul_add(-offset, original);
                // A ring torus has a regular, globally oriented support.
                if major <= radius + KERNEL_EPSILON {
                    return None;
                }
                let x = (cap.front().point() - center).normalize();
                let y = normal.cross(x).normalize();
                let transform = Matrix4::from_cols(
                    x.extend(0.0),
                    y.extend(0.0),
                    normal.extend(0.0),
                    (center - normal * offset).to_homogeneous(),
                );
                let torus = Torus::new(Point3::origin(), major, radius).ok()?;
                let mut surface = Surface::Torus(Processor::with_transform(torus, transform));
                if offset < 0.0 {
                    surface.invert();
                }
                Some(surface)
            }
        }
    }
    fn chamfer_surface(self, cap: &Edge, side: &Edge, normal: Vector3) -> Option<Surface> {
        let start = cap.front().point();
        let other = side.front().point();
        let mut surface = match self {
            Self::Planar { .. } => Surface::Plane(Plane::new(start, cap.back().point(), other)),
            Self::Circular { center, .. } => {
                // Revolve the actual finite straight meridian about the
                // original certified circular carrier axis.
                Surface::Revolution(Processor::new(RevolutionSurface::by_revolution(
                    Curve::Line(Line(start, other)),
                    center,
                    normal,
                )))
            }
        };
        // In both convex and reentrant cases the outward bevel normal
        // has a positive component along the oriented cap normal.
        let alignment = surface.normal(0.5, 0.0).dot(normal);
        if !alignment.is_finite() || alignment.abs() <= ANGULAR {
            return None;
        }
        if alignment < 0.0 {
            surface.invert();
        }
        Some(surface)
    }
}

/// A carrier-bound chamfer associates its first setback with the planar
/// cap, independently of cap orientation and shell traversal order.
#[derive(Clone, Copy)]
pub(super) enum RimProfile {
    Round,
    Chamfer,
    CarrierChamfer {
        cap_normal: Vector3,
        side_setback: f64,
    },
}

#[derive(Clone, Copy)]
struct RimOffsets {
    cap: f64,
    side: f64,
    round: bool,
}

impl RimProfile {
    fn offsets(self, size: f64, normal: Vector3, convex: bool) -> Option<RimOffsets> {
        let side = match self {
            Self::Round | Self::Chamfer => size,
            Self::CarrierChamfer {
                cap_normal,
                side_setback,
            } => {
                if !cap_normal.magnitude().near(&1.0)
                    || cap_normal.cross(normal).magnitude() > ANGULAR
                {
                    return None;
                }
                side_setback
            }
        };
        if !side.is_finite() || side <= KERNEL_EPSILON {
            return None;
        }
        let sign = if convex { 1.0 } else { -1.0 };
        Some(RimOffsets {
            cap: size * sign,
            side: side * sign,
            round: matches!(self, Self::Round),
        })
    }
}

struct RimEdge {
    edge: Edge,
    side_face: usize,
    side: Side,
    convex: bool,
}

/// Determine whether the complete directed cap edge bounds a convex rim or
/// a reentrant shoulder, using the certified line/circle carrier tangent.
fn rim_convexity(edge: &Edge, side: Side, normal: Vector3) -> Option<bool> {
    let curve = edge.oriented_curve();
    let (start, end) = curve.range_tuple();
    // The directed cap wire's outside conormal equals the side's
    // physical outward normal at convex rims and its negative at
    // reentrant shoulders. Both must agree over the complete edge.
    let initial = curve.derivative(start);
    let magnitude = initial.magnitude();
    if !magnitude.is_finite() || magnitude <= KERNEL_EPSILON {
        return None;
    }
    let convex = initial
        .normalize()
        .cross(normal)
        .dot(side.outward(edge.front().point()))
        > 0.0;
    let sense = if convex { 1.0 } else { -1.0 };
    for (t, vertex) in [(start, edge.front()), (end, edge.back())] {
        let tangent = curve.derivative(t);
        let magnitude = tangent.magnitude();
        let residual =
            (tangent.normalize().cross(normal) - side.outward(vertex.point()) * sense).magnitude();
        if !magnitude.is_finite()
            || magnitude <= KERNEL_EPSILON
            || !residual.is_finite()
            || residual > ANGULAR
        {
            return None;
        }
    }
    Some(convex)
}

impl RimEdge {
    fn new(
        shell: &Shell,
        incidence: &Incidence,
        edge: Edge,
        cap: usize,
        normal: Vector3,
    ) -> std::result::Result<Self, &'static str> {
        let source = incidence
            .edges
            .get(&edge.id())
            .ok_or("rim edge absent from incidence")?;
        let [first, second] = source.uses.as_slice() else {
            return Err("rim edge is not two-manifold");
        };
        if first.forward == second.forward || first.face == second.face {
            return Err("inconsistent rim coedge orientation");
        }
        let side_face = if first.face == cap {
            second.face
        } else if second.face == cap {
            first.face
        } else {
            return Err("rim edge not incident to the planar cap");
        };
        let surface = shell
            .get(side_face)
            .ok_or("missing rim side face")?
            .oriented_surface();
        let carrier = crate::geometry::analytic_carrier(&surface)
            .ok_or("rim side surface has no typed analytic carrier")?;
        let curve = edge.curve();
        let side_incidence =
            crate::certify_analytic_curve_on_surface(&curve, &surface, KERNEL_EPSILON);
        let cap_incidence =
            crate::certify_analytic_curve_on_surface(&curve, &shell[cap].surface(), KERNEL_EPSILON);
        if !side_incidence.is_proven() || !cap_incidence.is_proven() {
            return Err(match curve {
                Curve::ParameterCurve(_) => "rim parameter curve lacks certified incidence",
                Curve::Intersection(_) => "rim projected intersection lacks certified incidence",
                _ if !side_incidence.is_proven() => {
                    "rim spatial curve lacks certified side incidence"
                }
                _ => "rim spatial curve lacks certified cap incidence",
            });
        }
        let sign = if carrier.positive_orientation() {
            1.0
        } else {
            -1.0
        };
        let point = edge.front().point();
        let side = match carrier.support() {
            AnalyticSupport::Plane {
                normal: outward, ..
            } => {
                line_axis(&edge).ok_or("planar rim edge is not straight")?;
                let outward = outward * sign;
                if normal.dot(outward).abs() > ANGULAR {
                    return Err("planar rim carriers are not orthogonal");
                }
                Side::Planar { outward }
            }
            AnalyticSupport::Cylinder {
                origin,
                axis,
                radius: original,
            } => {
                if normal.cross(axis).magnitude() > ANGULAR {
                    return Err("rim cap is not perpendicular to cylinder axis");
                }
                let center = origin + axis * (point - origin).dot(axis);
                let frame = CircularArcFrame::new(center, normal, original, point, KERNEL_EPSILON)
                    .ok_or("invalid circular rim frame")?;
                let rational = NurbsCurve::new(
                    edge.oriented_curve()
                        .try_into_homogeneous_bspline_curve()
                        .ok_or("rim arc has no exact rational representation")?,
                );
                certify_circular_arc_coverage(&rational, frame)
                    .ok_or("rim arc lacks complete circular coverage certificate")?;
                Side::Circular {
                    center,
                    radius: original,
                    sense: sign,
                }
            }
            _ => return Err("unsupported curved rim side carrier"),
        };
        let convex = rim_convexity(&edge, side, normal)
            .ok_or("rim tangent does not determine consistent convexity")?;
        Ok(Self {
            edge,
            side_face,
            side,
            convex,
        })
    }
}

struct Junction {
    cap: Vertex,
    side: Vertex,
    meridian: Edge,
}

fn tangent_junction(
    previous: &RimEdge,
    next: &RimEdge,
    normal: Vector3,
    offsets: RimOffsets,
) -> Option<Junction> {
    let vertex = next.edge.front();
    if previous.edge.back() != vertex {
        return None;
    }
    let point = vertex.point();
    let outward = next.side.outward(point);
    if (previous.side.outward(point) - outward).magnitude() > ANGULAR {
        return None;
    }
    let cap = Vertex::new(point - outward * offsets.cap);
    let side = Vertex::new(point - normal * offsets.side);
    let meridian = if offsets.round {
        let center = point - (outward + normal) * offsets.cap;
        let middle = center + (outward + normal) * (offsets.cap * std::f64::consts::FRAC_1_SQRT_2);
        builder::try_circle_arc(&cap, &side, middle).ok()?
    } else {
        builder::line(&cap, &side)
    };
    Some(Junction {
        cap,
        side,
        meridian,
    })
}

fn junctions(rim: &[RimEdge], normal: Vector3, offsets: RimOffsets) -> Option<Vec<Junction>> {
    let mut seen = Set::default();
    rim.iter()
        .enumerate()
        .map(|(i, edge)| {
            if !seen.insert(edge.edge.front().id()) {
                return None;
            }
            tangent_junction(&rim[(i + rim.len() - 1) % rim.len()], edge, normal, offsets)
        })
        .collect()
}

// A terminal plane that is not radial changes the azimuth of the offset
// rail's endpoint. Preserve the directed source arc, including major arcs,
// while constructing its exact new circle between the terminal junctions.
fn circular_rail(
    rim: &RimEdge,
    center: Point3,
    radius: f64,
    normal: Vector3,
    start: &Vertex,
    end: &Vertex,
    original_center: Point3,
    original_radius: f64,
) -> Option<Curve> {
    let source_start = rim.edge.front().point();
    let source_end = rim.edge.back().point();
    let frame = CircularArcFrame::new(
        original_center,
        normal,
        original_radius,
        source_start,
        KERNEL_EPSILON,
    )?;
    let source = NurbsCurve::new(
        rim.edge
            .oriented_curve()
            .try_into_homogeneous_bspline_curve()?,
    );
    let coverage = certify_circular_arc_coverage(&source, frame)?;
    let signed = if coverage.forward {
        coverage.sweep_rad
    } else {
        -coverage.sweep_rad
    };
    let ray = |p: Point3, c: Point3| {
        let d = p - c;
        let radial = d - normal * d.dot(normal);
        radial.normalize()
    };
    let a = ray(start.point(), center);
    let b = ray(end.point(), center);
    let angle = |x: Vector3, y: Vector3| normal.dot(x.cross(y)).atan2(x.dot(y));
    let sweep = signed + angle(ray(source_end, original_center), b)
        - angle(ray(source_start, original_center), a);
    if !sweep.is_finite() || sweep * signed <= 0. || sweep.abs() > std::f64::consts::TAU + ANGULAR {
        return None;
    }
    let rational = monstertruck_geometry::analytic_conic::affine_arc(
        center,
        a * radius,
        normal.cross(a) * radius,
        sweep.clamp(-std::f64::consts::TAU, std::f64::consts::TAU),
    )?;
    if (rational.front() - start.point()).magnitude() > KERNEL_EPSILON
        || (rational.back() - end.point()).magnitude() > KERNEL_EPSILON
    {
        return None;
    }
    let frame = CircularArcFrame::new(center, normal, radius, start.point(), KERNEL_EPSILON)?;
    certify_circular_arc_coverage(&rational, frame)?;
    Some(Curve::NurbsCurve(rational))
}

struct Patch {
    cap: Edge,
    side: Edge,
    face: Face,
}

impl Patch {
    fn new(
        rim: &RimEdge,
        start: &Junction,
        end: &Junction,
        normal: Vector3,
        offsets: RimOffsets,
    ) -> Option<Self> {
        if let Side::Circular {
            radius: original,
            sense,
            ..
        } = rim.side
        {
            let contact_radius = sense.mul_add(-offsets.cap, original);
            // Reject collapsed/reversed cap arcs, and spindle round patches.
            let minimum = if offsets.round {
                offsets.cap.abs()
            } else {
                0.0
            };
            if contact_radius <= minimum + KERNEL_EPSILON {
                return None;
            }
        }
        let mut cap_curve = rim.side.cap_curve(&rim.edge, offsets.cap);
        let mut side_curve = rim
            .edge
            .oriented_curve()
            .transformed(Matrix4::from_translation(-normal * offsets.side));
        let matches = |curve: &Curve, a: &Vertex, b: &Vertex| {
            (curve.front() - a.point()).magnitude() <= KERNEL_EPSILON
                && (curve.back() - b.point()).magnitude() <= KERNEL_EPSILON
        };
        if let Side::Circular {
            center,
            radius,
            sense,
        } = rim.side
        {
            if !matches(&cap_curve, &start.cap, &end.cap) {
                cap_curve = circular_rail(
                    rim,
                    center,
                    sense.mul_add(-offsets.cap, radius),
                    normal,
                    &start.cap,
                    &end.cap,
                    center,
                    radius,
                )?;
            }
            if !matches(&side_curve, &start.side, &end.side) {
                side_curve = circular_rail(
                    rim,
                    center - normal * offsets.side,
                    radius,
                    normal,
                    &start.side,
                    &end.side,
                    center,
                    radius,
                )?;
            }
        }
        let cap = Edge::new(&start.cap, &end.cap, cap_curve).ok()?;
        let side = Edge::new(&start.side, &end.side, side_curve).ok()?;
        let surface = if offsets.round {
            rim.side.round_surface(&cap, normal, offsets.cap)?
        } else {
            rim.side.chamfer_surface(&cap, &side, normal)?
        };
        let wire = Wire::from(vec![
            cap.inverse(),
            start.meridian.clone(),
            side.clone(),
            end.meridian.inverse(),
        ]);
        let face = Face::new(vec![wire], surface).ok()?;
        certify_generated_face(&face).then_some(Self { cap, side, face })
    }
}

/// The old side generators must each be a complete straight segment whose
/// new terminal vertex lies strictly inside its original finite extent.
fn trim_generators(
    incidence: &Incidence,
    rim: &[RimEdge],
    junctions: &[Junction],
    selected: &Set<EdgeId>,
    normal: Vector3,
    offset: f64,
    closed: bool,
) -> Option<Map<EdgeId, Edge>> {
    let mut replacements = Map::default();
    let mut vertices = rim
        .iter()
        .zip(junctions)
        .map(|(edge, junction)| (edge.edge.front().id(), &junction.side))
        .collect::<Map<VertexId, _>>();
    if !closed {
        vertices.insert(rim.last()?.edge.back().id(), &junctions.last()?.side);
    }
    for (i, edge) in rim.iter().enumerate().skip(usize::from(!closed)) {
        let vertex = edge.edge.front();
        let prev = &rim[(i + rim.len() - 1) % rim.len()];
        for id in &incidence.at_vertex[&vertex.id()] {
            if selected.contains(id) {
                continue;
            }
            let original = &incidence.edges[id];
            if replacements.contains_key(id)
                || original.uses.len() != 2
                || original
                    .uses
                    .iter()
                    .any(|u| u.face != edge.side_face && u.face != prev.side_face)
            {
                return None;
            }
            let source = &original.edge;
            line_axis(source)?;
            let (other, at_front) = if source.absolute_front() == vertex {
                (source.absolute_back(), true)
            } else {
                (source.absolute_front(), false)
            };
            if vertices.contains_key(&other.id()) {
                return None;
            }
            let delta = other.point() - vertex.point();
            if delta.dot(-normal) * offset.signum() <= offset.abs() + KERNEL_EPSILON
                || delta.cross(normal).magnitude() > KERNEL_EPSILON
            {
                return None;
            }
            let replacement = if at_front {
                builder::line(vertices[&vertex.id()], other)
            } else {
                builder::line(other, vertices[&vertex.id()])
            };
            replacements.insert(*id, replacement);
        }
    }
    Some(replacements)
}

fn replace_faces(
    shell: &Shell,
    cap: usize,
    rim: &[RimEdge],
    patches: &[Patch],
    retained: &Map<EdgeId, Edge>,
    terminals: &Map<usize, Vec<Edge>>,
) -> Option<Shell> {
    let by_id = rim
        .iter()
        .zip(patches)
        .map(|(rim, patch)| (rim.edge.id(), (rim, patch)))
        .collect::<Map<_, _>>();
    let mut result = Vec::with_capacity(shell.len() + patches.len());
    for (index, face) in shell.iter().enumerate() {
        let mut changed = false;
        let mut boundaries = Vec::new();
        let mut inserted = Set::default();
        for wire in face.boundaries() {
            let edges = wire
                .iter()
                .map(|edge| {
                    let replacement = if let Some((rim, patch)) = by_id.get(&edge.id()) {
                        let rail = if index == cap {
                            &patch.cap
                        } else if index == rim.side_face {
                            &patch.side
                        } else {
                            return None;
                        };
                        orient(rail, edge.orientation() == rim.edge.orientation())
                    } else if let Some(replacement) = retained.get(&edge.id()) {
                        orient(replacement, edge.orientation())
                    } else {
                        return Some(edge.clone());
                    };
                    changed = true;
                    Some(replacement)
                })
                .collect::<Option<Vec<_>>>()?;
            let mut closed_wire = Vec::new();
            for (i, edge) in edges.iter().enumerate() {
                closed_wire.push(edge.clone());
                let next = &edges[(i + 1) % edges.len()];
                if edge.back() == next.front() {
                    continue;
                }
                // Every newly opened gap belongs to one actual terminal
                // face. Close it with the same section edge used by the
                // treatment patch, never by endpoint proximity.
                let mut matching = terminals.get(&index)?.iter().filter_map(|section| {
                    if section.front() == edge.back() && section.back() == next.front() {
                        Some(section.clone())
                    } else if section.back() == edge.back() && section.front() == next.front() {
                        Some(section.inverse())
                    } else {
                        None
                    }
                });
                let section = matching.next()?;
                if matching.next().is_some() || !inserted.insert(section.id()) {
                    return None;
                }
                closed_wire.push(section);
                changed = true;
            }
            boundaries.push(Wire::from(closed_wire));
        }
        if terminals
            .get(&index)
            .is_some_and(|sections| inserted.len() != sections.len())
        {
            return None;
        }
        if changed {
            let mut updated = Face::new(boundaries, face.oriented_surface()).ok()?;
            updated.set_stable_id(face.stable_id());
            if !updated.is_geometric_consistent() {
                return None;
            }
            result.push(updated);
        } else {
            result.push(face.clone());
        }
    }
    result.extend(patches.iter().map(|patch| patch.face.clone()));
    let result = Shell::from(result);
    result.check_solid_boundary().ok()?;
    Some(result)
}

/// A cap can be partitioned into arbitrary coplanar sectors (for
/// example by a revolution or sectional Boolean). Traverse its physical
/// support through shared, oppositely used edges, never through proximity.
fn cap_component(
    shell: &Shell,
    incidence: &Incidence,
    seed: usize,
    reference: &Surface,
) -> Option<Set<usize>> {
    let mut component = Set::default();
    component.insert(seed);
    let mut pending = vec![seed];
    while let Some(face) = pending.pop() {
        for edge in shell.get(face)?.edge_iter() {
            let [a, b] = incidence.edges.get(&edge.id())?.uses.as_slice() else {
                return None;
            };
            if a.forward == b.forward || a.face == b.face {
                return None;
            }
            let neighbor = if a.face == face {
                b.face
            } else if b.face == face {
                a.face
            } else {
                return None;
            };
            if component.contains(&neighbor) {
                continue;
            }
            let candidate = shell.get(neighbor)?.oriented_surface();
            if matches!(candidate, Surface::Plane(_))
                && crate::same_analytic_surface_domain(
                    reference,
                    &candidate,
                    KERNEL_EPSILON,
                    ANGULAR,
                ) == Some(CarrierDomainRelation::SameOrientation)
            {
                component.insert(neighbor);
                pending.push(neighbor);
            }
        }
    }
    Some(component)
}

/// Remove only internal partition coedges. Every surviving directed edge
/// must have exactly one incoming and one outgoing use at its vertex.
/// The result retains the actual original edge objects and identities.
fn cap_boundary(
    shell: &Shell,
    incidence: &Incidence,
    component: &Set<usize>,
    reference: &Surface,
) -> Option<Vec<Wire>> {
    let mut outgoing = Map::<VertexId, Edge>::default();
    let mut incoming = Set::default();
    let mut order = Vec::new();
    for (index, face) in shell.iter().enumerate() {
        if !component.contains(&index) {
            continue;
        }
        for edge in face.edge_iter() {
            let [a, b] = incidence.edges.get(&edge.id())?.uses.as_slice() else {
                return None;
            };
            if a.forward == b.forward || a.face == b.face {
                return None;
            }
            if component.contains(&a.face) && component.contains(&b.face) {
                continue;
            }
            if crate::certify_analytic_curve_on_surface(&edge.curve(), reference, KERNEL_EPSILON)
                .deviation_mm()
                .is_none()
            {
                return None;
            }
            let start = edge.front().id();
            let end = edge.back().id();
            if !incoming.insert(end) || outgoing.insert(start, edge).is_some() {
                return None;
            }
            order.push(start);
        }
    }
    if outgoing.is_empty()
        || incoming.len() != outgoing.len()
        || incoming.iter().any(|id| !outgoing.contains_key(id))
    {
        return None;
    }
    let mut boundaries = Vec::new();
    // Start loops in source face/edge order, not hash-table order.
    for start in order {
        if !outgoing.contains_key(&start) {
            continue;
        }
        let mut wire = Wire::new();
        let mut cursor = start;
        loop {
            let edge = outgoing.remove(&cursor)?;
            cursor = edge.back().id();
            wire.push_back(edge);
            if cursor == start {
                break;
            }
        }
        boundaries.push(wire);
    }
    outgoing.is_empty().then_some(boundaries)
}

struct CapRim {
    shell: Shell,
    cap: usize,
    normal: Vector3,
    wire: Wire,
}

fn cap_rim(
    shell: &Shell,
    incidence: &Incidence,
    seed: usize,
    selected: &Set<EdgeId>,
) -> Option<CapRim> {
    let reference = shell.get(seed)?.oriented_surface();
    let Surface::Plane(plane) = &reference else {
        return None;
    };
    let normal = plane.normal();
    let component = cap_component(shell, incidence, seed, &reference)?;
    let boundaries = if component.len() == 1 {
        shell[seed].boundaries()
    } else {
        cap_boundary(shell, incidence, &component, &reference)?
    };
    let mut candidates = boundaries.iter().filter_map(|wire| {
        let edges = wire.iter().collect::<Vec<_>>();
        let count = edges
            .iter()
            .filter(|edge| selected.contains(&edge.id()))
            .count();
        if count != selected.len() || !wire.is_closed() {
            return None;
        }
        if count == edges.len() {
            return Some(wire.clone());
        }
        let start = (0..edges.len()).find(|&i| {
            selected.contains(&edges[i].id())
                && !selected.contains(&edges[(i + edges.len() - 1) % edges.len()].id())
        })?;
        let path = (0..count)
            .map(|i| edges[(start + i) % edges.len()].clone())
            .collect::<Vec<_>>();
        path.iter()
            .all(|edge| selected.contains(&edge.id()))
            .then(|| Wire::from(path))
    });
    let wire = candidates.next()?;
    if candidates.next().is_some() {
        return None;
    }
    if component.len() == 1 {
        return Some(CapRim {
            shell: shell.clone(),
            cap: seed,
            normal,
            wire,
        });
    }

    // Only the cap component is replaced. In particular, do not round-trip
    // the whole shell through compressed topology and invalidate all edge
    // handles held by native callers.
    let first = *component.iter().min()?;
    let mut merged = Face::new(boundaries, reference).ok()?;
    merged.set_stable_id(shell[first].stable_id());
    if !merged.is_geometric_consistent() {
        return None;
    }
    let mut faces = Vec::with_capacity(shell.len() - component.len() + 1);
    let mut cap = None;
    for (index, face) in shell.iter().enumerate() {
        if index == first {
            cap = Some(faces.len());
            faces.push(merged.clone());
        } else if !component.contains(&index) {
            faces.push(face.clone());
        }
    }
    let shell = Shell::from(faces);
    shell.check_solid_boundary().ok()?;
    Some(CapRim {
        shell,
        cap: cap?,
        normal,
        wire,
    })
}

pub(super) fn try_tangent_rim(
    shell: &Shell,
    edges: &[Edge],
    sizes: &[f64],
    profile: RimProfile,
) -> Option<Shell> {
    construct_tangent_rim(shell, edges, sizes, profile).ok()
}

pub(super) fn construct_tangent_rim(
    shell: &Shell,
    edges: &[Edge],
    sizes: &[f64],
    profile: RimProfile,
) -> std::result::Result<Shell, &'static str> {
    let size = *sizes.first().ok_or("empty rim setback list")?;
    if !size.is_finite()
        || size <= KERNEL_EPSILON
        || edges.len() != sizes.len()
        || sizes
            .iter()
            .any(|r| !r.is_finite() || (r - size).abs() > KERNEL_EPSILON)
    {
        return Err("invalid or inconsistent tangent rim setbacks");
    }
    let selected = edges.iter().map(Edge::id).collect::<Set<_>>();
    if selected.len() != edges.len() {
        return Err("duplicate tangent rim edge");
    }
    let incidence = Incidence::new(shell);
    // Any complete cap rim is incident to the first selected edge.
    // Searching the connected carrier components is sufficient and avoids
    // scanning or normalizing unrelated faces.
    let mut candidates = incidence
        .edges
        .get(&edges.first().ok_or("empty rim selection")?.id())
        .ok_or("selected rim edge absent from shell")?
        .uses
        .iter()
        .filter_map(|use_| cap_rim(shell, &incidence, use_.face, &selected));
    let CapRim {
        shell,
        cap,
        normal,
        wire,
    } = candidates
        .next()
        .ok_or("selection is not a connected planar cap rim")?;
    if candidates.next().is_some() {
        return Err("ambiguous planar cap rim");
    }
    let incidence = Incidence::new(&shell);
    let rim = wire
        .iter()
        .map(|edge| RimEdge::new(&shell, &incidence, edge.clone(), cap, normal))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let convex = rim.first().ok_or("empty cap wire")?.convex;
    if rim.iter().any(|edge| edge.convex != convex) {
        return Err("mixed rim convexity");
    }
    let offsets = profile
        .offsets(size, normal, convex)
        .ok_or("invalid physical rim setbacks")?;
    if !wire.is_closed() {
        return open_rim::construct(&shell, &incidence, cap, &rim, &selected, normal, offsets);
    }
    let junctions = junctions(&rim, normal, offsets).ok_or("incompatible rim junctions")?;
    let retained = trim_generators(
        &incidence,
        &rim,
        &junctions,
        &selected,
        normal,
        offsets.side,
        true,
    )
    .ok_or("side generators do not span the requested rim offset")?;
    let patches = rim
        .iter()
        .enumerate()
        .map(|(i, edge)| {
            Patch::new(
                edge,
                &junctions[i],
                &junctions[(i + 1) % junctions.len()],
                normal,
                offsets,
            )
        })
        .collect::<Option<Vec<_>>>()
        .ok_or("generated rim patch failed analytic incidence")?;
    replace_faces(&shell, cap, &rim, &patches, &retained, &Map::default())
        .ok_or("replacement rim boundary is not a consistent closed shell")
}
