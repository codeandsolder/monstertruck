//! An interrupted orthogonal circular cap rim is bounded by the actual
//! terminal faces, not artificial radial meridian planes. Use a single
//! transaction to replace both rails, shorten the original terminal edges,
//! and share the certified section with the unchanged planar carrier.
use super::{
    ANGULAR, Angle, Array, BoundedCurve, Curve, CurveScalarFunction, Edge, EdgeId, EuclideanSpace,
    Incidence, InnerSpace, Junction, KERNEL_EPSILON, Map, ParametricCurve, ParametricSurface,
    ParametricSurface3D, Patch, Point3, RimEdge, RimOffsets, Set, Shell, Side, Surface,
    SurfaceScalarFunction, Vector3, Vertex, builder, line_axis, replace_faces, tangent_junction,
    trim_generators,
};
use monstertruck_geometry::analytic_torus_plane_section::TorusPlaneSection;
use std::f64::consts::{PI, TAU};

struct Terminal {
    face: usize,
    junction: Junction,
    replacements: [(EdgeId, Edge); 2],
}

fn other_vertex(edge: &Edge, vertex: &Vertex) -> Option<(Vertex, bool)> {
    if edge.absolute_front() == vertex {
        Some((edge.absolute_back().clone(), true))
    } else if edge.absolute_back() == vertex {
        Some((edge.absolute_front().clone(), false))
    } else {
        None
    }
}

fn shorter_line(edge: &Edge, old: &Vertex, new: &Vertex) -> Option<Edge> {
    line_axis(edge)?;
    let (other, front) = other_vertex(edge, old)?;
    let delta = other.point() - old.point();
    let length = delta.magnitude();
    let direction = delta / length;
    let offset = new.point() - old.point();
    let station = offset.dot(direction);
    if station <= KERNEL_EPSILON
        || station >= length - KERNEL_EPSILON
        || (offset - direction * station).magnitude() > KERNEL_EPSILON
    {
        return None;
    }
    Some(if front {
        builder::line(new, &other)
    } else {
        builder::line(&other, new)
    })
}

// Two interrupted ends can meet the same surviving cap line. Reconcile
// their disjoint endpoint replacements into one finite line, rejecting
// treatments that would consume or reverse that original edge.
fn combine_shortened(original: &Edge, a: &Edge, b: &Edge) -> Option<Edge> {
    let old_front = original.absolute_front();
    let old_back = original.absolute_back();
    let choose = |old: &Vertex, x: &Vertex, y: &Vertex| {
        if x == old && y != old {
            Some(y.clone())
        } else if y == old && x != old {
            Some(x.clone())
        } else {
            None
        }
    };
    let front = choose(old_front, a.absolute_front(), b.absolute_front())?;
    let back = choose(old_back, a.absolute_back(), b.absolute_back())?;
    let direction = (old_back.point() - old_front.point()).normalize();
    if (back.point() - front.point()).dot(direction) <= KERNEL_EPSILON {
        return None;
    }
    Some(builder::line(&front, &back))
}

// A cap/terminal intersection is a finite straight line. Follow it from
// the old rim corner to the first intersection with the new cap circle,
// rather than shifting the old corner along a radial line out of its face.
fn cap_contact(
    edge: &Edge,
    vertex: &Vertex,
    center: Point3,
    radius: f64,
    normal: Vector3,
) -> Option<Point3> {
    line_axis(edge)?;
    let (other, _) = other_vertex(edge, vertex)?;
    let delta = other.point() - vertex.point();
    let length = delta.magnitude();
    let axis = delta / length;
    if axis.dot(normal).abs() > ANGULAR {
        return None;
    }
    let radial = vertex.point() - center;
    let projection = radial.dot(axis);
    let perpendicular = radial - axis * projection;
    let discriminant = radius.mul_add(radius, -perpendicular.magnitude2());
    if !discriminant.is_finite() || discriminant <= 0. {
        return None;
    }
    let root = discriminant.sqrt();
    let station = [-projection - root, -projection + root]
        .into_iter()
        .filter(|t| *t > KERNEL_EPSILON && *t < length - KERNEL_EPSILON)
        .min_by(f64::total_cmp)?;
    Some(vertex.point() + axis * station)
}

#[expect(
    clippy::too_many_lines,
    reason = "The terminal rail and incident face rewrites must be derived from one certified section."
)]
fn terminal(
    shell: &Shell,
    incidence: &Incidence,
    cap: usize,
    rim: &RimEdge,
    vertex: &Vertex,
    normal: Vector3,
    offsets: RimOffsets,
) -> Option<Terminal> {
    let Side::Circular {
        center,
        radius,
        sense,
    } = rim.side
    else {
        return None;
    };
    let major = sense.mul_add(-offsets.cap, radius);
    let minor = offsets.cap.abs();
    if !offsets.round || major <= minor + KERNEL_EPSILON {
        return None;
    }
    let mut cap_edge = None;
    let mut side_edge = None;
    let mut face = None;
    let mut face_of = |uses: &[super::super::FaceUse], main: usize| {
        let [a, b] = uses else {
            return None;
        };
        if a.forward == b.forward || a.face == b.face {
            return None;
        }
        let other = if a.face == main {
            b.face
        } else if b.face == main {
            a.face
        } else {
            return None;
        };
        if face.is_some_and(|known| known != other) {
            return None;
        }
        face = Some(other);
        Some(())
    };
    for id in incidence.at_vertex.get(&vertex.id())? {
        if *id == rim.edge.id() {
            continue;
        }
        let source = incidence.edges.get(id)?;
        if source.uses.iter().any(|u| u.face == cap) {
            if cap_edge.replace(&source.edge).is_some() {
                return None;
            }
            face_of(&source.uses, cap)?;
        } else if source.uses.iter().any(|u| u.face == rim.side_face) {
            if side_edge.replace(&source.edge).is_some() {
                return None;
            }
            face_of(&source.uses, rim.side_face)?;
        } else {
            return None;
        }
    }
    let face = face?;
    if face == cap || face == rim.side_face {
        return None;
    }
    let Surface::Plane(plane) = shell.get(face)?.oriented_surface() else {
        return None;
    };
    // The existing side/terminal generator must run along the cylinder
    // axis. This admits arbitrary axial plane offsets, including planes
    // through the axis; oblique terminated side curves need a separate
    // finite conic-trimming transaction.
    if plane.normal().dot(normal).abs() > ANGULAR {
        return None;
    }
    let cap_edge = cap_edge?;
    let side_edge = side_edge?;
    if line_axis(side_edge)?.cross(normal).magnitude() > ANGULAR {
        return None;
    }
    let cap_vertex = Vertex::new(cap_contact(cap_edge, vertex, center, major, normal)?);
    let side_vertex = Vertex::new(vertex.point() - normal * offsets.side);
    let cap_replacement = shorter_line(cap_edge, vertex, &cap_vertex)?;
    let side_replacement = shorter_line(side_edge, vertex, &side_vertex)?;
    let torus_center = center - normal * offsets.cap;
    let chart = TorusPlaneSection::new(
        torus_center,
        normal,
        plane.origin(),
        plane.normal(),
        major,
        minor,
    )?;
    let endpoints = [cap_vertex.point(), side_vertex.point()];
    let (start, branch) = chart.angle_and_branch(endpoints[0])?;
    let (end, other_branch) = chart.angle_and_branch(endpoints[1])?;
    let sweep = (end - start + PI).rem_euclid(TAU) - PI;
    if branch != other_branch || (sweep.abs() - std::f64::consts::FRAC_PI_2).abs() > ANGULAR {
        return None;
    }
    let section = if (center - plane.origin()).dot(plane.normal()).abs() <= KERNEL_EPSILON {
        // An axial plane through the axis really is a meridian circle.
        // Keep the exact rational arc rather than approximating it.
        builder::try_circle_arc(
            &cap_vertex,
            &side_vertex,
            chart.evaluate(sweep.mul_add(0.5, start), branch),
        )
        .ok()?
    } else {
        let spline = chart.spline_between(start, sweep, branch, endpoints, KERNEL_EPSILON)?;
        Edge::new(&cap_vertex, &side_vertex, Curve::BsplineCurve(spline)).ok()?
    };
    let terminal_surface = Surface::Plane(plane);
    if !crate::certify_analytic_curve_on_surface(
        &section.curve(),
        &terminal_surface,
        KERNEL_EPSILON,
    )
    .is_proven()
    {
        return None;
    }
    Some(Terminal {
        face,
        junction: Junction {
            cap: cap_vertex,
            side: side_vertex,
            meridian: section,
        },
        replacements: [
            (cap_edge.id(), cap_replacement),
            (side_edge.id(), side_replacement),
        ],
    })
}

pub(super) fn construct(
    shell: &Shell,
    incidence: &Incidence,
    cap: usize,
    rim: &[RimEdge],
    selected: &Set<EdgeId>,
    normal: Vector3,
    offsets: RimOffsets,
) -> std::result::Result<Shell, &'static str> {
    if !offsets.round {
        return Err("interrupted chamfer requires a certified terminal conic");
    }
    let first = rim.first().ok_or("empty interrupted rim")?;
    let last = rim.last().ok_or("empty interrupted rim")?;
    let start = terminal(
        shell,
        incidence,
        cap,
        first,
        first.edge.front(),
        normal,
        offsets,
    )
    .ok_or("interrupted rim start lacks a regular planar termination")?;
    let end = terminal(
        shell,
        incidence,
        cap,
        last,
        last.edge.back(),
        normal,
        offsets,
    )
    .ok_or("interrupted rim end lacks a regular planar termination")?;
    let mut junctions = vec![start.junction];
    let mut seen = Set::default();
    seen.insert(first.edge.front().id());
    for pair in rim.windows(2) {
        if !seen.insert(pair[1].edge.front().id()) {
            return Err("repeated interrupted rim vertex");
        }
        junctions.push(
            tangent_junction(&pair[0], &pair[1], normal, offsets)
                .ok_or("incompatible interrupted rim junction")?,
        );
    }
    if !seen.insert(last.edge.back().id()) {
        return Err("interrupted rim closes on itself");
    }
    junctions.push(end.junction);
    let mut retained = trim_generators(
        incidence,
        rim,
        &junctions,
        selected,
        normal,
        offsets.side,
        false,
    )
    .ok_or("interrupted rim internal generators do not span setback")?;
    for (id, edge) in start.replacements.into_iter().chain(end.replacements) {
        if let Some(previous) = retained.get(&id) {
            let combined = combine_shortened(&incidence.edges[&id].edge, previous, &edge)
                .ok_or("terminal treatments consume or overlap a shared edge")?;
            retained.insert(id, combined);
        } else {
            retained.insert(id, edge);
        }
    }
    let mut terminals = Map::<usize, Vec<Edge>>::default();
    terminals
        .entry(start.face)
        .or_default()
        .push(junctions[0].meridian.clone());
    terminals.entry(end.face).or_default().push(
        junctions
            .last()
            .ok_or("missing terminal junction")?
            .meridian
            .clone(),
    );
    let patches = rim
        .iter()
        .enumerate()
        .map(|(i, edge)| Patch::new(edge, &junctions[i], &junctions[i + 1], normal, offsets))
        .collect::<Option<Vec<_>>>()
        .ok_or("interrupted round patch lacks full analytic incidence")?;
    replace_faces(shell, cap, rim, &patches, &retained, &terminals)
        .ok_or("interrupted round replacement is not a consistent closed boundary")
}
