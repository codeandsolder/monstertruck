//! Replace a complete set of native outer stock bands while retaining
//! the rest of the host. Selection is based on oriented carrier identity,
//! closed circular interfaces and exclusion of every other boundary.

use super::{ScrewStockError, curves::Vertices, domain::Domain, topology};
use crate::{Edge, EdgeId, Face, Shell, Solid, VertexId, Wire};
use monstertruck_geometry::{
    analytic_carrier::{AnalyticSupport, CarrierDomainRelation},
    analytic_curve_incidence::{CircularArcFrame, certify_circular_arc_coverage},
    prelude::*,
};
use rustc_hash::{FxHashMap as Map, FxHashSet as Set};
use std::f64::consts::TAU;

const TOL: f64 = KERNEL_EPSILON;
const ANGULAR: f64 = monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.angular;

#[derive(Clone)]
struct RimUse {
    edge: Edge,
    station: usize,
    sweep: f64,
}

fn rim(domain: &Domain, edge: &Edge, station: usize) -> Option<RimUse> {
    let [radius, z] = domain.stock[station];
    let center = domain.motion.origin() + domain.motion.axis() * z;
    let axis = domain.motion.axis() * domain.motion.angle_rad().signum();
    let frame = CircularArcFrame::new(center, axis, radius, edge.front().point(), TOL)?;
    let curve = NurbsCurve::new(edge.oriented_curve().try_into_homogeneous_bspline_curve()?);
    let coverage = certify_circular_arc_coverage(&curve, frame)?;
    if coverage.sweep_rad <= 0.0 {
        return None;
    }
    Some(RimUse {
        edge: edge.clone(),
        station,
        sweep: coverage.sweep_rad * if coverage.forward { 1.0 } else { -1.0 },
    })
}

fn local_frame(domain: &Domain) -> Matrix4 {
    let x = domain.radial;
    let z = domain.motion.axis();
    let y = z.cross(&x);
    Matrix4::from_columns(&[
        x.push(0.0),
        y.push(0.0),
        z.push(0.0),
        domain.motion.origin().to_homogeneous(),
    ])
}

fn local_bounds(face: &Face, domain: &Domain) -> Option<crate::BoundingBox<Point3>> {
    let inverse = local_frame(domain).try_inverse()?;
    let surface = face.surface().transformed(inverse);
    let hull = crate::bounding::face_boundary_hull(face).map(|p| {
        p.into_iter()
            .map(|p| inverse.transform_point(&p))
            .collect::<Vec<_>>()
    });
    crate::bounding::certified_surface_bounding_box(&surface, hull.as_deref())
}

// A plane's trimmed region is enclosed by its boundary hull, and the
// distance to a fixed axis is convex. Refine positive rational control
// polygons when the initial hull crosses the requested radial limit.
// Unlike a Cartesian box, this does not combine unrelated extrema of x/y.
fn curve_inside_radius(edge: &Edge, domain: &Domain, limit: f64) -> Option<bool> {
    use monstertruck_core::interval::Interval;
    use monstertruck_geometry::proof_interval_bezier_spans;
    let inverse = local_frame(domain).try_inverse()?;
    let curve = edge.curve().transformed(inverse);
    let mut hull = Vec::new();
    if crate::bounding::push_curve_hull(&curve, &mut hull).is_some()
        && !hull.is_empty()
        && hull.iter().all(|p| p.x.hypot(p.y) < limit)
    {
        return Some(true);
    }
    let net = curve.try_into_homogeneous_bspline_curve()?;
    // The local frame is a rigid similarity; its floating point error is
    // covered by the caller's separate kernel-length clearance.
    let mut pending = proof_interval_bezier_spans(&net)?
        .into_iter()
        .map(|span| (span, 0usize))
        .collect::<Vec<_>>();
    let limit2 = Interval::point(limit).square().lo;
    let mut splits = 0usize;
    while let Some((span, depth)) = pending.pop() {
        let radius2 = |p: &monstertruck_geometry::IntervalControl| {
            let x = p[0].checked_div(p[3])?;
            let y = p[1].checked_div(p[3])?;
            Some(x.square().add_outward(y.square()))
        };
        let mut upper = 0.0_f64;
        for control in &span.values {
            if control[3].lo <= 0.0 {
                return None;
            }
            upper = upper.max(radius2(control)?.hi);
        }
        if upper < limit2 {
            continue;
        }
        if radius2(span.values.first()?)?.lo >= limit2 || radius2(span.values.last()?)?.lo >= limit2
        {
            return Some(false);
        }
        if depth >= 24 || splits >= 32768 {
            return None;
        }
        splits += 1;
        pending.extend(span.split()?.into_iter().map(|child| (child, depth + 1)));
    }
    Some(true)
}

fn planar_inside_radius(face: &Face, domain: &Domain, limit: f64) -> bool {
    for edge in face.edge_iter() {
        if curve_inside_radius(&edge, domain, limit) != Some(true) {
            return false;
        }
    }
    true
}

// For a finite cylinder or cone, use its own axis and its finite axial
// extent. Allow nonzero axis misalignment by accounting for the lateral
// displacement of its center line, rather than snapping it coaxial.
fn linear_revolution_radius(
    axis_origin: Point3,
    direction: Vector3,
    radius: impl Fn(f64) -> f64,
    domain: &Domain,
    bounds: &crate::BoundingBox<Point3>,
) -> Option<f64> {
    let a = domain.motion.axis();
    let o = domain.motion.origin();
    let [lo, hi] = [bounds.min(), bounds.max()];
    let center = (lo.coords + hi.coords) * 0.5;
    let half = (hi - lo) * 0.5;
    let d = Vector3::new(
        direction.dot(&domain.radial),
        direction.dot(&a.cross(&domain.radial)),
        direction.dot(&a),
    );
    let offset = axis_origin - o;
    let origin = Vector3::new(
        offset.dot(&domain.radial),
        offset.dot(&a.cross(&domain.radial)),
        offset.dot(&a),
    );
    // Dot product extrema over the complete certified local AABB.
    let middle = (center - origin).dot(&d);
    let spread = half
        .z
        .mul_add(d.z.abs(), half.y.mul_add(d.y.abs(), half.x * d.x.abs()));
    let t0 = middle - spread;
    let t1 = middle + spread;
    let center_radius = |t: f64| d.x.mul_add(t, origin.x).hypot(d.y.mul_add(t, origin.y));
    let bound = center_radius(t0).max(center_radius(t1)) + radius(t0).max(radius(t1));
    bound.is_finite().then_some(bound)
}

fn separated(face: &Face, domain: &Domain) -> Option<bool> {
    let minimum = domain
        .section
        .iter()
        .map(|p| p[0])
        .fold(f64::INFINITY, f64::min);
    let threshold = minimum - TOL;
    let mut axial = [f64::INFINITY, f64::NEG_INFINITY];
    for band in &domain.bands {
        let [[r0, z0], [r1, z1]] = band.ends;
        if r0.max(r1) < threshold {
            continue;
        }
        let lo = if r0 >= threshold {
            z0
        } else {
            (z1 - z0).mul_add((threshold - r0) / (r1 - r0), z0)
        };
        let hi = if r1 >= threshold {
            z1
        } else {
            (z1 - z0).mul_add((threshold - r0) / (r1 - r0), z0)
        };
        axial[0] = axial[0].min(lo);
        axial[1] = axial[1].max(hi);
    }
    let surface = face.surface();
    let support = crate::geometry::analytic_carrier(&surface)
        .map(monstertruck_geometry::analytic_carrier::AnalyticCarrier::support);
    let a = domain.motion.axis();
    let origin = domain.motion.origin();
    let offset = |p: Point3| (p - origin).cross(&a).norm();
    // Complete analytic surfaces already supply a radial enclosure even
    // if their trims carry intersection wrappers without a finite hull.
    let global = match support {
        Some(AnalyticSupport::Torus {
            center,
            major_radius,
            minor_radius,
            ..
        }) => Some(offset(center) + major_radius + minor_radius),
        Some(AnalyticSupport::Sphere { center, radius }) => Some(offset(center) + radius),
        _ => None,
    };
    if global.is_some_and(|r| r < threshold) {
        return Some(true);
    }
    let bbox = local_bounds(face, domain)?;
    let (lo, hi) = (bbox.min(), bbox.max());
    if hi.z < axial[0] - TOL || lo.z > axial[1] + TOL {
        return Some(true);
    }
    if lo.x.abs().max(hi.x.abs()).hypot(lo.y.abs().max(hi.y.abs())) < threshold {
        return Some(true);
    }
    match support {
        Some(AnalyticSupport::Cylinder {
            origin,
            axis,
            radius,
        }) => {
            linear_revolution_radius(origin, axis, |_| radius, domain, &bbox).map(|r| r < threshold)
        }
        Some(AnalyticSupport::Cone {
            apex, axis, slope, ..
        }) => linear_revolution_radius(apex, axis, |t| t.abs() * slope.abs(), domain, &bbox)
            .map(|r| r < threshold),
        Some(AnalyticSupport::Plane { .. }) => Some(planar_inside_radius(face, domain, threshold)),
        _ => Some(false),
    }
}

struct Use {
    face: usize,
    edge: Edge,
}
struct Selection {
    faces: Set<usize>,
    external: Map<EdgeId, RimUse>,
}

#[expect(
    clippy::too_many_lines,
    reason = "Select the complete stock and verify all incident rim cycles within one topology transaction."
)]
fn select(shell: &Shell, domain: &Domain) -> std::result::Result<Selection, String> {
    let surfaces = (0..domain.bands.len())
        .map(|i| topology::stock_surface(domain, i))
        .collect::<Vec<_>>();
    let mut groups = vec![Vec::<usize>::new(); surfaces.len()];
    let mut selected = Set::default();
    let mut uses = Map::<EdgeId, Vec<Use>>::default();
    for (i, face) in shell.iter().enumerate() {
        for edge in face.edge_iter() {
            uses.entry(edge.id())
                .or_default()
                .push(Use { face: i, edge });
        }
        let surface = face.oriented_surface();
        let candidates = surfaces
            .iter()
            .enumerate()
            .filter(|(_, expected)| {
                crate::geometry::same_analytic_surface_domain(&surface, expected, TOL, ANGULAR)
                    == Some(CarrierDomainRelation::SameOrientation)
            })
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let mut matched = None;
        if !candidates.is_empty() {
            // Axial extrema of these straight coaxial carriers occur on
            // their trim boundary. Positive rational hulls enclose it.
            let hull = crate::bounding::face_boundary_hull(face)
                .ok_or("stock carrier boundary enclosure")?;
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in hull {
                let z = domain.station(p);
                lo = lo.min(z);
                hi = hi.max(z);
            }
            for &band in &candidates {
                let [a, b] = domain.bands[band].ends.map(|p| p[1]);
                if lo >= a - TOL && hi <= b + TOL && hi > lo && matched.replace(band).is_some() {
                    return Err("ambiguous stock band".into());
                }
            }
        }
        if let Some(band) = matched {
            groups[band].push(i);
            selected.insert(i);
        } else if separated(face, domain) != Some(true) {
            let support = crate::geometry::analytic_carrier(&surface)
                .map(monstertruck_geometry::analytic_carrier::AnalyticCarrier::support);
            let bounds = local_bounds(face, domain).map(|b| (b.min(), b.max()));
            return Err(format!(
                "nonselected face {i} overlaps cut envelope or lacks enclosure; carrier={support:?}, local bounds={bounds:?}, matching bands={candidates:?}"
            ));
        }
    }
    let mut ring_uses = vec![Vec::<RimUse>::new(); domain.stock.len()];
    for (band, group) in groups.iter().enumerate() {
        let group: Set<_> = group.iter().copied().collect();
        if group.is_empty() {
            return Err("missing stock band".into());
        }
        let mut connected = Set::default();
        let mut queue = vec![*group.iter().next().ok_or("empty stock band")?];
        while let Some(i) = queue.pop() {
            if !connected.insert(i) {
                continue;
            }
            for edge in shell[i].edge_iter() {
                let pair = uses.get(&edge.id()).ok_or("missing stock edge incidence")?;
                let [a, b] = pair.as_slice() else {
                    return Err("nonmanifold stock edge".into());
                };
                if a.edge.orientation() == b.edge.orientation() {
                    return Err("inconsistent stock coedge orientations".into());
                }
                let other = if a.face == i { b.face } else { a.face };
                if group.contains(&other) {
                    queue.push(other);
                    continue;
                }
                let lower = rim(domain, &edge, band);
                let upper = rim(domain, &edge, band + 1);
                match (lower, upper) {
                    (Some(r), None) if (r.sweep > 0.0) == (domain.motion.angle_rad() > 0.0) => {
                        ring_uses[band].push(r);
                    }
                    (None, Some(r)) if (r.sweep > 0.0) != (domain.motion.angle_rad() > 0.0) => {
                        ring_uses[band + 1].push(r);
                    }
                    _ => {
                        return Err(
                            "stock boundary is not a correctly oriented circular interface".into(),
                        );
                    }
                }
            }
        }
        if connected != group {
            return Err("disconnected stock band".into());
        }
    }
    let mut external = Map::default();
    // Each end rim is a single simple directed full circle. Each internal
    // ring consists of two opposite uses of exactly the same edges.
    for (station, uses) in ring_uses.iter().enumerate() {
        let endpoint = station == 0 || station + 1 == ring_uses.len();
        let mut positive = Vec::new();
        let mut negative = Vec::new();
        for r in uses {
            if r.sweep > 0.0 {
                positive.push(r);
            } else {
                negative.push(r);
            }
        }
        let cycle = |edges: &[&RimUse]| -> Option<()> {
            let mut next = Map::<VertexId, VertexId>::default();
            let mut sweep = 0.0;
            for r in edges {
                if next
                    .insert(r.edge.front().id(), r.edge.back().id())
                    .is_some()
                {
                    return None;
                }
                sweep += r.sweep;
            }
            if (sweep.abs() - TAU).abs() > ANGULAR {
                return None;
            }
            let first = *next.keys().next()?;
            let mut cursor = first;
            while let Some(end) = next.remove(&cursor) {
                cursor = end;
            }
            (cursor == first && next.is_empty()).then_some(())
        };
        if endpoint {
            let group = if positive.is_empty() {
                &negative
            } else if negative.is_empty() {
                &positive
            } else {
                return Err("mixed external rim orientations".into());
            };
            cycle(group).ok_or("incomplete external rim cycle")?;
            for r in group {
                if external.insert(r.edge.id(), (*r).clone()).is_some() {
                    return Err("duplicate external rim edge".into());
                }
            }
        } else {
            cycle(&positive).ok_or("incomplete positive internal rim cycle")?;
            cycle(&negative).ok_or("incomplete negative internal rim cycle")?;
            if positive.iter().map(|r| r.edge.id()).collect::<Set<_>>()
                != negative.iter().map(|r| r.edge.id()).collect::<Set<_>>()
            {
                return Err("inconsistent internal rim ownership".into());
            }
        }
    }
    Ok(Selection {
        faces: selected,
        external,
    })
}

fn replacement(domain: &Domain, rim: &RimUse, edges: &[Edge]) -> Option<Vec<Edge>> {
    let start = domain.phase_index_for_angle(domain.phase_of(rim.edge.front().point()))?;
    let end = domain.phase_index_for_angle(domain.phase_of(rim.edge.back().point()))?;
    let n = domain.sectors();
    let forward = rim.sweep > 0.0;
    let mut result = Vec::new();
    let mut cursor = start;
    let mut sweep = 0.0;
    loop {
        let i = if forward {
            cursor
        } else {
            (cursor + n - 1) % n
        };
        let edge = edges.get(i)?;
        result.push(if forward {
            edge.clone()
        } else {
            edge.inverse()
        });
        sweep += domain.phases[i + 1] - domain.phases[i];
        cursor = if forward { (cursor + 1) % n } else { i };
        if cursor == end {
            break;
        }
        if result.len() >= n {
            return None;
        }
    }
    if (sweep - rim.sweep.abs()).abs() > ANGULAR
        || result.first()?.front() != rim.edge.front()
        || result.last()?.back() != rim.edge.back()
    {
        return None;
    }
    Some(result)
}

pub(super) fn apply(
    solid: &Solid,
    domain: &mut Domain,
) -> std::result::Result<Solid, ScrewStockError> {
    let fail = ScrewStockError::Arrangement;
    let mut found = None;
    for (index, shell) in solid.boundaries().iter().enumerate() {
        match select(shell, domain) {
            Ok(selection) => {
                if found.replace((index, selection)).is_some() {
                    return Err(ScrewStockError::HostMismatch(
                        "multiple matching shells".into(),
                    ));
                }
            }
            Err(reason) => {
                if !shell
                    .iter()
                    .all(|face| separated(face, domain) == Some(true))
                {
                    return Err(ScrewStockError::HostMismatch(reason));
                }
            }
        }
    }
    let (index, selection) =
        found.ok_or_else(|| ScrewStockError::HostMismatch("no matching shell".into()))?;
    // Finish the immutable chart reads before modifying its event set.
    let rim_phases = selection
        .external
        .values()
        .flat_map(|r| [r.edge.front(), r.edge.back()])
        .map(|v| domain.phase_of(v.point()))
        .collect::<Vec<_>>();
    domain
        .add_phases(rim_phases)
        .ok_or_else(|| fail("host rim chart events"))?;
    let mut vertices = Vertices::new(domain).ok_or_else(|| fail("host event vertex scale"))?;
    for r in selection.external.values() {
        for v in [r.edge.front(), r.edge.back()] {
            let phase = domain
                .phase_index_for_angle(domain.phase_of(v.point()))
                .ok_or_else(|| fail("host rim vertex phase"))?;
            vertices
                .register(phase, v)
                .ok_or_else(|| fail("host rim vertex identity"))?;
        }
    }
    let (mut faces, rims) = topology::construct_boundary(domain, false, vertices)?;
    let mut replacements = Map::default();
    for (id, rim) in selection.external {
        let chain = replacement(domain, &rim, &rims[rim.station])
            .ok_or_else(|| fail("complete host rim replacement"))?;
        replacements.insert(id, (rim.edge.orientation(), chain));
    }
    for (i, face) in solid.boundaries()[index].iter().enumerate() {
        if selection.faces.contains(&i) {
            continue;
        }
        if !face.edge_iter().any(|e| replacements.contains_key(&e.id())) {
            faces.push(face.clone());
            continue;
        }
        let mut boundaries = Vec::new();
        for wire in face.boundaries() {
            let mut edges = Vec::new();
            for edge in wire.edge_iter() {
                if let Some((orientation, chain)) = replacements.get(&edge.id()) {
                    if *orientation == edge.orientation() {
                        edges.extend(chain.iter().cloned());
                    } else {
                        edges.extend(chain.iter().rev().map(Edge::inverse));
                    }
                } else {
                    edges.push(edge.clone());
                }
            }
            boundaries.push(Wire::from(edges));
        }
        let mut updated = Face::new(boundaries, face.oriented_surface())
            .map_err(|_| fail("retained host face trim"))?;
        updated.set_stable_id(face.stable_id());
        faces.push(updated);
    }
    let mut result = solid.boundaries().clone();
    result[index] = Shell::from(faces);
    let mut result = Solid::new(result).map_err(|_| fail("closed host screw boundary"))?;
    *result.id_allocator_mut() = solid.id_allocator().clone();
    result.retain_topology_attributes_from(solid);
    result
        .ensure_topology_stable_ids()
        .map_err(|_| fail("host stable identities"))?;
    Ok(result)
}
