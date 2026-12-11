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
    let y = z.cross(x);
    Matrix4::from_cols(
        x.extend(0.0),
        y.extend(0.0),
        z.extend(0.0),
        domain.motion.origin().to_homogeneous(),
    )
}

fn local_bounds(face: &Face, domain: &Domain) -> Option<crate::BoundingBox<Point3>> {
    let inverse = local_frame(domain).invert()?;
    let surface = face.surface().transformed(inverse);
    let hull = crate::bounding::face_boundary_hull(face).map(|p| {
        p.into_iter()
            .map(|p| inverse.transform_point(p))
            .collect::<Vec<_>>()
    });
    crate::bounding::certified_surface_bounding_box(&surface, hull.as_deref())
}

// A linear revolution on the screw axis has radius affine in its axial
// station (constant for a cylinder); its maximum on a finite face is
// bounded by the maximum over its axial interval. A coaxial cone's apex
// may lie outside the finite band, but the absolute-value bound is valid.
fn separated(face: &Face, domain: &Domain) -> Option<bool> {
    let bbox = local_bounds(face, domain)?;
    let (a, b) = (bbox.min(), bbox.max());
    let minimum = domain
        .section
        .iter()
        .map(|p| p[0])
        .fold(f64::INFINITY, f64::min);
    let mut axial = [f64::INFINITY, f64::NEG_INFINITY];
    for band in &domain.bands {
        let [[r0, z0], [r1, z1]] = band.ends;
        let threshold = minimum - TOL;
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
    if b.z < axial[0] - TOL || a.z > axial[1] + TOL {
        return Some(true);
    }
    let radius = a.x.abs().max(b.x.abs()).hypot(a.y.abs().max(b.y.abs()));
    if radius < minimum - TOL {
        return Some(true);
    }
    let support = crate::geometry::analytic_carrier(&face.surface())?.support();
    let axis = domain.motion.axis();
    let origin = domain.motion.origin();
    let radial_bound = match support {
        AnalyticSupport::Cylinder {
            origin: o,
            axis: d,
            radius,
        } if d.cross(axis).magnitude() <= 64.0 * f64::EPSILON => {
            radius + (o - origin).cross(axis).magnitude()
        }
        AnalyticSupport::Cone {
            apex,
            axis: d,
            slope,
            ..
        } if d.cross(axis).magnitude() <= 64.0 * f64::EPSILON => {
            let z = (apex - origin).dot(axis);
            slope.abs() * (a.z - z).abs().max((b.z - z).abs())
                + (apex - origin).cross(axis).magnitude()
        }
        _ => return Some(false),
    };
    Some(radial_bound < minimum - TOL)
}

struct Use {
    face: usize,
    edge: Edge,
}
struct Selection {
    faces: Set<usize>,
    external: Map<EdgeId, RimUse>,
}

fn select(shell: &Shell, domain: &Domain) -> std::result::Result<Selection, &'static str> {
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
            for band in candidates {
                let [a, b] = domain.bands[band].ends.map(|p| p[1]);
                if lo >= a - TOL && hi <= b + TOL && hi > lo {
                    if matched.replace(band).is_some() {
                        return Err("ambiguous stock band");
                    }
                }
            }
        }
        if let Some(band) = matched {
            groups[band].push(i);
            selected.insert(i);
        } else if separated(face, domain) != Some(true) {
            return Err("nonselected host face overlaps cut envelope or lacks enclosure");
        }
    }
    let mut ring_uses = vec![Vec::<RimUse>::new(); domain.stock.len()];
    for (band, group) in groups.iter().enumerate() {
        let group: Set<_> = group.iter().copied().collect();
        if group.is_empty() {
            return Err("missing stock band");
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
                    return Err("nonmanifold stock edge");
                };
                if a.edge.orientation() == b.edge.orientation() {
                    return Err("inconsistent stock coedge orientations");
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
                        ring_uses[band].push(r)
                    }
                    (None, Some(r)) if (r.sweep > 0.0) != (domain.motion.angle_rad() > 0.0) => {
                        ring_uses[band + 1].push(r)
                    }
                    _ => {
                        return Err(
                            "stock boundary is not a correctly oriented circular interface",
                        );
                    }
                }
            }
        }
        if connected != group {
            return Err("disconnected stock band");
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
                return Err("mixed external rim orientations");
            };
            cycle(group).ok_or("incomplete external rim cycle")?;
            for r in group {
                if external.insert(r.edge.id(), (*r).clone()).is_some() {
                    return Err("duplicate external rim edge");
                }
            }
        } else {
            cycle(&positive).ok_or("incomplete positive internal rim cycle")?;
            cycle(&negative).ok_or("incomplete negative internal rim cycle")?;
            if positive.iter().map(|r| r.edge.id()).collect::<Set<_>>()
                != negative.iter().map(|r| r.edge.id()).collect::<Set<_>>()
            {
                return Err("inconsistent internal rim ownership");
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
                    return Err(ScrewStockError::HostMismatch("multiple matching shells"));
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
    let (index, selection) = found.ok_or(ScrewStockError::HostMismatch("no matching shell"))?;
    domain
        .add_phases(
            selection
                .external
                .values()
                .flat_map(|r| [r.edge.front(), r.edge.back()])
                .map(|v| domain.phase_of(v.point()))
                .collect::<Vec<_>>(),
        )
        .ok_or(fail("host rim chart events"))?;
    let mut vertices = Vertices::new(domain).ok_or(fail("host event vertex scale"))?;
    for r in selection.external.values() {
        for v in [r.edge.front(), r.edge.back()] {
            let phase = domain
                .phase_index_for_angle(domain.phase_of(v.point()))
                .ok_or(fail("host rim vertex phase"))?;
            vertices
                .register(phase, v)
                .ok_or(fail("host rim vertex identity"))?;
        }
    }
    let (mut faces, rims) = topology::construct_boundary(domain, false, vertices)?;
    let mut replacements = Map::default();
    for (id, rim) in selection.external {
        let chain = replacement(domain, &rim, &rims[rim.station])
            .ok_or(fail("complete host rim replacement"))?;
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
