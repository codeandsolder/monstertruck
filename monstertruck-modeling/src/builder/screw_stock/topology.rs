//! Exact shared-edge construction of the stock and groove boundary patches.

use super::{
    ScrewStockError,
    curves::{Vertices, rim_edge, sector_ranges},
    domain::Domain,
};
use crate::{Curve, Edge, Face, Shell, Solid, Surface, Vertex, VertexId, Wire, builder};
use monstertruck_geometry::prelude::*;
use rustc_hash::FxHashMap as Map;

struct Piece {
    band: usize,
    wall: usize,
    sector: usize,
    station: f64,
    edge: Edge,
    forward: bool,
}

struct Seams {
    /// Per band, per angular event, increasing axial station.
    edges: Vec<Vec<Vec<Edge>>>,
}

impl Seams {
    fn new(domain: &Domain, vertices: &Vertices) -> Option<Self> {
        let mut edges = Vec::new();
        for band in &domain.bands {
            let mut rows = Vec::new();
            for (phase, points) in vertices.phases.iter().enumerate() {
                let mut on_band = Vec::new();
                for vertex in points {
                    let p = vertex.point();
                    let z = domain.station(p);
                    if z < band.ends[0][1] - vertices.tolerance()
                        || z > band.ends[1][1] + vertices.tolerance()
                    {
                        continue;
                    }
                    if domain
                        .point([band.radius(z), z], domain.phases[phase])
                        .distance(p)
                        <= vertices.tolerance()
                    {
                        on_band.push((z, vertex));
                    }
                }
                on_band.sort_by(|a, b| a.0.total_cmp(&b.0));
                if on_band.len() < 2
                    || on_band.windows(2).any(|p| p[1].0 <= p[0].0)
                    || (on_band.first()?.0 - band.ends[0][1]).abs() > vertices.tolerance()
                    || (on_band.last()?.0 - band.ends[1][1]).abs() > vertices.tolerance()
                {
                    return None;
                }
                rows.push(
                    on_band
                        .windows(2)
                        .map(|p| builder::line(p[0].1, p[1].1))
                        .collect(),
                );
            }
            edges.push(rows);
        }
        Some(Self { edges })
    }

    fn chain(&self, band: usize, phase: usize, from: &Vertex, to: &Vertex) -> Option<Vec<Edge>> {
        if from == to {
            return Some(Vec::new());
        }
        let row = self.edges.get(band)?.get(phase)?;
        for (a, b, forward) in [(from, to, true), (to, from, false)] {
            if let Some(start) = row.iter().position(|edge| edge.front() == a)
                && let Some(end) = row.iter().position(|edge| edge.back() == b)
                && start <= end
            {
                let mut chain = row[start..=end].to_vec();
                if !forward {
                    chain.reverse();
                    for edge in &mut chain {
                        edge.invert();
                    }
                }
                return Some(chain);
            }
        }
        None
    }
}

fn directed_wire(edges: Vec<Edge>) -> Option<Wire> {
    let first = edges.first()?.front().id();
    let count = edges.len();
    let mut next = Map::<VertexId, Edge>::default();
    for edge in edges {
        if next.insert(edge.front().id(), edge).is_some() {
            return None;
        }
    }
    let mut wire = Wire::new();
    let mut cursor = first;
    while let Some(edge) = next.remove(&cursor) {
        cursor = edge.back().id();
        wire.push_back(edge);
    }
    (cursor == first && wire.len() == count && wire.is_simple()).then_some(wire)
}

pub(super) fn stock_surface(domain: &Domain, band: usize) -> Surface {
    let [a, b] = domain.bands[band].ends.map(|p| domain.point(p, 0.0));
    let mut surface = Surface::Revolution(Processor::new(RevolutionSurface::by_revolution(
        Curve::Line(Line(a, b)),
        domain.motion.origin(),
        domain.motion.axis(),
    )));
    if surface.normal(0.5, 0.0).dot(&domain.radial) < 0.0 {
        surface.invert();
    }
    surface
}

struct Rim {
    station: f64,
    edge: Edge,
}

fn stock_patches(
    domain: &Domain,
    rims: &[Vec<Edge>],
    pieces: &[Piece],
    seams: &Seams,
    removed_material: bool,
) -> Option<Vec<Face>> {
    let mut result = Vec::new();
    for (band, carrier) in domain.bands.iter().enumerate() {
        let surface = stock_surface(domain, band);
        for sector in 0..domain.sectors() {
            let phase = f64::midpoint(domain.phases[sector], domain.phases[sector + 1]);
            let mut boundaries = vec![Rim {
                station: carrier.ends[0][1],
                edge: rims[band][sector].clone(),
            }];
            boundaries.extend(
                pieces
                    .iter()
                    .filter(|p| p.band == band && p.sector == sector)
                    .map(|p| Rim {
                        station: p.station,
                        edge: p.edge.clone(),
                    }),
            );
            boundaries.push(Rim {
                station: carrier.ends[1][1],
                edge: rims[band + 1][sector].clone(),
            });
            boundaries.sort_by(|a, b| a.station.total_cmp(&b.station));
            if boundaries.first()?.edge.id() != rims[band][sector].id()
                || boundaries.last()?.edge.id() != rims[band + 1][sector].id()
                || boundaries
                    .windows(2)
                    .any(|p| p[1].station - p[0].station <= KERNEL_EPSILON)
            {
                return None;
            }
            for pair in boundaries.windows(2) {
                let z = f64::midpoint(pair[0].station, pair[1].station);
                if domain.removed(carrier.radius(z), z, phase)? != removed_material {
                    continue;
                }
                let (lower, upper) = (&pair[0].edge, &pair[1].edge);
                let mut edges = vec![lower.clone()];
                edges.extend(seams.chain(
                    band,
                    (sector + 1) % domain.sectors(),
                    lower.back(),
                    upper.back(),
                )?);
                edges.push(upper.inverse());
                edges.extend(seams.chain(band, sector, upper.front(), lower.front())?);
                let mut wire = Wire::from(edges);
                if domain.motion.angle_rad() < 0.0 {
                    wire.invert();
                }
                result.push(Face::new(vec![wire], surface.clone()).ok()?);
            }
        }
    }
    Some(result)
}

fn caps(domain: &Domain, rims: &[Vec<Edge>]) -> Option<Vec<Face>> {
    let mut result = Vec::new();
    for (index, upper) in [(0, false), (domain.stock.len() - 1, true)] {
        let center = domain.motion.origin() + domain.motion.axis() * domain.stock[index][1];
        let normal = domain.motion.axis() * if upper { 1.0 } else { -1.0 };
        let surface = Surface::Plane(Plane::new(
            center,
            center + domain.radial,
            center + normal.cross(&domain.radial),
        ));
        let mut wire = Wire::from(rims[index].clone());
        if (domain.motion.angle_rad() > 0.0) != upper {
            wire.invert();
        }
        result.push(Face::new(vec![wire], surface).ok()?);
    }
    Some(result)
}

fn walls(domain: &Domain, mut edges: Vec<Vec<Edge>>, removed_material: bool) -> Option<Vec<Face>> {
    let mut result = Vec::new();
    for (index, pair) in domain.section.windows(2).enumerate() {
        if edges[index].is_empty() {
            continue;
        }
        let points = [domain.point(pair[0], 0.0), domain.point(pair[1], 0.0)];
        let profile = BsplineCurve::new(
            KnotVector::bezier_knot(1),
            points.map(|point| point.to_homogeneous()).to_vec(),
        )
        .ok()?;
        let surface = Surface::NurbsSurface(domain.motion.surface(&profile)?);
        let wire = directed_wire(std::mem::take(&mut edges[index]))?;
        let face = Face::new(vec![wire], surface).ok()?;
        result.push(if domain.positive_wall == removed_material {
            face.inverse()
        } else {
            face
        });
    }
    Some(result)
}

pub(super) fn construct(
    domain: &Domain,
    removed_material: bool,
) -> std::result::Result<Solid, ScrewStockError> {
    let fail = ScrewStockError::Arrangement;
    let vertices = Vertices::new(domain).ok_or_else(|| fail("event vertex scale"))?;
    let (mut faces, rims) = construct_boundary(domain, removed_material, vertices)?;
    if !removed_material {
        faces.extend(caps(domain, &rims).ok_or_else(|| fail("stock end caps"))?);
    }
    let shell = Shell::from(faces);
    shell
        .check_solid_boundary()
        .map_err(|_| fail("closed oriented manifold shell"))?;
    Solid::new(vec![shell]).map_err(|_| fail("native solid"))
}

pub(super) fn construct_boundary(
    domain: &Domain,
    removed_material: bool,
    mut vertices: Vertices,
) -> std::result::Result<(Vec<Face>, Vec<Vec<Edge>>), ScrewStockError> {
    let fail = ScrewStockError::Arrangement;
    let mut wall_edges = vec![Vec::<Edge>::new(); domain.section.len() - 1];
    let mut pieces = Vec::new();
    for cut in &domain.cuts {
        for (sector, range) in sector_ranges(domain, cut.rail.range)
            .ok_or_else(|| fail("complete sector partition"))?
        {
            let edge = vertices
                .rational_edge(domain, &cut.rail, range)
                .ok_or_else(|| fail("exact stock intersection edge"))?;
            // Evaluate in the middle of the *angular* sector to compare
            // different turns in one common stock chart.
            let start = domain
                .motion
                .azimuth_at_parameter(range[0])
                .ok_or_else(|| fail("intersection start azimuth"))?;
            let end = domain
                .motion
                .azimuth_at_parameter(range[1])
                .ok_or_else(|| fail("intersection end azimuth"))?;
            let t = domain
                .motion
                .parameter_at_azimuth(f64::midpoint(start, end))
                .ok_or_else(|| fail("intersection interior azimuth"))?;
            let station = domain.station(cut.rail.curve.evaluate(t));
            pieces.push(Piece {
                band: cut.band,
                wall: cut.wall,
                sector,
                station,
                edge,
                forward: cut.forward,
            });
        }
    }
    for p in &pieces {
        wall_edges[p.wall].push(if p.forward {
            p.edge.clone()
        } else {
            p.edge.inverse()
        });
    }
    for (index, rail) in domain.rails.iter().enumerate() {
        if let Some(rail) = rail {
            let edge = vertices
                .rational_edge(domain, rail, rail.range)
                .ok_or_else(|| fail("shared screw rail"))?;
            wall_edges[index - 1].push(edge.clone());
            wall_edges[index].push(edge.inverse());
        }
    }
    let mut generators = Vec::new();
    for g in &domain.generators {
        let phase = domain
            .phase_index(g.parameter)
            .ok_or_else(|| fail("generator phase"))?;
        let band = domain.bands[g.band];
        let a = vertices
            .vertex(
                phase,
                domain.point(
                    [band.radius(g.stations[0]), g.stations[0]],
                    domain.phases[phase],
                ),
            )
            .ok_or_else(|| fail("generator start vertex"))?;
        let b = vertices
            .vertex(
                phase,
                domain.point(
                    [band.radius(g.stations[1]), g.stations[1]],
                    domain.phases[phase],
                ),
            )
            .ok_or_else(|| fail("generator end vertex"))?;
        generators.push((g, phase, a, b));
    }
    let mut rims = Vec::new();
    for station in 0..domain.stock.len() {
        let row = (0..domain.sectors())
            .map(|sector| rim_edge(domain, &mut vertices, station, sector))
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| fail("exact stock rim"))?;
        rims.push(row);
    }
    let seams = Seams::new(domain, &vertices).ok_or_else(|| fail("shared generator seams"))?;
    for (g, phase, a, b) in generators {
        let (from, to) = if g.forward { (&a, &b) } else { (&b, &a) };
        wall_edges[g.wall].extend(
            seams
                .chain(g.band, phase, from, to)
                .ok_or_else(|| fail("parallel stock intersection chain"))?,
        );
    }
    let mut faces = stock_patches(domain, &rims, &pieces, &seams, removed_material)
        .ok_or_else(|| fail("bounded stock cells"))?;
    faces.extend(
        walls(domain, wall_edges, removed_material)
            .ok_or_else(|| fail("directed screw wall trims"))?,
    );
    Ok((faces, rims))
}
