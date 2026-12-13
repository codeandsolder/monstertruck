//! A literal native sweep's generating profile may lie anywhere along
//! its axis. Derive finite chart candidates from the actual directed
//! trim, never from VECTOR magnitude or assumed V=0 placement.
use super::{
    BSplineSupport, POINT_Q_MM, certified_bspline_extraction_error_mm, same_profile_basis,
};
use crate::{
    brep::{CurveSupport, FaceLoop, LinearExtrusionSupport, OrientedEdgeUse},
    math3::{add, cross, dot, mul, norm, normalize, point_to_unit_line_distance, sub},
};

mod crop;
mod graph;

pub(super) struct NativeStripCandidate {
    pub(super) profiles: [BSplineSupport; 2],
    pub(super) carrier_fit_mm: f64,
    pub(super) corners: [[[f64; 3]; 2]; 2],
}

#[derive(Clone, Copy)]
struct Station {
    value: f64,
    vertex: u64,
    point: [f64; 3],
}

struct Generators {
    /// Each row belongs to one source profile endpoint, and records the
    /// two observed physical end stations on its generator.
    stations: [[Station; 2]; 2],
    edge_roles: Vec<Option<usize>>,
}

/// Propose a finite generator by its bounded drift from the sweep axis.
/// Source line supports need not have numerically identical infinite axes.
fn generator_edge(edge: &OrientedEdgeUse, axis: [f64; 3], tolerance: f64) -> bool {
    let line = match &edge.support {
        CurveSupport::Line(line) => *line,
        CurveSupport::BSpline(spline) => {
            let Some(line) = crate::source_edge_locus::certified_straight_spline(
                spline,
                edge.start_mm,
                edge.end_mm,
                tolerance,
            ) else {
                return false;
            };
            line
        }
        _ => return false,
    };
    let Some(direction) = normalize(line.direction, 0.) else {
        return false;
    };
    let delta = sub(edge.end_mm, edge.start_mm);
    let length = norm(delta);
    let axial = dot(delta, axis).abs();
    let transverse = norm(cross(delta, axis));
    axial > POINT_Q_MM
        && transverse < axial
        && transverse <= tolerance
        && length * norm(cross(direction, axis)) <= tolerance
}

fn generator_role(
    edge: &OrientedEdgeUse,
    ends: [[f64; 3]; 2],
    axis: [f64; 3],
    separation: f64,
    tolerance: f64,
) -> Option<usize> {
    if !generator_edge(edge, axis, tolerance) {
        return None;
    }
    ends.into_iter().position(|end| {
        [edge.start_mm, edge.end_mm].into_iter().all(|point| {
            let error = point_to_unit_line_distance(point, end, axis);
            error <= tolerance && error < separation / 2.
        })
    })
}

fn generators(
    boundary: &FaceLoop,
    ends: [[f64; 3]; 2],
    axis: [f64; 3],
    tolerance: f64,
) -> Option<Generators> {
    if boundary.edges.is_empty()
        || boundary.edges.iter().enumerate().any(|(i, edge)| {
            edge.end_vertex != boundary.edges[(i + 1) % boundary.edges.len()].start_vertex
        })
    {
        return None;
    }
    let separation = point_to_unit_line_distance(ends[1], ends[0], axis);
    if separation <= POINT_Q_MM || !separation.is_finite() {
        return None;
    }
    let mut observations = [Vec::<Station>::new(), Vec::new()];
    let edge_roles = boundary
        .edges
        .iter()
        .map(|edge| {
            let role = generator_role(edge, ends, axis, separation, tolerance)?;
            for (point, vertex) in [
                (edge.start_mm, edge.start_vertex),
                (edge.end_mm, edge.end_vertex),
            ] {
                let value = dot(sub(point, ends[role]), axis);
                observations[role].push(Station {
                    value,
                    vertex,
                    point,
                });
            }
            Some(role)
        })
        .collect();
    let range = |mut points: Vec<Station>| {
        points.sort_unstable_by(|a, b| {
            a.value
                .total_cmp(&b.value)
                .then_with(|| a.vertex.cmp(&b.vertex))
        });
        let first = *points.first()?;
        let last = *points.last()?;
        if !first.value.is_finite()
            || !last.value.is_finite()
            || last.value - first.value <= POINT_Q_MM
        {
            return None;
        }
        // Multiple topological endpoints at one extremal station are not
        // interchangeable, even if they happen to have identical positions.
        if points.iter().any(|point| {
            (point.value.total_cmp(&first.value).is_eq() && point.vertex != first.vertex)
                || (point.value.total_cmp(&last.value).is_eq() && point.vertex != last.vertex)
        }) {
            return None;
        }
        Some([first, last])
    };
    let [first, second] = observations;
    Some(Generators {
        stations: [range(first)?, range(second)?],
        edge_roles,
    })
}

fn shifted_profile(profile: &BSplineSupport, delta: [f64; 3]) -> BSplineSupport {
    let mut shifted = profile.clone();
    for point in &mut shifted.control_points_mm {
        *point = add(*point, delta);
    }
    shifted
}

/// Obtain the actual cap runs by endpoint identity. A cap cannot be
/// assigned to its neighbor merely because the wall is very thin.
fn cap_runs<'a>(
    boundary: &'a FaceLoop,
    generators: &Generators,
) -> Vec<(usize, Vec<&'a OrientedEdgeUse>)> {
    let len = boundary.edges.len();
    let mut runs = Vec::new();
    for (start, role) in generators.edge_roles.iter().enumerate() {
        if role.is_some() || generators.edge_roles[(start + len - 1) % len].is_none() {
            continue;
        }
        let edges = (0..len)
            .map(|offset| (start + offset) % len)
            .take_while(|&i| generators.edge_roles[i].is_none())
            .map(|i| &boundary.edges[i])
            .collect::<Vec<_>>();
        let (Some(first), Some(last)) = (edges.first(), edges.last()) else {
            continue;
        };
        let vertices = [first.start_vertex, last.end_vertex];
        for side in 0..2 {
            let ends = generators.stations.map(|row| row[side].vertex);
            if vertices == ends || vertices == [ends[1], ends[0]] {
                runs.push((side, edges.clone()));
            }
        }
    }
    runs
}

fn control_points(edge: &OrientedEdgeUse) -> impl Iterator<Item = [f64; 3]> + '_ {
    let interior = match &edge.support {
        CurveSupport::BSpline(profile) => profile.control_points_mm.as_slice(),
        _ => &[],
    };
    [edge.start_mm, edge.end_mm]
        .into_iter()
        .chain(interior.iter().copied())
}

/// A plane through two generator endpoints and any noncollinear cap
/// control point is a chart proposal only. The largest transverse
/// determinant avoids nearly singular projection onto the plane.
fn planar_row(
    profile: &BSplineSupport,
    endpoints: [[f64; 3]; 2],
    edges: &[&OrientedEdgeUse],
    axis: [f64; 3],
) -> Option<BSplineSupport> {
    let [origin, other] = endpoints;
    let chord = sub(other, origin);
    let normal = edges
        .iter()
        .flat_map(|edge| control_points(edge))
        .map(|point| cross(chord, sub(point, origin)))
        .max_by(|&a, &b| dot(a, axis).abs().total_cmp(&dot(b, axis).abs()))?;
    let denominator = dot(normal, axis);
    if !denominator.is_finite() || denominator.abs() <= norm(chord) * POINT_Q_MM {
        return None;
    }
    let mut bounded = profile.clone();
    for point in &mut bounded.control_points_mm {
        let t = dot(sub(origin, *point), normal) / denominator;
        *point = add(*point, mul(axis, t));
    }
    Some(bounded)
}

/// An authored cap with the generating curve's complete rational basis
/// supplies its axial graph directly, even when it is not planar. The
/// generated row preserves the source transverse carrier at every pole;
/// `full_trim` independently verifies the actual cap geometry.
fn common_basis_row(
    profile: &BSplineSupport,
    edges: &[&OrientedEdgeUse],
    first_vertex: u64,
    axis: [f64; 3],
) -> Option<BSplineSupport> {
    let [edge] = edges else {
        return None;
    };
    let CurveSupport::BSpline(cap) = &edge.support else {
        return None;
    };
    let mut cap = cap.clone();
    let direct = (edge.start_vertex == first_vertex) == edge.parameter_forward;
    if !direct {
        cap.control_points_mm.reverse();
        if let Some(weights) = &mut cap.weights {
            weights.reverse();
        }
        let start = *cap.knots.first()?;
        let end = *cap.knots.last()?;
        cap.knots.reverse();
        for knot in &mut cap.knots {
            *knot = start + (end - *knot);
        }
    }
    if !same_profile_basis(profile, &cap) {
        return None;
    }
    let mut row = profile.clone();
    for (point, target) in row.control_points_mm.iter_mut().zip(cap.control_points_mm) {
        *point = add(*point, mul(axis, dot(sub(target, *point), axis)));
    }
    Some(row)
}

/// Collect independent low and high cap chart proposals. Each row is
/// an actual axial restriction of the original carrier; arbitrary axial
/// changes at different poles are permitted by a native linear sweep.
/// The full trim certificate and a positive-height proof select a
/// bounded strip, not a particular cap fitting heuristic.
fn cap_candidates(
    profile: &BSplineSupport,
    boundary: &FaceLoop,
    generators: &Generators,
    ends: [[f64; 3]; 2],
    axis: [f64; 3],
    tolerance: f64,
) -> [Vec<BSplineSupport>; 2] {
    let mut rows = [Vec::new(), Vec::new()];
    let stations = generators
        .stations
        .map(|row| row.map(|station| station.value));
    for (side, row) in rows.iter_mut().enumerate() {
        let [a, b] = stations.map(|s| s[side]);
        if (a - b).abs() <= tolerance {
            row.push(shifted_profile(profile, mul(axis, f64::midpoint(a, b))));
        }
    }
    for (side, edges) in cap_runs(boundary, generators) {
        let endpoints = std::array::from_fn(|i| add(ends[i], mul(axis, stations[i][side])));
        if let Some(row) = planar_row(profile, endpoints, &edges, axis) {
            rows[side].push(row);
        }
        if let Some(row) =
            common_basis_row(profile, &edges, generators.stations[0][side].vertex, axis)
        {
            rows[side].push(row);
        }
    }
    rows
}

struct FiniteProfile {
    profile: BSplineSupport,
    carrier_fit_mm: f64,
    generators: Generators,
    ends: [[f64; 3]; 2],
    corners: [[[f64; 3]; 2]; 2],
}

impl FiniteProfile {
    fn new(
        profile: BSplineSupport,
        carrier_fit_mm: f64,
        boundary: &FaceLoop,
        axis: [f64; 3],
        tolerance: f64,
    ) -> Option<Self> {
        let ends = [
            *profile.control_points_mm.first()?,
            *profile.control_points_mm.last()?,
        ];
        let generators = generators(boundary, ends, axis, tolerance)?;
        let corners = std::array::from_fn(|side| generators.stations.map(|row| row[side].point));
        let mut ids = generators
            .stations
            .map(|row| row.map(|station| station.vertex))
            .into_iter()
            .flatten()
            .collect::<Vec<_>>();
        ids.sort_unstable();
        ids.dedup();
        if ids.len() != 4 {
            return None;
        }
        Some(Self {
            profile,
            carrier_fit_mm,
            generators,
            ends,
            corners,
        })
    }

    fn basic_candidates(
        &self,
        boundary: &FaceLoop,
        axis: [f64; 3],
        tolerance: f64,
    ) -> Vec<NativeStripCandidate> {
        let [low, high] = cap_candidates(
            &self.profile,
            boundary,
            &self.generators,
            self.ends,
            axis,
            tolerance,
        );
        let mut candidates = Vec::new();
        for a in &low {
            for b in &high {
                candidates.push(NativeStripCandidate {
                    profiles: [a.clone(), b.clone()],
                    carrier_fit_mm: self.carrier_fit_mm,
                    corners: self.corners,
                });
            }
        }
        candidates
    }

    fn graph_candidate(
        &self,
        boundary: &FaceLoop,
        axis: [f64; 3],
        tolerance: f64,
    ) -> Option<NativeStripCandidate> {
        let rows = graph::lift_rows(
            &self.profile,
            boundary,
            &self.generators,
            axis,
            tolerance - self.carrier_fit_mm,
        )?;
        let [low, high] = rows;
        Some(NativeStripCandidate {
            carrier_fit_mm: self.carrier_fit_mm + low.fit_mm.max(high.fit_mm),
            profiles: [low.profile, high.profile],
            corners: self.corners,
        })
    }
}

/// The authored generating curve need not end at either boundary generator.
/// Retain the original basis and every exact restriction proposed by the
/// observed generator intersections. Reuse those immutable carrier inputs
/// for all cap chart candidates.
pub(super) struct NativeCandidates<'a> {
    boundary: &'a FaceLoop,
    axis: [f64; 3],
    tolerance: f64,
    profiles: Vec<FiniteProfile>,
}

impl<'a> NativeCandidates<'a> {
    pub(super) fn new(
        surface: &LinearExtrusionSupport,
        loops: &'a [FaceLoop],
        tolerance: f64,
    ) -> Option<Self> {
        let CurveSupport::BSpline(profile) = &surface.profile else {
            return None;
        };
        certified_bspline_extraction_error_mm(profile)?;
        let axis = normalize(surface.vector_mm, 0.)?;
        let [boundary] = loops else {
            return None;
        };
        let mut profiles = Vec::new();
        profiles.extend(FiniteProfile::new(
            profile.clone(),
            0.,
            boundary,
            axis,
            tolerance,
        ));
        if let Some(crops) = crop::profiles(profile, boundary, axis, tolerance) {
            profiles.extend(crops.into_iter().filter_map(|crop| {
                FiniteProfile::new(crop.profile, crop.fit_mm, boundary, axis, tolerance)
            }));
        }
        Some(Self {
            boundary,
            axis,
            tolerance,
            profiles,
        })
    }

    pub(super) fn basic(&self) -> impl Iterator<Item = NativeStripCandidate> + '_ {
        self.profiles
            .iter()
            .flat_map(|profile| profile.basic_candidates(self.boundary, self.axis, self.tolerance))
    }

    pub(super) fn lifted(&self) -> impl Iterator<Item = NativeStripCandidate> + '_ {
        self.profiles
            .iter()
            .filter_map(|profile| profile.graph_candidate(self.boundary, self.axis, self.tolerance))
    }
}
