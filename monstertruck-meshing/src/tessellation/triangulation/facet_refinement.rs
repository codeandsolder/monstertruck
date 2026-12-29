//! Conforming refinement of the actual filled facets. A trim segment belongs
//! to the shell's shared sample table, not to an individual face. All other
//! marked edges split in every incident triangle, including periodic aliases.

use super::{
    Faces, HashMap, MetricSpace, Point3, PolygonMesh, PreMeshableSurface, StandardVertex, Vector2,
    algo,
};
use monstertruck_core::analytic_support::AnalyticFacetModel;
use monstertruck_geometry::meridian_carrier::measure_analytic_facet;
use rustc_hash::FxHashSet as HashSet;
use std::collections::BTreeMap;

pub(super) type EdgeKey = [usize; 2];

pub(super) fn edge_key(a: usize, b: usize) -> EdgeKey { [a.min(b), a.max(b)] }

// A refinement pass either adds conforming samples or stops. The overall
// work ceiling is the existing surface-division cell budget; the pass
// ceiling additionally bounds pathological boundary slivers.
const MAX_REFINEMENT_PASSES: usize = 32;

#[derive(Default)]
struct Plan {
    edges: HashSet<EdgeKey>,
    centers: HashSet<usize>,
    unresolved: usize,
}

fn exceeds(model: &AnalyticFacetModel, triangle: [Point3; 3], tolerance: f64) -> bool {
    measure_analytic_facet(model, triangle, tolerance).is_none_or(|bound| bound > tolerance)
}

fn plan_refinement(
    mesh: &PolygonMesh,
    model: &AnalyticFacetModel,
    protected: &HashSet<EdgeKey>,
    tolerance: f64,
) -> Plan {
    let mut plan = Plan::default();
    for (index, triangle) in mesh.faces().triangle_iter().enumerate() {
        let points = triangle.map(|vertex| mesh.positions()[vertex.pos]);
        // Collapsed triangles are not filled facets.
        if (points[1] - points[0])
            .cross(&(points[2] - points[0]))
            .norm_squared()
            == 0.0
            || !exceeds(model, points, tolerance)
        {
            continue;
        }
        plan.unresolved += 1;
        if points
            .into_iter()
            .any(|point| exceeds(model, [point; 3], tolerance))
        {
            // Moving an authored endpoint would be source reconciliation.
            continue;
        }
        let mut bad_edges = Vec::new();
        let mut blocked = false;
        for i in 0..3 {
            let j = (i + 1) % 3;
            if exceeds(model, [points[i], points[j], points[j]], tolerance) {
                let key = edge_key(triangle[i].pos, triangle[j].pos);
                if protected.contains(&key) {
                    blocked = true;
                    break;
                }
                bad_edges.push(key);
            }
        }
        if blocked {
            continue;
        }
        if bad_edges.is_empty() {
            plan.centers.insert(index);
        } else {
            plan.edges.extend(bad_edges);
        }
    }
    plan
}

fn ordered_uvs(a: StandardVertex, b: StandardVertex) -> Option<[usize; 2]> {
    let pair = [a.uv?, b.uv?];
    Some(if a.pos <= b.pos {
        pair
    } else {
        [pair[1], pair[0]]
    })
}

// At a collapsed periodic section the endpoint's angular coordinate is
// arbitrary. Match the other endpoint's angle if the intervening orbit
// samples are the same physical point. Otherwise retain the actual chart.
fn pole_adjusted_uv(surface: &impl PreMeshableSurface, mut uv: Vector2, other: Vector2) -> Vector2 {
    let original = surface.evaluate(uv.x, uv.y);
    for (axis, period) in [surface.period_u(), surface.period_v()]
        .into_iter()
        .enumerate()
    {
        let Some(period) = period else { continue };
        if !super::boundary::sampled_periodic_collapse(
            surface,
            axis,
            super::Point2::new(uv.x, uv.y),
            period,
        ) {
            continue;
        }
        let mut candidate = uv;
        candidate[axis] = other[axis];
        if surface
            .evaluate(candidate.x, candidate.y)
            .distance(original)
            <= super::KERNEL_EPSILON
        {
            uv = candidate;
        }
    }
    uv
}

#[derive(Default)]
struct EdgeSite {
    point: Option<Point3>,
    charts: BTreeMap<[usize; 2], Vector2>,
    refused: bool,
}

impl EdgeSite {
    fn observe(
        &mut self,
        mesh: &PolygonMesh,
        surface: &impl PreMeshableSurface,
        a: StandardVertex,
        b: StandardVertex,
    ) {
        let Some(key) = ordered_uvs(a, b) else {
            self.refused = true;
            return;
        };
        if self.refused || self.charts.contains_key(&key) {
            return;
        }
        let [first, second] = key.map(|i| mesh.uv_coords()[i]);
        let uv = (pole_adjusted_uv(surface, first, second)
            + pole_adjusted_uv(surface, second, first))
            * 0.5;
        let point = surface.evaluate(uv.x, uv.y);
        let epsilon = super::KERNEL_EPSILON;
        if ![point.x, point.y, point.z].into_iter().all(f64::is_finite)
            || self
                .point
                .is_some_and(|existing| existing.distance(point) > epsilon)
            || [a, b]
                .into_iter()
                .any(|v| mesh.positions()[v.pos].distance(point) <= epsilon)
        {
            self.refused = true;
            return;
        }
        self.point.get_or_insert(point);
        self.charts.insert(key, uv);
    }
}

fn append_vertex(
    mesh: &mut PolygonMesh,
    surface: &impl PreMeshableSurface,
    pos: usize,
    uv: Vector2,
) -> StandardVertex {
    let vertex = StandardVertex {
        pos,
        uv: Some(mesh.uv_coords().len()),
        nor: Some(mesh.normals().len()),
    };
    mesh.push_uv_coord(uv);
    mesh.extend_normals([surface.normal(uv.x, uv.y)]);
    vertex
}

fn create_edge_vertices(
    mesh: &mut PolygonMesh,
    surface: &impl PreMeshableSurface,
    edges: &HashSet<EdgeKey>,
) -> HashMap<EdgeKey, BTreeMap<[usize; 2], StandardVertex>> {
    let mut sites = BTreeMap::<EdgeKey, EdgeSite>::new();
    for triangle in mesh.faces().triangle_iter() {
        for i in 0..3 {
            let [a, b] = [triangle[i], triangle[(i + 1) % 3]];
            let key = edge_key(a.pos, b.pos);
            if edges.contains(&key) {
                sites.entry(key).or_default().observe(mesh, surface, a, b);
            }
        }
    }
    sites
        .into_iter()
        .filter_map(|(key, site)| {
            let point = site.point.filter(|_| !site.refused)?;
            let pos = mesh.positions().len();
            mesh.push_position(point);
            let vertices = site
                .charts
                .into_iter()
                .map(|(chart, uv)| (chart, append_vertex(mesh, surface, pos, uv)))
                .collect();
            Some((key, vertices))
        })
        .collect()
}

fn append_center(
    mesh: &mut PolygonMesh,
    surface: &impl PreMeshableSurface,
    triangle: [StandardVertex; 3],
) -> Option<StandardVertex> {
    let [Some(a), Some(b), Some(c)] = triangle.map(|vertex| vertex.uv.map(|i| mesh.uv_coords()[i]))
    else {
        return None;
    };
    let uv = a + ((b - a) + (c - a)) / 3.0;
    let point = surface.evaluate(uv.x, uv.y);
    if ![point.x, point.y, point.z].into_iter().all(f64::is_finite)
        || triangle
            .iter()
            .any(|vertex| mesh.positions()[vertex.pos].distance(point) <= super::KERNEL_EPSILON)
    {
        return None;
    }
    let pos = mesh.positions().len();
    mesh.push_position(point);
    Some(append_vertex(mesh, surface, pos, uv))
}

fn split_triangle(
    triangle: [StandardVertex; 3],
    midpoints: [Option<StandardVertex>; 3],
    output: &mut Vec<[StandardVertex; 3]>,
) {
    if let [Some(a), Some(b), Some(c)] = midpoints {
        output.extend([
            [triangle[0], a, c],
            [a, triangle[1], b],
            [c, b, triangle[2]],
            [a, b, c],
        ]);
        return;
    }
    let Some(edge) =
        (0..3).find(|&edge| midpoints[edge].is_some() && midpoints[(edge + 2) % 3].is_none())
    else {
        output.push(triangle);
        return;
    };
    let [a, b, c] = [
        triangle[edge],
        triangle[(edge + 1) % 3],
        triangle[(edge + 2) % 3],
    ];
    let Some(middle) = midpoints[edge] else {
        return;
    };
    if let Some(next) = midpoints[(edge + 1) % 3] {
        output.extend([[middle, b, next], [a, middle, c], [middle, next, c]]);
    } else {
        output.extend([[a, middle, c], [middle, b, c]]);
    }
}

fn refine_pass(mesh: &mut PolygonMesh, surface: &impl PreMeshableSurface, plan: &Plan) -> bool {
    let midpoints = create_edge_vertices(mesh, surface, &plan.edges);
    if midpoints.is_empty() && plan.centers.is_empty() {
        return false;
    }
    let triangles = mesh.faces().triangle_iter().collect::<Vec<_>>();
    let mut output =
        Vec::with_capacity(triangles.len() + midpoints.len() * 2 + plan.centers.len() * 2);
    for (index, triangle) in triangles.iter().copied().enumerate() {
        let mids = std::array::from_fn(|i| {
            let [a, b] = [triangle[i], triangle[(i + 1) % 3]];
            midpoints
                .get(&edge_key(a.pos, b.pos))?
                .get(&ordered_uvs(a, b)?)
                .copied()
        });
        if mids.iter().all(Option::is_none)
            && plan.centers.contains(&index)
            && let Some(center) = append_center(mesh, surface, triangle)
        {
            output.extend(std::array::from_fn::<_, 3, _>(|i| {
                [triangle[i], triangle[(i + 1) % 3], center]
            }));
        } else {
            split_triangle(triangle, mids, &mut output);
        }
    }
    if output.len() == triangles.len() {
        return false;
    }
    mesh.replace_faces(Faces::from_tri_and_quad_faces(output, Vec::new()))
        .is_ok()
}

// Refinement of a collapsed chart can produce two adjacent position IDs
// for the exact same lifted chart sample. Retain the chart connectivity
// during subdivision, then contract only such singular interior edges.
fn same_chart_site(mesh: &PolygonMesh, first: StandardVertex, second: StandardVertex) -> bool {
    if first.pos == second.pos || mesh.positions()[first.pos] != mesh.positions()[second.pos] {
        return false;
    }
    let Some((first_uv, second_uv)) = first
        .uv
        .zip(second.uv)
        .map(|(first, second)| (mesh.uv_coords()[first], mesh.uv_coords()[second]))
    else {
        return false;
    };
    let point = mesh.positions()[first.pos];
    [point.x, point.y, point.z, first_uv.x, first_uv.y]
        .into_iter()
        .all(f64::is_finite)
        && first_uv == second_uv
}

type VertexLink = HashMap<usize, [usize; 2]>;

fn vertex_link(
    position: usize,
    triangles: &[[StandardVertex; 3]],
    active: &[bool],
    incidents: &[usize],
) -> Option<VertexLink> {
    let mut link = VertexLink::default();
    for &index in incidents {
        if !active[index] {
            continue;
        }
        let triangle = triangles[index];
        let corner = triangle.iter().position(|v| v.pos == position)?;
        let previous = triangle[(corner + 2) % 3].pos;
        let next = triangle[(corner + 1) % 3].pos;
        if previous == next || previous == position || next == position {
            return None;
        }
        link.entry(previous).or_default()[0] += 1;
        link.entry(next).or_default()[1] += 1;
    }
    link.values()
        .all(|uses| uses.iter().all(|&count| count <= 1))
        .then_some(link)
}

fn alias_root(aliases: &HashMap<usize, usize>, mut position: usize) -> usize {
    while let Some(&next) = aliases.get(&position) {
        position = next;
    }
    position
}

fn contraction(
    mesh: &PolygonMesh,
    triangles: &[[StandardVertex; 3]],
    active: &[bool],
    incidents: &HashMap<usize, Vec<usize>>,
    fixed_positions: &HashSet<usize>,
    original_positions: usize,
    [a, b]: EdgeKey,
) -> Option<(usize, usize)> {
    let first = incidents.get(&a)?;
    let link_a = vertex_link(a, triangles, active, first)?;
    let link_b = vertex_link(b, triangles, active, incidents.get(&b)?)?;
    // Contract an interior edge only. The link condition guarantees that
    // the two triangles incident to it are all the cells that collapse.
    if link_a.get(&b)? != &[1, 1] || link_b.get(&a)? != &[1, 1] {
        return None;
    }
    let mut opposite = Vec::new();
    for &index in first {
        if !active[index] {
            continue;
        }
        let triangle = triangles[index];
        let Some(second) = triangle.iter().find(|v| v.pos == b) else {
            continue;
        };
        let first = triangle.iter().find(|v| v.pos == a)?;
        if !same_chart_site(mesh, *first, *second) {
            return None;
        }
        opposite.push(triangle.iter().find(|v| v.pos != a && v.pos != b)?.pos);
    }
    if opposite.len() != 2 || opposite[0] == opposite[1] {
        return None;
    }
    let common = link_a
        .keys()
        .filter(|v| link_b.contains_key(*v))
        .collect::<Vec<_>>();
    if common.len() != 2 || common.into_iter().any(|v| !opposite.contains(v)) {
        return None;
    }
    // A common link edge, not just common vertices, would turn two
    // previously filled cells into duplicate facets after the quotient.
    if [a, b].into_iter().all(|position| {
        incidents[&position].iter().any(|&index| {
            active[index]
                && opposite
                    .iter()
                    .all(|id| triangles[index].iter().any(|v| v.pos == *id))
        })
    }) {
        return None;
    }
    // Preserve every original CDT ID, native boundary sample and
    // topological boundary vertex. A refinement can add an alias of
    // one of these, but cannot merge two of them.
    let fixed = |position, link: &VertexLink| {
        position < original_positions
            || fixed_positions.contains(&position)
            || link.values().any(|uses| *uses != [1, 1])
    };
    match (fixed(a, &link_a), fixed(b, &link_b)) {
        (true, true) => None,
        (false, true) => Some((b, a)),
        _ => Some((a, b)),
    }
}

// Refinement at a singularity can map two distinct local chart sites to
// exactly the same position AND UV. Keep their zero cells during refinement
// so adjoining splits stay conforming, then contract only the connected
// local aliases. Never weld other coincident positions across the face.
fn collapse_refinement_aliases(
    mesh: &mut PolygonMesh,
    protected: &HashSet<EdgeKey>,
    original_positions: usize,
) {
    use std::collections::BTreeSet;
    let mut sites = BTreeSet::new();
    for triangle in mesh.faces().triangle_iter() {
        for i in 0..3 {
            let [a, b] = [triangle[i], triangle[(i + 1) % 3]];
            if a.pos.max(b.pos) >= original_positions && same_chart_site(mesh, a, b) {
                sites.insert(edge_key(a.pos, b.pos));
            }
        }
    }
    if sites.is_empty() {
        return;
    }
    let mut triangles = mesh.faces().triangle_iter().collect::<Vec<_>>();
    let mut active = vec![true; triangles.len()];
    let protected = protected.iter().flatten().copied().collect::<HashSet<_>>();
    let mut incidents = sites
        .iter()
        .flatten()
        .map(|&id| (id, Vec::new()))
        .collect::<HashMap<_, _>>();
    for (index, triangle) in triangles.iter().enumerate() {
        for vertex in triangle {
            if let Some(incident) = incidents.get_mut(&vertex.pos) {
                incident.push(index);
            }
        }
    }
    let mut aliases = HashMap::default();
    for pair in sites {
        let [a, b] = pair.map(|position| alias_root(&aliases, position));
        if a == b {
            continue;
        }
        let Some((keep, remove)) = contraction(
            mesh,
            &triangles,
            &active,
            &incidents,
            &protected,
            original_positions,
            [a.min(b), a.max(b)],
        ) else {
            continue;
        };
        let Some(removed) = incidents.remove(&remove) else {
            continue;
        };
        for &idx in &removed {
            if !active[idx] {
                continue;
            }
            let triangle = &mut triangles[idx];
            for vertex in triangle.iter_mut().filter(|v| v.pos == remove) {
                vertex.pos = keep;
            }
            let [a, b, c] = (*triangle).map(|v| v.pos);
            active[idx] = a != b && b != c && a != c;
        }
        if let Some(kept) = incidents.get_mut(&keep) {
            kept.extend(removed);
        }
        aliases.insert(remove, keep);
    }
    if !aliases.is_empty() {
        let triangles = triangles
            .into_iter()
            .zip(active)
            .filter_map(|(triangle, active)| active.then_some(triangle))
            .collect();
        let _ = mesh.replace_faces(Faces::from_tri_and_quad_faces(triangles, Vec::new()));
    }
}

/// Refine only when a continuous carrier bound requires it. Returning a
/// coarse approximation remains possible for incompatible source samples
/// or exhausted work budgets, but the remaining violations are reported.
pub(super) fn refine_facets(
    mesh: &mut PolygonMesh,
    surface: &impl PreMeshableSurface,
    protected: &HashSet<EdgeKey>,
    tolerance: f64,
) {
    let Some(model) = surface.analytic_facet_model() else {
        return;
    };
    let budget = usize::try_from(algo::surface::MAX_PARAMETER_DIVISION_CELLS)
        .unwrap_or(usize::MAX)
        .saturating_mul(2);
    let original_positions = mesh.positions().len();
    for pass in 0..=MAX_REFINEMENT_PASSES {
        let plan = plan_refinement(mesh, &model, protected, tolerance);
        if plan.unresolved == 0 {
            break;
        }
        if pass == MAX_REFINEMENT_PASSES
            || mesh.faces().triangle_iter().count().saturating_add(
                plan.edges
                    .len()
                    .saturating_mul(2)
                    .saturating_add(plan.centers.len().saturating_mul(2)),
            ) > budget
            || !refine_pass(mesh, surface, &plan)
        {
            super::diagnostics::observe_unresolved_facets(plan.unresolved, tolerance);
            break;
        }
    }
    if mesh.positions().len() > original_positions {
        collapse_refinement_aliases(mesh, protected, original_positions);
    }
}

#[cfg(test)]
mod tests {
    use super::super::StandardAttributes;
    use super::*;
    use monstertruck_geometry::prelude::Vector3;

    fn collapsed_fan(point: Point3, chart: Vector2) -> PolygonMesh {
        let positions = vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
            Point3::origin(),
            point,
            Point3::origin(),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(3.0, 2.0, 0.0),
        ];
        let mut uv_coords = positions
            .iter()
            .map(|p| Vector2::new(p.x, p.y))
            .collect::<Vec<_>>();
        uv_coords[5] = chart;
        let corner = |pos| StandardVertex {
            pos,
            uv: Some(pos),
            nor: Some(pos),
        };
        let triangles = [
            [4, 0, 1],
            [4, 1, 5],
            [5, 1, 2],
            [5, 2, 3],
            [5, 3, 4],
            [4, 3, 0],
            // Coincident but not locally adjacent: retain its distinct ID.
            [6, 8, 7],
        ]
        .map(|triangle| triangle.map(corner))
        .to_vec();
        PolygonMesh::new_unchecked(
            StandardAttributes {
                normals: vec![Vector3::z(); positions.len()],
                positions,
                uv_coords,
            },
            Faces::from_tri_and_quad_faces(triangles, Vec::new()),
        )
    }

    #[test]
    fn exact_adjacent_refinement_alias_retains_filled_facets_and_boundary() {
        let mut mesh = collapsed_fan(Point3::origin(), Vector2::zeros());
        let before = mesh.tri_faces().to_vec();
        let boundary = [
            edge_key(0, 1),
            edge_key(1, 2),
            edge_key(2, 3),
            edge_key(3, 0),
        ]
        .into_iter()
        .collect();
        collapse_refinement_aliases(&mut mesh, &boundary, 5);
        let expected = [0, 2, 3, 5, 6].map(|i| {
            before[i].map(|mut v| {
                if v.pos == 5 {
                    v.pos = 4;
                }
                v
            })
        });
        assert_eq!(mesh.tri_faces(), &expected);
        // Only position IDs of the two exact local aliases change.
        // UVs, normals, original boundary edges, and the disconnected
        // coincident site remain intact.
        for triangle in mesh.tri_faces() {
            let [a, b, c] = triangle.map(|v| mesh.positions()[v.pos]);
            assert!((b - a).cross(&(c - a)).norm() > 0.0);
        }
    }

    #[test]
    fn coincident_chart_and_native_controls_are_not_welded() {
        for (point, chart, original_positions, protect_alias) in [
            (
                Point3::origin(),
                Vector2::new(std::f64::consts::TAU, 0.0),
                5,
                false,
            ),
            (Point3::new(1e-14, 0.0, 0.0), Vector2::zeros(), 5, false),
            (Point3::origin(), Vector2::zeros(), 6, false),
            (Point3::origin(), Vector2::zeros(), 5, true),
        ] {
            let mut mesh = collapsed_fan(point, chart);
            let before = mesh.tri_faces().to_vec();
            let protected = protect_alias
                .then_some(edge_key(4, 5))
                .into_iter()
                .collect();
            collapse_refinement_aliases(&mut mesh, &protected, original_positions);
            assert_eq!(mesh.tri_faces(), before.as_slice());
        }
    }
}
