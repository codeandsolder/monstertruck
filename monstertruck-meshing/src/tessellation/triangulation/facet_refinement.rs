//! Conforming refinement of the actual filled facets. A trim segment belongs
//! to the shell's shared sample table, not to an individual face. All other
//! marked edges split in every incident triangle, including periodic aliases.

use super::{
    Faces, HashMap, InnerSpace, MetricSpace, Point3, PolygonMesh, PreMeshableSurface,
    StandardVertex, Vector2, algo,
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
            .cross(points[2] - points[0])
            .magnitude2()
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
    for pass in 0..=MAX_REFINEMENT_PASSES {
        let plan = plan_refinement(mesh, &model, protected, tolerance);
        if plan.unresolved == 0 {
            return;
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
            return;
        }
    }
}
