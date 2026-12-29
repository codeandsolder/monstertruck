#![expect(
    clippy::similar_names,
    reason = "parameter grid and indexed mesh names encode paired geometric axes and topology"
)]

use super::facet_refinement::{EdgeKey, edge_key as position_edge_key, refine_facets};
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;
use rustc_hash::FxHashSet as HashSet;
use std::collections::BTreeMap;

use super::grid_topology::{covers_period, position_identities};
use super::{
    AffinePoint, Cdt, CdtEdge, Faces, FixedVertexHandle, HashMap, InnerFaceIterator, Instant,
    KERNEL_EPSILON, MIN_ALLOWED_VALUE, MetricSpace, Origin, ParametricSurface3D, Point2, Point3,
    PolygonMesh, PreMeshableSurface, SPoint2, StandardAttributes, StandardVertex,
    StructuringFilter, TessellationPrimitiveMode, TessellationPrimitiveOptions, Triangulation,
    Vector2, Vector3, VertexIterator, array, boundary, log_mesh_trace,
};
use boundary::{ConstraintVertices, PolyBoundary, UvKey};

const MAX_SURFACE_SPAN_INTERVALS: usize = 32;

pub(super) fn spade_round(x: f64) -> f64 {
    if f64::abs(x) < MIN_ALLOWED_VALUE {
        0.0
    } else {
        x
    }
}

fn add_constraint_through_existing_vertices(
    triangulation: &mut Cdt,
    split_vertices: &ConstraintVertices,
    front: (FixedVertexHandle, Point2),
    back: (FixedVertexHandle, Point2),
) {
    if front.0 == back.0 {
        return;
    }
    let handles = split_vertices.chain(front, back);
    handles.windows(2).for_each(|window| {
        if window[0] != window[1] && triangulation.can_add_constraint(window[0], window[1]) {
            triangulation.add_constraint(window[0], window[1]);
        }
    });
}

/// Tessellates a bounded surface without any trimming.
///
/// Generates a structured grid from parameter division, then triangulates
/// each quad cell into two triangles. Skips CDT and inclusion tests entirely.
pub(super) fn untrimmed_tessellation<S>(
    surface: &S,
    range: ((f64, f64), (f64, f64)),
    tolerance: f64,
    primitive_mode: TessellationPrimitiveMode,
) -> PolygonMesh
where
    S: PreMeshableSurface,
{
    let (udiv, vdiv) = surface.parameter_division(range, tolerance);
    let periodic_u = covers_period(range.0, surface.period_u());
    let periodic_v = covers_period(range.1, surface.period_v());
    // A complete ring needs at least three segments. The transverse axis
    // needs an interior section if both ends collapse to poles.
    let udiv = densify_divisions(
        udiv,
        range.0,
        if periodic_u {
            3
        } else if periodic_v {
            2
        } else {
            1
        },
    );
    let vdiv = densify_divisions(
        vdiv,
        range.1,
        if periodic_v {
            3
        } else if periodic_u {
            2
        } else {
            1
        },
    );
    let nu = udiv.len();
    let nv = vdiv.len();
    let mut positions = Vec::with_capacity(nu * nv);
    let mut uv_coords = Vec::with_capacity(nu * nv);
    let mut normals = Vec::with_capacity(nu * nv);
    for u in &udiv {
        for v in &vdiv {
            positions.push(surface.evaluate(*u, *v));
            uv_coords.push(Vector2::new(*u, *v));
            normals.push(surface.normal(*u, *v));
        }
    }
    let ids = position_identities(surface, &udiv, &vdiv, &positions, periodic_u, periodic_v);
    let sv = |i: usize, j: usize| {
        let k = i * nv + j;
        StandardVertex {
            pos: ids[k],
            uv: Some(k),
            nor: Some(k),
        }
    };
    let mut faces = Faces::default();
    for i in 0..nu - 1 {
        for j in 0..nv - 1 {
            let [a, b, c, d] = [sv(i, j), sv(i + 1, j), sv(i + 1, j + 1), sv(i, j + 1)];
            if primitive_mode == TessellationPrimitiveMode::Triangles {
                for triangle in [[a, b, c], [a, c, d]] {
                    let [a, b, c] = triangle;
                    if a.pos != b.pos && b.pos != c.pos && a.pos != c.pos {
                        faces.push(triangle);
                    }
                }
            } else {
                // A singular side of a quad is a triangle, not a second
                // physical vertex with the same position.
                let corners = [a, b, c, d];
                if corners
                    .iter()
                    .enumerate()
                    .all(|(i, v)| corners[..i].iter().all(|w| v.pos != w.pos))
                {
                    faces.push(corners);
                    continue;
                }
                let mut polygon = corners.to_vec();
                polygon.dedup_by_key(|vertex| vertex.pos);
                if polygon
                    .first()
                    .zip(polygon.last())
                    .is_some_and(|(first, last)| first.pos == last.pos)
                {
                    polygon.pop();
                }
                if polygon.len() >= 3
                    && polygon
                        .iter()
                        .enumerate()
                        .all(|(i, v)| polygon[..i].iter().all(|w| v.pos != w.pos))
                {
                    faces.push(polygon);
                }
            }
        }
    }
    let mut mesh = PolygonMesh::new_unchecked(
        StandardAttributes {
            positions,
            uv_coords,
            normals,
        },
        faces,
    );
    refine_facets(&mut mesh, surface, &HashSet::default(), tolerance);
    if primitive_mode != TessellationPrimitiveMode::Triangles && mesh.quad_faces().is_empty() {
        merge_iso_grid_cells(&mut mesh, &udiv, &vdiv);
    }
    mesh
}

/// Tessellates one surface trimmed by polyline.
pub(super) fn trimming_tessellation<S>(
    surface: &S,
    polyboundary: &PolyBoundary,
    tolerance: f64,
    primitive_config: TessellationPrimitiveOptions,
    face_idx: usize,
) -> PolygonMesh
where
    S: PreMeshableSurface,
{
    if polyboundary.loops().is_empty() {
        return PolygonMesh::default();
    }
    // The CDT emits counterclockwise UV triangles. Structured cells and
    // primitive conversion retain that orientation. A spatial chord can
    // point opposite the differential normal on a coarse curved sliver;
    // that is not evidence that the entire parameter chart is reversed.
    if primitive_config.mode == TessellationPrimitiveMode::IsoQuads {
        iso_quad_trimmed_tessellation(surface, polyboundary, tolerance, face_idx)
    } else {
        let mut mesh = cdt_trimming_tessellation(surface, polyboundary, tolerance, face_idx, None);
        apply_primitive_mode(&mut mesh, primitive_config);
        mesh
    }
}

fn cdt_trimming_tessellation<S>(
    surface: &S,
    polyboundary: &PolyBoundary,
    tolerance: f64,
    face_idx: usize,
    grid: Option<(&[f64], &[f64])>,
) -> PolygonMesh
where
    S: PreMeshableSurface,
{
    let mut triangulation = Cdt::new();
    let mut boundary_map = HashMap::<FixedVertexHandle, Point3>::default();
    let insert_boundary_start = Instant::now();
    let (boundary_vertices, added_constraints, skipped_constraints) =
        polyboundary.insert_to(&mut triangulation, &mut boundary_map);
    log_mesh_trace(
        face_idx,
        "cdt_boundary",
        format!(
            "loops={} boundary_vertices={boundary_vertices} constraints={added_constraints} skipped_constraints={skipped_constraints}",
            polyboundary.loops().len(),
        ),
        insert_boundary_start,
    );
    let protected = if surface.analytic_facet_model().is_some() {
        triangulation
            .undirected_edges()
            .filter(|edge| edge.is_constraint_edge())
            .map(|edge| edge.vertices().map(|vertex| vertex.fix()))
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    let insert_surface_start = Instant::now();
    if let Some((udiv, vdiv)) = grid {
        insert_surface_grid(&mut triangulation, polyboundary, udiv.to_vec(), vdiv);
    } else {
        insert_surface(
            &mut triangulation,
            surface,
            polyboundary,
            tolerance,
            face_idx,
        );
    }
    log_mesh_trace(
        face_idx,
        "cdt_surface",
        format!("vertices={}", triangulation.num_vertices()),
        insert_surface_start,
    );
    let (mut mesh, protected) = triangulation_into_polymesh(
        triangulation.vertices(),
        triangulation.inner_faces(),
        surface,
        polyboundary,
        &boundary_map,
        &protected,
    );
    refine_facets(&mut mesh, surface, &protected, tolerance);
    mesh
}

/// Merge only two existing CDT triangles that exactly cover a grid cell.
/// A trim crossing a cell or an additional vertex prevents replacement.
/// The quad reuses the same position, UV and normal indices as its neighbors.
fn merge_iso_grid_cells(mesh: &mut PolygonMesh, udiv: &[f64], vdiv: &[f64]) {
    type Cell = (usize, usize);
    let mut cells = BTreeMap::<Cell, Vec<usize>>::new();
    for (index, triangle) in mesh.tri_faces().iter().enumerate() {
        let [Some(a), Some(b), Some(c)] =
            triangle.map(|vertex| vertex.uv.and_then(|i| mesh.uv_coords().get(i).copied()))
        else {
            continue;
        };
        let center = (a + b + c) / 3.0;
        if let (Some(i), Some(j)) = (
            parameter_cell_index(udiv, center.x),
            parameter_cell_index(vdiv, center.y),
        ) {
            cells.entry((i, j)).or_default().push(index);
        }
    }
    let mut removed = vec![false; mesh.tri_faces().len()];
    let mut quads = Vec::new();
    for ((i, j), indices) in cells {
        let [first, second] = indices.as_slice() else {
            continue;
        };
        let corners = [
            Vector2::new(udiv[i], vdiv[j]),
            Vector2::new(udiv[i + 1], vdiv[j]),
            Vector2::new(udiv[i + 1], vdiv[j + 1]),
            Vector2::new(udiv[i], vdiv[j + 1]),
        ];
        let mut vertices = [None; 4];
        let mut valid = true;
        for vertex in mesh.tri_faces()[*first]
            .iter()
            .chain(&mesh.tri_faces()[*second])
        {
            let Some(corner) = vertex
                .uv
                .and_then(|index| corners.iter().position(|uv| *uv == mesh.uv_coords()[index]))
            else {
                valid = false;
                break;
            };
            if vertices[corner].is_some_and(|existing| existing != *vertex) {
                valid = false;
                break;
            }
            vertices[corner] = Some(*vertex);
        }
        if valid && let [Some(a), Some(b), Some(c), Some(d)] = vertices {
            let first_triangle = &mesh.tri_faces()[*first];
            let second_triangle = &mesh.tri_faces()[*second];
            let shared =
                |vertex| first_triangle.contains(&vertex) && second_triangle.contains(&vertex);
            let quad = if shared(a) && shared(c) {
                [a, b, c, d]
            } else if shared(b) && shared(d) {
                [b, c, d, a]
            } else {
                continue;
            };
            removed[*first] = true;
            removed[*second] = true;
            quads.push(quad);
        }
    }
    let triangles = mesh
        .tri_faces()
        .iter()
        .copied()
        .zip(removed)
        .filter_map(|(triangle, removed)| (!removed).then_some(triangle))
        .collect();
    let _ = mesh.replace_faces(Faces::from_tri_and_quad_faces(triangles, quads));
}

fn iso_quad_trimmed_tessellation<S>(
    surface: &S,
    polyboundary: &PolyBoundary,
    tolerance: f64,
    face_idx: usize,
) -> PolygonMesh
where
    S: PreMeshableSurface,
{
    let range = (
        (polyboundary.uv_min().x, polyboundary.uv_max().x),
        (polyboundary.uv_min().y, polyboundary.uv_max().y),
    );
    let (udiv, vdiv) = densify_surface_divisions(
        &surface,
        range,
        surface.parameter_division(range, tolerance),
        tolerance,
    );
    let mut mesh = cdt_trimming_tessellation(
        surface,
        polyboundary,
        tolerance,
        face_idx,
        Some((&udiv, &vdiv)),
    );
    merge_iso_grid_cells(&mut mesh, &udiv, &vdiv);
    mesh
}

fn parameter_cell_index(parameters: &[f64], value: f64) -> Option<usize> {
    if parameters.len() < 2 || value < parameters[0] || value > parameters[parameters.len() - 1] {
        None
    } else {
        let upper = parameters.partition_point(|sample| *sample <= value);
        if upper == 0 {
            None
        } else if upper >= parameters.len() {
            Some(parameters.len() - 2)
        } else {
            Some(upper - 1)
        }
    }
}

fn apply_primitive_mode(mesh: &mut PolygonMesh, primitive_config: TessellationPrimitiveOptions) {
    if primitive_config.mode != TessellationPrimitiveMode::Triangles {
        mesh.quadrangulate(
            primitive_config.plane_tolerance,
            primitive_config.score_tolerance,
        );
        if primitive_config.mode == TessellationPrimitiveMode::AllQuads
            && !mesh.tri_faces().is_empty()
        {
            subdivide_polygons_to_quads(mesh, primitive_config);
        }
    }
}

/// Subdivide every element using common edge midpoints. Subdivision is a
/// shell-level decision: neighbors must subdivide even an already paired
/// quad, or a mid-edge vertex would end at an unsplit polygon edge.
pub(super) fn subdivide_polygons_to_quads(
    mesh: &mut PolygonMesh,
    primitive_config: TessellationPrimitiveOptions,
) {
    let normal_blend_angle = primitive_config.normal_blend_angle;
    let triangles = mesh.faces().triangle_iter().collect::<Vec<_>>();
    let mut quadrangles = Vec::new();
    let mut midpoint_cache = MidpointCache::default();
    for triangle in triangles {
        let [vertex0, vertex1, vertex2] = triangle;
        let midpoints = [(vertex0, vertex1), (vertex1, vertex2), (vertex2, vertex0)]
            .map(|(a, b)| midpoint_for_edge(mesh, &mut midpoint_cache, a, b, normal_blend_angle));
        let [midpoint01, midpoint12, midpoint20] = midpoints;
        let center = create_centroid_vertex(mesh, triangle, normal_blend_angle);
        for quad in [
            [vertex0, midpoint01, center, midpoint20],
            [vertex1, midpoint12, center, midpoint01],
            [vertex2, midpoint20, center, midpoint12],
        ] {
            if quad_passes_quality_gates(
                quad.map(|vertex| mesh.positions()[vertex.pos]),
                primitive_config,
            ) {
                quadrangles.push(quad);
            } else {
                // Preserve both triangles of the rejected quad with the same
                // four boundary segments. The existing collapsed-quad quality
                // representation must not remove a shared midpoint.
                let [a, b, c, d] = quad;
                quadrangles.extend([[a, b, c, c], [a, c, d, d]]);
            }
        }
    }
    let _ = mesh.replace_faces(Faces::from_tri_and_quad_faces(Vec::new(), quadrangles));
}

type VertexKey = (usize, Option<usize>, Option<usize>);

#[derive(Default)]
struct MidpointCache {
    positions: HashMap<[usize; 2], usize>,
    attributes: HashMap<(VertexKey, VertexKey), StandardVertex>,
}

fn midpoint_for_edge(
    mesh: &mut PolygonMesh,
    midpoint_cache: &mut MidpointCache,
    vertex0: StandardVertex,
    vertex1: StandardVertex,
    normal_blend_angle: f64,
) -> StandardVertex {
    let key = edge_key(vertex0, vertex1);
    *midpoint_cache.attributes.entry(key).or_insert_with(|| {
        let position_key = [vertex0.pos.min(vertex1.pos), vertex0.pos.max(vertex1.pos)];
        let position = *midpoint_cache
            .positions
            .entry(position_key)
            .or_insert_with(|| {
                let point = mesh.positions()[vertex0.pos].midpoint(mesh.positions()[vertex1.pos]);
                let index = mesh.positions().len();
                mesh.push_position(point);
                index
            });
        create_midpoint_vertex(mesh, vertex0, vertex1, normal_blend_angle, position)
    })
}

fn edge_key(vertex0: StandardVertex, vertex1: StandardVertex) -> (VertexKey, VertexKey) {
    let key0 = (vertex0.pos, vertex0.uv, vertex0.nor);
    let key1 = (vertex1.pos, vertex1.uv, vertex1.nor);
    if key0 <= key1 {
        (key0, key1)
    } else {
        (key1, key0)
    }
}

fn quad_passes_quality_gates(
    quad: [Point3; 4],
    primitive_config: TessellationPrimitiveOptions,
) -> bool {
    let area = quad_area(quad);
    let convex = is_convex_quad(quad);
    let corner_angles_ok = quad.iter().enumerate().all(|(index, _)| {
        corner_angle(quad, index)
            .is_some_and(|angle| angle <= primitive_config.maximum_corner_angle)
    });
    area >= primitive_config.minimum_area && convex && corner_angles_ok
}

fn quad_area(quad: [Point3; 4]) -> f64 {
    triangle_area(quad[0], quad[1], quad[2]) + triangle_area(quad[0], quad[2], quad[3])
}

fn triangle_area(point0: Point3, point1: Point3, point2: Point3) -> f64 {
    let vector0 = point1.position_vector() - point0.position_vector();
    let vector1 = point2.position_vector() - point0.position_vector();
    vector0.cross(&vector1).norm() * 0.5
}

fn unit_edge(edge: Vector3) -> Option<Vector3> {
    let length = edge.norm();
    (length.is_finite() && length > 0.0).then(|| edge / length)
}

fn is_convex_quad(quad: [Point3; 4]) -> bool {
    // All turns must have the same orientation. Normalize the edges before
    // comparing the turns: an unnormalized cross-dot-cross scales as length
    // to the fourth power, whereas convexity is independent of physical units.
    let [Some(a), Some(b), Some(c), Some(d)] =
        std::array::from_fn(|i| unit_edge(quad[(i + 1) % 4] - quad[i]))
    else {
        return false;
    };
    let edges = [a, b, c, d];
    let turns = std::array::from_fn::<_, 4, _>(|i| edges[i].cross(&(edges[(i + 1) % 4])));
    let Some(normal) = turns
        .iter()
        .copied()
        .max_by(|a, b| a.norm_squared().total_cmp(&b.norm_squared()))
        .and_then(unit_edge)
    else {
        return false;
    };
    let angular_slack = 64.0 * f64::EPSILON;
    turns
        .into_iter()
        .all(|turn| turn.dot(&normal) >= -angular_slack)
}

fn corner_angle(quad: [Point3; 4], index: usize) -> Option<f64> {
    let current = quad[index];
    let incoming = unit_edge(quad[(index + 3) % 4] - current)?;
    let outgoing = unit_edge(quad[(index + 1) % 4] - current)?;
    Some(
        incoming
            .cross(&outgoing)
            .norm()
            .atan2(incoming.dot(&outgoing)),
    )
}

fn create_midpoint_vertex(
    mesh: &mut PolygonMesh,
    vertex0: StandardVertex,
    vertex1: StandardVertex,
    normal_blend_angle: f64,
    position_index: usize,
) -> StandardVertex {
    let uv_coord = match (vertex0.uv, vertex1.uv) {
        (Some(index0), Some(index1)) => {
            Some((mesh.uv_coords()[index0] + mesh.uv_coords()[index1]) / 2.0)
        }
        _ => None,
    };
    let uv_index = uv_coord.map(|uv_coord| {
        let index = mesh.uv_coords().len();
        mesh.push_uv_coord(uv_coord);
        index
    });

    let normal = match (vertex0.nor, vertex1.nor) {
        (Some(index0), Some(index1)) => Some(blend_normals(
            mesh.normals()[index0],
            mesh.normals()[index1],
            normal_blend_angle,
        )),
        _ => None,
    };
    let normal_index = normal.map(|normal| {
        let index = mesh.normals().len();
        mesh.extend_normals([normal]);
        index
    });

    StandardVertex {
        pos: position_index,
        uv: uv_index,
        nor: normal_index,
    }
}

fn create_centroid_vertex(
    mesh: &mut PolygonMesh,
    triangle: [StandardVertex; 3],
    normal_blend_angle: f64,
) -> StandardVertex {
    let [vertex0, vertex1, vertex2] = triangle;
    let point0 = mesh.positions()[vertex0.pos];
    let point1 = mesh.positions()[vertex1.pos];
    let point2 = mesh.positions()[vertex2.pos];
    let position = Point3::from(
        (point0.position_vector() + point1.position_vector() + point2.position_vector()) / 3.0,
    );
    let position_index = mesh.positions().len();
    mesh.push_position(position);

    let uv_coord = match (vertex0.uv, vertex1.uv, vertex2.uv) {
        (Some(index0), Some(index1), Some(index2)) => Some(
            (mesh.uv_coords()[index0] + mesh.uv_coords()[index1] + mesh.uv_coords()[index2]) / 3.0,
        ),
        _ => None,
    };
    let uv_index = uv_coord.map(|uv_coord| {
        let index = mesh.uv_coords().len();
        mesh.push_uv_coord(uv_coord);
        index
    });

    let normal = match (vertex0.nor, vertex1.nor, vertex2.nor) {
        (Some(index0), Some(index1), Some(index2)) => {
            let normal01 = blend_normals(
                mesh.normals()[index0],
                mesh.normals()[index1],
                normal_blend_angle,
            );
            Some(blend_normals(
                normal01,
                mesh.normals()[index2],
                normal_blend_angle,
            ))
        }
        _ => None,
    };
    let normal_index = normal.map(|normal| {
        let index = mesh.normals().len();
        mesh.extend_normals([normal]);
        index
    });

    StandardVertex {
        pos: position_index,
        uv: uv_index,
        nor: normal_index,
    }
}

fn blend_normals(normal0: Vector3, normal1: Vector3, normal_blend_angle: f64) -> Vector3 {
    let cosine = normal0.dot(&normal1);
    let min_cosine = f64::cos(normal_blend_angle);
    let blended = if cosine < min_cosine {
        normal0
    } else {
        normal0 + normal1
    };
    let magnitude = blended.norm();
    if magnitude.so_small() {
        normal0
    } else {
        blended / magnitude
    }
}

fn surface_axis_point<S: ParametricSurface3D>(
    surface: &S,
    axis: usize,
    axis_value: f64,
    other_value: f64,
) -> Point3 {
    if axis == 0 {
        surface.evaluate(axis_value, other_value)
    } else {
        surface.evaluate(other_value, axis_value)
    }
}

fn division_axis_length<S: ParametricSurface3D>(
    surface: &S,
    divisions: &[f64],
    axis: usize,
    other_value: f64,
) -> f64 {
    divisions
        .windows(2)
        .map(|window| {
            surface_axis_point(surface, axis, window[0], other_value).distance(surface_axis_point(
                surface,
                axis,
                window[1],
                other_value,
            ))
        })
        .sum()
}

fn desired_span_intervals(length: f64, tolerance: f64) -> usize {
    let max_segment_length = f64::max(
        tolerance * DEFAULT_NUMERICAL_TOLERANCES.surface_span_factor,
        KERNEL_EPSILON,
    );
    if length.is_finite() && max_segment_length.is_finite() && max_segment_length > 0.0 {
        let required = f64::ceil(length / max_segment_length).max(1.0);
        let mut intervals = 1usize;
        while intervals < MAX_SURFACE_SPAN_INTERVALS && crate::count_as_f64(intervals) < required {
            intervals += 1;
        }
        intervals
    } else {
        1
    }
}

fn densify_divisions(
    mut divisions: Vec<f64>,
    range: (f64, f64),
    desired_intervals: usize,
) -> Vec<f64> {
    if divisions.len() < 2 {
        divisions = vec![range.0, range.1];
    }
    if let (Some(start), Some(end)) = (divisions.first().copied(), divisions.last().copied())
        && desired_intervals > divisions.len().saturating_sub(1)
        && start.is_finite()
        && end.is_finite()
        && !(end - start).so_small()
    {
        divisions = (0..=desired_intervals)
            .map(|index| {
                start
                    + (end - start) * crate::count_as_f64(index)
                        / crate::count_as_f64(desired_intervals)
            })
            .collect();
    }
    divisions
}

fn densify_surface_divisions<S: ParametricSurface3D>(
    surface: &S,
    range: ((f64, f64), (f64, f64)),
    divisions: (Vec<f64>, Vec<f64>),
    tolerance: f64,
) -> (Vec<f64>, Vec<f64>) {
    let (udiv, vdiv) = divisions;
    let vmid = f64::midpoint(range.1.0, range.1.1);
    let umid = f64::midpoint(range.0.0, range.0.1);
    let u_length = division_axis_length(surface, &udiv, 0, vmid);
    let v_length = division_axis_length(surface, &vdiv, 1, umid);
    (
        densify_divisions(udiv, range.0, desired_span_intervals(u_length, tolerance)),
        densify_divisions(vdiv, range.1, desired_span_intervals(v_length, tolerance)),
    )
}

fn insert_surface_grid(
    triangulation: &mut Cdt,
    polyline: &PolyBoundary,
    udiv: Vec<f64>,
    vdiv: &[f64],
) -> usize {
    let split_vertices = ConstraintVertices::new(triangulation);
    let insert_res: Vec<Vec<Option<_>>> = udiv
        .into_iter()
        .map(|u| {
            vdiv.iter()
                .map(|v| {
                    let uv = Point2::new(u, *v);
                    if polyline.include_grid_sample(uv) {
                        triangulation
                            .insert(SPoint2::new(u, *v))
                            .ok()
                            .map(|handle| (handle, uv))
                    } else {
                        None
                    }
                })
                .collect()
        })
        .collect();
    insert_res.windows(2).for_each(|rows| {
        rows[0].windows(2).zip(&rows[1]).for_each(|(pair, next)| {
            if let Some(front) = pair[0] {
                if let Some(back) = pair[1] {
                    add_constraint_through_existing_vertices(
                        triangulation,
                        &split_vertices,
                        front,
                        back,
                    );
                }
                if let Some(next) = next {
                    add_constraint_through_existing_vertices(
                        triangulation,
                        &split_vertices,
                        front,
                        *next,
                    );
                }
            }
        });
        let last = rows[0].len() - 1;
        if let (Some(front), Some(back)) = (rows[0][last], rows[1][last]) {
            add_constraint_through_existing_vertices(triangulation, &split_vertices, front, back);
        }
    });
    insert_res
        .iter()
        .flatten()
        .filter(|vertex| vertex.is_some())
        .count()
}

/// Inserts parameter divisions into triangulation.
fn insert_surface(
    triangulation: &mut Cdt,
    surface: impl PreMeshableSurface,
    polyline: &PolyBoundary,
    tolerance: f64,
    face_idx: usize,
) {
    let range = (
        (polyline.uv_min().x, polyline.uv_max().x),
        (polyline.uv_min().y, polyline.uv_max().y),
    );
    if surface.has_affine_parameterization() {
        log_mesh_trace(
            face_idx,
            "parameter_division",
            format!(
                "range=({:.6},{:.6})x({:.6},{:.6}) affine_skip=true",
                range.0.0, range.0.1, range.1.0, range.1.1,
            ),
            Instant::now(),
        );
        log_mesh_trace(
            face_idx,
            "insert_surface",
            "inserted_points=0",
            Instant::now(),
        );
        return;
    }
    let division_start = Instant::now();
    let (udiv, vdiv) = densify_surface_divisions(
        &surface,
        range,
        surface.parameter_division(range, tolerance),
        tolerance,
    );
    log_mesh_trace(
        face_idx,
        "parameter_division",
        format!(
            "range=({:.6},{:.6})x({:.6},{:.6}) udiv={} vdiv={}",
            range.0.0,
            range.0.1,
            range.1.0,
            range.1.1,
            udiv.len(),
            vdiv.len(),
        ),
        division_start,
    );
    let insert_start = Instant::now();
    let inserted_points = insert_surface_grid(triangulation, polyline, udiv, &vdiv);
    log_mesh_trace(
        face_idx,
        "insert_surface",
        format!("inserted_points={inserted_points}"),
        insert_start,
    );
}

/// Converts triangulation into `PolygonMesh`.
fn triangulation_into_polymesh<'a>(
    vertices: VertexIterator<'a, SPoint2, (), CdtEdge<()>, ()>,
    triangles: InnerFaceIterator<'a, SPoint2, (), CdtEdge<()>, ()>,
    surface: &impl ParametricSurface3D,
    polyline: &PolyBoundary,
    boundary_map: &HashMap<FixedVertexHandle, Point3>,
    protected: &[[FixedVertexHandle; 2]],
) -> (PolygonMesh, HashSet<EdgeKey>) {
    let count = vertices.len();
    let mut positions = Vec::<Point3>::with_capacity(count);
    let mut uv_coords = Vec::<Vector2>::with_capacity(count);
    let mut normals = Vec::<Vector3>::with_capacity(count);
    let mut identified_positions = HashMap::<UvKey, usize>::default();
    // Spade's fixed vertex handles index the dense vertex store, and the
    // vertex iterator traverses that store in index order. Each UV vertex
    // is visited once, so per-UV point and normal caches are redundant.
    // Chart aliases still require sharing positions across distinct UVs.
    let vmap: Vec<_> = vertices
        .enumerate()
        .map(|(i, vertex)| {
            let p = *vertex.as_ref();
            let uv = Point2::new(p.x, p.y);
            let handle = vertex.fix();
            debug_assert_eq!(handle.index(), i);
            let mut allocate_position = || {
                let point = boundary_map
                    .get(&handle)
                    .copied()
                    .unwrap_or_else(|| surface.evaluate(p.x, p.y));
                let index = positions.len();
                positions.push(point);
                index
            };
            let pos = if let Some(identity) = polyline.chart_identity(uv) {
                *identified_positions
                    .entry(identity)
                    .or_insert_with(allocate_position)
            } else {
                allocate_position()
            };
            uv_coords.push(Vector2::new(p.x, p.y));
            normals.push(surface.normal(p.x, p.y));
            StandardVertex {
                pos,
                uv: Some(i),
                nor: Some(i),
            }
        })
        .collect();
    let tri_faces: Vec<[StandardVertex; 3]> = triangles
        .map(|tri| tri.vertices())
        .filter(|tri| {
            const fn sp2cg(p: SPoint2) -> Point2 { Point2::new(p.x, p.y) }
            let tri = array![i => sp2cg(*tri[i].as_ref()); 3];
            let (a, b) = (tri[1] - tri[0], tri[2] - tri[0]);
            let c = tri[0] + (a + b) / 3.0;
            let area = f64::mul_add(a.y, -b.x, a.x * b.y);
            polyline.include(c) && !area.so_small2()
        })
        .filter_map(|tri| {
            let vertices = array![i => vmap[tri[i].fix().index()]; 3];
            let [a, b, c] = vertices;
            (a.pos != b.pos && b.pos != c.pos && a.pos != c.pos).then_some(vertices)
        })
        .collect();
    let protected = protected
        .iter()
        .filter_map(|[a, b]| {
            Some(position_edge_key(
                vmap.get(a.index())?.pos,
                vmap.get(b.index())?.pos,
            ))
        })
        .collect();
    let mesh = PolygonMesh::new_unchecked(
        StandardAttributes {
            positions,
            uv_coords,
            normals,
        },
        Faces::from_tri_and_quad_faces(tri_faces, Vec::new()),
    );
    (mesh, protected)
}

#[cfg(test)]
mod tests {
    use super::super::boundary::SurfacePoint;
    use super::*;
    use monstertruck_geometry::prelude::Plane;

    fn remove_and_reinsert_center(triangulation: &mut Cdt) -> SPoint2 {
        // Insert two interior vertices, remove the first, reinsert it
        // and remove the other. The dense handle mapping must be built
        // afresh after these real changes to Spade's vertex storage.
        let center = SPoint2::new(0.5, 0.5);
        let temporary = SPoint2::new(0.25, 0.25);
        let old_center = triangulation.insert(center).expect("interior center");
        triangulation
            .insert(temporary)
            .expect("temporary interior point");
        assert_eq!(Triangulation::remove(triangulation, old_center), center);
        triangulation.insert(center).expect("reinserted center");
        let temporary_handle = triangulation
            .locate_vertex(temporary)
            .expect("temporary point after handle invalidation")
            .fix();
        assert_eq!(
            Triangulation::remove(triangulation, temporary_handle),
            temporary
        );
        assert_eq!(triangulation.num_vertices(), 5);
        assert_eq!(triangulation.num_constraints(), 4);
        assert_eq!(triangulation.num_inner_faces(), 4);
        center
    }

    #[test]
    fn dense_handles_after_vertex_removal_and_reinsertion_preserve_constrained_square() {
        let surface = Plane::xy();
        let corners = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
        ];
        let boundary = PolyBoundary::from_closed_loops(vec![
            corners
                .map(|uv| SurfacePoint::from((uv, Point3::new(uv.x, uv.y, 0.0))))
                .to_vec(),
        ]);
        let mut triangulation = Cdt::new();
        let mut boundary_map = HashMap::default();
        let counts = boundary.insert_to(&mut triangulation, &mut boundary_map);
        assert_eq!(counts, (4, 4, 0));

        let center = remove_and_reinsert_center(&mut triangulation);

        // Removal invalidates handles: resolve native boundary samples
        // again from the exact authored UVs, rather than assuming old IDs.
        boundary_map.clear();
        for corner in corners {
            let handle = triangulation
                .locate_vertex(SPoint2::new(corner.x, corner.y))
                .expect("preserved boundary sample")
                .fix();
            boundary_map.insert(handle, Point3::new(corner.x, corner.y, 0.0));
        }
        let protected = triangulation
            .undirected_edges()
            .filter(|edge| edge.is_constraint_edge())
            .map(|edge| edge.vertices().map(|vertex| vertex.fix()))
            .collect::<Vec<_>>();
        let (mesh, protected_positions) = triangulation_into_polymesh(
            triangulation.vertices(),
            triangulation.inner_faces(),
            &surface,
            &boundary,
            &boundary_map,
            &protected,
        );

        let key = |point: Point3| [point.x.to_bits(), point.y.to_bits(), point.z.to_bits()];
        let sorted = |mut triangle: [[u64; 3]; 3]| {
            triangle.sort_unstable();
            triangle
        };
        let corner_keys = corners.map(|point| key(Point3::new(point.x, point.y, 0.0)));
        let center_key = key(Point3::new(center.x, center.y, 0.0));
        let mut expected = std::array::from_fn::<_, 4, _>(|index| {
            sorted([corner_keys[index], corner_keys[(index + 1) % 4], center_key])
        });
        expected.sort_unstable();
        let mut actual = mesh
            .faces()
            .triangle_iter()
            .map(|triangle| {
                sorted(triangle.map(|vertex| {
                    let point = mesh.positions()[vertex.pos];
                    let uv = mesh.uv_coords()[vertex.uv.expect("chart UV")];
                    let normal = mesh.normals()[vertex.nor.expect("chart normal")];
                    assert_eq!(point, Point3::new(uv.x, uv.y, 0.0));
                    assert_eq!(normal, Vector3::z());
                    key(point)
                }))
            })
            .collect::<Vec<_>>();
        actual.sort_unstable();
        assert_eq!(actual.as_slice(), &expected);

        let edge_coordinate_key = |mut endpoints: [[u64; 3]; 2]| {
            endpoints.sort_unstable();
            endpoints
        };
        let expected_edges = (0..4)
            .map(|index| edge_coordinate_key([corner_keys[index], corner_keys[(index + 1) % 4]]))
            .collect::<HashSet<_>>();
        let actual_edges = protected_positions
            .iter()
            .map(|[first, second]| {
                edge_coordinate_key([
                    key(mesh.positions()[*first]),
                    key(mesh.positions()[*second]),
                ])
            })
            .collect::<HashSet<_>>();
        assert_eq!(actual_edges, expected_edges);
    }
}
