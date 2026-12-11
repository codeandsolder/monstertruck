//! Two independently observed curved paths with distinct terminal points.
//! Preserve the intervening original terminal segments and refine each
//! path only over its own angular domain. The common radial station grid
//! is used on the overlap, not extrapolated to a fictitious shared cusp.

use super::super::coverage;
use super::{
    Chart, Index, PlaneFrame, PreparedStrip, Proposal, StripCompletionOptions, StripGeometry,
    candidate_path, fits, project, section_at, triangulate_oriented,
};
use crate::{
    InnerSpace, KERNEL_EPSILON, Point3,
    mesh_recovery::{SurfaceCarrier, edge_key, input_polygon_from_ids, sample_fit::fit_circle},
};
use monstertruck_planar::domain as planar;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy)]
struct Sample {
    angle: f64,
    original: Option<usize>,
    point: Point3,
}

pub(super) struct Plan {
    samples: [Vec<Sample>; 2],
    exposed: Vec<usize>,
    station_count: usize,
}

#[derive(Clone)]
struct Run {
    edges: Vec<usize>,
    path: Vec<usize>,
    region: usize,
    carrier: SurfaceCarrier,
    residual: f64,
}

fn retained_side(
    index: &Index<'_>,
    ring: &[usize],
    removed: &BTreeSet<usize>,
) -> Option<Vec<usize>> {
    planar::edges(ring)
        .map(|(a, b)| {
            let (key, direction) = edge_key(a, b);
            let mut uses = index
                .source
                .incidence
                .get(&key)?
                .iter()
                .filter(|(id, _)| !removed.contains(id));
            let &(id, forward) = uses.next()?;
            (forward == direction && uses.next().is_none()).then_some(id)
        })
        .collect()
}

fn contiguous_runs(mask: &[bool]) -> Vec<Vec<usize>> {
    if mask.iter().all(|&b| b) {
        return Vec::new();
    }
    let n = mask.len();
    (0..n)
        .filter(|&i| mask[i] && !mask[(i + n - 1) % n])
        .filter_map(|i| {
            let run = (0..n)
                .map(|j| (i + j) % n)
                .take_while(|&j| mask[j])
                .collect::<Vec<_>>();
            (run.len() >= 2).then_some(run)
        })
        .collect()
}

fn runs_for_carrier(
    index: &Index<'_>,
    ring: &[usize],
    side: &[usize],
    plane: PlaneFrame,
    carrier: SurfaceCarrier,
    tolerance: f64,
) -> Vec<Run> {
    let points = &index.source.evidence.positions;
    let mask = side
        .iter()
        .map(|&id| {
            let vertices = index.source.polygons[id];
            vertices
                .iter()
                .any(|&v| plane.height(points[v]) > tolerance)
                && fits(points, vertices, carrier, tolerance)
        })
        .collect::<Vec<_>>();
    contiguous_runs(&mask)
        .into_iter()
        .filter_map(|edges| {
            let path = edges
                .iter()
                .map(|&i| ring[i])
                .chain([ring[(edges.last()? + 1) % ring.len()]])
                .collect::<Vec<_>>();
            let mut residual = 0.0_f64;
            for &i in &edges {
                for &v in index.source.polygons[side[i]] {
                    residual = residual.max(carrier.signed_constraint(points[v])?.1.abs());
                }
            }
            let region = index.recovery.reconciled.partition.region_by_polygon[side[edges[0]]];
            Some(Run {
                edges,
                path,
                region,
                carrier,
                residual,
            })
        })
        .collect()
}

fn discover_runs(
    index: &Index<'_>,
    ring: &[usize],
    removed: &BTreeSet<usize>,
    plane: PlaneFrame,
    options: StripCompletionOptions,
    trials: &mut usize,
) -> Option<Vec<Run>> {
    let side = retained_side(index, ring, removed)?;
    let points = &index.source.evidence.positions;
    let regions = side
        .iter()
        .map(|&p| index.recovery.reconciled.partition.region_by_polygon[p])
        .collect::<BTreeSet<_>>();
    let mut carriers = regions
        .into_iter()
        .filter_map(|r| index.carrier(r))
        .filter(|c| !matches!(c, SurfaceCarrier::Plane { .. }))
        .collect::<Vec<_>>();
    // A circular cylinder may be split into several independently fitted
    // regions by a competing planar support. Propose a transverse circle
    // from consecutive source samples, but accept a run only against
    // all actual off-plane side-facet vertices, not those three samples.
    // These are additional source hypotheses, not a CAD-derived axis.
    for i in 0..ring.len() {
        let ids = [
            ring[i],
            ring[(i + 1) % ring.len()],
            ring[(i + 2) % ring.len()],
        ];
        if let Some((origin, radius)) = fit_circle(points, &ids, plane.normal) {
            carriers.push(SurfaceCarrier::LinearRevolution {
                origin,
                axis: plane.normal,
                radius_at_origin: radius,
                slope: 0.0,
            });
        }
    }
    let mut candidates = BTreeMap::<Vec<usize>, Run>::new();
    for carrier in carriers {
        if *trials >= options.boundary.max_trials {
            break;
        }
        *trials += 1;
        for run in runs_for_carrier(
            index,
            ring,
            &side,
            plane,
            carrier,
            options.boundary.fit_tolerance,
        ) {
            match candidates.entry(run.edges.clone()) {
                std::collections::btree_map::Entry::Vacant(slot) => {
                    slot.insert(run);
                }
                std::collections::btree_map::Entry::Occupied(mut slot) => {
                    if run.residual < slot.get().residual {
                        slot.insert(run);
                    }
                }
            }
        }
    }
    let mut runs = candidates.into_values().collect::<Vec<_>>();
    runs.sort_by(|a, b| {
        b.edges
            .len()
            .cmp(&a.edges.len())
            .then_with(|| a.residual.total_cmp(&b.residual))
            .then_with(|| a.edges.cmp(&b.edges))
    });
    Some(runs)
}

fn absolute_angles(
    chart: Chart,
    points: &[Point3],
    path: &[usize],
    reference: Point3,
    sign: f64,
) -> Option<Vec<f64>> {
    let origin = chart.step(reference, points[*path.first()?]) * sign;
    Some(
        chart
            .stations(points, path, sign)?
            .into_iter()
            .map(|t| t + origin)
            .collect(),
    )
}

fn insert_samples(
    chart: Chart,
    points: &[Point3],
    paths: &[Vec<usize>; 2],
    angles: &[Vec<f64>; 2],
    carriers: [SurfaceCarrier; 2],
    side: usize,
    options: StripCompletionOptions,
) -> Option<(Vec<Sample>, f64)> {
    let path = &paths[side];
    let grid = &angles[side];
    let tolerance = options.boundary.fit_tolerance;
    let epsilon = tolerance / chart.radius;
    let mut samples = grid
        .iter()
        .zip(path)
        .map(|(&angle, &id)| Sample {
            angle,
            original: Some(id),
            point: points[id],
        })
        .collect::<Vec<_>>();
    let mut width = 0.0_f64;
    for (&angle, &id) in angles[1 - side].iter().zip(&paths[1 - side]) {
        if angle < grid[0] - epsilon || angle > grid.last()? + epsilon {
            continue;
        }
        let ray = chart.ray(chart.radial(points[id]));
        let p = if let Some(i) = grid.iter().position(|&t| (t - angle).abs() <= epsilon) {
            points[path[i]]
        } else {
            // No extrapolation across a terminal segment.
            if !(angle > grid[0] && angle < *grid.last()?) {
                return None;
            }
            let point = section_at(
                chart,
                carriers[side],
                ray,
                options.max_strip_width,
                tolerance,
            )?;
            if chart.plane.height(point) > tolerance {
                return None;
            }
            samples.push(Sample {
                angle,
                original: None,
                point,
            });
            point
        };
        width = width.max((chart.radial(p) - chart.radial(points[id])).magnitude());
    }
    samples.sort_by(|a, b| a.angle.total_cmp(&b.angle));
    if samples.len() > options.boundary.max_boundary_vertices
        || samples.windows(2).any(|s| s[1].angle <= s[0].angle)
    {
        return None;
    }
    Some((samples, width))
}

fn build_plan(
    index: &Index<'_>,
    ring: &[usize],
    plane: PlaneFrame,
    runs: [&Run; 2],
    options: StripCompletionOptions,
) -> Option<(Plan, [Vec<usize>; 2], f64)> {
    let points = &index.source.evidence.positions;
    let tolerance = options.boundary.fit_tolerance;
    let [a, b] = runs;
    let SurfaceCarrier::LinearRevolution { axis, .. } = a.carrier else {
        return None;
    };
    // The paths are directed uses of the same exposed boundary, so the
    // opposing one must be reversed for common station order.
    let mut paths = [a.path.clone(), b.path.clone()];
    paths[1].reverse();
    let chart = Chart::fit(points, &paths[0], plane, axis, tolerance)?;
    if options.max_strip_width >= chart.radius
        || ring.iter().any(|&v| {
            (chart.radial(points[v]).magnitude() - chart.radius).abs()
                > options.max_strip_width + tolerance
        })
    {
        return None;
    }
    let start = points[paths[0][0]];
    let sign = chart.step(start, points[paths[0][1]]).signum();
    let angles = paths
        .each_ref()
        .map(|path| absolute_angles(chart, points, path, start, sign));
    let [a_angles, b_angles] = angles;
    let angles = [a_angles?, b_angles?];
    if angles[0][0].max(angles[1][0]) >= angles[0].last()?.min(*angles[1].last()?) {
        return None;
    }
    let carriers = [a.carrier, b.carrier];
    let (first, w0) = insert_samples(chart, points, &paths, &angles, carriers, 0, options)?;
    let (second, w1) = insert_samples(chart, points, &paths, &angles, carriers, 1, options)?;
    let width = w0.max(w1);
    if width <= tolerance || width > options.max_strip_width {
        return None;
    }
    if first.len() == paths[0].len() && second.len() == paths[1].len() {
        return None;
    }
    let mut stations = first
        .iter()
        .chain(&second)
        .map(|s| s.angle)
        .collect::<Vec<_>>();
    stations.sort_by(f64::total_cmp);
    stations.dedup_by(|a, b| (*a - *b).abs() <= tolerance / chart.radius);
    Some((
        Plan {
            samples: [first, second],
            exposed: ring.to_vec(),
            station_count: stations.len(),
        },
        paths,
        width,
    ))
}

pub(super) fn proposals(
    index: &Index<'_>,
    ring: &[usize],
    removed: &BTreeSet<usize>,
    plane: PlaneFrame,
    options: StripCompletionOptions,
    trials: &mut usize,
) -> Vec<Proposal> {
    let Some(runs) = discover_runs(index, ring, removed, plane, options, trials) else {
        return Vec::new();
    };
    let mut result = Vec::new();
    'pairs: for (i, a) in runs.iter().enumerate() {
        for b in &runs[i + 1..] {
            if a.edges.iter().any(|e| b.edges.contains(e)) {
                continue;
            }
            if a.edges.len() + b.edges.len() == ring.len() {
                continue;
            } // shared-cusp case
            for pair in [[a, b], [b, a]] {
                if *trials >= options.boundary.max_trials {
                    break 'pairs;
                }
                *trials += 1;
                if let Some((plan, paths, width)) = build_plan(index, ring, plane, pair, options) {
                    result.push(Proposal {
                        plane,
                        paths,
                        removed: removed.clone(),
                        regions: [pair[0].region, pair[1].region],
                        geometry: StripGeometry::Terminated(plan),
                        width,
                    });
                }
            }
        }
    }
    result
}

pub(super) fn prepare(
    proposal: &Proposal,
    plan: &Plan,
    positions: &mut Vec<Point3>,
) -> Option<PreparedStrip> {
    let [a, b] = [0, 1].map(|side| {
        candidate_path(
            &proposal.paths[side],
            plan.samples[side].iter().map(|s| (s.original, s.point)),
            positions,
        )
    });
    let (a, moved, mut cuts) = a?;
    let (b, other_moved, other_cuts) = b?;
    if !moved.is_empty()
        || !other_moved.is_empty()
        || other_cuts.keys().any(|key| cuts.contains_key(key))
    {
        return None;
    }
    cuts.extend(other_cuts);
    let mut boundary = Vec::new();
    for (a, b) in planar::edges(&plan.exposed) {
        boundary.push(a);
        let (key, forward) = edge_key(a, b);
        if let Some(inserted) = cuts.get(&key) {
            if forward {
                boundary.extend(inserted);
            } else {
                boundary.extend(inserted.iter().rev());
            }
        }
    }
    boundary.reverse();
    let projected = project(positions, proposal.plane.origin, proposal.plane.normal);
    let fills = triangulate_oriented(&projected, &boundary)?;
    for &f in &fills {
        input_polygon_from_ids(positions, f.to_vec(), 0, KERNEL_EPSILON).ok()?;
    }
    let actual = planar::boundary(fills.iter().map(<[usize; 3]>::as_slice))?;
    let [actual] = actual.as_slice() else {
        return None;
    };
    if planar::edges(actual).collect::<BTreeSet<_>>() != planar::edges(&boundary).collect() {
        return None;
    }
    Some(PreparedStrip {
        chains: [a, b],
        moved,
        cuts,
        fills,
        stations: plan.station_count,
    })
}

pub(super) fn observed_bound(
    index: &Index<'_>,
    proposal: &Proposal,
    positions: &[Point3],
    fills: &[[usize; 3]],
    options: StripCompletionOptions,
) -> Option<f64> {
    let source = &index.source.evidence.positions;
    let projected = project(source, proposal.plane.origin, proposal.plane.normal);
    let mut triangles = Vec::new();
    for &id in &proposal.removed {
        triangles.extend(
            triangulate_oriented(&projected, index.source.polygons[id])?
                .into_iter()
                .map(|f| f.map(|v| source[v])),
        );
    }
    let fills = fills
        .iter()
        .map(|f| f.map(|v| positions[v]))
        .collect::<Vec<_>>();
    let limits = options.boundary;
    let (bound, _) = coverage::directed_bound(
        triangles,
        &fills,
        limits
            .max_facet_displacement
            .min(limits.chord_budget.next_down()),
        limits
            .max_trials
            .saturating_mul(limits.max_boundary_vertices),
    )?;
    Some(bound)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::{
        AnalyticRecoveryOptions, BoundaryCompletionOptions, recover_analytic_mesh,
        source_strip_completion_candidate,
    };
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    /// A finite annular sector with independently sampled cylindrical
    /// walls and different angular terminals. Only the top strip is
    /// omitted. The terminal side faces retain their original straight
    /// edges, and the bottom is an actual closed planar domain.
    fn open_sector() -> Option<PolygonMesh> {
        let mut positions = Vec::new();
        let mut rings = Vec::new();
        let mut faces = Vec::<Vec<usize>>::new();
        for (radius, start, end, n, reverse) in [
            (1.04_f64, 0.0_f64, 1.2_f64, 9u32, false),
            (1.0, 0.01, 1.19, 7u32, true),
        ] {
            let mut rows = Vec::new();
            for z in [-1.0, 0.0] {
                let mut row = Vec::new();
                for i in 0..=n {
                    let t: f64 = (end - start).mul_add(f64::from(i) / f64::from(n), start);
                    row.push(positions.len());
                    positions.push(Point3::new(radius * t.cos(), radius * t.sin(), z));
                }
                rows.push(row);
            }
            let a = &rows[0];
            let b = &rows[1];
            for i in 0..a.len() - 1 {
                for mut f in [[a[i], a[i + 1], b[i + 1]], [a[i], b[i + 1], b[i]]] {
                    if reverse {
                        f.swap(1, 2);
                    }
                    faces.push(f.to_vec());
                }
            }
            rings.push(rows);
        }
        let [outer, inner]: [Vec<Vec<usize>>; 2] = rings.try_into().ok()?;
        let mut bottom = outer[0].clone();
        bottom.extend(inner[0].iter().rev());
        bottom.reverse();
        let projected = positions.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>();
        faces.extend(
            triangulate_oriented(&projected, &bottom)?
                .into_iter()
                .map(|f| f.to_vec()),
        );
        let mut cap = |end: bool| -> Option<()> {
            let v = |p: &[usize]| {
                if end {
                    p.last().copied()
                } else {
                    p.first().copied()
                }
            };
            let [a, b, c, d] = [v(&outer[0])?, v(&outer[1])?, v(&inner[1])?, v(&inner[0])?];
            let mut tris = [[a, b, c], [a, c, d]];
            if end {
                for f in &mut tris {
                    f.swap(1, 2);
                }
            }
            faces.extend(tris.into_iter().map(|f| f.to_vec()));
            Some(())
        };
        cap(false)?;
        cap(true)?;
        Some(PolygonMesh::new_unchecked(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        ))
    }

    #[test]
    fn distinct_angular_terminals_recover_without_extending_either_carrier() -> anyhow::Result<()> {
        let mesh = open_sector().ok_or_else(|| anyhow::anyhow!("valid sector fixture"))?;
        let recovery = recover_analytic_mesh(
            &mesh,
            &AnalyticRecoveryOptions {
                source_chord_budget: Some(0.1),
                ..Default::default()
            },
        )?;
        let mut policy = StripCompletionOptions {
            boundary: BoundaryCompletionOptions {
                fit_tolerance: 1e-7,
                max_facet_displacement: 0.02,
                chord_budget: 0.1,
                max_boundary_vertices: 128,
                max_trials: 8192,
                max_candidates: 8,
            },
            max_strip_width: 0.06,
        };
        let candidate = source_strip_completion_candidate(&recovery, policy)?
            .ok_or_else(|| anyhow::anyhow!("terminated ribbon candidate"))?;
        assert_eq!(candidate.remaining_boundary_edges, 0);
        assert_eq!(candidate.strips.len(), 1);
        assert!(candidate.mesh.positions().len() > mesh.positions().len());
        assert!(
            mesh.positions()
                .iter()
                .all(|p| candidate.mesh.positions().contains(p))
        );
        assert!(candidate.strips[0].subdivision_deviation <= 0.02);
        policy.max_strip_width = 0.001;
        assert!(source_strip_completion_candidate(&recovery, policy)?.is_none());
        Ok(())
    }
}
