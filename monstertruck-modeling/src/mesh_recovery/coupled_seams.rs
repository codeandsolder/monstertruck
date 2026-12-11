//! Atomic smoothing of rectangular ruled strips and their adjacent planar trims.
use crate::{
    BsplineCurve, BsplineSurface, Curve, InnerSpace, KERNEL_EPSILON, KnotVector, NurbsSurface,
    Point3, Shell, Surface, Vector3, Vector4,
};
use monstertruck_geometry::{
    analytic_tensor_chart::{
        PolynomialArcMotion, TensorChartOptions, certify_planar_loop_motion, certify_tensor_chart,
    },
    analytic_tensor_deviation::{
        TensorDeviationOptions, certify_tensor_deviation, certify_tensor_rim_deviation,
    },
};
use monstertruck_topology::{compress::CompressedShell, shell::ShellCondition};
use std::collections::{BTreeMap, BTreeSet};

pub(super) type NativeShell = CompressedShell<Point3, Curve, Surface>;

/// Continuous error and work policy for coupled strip smoothing.
#[derive(Clone, Copy, Debug)]
pub struct CoupledSeamOptions {
    /// Maximum additional surface or planar-domain displacement.
    pub max_deviation: f64,
    /// Maximum residual between curves and incident surfaces.
    pub max_seam_residual: f64,
    /// Maximum proof subdivision depth.
    pub max_depth: usize,
    /// Maximum cells per continuous proof.
    pub cell_budget: usize,
    /// Maximum original intervals along one strip.
    pub max_segments: usize,
    /// Maximum candidate continuity masks tried per strip.
    pub max_trials: usize,
}

/// One atomic replacement of a strip and its incident planar trims.
#[derive(Clone, Debug)]
pub struct CoupledSeamTransaction {
    /// Source face index in the compressed shell.
    pub face: usize,
    /// Shared edge indices whose geometry was replaced.
    pub edges: Vec<usize>,
    /// Planar face indices whose trimming domains changed.
    pub planar_faces: Vec<usize>,
    /// Continuous source-strip displacement.
    pub strip_deviation: f64,
    /// Bound on planar trim-domain displacement.
    pub planar_deviation: f64,
    /// Complete surface-to-shared-curve residual.
    pub seam_residual: f64,
    /// Maximum plane incidence residual.
    pub plane_residual: f64,
    /// Chart projection axis and orientation.
    pub projection_axis: usize,
    /// Whether cyclic projected orientation is positive.
    pub positive: bool,
    /// Original longitudinal parameter intervals.
    pub segments: usize,
    /// Interior original station indices made C1 (other stations retain C0).
    pub smooth_stations: Vec<usize>,
    /// Count of continuity masks evaluated for this strip.
    pub trials: usize,
}

/// Recovered shell and individual certified replacements.
#[derive(Debug)]
pub struct CoupledSeamRecovery {
    /// Native shell with original vertices, edge uses and face identities.
    pub shell: Shell,
    /// All successful disjoint shared-edge transactions.
    pub transactions: Vec<CoupledSeamTransaction>,
    /// Number of source strips with planar long-rim neighbors.
    pub eligible_strips: usize,
    /// Rejected candidate stages (for targeted diagnostics).
    pub rejected: BTreeMap<&'static str, usize>,
}

#[derive(Clone)]
struct Side {
    edge: usize,
    plane: usize,
    forward: bool,
}

struct Strip {
    rows: [Vec<Point3>; 2],
    stations: Vec<f64>,
    longitudinal_u: bool,
    transverse: KnotVector,
    sides: [Vec<Side>; 2],
}

pub(super) fn line_points(shell: &NativeShell, edge: usize) -> Option<[Point3; 2]> {
    let edge = shell.edges.get(edge)?;
    let a = *shell.vertices.get(edge.vertices.0)?;
    let b = *shell.vertices.get(edge.vertices.1)?;
    matches!(&edge.curve,Curve::Line(line) if line.0==a && line.1==b).then_some([a, b])
}

pub(super) fn linear_axis(knots: &KnotVector, n: usize) -> Option<Vec<f64>> {
    if n < 2
        || knots.len() != n.checked_add(2)?
        || knots[0].to_bits() != knots[1].to_bits()
        || knots[n].to_bits() != knots[n + 1].to_bits()
        || !knots.iter().all(|x| x.is_finite())
        || !knots[1..=n].windows(2).all(|p| p[0] < p[1])
    {
        return None;
    }
    Some(knots[1..=n].to_vec())
}

fn exact_rectangular_rim(
    shell: &NativeShell,
    wire: &[monstertruck_topology::compress::CompressedEdgeIndex],
    rows: &[Vec<Point3>; 2],
    longitudinal_u: bool,
) -> Option<()> {
    // Require an exact complete rectangular rim, not merely nearby edge
    // endpoints. Every segment is matched by its actual native line geometry.
    let mut rim = rows[0].clone();
    rim.extend(rows[1].iter().rev().copied());
    if !longitudinal_u {
        rim.reverse();
    }
    let actual = wire
        .iter()
        .map(|e| {
            let p = line_points(shell, e.index)?;
            Some(p[usize::from(!e.orientation)])
        })
        .collect::<Option<Vec<_>>>()?;
    (0..rim.len())
        .any(|start| {
            rim.iter()
                .enumerate()
                .all(|(i, p)| *p == actual[(i + start) % rim.len()])
        })
        .then_some(())
}

fn find_strip(
    shell: &NativeShell,
    face: usize,
    uses: &[Vec<usize>],
    options: CoupledSeamOptions,
) -> Option<Strip> {
    let source_face = shell.faces.get(face)?;
    let Surface::BsplineSurface(surface) = &source_face.surface else {
        return None;
    };
    let net = surface.control_points();
    let nv = net.first()?.len();
    let nu = net.len();
    if net.iter().any(|r| r.len() != nv) {
        return None;
    }
    let u_stations = linear_axis(surface.knot_vector_u(), nu)?;
    let v_stations = linear_axis(surface.knot_vector_v(), nv)?;
    let (rows, stations, longitudinal_u, transverse) = if nu == 2 && nv > 2 {
        (
            [net[0].clone(), net[1].clone()],
            v_stations,
            false,
            surface.knot_vector_u().clone(),
        )
    } else if nv == 2 && nu > 2 {
        (
            [
                net.iter().map(|r| r[0]).collect(),
                net.iter().map(|r| r[1]).collect(),
            ],
            u_stations,
            true,
            surface.knot_vector_v().clone(),
        )
    } else {
        return None;
    };
    if stations.len() - 1 > options.max_segments {
        return None;
    }
    let [wire] = source_face.boundaries.as_slice() else {
        return None;
    };
    if wire.len() != 2 * stations.len() {
        return None;
    }
    exact_rectangular_rim(shell, wire, &rows, longitudinal_u)?;
    let mut matched = BTreeSet::new();
    let mut sides = [Vec::new(), Vec::new()];
    for (row, output) in rows.iter().zip(&mut sides) {
        for p in row.windows(2) {
            let mut candidates = wire.iter().filter_map(|e| {
                let points = line_points(shell, e.index)?;
                if points == [p[0], p[1]] {
                    Some((e.index, true))
                } else if points == [p[1], p[0]] {
                    Some((e.index, false))
                } else {
                    None
                }
            });
            let (edge, forward) = candidates.next()?;
            if candidates.next().is_some() || !matched.insert(edge) {
                return None;
            }
            let [a, b] = uses.get(edge)?.as_slice() else {
                return None;
            };
            let other = if *a == face && *b != face {
                *b
            } else if *b == face && *a != face {
                *a
            } else {
                return None;
            };
            if !matches!(shell.faces.get(other)?.surface, Surface::Plane(_)) {
                return None;
            }
            output.push(Side {
                edge,
                plane: other,
                forward,
            });
        }
    }
    Some(Strip {
        rows,
        stations,
        longitudinal_u,
        transverse,
        sides,
    })
}

fn normal(shell: &NativeShell, face: usize) -> Option<Vector3> {
    let Surface::Plane(p) = &shell.faces.get(face)?.surface else {
        return None;
    };
    let n = p.normal();
    [n.x, n.y, n.z].iter().all(|x| x.is_finite()).then_some(n)
}

// Intersection of the two tangent-error disks in a common plane.
fn planar_tangent(a: Vector3, b: Vector3, n: Vector3, radii: [f64; 2]) -> Option<Vector3> {
    let pa = a - n * a.dot(n);
    let pb = b - n * b.dot(n);
    let effective = |r: f64, v: Vector3| {
        let residual = v.dot(n).abs();
        (residual <= r).then(|| ((r - residual) * (r + residual)).sqrt())
    };
    let ra = effective(radii[0], a)?;
    let rb = effective(radii[1], b)?;
    let desired = (pa + pb) * 0.5;
    let delta = pb - pa;
    let length = delta.magnitude();
    let candidate = if length == 0.0 {
        desired
    } else {
        let direction = delta / length;
        let lo = 0.0_f64.max(length - rb);
        let hi = ra.min(length);
        if hi < lo {
            return None;
        }
        pa + direction * (length * 0.5).clamp(lo, hi)
    };
    (candidate.dot(a) > 0.0 && candidate.dot(b) > 0.0).then_some(candidate)
}

fn common_tangent(
    a: Vector3,
    b: Vector3,
    n: Vector3,
    m: Vector3,
    radii: [f64; 2],
    same_plane: bool,
) -> Option<Vector3> {
    let average = (a + b) * 0.5;
    let intersection = n.cross(m);
    let tangent = if same_plane || intersection.magnitude() < 1e-14 {
        planar_tangent(a, b, n, radii)?
    } else {
        let mut direction = intersection.normalize();
        if direction.dot(average) < 0.0 {
            direction = -direction;
        }
        let mut lo = 0.0_f64;
        let mut hi = f64::INFINITY;
        for (secant, radius) in [a, b].into_iter().zip(radii) {
            let along = secant.dot(direction);
            if along <= 0.0 {
                return None;
            }
            let transverse = (secant - direction * along).magnitude();
            if transverse > radius {
                return None;
            }
            let delta = ((radius - transverse) * (radius + transverse)).sqrt();
            lo = lo.max(along - delta);
            hi = hi.min(along + delta);
        }
        if hi < lo || hi <= 0.0 {
            return None;
        }
        direction * average.dot(direction).clamp(lo, hi)
    };
    ([tangent.x, tangent.y, tangent.z]
        .iter()
        .all(|x| x.is_finite())
        && tangent.dot(a) > 0.0
        && tangent.dot(b) > 0.0)
        .then_some(tangent)
}

fn tangent_choices(shell: &NativeShell, strip: &Strip, budget: f64) -> Vec<Option<[Vector3; 2]>> {
    let widths = strip
        .stations
        .windows(2)
        .map(|p| p[1] - p[0])
        .collect::<Vec<_>>();
    let mut choices = vec![None; strip.stations.len()];
    for (i, choice) in choices
        .iter_mut()
        .enumerate()
        .take(strip.stations.len() - 1)
        .skip(1)
    {
        let solve = |row: usize| {
            let p = &strip.rows[row];
            let sides = &strip.sides[row];
            let a = (p[i] - p[i - 1]) / widths[i - 1];
            let b = (p[i + 1] - p[i]) / widths[i];
            common_tangent(
                a,
                b,
                normal(shell, sides[i - 1].plane)?,
                normal(shell, sides[i].plane)?,
                [3.0 * budget / widths[i - 1], 3.0 * budget / widths[i]],
                sides[i - 1].plane == sides[i].plane,
            )
        };
        *choice = solve(0).zip(solve(1)).map(Into::into);
    }
    choices
}

fn bezier_segments(
    row: &[Point3],
    stations: &[f64],
    tangents: &[Option<[Vector3; 2]>],
    mask: &[bool],
    side: usize,
) -> Option<Vec<[Point3; 4]>> {
    row.windows(2)
        .zip(stations.windows(2))
        .enumerate()
        .map(|(i, (p, k))| {
            let chord = p[1] - p[0];
            let h = (k[1] - k[0]) / 3.0;
            // An unsmoothed station retains the original one-sided secant.
            // This permits true creases without forcing unrelated stations C0.
            let first = if mask[i] {
                tangents[i]?[side] * h
            } else {
                chord / 3.0
            };
            let last = if mask[i + 1] {
                tangents[i + 1]?[side] * h
            } else {
                chord / 3.0
            };
            Some([p[0], p[0] + first, p[1] - last, p[1]])
        })
        .collect()
}

fn cubic_knots(stations: &[f64], mask: &[bool]) -> Option<KnotVector> {
    Some(KnotVector::from(
        std::iter::repeat_n(*stations.first()?, 4)
            .chain(
                stations[1..stations.len() - 1]
                    .iter()
                    .zip(&mask[1..mask.len() - 1])
                    .flat_map(|(&t, &smooth)| std::iter::repeat_n(t, if smooth { 2 } else { 3 })),
            )
            .chain(std::iter::repeat_n(*stations.last()?, 4))
            .collect::<Vec<_>>(),
    ))
}

fn tensor(
    strip: &Strip,
    segments: &[Vec<[Point3; 4]>; 2],
    mask: &[bool],
) -> Option<BsplineSurface<Point3>> {
    let rows = segments
        .iter()
        .map(|row| {
            let mut controls = vec![row.first()?[0]];
            for (i, p) in row.iter().enumerate() {
                controls.extend([p[1], p[2]]);
                if !mask[i + 1] {
                    controls.push(p[3]);
                }
            }
            Some(controls)
        })
        .collect::<Option<Vec<_>>>()?;
    let knots = cubic_knots(&strip.stations, mask)?;
    if strip.longitudinal_u {
        let net = (0..rows[0].len())
            .map(|i| vec![rows[0][i], rows[1][i]])
            .collect();
        BsplineSurface::new((knots, strip.transverse.clone()), net).ok()
    } else {
        BsplineSurface::new((strip.transverse.clone(), knots), rows).ok()
    }
}

pub(super) const fn deviation_options(
    options: CoupledSeamOptions,
    bound: f64,
) -> TensorDeviationOptions {
    TensorDeviationOptions {
        max_deviation: bound,
        max_depth: options.max_depth,
        cell_budget: options.cell_budget,
    }
}

pub(super) fn common_chart(
    source: &NurbsSurface<Vector4>,
    candidate: &NurbsSurface<Vector4>,
    options: CoupledSeamOptions,
) -> Option<(usize, bool)> {
    let net = source.control_points();
    let origin = net.first()?.first()?;
    let first = net.get(1)?.first()?;
    let second = net.first()?.get(1)?;
    // Source is the polynomial lift (all weights one).
    let xyz = |v: &Vector4| Vector3::new(v.x, v.y, v.z);
    let normal = (xyz(first) - xyz(origin)).cross(xyz(second) - xyz(origin));
    let mut axes = [0, 1, 2];
    axes.sort_unstable_by(|&left, &right| normal[right].abs().total_cmp(&normal[left].abs()));
    for axis in axes {
        let positive = normal[axis] > 0.0;
        let policy = TensorChartOptions {
            projection_axis: axis,
            positive,
            max_depth: options.max_depth,
            max_cells: options.cell_budget,
        };
        if certify_tensor_chart(source.non_rationalized(), policy).is_some()
            && certify_tensor_chart(candidate.non_rationalized(), policy).is_some()
        {
            return Some((axis, positive));
        }
    }
    None
}

pub(super) fn polynomial_points(shell: &NativeShell, edge: usize) -> Option<Vec<Point3>> {
    let item = shell.edges.get(edge)?;
    if let Some(p) = line_points(shell, edge) {
        return Some(p.to_vec());
    }
    let Curve::BsplineCurve(curve) = &item.curve else {
        return None;
    };
    let controls = curve.control_points();
    let n = controls.len();
    let knots = curve.knot_vector();
    if n < 2
        || knots.len() != 2 * n
        || !knots[..n].iter().all(|x| x.to_bits() == knots[0].to_bits())
        || !knots[n..].iter().all(|x| x.to_bits() == knots[n].to_bits())
        || controls.first() != shell.vertices.get(item.vertices.0)
        || controls.last() != shell.vertices.get(item.vertices.1)
    {
        return None;
    }
    Some(controls.clone())
}

pub(super) fn planar_motion(
    shell: &NativeShell,
    face: usize,
    updates: &BTreeMap<usize, Vec<Point3>>,
    options: CoupledSeamOptions,
) -> Option<f64> {
    let f = shell.faces.get(face)?;
    let Surface::Plane(plane) = &f.surface else {
        return None;
    };
    let loops = f
        .boundaries
        .iter()
        .map(|wire| {
            wire.iter()
                .map(|e| {
                    let mut original = polynomial_points(shell, e.index)?;
                    let mut replacement = updates
                        .get(&e.index)
                        .cloned()
                        .unwrap_or_else(|| original.clone());
                    if !e.orientation {
                        original.reverse();
                        replacement.reverse();
                    }
                    Some(PolynomialArcMotion {
                        original,
                        replacement,
                    })
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    Some(
        certify_planar_loop_motion(
            plane,
            &loops,
            options.max_seam_residual,
            options.max_depth,
            options.cell_budget,
        )?
        .plane_residual,
    )
}

struct Plan {
    surface: BsplineSurface<Point3>,
    edges: BTreeMap<usize, Vec<Point3>>,
    report: CoupledSeamTransaction,
}

fn plan_mask(
    shell: &NativeShell,
    face: usize,
    strip: &Strip,
    options: CoupledSeamOptions,
    tangents: &[Option<[Vector3; 2]>],
    mask: &[bool],
) -> Result<Plan, &'static str> {
    let Surface::BsplineSurface(source) = &shell.faces[face].surface else {
        return Err("source");
    };
    let mut segments = [Vec::new(), Vec::new()];
    for (i, row) in strip.rows.iter().enumerate() {
        segments[i] = bezier_segments(row, &strip.stations, tangents, mask, i).ok_or("tangents")?;
    }
    let piecewise = tensor(strip, &segments, &vec![false; mask.len()]).ok_or("piecewise_tensor")?;
    let smooth = tensor(strip, &segments, mask).ok_or("smooth_tensor")?;
    let a = NurbsSurface::<Vector4>::from(source.clone());
    let b = NurbsSurface::<Vector4>::from(smooth.clone());
    let c = NurbsSurface::<Vector4>::from(piecewise);
    let deviation = certify_tensor_deviation(
        a.non_rationalized(),
        b.non_rationalized(),
        deviation_options(options, options.max_deviation),
    )
    .ok_or("strip_deviation")?
    .upper_bound;
    let (axis, positive) = common_chart(&a, &b, options).ok_or("chart")?;
    // The piecewise cubic tensor is the exact shared-edge construction.
    // Removing one interior knot multiplicity introduces only bounded
    // rounding error, certified on the entire rim of the actual C1 tensor.
    let rim = certify_tensor_rim_deviation(
        c.non_rationalized(),
        b.non_rationalized(),
        deviation_options(options, options.max_seam_residual),
    )
    .ok_or("rim")?;
    let seam_residual = rim.side_upper_bounds.into_iter().fold(0.0, f64::max);
    let planar_deviation = certify_tensor_rim_deviation(
        a.non_rationalized(),
        c.non_rationalized(),
        deviation_options(options, options.max_deviation),
    )
    .ok_or("planar_deviation")?
    .side_upper_bounds
    .into_iter()
    .fold(0.0, f64::max);
    let mut edges = BTreeMap::new();
    let mut planes = BTreeSet::new();
    for (row, sides) in segments.iter().zip(&strip.sides) {
        for (p, side) in row.iter().zip(sides) {
            let mut controls = p.to_vec();
            if !side.forward {
                controls.reverse();
            }
            edges.insert(side.edge, controls);
            planes.insert(side.plane);
        }
    }
    let mut plane_residual = 0.0_f64;
    for &plane in &planes {
        plane_residual = plane_residual
            .max(planar_motion(shell, plane, &edges, options).ok_or("planar_isotopy")?);
    }
    let report = CoupledSeamTransaction {
        face,
        edges: edges.keys().copied().collect(),
        planar_faces: planes.into_iter().collect(),
        strip_deviation: deviation,
        planar_deviation,
        seam_residual,
        plane_residual,
        projection_axis: axis,
        positive,
        segments: strip.stations.len() - 1,
        smooth_stations: mask
            .iter()
            .enumerate()
            .filter_map(|(i, &smooth)| smooth.then_some(i))
            .collect(),
        trials: 0,
    };
    Ok(Plan {
        surface: smooth,
        edges,
        report,
    })
}

fn plan(
    shell: &NativeShell,
    face: usize,
    strip: &Strip,
    options: CoupledSeamOptions,
) -> Result<Plan, &'static str> {
    let choices = tangent_choices(shell, strip, options.max_deviation);
    let all = choices.iter().map(Option::is_some).collect::<Vec<_>>();
    if !all.iter().any(|&v| v) {
        return Err("tangents");
    }
    let first = plan_mask(shell, face, strip, options, &choices, &all);
    let reason = match first {
        Ok(mut plan) => {
            plan.report.trials = 1;
            return Ok(plan);
        }
        Err(reason) => reason,
    };
    // A maximal greedy mask within an explicit search cap. Evaluate the
    // complete coupled transaction every time, not individual seam samples.
    // Previously accepted stations remain selected; failed stations can be
    // retried on a later pass because feasibility need not be monotonic.
    let mut mask = vec![false; all.len()];
    let mut best = None;
    let mut trials = 1;
    loop {
        let mut progressed = false;
        for i in 1..all.len() - 1 {
            if !all[i] || mask[i] || trials >= options.max_trials {
                continue;
            }
            mask[i] = true;
            trials += 1;
            if let Ok(plan) = plan_mask(shell, face, strip, options, &choices, &mask) {
                best = Some(plan);
                progressed = true;
            } else {
                mask[i] = false;
            }
        }
        if !progressed || trials >= options.max_trials {
            break;
        }
    }
    let mut best = best.ok_or(reason)?;
    best.report.trials = trials;
    Ok(best)
}

/// Recover genuine C1 longitudinal charts while updating their shared planar
/// boundary curves atomically.
///
/// No vertex or edge-use is moved or replaced.
/// Both long rims must have planar neighboring carriers, and every affected
/// planar trim loop must admit a complete continuous isotopy certificate.
/// Other neighbors and geometries are untouched.
#[must_use = "the returned shell and reports form one native transaction"]
pub fn recover_coupled_planar_seams(
    shell: &Shell,
    options: CoupledSeamOptions,
) -> Option<CoupledSeamRecovery> {
    if !options.max_deviation.is_finite()
        || options.max_deviation < 0.0
        || !options.max_seam_residual.is_finite()
        || !(0.0..=KERNEL_EPSILON).contains(&options.max_seam_residual)
        || options.max_depth > 64
        || options.cell_budget == 0
        || !(2..=512).contains(&options.max_segments)
        || !(1..=1024).contains(&options.max_trials)
        || shell.shell_condition() != ShellCondition::Closed
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return None;
    }
    let mut output = shell.compress();
    let mut uses = vec![Vec::new(); output.edges.len()];
    for (i, f) in output.faces.iter().enumerate() {
        for e in f.boundaries.iter().flatten() {
            uses.get_mut(e.index)?.push(i);
        }
    }
    let mut transactions = Vec::new();
    let mut rejected = BTreeMap::new();
    let mut eligible_strips = 0;
    for face in 0..output.faces.len() {
        let Some(strip) = find_strip(&output, face, &uses, options) else {
            continue;
        };
        eligible_strips += 1;
        match plan(&output, face, &strip, options) {
            Ok(p) => {
                let curves = p
                    .edges
                    .into_iter()
                    .map(|(i, c)| {
                        Some((
                            i,
                            Curve::BsplineCurve(
                                BsplineCurve::new(KnotVector::bezier_knot(3), c).ok()?,
                            ),
                        ))
                    })
                    .collect::<Option<Vec<_>>>()?;
                output.faces[face].surface = Surface::BsplineSurface(p.surface);
                for (i, c) in curves {
                    output.edges[i].curve = c;
                }
                transactions.push(p.report);
            }
            Err(reason) => *rejected.entry(reason).or_default() += 1,
        }
    }
    let result = Shell::extract(output).ok()?;
    if result.shell_condition() != ShellCondition::Closed
        || !result.singular_vertices().is_empty()
        || result.connected_components().len() != shell.connected_components().len()
        || !result.is_geometric_consistent()
    {
        return None;
    }
    Some(CoupledSeamRecovery {
        shell: result,
        transactions,
        eligible_strips,
        rejected,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Face, Wire, builder};
    use monstertruck_topology::Edge;

    fn fixture(heights: &[f64]) -> anyhow::Result<Shell> {
        // A nonplanar ruled roof, two planar sides, two ends and a planar
        // bottom. Station vertices are shared exactly with the side trims.
        let n = heights.len();
        let end = f64::from(u32::try_from(n - 1)?);
        let mut points = Vec::new();
        for y in [0., 1.] {
            for (i, &z) in heights.iter().enumerate() {
                points.push(Point3::new(f64::from(u32::try_from(i)?), y, z));
            }
        }
        let bottom = 2 * n;
        points.extend([
            Point3::new(0., 0., -1.),
            Point3::new(end, 0., -1.),
            Point3::new(end, 1., -1.),
            Point3::new(0., 1., -1.),
        ]);
        let vertices = points
            .iter()
            .copied()
            .map(builder::vertex)
            .collect::<Vec<_>>();
        let mut edges = BTreeMap::<(usize, usize), Edge<Point3, Curve>>::new();
        let mut wire = |ids: &[usize]| -> Wire {
            let mut wire = Wire::new();
            for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                let key = (a.min(b), a.max(b));
                let edge = edges
                    .entry(key)
                    .or_insert_with(|| builder::line(&vertices[key.0], &vertices[key.1]));
                wire.push_back(if a < b { edge.clone() } else { edge.inverse() });
            }
            wire
        };
        let knots = std::iter::once(0.)
            .chain((0..u32::try_from(n)?).map(f64::from))
            .chain(std::iter::once(end))
            .collect::<Vec<_>>();
        let surface = BsplineSurface::new(
            (KnotVector::from(knots), KnotVector::bezier_knot(1)),
            (0..n).map(|i| vec![points[i], points[i + n]]).collect(),
        )?;
        let mut shell = Shell::new();
        let roof = (0..n).chain((n..2 * n).rev()).collect::<Vec<_>>();
        shell.push(Face::new(
            vec![wire(&roof)],
            Surface::BsplineSurface(surface),
        )?);
        let first = (0..n).rev().chain([bottom, bottom + 1]).collect::<Vec<_>>();
        let second = (n..2 * n)
            .chain([bottom + 2, bottom + 3])
            .collect::<Vec<_>>();
        for ids in [
            first,
            second,
            vec![0, n, bottom + 3, bottom],
            vec![2 * n - 1, n - 1, bottom + 1, bottom + 2],
            vec![bottom + 1, bottom, bottom + 3, bottom + 2],
        ] {
            let face: Face = builder::try_attach_plane(vec![wire(&ids)])?;
            shell.push(face);
        }
        Ok(shell)
    }

    fn policy(max_deviation: f64) -> CoupledSeamOptions {
        CoupledSeamOptions {
            max_deviation,
            max_seam_residual: 1e-8,
            max_depth: 24,
            cell_budget: 65_536,
            max_segments: 256,
            max_trials: 64,
        }
    }

    #[test]
    fn coupled_smoothing_preserves_shared_topology_and_creates_c1_chart() -> anyhow::Result<()> {
        let input = fixture(&[0., 0.1, 0.])?;
        assert_eq!(input.shell_condition(), ShellCondition::Closed);
        let output = recover_coupled_planar_seams(&input, policy(0.05))
            .ok_or_else(|| anyhow::anyhow!("coupled shell"))?;
        assert_eq!(output.eligible_strips, 1);
        assert_eq!(output.transactions.len(), 1, "{:?}", output.rejected);
        let t = &output.transactions[0];
        assert_eq!(t.edges.len(), 4);
        assert_eq!(t.planar_faces.len(), 2);
        let a = input.compress();
        let b = output.shell.compress();
        assert_eq!(a.vertices, b.vertices);
        assert_eq!(
            a.faces
                .iter()
                .map(|f| (&f.boundaries, f.orientation))
                .collect::<Vec<_>>(),
            b.faces
                .iter()
                .map(|f| (&f.boundaries, f.orientation))
                .collect::<Vec<_>>()
        );
        let Surface::BsplineSurface(s) = &b.faces[0].surface else {
            anyhow::bail!("expected cubic surface");
        };
        assert_eq!(s.degrees(), (3, 1));
        assert_eq!(s.knot_vector_u().multiplicity(4), 2);
        assert!(t.strip_deviation <= 0.05 && t.seam_residual <= 1e-8);
        assert!(output.shell.is_geometric_consistent());
        Ok(())
    }

    #[test]
    fn necessary_creases_do_not_prevent_other_stations_being_smoothed() -> anyhow::Result<()> {
        let input = fixture(&[0., 0.02, 0.025, 0.4, 0.4])?;
        let output = recover_coupled_planar_seams(&input, policy(0.02))
            .ok_or_else(|| anyhow::anyhow!("mixed continuity shell"))?;
        assert_eq!(output.transactions.len(), 1, "{:?}", output.rejected);
        let transaction = &output.transactions[0];
        assert_eq!(transaction.smooth_stations, vec![1]);
        let Surface::BsplineSurface(s) = output.shell[0].surface() else {
            anyhow::bail!("cubic expected");
        };
        let knots = s.knot_vector_u();
        assert_eq!(
            knots
                .iter()
                .filter(|x| x.to_bits() == 1.0_f64.to_bits())
                .count(),
            2
        );
        assert_eq!(
            knots
                .iter()
                .filter(|x| x.to_bits() == 2.0_f64.to_bits())
                .count(),
            3
        );
        assert_eq!(
            knots
                .iter()
                .filter(|x| x.to_bits() == 3.0_f64.to_bits())
                .count(),
            3
        );
        assert!(output.shell.is_geometric_consistent());
        Ok(())
    }

    #[test]
    fn tight_budget_leaves_original_shared_edges_and_surfaces_intact() -> anyhow::Result<()> {
        let input = fixture(&[0., 0.1, 0.])?;
        let output = recover_coupled_planar_seams(&input, policy(1e-5))
            .ok_or_else(|| anyhow::anyhow!("coupled shell"))?;
        assert_eq!(output.eligible_strips, 1);
        assert!(output.transactions.is_empty());
        assert_eq!(
            serde_json::to_value(input.compress())?,
            serde_json::to_value(output.shell.compress())?
        );
        Ok(())
    }
}
