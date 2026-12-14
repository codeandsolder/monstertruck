//! Source-derived smooth tensor chart proposals and seam-preserving replacement.
//!
//! The fitting basis is selected independently of the continuous geometric
//! proof. A successful surface fit is not a license to move shared coedges:
//! exact full-rectangle source rims and a separate continuous seam certificate
//! are required before installing a surface in the native shell.
use crate::{
    BsplineSurface, Curve, Face, KERNEL_EPSILON, KnotVector, NurbsSurface, Point3, Shell, Surface,
    Vector4,
};
use monstertruck_geometry::{
    analytic_tensor_chart::{TensorChartCertificate, TensorChartOptions, certify_tensor_chart},
    analytic_tensor_deviation::{
        TensorDeviationCertificate, TensorDeviationOptions, TensorRimDeviationCertificate,
        certify_tensor_deviation, certify_tensor_rim_deviation,
    },
    tensor_fit::{TensorFitAxis, fit_polynomial_tensor},
};
use monstertruck_topology::shell::ShellCondition;

/// Explicit candidate-search and proof policy.
#[derive(Clone, Copy, Debug)]
pub struct SmoothTensorOptions {
    /// Maximum additional continuous source-chart deviation.
    pub max_deviation: f64,
    /// Maximum continuous deviation of unchanged native rim curves.
    pub max_seam_deviation: f64,
    /// Maximum control points of an individual proposed tensor net.
    pub max_control_points: usize,
    /// Maximum number of distinct fitting bases evaluated per face.
    pub max_candidates: usize,
    /// Maximum subdivision depth for each continuous proof.
    pub max_depth: usize,
    /// Maximum visited cells per continuous proof.
    pub cell_budget: usize,
}

/// Fully certified smooth polynomial chart proposal.
#[derive(Clone, Debug)]
pub struct SmoothTensorCandidate {
    /// Candidate native polynomial spline.
    pub surface: BsplineSurface<Point3>,
    /// Proposed control-net dimensions.
    pub control_points: [usize; 2],
    /// Count of axes made smooth across all their interior knots.
    pub smoothed_axes: usize,
    /// Continuous same-parameter source deviation.
    pub deviation: TensorDeviationCertificate,
    /// Globally injective projection on the same Cartesian axis.
    pub chart: TensorChartCertificate,
    /// Projection axis and sign of both charts.
    pub projection_axis: usize,
    /// Positive or negative chart orientation in cyclic projection coordinates.
    pub positive: bool,
    /// Complete original-to-proposed rim displacement.
    pub rim: TensorRimDeviationCertificate,
    /// True only when the separate unchanged-rim tolerance was proved.
    pub preserves_rim: bool,
}

/// Results of a bounded fitting search, separating the best free surface from
/// the best candidate that can retain existing shared trim curves.
#[derive(Debug)]
pub struct SmoothTensorSearch {
    /// First qualified, complexity-ordered smooth surface proposal.
    pub best_surface: Option<SmoothTensorCandidate>,
    /// First qualified proposal under the stricter separate rim budget.
    pub best_unchanged_rim: Option<SmoothTensorCandidate>,
    /// Number of actually attempted target bases.
    pub attempted_bases: usize,
}

#[derive(Clone)]
struct AxisChoice {
    basis: TensorFitAxis,
    count: usize,
    smoothed: bool,
}

fn original_axis(knots: &KnotVector, count: usize) -> Option<AxisChoice> {
    if count < 2
        || knots.len() != count.checked_add(2)?
        || !knots.iter().all(|x| x.is_finite())
        || !knots[0..2]
            .windows(2)
            .all(|p| p[0].to_bits() == p[1].to_bits())
        || knots[count].to_bits() != knots[count + 1].to_bits()
        || !knots[1..=count].windows(2).all(|p| p[0] < p[1])
    {
        return None;
    }
    Some(AxisChoice {
        basis: TensorFitAxis {
            degree: 1,
            knots: knots.clone(),
        },
        count,
        smoothed: false,
    })
}

fn evenly_spaced_stations(stations: &[f64], count: usize) -> Option<Vec<f64>> {
    let n = stations.len();
    if count > n {
        return None;
    }
    // Sample existing exact parameter stations, not invented or tolerance-
    // snapped knots. Each refinement introduces a distinct original station.
    (0..count)
        .map(|i| {
            let index = (i + 1)
                .checked_mul(n + 1)?
                .checked_div(count + 1)?
                .checked_sub(1)?;
            stations.get(index).copied()
        })
        .collect()
}

fn axis_choices(knots: &KnotVector, count: usize, limit: usize) -> Option<Vec<AxisChoice>> {
    let original = original_axis(knots, count)?;
    if count > 512 {
        return None;
    }
    let limit = limit.min(512);
    let mut choices = vec![original];
    if count == 2 {
        return Some(choices);
    }
    let start = knots[1];
    let end = knots[count];
    let stations = &knots[2..count];
    for degree in 1..=3_usize {
        // With degree one, only a single-span replacement is globally smooth.
        let max_interior = if degree == 1 {
            0
        } else {
            stations.len().min(limit.saturating_sub(degree + 1))
        };
        for n in 0..=max_interior {
            let count = degree + 1 + n;
            if count > limit {
                continue;
            }
            let internal = evenly_spaced_stations(stations, n)?;
            let knots = KnotVector::from(
                std::iter::repeat_n(start, degree + 1)
                    .chain(internal)
                    .chain(std::iter::repeat_n(end, degree + 1))
                    .collect::<Vec<_>>(),
            );
            choices.push(AxisChoice {
                basis: TensorFitAxis { degree, knots },
                count,
                smoothed: true,
            });
        }
    }
    Some(choices)
}

const fn chart_options(
    options: SmoothTensorOptions,
    axis: usize,
    positive: bool,
) -> TensorChartOptions {
    TensorChartOptions {
        projection_axis: axis,
        positive,
        max_depth: options.max_depth,
        max_cells: options.cell_budget,
    }
}

const fn deviation_options(
    options: SmoothTensorOptions,
    max_deviation: f64,
) -> TensorDeviationOptions {
    TensorDeviationOptions {
        max_deviation,
        max_depth: options.max_depth,
        cell_budget: options.cell_budget,
    }
}

fn valid_options(options: SmoothTensorOptions) -> bool {
    options.max_deviation.is_finite()
        && options.max_deviation >= 0.0
        && options.max_seam_deviation.is_finite()
        && (0.0..=options.max_deviation).contains(&options.max_seam_deviation)
        && (4..=4096).contains(&options.max_control_points)
        && (1..=1024).contains(&options.max_candidates)
        && options.max_depth <= 64
        && options.cell_budget > 0
}

fn source_projection(
    source: &BsplineSurface<Point3>,
    rational: &NurbsSurface<Vector4>,
    options: SmoothTensorOptions,
) -> Option<(usize, bool)> {
    let net = source.control_points();
    let a = *net.first()?.first()?;
    let b = *net.get(1)?.first()?;
    let d = *net.first()?.get(1)?;
    let normal = (b - a).cross(&(d - a));
    let mut axes = [0, 1, 2];
    axes.sort_unstable_by(|&a, &b| normal[b].abs().total_cmp(&normal[a].abs()));
    for axis in axes {
        let positive = normal[axis] > 0.0;
        if certify_tensor_chart(
            rational.non_rationalized(),
            chart_options(options, axis, positive),
        )
        .is_some()
        {
            return Some((axis, positive));
        }
    }
    None
}

fn certify_candidate(
    source: &NurbsSurface<Vector4>,
    surface: BsplineSurface<Point3>,
    counts: [usize; 2],
    smoothed_axes: usize,
    axis: usize,
    positive: bool,
    options: SmoothTensorOptions,
) -> Option<SmoothTensorCandidate> {
    let rational = NurbsSurface::<Vector4>::from(surface.clone());
    let a = source.non_rationalized();
    let b = rational.non_rationalized();
    let deviation =
        certify_tensor_deviation(a, b, deviation_options(options, options.max_deviation))?;
    let chart = certify_tensor_chart(b, chart_options(options, axis, positive))?;
    let preserved =
        certify_tensor_rim_deviation(a, b, deviation_options(options, options.max_seam_deviation));
    let preserves_rim = preserved.is_some();
    let rim = preserved.or_else(|| {
        certify_tensor_rim_deviation(a, b, deviation_options(options, options.max_deviation))
    })?;
    Some(SmoothTensorCandidate {
        surface,
        control_points: counts,
        smoothed_axes,
        deviation,
        chart,
        projection_axis: axis,
        positive,
        rim,
        preserves_rim,
    })
}

/// Propose smooth charts from a clamped, piecewise bilinear rectangular tensor.
///
/// The search includes compact single-span linear/quadratic/cubic bases and
/// increasingly refined smooth quadratic/cubic bases over original stations,
/// on either or both axes. Original source knot stations are never snapped.
/// A chart can qualify geometrically while requiring shared-rim reconstruction.
/// None denotes an invalid source chart or policy.
#[must_use = "use the geometry and independent rim qualification together"]
pub fn propose_smooth_tensor(
    source: &BsplineSurface<Point3>,
    options: SmoothTensorOptions,
) -> Option<SmoothTensorSearch> {
    if !valid_options(options) {
        return None;
    }
    let controls = source.control_points();
    let nv = controls.first()?.len();
    if controls.iter().any(|r| r.len() != nv) {
        return None;
    }
    let u = axis_choices(
        source.knot_vector_u(),
        controls.len(),
        options.max_control_points / 2,
    )?;
    let v = axis_choices(source.knot_vector_v(), nv, options.max_control_points / 2)?;
    if u.len() == 1 && v.len() == 1 {
        return Some(SmoothTensorSearch {
            best_surface: None,
            best_unchanged_rim: None,
            attempted_bases: 0,
        });
    }
    let rational = NurbsSurface::<Vector4>::from(source.clone());
    let (axis, positive) = source_projection(source, &rational, options)?;
    let mut bases = Vec::new();
    for (i, a) in u.iter().enumerate() {
        for (j, b) in v.iter().enumerate() {
            let smooth = usize::from(a.smoothed) + usize::from(b.smoothed);
            let count = a.count.checked_mul(b.count)?;
            if smooth > 0 && count <= options.max_control_points {
                bases.push((
                    count,
                    std::cmp::Reverse(smooth),
                    a.basis.degree + b.basis.degree,
                    i,
                    j,
                ));
            }
        }
    }
    bases.sort_unstable();
    let mut result = SmoothTensorSearch {
        best_surface: None,
        best_unchanged_rim: None,
        attempted_bases: 0,
    };
    for (_, std::cmp::Reverse(smooth), _, i, j) in bases.into_iter().take(options.max_candidates) {
        result.attempted_bases += 1;
        let a = &u[i];
        let b = &v[j];
        let Some(surface) = fit_polynomial_tensor(source, a.basis.clone(), b.basis.clone()) else {
            continue;
        };
        let Some(candidate) = certify_candidate(
            &rational,
            surface,
            [a.count, b.count],
            smooth,
            axis,
            positive,
            options,
        ) else {
            continue;
        };
        if result.best_surface.is_none() {
            result.best_surface = Some(candidate.clone());
        }
        if candidate.preserves_rim {
            result.best_unchanged_rim = Some(candidate);
            break;
        }
    }
    Some(result)
}

fn rectangle_rim(surface: &BsplineSurface<Point3>) -> Option<Vec<Point3>> {
    let net = surface.control_points();
    let nu = net.len();
    let nv = net.first()?.len();
    original_axis(surface.knot_vector_u(), nu)?;
    original_axis(surface.knot_vector_v(), nv)?;
    if net.iter().any(|r| r.len() != nv) {
        return None;
    }
    let mut rim = Vec::with_capacity(2 * (nu + nv - 2));
    rim.extend(net[..nu - 1].iter().map(|r| r[0]));
    rim.extend(net[nu - 1][..nv - 1].iter().copied());
    rim.extend(net[1..].iter().rev().map(|r| r[nv - 1]));
    rim.extend(net[0][1..].iter().rev().copied());
    Some(rim)
}

fn has_exact_rectangle_rim(face: &Face, source: &BsplineSurface<Point3>) -> bool {
    let Some(rim) = rectangle_rim(source) else {
        return false;
    };
    let wires = face.absolute_boundaries();
    let [wire] = wires.as_slice() else {
        return false;
    };
    if wire.len() != rim.len()
        || !wire.iter().all(|edge| {
            matches!(edge.oriented_curve(),Curve::Line(line)
        if line.0==edge.front().point() && line.1==edge.back().point())
        })
    {
        return false;
    }
    let points = wire
        .iter()
        .map(|edge| edge.front().point())
        .collect::<Vec<_>>();
    (0..rim.len()).any(|start| {
        rim.iter()
            .enumerate()
            .all(|(i, p)| *p == points[(i + start) % rim.len()])
    })
}

/// Per-face smooth-chart replacement provenance.
#[derive(Clone, Debug)]
pub struct SmoothTensorTransaction {
    /// Native face index (all face indices and exterior edges are retained).
    pub face: usize,
    /// Installed, independently bounded higher-continuity surface.
    pub candidate: SmoothTensorCandidate,
}

/// Bounded smoothing of native rectangular spline charts with unchanged rims.
#[derive(Debug)]
pub struct SmoothTensorFaceReport {
    /// Source face index.
    pub face: usize,
    /// Original tensor control-net dimensions.
    pub original_control_points: [usize; 2],
    /// Full bounded search evidence.
    pub search: SmoothTensorSearch,
    /// Whether a candidate passed native topology and was installed.
    pub installed: bool,
}

/// Bounded smoothing of native rectangular spline charts with unchanged rims.
#[derive(Debug)]
pub struct SmoothTensorRecovery {
    /// Native shell retaining all original topology and edge geometries.
    pub shell: Shell,
    /// Certified surface replacements.
    pub transactions: Vec<SmoothTensorTransaction>,
    /// Per-face search diagnostics, including proposals needing changed seams.
    pub reports: Vec<SmoothTensorFaceReport>,
}

/// Recover smooth rectangular patches without changing any shared native edge.
///
/// Only complete exact source rectangles are eligible. Full-domain deviation,
/// global chart injectivity, and the independent rim tolerance are all required.
/// The native topology is reconstructed without mutating the input shell.
/// Candidates demanding a shared seam change are left for a coupled recovery
/// transaction, never installed independently.
#[must_use = "the returned shell and replacement evidence form a transaction"]
pub fn recover_smooth_tensor_patches(
    shell: &Shell,
    options: SmoothTensorOptions,
) -> Option<SmoothTensorRecovery> {
    let condition = shell.shell_condition();
    if !valid_options(options)
        || options.max_seam_deviation > KERNEL_EPSILON
        || !matches!(condition, ShellCondition::Closed | ShellCondition::Oriented)
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return None;
    }
    let mut result = Shell::new();
    let mut transactions = Vec::new();
    let mut reports = Vec::new();
    for (index, face) in shell.iter().enumerate() {
        let mut replacement = None;
        if let Surface::BsplineSurface(source) = face.surface()
            && has_exact_rectangle_rim(face, &source)
            && (source.control_points().len() > 2 || source.control_points()[0].len() > 2)
            && let Some(search) = propose_smooth_tensor(&source, options)
        {
            if let Some(candidate) = &search.best_unchanged_rim
                && let Ok(mut next) = Face::new(
                    face.absolute_boundaries().clone(),
                    Surface::BsplineSurface(candidate.surface.clone()),
                )
            {
                next.set_stable_id(face.stable_id());
                if !face.orientation() {
                    next.invert();
                }
                if next.is_geometric_consistent() {
                    transactions.push(SmoothTensorTransaction {
                        face: index,
                        candidate: candidate.clone(),
                    });
                    replacement = Some(next);
                }
            }
            reports.push(SmoothTensorFaceReport {
                face: index,
                original_control_points: [
                    source.control_points().len(),
                    source.control_points()[0].len(),
                ],
                search,
                installed: replacement.is_some(),
            });
        }
        result.push(replacement.unwrap_or_else(|| face.clone()));
    }
    if result.shell_condition() != condition
        || result.connected_components().len() != shell.connected_components().len()
        || !result.singular_vertices().is_empty()
        || !result.is_geometric_consistent()
    {
        return None;
    }
    Some(SmoothTensorRecovery {
        shell: result,
        transactions,
        reports,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Wire, builder};

    fn options() -> SmoothTensorOptions {
        SmoothTensorOptions {
            max_deviation: 0.02,
            max_seam_deviation: 1e-8,
            max_control_points: 64,
            max_candidates: 64,
            max_depth: 24,
            cell_budget: 65_536,
        }
    }

    fn source(curved_rim: bool) -> anyhow::Result<BsplineSurface<Point3>> {
        let knots = KnotVector::from(vec![0., 0., 1., 2., 3., 4., 4.]);
        Ok(BsplineSurface::new(
            (knots.clone(), knots),
            (0..=4)
                .map(|i| {
                    (0..=4)
                        .map(|j| {
                            let x = f64::from(i) / 4.0;
                            let y = f64::from(j) / 4.0;
                            let z = if curved_rim {
                                (0.12 * y).mul_add(y, 0.12 * x * x)
                            } else {
                                0.4 * x * (1.0 - x) * y * (1.0 - y)
                            };
                            Point3::new(x, y, z)
                        })
                        .collect()
                })
                .collect(),
        )?)
    }

    fn fixture(surface: BsplineSurface<Point3>) -> anyhow::Result<Shell> {
        let rim = rectangle_rim(&surface).ok_or_else(|| anyhow::anyhow!("source rim"))?;
        let vertices = rim.into_iter().map(builder::vertex).collect::<Vec<_>>();
        let mut wire = Wire::new();
        for i in 0..vertices.len() {
            wire.push_back(builder::line(
                &vertices[i],
                &vertices[(i + 1) % vertices.len()],
            ));
        }
        let face = Face::new(vec![wire], Surface::BsplineSurface(surface))?;
        let mut shell = Shell::new();
        shell.push(face);
        Ok(shell)
    }

    #[test]
    fn interior_smoothing_preserves_complete_native_rim() -> anyhow::Result<()> {
        let original = fixture(source(false)?)?;
        let recovery = recover_smooth_tensor_patches(&original, options())
            .ok_or_else(|| anyhow::anyhow!("native recovery"))?;
        assert_eq!(recovery.transactions.len(), 1);
        let candidate = &recovery.transactions[0].candidate;
        assert!(candidate.smoothed_axes > 0);
        assert!(candidate.preserves_rim);
        assert!(candidate.control_points[0] * candidate.control_points[1] < 25);
        assert_eq!(
            recovery.shell[0].absolute_boundaries(),
            original[0].absolute_boundaries()
        );
        assert_eq!(recovery.shell.shell_condition(), original.shell_condition());
        Ok(())
    }

    #[test]
    fn certified_surface_fit_does_not_authorize_moving_shared_rim() -> anyhow::Result<()> {
        let original = fixture(source(true)?)?;
        let recovery = recover_smooth_tensor_patches(&original, options())
            .ok_or_else(|| anyhow::anyhow!("native recovery"))?;
        assert_eq!(recovery.reports.len(), 1);
        assert!(recovery.reports[0].search.best_surface.is_some());
        assert!(recovery.reports[0].search.best_unchanged_rim.is_none());
        assert!(recovery.transactions.is_empty());
        assert_eq!(
            serde_json::to_value(recovery.shell[0].surface())?,
            serde_json::to_value(original[0].surface())?
        );
        Ok(())
    }
}
