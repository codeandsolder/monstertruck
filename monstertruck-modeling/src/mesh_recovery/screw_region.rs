//! Mesh-only evidence for helicoidal ruled carriers about a placed axis.
//!
//! In a continuous cylindrical chart, a screw flank is the affine graph
//! `z = intercept + advance * theta + radial_slope * radius`. A local
//! differential fit supplies a growth hypothesis, never a global proof.
//! Refit a connected source patch after unwrapping its actual edge graph;
//! reject chart holonomy, and independently bound every filled source facet.

use super::{MeshEvidence, RegionBoundaryIndex, sample_fit::normal_basis};
use crate::{InnerSpace, Point3, Vector3, usize_to_f64};
use std::collections::{BTreeSet, VecDeque};
use std::f64::consts::{PI, TAU};
mod strip;
pub use strip::ScrewStripApproximation;

/// Explicit allowances for screw-carrier recognition (not native trim tolerance).
#[derive(Clone, Copy, Debug)]
pub struct ScrewRegionOptions {
    /// Maximum axial projection displacement at original source vertices.
    pub vertex_tolerance: f64,
    /// Maximum continuous distance bound from filled source facets to carrier.
    pub chord_budget: f64,
    /// Maximum independent local differential seeds tested on this axis.
    pub max_seed_trials: usize,
    /// Maximum triangle subdivision depth for the continuous residual bound.
    pub max_subdivision_depth: usize,
}

/// A placed screw carrier. Its chart is unwrapped, not periodic in theta.
#[derive(Clone, Copy, Debug)]
pub struct ScrewCarrier {
    /// Origin on the rotation axis.
    pub origin: Point3,
    /// Unit axial direction.
    pub axis: Vector3,
    /// Unit transverse direction at theta = 0.
    pub reference: Vector3,
    /// Axial displacement per radian.
    pub advance: f64,
    /// Axial displacement per unit radius.
    pub radial_slope: f64,
    /// Axial coordinate at zero angle and radius.
    pub intercept: f64,
}

impl ScrewCarrier {
    /// Evaluate a point on the fitted screw carrier in the unwrapped chart.
    #[must_use = "the chart evaluates the fitted carrier, not a trimmed native face"]
    pub fn point(self, theta: f64, radius: f64) -> Point3 {
        let (sin, cos) = theta.sin_cos();
        let radial = self.reference * cos + self.axis.cross(self.reference) * sin;
        self.origin
            + self.axis
                * self
                    .advance
                    .mul_add(theta, self.radial_slope.mul_add(radius, self.intercept))
            + radial * radius
    }
}

/// Rectangular unwrapped carrier domain containing the projection of
/// every point of the original filled source facets, not only vertices.
#[derive(Clone, Copy, Debug)]
pub struct ScrewChartDomain {
    /// Minimum and maximum unwrapped azimuth.
    pub angle_range: [f64; 2],
    /// Conservative minimum and maximum radial coordinate.
    pub radius_range: [f64; 2],
}

/// Connected, independently measured screw-carrier hypothesis.
#[derive(Debug)]
pub struct ScrewRegionEvidence {
    /// Sorted active source support IDs.
    pub supports: Vec<usize>,
    /// Original active source polygon count (not reconstructed face count).
    pub source_polygons: usize,
    /// Fitted carrier with the same chart as the original vertex witnesses.
    pub carrier: ScrewCarrier,
    /// Finite domain enclosing all projected source facets.
    pub domain: ScrewChartDomain,
    /// Original source vertex ID and unwrapped (theta, radius) coordinates.
    pub vertex_chart: Vec<(usize, [f64; 2])>,
    /// Maximum observed source vertex projection distance.
    pub max_vertex_residual: f64,
    /// Numerical upper bound for every filled source polygon.
    pub max_facet_bound: f64,
    /// Original source boundary sectors that meet at a pinched vertex.
    pub pinched_vertices: Vec<usize>,
}

impl ScrewRegionEvidence {
    /// Construct a rational carrier with the remaining source-facet budget.
    /// The sum of both bounds applies to the enclosing finite strip, but
    /// does not establish a trimmed face or a reverse-domain certificate.
    #[must_use = "the strip must be retained for shared trim construction"]
    pub fn bounded_strip(
        &self,
        total_chord_budget: f64,
        max_segments: usize,
    ) -> Option<ScrewStripApproximation> {
        let remaining = (total_chord_budget - self.max_facet_bound).next_down();
        let strip = self.carrier.approximate_strip(
            self.domain.angle_range,
            self.domain.radius_range,
            remaining,
            max_segments,
        )?;
        (self.max_facet_bound + strip.max_axial_error <= total_chord_budget).then_some(strip)
    }
}

/// Axis-local discovery result. Hypotheses do not replace native ownership.
#[derive(Debug, Default)]
pub struct ScrewRegionDiscovery {
    /// Valid connected source-backed hypotheses.
    pub regions: Vec<ScrewRegionEvidence>,
    /// Number of independently seeded growth attempts.
    pub seed_trials: usize,
    /// Number of supports in the largest bounded seed probe.
    pub largest_probe_supports: usize,
    /// Number of supports in the largest complete differential growth trial.
    pub largest_trial_supports: usize,
    /// More seeds remained than the configured search budget permitted.
    pub limited: bool,
}

#[derive(Clone, Copy)]
struct Sample {
    theta: f64,
    radius: f64,
    z: f64,
}

impl Sample {
    fn relative(self, reference: Self) -> Self {
        Self {
            theta: unwrap_near(self.theta, reference.theta),
            ..self
        }
    }

    fn residual(self, fit: Fit) -> f64 {
        self.z
            - fit
                .advance
                .mul_add(self.theta, fit.slope.mul_add(self.radius, fit.intercept))
    }

    // Midpoint of the original straight source chord, not a point sampled on
    // the candidate carrier. Preserve its unwrapped angle.
    fn midpoint(self, other: Self) -> Self {
        let (sin, cos) = (other.theta - self.theta).sin_cos();
        let x = self.radius.midpoint(other.radius * cos);
        let y = 0.5 * other.radius * sin;
        Self {
            theta: self.theta + y.atan2(x),
            radius: x.hypot(y),
            z: self.z.midpoint(other.z),
        }
    }
}

fn unwrap_near(theta: f64, reference: f64) -> f64 {
    reference + monstertruck_core::scalar::signed_periodic_delta(reference, theta, TAU)
}

#[derive(Clone, Copy)]
struct Fit {
    advance: f64,
    slope: f64,
    intercept: f64,
    rank: f64,
}

// Centered two-variable least squares. The covariance determinant rejects
// nonidentifiable radial/azimuth directions instead of guessing a slope.
fn fit(samples: &[Sample]) -> Option<Fit> {
    let first = *samples.first()?;
    let count = usize_to_f64(samples.len());
    let (angle_sum, radial_sum, height_sum) = samples.iter().fold(
        (0.0, 0.0, 0.0),
        |(angle_sum, radial_sum, height_sum), sample| {
            (
                angle_sum + sample.theta - first.theta,
                radial_sum + sample.radius - first.radius,
                height_sum + sample.z - first.z,
            )
        },
    );
    let mean = Sample {
        theta: angle_sum / count + first.theta,
        radius: radial_sum / count + first.radius,
        z: height_sum / count + first.z,
    };
    let (tt, rr, tr, tz, rz) =
        samples
            .iter()
            .fold((0.0, 0.0, 0.0, 0.0, 0.0), |(tt, rr, tr, tz, rz), sample| {
                let angle = sample.theta - mean.theta;
                let radial = sample.radius - mean.radius;
                let height = sample.z - mean.z;
                (
                    angle.mul_add(angle, tt),
                    radial.mul_add(radial, rr),
                    angle.mul_add(radial, tr),
                    angle.mul_add(height, tz),
                    radial.mul_add(height, rz),
                )
            });
    let determinant = tt.mul_add(rr, -tr * tr);
    if !determinant.is_finite() || determinant <= 64.0 * f64::EPSILON * tt * rr {
        return None;
    }
    let advance = tz.mul_add(rr, -rz * tr) / determinant;
    let slope = rz.mul_add(tt, -tz * tr) / determinant;
    let intercept = mean.z - advance.mul_add(mean.theta, slope * mean.radius);
    (advance.is_finite() && slope.is_finite() && intercept.is_finite()).then_some(Fit {
        advance,
        slope,
        intercept,
        rank: determinant.sqrt() / count,
    })
}

fn local_chart(ids: &[usize], samples: &[Sample]) -> Option<Vec<Sample>> {
    let reference = *samples.get(*ids.first()?)?;
    let points = ids
        .iter()
        .map(|&id| samples[id].relative(reference))
        .collect::<Vec<_>>();
    let (lo, hi) = angular_range(&points)?;
    (hi - lo < PI && points.iter().all(|p| p.radius > 0.0)).then_some(points)
}

fn angular_range(samples: &[Sample]) -> Option<(f64, f64)> {
    let first = samples.first()?.theta;
    Some(samples.iter().fold((first, first), |(lo, hi), p| {
        (lo.min(p.theta), hi.max(p.theta))
    }))
}

fn differential_agrees(points: &[Sample], fit: Fit, tolerance: f64) -> bool {
    let (lo, hi) = points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &p| {
            // Phase/intercept cancels; local samples can be in different turns.
            let z = p.z - fit.advance.mul_add(p.theta, fit.slope * p.radius);
            (lo.min(z), hi.max(z))
        });
    hi - lo <= 2.0 * tolerance
}

fn neighbors(evidence: &MeshEvidence, support: usize) -> impl Iterator<Item = usize> + '_ {
    evidence.support_interface_indices[support]
        .iter()
        .map(move |&interface| {
            let [a, b] = evidence.support_interfaces[interface].supports;
            if a == support { b } else { a }
        })
}

fn connected_growth(
    evidence: &MeshEvidence,
    seed: usize,
    limit: usize,
    mut admits: impl FnMut(usize) -> bool,
) -> Vec<usize> {
    let mut visited = BTreeSet::from([seed]);
    let mut result = Vec::new();
    if !admits(seed) {
        return result;
    }
    result.push(seed);
    let mut queue = VecDeque::from([seed]);
    while let Some(id) = queue.pop_front() {
        for other in neighbors(evidence, id) {
            if visited.insert(other) && admits(other) {
                result.push(other);
                if result.len() >= limit {
                    result.sort_unstable();
                    return result;
                }
                queue.push_back(other);
            }
        }
    }
    result.sort_unstable();
    result
}

// Unwrap only along actual original polygon edges, and reject inconsistent
// angle lifts around any cycle. Never unwrap by z or by nearest points.
fn unwrap_region(
    evidence: &MeshEvidence,
    samples: &[Sample],
    supports: &[usize],
) -> Option<Vec<Option<Sample>>> {
    let mut adjacency = vec![Vec::new(); samples.len()];
    for &support in supports {
        for &polygon in &evidence.planar_supports[support].source_face_indices {
            let ids = evidence.source_polygon_vertices(polygon)?;
            for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                adjacency[a].push(b);
                adjacency[b].push(a);
            }
        }
    }
    let seed = adjacency.iter().position(|edges| !edges.is_empty())?;
    let mut chart = vec![None; samples.len()];
    chart[seed] = Some(samples[seed]);
    let mut pending = VecDeque::from([seed]);
    while let Some(id) = pending.pop_front() {
        let p = chart[id]?;
        for &other in &adjacency[id] {
            let q = samples[other].relative(p);
            if (q.theta - p.theta).abs() >= PI || q.radius <= 0.0 {
                return None;
            }
            if let Some(previous) = chart[other] {
                // Both lifts refer to exactly the same stored azimuth. A
                // disagreement by an integer turn is a chart obstruction.
                if (previous.theta - q.theta).abs() > PI {
                    return None;
                }
            } else {
                chart[other] = Some(q);
                pending.push_back(other);
            }
        }
    }
    adjacency
        .iter()
        .zip(&chart)
        .all(|(edges, p)| edges.is_empty() == p.is_none())
        .then_some(chart)
}

// Bound f = z - h*theta - k*r - b over the complete convex hull. On
// the local azimuth half-plane, the Hessian norms of theta and radius
// are bounded by 1/r_min^2 and 1/r_min. For any convex combination,
// the transverse variance is at most (range_x²+range_y²)/4; the
// Taylor remainder is at most half the Hessian bound times that variance.
fn triangle_bound(points: [Sample; 3], fit: Fit, budget: f64, depth: usize) -> Option<f64> {
    let (lo, hi) = angular_range(&points)?;
    if hi - lo >= PI {
        return None;
    }
    let mid = lo.midpoint(hi);
    let mut low_x = f64::INFINITY;
    let mut high_x = f64::NEG_INFINITY;
    let mut low_y = f64::INFINITY;
    let mut high_y = f64::NEG_INFINITY;
    let mut residual = 0.0_f64;
    for p in points {
        let (sin, cos) = (p.theta - mid).sin_cos();
        let x = p.radius * cos;
        let y = p.radius * sin;
        low_x = low_x.min(x);
        high_x = high_x.max(x);
        low_y = low_y.min(y);
        high_y = high_y.max(y);
        residual = residual.max(p.residual(fit).abs());
    }
    if low_x <= 0.0 || residual > budget {
        return None;
    }
    let curvature = fit.advance.abs() / low_x.powi(2) + fit.slope.abs() / low_x;
    let width = high_x - low_x;
    let variance = width.mul_add(width, (high_y - low_y).powi(2));
    let bound = (curvature / 8.0).mul_add(variance, residual);
    if bound <= budget {
        return Some(bound);
    }
    if depth == 0 {
        return None;
    }
    let [a, b, c] = points;
    let ab = a.midpoint(b);
    let bc = b.midpoint(c);
    let ca = c.midpoint(a);
    [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
        .into_iter()
        .try_fold(0.0_f64, |maximum, triangle| {
            Some(maximum.max(triangle_bound(triangle, fit, budget, depth - 1)?))
        })
}

fn support_bound(
    evidence: &MeshEvidence,
    support: usize,
    chart: &[Option<Sample>],
    fit: Fit,
    options: ScrewRegionOptions,
) -> Option<(f64, f64)> {
    let mut vertex = 0.0_f64;
    let mut facet = 0.0_f64;
    for &polygon in &evidence.planar_supports[support].source_face_indices {
        let ids = evidence.source_polygon_vertices(polygon)?;
        let points = ids
            .iter()
            .map(|&id| chart[id])
            .collect::<Option<Vec<_>>>()?;
        let (lo, hi) = angular_range(&points)?;
        if hi - lo >= PI {
            return None;
        }
        for &p in &points {
            vertex = vertex.max(p.residual(fit).abs());
        }
        if vertex > options.vertex_tolerance {
            return None;
        }
        // A fan covers the original polygon, including any nonconvex part.
        // Overcoverage of a nonconvex polygon is conservative.
        let first = *points.first()?;
        for pair in points[1..].windows(2) {
            facet = facet.max(triangle_bound(
                [first, pair[0], pair[1]],
                fit,
                options.chord_budget,
                options.max_subdivision_depth,
            )?);
        }
    }
    Some((vertex, facet))
}

fn chart_domain(
    evidence: &MeshEvidence,
    supports: &[usize],
    chart: &[Option<Sample>],
    observations: &[Sample],
) -> Option<ScrewChartDomain> {
    let angle_range = angular_range(observations)?.into();
    let mut rmin = f64::INFINITY;
    let rmax = observations
        .iter()
        .map(|p| p.radius)
        .fold(0.0_f64, f64::max);
    for &support in supports {
        for &polygon in &evidence.planar_supports[support].source_face_indices {
            let ids = evidence.source_polygon_vertices(polygon)?;
            let points = ids
                .iter()
                .map(|&id| chart[id])
                .collect::<Option<Vec<_>>>()?;
            let (a, b) = angular_range(&points)?;
            if b - a >= PI {
                return None;
            }
            let mid = a.midpoint(b);
            for p in points {
                rmin = rmin.min(p.radius * (p.theta - mid).cos());
            }
        }
    }
    (rmin > 0.0 && rmax > rmin).then_some(ScrewChartDomain {
        angle_range,
        radius_range: [rmin, rmax],
    })
}

#[derive(Clone, Copy)]
struct AxisFrame {
    origin: Point3,
    axis: Vector3,
    reference: Vector3,
}

fn refine(
    evidence: &MeshEvidence,
    index: &RegionBoundaryIndex<'_>,
    samples: &[Sample],
    mut supports: Vec<usize>,
    seed: usize,
    frame: AxisFrame,
    options: ScrewRegionOptions,
) -> Option<ScrewRegionEvidence> {
    loop {
        if supports.len() < 2 {
            return None;
        }
        let chart = unwrap_region(evidence, samples, &supports)?;
        let observations = chart.iter().flatten().copied().collect::<Vec<_>>();
        let fit = fit(&observations)?;
        let (lo, hi) = angular_range(&observations)?;
        let (min_r, max_r) = observations
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.radius), hi.max(p.radius))
            });
        // At least one independent radial and azimuthal extent beyond the
        // fit allowance, and a resolved nonzero screw advance. Four points
        // test a three-parameter affine fit beyond interpolation.
        if observations.len() < 4
            || max_r - min_r <= options.vertex_tolerance
            || fit.advance.abs() * (hi - lo) <= options.vertex_tolerance
        {
            return None;
        }
        let mut keep = BTreeSet::new();
        let mut vertex = 0.0_f64;
        let mut facet = 0.0_f64;
        for &support in &supports {
            if let Some((v, f)) = support_bound(evidence, support, &chart, fit, options) {
                keep.insert(support);
                vertex = vertex.max(v);
                facet = facet.max(f);
            }
        }
        if keep.len() == supports.len() {
            let boundary = index.boundary(&supports).ok()?;
            let domain = chart_domain(evidence, &supports, &chart, &observations)?;
            return Some(ScrewRegionEvidence {
                supports,
                source_polygons: boundary.source_polygon_count,
                carrier: ScrewCarrier {
                    origin: frame.origin,
                    axis: frame.axis,
                    reference: frame.reference,
                    advance: fit.advance,
                    radial_slope: fit.slope,
                    intercept: fit.intercept,
                },
                domain,
                vertex_chart: chart
                    .into_iter()
                    .enumerate()
                    .filter_map(|(id, p)| p.map(|p| (id, [p.theta, p.radius])))
                    .collect(),
                max_vertex_residual: vertex,
                max_facet_bound: facet,
                pinched_vertices: boundary.pinched_vertices,
            });
        }
        // A rejected support cannot re-enter this trial. Refit the remaining
        // connected seed component, so termination is monotone and finite.
        supports = connected_growth(evidence, seed, usize::MAX, |id| keep.contains(&id));
    }
}

fn ranked_screw_seeds(
    evidence: &MeshEvidence,
    local: &[Option<Vec<Sample>>],
    seeds: &[usize],
    options: ScrewRegionOptions,
) -> Vec<(usize, Fit, usize)> {
    let seeds = seeds
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .filter_map(|id| Some((id, fit(local.get(id)?.as_ref()?)?)))
        .filter(|(_, fit)| fit.advance != 0.0);
    // A precise differential fit on one large planar facet is not strong
    // evidence of a screw surface. Rank seeds by how far the *same* local
    // differential predicts independently adjacent supports. The cap only
    // bounds cheap ranking work; it does not limit full region growth.
    let probe_limit = evidence
        .planar_supports
        .len()
        .div_ceil(options.max_seed_trials.max(1))
        .max(64);
    let mut ranked = seeds
        .filter_map(|(seed, fit)| {
            let probe = connected_growth(evidence, seed, probe_limit, |id| {
                local[id].as_ref().is_some_and(|points| {
                    differential_agrees(points, fit, options.vertex_tolerance)
                })
            });
            (probe.len() >= 2).then_some((seed, fit, probe.len()))
        })
        .collect::<Vec<_>>();
    ranked.sort_unstable_by(|a, b| {
        b.2.cmp(&a.2)
            .then(b.1.rank.total_cmp(&a.1.rank))
            .then(a.0.cmp(&b.0))
    });
    ranked
}

/// Discover screw flanks from placed-axis, original mesh evidence.
///
/// The caller supplies eligible supports and seed IDs; a successful fit is
/// a carrier hypothesis with bounded source residual, not a native B-rep.
///
#[must_use = "candidate ownership and chart witnesses are required for later trim reconstruction"]
pub fn discover_screw_regions(
    evidence: &MeshEvidence,
    origin: Point3,
    axis: Vector3,
    eligible: &[bool],
    seeds: &[usize],
    options: ScrewRegionOptions,
) -> Option<ScrewRegionDiscovery> {
    if !options.vertex_tolerance.is_finite()
        || options.vertex_tolerance <= 0.0
        || !options.chord_budget.is_finite()
        || options.chord_budget < options.vertex_tolerance
        || eligible.len() != evidence.planar_supports.len()
        || !axis.magnitude2().is_finite()
        || (axis.magnitude2() - 1.0).abs() > crate::KERNEL_EPSILON
    {
        return None;
    }
    let (reference, transverse) = normal_basis(axis);
    let samples = evidence
        .source
        .positions
        .iter()
        .map(|&point| {
            let offset = point - origin;
            let x = offset.dot(reference);
            let y = offset.dot(transverse);
            Sample {
                theta: y.atan2(x),
                radius: x.hypot(y),
                z: offset.dot(axis),
            }
        })
        .collect::<Vec<_>>();
    if samples
        .iter()
        .any(|p| !p.radius.is_finite() || !p.z.is_finite())
    {
        return None;
    }
    let local = evidence
        .planar_supports
        .iter()
        .zip(eligible)
        .map(|(support, &eligible)| {
            eligible
                .then(|| local_chart(support.source_vertices(), &samples))
                .flatten()
        })
        .collect::<Vec<_>>();
    let ranked = ranked_screw_seeds(evidence, &local, seeds, options);
    let index = RegionBoundaryIndex::new(evidence).ok()?;
    let mut result = ScrewRegionDiscovery {
        largest_probe_supports: ranked.first().map_or(0, |entry| entry.2),
        ..ScrewRegionDiscovery::default()
    };
    let mut covered = BTreeSet::new();
    for (seed, fit, _) in ranked {
        if covered.contains(&seed) {
            continue;
        }
        if result.seed_trials >= options.max_seed_trials {
            result.limited = true;
            break;
        }
        result.seed_trials += 1;
        let supports = connected_growth(evidence, seed, usize::MAX, |id| {
            local[id]
                .as_ref()
                .is_some_and(|points| differential_agrees(points, fit, options.vertex_tolerance))
        });
        result.largest_trial_supports = result.largest_trial_supports.max(supports.len());
        if let Some(region) = refine(
            evidence,
            &index,
            &samples,
            supports,
            seed,
            AxisFrame {
                origin,
                axis,
                reference,
            },
            options,
        ) {
            covered.extend(region.supports.iter().copied());
            result.regions.push(region);
        }
    }
    result.regions.sort_unstable_by(|a, b| {
        b.source_polygons
            .cmp(&a.source_polygons)
            .then(a.supports.cmp(&b.supports))
    });
    Some(result)
}

fn ranked_contact_seeds(recovery: &super::RecoveredAnalyticMesh) -> Vec<(usize, BTreeSet<usize>)> {
    use super::SurfaceCarrier;
    let partition = &recovery.reconciled.partition;
    let evidence = &recovery.evidence;
    let planar = partition
        .region_by_support
        .iter()
        .map(|&id| matches!(partition.carriers[id], Some(SurfaceCarrier::Plane { .. })))
        .collect::<Vec<_>>();
    let mut weights = vec![0_usize; partition.carriers.len()];
    for (support, &region) in evidence
        .planar_supports
        .iter()
        .zip(partition.region_by_support.iter())
    {
        weights[region] += support.source_face_indices.len();
    }
    let mut by_region = std::collections::BTreeMap::<usize, BTreeSet<usize>>::new();
    let failed = recovery
        .trims
        .trims
        .iter()
        .zip(&recovery.native.trims)
        .filter(|(_, native)| native.is_err())
        .flat_map(|(trim, _)| std::iter::once(trim.regions.0).chain(trim.regions.1))
        .collect::<BTreeSet<_>>();
    for trim in &recovery.trims.trims {
        let Some(right) = trim.regions.1 else {
            continue;
        };
        let left = trim.regions.0;
        for (rotation, plane, reverse) in [(left, right, false), (right, left, true)] {
            if !failed.contains(&rotation)
                || !matches!(
                    partition.carriers[plane],
                    Some(SurfaceCarrier::Plane { .. })
                )
                || !matches!(
                    partition.carriers[rotation],
                    Some(
                        SurfaceCarrier::LinearRevolution { .. }
                            | SurfaceCarrier::CircularRevolution { .. }
                    )
                )
            {
                continue;
            }
            for edge in &trim.source_edges {
                let polygon = if reverse {
                    Some(edge.interior_polygon)
                } else {
                    edge.exterior_polygon
                };
                if let Some(support) = polygon
                    .and_then(|id| evidence.source_planar_support.get(id))
                    .copied()
                    && planar[support]
                {
                    by_region.entry(rotation).or_default().insert(support);
                }
            }
        }
    }
    let mut ranked = by_region.into_iter().collect::<Vec<_>>();
    ranked.sort_unstable_by(|a, b| weights[b.0].cmp(&weights[a.0]).then(a.0.cmp(&b.0)));
    ranked
}

/// Discover screw carriers at refused rotational/planar interfaces.
///
/// Axes come from independently placed carriers, never from authored CAD data.
/// Hypotheses remain separate from native partition ownership until shared
/// screw trims and finite chart topology can be constructed and certified.
#[must_use = "the returned candidates retain source chart evidence"]
pub fn discover_contact_screw_regions(
    recovery: &super::RecoveredAnalyticMesh,
    options: ScrewRegionOptions,
) -> ScrewRegionDiscovery {
    use super::SurfaceCarrier;
    let partition = &recovery.reconciled.partition;
    let evidence = &recovery.evidence;
    let eligible = vec![true; evidence.planar_supports.len()];
    let ranked = ranked_contact_seeds(recovery);
    // Place the anchor using the strongest existing rotational region.
    // Axis equivalence is measured over the physical source extent, so
    // nearly parallel anchors may not drift apart across a long component.
    let Some(&reference) = evidence.source.positions.first() else {
        return ScrewRegionDiscovery::default();
    };
    let extent = evidence
        .source
        .positions
        .iter()
        .map(|&point| (point - reference).magnitude())
        .fold(0.0_f64, f64::max);
    let mut anchors = Vec::<(Point3, Vector3, BTreeSet<usize>)>::new();
    for (region, seeds) in ranked {
        let (origin, axis) = match partition.carriers[region] {
            Some(SurfaceCarrier::LinearRevolution { origin, axis, .. }) => (origin, axis),
            Some(SurfaceCarrier::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                ..
            }) if radial_center > crate::KERNEL_EPSILON => (axial_center, axis),
            _ => continue,
        };
        let center = origin + axis * (reference - origin).dot(axis);
        if let Some((_, _, existing)) = anchors.iter_mut().find(|(other, direction, _)| {
            extent.mul_add(
                axis.cross(*direction).magnitude(),
                (center - *other).magnitude(),
            ) <= options.vertex_tolerance * 0.1
        }) {
            existing.extend(seeds);
        } else {
            anchors.push((center, axis, seeds));
        }
    }
    let mut result = ScrewRegionDiscovery::default();
    for (origin, axis, seeds) in anchors {
        let seeds = seeds.into_iter().collect::<Vec<_>>();
        let Some(found) =
            discover_screw_regions(evidence, origin, axis, &eligible, &seeds, options)
        else {
            continue;
        };
        result.seed_trials += found.seed_trials;
        result.largest_probe_supports = result
            .largest_probe_supports
            .max(found.largest_probe_supports);
        result.largest_trial_supports = result
            .largest_trial_supports
            .max(found.largest_trial_supports);
        result.limited |= found.limited;
        for region in found.regions {
            if !result
                .regions
                .iter()
                .any(|existing| existing.supports == region.supports)
            {
                result.regions.push(region);
            }
        }
    }
    result.regions.sort_unstable_by(|a, b| {
        b.source_polygons
            .cmp(&a.source_polygons)
            .then(a.supports.cmp(&b.supports))
    });
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::{EvidenceOptions, analyze_mesh_evidence};
    use monstertruck_mesh::{Faces, PolygonMesh, StandardAttributes};

    #[test]
    fn placed_screw_flanks_are_discovered_across_multiple_turns()
    -> Result<(), Box<dyn std::error::Error>> {
        let axis = Vector3::new(1.0, 2.0, 3.0).normalize();
        let origin = Point3::new(17.0, -23.0, 31.0);
        let (reference, _) = normal_basis(axis);
        let carrier = ScrewCarrier {
            origin,
            axis,
            reference,
            advance: 0.13,
            radial_slope: 0.6,
            intercept: 0.1,
        };
        let angular_steps = 128;
        let radial_steps = 4_usize;
        let stride = radial_steps + 1;
        let mut positions = Vec::new();
        // Both flanks share the inner helical rim. Keep opposite slopes
        // distinct although their polygon graph is edge-connected.
        for i in 0..=angular_steps {
            let theta = 2.0 * TAU * usize_to_f64(i) / usize_to_f64(angular_steps) - 0.7;
            for j in 0..=2 * radial_steps {
                let radius = 0.1_f64.mul_add(usize_to_f64(j.abs_diff(radial_steps)), 1.0);
                let side = if j <= radial_steps {
                    carrier
                } else {
                    ScrewCarrier {
                        radial_slope: -carrier.radial_slope,
                        intercept: 1.3,
                        ..carrier
                    }
                };
                positions.push(side.point(theta, radius));
            }
        }
        let row = 2 * radial_steps + 1;
        let faces = (0..angular_steps)
            .flat_map(|i| {
                (0..2 * radial_steps).flat_map(move |j| {
                    let a = i * row + j;
                    [[a, a + 1, a + row + 1], [a, a + row + 1, a + row]]
                })
            })
            .collect::<Vec<_>>();
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let seeds = [
            evidence.source_planar_support[0],
            evidence.source_planar_support[2 * (stride - 1)],
        ];
        let eligible = vec![true; evidence.planar_supports.len()];
        let options = ScrewRegionOptions {
            vertex_tolerance: 1.0e-5,
            chord_budget: 0.01,
            max_seed_trials: 8,
            max_subdivision_depth: 5,
        };
        let discovery = discover_screw_regions(&evidence, origin, axis, &eligible, &seeds, options)
            .ok_or("invalid screw discovery")?;
        assert_eq!(discovery.regions.len(), 2);
        let mut all = BTreeSet::new();
        for region in &discovery.regions {
            assert_eq!(region.source_polygons, 2 * angular_steps * radial_steps);
            assert!((region.carrier.advance - carrier.advance).abs() < 1.0e-10);
            assert!((region.carrier.radial_slope.abs() - carrier.radial_slope).abs() < 1.0e-10);
            assert!(region.max_vertex_residual < 1.0e-10);
            assert!(region.max_facet_bound <= options.chord_budget);
            assert_eq!(region.pinched_vertices, Vec::<usize>::new());
            for &(id, [theta, radius]) in &region.vertex_chart {
                assert!(
                    (region.carrier.point(theta, radius) - evidence.source.positions[id])
                        .magnitude()
                        < 1.0e-10
                );
            }
            for &support in &region.supports {
                assert!(all.insert(support), "flank ownership overlaps");
            }
        }
        assert_eq!(all.len(), evidence.planar_supports.len());
        // The same mesh and exact sampled vertices do not satisfy an
        // arbitrarily tightened continuous chord allowance.
        let strict = discover_screw_regions(
            &evidence,
            origin,
            axis,
            &eligible,
            &seeds,
            ScrewRegionOptions {
                vertex_tolerance: 1.0e-9,
                chord_budget: 1.0e-8,
                ..options
            },
        )
        .ok_or("invalid strict discovery")?;
        assert!(strict.regions.is_empty());
        Ok(())
    }

    #[test]
    fn source_edge_holonomy_refuses_periodic_closed_cylinder_chart()
    -> Result<(), Box<dyn std::error::Error>> {
        let n = 16;
        let mut positions = Vec::new();
        for z in [0.0, 1.0] {
            for i in 0..n {
                let (sin, cos) = (TAU * usize_to_f64(i) / usize_to_f64(n)).sin_cos();
                positions.push(Point3::new(cos, sin, z));
            }
        }
        let faces = (0..n).flat_map(|i| {
            let j = (i + 1) % n;
            [[i, j, j + n], [i, j + n, i + n]]
        });
        let mesh = PolygonMesh::new(
            StandardAttributes {
                positions,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )?;
        let evidence = analyze_mesh_evidence(&mesh, EvidenceOptions::default())?;
        let samples = evidence
            .source
            .positions
            .iter()
            .map(|p| Sample {
                theta: p.y.atan2(p.x),
                radius: p.x.hypot(p.y),
                z: p.z,
            })
            .collect::<Vec<_>>();
        let supports = (0..evidence.planar_supports.len()).collect::<Vec<_>>();
        assert!(unwrap_region(&evidence, &samples, &supports).is_none());
        Ok(())
    }
}
