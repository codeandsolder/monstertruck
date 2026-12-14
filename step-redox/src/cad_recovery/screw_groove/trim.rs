//! Whole-domain local trim certificate for screw strips cut by convex
//! rotational stock. In the (meridian fraction, axial motion) chart the
//! stock inequalities are affine, so the retained domain is convex.
//! Its exact boundary curves can be independently constructed and compared
//! to every authored edge, including arbitrary same-carrier subdivisions.

use super::{RationalScrewGroove, ScrewStockEnvelope, aligned_strip};
use crate::{
    boundary_proof::certified_rational_curve_restriction,
    brep::{self, CurveSupport, OrientedEdgeUse},
    reduced_brep::{ReducedFace, ReducedSolid},
};
use anyhow::{Context, Result, ensure};
use monstertruck_geometry::{
    prelude::*,
    rational_screw::{RationalScrewMotion, ScrewMeridianCarrier, intersect_screw_meridian_carrier},
};
use monstertruck_io::step::load::StepModelSpace;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use step_p21::ast::EntityInstance;

type Curve = NurbsCurve<Vector4>;

/// Local evidence that the source screw trim follows the independently
/// reconstructed finite stock intersection. Not a whole-solid certificate.
#[derive(Clone, Debug)]
pub struct ScrewGrooveTrimCertificate {
    /// Authored screw-strip faces whose complete trim chains were covered.
    pub face_ids: Vec<u64>,
    /// All unique source boundary edges of these strips.
    pub edge_ids: Vec<u64>,
    /// Largest composed chart, carrier and edge deviation bound.
    pub max_residual_mm: f64,
}

/// The independently generated carrier and all actual trim witnesses used
/// by the local proof. The boundary-signature provider consumes these
/// exact same witnesses, rather than reconstructing a second hypothesis.
pub struct CertifiedScrewStrip {
    pub face_id: u64,
    pub rows: [Curve; 2],
    pub forward: bool,
    pub residual_mm: f64,
}

pub struct CertifiedScrewChain {
    pub edge_ids: Vec<u64>,
    pub curve: Curve,
    pub range: [f64; 2],
    /// Original topological endpoints ordered by increasing motion parameter.
    pub endpoints_mm: [[f64; 3]; 2],
    pub residual_mm: f64,
}

pub struct CertifiedScrewBoundary {
    pub certificate: ScrewGrooveTrimCertificate,
    pub strips: Vec<CertifiedScrewStrip>,
    pub chains: Vec<CertifiedScrewChain>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
enum Owner {
    Strip(u64),
    Stock(usize),
}

struct Expected {
    curve: Curve,
    range: [f64; 2],
    // Traversal in increasing t for a positive (s,t) chart orientation.
    positive_chart_forward: bool,
}

#[derive(Clone, Copy)]
struct Halfspace {
    // Inside when radius <= intercept + slope*height.
    intercept: f64,
    slope: f64,
}

fn convex_stock(stock: &ScrewStockEnvelope) -> Result<Vec<Halfspace>> {
    let mut result = Vec::<Halfspace>::new();
    for band in &stock.bands {
        let [[r0, z0], [r1, z1]] = band.endpoints_mm;
        ensure!(
            z1 > z0 && r0 > 0.0 && r1 > 0.0,
            "nonpositive or degenerate stock band"
        );
        let slope = (r1 - r0) / (z1 - z0);
        let intercept = slope.mul_add(-z0, r0);
        ensure!(
            slope.is_finite() && intercept.is_finite(),
            "invalid stock carrier"
        );
        if let Some(previous) = result.last() {
            ensure!(
                previous.slope >= slope,
                "stock outer profile is not concave"
            );
        }
        result.push(Halfspace { intercept, slope });
    }
    for pair in stock.bands.windows(2) {
        let a = pair[0].endpoints_mm[1];
        let b = pair[1].endpoints_mm[0];
        ensure!(
            (a[0] - b[0]).hypot(a[1] - b[1]) <= KERNEL_EPSILON,
            "stock interfaces do not coincide"
        );
    }
    ensure!(!result.is_empty(), "empty stock envelope");
    Ok(result)
}

// Clip an interval with a + b*x >= 0. Only numerical representation
// uncertainty is used for effectively constant inequalities.
fn clip(range: &mut [f64; 2], a: f64, b: f64) -> bool {
    if !a.is_finite() || !b.is_finite() {
        return false;
    }
    if b == 0.0 {
        return a >= -64.0 * f64::EPSILON * a.abs().max(1.0);
    }
    let bound = -a / b;
    if b > 0.0 {
        range[0] = range[0].max(bound);
    } else {
        range[1] = range[1].min(bound);
    }
    range[0] < range[1]
}

struct Chart<'a> {
    groove: &'a RationalScrewGroove,
    stock: &'a ScrewStockEnvelope,
    halfspaces: Vec<Halfspace>,
    axial: [f64; 2],
    travel: [f64; 2],
    tolerance: f64,
}

impl<'a> Chart<'a> {
    fn new(groove: &'a RationalScrewGroove, tolerance: f64) -> Result<Self> {
        let stock = groove.stock.as_ref().context("missing stock envelope")?;
        let halfspaces = convex_stock(stock)?;
        let first = stock.bands.first().context("empty stock")?.endpoints_mm[0];
        let last = stock.bands.last().context("empty stock")?.endpoints_mm[1];
        let min_radius = groove
            .meridian_mm
            .iter()
            .map(|p| p[0])
            .fold(f64::INFINITY, f64::min);
        // No axial end-cap can participate in this open groove boundary.
        // Stock intersections and the shared screw rails therefore cover
        // every side of the clipped convex chart.
        ensure!(
            min_radius > first[0] + KERNEL_EPSILON && min_radius > last[0] + KERNEL_EPSILON,
            "stock end caps intersect the screw section"
        );
        let lo = groove
            .meridian_mm
            .iter()
            .map(|p| p[1])
            .fold(f64::INFINITY, f64::min);
        let hi = groove
            .meridian_mm
            .iter()
            .map(|p| p[1])
            .fold(f64::NEG_INFINITY, f64::max);
        ensure!(
            hi - lo
                < 2.0_f64.mul_add(
                    -groove.motion.max_axial_deviation_mm(),
                    groove.motion.pitch_mm().abs()
                ),
            "screw chart can overlap itself between revolutions"
        );
        let travel = groove.motion.axial_travel_mm();
        Ok(Self {
            groove,
            stock,
            halfspaces,
            axial: [first[1], last[1]],
            travel: [travel.min(0.0), travel.max(0.0)],
            tolerance,
        })
    }

    const fn motion(&self) -> RationalScrewMotion { self.groove.motion }

    #[expect(
        clippy::float_cmp,
        reason = "A zero-width finite rail is degenerate; positive intervals must not be coalesced."
    )]
    fn rail(&self, point: [f64; 2], upper_section: bool) -> Result<Expected> {
        let [r, z] = point;
        let mut range = [
            self.travel[0].max(self.axial[0] - z),
            self.travel[1].min(self.axial[1] - z),
        ];
        for plane in &self.halfspaces {
            ensure!(
                clip(
                    &mut range,
                    plane.slope.mul_add(z, plane.intercept) - r,
                    plane.slope
                ),
                "shared screw rail does not intersect stock"
            );
        }
        let motion = self.motion();
        let [a, b] = range.map(|h| motion.parameter_at_axial_shift(h));
        let (a, b) = (
            a.context("invalid rail start")?,
            b.context("invalid rail end")?,
        );
        ensure!(a != b, "degenerate screw rail");
        let initial = motion.origin() + motion.axis() * z + self.groove.radial_direction * r;
        Ok(Expected {
            curve: motion
                .curve(initial)
                .context("cannot construct screw rail")?,
            range: [a.min(b), a.max(b)],
            positive_chart_forward: upper_section,
        })
    }

    fn motion_end_inside(&self, section: [[f64; 2]; 2], h: f64) -> bool {
        let [[r0, z0], [r1, z1]] = section;
        let z = z0 + h;
        let dz = z1 - z0;
        let dr = r1 - r0;
        let mut range = [0.0, 1.0];
        if !clip(&mut range, z - self.axial[0], dz) || !clip(&mut range, self.axial[1] - z, -dz) {
            return false;
        }
        self.halfspaces.iter().all(|plane| {
            clip(
                &mut range,
                plane.slope.mul_add(z, plane.intercept) - r0,
                plane.slope.mul_add(dz, -dr),
            )
        })
    }

    fn expected(&self, index: usize) -> Result<BTreeMap<Owner, Expected>> {
        let points = &self.groove.meridian_mm;
        let section = [points[index], points[index + 1]];
        ensure!(
            !self.motion_end_inside(section, self.travel[0])
                && !self.motion_end_inside(section, self.travel[1]),
            "screw motion caps intersect stock"
        );
        let faces = &self.groove.meridian_face_ids;
        let mut result = BTreeMap::new();
        if index > 0 {
            result.insert(
                Owner::Strip(faces[index - 1]),
                self.rail(section[0], false)?,
            );
        }
        if index + 1 < faces.len() {
            result.insert(Owner::Strip(faces[index + 1]), self.rail(section[1], true)?);
        }
        for (i, band) in self.stock.bands.iter().enumerate() {
            let carrier = ScrewMeridianCarrier {
                start: band.endpoints_mm[0],
                end: band.endpoints_mm[1],
            };
            if let Some(intersection) = intersect_screw_meridian_carrier(
                self.motion(),
                self.groove.radial_direction,
                section,
                carrier,
            ) {
                result.insert(
                    Owner::Stock(i),
                    Expected {
                        curve: intersection.curve,
                        range: intersection.motion_range,
                        positive_chart_forward: {
                            let dr = section[1][0] - section[0][0];
                            let dz = section[1][1] - section[0][1];
                            self.halfspaces[i].slope.mul_add(dz, -dr) < 0.0
                        },
                    },
                );
            }
        }
        Ok(result)
    }

    fn parameter(&self, expected: &Expected, point: Point3) -> Result<f64> {
        let motion = self.motion();
        let delta = point - motion.origin();
        let radial = delta - motion.axis() * delta.dot(&(motion.axis()));
        let radius = radial.norm();
        ensure!(radius > 0.0, "trim vertex lies on screw axis");
        let phase = self.groove.radial_direction;
        let sign = motion.angle_rad().signum();
        let count = f64::from(u32::try_from(motion.spans())?);
        let step = motion.angle_rad().abs() / count;
        let angle_margin = (self.tolerance / radius).min(0.1);
        let mut candidates = Vec::new();
        for index in 0..motion.spans() {
            let i = f64::from(u32::try_from(index)?);
            let start = i * step * sign;
            let (sine, cosine) = start.sin_cos();
            let x = phase * cosine + motion.axis().cross(&(phase)) * sine;
            let angle = motion
                .axis()
                .dot(&(x.cross(&(radial))))
                .atan2(x.dot(&(radial)))
                * sign;
            if angle < -angle_margin || angle > step + angle_margin {
                continue;
            }
            let progress = step
                .mul_add(i, angle.clamp(0.0, step))
                .min(motion.angle_rad().abs());
            let t = motion
                .parameter_at_azimuth(progress)
                .context("cannot register trim azimuth")?
                .clamp(expected.range[0], expected.range[1]);
            let fit = expected.curve.evaluate(t).distance(point);
            if fit <= self.tolerance {
                candidates.push((t, fit));
            }
        }
        candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
        candidates.dedup_by(|a, b| (a.0 - b.0).abs() <= 64.0 * f64::EPSILON);
        // Small approximation error near a rational knot can yield nearby
        // proposals from both adjacent spans. Choose the closest geometric
        // proposal, but refuse another remote turn with comparable evidence.
        let best = candidates
            .iter()
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .context("trim vertex not on predicted boundary curve")?;
        ensure!(
            candidates
                .iter()
                .all(|p| (p.0 - best.0).abs() * motion.angle_rad().abs() <= 2.0 * angle_margin),
            "trim vertex is ambiguous between screw turns"
        );
        Ok(best.0)
    }
}

fn chain<'a>(edges: &[&'a OrientedEdgeUse]) -> Result<Vec<&'a OrientedEdgeUse>> {
    let mut starts = BTreeMap::new();
    let mut ends = BTreeSet::new();
    for &edge in edges {
        ensure!(
            starts.insert(edge.start_vertex, edge).is_none() && ends.insert(edge.end_vertex),
            "trim chain branches or retraces a vertex"
        );
    }
    let starts_of_chain = starts
        .keys()
        .filter(|id| !ends.contains(id))
        .copied()
        .collect::<Vec<_>>();
    let [first] = starts_of_chain.as_slice() else {
        anyhow::bail!("trim chain is not one open path");
    };
    let mut cursor = *first;
    let mut result = Vec::new();
    while let Some(edge) = starts.remove(&cursor) {
        result.push(edge);
        cursor = edge.end_vertex;
    }
    ensure!(starts.is_empty(), "disconnected trim boundary pieces");
    Ok(result)
}

#[expect(
    clippy::float_cmp,
    reason = "Reject exactly ambiguous endpoint assignment; physical fit is separately bounded."
)]
fn prove_chain(
    chart: &Chart<'_>,
    expected: &Expected,
    edges: &[&OrientedEdgeUse],
    chart_forward: bool,
    wire_forward: bool,
    curve_geometry: &impl Fn(u64) -> CurveSupport,
) -> Result<f64> {
    let mut edges = chain(edges)?;
    let first = Point3::from(edges.first().context("empty trim chain")?.start_mm);
    let last = Point3::from(edges.last().context("empty trim chain")?.end_mm);
    let [lo, hi] = expected.range;
    let start = expected.curve.evaluate(lo);
    let end = expected.curve.evaluate(hi);
    let direct = first.distance(start).max(last.distance(end));
    let opposite = first.distance(end).max(last.distance(start));
    let forward = direct < opposite;
    ensure!(
        direct.min(opposite) <= chart.tolerance && direct != opposite,
        "trim chain misses predicted endpoints"
    );
    ensure!(
        (forward == wire_forward) == (expected.positive_chart_forward == chart_forward),
        "authored screw trim traverses the wrong side of its oriented carrier"
    );
    if !forward {
        edges.reverse();
    }
    let mut current = lo;
    let mut max_fit = direct.min(opposite);
    for (i, edge) in edges.iter().enumerate() {
        let point = Point3::from(if forward { edge.end_mm } else { edge.start_mm });
        let next = if i + 1 == edges.len() {
            hi
        } else {
            chart
                .parameter(expected, point)
                .with_context(|| format!("source trim edge #{} end", edge.edge_id))?
        };
        ensure!(
            next > current,
            "trim pieces omit or overlap a predicted interval"
        );
        // The exporter marks some simple multi-turn rails self-intersecting.
        // Ordinary recognizers correctly distrust that flag. Here the
        // independent complete ordered-locus proof establishes simplicity.
        let CurveSupport::BSpline(spline) = curve_geometry(edge.curve_id) else {
            anyhow::bail!(
                "source screw trim edge #{} has no supported spline geometry",
                edge.edge_id
            );
        };
        let spline = &spline;
        let child = spline
            .rational_curve()
            .context("invalid authored screw trim spline")?;
        let domain = crate::boundary_proof::bspline_domain(spline)
            .context("invalid authored screw trim domain")?;
        let child_forward = forward == edge.parameter_forward;
        let authored_start = child.evaluate(if child_forward { domain.0 } else { domain.1 });
        let authored_end = child.evaluate(if child_forward { domain.1 } else { domain.0 });
        let actual_start = Point3::from(if forward { edge.start_mm } else { edge.end_mm });
        let endpoint_fit = authored_start
            .distance(actual_start)
            .max(authored_end.distance(point));
        let budget = chart.tolerance - endpoint_fit;
        ensure!(budget > 0.0, "source screw edge endpoint exceeds tolerance");
        let fit = certified_rational_curve_restriction(
            &expected.curve,
            [current, next],
            spline,
            child_forward,
            budget,
            Some(chart.motion().axis().into()),
        )
        .with_context(|| {
            format!(
                "source trim edge #{} has no full-domain rational correspondence on motion [{current:.17}, {next:.17}], budget {budget:.9} mm",
                edge.edge_id
            )
        })?;
        max_fit = max_fit.max(fit + endpoint_fit);
        current = next;
    }
    Ok(max_fit)
}

fn face_groups<'a>(
    face: &'a ReducedFace,
    owners: &BTreeMap<u64, Vec<u64>>,
    face_owner: &BTreeMap<u64, Owner>,
) -> Result<BTreeMap<Owner, Vec<&'a OrientedEdgeUse>>> {
    let [wire] = face.loops.as_slice() else {
        anyhow::bail!("screw strip has multiple trim loops");
    };
    // A lone FACE_BOUND is also valid STEP: FACE_OUTER_BOUND is an
    // optional explicit designation. The convex predicted chart, complete
    // ordered boundary coverage and material orientation below determine
    // the outer loop independently of that designation.
    ensure!(!wire.edges.is_empty(), "screw strip lacks a finite trim");
    let mut groups = BTreeMap::<Owner, Vec<_>>::new();
    for (edge, next) in wire.edges.iter().zip(wire.edges.iter().cycle().skip(1)) {
        ensure!(
            edge.end_vertex == next.start_vertex,
            "screw face trim loop disconnected"
        );
        let attached = owners
            .get(&edge.edge_id)
            .context("missing screw trim incidence")?;
        ensure!(
            attached.len() == 2 && attached.contains(&face.id),
            "nonmanifold screw trim"
        );
        let other = attached
            .iter()
            .find(|&&id| id != face.id)
            .context("self-adjacent screw strip")?;
        let owner = *face_owner
            .get(other)
            .context("screw strip borders unwitnessed carrier")?;
        groups.entry(owner).or_default().push(edge);
    }
    Ok(groups)
}

/// Re-read each authored surface and certify its full net against this
/// specific proposed meridian and motion, including chart handedness.
#[expect(
    clippy::float_cmp,
    reason = "The direct and reversed chart hypotheses require an unambiguous lower residual."
)]
fn source_chart_orientation(
    solid: &ReducedSolid,
    groove: &RationalScrewGroove,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Result<(Vec<bool>, f64)> {
    let motion = groove.motion;
    let points = &groove.meridian_mm;
    let area = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| a[1].mul_add(-b[0], a[0] * b[1]))
        .sum::<f64>();
    ensure!(
        area.is_finite() && area.abs() > KERNEL_EPSILON * KERNEL_EPSILON,
        "degenerate screw section orientation"
    );
    let cutter_inside_positive = (area > 0.0) == (motion.angle_rad() > 0.0);
    let mut orientations = Vec::new();
    let mut bound = 0.0_f64;
    let tolerance = solid.recovery_tolerance_mm();
    for (segment, &id) in groove.meridian_face_ids.iter().enumerate() {
        let face = solid.face(id).context("missing authored screw strip")?;
        let surface =
            brep::face_surface(id, entities, index).context("missing authored screw carrier")?;
        let chart = crate::surface_recovery::analyze_rational_screw_strip(
            surface, entities, index, tolerance, space,
        )
        .context("authored screw carrier no longer certifies")?;
        let aligned = aligned_strip(motion, chart, tolerance)
            .context("authored strip cannot be aligned to proposed motion")?;
        let predicted = [points[segment], points[segment + 1]]
            .map(|[r, z]| motion.origin() + motion.axis() * z + groove.radial_direction * r);
        let direct = predicted[0]
            .distance(aligned.section[0])
            .max(predicted[1].distance(aligned.section[1]));
        let reverse = predicted[0]
            .distance(aligned.section[1])
            .max(predicted[1].distance(aligned.section[0]));
        ensure!(
            direct != reverse && direct.min(reverse) + aligned.residual <= tolerance,
            "authored strip section does not match the proposed meridian"
        );
        bound = bound.max(direct.min(reverse) + aligned.residual);
        // Two complemented flags cancel. The chart orientation is the parity
        // of the four independent coordinate and material-side reversals.
        let forward = [
            chart.sweep_along_u,
            aligned.reversed_motion,
            reverse < direct,
            face.surface_forward,
        ]
        .into_iter()
        .fold(false, |parity, reversed| parity ^ reversed);
        ensure!(
            forward == cutter_inside_positive,
            "authored screw face #{id} has incorrect material orientation"
        );
        orientations.push(forward);
    }
    Ok((orientations, bound))
}

#[expect(
    clippy::too_many_lines,
    reason = "Complete local trim ownership and material-side proof share one error budget."
)]
pub(super) fn certify_geometry(
    solid: &ReducedSolid,
    groove: &RationalScrewGroove,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Result<CertifiedScrewBoundary> {
    ensure!(
        solid.solid_id() == groove.solid_id,
        "screw trim body mismatch"
    );
    ensure!(
        groove.meridian_face_ids.len() + 1 == groove.meridian_mm.len(),
        "screw meridian face correspondence incomplete"
    );
    let stock = groove.stock.as_ref().context("missing stock envelope")?;
    let (orientations, surface_error) =
        source_chart_orientation(solid, groove, entities, index, space)?;
    let chart_error = surface_error.max(groove.max_chart_residual_mm) + stock.max_residual_mm;
    let budget = solid.recovery_tolerance_mm() - chart_error;
    ensure!(budget > 0.0, "screw carrier error exhausted source budget");
    let chart = Chart::new(groove, budget)?;
    let mut owners = BTreeMap::<u64, Vec<u64>>::new();
    for face in solid.faces() {
        for edge in face.loop_edges() {
            owners.entry(edge.edge_id).or_default().push(face.id);
        }
    }
    let mut face_owner = BTreeMap::<u64, Owner>::new();
    for &face in &groove.strip_face_ids {
        face_owner.insert(face, Owner::Strip(face));
    }
    for (index, band) in stock.bands.iter().enumerate() {
        for &face in &band.face_ids {
            ensure!(
                face_owner.insert(face, Owner::Stock(index)).is_none(),
                "overlapping carrier families"
            );
        }
    }
    let curve_geometry = |id| brep::curve_geometry_for_incidence_proof(id, entities, index, space);
    let mut edges = BTreeSet::new();
    let mut max_fit = 0.0_f64;
    let mut strips = Vec::new();
    let mut chains = BTreeMap::<Vec<u64>, CertifiedScrewChain>::new();
    for (i, &id) in groove.meridian_face_ids.iter().enumerate() {
        let face = solid.face(id).context("source screw face missing")?;
        let initial = |[r, z]: [f64; 2]| {
            groove.motion.origin() + groove.motion.axis() * z + groove.radial_direction * r
        };
        let rows = [
            groove
                .motion
                .curve(initial(groove.meridian_mm[i]))
                .context("cannot construct first screw carrier row")?,
            groove
                .motion
                .curve(initial(groove.meridian_mm[i + 1]))
                .context("cannot construct second screw carrier row")?,
        ];
        strips.push(CertifiedScrewStrip {
            face_id: id,
            rows,
            forward: orientations[i],
            residual_mm: surface_error.max(groove.max_chart_residual_mm),
        });
        let mut expected = chart
            .expected(i)
            .with_context(|| format!("source screw face #{id} predicted trim"))?;
        let groups = face_groups(face, &owners, &face_owner)?;
        for (owner, chain) in groups {
            let predicted = expected.remove(&owner).with_context(|| {
                format!("source screw face #{id} has unexpected trim on {owner:?}")
            })?;
            let fit = prove_chain(
                &chart,
                &predicted,
                &chain,
                orientations[i],
                face.loops[0].orientation,
                &curve_geometry,
            )
            .with_context(|| format!("source screw face #{id} trim on {owner:?}"))?;
            max_fit = max_fit.max(fit);
            let ordered = self::chain(&chain)?;
            let first = Point3::from(ordered.first().context("missing trim start")?.start_mm);
            let last = Point3::from(ordered.last().context("missing trim end")?.end_mm);
            let start = predicted.curve.evaluate(predicted.range[0]);
            let end = predicted.curve.evaluate(predicted.range[1]);
            let direct = first.distance(start).max(last.distance(end));
            let reverse = first.distance(end).max(last.distance(start));
            let endpoints_mm = if direct < reverse {
                [first.into(), last.into()]
            } else {
                [last.into(), first.into()]
            };
            let mut ids = chain.iter().map(|edge| edge.edge_id).collect::<Vec<_>>();
            ids.sort_unstable();
            edges.extend(ids.iter().copied());
            // A strip/strip rail is certified on both incident faces.
            // Their shared source edge set is the exact identity of the
            // witness; do not emit duplicate physical boundary chains.
            chains
                .entry(ids.clone())
                .and_modify(|previous| {
                    previous.residual_mm = previous.residual_mm.max(chart_error + fit);
                })
                .or_insert(CertifiedScrewChain {
                    edge_ids: ids,
                    curve: predicted.curve,
                    range: predicted.range,
                    endpoints_mm,
                    residual_mm: chart_error + fit,
                });
        }
        ensure!(
            expected.is_empty(),
            "source screw face #{id} lacks predicted trim coverage: {:?}",
            expected.keys()
        );
    }
    Ok(CertifiedScrewBoundary {
        certificate: ScrewGrooveTrimCertificate {
            face_ids: groove.strip_face_ids.clone(),
            edge_ids: edges.into_iter().collect(),
            max_residual_mm: chart_error + max_fit,
        },
        strips,
        chains: chains.into_values().collect(),
    })
}
