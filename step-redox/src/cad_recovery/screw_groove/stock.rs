//! Recover the local rotational stock occupied by the groove cutter.
//! Only observed circular interfaces may delimit a restored carrier band.
//! The envelope is deliberately not a reconstruction of the internal bore
//! or of any other feature of the source solid.

use super::RationalScrewGroove;
use crate::{
    brep::{CircleSupport, CurveSupport, OrientedEdgeUse, SurfaceSupport},
    cad_ir::{Axis3, BooleanOp, CadModel, CadNode, NodeId, Profile2d, ProofStatus, Provenance},
    cad_recovery::{
        ConstructiveStep, compose_constructive_sequence_model, solid::local_frame_transform,
    },
    circular_edges::{circle_edge_sweep, normalize_circular_edge},
    reduced_brep::{ReducedFace, ReducedSolid},
};
use anyhow::{Context, Result, ensure};
use monstertruck_geometry::{
    analytic_curve_incidence::{CircularArcFrame, certify_circular_arc_coverage},
    prelude::*,
    rational_screw::RationalScrewMotion,
};
use std::collections::{BTreeSet, HashMap};

/// A witnessed, outward-facing cylindrical or conical stock band.
#[derive(Debug, Clone)]
pub struct ScrewStockBand {
    /// Start and end meridian points [radius, axial station].
    pub endpoints_mm: [[f64; 2]; 2],
    pub face_ids: Vec<u64>,
    pub lower_interface_edges: Vec<u64>,
    pub upper_interface_edges: Vec<u64>,
}

/// Local outer stock envelope, without a claim about internal material.
#[derive(Debug, Clone)]
pub struct ScrewStockEnvelope {
    pub bands: Vec<ScrewStockBand>,
    pub max_residual_mm: f64,
}

#[derive(Clone, Copy)]
struct Carrier {
    slope: f64,
    intercept: f64,
    /// Reference circle center relative to the screw origin, and carrier
    /// axis directed along the screw axis. Retain the spatial misalignment
    /// so the eventual finite band can charge it against the proof budget.
    local_origin: Vector3,
    axis: Vector3,
}

impl Carrier {
    fn new(face: &ReducedFace, motion: RationalScrewMotion, tolerance: f64) -> Option<Self> {
        if !face.surface_forward {
            return None;
        }
        let (origin, axis, radius, slope) = match face.surface {
            SurfaceSupport::Cylinder(c) => (c.axis_origin_mm, c.axis, c.radius_mm, 0.0),
            SurfaceSupport::Cone(c) => (
                c.reference_origin_mm,
                c.axis,
                c.reference_radius_mm,
                c.semi_angle_rad.tan(),
            ),
            _ => return None,
        };
        let axis = Vector3::from(axis).normalize();
        let local = Point3::from(origin) - motion.origin();
        if axis.cross(&(motion.axis())).norm()
            > monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.angular
            || local.cross(&(motion.axis())).norm() > tolerance
            || !radius.is_finite()
            || radius < 0.0
            || !slope.is_finite()
        {
            return None;
        }
        let sign = axis.dot(&(motion.axis())).signum();
        let slope = slope * sign;
        let intercept = slope.mul_add(-local.dot(&(motion.axis())), radius);
        intercept.is_finite().then_some(Self {
            slope,
            intercept,
            local_origin: local,
            axis: axis * sign,
        })
    }

    const fn radius(self, z: f64) -> f64 { self.slope.mul_add(z, self.intercept) }

    /// Full angular and axial carrier correspondence, not a vertex sample.
    /// At each station, pair circles by a rigid rotation of their radial
    /// frames. Center and radius differences are affine in station and
    /// their norms convex, so both meridian endpoints bound the whole band.
    fn finite_band_bound(self, endpoints: [[f64; 2]; 2], axis: Vector3) -> Option<f64> {
        let reference_z = self.local_origin.dot(&(axis));
        let angular = self.axis.cross(&(axis)).norm() * std::f64::consts::SQRT_2;
        endpoints
            .into_iter()
            .try_fold(0.0_f64, |bound, [radius, z]| {
                let actual_radius = self.radius(z);
                if actual_radius <= 0.0 || radius <= 0.0 {
                    return None;
                }
                let center_delta = self.local_origin + self.axis * (z - reference_z) - axis * z;
                let fit = actual_radius.mul_add(
                    angular,
                    center_delta.norm() + (actual_radius - radius).abs(),
                );
                fit.is_finite().then_some(bound.max(fit))
            })
    }

    fn same(self, other: Self, tolerance: f64) -> bool {
        (self.slope - other.slope).abs()
            <= monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.angular
            && (self.intercept - other.intercept).abs() <= tolerance
    }
}

fn meridian(point: [f64; 3], motion: RationalScrewMotion) -> [f64; 2] {
    let local = Point3::from(point) - motion.origin();
    [
        local.cross(&(motion.axis())).norm(),
        local.dot(&(motion.axis())),
    ]
}

#[derive(Clone, Copy)]
struct FaceExtent<'a> {
    face: &'a ReducedFace,
    carrier: Carrier,
    interval: [f64; 2],
    residual: f64,
}

impl<'a> FaceExtent<'a> {
    fn new(face: &'a ReducedFace, motion: RationalScrewMotion, tolerance: f64) -> Option<Self> {
        let carrier = Carrier::new(face, motion, tolerance)?;
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        let mut residual = 0.0_f64;
        for edge in face.loop_edges() {
            for point in [edge.start_mm, edge.end_mm] {
                let [r, z] = meridian(point, motion);
                if !r.is_finite() || !z.is_finite() {
                    return None;
                }
                low = low.min(z);
                high = high.max(z);
                residual = residual.max((r - carrier.radius(z)).abs());
            }
        }
        // Fine angular partitions can have arbitrarily small axial extent. The
        // complete band is delimited below by its witnessed rim curves, not
        // by a minimum size imposed on each of its individual cells.
        (low.is_finite() && high.is_finite() && high >= low && residual <= tolerance).then_some(
            Self {
                face,
                carrier,
                interval: [low, high],
                residual,
            },
        )
    }

    fn overlaps(self, other: Self, tolerance: f64) -> bool {
        self.interval[0] <= other.interval[1] + tolerance
            && other.interval[0] <= self.interval[1] + tolerance
    }
}

/// Recover the actual bounded circle regardless of its STEP curve spelling.
/// The independently known coaxial carrier fixes the candidate station and
/// radius of a spline rim; a complete rational incidence and traversal proof
/// is required before accepting that representation.
fn rim_geometry(
    edge: &OrientedEdgeUse,
    carrier: Carrier,
    motion: RationalScrewMotion,
    tolerance: f64,
) -> Option<([f64; 2], f64)> {
    let (circle, curve_fit) = match &edge.support {
        CurveSupport::Circle(circle) => (*circle, 0.0),
        CurveSupport::BSpline(spline) => {
            let z = f64::midpoint(
                meridian(edge.start_mm, motion)[1],
                meridian(edge.end_mm, motion)[1],
            );
            let radius = carrier.radius(z);
            let center = motion.origin() + motion.axis() * z;
            let start = Point3::from(edge.start_mm);
            let radial = start - center;
            let radial = radial - motion.axis() * radial.dot(&(motion.axis()));
            let frame = CircularArcFrame::new(center, motion.axis(), radius, start, tolerance)?;
            let curve = spline.rational_curve()?;
            let coverage = certify_circular_arc_coverage(&curve, frame)?;
            let circle = CircleSupport {
                center_mm: center.into(),
                normal: motion.axis().into(),
                x_direction: radial.normalize().into(),
                radius_mm: radius,
            };
            let normalized = normalize_circular_edge(edge, Some(circle), tolerance)?;
            let CurveSupport::Circle(circle) = normalized.support else {
                return None;
            };
            circle_edge_sweep(&normalized, circle, tolerance)?;
            (circle, coverage.max_deviation_mm)
        }
        _ => return None,
    };
    let normal = Vector3::from(circle.normal);
    let center = Point3::from(circle.center_mm) - motion.origin();
    let z = center.dot(&(motion.axis()));
    let point = [circle.radius_mm, z];
    let fit = (circle.radius_mm * normal.cross(&(motion.axis())).norm()).mul_add(
        std::f64::consts::SQRT_2,
        center.cross(&(motion.axis())).norm() + (circle.radius_mm - carrier.radius(z)).abs(),
    ) + curve_fit;
    if !z.is_finite()
        || !circle.radius_mm.is_finite()
        || circle.radius_mm <= tolerance
        || normal.cross(&(motion.axis())).norm()
            > monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.angular
        || !fit.is_finite()
        || fit > tolerance
    {
        return None;
    }
    let mut residual = fit;
    for endpoint in [edge.start_mm, edge.end_mm] {
        let p = meridian(endpoint, motion);
        let error = (p[0] - point[0]).hypot(p[1] - point[1]);
        if !error.is_finite() || error > tolerance {
            return None;
        }
        residual = residual.max(error);
    }
    Some((point, residual))
}

#[derive(Clone)]
struct Rim {
    point: [f64; 2],
    edges: BTreeSet<u64>,
}

fn recover_band(
    group: &[FaceExtent<'_>],
    owners: &HashMap<u64, Vec<u64>>,
    excluded: &BTreeSet<u64>,
    motion: RationalScrewMotion,
    tolerance: f64,
) -> Option<(ScrewStockBand, f64)> {
    let carrier = group.first()?.carrier;
    let ids = group
        .iter()
        .map(|item| item.face.id)
        .collect::<BTreeSet<_>>();
    let mut rims = Vec::<Rim>::new();
    let mut residual = 0.0_f64;
    let mut intervals = group.iter().map(|item| item.interval).collect::<Vec<_>>();
    intervals.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let low = intervals[0][0];
    let mut high = intervals[0][1];
    for interval in &intervals[1..] {
        if interval[0] > high + tolerance {
            return None;
        }
        high = high.max(interval[1]);
    }
    for item in group {
        residual = residual.max(item.residual);
        for edge in item.face.loop_edges() {
            let adjacent = owners.get(&edge.edge_id)?;
            if adjacent.len() != 2 {
                return None;
            }
            // Same-carrier partitions and screw-cut boundaries are not
            // original axial interfaces.
            if adjacent
                .iter()
                .all(|id| ids.contains(id) || excluded.contains(id))
            {
                continue;
            }
            let (point, fit) = rim_geometry(edge, carrier, motion, tolerance)?;
            residual = residual.max(fit);
            if let Some(rim) = rims
                .iter_mut()
                .find(|rim| (rim.point[0] - point[0]).hypot(rim.point[1] - point[1]) <= tolerance)
            {
                residual = residual.max((rim.point[0] - point[0]).hypot(rim.point[1] - point[1]));
                rim.edges.insert(edge.edge_id);
            } else {
                rims.push(Rim {
                    point,
                    edges: BTreeSet::from([edge.edge_id]),
                });
            }
        }
    }
    rims.sort_by(|a, b| a.point[1].total_cmp(&b.point[1]));
    let [lower, upper] = rims.as_slice() else {
        return None;
    };
    // Two actual circles, not the extrema of the remaining trimmed
    // vertex cloud, establish the axial extent of the uncut band.
    if upper.point[1] - lower.point[1] <= tolerance
        || (low - lower.point[1]).abs() > tolerance
        || (high - upper.point[1]).abs() > tolerance
    {
        return None;
    }
    let endpoints = [lower.point, upper.point];
    for item in group {
        residual = residual.max(item.carrier.finite_band_bound(endpoints, motion.axis())?);
    }
    if residual > tolerance {
        return None;
    }
    Some((
        ScrewStockBand {
            endpoints_mm: endpoints,
            face_ids: ids.into_iter().collect(),
            lower_interface_edges: lower.edges.iter().copied().collect(),
            upper_interface_edges: upper.edges.iter().copied().collect(),
        },
        residual,
    ))
}

pub(super) fn recover(
    solid: &ReducedSolid,
    groove: &RationalScrewGroove,
) -> Option<ScrewStockEnvelope> {
    let tolerance = solid.recovery_tolerance_mm();
    let excluded = groove
        .strip_face_ids
        .iter()
        .copied()
        .collect::<BTreeSet<_>>();
    let mut owners = HashMap::<u64, Vec<u64>>::new();
    for face in solid.faces() {
        for edge in face.loop_edges() {
            owners.entry(edge.edge_id).or_default().push(face.id);
        }
    }
    let incident = owners
        .values()
        .filter(|uses| uses.iter().any(|id| excluded.contains(id)))
        .flatten()
        .filter(|id| !excluded.contains(id))
        .copied()
        .collect::<BTreeSet<_>>();
    let extents = solid
        .faces()
        .filter(|face| !excluded.contains(&face.id))
        .filter_map(|face| FaceExtent::new(face, groove.motion, tolerance))
        .collect::<Vec<_>>();
    // Every groove-adjacent stock face must have a supported carrier;
    // a planar/curved termination not yet represented here is not silently discarded.
    if incident
        .iter()
        .any(|id| !extents.iter().any(|item| item.face.id == *id))
    {
        return None;
    }
    let mut used = BTreeSet::new();
    let mut bands = Vec::new();
    let mut residual = 0.0_f64;
    for seed in &extents {
        if !incident.contains(&seed.face.id) || !used.insert(seed.face.id) {
            continue;
        }
        let mut group = vec![*seed];
        let mut cursor = 0;
        while cursor < group.len() {
            let current = group[cursor];
            cursor += 1;
            for item in &extents {
                if seed.carrier.same(item.carrier, tolerance)
                    && current.overlaps(*item, tolerance)
                    && used.insert(item.face.id)
                {
                    group.push(*item);
                }
            }
        }
        let (band, fit) = recover_band(&group, &owners, &excluded, groove.motion, tolerance)?;
        residual = residual.max(fit);
        bands.push(band);
    }
    bands.sort_by(|a, b| a.endpoints_mm[0][1].total_cmp(&b.endpoints_mm[0][1]));
    if bands.is_empty() || residual > tolerance {
        return None;
    }
    for pair in bands.windows(2) {
        let a = pair[0].endpoints_mm[1];
        let b = pair[1].endpoints_mm[0];
        // Real shared circular boundary edges, not just touching projected
        // meridian points, establish the connection between consecutive bands.
        let fit = (a[0] - b[0]).hypot(a[1] - b[1]);
        if fit > tolerance
            || !pair[0]
                .upper_interface_edges
                .iter()
                .any(|edge| pair[1].lower_interface_edges.contains(edge))
        {
            return None;
        }
        residual = residual.max(fit);
    }
    Some(ScrewStockEnvelope {
        bands,
        max_residual_mm: residual,
    })
}

impl RationalScrewGroove {
    /// Build the outer clipping envelope. Axis closure is synthetic and
    /// does not describe the source solid's bore or other internal material.
    ///
    /// # Errors
    /// A groove without witnessed complete stock interfaces cannot be clipped.
    pub fn stock_model(&self) -> Result<(CadModel, NodeId)> {
        let stock = self
            .stock
            .as_ref()
            .context("missing screw stock envelope")?;
        let first = stock
            .bands
            .first()
            .context("empty screw stock envelope")?
            .endpoints_mm[0];
        let last = stock
            .bands
            .last()
            .context("empty screw stock envelope")?
            .endpoints_mm[1];
        let mut points = vec![[0.0, first[1]], first];
        points.extend(stock.bands.iter().map(|band| band.endpoints_mm[1]));
        points.push([0.0, last[1]]);
        let mut model = CadModel::new();
        let body = model.add_node(CadNode::Revolve {
            profile: Profile2d::polygon(points)?,
            axis: Axis3 {
                origin_mm: [0.0; 3],
                direction: [0.0, 1.0, 0.0],
            },
            angle_rad: std::f64::consts::TAU,
        });
        let radial = self.radial_direction;
        let axis = self.motion.axis();
        let root = model.add_node(CadNode::Transform {
            transform: local_frame_transform(
                self.motion.origin().into(),
                radial.into(),
                axis.into(),
                radial.cross(&(axis)).into(),
            ),
            child: body,
        });
        let mut source_entity_ids = vec![self.solid_id];
        source_entity_ids.extend(
            stock
                .bands
                .iter()
                .flat_map(|band| band.face_ids.iter().copied()),
        );
        source_entity_ids.sort_unstable();
        source_entity_ids.dedup();
        model.set_provenance(
            root,
            Provenance {
                source_entity_ids,
                proof: ProofStatus::HeuristicCandidate,
                max_residual_mm: None,
            },
        )?;
        model.add_root(root)?;
        model.validate()?;
        Ok((model, root))
    }

    /// Intersect the screw cutter with the witnessed stock envelope.
    /// This is a local feature-volume candidate, not an admitted full body.
    /// A separate proof must check that the source has no other material
    /// or cavities intersecting this volume.
    ///
    /// # Errors
    /// Missing stock evidence or invalid clearance cannot form a clipped tool.
    pub fn clipped_tool_model(&self, radial_clearance_mm: f64) -> Result<(CadModel, NodeId)> {
        let stock = self
            .stock
            .as_ref()
            .context("missing screw stock envelope")?;
        ensure!(
            stock
                .bands
                .iter()
                .flat_map(|band| band.endpoints_mm)
                .all(|point| { point[0] <= self.mouth_radius_mm + radial_clearance_mm }),
            "screw tool closure does not cover the stock envelope"
        );
        let (tool, tool_root) = self.tool_model(radial_clearance_mm)?;
        let (stock_model, stock_root) = self.stock_model()?;
        compose_constructive_sequence_model(&[
            ConstructiveStep {
                model: &tool,
                root: tool_root,
                operation: None,
            },
            ConstructiveStep {
                model: &stock_model,
                root: stock_root,
                operation: Some(BooleanOp::Intersection),
            },
        ])
    }
}
