//! Recognize the analytic Boolean of a full coaxial rotational envelope
//! and a finite rational screw sweep directly from their editable profiles.
//! No STEP-specific metadata or source topology participates in evaluation.

use super::{
    BooleanOp, CadModel, CadNode, Matrix4, NodeId, Point3, Profile2d, Solid, Vector3, rigid_matrix,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use monstertruck_geometry::{prelude::*, rational_screw::RationalScrewMotion};
use monstertruck_modeling::builder::{
    ScrewStockError, ScrewStockPartition, rational_screw_stock_boolean,
    rational_screw_stock_cut_host,
};

const ANGULAR: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.source_cad_frame_orthogonality;

fn rigid(matrix: Matrix4) -> Option<Matrix4> {
    let values = matrix.as_slice();
    if values.iter().any(|v| !v.is_finite())
        || [matrix[(3, 0)], matrix[(3, 1)], matrix[(3, 2)]]
            .iter()
            .any(|x| x.abs() > ANGULAR)
        || (matrix[(3, 3)] - 1.0).abs() > ANGULAR
    {
        return None;
    }
    let [x, y, z] = [0, 1, 2].map(|column| matrix.fixed_view::<3, 1>(0, column).into_owned());
    if [x, y, z].iter().any(|v| (v.norm() - 1.0).abs() > ANGULAR)
        || x.dot(&(y)).abs() > ANGULAR
        || x.dot(&(z)).abs() > ANGULAR
        || y.dot(&(z)).abs() > ANGULAR
        || (x.cross(&(y)) - z).norm() > ANGULAR
    {
        return None;
    }
    Some(matrix)
}

fn placed_leaf(model: &CadModel, mut id: NodeId) -> Option<(&CadNode, Matrix4)> {
    let mut transform = Matrix4::identity();
    loop {
        match model.node(id).ok()? {
            CadNode::Transform {
                transform: next,
                child,
            } => {
                transform = rigid(transform * rigid_matrix(next))?;
                id = *child;
            }
            leaf => return Some((leaf, transform)),
        }
    }
}

fn polygon(profile: &Profile2d, placement: Matrix4) -> Option<Vec<Point3>> {
    Some(
        profile
            .single_polygon_points()?
            .into_iter()
            .map(|[x, y]| placement.transform_point(&(Point3::new(x, y, 0.0))))
            .collect(),
    )
}

/// Meridional coordinates in the same oriented radial half-plane. The
/// direction of the stock profile is independent of the cutter phase.
fn meridian(points: &[Point3], motion: RationalScrewMotion) -> Option<(Vector3, Vec<[f64; 2]>)> {
    let axis = motion.axis();
    let radial = |p: Point3| {
        let v = p - motion.origin();
        v - axis * v.dot(&(axis))
    };
    let direction = points
        .iter()
        .copied()
        .map(radial)
        .max_by(|a, b| a.norm_squared().total_cmp(&b.norm_squared()))?;
    if direction.norm() <= KERNEL_EPSILON {
        return None;
    }
    let direction = direction.normalize();
    let result = points
        .iter()
        .copied()
        .map(|p| {
            let local = p - motion.origin();
            let z = local.dot(&(axis));
            let r = local.dot(&(direction));
            let fit = (local - axis * z - direction * r).norm();
            if !r.is_finite()
                || !z.is_finite()
                || !fit.is_finite()
                || r < -KERNEL_EPSILON
                || fit > KERNEL_EPSILON
            {
                return None;
            }
            Some([if r.abs() <= KERNEL_EPSILON { 0.0 } else { r }, z])
        })
        .collect::<Option<Vec<_>>>()?;
    Some((direction, result))
}

fn stock_profile(
    model: &CadModel,
    id: NodeId,
    motion: RationalScrewMotion,
) -> Option<Vec<[f64; 2]>> {
    let (leaf, placement) = placed_leaf(model, id)?;
    let CadNode::Revolve {
        profile,
        axis,
        angle_rad,
    } = leaf
    else {
        return None;
    };
    if (angle_rad.abs() - std::f64::consts::TAU).abs() > ANGULAR {
        return None;
    }
    let origin = placement.transform_point(&(Point3::from(axis.origin_mm)));
    let axis = placement
        .transform_vector(&(Vector3::from(axis.direction)))
        .normalize();
    if axis.cross(&(motion.axis())).norm() > ANGULAR
        || (origin - motion.origin()).cross(&(motion.axis())).norm() > KERNEL_EPSILON
    {
        return None;
    }
    let (_, points) = meridian(&polygon(profile, placement)?, motion)?;
    let n = points.len();
    let axis_vertices = points.iter().filter(|p| p[0] == 0.0).count();
    if axis_vertices != 2 {
        return None;
    }
    let start = (0..n).find(|&i| points[i][0] == 0.0 && points[(i + 1) % n][0] > 0.0)?;
    let first = points[start][1];
    let mut stock = Vec::new();
    let mut i = (start + 1) % n;
    for _ in 0..n {
        if points[i][0] <= 0.0 {
            break;
        }
        stock.push(points[i]);
        i = (i + 1) % n;
    }
    if stock.len() + 2 != n
        || (stock.first()?[1] - first).abs() > KERNEL_EPSILON
        || (stock.last()?[1] - points[i][1]).abs() > KERNEL_EPSILON
    {
        return None;
    }
    if first > points[i][1] {
        stock.reverse();
    }
    Some(stock)
}

fn cutter_profile(
    model: &CadModel,
    id: NodeId,
) -> Option<(RationalScrewMotion, Vector3, Vec<[f64; 2]>)> {
    let (leaf, placement) = placed_leaf(model, id)?;
    let CadNode::Sweep { profile, path } = leaf else {
        return None;
    };
    if path.closed {
        return None;
    }
    let [segment] = path.segments.as_slice() else {
        return None;
    };
    let motion = segment.screw_motion()?;
    let motion = RationalScrewMotion::new(
        placement.transform_point(&(motion.origin())),
        placement.transform_vector(&(motion.axis())),
        motion.angle_rad(),
        motion.axial_travel_mm(),
        motion.spans(),
    )?;
    let profile_placement = rigid(placement * rigid_matrix(&path.initial_transform))?;
    let (radial, points) = meridian(&polygon(profile, profile_placement)?, motion)?;
    Some((motion, radial, points))
}

struct Operands {
    partition: ScrewStockPartition,
    motion: RationalScrewMotion,
    radial: Vector3,
    profile: Vec<[f64; 2]>,
    envelope: Vec<[f64; 2]>,
}

fn operands(model: &CadModel, op: BooleanOp, children: &[NodeId]) -> Option<Operands> {
    let [a, b] = children else {
        return None;
    };
    let partition = match op {
        BooleanOp::Difference => ScrewStockPartition::RemainingStock,
        BooleanOp::Intersection => ScrewStockPartition::RemovedMaterial,
        BooleanOp::Union => return None,
    };
    let (stock, cutter) = match cutter_profile(model, *b) {
        Some(cutter) => (*a, cutter),
        None if op == BooleanOp::Intersection => (*b, cutter_profile(model, *a)?),
        None => return None,
    };
    let (motion, radial, profile) = cutter;
    let envelope = stock_profile(model, stock, motion)?;
    Some(Operands {
        partition,
        motion,
        radial,
        profile,
        envelope,
    })
}

pub(super) fn evaluate(
    model: &CadModel,
    op: BooleanOp,
    children: &[NodeId],
) -> anyhow::Result<Option<Solid>> {
    let Some(Operands {
        partition,
        motion,
        radial,
        profile,
        envelope,
    }) = operands(model, op, children)
    else {
        return Ok(None);
    };
    match rational_screw_stock_boolean(motion, radial, &profile, &envelope, partition) {
        Ok(solid) => Ok(Some(solid)),
        Err(ScrewStockError::UnsupportedDomain) => Ok(None),
        Err(error) => Err(error.into()),
    }
}

pub(super) enum ClippedHost {
    NotApplicable,
    Applied(Solid),
    Unmatched(Solid, ScrewStockError),
}

/// Subtract the explicitly clipped editable cutter from an arbitrary
/// certified host. Return the evaluated host on a refused topology so
/// the caller can consume the one-shot evaluation cache exactly once.
pub(super) fn evaluate_clipped_host(
    model: &CadModel,
    op: BooleanOp,
    children: &[NodeId],
    mut evaluate_host: impl FnMut(NodeId) -> anyhow::Result<Solid>,
) -> anyhow::Result<ClippedHost> {
    let [host, tool] = children else {
        return Ok(ClippedHost::NotApplicable);
    };
    if op != BooleanOp::Difference {
        return Ok(ClippedHost::NotApplicable);
    }
    let CadNode::Boolean {
        op: BooleanOp::Intersection,
        children: clip,
    } = model.node(*tool)?
    else {
        return Ok(ClippedHost::NotApplicable);
    };
    let Some(Operands {
        motion,
        radial,
        profile: cutter,
        envelope: stock,
        ..
    }) = operands(model, BooleanOp::Intersection, clip)
    else {
        return Ok(ClippedHost::NotApplicable);
    };
    let solid = evaluate_host(*host)?;
    match rational_screw_stock_cut_host(&solid, motion, radial, &cutter, &stock) {
        Ok(result) => Ok(ClippedHost::Applied(result)),
        Err(reason @ (ScrewStockError::UnsupportedDomain | ScrewStockError::HostMismatch(_))) => {
            Ok(ClippedHost::Unmatched(solid, reason))
        }
        Err(error) => Err(error.into()),
    }
}
