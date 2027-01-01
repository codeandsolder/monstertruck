//! Same-pass feature tools are signed boundary contributions, not a global
//! ordering of unions and cuts. Only an independently witnessed isolated
//! opposite-polarity pair needs cancellation.

use super::{RecoveredBoundaryFeatureFamily, quarter_turn_transform, source_solid_id};
use crate::{
    cad_ir::{BooleanOp, CadModel, CadNode, Curve2d, Profile2d, RigidTransform},
    cad_kernel::CadKernel,
    cad_recovery::{
        CadFragment, SourceRecovery,
        proposal_extent::{Extent as Bounds, profile_extent as profile_bounds},
    },
    math3::{dot, sub},
    planar_features::FeaturePolarity,
};
use monstertruck_core::tolerance::{DEFAULT_STEP_RECOVERY_TOLERANCES, NATIVE_STEP_RECOVERY_MM};
use monstertruck_planar::curved::{AnalyticEdge, ContainmentTolerance, analytic_contains};
use std::{collections::HashMap, f64::consts::TAU};
use step_p21::ast::EntityInstance;

pub(super) mod host_order;
mod positive_radius_meridian;

const ROUNDING: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm;

// These are literal frame identities, not approximate geometry comparisons.
// Preserve IEEE equality (including signed zero; NaN never matches).
fn exact_scalar(left: f64, right: f64) -> bool {
    left.partial_cmp(&right) == Some(std::cmp::Ordering::Equal)
}

fn exact_array<const N: usize>(left: [f64; N], right: [f64; N]) -> bool {
    left.into_iter().zip(right).all(|(a, b)| exact_scalar(a, b))
}

fn intersection(a: Bounds, b: Bounds) -> Option<Bounds> {
    Bounds::new(
        std::array::from_fn(|i| a.min[i].max(b.min[i])),
        std::array::from_fn(|i| a.max[i].min(b.max[i])),
    )
}

fn separated(a: Bounds, b: Bounds) -> bool {
    (0..3).any(|i| {
        a.max[i] + NATIVE_STEP_RECOVERY_MM < b.min[i] - NATIVE_STEP_RECOVERY_MM
            || b.max[i] + NATIVE_STEP_RECOVERY_MM < a.min[i] - NATIVE_STEP_RECOVERY_MM
    })
}
const fn analytic_edge(curve: &Curve2d) -> Option<AnalyticEdge> {
    match curve {
        Curve2d::Line { start_mm, end_mm } => Some(AnalyticEdge::Line {
            start: *start_mm,
            end: *end_mm,
        }),
        Curve2d::CircleArc {
            center_mm,
            radius_mm,
            start_angle_rad,
            end_angle_rad,
        } => Some(AnalyticEdge::Circle {
            center: *center_mm,
            radius: *radius_mm,
            start_angle: *start_angle_rad,
            end_angle: *end_angle_rad,
        }),
        _ => None,
    }
}

fn profile_contains(profile: &Profile2d, point: [f64; 2]) -> Option<bool> {
    let tolerance = ContainmentTolerance {
        margin: NATIVE_STEP_RECOVERY_MM,
        minimum_length: ROUNDING,
        angular: DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction,
    };
    profile.loops.iter().try_fold(false, |inside, ring| {
        Some(inside ^ analytic_contains(ring.curves.iter().map(analytic_edge), point, tolerance)?)
    })
}

// The recovery constructors supply rigid frames. Do not treat arbitrary
// affine transforms as orthonormal frames or use them to classify occupancy.
fn inverse_point(transform: &RigidTransform, world: [f64; 3]) -> Option<[f64; 3]> {
    let m = &transform.matrix;
    if !exact_array(m[3], [0., 0., 0., 1.]) || m.iter().flatten().any(|v| !v.is_finite()) {
        return None;
    }
    let columns: [[f64; 3]; 3] = std::array::from_fn(|i| [m[0][i], m[1][i], m[2][i]]);
    if (0..3).any(|i| {
        (0..3).any(|j| {
            (dot(columns[i], columns[j]) - (if i == j { 1. } else { 0. })).abs()
                > DEFAULT_STEP_RECOVERY_TOLERANCES.source_identity_transform
        })
    }) {
        return None;
    }
    let origin = [m[0][3], m[1][3], m[2][3]];
    let p = sub(world, origin);
    // Refuse poorly conditioned chart inversions rather than claiming
    // interior material from a large absolute coordinate cancellation.
    let coordinate_scale = world
        .into_iter()
        .chain(origin)
        .chain(p)
        .map(f64::abs)
        .fold(1., f64::max);
    if coordinate_scale * DEFAULT_STEP_RECOVERY_TOLERANCES.source_identity_transform
        >= NATIVE_STEP_RECOVERY_MM * 0.01
    {
        return None;
    }
    Some(columns.map(|axis| dot(axis, p)))
}

enum Tool<'a> {
    Extrude(&'a Profile2d, f64),
    Revolve(&'a Profile2d),
}

impl Tool<'_> {
    fn bounds(&self) -> Option<Bounds> {
        match self {
            Self::Extrude(profile, length) => {
                let base = profile_bounds(profile)?;
                let tip = base.transformed(&RigidTransform::translation_mm([0., 0., *length]))?;
                Some(base.union(tip))
            }
            Self::Revolve(profile) => {
                let meridian = profile_bounds(profile)?;
                let radial = meridian.min[0].abs().max(meridian.max[0].abs());
                Bounds::new(
                    [-radial, meridian.min[1], -radial],
                    [radial, meridian.max[1], radial],
                )
            }
        }
    }

    fn contains(&self, point: [f64; 3]) -> Option<bool> {
        match self {
            Self::Extrude(profile, length) => {
                if point[2] <= NATIVE_STEP_RECOVERY_MM
                    || point[2] >= length - NATIVE_STEP_RECOVERY_MM
                {
                    Some(false)
                } else {
                    profile_contains(profile, [point[0], point[1]])
                }
            }
            Self::Revolve(profile) => {
                profile_contains(profile, [point[0].hypot(point[2]), point[1]])
            }
        }
    }
}

struct Instance<'a> {
    family: usize,
    tool: Tool<'a>,
    placement: &'a RigidTransform,
    repetition: RigidTransform,
    bounds: Bounds,
}

impl<'a> Instance<'a> {
    fn new(
        index: usize,
        family: &'a RecoveredBoundaryFeatureFamily,
        member: &crate::planar_features::BoundaryFeatureInstanceEvidence,
    ) -> Option<Self> {
        let CadNode::Transform {
            transform: placement,
            child,
        } = family.tool.model.node(family.tool.root).ok()?
        else {
            return None;
        };
        let tool = match family.tool.model.node(*child).ok()? {
            CadNode::Extrude {
                profile,
                vector_mm: [0., 0., length],
            } if *length > 0. => Tool::Extrude(profile, *length),
            CadNode::Revolve {
                profile,
                axis,
                angle_rad,
            } if exact_array(axis.origin_mm, [0.; 3])
                && exact_array(axis.direction, [0., 1., 0.])
                && angle_rad.to_bits() == TAU.to_bits() =>
            {
                Tool::Revolve(profile)
            }
            _ => return None,
        };
        let quarter = (family.source_member.normalized_quarter + 4 - member.normalized_quarter) % 4;
        let translation = crate::planar_features::rigid_translation(
            family.source_member.center_mm,
            member.center_mm,
            quarter,
        );
        let repetition = quarter_turn_transform(quarter, translation);
        let bounds = tool
            .bounds()?
            .transformed(placement)?
            .transformed(&repetition)?;
        Some(Self {
            family: index,
            tool,
            placement,
            repetition,
            bounds,
        })
    }

    fn contains(&self, point: [f64; 3]) -> bool {
        inverse_point(&self.repetition, point)
            .and_then(|p| inverse_point(self.placement, p))
            .and_then(|p| self.tool.contains(p))
            == Some(true)
    }

    fn overlaps(&self, other: &Self) -> bool {
        let Some(intersection) = intersection(self.bounds, other.bounds) else {
            return false;
        };
        if (0..3).any(|i| intersection.max[i] - intersection.min[i] <= 2. * NATIVE_STEP_RECOVERY_MM)
        {
            return false;
        }
        // A sample is only a positive witness; absence does not prove
        // disjointness. Each surviving point is analytic and away from trims.
        [0.25, 0.5, 0.75].into_iter().any(|x| {
            [0.25, 0.5, 0.75].into_iter().any(|y| {
                [0.25, 0.5, 0.75].into_iter().any(|z| {
                    let p = std::array::from_fn(|i| {
                        (intersection.max[i] - intersection.min[i])
                            .mul_add([x, y, z][i], intersection.min[i])
                    });
                    self.contains(p) && other.contains(p)
                })
            })
        })
    }
}

#[derive(Clone, Copy)]
pub(super) struct Pair {
    pub(super) additive: usize,
    pub(super) subtractive: usize,
}

pub(super) enum Interaction {
    None,
    Isolated(Pair),
    Unresolved,
}

/// Only singleton opposite-polarity tools are candidates for the first
/// repair. Every other instance must have a proven separate enclosure;
/// unsupported geometry or another interacting instance refuses isolation.
pub(super) fn interaction(families: &[&RecoveredBoundaryFeatureFamily]) -> Interaction {
    if !families
        .iter()
        .any(|f| f.polarity == FeaturePolarity::Additive)
        || !families
            .iter()
            .any(|f| f.polarity == FeaturePolarity::Subtractive)
    {
        return Interaction::None;
    }
    // Do not enumerate cross-products of repeated pattern instances.
    // The correction admits only singleton opposing families. Repeated
    // instances are considered for isolation only after a positive witness.
    let instances = families
        .iter()
        .enumerate()
        .filter_map(|(i, family)| {
            let [member] = family.members.as_slice() else {
                return None;
            };
            Instance::new(i, family, member)
        })
        .collect::<Vec<_>>();
    let mut pair = None;
    for additive in instances
        .iter()
        .filter(|i| families[i.family].polarity == FeaturePolarity::Additive)
    {
        for subtractive in instances
            .iter()
            .filter(|i| families[i.family].polarity == FeaturePolarity::Subtractive)
        {
            if !additive.overlaps(subtractive) {
                continue;
            }
            if pair.is_some()
                || families.iter().enumerate().any(|(i, family)| {
                    i != additive.family
                        && i != subtractive.family
                        && family.members.iter().any(|member| {
                            Instance::new(i, family, member).is_none_or(|other| {
                                !separated(additive.bounds, other.bounds)
                                    || !separated(subtractive.bounds, other.bounds)
                            })
                        })
                })
            {
                return Interaction::Unresolved;
            }
            pair = Some(Pair {
                additive: additive.family,
                subtractive: subtractive.family,
            });
        }
    }
    pair.map_or(Interaction::None, Interaction::Isolated)
}

#[derive(Default)]
pub(super) struct PairQualification {
    pub(super) net: bool,
    pub(super) direct: bool,
}

/// Verify independently materialized, consistently oriented patch-and-cap
/// tools before allowing structural replay to cancel their interior overlap.
/// Each net remainder must evaluate as a nonempty single valid solid.
pub(super) fn qualify_pair<K: CadKernel>(
    kernel: &K,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
    a: &RecoveredBoundaryFeatureFamily,
    s: &RecoveredBoundaryFeatureFamily,
) -> anyhow::Result<PairQualification> {
    if !kernel.supports_step_export() {
        return Ok(PairQualification::default());
    }
    let mut direct = false;
    for family in [a, s] {
        let tool = &family.tool;
        let proven = if let Some(proof) =
            SourceRecovery::from_physical(source_solid_id(&tool.source), entities, index, kernel)
        {
            proof.proves(&tool.model, tool.root, None)?
        } else {
            // The general carrier matcher is ring-torus-only. Only a separate
            // complete positive-radius meridian certificate can admit the
            // explicitly oriented literal spindle tool; ordinary failures of
            // a supported source proof cannot use this alternative.
            let (proven, outside) = positive_radius_meridian::proves(
                kernel,
                entities,
                index,
                tool,
                family.interface_plane,
            )?;
            if family.polarity == FeaturePolarity::Additive {
                direct = outside;
            }
            proven
        };
        if !proven {
            return Ok(PairQualification::default());
        }
    }
    // The host is only known at replay time. Keep the separately qualified
    // net fallback for unknown/existing occupancy, but never embed those
    // nested Boolean results in the certified cheap ordering DAG.
    let net = net_remainders_valid(kernel, &a.tool, &s.tool).unwrap_or(false);
    Ok(PairQualification { net, direct })
}

fn net_remainders_valid<K: CadKernel>(
    kernel: &K,
    a: &CadFragment,
    s: &CadFragment,
) -> anyhow::Result<bool> {
    let mut model = CadModel::new();
    let a_root = super::shifted_fragment_root(a.root, model.append_model(&a.model)?)?;
    let s_root = super::shifted_fragment_root(s.root, model.append_model(&s.model)?)?;
    for (first, second) in [(a_root, s_root), (s_root, a_root)] {
        let root = model.add_node(CadNode::Boolean {
            op: BooleanOp::Difference,
            children: vec![first, second],
        });
        let evaluated = kernel.evaluate(&model, root)?;
        if !kernel.summarize(&evaluated).is_single_solid() {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests;
