//! Strict source-plane/host occupancy witness for a cheap local precedence.
//! No AABB padding, midpoint sampling, or global polarity reordering.
use super::{Pair, RecoveredBoundaryFeatureFamily, exact_array, exact_scalar};
use crate::{
    brep::{SurfaceSupport, face_sense, face_surface, surface_support},
    cad_ir::{BooleanOp, CadModel, CadNode, NodeId, Primitive},
    planar_features::{BoundaryFeatureFamilyEvidence, FeaturePolarity},
    profile_curves::RecoveredProfileCurve,
    solid_revolutions::RecoveredSolidRevolution,
};
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use monstertruck_io::step::load::units::SourceLengthUnits;
use std::collections::HashMap;
use std::f64::consts::FRAC_PI_2;
use step_p21::graph::{EntityRecords, indexed_entity, simple_record};

const EPS: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(in crate::complete_ir) struct InterfacePlane {
    axis: usize,
    station: f64,
    outward: f64,
}

impl InterfacePlane {
    /// Capture the very literal plane used to close this additive feature.
    /// The materializer copies its support into the generated cap; the strict
    /// closed-oriented meridian proof independently validates that cap.
    pub(in crate::complete_ir) fn authored(
        solid_id: u64,
        family: &BoundaryFeatureFamilyEvidence,
        entities: &(impl EntityRecords + ?Sized),
        index: &HashMap<u64, usize>,
        units: &SourceLengthUnits,
    ) -> Option<Self> {
        let [host] = family.host_face_ids.as_slice() else {
            return None;
        };
        let [member] = family.members.as_slice() else {
            return None;
        };
        if family.polarity != FeaturePolarity::Additive || member.interface_bound_ids.len() != 1 {
            return None;
        }
        let surface_id = face_surface(*host, entities, index)?;
        if simple_record(indexed_entity(surface_id, entities, index)?)?.name != "PLANE" {
            return None;
        }
        let SurfaceSupport::Plane(plane) = surface_support(
            surface_id,
            entities,
            index,
            EPS,
            units.model_space(solid_id).ok()?,
        ) else {
            return None;
        };
        let axis = plane
            .normal
            .iter()
            .position(|v| exact_scalar(v.abs(), 1.0))?;
        if plane
            .normal
            .iter()
            .enumerate()
            .any(|(i, v)| i != axis && *v != 0.0)
        {
            return None;
        }
        let sense = match face_sense(*host, entities, index)?.as_str() {
            "T" => 1.0,
            "F" => -1.0,
            _ => return None,
        };
        let station = plane.origin_mm[axis];
        station.is_finite().then_some(Self {
            axis,
            station,
            outward: sense * plane.normal[axis],
        })
    }

    /// The source certificate already established all original closed
    /// oriented supports and trim rings. Here additionally require its
    /// meridian to lie in the outside halfspace of the exact shared plane.
    /// A frame with nonzero distance to that plane is not admitted. Every
    /// line endpoint must be on the correct side exactly. Complete circle
    /// extrema (not sampled arc endpoints) bound every circular trim.
    /// At a cap-tangent arc only, cancel representation roundoff within both
    /// its measured strict residual and machine arithmetic error; do not
    /// admit positive-volume near overlaps under a model tolerance.
    pub(super) fn meridian_outside(self, rev: &RecoveredSolidRevolution) -> bool {
        let axis = self.axis;
        if !exact_scalar(rev.axis_origin_mm[axis], self.station)
            || !exact_scalar(rev.axis_direction[axis].abs(), 1.0)
            || rev
                .axis_direction
                .iter()
                .enumerate()
                .any(|(i, v)| i != axis && *v != 0.0)
            || rev.radial_direction[axis] != 0.0
            || !(0.0..=EPS).contains(&rev.max_residual_mm)
        {
            return false;
        }
        let sign = self.outward * rev.axis_direction[axis];
        // The cap itself is a nonzero radial line at the exact shared station.
        let cap_count = rev
            .profile_curves
            .iter()
            .filter(|curve| {
                matches!(
                    curve, RecoveredProfileCurve::Line { start_mm, end_mm, .. }
                        if start_mm[1] == 0.0 && end_mm[1] == 0.0 && !exact_scalar(start_mm[0], end_mm[0])
                )
            })
            .count();
        if cap_count != 1 {
            return false;
        }
        rev.profile_curves.iter().all(|curve| match curve {
            RecoveredProfileCurve::Line {
                start_mm, end_mm, ..
            } => [sign * start_mm[1], sign * end_mm[1]]
                .into_iter()
                .all(|v| v.is_finite() && v >= 0.0),
            RecoveredProfileCurve::CircleArc {
                center_mm,
                radius_mm,
                start_angle_rad,
                end_angle_rad,
                ..
            } => {
                let center = sign * center_mm[1];
                let minimum = center - radius_mm;
                if !center.is_finite() || !radius_mm.is_finite() || *radius_mm <= 0.0 {
                    return false;
                }
                if minimum >= 0.0 {
                    return true;
                }
                // A genuine cap-tangent arc has its extreme at one endpoint,
                // in the same angular branch as the cap. Any larger or
                // non-tangent excursion remains unresolved.
                let cap_angle = -sign * FRAC_PI_2;
                let tangent = [*start_angle_rad, *end_angle_rad].into_iter().any(|a| {
                    let distance = (a - cap_angle).sin().abs();
                    distance <= 8.0 * f64::EPSILON && (a - cap_angle).cos() > 0.0
                });
                // Cancellation error scales with the sum of the operands,
                // not the small difference (or only one operand). The
                // independently measured residual is a second, tighter cap.
                let rounding = 8.0 * f64::EPSILON * (center.abs() + radius_mm);
                tangent && -minimum <= rounding && -minimum <= rev.max_residual_mm
            }
            _ => false,
        })
    }

    fn inward(self, station: f64) -> bool {
        station.is_finite()
            && if self.outward > 0.0 {
                station <= self.station
            } else {
                station >= self.station
            }
    }

    /// The host proof is independent of tool bounds: each ruled loft section
    /// is an exact constant world-axis plane on the inward side. Ruled
    /// interpolation remains in the convex hull of those sections. Union
    /// must prove every operand, difference its positive operand. Unknown
    /// or transformed/tolerance-overridden host shapes are refused.
    fn host_inward(self, model: &CadModel, root: NodeId) -> bool {
        match model.node(root) {
            Ok(CadNode::Loft { sections }) => {
                !sections.is_empty()
                    && sections.iter().all(|section| {
                        let matrix = &section.transform.matrix;
                        let row = matrix[self.axis];
                        exact_array(matrix[3], [0.0, 0.0, 0.0, 1.0])
                            && matrix.iter().flatten().all(|v| v.is_finite())
                            && row[0] == 0.0
                            && row[1] == 0.0
                            && exact_scalar(row[2].abs(), 1.0)
                            && self.inward(row[3])
                    })
            }
            Ok(CadNode::Primitive(Primitive::Box { size_mm })) => {
                self.inward(0.0) && self.inward(size_mm[self.axis])
            }
            Ok(CadNode::Extrude { vector_mm, .. }) if self.axis == 2 => {
                self.inward(0.0) && self.inward(vector_mm[2])
            }
            Ok(CadNode::Boolean {
                op: BooleanOp::Union,
                children,
            }) => {
                !children.is_empty() && children.iter().all(|child| self.host_inward(model, *child))
            }
            Ok(CadNode::Boolean {
                op: BooleanOp::Difference,
                children,
            }) => children
                .first()
                .is_some_and(|child| self.host_inward(model, *child)),
            _ => false,
        }
    }
}

/// A paired positive overlap is isolated by its separate analytic witness.
/// Only the separately certified source-side halfspace plus the complete
/// reconstructed host's opposite halfspace permit a local A-before-S order.
pub(in crate::complete_ir) fn reorder_if_proven(
    family: &RecoveredBoundaryFeatureFamily,
    model: &CadModel,
    host: NodeId,
    pair: Pair,
    order: &mut Vec<usize>,
) -> bool {
    if !family.overlap_order_proven
        || !family
            .interface_plane
            .is_some_and(|plane| plane.host_inward(model, host))
    {
        return false;
    }
    let Some(a) = order.iter().position(|&i| i == pair.additive) else {
        return false;
    };
    let Some(s) = order.iter().position(|&i| i == pair.subtractive) else {
        return false;
    };
    if a > s {
        order.remove(a);
        order.insert(s, pair.additive);
    }
    true
}

#[cfg(test)]
mod tests;
