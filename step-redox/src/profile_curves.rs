use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
use monstertruck_planar::curved::{
    AnalyticEdge, ContainmentTolerance, analytic_area_twice, analytic_contains,
};
use serde::Serialize;

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum RecoveredProfileCurve {
    Line {
        source_edge_ids: Vec<u64>,
        start_mm: [f64; 2],
        end_mm: [f64; 2],
    },
    CircleArc {
        source_edge_ids: Vec<u64>,
        center_mm: [f64; 2],
        radius_mm: f64,
        start_angle_rad: f64,
        end_angle_rad: f64,
    },
    Bezier {
        source_edge_ids: Vec<u64>,
        control_points_mm: Vec<[f64; 2]>,
    },
    BSpline {
        source_edge_ids: Vec<u64>,
        degree: usize,
        control_points_mm: Vec<[f64; 2]>,
        knots: Vec<f64>,
        weights: Option<Vec<f64>>,
    },
}

impl RecoveredProfileCurve {
    pub(crate) fn first_source_edge_id(&self) -> u64 {
        self.source_edge_ids().first().copied().unwrap_or(u64::MAX)
    }

    #[must_use = "The source edge ids accessor exposes its value only through the returned reference."]
    pub fn source_edge_ids(&self) -> &[u64] {
        match self {
            Self::Line {
                source_edge_ids, ..
            }
            | Self::CircleArc {
                source_edge_ids, ..
            }
            | Self::Bezier {
                source_edge_ids, ..
            }
            | Self::BSpline {
                source_edge_ids, ..
            } => source_edge_ids,
        }
    }

    pub(crate) fn complexity(&self) -> usize {
        match self {
            Self::Line { .. } => 1,
            Self::CircleArc { .. } => 2,
            Self::Bezier {
                control_points_mm, ..
            } => 2 + control_points_mm.len(),
            Self::BSpline {
                control_points_mm,
                knots,
                weights,
                ..
            } => 4 + control_points_mm.len() + knots.len() + weights.as_ref().map_or(0, Vec::len),
        }
    }

    pub(crate) fn start_point(&self) -> Option<[f64; 2]> {
        match self {
            Self::Bezier {
                control_points_mm, ..
            }
            | Self::BSpline {
                control_points_mm, ..
            } => control_points_mm.first().copied(),
            _ => self.analytic_edge().map(AnalyticEdge::start_point),
        }
    }

    pub(crate) fn end_point(&self) -> Option<[f64; 2]> {
        match self {
            Self::Bezier {
                control_points_mm, ..
            }
            | Self::BSpline {
                control_points_mm, ..
            } => control_points_mm.last().copied(),
            _ => self.analytic_edge().map(AnalyticEdge::end_point),
        }
    }

    pub(crate) fn reversed(&self) -> Self {
        match self {
            Self::Line {
                source_edge_ids,
                start_mm,
                end_mm,
            } => Self::Line {
                source_edge_ids: source_edge_ids.clone(),
                start_mm: *end_mm,
                end_mm: *start_mm,
            },
            Self::CircleArc {
                source_edge_ids,
                center_mm,
                radius_mm,
                start_angle_rad,
                end_angle_rad,
            } => Self::CircleArc {
                source_edge_ids: source_edge_ids.clone(),
                center_mm: *center_mm,
                radius_mm: *radius_mm,
                start_angle_rad: *end_angle_rad,
                end_angle_rad: *start_angle_rad,
            },
            Self::Bezier {
                source_edge_ids,
                control_points_mm,
            } => Self::Bezier {
                source_edge_ids: source_edge_ids.clone(),
                control_points_mm: control_points_mm.iter().rev().copied().collect(),
            },
            Self::BSpline {
                source_edge_ids,
                degree,
                control_points_mm,
                knots,
                weights,
            } => Self::BSpline {
                source_edge_ids: source_edge_ids.clone(),
                degree: *degree,
                control_points_mm: control_points_mm.iter().rev().copied().collect(),
                knots: knots.iter().rev().map(|knot| 1.0 - knot).collect(),
                weights: weights
                    .as_ref()
                    .map(|values| values.iter().rev().copied().collect()),
            },
        }
    }

    pub(crate) const fn analytic_edge(&self) -> Option<AnalyticEdge> {
        match self {
            Self::Line {
                start_mm, end_mm, ..
            } => Some(AnalyticEdge::Line {
                start: *start_mm,
                end: *end_mm,
            }),
            Self::CircleArc {
                center_mm,
                radius_mm,
                start_angle_rad,
                end_angle_rad,
                ..
            } => Some(AnalyticEdge::Circle {
                center: *center_mm,
                radius: *radius_mm,
                start_angle: *start_angle_rad,
                end_angle: *end_angle_rad,
            }),
            Self::Bezier { .. } | Self::BSpline { .. } => None,
        }
    }

    pub(crate) const fn is_spline(&self) -> bool {
        matches!(self, Self::Bezier { .. } | Self::BSpline { .. })
    }
}

/// Signed area of a complete line/circular-arc profile. Splines have no
/// analytic measurement through this interface, rather than zero area.
pub(crate) fn signed_area_curves(curves: &[RecoveredProfileCurve]) -> Option<f64> {
    Some(0.5 * analytic_area_twice(curves.iter().map(RecoveredProfileCurve::analytic_edge))?)
}

/// Analytic containment without copying source-edge provenance.
pub(crate) fn profile_contains(
    curves: &[RecoveredProfileCurve],
    point: [f64; 2],
    margin: f64,
) -> Option<bool> {
    analytic_contains(
        curves.iter().map(RecoveredProfileCurve::analytic_edge),
        point,
        ContainmentTolerance {
            margin,
            minimum_length: DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm,
            angular: DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction,
        },
    )
}

/// Filled area of an outer profile with holes, independent of traversal sign.
/// All rings must have an analytic area; nesting is proved by the caller.
pub(crate) fn analytic_profile_area(
    outer: &[RecoveredProfileCurve],
    holes: &[Vec<RecoveredProfileCurve>],
) -> Option<f64> {
    let area = holes
        .iter()
        .try_fold(signed_area_curves(outer)?.abs(), |area, hole| {
            Some(area - signed_area_curves(hole)?.abs())
        })?;
    (area.is_finite() && area > 0.0).then_some(area)
}

pub(crate) fn analytic_profile_volume(
    outer: &[RecoveredProfileCurve],
    holes: &[Vec<RecoveredProfileCurve>],
    height: f64,
) -> Option<f64> {
    let volume = analytic_profile_area(outer, holes)? * height;
    (volume.is_finite() && volume > 0.0).then_some(volume)
}

#[cfg(test)]
mod area_tests {
    use super::*;
    use std::f64::consts::{PI, TAU};

    fn circle(radius: f64, reversed: bool) -> Vec<RecoveredProfileCurve> {
        vec![RecoveredProfileCurve::CircleArc {
            source_edge_ids: vec![],
            center_mm: [1.0e12, -1.0e12],
            radius_mm: radius,
            start_angle_rad: if reversed { TAU } else { 0.0 },
            end_angle_rad: if reversed { 0.0 } else { TAU },
        }]
    }

    #[test]
    fn analytic_profile_volume_subtracts_holes_and_refuses_unmeasured_splines() {
        let outer = circle(2.0, false);
        let holes = vec![circle(1.0, true)];
        assert!(
            analytic_profile_volume(&outer, &holes, 3.0)
                .is_some_and(|volume| { (-9.0_f64).mul_add(PI, volume).abs() < 1.0e-12 })
        );
        let mut incomplete = outer.clone();
        incomplete.push(RecoveredProfileCurve::Bezier {
            source_edge_ids: vec![],
            control_points_mm: vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]],
        });
        assert!(analytic_profile_volume(&incomplete, &holes, 3.0).is_none());
        assert!(analytic_profile_area(&outer, &[circle(3.0, false)]).is_none());
        assert!(analytic_profile_volume(&outer, &holes, -3.0).is_none());
    }
}
