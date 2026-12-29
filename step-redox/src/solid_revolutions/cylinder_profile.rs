//! Certified cylinder meridians. Authored circular rims determine the
//! interval when available; the complete vertex extent remains independent
//! evidence that the recovered interval covers the actual trim.

use super::{
    DIR_TOL, FaceInfo, GEOM_TOL_MM, NUMERICAL_GEOMETRY_MM, ProfileSegmentContext, Segment2,
    certify_meridian_circle, circle_point_residual, normalize, parallel, push_unique_scalar,
};
use crate::brep::{CurveSupport, CylinderSupport, OrientedEdgeUse};
use crate::math3::{dot, point_to_unit_line_distance};

#[derive(Clone, Copy)]
struct AxialExtent {
    min: f64,
    max: f64,
}

impl AxialExtent {
    const EMPTY: Self = Self {
        min: f64::INFINITY,
        max: f64::NEG_INFINITY,
    };

    const fn include(&mut self, value: f64) {
        self.min = self.min.min(value);
        self.max = self.max.max(value);
    }

    fn from_values(values: &[f64]) -> Self {
        let mut extent = Self::EMPTY;
        for &value in values {
            extent.include(value);
        }
        extent
    }

    fn has_span(self) -> bool {
        self.min.is_finite() && self.max.is_finite() && self.max - self.min > GEOM_TOL_MM
    }

    fn covers(self, other: Self, tolerance: f64) -> bool {
        other.min >= self.min - tolerance && other.max <= self.max + tolerance
    }
}

struct CylinderEvidence {
    raw_extent: AxialExtent,
    rim_stations: Vec<f64>,
    geometry_residual: f64,
    source_residual: f64,
}

impl CylinderEvidence {
    const fn new(geometry_residual: f64) -> Self {
        Self {
            raw_extent: AxialExtent::EMPTY,
            rim_stations: Vec::new(),
            geometry_residual,
            source_residual: 0.0,
        }
    }

    fn observe_edge(
        &mut self,
        face_index: usize,
        edge: &OrientedEdgeUse,
        radius: f64,
        context: &ProfileSegmentContext<'_, '_>,
    ) -> Option<()> {
        let samples = [
            context.meridian_coordinates(edge.start_mm)?,
            context.meridian_coordinates(edge.end_mm)?,
        ];
        for [radial, axial] in samples {
            self.raw_extent.include(axial);
            self.source_residual = self.source_residual.max((radial - radius).abs());
        }
        if context.is_angular_trim(face_index, edge.edge_id) {
            return Some(());
        }

        let axis_origin = context.axis_origin_mm;
        let axis = context.axis_direction;
        match &edge.support {
            CurveSupport::Line(line) => {
                if 1.0 - dot(line.direction, axis).abs() > DIR_TOL {
                    return None;
                }
                self.source_residual = self.source_residual.max(
                    (point_to_unit_line_distance(line.origin_mm, axis_origin, axis) - radius).abs(),
                );
                let direction = normalize(line.direction)?;
                for point in [edge.start_mm, edge.end_mm] {
                    self.source_residual = self.source_residual.max(point_to_unit_line_distance(
                        point,
                        line.origin_mm,
                        direction,
                    ));
                }
            }
            CurveSupport::Circle(circle) => {
                let (station, _) = context.coaxial_circle(*circle)?;
                if (circle.radius_mm - radius).abs() > GEOM_TOL_MM {
                    return None;
                }
                push_unique_scalar(&mut self.rim_stations, station);
                for point in [edge.start_mm, edge.end_mm] {
                    self.source_residual = self
                        .source_residual
                        .max(circle_point_residual(point, *circle));
                }
            }
            CurveSupport::BSpline(_) => {
                let (station, residual) = if let Some((station, plane)) =
                    context.neighbor_plane_station(face_index, edge.edge_id)
                {
                    certify_meridian_circle(
                        edge,
                        axis_origin,
                        axis,
                        station,
                        radius,
                        context.source_tolerance_mm,
                    )?;
                    (station, plane.max_residual_mm)
                } else {
                    let ([_, station], residual) =
                        context.cone_cylinder_spline_rim(face_index, edge)?;
                    (station, residual)
                };
                push_unique_scalar(&mut self.rim_stations, station);
                for [_, axial] in samples {
                    self.source_residual = self.source_residual.max((axial - station).abs());
                }
                self.geometry_residual = self.geometry_residual.max(residual);
            }
            CurveSupport::Other { .. } => return None,
        }
        Some(())
    }

    fn finish(self, radius: f64, source_tolerance_mm: f64) -> Option<(Segment2, f64)> {
        if self.source_residual > source_tolerance_mm {
            return None;
        }
        let extent = if self.rim_stations.len() >= 2 {
            let extent = AxialExtent::from_values(&self.rim_stations);
            if !extent.covers(self.raw_extent, source_tolerance_mm) {
                return None;
            }
            extent
        } else {
            self.raw_extent
        };
        if !extent.has_span() {
            return None;
        }
        Some((
            Segment2 {
                a: [radius, extent.min],
                b: [radius, extent.max],
            },
            self.geometry_residual.max(self.source_residual),
        ))
    }
}

pub(super) fn cylinder_profile_segment_with_angular_trims(
    face_index: usize,
    face: &FaceInfo,
    cylinder: CylinderSupport,
    context: ProfileSegmentContext<'_, '_>,
) -> Option<(Segment2, f64)> {
    let [wire] = face.loops.as_slice() else {
        return None;
    };
    let axis_residual = point_to_unit_line_distance(
        cylinder.axis_origin_mm,
        context.axis_origin_mm,
        context.axis_direction,
    );
    if !parallel(cylinder.axis, context.axis_direction)
        || !axis_residual.is_finite()
        || axis_residual > context.source_tolerance_mm
        || !cylinder.radius_mm.is_finite()
        || cylinder.radius_mm <= NUMERICAL_GEOMETRY_MM
    {
        return None;
    }
    let mut evidence = CylinderEvidence::new(axis_residual);
    for edge in &wire.edges {
        evidence.observe_edge(face_index, edge, cylinder.radius_mm, &context)?;
    }
    evidence.finish(cylinder.radius_mm, context.source_tolerance_mm)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn authored_rims_must_cover_independent_vertex_extent() {
        let mut evidence = CylinderEvidence::new(0.0);
        evidence.raw_extent.include(-2.0 * GEOM_TOL_MM);
        evidence.raw_extent.include(1.0);
        evidence.rim_stations = vec![0.0, 1.0];
        assert!(evidence.finish(1.0, GEOM_TOL_MM).is_none());
    }

    #[test]
    fn a_single_rim_uses_the_complete_vertex_extent() -> anyhow::Result<()> {
        let mut evidence = CylinderEvidence::new(0.0);
        evidence.raw_extent.include(-1.0);
        evidence.raw_extent.include(2.0);
        evidence.rim_stations.push(0.0);
        let (segment, _) = evidence
            .finish(1.0, GEOM_TOL_MM)
            .ok_or_else(|| anyhow::anyhow!("valid axial extent"))?;
        assert_eq!(segment.a, [1.0, -1.0]);
        assert_eq!(segment.b, [1.0, 2.0]);
        Ok(())
    }
}
