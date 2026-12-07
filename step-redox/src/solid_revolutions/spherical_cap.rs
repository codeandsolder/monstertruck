//! Analytic spherical cap recovery: a plane, one spherical carrier, and
//! independently witnessed circular boundary and pole on a consistent side.

use super::meridian::{MeridianArc, MeridianCurve, MeridianLine, MeridianProfile};
use super::{
    FaceInfo, GEOM_TOL_MM, NUMERICAL_GEOMETRY_MM, REVOLUTION_SOURCE_SUPPORT_TOL_MM,
    RecoveredSolidRevolution, axial_coordinate, circle_point_residual, normalize, parallel,
    radial_basis, sphere_circle_residual, sphere_point_residual,
};
use crate::brep::{
    CircleSupport, CurveSupport, OrientedEdgeUse, PlaneSupport, SphereSupport, SurfaceSupport,
};
use crate::math3::{
    canonical_direction, closest_point_on_unit_line_to_origin, norm, point_to_unit_line_distance,
    sub,
};
use std::f64::consts::FRAC_PI_2;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Negative,
    Positive,
}

impl Side {
    const ALL: [Self; 2] = [Self::Negative, Self::Positive];

    const fn sign(self) -> f64 {
        match self {
            Self::Negative => -1.0,
            Self::Positive => 1.0,
        }
    }

    fn from_offset(offset: f64) -> Option<Self> {
        if offset.abs() <= GEOM_TOL_MM {
            None
        } else if offset > 0.0 {
            Some(Self::Positive)
        } else {
            Some(Self::Negative)
        }
    }
}

struct CapFrame {
    sphere: SphereSupport,
    axis_origin_mm: [f64; 3],
    axis_direction: [f64; 3],
    center_t: f64,
    plane_t: f64,
    cap_radius: f64,
}

impl CapFrame {
    fn new(sphere: SphereSupport, plane: PlaneSupport) -> Option<Self> {
        if !sphere.radius_mm.is_finite() || sphere.radius_mm <= NUMERICAL_GEOMETRY_MM {
            return None;
        }
        let axis_direction = canonical_direction(normalize(plane.normal)?);
        let axis_origin_mm = closest_point_on_unit_line_to_origin(sphere.center_mm, axis_direction);
        let center_t = axial_coordinate(sphere.center_mm, axis_origin_mm, axis_direction);
        let plane_t = axial_coordinate(plane.origin_mm, axis_origin_mm, axis_direction);
        let offset = plane_t - center_t;
        let radius_squared = (sphere.radius_mm - offset) * (sphere.radius_mm + offset);
        if !radius_squared.is_finite() || radius_squared <= GEOM_TOL_MM.powi(2) {
            return None;
        }
        Some(Self {
            sphere,
            axis_origin_mm,
            axis_direction,
            center_t,
            plane_t,
            cap_radius: radius_squared.sqrt(),
        })
    }

    fn axial(&self, point: [f64; 3]) -> f64 {
        axial_coordinate(point, self.axis_origin_mm, self.axis_direction)
    }

    fn radial(&self, point: [f64; 3]) -> f64 {
        point_to_unit_line_distance(point, self.axis_origin_mm, self.axis_direction)
    }

    const fn pole(&self, side: Side) -> f64 {
        side.sign().mul_add(self.sphere.radius_mm, self.center_t)
    }

    fn boundary_circle_residual(&self, circle: CircleSupport) -> Option<f64> {
        if !parallel(circle.normal, self.axis_direction) {
            return None;
        }
        Some(
            self.radial(circle.center_mm)
                .max((self.axial(circle.center_mm) - self.plane_t).abs())
                .max((circle.radius_mm - self.cap_radius).abs()),
        )
    }

    fn endpoint_residual(&self, point: [f64; 3], circle: CircleSupport) -> f64 {
        circle_point_residual(point, circle).max(sphere_point_residual(point, self.sphere))
    }

    fn profile(&self, side: Side) -> Option<MeridianProfile> {
        let pole_t = self.pole(side);
        MeridianProfile::closed(
            vec![
                MeridianCurve::Line(MeridianLine {
                    start: [0.0, self.plane_t],
                    end: [self.cap_radius, self.plane_t],
                }),
                MeridianCurve::Arc(MeridianArc {
                    source_edge_ids: Vec::new(),
                    center: [0.0, self.center_t],
                    radius: self.sphere.radius_mm,
                    start_angle: (self.plane_t - self.center_t).atan2(self.cap_radius),
                    end_angle: side.sign() * FRAC_PI_2,
                }),
                MeridianCurve::Line(MeridianLine {
                    start: [0.0, pole_t],
                    end: [0.0, self.plane_t],
                }),
            ],
            GEOM_TOL_MM,
        )
    }
}

struct CapEvidence {
    side: Option<Side>,
    pole_witness: [bool; 2],
    boundary_seen: bool,
    max_residual_mm: f64,
}

impl CapEvidence {
    const fn new(plane_residual: f64) -> Self {
        Self {
            side: None,
            pole_witness: [false; 2],
            boundary_seen: false,
            max_residual_mm: plane_residual,
        }
    }

    fn observe_vertex(
        &mut self,
        frame: &CapFrame,
        point: [f64; 3],
        circle: CircleSupport,
    ) -> Option<()> {
        self.max_residual_mm = self
            .max_residual_mm
            .max(frame.endpoint_residual(point, circle));
        let axial = frame.axial(point);
        if !axial.is_finite() {
            return None;
        }
        if let Some(side) = Side::from_offset(axial - frame.plane_t) {
            if self.side.is_some_and(|previous| previous != side) {
                return None;
            }
            self.side = Some(side);
        }
        if frame.radial(point) <= GEOM_TOL_MM {
            for (index, side) in Side::ALL.into_iter().enumerate() {
                self.pole_witness[index] |= (axial - frame.pole(side)).abs() <= GEOM_TOL_MM;
            }
        }
        Some(())
    }

    fn observe_sphere_edge(&mut self, frame: &CapFrame, edge: &OrientedEdgeUse) -> Option<()> {
        let CurveSupport::Circle(circle) = edge.support else {
            return None;
        };
        self.max_residual_mm = self
            .max_residual_mm
            .max(sphere_circle_residual(circle, frame.sphere)?);
        self.boundary_seen |= frame
            .boundary_circle_residual(circle)
            .is_some_and(|residual| residual <= GEOM_TOL_MM);
        self.observe_vertex(frame, edge.start_mm, circle)?;
        self.observe_vertex(frame, edge.end_mm, circle)
    }

    fn observe_sphere_face(
        &mut self,
        frame: &CapFrame,
        face: &FaceInfo,
        sphere: SphereSupport,
    ) -> Option<()> {
        let [boundary] = face.loops.as_slice() else {
            return None;
        };
        let radius_error = (sphere.radius_mm - frame.sphere.radius_mm).abs();
        if !sphere.radius_mm.is_finite() || radius_error > GEOM_TOL_MM {
            return None;
        }
        self.max_residual_mm = self
            .max_residual_mm
            .max(norm(sub(sphere.center_mm, frame.sphere.center_mm)))
            .max(radius_error);
        for edge in &boundary.edges {
            self.observe_sphere_edge(frame, edge)?;
        }
        Some(())
    }

    fn observe_plane_face(&mut self, frame: &CapFrame, face: &FaceInfo) -> Option<()> {
        let [boundary] = face.loops.as_slice() else {
            return None;
        };
        if boundary.edges.is_empty() {
            return None;
        }
        for edge in &boundary.edges {
            let CurveSupport::Circle(circle) = edge.support else {
                return None;
            };
            self.max_residual_mm = self
                .max_residual_mm
                .max(frame.boundary_circle_residual(circle)?);
            for point in [edge.start_mm, edge.end_mm] {
                self.max_residual_mm = self
                    .max_residual_mm
                    .max(frame.endpoint_residual(point, circle))
                    .max((frame.axial(point) - frame.plane_t).abs());
            }
        }
        Some(())
    }

    fn certified_side(&self) -> Option<Side> {
        let side = self.side?;
        let witnessed = match side {
            Side::Negative => self.pole_witness[0],
            Side::Positive => self.pole_witness[1],
        };
        (witnessed && self.boundary_seen && self.max_residual_mm <= GEOM_TOL_MM).then_some(side)
    }
}

pub(super) fn detect_spherical_cap(
    solid_id: u64,
    face_ids: &[u64],
    faces: &[FaceInfo],
) -> Option<RecoveredSolidRevolution> {
    let mut sphere_faces = Vec::new();
    let mut plane_face = None;
    for face in faces {
        match face.surface {
            SurfaceSupport::Sphere(sphere) => sphere_faces.push((face, sphere)),
            SurfaceSupport::Plane(plane) if plane_face.is_none() => {
                plane_face = Some((face, plane));
            }
            _ => return None,
        }
    }
    let (plane_face, plane) = plane_face?;
    let (_, sphere) = *sphere_faces.first()?;
    let frame = CapFrame::new(sphere, plane)?;
    let mut evidence = CapEvidence::new(plane.max_residual_mm);
    for (face, sphere) in sphere_faces {
        evidence.observe_sphere_face(&frame, face, sphere)?;
    }
    evidence.observe_plane_face(&frame, plane_face)?;
    let side = evidence.certified_side()?;
    let profile_curves = frame.profile(side)?.into_recovered();
    Some(RecoveredSolidRevolution {
        solid_id,
        face_ids: face_ids.to_vec(),
        profile_curves,
        axis_origin_mm: frame.axis_origin_mm,
        axis_direction: frame.axis_direction,
        radial_direction: radial_basis(frame.axis_direction)?,
        max_residual_mm: evidence.max_residual_mm,
        source_tolerance_mm: REVOLUTION_SOURCE_SUPPORT_TOL_MM,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cap_requires_boundary_and_matching_pole_witness() {
        let mut evidence = CapEvidence::new(0.0);
        evidence.side = Some(Side::Positive);
        evidence.pole_witness[0] = true;
        evidence.boundary_seen = true;
        assert!(evidence.certified_side().is_none());
        evidence.pole_witness[1] = true;
        evidence.boundary_seen = false;
        assert!(evidence.certified_side().is_none());
        evidence.boundary_seen = true;
        assert!(evidence.certified_side() == Some(Side::Positive));
        evidence.max_residual_mm = 2.0 * GEOM_TOL_MM;
        assert!(evidence.certified_side().is_none());
    }
}
