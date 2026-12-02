//! Shared topology and branch proof for circular meridians. The carrier owns
//! the analytic residual model; the recovery protocol does not depend on
//! whether the authored surface is spherical or toroidal.

use super::meridian::{MeridianArc, MeridianCurve};
use super::{
    GEOM_TOL_MM, NUMERICAL_GEOMETRY_MM, TopologyContext, axial_coordinate, circle_point_residual,
    circle_trim_midpoint, meridian, parallel, push_unique_point, sphere_meridian_circle_residual,
    sphere_parallel_boundary_point, sphere_point_residual, torus_meridian_circle_residual,
    torus_parallel_boundary_point, torus_point_residual, unique_neighbor_face,
};
use crate::brep::{CircleSupport, CurveSupport, SphereSupport, SurfaceSupport, TorusSupport};
use crate::math3::{norm, point_to_unit_line_distance, sub};

#[derive(Clone, Copy)]
enum Carrier {
    Sphere(SphereSupport),
    Torus(TorusSupport),
}

impl Carrier {
    const fn from_surface(surface: &SurfaceSupport) -> Option<Self> {
        match surface {
            SurfaceSupport::Sphere(sphere) => Some(Self::Sphere(*sphere)),
            SurfaceSupport::Torus(torus) => Some(Self::Torus(*torus)),
            _ => None,
        }
    }

    fn same_support(&self, other: &Self, axis: [f64; 3]) -> bool {
        match (self, other) {
            (Self::Sphere(first), Self::Sphere(second)) => {
                norm(sub(first.center_mm, second.center_mm)) <= GEOM_TOL_MM
                    && (first.radius_mm - second.radius_mm).abs() <= GEOM_TOL_MM
            }
            (Self::Torus(first), Self::Torus(second)) => {
                parallel(first.axis, axis)
                    && parallel(second.axis, axis)
                    && norm(sub(first.center_mm, second.center_mm)) <= GEOM_TOL_MM
                    && (first.major_radius_mm - second.major_radius_mm).abs() <= GEOM_TOL_MM
                    && (first.minor_radius_mm - second.minor_radius_mm).abs() <= GEOM_TOL_MM
            }
            _ => false,
        }
    }

    /// The authored carrier center and its circular meridian radii.
    fn center_radii(&self, axis: [f64; 3]) -> Option<([f64; 3], f64, f64)> {
        match self {
            Self::Sphere(sphere)
                if sphere.radius_mm.is_finite() && sphere.radius_mm > NUMERICAL_GEOMETRY_MM =>
            {
                Some((sphere.center_mm, 0.0, sphere.radius_mm))
            }
            Self::Torus(torus)
                if torus.major_radius_mm.is_finite()
                    && torus.minor_radius_mm.is_finite()
                    && torus.major_radius_mm > NUMERICAL_GEOMETRY_MM
                    && torus.minor_radius_mm > NUMERICAL_GEOMETRY_MM
                    && parallel(torus.axis, axis) =>
            {
                Some((
                    torus.center_mm,
                    torus.major_radius_mm,
                    torus.minor_radius_mm,
                ))
            }
            _ => None,
        }
    }
}

struct Frame {
    carrier: Carrier,
    axis_origin_mm: [f64; 3],
    axis_direction: [f64; 3],
    center: [f64; 2],
    radius: f64,
    axis_residual_mm: f64,
}

impl Frame {
    fn new(
        surface: &SurfaceSupport,
        axis_origin_mm: [f64; 3],
        axis_direction: [f64; 3],
    ) -> Option<Self> {
        let carrier = Carrier::from_surface(surface)?;
        let (center_mm, radial, radius) = carrier.center_radii(axis_direction)?;
        let axis_residual_mm =
            point_to_unit_line_distance(center_mm, axis_origin_mm, axis_direction);
        let axial = axial_coordinate(center_mm, axis_origin_mm, axis_direction);
        if !axis_residual_mm.is_finite() || axis_residual_mm > GEOM_TOL_MM || !axial.is_finite() {
            return None;
        }
        Some(Self {
            carrier,
            axis_origin_mm,
            axis_direction,
            center: [radial, axial],
            radius,
            axis_residual_mm,
        })
    }

    fn matches_surface(&self, surface: &SurfaceSupport) -> bool {
        Carrier::from_surface(surface)
            .is_some_and(|carrier| self.carrier.same_support(&carrier, self.axis_direction))
    }

    fn meridian_coordinates(&self, point: [f64; 3]) -> [f64; 2] {
        [
            point_to_unit_line_distance(point, self.axis_origin_mm, self.axis_direction),
            axial_coordinate(point, self.axis_origin_mm, self.axis_direction),
        ]
    }

    fn point_residual(&self, point: [f64; 3]) -> f64 {
        match self.carrier {
            Carrier::Sphere(sphere) => sphere_point_residual(point, sphere),
            Carrier::Torus(torus) => torus_point_residual(point, torus, self.axis_direction),
        }
    }

    fn seam_residual(&self, circle: CircleSupport) -> Option<f64> {
        match self.carrier {
            Carrier::Sphere(sphere) => sphere_meridian_circle_residual(
                circle,
                sphere,
                self.axis_origin_mm,
                self.axis_direction,
            ),
            Carrier::Torus(torus) => torus_meridian_circle_residual(
                circle,
                torus,
                self.axis_origin_mm,
                self.axis_direction,
            ),
        }
    }

    fn parallel_boundary_point(&self, circle: CircleSupport) -> Option<([f64; 2], f64)> {
        match self.carrier {
            Carrier::Sphere(sphere) => sphere_parallel_boundary_point(
                circle,
                sphere,
                self.axis_origin_mm,
                self.axis_direction,
            ),
            Carrier::Torus(torus) => torus_parallel_boundary_point(
                circle,
                torus,
                self.axis_origin_mm,
                self.axis_direction,
            ),
        }
    }

    fn collect(
        &self,
        face_indices: &[usize],
        topology: &TopologyContext<'_>,
    ) -> Option<ArcEvidence> {
        let mut evidence = ArcEvidence {
            boundary_points: Vec::new(),
            witness_points: Vec::new(),
            source_edge_ids: Vec::new(),
            max_residual_mm: self.axis_residual_mm,
        };
        for &face_index in face_indices {
            let face = topology.faces.get(face_index)?;
            let [boundary] = face.loops.as_slice() else {
                return None;
            };
            if !self.matches_surface(&face.surface) {
                return None;
            }
            for edge in &boundary.edges {
                let CurveSupport::Circle(circle) = edge.support else {
                    return None;
                };
                evidence.source_edge_ids.push(edge.edge_id);
                for point in [edge.start_mm, edge.end_mm] {
                    evidence.max_residual_mm = evidence
                        .max_residual_mm
                        .max(circle_point_residual(point, circle))
                        .max(self.point_residual(point));
                }
                let neighbor = unique_neighbor_face(face_index, edge.edge_id, topology.edge_faces)?;
                if self.matches_surface(&topology.faces.get(neighbor)?.surface) {
                    let midpoint = circle_trim_midpoint(edge, circle)?;
                    evidence.max_residual_mm = evidence
                        .max_residual_mm
                        .max(self.seam_residual(circle)?)
                        .max(self.point_residual(midpoint));
                    push_unique_point(
                        &mut evidence.witness_points,
                        self.meridian_coordinates(midpoint),
                    );
                } else {
                    let (point, residual) = self.parallel_boundary_point(circle)?;
                    evidence.max_residual_mm = evidence.max_residual_mm.max(residual);
                    push_unique_point(&mut evidence.boundary_points, point);
                }
            }
        }
        Some(evidence)
    }
}

struct ArcEvidence {
    boundary_points: Vec<[f64; 2]>,
    witness_points: Vec<[f64; 2]>,
    source_edge_ids: Vec<u64>,
    max_residual_mm: f64,
}

impl ArcEvidence {
    fn candidates(&self, frame: &Frame, angle_tol: f64) -> Option<[(f64, f64); 2]> {
        let angle = |point| meridian::angle(point, frame.center, frame.radius, GEOM_TOL_MM);
        let start = angle(*self.boundary_points.first()?)?;
        match self.boundary_points.as_slice() {
            // A spherical cap may end at either pole without a circular edge.
            [_] if matches!(frame.carrier, Carrier::Sphere(_)) => Some([
                (start, std::f64::consts::FRAC_PI_2),
                (start, -std::f64::consts::FRAC_PI_2),
            ]),
            [_, end] => {
                let ccw = meridian::positive_angle_delta(start, angle(*end)?);
                let cw = std::f64::consts::TAU - ccw;
                if ccw <= angle_tol || cw <= angle_tol {
                    return None;
                }
                Some([(start, start + ccw), (start, start - cw)])
            }
            _ => None,
        }
    }

    fn recover(mut self, frame: &Frame) -> Option<(MeridianCurve, f64)> {
        if self.witness_points.is_empty() || self.max_residual_mm > GEOM_TOL_MM {
            return None;
        }
        let angle_tol = (GEOM_TOL_MM / frame.radius).max(1.0e-12);
        let mut valid = self
            .candidates(frame, angle_tol)?
            .into_iter()
            .filter(|&(start, end)| {
                let curve = MeridianCurve::Arc(MeridianArc {
                    source_edge_ids: Vec::new(),
                    center: frame.center,
                    radius: frame.radius,
                    start_angle: start,
                    end_angle: end,
                });
                curve.min_radius(GEOM_TOL_MM) >= -GEOM_TOL_MM
                    && self.witness_points.iter().all(|point| {
                        meridian::angle(*point, frame.center, frame.radius, GEOM_TOL_MM)
                            .is_some_and(|angle| {
                                meridian::angle_on_arc(angle, start, end, angle_tol)
                            })
                    })
            });
        let (start_angle, end_angle) = valid.next()?;
        if valid.next().is_some() {
            return None;
        }
        self.source_edge_ids.sort_unstable();
        self.source_edge_ids.dedup();
        Some((
            MeridianCurve::Arc(MeridianArc {
                source_edge_ids: self.source_edge_ids,
                center: frame.center,
                radius: frame.radius,
                start_angle,
                end_angle,
            }),
            self.max_residual_mm,
        ))
    }
}

struct Group {
    frame: Frame,
    face_indices: Vec<usize>,
}

#[derive(Default)]
pub(super) struct CircularMeridianGroups {
    groups: Vec<Group>,
}

impl CircularMeridianGroups {
    pub(super) fn insert(
        &mut self,
        face_index: usize,
        surface: &SurfaceSupport,
        axis_origin_mm: [f64; 3],
        axis_direction: [f64; 3],
    ) -> Option<()> {
        // Validate each face independently before matching the group exemplar.
        let frame = Frame::new(surface, axis_origin_mm, axis_direction)?;
        if let Some(group) = self.groups.iter_mut().find(|group| {
            group
                .frame
                .carrier
                .same_support(&frame.carrier, frame.axis_direction)
        }) {
            group.face_indices.push(face_index);
        } else {
            self.groups.push(Group {
                frame,
                face_indices: vec![face_index],
            });
        }
        Some(())
    }

    pub(super) fn recover(
        mut self,
        topology: &TopologyContext<'_>,
    ) -> Option<Vec<(MeridianCurve, f64)>> {
        // Preserve the established deterministic output order: toroidal groups
        // first, then spherical groups, each in first occurrence order.
        self.groups
            .sort_by_key(|group| matches!(group.frame.carrier, Carrier::Sphere(_)));
        self.groups
            .into_iter()
            .map(|group| {
                group
                    .frame
                    .collect(&group.face_indices, topology)?
                    .recover(&group.frame)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    const AXIS: [f64; 3] = [0.0, 0.0, 1.0];
    const RADIAL: [f64; 3] = [1.0, 0.0, 0.0];

    fn sphere() -> Frame {
        Frame::new(
            &SurfaceSupport::Sphere(SphereSupport {
                center_mm: [0.0; 3],
                axis: AXIS,
                x_direction: RADIAL,
                radius_mm: 1.0,
            }),
            [0.0; 3],
            AXIS,
        )
        .expect("unit sphere has a circular meridian")
    }

    fn torus() -> Frame {
        Frame::new(
            &SurfaceSupport::Torus(TorusSupport {
                center_mm: [0.0; 3],
                axis: AXIS,
                x_direction: RADIAL,
                major_radius_mm: 3.0,
                minor_radius_mm: 1.0,
                chart_outward: true,
                max_residual_mm: 0.0,
            }),
            [0.0; 3],
            AXIS,
        )
        .expect("coaxial torus has a circular meridian")
    }

    fn evidence(boundary_points: Vec<[f64; 2]>, witness_points: Vec<[f64; 2]>) -> ArcEvidence {
        ArcEvidence {
            boundary_points,
            witness_points,
            source_edge_ids: vec![3, 1, 3],
            max_residual_mm: 0.0,
        }
    }

    #[test]
    fn only_a_spherical_meridian_can_close_at_an_implicit_pole() {
        let diagonal = std::f64::consts::FRAC_1_SQRT_2;
        for sign in [-1.0_f64, 1.0] {
            let result = evidence(vec![[1.0, 0.0]], vec![[diagonal, sign * diagonal]])
                .recover(&sphere())
                .expect("one witness selects the hemisphere");
            let MeridianCurve::Arc(arc) = result.0 else {
                panic!("expected an analytic circular arc");
            };
            assert_eq!(arc.end_angle.to_bits(), (sign * FRAC_PI_2).to_bits());
            assert_eq!(arc.source_edge_ids, [1, 3]);
        }
        assert!(
            evidence(vec![[4.0, 0.0]], vec![[3.0 + diagonal, diagonal]])
                .recover(&torus())
                .is_none()
        );
    }

    #[test]
    fn circular_meridian_requires_unique_witness_supported_branch() {
        let diagonal = std::f64::consts::FRAC_1_SQRT_2;
        let boundaries = vec![[4.0, 0.0], [3.0, 1.0]];
        let result = evidence(boundaries.clone(), vec![[3.0 + diagonal, diagonal]])
            .recover(&torus())
            .expect("witness selects the positive quarter turn");
        let MeridianCurve::Arc(arc) = result.0 else {
            panic!("expected an analytic circular arc");
        };
        assert!((arc.end_angle - FRAC_PI_2).abs() <= 1.0e-12);
        // An endpoint lies on both candidate arcs and is not sufficient proof.
        assert!(
            evidence(boundaries.clone(), vec![boundaries[0]])
                .recover(&torus())
                .is_none()
        );
        assert!(
            evidence(boundaries.clone(), Vec::new())
                .recover(&torus())
                .is_none()
        );
        let mut excessive = evidence(boundaries, vec![[3.0 + diagonal, diagonal]]);
        excessive.max_residual_mm = 2.0 * GEOM_TOL_MM;
        assert!(excessive.recover(&torus()).is_none());
    }
}
