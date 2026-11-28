//! A single winding-one rim on a sphere or cone bounds a cap. Use the same
//! complete rational lift and unique cut proof as a regular annulus, then
//! join the two cuts at the observed singular tip. Latitude is not periodic
//! on a sphere.
use super::super::super::{
    BandPlan, NativeChartObstacle, NativeTrimError, commit_rings, copy_rings, cut_ring,
};
use super::super::{OrientedRim, chart_obstacles, signed_delta};
use super::{BandContext, Frame, Rejection, Ring, rim::LiftedRim, simplicity};
use crate::mesh_recovery::{RegionTrimLoops, SurfaceCarrier};
use crate::{Edge, InnerSpace, Point3, Vector3, builder};
use robust::{Coord, orient2d};
use std::f64::consts::FRAC_PI_2;

// A pole may be inside a source triangle, not necessarily sampled as a
// vertex. Intersect the actual oriented source facet fan with its radial
// ray. Projected barycentric signs reject exterior intersections.
fn hits_ray(vertices: [Vector3; 3], basis: [Vector3; 3], direction: f64) -> bool {
    let [horizontal, vertical, axis] = basis;
    let [a, b, c] = vertices.map(|p| Coord {
        x: p.dot(horizontal),
        y: p.dot(vertical),
    });
    let zero = Coord { x: 0.0, y: 0.0 };
    let weights = [
        orient2d(b, c, zero),
        orient2d(c, a, zero),
        orient2d(a, b, zero),
    ];
    let sum = weights.iter().sum::<f64>();
    if !sum.is_finite()
        || sum == 0.0
        || weights.iter().any(|w| {
            !w.is_finite() || (*w != 0.0 && w.is_sign_positive() != sum.is_sign_positive())
        })
    {
        return false;
    }
    let height = weights
        .iter()
        .zip(vertices)
        .fold(0.0, |height, (&w, p)| w.mul_add(p.dot(axis), height))
        / sum;
    height.is_finite() && direction * height > 0.0
}

impl BandContext<'_> {
    fn spherical_cap_tip(
        &self,
        center: Point3,
        axis: Vector3,
        radius: f64,
        direction: f64,
    ) -> Option<(f64, Point3)> {
        let (u, v) = super::super::super::normal_basis(axis);
        let mut witnessed = false;
        for &id in self.supports {
            let support = self.evidence.planar_supports.get(id)?;
            // A zero radial area strip may belong to a sphere after
            // tessellation seam repair; a reversed regular facet may not.
            let oriented = (support.origin - center).dot(support.normal)
                * if self.outward { 1.0 } else { -1.0 };
            if !oriented.is_finite() || oriented < -self.options.intersection_tolerance {
                return None;
            }
            if witnessed {
                continue;
            }
            for &polygon in &support.source_face_indices {
                let ids = self.evidence.source_polygon_vertices(polygon)?;
                let origin = *self.positions.get(*ids.first()?)? - center;
                for pair in ids.get(1..)?.windows(2) {
                    let vertices = [
                        origin,
                        *self.positions.get(pair[0])? - center,
                        *self.positions.get(pair[1])? - center,
                    ];
                    if hits_ray(vertices, [u, v, axis], direction) {
                        witnessed = true;
                        break;
                    }
                }
            }
        }
        witnessed.then_some((direction * FRAC_PI_2, center + axis * (direction * radius)))
    }

    fn singular_cap_tip(&self, positive: bool) -> Option<(f64, Point3)> {
        let direction = if positive { 1.0 } else { -1.0 };
        match self.carrier {
            SurfaceCarrier::CircularRevolution {
                axial_center,
                axis,
                radial_center,
                profile_radius,
            } if radial_center.abs() <= crate::KERNEL_EPSILON => {
                self.spherical_cap_tip(axial_center, axis, profile_radius, direction)
            }
            SurfaceCarrier::LinearRevolution {
                origin,
                axis,
                radius_at_origin,
                slope,
            } if slope != 0.0 => {
                let z = -radius_at_origin / slope;
                let tip = origin + axis * z;
                let witnessed = self.supports.iter().any(|&support| {
                    self.evidence.planar_supports[support]
                        .source_face_indices
                        .iter()
                        .any(|&polygon| {
                            self.evidence
                                .source_polygon_vertices(polygon)
                                .is_some_and(|ids| {
                                    ids.iter().any(|&id| {
                                        (self.positions[id] - tip).magnitude()
                                            <= self.options.max_vertex_displacement
                                    })
                                })
                        })
                });
                witnessed.then_some((z, tip))
            }
            _ => None,
        }
    }

    pub(in super::super::super) fn cap(
        &self,
        boundary: &RegionTrimLoops,
        trims: &mut [Result<Vec<Edge>, NativeTrimError>],
        obstacles: &mut Vec<NativeChartObstacle>,
    ) -> Option<BandPlan> {
        let [cycle] = boundary.loops.as_slice() else {
            return None;
        };
        if !matches!(self.carrier,
            SurfaceCarrier::CircularRevolution{radial_center,..} if radial_center.abs()<=crate::KERNEL_EPSILON)
            && !matches!(self.carrier,SurfaceCarrier::LinearRevolution{slope,..} if slope!=0.0)
        {
            return None;
        }
        let frame = Frame::new(
            self,
            Ring {
                axis: 0,
                fixed: 0.0,
                positive: false,
            },
            1.0,
        )?;
        let mut changed = copy_rings(cycle.iter(), trims)?;
        let rim = OrientedRim::collect(cycle, |id| changed.get(&id).map(Vec::as_slice))?;
        let (rim, positive) = match LiftedRim::new(self, frame, rim.reversed(false)) {
            Ok(lifted) => (lifted, true),
            Err(Rejection::Winding) => {
                let reversed = rim.reversed(true);
                let sources = reversed.sources.clone();
                match LiftedRim::new(self, frame, reversed) {
                    Ok(lifted) => (lifted, false),
                    Err(error) => {
                        obstacles.extend(chart_obstacles(error, &sources));
                        return None;
                    }
                }
            }
            Err(error) => {
                obstacles.extend(chart_obstacles(error, &rim.sources));
                return None;
            }
        };
        if let Err(pairs) = simplicity::cycle(frame, &rim.pieces, true) {
            obstacles.extend(chart_obstacles(Rejection::Pair(pairs), &rim.rim.sources));
            return None;
        }
        let towards_positive = positive == self.outward;
        let (tip_height, tip) = self.singular_cap_tip(towards_positive).or_else(|| {
            obstacles.push(NativeChartObstacle::Coverage);
            None
        })?;
        let extent = rim.height;
        let regular = if towards_positive {
            extent.hi < tip_height - frame.height_resolution
        } else {
            extent.lo > tip_height + frame.height_resolution
        };
        if !regular
            || !self.covers_band(
                1,
                extent.lo.min(tip_height),
                extent.hi.max(tip_height) - extent.lo.min(tip_height),
            )
        {
            obstacles.push(NativeChartObstacle::Coverage);
            return None;
        }
        let candidates = (0..rim.pieces.len())
            .filter_map(|i| rim.candidate(self, frame, i))
            .collect::<Vec<_>>();
        let first = *candidates.first()?;
        let distance = |p: &(Point3, [f64; 2])| signed_delta(first.1[0], p.1[0]).abs();
        let second = *candidates
            .iter()
            .max_by(|a, b| distance(a).total_cmp(&distance(b)))?;
        if distance(&second) <= frame.resolution {
            obstacles.push(NativeChartObstacle::CutSelection);
            return None;
        }
        let pole = builder::vertex(tip);
        let mut endpoints = Vec::new();
        let mut seams = Vec::new();
        for (point, [angle, height]) in [first, second] {
            let endpoint = cut_ring(
                cycle,
                point,
                &mut changed,
                self.options.intersection_tolerance,
            )?;
            seams.push(self.seam(0, angle, height, tip_height - height, &endpoint, &pole)?);
            endpoints.push(endpoint);
        }
        let plan = BandPlan::unperforated(
            [endpoints.try_into().ok()?, [pole.clone(), pole]],
            seams.try_into().ok()?,
        );
        commit_rings(changed, trims);
        Some(plan)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pole_ray_may_hit_inside_a_facet_without_a_pole_vertex() {
        let basis = [Vector3::unit_x(), Vector3::unit_y(), Vector3::unit_z()];
        let vertices = [
            Vector3::new(-1., -1., 1.),
            Vector3::new(1., -1., 1.),
            Vector3::new(0., 1., 1.),
        ];
        assert!(hits_ray(vertices, basis, 1.0));
        assert!(hits_ray(
            [vertices[2], vertices[1], vertices[0]],
            basis,
            1.0
        ));
        assert!(!hits_ray(vertices, basis, -1.0));
        assert!(!hits_ray(
            vertices.map(|p| p + Vector3::unit_x() * 2.0),
            basis,
            1.0
        ));
    }
}
