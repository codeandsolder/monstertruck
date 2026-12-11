//! A finite chain of axial end planes is not necessarily a convex
//! halfspace intersection. Recover its continuous piecewise-affine
//! boundary from the actual shared carrier edges. The construction is
//! a proposal; complete oriented source-boundary replay remains mandatory.

use super::{
    bounded_clips::HalfSpace, solid::local_frame_transform, source_incidence::face_witnesses,
};
use crate::{
    brep::{CurveSupport, SurfaceSupport},
    cad_ir::{BooleanOp, CadModel, CadNode, NodeId, Profile2d},
    math3::{add, cross, dot, mul, norm, normalize, sub},
    numeric::NUMERICAL_GEOMETRY_TOL_MM,
    reduced_brep::ReducedFace,
};
use anyhow::Result;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;

const LENGTH: f64 = NUMERICAL_GEOMETRY_TOL_MM;
const DIRECTION: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction;

struct Segment<'a> {
    plane: HalfSpace,
    faces: Vec<&'a ReducedFace>,
    slope: f64,
    intercept: f64,
}

pub(super) struct AxialEnvelope {
    origin: [f64; 3],
    axis: [f64; 3],
    radial: [f64; 3],
    radius: f64,
    upper: bool,
    // Strictly increasing radial stations, including the two enclosing
    // limits. Between them the boundary follows the source plane exactly.
    stations: Vec<[f64; 2]>,
}

fn same_plane(a: HalfSpace, b: HalfSpace) -> bool {
    norm(sub(a.normal, b.normal)) <= DIRECTION && (a.offset - b.offset).abs() <= LENGTH
}

fn face_plane(face: &ReducedFace, origin: [f64; 3]) -> Option<HalfSpace> {
    let SurfaceSupport::Plane(plane) = face.surface else {
        return None;
    };
    let normal = mul(
        normalize(plane.normal, DIRECTION)?,
        if face.surface_forward { 1. } else { -1. },
    );
    Some(HalfSpace {
        normal,
        offset: dot(sub(plane.origin_mm, origin), normal),
    })
}

fn shared_generator(
    a: &Segment<'_>,
    b: &Segment<'_>,
    origin: [f64; 3],
    radial: [f64; 3],
    axis: [f64; 3],
    station: f64,
    tolerance: f64,
) -> bool {
    let direction = cross(radial, axis);
    let at = a.slope.mul_add(station, a.intercept);
    a.faces.iter().any(|first| {
        first.loop_edges().any(|edge| {
            let CurveSupport::Line(line) = edge.support else {
                return false;
            };
            let Some(line_axis) = normalize(line.direction, DIRECTION) else {
                return false;
            };
            norm(cross(line_axis, direction)) <= DIRECTION
                && [edge.start_mm, edge.end_mm].into_iter().all(|point| {
                    let delta = sub(point, origin);
                    (dot(delta, radial) - station).abs() <= tolerance
                        && (dot(delta, axis) - at).abs() <= tolerance
                })
                && b.faces.iter().any(|second| {
                    second
                        .loop_edges()
                        .any(|other| other.edge_id == edge.edge_id)
                })
        })
    })
}

fn axial_segments<'a>(
    origin: [f64; 3],
    axis: [f64; 3],
    upper: bool,
    faces: &[&'a ReducedFace],
) -> Option<(Vec<Segment<'a>>, [f64; 3])> {
    let mut segments: Vec<Segment<'_>> = Vec::new();
    let mut radial = None;
    for &face in faces {
        let plane = face_plane(face, origin)?;
        let axial = dot(plane.normal, axis);
        if axial.abs() <= DIRECTION || (axial > 0.) != upper {
            continue;
        }
        let transverse = sub(plane.normal, mul(axis, axial));
        if norm(transverse) > DIRECTION {
            let direction = normalize(transverse, DIRECTION)?;
            if radial.is_some_and(|known| norm(cross(direction, known)) > DIRECTION) {
                return None;
            }
            radial.get_or_insert(direction);
        }
        if let Some(segment) = segments
            .iter_mut()
            .find(|segment| same_plane(segment.plane, plane))
        {
            segment.faces.push(face);
        } else {
            segments.push(Segment {
                plane,
                faces: vec![face],
                slope: 0.,
                intercept: plane.offset / axial,
            });
        }
    }
    let radial = radial?;
    if segments.len() < 2 {
        return None;
    }
    Some((segments, radial))
}

impl AxialEnvelope {
    /// All participating plane normals lie in one axial/radial plane.
    /// Their finite trimmed domains order the segments; exact adjacent
    /// carrier intersections determine every internal station.
    pub(super) fn from_faces(
        origin: [f64; 3],
        axis: [f64; 3],
        radius: f64,
        upper: bool,
        faces: &[&ReducedFace],
        tolerance: f64,
    ) -> Option<(Self, Vec<HalfSpace>)> {
        let (mut segments, radial) = axial_segments(origin, axis, upper, faces)?;
        let range = |segment: &Segment<'_>| {
            segment
                .faces
                .iter()
                .flat_map(|face| face_witnesses(face))
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], point| {
                    let u = dot(sub(point, origin), radial);
                    [lo.min(u), hi.max(u)]
                })
        };
        for segment in &mut segments {
            segment.slope = -dot(segment.plane.normal, radial) / dot(segment.plane.normal, axis);
            let [lo, hi] = range(segment);
            if !lo.is_finite() || !hi.is_finite() || hi - lo <= LENGTH {
                return None;
            }
        }
        segments.sort_by(|a, b| {
            let [a0, a1] = range(a);
            let [b0, b1] = range(b);
            a0.midpoint(a1).total_cmp(&b0.midpoint(b1))
        });
        let mut cuts = Vec::new();
        for pair in segments.windows(2) {
            let a = &pair[0];
            let b = &pair[1];
            let difference = a.slope - b.slope;
            if difference.abs() <= DIRECTION {
                return None;
            }
            let u = (b.intercept - a.intercept) / difference;
            if !u.is_finite()
                || cuts.last().is_some_and(|last: &f64| u - *last <= LENGTH)
                || !shared_generator(a, b, origin, radial, axis, u, tolerance)
            {
                return None;
            }
            cuts.push(u);
        }
        for (i, segment) in segments.iter().enumerate() {
            let [lo, hi] = range(segment);
            if i > 0 && lo < cuts[i - 1] - tolerance || i < cuts.len() && hi > cuts[i] + tolerance {
                return None;
            }
        }
        let margin = 0.1 * radius;
        let left = -radius - margin;
        let right = radius + margin;
        let value = |u: f64| {
            let i = cuts.partition_point(|cut| *cut < u);
            segments[i].slope.mul_add(u, segments[i].intercept)
        };
        let stations = std::iter::once(left)
            .chain(cuts.iter().copied().filter(|u| *u > left && *u < right))
            .chain(std::iter::once(right))
            .map(|u| [u, value(u)])
            .collect::<Vec<_>>();
        let planes = segments.iter().map(|segment| segment.plane).collect();
        Some((
            Self {
                origin,
                axis,
                radial,
                radius,
                upper,
                stations,
            },
            planes,
        ))
    }

    pub(super) fn contains(&self, point: [f64; 3], tolerance: f64) -> bool {
        let delta = sub(point, self.origin);
        let station = dot(delta, self.radial);
        let height = dot(delta, self.axis);
        let Some(pair) = self
            .stations
            .windows(2)
            .find(|pair| station >= pair[0][0] - tolerance && station <= pair[1][0] + tolerance)
        else {
            return false;
        };
        let [start, end] = [pair[0], pair[1]];
        let fraction = (station - start[0]) / (end[0] - start[0]);
        let boundary = (end[1] - start[1]).mul_add(fraction, start[1]);
        if self.upper {
            height <= boundary + tolerance
        } else {
            height >= boundary - tolerance
        }
    }

    /// The entire enclosing radial interval is covered, so the extreme
    /// station value bounds all retained points, not only sampled edges.
    pub(super) fn bound(&self) -> (bool, f64) {
        let initial = if self.upper {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        (
            self.upper,
            self.stations
                .iter()
                .map(|p| p[1])
                .fold(initial, if self.upper { f64::max } else { f64::min }),
        )
    }

    pub(super) fn intersect(
        &self,
        model: &mut CadModel,
        root: NodeId,
        low: f64,
        high: f64,
    ) -> Result<NodeId> {
        let clearance = 0.1 * (high - low).max(self.radius);
        let mut polygon = self.stations.clone();
        let other = if self.upper {
            polygon.iter().map(|p| p[1]).fold(low, f64::min) - clearance
        } else {
            polygon.iter().map(|p| p[1]).fold(high, f64::max) + clearance
        };
        let right = polygon[polygon.len() - 1][0];
        let left = polygon[0][0];
        polygon.extend([[right, other], [left, other]]);
        if self.upper {
            polygon.reverse();
        }
        let direction = cross(self.radial, self.axis);
        let extent = self.radius + clearance;
        let child = model.add_node(CadNode::Extrude {
            profile: Profile2d::polygon(polygon)?,
            vector_mm: [0., 0., 2. * extent],
        });
        let cutter = model.add_node(CadNode::Transform {
            child,
            transform: local_frame_transform(
                add(self.origin, mul(direction, -extent)),
                self.radial,
                self.axis,
                direction,
            ),
        });
        Ok(model.add_node(CadNode::Boolean {
            op: BooleanOp::Intersection,
            children: vec![root, cutter],
        }))
    }
}
