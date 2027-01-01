use crate::math3::{add, cross, dot, mul, normalize as normalize3, sub};
use crate::shape_identity::{manifold_solid_face_ids, resolve_edge_curve_use};
use crate::step_entities::{
    cartesian_point, direction_components as raw_direction_components, entity_ref,
    enumeration_bool as parse_enumeration_bool, finite_numeric_list, normalized_expanded_knots,
    number, positive_integer_list, vertex_point as parse_vertex_point,
};
use crate::surface_recovery;
use monstertruck_core::tolerance::DEFAULT_STEP_RECOVERY_TOLERANCES;
#[cfg(test)]
use monstertruck_core::tolerance::NATIVE_STEP_RECOVERY_MM;
use monstertruck_io::step::load::StepModelSpace;
use serde::Serialize;
use std::collections::{HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter};
use step_p21::graph::EntityRecords;
use step_p21::graph::{entity_ref_value, indexed_entity, simple_record, simple_record_mut};
use step_p21::schema::WireAttribute;
use step_schema_cad::{
    CAD_WIRE,
    ap214e3::automotive_design::attributes::{
        axis1_placement, axis2_placement_3d, b_spline_curve, b_spline_curve_with_knots, circle,
        conic, conical_surface, connected_face_set, cylindrical_surface, edge, edge_curve,
        elementary_surface, face, face_bound, face_surface, line, manifold_solid_brep, path,
        placement, rational_b_spline_curve, spherical_surface, surface_curve,
        surface_of_linear_extrusion, surface_of_revolution, swept_surface, toroidal_surface,
        vector,
    },
};

mod point_apex;
pub(crate) use point_apex::point_apex_cone_face;

const DIRECTION_TOLERANCE: f64 = DEFAULT_STEP_RECOVERY_TOLERANCES.source_brep_direction;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlaneSupport {
    pub origin_mm: [f64; 3],
    pub normal: [f64; 3],
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CylinderSupport {
    pub axis_origin_mm: [f64; 3],
    pub axis: [f64; 3],
    pub x_direction: [f64; 3],
    pub radius_mm: f64,
    /// Whether the original surface chart points radially outward.
    pub chart_outward: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConeSupport {
    pub reference_origin_mm: [f64; 3],
    pub axis: [f64; 3],
    pub x_direction: [f64; 3],
    pub reference_radius_mm: f64,
    pub semi_angle_rad: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SphereSupport {
    pub center_mm: [f64; 3],
    pub axis: [f64; 3],
    pub x_direction: [f64; 3],
    pub radius_mm: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TorusSupport {
    pub center_mm: [f64; 3],
    pub axis: [f64; 3],
    pub x_direction: [f64; 3],
    pub major_radius_mm: f64,
    pub minor_radius_mm: f64,
    /// Whether the authored surface chart has outward radial orientation.
    pub chart_outward: bool,
    /// Authored chart approximation error, zero for literal toroidal surfaces.
    pub max_residual_mm: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RevolutionSurfaceSupport {
    pub axis_origin_mm: [f64; 3],
    pub axis: [f64; 3],
    pub swept_curve_id: u64,
    pub swept_line: Option<LineSupport>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct BSplineSupport {
    pub degree: usize,
    pub control_points_mm: Vec<[f64; 3]>,
    pub knots: Vec<f64>,
    pub weights: Option<Vec<f64>>,
}

impl BSplineSupport {
    /// Construct the positive-weight homogeneous form used by full-domain
    /// geometric certificates. Never change the authored control net or knots.
    pub(crate) fn rational_curve(
        &self,
    ) -> Option<monstertruck_geometry::prelude::NurbsCurve<monstertruck_geometry::prelude::Vector4>>
    {
        use monstertruck_geometry::prelude::{BsplineCurve, KnotVector, NurbsCurve, Vector4};
        let count = self.control_points_mm.len();
        if self.degree == 0
            || self.degree >= count
            || self.knots.len() != count.checked_add(self.degree)?.checked_add(1)?
            || self.knots[self.degree] >= self.knots[count]
            || self.weights.as_ref().is_some_and(|w| w.len() != count)
        {
            return None;
        }
        // A common positive homogeneous scale leaves the rational curve
        // unchanged. Normalize before multiplying Cartesian poles by weights,
        // so finite but very large authored weights cannot overflow controls.
        let weight_scale = match &self.weights {
            Some(weights) => weights.iter().copied().max_by(f64::total_cmp)?,
            None => 1.0,
        };
        if !weight_scale.is_finite() || weight_scale <= 0.0 {
            return None;
        }
        let controls = self
            .control_points_mm
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let w = self
                    .weights
                    .as_ref()
                    .map_or(1.0, |weights| weights[i] / weight_scale);
                (w.is_finite() && w > 0.0 && p.iter().all(|v| v.is_finite()))
                    .then(|| Vector4::new(p[0] * w, p[1] * w, p[2] * w, w))
            })
            .collect::<Option<Vec<_>>>()?;
        let knots = KnotVector::try_from(self.knots.clone()).ok()?;
        Some(NurbsCurve::new(BsplineCurve::new(knots, controls).ok()?))
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct SplineExtrusionSupport {
    pub profile: BSplineSupport,
    pub extrusion_mm: [f64; 3],
    pub max_residual_mm: f64,
}

impl SplineExtrusionSupport {
    pub(crate) fn from_affine_net(
        net: &monstertruck_geometry::prelude::BsplineSurface<
            monstertruck_geometry::prelude::Vector4,
        >,
        tolerance_mm: f64,
    ) -> Option<Self> {
        use monstertruck_geometry::prelude::{
            SurfaceParameterAxis, certify_homogeneous_affine_sweep,
        };
        let (carrier, max_residual_mm) = certify_homogeneous_affine_sweep(net, tolerance_mm)?;
        let swapped = carrier.extrusion_axis == SurfaceParameterAxis::U;
        let vector = carrier.vector;
        let translation = if swapped {
            [vector.x, vector.y, vector.z]
        } else {
            [0.0; 3]
        };
        let points = carrier.curve.control_points();
        let normalized_weights = normalize_weights(points.iter().map(|p| p.w))?;
        let control_points_mm = points
            .iter()
            .map(|p| {
                let point = [
                    p.x / p.w + translation[0],
                    p.y / p.w + translation[1],
                    p.z / p.w + translation[2],
                ];
                point.iter().all(|v| v.is_finite()).then_some(point)
            })
            .collect::<Option<Vec<_>>>()?;
        let weights = normalized_weights
            .iter()
            .any(|w| w.to_bits() != 1.0_f64.to_bits())
            .then_some(normalized_weights);
        let vector = if swapped { -vector } else { vector };
        let (start, end) = carrier.curve_range;
        let span = end - start;
        if !span.is_finite() || span <= 0.0 {
            return None;
        }
        Some(Self {
            profile: BSplineSupport {
                degree: carrier.curve.degree(),
                control_points_mm,
                knots: carrier
                    .curve
                    .knot_vector()
                    .iter()
                    .map(|k| (k - start) / span)
                    .collect(),
                weights,
            },
            extrusion_mm: [vector.x, vector.y, vector.z],
            max_residual_mm,
        })
    }
}

/// Authored linear sweep. The vector specifies the positive V direction
/// and parameter scale, not a finite height of the trimmed face.
#[derive(Debug, Clone, PartialEq)]
pub struct LinearExtrusionSupport {
    pub profile: CurveSupport,
    pub vector_mm: [f64; 3],
    pub swept_curve_id: u64,
}

/// Analytic view of an affine spline extrusion. Keep the authored spline
/// intact for callers that need its exact chart.
#[derive(Debug, Clone, Copy)]
pub struct CertifiedSplineCylinder {
    pub support: CylinderSupport,
    pub max_residual_mm: f64,
}

impl SplineExtrusionSupport {
    /// A circular transverse projection of a certified affine extrusion is
    /// cylindrical. Propose the circle from the projected profile and certify
    /// the entire original rational curve on its cylinder, including directed
    /// angular coverage. The remaining distance allowance excludes the already
    /// spent affine-extrusion fit error. The proof does not depend on profile
    /// degree, distinct endpoints, a transverse original profile plane, or
    /// derivative samples.
    pub(crate) fn certified_cylinder(&self, tolerance_mm: f64) -> Option<CertifiedSplineCylinder> {
        self.profile
            .certified_swept_cylinder(self.extrusion_mm, self.max_residual_mm, tolerance_mm)
    }
}

impl BSplineSupport {
    /// Orthogonal transverse chart of an authored linear sweep. The anchor
    /// keeps coordinates local without changing knot or weight semantics.
    pub(crate) fn transverse_profile(&self, axis: [f64; 3], anchor: [f64; 3]) -> Self {
        let mut projected = self.clone();
        for point in &mut projected.control_points_mm {
            let local = sub(*point, anchor);
            *point = sub(local, mul(axis, dot(local, axis)));
        }
        projected
    }

    /// If the complete transverse profile traverses a line segment once,
    /// its axial sweep is a plane. Retain the actual projected deviation
    /// and the authored parameter sense; arbitrary axial pole placement
    /// cannot change either the carrier or its orientation.
    pub(crate) fn certified_swept_plane(
        &self,
        vector_mm: [f64; 3],
        tolerance_mm: f64,
    ) -> Option<PlaneSupport> {
        let axis = normalize3(vector_mm, 0.)?;
        let origin = *self.control_points_mm.first()?;
        let projected = self.transverse_profile(axis, origin);
        let start = *projected.control_points_mm.first()?;
        let end = *projected.control_points_mm.last()?;
        let (line, max_residual_mm) = crate::source_edge_locus::certified_straight_spline_fit(
            &projected,
            start,
            end,
            tolerance_mm,
        )?;
        let normal = normalize3(cross(line.direction, axis), DIRECTION_TOLERANCE)?;
        Some(PlaneSupport {
            origin_mm: origin,
            normal,
            max_residual_mm,
        })
    }

    /// Complete cylindrical incidence and directed coverage of an axial sweep.
    pub(crate) fn certified_swept_cylinder(
        &self,
        sweep_vector: [f64; 3],
        fit_mm: f64,
        tolerance_mm: f64,
    ) -> Option<CertifiedSplineCylinder> {
        use monstertruck_geometry::{
            analytic_curve_incidence::{
                CircularArcFrame, certify_cylindrical_arc_coverage, propose_circle,
            },
            prelude::{BoundedCurve, Point3, Vector3},
        };
        let tolerance_mm = tolerance_mm - fit_mm;
        if !tolerance_mm.is_finite() || tolerance_mm <= 0.0 || fit_mm < 0.0 {
            return None;
        }
        let axis = normalize3(sweep_vector, 0.0)?;
        let profile = self.rational_curve()?;
        let start = profile.front();
        let origin = [start.x, start.y, start.z];
        let projected = self.transverse_profile(axis, origin);
        let transverse = projected.rational_curve()?;
        let proposal = propose_circle(transverse.non_rationalized(), tolerance_mm)?;
        let center = add(
            origin,
            [proposal.center.x, proposal.center.y, proposal.center.z],
        );
        let radius = proposal.radius;
        let frame = CircularArcFrame::new(
            Point3::from(center),
            Vector3::from(axis),
            radius,
            start,
            tolerance_mm,
        )?;
        let coverage = certify_cylindrical_arc_coverage(&profile, frame)?;
        Some(CertifiedSplineCylinder {
            support: CylinderSupport {
                axis_origin_mm: center,
                axis,
                x_direction: normalize3(sub(origin, center), 0.0)?,
                radius_mm: radius,
                chart_outward: coverage.forward,
            },
            max_residual_mm: fit_mm + coverage.max_deviation_mm,
        })
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceSupport {
    Plane(PlaneSupport),
    Cylinder(CylinderSupport),
    Cone(ConeSupport),
    Sphere(SphereSupport),
    Torus(TorusSupport),
    Revolution(RevolutionSurfaceSupport),
    SplineExtrusion(SplineExtrusionSupport),
    LinearExtrusion(LinearExtrusionSupport),
    Other { entity_id: u64 },
}

impl LinearExtrusionSupport {
    /// Analytic cylindrical view of a literal native sweep. A tilted
    /// circular chart projects to an ellipse; its exact radial deficit
    /// is r*(1-|n·d|), evaluated without near-parallel cancellation.
    pub(crate) fn certified_cylinder(&self, tolerance_mm: f64) -> Option<CertifiedSplineCylinder> {
        if !tolerance_mm.is_finite() || tolerance_mm <= 0. {
            return None;
        }
        match &self.profile {
            CurveSupport::BSpline(profile) => {
                profile.certified_swept_cylinder(self.vector_mm, 0., tolerance_mm)
            }
            CurveSupport::Circle(circle) => {
                let axis = normalize3(self.vector_mm, 0.)?;
                let normal = normalize3(circle.normal, 0.)?;
                let alignment = dot(axis, normal);
                if alignment.abs() <= DEFAULT_STEP_RECOVERY_TOLERANCES.solid_direction {
                    return None;
                }
                let bound = circle.radius_mm * crate::math3::norm(cross(axis, normal)).powi(2)
                    / (1. + alignment.abs());
                if !bound.is_finite() || bound > tolerance_mm || circle.radius_mm <= 0. {
                    return None;
                }
                let x_direction = normalize3(
                    sub(circle.x_direction, mul(axis, dot(circle.x_direction, axis))),
                    DIRECTION_TOLERANCE,
                )?;
                Some(CertifiedSplineCylinder {
                    support: CylinderSupport {
                        axis_origin_mm: circle.center_mm,
                        axis,
                        x_direction,
                        radius_mm: circle.radius_mm,
                        chart_outward: alignment > 0.,
                    },
                    max_residual_mm: bound,
                })
            }
            _ => None,
        }
    }
}

impl SurfaceSupport {
    pub(crate) const fn swept_spline_profile(&self) -> Option<&BSplineSupport> {
        match self {
            Self::SplineExtrusion(surface) => Some(&surface.profile),
            Self::LinearExtrusion(surface) => match &surface.profile {
                CurveSupport::BSpline(profile) => Some(profile),
                _ => None,
            },
            _ => None,
        }
    }

    /// Shared analytic view, without changing the source carrier.
    pub(crate) fn certified_swept_cylinder(
        &self,
        tolerance_mm: f64,
    ) -> Option<CertifiedSplineCylinder> {
        match self {
            Self::SplineExtrusion(surface) => surface.certified_cylinder(tolerance_mm),
            Self::LinearExtrusion(surface) => surface.certified_cylinder(tolerance_mm),
            _ => None,
        }
    }

    /// Canonical diagnostic spelling, shared by every typed carrier consumer.
    pub(crate) const fn kind(&self) -> &'static str {
        match self {
            Self::Plane(_) => "plane",
            Self::Cylinder(_) => "cylinder",
            Self::Cone(_) => "cone",
            Self::Sphere(_) => "sphere",
            Self::Torus(_) => "torus",
            Self::Revolution(_) => "surface_of_revolution",
            Self::LinearExtrusion(_) => "surface_of_linear_extrusion",
            Self::SplineExtrusion(_) => "spline_extrusion",
            Self::Other { .. } => "other",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineSupport {
    pub origin_mm: [f64; 3],
    pub direction: [f64; 3],
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CircleSupport {
    pub center_mm: [f64; 3],
    pub normal: [f64; 3],
    pub x_direction: [f64; 3],
    pub radius_mm: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum CurveSupport {
    Line(LineSupport),
    Circle(CircleSupport),
    BSpline(BSplineSupport),
    Other { entity_id: u64 },
}

#[derive(Debug, Clone, PartialEq)]
pub struct OrientedEdgeUse {
    pub oriented_edge_id: u64,
    pub edge_id: u64,
    pub curve_id: u64,
    pub curve_same_sense: bool,
    pub parameter_forward: bool,
    pub start_vertex: u64,
    pub end_vertex: u64,
    pub start_mm: [f64; 3],
    pub end_mm: [f64; 3],
    pub support: CurveSupport,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FaceLoop {
    pub bound_id: u64,
    pub loop_id: u64,
    pub outer: bool,
    pub orientation: bool,
    pub edges: Vec<OrientedEdgeUse>,
}

/// Both native and STEP-backed recognition consume the same canonical
/// edge geometry. Keep the original B-rep untouched for boundary proof.
pub fn normalize_straight_spline_loops(mut loops: Vec<FaceLoop>) -> Vec<FaceLoop> {
    for edge in loops.iter_mut().flat_map(|wire| &mut wire.edges) {
        if let CurveSupport::BSpline(spline) = &edge.support
            && let Some(line) = crate::source_edge_locus::certified_straight_spline(
                spline,
                edge.start_mm,
                edge.end_mm,
                DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm,
            )
        {
            edge.support = CurveSupport::Line(line);
        }
    }
    loops
}

/// Enumerate eligible manifold bodies once in source entity order.
pub fn manifold_solid_ids(entities: &(impl EntityRecords + ?Sized)) -> Vec<u64> {
    entities
        .iter()
        .filter_map(|entity| {
            let record = simple_record(entity)?;
            (record.name == "MANIFOLD_SOLID_BREP").then_some(step_p21::graph::entity_id(entity))
        })
        .collect()
}

pub fn solid_face_ids(
    solid_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<Vec<u64>> {
    manifold_solid_face_ids(solid_id, entities, index)
}

/// The broad shape-inspection helper intentionally skips unknown shell
/// entries. A semantic boundary proof cannot do that: the shell's *entire*
/// member list must be a unique, supported set of faces, not a subset obtained
/// by silently ignoring foreign references or duplicate face instances.
pub fn strict_closed_shell_faces(
    solid_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Result<Vec<u64>, String> {
    let solid = indexed_entity(solid_id, entities, index)
        .ok_or_else(|| format!("solid #{solid_id} is absent"))?;
    let record = simple_record(solid)
        .ok_or_else(|| format!("solid #{solid_id} has no MANIFOLD_SOLID_BREP record"))?;
    if record.name != "MANIFOLD_SOLID_BREP" {
        return Err(format!("solid #{solid_id} is not a MANIFOLD_SOLID_BREP"));
    }
    let shell_id = CAD_WIRE
        .attribute(solid, manifold_solid_brep::OUTER)
        .and_then(entity_ref_value)
        .ok_or_else(|| format!("solid #{solid_id} has no referenced shell"))?;
    let shell_entity = indexed_entity(shell_id, entities, index)
        .ok_or_else(|| format!("shell #{shell_id} is absent"))?;
    let shell = simple_record(shell_entity)
        .ok_or_else(|| format!("shell #{shell_id} has no supported record"))?;
    if shell.name != "CLOSED_SHELL" {
        return Err(format!("shell #{shell_id} is not a CLOSED_SHELL"));
    }
    let Some(Parameter::List(members)) =
        CAD_WIRE.attribute(shell_entity, connected_face_set::CFS_FACES)
    else {
        return Err(format!("shell #{shell_id} has no face member list"));
    };
    if members.is_empty() {
        return Err(format!("shell #{shell_id} is empty"));
    }
    let mut faces = Vec::with_capacity(members.len());
    let mut seen = HashSet::new();
    for member in members {
        let face_id = entity_ref_value(member)
            .ok_or_else(|| format!("shell #{shell_id} has a non-reference member"))?;
        let face = indexed_entity(face_id, entities, index)
            .and_then(simple_record)
            .ok_or_else(|| format!("shell #{shell_id} references absent face #{face_id}"))?;
        if !matches!(face.name.as_str(), "ADVANCED_FACE" | "FACE_SURFACE") {
            return Err(format!(
                "shell #{shell_id} references non-face member #{face_id}"
            ));
        }
        if !seen.insert(face_id) {
            return Err(format!("shell #{shell_id} repeats face #{face_id}"));
        }
        faces.push(face_id);
    }
    Ok(faces)
}

pub fn face_loops(
    face_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Option<Vec<FaceLoop>> {
    let entity = indexed_entity(face_id, entities, index)?;
    let record = simple_record(entity)?;
    if record.name != "ADVANCED_FACE" && record.name != "FACE_SURFACE" {
        return None;
    }
    let Parameter::List(bounds) = CAD_WIRE.attribute(entity, face::BOUNDS)? else {
        return None;
    };
    bounds
        .iter()
        .map(|bound| ordered_bound_loop(entity_ref_value(bound)?, entities, index, space))
        .collect()
}

pub fn ordered_bound_loop(
    bound_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Option<FaceLoop> {
    let bound = indexed_entity(bound_id, entities, index)?;
    let record = simple_record(bound)?;
    let outer = match record.name.as_str() {
        "FACE_OUTER_BOUND" => true,
        "FACE_BOUND" => false,
        _ => return None,
    };
    let loop_id = entity_ref_value(CAD_WIRE.attribute(bound, face_bound::BOUND)?)?;
    let orientation = enumeration_bool(CAD_WIRE.attribute(bound, face_bound::ORIENTATION)?)?;

    let loop_entity = indexed_entity(loop_id, entities, index)?;
    let loop_record = simple_record(loop_entity)?;
    if loop_record.name != "EDGE_LOOP" {
        return None;
    }
    let Parameter::List(oriented_edges) = CAD_WIRE.attribute(loop_entity, path::EDGE_LIST)? else {
        return None;
    };

    let edges = oriented_edges
        .iter()
        .map(|oriented| oriented_edge_use(entity_ref_value(oriented)?, entities, index, space))
        .collect::<Option<Vec<_>>>()?;

    Some(FaceLoop {
        bound_id,
        loop_id,
        outer,
        orientation,
        edges,
    })
}

pub fn oriented_edge_use(
    oriented_edge_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Option<OrientedEdgeUse> {
    let (edge_id, forward) = resolve_edge_curve_use(oriented_edge_id, entities, index)?;

    let entity = indexed_entity(edge_id, entities, index)?;
    let attribute = |slot| CAD_WIRE.attribute(entity, slot);
    let raw_start = entity_ref_value(attribute(edge::EDGE_START)?)?;
    let raw_end = entity_ref_value(attribute(edge::EDGE_END)?)?;
    let curve_id = entity_ref_value(attribute(edge_curve::EDGE_GEOMETRY)?)?;
    let curve_same_sense = enumeration_bool(attribute(edge_curve::SAME_SENSE)?)?;
    let raw_start_mm = space.position(vertex_point(raw_start, entities, index)?)?;
    let raw_end_mm = space.position(vertex_point(raw_end, entities, index)?)?;

    let (start_vertex, end_vertex, start_mm, end_mm) = if forward {
        (raw_start, raw_end, raw_start_mm, raw_end_mm)
    } else {
        (raw_end, raw_start, raw_end_mm, raw_start_mm)
    };

    Some(OrientedEdgeUse {
        oriented_edge_id,
        edge_id,
        curve_id,
        curve_same_sense,
        parameter_forward: if forward {
            curve_same_sense
        } else {
            !curve_same_sense
        },
        start_vertex,
        end_vertex,
        start_mm,
        end_mm,
        support: curve_support(curve_id, entities, index, space),
    })
}

#[expect(
    clippy::too_many_lines,
    reason = "topology recovery keeps sequential fail-closed proof stages explicit for auditability"
)]
pub fn surface_support(
    surface_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    tolerance_mm: f64,
    space: StepModelSpace,
) -> SurfaceSupport {
    if let Some(entity) = indexed_entity(surface_id, entities, index)
        && let Some(record) = simple_record(entity)
    {
        let attribute = |slot| CAD_WIRE.attribute(entity, slot);
        match record.name.as_str() {
            "PLANE" => {
                let support = (|| {
                    let placement = entity_ref_value(attribute(elementary_surface::POSITION)?)?;
                    let (origin_mm, normal, _) = axis2_placement_3d(placement, entities, index)?;
                    Some(PlaneSupport {
                        origin_mm: space.position(origin_mm)?,
                        normal,
                        max_residual_mm: 0.0,
                    })
                })();
                if let Some(support) = support {
                    return SurfaceSupport::Plane(support);
                }
            }
            "CYLINDRICAL_SURFACE" => {
                let support = (|| {
                    let placement = entity_ref_value(attribute(elementary_surface::POSITION)?)?;
                    let (axis_origin_mm, axis, x_direction) =
                        axis2_placement_3d(placement, entities, index)?;
                    Some(CylinderSupport {
                        axis_origin_mm: space.position(axis_origin_mm)?,
                        axis,
                        x_direction,
                        radius_mm: space
                            .length(number(attribute(cylindrical_surface::RADIUS)?)?)?,
                        chart_outward: true,
                    })
                })();
                if let Some(support) = support {
                    return SurfaceSupport::Cylinder(support);
                }
            }
            "CONICAL_SURFACE" => {
                let support = (|| {
                    let placement = entity_ref_value(attribute(elementary_surface::POSITION)?)?;
                    let (reference_origin_mm, axis, x_direction) =
                        axis2_placement_3d(placement, entities, index)?;
                    let reference_radius_mm =
                        space.length(number(attribute(conical_surface::RADIUS)?)?)?;
                    let semi_angle_rad =
                        space.angle_rad(number(attribute(conical_surface::SEMI_ANGLE)?)?)?;
                    if !reference_radius_mm.is_finite()
                        || reference_radius_mm < 0.0
                        || !semi_angle_rad.is_finite()
                        || semi_angle_rad == 0.0
                        || semi_angle_rad.abs() >= std::f64::consts::FRAC_PI_2
                    {
                        return None;
                    }
                    Some(ConeSupport {
                        reference_origin_mm: space.position(reference_origin_mm)?,
                        // Canonical positive slope; the physical increasing-radius
                        // axis reverses for a negative authored semi-angle.
                        axis: axis.map(|component| component * semi_angle_rad.signum()),
                        x_direction,
                        reference_radius_mm,
                        semi_angle_rad: semi_angle_rad.abs(),
                    })
                })();
                if let Some(support) = support {
                    return SurfaceSupport::Cone(support);
                }
            }
            "SPHERICAL_SURFACE" => {
                let support = (|| {
                    let placement = entity_ref_value(attribute(elementary_surface::POSITION)?)?;
                    let (center_mm, axis, x_direction) =
                        axis2_placement_3d(placement, entities, index)?;
                    let radius_mm = space.length(number(attribute(spherical_surface::RADIUS)?)?)?;
                    if !radius_mm.is_finite() || radius_mm <= 0.0 {
                        return None;
                    }
                    Some(SphereSupport {
                        center_mm: space.position(center_mm)?,
                        axis,
                        x_direction,
                        radius_mm,
                    })
                })();
                if let Some(support) = support {
                    return SurfaceSupport::Sphere(support);
                }
            }
            "TOROIDAL_SURFACE" => {
                let support = (|| {
                    let placement = entity_ref_value(attribute(elementary_surface::POSITION)?)?;
                    let (center_mm, axis, x_direction) =
                        axis2_placement_3d(placement, entities, index)?;
                    let major_radius_mm =
                        space.length(number(attribute(toroidal_surface::MAJOR_RADIUS)?)?)?;
                    let minor_radius_mm =
                        space.length(number(attribute(toroidal_surface::MINOR_RADIUS)?)?)?;
                    if !major_radius_mm.is_finite()
                        || major_radius_mm <= 0.0
                        || !minor_radius_mm.is_finite()
                        || minor_radius_mm <= 0.0
                    {
                        return None;
                    }
                    Some(TorusSupport {
                        center_mm: space.position(center_mm)?,
                        axis,
                        x_direction,
                        major_radius_mm,
                        minor_radius_mm,
                        chart_outward: true,
                        max_residual_mm: 0.0,
                    })
                })();
                if let Some(support) = support {
                    return SurfaceSupport::Torus(support);
                }
            }
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                let support = (|| {
                    let swept_curve_id = entity_ref_value(attribute(swept_surface::SWEPT_CURVE)?)?;
                    let vector_id =
                        entity_ref_value(attribute(surface_of_linear_extrusion::EXTRUSION_AXIS)?)?;
                    let vector = indexed_entity(vector_id, entities, index)?;
                    let direction = direction_components(
                        entity_ref_value(CAD_WIRE.attribute(vector, vector::ORIENTATION)?)?,
                        entities,
                        index,
                    )?;
                    let magnitude =
                        space.length(number(CAD_WIRE.attribute(vector, vector::MAGNITUDE)?)?)?;
                    if !magnitude.is_finite() || magnitude <= 0.0 {
                        return None;
                    }
                    let profile = curve_support(swept_curve_id, entities, index, space);
                    match &profile {
                        CurveSupport::Other { .. } => return None,
                        CurveSupport::Line(line) => {
                            let normal =
                                normalize3(cross(line.direction, direction), DIRECTION_TOLERANCE)?;
                            return Some(SurfaceSupport::Plane(PlaneSupport {
                                origin_mm: line.origin_mm,
                                normal,
                                max_residual_mm: 0.0,
                            }));
                        }
                        CurveSupport::BSpline(spline) => {
                            spline.rational_curve()?;
                            // Prefer the exact planar view only for a
                            // numerical identity; near-planar swept shapes
                            // remain available to bounded curved recognizers.
                            if let Some(plane) = spline.certified_swept_plane(
                                direction,
                                tolerance_mm
                                    .min(DEFAULT_STEP_RECOVERY_TOLERANCES.numerical_geometry_mm),
                            ) {
                                return Some(SurfaceSupport::Plane(plane));
                            }
                        }
                        CurveSupport::Circle(circle) => {
                            if !circle.radius_mm.is_finite() || circle.radius_mm <= 0.0 {
                                return None;
                            }
                        }
                    }
                    Some(SurfaceSupport::LinearExtrusion(LinearExtrusionSupport {
                        profile,
                        vector_mm: mul(direction, magnitude),
                        swept_curve_id,
                    }))
                })();
                if let Some(support) = support {
                    return support;
                }
            }
            "SURFACE_OF_REVOLUTION" => {
                let support = (|| {
                    let swept_curve_id = entity_ref_value(attribute(swept_surface::SWEPT_CURVE)?)?;
                    let placement =
                        entity_ref_value(attribute(surface_of_revolution::AXIS_POSITION)?)?;
                    let (axis_origin_mm, axis) = axis1_placement(placement, entities, index)?;
                    Some(RevolutionSurfaceSupport {
                        axis_origin_mm: space.position(axis_origin_mm)?,
                        axis,
                        swept_curve_id,
                        swept_line: match curve_support(swept_curve_id, entities, index, space) {
                            CurveSupport::Line(line) => Some(line),
                            _ => None,
                        },
                    })
                })();
                if let Some(support) = support {
                    return SurfaceSupport::Revolution(support);
                }
            }
            _ => {}
        }
    }

    if let Some(evidence) = surface_recovery::analyze_affine_extrusion_surface(
        surface_id,
        entities,
        index,
        tolerance_mm,
        space,
    ) {
        return SurfaceSupport::SplineExtrusion(evidence);
    }
    if let Some(evidence) =
        surface_recovery::analyze_planar_surface(surface_id, entities, index, tolerance_mm, space)
    {
        return SurfaceSupport::Plane(PlaneSupport {
            origin_mm: evidence.origin_mm,
            normal: evidence.normal,
            max_residual_mm: evidence.max_residual_mm,
        });
    }
    if let Some(torus) =
        surface_recovery::analyze_toroidal_surface(surface_id, entities, index, tolerance_mm, space)
    {
        return SurfaceSupport::Torus(torus);
    }
    SurfaceSupport::Other {
        entity_id: surface_id,
    }
}

pub fn curve_support(
    curve_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> CurveSupport {
    curve_support_inner(curve_id, entities, index, 0, SplineRead::Recognition, space)
}

/// Read the geometry independently of a STEP author's simplicity flags.
/// Only for callers that establish the complete bounded locus and traversal;
/// ordinary feature recognizers must still use `curve_support`.
pub fn curve_geometry_for_incidence_proof(
    curve_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> CurveSupport {
    curve_support_inner(curve_id, entities, index, 0, SplineRead::Incidence, space)
}

#[derive(Clone, Copy)]
enum SplineRead {
    Recognition,
    Incidence,
    #[cfg(any(test, feature = "cad-kernel-monstertruck"))]
    Authored,
}

impl SplineRead {
    const fn require_simple(self) -> bool { !matches!(self, Self::Incidence) }

    const fn normalized(self) -> bool { matches!(self, Self::Recognition | Self::Incidence) }
}

/// Decode the literal spline beneath supported wrappers, in source units.
/// Unlike recognition, retain the actual knot stations and rational weights:
/// normalization in floating point is not an exact same-basis witness.
#[cfg(any(test, feature = "cad-kernel-monstertruck"))]
pub fn authored_spline(
    id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<BSplineSupport> {
    match curve_support_inner(
        id,
        entities,
        index,
        0,
        SplineRead::Authored,
        StepModelSpace::AUTHORED,
    ) {
        CurveSupport::BSpline(spline) => Some(spline),
        _ => None,
    }
}

fn curve_support_inner(
    curve_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    wrapper_depth: usize,
    read: SplineRead,
    space: StepModelSpace,
) -> CurveSupport {
    if wrapper_depth >= 8 {
        return CurveSupport::Other {
            entity_id: curve_id,
        };
    }
    let Some(entity) = indexed_entity(curve_id, entities, index) else {
        return CurveSupport::Other {
            entity_id: curve_id,
        };
    };

    if let Some(record) = simple_record(entity)
        && matches!(
            record.name.as_str(),
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE"
        )
        && let Some(inner_curve) = CAD_WIRE
            .attribute(entity, surface_curve::CURVE_3D)
            .and_then(entity_ref_value)
        && inner_curve != curve_id
    {
        return curve_support_inner(inner_curve, entities, index, wrapper_depth + 1, read, space);
    }

    if let Some(record) = simple_record(entity) {
        let attribute = |slot| CAD_WIRE.attribute(entity, slot);
        match record.name.as_str() {
            "LINE" => {
                let support = (|| {
                    let origin_mm =
                        cartesian_point(entity_ref_value(attribute(line::PNT)?)?, entities, index)?;
                    let vector_id = entity_ref_value(attribute(line::DIR)?)?;
                    let vector = indexed_entity(vector_id, entities, index)?;
                    let direction = direction_components(
                        entity_ref_value(CAD_WIRE.attribute(vector, vector::ORIENTATION)?)?,
                        entities,
                        index,
                    )?;
                    Some(LineSupport {
                        origin_mm: space.position(origin_mm)?,
                        direction,
                    })
                })();
                return support
                    .map(CurveSupport::Line)
                    .unwrap_or(CurveSupport::Other {
                        entity_id: curve_id,
                    });
            }
            "CIRCLE" => {
                let support = (|| {
                    let (center_mm, normal, x_direction) = axis2_placement_3d(
                        entity_ref_value(attribute(conic::POSITION)?)?,
                        entities,
                        index,
                    )?;
                    Some(CircleSupport {
                        center_mm: space.position(center_mm)?,
                        normal,
                        x_direction,
                        radius_mm: space.length(number(attribute(circle::RADIUS)?)?)?,
                    })
                })();
                return support
                    .map(CurveSupport::Circle)
                    .unwrap_or(CurveSupport::Other {
                        entity_id: curve_id,
                    });
            }
            _ => {}
        }
    }
    if let Some(spline) = parse_bspline(entity, entities, index, read, space) {
        return CurveSupport::BSpline(spline);
    }

    CurveSupport::Other {
        entity_id: curve_id,
    }
}

#[derive(Clone, Copy)]
enum SplineMapping {
    Bezier,
    Knots,
    RationalKnots,
}

fn spline_mapping(entity: &EntityInstance) -> Option<SplineMapping> {
    const REQUIRED: &[&str] = &[
        "BOUNDED_CURVE",
        "B_SPLINE_CURVE",
        "B_SPLINE_CURVE_WITH_KNOTS",
        "CURVE",
        "GEOMETRIC_REPRESENTATION_ITEM",
        "RATIONAL_B_SPLINE_CURVE",
        "REPRESENTATION_ITEM",
    ];
    match entity {
        EntityInstance::Simple { record, .. } => match record.name.as_str() {
            "BEZIER_CURVE" => Some(SplineMapping::Bezier),
            "B_SPLINE_CURVE_WITH_KNOTS" => Some(SplineMapping::Knots),
            _ => None,
        },
        EntityInstance::Complex { subsuper, .. } => {
            if subsuper.0.len() != REQUIRED.len()
                || REQUIRED
                    .iter()
                    .any(|name| CAD_WIRE.component(entity, name).is_none())
            {
                return None;
            }
            Some(SplineMapping::RationalKnots)
        }
    }
}

fn parse_bspline(
    entity: &EntityInstance,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    read: SplineRead,
    space: StepModelSpace,
) -> Option<BSplineSupport> {
    let mapping = spline_mapping(entity)?;
    let attribute = |slot| CAD_WIRE.attribute(entity, slot);
    let degree = positive_degree(attribute(b_spline_curve::DEGREE)?)?;
    let control_points_mm = control_points_3d(
        attribute(b_spline_curve::CONTROL_POINTS_LIST)?,
        entities,
        index,
        space,
    )?;
    if !valid_spline_flag(
        attribute(b_spline_curve::CLOSED_CURVE)?,
        read.require_simple(),
    ) || !valid_spline_flag(
        attribute(b_spline_curve::SELF_INTERSECT)?,
        read.require_simple(),
    ) {
        return None;
    }
    let knots = match mapping {
        SplineMapping::Bezier => {
            let order = degree.checked_add(1)?;
            if control_points_mm.len() != order {
                return None;
            }
            let mut knots = vec![0.0; order];
            knots.extend(std::iter::repeat_n(1.0, order));
            knots
        }
        SplineMapping::Knots | SplineMapping::RationalKnots => {
            let multiplicities =
                positive_integer_list(attribute(b_spline_curve_with_knots::KNOT_MULTIPLICITIES)?)?;
            let values = finite_numeric_list(attribute(b_spline_curve_with_knots::KNOTS)?)?;
            if read.normalized() {
                normalized_expanded_knots(
                    degree,
                    control_points_mm.len(),
                    &multiplicities,
                    &values,
                )?
            } else {
                crate::step_entities::ClampedKnotLayout::new(
                    degree,
                    control_points_mm.len(),
                    &multiplicities,
                    &values,
                )?
                .authored()?
            }
        }
    };
    let weights = if matches!(mapping, SplineMapping::RationalKnots) {
        let raw = finite_numeric_list(attribute(rational_b_spline_curve::WEIGHTS_DATA)?)?;
        if raw.len() != control_points_mm.len() || raw.iter().any(|weight| *weight <= 0.0) {
            return None;
        }
        Some(if read.normalized() {
            normalize_weights(raw)?
        } else {
            raw
        })
    } else {
        None
    };
    Some(BSplineSupport {
        degree,
        control_points_mm,
        knots,
        weights,
    })
}

fn positive_degree(parameter: &Parameter) -> Option<usize> {
    match parameter {
        Parameter::Integer(value) if *value >= 1 => usize::try_from(*value).ok(),
        _ => None,
    }
}

fn valid_spline_flag(parameter: &Parameter, require_simple: bool) -> bool {
    matches!(parameter, Parameter::Enumeration(value) if value == "F" || value == "U" || (!require_simple && value == "T"))
}

fn control_points_3d(
    parameter: &Parameter,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
    space: StepModelSpace,
) -> Option<Vec<[f64; 3]>> {
    let Parameter::List(items) = parameter else {
        return None;
    };
    let points = items
        .iter()
        .map(|item| space.position(cartesian_point(entity_ref_value(item)?, entities, index)?))
        .collect::<Option<Vec<_>>>()?;
    (!points.is_empty()
        && points
            .iter()
            .flatten()
            .all(|coordinate| coordinate.is_finite()))
    .then_some(points)
}

/// Choose the first positive homogeneous weight as the common projective
/// gauge. Reject missing or unrepresentable positive normalized weights.
pub fn normalize_weights(weights: impl IntoIterator<Item = f64>) -> Option<Vec<f64>> {
    let mut weights = weights.into_iter();
    let scale = weights.next()?;
    if !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    std::iter::once(Some(1.0))
        .chain(weights.map(|weight| {
            let normalized = weight / scale;
            (normalized.is_finite() && normalized > 0.0).then_some(normalized)
        }))
        .collect()
}

pub fn axis2_placement_3d(
    placement_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let entity = indexed_entity(placement_id, entities, index)?;
    let (origin_mm, axis) =
        placement_origin_axis(entity, axis2_placement_3d::AXIS, entities, index)?;
    let raw_x = match CAD_WIRE.attribute(entity, axis2_placement_3d::REF_DIRECTION)? {
        reference @ Parameter::Ref(_) => {
            direction_components(entity_ref_value(reference)?, entities, index)?
        }
        Parameter::Omitted | Parameter::NotProvided => default_ref_direction(axis),
        _ => return None,
    };
    let x_direction = normalize(sub(raw_x, mul(axis, dot(raw_x, axis))))?;
    Some((origin_mm, axis, x_direction))
}

pub fn axis1_placement(
    placement_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<([f64; 3], [f64; 3])> {
    let entity = indexed_entity(placement_id, entities, index)?;
    placement_origin_axis(entity, axis1_placement::AXIS, entities, index)
}

fn placement_origin_axis(
    entity: &EntityInstance,
    axis_slot: WireAttribute,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<([f64; 3], [f64; 3])> {
    let origin = cartesian_point(
        entity_ref_value(CAD_WIRE.attribute(entity, placement::LOCATION)?)?,
        entities,
        index,
    )?;
    let axis = match CAD_WIRE.attribute(entity, axis_slot)? {
        reference @ Parameter::Ref(_) => {
            direction_components(entity_ref_value(reference)?, entities, index)?
        }
        Parameter::Omitted | Parameter::NotProvided => [0.0, 0.0, 1.0],
        _ => return None,
    };
    Some((origin, axis))
}

pub fn direction_components(
    id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    normalize(raw_direction_components(id, entities, index)?)
}

pub fn vertex_point(
    vertex_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<[f64; 3]> {
    parse_vertex_point(vertex_id, entities, index)
}

pub fn enumeration_bool(parameter: &Parameter) -> Option<bool> { parse_enumeration_bool(parameter) }

fn default_ref_direction(axis: [f64; 3]) -> [f64; 3] {
    if axis[0].abs() <= axis[1].abs() && axis[0].abs() <= axis[2].abs() {
        [1.0, 0.0, 0.0]
    } else if axis[1].abs() <= axis[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    }
}

fn normalize(vector: [f64; 3]) -> Option<[f64; 3]> { normalize3(vector, DIRECTION_TOLERANCE) }

pub fn manifold_shell(
    solid_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<u64> {
    let entity = indexed_entity(solid_id, entities, index)?;
    if simple_record(entity)?.name != "MANIFOLD_SOLID_BREP" {
        return None;
    }
    entity_ref_value(CAD_WIRE.attribute(entity, manifold_solid_brep::OUTER)?)
}

pub fn face_surface(
    face_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<u64> {
    let entity = indexed_entity(face_id, entities, index)?;
    entity_ref_value(CAD_WIRE.attribute(entity, face_surface::FACE_GEOMETRY)?)
}

pub fn face_sense(
    face_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<String> {
    let entity = indexed_entity(face_id, entities, index)?;
    enumeration_value(CAD_WIRE.attribute(entity, face_surface::SAME_SENSE)?)
}

pub fn face_edge_curves(
    face_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<HashSet<u64>> {
    let entity = indexed_entity(face_id, entities, index)?;
    let Parameter::List(bounds) = CAD_WIRE.attribute(entity, face::BOUNDS)? else {
        return None;
    };

    let mut edges = HashSet::new();
    for bound in bounds {
        let bound_id = entity_ref_value(bound)?;
        let (_, bound_edges, _) = bound_loop_edges(bound_id, entities, index)?;
        edges.extend(bound_edges);
    }
    Some(edges)
}

pub fn bound_loop_edges(
    bound_id: u64,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<(u64, HashSet<u64>, String)> {
    let loop_ = ordered_bound_loop(bound_id, entities, index, StepModelSpace::AUTHORED)?;
    Some((
        loop_.loop_id,
        loop_.edges.iter().map(|edge| edge.edge_id).collect(),
        if loop_.orientation { "T" } else { "F" }.to_string(),
    ))
}

pub fn matching_plane_bound(
    plane_face: u64,
    interface_edges: &HashSet<u64>,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<(u64, u64, String)> {
    let bounds = ref_list_param(plane_face, 1, entities, index)?;
    let mut matched = None;
    for bound in bounds {
        let record = simple_record(indexed_entity(bound, entities, index)?)?;
        if record.name != "FACE_BOUND" {
            continue;
        }
        let Some((loop_id, edges, orientation)) = bound_loop_edges(bound, entities, index) else {
            continue;
        };
        if edges == *interface_edges {
            if matched.is_some() {
                return None;
            }
            matched = Some((bound, loop_id, orientation));
        }
    }
    matched
}

pub fn ref_list_param(
    id: u64,
    param_index: usize,
    entities: &(impl EntityRecords + ?Sized),
    index: &HashMap<u64, usize>,
) -> Option<Vec<u64>> {
    let record = simple_record(indexed_entity(id, entities, index)?)?;
    let Parameter::List(params) = &record.parameter else {
        return None;
    };
    let Parameter::List(items) = params.get(param_index)? else {
        return None;
    };
    items.iter().map(entity_ref_value).collect()
}

pub fn remove_refs_from_list_param(
    entity: &mut EntityInstance,
    param_index: usize,
    remove: &HashSet<u64>,
) -> bool {
    let Some(record) = simple_record_mut(entity) else {
        return false;
    };
    let Parameter::List(params) = &mut record.parameter else {
        return false;
    };
    let Some(Parameter::List(items)) = params.get_mut(param_index) else {
        return false;
    };
    let before = items.len();
    items.retain(|item| entity_ref_value(item).is_none_or(|id| !remove.contains(&id)));
    items.len() < before
}

pub fn append_refs_to_list_param(
    entity: &mut EntityInstance,
    param_index: usize,
    append: &[u64],
) -> bool {
    let Some(record) = simple_record_mut(entity) else {
        return false;
    };
    let Parameter::List(params) = &mut record.parameter else {
        return false;
    };
    let Some(Parameter::List(items)) = params.get_mut(param_index) else {
        return false;
    };
    items.extend(append.iter().copied().map(entity_ref));
    true
}

pub fn enumeration_value(parameter: &Parameter) -> Option<String> {
    match parameter {
        Parameter::Enumeration(value) => Some(value.clone()),
        _ => None,
    }
}

pub fn toggle_tf(value: &str) -> String {
    match value {
        "T" => "F".to_string(),
        "F" => "T".to_string(),
        _ => value.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use step_p21::graph::entity_id;

    #[test]
    fn schema_topology_reads_preserve_orientation_and_reject_malformed_records()
    -> anyhow::Result<()> {
        let entities = [
            "#1=EDGE_CURVE('',#10,#11,#12,.T.);",
            "#2=ORIENTED_EDGE('',*,*,#1,.F.);",
            "#3=ORIENTED_EDGE('',*,*,#2,.F.);",
            "#4=ORIENTED_EDGE('',*,*,#1,.T.,$);",
            "#5=ORIENTED_EDGE('',*,*,#5,.T.);",
            "#6=EDGE_CURVE('',#10,#11);",
            "#7=ADVANCED_FACE('',(),#20,.F.);",
            "#8=ADVANCED_FACE('',(),#20,.F.,$);",
            "#9=MANIFOLD_SOLID_BREP('',#21,$);",
        ]
        .into_iter()
        .map(str::parse::<EntityInstance>)
        .collect::<Result<Vec<_>, _>>()?;
        let index = step_p21::graph::build_index(&entities);
        assert_eq!(
            resolve_edge_curve_use(1, &entities, &index),
            Some((1, true))
        );
        assert_eq!(
            resolve_edge_curve_use(2, &entities, &index),
            Some((1, false))
        );
        assert_eq!(
            resolve_edge_curve_use(3, &entities, &index),
            Some((1, true))
        );
        for id in [4, 5, 6] {
            assert_eq!(resolve_edge_curve_use(id, &entities, &index), None);
        }
        assert_eq!(face_surface(7, &entities, &index), Some(20));
        assert_eq!(face_sense(7, &entities, &index).as_deref(), Some("F"));
        assert!(face_surface(8, &entities, &index).is_none());
        assert!(face_sense(8, &entities, &index).is_none());
        assert!(manifold_shell(9, &entities, &index).is_none());
        Ok(())
    }

    #[test]
    fn source_face_and_shell_reads_reject_stale_indices() -> anyhow::Result<()> {
        let entities = [
            "#1=MANIFOLD_SOLID_BREP('',#2);".parse::<EntityInstance>()?,
            "#2=CLOSED_SHELL('',(#3));".parse()?,
            "#3=ADVANCED_FACE('',(),#5,.T.);".parse()?,
            "#4=ADVANCED_FACE('',(),#6,.T.);".parse()?,
        ];
        let mut index = step_p21::graph::build_index(&entities);
        assert_eq!(face_surface(3, &entities, &index), Some(5));
        assert_eq!(
            strict_closed_shell_faces(1, &entities, &index).ok(),
            Some(vec![3])
        );
        index.insert(3, 3);
        assert!(face_surface(3, &entities, &index).is_none());
        assert!(strict_closed_shell_faces(1, &entities, &index).is_err());
        index.insert(3, usize::MAX);
        assert!(face_loops(3, &entities, &index, StepModelSpace::AUTHORED).is_none());
        assert!(strict_closed_shell_faces(1, &entities, &index).is_err());
        assert!(matches!(
            curve_support(3, &entities, &index, StepModelSpace::AUTHORED),
            CurveSupport::Other { entity_id: 3 }
        ));
        Ok(())
    }

    #[test]
    fn authored_conical_rings_use_declared_degree_context() -> anyhow::Result<()> {
        let input = crate::test_fixtures::MULTI_SPLIT_RINGS;
        let mut exchange = monstertruck_io::step::load::ParsedStepSource::parse(input)?.exchange;
        let entities = &mut exchange.data[0].entities;
        let solid_id = crate::test_fixtures::authored_solid_id(entities)?;
        let angle_id = entities
            .iter()
            .find_map(|entity| {
                let EntityInstance::Complex { id, subsuper } = entity else {
                    return None;
                };
                subsuper
                    .0
                    .iter()
                    .any(|record| record.name == "PLANE_ANGLE_UNIT")
                    .then_some(*id)
            })
            .ok_or_else(|| anyhow::anyhow!("source radian unit"))?;
        let next = entities.iter().map(entity_id).max().unwrap_or(0) + 1;
        let conversion = wrapped(&format!(
            "#{angle_id}=(CONVERSION_BASED_UNIT('DEGREE',#{})NAMED_UNIT(*)PLANE_ANGLE_UNIT());
#{next}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#{}=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#{next});",
            next + 1,
            next + 1
        ));
        let mut degree_entities = step_p21::parser::parse(&conversion)?
            .data
            .remove(0)
            .entities;
        entities.retain(|entity| entity_id(entity) != angle_id);
        entities.append(&mut degree_entities);
        let mut cone_ids = Vec::new();
        for entity in &mut *entities {
            let id = entity_id(entity);
            let Some(record) = simple_record_mut(entity) else {
                continue;
            };
            if record.name != "CONICAL_SURFACE" {
                continue;
            }
            let Parameter::List(params) = &mut record.parameter else {
                anyhow::bail!("cone parameters")
            };
            params[3] = Parameter::Real(45.);
            cone_ids.push(id);
        }
        let index = step_p21::graph::build_index(entities);
        let units = monstertruck_io::step::load::units::SourceLengthUnits::new(entities, &index);
        let space = units.model_space(solid_id)?;
        assert_eq!(cone_ids.len(), 4);
        let mut radii = Vec::new();
        for id in cone_ids {
            let SurfaceSupport::Cone(cone) = surface_support(id, entities, &index, 0.01, space)
            else {
                anyhow::bail!("authored cone #{id} not recognized");
            };
            assert!((cone.semi_angle_rad - std::f64::consts::FRAC_PI_4).abs() < 1e-12);
            radii.push(cone.reference_radius_mm);
        }
        radii.sort_by(f64::total_cmp);
        for (actual, expected) in radii.into_iter().zip([3.2, 3.2, 3.75, 3.75]) {
            assert!((actual - expected).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn rational_weight_gauge_is_scale_invariant_and_requires_positive_finite_ratios() {
        for scale in [1.0e-200, 1.0, 1.0e200] {
            let weights = [scale, 2.0 * scale, 0.5 * scale];
            assert_eq!(normalize_weights(weights), Some(vec![1.0, 2.0, 0.5]));
        }
        assert!(normalize_weights([]).is_none());
        for invalid in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(normalize_weights([invalid, 1.0]).is_none());
            assert!(normalize_weights([1.0, invalid]).is_none());
        }
        assert!(normalize_weights([1.0e-300, 1.0e300]).is_none());
        assert!(normalize_weights([1.0e300, 1.0e-300]).is_none());
    }

    #[test]
    fn rational_curve_normalizes_large_homogeneous_weights() -> anyhow::Result<()> {
        use monstertruck_geometry::prelude::ParametricCurve;
        let scale = 1.0e100;
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let spline = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[scale, 0., 0.], [scale, scale, 0.], [0., scale, 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1.0e300, half * 1.0e300, 1.0e300]),
        };
        let curve = spline
            .rational_curve()
            .ok_or_else(|| anyhow::anyhow!("valid rational curve"))?;
        let point = curve.evaluate(0.5);
        let expected = half * scale;
        assert!((point.x - expected).abs() / scale < 1.0e-14);
        assert!((point.y - expected).abs() / scale < 1.0e-14);
        Ok(())
    }

    fn wrapped(data: &str) -> String {
        format!(
            "ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('x'),'1');
FILE_NAME('a','b',(''),(''),'x','y','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
{data}
ENDSEC;
END-ISO-10303-21;
"
        )
    }

    #[test]
    fn authored_linear_extrusion_preserves_physical_chart() -> anyhow::Result<()> {
        let source = wrapped(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
             #2=CARTESIAN_POINT('',(1.,1.,0.));
             #3=CARTESIAN_POINT('',(2.,0.,0.));
             #4=BEZIER_CURVE('',2,(#1,#2,#3),.UNSPECIFIED.,.F.,.F.);
             #5=DIRECTION('',(0.,0.,2.));
             #6=VECTOR('',#5,3.);
             #7=SURFACE_OF_LINEAR_EXTRUSION('',#4,#6);
             #8=VECTOR('',#5,-1.);
             #9=SURFACE_OF_LINEAR_EXTRUSION('',#4,#8);
             #10=DIRECTION('',(1.,0.,0.));
             #11=VECTOR('',#10,1.);
             #12=LINE('',#1,#11);
             #13=SURFACE_OF_LINEAR_EXTRUSION('',#12,#6);",
        );
        let exchange = step_p21::parser::parse(&source)?;
        let entities = &exchange.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        let space = StepModelSpace::new(10.).ok_or_else(|| anyhow::anyhow!("valid scale"))?;
        let read = |id| surface_support(id, entities, &index, 0.01, space);
        let SurfaceSupport::LinearExtrusion(surface) = read(7) else {
            anyhow::bail!("authored sweep was not decoded");
        };
        assert_eq!(surface.vector_mm, [0., 0., 30.]);
        let CurveSupport::BSpline(profile) = surface.profile else {
            anyhow::bail!("authored profile was lost");
        };
        assert_eq!(
            profile.control_points_mm,
            vec![[0., 0., 0.], [10., 10., 0.], [20., 0., 0.]]
        );
        assert!(matches!(read(9), SurfaceSupport::Other { .. }));
        let SurfaceSupport::Plane(plane) = read(13) else {
            anyhow::bail!("linear profile should generate a plane");
        };
        assert_eq!(plane.normal, [0., -1., 0.]);
        Ok(())
    }

    #[test]
    fn roundtrip_requires_the_literal_multispan_basis() -> anyhow::Result<()> {
        use monstertruck_geometry::analytic_curve_locus::bound_cartesian_spline_roundtrip;
        let source = wrapped(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
             #2=CARTESIAN_POINT('',(1.,1.,0.));
             #3=CARTESIAN_POINT('',(2.,0.,0.));
             #4=(BOUNDED_CURVE() B_SPLINE_CURVE(1,(#1,#2,#3),.UNSPECIFIED.,.U.,.U.)
             B_SPLINE_CURVE_WITH_KNOTS((2,1,2),(0.,1.,2.),.UNSPECIFIED.) CURVE()
             GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((3.,2.,4.))
             REPRESENTATION_ITEM(''));
             #5=SURFACE_CURVE('',#4,(),.CURVE_3D.);
             #6=SEAM_CURVE('',#5,(),.CURVE_3D.);
             #7=INTERSECTION_CURVE('',#6,(),.CURVE_3D.);
             #8=SEAM_CURVE('',#8,(),.CURVE_3D.);",
        );
        let exchange = step_p21::parser::parse(&source)?;
        let entities = &exchange.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        let literal = authored_spline(7, entities, &index)
            .ok_or_else(|| anyhow::anyhow!("literal rational curve"))?;
        assert!(authored_spline(8, entities, &index).is_none());
        let CurveSupport::BSpline(normalized) =
            curve_support(4, entities, &index, StepModelSpace::AUTHORED)
        else {
            anyhow::bail!("normalized rational curve");
        };
        assert_eq!(literal.knots, vec![0.0, 0.0, 1.0, 2.0, 2.0]);
        assert_eq!(literal.weights, Some(vec![3.0, 2.0, 4.0]));
        assert_eq!(normalized.knots, vec![0.0, 0.0, 0.5, 1.0, 1.0]);
        let leader = literal
            .rational_curve()
            .ok_or_else(|| anyhow::anyhow!("homogeneous leader"))?;
        let bound = |s: &BSplineSupport| {
            bound_cartesian_spline_roundtrip(
                &leader,
                &s.knots,
                &s.control_points_mm,
                s.weights.as_deref(),
                1.0,
            )
        };
        assert!(bound(&literal).is_some_and(|error| error < 1e-10));
        assert!(bound(&normalized).is_none());
        Ok(())
    }

    #[test]
    fn intersection_curve_wrappers_expose_their_checked_3d_geometry() -> anyhow::Result<()> {
        let source = wrapped(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
             #2=CARTESIAN_POINT('',(2.,0.,0.));
             #3=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
             #4=INTERSECTION_CURVE('',#3,(),.CURVE_3D.);
             #5=SURFACE_CURVE('',#4,(),.CURVE_3D.);
             #6=INTERSECTION_CURVE('',#6,(),.CURVE_3D.);
             #7=INTERSECTION_CURVE('',#999,(),.CURVE_3D.);",
        );
        let exchange = step_p21::parser::parse(&source)?;
        let entities = &exchange.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        for curve_id in [3, 4, 5] {
            let CurveSupport::BSpline(curve) =
                curve_support(curve_id, entities, &index, StepModelSpace::AUTHORED)
            else {
                anyhow::bail!("wrapper #{curve_id} did not preserve its 3D B-spline");
            };
            assert_eq!(curve.degree, 1);
            assert_eq!(
                curve.control_points_mm,
                vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
            );
        }
        for bad in [6, 7] {
            assert!(matches!(
                curve_support(bad, entities, &index, StepModelSpace::AUTHORED),
                CurveSupport::Other { .. }
            ));
        }
        Ok(())
    }

    #[test]
    fn parses_rotational_analytic_surface_supports() -> anyhow::Result<()> {
        let text = wrapped(
            "#1=CARTESIAN_POINT('',(1.,2.,3.));
             #2=DIRECTION('',(0.,0.,2.));
             #3=DIRECTION('',(1.,0.,0.));
             #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
             #5=CONICAL_SURFACE('',#4,2.,0.25);
             #6=SPHERICAL_SURFACE('',#4,4.);
             #7=TOROIDAL_SURFACE('',#4,5.,1.);
             #8=AXIS1_PLACEMENT('',#1,#2);
             #9=VECTOR('',#3,1.);
             #10=LINE('',#1,#9);
             #11=SURFACE_OF_REVOLUTION('',#10,#8);",
        );
        let exchange = step_p21::parser::parse(&text)?;
        let entities = &exchange.data[0].entities;
        let index = entities
            .iter()
            .enumerate()
            .map(|(index, entity)| (entity_id(entity), index))
            .collect::<HashMap<_, _>>();

        let SurfaceSupport::Cone(cone) = surface_support(
            5,
            entities,
            &index,
            NATIVE_STEP_RECOVERY_MM,
            StepModelSpace::AUTHORED,
        ) else {
            anyhow::bail!("expected cone support");
        };
        assert_eq!(cone.reference_origin_mm, [1.0, 2.0, 3.0]);
        assert_eq!(cone.axis, [0.0, 0.0, 1.0]);
        assert_eq!(cone.reference_radius_mm, 2.0);
        assert_eq!(cone.semi_angle_rad, 0.25);

        let SurfaceSupport::Sphere(sphere) = surface_support(
            6,
            entities,
            &index,
            NATIVE_STEP_RECOVERY_MM,
            StepModelSpace::AUTHORED,
        ) else {
            anyhow::bail!("expected sphere support");
        };
        assert_eq!(sphere.center_mm, [1.0, 2.0, 3.0]);
        assert_eq!(sphere.radius_mm, 4.0);

        let SurfaceSupport::Torus(torus) = surface_support(
            7,
            entities,
            &index,
            NATIVE_STEP_RECOVERY_MM,
            StepModelSpace::AUTHORED,
        ) else {
            anyhow::bail!("expected torus support");
        };
        assert_eq!(torus.center_mm, [1.0, 2.0, 3.0]);
        assert_eq!(torus.major_radius_mm, 5.0);
        assert_eq!(torus.minor_radius_mm, 1.0);

        let SurfaceSupport::Revolution(revolution) = surface_support(
            11,
            entities,
            &index,
            NATIVE_STEP_RECOVERY_MM,
            StepModelSpace::AUTHORED,
        ) else {
            anyhow::bail!("expected surface-of-revolution support");
        };
        assert_eq!(revolution.axis_origin_mm, [1.0, 2.0, 3.0]);
        assert_eq!(revolution.axis, [0.0, 0.0, 1.0]);
        assert_eq!(revolution.swept_curve_id, 10);
        Ok(())
    }

    #[test]
    fn axis1_placement_defaults_to_positive_z() -> anyhow::Result<()> {
        let text = wrapped(
            "#1=CARTESIAN_POINT('',(1.,2.,3.));
             #2=AXIS1_PLACEMENT('',#1,$);",
        );
        let exchange = step_p21::parser::parse(&text)?;
        let entities = &exchange.data[0].entities;
        let index = entities
            .iter()
            .enumerate()
            .map(|(index, entity)| (entity_id(entity), index))
            .collect::<HashMap<_, _>>();
        assert_eq!(
            axis1_placement(2, entities, &index),
            Some(([1.0, 2.0, 3.0], [0.0, 0.0, 1.0]))
        );
        Ok(())
    }

    #[test]
    fn spline_extrusion_precedes_planar_fallback() -> anyhow::Result<()> {
        let text = wrapped(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
             #2=CARTESIAN_POINT('',(0.,2.,0.));
             #3=CARTESIAN_POINT('',(1.,0.,0.));
             #4=CARTESIAN_POINT('',(1.,2.,0.));
             #5=CARTESIAN_POINT('',(2.,0.,0.));
             #6=CARTESIAN_POINT('',(2.,2.,0.));
             #10=B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#1,#2),(#3,#4),(#5,#6)),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);",
        );
        let exchange = step_p21::parser::parse(&text)?;
        let entities = &exchange.data[0].entities;
        let index = entities
            .iter()
            .enumerate()
            .map(|(index, entity)| (entity_id(entity), index))
            .collect::<HashMap<_, _>>();
        assert!(matches!(
            surface_support(
                10,
                entities,
                &index,
                NATIVE_STEP_RECOVERY_MM,
                StepModelSpace::AUTHORED
            ),
            SurfaceSupport::SplineExtrusion(_)
        ));
        Ok(())
    }

    #[test]
    fn planar_non_extrusion_bspline_falls_back_to_plane() -> anyhow::Result<()> {
        // A degree-two row with a displaced middle pole is not an affine
        // sweep; unequal row offsets also rule out a swapped-axis extrusion.
        let text = wrapped(
            "#1=CARTESIAN_POINT('',(0.,0.,3.));
             #2=CARTESIAN_POINT('',(0.,0.8,3.));
             #3=CARTESIAN_POINT('',(0.,2.,3.));
             #4=CARTESIAN_POINT('',(2.,0.,3.));
             #5=CARTESIAN_POINT('',(2.,1.3,3.));
             #6=CARTESIAN_POINT('',(2.,2.,3.));
             #10=B_SPLINE_SURFACE_WITH_KNOTS('',1,2,((#1,#2,#3),(#4,#5,#6)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.);",
        );
        let exchange = step_p21::parser::parse(&text)?;
        let entities = &exchange.data[0].entities;
        let index = entities
            .iter()
            .enumerate()
            .map(|(index, entity)| (entity_id(entity), index))
            .collect::<HashMap<_, _>>();
        let SurfaceSupport::Plane(plane) = surface_support(
            10,
            entities,
            &index,
            NATIVE_STEP_RECOVERY_MM,
            StepModelSpace::AUTHORED,
        ) else {
            anyhow::bail!("expected planar fallback");
        };
        assert!((plane.origin_mm[2] - 3.0).abs() <= 1.0e-12);
        assert!((plane.normal[2] - 1.0).abs() <= 1.0e-12);
        assert!(plane.max_residual_mm <= 1.0e-12);
        Ok(())
    }

    #[test]
    fn edge_loop_tolerates_direct_edge_curve_as_forward_use() -> anyhow::Result<()> {
        let text = wrapped(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
             #2=CARTESIAN_POINT('',(1.,0.,0.));
             #3=DIRECTION('',(1.,0.,0.));
             #4=VECTOR('',#3,1.);
             #5=LINE('',#1,#4);
             #6=VERTEX_POINT('',#1);
             #7=VERTEX_POINT('',#2);
             #8=EDGE_CURVE('',#6,#7,#5,.T.);
             #9=EDGE_LOOP('',(#8));
             #10=FACE_OUTER_BOUND('',#9,.T.);",
        );
        let exchange = step_p21::parser::parse(&text)?;
        let entities = &exchange.data[0].entities;
        let index = entities
            .iter()
            .enumerate()
            .map(|(index, entity)| (entity_id(entity), index))
            .collect::<HashMap<_, _>>();

        let loop_ = ordered_bound_loop(10, entities, &index, StepModelSpace::AUTHORED)
            .ok_or_else(|| anyhow::anyhow!("expected direct EDGE_CURVE loop"))?;
        assert_eq!(loop_.edges.len(), 1);
        let edge = &loop_.edges[0];
        assert_eq!(edge.oriented_edge_id, 8);
        assert_eq!(edge.edge_id, 8);
        assert_eq!(edge.start_vertex, 6);
        assert_eq!(edge.end_vertex, 7);
        assert!(edge.parameter_forward);
        Ok(())
    }

    #[test]
    fn nested_oriented_edges_compose_direction() -> anyhow::Result<()> {
        let text = wrapped(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
             #2=CARTESIAN_POINT('',(1.,0.,0.));
             #3=DIRECTION('',(1.,0.,0.));
             #4=VECTOR('',#3,1.);
             #5=LINE('',#1,#4);
             #6=VERTEX_POINT('',#1);
             #7=VERTEX_POINT('',#2);
             #8=EDGE_CURVE('',#6,#7,#5,.T.);
             #9=ORIENTED_EDGE('',*,*,#8,.F.);
             #10=ORIENTED_EDGE('',*,*,#9,.F.);",
        );
        let exchange = step_p21::parser::parse(&text)?;
        let entities = &exchange.data[0].entities;
        let index = entities
            .iter()
            .enumerate()
            .map(|(index, entity)| (entity_id(entity), index))
            .collect::<HashMap<_, _>>();

        let edge = oriented_edge_use(10, entities, &index, StepModelSpace::AUTHORED)
            .ok_or_else(|| anyhow::anyhow!("expected nested oriented edge"))?;
        assert_eq!(edge.edge_id, 8);
        assert_eq!(edge.start_vertex, 6);
        assert_eq!(edge.end_vertex, 7);
        assert!(edge.parameter_forward);

        let reversed = oriented_edge_use(9, entities, &index, StepModelSpace::AUTHORED)
            .ok_or_else(|| anyhow::anyhow!("expected single reversal"))?;
        assert_eq!(reversed.start_vertex, 7);
        assert_eq!(reversed.end_vertex, 6);
        assert!(!reversed.parameter_forward);
        Ok(())
    }

    #[test]
    fn toggles_step_boolean_enumerations() {
        assert_eq!(toggle_tf("T"), "F");
        assert_eq!(toggle_tf("F"), "T");
    }
}
