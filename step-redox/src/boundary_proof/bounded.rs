//! Physical line and circular-arc coverage, independent of edge subdivision.
//! Samples propose a circle; whole-domain rational certificates prove it.

use super::{
    BSplineSupport, BoundaryChainKey, BoundaryProofContext, CellKind, CircleLocusKey, CurveSupport,
    DIRECTION_Q, EdgeGeometry, OrientedSupportKey, POINT_Q_MM, PointKey, SupportLocusKey, brep,
    bspline_line_support, canonical_boundary_direction, circle_lies_on_support,
    circle_section_of_plane_and_support, dequantize_cone, dequantize_scalar, dequantize_vector,
    support_locus_key, support_pair_can_intersect,
};
use crate::math3::{
    add, cross, distance, dot, mul, norm, normalize, point_to_unit_line_distance, sub,
};
use monstertruck_geometry::{
    analytic_carrier::AnalyticSupport,
    analytic_curve_incidence::{
        CircularArcFrame, certify_circular_arc_coverage, certify_cylindrical_arc_coverage,
        certify_nurbs_curve_on_support,
    },
    analytic_line_segment::bound_nurbs_segment_locus,
    prelude::{BoundedCurve, NurbsCurve, Point3, Vector3, Vector4},
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

mod crossing_cylinders;
mod torus_sections;
use crossing_cylinders::certify_crossing_cylinders;
pub(super) use crossing_cylinders::{
    CylinderIntersectionKey, intersection_correspondence, normalize_intersections,
};
use torus_sections::certify_torus_section;
pub(super) use torus_sections::{normalize_torus_sections, torus_section_correspondence};

#[cfg(test)]
fn certify_manufacturer_intersection_edges(
    input: &[u8],
    solid_id: u64,
    edge_ids: &[u64],
    certify: impl Fn(
        &EdgeGeometry,
        &NurbsCurve<Vector4>,
        &[SupportLocusKey; 2],
        f64,
    ) -> anyhow::Result<Arc>,
) -> anyhow::Result<()> {
    use crate::boundary_proof::{oriented_support_key, point_key};
    use anyhow::{Context, bail};
    use monstertruck_io::step::load::{ParsedStepSource, units::SourceLengthUnits};

    let exchange = ParsedStepSource::parse(input)?.exchange;
    let entities = &exchange.data.first().context("DATA section")?.entities;
    let index = step_p21::graph::build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let space = units.model_space(solid_id)?;
    let tolerance = crate::source_accuracy::recovery_tolerance_for_units(&units, solid_id);
    let faces =
        brep::strict_closed_shell_faces(solid_id, entities, &index).map_err(anyhow::Error::msg)?;
    let mut cells = BoundaryProofContext::new(tolerance, space);
    let mut shared = BTreeMap::new();
    for face_id in faces {
        let loops = brep::face_loops(face_id, entities, &index, space).context("face trim")?;
        for edge in loops.into_iter().flat_map(|boundary| boundary.edges) {
            if !edge_ids.contains(&edge.edge_id) {
                continue;
            }
            let support = oriented_support_key(face_id, entities, &index, &mut cells)
                .context("incident carrier")?;
            let entries: &mut Vec<_> = shared.entry(edge.edge_id).or_default();
            entries.push((edge, support_locus_key(&support)));
        }
    }
    assert_eq!(shared.len(), edge_ids.len());
    for (id, uses) in shared {
        let [(source, a), (_, b)] = uses.as_slice() else {
            bail!("edge #{id} needs two incident carriers");
        };
        let edge = EdgeGeometry {
            points_mm: [source.start_mm, source.end_mm],
            start: point_key(source.start_mm).context("start key")?,
            end: point_key(source.end_mm).context("end key")?,
            start_vertex: source.start_vertex,
            end_vertex: source.end_vertex,
            parameter_forward: source.parameter_forward,
            curve_id: source.curve_id,
            support: source.support.clone(),
        };
        let CurveSupport::BSpline(spline) = &source.support else {
            bail!("edge #{id} source spline");
        };
        let curve = spline.rational_curve().context("positive rational curve")?;
        let mut loci = [a.clone(), b.clone()];
        loci.sort_unstable();
        let arc = certify(&edge, &curve, &loci, tolerance)
            .with_context(|| format!("manufacturer edge #{id}"))?;
        assert!(arc.fit_mm <= tolerance);
        eprintln!(
            "manufacturer intersection #{id}: certified fit {:.9} mm",
            arc.fit_mm
        );
    }
    Ok(())
}

#[cfg(test)]
const TOL: f64 = super::TEST_BOUNDARY_TOL_MM;

const fn point(p: [f64; 3]) -> Point3 { Point3::new(p[0], p[1], p[2]) }
const fn vector(v: [f64; 3]) -> Vector3 { Vector3::new(v[0], v[1], v[2]) }
fn decode(p: PointKey) -> Option<[f64; 3]> { dequantize_vector(p, POINT_Q_MM) }

/// Decode the canonical support used by the boundary graph into the
/// shared whole-domain analytic incidence representation.
pub(super) fn analytic_support(support: &SupportLocusKey) -> Option<AnalyticSupport> {
    match support {
        SupportLocusKey::Plane { normal, offset_mm } => {
            let raw = dequantize_vector(*normal, DIRECTION_Q)?;
            let length = norm(raw);
            let normal = normalize(raw, 0.)?;
            Some(AnalyticSupport::Plane {
                origin: point(mul(normal, dequantize_scalar(*offset_mm)? / length)),
                normal: vector(normal),
            })
        }
        SupportLocusKey::Cylinder {
            axis,
            closest_mm,
            radius_mm,
        } => Some(AnalyticSupport::Cylinder {
            origin: point(decode(*closest_mm)?),
            axis: vector(normalize(dequantize_vector(*axis, DIRECTION_Q)?, 0.)?),
            radius: dequantize_scalar(*radius_mm)?,
        }),
        SupportLocusKey::Cone {
            apex_mm,
            axis,
            slope,
            positive_nappe,
        } => {
            let (apex, axis, slope) = dequantize_cone(*apex_mm, *axis, *slope)?;
            Some(AnalyticSupport::Cone {
                apex: point(apex),
                axis: vector(normalize(axis, 0.)?),
                slope,
                positive_nappe: *positive_nappe,
            })
        }
        SupportLocusKey::Sphere {
            center_mm,
            radius_mm,
        } => Some(AnalyticSupport::Sphere {
            center: point(decode(*center_mm)?),
            radius: dequantize_scalar(*radius_mm)?,
        }),
        SupportLocusKey::Torus {
            center_mm,
            axis,
            major_radius_mm,
            minor_radius_mm,
        } => Some(AnalyticSupport::Torus {
            center: point(decode(*center_mm)?),
            axis: vector(normalize(dequantize_vector(*axis, DIRECTION_Q)?, 0.)?),
            major_radius: dequantize_scalar(*major_radius_mm)?,
            minor_radius: dequantize_scalar(*minor_radius_mm)?,
        }),
        SupportLocusKey::SplineStrip { .. } | SupportLocusKey::ScrewStrip => None,
    }
}

/// Four exact rational quadrants cover the whole untrimmed circle.
fn full_circle(circle: brep::CircleSupport) -> Option<NurbsCurve<Vector4>> {
    let normal = normalize(circle.normal, 0.)?;
    let x = normalize(
        sub(
            circle.x_direction,
            mul(normal, dot(normal, circle.x_direction)),
        ),
        0.,
    )?;
    let y = cross(normal, x);
    let rays = [x, y, mul(x, -1.), mul(y, -1.), x];
    let mut controls = Vec::with_capacity(9);
    for pair in rays.windows(2) {
        controls.push(add(circle.center_mm, mul(pair[0], circle.radius_mm)));
        controls.push(add(
            circle.center_mm,
            mul(add(pair[0], pair[1]), circle.radius_mm),
        ));
    }
    controls.push(add(circle.center_mm, mul(x, circle.radius_mm)));
    BSplineSupport {
        degree: 2,
        control_points_mm: controls,
        knots: vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.],
        weights: Some(
            (0..9)
                .map(|i| {
                    if i % 2 == 0 {
                        1.
                    } else {
                        std::f64::consts::FRAC_1_SQRT_2
                    }
                })
                .collect(),
        ),
    }
    .rational_curve()
}

/// Rationalize the actual oriented finite circular edge, rather than its
/// entire support. Literal and spline spellings then use the same section
/// certificate, including a centered axial meridian circle.
fn bounded_literal_circle(
    edge: &EdgeGeometry,
    circle: brep::CircleSupport,
    tolerance_mm: f64,
) -> Option<NurbsCurve<Vector4>> {
    let normal = normalize(circle.normal, 0.)?;
    let circle = brep::CircleSupport { normal, ..circle };
    let mut ends = [decode(edge.start)?, decode(edge.end)?];
    if !edge.parameter_forward {
        ends.reverse();
    }
    if !ends.iter().all(|p| on_circle(*p, circle, tolerance_mm)) {
        return None;
    }
    let ray = |p| {
        let v = sub(p, circle.center_mm);
        normalize(sub(v, mul(normal, dot(v, normal))), 0.)
    };
    let x = ray(ends[0])?;
    let y = cross(normal, x);
    let sweep = if edge.start_vertex == edge.end_vertex {
        TAU
    } else {
        positive_angle(x, ray(ends[1])?, normal)
    };
    if !sweep.is_finite() || sweep <= 0. || sweep > TAU {
        return None;
    }
    let at = |angle: f64| add(mul(x, angle.cos()), mul(y, angle.sin()));
    let step = sweep / 4.;
    let weight = (step / 2.).cos();
    let mut controls = Vec::with_capacity(9);
    for i in 0..4 {
        let angle = f64::from(i) * step;
        controls.push(add(circle.center_mm, mul(at(angle), circle.radius_mm)));
        controls.push(add(
            circle.center_mm,
            mul(at(angle + step / 2.), circle.radius_mm / weight),
        ));
    }
    controls.push(add(circle.center_mm, mul(at(sweep), circle.radius_mm)));
    BSplineSupport {
        degree: 2,
        control_points_mm: controls,
        knots: vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.],
        weights: Some(
            (0..9)
                .map(|i| if i % 2 == 0 { 1. } else { weight })
                .collect(),
        ),
    }
    .rational_curve()
}

/// Exact range of distance from every point of a circle to a sphere center.
/// A nonconcentric circular section is allowed; endpoint samples alone
/// cannot determine the radial extremum.
pub(super) fn circle_on_sphere(
    circle: brep::CircleSupport,
    center: [f64; 3],
    radius: f64,
    tolerance_mm: f64,
) -> bool {
    let delta = sub(circle.center_mm, center);
    let height = dot(delta, circle.normal);
    let radial = norm(sub(delta, mul(circle.normal, height)));
    let inner = height.hypot(circle.radius_mm - radial);
    let outer = height.hypot(circle.radius_mm + radial);
    (inner - radius).abs().max((outer - radius).abs()) <= tolerance_mm
}

/// Rotating a circle chart through the acute angle between normals moves
/// every point by at most sqrt(2)*radius*sin(angle). This bound follows
/// from 2*sin(angle/2) <= sqrt(2)*sin(angle) for 0 <= angle <= pi/2.
fn plane_rotation_bound(radius: f64, first: [f64; 3], second: [f64; 3]) -> f64 {
    std::f64::consts::SQRT_2 * radius * norm(cross(first, second))
}

/// Compare against an exact coaxial parallel or meridian of the ring torus.
/// The distance-to-tube-center-circle function is 1-Lipschitz; translating
/// the center and rotating the chart have additive global error bounds.
/// Unlike the conservative quartic coefficient test, this handles small
/// quantization errors at tangent parallels without losing tightness.
fn circle_on_torus(
    circle: brep::CircleSupport,
    center: [f64; 3],
    axis: [f64; 3],
    major: f64,
    minor: f64,
    tolerance_mm: f64,
) -> bool {
    if !(major > minor && minor > POINT_Q_MM) {
        return false;
    }
    let delta = sub(circle.center_mm, center);
    let height = dot(delta, axis);
    let radial = sub(delta, mul(axis, height));
    let radial_length = norm(radial);
    let parallel_error = radial_length
        + plane_rotation_bound(circle.radius_mm, circle.normal, axis)
        + ((circle.radius_mm - major).hypot(height) - minor).abs();
    if parallel_error <= tolerance_mm {
        return true;
    }
    normalize(radial, 0.).is_some_and(|direction| {
        let meridian_normal = cross(axis, direction);
        let meridian_error = (radial_length - major).hypot(height)
            + plane_rotation_bound(circle.radius_mm, circle.normal, meridian_normal)
            + (circle.radius_mm - minor).abs();
        meridian_error <= tolerance_mm
    })
}

pub(super) fn circle_on_curved_support(
    circle: brep::CircleSupport,
    support: &SupportLocusKey,
    tolerance_mm: f64,
) -> bool {
    let Some(normal) = normalize(circle.normal, 0.) else {
        return false;
    };
    if !circle.radius_mm.is_finite() || circle.radius_mm <= POINT_Q_MM {
        return false;
    }
    let circle = brep::CircleSupport { normal, ..circle };
    match support {
        SupportLocusKey::Sphere {
            center_mm,
            radius_mm,
        } => decode(*center_mm)
            .zip(dequantize_scalar(*radius_mm))
            .is_some_and(|(center, radius)| circle_on_sphere(circle, center, radius, tolerance_mm)),
        SupportLocusKey::Torus {
            center_mm,
            axis,
            major_radius_mm,
            minor_radius_mm,
        } => {
            let torus = || {
                Some((
                    decode(*center_mm)?,
                    normalize(dequantize_vector(*axis, DIRECTION_Q)?, 0.)?,
                    dequantize_scalar(*major_radius_mm)?,
                    dequantize_scalar(*minor_radius_mm)?,
                ))
            };
            if torus().is_some_and(|(center, axis, major, minor)| {
                circle_on_torus(circle, center, axis, major, minor, tolerance_mm)
            }) {
                return true;
            }
            analytic_support(support)
                .zip(full_circle(circle))
                .is_some_and(|(support, curve)| {
                    certify_nurbs_curve_on_support(&curve, support, tolerance_mm).is_proven()
                })
        }
        _ => false,
    }
}

fn on_circle(p: [f64; 3], circle: brep::CircleSupport, tolerance_mm: f64) -> bool {
    let delta = sub(p, circle.center_mm);
    let axial = dot(delta, circle.normal);
    let radial = norm(sub(delta, mul(circle.normal, axial)));
    axial.hypot(radial - circle.radius_mm) <= tolerance_mm
}
/// The trimmed literal line joins the two endpoint projections. Matching
/// those projections at equal segment fraction bounds the complete locus.
pub(super) fn literal_line_fit(edge: &EdgeGeometry, line: brep::LineSupport) -> Option<f64> {
    let direction = normalize(line.direction, 0.0)?;
    [edge.start, edge.end]
        .into_iter()
        .try_fold(0.0_f64, |bound, p| {
            let residual = point_to_unit_line_distance(decode(p)?, line.origin_mm, direction);
            Some(bound.max(residual))
        })
}

/// Fit a *finite* source segment to one exact straight ruling. For planes
/// its affine orthogonal projection is enough. On a cylinder or cone, both
/// endpoint images use one common radial ray and the original axial
/// stations. Their affine correspondence bounds the entire interval, not
/// only the two point-to-surface distances. An infinite-line angular
/// mismatch has no independent physical significance on a bounded edge.
pub(super) fn straight_segment_support_fit(
    ends: [PointKey; 2],
    locus: &SupportLocusKey,
    tolerance_mm: f64,
) -> Option<f64> {
    if ends[0] == ends[1] {
        return None;
    }
    if let SupportLocusKey::SplineStrip { strip } = locus {
        return super::spline_strip::generator_segment_fit(ends, strip, tolerance_mm);
    }
    let points = [decode(ends[0])?, decode(ends[1])?];
    let support = analytic_support(locus)?;
    let fit = match support {
        AnalyticSupport::Plane { origin, normal } => {
            let origin: [f64; 3] = origin.into();
            let normal: [f64; 3] = normal.into();
            points
                .map(|p| dot(sub(p, origin), normal).abs())
                .into_iter()
                .reduce(f64::max)?
        }
        AnalyticSupport::Cylinder {
            origin,
            axis,
            radius,
        } => ruling_segment_fit(points, origin.into(), axis.into(), |_| Some(radius))?,
        AnalyticSupport::Cone {
            apex,
            axis,
            slope,
            positive_nappe,
        } => {
            let axis: [f64; 3] = axis.into();
            let axis = if positive_nappe { axis } else { mul(axis, -1.) };
            ruling_segment_fit(points, apex.into(), axis, |height| {
                (height > 0. && slope > 0.).then_some(height * slope)
            })?
        }
        AnalyticSupport::Sphere { .. } | AnalyticSupport::Torus { .. } => return None,
    };
    (fit.is_finite() && fit <= tolerance_mm).then_some(fit)
}

/// Compare equal axial stations of one exact ruling and the actual chord.
/// The difference is affine, so the endpoint maximum is a global bound.
fn ruling_segment_fit(
    points: [[f64; 3]; 2],
    origin: [f64; 3],
    axis: [f64; 3],
    radius_at: impl Fn(f64) -> Option<f64>,
) -> Option<f64> {
    let relative = points.map(|p| sub(p, origin));
    let heights = relative.map(|p| dot(p, axis));
    let radial = std::array::from_fn::<_, 2, _>(|i| sub(relative[i], mul(axis, heights[i])));
    let ray = normalize(add(radial[0], radial[1]), 0.)?;
    let radii = [radius_at(heights[0])?, radius_at(heights[1])?];
    if radii.into_iter().any(|r| !r.is_finite() || r <= 0.)
        || heights[0].total_cmp(&heights[1]).is_eq()
        || radial.into_iter().any(|p| dot(p, ray) <= 0.)
    {
        return None;
    }
    Some(distance(radial[0], mul(ray, radii[0])).max(distance(radial[1], mul(ray, radii[1]))))
}

fn chord_incidence_fit(
    edge: &EdgeGeometry,
    loci: &[SupportLocusKey; 2],
    tolerance_mm: f64,
) -> Option<f64> {
    loci.iter().try_fold(0.0_f64, |fit, locus| {
        Some(fit.max(straight_segment_support_fit(
            [edge.start, edge.end],
            locus,
            tolerance_mm,
        )?))
    })
}

fn positive_angle(start: [f64; 3], end: [f64; 3], normal: [f64; 3]) -> f64 {
    dot(normal, cross(start, end))
        .atan2(dot(start, end))
        .rem_euclid(TAU)
}

fn stable_radial_direction(axis: [f64; 3]) -> Option<[f64; 3]> {
    let index = (0..3).min_by(|&a, &b| axis[a].abs().total_cmp(&axis[b].abs()))?;
    let basis = std::array::from_fn(|i| if i == index { 1.0 } else { 0.0 });
    normalize(sub(basis, mul(axis, dot(basis, axis))), 0.0)
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Arc {
    start: PointKey,
    end: PointKey,
    sweep: f64,
    fit_mm: f64,
}

pub(super) enum BoundedEdge {
    Line,
    Circle(CircleLocusKey, Arc),
    CylinderSection(Arc),
    CylinderIntersection(CylinderIntersectionKey, Arc),
    TorusSection(bool, Arc),
    Spline(super::spline_strip::ProfilePiece),
}

/// Compare the curve's actual parameter endpoints to the authored directed
/// topological edge. Geometric proximity does not determine orientation.
fn directed_curve_endpoints(
    edge: &EdgeGeometry,
    curve: &NurbsCurve<Vector4>,
    tolerance_mm: f64,
) -> Option<()> {
    let mut actual = [curve.front(), curve.back()];
    if !edge.parameter_forward {
        actual.reverse();
    }
    let vertices = [decode(edge.start)?, decode(edge.end)?];
    actual
        .into_iter()
        .zip(vertices)
        .all(|(p, q)| distance([p.x, p.y, p.z], q) <= tolerance_mm)
        .then_some(())
}

fn signed_angle(a: [f64; 3], b: [f64; 3], normal: [f64; 3]) -> f64 {
    dot(normal, cross(a, b)).atan2(dot(a, b))
}

/// Distance of a positive angular interval from the interval determined by
/// the actual oriented topological endpoints. Register both end angles
/// together, so proximity cannot exchange a short arc with its complement.
fn angular_trim_deviation(
    center: [f64; 3],
    normal: [f64; 3],
    radius: f64,
    actual_start: Point3,
    sweep: f64,
    ends: [PointKey; 2],
) -> Option<f64> {
    let ray = |p: [f64; 3]| {
        let v = sub(p, center);
        normalize(sub(v, mul(normal, dot(v, normal))), 0.0)
    };
    let from = ray([actual_start.x, actual_start.y, actual_start.z])?;
    let first = ray(decode(ends[0])?)?;
    let last = ray(decode(ends[1])?)?;
    let expected = if ends[0] == ends[1] {
        TAU
    } else {
        positive_angle(first, last, normal)
    };
    if expected <= 0.0 {
        return None;
    }
    let start_shift = signed_angle(from, first, normal);
    let end_shift = start_shift + expected - sweep;
    let angle = start_shift.abs().max(end_shift.abs());
    if angle >= std::f64::consts::PI {
        return None;
    }
    Some(2.0 * radius * (angle * 0.5).sin())
}

fn circle_arc(
    edge: &EdgeGeometry,
    circle: brep::CircleSupport,
    spline: Option<&NurbsCurve<Vector4>>,
    loci: &[SupportLocusKey; 2],
    cells: &mut BoundaryProofContext,
) -> Option<BoundedEdge> {
    let tolerance_mm = cells.tolerance_mm();
    if !circle.radius_mm.is_finite() || circle.radius_mm <= POINT_Q_MM {
        return None;
    }
    let raw_normal = normalize(circle.normal, 0.)?;
    let (normal, normal_key) = canonical_boundary_direction(raw_normal)?;
    let circle = brep::CircleSupport { normal, ..circle };
    if !loci
        .iter()
        .all(|locus| circle_lies_on_support(circle, locus, tolerance_mm))
    {
        return None;
    }
    let start = decode(edge.start)?;
    let end = decode(edge.end)?;
    if !on_circle(start, circle, tolerance_mm) || !on_circle(end, circle, tolerance_mm) {
        return None;
    }
    let tol_rad = tolerance_mm / circle.radius_mm;
    let mut ends = [edge.start, edge.end];
    let (sweep, fit_mm) = if let Some(spline) = spline {
        let frame = CircularArcFrame::new(
            point(circle.center_mm),
            vector(normal),
            circle.radius_mm,
            point(start),
            tolerance_mm,
        )?;
        directed_curve_endpoints(edge, spline, tolerance_mm)?;
        let coverage = certify_circular_arc_coverage(spline, frame)?;
        if coverage.forward != edge.parameter_forward {
            ends.reverse();
        }
        let from = frame.point(coverage.start_rad);
        let angular_error = angular_trim_deviation(
            circle.center_mm,
            normal,
            circle.radius_mm,
            from,
            coverage.sweep_rad,
            ends,
        )?;
        (
            coverage.sweep_rad,
            coverage.max_deviation_mm + angular_error,
        )
    } else {
        if edge.parameter_forward != (dot(raw_normal, normal) > 0.) {
            ends.reverse();
        }
        let sweep = if edge.start == edge.end {
            if edge.start_vertex != edge.end_vertex {
                return None;
            }
            TAU
        } else {
            positive_angle(
                sub(decode(ends[0])?, circle.center_mm),
                sub(decode(ends[1])?, circle.center_mm),
                normal,
            )
        };
        (sweep, 0.0)
    };
    if !sweep.is_finite()
        || sweep <= 0.0
        || sweep > TAU + tol_rad
        || (ends[0] == ends[1] && (sweep - TAU).abs() > tol_rad)
        || (ends[0] != ends[1] && sweep >= TAU)
    {
        return None;
    }
    cells.record_direction(normal_key, normal);
    let locus = CircleLocusKey {
        center_mm: cells.point(circle.center_mm)?,
        radius_mm: cells.scalar(CellKind::Radius, circle.radius_mm)?,
        normal: normal_key,
    };
    cells.record_circle_fit(&locus, fit_mm)?;
    Some(BoundedEdge::Circle(
        locus,
        Arc {
            start: ends[0],
            end: ends[1],
            sweep,
            fit_mm,
        },
    ))
}

/// The axial projection of a nonparallel plane/cylinder intersection
/// is bijective onto its circle. Establish full physical plane incidence
/// and full cylindrical/angular coverage independently. Bernstein control
/// rays are measured in the transverse chart of the actual rational curve,
/// without sampling, refitting or allocating a projected curve.
struct CylinderSectionChart {
    origin: [f64; 3],
    axis: [f64; 3],
    radius: f64,
    plane_origin: [f64; 3],
    plane_normal: [f64; 3],
}

impl CylinderSectionChart {
    fn new(loci: &[SupportLocusKey; 2]) -> Option<Self> {
        let (normal, offset, axis, closest, radius) = match (&loci[0], &loci[1]) {
            (
                SupportLocusKey::Plane { normal, offset_mm },
                SupportLocusKey::Cylinder {
                    axis,
                    closest_mm,
                    radius_mm,
                },
            )
            | (
                SupportLocusKey::Cylinder {
                    axis,
                    closest_mm,
                    radius_mm,
                },
                SupportLocusKey::Plane { normal, offset_mm },
            ) => (*normal, *offset_mm, *axis, *closest_mm, *radius_mm),
            _ => return None,
        };
        let plane = dequantize_vector(normal, DIRECTION_Q)?;
        let plane_normal = normalize(plane, 0.)?;
        let axis = normalize(dequantize_vector(axis, DIRECTION_Q)?, 0.)?;
        // Transverse sections already have a true circle certificate;
        // axial planes can intersect the cylinder in one or two lines.
        if dot(plane_normal, axis).abs() <= 4. * DIRECTION_Q
            || norm(cross(plane_normal, axis)) <= 4. * DIRECTION_Q
        {
            return None;
        }
        let radius = dequantize_scalar(radius)?;
        if radius <= POINT_Q_MM {
            return None;
        }
        Some(Self {
            origin: decode(closest)?,
            axis,
            radius,
            plane_origin: mul(plane, dequantize_scalar(offset)? / dot(plane, plane)),
            plane_normal,
        })
    }

    fn project(&self, p: [f64; 3]) -> [f64; 3] {
        let delta = sub(p, self.origin);
        sub(delta, mul(self.axis, dot(delta, self.axis)))
    }

    fn on_section(&self, p: [f64; 3], tolerance_mm: f64) -> bool {
        dot(sub(p, self.plane_origin), self.plane_normal).abs() <= tolerance_mm
            && (norm(self.project(p)) - self.radius).abs() <= tolerance_mm
    }

    fn certify(
        &self,
        edge: &EdgeGeometry,
        curve: &NurbsCurve<Vector4>,
        tolerance_mm: f64,
    ) -> Option<Arc> {
        let plane = AnalyticSupport::Plane {
            origin: point(self.plane_origin),
            normal: vector(self.plane_normal),
        };
        let plane_error =
            certify_nurbs_curve_on_support(curve, plane, tolerance_mm).deviation_mm()?;
        let start = decode(edge.start)?;
        let end = decode(edge.end)?;
        if !self.on_section(start, tolerance_mm) || !self.on_section(end, tolerance_mm) {
            return None;
        }
        directed_curve_endpoints(edge, curve, tolerance_mm)?;
        let projected_start = add(self.origin, self.project(start));
        let projected_end = add(self.origin, self.project(end));
        let frame = CircularArcFrame::new(
            point(self.origin),
            vector(self.axis),
            self.radius,
            point(projected_start),
            tolerance_mm,
        )?;
        let cover = certify_cylindrical_arc_coverage(curve, frame)?;
        let mut ends = [edge.start, edge.end];
        if cover.forward != edge.parameter_forward {
            ends.reverse();
        }
        let from = frame.point(cover.start_rad);
        let to = frame.point(cover.start_rad + cover.sweep_rad);
        let [first, last] = if cover.forward == edge.parameter_forward {
            [projected_start, projected_end]
        } else {
            [projected_end, projected_start]
        };
        if distance([from.x, from.y, from.z], first) > tolerance_mm
            || distance([to.x, to.y, to.z], last) > tolerance_mm
        {
            return None;
        }
        let tol = tolerance_mm / self.radius;
        let sweep = cover.sweep_rad;
        if !sweep.is_finite()
            || sweep <= 0.0
            || sweep > TAU + tol
            || (ends[0] == ends[1] && (sweep - TAU).abs() > tol)
            || (ends[0] != ends[1] && sweep >= TAU)
            || (ends[0] == ends[1] && edge.start_vertex != edge.end_vertex)
        {
            return None;
        }
        let axial_cosine = dot(self.plane_normal, self.axis).abs();
        let radial_error = cover.max_deviation_mm;
        let axial_error = norm(cross(self.plane_normal, self.axis))
            .mul_add(radial_error, plane_error)
            / axial_cosine;
        let angular_error =
            angular_trim_deviation(self.origin, self.axis, self.radius, from, sweep, ends)?
                / axial_cosine;
        let fit_mm = radial_error.hypot(axial_error) + angular_error;
        if !fit_mm.is_finite() || fit_mm > tolerance_mm {
            return None;
        }
        Some(Arc {
            start: ends[0],
            end: ends[1],
            sweep,
            fit_mm,
        })
    }
}

/// The lifted circular chart is an ellipse C + U cos(theta) + V sin(theta).
/// Compare at a common normalized angular fraction, including the oblique
/// projection's condition number instead of comparing just the cylinders.
struct EllipseArc {
    center: [f64; 3],
    cosine: [f64; 3],
    sine: [f64; 3],
    sweep: f64,
}

impl CylinderSectionChart {
    fn registered_ellipse(
        &self,
        ends: Option<[PointKey; 2]>,
        reference: [f64; 3],
    ) -> Option<EllipseArc> {
        let (radial, sweep) = if let Some([start, end]) = ends {
            let start = self.project(decode(start)?);
            let end = self.project(decode(end)?);
            (
                normalize(start, 0.0)?,
                positive_angle(start, end, self.axis),
            )
        } else {
            (
                normalize(
                    sub(reference, mul(self.axis, dot(reference, self.axis))),
                    0.0,
                )?,
                TAU,
            )
        };
        if sweep <= 0.0 {
            return None;
        }
        let cosine = dot(self.plane_normal, self.axis);
        let lift = |v| {
            mul(
                sub(v, mul(self.axis, dot(self.plane_normal, v) / cosine)),
                self.radius,
            )
        };
        Some(EllipseArc {
            center: add(
                self.origin,
                mul(
                    self.axis,
                    dot(self.plane_normal, sub(self.plane_origin, self.origin)) / cosine,
                ),
            ),
            cosine: lift(radial),
            sine: lift(cross(self.axis, radial)),
            sweep,
        })
    }
}

fn section_chart(key: &BoundaryChainKey) -> Option<(CylinderSectionChart, Option<[PointKey; 2]>)> {
    let BoundaryChainKey::CylinderSection {
        supports,
        endpoints_mm,
    } = key
    else {
        return None;
    };
    Some((
        CylinderSectionChart::new(&supports.each_ref().map(support_locus_key))?,
        *endpoints_mm,
    ))
}

pub(super) fn section_correspondence(
    target: &BoundaryChainKey,
    source: &BoundaryChainKey,
) -> Option<f64> {
    if target == source {
        return Some(0.0);
    }
    let (a, ea) = section_chart(target)?;
    let (b, eb) = section_chart(source)?;
    ellipse_correspondence(&a, ea, &b, eb)
}

fn ellipse_correspondence(
    a: &CylinderSectionChart,
    ea: Option<[PointKey; 2]>,
    b: &CylinderSectionChart,
    eb: Option<[PointKey; 2]>,
) -> Option<f64> {
    let reference = stable_radial_direction(a.axis)?;
    let a = a.registered_ellipse(ea, reference)?;
    let b = b.registered_ellipse(eb, reference)?;
    let frame = norm(sub(a.cosine, b.cosine)).hypot(norm(sub(a.sine, b.sine)));
    let angle = (a.sweep - b.sweep).abs().min(2.0);
    let extent = norm(b.cosine).hypot(norm(b.sine));
    let bound = extent.mul_add(angle, distance(a.center, b.center) + frame);
    bound.is_finite().then_some(bound)
}

/// A tube cylinder tangent to the circular spine of a torus can share a
/// meridian circle. Its center is the projection of the torus center onto
/// the cylinder axis. This only proposes a locus: both carrier incidences,
/// the rational arc, its endpoints and directed coverage still need proof.
fn tube_meridian_proposal(loci: &[SupportLocusKey; 2]) -> Option<([f64; 3], [f64; 3], f64)> {
    let (axis, closest, radius, center, torus_axis) = match loci {
        [
            SupportLocusKey::Cylinder {
                axis,
                closest_mm,
                radius_mm,
            },
            SupportLocusKey::Torus {
                center_mm,
                axis: torus_axis,
                ..
            },
        ]
        | [
            SupportLocusKey::Torus {
                center_mm,
                axis: torus_axis,
                ..
            },
            SupportLocusKey::Cylinder {
                axis,
                closest_mm,
                radius_mm,
            },
        ] => (axis, closest_mm, radius_mm, center_mm, torus_axis),
        _ => return None,
    };
    let axis = normalize(dequantize_vector(*axis, DIRECTION_Q)?, 0.)?;
    let torus_axis = normalize(dequantize_vector(*torus_axis, DIRECTION_Q)?, 0.)?;
    if dot(axis, torus_axis).abs() > 4.0 * DIRECTION_Q {
        return None;
    }
    let origin = decode(*closest)?;
    let center = add(origin, mul(axis, dot(sub(decode(*center)?, origin), axis)));
    Some((center, axis, dequantize_scalar(*radius)?))
}

/// A declared nonsimple curve may still be proved to traverse this
/// ellipse exactly once. No general curve recognition relies on this path.
pub(super) fn certify_flagged_angular_section(
    edge: &EdgeGeometry,
    curve: &CurveSupport,
    loci: &[SupportLocusKey; 2],
    tolerance_mm: f64,
) -> Option<BoundedEdge> {
    let CurveSupport::BSpline(spline) = curve else {
        return None;
    };
    let rational = spline.rational_curve()?;
    CylinderSectionChart::new(loci)
        .and_then(|chart| chart.certify(edge, &rational, tolerance_mm))
        .map(BoundedEdge::CylinderSection)
        .or_else(|| certify_crossing_cylinders(edge, &rational, loci, tolerance_mm))
        .or_else(|| certify_torus_section(edge, &rational, loci, tolerance_mm))
}

pub(super) fn classify(
    edge: &EdgeGeometry,
    curve: &CurveSupport,
    loci: &[SupportLocusKey; 2],
    cells: &mut BoundaryProofContext,
) -> Option<BoundedEdge> {
    let tolerance_mm = cells.tolerance_mm();
    if !support_pair_can_intersect(loci, tolerance_mm) {
        return None;
    }
    match curve {
        CurveSupport::Line(line) => {
            let direction = normalize(line.direction, 0.)?;
            if dot(sub(decode(edge.end)?, decode(edge.start)?), direction) == 0. {
                return None;
            }
            let fit = literal_line_fit(edge, *line)?;
            if fit + chord_incidence_fit(edge, loci, tolerance_mm)? > tolerance_mm {
                return None;
            }
            // Incidence qualifies the edge on its carriers. The line witness
            // measures only its displacement from the chord; adding incidence
            // here would charge a separate carrier fit against curve matching.
            cells.record_line_fit([edge.start, edge.end], fit)?;
            Some(BoundedEdge::Line)
        }
        CurveSupport::Circle(circle) => {
            if torus_sections::chart(loci).is_some() {
                let rational = bounded_literal_circle(edge, *circle, tolerance_mm)?;
                return certify_torus_section(edge, &rational, loci, tolerance_mm);
            }
            circle_arc(edge, *circle, None, loci, cells)
        }
        CurveSupport::BSpline(spline) => {
            let rational = spline.rational_curve()?;
            // The authored strip provides a bounded curve association. Do
            // not erase it merely because a different curve family also fits
            // inside the physical error budget.
            if let Some(key) = super::spline_strip::certified_edge(edge, spline, loci, tolerance_mm)
            {
                return Some(BoundedEdge::Spline(key));
            }
            if let Some(arc) = CylinderSectionChart::new(loci)
                .and_then(|chart| chart.certify(edge, &rational, tolerance_mm))
            {
                return Some(BoundedEdge::CylinderSection(arc));
            }
            if let Some(intersection) =
                certify_crossing_cylinders(edge, &rational, loci, tolerance_mm)
            {
                return Some(intersection);
            }
            if torus_sections::chart(loci).is_some() {
                return certify_torus_section(edge, &rational, loci, tolerance_mm);
            }
            let proposed = circle_section_of_plane_and_support(&loci[0], &loci[1])
                .or_else(|| circle_section_of_plane_and_support(&loci[1], &loci[0]))
                .or_else(|| tube_meridian_proposal(loci))
                .and_then(|(center, normal, radius)| {
                    Some(brep::CircleSupport {
                        center_mm: center,
                        normal,
                        radius_mm: radius,
                        x_direction: normalize(sub(decode(edge.start)?, center), 0.)?,
                    })
                });
            // The incident carriers determine a canonical curved locus.
            // Prefer a complete certificate on that locus before admitting a
            // straight approximation: a small piece of a curved intersection
            // may also be within tolerance of a chord, but choosing the chord
            // would make normalization depend on the source edge partition.
            if let Some(arc) =
                proposed.and_then(|circle| circle_arc(edge, circle, Some(&rational), loci, cells))
            {
                return Some(arc);
            }
            if bspline_line_support(spline, tolerance_mm).is_some()
                && let Some(incidence) = chord_incidence_fit(edge, loci, tolerance_mm)
                && let Some(bound) = bound_nurbs_segment_locus(
                    &rational,
                    point(decode(edge.start)?),
                    point(decode(edge.end)?),
                    tolerance_mm - incidence,
                )
                && bound + incidence <= tolerance_mm
                && cells
                    .record_line_fit([edge.start, edge.end], bound)
                    .is_some()
            {
                return Some(BoundedEdge::Line);
            }
            circle_arc(
                edge,
                crate::circular_edges::propose_spline_circle(&rational, tolerance_mm)?,
                Some(&rational),
                loci,
                cells,
            )
        }
        CurveSupport::Other { .. } => None,
    }
}

/// Directed chains retain arc choice, unlike sorted endpoint pairs. Reject
/// branch, repeated coverage and winding beyond one full revolution.
pub(super) fn normalize_arcs(
    supports: &[OrientedSupportKey; 2],
    locus: &CircleLocusKey,
    arcs: &[Arc],
    tolerance_mm: f64,
) -> Result<Vec<BoundaryChainKey>, String> {
    let radius = dequantize_scalar(locus.radius_mm).ok_or("invalid circle radius")?;
    let tol = tolerance_mm / radius;
    let center = decode(locus.center_mm).ok_or("invalid circle center")?;
    let normal = normalize(
        dequantize_vector(locus.normal, DIRECTION_Q).ok_or("invalid circle normal")?,
        0.,
    )
    .ok_or("invalid circle direction")?;
    normalize_angular_chains(arcs, tol, normal, |p| {
        let delta = sub(p, center);
        sub(delta, mul(normal, dot(delta, normal)))
    })
    .map(|chains| {
        chains
            .into_iter()
            .map(|chain| BoundaryChainKey::Circular {
                supports: supports.clone(),
                locus: locus.clone(),
                endpoints_mm: chain.endpoints_mm,
            })
            .collect()
    })
}

pub(super) fn normalize_cylinder_sections(
    supports: &[OrientedSupportKey; 2],
    arcs: &[Arc],
    cells: &mut BoundaryProofContext,
) -> Result<Vec<BoundaryChainKey>, String> {
    let chart = CylinderSectionChart::new(&supports.each_ref().map(support_locus_key))
        .ok_or("invalid oblique cylinder section")?;
    normalize_angular_chains(arcs, cells.tolerance_mm() / chart.radius, chart.axis, |p| {
        chart.project(p)
    })?
    .into_iter()
    .map(|chain| {
        cells
            .record_chain_fit(
                BoundaryChainKey::CylinderSection {
                    supports: supports.clone(),
                    endpoints_mm: chain.endpoints_mm,
                },
                chain.fit_mm,
            )
            .ok_or_else(|| "invalid section fit".into())
    })
    .collect()
}

/// Chain topology stays in physical 3-D coordinates; only angular coverage
/// is evaluated in a transverse chart. This preserves actual boundary
/// vertices and rejects repeated coverage regardless of curve subdivision.
struct AngularChain {
    endpoints_mm: Option<[PointKey; 2]>,
    fit_mm: f64,
}

fn registered_sweep(
    arc: Arc,
    tolerance_rad: f64,
    normal: [f64; 3],
    radial: &impl Fn([f64; 3]) -> [f64; 3],
) -> Result<f64, String> {
    let expected = if arc.start == arc.end {
        TAU
    } else {
        positive_angle(
            radial(decode(arc.start).ok_or("invalid arc start")?),
            radial(decode(arc.end).ok_or("invalid arc end")?),
            normal,
        )
    };
    if expected <= 0.0 || (expected - arc.sweep).abs() > tolerance_rad.min(std::f64::consts::PI) {
        return Err("unregistered directed arc".into());
    }
    Ok(expected)
}

fn normalize_angular_chains(
    arcs: &[Arc],
    tol: f64,
    normal: [f64; 3],
    radial: impl Fn([f64; 3]) -> [f64; 3],
) -> Result<Vec<AngularChain>, String> {
    let angular_roundoff = arcs
        .iter()
        .fold(0.0, |sum, _| (64.0 * f64::EPSILON).mul_add(TAU, sum));
    let mut outgoing = BTreeMap::new();
    let mut incoming = BTreeSet::new();
    for (i, arc) in arcs.iter().enumerate() {
        if outgoing.insert(arc.start, i).is_some() || !incoming.insert(arc.end) {
            return Err("circular boundary branches or overlaps at endpoint".into());
        }
    }
    // Open chains first, so partition vertices never become endpoints.
    let mut seeds = (0..arcs.len()).collect::<Vec<_>>();
    seeds.sort_by_key(|&i| incoming.contains(&arcs[i].start));
    let mut visited = BTreeSet::new();
    let mut result = Vec::new();
    let mut intervals = Vec::new();
    let angle_origin = arcs
        .first()
        .and_then(|arc| decode(arc.start))
        .ok_or("empty circle group")?;
    for seed in seeds {
        if visited.contains(&seed) {
            continue;
        }
        let start = arcs[seed].start;
        let mut current = seed;
        let mut total = 0.;
        let mut fit_mm = 0.0_f64;
        let end = loop {
            if !visited.insert(current) {
                return Err("repeated circular boundary".into());
            }
            let arc = arcs[current];
            fit_mm = fit_mm.max(arc.fit_mm);
            let expected = registered_sweep(arc, tol, normal, &radial)?;
            total += expected;
            if total > TAU + angular_roundoff {
                return Err("circular boundary winds more than once".into());
            }
            if arc.end == start {
                break arc.end;
            }
            let Some(&next) = outgoing.get(&arc.end) else {
                break arc.end;
            };
            current = next;
        };
        let endpoints_mm = if start == end {
            if (total - TAU).abs() > angular_roundoff {
                return Err("incomplete circular cycle".into());
            }
            None
        } else {
            let expected = positive_angle(
                radial(decode(start).ok_or("invalid arc start")?),
                radial(decode(end).ok_or("invalid arc end")?),
                normal,
            );
            if (total - expected).abs() > angular_roundoff {
                return Err("inconsistent directed circular arc coverage".into());
            }
            Some([start, end])
        };
        if endpoints_mm.is_none() {
            // A certified complete revolution has one interval, even if
            // its accumulated span sweep exceeds TAU by roundoff.
            intervals.push((0.0, TAU));
        } else {
            let mut from = positive_angle(
                radial(angle_origin),
                radial(decode(start).ok_or("invalid arc start")?),
                normal,
            );
            if TAU - from <= angular_roundoff {
                from = 0.0;
            }
            let to = from + total;
            intervals.push((from, to.min(TAU)));
            if to > TAU + angular_roundoff {
                intervals.push((0.0, to - TAU));
            }
        }
        result.push(AngularChain {
            endpoints_mm,
            fit_mm,
        });
    }
    intervals.sort_by(|a, b| a.0.total_cmp(&b.0));
    if intervals
        .windows(2)
        .any(|pair| pair[0].1 > pair[1].0 + angular_roundoff)
    {
        return Err("overlapping circular boundary coverage".into());
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use monstertruck_io::step::load::StepModelSpace;

    use super::super::point_key;
    use super::*;
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
    const Z: [i64; 3] = [0, 0, 10_000_000_000];
    const R: i64 = 10_000_000;

    fn plane() -> OrientedSupportKey {
        OrientedSupportKey::Plane {
            normal: Z,
            offset_mm: 0,
            outward_positive: true,
        }
    }
    fn sphere() -> OrientedSupportKey {
        OrientedSupportKey::Sphere {
            center_mm: [0; 3],
            radius_mm: R,
            radial_outward: true,
        }
    }
    fn unit_circle() -> brep::CircleSupport {
        brep::CircleSupport {
            center_mm: [0.; 3],
            normal: [0., 0., 1.],
            x_direction: [1., 0., 0.],
            radius_mm: 1.,
        }
    }
    fn edge(
        start: PointKey,
        end: PointKey,
        parameter_forward: bool,
        curve: CurveSupport,
    ) -> EdgeGeometry {
        EdgeGeometry {
            points_mm: [
                decode(start).expect("test start"),
                decode(end).expect("test end"),
            ],
            start,
            end,
            start_vertex: 1,
            end_vertex: 2,
            parameter_forward,
            curve_id: 10,
            support: curve,
        }
    }
    fn arc(start: PointKey, end: PointKey, forward: bool) -> anyhow::Result<(CircleLocusKey, Arc)> {
        let curve = CurveSupport::Circle(unit_circle());
        let edge = edge(start, end, forward, curve.clone());
        let loci = [support_locus_key(&plane()), support_locus_key(&sphere())];
        let Some(BoundedEdge::Circle(locus, arc)) =
            classify(&edge, &curve, &loci, &mut BoundaryProofContext::default())
        else {
            anyhow::bail!("expected certified circular arc")
        };
        Ok((locus, arc))
    }

    #[test]
    fn complementary_arcs_are_distinct_and_recharting_preserves_arc() -> anyhow::Result<()> {
        let supports = [plane(), sphere()];
        let start = [R, 0, 0];
        let end = [0, R, 0];
        let (locus, short) = arc(start, end, true)?;
        let (_, long) = arc(start, end, false)?;
        let (_, reversed) = arc(end, start, false)?;
        let signature = |arc| {
            normalize_arcs(
                &supports,
                &locus,
                &[arc],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
            )
        };
        assert_eq!(signature(short), signature(reversed));
        assert_ne!(signature(short), signature(long));
        assert!((short.sweep - FRAC_PI_2).abs() < TOL);
        assert!((long.sweep - (TAU - FRAC_PI_2)).abs() < TOL);
        Ok(())
    }

    #[test]
    fn directed_circle_chain_ignores_partitions_but_rejects_overlaps() -> anyhow::Result<()> {
        let supports = [plane(), sphere()];
        let start = [R, 0, 0];
        let middle = [0, R, 0];
        let end = [-R, 0, 0];
        let (locus, half) = arc(start, end, true)?;
        let (_, first) = arc(start, middle, true)?;
        let (_, second) = arc(middle, end, true)?;
        let (_, other_half) = arc(end, start, true)?;
        assert_eq!(
            normalize_arcs(
                &supports,
                &locus,
                &[half],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            ),
            normalize_arcs(
                &supports,
                &locus,
                &[second, first],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
        );
        let cycle = normalize_arcs(
            &supports,
            &locus,
            &[half, other_half],
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM,
        )
        .map_err(anyhow::Error::msg)?;
        let rounded = Arc {
            sweep: 4.0_f64.mul_add(f64::EPSILON, other_half.sweep),
            ..other_half
        };
        assert_eq!(
            normalize_arcs(
                &supports,
                &locus,
                &[half, rounded],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .map_err(anyhow::Error::msg)?,
            cycle
        );

        assert!(matches!(
            cycle.as_slice(),
            [BoundaryChainKey::Circular {
                endpoints_mm: None,
                ..
            }]
        ));
        assert!(
            normalize_arcs(
                &supports,
                &locus,
                &[half, first, second],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_err()
        );
        let (_, complement) = arc(middle, start, true)?;
        assert!(
            normalize_arcs(
                &supports,
                &locus,
                &[half, complement],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_err()
        );
        Ok(())
    }

    #[test]
    fn sphere_and_torus_circle_incidence_requires_whole_carrier() {
        let sphere = support_locus_key(&sphere());
        assert!(circle_on_curved_support(
            unit_circle(),
            &sphere,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(!circle_on_curved_support(
            brep::CircleSupport {
                center_mm: [0., 0., 0.01],
                ..unit_circle()
            },
            &sphere,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        let torus = SupportLocusKey::Torus {
            center_mm: [0; 3],
            axis: Z,
            major_radius_mm: 3 * R,
            minor_radius_mm: R,
        };
        let parallel = brep::CircleSupport {
            radius_mm: 3.,
            center_mm: [0., 0., 1.],
            ..unit_circle()
        };
        let meridian = brep::CircleSupport {
            center_mm: [3., 0., 0.],
            normal: [0., 1., 0.],
            ..unit_circle()
        };
        assert!(circle_on_curved_support(
            parallel,
            &torus,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(circle_on_curved_support(
            meridian,
            &torus,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(!circle_on_curved_support(
            brep::CircleSupport {
                radius_mm: 0.99,
                ..meridian
            },
            &torus,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        // Two distinct circular components of a torus-plane intersection:
        // identical oriented carrier pair cannot identify their loci.
        let inner = brep::CircleSupport {
            radius_mm: 2.,
            ..unit_circle()
        };
        let outer = brep::CircleSupport {
            radius_mm: 4.,
            ..unit_circle()
        };
        assert!(circle_on_curved_support(
            inner,
            &torus,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        assert!(circle_on_curved_support(
            outer,
            &torus,
            crate::boundary_proof::TEST_BOUNDARY_TOL_MM
        ));
        let loci = [support_locus_key(&plane()), torus];
        let classify_circle = |c: brep::CircleSupport| {
            let curve = CurveSupport::Circle(c);
            let mut edge = edge(
                point_key([c.radius_mm, 0., 0.]).unwrap_or_default(),
                point_key([c.radius_mm, 0., 0.]).unwrap_or_default(),
                true,
                curve.clone(),
            );
            edge.end_vertex = edge.start_vertex;
            match classify(&edge, &curve, &loci, &mut BoundaryProofContext::default()) {
                Some(BoundedEdge::Circle(key, _)) => Some(key),
                _ => None,
            }
        };
        let first = classify_circle(inner);
        let second = classify_circle(outer);
        assert!(first.is_some() && second.is_some());
        assert_ne!(first, second);
    }

    #[test]
    fn rational_tube_meridian_needs_full_arc_proof_in_both_carrier_orders() -> anyhow::Result<()> {
        let cylinder = SupportLocusKey::Cylinder {
            axis: [0, Z[2], 0],
            closest_mm: [5 * R, 0, 0],
            radius_mm: R / 2,
        };
        let torus = SupportLocusKey::Torus {
            center_mm: [0; 3],
            axis: Z,
            major_radius_mm: 5 * R,
            minor_radius_mm: R / 2,
        };
        for loci in [[cylinder.clone(), torus.clone()], [torus, cylinder]] {
            let classify_spline = |rise| -> anyhow::Result<bool> {
                let curve = CurveSupport::BSpline(BSplineSupport {
                    degree: 2,
                    control_points_mm: vec![[5.5, 0., 0.], [5.5, rise, 0.5], [5., 0., 0.5]],
                    knots: vec![0., 0., 0., 1., 1., 1.],
                    weights: Some(vec![1., FRAC_1_SQRT_2, 1.]),
                });
                let start = point_key([5.5, 0., 0.]).ok_or_else(|| anyhow::anyhow!("start"))?;
                let end = point_key([5., 0., 0.5]).ok_or_else(|| anyhow::anyhow!("end"))?;
                let edge = edge(start, end, true, curve.clone());
                let mut cells = BoundaryProofContext::new(1.0e-4, StepModelSpace::AUTHORED);
                Ok(matches!(
                    classify(&edge, &curve, &loci, &mut cells),
                    Some(BoundedEdge::Circle(_, _))
                ))
            };
            // Same endpoints and exact circular projection. Only the first
            // two arcs stay on the physical meridian within the full budget.
            assert!(classify_spline(0.)?);
            assert!(classify_spline(4.0e-5)?);
            assert!(!classify_spline(1.0e-2)?);
        }
        Ok(())
    }

    fn oblique_supports() -> [OrientedSupportKey; 2] {
        [
            OrientedSupportKey::Plane {
                normal: [-7_071_067_812, 0, 7_071_067_812],
                offset_mm: 0,
                outward_positive: true,
            },
            OrientedSupportKey::Cylinder {
                axis: Z,
                closest_mm: [0; 3],
                radius_mm: R,
                radial_outward: true,
            },
        ]
    }

    fn ellipse_arc(lo: f64, hi: f64) -> BSplineSupport {
        let point = |a: f64, r: f64| {
            let x = r * a.cos();
            [x, r * a.sin(), x]
        };
        let w = ((hi - lo) * 0.5).cos();
        BSplineSupport {
            degree: 2,
            control_points_mm: vec![
                point(lo, 1.),
                point(lo.midpoint(hi), w.recip()),
                point(hi, 1.),
            ],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1., w, 1.]),
        }
    }

    fn oblique_arc(lo: f64, hi: f64) -> anyhow::Result<Arc> {
        let spline = ellipse_arc(lo, hi);
        let start = point_key(
            *spline
                .control_points_mm
                .first()
                .ok_or_else(|| anyhow::anyhow!("no start"))?,
        )
        .ok_or_else(|| anyhow::anyhow!("invalid start"))?;
        let end = point_key(
            *spline
                .control_points_mm
                .last()
                .ok_or_else(|| anyhow::anyhow!("no end"))?,
        )
        .ok_or_else(|| anyhow::anyhow!("invalid end"))?;
        let curve = CurveSupport::BSpline(spline);
        let e = edge(start, end, true, curve.clone());
        let Some(BoundedEdge::CylinderSection(arc)) = classify(
            &e,
            &curve,
            &oblique_supports().each_ref().map(support_locus_key),
            &mut BoundaryProofContext::default(),
        ) else {
            anyhow::bail!("exact oblique ellipse rejected");
        };
        Ok(arc)
    }

    #[test]
    fn equal_radius_crossing_ellipse_branches_preserve_trim_partition() -> anyhow::Result<()> {
        let supports = [
            OrientedSupportKey::Cylinder {
                axis: Z,
                closest_mm: [0; 3],
                radius_mm: R,
                radial_outward: true,
            },
            OrientedSupportKey::Cylinder {
                axis: [10_000_000_000, 0, 0],
                closest_mm: [0; 3],
                radius_mm: R,
                radial_outward: true,
            },
        ];
        let loci = supports.each_ref().map(support_locus_key);
        let certify = |lo, hi, sign: f64| -> anyhow::Result<(CylinderIntersectionKey, Arc)> {
            let mut spline = ellipse_arc(lo, hi);
            for point in &mut spline.control_points_mm {
                point[2] *= sign;
            }
            let start = point_key(spline.control_points_mm[0])
                .ok_or_else(|| anyhow::anyhow!("invalid start"))?;
            let end = point_key(spline.control_points_mm[2])
                .ok_or_else(|| anyhow::anyhow!("invalid end"))?;
            let curve = CurveSupport::BSpline(spline);
            let e = edge(start, end, true, curve.clone());
            let Some(BoundedEdge::CylinderIntersection(key, arc)) =
                classify(&e, &curve, &loci, &mut BoundaryProofContext::default())
            else {
                anyhow::bail!("equal-radius branch not certified");
            };
            Ok((key, arc))
        };
        let (key, whole) = certify(0., FRAC_PI_2, 1.)?;
        let (a, first) = certify(0., FRAC_PI_2 * 0.5, 1.)?;
        let (b, second) = certify(FRAC_PI_2 * 0.5, FRAC_PI_2, 1.)?;
        let (r, reverse) = certify(FRAC_PI_2, 0., 1.)?;
        let (other, _) = certify(0., FRAC_PI_2, -1.)?;
        assert_eq!(key, a);
        assert_eq!(key, b);
        assert_eq!(key, r);
        assert_ne!(key, other);
        let normalize = |arcs: &[Arc]| {
            normalize_intersections(&supports, key, arcs, &mut BoundaryProofContext::default())
                .map_err(anyhow::Error::msg)
        };
        let expected = normalize(&[whole])?;
        assert_eq!(normalize(&[second, first])?, expected);
        assert_eq!(normalize(&[reverse])?, expected);
        assert!(normalize(&[whole, first, second]).is_err());
        Ok(())
    }

    #[test]
    fn oblique_ellipse_coverage_is_partition_independent() -> anyhow::Result<()> {
        let supports = oblique_supports();
        let whole = oblique_arc(0., FRAC_PI_2)?;
        let first = oblique_arc(0., FRAC_PI_2 * 0.5)?;
        let second = oblique_arc(FRAC_PI_2 * 0.5, FRAC_PI_2)?;
        let reversed = oblique_arc(FRAC_PI_2, 0.)?;
        let signature =
            normalize_cylinder_sections(&supports, &[whole], &mut BoundaryProofContext::default());
        assert_eq!(
            signature,
            normalize_cylinder_sections(
                &supports,
                &[second, first],
                &mut BoundaryProofContext::default()
            )
        );
        assert_eq!(
            signature,
            normalize_cylinder_sections(
                &supports,
                &[reversed],
                &mut BoundaryProofContext::default()
            )
        );
        assert!(signature.is_ok());
        assert!(
            normalize_cylinder_sections(
                &supports,
                &[whole, first, second],
                &mut BoundaryProofContext::default()
            )
            .is_err()
        );
        assert!(matches!(
            signature.map_err(anyhow::Error::msg)?.as_slice(),
            [BoundaryChainKey::CylinderSection {
                endpoints_mm: Some([[R, 0, R], [0, R, 0]]),
                ..
            }]
        ));
        let rest = [
            oblique_arc(FRAC_PI_2, PI)?,
            oblique_arc(PI, PI + FRAC_PI_2)?,
            oblique_arc(PI + FRAC_PI_2, TAU)?,
        ];
        assert!(matches!(
            normalize_cylinder_sections(
                &supports,
                &[whole, rest[0], rest[1], rest[2]],
                &mut BoundaryProofContext::default()
            )
            .map_err(anyhow::Error::msg)?
            .as_slice(),
            [BoundaryChainKey::CylinderSection {
                endpoints_mm: None,
                ..
            }]
        ));
        Ok(())
    }

    #[test]
    fn authored_flagged_cubic_semicircle_certifies_in_both_edge_directions() -> anyhow::Result<()> {
        // Degree elevation of the homogeneous quadratic semicircle gives
        // four finite control points with positive weights (1, 1/3, 1/3, 1).
        // Embed the unit semicircle in z=x, so its physical locus is an
        // oblique cylinder/plane intersection. The nonsimple STEP flag
        // must not bypass ordinary recognition or defeat a complete proof.
        let input = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('x'),'1');FILE_NAME('a','b',(''),(''),'x','y','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;
        #1=CARTESIAN_POINT('',(1.,0.,1.));
        #2=CARTESIAN_POINT('',(1.,2.,1.));
        #3=CARTESIAN_POINT('',(-1.,2.,-1.));
        #4=CARTESIAN_POINT('',(-1.,0.,-1.));
        #5=(BOUNDED_CURVE()B_SPLINE_CURVE(3,(#1,#2,#3,#4),.UNSPECIFIED.,.F.,.T.)B_SPLINE_CURVE_WITH_KNOTS((4,4),(-2.,5.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,0.3333333333333333,0.3333333333333333,1.))REPRESENTATION_ITEM(''));
        #10=INTERSECTION_CURVE('',#5,(),.CURVE_3D.);
        ENDSEC;END-ISO-10303-21;";
        let exchange = step_p21::parser::parse(input)?;
        let entities = &exchange.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        let loci = oblique_supports().each_ref().map(support_locus_key);
        for forward in [true, false] {
            let [start, end] = if forward {
                [[R, 0, R], [-R, 0, -R]]
            } else {
                [[-R, 0, -R], [R, 0, R]]
            };
            let geometry = edge(start, end, forward, CurveSupport::Other { entity_id: 10 });
            let mut cells = BoundaryProofContext::default();
            let (ordinary, certified) = super::super::classify_physical_edge(
                &geometry, &loci, entities, &index, &mut cells,
            );
            assert!(
                ordinary.is_none(),
                "ordinary recognition accepted a flagged curve"
            );
            let Some(BoundedEdge::CylinderSection(arc)) = certified else {
                anyhow::bail!("exact authored semicircle did not certify");
            };
            assert!((arc.sweep - PI).abs() <= cells.tolerance_mm());
            assert!(arc.fit_mm <= cells.tolerance_mm());
        }
        // Keep endpoints and declared flags unchanged but move an interior
        // control point off the cylinder and plane. The whole-curve proof
        // must reject this deceptively similar section.
        let malformed = input.replace("(1.,2.,1.)", "(1.,2.,1.01)");
        let exchange = step_p21::parser::parse(&malformed)?;
        let entities = &exchange.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        let geometry = edge(
            [R, 0, R],
            [-R, 0, -R],
            true,
            CurveSupport::Other { entity_id: 10 },
        );
        let (ordinary, certified) = super::super::classify_physical_edge(
            &geometry,
            &loci,
            entities,
            &index,
            &mut BoundaryProofContext::default(),
        );
        assert!(ordinary.is_none() && certified.is_none());
        Ok(())
    }

    #[test]
    fn declared_self_intersection_does_not_override_complete_ellipse_proof() -> anyhow::Result<()> {
        let input = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('x'),'1');FILE_NAME('a','b',(''),(''),'x','y','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;
        #1=CARTESIAN_POINT('',(1.,0.,1.));
        #2=CARTESIAN_POINT('',(1.,1.,1.));
        #3=CARTESIAN_POINT('',(0.,1.,0.));
        #4=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#1,#2,#3),.UNSPECIFIED.,.F.,.T.)B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.))REPRESENTATION_ITEM(''));
        #5=INTERSECTION_CURVE('',#4,(),.CURVE_3D.);
        ENDSEC;END-ISO-10303-21;";
        let exchange = step_p21::parser::parse(input)?;
        let entities = &exchange.data[0].entities;
        let index = step_p21::graph::build_index(entities);
        let ordinary = brep::curve_support(5, entities, &index, StepModelSpace::AUTHORED);
        assert!(matches!(ordinary, CurveSupport::Other { .. }));
        let explicit =
            brep::curve_geometry_for_incidence_proof(5, entities, &index, StepModelSpace::AUTHORED);
        let e = edge([R, 0, R], [0, R, 0], true, ordinary);
        let loci = oblique_supports().each_ref().map(support_locus_key);
        assert!(matches!(
            certify_flagged_angular_section(
                &e,
                &explicit,
                &loci,
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            ),
            Some(BoundedEdge::CylinderSection(_))
        ));
        let CurveSupport::BSpline(mut wrong) = explicit else {
            anyhow::bail!("expected rational input");
        };
        wrong.control_points_mm[1][2] += 0.01;
        assert!(
            certify_flagged_angular_section(
                &e,
                &CurveSupport::BSpline(wrong),
                &loci,
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
            .is_none()
        );
        Ok(())
    }

    #[test]
    fn oblique_ellipse_requires_entire_plane_and_cylinder_incidence() {
        let supports = oblique_supports();
        let loci = supports.each_ref().map(support_locus_key);
        let spline = ellipse_arc(0., FRAC_PI_2);
        let e = edge(
            [R, 0, R],
            [0, R, 0],
            true,
            CurveSupport::BSpline(spline.clone()),
        );
        let mut off_plane = spline.clone();
        off_plane.control_points_mm[1][2] += 0.001;
        assert!(
            classify(
                &e,
                &CurveSupport::BSpline(off_plane),
                &loci,
                &mut BoundaryProofContext::default()
            )
            .is_none()
        );
        let mut off_cylinder = spline.clone();
        off_cylinder.control_points_mm[1][0] += 0.001;
        off_cylinder.control_points_mm[1][2] += 0.001;
        assert!(
            classify(
                &e,
                &CurveSupport::BSpline(off_cylinder),
                &loci,
                &mut BoundaryProofContext::default()
            )
            .is_none()
        );
        let mut wrong = e;
        wrong.end = [-R, 0, -R];
        assert!(
            classify(
                &wrong,
                &CurveSupport::BSpline(spline),
                &loci,
                &mut BoundaryProofContext::default()
            )
            .is_none()
        );
    }

    #[test]
    fn rational_arc_certificate_rejects_off_carrier_and_wrong_endpoints() -> anyhow::Result<()> {
        let supports = [plane(), sphere()];
        let loci = supports.each_ref().map(support_locus_key);
        let curve = BSplineSupport {
            degree: 2,
            control_points_mm: vec![[1., 0., 0.], [1., 1., 0.], [0., 1., 0.]],
            knots: vec![0., 0., 0., 1., 1., 1.],
            weights: Some(vec![1., FRAC_1_SQRT_2, 1.]),
        };
        let exact = CurveSupport::BSpline(curve.clone());
        let edge = edge([R, 0, 0], [0, R, 0], true, exact.clone());
        let Some(BoundedEdge::Circle(locus, certified)) =
            classify(&edge, &exact, &loci, &mut BoundaryProofContext::default())
        else {
            anyhow::bail!("exact rational circle refused")
        };
        let (reference_locus, reference) = arc([R, 0, 0], [0, R, 0], true)?;
        assert_eq!(locus, reference_locus);
        assert_eq!(
            normalize_arcs(
                &supports,
                &locus,
                &[certified],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            ),
            normalize_arcs(
                &supports,
                &locus,
                &[reference],
                crate::boundary_proof::TEST_BOUNDARY_TOL_MM
            )
        );
        let mut bumped = curve;
        bumped.control_points_mm[1][0] += 0.001;
        assert!(
            classify(
                &edge,
                &CurveSupport::BSpline(bumped),
                &loci,
                &mut BoundaryProofContext::default()
            )
            .is_none()
        );
        let mut wrong = edge;
        wrong.end = [-R, 0, 0];
        assert!(classify(&wrong, &exact, &loci, &mut BoundaryProofContext::default()).is_none());
        assert!((certified.sweep - PI / 2.).abs() < TOL);
        Ok(())
    }
}
