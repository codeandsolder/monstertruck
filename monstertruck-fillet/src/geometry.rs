use monstertruck_core::scalar::{exact_i64_to_f64, exact_usize_to_f64};
use monstertruck_geometry::analytic_conic::{arc_through_three_points, circle_arc_transform};
use monstertruck_geometry::prelude::*;
#[cfg(test)]
use std::f64::consts::PI;

use super::{params::FilletProfile, types::FilletCurve};

pub fn circle_arc(
    point: Point3,
    origin: Point3,
    axis: Vector3,
    angle: Rad<f64>,
    (w0, w1): (f64, f64),
) -> NurbsCurve<Vector4> {
    let axis_trsf = circle_arc_transform(point, origin, axis);
    let mut unit_curve = unit_circle_arc(angle, w0, w1);
    unit_curve.transform_by(axis_trsf);
    unit_curve
}

pub fn circle_arc_by_three_points(
    point0: Vector4,
    point1: Vector4,
    transit: Point3,
) -> Option<NurbsCurve<Vector4>> {
    let (w0, w1) = (point0.w, point1.w);
    if ![w0, w1].into_iter().all(|w| w.is_finite() && w > 0.0) {
        return None;
    }
    let point0 = Point3::from_homogeneous(point0);
    let point1 = Point3::from_homogeneous(point1);
    let arc = arc_through_three_points(point0, point1, transit)?;
    let curve = circle_arc(point0, arc.center, arc.axis, Rad(arc.sweep), (w0, w1));
    curve
        .control_points()
        .iter()
        .all(|point| {
            [point.x, point.y, point.z, point.w]
                .into_iter()
                .all(f64::is_finite)
        })
        .then_some(curve)
}

fn unit_circle_arc(angle: Rad<f64>, w0: f64, w1: f64) -> NurbsCurve<Vector4> {
    let p0 = Vector3::new(w0, 0.0, w0);
    let p1 = Vector3::new(Rad::cos(angle), Rad::sin(angle), 1.0) * w1;
    let (sin_half, cos_half) = (angle / 2.0).sin_cos();
    let middle_weight = w0.sqrt() * w1.sqrt();
    let c = Vector3::new(
        middle_weight * cos_half,
        middle_weight * sin_half,
        middle_weight * cos_half,
    );
    let mut curve = BsplineCurve::new_unchecked(
        KnotVector::bezier_knot(2),
        vec![
            Vector4::new(p0.x, p0.y, 0.0, p0.z),
            Vector4::new(c.x, c.y, 0.0, c.z),
            Vector4::new(p1.x, p1.y, 0.0, p1.z),
        ],
    );

    curve.add_knot(0.25);
    curve.add_knot(0.5);
    curve.add_knot(0.75);
    NurbsCurve::new(curve)
}

#[inline]
pub fn unit_circle_knot_vec() -> KnotVector { KnotVector::uniform_knot(2, 4) }

#[inline]
pub const fn number_of_cpts_of_unit_circle() -> usize { 6 }

#[test]
fn round_section_rejects_degenerate_contacts() {
    let start = Point3::new(0.0, 0.0, 0.0).to_homogeneous();
    let end = Point3::new(2.0, 0.0, 0.0).to_homogeneous();
    assert!(circle_arc_by_three_points(start, end, Point3::new(1.0, 0.0, 0.0)).is_none());
    assert!(circle_arc_by_three_points(start, end, Point3::new(1.0, 1.0, 0.0)).is_some());
}

#[test]
fn unit_circle_info() {
    let uc = unit_circle_arc(Rad(PI), 1.0, 1.0);
    assert_eq!(uc.knot_vector(), &unit_circle_knot_vec());
    assert_eq!(uc.control_points().len(), number_of_cpts_of_unit_circle());
}

#[cfg(test)]
proptest::proptest! {
    #[test]
    fn test_unit_circle(
        angle in 0.1f64..(1.5 * PI),
        w0 in 0.1f64..5.0,
        w1 in 0.1f64..5.0,
    ) {
        use proptest::prelude::*;
        const N: usize = 10;
        let uc = unit_circle_arc(Rad(angle), w0, w1);
        for i in 0..=N {
            let t = monstertruck_core::scalar::exact_usize_to_f64(i).expect("fixture integer is exactly representable") / monstertruck_core::scalar::exact_usize_to_f64(N).expect("fixture integer is exactly representable");
            let p = uc.evaluate(t).to_vec();
            let v = uc.derivative(t);
            prop_assert_near!(p.magnitude2(), 1.0, "{w0} {w1} {p:?} {angle}");
            prop_assert!(p.z.so_small2());
            prop_assert!(p.y.mul_add(-v.x, p.x * v.y) > 0.0, "minus area {:?}", uc.control_point(1));
        }
        prop_assert_near!(uc.evaluate(0.0), Point3::new(1.0, 0.0, 0.0));
        prop_assert_near!(uc.evaluate(1.0), Point3::new(f64::cos(angle), f64::sin(angle), 0.0));
    }
}

fn interpolate_bezier(points: &[Vector4]) -> Option<BsplineCurve<Vector4>> {
    let n = points.len().checked_sub(1)?;
    if n == 0 {
        return None;
    }
    let denominator = exact_usize_to_f64(n)?;
    let parameter_points = points
        .iter()
        .enumerate()
        .map(|(index, point)| Some((exact_usize_to_f64(index)? / denominator, *point)))
        .collect::<Option<Vec<_>>>()?;
    BsplineCurve::interpolate(KnotVector::bezier_knot(n), parameter_points).ok()
}

pub fn composite_line_bezier(
    line: Line<Point2>,
    surface: &NurbsSurface<Vector4>,
) -> Option<BsplineCurve<Vector4>> {
    let curve = ParameterCurve::new(line, surface.non_rationalized());
    let degree = surface.udegree().checked_add(surface.vdegree())?;
    if degree == 0 {
        return None;
    }
    let denominator = exact_usize_to_f64(degree)?;
    let points = (0..=degree)
        .map(|index| Some(curve.evaluate(exact_usize_to_f64(index)? / denominator)))
        .collect::<Option<Vec<_>>>()?;
    interpolate_bezier(&points)
}

#[derive(Clone, Copy, Debug)]
pub struct RelaySphere {
    /// Contact point of sphere and surface0, 3d coordinate and parameter.
    pub(super) contact0: (Point3, Point2),
    /// Contact point of sphere and surface1, 3d coordinate and parameter.
    pub(super) contact1: (Point3, Point2),
    /// Transit of fillet circle.
    pub(super) transit: Point3,
}

impl RelaySphere {
    /// Contact point on planes and sphere with radius `radius`.
    /// Returns `(center, contact_point0, contact_point1)`.
    fn contact_point(
        // point and derivation
        point_on_curve: (Point3, Vector3),
        // origin and normal
        plane0: (Point3, Vector3),
        // origin and normal
        plane1: (Point3, Vector3),
        radius: f64,
        flip_side: bool,
    ) -> Option<(Point3, Point3, Point3)> {
        let ((p, der), (p0, n0), (p1, n1)) = (point_on_curve, plane0, plane1);
        let n = n0.cross(n1);
        // Which side of the edge the sphere sits on is keyed off the seam
        // direction relative to the surface normals; `flip_side` selects the
        // opposite solution for shells wound the other way (swapping the
        // faces cannot flip it: that negates both the cross product and
        // `der`, leaving the sign invariant).
        let orientation = if flip_side { -1.0 } else { 1.0 };
        let sign = f64::signum(n.dot(der)) * orientation;
        let mat = Matrix3::from_cols(n, n0, n1).transpose();
        let vec = Vector3::new(
            n.dot(p.to_vec()),
            f64::mul_add(sign, -radius, n0.dot(p0.to_vec())),
            f64::mul_add(sign, -radius, n1.dot(p1.to_vec())),
        );
        let center = Point3::from_vec(mat.invert()? * vec);
        let q0 = center + sign * radius * n0;
        let q1 = center + sign * radius * n1;
        Some((center, q0, q1))
    }

    fn next_point(
        surface: &(impl ParametricSurface3D + SearchParameter<SurfaceParameter, Point = Point3>),
        parameters: (f64, f64),
        points: (Point3, Point3),
    ) -> Option<(Point3, (f64, f64))> {
        let first_tangent = surface.derivative_u(parameters.0, parameters.1);
        let second_tangent = surface.derivative_v(parameters.0, parameters.1);
        let displacement = points.1 - points.0;
        let first_norm = first_tangent.dot(first_tangent);
        let cross_term = first_tangent.dot(second_tangent);
        let second_norm = second_tangent.dot(second_tangent);
        let matrix = Matrix2::new(first_norm, cross_term, cross_term, second_norm);
        let projection = Vector2::new(
            first_tangent.dot(displacement),
            second_tangent.dot(displacement),
        );
        let correction = matrix.invert()? * projection;
        let updated = (parameters.0 + correction.x, parameters.1 + correction.y);
        Some((surface.evaluate(updated.0, updated.1), updated))
    }

    pub(super) fn generate(
        point_on_curve: (Point3, Vector3),
        surface0: &(
             impl ParametricSurface3D
             + SearchParameter<SurfaceParameter, Point = Point3>
             + SearchNearestParameter<SurfaceParameter, Point = Point3>
         ),
        surface1: &(
             impl ParametricSurface3D
             + SearchParameter<SurfaceParameter, Point = Point3>
             + SearchNearestParameter<SurfaceParameter, Point = Point3>
         ),
        radius: f64,
        flip_side: bool,
    ) -> Option<Self> {
        let (p, der) = point_on_curve;
        let (mut p0, mut p1) = (p, p);
        let (mut u0, mut v0) = surface0
            .search_nearest_parameter(p0, None, 50)
            .or_else(|| surface0.search_parameter(p0, None, 10))?;
        let (mut u1, mut v1) = surface1
            .search_nearest_parameter(p1, None, 50)
            .or_else(|| surface1.search_parameter(p1, None, 10))?;
        for _ in 0..100 {
            let (n0, n1) = (surface0.normal(u0, v0), surface1.normal(u1, v1));
            let (center, q0, q1) =
                Self::contact_point((p, der), (p0, n0), (p1, n1), radius, flip_side)?;
            if p0.near(&q0) && p1.near(&q1) {
                return Some(Self {
                    contact0: (p0, (u0, v0).into()),
                    contact1: (p1, (u1, v1).into()),
                    transit: center + radius * (p - center).normalize(),
                });
            }
            (p0, (u0, v0)) = Self::next_point(surface0, (u0, v0), (p0, q0))?;
            (p1, (u1, v1)) = Self::next_point(surface1, (u1, v1), (p1, q1))?;
        }
        None
    }
}

/// Sampling configuration shared by all cross-sectional profiles.
#[derive(Clone, Copy, Debug)]
pub struct RelaySampling {
    pub divisions: usize,
    pub extend: bool,
    pub flip_side: bool,
}

/// Evaluate the same ordered set of candidate stations for every profile.
/// The callback receives the actual curve parameter and normalized radius
/// parameter (clamped so extension samples never evaluate outside [0, 1]).
fn sample_relays(
    curve: &impl FilletCurve,
    sampling: RelaySampling,
    contact: impl Fn(f64, f64) -> Option<RelaySphere>,
) -> Option<Vec<RelaySphere>> {
    let (t0, t1) = curve.range_tuple();
    let divisions = isize::try_from(sampling.divisions).ok()?;
    if divisions == 0 {
        return None;
    }
    let denominator = exact_usize_to_f64(sampling.divisions)?;
    let delta = 0.25 / denominator;
    let range = if sampling.extend {
        -1..=divisions.checked_add(1)?
    } else {
        0..=divisions
    };
    // Validate the entire extended station range before invoking contacts.
    exact_i64_to_f64(i64::try_from(*range.end()).ok()?)?;
    let capacity = sampling
        .divisions
        .checked_add(if sampling.extend { 3 } else { 1 })?;
    let mut relays = Vec::new();
    relays.try_reserve_exact(capacity).ok()?;
    for index in range {
        let a = exact_i64_to_f64(i64::try_from(index).ok()?)? / denominator;
        let relay = [0.0, -delta, delta, -2.0 * delta, 2.0 * delta]
            .into_iter()
            .find_map(|offset| {
                let b = a + offset;
                let t = b.mul_add(t1, (1.0 - b) * t0);
                contact(t, b.clamp(0.0, 1.0))
            })?;
        relays.push(relay);
    }
    Some(relays)
}

/// Build contact sections for one profile, independent of surface assembly.
pub fn profile_contacts(
    carriers: [&NurbsSurface<Vector4>; 2],
    curve: &impl FilletCurve,
    sampling: RelaySampling,
    profile: &FilletProfile,
    radius: Option<&dyn Fn(f64) -> f64>,
) -> Option<Vec<RelaySphere>> {
    if let FilletProfile::AsymmetricChamfer {
        first_setback_mm,
        second_setback_mm,
    } = profile
    {
        sample_relays(curve, sampling, |t, _| {
            asymmetric_contact(
                carriers,
                (curve.evaluate(t), curve.derivative(t)),
                [*first_setback_mm, *second_setback_mm],
                sampling.flip_side,
            )
        })
    } else {
        let radius = radius?;
        let [surface0, surface1] = carriers;
        sample_relays(curve, sampling, |t, normalized| {
            RelaySphere::generate(
                (curve.evaluate(t), curve.derivative(t)),
                surface0,
                surface1,
                radius(normalized),
                sampling.flip_side,
            )
        })
    }
}

/// Assemble a fillet surface by joining adjacent relay sections along the
/// shared longitudinal B-spline direction. Each fillet profile supplies only
/// its own cross-sectional geometry; the knot and concatenation rules are
/// identical for every profile.
fn expand_profile_segments(
    relay_spheres: &[RelaySphere],
    surface0: &NurbsSurface<Vector4>,
    surface1: &NurbsSurface<Vector4>,
    cross_section_knots: KnotVector,
    cross_section_points: usize,
    section: impl Fn(&Vector4, &Vector4, Point3) -> Option<BsplineCurve<Vector4>>,
) -> Option<NurbsSurface<Vector4>> {
    if relay_spheres.len() < 2 || cross_section_points == 0 {
        return None;
    }
    let mut collectors = vec![CurveCollector::<BsplineCurve<_>>::Singleton; cross_section_points];
    for (n, pair) in relay_spheres.windows(2).enumerate() {
        let transit_line = Line(pair[0].transit, pair[1].transit);
        let mut bezier0 = {
            let line = Line(pair[0].contact0.1, pair[1].contact0.1);
            composite_line_bezier(line, surface0)?
        };
        let mut bezier1 = {
            let line = Line(pair[0].contact1.1, pair[1].contact1.1);
            composite_line_bezier(line, surface1)?
        };
        BsplineCurve::syncro_degree(&mut bezier0, &mut bezier1);

        let (cpts0, cpts1) = (bezier0.control_points(), bezier1.control_points());
        if cpts0.len() != cpts1.len() {
            return None;
        }
        let count = cpts0.len().checked_sub(1)?;
        if count == 0 {
            return None;
        }
        let denominator = exact_usize_to_f64(count)?;
        let offset = exact_usize_to_f64(n)?;
        let cross_sections = cpts0
            .iter()
            .zip(cpts1)
            .enumerate()
            .map(|(i, (p0, p1))| {
                let t = exact_usize_to_f64(i)? / denominator;
                Some(section(p0, p1, transit_line.evaluate(t))?.destruct().1)
            })
            .collect::<Option<_>>()?;
        let homo_surface = BsplineSurface::new_unchecked(
            (bezier0.knot_vector().clone(), cross_section_knots.clone()),
            cross_sections,
        );
        for (i, collector) in collectors.iter_mut().enumerate() {
            let mut curve = homo_surface.curve_u(i);
            curve.knot_translate(offset);
            collector.try_concat(&curve).ok()?;
        }
    }

    let curves = collectors
        .into_iter()
        .map(Option::<BsplineCurve<Vector4>>::from)
        .collect::<Option<Vec<_>>>()?;
    let longitudinal_knots = curves[0].knot_vector().clone();
    let control_points = curves
        .into_iter()
        .map(|curve| curve.destruct().1)
        .collect::<Vec<_>>();
    let mut bsp_surface =
        BsplineSurface::new_unchecked((cross_section_knots, longitudinal_knots), control_points);
    bsp_surface.knot_normalize();
    Some(NurbsSurface::new(bsp_surface))
}

fn expand_fillet(
    relay_spheres: &[RelaySphere],
    surface0: &NurbsSurface<Vector4>,
    surface1: &NurbsSurface<Vector4>,
) -> Option<NurbsSurface<Vector4>> {
    expand_profile_segments(
        relay_spheres,
        surface0,
        surface1,
        unit_circle_knot_vec(),
        number_of_cpts_of_unit_circle(),
        |p0, p1, transit| circle_arc_by_three_points(*p0, *p1, transit).map(BsplineCurve::from),
    )
}

fn asymmetric_contact(
    carriers: [&NurbsSurface<Vector4>; 2],
    point_on_curve: (Point3, Vector3),
    setbacks_mm: [f64; 2],
    flip_side: bool,
) -> Option<RelaySphere> {
    let [surface0, surface1] = carriers;
    let [first_setback_mm, second_setback_mm] = setbacks_mm;
    let point = point_on_curve.0;
    let reference = RelaySphere::generate(
        point_on_curve,
        surface0,
        surface1,
        first_setback_mm.min(second_setback_mm),
        flip_side,
    )?;
    let direction0 = (reference.contact0.0 - point).normalize();
    let direction1 = (reference.contact1.0 - point).normalize();
    let target0 = point + first_setback_mm * direction0;
    let target1 = point + second_setback_mm * direction1;
    let parameter0 = surface0
        .search_parameter(target0, None, 20)
        .or_else(|| surface0.search_nearest_parameter(target0, None, 50))?;
    let parameter1 = surface1
        .search_parameter(target1, None, 20)
        .or_else(|| surface1.search_nearest_parameter(target1, None, 50))?;
    let contact0 = surface0.evaluate(parameter0.0, parameter0.1);
    let contact1 = surface1.evaluate(parameter1.0, parameter1.1);
    if !contact0.near(&target0) || !contact1.near(&target1) {
        return None;
    }
    Some(RelaySphere {
        contact0: (contact0, parameter0.into()),
        contact1: (contact1, parameter1.into()),
        transit: contact0.midpoint(contact1),
    })
}

fn expand_chamfer(
    relay_spheres: &[RelaySphere],
    surface0: &NurbsSurface<Vector4>,
    surface1: &NurbsSurface<Vector4>,
) -> Option<NurbsSurface<Vector4>> {
    expand_profile_segments(
        relay_spheres,
        surface0,
        surface1,
        KnotVector::bezier_knot(1),
        2,
        |p0, p1, _| {
            Some(BsplineCurve::new_unchecked(
                KnotVector::bezier_knot(1),
                vec![*p0, *p1],
            ))
        },
    )
}

fn expand_ridge(
    relay_spheres: &[RelaySphere],
    surface0: &NurbsSurface<Vector4>,
    surface1: &NurbsSurface<Vector4>,
) -> Option<NurbsSurface<Vector4>> {
    expand_profile_segments(
        relay_spheres,
        surface0,
        surface1,
        KnotVector::uniform_knot(1, 2),
        3,
        |p0, p1, transit| {
            Some(BsplineCurve::new_unchecked(
                KnotVector::uniform_knot(1, 2),
                vec![*p0, transit.to_homogeneous(), *p1],
            ))
        },
    )
}

fn map_profile_to_3d(
    p0: &Vector4,
    p1: &Vector4,
    transit: Point3,
    profile: &BsplineCurve<Point2>,
) -> BsplineCurve<Vector4> {
    let pt0 = Point3::from_homogeneous(*p0);
    let pt1 = Point3::from_homogeneous(*p1);
    let mid = pt0.midpoint(pt1);
    let toward_transit = transit - mid;
    let cpts: Vec<Vector4> = profile
        .control_points()
        .iter()
        .map(|cp| {
            let px = cp.x;
            let py = cp.y;
            let pos = pt0 + px * (pt1 - pt0) + py * toward_transit;
            let w = f64::mul_add(px, p1.w, (1.0 - px) * p0.w);
            Vector4::new(pos.x * w, pos.y * w, pos.z * w, w)
        })
        .collect();
    BsplineCurve::new_unchecked(profile.knot_vector().clone(), cpts)
}

fn expand_custom(
    relay_spheres: &[RelaySphere],
    surface0: &NurbsSurface<Vector4>,
    surface1: &NurbsSurface<Vector4>,
    profile: &BsplineCurve<Point2>,
) -> Option<NurbsSurface<Vector4>> {
    expand_profile_segments(
        relay_spheres,
        surface0,
        surface1,
        profile.knot_vector().clone(),
        profile.control_points().len(),
        |p0, p1, transit| Some(map_profile_to_3d(p0, p1, transit, profile)),
    )
}

/// Assemble the selected cross section from its contact sections.
pub fn expand_profile(
    relays: &[RelaySphere],
    [surface0, surface1]: [&NurbsSurface<Vector4>; 2],
    profile: &FilletProfile,
) -> Option<NurbsSurface<Vector4>> {
    match profile {
        FilletProfile::Round => expand_fillet(relays, surface0, surface1),
        FilletProfile::Chamfer | FilletProfile::AsymmetricChamfer { .. } => {
            expand_chamfer(relays, surface0, surface1)
        }
        FilletProfile::Ridge => expand_ridge(relays, surface0, surface1),
        FilletProfile::Custom(curve) => expand_custom(relays, surface0, surface1, curve),
    }
}

/// Construct contacts and assemble the surface for a single seam.
pub fn fillet_surface(
    surfaces: [&NurbsSurface<Vector4>; 2],
    curve: &impl FilletCurve,
    sampling: RelaySampling,
    profile: &FilletProfile,
    radius: Option<&dyn Fn(f64) -> f64>,
) -> Option<NurbsSurface<Vector4>> {
    let relays = profile_contacts(surfaces, curve, sampling, profile, radius)?;
    expand_profile(&relays, surfaces, profile)
}

#[cfg(test)]
mod profile_assembly_tests {
    use super::*;

    #[test]
    fn relay_sampling_preserves_retry_order_and_radius_domain() {
        let curve = Line(Point3::origin(), Point3::new(1.0, 0.0, 0.0));
        let calls = std::cell::RefCell::new(Vec::new());
        let sampling = RelaySampling {
            divisions: 2,
            extend: true,
            flip_side: false,
        };
        let result = sample_relays(&curve, sampling, |parameter, normalized| {
            let mut calls = calls.borrow_mut();
            calls.push((parameter, normalized));
            // Fail the first station once, then accept the negative offset.
            if calls.len() == 1 {
                return None;
            }
            let point = curve.evaluate(parameter);
            Some(RelaySphere {
                contact0: (point, Point2::origin()),
                contact1: (point, Point2::origin()),
                transit: point,
            })
        })
        .expect("all stations resolve");
        assert_eq!(result.len(), 5);
        assert_eq!(
            calls.into_inner(),
            vec![
                (-0.5, 0.0),
                (-0.625, 0.0),
                (0.0, 0.0),
                (0.5, 0.5),
                (1.0, 1.0),
                (1.5, 1.0)
            ]
        );
    }

    #[test]
    fn relay_sampling_rejects_unrepresentable_divisions() {
        let curve = Line(Point3::origin(), Point3::new(1.0, 0.0, 0.0));
        let mut invalid = vec![0, usize::MAX, isize::MAX.cast_unsigned()];
        // 2^53 itself is representable, but its positive extension is not.
        if let Ok(count) = usize::try_from(1_u64 << 53) {
            invalid.push(count);
        }
        for divisions in invalid {
            let sampling = RelaySampling {
                divisions,
                extend: true,
                flip_side: false,
            };
            assert!(
                sample_relays(&curve, sampling, |_, _| panic!(
                    "invalid sampling must not evaluate contacts"
                ))
                .is_none()
            );
        }
    }

    #[test]
    fn four_profile_expansions_preserve_contact_boundaries() {
        let knots = KnotVector::bezier_knot(1);
        let surface0 = NurbsSurface::new(BsplineSurface::new_unchecked(
            (knots.clone(), knots.clone()),
            vec![
                vec![
                    Vector4::new(0.0, 0.0, 0.0, 1.0),
                    Vector4::new(0.0, 0.0, 1.0, 1.0),
                ],
                vec![
                    Vector4::new(1.0, 0.0, 0.0, 1.0),
                    Vector4::new(1.0, 0.0, 1.0, 1.0),
                ],
            ],
        ));
        let surface1 = NurbsSurface::new(BsplineSurface::new_unchecked(
            (knots.clone(), knots),
            vec![
                vec![
                    Vector4::new(0.0, 0.0, 0.0, 1.0),
                    Vector4::new(0.0, 0.0, 1.0, 1.0),
                ],
                vec![
                    Vector4::new(0.0, 1.0, 0.0, 1.0),
                    Vector4::new(0.0, 1.0, 1.0, 1.0),
                ],
            ],
        ));
        let relays = [0.0, 0.5, 1.0].map(|t| RelaySphere {
            contact0: (Point3::new(0.3, 0.0, t), Point2::new(0.3, t)),
            contact1: (Point3::new(0.0, 0.3, t), Point2::new(0.3, t)),
            transit: Point3::new(0.3, 0.3, t),
        });
        let custom_profile = BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(2),
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.5, 0.2),
                Point2::new(1.0, 0.0),
            ],
        );
        let profile_variants = [
            ("round", expand_fillet(&relays, &surface0, &surface1), 6),
            ("chamfer", expand_chamfer(&relays, &surface0, &surface1), 2),
            ("ridge", expand_ridge(&relays, &surface0, &surface1), 3),
            (
                "custom",
                expand_custom(&relays, &surface0, &surface1, &custom_profile),
                3,
            ),
        ];
        for (kind, surface, expected_rows) in profile_variants {
            let surface = surface.unwrap_or_else(|| panic!("{kind}: cannot build profile"));
            assert_eq!(surface.control_points().len(), expected_rows, "{kind}");
            for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let start = surface.evaluate(0.0, v);
                let end = surface.evaluate(1.0, v);
                assert!(
                    start.near(&Point3::new(0.3, 0.0, v)),
                    "{kind} start: {start:?} at {v}"
                );
                assert!(
                    end.near(&Point3::new(0.0, 0.3, v)),
                    "{kind} end: {end:?} at {v}"
                );
                for u in [0.2, 0.5, 0.8] {
                    let point = surface.evaluate(u, v);
                    assert!(
                        point.x.is_finite() && point.y.is_finite() && point.z.is_finite(),
                        "{kind} produced nonfinite point {point:?} at ({u},{v})"
                    );
                }
            }
        }
    }
}
