//! Regular cylinder intersections with an authored rational spline extrusion.
//!
//! A generator of the extrusion intersects a circular cylinder in a quadratic
//! with two separated roots. We retain the exact transverse profile and add
//! a piecewise cubic scalar displacement along the original extrusion vector.
//! Each resulting rational Bernstein span is certified against the selected
//! exact root by an outward-rounded squared radial residual. This preserves
//! the authored profile, rather than fitting a new approximating surface.

use crate::{
    IntervalBezierSpan, IntervalControl,
    analytic_bezier_partition::{
        active_knot_partition, interval_bezier_spans_on_partition, interval_product,
        product_weights, rational_control_difference,
    },
    analytic_curve_incidence::clamped_continuous,
    analytic_tensor_chart::certify_open_projected_arcs,
    prelude::*,
};
use monstertruck_core::interval::Interval;

const MAX_SEGMENTS: usize = 8192;
const MAX_DEPTH: usize = 40;
type Vec3 = [Interval; 3];

fn dot(a: Vec3, b: Vec3) -> Interval {
    (0..3).fold(Interval::point(0.0), |sum, i| {
        sum.add_outward(a[i].mul_outward(b[i]))
    })
}

fn norm(v: Vec3) -> Option<Interval> {
    v.into_iter()
        .fold(Interval::point(0.0), |sum, x| sum.add_outward(x.square()))
        .sqrt()
}

fn scale(v: Vec3, k: Interval) -> Vec3 { v.map(|x| x.mul_outward(k)) }
fn sub(a: Vec3, b: Vec3) -> Vec3 { std::array::from_fn(|i| a[i].sub_outward(b[i])) }
fn add(a: Vec3, b: Vec3) -> Vec3 { std::array::from_fn(|i| a[i].add_outward(b[i])) }
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    std::array::from_fn(|i| {
        a[(i + 1) % 3]
            .mul_outward(b[(i + 2) % 3])
            .sub_outward(a[(i + 2) % 3].mul_outward(b[(i + 1) % 3]))
    })
}
fn unit(v: Vec3) -> Option<Vec3> {
    let length = norm(v)?;
    Some([
        v[0].checked_div(length)?,
        v[1].checked_div(length)?,
        v[2].checked_div(length)?,
    ])
}
fn point(p: Point3) -> Vec3 { [p.x, p.y, p.z].map(Interval::point) }
fn vector(v: Vector3) -> Vec3 { [v.x, v.y, v.z].map(Interval::point) }
fn cartesian(p: &IntervalControl) -> Option<Vec3> {
    Some([
        p[0].checked_div(p[3])?,
        p[1].checked_div(p[3])?,
        p[2].checked_div(p[3])?,
    ])
}
fn controls(curve: &NurbsCurve<Vector4>) -> Vec<IntervalControl> {
    curve
        .non_rationalized()
        .control_points()
        .iter()
        .map(|p| [p.x, p.y, p.z, p.w].map(Interval::point))
        .collect()
}

#[derive(Clone, Copy)]
struct Frame {
    origin: Vec3,
    direction: Vec3,
    radial_x: Vec3,
    radial_y: Vec3,
    profile_x: Vec3,
    axis_sine: Interval,
    radius_squared: Interval,
}

impl Frame {
    fn new(origin: Point3, axis: Vector3, direction: Vector3, radius: f64) -> Option<Self> {
        if !radius.is_finite() || radius <= 0.0 || !point(origin).iter().all(|v| v.finite()) {
            return None;
        }
        let axis = unit(vector(axis))?;
        let direction = unit(vector(direction))?;
        let transverse = sub(direction, scale(axis, dot(direction, axis)));
        let axis_sine = norm(transverse)?;
        if axis_sine.lo <= 0.0 {
            return None;
        }
        let radial_x = unit(transverse)?;
        let radial_y = cross(axis, radial_x);
        let profile_x = cross(direction, radial_y);
        Some(Self {
            origin: point(origin),
            direction,
            radial_x,
            radial_y,
            profile_x,
            axis_sine,
            radius_squared: Interval::point(radius).square(),
        })
    }

    fn root(&self, y: Interval) -> Option<Interval> {
        let square = self.radius_squared.sub_outward(y.square());
        if square.lo <= 0.0 {
            return None;
        }
        square.sqrt()
    }

    fn radial_coordinates(&self, p: Vec3) -> [Interval; 2] {
        let delta = sub(p, self.origin);
        [dot(delta, self.radial_x), dot(delta, self.radial_y)]
    }

    fn branch(&self, endpoints: [Point3; 2]) -> Option<f64> {
        let [a, b] = endpoints.map(|p| self.radial_coordinates(point(p))[0]);
        if a.lo > 0.0 && b.lo > 0.0 {
            Some(1.0)
        } else if a.hi < 0.0 && b.hi < 0.0 {
            Some(-1.0)
        } else {
            None
        }
    }

    fn lift(&self, p: Vec3, sign: f64) -> Option<Vec3> {
        let [x, y] = self.radial_coordinates(p);
        let shift = self
            .root(y)?
            .scale(sign)
            .sub_outward(x)
            .checked_div(self.axis_sine)?;
        Some(add(p, scale(self.direction, shift)))
    }

    fn projected_control(&self, p: &IntervalControl) -> IntervalControl {
        let delta = sub([p[0], p[1], p[2]], scale(self.origin, p[3]));
        [
            dot(delta, self.profile_x),
            dot(delta, self.radial_y),
            Interval::point(0.0),
            p[3],
        ]
    }

    fn projected_point(&self, p: Point3) -> Point3 {
        let d = sub(point(p), self.origin);
        Point3::new(
            dot(d, self.profile_x).mid(),
            dot(d, self.radial_y).mid(),
            0.0,
        )
    }

    // Cubic Hermite displacement is a proposal only. The subsequently
    // certified residual, not these derivatives, admits the leader.
    fn shift_jet(
        &self,
        p: &IntervalControl,
        adjacent: &IntervalControl,
        degree: f64,
        sign: f64,
    ) -> Option<[f64; 2]> {
        let position = cartesian(p)?;
        let tangent = scale(
            sub(cartesian(adjacent)?, position),
            adjacent[3].checked_div(p[3])?.scale(degree),
        );
        let [x, y] = self.radial_coordinates(position);
        let root = self.root(y)?;
        let shift = root
            .scale(sign)
            .sub_outward(x)
            .checked_div(self.axis_sine)?;
        let rate = y
            .mul_outward(dot(tangent, self.radial_y))
            .scale(-sign)
            .checked_div(root)?
            .sub_outward(dot(tangent, self.radial_x))
            .checked_div(self.axis_sine)?;
        Some([shift.mid(), rate.mid()])
    }
}

fn projected_profile(
    profile: &NurbsCurve<Vector4>,
    frame: &Frame,
    points: &[IntervalControl],
) -> Option<NurbsCurve<Vector4>> {
    let projected = points
        .iter()
        .map(|p| frame.projected_control(p))
        .collect::<Vec<_>>();
    let spans = crate::analytic_bezier_partition::interval_bezier_spans(
        &projected,
        profile.knot_vector().as_ref(),
    )?;
    certify_open_projected_arcs(spans.into_iter().map(|s| s.values).collect(), 32, 262_144)?;
    let cp = projected
        .iter()
        .map(|p| Vector4::from(p.map(Interval::mid)))
        .collect();
    Some(NurbsCurve::new(BsplineCurve::new_unchecked(
        profile.knot_vector().clone(),
        cp,
    )))
}

fn profile_station(profile: &NurbsCurve<Vector4>, target: Point3) -> Option<f64> {
    let (lo, hi) = profile.range_tuple();
    let knots = active_knot_partition(
        profile.knot_vector().as_ref(),
        profile.control_points().len(),
    )?;
    let distance = |t: f64| (profile.evaluate(t) - target).magnitude2();
    let seed = knots
        .iter()
        .copied()
        .chain(knots.windows(2).map(|p| p[0].midpoint(p[1])))
        .min_by(|a, b| distance(*a).total_cmp(&distance(*b)))?;
    // Newton may propose an interior station; exact authored knot stations
    // remain candidates, which matters for trimmed polynomial profiles.
    [
        Some(seed),
        profile.search_nearest_parameter(target, Some(seed), 100),
        profile.search_nearest_parameter(target, None, 100),
    ]
    .into_iter()
    .flatten()
    .filter(|t| t.is_finite() && *t >= lo && *t <= hi)
    .min_by(|a, b| distance(*a).total_cmp(&distance(*b)))
}

fn trim_spans(
    profile: &NurbsCurve<Vector4>,
    points: &[IntervalControl],
    trim: [f64; 2],
) -> Option<Vec<IntervalBezierSpan>> {
    let mut partition = active_knot_partition(profile.knot_vector().as_ref(), points.len())?;
    partition.extend(trim);
    partition.sort_by(f64::total_cmp);
    partition.dedup_by(|a, b| crate::analytic_bezier_partition::same_algebraic_knot(*a, *b));
    let [lo, hi] = trim;
    let spans =
        interval_bezier_spans_on_partition(points, profile.knot_vector().as_ref(), &partition)?;
    let trimmed = spans
        .into_iter()
        .filter(|s| s.parameter[0] >= lo && s.parameter[1] <= hi)
        .collect::<Vec<_>>();
    (!trimmed.is_empty()).then_some(trimmed)
}

fn lifted_controls(
    frame: &Frame,
    span: &IntervalBezierSpan,
    sign: f64,
) -> Option<Vec<IntervalControl>> {
    let base = &span.values;
    let degree = f64::from(u32::try_from(base.len().checked_sub(1)?).ok()?);
    let [a, da] = frame.shift_jet(base.first()?, base.get(1)?, degree, sign)?;
    let [b, db] = frame.shift_jet(
        base.last()?,
        base.get(base.len().checked_sub(2)?)?,
        -degree,
        sign,
    )?;
    let scalar = [a, a + da / 3.0, b - db / 3.0, b].map(Interval::point);
    let weights = product_weights(base.len() - 1, 3)?;
    let elevate = |i| {
        interval_product(
            &base.iter().map(|p| p[i]).collect::<Vec<_>>(),
            &[Interval::point(1.0); 4],
            &weights,
        )
    };
    let w = elevate(3)?;
    let lift = interval_product(
        &base.iter().map(|p| p[3]).collect::<Vec<_>>(),
        &scalar,
        &weights,
    )?;
    let xyz = [elevate(0)?, elevate(1)?, elevate(2)?];
    Some(
        (0..w.len())
            .map(|i| {
                std::array::from_fn(|k| {
                    if k == 3 {
                        w[i]
                    } else {
                        xyz[k][i].add_outward(frame.direction[k].mul_outward(lift[i]))
                    }
                })
            })
            .collect(),
    )
}

fn radial_coefficients(
    frame: &Frame,
    controls: &[IntervalControl],
) -> ([Vec<Interval>; 2], Vec<Interval>) {
    let mut radial = [
        Vec::with_capacity(controls.len()),
        Vec::with_capacity(controls.len()),
    ];
    let mut weights = Vec::with_capacity(controls.len());
    for p in controls {
        let delta = sub([p[0], p[1], p[2]], scale(frame.origin, p[3]));
        radial[0].push(dot(delta, frame.radial_x));
        radial[1].push(dot(delta, frame.radial_y));
        weights.push(p[3]);
    }
    (radial, weights)
}

fn root_error(frame: &Frame, controls: &[IntervalControl], sign: f64) -> Option<(f64, f64)> {
    let ([x, y], w) = radial_coefficients(frame, controls);
    let min_weight = w.iter().map(|w| w.lo).fold(f64::INFINITY, f64::min);
    if min_weight <= 0.0 {
        return None;
    }
    let branch = x
        .iter()
        .zip(&w)
        .try_fold(f64::INFINITY, |lower, (&x, &w)| {
            Some(lower.min(x.checked_div(w)?.scale(sign).lo))
        })?;
    let transverse = y.iter().zip(&w).try_fold(0.0_f64, |upper, (&y, &w)| {
        Some(upper.max(y.checked_div(w)?.magnitude()))
    })?;
    let root = frame.root(Interval::range(-transverse, transverse))?;
    if branch <= 0.0 {
        return None;
    }
    let weights = product_weights(w.len() - 1, w.len() - 1)?;
    let square = |p: &[Interval]| interval_product(p, p, &weights);
    let xx = square(&x)?;
    let yy = square(&y)?;
    let ww = square(&w)?;
    let residual = xx
        .iter()
        .zip(yy)
        .zip(ww)
        .map(|((&x, y), w)| {
            x.add_outward(y)
                .sub_outward(w.mul_outward(frame.radius_squared))
                .magnitude()
        })
        .fold(0.0_f64, f64::max);
    // x²+y²-R² = (|x|-root)(|x|+root), with positive denominator
    // over the entire span. Moving along the original extrusion generator
    // changes x at rate sin(axis,direction), while preserving y exactly.
    let denominator = Interval::point(min_weight)
        .square()
        .mul_outward(Interval::point(branch).add_outward(Interval::point(root.lo)))
        .mul_outward(frame.axis_sine);
    let error = Interval::point(residual).checked_div(denominator)?.hi;
    (error.is_finite()).then_some((error, root.lo))
}

struct LiftedSpan {
    controls: Vec<Vector4>,
    error: f64,
    profile_error: f64,
    root_min: f64,
}

fn lift_span(
    frame: &Frame,
    span: &IntervalBezierSpan,
    sign: f64,
    previous: Option<Vector4>,
) -> Option<LiftedSpan> {
    let ideal = lifted_controls(frame, span, sign)?;
    let mut controls = ideal
        .iter()
        .map(|p| Vector4::from(p.map(Interval::mid)))
        .collect::<Vec<_>>();
    if let Some(previous) = previous {
        *controls.first_mut()? = previous;
    }
    let actual = controls
        .iter()
        .map(|p| [p.x, p.y, p.z, p.w].map(Interval::point))
        .collect::<Vec<_>>();
    let profile_error = rational_control_difference(&ideal, &actual)?;
    let (root_error, root_min) = root_error(frame, &ideal, sign)?;
    let error = (profile_error + root_error).next_up();
    error.is_finite().then_some(LiftedSpan {
        controls,
        error,
        profile_error,
        root_min,
    })
}

/// Physical error budgets for one finite source-directed intersection.
#[derive(Clone, Copy, Debug)]
pub struct ExtrusionCylinderOptions {
    pub endpoint_tolerance: f64,
    pub leader_tolerance: f64,
    pub max_segments: usize,
}

/// Separate rational approximation to the exact regular intersection.
#[derive(Clone, Debug)]
pub struct ExtrusionCylinderLeader {
    pub curve: NurbsCurve<Vector4>,
    pub profile_trim: [f64; 2],
    pub segments: usize,
    pub maximum_error: f64,
    pub profile_error: f64,
    pub minimum_root: f64,
    pub minimum_axis_sine: f64,
    pub endpoint_errors: [f64; 2],
}

fn build_leader(
    frame: &Frame,
    spans: Vec<IntervalBezierSpan>,
    trim: [f64; 2],
    sign: f64,
    options: ExtrusionCylinderOptions,
) -> Option<ExtrusionCylinderLeader> {
    let degree = spans.first()?.values.len().checked_add(2)?;
    if degree > 64 {
        return None;
    }
    let [lo, hi] = trim;
    let mut pending = spans
        .into_iter()
        .rev()
        .map(|s| (s, 0_usize))
        .collect::<Vec<_>>();
    let mut controls = Vec::new();
    let mut knots = vec![0.0; degree + 1];
    let mut maximum_error = 0.0_f64;
    let mut profile_error = 0.0_f64;
    let mut minimum_root = f64::INFINITY;
    let mut segments = 0;
    while let Some((span, depth)) = pending.pop() {
        let candidate = lift_span(frame, &span, sign, controls.last().copied());
        if let Some(candidate) = candidate.filter(|c| c.error <= options.leader_tolerance) {
            maximum_error = maximum_error.max(candidate.error);
            profile_error = profile_error.max(candidate.profile_error);
            minimum_root = minimum_root.min(candidate.root_min);
            let end = (span.parameter[1] - lo) / (hi - lo);
            let final_span = pending.is_empty();
            if !(final_span || end > *knots.last()? && end < 1.0) {
                return None;
            }
            knots.extend(std::iter::repeat_n(
                if final_span { 1.0 } else { end },
                degree + usize::from(final_span),
            ));
            controls.extend(
                candidate
                    .controls
                    .into_iter()
                    .skip(usize::from(segments > 0)),
            );
            segments += 1;
        } else {
            if depth >= MAX_DEPTH || segments + pending.len() + 2 > options.max_segments {
                return None;
            }
            let [a, b] = span.split()?;
            if !(a.parameter[0] < a.parameter[1] && b.parameter[0] < b.parameter[1]) {
                return None;
            }
            pending.push((b, depth + 1));
            pending.push((a, depth + 1));
        }
    }
    if segments == 0 || segments > options.max_segments {
        return None;
    }
    let curve = NurbsCurve::new(BsplineCurve::new_unchecked(
        KnotVector::from(knots),
        controls,
    ));
    Some(ExtrusionCylinderLeader {
        curve,
        profile_trim: trim,
        segments,
        maximum_error,
        profile_error,
        minimum_root,
        minimum_axis_sine: frame.axis_sine.lo,
        endpoint_errors: [0.0; 2],
    })
}

/// A failed proof obligation for the bounded extrusion-cylinder intersection.
#[derive(Debug, thiserror::Error)]
pub enum ExtrusionCylinderError {
    #[error("invalid profile, nonpositive tolerance or work budget")]
    InvalidInput,
    #[error("invalid or parallel extrusion/cylinder axes")]
    Frame,
    #[error("endpoints do not select a common separated cylinder branch")]
    Branch,
    #[error("cannot certify a regular injective projected profile")]
    Profile,
    #[error("cannot locate a profile station for an endpoint")]
    Station,
    #[error("cannot extract a nonempty finite profile trim")]
    Trim,
    #[error("cannot enclose the selected intersection root at an endpoint")]
    Root,
    #[error("analytical intersection misses an authored endpoint by up to {0:e}")]
    EndpointMismatch(f64),
    #[error("cannot bound finite rational leader within the supplied error and segment budgets")]
    Leader,
    #[error("stored leader endpoint misses the authored vertex by up to {0:e}")]
    LeaderEndpointMismatch(f64),
}

/// Construct a bounded regular intersection of a full authored spline
/// extrusion with a cylinder, trimmed to two directed authored vertices.
///
/// The projected profile must be globally regular and injective; the selected
/// quadratic root must be strictly separated over every trimmed span. Neither
/// the source vertices nor the profile are changed. The error bounds refer to
/// physical loci, independently of tessellation and STEP serialization.
///
/// # Errors
/// Returns the specific failed proof obligation if no certified leader is available.
#[must_use = "a regular bounded intersection must be established before use"]
pub fn lift_extrusion_cylinder(
    profile: &NurbsCurve<Vector4>,
    direction: Vector3,
    cylinder_origin: Point3,
    cylinder_axis: Vector3,
    radius: f64,
    endpoints: [Point3; 2],
    options: ExtrusionCylinderOptions,
) -> std::result::Result<ExtrusionCylinderLeader, ExtrusionCylinderError> {
    use ExtrusionCylinderError as E;
    if !options.endpoint_tolerance.is_finite()
        || options.endpoint_tolerance <= 0.0
        || !options.leader_tolerance.is_finite()
        || options.leader_tolerance <= 0.0
        || !(1..=MAX_SEGMENTS).contains(&options.max_segments)
        || !clamped_continuous(profile.non_rationalized())
    {
        return Err(E::InvalidInput);
    }
    let frame = Frame::new(cylinder_origin, cylinder_axis, direction, radius).ok_or(E::Frame)?;
    let sign = frame.branch(endpoints).ok_or(E::Branch)?;
    let points = controls(profile);
    let projected = projected_profile(profile, &frame, &points).ok_or(E::Profile)?;
    let [a, b] = [
        profile_station(&projected, frame.projected_point(endpoints[0])).ok_or(E::Station)?,
        profile_station(&projected, frame.projected_point(endpoints[1])).ok_or(E::Station)?,
    ];
    let trim = [a.min(b), a.max(b)];
    if trim[0] >= trim[1] {
        return Err(E::Trim);
    }
    let spans = trim_spans(profile, &points, trim).ok_or(E::Trim)?;
    let ends = [
        spans
            .first()
            .and_then(|s| s.values.first())
            .ok_or(E::Trim)?,
        spans.last().and_then(|s| s.values.last()).ok_or(E::Trim)?,
    ];
    let authored = if a < b {
        endpoints
    } else {
        [endpoints[1], endpoints[0]]
    };
    for (p, target) in ends.into_iter().zip(authored) {
        let actual = frame
            .lift(cartesian(p).ok_or(E::Root)?, sign)
            .ok_or(E::Root)?;
        let error = norm(sub(actual, point(target))).ok_or(E::Root)?.hi;
        if error > options.endpoint_tolerance {
            return Err(E::EndpointMismatch(error));
        }
    }
    let mut leader = build_leader(&frame, spans, trim, sign, options).ok_or(E::Leader)?;
    if a > b {
        leader.curve.invert();
    }
    leader.profile_trim = [a, b];
    leader.endpoint_errors = [
        norm(sub(point(leader.curve.front()), point(endpoints[0])))
            .ok_or(E::Leader)?
            .hi,
        norm(sub(point(leader.curve.back()), point(endpoints[1])))
            .ok_or(E::Leader)?
            .hi,
    ];
    let endpoint_error = leader.endpoint_errors[0].max(leader.endpoint_errors[1]);
    if endpoint_error > options.endpoint_tolerance {
        return Err(E::LeaderEndpointMismatch(endpoint_error));
    }
    Ok(leader)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn profile() -> NurbsCurve<Vector4> {
        NurbsCurve::new(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(2),
            vec![
                Vector4::new(0.0, 0.2, 0.0, 1.0),
                Vector4::new(0.0, 0.3, 0.0, 0.5),
                Vector4::new(0.0, 1.1, 0.0, 1.0),
            ],
        ))
    }
    fn on_branch(y: f64) -> Point3 {
        let x = y.mul_add(-y, 4.0).sqrt();
        Point3::new(x, y, x * 0.5)
    }
    fn options() -> ExtrusionCylinderOptions {
        ExtrusionCylinderOptions {
            endpoint_tolerance: 1e-8,
            leader_tolerance: 1e-8,
            max_segments: 8192,
        }
    }

    #[test]
    fn rational_profile_oblique_extrusion_and_reverse_trim() {
        let profile = profile();
        for [start, end] in [[0.35, 0.9], [0.9, 0.35]] {
            let leader = lift_extrusion_cylinder(
                &profile,
                Vector3::new(1.0, 0.0, 0.5),
                Point3::origin(),
                Vector3::unit_z(),
                2.0,
                [on_branch(start), on_branch(end)],
                options(),
            )
            .unwrap();
            assert!(leader.maximum_error <= 1e-8);
            assert!((leader.curve.front() - on_branch(start)).magnitude() < 1e-8);
            assert!((leader.curve.back() - on_branch(end)).magnitude() < 1e-8);
            for i in 0..=1000 {
                let p = leader.curve.evaluate(f64::from(i) / 1000.0);
                assert!(p.y >= start.min(end) - 1e-8 && p.y <= start.max(end) + 1e-8);
                assert!((p - on_branch(p.y)).magnitude() <= leader.maximum_error + 1e-12);
                assert!(0.5_f64.mul_add(-p.x, p.z).abs() <= leader.profile_error + 1e-12);
            }
        }
    }

    #[test]
    fn parallel_axes_and_mismatched_branch_are_rejected() {
        let profile = profile();
        let a = on_branch(0.2);
        let b = on_branch(1.1);
        assert!(
            lift_extrusion_cylinder(
                &profile,
                Vector3::unit_z(),
                Point3::origin(),
                Vector3::unit_z(),
                2.0,
                [a, b],
                options()
            )
            .is_err()
        );
        assert!(
            lift_extrusion_cylinder(
                &profile,
                Vector3::new(1.0, 0.0, 0.5),
                Point3::origin(),
                Vector3::unit_z(),
                2.0,
                [a, Point3::new(-b.x, b.y, -b.z)],
                options()
            )
            .is_err()
        );
    }
}
