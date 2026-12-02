#![expect(
    clippy::similar_names,
    reason = "paired U/V parameter-range names are standard surface notation"
)]

use super::{
    Bound, BoundedCurve, BoundedSurface, BsplineCurve, ElementWise, EuclideanSpace, IncludeCurve,
    InnerSpace, KERNEL_EPSILON, MetricSpace, NurbsCurve, Origin, ParameterDivision2D,
    ParameterRange, ParametricCurve, ParametricSurface, ParametricSurface3D, Point3,
    SearchNearestParameter, SearchParameter, SearchParameterHint2D, Sphere, SurfaceParameter,
    SurfaceParameterRange, Tolerance, Vector3, Vector4, Zero, nonpositive_tolerance,
};
use crate::{nearest_periodic_angle, parameter_hint_point};
use std::f64::consts::PI;

impl Sphere {
    /// Creates a sphere
    #[inline]
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub const fn new(center: Point3, radius: f64) -> Self { Self { center, radius } }
    /// Returns the center
    #[inline]
    #[must_use = "Ignoring this result discards the center."]
    pub const fn center(&self) -> Point3 { self.center }
    /// Returns the radius
    #[inline]
    #[must_use = "Ignoring this result discards the radius."]
    pub const fn radius(&self) -> f64 { self.radius }
    /// Returns whether the point `pt` is on sphere
    #[inline]
    #[must_use = "The returned boolean reports whether the point `pt` is on sphere."]
    pub fn include(&self, pt: Point3) -> bool { self.center.distance(pt).near(&self.radius) }
}

impl ParametricSurface for Sphere {
    type Point = Point3;
    type Vector = Vector3;
    #[inline]
    fn derivative_mn(&self, m: usize, n: usize, u: f64, v: f64) -> Self::Vector {
        let ((su, cu), (sv, cv)) = (u.sin_cos(), v.sin_cos());
        let center = match (m, n) {
            (0, 0) => self.center().to_vec(),
            _ => Vector3::zero(),
        };
        let u_part = match m % 4 {
            0 => Vector3::new(su, su, cu),
            1 => Vector3::new(cu, cu, -su),
            2 => Vector3::new(-su, -su, -cu),
            _ => Vector3::new(-cu, -cu, su),
        };
        let v_z = if n == 0 { 1.0 } else { 0.0 };
        let v_part = match n % 4 {
            0 => Vector3::new(cv, sv, v_z),
            1 => Vector3::new(-sv, cv, 0.0),
            2 => Vector3::new(-cv, -sv, 0.0),
            _ => Vector3::new(sv, -cv, 0.0),
        };
        center + self.radius * u_part.mul_element_wise(v_part)
    }
    #[inline]
    fn evaluate(&self, u: f64, v: f64) -> Point3 { self.center() + self.radius * self.normal(u, v) }
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Vector3 {
        self.radius
            * Vector3::new(
                f64::cos(u) * f64::cos(v),
                f64::cos(u) * f64::sin(v),
                -f64::sin(u),
            )
    }
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Vector3 {
        self.radius * f64::sin(u) * Vector3::new(-f64::sin(v), f64::cos(v), 0.0)
    }
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Vector3 { -self.radius * self.normal(u, v) }
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Vector3 {
        self.radius * f64::cos(u) * Vector3::new(-f64::sin(v), f64::cos(v), 0.0)
    }
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Vector3 {
        -self.radius * f64::sin(u) * Vector3::new(f64::cos(v), f64::sin(v), 0.0)
    }
    #[inline]
    fn parameter_range(&self) -> (ParameterRange, ParameterRange) {
        (
            (Bound::Included(0.0), Bound::Included(PI)),
            (Bound::Included(0.0), Bound::Excluded(2.0 * PI)),
        )
    }
    #[inline]
    fn period_v(&self) -> Option<f64> { Some(2.0 * PI) }
}

impl ParametricSurface3D for Sphere {
    #[inline]
    fn normal(&self, u: f64, v: f64) -> Vector3 {
        Vector3::new(
            f64::sin(u) * f64::cos(v),
            f64::sin(u) * f64::sin(v),
            f64::cos(u),
        )
    }
    #[inline]
    fn normal_uder(&self, u: f64, v: f64) -> Vector3 {
        Vector3::new(
            f64::cos(u) * f64::cos(v),
            f64::cos(u) * f64::sin(v),
            -f64::sin(u),
        )
    }
    #[inline]
    fn normal_vder(&self, u: f64, v: f64) -> Vector3 {
        Vector3::new(-f64::sin(u) * f64::sin(v), f64::sin(u) * f64::cos(v), 0.0)
    }
}

impl BoundedSurface for Sphere {
    fn range_tuple(&self) -> SurfaceParameterRange { ((0.0, PI), (0.0, 2.0 * PI)) }
}

// -- v2 scalar-generic impls ------------------------------------------------

use monstertruck_traits::v2;

impl v2::ParametricSurface for Sphere {
    type Scalar = f64;
    type Point = Point3;
    type Vector = Vector3;

    #[inline]
    fn evaluate(&self, u: f64, v: f64) -> Point3 { ParametricSurface::evaluate(self, u, v) }
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_u(self, u, v)
    }
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_v(self, u, v)
    }
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_uu(self, u, v)
    }
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_uv(self, u, v)
    }
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Vector3 {
        ParametricSurface::derivative_vv(self, u, v)
    }
    #[inline]
    fn period_u(&self) -> Option<f64> { ParametricSurface::period_u(self) }
    #[inline]
    fn period_v(&self) -> Option<f64> { ParametricSurface::period_v(self) }
}

impl v2::BoundedSurface for Sphere {
    #[inline]
    fn range_tuple(&self) -> ((f64, f64), (f64, f64)) { BoundedSurface::range_tuple(self) }
}

impl v2::ParametricSurface3D for Sphere {}

impl v2::SearchNearestParameter<v2::SurfaceParameter<f64>> for Sphere {
    type Point = Point3;
    #[inline]
    fn search_nearest_parameter<H: Into<v2::SearchParameterHint2D<f64>>>(
        &self,
        pt: Point3,
        hint: H,
        trials: usize,
    ) -> Option<(f64, f64)> {
        SearchNearestParameter::<SurfaceParameter>::search_nearest_parameter(self, pt, hint, trials)
    }
}

impl v2::SearchParameter<v2::SurfaceParameter<f64>> for Sphere {
    type Point = Point3;
    #[inline]
    fn search_parameter<H: Into<v2::SearchParameterHint2D<f64>>>(
        &self,
        pt: Point3,
        hint: H,
        trials: usize,
    ) -> Option<(f64, f64)> {
        SearchParameter::<SurfaceParameter>::search_parameter(self, pt, hint, trials)
    }
}

impl IncludeCurve<BsplineCurve<Point3>> for Sphere {
    #[inline]
    fn include(&self, curve: &BsplineCurve<Point3>) -> bool {
        curve.is_const() && self.include(curve.front())
    }
}

impl IncludeCurve<NurbsCurve<Vector4>> for Sphere {
    fn include(&self, curve: &NurbsCurve<Vector4>) -> bool {
        let (knots, _) = curve.knot_vector().to_single_multi();
        // An empty span sequence must not make inclusion vacuously true.
        if knots.len() < 2 {
            return false;
        }
        // Interior samples miss tangent chords with off-sphere endpoints;
        // checking only global endpoints also misses off-sphere interior knots.
        if !knots.iter().all(|&t| self.include(curve.evaluate(t))) {
            return false;
        }
        // Degree-zero NURBS are piecewise constant; sample every span once
        // rather than accepting an empty interior-sampling loop.
        let degree = (curve.degree() * 2).max(2);
        knots
            .windows(2)
            .flat_map(move |window| (1..degree).map(move |i| (window, i)))
            .all(move |(window, i)| {
                let t = crate::usize_to_f64(i) / crate::usize_to_f64(degree);
                let t = f64::mul_add(window[1], t, window[0] * (1.0 - t));
                self.include(curve.evaluate(t))
            })
    }
}

impl ParameterDivision2D for Sphere {
    #[inline]
    fn parameter_division(
        &self,
        (urange, vrange): ((f64, f64), (f64, f64)),
        tol: f64,
    ) -> (Vec<f64>, Vec<f64>) {
        nonpositive_tolerance!(tol);
        // A chord ratio at or above 1 used to be `assert!(tol < self.radius)`.
        // That panic was unreachable while STEP spheres arrived here as rational
        // nets; spec 012 U1.2 routes them onto this closed form, so a viewer
        // asking for a chord coarser than a small sphere's radius -- an
        // assembly-scale `1e-3 * diagonal` against a 2 mm fillet ball, say --
        // now reaches it. `ParameterDivision2D` has no refusal channel and its
        // consumers (viewers, area and volume, mesh export) have nowhere to put
        // one, so a panic here is ledger C11.
        //
        // Clamping the RATIO, not the tolerance, and at 1.0 rather than
        // `UnitCircle`'s 0.8: every ratio that does not panic today is `< 1`
        // and so is left BYTE-IDENTICAL. At the clamp `delta` is `pi`, i.e. the
        // coarsest division that still says something -- which is the honest
        // answer when the chord budget exceeds the whole sphere.
        let chord_ratio = f64::min(tol / self.radius, 1.0);
        let delta = 2.0 * f64::acos(1.0 - chord_ratio);
        let Some((u_div, v_div)) = crate::closed_form_surface_segment_counts(
            urange.1 - urange.0,
            vrange.1 - vrange.0,
            delta,
        ) else {
            return monstertruck_traits::algo::surface::parameter_division(
                self,
                (urange, vrange),
                tol,
            );
        };
        (
            (0..=u_div)
                .map(|i| {
                    urange.0
                        + (urange.1 - urange.0) * crate::usize_to_f64(i)
                            / crate::usize_to_f64(u_div)
                })
                .collect(),
            (0..=v_div)
                .map(|j| {
                    vrange.0
                        + (vrange.1 - vrange.0) * crate::usize_to_f64(j)
                            / crate::usize_to_f64(v_div)
                })
                .collect(),
        )
    }
}

// The common angle lift disambiguates longitude at the seam in the caller's
// chart. Colatitude remains non-periodic; at a pole only the hint determines
// the longitude. Range hints are not point anchors.
impl SearchParameter<SurfaceParameter> for Sphere {
    type Point = Point3;
    #[inline]
    fn search_parameter<H: Into<SearchParameterHint2D>>(
        &self,
        point: Point3,
        hint: H,
        _: usize,
    ) -> Option<(f64, f64)> {
        let hint = parameter_hint_point(hint.into()).map(|(_, longitude)| longitude);
        let radius = point - self.center;
        if (self.radius * self.radius).near(&radius.magnitude2()) {
            let radius = radius.normalize();
            let u = f64::acos(radius[2]);
            let sinu = f64::sqrt(radius[2].mul_add(-radius[2], 1.0));
            let cosv = f64::clamp(radius[0] / sinu, -1.0, 1.0);
            // At a pole every `v` is the same 3D point, so the hint is not a
            // disambiguation there but the whole answer -- unchanged.
            let v = if sinu.so_small() {
                hint.unwrap_or(0.0)
            } else if radius[1] > 0.0 {
                nearest_periodic_angle(f64::acos(cosv), hint)
            } else {
                nearest_periodic_angle(2.0f64.mul_add(PI, -f64::acos(cosv)), hint)
            };
            Some((u, v))
        } else {
            None
        }
    }
}

impl SearchNearestParameter<SurfaceParameter> for Sphere {
    type Point = Point3;
    #[inline]
    fn search_nearest_parameter<H: Into<SearchParameterHint2D>>(
        &self,
        point: Point3,
        hint: H,
        _: usize,
    ) -> Option<(f64, f64)> {
        // The seam twin of the exact solver above; see [`nearest_periodic_angle`].
        // `project_onto_surface_domain` ALTERNATES the two solvers, so teaching
        // only one would leave the defect reachable on every other attempt.
        let hint = parameter_hint_point(hint.into()).map(|(_, longitude)| longitude);
        let radial_vector = point - self.center;
        // When `point` coincides with `center`, every `(u, v)` on the
        // sphere is equidistant -- there is no unique nearest parameter.
        // `radial_vector.normalize()` would divide by zero and propagate
        // `NaN` through the rest of the routine; return an arbitrary
        // valid `(u, v)` instead.
        if radial_vector.magnitude2().so_small() {
            return Some((0.0, 0.0));
        }
        let radius = radial_vector.normalize();
        // Clamp the `acos` argument to `[-1.0, 1.0]` so floating-point
        // error in `normalize()` cannot push it slightly outside the
        // domain and produce `NaN`.
        let u = f64::acos(f64::clamp(radius[2], -1.0, 1.0));
        let sinu = f64::sqrt(radius[2].mul_add(-radius[2], 1.0));
        // The poles (`sinu == 0`, i.e. `point` on the sphere's
        // axis-of-symmetry through `center`) are a coordinate
        // singularity: every value of `v` maps to the same 3D point, so
        // pick `0` rather than evaluating `radius[0] / sinu` (which
        // would be `0 / 0`, producing `NaN` that propagates through
        // every following `clamp` and `acos`).
        let v = if sinu.so_small() {
            0.0
        } else {
            let cosv = f64::clamp(radius[0] / sinu, -1.0, 1.0);
            let v = if radius[1] > 0.0 {
                f64::acos(cosv)
            } else {
                2.0f64.mul_add(PI, -f64::acos(cosv))
            };
            nearest_periodic_angle(v, hint)
        };
        Some((u, v))
    }
}
