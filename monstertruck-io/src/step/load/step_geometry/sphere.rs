use super::{
    ParameterDivision2D, ParameterRange, ParametricSurface, ParametricSurface3D, Point3,
    SearchNearestParameter, SearchParameter, SearchParameterHint2D, Sphere, SurfaceParameter,
    Vector3,
};
#[cfg(test)]
use monstertruck_geometry::prelude::InnerSpace;
use std::f64::consts::PI;
use std::ops::Bound;
impl ParametricSurface for Sphere {
    type Point = Point3;
    type Vector = Vector3;
    #[inline]
    fn derivative_mn(&self, m: usize, n: usize, u: f64, v: f64) -> Self::Vector {
        // STEP's spherical parameterization is the geometry sphere with its
        // arguments remapped as `base(pi/2 - v, u)`. Therefore wrapper `u`
        // derivatives are base `v` derivatives, wrapper `v` derivatives are
        // base `u` derivatives, and only each wrapper `v` differentiation adds
        // a minus sign. Keeping this generic path consistent with the explicit
        // `derivative_u`/`derivative_v` methods matters because `derivatives()`
        // is what surface/surface Newton solvers consume.
        let sign = if n.is_multiple_of(2) { 1.0 } else { -1.0 };
        self.0.derivative_mn(n, m, PI / 2.0 - v, u) * sign
    }
    #[inline]
    fn evaluate(&self, u: f64, v: f64) -> Point3 { self.0.evaluate(PI / 2.0 - v, u) }
    #[inline]
    fn derivative_u(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_v(PI / 2.0 - v, u) }
    #[inline]
    fn derivative_v(&self, u: f64, v: f64) -> Vector3 { -self.0.derivative_u(PI / 2.0 - v, u) }
    #[inline]
    fn derivative_uu(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_vv(PI / 2.0 - v, u) }
    #[inline]
    fn derivative_uv(&self, u: f64, v: f64) -> Vector3 { -self.0.derivative_uv(PI / 2.0 - v, u) }
    #[inline]
    fn derivative_vv(&self, u: f64, v: f64) -> Vector3 { self.0.derivative_uu(PI / 2.0 - v, u) }
    #[inline]
    fn parameter_range(&self) -> (ParameterRange, ParameterRange) {
        (
            (Bound::Included(0.0), Bound::Excluded(2.0 * PI)),
            (Bound::Included(-PI / 2.0), Bound::Excluded(PI / 2.0)),
        )
    }
    #[inline]
    fn period_u(&self) -> Option<f64> { Some(2.0 * PI) }
}
impl ParametricSurface3D for Sphere {
    fn analytic_facet_model(
        &self,
    ) -> Option<monstertruck_core::analytic_support::AnalyticFacetModel> {
        self.0.analytic_facet_model()
    }

    #[inline]
    fn normal(&self, u: f64, v: f64) -> Vector3 { self.0.normal(PI / 2.0 - v, u) }
}
#[inline]
fn to_geometry_sphere_hint(hint: SearchParameterHint2D) -> SearchParameterHint2D {
    match hint {
        // Wrapper `S(u, v) = base(pi/2 - v, u)`.
        SearchParameterHint2D::Parameter(u, v) => SearchParameterHint2D::Parameter(PI / 2.0 - v, u),
        SearchParameterHint2D::Range((u0, u1), (v0, v1)) => {
            SearchParameterHint2D::Range((PI / 2.0 - v1, PI / 2.0 - v0), (u0, u1))
        }
        SearchParameterHint2D::None => SearchParameterHint2D::None,
    }
}

impl SearchNearestParameter<SurfaceParameter> for Sphere {
    type Point = Point3;
    #[inline]
    fn search_nearest_parameter<H: Into<SearchParameterHint2D>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<(f64, f64)> {
        self.0
            .search_nearest_parameter(point, to_geometry_sphere_hint(hint.into()), trials)
            .map(|(u, v)| (v, PI / 2.0 - u))
    }
}
impl SearchParameter<SurfaceParameter> for Sphere {
    type Point = Point3;
    #[inline]
    fn search_parameter<H: Into<SearchParameterHint2D>>(
        &self,
        point: Self::Point,
        hint: H,
        trials: usize,
    ) -> Option<(f64, f64)> {
        self.0
            .search_parameter(point, to_geometry_sphere_hint(hint.into()), trials)
            .map(|(u, v)| (v, PI / 2.0 - u))
    }
}
impl ParameterDivision2D for Sphere {
    #[inline]
    fn parameter_division(
        &self,
        ((u0, u1), (v0, v1)): ((f64, f64), (f64, f64)),
        tol: f64,
    ) -> (Vec<f64>, Vec<f64>) {
        let range = ((PI / 2.0 - v1, PI / 2.0 - v0), (u0, u1));
        let (polar_division, azimuth_division) = self.0.parameter_division(range, tol);
        let reflected_polar_division = polar_division
            .into_iter()
            .rev()
            .map(|u| PI / 2.0 - u)
            .collect();
        (azimuth_division, reflected_polar_division)
    }
}

#[cfg(test)]
proptest::proptest! {
    #[test]
    fn surface(
        center in proptest::array::uniform3(-100.0f64..100.0f64),
        radius in 0.1f64..100.0f64,
        (u, v) in (0.0..=2.0 * PI, -PI / 2.0..=PI / 2.0),
    ) {
        const EPS: f64 = 1.0e-3;
        let sphere = Sphere(monstertruck_geometry::prelude::Sphere::new(center.into(), radius));

        let uder0 = sphere.derivative_u(u, v);
        let uder1 = (sphere.evaluate(u + EPS, v) - sphere.evaluate(u - EPS, v)) / (2.0 * EPS);
        assert!(
            (uder0 - uder1).magnitude2() < EPS,
            "uder failed: {uder0:?}, {uder1:?}"
        );

        let vder0 = sphere.derivative_v(u, v);
        let vder1 = (sphere.evaluate(u, v + EPS) - sphere.evaluate(u, v - EPS)) / (2.0 * EPS);
        assert!(
            (vder0 - vder1).magnitude2() < EPS,
            "vder failed: {vder0:?}, {vder1:?}"
        );

        let uuder0 = sphere.derivative_uu(u, v);
        let uuder1 = (sphere.derivative_u(u + EPS, v) - sphere.derivative_u(u - EPS, v)) / (2.0 * EPS);
        assert!(
            (uuder0 - uuder1).magnitude2() < EPS,
            "uuder failed: {uuder0:?}, {uuder1:?}"
        );

        let uvder0 = sphere.derivative_uv(u, v);
        let uvder1 = (sphere.derivative_u(u, v + EPS) - sphere.derivative_u(u, v - EPS)) / (2.0 * EPS);
        assert!(
            (uvder0 - uvder1).magnitude2() < EPS,
            "uvder failed: {uvder0:?}, {uvder1:?}"
        );

        let vvder0 = sphere.derivative_vv(u, v);
        let vvder1 = (sphere.derivative_v(u, v + EPS) - sphere.derivative_v(u, v - EPS)) / (2.0 * EPS);
        assert!(
            (vvder0 - vvder1).magnitude2() < EPS,
            "vvder failed: {vvder0:?}, {vvder1:?}"
        );

        let n0 = sphere.normal(u, v);
        let n1 = sphere.derivative_u(u, v).cross(sphere.derivative_v(u, v)).normalize();
        assert!(
            (n0 - n1).magnitude2() < EPS,
            "normal failed: {n0:?}, {n1:?}"
        );
    }
}

#[test]
fn spherical_parameter_divisions_follow_increasing_step_latitude() {
    let sphere = Sphere(monstertruck_geometry::prelude::Sphere::new(
        Point3::new(0.0, 0.0, 0.0),
        2.0,
    ));
    let range = ((0.25, 4.5), (-0.3, 1.2));
    let (longitude, latitude) = sphere.parameter_division(range, 0.01);
    for (division, (lo, hi)) in [(&longitude, range.0), (&latitude, range.1)] {
        assert!(division.windows(2).all(|pair| pair[0] < pair[1]));
        assert!((division[0] - lo).abs() < 1e-14);
        assert!((division[division.len() - 1] - hi).abs() < 1e-14);
    }
}
