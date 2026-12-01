//! CAD-specific interval distance and angular lift certificates.
use monstertruck_planar::interval::Interval;

// Bound the distance to the affine point (1-t)*a+t*b. The parameter
// is a chosen representable interior value, not a claimed exact projection.
pub(super) fn affine_segment_distance(
    a: crate::Point3,
    b: crate::Point3,
    p: crate::Point3,
    t: f64,
) -> Option<f64> {
    if !t.is_finite() || !(0.0..1.0).contains(&t) || t == 0.0 {
        return None;
    }
    let mut squared = Interval::point(0.0);
    for axis in 0..3 {
        let start = Interval::point(a[axis]);
        let delta = Interval::point(b[axis]).sub_outward(start);
        let residual = Interval::point(p[axis])
            .sub_outward(start)
            .sub_outward(delta.scale(t));
        squared = squared.add_outward(residual.square());
    }
    Some(squared.sqrt()?.hi)
}

// A narrow rectangle about a nonzero vector has a unique angular lift.
// Bound the angular uncertainty using the Euclidean perturbation radius;
// asin(r) <= 2r for 0<=r<=1/4. The extra angular margin covers libm and
// the floating representation of the chart constants.
pub(super) fn angle(x: Interval, y: Interval) -> Option<Interval> {
    let (a, b) = (x.mid(), y.mid());
    let radius = x
        .sub_outward(Interval::point(a))
        .square()
        .add_outward(y.sub_outward(Interval::point(b)).square())
        .sqrt()?
        .hi;
    let norm = Interval::point(a)
        .square()
        .add_outward(Interval::point(b).square())
        .sqrt()?
        .lo;
    let relative = Interval::point(radius)
        .checked_div(Interval::point(norm))?
        .hi;
    if relative > 0.25 {
        return None;
    }
    let center = b.atan2(a);
    let error = Interval::point(relative)
        .scale(2.0)
        .add_outward(Interval::point(128.0 * f64::EPSILON))
        .hi;
    Some(Interval::point(center).add_outward(Interval::range(-error, error)))
}
