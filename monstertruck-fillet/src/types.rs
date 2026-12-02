use derive_more::From;
use monstertruck_geometry::prelude::*;

/// A parametric curve defined by a line in parameter space on a NURBS surface.
pub type ParameterCurveLinear = ParameterCurve<Line<Point2>, NurbsSurface<Vector4>>;

#[derive(
    Clone,
    Debug,
    ParametricCurve,
    BoundedCurve,
    ParameterDivision1D,
    Cut,
    From,
    Invertible,
    SearchParameterD1,
    SearchNearestParameterD1,
)]
pub enum Curve {
    Nurbs(NurbsCurve<Vector4>),
    Parameter(ParameterCurveLinear),
    Intersection(
        IntersectionCurve<
            ParameterCurveLinear,
            Box<NurbsSurface<Vector4>>,
            Box<NurbsSurface<Vector4>>,
        >,
    ),
}

monstertruck_topology::prelude!(Point3, Curve, NurbsSurface<Vector4>, pub(super));

pub fn squared_distance(a: Point3, b: Point3) -> f64 {
    let d = a - b;
    d.z.mul_add(d.z, d.y.mul_add(d.y, d.x * d.x))
}

/// Approximate arc length using uniformly spaced parameter samples.
/// Reject nonfinite geometry rather than allowing it to pass a radius check.
pub fn approximate_edge_length(edge: &Edge, sample_count: u32) -> Option<f64> {
    if sample_count == 0 {
        return None;
    }
    let curve = edge.curve();
    let (t0, t1) = curve.range_tuple();
    if !t0.is_finite() || !(t1 - t0).is_finite() {
        return None;
    }
    let mut previous = curve.evaluate(t0);
    if ![previous.x, previous.y, previous.z]
        .into_iter()
        .all(f64::is_finite)
    {
        return None;
    }
    (1..=sample_count).try_fold(0.0, |length, index| {
        let parameter = t0 + (t1 - t0) * f64::from(index) / f64::from(sample_count);
        let point = curve.evaluate(parameter);
        let displacement = point - previous;
        let squared = squared_distance(previous, point);
        // Keep the usual fast path, but do not confuse intermediate square
        // overflow or underflow with an unrepresentable physical length.
        let distance = if squared.is_finite() && squared > 0.0 {
            squared.sqrt()
        } else {
            displacement.x.hypot(displacement.y).hypot(displacement.z)
        };
        previous = point;
        let length = length + distance;
        length.is_finite().then_some(length)
    })
}

/// Trait alias for curves usable in fillet operations.
pub trait FilletCurve: ParametricCurve3D + BoundedCurve + ParameterDivision1D {}
impl<C: ParametricCurve3D + BoundedCurve + ParameterDivision1D> FilletCurve for C {}

pub trait NotStrictlyCut: Sized {
    fn pre_cut(&self, vertex: &Vertex, curve: Curve, t: f64) -> (Self, Self);
    fn not_strictly_cut(&self, vertex: &Vertex) -> Option<(Self, Self)>;
    fn not_strictly_cut_with_parameter(&self, vertex: &Vertex, t: f64) -> Option<(Self, Self)>;
}

impl NotStrictlyCut for Edge {
    fn pre_cut(&self, vertex: &Vertex, mut curve0: Curve, t: f64) -> (Self, Self) {
        let curve1 = curve0.cut(t);
        let mut edge0 = Self::new_unchecked(self.absolute_front(), vertex, curve0);
        let mut edge1 = Self::new_unchecked(vertex, self.absolute_back(), curve1);
        if self.orientation() {
            (edge0, edge1)
        } else {
            edge0.invert();
            edge1.invert();
            (edge1, edge0)
        }
    }
    fn not_strictly_cut(&self, vertex: &Vertex) -> Option<(Self, Self)> {
        let curve0 = self.curve();
        let t = curve0.search_nearest_parameter(vertex.point(), None, 100)?;
        self.not_strictly_cut_with_parameter(vertex, t)
    }

    fn not_strictly_cut_with_parameter(&self, vertex: &Vertex, t: f64) -> Option<(Self, Self)> {
        let curve0 = self.curve();
        let (t0, t1) = curve0.range_tuple();
        if !t.is_finite() || t < t0 + KERNEL_EPSILON || t1 - KERNEL_EPSILON < t {
            return None;
        }
        Some(self.pre_cut(vertex, curve0, t))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn linear_edge(start: Point3, end: Point3) -> Edge {
        let curve = Curve::Nurbs(NurbsCurve::from(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(1),
            vec![start, end],
        )));
        Edge::new_unchecked(&Vertex::new(start), &Vertex::new(end), curve)
    }

    #[test]
    fn sampled_length_is_orientation_independent_and_rejects_nonfinite_geometry() {
        let mut edge = linear_edge(Point3::origin(), Point3::new(3.0, 4.0, 0.0));
        assert_eq!(approximate_edge_length(&edge, 1), Some(5.0));
        assert_eq!(approximate_edge_length(&edge, 0), None);
        edge.invert();
        assert_eq!(approximate_edge_length(&edge, 1), Some(5.0));
        for length in [1.0e200, 1.0e-200] {
            let extreme = linear_edge(Point3::origin(), Point3::new(length, 0.0, 0.0));
            assert_eq!(approximate_edge_length(&extreme, 1), Some(length));
        }
        let overflowing = linear_edge(
            Point3::new(-1.0e308, 0.0, 0.0),
            Point3::new(1.0e308, 0.0, 0.0),
        );
        assert_eq!(approximate_edge_length(&overflowing, 1), None);
    }
}
