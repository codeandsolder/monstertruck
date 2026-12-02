use crate::algo::uniform_grid;
use crate::v2;
use monstertruck_core::MetricSpace;
use num_traits::Float;
/// Divides the domain into equal parts and returns `(u, v)` such that
/// `surface.evaluate(u, v)` is closest to `point`.
///
/// Scalar-generic version of [`crate::algo::surface::presearch`].
pub fn presearch<S, Surf>(
    surface: &Surf,
    point: Surf::Point,
    range: ((S, S), (S, S)),
    division: usize,
) -> (S, S)
where
    S: Float,
    Surf: v2::ParametricSurface<Scalar = S>,
    Surf::Point: MetricSpace<Metric = S> + Copy,
{
    uniform_grid::nearest_surface_parameter(range, division, |(first, second)| {
        surface.evaluate(first, second).distance2(point)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_core::cgmath64::{Point3, Vector3};
    use std::{cell::Cell, rc::Rc};

    #[derive(Clone)]
    struct RecordingSurface(Rc<Cell<Option<(f64, f64)>>>);

    impl v2::ParametricSurface for RecordingSurface {
        type Scalar = f64;
        type Point = Point3;
        type Vector = Vector3;

        fn evaluate(&self, u: f64, v: f64) -> Point3 {
            self.0.set(Some((u, v)));
            Point3::new(u, v, 0.0)
        }
        fn derivative_u(&self, _: f64, _: f64) -> Vector3 { Vector3::new(0.0, 0.0, 0.0) }
        fn derivative_v(&self, _: f64, _: f64) -> Vector3 { Vector3::new(0.0, 0.0, 0.0) }
        fn derivative_uu(&self, _: f64, _: f64) -> Vector3 { Vector3::new(0.0, 0.0, 0.0) }
        fn derivative_uv(&self, _: f64, _: f64) -> Vector3 { Vector3::new(0.0, 0.0, 0.0) }
        fn derivative_vv(&self, _: f64, _: f64) -> Vector3 { Vector3::new(0.0, 0.0, 0.0) }
        fn period_u(&self) -> Option<f64> { None }
        fn period_v(&self) -> Option<f64> { None }
    }

    #[test]
    fn zero_division_presearch_samples_range_start_once() {
        let seen = Rc::new(Cell::new(None));
        let surface = RecordingSurface(seen.clone());
        let point = Point3::new(f64::NAN, 0.0, 0.0);

        assert_eq!(
            presearch(&surface, point, ((2.0, 3.0), (4.0, 5.0)), 0),
            (2.0, 4.0)
        );
        assert_eq!(seen.get(), Some((2.0, 4.0)));
    }
}
