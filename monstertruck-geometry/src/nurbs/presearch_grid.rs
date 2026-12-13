//! Shared exact-grid seed search for polynomial and rational splines.
//!
//! Basis windows are evaluated once per axis, and immutable spatial samples
//! are cached by complete geometric value, mapping kind and parameter range.
//! This changes neither the sampled grid nor the subsequent Newton solver.
use super::{
    Bounded, BsplineSurface, ControlPoint, MetricSpace, ParametricCurve, ParametricSurface,
    SurfaceParameterRange, Zero, algo, presearch_trace, seed_index::SeedSpatialIndex,
};
use std::{
    any::Any,
    cell::{Cell, RefCell},
    thread::LocalKey,
};

/// Immutable surface samples that can be shared across inverse searches.
///
/// The complete control net and knot vectors are retained for value equality,
/// not merely a geometry address: a surface edited in place must rebuild the
/// grid. The lookup bounds each thread to eight entries.
pub(super) struct CachedPresearchGrid<C, P, const RATIONAL: bool> {
    pub(super) surface: BsplineSurface<C>,
    pub(super) range: SurfaceParameterRange,
    division: usize,
    samples: Vec<(f64, f64, P)>,
    seen: Cell<usize>,
    pub(super) index: RefCell<Option<SeedSpatialIndex>>,
}

pub(super) const MAX_PRESEARCH_GRIDS_PER_THREAD: usize = 8;
/// Defer building the index until its cost is likely to be recovered by reuse.
pub(super) const SPATIAL_INDEX_MIN_QUERIES: usize = 128;

type GridCache = LocalKey<RefCell<Vec<Box<dyn Any>>>>;

thread_local! {
    pub(super) static PRESEARCH_GRIDS: RefCell<Vec<Box<dyn Any>>> = const { RefCell::new(Vec::new()) };
    // Small 1D grids must not displace the much more expensive 2D grids.
    static CURVE_GRIDS: RefCell<Vec<Box<dyn Any>>> = const { RefCell::new(Vec::new()) };
}

/// Use identical bounded, typed value-cache lookup and eviction for both
/// dimensions. The cache owns geometry snapshots; no borrowed geometry
/// address or mutable generation can make stale samples appear valid.
fn cached_grid<T: 'static, R>(
    cache: &'static GridCache,
    select: impl FnMut(&T) -> Option<R>,
) -> Option<R> {
    cache.with(|grids| {
        grids
            .borrow()
            .iter()
            .rev()
            .filter_map(|entry| entry.downcast_ref::<T>())
            .find_map(select)
    })
}

/// Prepare a new entry outside the thread-local borrow. Recycle the oldest
/// entry of the same type when full, so a miss need not allocate fresh
/// geometry/sample storage. Nested evaluations never hold the cache borrow.
fn remember_grid<T: 'static, R>(
    cache: &'static GridCache,
    prepare: impl FnOnce(Option<Box<T>>) -> (Box<T>, R),
) -> R {
    let reusable = cache.with(|grids| {
        let mut grids = grids.borrow_mut();
        (grids.len() == MAX_PRESEARCH_GRIDS_PER_THREAD)
            .then(|| grids.remove(0))
            .and_then(|entry| entry.downcast::<T>().ok())
    });
    let (entry, result) = prepare(reusable);
    cache.with(|grids| {
        let mut grids = grids.borrow_mut();
        // A nested query may have filled the vacated slot.
        if grids.len() == MAX_PRESEARCH_GRIDS_PER_THREAD {
            grids.remove(0);
        }
        grids.push(entry);
    });
    result
}

/// Compare the complete numerical representation of a spline, including
/// signed zero and NaN payloads, without requiring equality on custom
/// control-point types or conflating rational and polynomial mappings.
pub(super) trait CurveGridGeometry: ParametricCurve {
    fn same_grid_geometry(&self, other: &Self) -> bool;
    fn refresh_grid_geometry(&mut self, other: &Self);
}

impl<P: ControlPoint<f64>> CurveGridGeometry for super::BsplineCurve<P> {
    fn same_grid_geometry(&self, other: &Self) -> bool {
        self.knot_vec.len() == other.knot_vec.len()
            && self.control_points.len() == other.control_points.len()
            && self
                .knot_vec
                .iter()
                .zip(other.knot_vec.iter())
                .all(|(a, b)| a.to_bits() == b.to_bits())
            && self
                .control_points
                .iter()
                .zip(&other.control_points)
                .all(|(a, b)| (0..P::DIM).all(|axis| a[axis].to_bits() == b[axis].to_bits()))
    }
    fn refresh_grid_geometry(&mut self, other: &Self) {
        self.knot_vec.0.clone_from(&other.knot_vec.0);
        self.control_points.clone_from(&other.control_points);
    }
}

impl<V: super::Homogeneous<Scalar = f64> + ControlPoint<f64, Diff = V>> CurveGridGeometry
    for super::NurbsCurve<V>
{
    fn same_grid_geometry(&self, other: &Self) -> bool { self.0.same_grid_geometry(&other.0) }
    fn refresh_grid_geometry(&mut self, other: &Self) { self.0.refresh_grid_geometry(&other.0); }
}

struct CachedCurveGrid<C, P> {
    curve: C,
    range: (f64, f64),
    division: usize,
    samples: Vec<(f64, P)>,
}

/// Reuse the exact discrete sample positions for repeated inverse queries.
/// The parameter grid, scan order, metric and first-minimum policy remain
/// those of the generic uniform curve sampler.
pub(super) fn curve_presearch<C>(
    curve: &C,
    point: C::Point,
    range: (f64, f64),
    division: usize,
) -> f64
where
    C: CurveGridGeometry + 'static,
    C::Point: MetricSpace<Metric = f64> + Copy + 'static,
{
    let nearest = |samples: &[(f64, C::Point)]| {
        algo::minimum_finite_sample(samples.iter().copied(), |sample| sample.1.distance2(point))
            .map_or(range.0, |sample| sample.0)
    };
    if let Some(result) = cached_grid::<CachedCurveGrid<C, C::Point>, _>(&CURVE_GRIDS, |entry| {
        (entry.division == division
            && identical_range(entry.range, range)
            && entry.curve.same_grid_geometry(curve))
        .then(|| nearest(&entry.samples))
    }) {
        return result;
    }
    remember_grid(
        &CURVE_GRIDS,
        |reusable: Option<Box<CachedCurveGrid<C, C::Point>>>| {
            let mut entry = reusable.map_or_else(
                || {
                    Box::new(CachedCurveGrid {
                        curve: curve.clone(),
                        range,
                        division,
                        samples: Vec::new(),
                    })
                },
                |mut entry| {
                    entry.curve.refresh_grid_geometry(curve);
                    entry.range = range;
                    entry.division = division;
                    entry.samples.clear();
                    entry
                },
            );
            // On a miss, select the seed during sample generation instead of
            // making a separate traversal. Preserve the shared finite-distance
            // comparator and original sample order.
            let result = algo::minimum_finite_sample(
                algo::axis_samples(range, division)
                    .map(|parameter| (parameter, curve.evaluate(parameter)))
                    .inspect(|sample| entry.samples.push(*sample)),
                |sample| sample.1.distance2(point),
            )
            .map_or(range.0, |sample| sample.0);
            (entry, result)
        },
    )
}

const fn identical_range(lhs: (f64, f64), rhs: (f64, f64)) -> bool {
    lhs.0.to_bits() == rhs.0.to_bits() && lhs.1.to_bits() == rhs.1.to_bits()
}
#[cfg(test)]
thread_local! {
    pub(super) static PRESEARCH_BUILDS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

const fn identical_parameter_ranges(
    lhs: SurfaceParameterRange,
    rhs: SurfaceParameterRange,
) -> bool {
    identical_range(lhs.0, rhs.0) && identical_range(lhs.1, rhs.1)
}

/// Return the same discrete seed as the uniform generic scan. The const
/// mapping kind distinguishes polynomial coordinates from homogeneous ones
/// even when their underlying control-point types happen to coincide.
pub(super) fn presearch<S, C, const RATIONAL: bool>(
    surface: &S,
    bsp: &BsplineSurface<C>,
    point: S::Point,
    (profile_range, cross_range): SurfaceParameterRange,
    division: usize,
    convert: impl Fn(C) -> S::Point,
) -> (f64, f64)
where
    S: ParametricSurface,
    C: ControlPoint<f64> + PartialEq + 'static,
    S::Point: Bounded<Scalar = f64> + MetricSpace<Metric = f64> + 'static,
{
    let started = presearch_trace::begin();
    let (profile_degree, cross_degree) = bsp.degrees();
    let (profile_knots, cross_knots) = &bsp.knot_vecs;
    // The separable kernel reproduces only the non-degenerate branch of
    // `derivative_mn`; defer any zero-range surface to the generic scan so
    // the degenerate corner cases stay byte-for-byte unchanged.
    if division == 0
        || profile_knots.range_length().is_zero()
        || cross_knots.range_length().is_zero()
    {
        return algo::surface::presearch(surface, point, (profile_range, cross_range), division);
    }
    // Spec 014 W3: the separable fast path scans the SAME grid as
    // `algo::surface::presearch`, so it charges the same nodes -- otherwise
    // the unit would read lower purely because a surface took the fast path.
    // (The degenerate early return above delegates and is charged there.)
    algo::surface::charge_presearch_nodes(algo::surface::presearch_nodes(division));
    // Use the exact same finite-distance comparison and first-minimum
    // policy as the generic sampler, including its domain-start fallback.
    let nearest = |samples: &[(f64, f64, S::Point)]| {
        algo::minimum_finite_sample(samples.iter().copied(), |sample| sample.2.distance2(point))
            .map_or((profile_range.0, cross_range.0), |(first, second, _)| {
                (first, second)
            })
    };
    if let Some((result, indexed, built)) =
        cached_grid::<CachedPresearchGrid<C, S::Point, RATIONAL>, _>(&PRESEARCH_GRIDS, |entry| {
            (entry.division == division
                && identical_parameter_ranges(entry.range, (profile_range, cross_range))
                && entry.surface == *bsp)
                .then(|| {
                    let count = entry.seen.get().saturating_add(1);
                    entry.seen.set(count);
                    let built = count == SPATIAL_INDEX_MIN_QUERIES;
                    if built {
                        *entry.index.borrow_mut() = SeedSpatialIndex::build(&entry.samples);
                    }
                    let index = entry
                        .index
                        .borrow()
                        .as_ref()
                        .and_then(|tree| tree.nearest(&entry.samples, point));
                    let indexed = index.is_some();
                    let result = index.map_or_else(
                        || nearest(&entry.samples),
                        |i| (entry.samples[i].0, entry.samples[i].1),
                    );
                    (result, indexed, built)
                })
        })
    {
        presearch_trace::seed(true, indexed, built, started);
        return result;
    }

    let cross_basis: Vec<_> = algo::axis_samples(cross_range, division)
        .map(|parameter| {
            (
                parameter,
                cross_knots.bspline_basis_functions_unchecked(cross_degree, 0, parameter),
            )
        })
        .collect();
    let mut samples = Vec::with_capacity(cross_basis.len().saturating_mul(cross_basis.len()));
    for first in algo::axis_samples(profile_range, division) {
        let profile_basis =
            profile_knots.bspline_basis_functions_unchecked(profile_degree, 0, first);
        for (second, basis) in &cross_basis {
            let position = convert(C::from_vec(bsp.combine_basis(&profile_basis, basis)));
            samples.push((first, *second, position));
        }
    }
    let result = nearest(&samples);
    #[cfg(test)]
    PRESEARCH_BUILDS.with(|count| count.set(count.get() + 1));
    remember_grid(&PRESEARCH_GRIDS, |_| {
        (
            Box::new(CachedPresearchGrid::<C, S::Point, RATIONAL> {
                surface: bsp.clone(),
                range: (profile_range, cross_range),
                division,
                samples,
                seen: Cell::new(1),
                index: RefCell::new(None),
            }),
            (),
        )
    });
    presearch_trace::seed(false, false, false, started);
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::{BoundedSurface, KnotVector, Point3};

    fn polynomial_surface() -> BsplineSurface<Point3> {
        BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(3), KnotVector::bezier_knot(1)),
            vec![
                vec![Point3::new(2., 0., 0.), Point3::new(2., 0., 1.)],
                vec![Point3::new(2.5, 1., 0.), Point3::new(2.5, 1., 1.)],
                vec![Point3::new(3.5, 0.2, 0.), Point3::new(3.5, 0.2, 1.)],
                vec![Point3::new(4., 1., 0.), Point3::new(4., 1., 1.)],
            ],
        )
    }

    fn check(
        surface: &BsplineSurface<Point3>,
        point: Point3,
        range: SurfaceParameterRange,
        division: usize,
    ) {
        let actual = presearch::<_, _, false>(
            surface,
            surface,
            point,
            range,
            division,
            std::convert::identity,
        );
        let expected = algo::surface::presearch(surface, point, range, division);
        assert_eq!(
            [actual.0.to_bits(), actual.1.to_bits()],
            [expected.0.to_bits(), expected.1.to_bits()]
        );
    }

    #[test]
    fn polynomial_presearch_reuses_exact_grid_and_index() {
        let surface = polynomial_surface();
        let full = surface.range_tuple();
        let point = Point3::new(2.6, 0.3, 0.7);
        let builds = || PRESEARCH_BUILDS.with(Cell::get);
        let initial = builds();
        for i in 0..SPATIAL_INDEX_MIN_QUERIES + 2 {
            let q = Point3::new(crate::usize_to_f64(i % 61).mul_add(0.03, 2.1), 0.25, 0.5);
            check(&surface, q, full, 50);
        }
        assert_eq!(builds(), initial + 1);
        PRESEARCH_GRIDS.with(|grids| {
            let grids = grids.borrow();
            let entry = grids
                .iter()
                .filter_map(|entry| {
                    entry.downcast_ref::<CachedPresearchGrid<Point3, Point3, false>>()
                })
                .find(|entry| entry.surface == surface && entry.range == full)
                .expect("polynomial grid");
            assert!(entry.index.borrow().is_some());
        });
        // Nonfinite queries retain the original scan's default result.
        check(&surface, Point3::new(f64::NAN, 0., 0.), full, 50);
        // Range, resolution and geometry are independent cache-key dimensions.
        let subdomain = ((0.2, 0.7), (0.1, 0.6));
        check(&surface, point, subdomain, 50);
        check(&surface, Point3::new(f64::NAN, 0., 0.), subdomain, 50);
        check(&surface, point, full, 12);
        let mut changed = surface;
        changed.control_points[1][0].y += 0.07;
        check(&changed, point, full, 50);
        assert_eq!(builds(), initial + 4);
        check(&changed, point, full, 0);
        assert_eq!(builds(), initial + 4);
    }
}
