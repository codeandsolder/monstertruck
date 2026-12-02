//! Scalar-generic uniform sampling for both trait families. Geometry is
//! supplied as a distance evaluator, so neither trait needs an adapter.

use super::surface::{charge_presearch_nodes, presearch_nodes};
use num_traits::Float;

/// Include the exact authored endpoints, including descending ranges and
/// signed zero. A zero-division grid evaluates only its start.
#[must_use = "The generated axis samples must be consumed to evaluate the grid."]
pub fn axis_samples<S: Float>(range: (S, S), division: usize) -> impl Iterator<Item = S> + Clone {
    let (start, end) = range;
    let denominator = S::from(division).filter(|value| value.is_finite() && *value > S::zero());
    (0..=division).filter_map(move |index| {
        if index == 0 {
            Some(start)
        } else if index == division {
            Some(end)
        } else {
            let fraction = S::from(index)? / denominator?;
            Some(end.mul_add(fraction, start * (S::one() - fraction)))
        }
    })
}

/// Select the first sample with minimum finite distance, in iteration order.
/// Returns absence when no finite distance exists.
#[must_use = "The selected sample is the result of the distance search."]
pub fn minimum_finite_sample<S: Float, P>(
    samples: impl IntoIterator<Item = P>,
    mut distance: impl FnMut(&P) -> S,
) -> Option<P> {
    let mut best = None;
    let mut minimum = S::infinity();
    for sample in samples {
        let residual = distance(&sample);
        if residual.is_finite() && residual < minimum {
            minimum = residual;
            best = Some(sample);
        }
    }
    best
}

fn nearest_sample<S: Float, P: Copy>(
    samples: impl IntoIterator<Item = P>,
    start: P,
    mut distance: impl FnMut(P) -> S,
) -> P {
    minimum_finite_sample(samples, |&parameter| distance(parameter)).unwrap_or(start)
}

pub fn nearest_curve_parameter<S: Float>(
    range: (S, S),
    division: usize,
    distance: impl FnMut(S) -> S,
) -> S {
    nearest_sample(axis_samples(range, division), range.0, distance)
}

pub fn nearest_surface_parameter<S: Float>(
    (first_range, second_range): ((S, S), (S, S)),
    division: usize,
    distance: impl FnMut((S, S)) -> S,
) -> (S, S) {
    // Charge once per logical grid, outside the sampling loop, for either
    // trait family. Preserve the deterministic outer/inner traversal order.
    charge_presearch_nodes(presearch_nodes(division));
    let second_axis = axis_samples(second_range, division);
    let samples = axis_samples(first_range, division)
        .flat_map(move |first| second_axis.clone().map(move |second| (first, second)));
    nearest_sample(samples, (first_range.0, second_range.0), distance)
}

/// Search a uniform surface grid whose expensive factors depend separately
/// on each axis. Evaluate each factor once per axis node, then compare the
/// cross product in the same order as the ordinary surface presearch.
///
/// The distance callback combines the two factors without reevaluating
/// either. Invalid distances return the authored start if all are unusable.
#[must_use = "The selected parameter pair is the seed of the subsequent search."]
pub fn separable_surface_presearch<S: Float, A, B>(
    (first_range, second_range): ((S, S), (S, S)),
    division: usize,
    mut first_factor: impl FnMut(S) -> A,
    mut second_factor: impl FnMut(S) -> B,
    mut distance: impl FnMut(&A, &B) -> S,
) -> (S, S) {
    charge_presearch_nodes(presearch_nodes(division));
    let first_axis: Vec<_> = axis_samples(first_range, division)
        .map(|parameter| (parameter, first_factor(parameter)))
        .collect();
    let second_axis: Vec<_> = axis_samples(second_range, division)
        .map(|parameter| (parameter, second_factor(parameter)))
        .collect();
    let samples = first_axis
        .iter()
        .flat_map(|first| second_axis.iter().map(move |second| (first, second)));
    minimum_finite_sample(samples, |(first, second)| distance(&first.1, &second.1))
        .map_or((first_range.0, second_range.0), |(first, second)| {
            (first.0, second.0)
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    #[test]
    fn exact_endpoints_and_reversed_ranges_are_supported() {
        let samples = axis_samples((3.0_f64, -1.0), 4).collect::<Vec<_>>();
        assert_eq!(samples, [3.0, 2.0, 1.0, 0.0, -1.0]);
        let samples = axis_samples((-0.0_f32, 1.0), 3).collect::<Vec<_>>();
        assert_eq!(samples[0].to_bits(), (-0.0_f32).to_bits());
        assert_eq!(samples[3].to_bits(), 1.0_f32.to_bits());
    }

    #[test]
    fn ties_preserve_first_sample_and_invalid_distances_use_domain_start() {
        assert_eq!(nearest_curve_parameter((3.0_f32, 1.0), 4, |_| 1.0), 3.0);
        assert_eq!(
            nearest_curve_parameter((2.0_f64, 5.0), 4, |_| f64::NAN),
            2.0
        );
        assert_eq!(
            nearest_surface_parameter(((2.0_f64, 3.0), (4.0, 5.0)), 4, |_| f64::NAN),
            (2.0, 4.0)
        );
        assert_eq!(
            nearest_surface_parameter(((2.0_f32, 3.0), (4.0, 5.0)), 4, |(_, second)| {
                (second - 4.5).abs()
            }),
            (2.0, 4.5)
        );
    }

    #[test]
    fn separable_grid_matches_generic_and_evaluates_factors_once() {
        let first_count = Cell::new(0);
        let second_count = Cell::new(0);
        let distance_count = Cell::new(0);
        let ranges = ((3.0_f64, -1.0), (4.0, 7.0));
        for division in [0, 4, 17] {
            first_count.set(0);
            second_count.set(0);
            distance_count.set(0);
            let measure = |first: f64, second: f64| (first - 1.0).abs() + (second - 5.0).abs();
            let expected = nearest_surface_parameter(ranges, division, |(first, second)| {
                measure(first, second)
            });
            let actual = separable_surface_presearch(
                ranges,
                division,
                |first| {
                    first_count.set(first_count.get() + 1);
                    first
                },
                |second| {
                    second_count.set(second_count.get() + 1);
                    second
                },
                |&first, &second| {
                    distance_count.set(distance_count.get() + 1);
                    measure(first, second)
                },
            );
            assert_eq!(actual, expected);
            assert_eq!(first_count.get(), division + 1);
            assert_eq!(second_count.get(), division + 1);
            assert_eq!(distance_count.get(), (division + 1).pow(2));
        }
        let invalid = separable_surface_presearch(
            ranges,
            4,
            std::convert::identity,
            std::convert::identity,
            |_, _| f64::NAN,
        );
        assert_eq!(invalid, (3.0, 4.0));
    }

    #[test]
    fn visits_each_grid_node_exactly_once() {
        let count = Cell::new(0);
        let result =
            nearest_surface_parameter(((2.0_f64, 4.0), (1.0, 3.0)), 8, |(first, second)| {
                count.set(count.get() + 1);
                (first - 3.0).abs() + (second - 2.0).abs()
            });
        assert_eq!(result, (3.0, 2.0));
        assert_eq!(count.get(), 81);
        assert_eq!(presearch_nodes(usize::MAX), u64::MAX);

        count.set(0);
        let result = nearest_curve_parameter((4.0_f32, 8.0), 0, |_| {
            count.set(count.get() + 1);
            f32::NAN
        });
        assert_eq!(result, 4.0);
        assert_eq!(count.get(), 1);
    }
}
