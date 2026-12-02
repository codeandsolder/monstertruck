//! Scalar-generic uniform sampling for both trait families. Geometry is
//! supplied as a distance evaluator, so neither trait needs an adapter.

use super::surface::{charge_presearch_nodes, presearch_nodes};
use num_traits::Float;

/// Include the exact authored endpoints, including descending ranges and
/// signed zero. A zero-division grid evaluates only its start.
fn axis_samples<S: Float>(range: (S, S), division: usize) -> impl Iterator<Item = S> + Clone {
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

/// Select the first strict minimum, ignoring non-finite distances. When
/// every evaluation is unusable, return the actual domain start, never an
/// unrelated zero parameter.
fn nearest_sample<S: Float, P: Copy>(
    samples: impl IntoIterator<Item = P>,
    start: P,
    mut distance: impl FnMut(P) -> S,
) -> P {
    let mut best = start;
    let mut minimum = S::infinity();
    for parameter in samples {
        let residual = distance(parameter);
        if residual.is_finite() && residual < minimum {
            minimum = residual;
            best = parameter;
        }
    }
    best
}

pub(crate) fn nearest_curve_parameter<S: Float>(
    range: (S, S),
    division: usize,
    distance: impl FnMut(S) -> S,
) -> S {
    nearest_sample(axis_samples(range, division), range.0, distance)
}

pub(crate) fn nearest_surface_parameter<S: Float>(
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
