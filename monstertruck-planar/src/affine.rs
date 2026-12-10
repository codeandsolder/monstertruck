//! Common affine graph residual bounds for piecewise-linear fields.

use crate::predicates::affine_samples;
use monstertruck_core::interval::Interval;

/// Fixed affine reference over two projected coordinates.
///
/// The reference coefficients are ordinary finite floating-point values.
/// They need not equal the exact fitted plane: residuals to these same
/// coefficients are enclosed independently by interval arithmetic.
#[derive(Clone, Copy, Debug)]
pub struct AffineGraph {
    reference: [[f32; 3]; 3],
    slopes: [f64; 2],
    constant: Option<f32>,
}

impl AffineGraph {
    /// Prepare a graph from a nondegenerate projected triangle.
    #[must_use = "Use the graph only if its reference is valid"]
    pub fn new(reference: [[f32; 3]; 3]) -> Option<Self> {
        if !reference.iter().flatten().copied().all(f32::is_finite) {
            return None;
        }
        let [a, b, c] = reference.map(|p| p.map(f64::from));
        let turn = crate::domain::turn([a[0], a[1]], [b[0], b[1]], [c[0], c[1]]);
        if !turn.is_finite() || turn == 0.0 {
            return None;
        }
        let first: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
        let second: [f64; 3] = std::array::from_fn(|i| c[i] - a[i]);
        let slopes = [
            first[2].mul_add(second[1], -first[1] * second[2]) / turn,
            first[0].mul_add(second[2], -first[2] * second[0]) / turn,
        ];
        // Even a constant reference is a valid affine function. A badly
        // conditioned fitted slope is not a reason to accept an unsafe bound.
        let slopes = if slopes.into_iter().all(f64::is_finite) {
            slopes
        } else {
            [0.; 2]
        };
        let constant =
            ((a[2] - b[2]).abs() == 0.0 && (a[2] - c[2]).abs() == 0.0).then_some(reference[0][2]);
        Some(Self {
            reference,
            slopes,
            constant,
        })
    }

    /// Enclose the residual at a vertex of either triangulation.
    #[must_use = "Accumulate residuals before bounding graph displacement"]
    pub fn residual(self, sample: [f32; 3]) -> Option<Interval> {
        if !sample.into_iter().all(f32::is_finite) {
            return None;
        }
        let origin = self.reference[0].map(|v| Interval::point(f64::from(v)));
        let delta: [Interval; 3] =
            std::array::from_fn(|i| Interval::point(f64::from(sample[i])).sub_outward(origin[i]));
        let residual = delta[2]
            .sub_outward(delta[0].scale(self.slopes[0]))
            .sub_outward(delta[1].scale(self.slopes[1]));
        residual.finite().then_some(residual)
    }

    /// Test exact affine membership using an adaptive orientation predicate.
    #[must_use = "Use exact membership for a zero-error budget"]
    pub fn exact(self, sample: [f32; 3]) -> bool {
        self.constant.map_or_else(
            || affine_samples(self.reference, sample),
            |constant| {
                sample.into_iter().all(f32::is_finite)
                    && (f64::from(sample[2]) - f64::from(constant)).abs() == 0.0
            },
        )
    }
}

/// Accumulated residual envelope for one piecewise-affine field.
#[derive(Clone, Copy, Debug)]
pub struct ResidualEnvelope {
    graph: AffineGraph,
    budget: f64,
    range: Option<Interval>,
    exact: bool,
}

impl ResidualEnvelope {
    /// Initialize a certificate with the reference triangle and fixed budget.
    #[must_use = "Use the envelope for subsequent samples of the same field"]
    pub fn new(graph: AffineGraph, budget: f64) -> Option<Self> {
        if !budget.is_finite() || budget < 0.0 {
            return None;
        }
        let mut envelope = Self {
            graph,
            budget,
            range: None,
            exact: true,
        };
        // The nondegenerate reference triangle defines the exact graph.
        // Nonzero budgets additionally require the rounded residual interval.
        if budget > 0.0 {
            for sample in graph.reference {
                envelope = envelope.extend(sample)?;
            }
        }
        Some(envelope)
    }

    /// Extend the certificate with another vertex and enforce its budget.
    ///
    /// The difference of any two linear interpolants at a common projected
    /// location is bounded by the residual range across their vertices.
    /// Exact affine membership needs no floating-point tolerance.
    #[must_use = "Use only an envelope that satisfies the supplied budget"]
    pub fn extend(mut self, sample: [f32; 3]) -> Option<Self> {
        self.exact &= self.graph.exact(sample);
        if self.budget == 0.0 {
            return self.exact.then_some(self);
        }
        let residual = self.graph.residual(sample)?;
        self.range = Some(self.range.map_or(residual, |range| range.union(residual)));
        (self.bound() <= self.budget).then_some(self)
    }

    /// Bound pointwise displacement between any two covered triangulations.
    #[must_use = "Report this bound in the original field units"]
    pub fn bound(self) -> f64 {
        if self.exact {
            0.0
        } else {
            self.range.map_or(f64::INFINITY, Interval::width)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_and_bounded_affine_residuals() {
        let graph =
            AffineGraph::new([[0., 0., 0.], [2., 0., 2.], [0., 2., 2.]]).expect("valid graph");
        let exact = ResidualEnvelope::new(graph, 0.)
            .expect("valid budget")
            .extend([1., 1., 2.])
            .expect("exact interpolation");
        assert_eq!(
            exact.bound().to_bits(),
            0.0_f64.to_bits(),
            "zero error must remain exact"
        );
        let mut envelope = ResidualEnvelope::new(graph, 0.13).expect("valid budget");
        for p in [[0., 0., 0.], [2., 0., 2.], [0., 2., 2.], [1., 1., 2.125]] {
            envelope = envelope.extend(p).expect("within budget");
        }
        assert!(
            (0.125..0.13).contains(&envelope.bound()),
            "bound encloses the displaced sample"
        );
        assert!(
            envelope.extend([1., 1., 1.875]).is_none(),
            "two opposite residuals must accumulate their full width"
        );
    }
}
