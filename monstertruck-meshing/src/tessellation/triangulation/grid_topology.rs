//! Topological equivalences within a complete parameter grid.
//!
//! Only declared periodic seams and sampled collapsed boundary sections
//! identify positions. UV and normal attributes remain chart-local.

use super::{KERNEL_EPSILON, MetricSpace, Point3, PreMeshableSurface};
use monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES;

pub(super) fn covers_period(range: (f64, f64), period: Option<f64>) -> bool {
    period.is_some_and(|period| {
        period.is_finite()
            && period > 0.0
            && ((range.1 - range.0).abs() - period).abs()
                <= period * DEFAULT_NUMERICAL_TOLERANCES.mesh_periodic_span_relative
    })
}

struct Identities(Vec<usize>);

impl Identities {
    fn root(&mut self, mut id: usize) -> usize {
        while self.0[id] != id {
            self.0[id] = self.0[self.0[id]];
            id = self.0[id];
        }
        id
    }

    fn join(&mut self, a: usize, b: usize) {
        let a = self.root(a);
        let b = self.root(b);
        self.0[a.max(b)] = a.min(b);
    }

    fn finish(mut self) -> Vec<usize> {
        for id in 0..self.0.len() {
            self.0[id] = self.root(id);
        }
        self.0
    }
}

pub(super) fn position_identities(
    surface: &impl PreMeshableSurface,
    u: &[f64],
    v: &[f64],
    positions: &[Point3],
    periodic_u: bool,
    periodic_v: bool,
) -> Vec<usize> {
    let nu = u.len();
    let nv = v.len();
    let index = |i, j| i * nv + j;
    let mut ids = Identities((0..positions.len()).collect());
    let coincident = |a: usize, b: usize| positions[a].distance(positions[b]) <= KERNEL_EPSILON;
    if periodic_u {
        if (0..nv).all(|j| coincident(index(0, j), index(nu - 1, j))) {
            for j in 0..nv {
                ids.join(index(0, j), index(nu - 1, j));
            }
        }
        for j in [0, nv - 1] {
            let origin = index(0, j);
            if (0..nu).all(|i| coincident(origin, index(i, j)))
                && u.windows(2).all(|pair| {
                    surface
                        .evaluate(f64::midpoint(pair[0], pair[1]), v[j])
                        .distance(positions[origin])
                        <= KERNEL_EPSILON
                })
            {
                for i in 1..nu {
                    ids.join(origin, index(i, j));
                }
            }
        }
    }
    if periodic_v {
        if (0..nu).all(|i| coincident(index(i, 0), index(i, nv - 1))) {
            for i in 0..nu {
                ids.join(index(i, 0), index(i, nv - 1));
            }
        }
        for i in [0, nu - 1] {
            let origin = index(i, 0);
            if (0..nv).all(|j| coincident(origin, index(i, j)))
                && v.windows(2).all(|pair| {
                    surface
                        .evaluate(u[i], f64::midpoint(pair[0], pair[1]))
                        .distance(positions[origin])
                        <= KERNEL_EPSILON
                })
            {
                for j in 1..nv {
                    ids.join(origin, index(i, j));
                }
            }
        }
    }
    ids.finish()
}
