//! Numerical feasible log-ratio intervals for two weighted endpoint balls.
//!
//! The ratio r>0 relates inward controls by last=-r*first. After projecting
//! into the common linear tangent subspace, the two control balls intersect
//! iff ||r*a+b|| <= r*A+B. Use w=r/(1+r) to solve the convex inequality on
//! the bounded interval (0,1), avoiding overflow at extreme ratios.
//! This is a proposal heuristic; exact final curve and chart proofs decide
//! admission.
use super::super::super::coupled_seams::NativeShell;
use super::super::{
    EdgePolicy, GraphOptions,
    handles::{Link, add_normal, baseline, project},
};
use crate::{InnerSpace, Surface, Vector3};

pub(super) type LogInterval = [f64; 2];

fn bounded_ball(center: Vector3, radius: f64, normals: &[Vector3]) -> Option<(Vector3, f64)> {
    let projected = project(center, normals);
    let residual = (center - projected).magnitude();
    if residual > radius {
        return None;
    }
    Some((
        projected,
        ((radius - residual) * (radius + residual)).sqrt(),
    ))
}

fn roots_on_unit(a: f64, b: f64, c: f64) -> Vec<f64> {
    let mut roots = Vec::new();
    if a.abs() <= f64::EPSILON * (b.abs() + c.abs()) {
        if b != 0.0 {
            roots.push(-c / b);
        }
    } else {
        let disc = b.mul_add(b, -4.0 * a * c);
        if disc >= 0.0 {
            let q = -0.5 * (b + disc.sqrt().copysign(b));
            if q == 0.0 {
                roots.push(-b / (2.0 * a));
            } else {
                roots.extend([q / a, c / q]);
            }
        }
    }
    roots.retain(|&x| x.is_finite() && x > 0.0 && x < 1.0);
    roots.sort_by(f64::total_cmp);
    roots.dedup_by(|a, b| a.to_bits() == b.to_bits());
    roots
}

pub(super) fn ratio_interval(a: Vector3, b: Vector3, ra: f64, rb: f64) -> Option<LogInterval> {
    let scale = a.magnitude().max(b.magnitude()).max(ra).max(rb);
    if !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    let (a, b, ra, rb) = (a / scale, b / scale, ra / scale, rb / scale);
    let direction = a - b;
    let dr = ra - rb;
    let quadratic = dr.mul_add(-dr, direction.magnitude2());
    let linear = 2.0 * rb.mul_add(-dr, b.dot(direction));
    let constant = rb.mul_add(-rb, b.magnitude2());
    let mut cuts = vec![0.0];
    cuts.extend(roots_on_unit(quadratic, linear, constant));
    cuts.push(1.0);
    let feasible = |w: f64| {
        let center = b + direction * w;
        center.magnitude() <= 64.0_f64.mul_add(f64::EPSILON, dr.mul_add(w, rb))
    };
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for pair in cuts.windows(2) {
        if feasible(pair[0].midpoint(pair[1])) {
            lo = lo.min(pair[0]);
            hi = hi.max(pair[1]);
        }
    }
    // A tangent intersection is a valid limiting proposal too.
    for &w in &cuts {
        if w > 0.0 && w < 1.0 && feasible(w) {
            lo = lo.min(w);
            hi = hi.max(w);
        }
    }
    if lo > hi || hi <= 0.0 || lo >= 1.0 {
        return None;
    }
    let log_ratio = |w: f64| w.ln() - (-w).ln_1p();
    Some([log_ratio(lo), log_ratio(hi)])
}

pub(super) fn pair_interval(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    link: Link,
    options: GraphOptions,
) -> Option<LogInterval> {
    let mut normals = Vec::new();
    for h in [link.first, link.last] {
        let p = policies.get(h.edge)?;
        if p.movable {
            for &f in &p.planes {
                let Surface::Plane(plane) = &shell.faces.get(f)?.surface else {
                    return None;
                };
                add_normal(&mut normals, plane.normal())?;
            }
        }
    }
    if normals.len() >= 3 {
        return None;
    }
    let ball = |h: super::super::handles::Handle| {
        let p = policies.get(h.edge)?;
        let radius = if p.movable {
            options.geometry.max_deviation * 2.25
        } else {
            options.geometry.max_seam_residual * 0.25
        };
        bounded_ball(baseline(shell, h)?, radius, &normals)
    };
    let (a, ra) = ball(link.first)?;
    let (b, rb) = ball(link.last)?;
    ratio_interval(a, b, ra, rb)
}

/// Pick a ratio satisfying the largest number of station intervals in a
/// shared-axis component. Intersect all intervals covering a candidate and
/// move toward their interior, avoiding unnecessary boundary-only proposals.
pub(super) fn choose(intervals: &[LogInterval], preferred: f64) -> f64 {
    if intervals.is_empty() {
        return preferred;
    }
    let mut candidates = vec![preferred];
    for &[lo, hi] in intervals {
        candidates.push(preferred.clamp(lo, hi));
        if lo.is_finite() {
            candidates.push(lo);
        }
        if hi.is_finite() {
            candidates.push(hi);
        }
    }
    let mut best = preferred;
    let mut best_count = 0;
    let mut best_distance = f64::INFINITY;
    for x in candidates.into_iter().filter(|x| x.is_finite()) {
        let mut lo = f64::NEG_INFINITY;
        let mut hi = f64::INFINITY;
        let mut count = 0;
        for &[a, b] in intervals {
            if a <= x && x <= b {
                lo = lo.max(a);
                hi = hi.min(b);
                count += 1;
            }
        }
        let target = preferred.clamp(lo, hi);
        let interior = match (lo.is_finite(), hi.is_finite()) {
            (true, true) => lo.midpoint(hi),
            (true, false) => target.max(lo + 0.01),
            (false, true) => target.min(hi - 0.01),
            (false, false) => target,
        };
        let target = target.midpoint(interior);
        let distance = (target - preferred).abs();
        if count > best_count || count == best_count && distance < best_distance {
            best = target;
            best_count = count;
            best_distance = distance;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ratio_interval_adapts_to_unequal_chords_and_rejects_reversals() {
        let a = Vector3::new(-1., 0., 0.);
        let b = Vector3::new(3., 0., 0.);
        let interval = ratio_interval(a, b, 0.01, 0.01).expect("positive ratio");
        assert!(interval[0] < 3.0_f64.ln() && interval[1] > 3.0_f64.ln());
        assert!(interval[0] > 0.0);
        assert!(ratio_interval(-a, b, 0.01, 0.01).is_none());
    }
    #[test]
    fn shared_ratio_maximizes_compatible_events() {
        let intervals = [[0.0, 1.0], [0.5, 1.5], [1.75, 2.0]];
        assert!((0.5..=1.0).contains(&choose(&intervals, 1.9)));
    }
}
