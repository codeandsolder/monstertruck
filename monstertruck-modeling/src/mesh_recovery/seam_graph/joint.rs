//! Joint edge-motion proposal over coupled vertex tangent groups.
//!
//! The cubic departure from the original chord is
//! `B_1(t) (h_0 - h_0^line) + B_2(t) (h_1 - h_1^line)`.
//! Independent endpoint balls cannot represent cancellation between those
//! terms. Keep all weighted tangent equalities and planar subspaces
//! parameterized exactly, then iteratively project the coupled roots
//! toward sampled convex edge-motion constraints. This is only a numerical
//! proposal. The existing continuous curve, rim, chart and trim proofs
//! remain the acceptance criteria.
use super::super::coupled_seams::NativeShell;
use super::{
    EdgePolicy, GraphOptions,
    handles::{Component, Constraints, Handle, Handles, baseline, components, project},
};
use crate::{InnerSpace, Vector3};
use std::collections::{BTreeMap, BTreeSet};

struct Root {
    value: Vector3,
    normals: Vec<Vector3>,
}

#[derive(Clone, Copy)]
struct Term {
    root: usize,
    scale: f64,
}

#[derive(Clone, Copy)]
struct Endpoint {
    baseline: Vector3,
    fixed: Vector3,
    term: Option<Term>,
}

impl Endpoint {
    fn value(self, roots: &[Root]) -> Vector3 {
        self.term
            .map_or(self.fixed, |t| roots[t.root].value * t.scale)
    }
    fn delta(self, roots: &[Root]) -> Vector3 { self.value(roots) - self.baseline }
}

fn finite(v: Vector3) -> bool { [v.x, v.y, v.z].iter().all(|x| x.is_finite()) }

fn install_component(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    group: Component,
    prior: &Handles,
    roots: &mut Vec<Root>,
    endpoints: &mut BTreeMap<Handle, Endpoint>,
) -> Option<()> {
    let zero = Vector3::new(0., 0., 0.);
    let root = if group.fixed.is_none() {
        let weight = group.scales.values().map(|s| s * s).sum::<f64>();
        let norm = weight.sqrt();
        let initial = group.scales.iter().try_fold(zero, |acc, (&h, &s)| {
            Some(acc + prior.get(&h).copied().unwrap_or(baseline(shell, h)?) * s)
        })?;
        let value = project(initial / norm, &group.normals);
        if !finite(value) || norm <= 0.0 {
            return None;
        }
        let index = roots.len();
        roots.push(Root {
            value,
            normals: group.normals,
        });
        Some((index, norm))
    } else {
        None
    };
    for (h, scale) in group.scales {
        let base = baseline(shell, h)?;
        let term = root.map(|(index, norm)| Term {
            root: index,
            scale: scale / norm,
        });
        let fixed = if policies.get(h.edge)?.movable {
            group.fixed.map_or(zero, |x| x * scale)
        } else {
            base
        };
        if endpoints
            .insert(
                h,
                Endpoint {
                    baseline: base,
                    fixed,
                    term,
                },
            )
            .is_some()
        {
            return None;
        }
    }
    Some(())
}

#[derive(Clone, Copy)]
struct Sample {
    ends: [Endpoint; 2],
    weights: [f64; 2],
    denominator: f64,
    radius: f64,
}

impl Sample {
    fn new(ends: [Endpoint; 2], t: f64, radius: f64) -> Option<Self> {
        let r = 1.0 - t;
        let weights = [3.0 * r * r * t, 3.0 * r * t * t];
        if ends[0]
            .term
            .zip(ends[1].term)
            .is_some_and(|(a, b)| a.root == b.root)
        {
            return None;
        }
        let denominator = ends
            .iter()
            .zip(weights)
            .filter_map(|(e, w)| Some((e.term?.scale * w).powi(2)))
            .sum::<f64>();
        denominator.is_finite().then_some(Self {
            ends,
            weights,
            denominator,
            radius,
        })
    }
    fn departure(self, roots: &[Root]) -> Vector3 {
        self.ends[0].delta(roots) * self.weights[0] + self.ends[1].delta(roots) * self.weights[1]
    }
    fn constrain(self, roots: &mut [Root], radius: f64) -> Option<()> {
        let delta = self.departure(roots);
        let norm = delta.magnitude();
        if !norm.is_finite() {
            return None;
        }
        if norm <= radius {
            return Some(());
        }
        if self.denominator <= 0.0 {
            return None;
        }
        // The squared operator norm of the two plane-restricted root
        // terms is at most the sum of their squared scalar coefficients.
        // This relaxed projected step decreases distance to any feasible
        // root vector without leaving the shared tangent subspaces.
        let excess = delta * ((1.0 - radius / norm) / self.denominator);
        for (endpoint, weight) in self.ends.into_iter().zip(self.weights) {
            if let Some(t) = endpoint.term {
                let root = roots.get_mut(t.root)?;
                root.value -= project(excess, &root.normals) * (weight * t.scale);
                if !finite(root.value) {
                    return None;
                }
            }
        }
        Some(())
    }
}

fn samples(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    endpoints: &BTreeMap<Handle, Endpoint>,
    prior: &Handles,
    options: GraphOptions,
) -> Option<Vec<Sample>> {
    let edges = endpoints.keys().map(|h| h.edge).collect::<BTreeSet<_>>();
    let mut samples = Vec::new();
    for edge in edges {
        let policy = policies.get(edge)?;
        if !policy.movable {
            continue;
        }
        let endpoint = |end| {
            let h = Handle { edge, end };
            if let Some(&v) = endpoints.get(&h) {
                return Some(v);
            }
            let base = baseline(shell, h)?;
            Some(Endpoint {
                baseline: base,
                fixed: prior.get(&h).copied().unwrap_or(base),
                term: None,
            })
        };
        let ends = [endpoint(0)?, endpoint(1)?];
        for i in 1..16 {
            samples.push(Sample::new(
                ends,
                f64::from(i) / 16.0,
                policy.motion_budget(options),
            )?);
        }
    }
    Some(samples)
}

pub(super) fn solve(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    constraints: &Constraints,
    prior: &Handles,
    options: GraphOptions,
) -> Option<Handles> {
    let mut roots = Vec::new();
    let mut endpoints = BTreeMap::new();
    for links in constraints.values() {
        for group in components(shell, policies, links, options)? {
            install_component(shell, policies, group, prior, &mut roots, &mut endpoints)?;
        }
    }
    let constraints = samples(shell, policies, &endpoints, prior, options)?;
    // Reserve room for the gaps between proposal samples. The exact
    // continuous bound remains the authoritative test after installation.
    for _ in 0..options.solver_iterations {
        if constraints
            .iter()
            .all(|c| c.departure(&roots).magnitude() <= c.radius * 0.999)
        {
            break;
        }
        for &c in &constraints {
            c.constrain(&mut roots, c.radius * 0.999)?;
        }
    }
    if !constraints
        .iter()
        .all(|c| c.departure(&roots).magnitude() <= c.radius)
    {
        return None;
    }
    endpoints
        .into_iter()
        .map(|(h, e)| {
            let value = e.value(&roots);
            (finite(value) && value.magnitude2() > 0.0).then_some((h, value))
        })
        .collect()
}
