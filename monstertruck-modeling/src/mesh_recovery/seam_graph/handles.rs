//! Numerical proposal solver for weighted shared endpoint constraints.
//!
//! Every unknown is the inward Bézier handle at one topological edge
//! endpoint. A C1 station relates two handles by the signed ratio of the
//! original knot intervals. All constraints in a component share one
//! topological vertex. Actual installed curves and tensor traces are
//! certified independently; this solver is deliberately only a proposal.
use super::super::coupled_seams::{NativeShell, line_points};
use super::{EdgePolicy, GraphOptions, Station, lattice::Lattice};
use crate::{InnerSpace, Surface, Vector3};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub(super) struct Handle {
    pub edge: usize,
    pub end: usize,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Link {
    pub first: Handle,
    pub last: Handle,
    pub ratio: f64,
}

pub(super) type Constraints = BTreeMap<usize, Vec<Link>>;
pub(super) type Handles = BTreeMap<Handle, Vector3>;

fn vertex(shell: &NativeShell, h: Handle) -> Option<usize> {
    let edge = shell.edges.get(h.edge)?;
    Some(if h.end == 0 {
        edge.vertices.0
    } else {
        edge.vertices.1
    })
}

pub(super) fn links(
    shell: &NativeShell,
    lattice: &Lattice,
    event: Station,
) -> Option<[(usize, Link); 2]> {
    let k = &lattice.parameter_stations[event.axis];
    let left = k[event.index] - k[event.index - 1];
    let right = k[event.index + 1] - k[event.index];
    let ratio = -right / left;
    if !ratio.is_finite() || ratio == 0.0 {
        return None;
    }
    let pair = |side: usize| {
        let rim = &lattice.rims[event.axis][side];
        let a = rim[event.index - 1];
        let b = rim[event.index];
        let first = Handle {
            edge: a.edge,
            end: usize::from(a.forward),
        };
        let last = Handle {
            edge: b.edge,
            end: usize::from(!b.forward),
        };
        let v = vertex(shell, first)?;
        (first != last && vertex(shell, last)? == v).then_some((v, Link { first, last, ratio }))
    };
    Some([pair(0)?, pair(1)?])
}

pub(super) fn baseline(shell: &NativeShell, h: Handle) -> Option<Vector3> {
    let ends = line_points(shell, h.edge)?;
    Some((ends[1 - h.end] - ends[h.end]) / 3.0)
}

fn finite(v: Vector3) -> bool { [v.x, v.y, v.z].iter().all(|x| x.is_finite()) }

pub(super) fn add_normal(normals: &mut Vec<Vector3>, n: Vector3) -> Option<()> {
    if !finite(n) {
        return None;
    }
    let mut residual = n;
    // Reorthogonalize to reduce numerical loss near dependent planes.
    for _ in 0..2 {
        for &axis in normals.iter() {
            residual -= axis * residual.dot(axis);
        }
    }
    let size = residual.magnitude();
    if size > 1e-12 {
        normals.push(residual / size);
    }
    Some(())
}

pub(super) fn project(mut x: Vector3, normals: &[Vector3]) -> Vector3 {
    for &n in normals {
        x -= n * x.dot(n);
    }
    x
}

#[derive(Clone, Copy)]
struct Ball {
    center: Vector3,
    radius: f64,
}
impl Ball {
    fn contains(self, x: Vector3) -> bool {
        (x - self.center).magnitude()
            <= 1e-12_f64.mul_add(self.radius.max(self.center.magnitude()), self.radius)
    }
    fn project(self, x: Vector3) -> Vector3 {
        let delta = x - self.center;
        let length = delta.magnitude();
        if length > self.radius {
            self.center + delta * (self.radius / length)
        } else {
            x
        }
    }
}

fn choose_root(
    balls: &[Ball],
    initial: Vector3,
    fixed: Option<Vector3>,
    iterations: usize,
) -> Option<Vector3> {
    if let Some(x) = fixed {
        return (finite(x) && balls.iter().all(|b| b.contains(x))).then_some(x);
    }
    let mut x = initial;
    let mut corrections = vec![Vector3::new(0., 0., 0.); balls.len()];
    for _ in 0..iterations {
        if finite(x) && balls.iter().all(|b| b.contains(x)) {
            return Some(x);
        }
        for (ball, correction) in balls.iter().zip(&mut corrections) {
            let y = x + *correction;
            x = ball.project(y);
            *correction = y - x;
        }
    }
    (finite(x) && balls.iter().all(|b| b.contains(x))).then_some(x)
}

// One connected weighted tangent group. Each handle is a signed scalar
// multiple of a common root, restricted to the incident plane subspace.
// Unsupported edge endpoints prescribe that root rather than moving.
pub(super) struct Component {
    pub scales: BTreeMap<Handle, f64>,
    pub normals: Vec<Vector3>,
    pub fixed: Option<Vector3>,
}

fn component(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    mut scales: BTreeMap<Handle, f64>,
    options: GraphOptions,
) -> Option<Component> {
    let max_scale = scales.values().map(|x| x.abs()).fold(0.0, f64::max);
    if !max_scale.is_finite() || max_scale == 0.0 {
        return None;
    }
    for s in scales.values_mut() {
        *s /= max_scale;
        if !s.is_finite() || *s == 0.0 {
            return None;
        }
    }
    let mut normals = Vec::new();
    let mut fixed = None;
    for (&handle, &scale) in &scales {
        let p = policies.get(handle.edge)?;
        let base = baseline(shell, handle)?;
        if p.movable {
            for &f in &p.planes {
                let Surface::Plane(plane) = &shell.faces.get(f)?.surface else {
                    return None;
                };
                add_normal(&mut normals, plane.normal())?;
            }
        } else {
            let x = base / scale;
            if let Some(existing) = fixed {
                let residual: Vector3 = x - existing;
                if residual.magnitude() * scale.abs() > options.geometry.max_seam_residual * 0.25 {
                    return None;
                }
            } else {
                fixed = Some(x);
            }
        }
    }
    if normals.len() >= 3 && fixed.is_none() {
        return None;
    }
    Some(Component {
        scales,
        normals,
        fixed,
    })
}

fn solve_component(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    component: Component,
    options: GraphOptions,
    proposal_factor: f64,
) -> Option<Handles> {
    let Component {
        scales,
        normals,
        fixed,
    } = component;
    let mut initial = Vector3::new(0., 0., 0.);
    let mut weight = 0.0;
    for (&handle, &scale) in &scales {
        initial += baseline(shell, handle)? * scale;
        weight = scale.mul_add(scale, weight);
    }
    let mut balls = Vec::new();
    for (&handle, &scale) in &scales {
        let base = baseline(shell, handle)? / scale;
        let radius =
            policies.get(handle.edge)?.motion_budget(options) * proposal_factor / scale.abs();
        // Reduce the 3D error ball to its intersection with the common
        // linear tangent subspace. Fixed roots are checked directly.
        if fixed.is_some() {
            balls.push(Ball {
                center: base,
                radius,
            });
        } else {
            let center = project(base, &normals);
            let residual = (base - center).magnitude();
            if residual > radius {
                return None;
            }
            balls.push(Ball {
                center,
                radius: ((radius - residual) * (radius + residual)).sqrt(),
            });
        }
    }
    let root = choose_root(
        &balls,
        project(initial / weight, &normals),
        fixed,
        options.solver_iterations,
    )?;
    if !finite(root) {
        return None;
    }
    scales
        .into_iter()
        .map(|(h, s)| {
            let b = baseline(shell, h)?;
            let value = if policies[h.edge].movable {
                root * s
            } else {
                b
            };
            (finite(value) && value.magnitude2() > 0.0).then_some((h, value))
        })
        .collect()
}

/// Discover the weighted tangent groups without choosing their roots.
pub(super) fn components(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    links: &[Link],
    options: GraphOptions,
) -> Option<Vec<Component>> {
    let mut adjacency = BTreeMap::<Handle, Vec<(Handle, f64)>>::new();
    for l in links {
        adjacency
            .entry(l.first)
            .or_default()
            .push((l.last, l.ratio));
        adjacency
            .entry(l.last)
            .or_default()
            .push((l.first, l.ratio.recip()));
    }
    if adjacency.len() > options.max_vertex_handles {
        return None;
    }
    let mut seen = BTreeSet::new();
    let mut output = Vec::new();
    for &root in adjacency.keys() {
        if seen.contains(&root) {
            continue;
        }
        let mut scales = BTreeMap::from([(root, 1.0)]);
        let mut stack = vec![root];
        while let Some(h) = stack.pop() {
            let scale = scales[&h];
            for &(other, ratio) in &adjacency[&h] {
                let next = scale * ratio;
                if !next.is_finite() || next == 0.0 {
                    return None;
                }
                if let Some(old) = scales.get(&other) {
                    // Inconsistent parameter ratios around a cycle cannot
                    // carry a common nonzero tangent. This is a proposal
                    // check; the exact candidate rim proof follows.
                    if (next - old).abs() > 1e-10 * next.abs().max(old.abs()) {
                        return None;
                    }
                } else {
                    scales.insert(other, next);
                    stack.push(other);
                }
            }
        }
        seen.extend(scales.keys().copied());
        output.push(component(shell, policies, scales, options)?);
    }
    Some(output)
}

// Retain the inexpensive independent vertex proposal for the common case.
pub(super) fn solve(
    shell: &NativeShell,
    policies: &[EdgePolicy],
    links: &[Link],
    options: GraphOptions,
    proposal_factor: f64,
) -> Option<Handles> {
    let mut output = Handles::new();
    for component in components(shell, policies, links, options)? {
        output.extend(solve_component(
            shell,
            policies,
            component,
            options,
            proposal_factor,
        )?);
    }
    Some(output)
}
