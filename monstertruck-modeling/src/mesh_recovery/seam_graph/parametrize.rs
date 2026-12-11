//! Source-locus-preserving, jointly coordinated chord-length parameter proposals.
//!
//! A degree-one source tensor has the identical geometric cell under any
//! strictly increasing replacement station sequence: the correspondence is
//! piecewise affine in each axis. We compare the actual cubic candidate
//! against that reparameterized source, never against a sampled surrogate.
//! Events that traverse the same two topological endpoint handles must have
//! the same interval ratio (or its reciprocal on a reversed axis). Solve
//! these equality components in log space before constructing any knots.
mod feasibility;
use super::super::coupled_seams::NativeShell;
use super::{
    EdgePolicy, GraphOptions, GraphParameterization, Station,
    handles::{Handle, links},
    lattice::Lattice,
};
use crate::{Point3, Surface};
use feasibility::{LogInterval, choose, pair_interval};
use std::collections::{BTreeMap, BTreeSet};

type EventRatios = BTreeMap<Station, f64>;
type EventIntervals = BTreeMap<Station, LogInterval>;
type PairEvents = BTreeMap<(Handle, Handle), Vec<(Station, i8)>>;

fn chord(a: Point3, b: Point3) -> f64 {
    let d = b - a;
    d.x.hypot(d.y).hypot(d.z)
}

fn preferred_lengths(net: &[Vec<Point3>], axis: usize) -> Option<Vec<f64>> {
    let size = [net.len(), net.first()?.len()];
    let count = size[1 - axis];
    let divisor = f64::from(u32::try_from(count).ok()?);
    (0..size[axis] - 1)
        .map(|i| {
            let mean = (0..count)
                .map(|j| {
                    let (a, b) = if axis == 0 {
                        (net[i][j], net[i + 1][j])
                    } else {
                        (net[j][i], net[j][i + 1])
                    };
                    chord(a, b) / divisor
                })
                .sum::<f64>();
            (mean.is_finite() && mean > 0.0).then_some(mean)
        })
        .collect()
}

fn inventory(
    source: &NativeShell,
    lattices: &BTreeMap<usize, Lattice>,
    policies: &[EdgePolicy],
    options: GraphOptions,
) -> Option<(EventRatios, PairEvents, EventIntervals)> {
    let mut preferred = BTreeMap::new();
    let mut pairs = PairEvents::new();
    let mut intervals = EventIntervals::new();
    for (&face, lattice) in lattices {
        let Surface::BsplineSurface(surface) = &source.faces[face].surface else {
            return None;
        };
        let lengths = [
            preferred_lengths(surface.control_points(), 0),
            preferred_lengths(surface.control_points(), 1),
        ];
        for event in lattice.events(face) {
            let k = &lattice.stations[event.axis];
            let ratio = lengths[event.axis].as_ref().map_or_else(
                || {
                    (k[event.index + 1] - k[event.index]).ln()
                        - (k[event.index] - k[event.index - 1]).ln()
                },
                |l| l[event.index].ln() - l[event.index - 1].ln(),
            );
            preferred.insert(event, if ratio.is_finite() { ratio } else { 0.0 });
            let Some(event_links) = links(source, lattice, event) else {
                continue;
            };
            if options.parameterization == GraphParameterization::FeasibleChordLength
                && let Some((a, b)) = pair_interval(source, policies, event_links[0].1, options)
                    .zip(pair_interval(source, policies, event_links[1].1, options))
            {
                let lo = a[0].max(b[0]);
                let hi = a[1].min(b[1]);
                if lo <= hi {
                    intervals.insert(event, [lo, hi]);
                }
            }
            for (_, link) in event_links {
                let (pair, sign) = if link.first < link.last {
                    ((link.first, link.last), 1)
                } else {
                    ((link.last, link.first), -1)
                };
                pairs.entry(pair).or_default().push((event, sign));
            }
        }
    }
    Some((preferred, pairs, intervals))
}

fn reconcile(
    preferred: &EventRatios,
    pairs: PairEvents,
    intervals: &EventIntervals,
) -> Option<EventRatios> {
    let mut adjacent = BTreeMap::<Station, Vec<(Station, i8)>>::new();
    for events in pairs.into_values() {
        let Some(&(first, sign)) = events.first() else {
            continue;
        };
        for &(other, orientation) in events.iter().skip(1) {
            let ratio = sign * orientation;
            adjacent.entry(first).or_default().push((other, ratio));
            adjacent.entry(other).or_default().push((first, ratio));
        }
    }
    let mut seen = BTreeSet::new();
    let mut output = BTreeMap::new();
    for &root in preferred.keys() {
        if seen.contains(&root) {
            continue;
        }
        let mut signs = BTreeMap::from([(root, 1_i8)]);
        let mut stack = vec![root];
        let mut reversed_cycle = false;
        while let Some(event) = stack.pop() {
            let sign = signs[&event];
            for &(other, orientation) in adjacent.get(&event).into_iter().flatten() {
                let next = sign * orientation;
                if let Some(&old) = signs.get(&other) {
                    reversed_cycle |= old != next;
                } else {
                    signs.insert(other, next);
                    stack.push(other);
                }
            }
        }
        let count = f64::from(u32::try_from(signs.len()).ok()?);
        let mean = if reversed_cycle {
            0.0
        } else {
            signs
                .iter()
                .map(|(e, &sign)| preferred[e] * f64::from(sign) / count)
                .sum::<f64>()
        };
        let mean = if reversed_cycle {
            0.0
        } else {
            let component = signs
                .iter()
                .filter_map(|(event, &sign)| {
                    let [lo, hi] = *intervals.get(event)?;
                    Some(if sign > 0 { [lo, hi] } else { [-hi, -lo] })
                })
                .collect::<Vec<_>>();
            choose(&component, mean)
        };
        if !mean.is_finite() {
            return None;
        }
        for (event, sign) in signs {
            seen.insert(event);
            output.insert(event, mean * f64::from(sign));
        }
    }
    Some(output)
}

fn stations(original: &[f64], ratios: impl Iterator<Item = f64>) -> Option<Vec<f64>> {
    let mut logs = vec![0.0_f64];
    for ratio in ratios {
        let value = logs.last()? + ratio;
        if !value.is_finite() {
            return None;
        }
        logs.push(value);
    }
    if logs.len() + 1 != original.len() {
        return None;
    }
    let max = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let weights = logs.iter().map(|&x| (x - max).exp()).collect::<Vec<_>>();
    let total = weights.iter().sum::<f64>();
    if !total.is_finite() || total <= 0.0 {
        return None;
    }
    let first = *original.first()?;
    let last = *original.last()?;
    let span = last - first;
    if !span.is_finite() || span <= 0.0 {
        return None;
    }
    let mut result = vec![first];
    let mut cumulative = 0.0;
    for &weight in weights.iter().take(weights.len() - 1) {
        cumulative += weight;
        result.push((cumulative / total).mul_add(span, first));
    }
    result.push(last);
    (result.iter().all(|x| x.is_finite()) && result.windows(2).all(|p| p[0] < p[1]))
        .then_some(result)
}

pub(super) fn coordinate(
    source: &NativeShell,
    lattices: &mut BTreeMap<usize, Lattice>,
    policies: &[EdgePolicy],
    options: GraphOptions,
) -> Option<()> {
    let (preferred, pairs, intervals) = inventory(source, lattices, policies, options)?;
    let ratios = reconcile(&preferred, pairs, &intervals)?;
    for (&face, lattice) in lattices {
        for axis in 0..2 {
            let original = &lattice.stations[axis];
            let k = stations(
                original,
                (1..original.len() - 1).map(|index| ratios[&Station { face, axis, index }]),
            );
            // Extremely ill-conditioned knot sequences remain on their
            // original parameterization rather than losing a station.
            if let Some(k) = k {
                lattice.parameter_stations[axis] = k;
            }
        }
    }
    Some(())
}
