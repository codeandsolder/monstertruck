//! Joint correspondence of the complete oriented boundary incidence graph.
//! A nearby point or carrier is only a possible match. The chains constrain
//! both bijections simultaneously, including endpoint order and multiplicity.

use super::metric::Metric;
use super::{
    chain_endpoints, chain_supports, counts, endpoints, map_chain_geometry, point_cell,
    structural_match,
};
use crate::boundary_proof::{
    AnalyticBoundarySignature, BoundaryChainKey, OrientedSupportKey, PointKey,
};
use std::collections::BTreeMap;

type Pair = (usize, usize);

struct Chain<'a> {
    key: &'a BoundaryChainKey,
    count: usize,
    supports: [usize; 2],
    endpoints: Option<[usize; 2]>,
}

struct Boundary<'a> {
    supports: Vec<(&'a OrientedSupportKey, usize)>,
    points: Vec<PointKey>,
    chains: Vec<Chain<'a>>,
}

impl<'a> Boundary<'a> {
    fn new(signature: &'a AnalyticBoundarySignature) -> Option<Self> {
        let supports = counts(&signature.supports).into_iter().collect::<Vec<_>>();
        let indices = supports
            .iter()
            .enumerate()
            .map(|(index, (key, _))| (*key, index))
            .collect::<BTreeMap<_, _>>();
        let points = endpoints(signature).into_iter().collect::<Vec<_>>();
        let chains = counts(&signature.chains)
            .into_iter()
            .map(|(key, count)| {
                let pair = super::chain_support_keys(key);
                let supports = [*indices.get(&pair[0])?, *indices.get(&pair[1])?];
                let endpoints = match chain_endpoints(key) {
                    Some([first, second]) => Some([
                        points.binary_search(&first).ok()?,
                        points.binary_search(&second).ok()?,
                    ]),
                    None => None,
                };
                Some(Chain {
                    key,
                    count,
                    supports,
                    endpoints,
                })
            })
            .collect::<Option<_>>()?;
        Some(Self {
            supports,
            points,
            chains,
        })
    }
}

/// A complete local chain match induces assignments in both global
/// bijections. A chain may have no endpoints (a complete periodic trim).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Match {
    target: usize,
    supports: [Pair; 2],
    endpoints: Option<[Pair; 2]>,
}

const fn consistent_pair([first, second]: [Pair; 2]) -> bool {
    (first.0 == second.0) == (first.1 == second.1)
}

const fn paired(source: [usize; 2], target: [usize; 2]) -> [Pair; 2] {
    [(source[0], target[0]), (source[1], target[1])]
}

fn endpoint_pairs(
    source: &Chain<'_>,
    target: &Chain<'_>,
    reverse: bool,
) -> Result<Option<[Pair; 2]>, ()> {
    match (source.endpoints, target.endpoints) {
        (None, None) => Ok(None),
        (Some(source), Some(mut target)) => {
            if reverse {
                target.reverse();
            }
            let pairs = paired(source, target);
            consistent_pair(pairs).then_some(Some(pairs)).ok_or(())
        }
        _ => Err(()),
    }
}

/// Normalize only the proposed incidence permutations. The actual chain's
/// typed geometric fields, rational weights, branch, and traversal are
/// still compared using the original unrounded witnesses.
fn chain_geometry_matches(
    target: &BoundaryChainKey,
    source: &BoundaryChainKey,
    swap_supports: bool,
    reverse: bool,
    metric: &Metric<'_>,
) -> bool {
    let mut remapped = source.clone();
    chain_supports(&mut remapped).clone_from(super::chain_support_keys(target));
    if swap_supports
        && let BoundaryChainKey::CylinderIntersection {
            primary_is_second, ..
        } = &mut remapped
    {
        *primary_is_second = !*primary_is_second;
    }
    if let (
        BoundaryChainKey::ScrewTrim {
            curve: target_curve,
            ..
        },
        BoundaryChainKey::ScrewTrim { curve, .. },
    ) = (target, &mut remapped)
    {
        // The real rational coefficients are compared below by the
        // complete ordered metric. Only endpoint cells are remapped here.
        curve.clone_from(target_curve);
    }
    if reverse {
        let (BoundaryChainKey::Open { endpoints_mm, .. }
        | BoundaryChainKey::ScrewTrim { endpoints_mm, .. }) = &mut remapped
        else {
            return false;
        };
        endpoints_mm.reverse();
    }
    structural_match(target, &remapped, map_chain_geometry, &|a, b| {
        metric.fits(a, b)
    }) && metric.chain_matches(target, source, reverse)
}

fn local_matches(
    source: &Chain<'_>,
    target: &Chain<'_>,
    target_index: usize,
    support_fits: &[Vec<bool>],
    metric: &Metric<'_>,
) -> Vec<Match> {
    if source.count != target.count
        || std::mem::discriminant(source.key) != std::mem::discriminant(target.key)
    {
        return Vec::new();
    }
    let mut matches = Vec::new();
    for swap_supports in [false, true] {
        let mut target_supports = target.supports;
        if swap_supports {
            target_supports.reverse();
        }
        let supports = paired(source.supports, target_supports);
        if !consistent_pair(supports) || !supports.iter().all(|&(from, to)| support_fits[from][to])
        {
            continue;
        }
        for reverse in [false, true] {
            if reverse
                && !matches!(
                    source.key,
                    BoundaryChainKey::Open { .. } | BoundaryChainKey::ScrewTrim { .. }
                )
            {
                continue;
            }
            let Ok(endpoints) = endpoint_pairs(source, target, reverse) else {
                continue;
            };
            if chain_geometry_matches(target.key, source.key, swap_supports, reverse, metric) {
                let candidate = Match {
                    target: target_index,
                    supports,
                    endpoints,
                };
                if !matches.contains(&candidate) {
                    matches.push(candidate);
                }
            }
        }
    }
    matches
}

fn candidates(
    target: &Boundary<'_>,
    source: &Boundary<'_>,
    metric: &Metric<'_>,
) -> Vec<Vec<Match>> {
    let support_fits = source
        .supports
        .iter()
        .map(|&(source, count)| {
            target
                .supports
                .iter()
                .map(|&(target, other)| count == other && metric.support_matches(target, source))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    source
        .chains
        .iter()
        .map(|chain| {
            let mut options = target
                .chains
                .iter()
                .enumerate()
                .flat_map(|(index, other)| {
                    local_matches(chain, other, index, &support_fits, metric)
                })
                .collect::<Vec<_>>();
            // Ordering is only a search heuristic. Neither proximity nor exact
            // cell identity can override the complete incidence constraints.
            options.sort_by_key(|candidate| {
                let displacement = candidate
                    .endpoints
                    .into_iter()
                    .flatten()
                    .map(|(from, to)| {
                        source.points[from]
                            .into_iter()
                            .zip(target.points[to])
                            .map(|(a, b)| u128::from(a.abs_diff(b)))
                            .sum::<u128>()
                    })
                    .sum::<u128>();
                (
                    target.chains[candidate.target].key != chain.key,
                    displacement,
                    candidate.target,
                )
            });
            options
        })
        .collect()
}

struct Bijection {
    forward: Vec<Option<usize>>,
    reverse: Vec<Option<usize>>,
}

impl Bijection {
    fn new(count: usize) -> Self {
        Self {
            forward: vec![None; count],
            reverse: vec![None; count],
        }
    }

    fn accepts(&self, pairs: [Pair; 2]) -> bool {
        pairs.into_iter().all(|(from, to)| {
            self.forward[from].is_none_or(|old| old == to)
                && self.reverse[to].is_none_or(|old| old == from)
        })
    }

    fn assign(&mut self, pairs: [Pair; 2]) -> [bool; 2] {
        pairs.map(|(from, to)| {
            let inserted = self.forward[from].is_none();
            self.forward[from] = Some(to);
            self.reverse[to] = Some(from);
            inserted
        })
    }

    fn undo(&mut self, pairs: [Pair; 2], inserted: [bool; 2]) {
        for ((from, to), new) in pairs.into_iter().zip(inserted) {
            if new {
                self.forward[from] = None;
                self.reverse[to] = None;
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Applied {
    candidate: Match,
    support_inserted: [bool; 2],
    endpoint_inserted: Option<[bool; 2]>,
}

struct Search {
    assigned: Vec<bool>,
    used: Vec<bool>,
    supports: Bijection,
    endpoints: Bijection,
}

impl Search {
    fn new(chains: usize, supports: usize, endpoints: usize) -> Self {
        Self {
            assigned: vec![false; chains],
            used: vec![false; chains],
            supports: Bijection::new(supports),
            endpoints: Bijection::new(endpoints),
        }
    }

    fn accepts(&self, candidate: Match) -> bool {
        !self.used[candidate.target]
            && self.supports.accepts(candidate.supports)
            && candidate
                .endpoints
                .is_none_or(|pairs| self.endpoints.accepts(pairs))
    }

    fn apply(&mut self, source: usize, candidate: Match) -> Applied {
        self.assigned[source] = true;
        self.used[candidate.target] = true;
        Applied {
            support_inserted: self.supports.assign(candidate.supports),
            endpoint_inserted: candidate
                .endpoints
                .map(|pairs| self.endpoints.assign(pairs)),
            candidate,
        }
    }

    fn undo(&mut self, source: usize, applied: Applied) {
        self.assigned[source] = false;
        self.used[applied.candidate.target] = false;
        self.supports
            .undo(applied.candidate.supports, applied.support_inserted);
        if let Some((pairs, inserted)) = applied.candidate.endpoints.zip(applied.endpoint_inserted)
        {
            self.endpoints.undo(pairs, inserted);
        }
    }

    fn next_choice(&self, options: &[Vec<Match>]) -> Option<(usize, Vec<Match>)> {
        // Most constrained unmatched chain first. All options are tested
        // against the same partial support and endpoint assignments.
        let (source, _) = options
            .iter()
            .enumerate()
            .filter(|(index, _)| !self.assigned[*index])
            .map(|(index, choices)| {
                (
                    index,
                    choices
                        .iter()
                        .filter(|&&choice| self.accepts(choice))
                        .count(),
                )
            })
            .min_by_key(|&(_, count)| count)?;
        Some((
            source,
            options[source]
                .iter()
                .copied()
                .filter(|&choice| self.accepts(choice))
                .collect(),
        ))
    }

    fn complete(&self) -> bool {
        self.supports.forward.iter().all(Option::is_some)
            && self.endpoints.forward.iter().all(Option::is_some)
    }
}

struct Decision {
    source: usize,
    remaining: std::vec::IntoIter<Match>,
    ambiguous: bool,
    applied: Option<Applied>,
}

/// A complete admissible support bijection, not merely a boolean proof.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum SupportMatch {
    Identity,
    Mapped(Vec<usize>),
    Different,
}

/// Exact constrained matching, with an explicit work budget for ambiguous
/// alternatives rather than a geometry-size cutoff. Forced matches never
/// consume this budget; the iterative stack avoids recursion on large shells.
fn solve(options: &[Vec<Match>], supports: usize, endpoints: usize) -> Option<SupportMatch> {
    const MAX_AMBIGUOUS_BRANCHES: usize = 1 << 20;
    let mut search = Search::new(options.len(), supports, endpoints);
    let mut stack = Vec::<Decision>::new();
    let mut branches = 0;
    loop {
        let Some((source, choices)) = search.next_choice(options) else {
            return Some(if search.complete() {
                SupportMatch::Mapped(
                    search
                        .supports
                        .forward
                        .into_iter()
                        .collect::<Option<Vec<_>>>()?,
                )
            } else {
                SupportMatch::Different
            });
        };
        stack.push(Decision {
            source,
            ambiguous: choices.len() > 1,
            remaining: choices.into_iter(),
            applied: None,
        });
        loop {
            let Some(decision) = stack.last_mut() else {
                return Some(SupportMatch::Different);
            };
            if let Some(applied) = decision.applied.take() {
                search.undo(decision.source, applied);
            }
            let Some(candidate) = decision.remaining.next() else {
                stack.pop();
                continue;
            };
            if decision.ambiguous {
                branches += 1;
                if branches > MAX_AMBIGUOUS_BRANCHES {
                    return None;
                }
            }
            decision.applied = Some(search.apply(decision.source, candidate));
            break;
        }
    }
}

pub(super) fn match_supports(
    a: &AnalyticBoundarySignature,
    b: &AnalyticBoundarySignature,
    metric: &Metric<'_>,
) -> Option<SupportMatch> {
    if a == b
        && a.supports
            .iter()
            .zip(&b.supports)
            .all(|(a, b)| metric.support_matches(a, b))
        && a.chains.iter().zip(&b.chains).all(|(a, b)| {
            structural_match(a, b, map_chain_geometry, &|x, y| metric.fits(x, y))
                && metric.chain_matches(a, b, false)
        })
    {
        return Some(SupportMatch::Identity);
    }
    let target = Boundary::new(a)?;
    let source = Boundary::new(b)?;
    if target.supports.len() != source.supports.len()
        || target.points.len() != source.points.len()
        || target.chains.len() != source.chains.len()
        || source.points.iter().any(|&point| {
            !target
                .points
                .iter()
                .any(|&other| metric.fits(point_cell(other), point_cell(point)))
        })
    {
        return Some(SupportMatch::Different);
    }
    let options = candidates(&target, &source, metric);
    solve(&options, source.supports.len(), source.points.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn search_reconsiders_locally_valid_choices_instead_of_greedily_fixing_them() {
        let choice = |target, supports| Match {
            target,
            supports,
            endpoints: None,
        };
        let wrong = choice(0, [(0, 0), (1, 1)]);
        let right = choice(1, [(0, 1), (1, 0)]);
        let second = choice(0, [(0, 1), (2, 2)]);
        let third = choice(2, [(1, 0), (2, 2)]);
        assert_eq!(
            solve(
                &[
                    vec![wrong, right],
                    vec![second, choice(2, second.supports)],
                    vec![choice(1, third.supports), third]
                ],
                3,
                0
            ),
            Some(SupportMatch::Mapped(vec![1, 0, 2])),
        );
    }

    #[test]
    fn chain_matches_cannot_split_a_shared_source_vertex() {
        let first = Match {
            target: 0,
            supports: [(0, 0), (1, 1)],
            endpoints: Some([(0, 0), (1, 1)]),
        };
        let second = Match {
            target: 1,
            supports: first.supports,
            endpoints: Some([(1, 2), (2, 1)]),
        };
        assert_eq!(
            solve(&[vec![first], vec![second]], 2, 3),
            Some(SupportMatch::Different)
        );
        let consistent = Match {
            endpoints: Some([(1, 1), (2, 2)]),
            ..second
        };
        assert_eq!(
            solve(&[vec![first], vec![consistent]], 2, 3),
            Some(SupportMatch::Mapped(vec![0, 1]))
        );
    }

    #[test]
    fn ambiguous_local_options_require_consistent_complete_incidence() {
        // Two chains share source support 0. Both local assignments fit,
        // but the second chain constrains the first through that support.
        let first = Match {
            target: 0,
            supports: [(0, 0), (1, 1)],
            endpoints: None,
        };
        let alternative = Match {
            target: 1,
            supports: [(0, 1), (1, 0)],
            endpoints: None,
        };
        let second = Match {
            target: 0,
            supports: [(0, 1), (2, 2)],
            endpoints: None,
        };
        assert_eq!(
            solve(&[vec![first, alternative], vec![second]], 3, 0),
            Some(SupportMatch::Mapped(vec![1, 0, 2]))
        );
        let inconsistent = Match {
            supports: [(0, 0), (2, 2)],
            ..second
        };
        assert_eq!(
            solve(&[vec![first, alternative], vec![inconsistent]], 3, 0),
            Some(SupportMatch::Different)
        );
    }
}
