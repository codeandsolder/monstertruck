//! Prove closed shells by necessary joins on residual exact geometry
//! classes. A forced closure is mandatory for every remaining instance
//! of its anchor class. Exhausted classes cannot participate in another
//! shell, so removing all certified copies may force further closures.
//! Accept only when these mandatory chains consume the entire multiset.
use super::{class_graph::ClassGraph, search::Solution};
use std::collections::{BTreeMap, BTreeSet};

// Bound the total candidate/profile checks even for highly ambiguous input.
const MAX_WORK: usize = 1 << 22;

type Side = (usize, usize);

struct Closure<'a> {
    graph: &'a ClassGraph,
    available: &'a [usize],
    chosen: Vec<usize>,
    used: BTreeSet<Side>,
    pending: BTreeMap<Side, usize>,
    forced: BTreeSet<Side>,
    blocked: BTreeSet<usize>,
}

enum ClosureResult {
    Closed(Vec<usize>),
    Unresolved,
}

impl<'a> Closure<'a> {
    const fn new(graph: &'a ClassGraph, available: &'a [usize]) -> Self {
        Self {
            graph,
            available,
            chosen: Vec::new(),
            used: BTreeSet::new(),
            pending: BTreeMap::new(),
            forced: BTreeSet::new(),
            blocked: BTreeSet::new(),
        }
    }

    fn compatible(&self, class: usize) -> bool {
        self.available[class] != 0 && !self.blocked.contains(&class)
    }

    // Every blocked class is removed from the candidate count of each
    // exposed pending side exactly once. A missing candidate is conclusive
    // failure of this closure; one remaining class is a necessary join.
    fn block(&mut self, class: usize, remaining: &mut usize) -> Option<bool> {
        *remaining = remaining.checked_sub(1)?;
        if self.available[class] == 0 || !self.blocked.insert(class) {
            return Some(true);
        }
        let profile = &self.graph.profiles[class];
        *remaining = remaining.checked_sub(profile.len())?;
        for side in profile {
            if let Some(count) = self.pending.get_mut(side) {
                *count = count.checked_sub(1)?;
                match *count {
                    0 => return Some(false),
                    1 => {
                        self.forced.insert(*side);
                    }
                    _ => {}
                }
            }
        }
        Some(true)
    }

    fn add(&mut self, class: usize, remaining: &mut usize) -> Option<bool> {
        if !self.compatible(class) {
            return Some(false);
        }
        let graph = self.graph;
        let profile = &graph.profiles[class];
        *remaining = remaining.checked_sub(profile.len())?;
        self.chosen.push(class);
        // Remove satisfied sides before invalidating their competitors.
        for &side in profile {
            self.used.insert(side);
            self.pending.remove(&side);
            self.forced.remove(&side);
        }
        // No other fragment on the same oriented edge side can belong to
        // this shell. Also apply the certified geometric incompatibilities.
        for &(edge, direction) in profile {
            for &other in &graph.edges[edge][direction] {
                if !self.block(other, remaining)? {
                    return Some(false);
                }
            }
        }
        for &other in &graph.excluded[class] {
            if !self.block(other, remaining)? {
                return Some(false);
            }
        }
        // Open new pending sides with exact counts in the residual graph.
        for &(edge, direction) in profile {
            let opposite = (edge, 1 - direction);
            if self.used.contains(&opposite) {
                continue;
            }
            let candidates = &graph.edges[edge][opposite.1];
            *remaining = remaining.checked_sub(candidates.len())?;
            let count = candidates.iter().filter(|&&id| self.compatible(id)).count();
            if count == 0 {
                return Some(false);
            }
            self.pending.insert(opposite, count);
            if count == 1 {
                self.forced.insert(opposite);
            }
        }
        Some(true)
    }

    fn close(
        mut self,
        anchor: usize,
        remaining: &mut usize,
        states: &mut usize,
    ) -> Option<ClosureResult> {
        if !self.add(anchor, remaining)? {
            return Some(ClosureResult::Unresolved);
        }
        *states += 1;
        while !self.pending.is_empty() {
            let Some((edge, direction)) = self.forced.pop_first() else {
                return Some(ClosureResult::Unresolved);
            };
            let candidates = &self.graph.edges[edge][direction];
            *remaining = remaining.checked_sub(candidates.len())?;
            let class = candidates.iter().copied().find(|&id| self.compatible(id))?;
            if !self.add(class, remaining)? {
                return Some(ClosureResult::Unresolved);
            }
            *states += 1;
        }
        self.chosen.sort_unstable();
        Some(ClosureResult::Closed(self.chosen))
    }
}

fn allocate_instances(graph: &ClassGraph, shells: &[Vec<usize>]) -> Option<Vec<usize>> {
    let total = graph.instances.iter().map(Vec::len).sum();
    let mut roots = vec![usize::MAX; total];
    let mut assigned = vec![0; graph.instances.len()];
    for shell in shells {
        let mut ids = Vec::with_capacity(shell.len());
        for &class in shell {
            ids.push(*graph.instances[class].get(assigned[class])?);
            assigned[class] += 1;
        }
        let root = *ids.iter().min()?;
        for id in ids {
            roots[id] = root;
        }
    }
    roots.iter().all(|&id| id != usize::MAX).then_some(roots)
}

pub(super) fn solve(graph: &ClassGraph) -> Option<Solution> {
    let mut remaining = MAX_WORK;
    let mut states = 0;
    let mut available = graph.instances.iter().map(Vec::len).collect::<Vec<_>>();
    let mut shells = Vec::new();
    let mut active = (0..available.len()).collect::<Vec<_>>();
    loop {
        active.retain(|&id| available[id] != 0);
        if active.is_empty() {
            return Some(Solution {
                roots: allocate_instances(graph, &shells)?,
                states,
            });
        }
        // Low multiplicity anchors first. Larger connected fragments
        // supply more edge constraints, independent of input order.
        active.sort_unstable_by_key(|&id| {
            (
                available[id],
                std::cmp::Reverse(graph.profiles[id].len()),
                id,
            )
        });
        let mut progress = false;
        for &anchor in &active {
            let copies = available[anchor];
            if copies == 0 {
                continue;
            }
            remaining = remaining.checked_sub(1)?;
            let ClosureResult::Closed(shell) =
                Closure::new(graph, &available).close(anchor, &mut remaining, &mut states)?
            else {
                continue;
            };
            // Every copy of the anchor has exactly this possible closed
            // chain. The class's exposed profile rules out two copies
            // in one shell, so this many instances are necessary.
            if shell.iter().any(|&class| available[class] < copies) {
                return None;
            }
            remaining = remaining.checked_sub(shell.len().checked_mul(copies)?)?;
            for &class in &shell {
                available[class] -= copies;
            }
            shells.extend(std::iter::repeat_n(shell, copies));
            progress = true;
        }
        if !progress {
            return None;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_recovery::evidence::source_topology::multiplicity::search::Constraint;

    #[test]
    fn forced_class_closure_scales_past_instance_search_limit() {
        let count = 80;
        let constraint = Constraint {
            forward: (0..count).collect(),
            reverse: (count..count * 2).collect(),
        };
        let classes = (0..count)
            .chain(std::iter::repeat_n(count, count))
            .collect::<Vec<_>>();
        let graph = ClassGraph::new(&[constraint], &classes, &[]).expect("valid class graph");
        let result = solve(&graph).expect("all anchored shells forced");
        assert_eq!(result.states, count * 2);
        for id in 0..count {
            assert_eq!(result.roots[id], id);
            assert_eq!(result.roots[id + count], id);
        }
    }

    #[test]
    fn opposed_face_witnesses_make_ambiguous_closure_necessary() {
        let constraints = [Constraint {
            forward: vec![0, 1],
            reverse: vec![2, 3],
        }];
        let classes = [10, 20, 30, 40];
        let initial = ClassGraph::new(&constraints, &classes, &[]).expect("valid class graph");
        assert!(solve(&initial).is_none());
        let graph = ClassGraph::new(&constraints, &classes, &[[10, 30]]).expect("valid exclusions");
        let solution = solve(&graph).expect("necessary compatible partition");
        assert_eq!(solution.roots, [0, 1, 1, 0]);
        let searched =
            super::super::search::solve(&constraints, &classes, &graph, &[], |_, _| Some(true))
                .expect("same exhaustive partition");
        assert_eq!(searched.roots, solution.roots);
        let impossible = ClassGraph::new(&constraints, &classes, &[[10, 30], [10, 40]])
            .expect("valid exclusions");
        assert!(solve(&impossible).is_none());
        assert!(
            super::super::search::solve(&constraints, &classes, &impossible, &[], |_, _| Some(
                true
            ))
            .is_none()
        );
    }

    #[test]
    fn residual_peeling_forces_repeated_chains_after_an_exhausted_class() {
        // Both repeated forward classes can initially join either repeated
        // reverse class except that A cannot join D. All copies of A/C
        // must be consumed, after which B can only close with D.
        let classes = [0, 0, 1, 1, 1, 2, 2, 3, 3, 3];
        let constraints = [Constraint {
            forward: vec![0, 1, 2, 3, 4],
            reverse: vec![5, 6, 7, 8, 9],
        }];
        let graph = ClassGraph::new(&constraints, &classes, &[[0, 3]]).expect("valid class graph");
        let result = solve(&graph).expect("mandatory repeated shells");
        assert_eq!(result.roots, [0, 1, 2, 3, 4, 0, 1, 2, 3, 4]);
        let impossible = ClassGraph::new(&constraints, &[0, 0, 0, 1, 1, 2, 2, 3, 3, 3], &[[0, 3]])
            .expect("valid class graph");
        assert!(solve(&impossible).is_none());
    }

    #[test]
    fn forced_closure_rejects_ambiguous_chains_and_preserves_uniform_copies() {
        let constraint = Constraint {
            forward: vec![0, 1],
            reverse: vec![2, 3],
        };
        let uniform = ClassGraph::new(std::slice::from_ref(&constraint), &[0, 0, 1, 1], &[])
            .expect("valid class graph");
        assert_eq!(
            solve(&uniform).expect("two mandatory copies").roots,
            [0, 1, 0, 1]
        );
        let ambiguous =
            ClassGraph::new(&[constraint], &[0, 1, 2, 3], &[]).expect("valid class graph");
        assert!(solve(&ambiguous).is_none());
    }
}
