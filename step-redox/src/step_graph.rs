pub use monstertruck_io::step::load::source::{
    build_index, entity_id, entity_ref_value, simple_record,
};
use std::collections::{BTreeSet, HashMap, HashSet};
use step_p21::ast::{EntityInstance, Name, Parameter, Record};

/// Connected components in a symmetric adjacency graph, ordered by their
/// smallest node. Singleton nodes are not candidate merge groups.
pub fn undirected_components(adjacency: &HashMap<u64, BTreeSet<u64>>) -> Vec<BTreeSet<u64>> {
    let mut roots: Vec<u64> = adjacency.keys().copied().collect();
    roots.sort_unstable();

    let mut seen = HashSet::new();
    let mut components = Vec::new();
    for root in roots {
        if seen.contains(&root) {
            continue;
        }
        let mut stack = vec![root];
        let mut component = BTreeSet::new();
        while let Some(id) = stack.pop() {
            if !component.insert(id) {
                continue;
            }
            seen.insert(id);
            if let Some(neighbors) = adjacency.get(&id) {
                stack.extend(neighbors.iter().copied());
            }
        }
        if component.len() > 1 {
            components.push(component);
        }
    }
    components
}

pub const fn simple_record_mut(entity: &mut EntityInstance) -> Option<&mut Record> {
    match entity {
        EntityInstance::Simple { record, .. } => Some(record),
        EntityInstance::Complex { .. } => None,
    }
}

pub fn visit_entity_refs(entity: &EntityInstance, f: &mut impl FnMut(u64)) {
    match entity {
        EntityInstance::Simple { record, .. } => visit_param_refs(&record.parameter, f),
        EntityInstance::Complex { subsuper, .. } => {
            for record in &subsuper.0 {
                visit_param_refs(&record.parameter, f);
            }
        }
    }
}

fn visit_param_refs(param: &Parameter, f: &mut impl FnMut(u64)) {
    match param {
        Parameter::Ref(Name::Entity(id)) => f(*id),
        Parameter::List(items) => {
            for item in items {
                visit_param_refs(item, f);
            }
        }
        Parameter::Typed { parameter, .. } => visit_param_refs(parameter, f),
        _ => {}
    }
}

pub fn rewrite_entity_refs(entity: &mut EntityInstance, aliases: &HashMap<u64, u64>) {
    fn rewrite_parameter(parameter: &mut Parameter, aliases: &HashMap<u64, u64>) {
        match parameter {
            Parameter::Ref(Name::Entity(id)) => {
                if let Some(&replacement) = aliases.get(id) {
                    *id = replacement;
                }
            }
            Parameter::List(items) => {
                for item in items {
                    rewrite_parameter(item, aliases);
                }
            }
            Parameter::Typed { parameter, .. } => rewrite_parameter(parameter, aliases),
            _ => {}
        }
    }

    match entity {
        EntityInstance::Simple { record, .. } => rewrite_parameter(&mut record.parameter, aliases),
        EntityInstance::Complex { subsuper, .. } => {
            for record in &mut subsuper.0 {
                rewrite_parameter(&mut record.parameter, aliases);
            }
        }
    }
}

/// Immutable STEP entity-reference snapshot.
///
/// `forward` preserves reference occurrence order. `inbound` represents unique
/// parent entities, so repeated references from one parent do not masquerade as
/// multiple parents. Build both directions in one entity traversal when a pass
/// needs reachability or garbage-collection information.
#[derive(Debug, Default)]
pub struct ReferenceGraph {
    forward: HashMap<u64, Vec<u64>>,
    inbound: HashMap<u64, Vec<u64>>,
}

impl ReferenceGraph {
    pub(super) fn new(entities: &[EntityInstance]) -> Self {
        let mut forward = HashMap::with_capacity(entities.len());
        let mut inbound: HashMap<u64, Vec<u64>> = HashMap::with_capacity(entities.len());
        for entity in entities {
            let parent = entity_id(entity);
            let mut children = Vec::new();
            visit_entity_refs(entity, &mut |child| {
                children.push(child);
                let parents = inbound.entry(child).or_default();
                // All references from one parent are visited contiguously, so
                // the last element is enough to suppress repeated references
                // from that same entity without allocating a HashSet per child.
                if parents.last().copied() != Some(parent) {
                    parents.push(parent);
                }
            });
            if !children.is_empty() {
                forward.insert(parent, children);
            }
        }
        Self { forward, inbound }
    }

    pub(super) fn refs(&self, id: u64) -> &[u64] {
        self.forward.get(&id).map_or(&[], Vec::as_slice)
    }

    pub(super) const fn inbound(&self) -> &HashMap<u64, Vec<u64>> { &self.inbound }

    /// Every reference to this entity must occur exactly once, in the
    /// designated parameter of an allowed simple parent record.
    pub(super) fn references_only_in_slot(
        &self,
        id: u64,
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
        parent_names: &[&str],
        slot: usize,
    ) -> bool {
        self.references_only_in_slots(id, entities, index, |name| {
            parent_names.contains(&name).then_some(slot)
        })
    }

    /// The permitted slot can depend on the consuming STEP record type.
    pub(super) fn references_only_in_slots(
        &self,
        id: u64,
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
        slot_for_name: impl Fn(&str) -> Option<usize>,
    ) -> bool {
        self.inbound.get(&id).is_some_and(|parents| {
            !parents.is_empty()
                && parents.iter().all(|parent| {
                    let Some(entity) = index
                        .get(parent)
                        .and_then(|&position| entities.get(position))
                    else {
                        return false;
                    };
                    let Some(record) = simple_record(entity) else {
                        return false;
                    };
                    let Parameter::List(params) = &record.parameter else {
                        return false;
                    };
                    let Some(slot) = slot_for_name(&record.name) else {
                        return false;
                    };
                    if params.get(slot).and_then(entity_ref_value) != Some(id) {
                        return false;
                    }
                    self.refs(*parent)
                        .iter()
                        .filter(|&&child| child == id)
                        .count()
                        == 1
                })
        })
    }

    pub(super) fn descendant_closure(
        &self,
        present: &HashMap<u64, usize>,
        roots: &HashSet<u64>,
    ) -> HashSet<u64> {
        let mut descendants = HashSet::with_capacity(roots.len());
        let mut stack = roots.iter().copied().collect::<Vec<_>>();
        while let Some(id) = stack.pop() {
            if !present.contains_key(&id) || !descendants.insert(id) {
                continue;
            }
            stack.extend(
                self.refs(id)
                    .iter()
                    .copied()
                    .filter(|child| present.contains_key(child) && !descendants.contains(child)),
            );
        }
        descendants
    }

    /// Collect only explicitly eligible candidates, starting from roots that
    /// the caller has already detached by rewriting references. A candidate
    /// is deleted when its last live parent disappears. Cycles survive unless
    /// the caller has explicitly detached a root that breaks the cycle.
    ///
    /// The worklist visits each dead parent once. Repeated occurrences of the
    /// same child in one parent count as a single reference, just as inbound
    /// does; shared descendants remain live until every parent is dead.
    pub(super) fn collect_detached_candidates(
        &self,
        candidates: &HashSet<u64>,
        delete: HashSet<u64>,
    ) -> HashSet<u64> {
        self.collect_detached_with_roots(candidates, delete, |_| true)
    }

    /// Remove candidate descendants only from designated roots. An unrelated
    /// orphan inside the candidate set is not itself a deletion root.
    pub(super) fn collect_detached_from_roots(
        &self,
        candidates: &HashSet<u64>,
        roots: &HashSet<u64>,
    ) -> HashSet<u64> {
        self.collect_detached_with_roots(candidates, HashSet::new(), |id| roots.contains(&id))
    }

    fn collect_detached_with_roots(
        &self,
        candidates: &HashSet<u64>,
        mut delete: HashSet<u64>,
        root_eligible: impl Fn(u64) -> bool,
    ) -> HashSet<u64> {
        let mut live_parent_counts = HashMap::with_capacity(candidates.len());
        let mut ready = Vec::new();
        for &id in candidates {
            if delete.contains(&id) {
                continue;
            }
            let parents = self.inbound.get(&id).map_or(&[][..], Vec::as_slice);
            // Only seed an unreferenced entity if its root eligibility is
            // established. A nonroot with parents is still eligible after
            // its last parent is deleted (including predeleted roots).
            if parents.is_empty() && !root_eligible(id) {
                continue;
            }
            let count = parents
                .iter()
                .filter(|parent| !delete.contains(parent))
                .count();
            live_parent_counts.insert(id, count);
            if count == 0 {
                ready.push(id);
            }
        }

        let mut visited_children = HashSet::new();
        while let Some(id) = ready.pop() {
            live_parent_counts.remove(&id);
            delete.insert(id);
            visited_children.clear();
            for &child in self.refs(id) {
                if let Some(count) = live_parent_counts.get_mut(&child)
                    && visited_children.insert(child)
                {
                    *count -= 1;
                    if *count == 0 {
                        ready.push(child);
                    }
                }
            }
        }
        debug_assert!(self.forward.iter().all(|(id, children)| {
            delete.contains(id) || children.iter().all(|child| !delete.contains(child))
        }));
        delete
    }

    /// Collect descendants after callers have already decided that `delete` roots
    /// are being removed. Shared descendants survive while any live parent remains.
    pub(super) fn detached_descendant_closure(
        &self,
        present: &HashMap<u64, usize>,
        roots: &HashSet<u64>,
        delete: HashSet<u64>,
    ) -> HashSet<u64> {
        let candidates = self.descendant_closure(present, roots);
        self.collect_detached_candidates(&candidates, delete)
    }

    /// Collect roots and descendants only when they are genuinely detached from
    /// the surviving graph. This is the safe variant for speculative cleanup.
    pub(super) fn prunable_descendant_closure(
        &self,
        present: &HashMap<u64, usize>,
        roots: &HashSet<u64>,
    ) -> HashSet<u64> {
        let candidates = self.descendant_closure(present, roots);
        self.collect_detached_candidates(&candidates, HashSet::new())
    }
}

#[cfg(test)]
mod connected_component_tests {
    use super::*;

    fn ref_entity(id: u64, children: &[u64]) -> EntityInstance {
        EntityInstance::Simple {
            id,
            record: Record {
                name: "TEST".to_owned(),
                parameter: Parameter::List(
                    children
                        .iter()
                        .map(|&child| Parameter::Ref(Name::Entity(child)))
                        .collect(),
                ),
            },
        }
    }

    #[test]
    fn detached_collection_preserves_shared_nodes_cycles_and_unrelated_roots() {
        let entities = [
            ref_entity(1, &[2, 2, 3]),
            ref_entity(2, &[4]),
            ref_entity(3, &[5]),
            ref_entity(4, &[]),
            ref_entity(5, &[]),
            ref_entity(6, &[3]),
            ref_entity(7, &[8]),
            ref_entity(8, &[7]),
            ref_entity(9, &[]),
        ];
        let graph = ReferenceGraph::new(&entities);
        let candidates = HashSet::from([1, 2, 3, 4, 5, 7, 8]);
        assert_eq!(
            graph.collect_detached_candidates(&candidates, HashSet::from([1])),
            HashSet::from([1, 2, 4]),
        );
        assert_eq!(
            graph.collect_detached_candidates(&candidates, HashSet::new()),
            HashSet::from([1, 2, 4]),
        );
        assert_eq!(
            graph.collect_detached_candidates(&candidates, HashSet::from([1, 6, 7, 8])),
            HashSet::from([1, 2, 3, 4, 5, 6, 7, 8]),
        );
    }

    #[test]
    fn restricted_root_collection_preserves_unrelated_orphans_and_live_parents() {
        let entities = [
            ref_entity(1, &[2, 2, 3]),
            ref_entity(2, &[4]),
            ref_entity(3, &[]),
            ref_entity(4, &[]),
            ref_entity(5, &[6]),
            ref_entity(6, &[]),
            ref_entity(7, &[3]),
        ];
        let graph = ReferenceGraph::new(&entities);
        let candidates = HashSet::from_iter(1..=6);
        assert_eq!(
            graph.collect_detached_from_roots(&candidates, &HashSet::from([1])),
            HashSet::from([1, 2, 4]),
        );
        assert_eq!(
            graph.collect_detached_from_roots(&candidates, &HashSet::from([1, 5])),
            HashSet::from([1, 2, 4, 5, 6]),
        );
    }

    #[test]
    fn detached_collection_handles_deep_reverse_ordered_chains() {
        let entities = (1..=512)
            .rev()
            .map(|id| {
                if id == 512 {
                    ref_entity(id, &[])
                } else {
                    ref_entity(id, &[id + 1, id + 1])
                }
            })
            .collect::<Vec<_>>();
        let graph = ReferenceGraph::new(&entities);
        let candidates = HashSet::from_iter(1..=512);
        assert_eq!(
            graph.collect_detached_candidates(&candidates, HashSet::new()),
            candidates
        );
    }

    #[test]
    fn components_are_deterministic_and_exclude_singletons() {
        let mut graph: HashMap<u64, BTreeSet<u64>> = HashMap::new();
        for (a, b) in [(20, 30), (10, 20), (4, 5)] {
            graph.entry(a).or_default().insert(b);
            graph.entry(b).or_default().insert(a);
        }
        graph.insert(99, BTreeSet::new());
        assert_eq!(
            undirected_components(&graph),
            vec![BTreeSet::from([4, 5]), BTreeSet::from([10, 20, 30])]
        );
    }
}
