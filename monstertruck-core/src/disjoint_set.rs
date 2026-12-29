//! Ranked union and iterative path compression for dense and sparse IDs.

use rustc_hash::FxHashMap;
use std::hash::Hash;

// A root stores its minimum member, and a child stores its parent.
// Rank zero distinguishes a child; singleton roots start at rank one.
#[derive(Clone, Copy, Debug)]
struct Node<K> {
    link: K,
    rank: u8,
}

impl<K> Node<K> {
    const fn singleton(id: K) -> Self { Self { link: id, rank: 1 } }
}

trait Nodes {
    type Key: Copy + Ord;
    fn get(&self, id: Self::Key) -> Node<Self::Key>;
    fn put(&mut self, id: Self::Key, node: Node<Self::Key>);
}

impl Nodes for Vec<Node<usize>> {
    type Key = usize;
    fn get(&self, id: usize) -> Node<usize> { self[id] }
    fn put(&mut self, id: usize, node: Node<usize>) { self[id] = node; }
}

impl<K: Copy + Ord + Hash> Nodes for FxHashMap<K, Node<K>> {
    type Key = K;
    fn get(&self, id: K) -> Node<K> {
        self.get(&id)
            .copied()
            .unwrap_or_else(|| Node::singleton(id))
    }
    fn put(&mut self, id: K, node: Node<K>) { self.insert(id, node); }
}

fn root<S: Nodes>(nodes: &mut S, id: S::Key) -> (S::Key, Node<S::Key>) {
    let mut cursor = id;
    let (root, node) = loop {
        let node = nodes.get(cursor);
        if node.rank > 0 {
            break (cursor, node);
        }
        cursor = node.link;
    };
    cursor = id;
    while cursor != root {
        let parent = nodes.get(cursor).link;
        if parent == root {
            break;
        }
        nodes.put(
            cursor,
            Node {
                link: root,
                rank: 0,
            },
        );
        cursor = parent;
    }
    (root, node)
}

fn union<S: Nodes>(nodes: &mut S, first: S::Key, second: S::Key) {
    let (mut a, mut lhs) = root(nodes, first);
    let (mut b, mut rhs) = root(nodes, second);
    if a == b {
        return;
    }
    if lhs.rank < rhs.rank {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut lhs, &mut rhs);
    }
    let minimum = lhs.link.min(rhs.link);
    // A rank cannot exceed the number of bits in a representable member
    // count. Saturation is harmless even for a theoretical larger forest.
    let rank = lhs.rank.saturating_add(u8::from(lhs.rank == rhs.rank));
    nodes.put(
        a,
        Node {
            link: minimum,
            rank,
        },
    );
    nodes.put(b, Node { link: a, rank: 0 });
}

/// Disjoint sets over the fixed dense domain `0..len`.
#[derive(Debug)]
pub struct DenseDisjointSet {
    nodes: Vec<Node<usize>>,
}

impl DenseDisjointSet {
    /// Construct a forest of singleton sets.
    #[must_use = "Use the constructed disjoint sets."]
    pub fn new(len: usize) -> Self {
        Self {
            nodes: (0..len).map(Node::singleton).collect(),
        }
    }

    /// Return the smallest member of the component containing the index.
    ///
    /// # Panics
    /// Panics if the index is outside the dense domain.
    #[must_use = "Use the component representative."]
    pub fn find(&mut self, index: usize) -> usize { root(&mut self.nodes, index).1.link }

    /// Unite two components, independent of input order.
    ///
    /// # Panics
    /// Panics if either index is outside the dense domain.
    pub fn union(&mut self, first: usize, second: usize) { union(&mut self.nodes, first, second); }

    /// Consume the forest and assign contiguous component IDs in ascending
    /// order of their minimum members. The returned count includes singleton
    /// components; an empty domain has zero components.
    #[must_use = "Use the component membership and count."]
    pub fn membership(mut self) -> (Vec<usize>, usize) {
        let mut membership = Vec::with_capacity(self.nodes.len());
        let mut count = 0;
        for index in 0..self.nodes.len() {
            let minimum = self.find(index);
            let component = if minimum == index {
                let component = count;
                count += 1;
                component
            } else {
                membership[minimum]
            };
            membership.push(component);
        }
        (membership, count)
    }

    /// Consume the forest and return all component members in ascending order.
    #[must_use = "Use the component partition."]
    pub fn components(self) -> Vec<Vec<usize>> {
        let (membership, count) = self.membership();
        let mut groups = vec![Vec::new(); count];
        for (index, group) in membership.into_iter().enumerate() {
            groups[group].push(index);
        }
        groups
    }
}

/// Disjoint sets over sparse ordered identifiers. Unseen IDs are singletons.
#[derive(Debug)]
pub struct SparseDisjointSet<K> {
    nodes: FxHashMap<K, Node<K>>,
}

impl<K> Default for SparseDisjointSet<K> {
    fn default() -> Self {
        Self {
            nodes: FxHashMap::default(),
        }
    }
}

impl<K: Copy + Ord + Hash> SparseDisjointSet<K> {
    /// Return the smallest member of the component containing the ID.
    #[must_use = "Use the component representative."]
    pub fn find(&mut self, id: K) -> K { root(&mut self.nodes, id).1.link }

    /// Unite two components, independent of input order.
    pub fn union(&mut self, first: K, second: K) { union(&mut self.nodes, first, second); }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_storage_modes_return_minimum_independent_of_union_order() {
        let edges = [(7, 3), (3, 5), (1, 5), (9, 8), (7, 1)];
        for reverse in [false, true] {
            let mut dense = DenseDisjointSet::new(10);
            let mut sparse = SparseDisjointSet::default();
            let ordered = if reverse {
                edges.into_iter().rev().collect::<Vec<_>>()
            } else {
                edges.to_vec()
            };
            for (a, b) in ordered {
                dense.union(a, b);
                sparse.union(a, b);
            }
            for (id, minimum) in [0, 1, 2, 1, 4, 1, 6, 1, 8, 8].into_iter().enumerate() {
                assert_eq!(dense.find(id), minimum);
                assert_eq!(sparse.find(id), minimum);
            }
            assert_eq!(
                dense.components(),
                vec![
                    vec![0],
                    vec![1, 3, 5, 7],
                    vec![2],
                    vec![4],
                    vec![6],
                    vec![8, 9]
                ]
            );
        }
    }

    #[test]
    fn membership_labels_components_by_minimum_even_for_interleaved_sets() {
        let mut forest = DenseDisjointSet::new(8);
        for (a, b) in [(7, 5), (5, 1), (6, 2), (4, 0), (2, 3)] {
            forest.union(a, b);
        }
        assert_eq!(forest.membership(), (vec![0, 1, 2, 2, 0, 1, 2, 1], 3));
        assert_eq!(DenseDisjointSet::new(0).membership(), (Vec::new(), 0));
    }

    #[test]
    fn sparse_descending_ids_remain_iterative_and_preserve_unseen_ids() {
        let mut forest = SparseDisjointSet::default();
        for id in (1_u64..=100_000).rev() {
            forest.union(id, id - 1);
        }
        forest.union(u64::MAX, 100_000);
        assert_eq!(forest.find(u64::MAX), 0);
        assert_eq!(forest.find(50_000), 0);
        assert_eq!(forest.find(u64::MAX - 1), u64::MAX - 1);
    }
}
