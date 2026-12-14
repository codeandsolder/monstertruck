use std::collections::{HashMap, hash_map::Entry};
use std::hash::{BuildHasher, Hash, Hasher};
use step_p21::ast::{EntityInstance, Name, Parameter, Record};

#[derive(Debug)]
pub enum IndexBucket {
    One(usize),
    Many(Vec<usize>),
}

impl IndexBucket {
    pub(crate) const fn one(index: usize) -> Self { Self::One(index) }

    pub(crate) fn find(&self, mut predicate: impl FnMut(usize) -> bool) -> Option<usize> {
        self.find_map(|index| predicate(index).then_some(index))
    }

    pub(crate) fn find_map<T>(&self, mut predicate: impl FnMut(usize) -> Option<T>) -> Option<T> {
        match self {
            Self::One(index) => predicate(*index),
            Self::Many(indices) => indices.iter().copied().find_map(predicate),
        }
    }

    /// Return the first independently verified equivalent candidate, or register
    /// the distinct new index. A hash collision alone never proves identity.
    pub(crate) fn find_or_insert<K: Eq + Hash, S: BuildHasher>(
        buckets: &mut HashMap<K, Self, S>,
        key: K,
        index: usize,
        equivalent: impl FnMut(usize) -> bool,
    ) -> Option<usize> {
        match buckets.entry(key) {
            Entry::Vacant(entry) => {
                entry.insert(Self::one(index));
                None
            }
            Entry::Occupied(mut entry) => entry.get().find(equivalent).or_else(|| {
                entry.get_mut().push(index);
                None
            }),
        }
    }

    pub(crate) fn push(&mut self, index: usize) {
        match self {
            Self::One(first) => *self = Self::Many(vec![*first, index]),
            Self::Many(indices) => indices.push(index),
        }
    }
}

pub fn hash_parameter(param: &Parameter, hasher: &mut impl Hasher) {
    hash_parameter_impl(param, None, hasher);
}

pub fn hash_parameter_with_alias(
    param: &Parameter,
    alias: &HashMap<u64, u64>,
    hasher: &mut impl Hasher,
) {
    hash_parameter_impl(param, Some(alias), hasher);
}

fn hash_parameter_impl(
    param: &Parameter,
    alias: Option<&HashMap<u64, u64>>,
    hasher: &mut impl Hasher,
) {
    match param {
        Parameter::Typed { keyword, parameter } => {
            0u8.hash(hasher);
            keyword.hash(hasher);
            hash_parameter_impl(parameter, alias, hasher);
        }
        Parameter::Integer(value) => {
            1u8.hash(hasher);
            value.hash(hasher);
        }
        Parameter::Real(value) => {
            2u8.hash(hasher);
            value.to_bits().hash(hasher);
        }
        Parameter::String(value) => {
            3u8.hash(hasher);
            value.hash(hasher);
        }
        Parameter::Enumeration(value) => {
            4u8.hash(hasher);
            value.hash(hasher);
        }
        Parameter::List(items) => {
            5u8.hash(hasher);
            items.len().hash(hasher);
            for item in items {
                hash_parameter_impl(item, alias, hasher);
            }
        }
        Parameter::Ref(Name::Entity(id)) => {
            6u8.hash(hasher);
            canonical_entity_id(alias, *id).hash(hasher);
        }
        Parameter::Ref(Name::Value(id)) => {
            7u8.hash(hasher);
            id.hash(hasher);
        }
        Parameter::Ref(Name::ConstantEntity(value)) => {
            8u8.hash(hasher);
            value.hash(hasher);
        }
        Parameter::Ref(Name::ConstantValue(value)) => {
            9u8.hash(hasher);
            value.hash(hasher);
        }
        Parameter::NotProvided => 10u8.hash(hasher),
        Parameter::Omitted => 11u8.hash(hasher),
        Parameter::Binary(value) => {
            12u8.hash(hasher);
            value.hash(hasher);
        }
    }
}

pub fn parameters_equivalent(left: &Parameter, right: &Parameter) -> bool {
    parameters_equivalent_impl(left, right, None)
}

pub fn parameters_equivalent_with_alias(
    left: &Parameter,
    right: &Parameter,
    alias: &HashMap<u64, u64>,
) -> bool {
    parameters_equivalent_impl(left, right, Some(alias))
}

fn parameters_equivalent_impl(
    left: &Parameter,
    right: &Parameter,
    alias: Option<&HashMap<u64, u64>>,
) -> bool {
    match (left, right) {
        (
            Parameter::Typed {
                keyword: left_keyword,
                parameter: left_parameter,
            },
            Parameter::Typed {
                keyword: right_keyword,
                parameter: right_parameter,
            },
        ) => {
            left_keyword == right_keyword
                && parameters_equivalent_impl(left_parameter, right_parameter, alias)
        }
        (Parameter::Integer(left), Parameter::Integer(right)) => left == right,
        (Parameter::Binary(left), Parameter::Binary(right)) => left == right,
        (Parameter::Real(left), Parameter::Real(right)) => left.to_bits() == right.to_bits(),
        (Parameter::String(left), Parameter::String(right))
        | (Parameter::Enumeration(left), Parameter::Enumeration(right)) => left == right,
        (Parameter::List(left), Parameter::List(right)) => {
            left.len() == right.len()
                && left
                    .iter()
                    .zip(right)
                    .all(|(left, right)| parameters_equivalent_impl(left, right, alias))
        }
        (Parameter::Ref(Name::Entity(left)), Parameter::Ref(Name::Entity(right))) => {
            canonical_entity_id(alias, *left) == canonical_entity_id(alias, *right)
        }
        (Parameter::Ref(Name::Value(left)), Parameter::Ref(Name::Value(right))) => left == right,
        (
            Parameter::Ref(Name::ConstantEntity(left)),
            Parameter::Ref(Name::ConstantEntity(right)),
        )
        | (Parameter::Ref(Name::ConstantValue(left)), Parameter::Ref(Name::ConstantValue(right))) => {
            left == right
        }
        (Parameter::NotProvided, Parameter::NotProvided)
        | (Parameter::Omitted, Parameter::Omitted) => true,
        _ => false,
    }
}

fn canonical_entity_id(alias: Option<&HashMap<u64, u64>>, id: u64) -> u64 {
    alias.map_or(id, |alias| resolve_alias(alias, id))
}

pub fn resolve_alias(alias: &HashMap<u64, u64>, mut id: u64) -> u64 {
    for _ in 0..64 {
        let Some(&next) = alias.get(&id) else {
            return id;
        };
        if next == id {
            return id;
        }
        id = next;
    }
    id
}

/// Complete, ordered, rooted STEP reference graph, with local identifiers
/// replaced by first-visit ordinals. Unlike geometric keys this retains
/// every authored scalar exactly, as well as reference sharing and cycles.
/// Only closed local graphs can establish this identity.
#[derive(Debug)]
pub struct ExactSourceClosure(Vec<EntityInstance>);

impl ExactSourceClosure {
    pub(crate) fn new(
        root: u64,
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
    ) -> Option<Self> {
        use step_p21::graph::{indexed_entity, rewrite_entity_refs, visit_entity_refs};

        // An ambiguous entity namespace cannot establish exact identity.
        if index.len() != entities.len() {
            return None;
        }
        let mut order = vec![root];
        let mut aliases = HashMap::from([(root, 0)]);
        let mut closure = Vec::new();
        let mut cursor = 0;
        while let Some(&id) = order.get(cursor) {
            let entity = indexed_entity(id, entities, index)?;
            if !closed_finite_entity(entity) {
                return None;
            }
            visit_entity_refs(entity, &mut |child| {
                aliases.entry(child).or_insert_with(|| {
                    let ordinal = order.len() as u64;
                    order.push(child);
                    ordinal
                });
            });
            closure.push(entity.clone());
            cursor += 1;
        }
        for (ordinal, entity) in closure.iter_mut().enumerate() {
            rewrite_entity_refs(entity, &aliases);
            match entity {
                EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => {
                    *id = ordinal as u64;
                }
            }
        }
        Some(Self(closure))
    }

    /// Compare complete records, not a hash or a quantized geometric key.
    pub(crate) fn equivalent(&self, other: &Self) -> bool {
        self.0.len() == other.0.len()
            && self
                .0
                .iter()
                .zip(&other.0)
                .all(|(left, right)| match (left, right) {
                    (
                        EntityInstance::Simple { record: a, .. },
                        EntityInstance::Simple { record: b, .. },
                    ) => records_equivalent(a, b),
                    (
                        EntityInstance::Complex { subsuper: a, .. },
                        EntityInstance::Complex { subsuper: b, .. },
                    ) => {
                        a.0.len() == b.0.len()
                            && a.0.iter().zip(&b.0).all(|(a, b)| records_equivalent(a, b))
                    }
                    _ => false,
                })
    }
}

fn records_equivalent(left: &Record, right: &Record) -> bool {
    left.name == right.name && parameters_equivalent(&left.parameter, &right.parameter)
}

fn closed_finite_entity(entity: &EntityInstance) -> bool {
    fn valid(param: &Parameter) -> bool {
        match param {
            Parameter::Real(value) => value.is_finite(),
            Parameter::Ref(name) => matches!(name, Name::Entity(_)),
            Parameter::List(items) => items.iter().all(valid),
            Parameter::Typed { parameter, .. } => valid(parameter),
            _ => true,
        }
    }
    match entity {
        EntityInstance::Simple { record, .. } => valid(&record.parameter),
        EntityInstance::Complex { subsuper, .. } => {
            subsuper.0.iter().all(|record| valid(&record.parameter))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::hash_map::DefaultHasher;

    fn hash(param: &Parameter) -> u64 {
        let mut hasher = DefaultHasher::new();
        hash_parameter(param, &mut hasher);
        hasher.finish()
    }

    #[test]
    fn exact_closure_preserves_values_sharing_and_cycles() -> anyhow::Result<()> {
        use step_p21::graph::build_index;

        let entity = |id, name: &str, parameter| EntityInstance::Simple {
            id,
            record: Record {
                name: name.into(),
                parameter,
            },
        };
        let reference = |id| Parameter::Ref(Name::Entity(id));
        let authored = |root, child, value| {
            vec![
                entity(
                    root,
                    "ROOT",
                    Parameter::List(vec![reference(child), reference(child)]),
                ),
                entity(
                    child,
                    "CHILD",
                    Parameter::List(vec![reference(root), Parameter::Real(value)]),
                ),
            ]
        };
        let original = authored(123, 456, 1.0);
        let mut renamed = authored(2, 1, 1.0);
        renamed.reverse();
        renamed.push(entity(99, "UNRELATED", Parameter::Omitted));
        let witness = ExactSourceClosure::new(123, &original, &build_index(&original))
            .ok_or_else(|| anyhow::anyhow!("source graph"))?;
        let closure = |root, entities: &[EntityInstance]| {
            ExactSourceClosure::new(root, entities, &build_index(entities))
        };
        let copy = closure(2, &renamed).ok_or_else(|| anyhow::anyhow!("renamed graph"))?;
        assert!(witness.equivalent(&copy));
        let changed = authored(123, 456, 1.0 + f64::EPSILON);
        assert!(
            !witness.equivalent(
                &closure(123, &changed).ok_or_else(|| anyhow::anyhow!("changed graph"))?
            )
        );
        let mut split = original.clone();
        split[0] = entity(
            123,
            "ROOT",
            Parameter::List(vec![reference(456), reference(789)]),
        );
        split.push(entity(
            789,
            "CHILD",
            Parameter::List(vec![reference(123), Parameter::Real(1.0)]),
        ));
        assert!(
            !witness.equivalent(
                &closure(123, &split).ok_or_else(|| anyhow::anyhow!("unshared graph"))?
            )
        );
        assert!(closure(123, &original[..1]).is_none());
        assert!(closure(123, &authored(123, 456, f64::INFINITY)).is_none());
        let external = [entity(1, "ROOT", Parameter::Ref(Name::Value(1)))];
        assert!(closure(1, &external).is_none());
        let duplicate = [
            original[0].clone(),
            original[0].clone(),
            original[1].clone(),
        ];
        assert!(closure(123, &duplicate).is_none());
        Ok(())
    }

    #[test]
    fn index_bucket_allocates_only_after_a_second_candidate() {
        let mut bucket = IndexBucket::one(4);
        assert_eq!(bucket.find(|index| index == 4), Some(4));
        assert_eq!(bucket.find(|index| index == 9), None);
        bucket.push(9);
        assert_eq!(bucket.find(|index| index == 9), Some(9));
    }

    #[test]
    fn index_bucket_interning_distinguishes_collisions_from_equivalence() {
        let mut buckets = HashMap::new();
        assert_eq!(
            IndexBucket::find_or_insert(&mut buckets, 7, 10, |_| true),
            None
        );
        assert!(matches!(buckets.get(&7), Some(IndexBucket::One(10))));
        assert_eq!(
            IndexBucket::find_or_insert(&mut buckets, 7, 20, |index| index == 20),
            None
        );
        assert_eq!(
            IndexBucket::find_or_insert(&mut buckets, 7, 30, |index| index == 20),
            Some(20)
        );
        assert_eq!(
            IndexBucket::find_or_insert(&mut buckets, 7, 40, |_| true),
            Some(10)
        );
        assert!(
            matches!(buckets.get(&7), Some(IndexBucket::Many(indices)) if indices == &[10, 20])
        );
    }

    #[test]
    fn structural_hash_tracks_structural_equality() {
        let left = Parameter::List(vec![
            Parameter::Integer(2),
            Parameter::Real(-0.0),
            Parameter::Enumeration("F".to_string()),
        ]);
        let same = left.clone();
        let different = Parameter::List(vec![
            Parameter::Integer(2),
            Parameter::Real(0.0),
            Parameter::Enumeration("F".to_string()),
        ]);

        assert!(parameters_equivalent(&left, &same));
        assert_eq!(hash(&left), hash(&same));
        assert!(!parameters_equivalent(&left, &different));
    }

    #[test]
    fn aliases_are_applied_consistently_to_hash_and_equality() {
        let left = Parameter::Ref(Name::Entity(7));
        let right = Parameter::Ref(Name::Entity(11));
        let alias = HashMap::from([(11, 7)]);

        let mut left_hash = DefaultHasher::new();
        let mut right_hash = DefaultHasher::new();
        hash_parameter_with_alias(&left, &alias, &mut left_hash);
        hash_parameter_with_alias(&right, &alias, &mut right_hash);

        assert!(parameters_equivalent_with_alias(&left, &right, &alias));
        assert_eq!(left_hash.finish(), right_hash.finish());
    }
}
