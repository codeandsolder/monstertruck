//! Shared translation emission and reachability-limited cleanup for STEP
//! curve and surface replicas. A cache key is a candidate, never proof.
use crate::math3::distance;
use crate::numeric::quantize_vec3;
use crate::step_entities::{entity_ref, push_point, push_simple};
use crate::step_graph::{ReferenceGraph, entity_id, rewrite_entity_refs};
use crate::step_identity::IndexBucket;
use std::collections::{HashMap, HashSet};
use step_p21::ast::{EntityInstance, Parameter, Record};

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum TranslationKey {
    Quantized([i64; 3]),
    Exact([u64; 3]),
}

struct Translation {
    id: u64,
    delta: [f64; 3],
}

pub struct TranslationCache {
    tolerance: f64,
    next_id: Option<u64>,
    buckets: HashMap<TranslationKey, IndexBucket>,
    translations: Vec<Translation>,
}

impl TranslationCache {
    pub(super) fn new(entities: &[EntityInstance], tolerance: f64) -> Self {
        Self {
            tolerance,
            next_id: entities
                .iter()
                .map(entity_id)
                .max()
                .unwrap_or(0)
                .checked_add(1),
            buckets: HashMap::new(),
            translations: Vec::new(),
        }
    }

    pub(super) const fn emitted_count(&self) -> usize { self.translations.len() }

    /// Reuse only a transform inside the Euclidean translation tolerance and
    /// accepted by the caller's independent geometry proof. If a rounded key
    /// collides outside that tolerance, emit the distinct actual translation.
    /// Finite coordinates outside the quantizer range can share only exact
    /// keys; they must never saturate into a common approximate bucket.
    pub(super) fn resolve(
        &mut self,
        entities: &mut Vec<EntityInstance>,
        name: &Parameter,
        delta: [f64; 3],
        prove: impl Fn([f64; 3]) -> Option<f64>,
    ) -> Option<(u64, f64)> {
        if !delta.iter().all(|value| value.is_finite()) {
            return None;
        }
        let key = quantize_vec3(delta, self.tolerance).map_or_else(
            || {
                TranslationKey::Exact(
                    delta.map(|value| if value == 0.0 { 0 } else { value.to_bits() }),
                )
            },
            TranslationKey::Quantized,
        );
        if let Some(reused) = self.buckets.get(&key).and_then(|bucket| {
            bucket.find_map(|index| {
                let transform = &self.translations[index];
                if distance(transform.delta, delta) > self.tolerance {
                    return None;
                }
                let residual = prove(transform.delta)?;
                residual.is_finite().then_some((transform.id, residual))
            })
        }) {
            return Some(reused);
        }

        let residual = prove(delta)?;
        if !residual.is_finite() {
            return None;
        }
        let next_id = self.next_id.as_mut()?;
        // Reserve both new entity IDs and the next free counter before
        // emitting either record, so overflow cannot leave a partial edit.
        next_id.checked_add(2)?;
        let origin = push_point(entities, next_id, delta);
        let id = push_simple(
            entities,
            next_id,
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
            vec![
                name.clone(),
                name.clone(),
                name.clone(),
                Parameter::NotProvided,
                Parameter::NotProvided,
                entity_ref(origin),
                Parameter::NotProvided,
                Parameter::NotProvided,
            ],
        );
        let index = self.translations.len();
        self.translations.push(Translation { id, delta });
        self.buckets
            .entry(key)
            .and_modify(|bucket| bucket.push(index))
            .or_insert_with(|| IndexBucket::one(index));
        Some((id, residual))
    }
}

#[derive(Clone, Copy)]
pub enum ReplicaKind {
    Curve,
    Surface,
}

#[derive(Default)]
pub struct ReplicaEdits {
    replacements: HashMap<u64, EntityInstance>,
    aliases: HashMap<u64, u64>,
    candidates: HashSet<u64>,
}

impl ReplicaEdits {
    pub(super) fn replace(
        &mut self,
        kind: ReplicaKind,
        id: u64,
        name: Parameter,
        canonical: u64,
        transform: u64,
    ) {
        let entity_name = match kind {
            ReplicaKind::Curve => "CURVE_REPLICA",
            ReplicaKind::Surface => "SURFACE_REPLICA",
        };
        self.replacements.insert(
            id,
            EntityInstance::Simple {
                id,
                record: Record {
                    name: entity_name.to_owned(),
                    parameter: Parameter::List(vec![
                        name,
                        entity_ref(canonical),
                        entity_ref(transform),
                    ]),
                },
            },
        );
    }

    pub(super) fn alias(&mut self, duplicate: u64, canonical: u64) {
        self.aliases.insert(duplicate, canonical);
        self.candidates.insert(duplicate);
    }

    pub(super) fn consider(&mut self, candidates: impl IntoIterator<Item = u64>) {
        self.candidates.extend(candidates);
    }

    pub(super) fn apply(mut self, entities: &mut Vec<EntityInstance>) -> usize {
        if self.replacements.is_empty() && self.aliases.is_empty() {
            return 0;
        }
        for entity in entities.iter_mut() {
            if let Some(replacement) = self.replacements.remove(&entity_id(entity)) {
                *entity = replacement;
            }
            if !self.aliases.is_empty() {
                rewrite_entity_refs(entity, &self.aliases);
            }
        }
        let delete = ReferenceGraph::new(entities)
            .collect_detached_candidates(&self.candidates, self.aliases.keys().copied().collect());
        entities.retain(|entity| !delete.contains(&entity_id(entity)));
        delete.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translation_bucket_collision_does_not_change_geometry() {
        let mut entities = Vec::new();
        let mut cache = TranslationCache::new(&entities, 1.0);
        let name = Parameter::String(String::new());
        let first = cache
            .resolve(&mut entities, &name, [0.49; 3], |_| Some(0.0))
            .unwrap();
        let second = cache
            .resolve(&mut entities, &name, [-0.49; 3], |_| Some(0.0))
            .unwrap();
        assert_ne!(first.0, second.0);
        let same = cache
            .resolve(&mut entities, &name, [-0.48; 3], |_| Some(0.0))
            .unwrap();
        assert_eq!(second.0, same.0);
        assert_eq!(cache.emitted_count(), 2);
    }

    #[test]
    fn transform_reuse_requires_the_callers_geometry_proof() {
        let mut entities = Vec::new();
        let mut cache = TranslationCache::new(&entities, 1.0);
        let name = Parameter::String(String::new());
        let first = cache
            .resolve(&mut entities, &name, [0.1, 0.0, 0.0], |_| Some(0.0))
            .unwrap();
        let desired = [0.2, 0.0, 0.0];
        let second = cache
            .resolve(&mut entities, &name, desired, |actual| {
                (distance(actual, desired) < 0.01).then_some(0.0)
            })
            .unwrap();
        assert_ne!(first.0, second.0);
        assert_eq!(cache.emitted_count(), 2);
    }

    #[test]
    fn failed_proof_or_id_exhaustion_cannot_emit_partial_transform() {
        let mut entities = Vec::new();
        let name = Parameter::String(String::new());
        let mut cache = TranslationCache::new(&entities, 1.0);
        assert!(
            cache
                .resolve(&mut entities, &name, [0.1; 3], |_| None)
                .is_none()
        );
        assert!(
            cache
                .resolve(&mut entities, &name, [0.1; 3], |_| Some(f64::NAN))
                .is_none()
        );
        assert_eq!(entities, [] as [step_p21::ast::EntityInstance; 0]);
        cache.next_id = Some(u64::MAX - 1);
        assert!(
            cache
                .resolve(&mut entities, &name, [0.1; 3], |_| Some(0.0))
                .is_none()
        );
        assert_eq!(entities, [] as [step_p21::ast::EntityInstance; 0]);
        assert_eq!(cache.emitted_count(), 0);
    }

    #[test]
    fn unrepresentable_but_finite_translations_use_exact_keys() {
        let mut entities = Vec::new();
        let mut cache = TranslationCache::new(&entities, 1e-12);
        let name = Parameter::String(String::new());
        let first = cache
            .resolve(&mut entities, &name, [1e30, 0.0, 0.0], |_| Some(0.0))
            .unwrap();
        let second = cache
            .resolve(&mut entities, &name, [2e30, 0.0, 0.0], |_| Some(0.0))
            .unwrap();
        assert_ne!(first.0, second.0);
        assert!(
            cache
                .resolve(&mut entities, &name, [f64::NAN, 0.0, 0.0], |_| Some(0.0))
                .is_none()
        );
        assert_eq!(cache.emitted_count(), 2);
    }
}
