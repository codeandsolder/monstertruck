//! Conservative section-local reuse under translation and Z quarter turns.
use monstertruck_io::step::load::units::SourceLengthUnits;
use std::collections::{BTreeMap, HashMap};
use step_p21::ast::EntityInstance;

use crate::brep::manifold_shell;
use crate::cad_ir::RigidTransform;
use crate::shape_identity::{
    ShapeKey, manifold_solid_face_ids, semantic_solid_closure, solid_identity,
};
mod graph;
use graph::Graph;

#[derive(Debug)]
pub struct BodyReuse {
    pub(crate) representative: u64,
    pub(crate) transform: RigidTransform,
    pub(crate) entities: HashMap<u64, u64>,
    pub(crate) exact_values: bool,
}

#[derive(Debug, Default)]
pub struct BodyReusePlan {
    representatives: Vec<u64>,
    occurrences: HashMap<u64, BodyReuse>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct UnitContext {
    scale_mm: u64,
    angle: Option<u64>,
    uncertainty_mm: Option<u64>,
}

fn unit_context(units: &SourceLengthUnits, id: u64) -> Option<UnitContext> {
    let space = units.model_space(id).ok()?;
    Some(UnitContext {
        scale_mm: space.scale().to_bits(),
        angle: space.plane_angle_scale_rad().map(f64::to_bits),
        uncertainty_mm: units
            .declared_uncertainties_mm()
            .get(&id)
            .map(|v| v.to_bits()),
    })
}

impl BodyReusePlan {
    pub(crate) fn new(
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
        units: &SourceLengthUnits,
        solid_ids: &[u64],
    ) -> Self {
        let mut by_faces = BTreeMap::<usize, Vec<u64>>::new();
        let mut result = Self::default();
        let mut aliases = Vec::new();
        let mut shared_shells = HashMap::<(u64, UnitContext), u64>::new();
        let mut ids = solid_ids.to_vec();
        ids.sort_unstable();
        ids.dedup();
        for id in ids {
            if let Some(faces) = manifold_solid_face_ids(id, entities, index) {
                // First reuse exactly the authored shell and context; symmetry
                // cannot obscure correspondence when the face IDs are shared.
                if let (Some(shell), Some(context)) =
                    (manifold_shell(id, entities, index), unit_context(units, id))
                {
                    match shared_shells.entry((shell, context)) {
                        std::collections::hash_map::Entry::Occupied(first) => {
                            aliases.push((id, *first.get()));
                            continue;
                        }
                        std::collections::hash_map::Entry::Vacant(slot) => {
                            slot.insert(id);
                        }
                    }
                }
                by_faces.entry(faces.len()).or_default().push(id);
            } else {
                result.representatives.push(id);
            }
        }
        for mut ids in by_faces.into_values() {
            if ids.len() == 1 {
                result.representatives.extend(ids);
                continue;
            }
            ids.sort_unstable();
            let mut buckets = HashMap::<_, Vec<(ShapeKey, Graph)>>::new();
            for id in ids {
                let (Ok(space), Some(identity)) =
                    (units.model_space(id), solid_identity(id, entities, index))
                else {
                    result.representatives.push(id);
                    continue;
                };
                let Some(graph) =
                    Graph::canonical(id, entities, index, identity.center, space.scale())
                else {
                    result.representatives.push(id);
                    continue;
                };
                let key = (unit_context(units, id), graph.root_digest());
                let candidates = buckets.entry(key).or_default();
                // Prefer the existing shape key, but it may differ across a
                // quantization boundary. The more restrictive authored graph,
                // its numeric comparison and bijection remain authoritative.
                if let Some(reuse) = candidates
                    .iter()
                    .filter(|(shape, _)| *shape == identity.key)
                    .chain(
                        candidates
                            .iter()
                            .filter(|(shape, _)| *shape != identity.key),
                    )
                    .find_map(|(_, candidate)| candidate.correspond(&graph, space.scale()))
                {
                    result.occurrences.insert(id, reuse);
                } else {
                    result.representatives.push(id);
                    candidates.push((identity.key, graph));
                }
            }
        }
        result.expand_shared_shells(aliases, entities, index);
        result.representatives.sort_unstable();
        result
    }

    fn expand_shared_shells(
        &mut self,
        aliases: Vec<(u64, u64)>,
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
    ) {
        // If a shared-shell root itself became a flattened occurrence, compose
        // its exact authored correspondence with the root-ID-only substitution.
        let mut closures = HashMap::new();
        for (target, source) in aliases {
            let reuse = if let Some(member) = self.occurrences.get(&source) {
                let mut mapped = member.entities.clone();
                if mapped.get(&member.representative) != Some(&source)
                    || mapped.values().any(|&id| id == target)
                {
                    self.representatives.push(target);
                    continue;
                }
                mapped.insert(member.representative, target);
                BodyReuse {
                    representative: member.representative,
                    transform: member.transform,
                    entities: mapped,
                    exact_values: member.exact_values,
                }
            } else {
                let closure = closures
                    .entry(source)
                    .or_insert_with(|| semantic_solid_closure(source, entities, index));
                let Some(closure) = closure.as_ref().filter(|closure| {
                    !closure.contains(&target) && closure.iter().all(|id| index.contains_key(id))
                }) else {
                    self.representatives.push(target);
                    continue;
                };
                BodyReuse {
                    representative: source,
                    transform: RigidTransform::identity(),
                    entities: closure
                        .iter()
                        .copied()
                        .map(|id| (id, if id == source { target } else { id }))
                        .collect(),
                    exact_values: true,
                }
            };
            self.occurrences.insert(target, reuse);
        }
    }
    pub(crate) fn representatives(&self) -> &[u64] { &self.representatives }
    pub(crate) fn reuse_for(&self, target: u64) -> Option<&BodyReuse> {
        self.occurrences.get(&target)
    }
}

#[cfg(test)]
mod tests;
