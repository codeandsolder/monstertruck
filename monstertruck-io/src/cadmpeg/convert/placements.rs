//! Expand the authored product-definition DAG into body placements.
use std::collections::{HashMap, HashSet, VecDeque};

use cadmpeg_ir::{
    CadIr,
    design::selection::{OccurrencePath, StepRef},
    products::{Occurrence, ProductDefinition},
    topology::Body,
    transform::Transform,
};

use super::Context;
use crate::{Error, Result};

type World = std::result::Result<Option<Transform>, &'static str>;

pub(super) struct Instance {
    pub(super) occurrence: Option<String>,
    pub(super) transform: Result<Option<Transform>>,
}

struct Path<'a> {
    definition: &'a ProductDefinition,
    ancestors: Vec<&'a ProductDefinition>,
    occurrences: Vec<&'a Occurrence>,
    world: World,
}

#[derive(Default)]
pub(super) struct Placements<'a> {
    owned: HashSet<&'a str>,
    by_body: HashMap<&'a str, Vec<(Option<String>, World)>>,
}

struct Graph<'a> {
    definitions: HashMap<&'a str, &'a ProductDefinition>,
    occurrences: HashMap<&'a str, &'a Occurrence>,
    roots: Vec<&'a ProductDefinition>,
}

fn invalid(context: &Context<'_>, detail: impl std::fmt::Display) -> Error {
    context.malformed(format!(
        "the assembly's definition graph is invalid: {detail}"
    ))
}

impl<'a> Graph<'a> {
    fn new(ir: &'a CadIr, context: &Context<'_>) -> Result<Self> {
        let definitions: HashMap<_, _> = ir
            .model
            .product_definitions
            .iter()
            .map(|definition| (definition.id.as_str(), definition))
            .collect();
        let occurrences: HashMap<_, _> = ir
            .model
            .occurrences
            .iter()
            .map(|occurrence| (occurrence.id.as_str(), occurrence))
            .collect();
        if definitions.len() != ir.model.product_definitions.len()
            || occurrences.len() != ir.model.occurrences.len()
        {
            return Err(invalid(
                context,
                "duplicate definition or occurrence identity",
            ));
        }
        let mut indegree: HashMap<_, usize> = definitions.keys().map(|&id| (id, 0)).collect();
        let mut owners = HashSet::new();
        for definition in &ir.model.product_definitions {
            for id in &definition.occurrences {
                let occurrence = occurrences
                    .get(id.as_str())
                    .ok_or_else(|| context.dangling("occurrence", id.as_str()))?;
                if !owners.insert(id.as_str()) {
                    return Err(invalid(
                        context,
                        format!("multiple owners of occurrence {id}"),
                    ));
                }
                let count = indegree
                    .get_mut(occurrence.prototype.as_str())
                    .ok_or_else(|| {
                        context.dangling("product definition", occurrence.prototype.as_str())
                    })?;
                *count += 1;
            }
        }
        if owners.len() != occurrences.len() {
            return Err(invalid(context, "occurrence has no owning definition"));
        }
        let roots: Vec<_> = ir
            .model
            .product_definitions
            .iter()
            .filter(|definition| indegree[definition.id.as_str()] == 0)
            .collect();
        let mut queue: VecDeque<_> = roots.iter().copied().collect();
        let mut visited = 0;
        while let Some(definition) = queue.pop_front() {
            visited += 1;
            for child in &definition.occurrences {
                let prototype = occurrences[child.as_str()].prototype.as_str();
                let count = indegree
                    .get_mut(prototype)
                    .ok_or_else(|| context.dangling("product definition", prototype))?;
                *count -= 1;
                if *count == 0 {
                    queue.push_back(definitions[prototype]);
                }
            }
        }
        if visited != definitions.len() {
            return Err(invalid(context, "cycle between product definitions"));
        }
        Ok(Self {
            definitions,
            occurrences,
            roots,
        })
    }

    fn validate_path(
        &self,
        mut owner: &'a ProductDefinition,
        path: &OccurrencePath,
        context: &Context<'_>,
    ) -> Result<()> {
        if path.0.is_empty() {
            return Err(invalid(context, "empty instance override path"));
        }
        for step in &path.0 {
            let StepRef::Occurrence(id) = &step.occurrence else {
                return Err(invalid(
                    context,
                    "instance override references native-only occurrence",
                ));
            };
            if !owner.occurrences.contains(id) {
                return Err(invalid(
                    context,
                    format!("occurrence {id} is not owned by {}", owner.id),
                ));
            }
            owner = self.definitions[self.occurrences[id.as_str()].prototype.as_str()];
        }
        Ok(())
    }
}

fn matches_path(path: &OccurrencePath, occurrences: &[&Occurrence]) -> bool {
    path.0.len() == occurrences.len()
        && path.0.iter().zip(occurrences).all(|(step, occurrence)| {
            step.configuration.is_none()
                && matches!(&step.occurrence, StepRef::Occurrence(id) if *id == occurrence.id)
        })
}

fn compose(parent: World, local: Transform) -> World {
    match parent? {
        Some(parent) => parent
            .compose(local)
            .map(Some)
            .map_err(|_| "invalid composed placement"),
        None => Ok(Some(local)),
    }
}

impl<'a> Path<'a> {
    fn bodies(&self) -> &'a [cadmpeg_ir::ids::BodyId] {
        // Outer overrides take precedence over a reused subassembly's defaults.
        for (index, ancestor) in self.ancestors.iter().enumerate() {
            if let Some(replacement) = ancestor
                .instance_bodies
                .iter()
                .find(|entry| matches_path(&entry.occurrence, &self.occurrences[index..]))
            {
                return &replacement.bodies;
            }
        }
        &self.definition.bodies
    }

    fn child(&self, occurrence: &'a Occurrence, definition: &'a ProductDefinition) -> Self {
        let mut occurrences = self.occurrences.clone();
        occurrences.push(occurrence);
        let mut ancestors = self.ancestors.clone();
        ancestors.push(self.definition);
        let local = self
            .occurrences
            .iter()
            .enumerate()
            .find_map(|(index, ancestor)| {
                ancestor
                    .overrides
                    .iter()
                    .filter(|entry| matches_path(&entry.path, &occurrences[index + 1..]))
                    .find_map(|entry| entry.transform)
            })
            .or(occurrence.transform);
        let world = local.map_or(Err("missing assembly placement"), |local| {
            compose(self.world, local)
        });
        Self {
            definition,
            ancestors,
            occurrences,
            world,
        }
    }

    fn label(&self) -> Option<String> {
        (!self.occurrences.is_empty()).then(|| {
            self.occurrences
                .iter()
                .map(|occurrence| occurrence.id.as_str())
                .collect::<Vec<_>>()
                .join("/")
        })
    }
}

impl<'a> Placements<'a> {
    pub(super) fn of(ir: &'a CadIr, context: &Context<'_>) -> Result<Self> {
        let graph = Graph::new(ir, context)?;
        let mut placements = Self::default();
        let bodies: HashSet<_> = ir
            .geometry
            .bodies
            .iter()
            .map(|body| body.id.as_str())
            .collect();
        for definition in &ir.model.product_definitions {
            for replacement in &definition.instance_bodies {
                graph.validate_path(definition, &replacement.occurrence, context)?;
            }
            for body in definition.bodies.iter().chain(
                definition
                    .instance_bodies
                    .iter()
                    .flat_map(|entry| &entry.bodies),
            ) {
                if !bodies.contains(body.as_str()) {
                    return Err(context.dangling("body", body.as_str()));
                }
                placements.owned.insert(body.as_str());
            }
        }
        for occurrence in &ir.model.occurrences {
            for entry in &occurrence.overrides {
                graph.validate_path(
                    graph.definitions[occurrence.prototype.as_str()],
                    &entry.path,
                    context,
                )?;
            }
        }
        let mut stack: Vec<_> = graph
            .roots
            .iter()
            .rev()
            .map(|&definition| Path {
                definition,
                ancestors: Vec::new(),
                occurrences: Vec::new(),
                world: Ok(None),
            })
            .collect();
        while let Some(path) = stack.pop() {
            let label = path.label();
            for body in path.bodies() {
                placements
                    .by_body
                    .entry(body.as_str())
                    .or_default()
                    .push((label.clone(), path.world));
            }
            for id in path.definition.occurrences.iter().rev() {
                let occurrence = graph.occurrences[id.as_str()];
                stack
                    .push(path.child(occurrence, graph.definitions[occurrence.prototype.as_str()]));
            }
        }
        Ok(placements)
    }

    pub(super) fn instances_of(&self, body: &Body, context: &Context<'_>) -> Vec<Instance> {
        let Some(instances) = self.by_body.get(body.id.as_str()) else {
            return if self.owned.contains(body.id.as_str()) {
                Vec::new()
            } else {
                vec![Instance {
                    occurrence: None,
                    transform: Ok(body.transform),
                }]
            };
        };
        instances
            .iter()
            .map(|(occurrence, world)| {
                let world = body
                    .transform
                    .map_or(*world, |local| compose(*world, local));
                Instance {
                    occurrence: occurrence.clone(),
                    transform: world.map_err(|kind| Error::UnplaceableOccurrence {
                        format: context.format,
                        kind,
                    }),
                }
            })
            .collect()
    }
}
