//! Authored product DAG and placement conversion.
use super::super::report::{LossCategory as Cat, LossReason as Why, LossSink};
use super::super::{
    Assembly, ContextDependentShapeRepresentationHolder, EdgeEntity, HashMap, IntoOwned,
    ItemDefinedTransformation, LoadError, Matrix3, Matrix4, Name,
    NextAssemblyUsageOccurrenceHolder, NodeEntity, PlaceHolder, ProductDefinitionHolder,
    ShapeDefinitionRepresentationHolder, ShapeRepresentationRelationshipHolder, ShellLoadReport,
    SquareMatrix, StepConvertingError, StepModelSpace, Table,
};
use std::collections::{BTreeSet, HashSet};

fn unique_reference_index<'a, T: 'a>(
    records: impl Iterator<Item = &'a T>,
    key: impl Fn(&T) -> Option<u64>,
) -> HashMap<u64, Option<&'a T>> {
    let mut index = HashMap::new();
    for record in records {
        if let Some(id) = key(record) {
            index
                .entry(id)
                .and_modify(|value| *value = None)
                .or_insert(Some(record));
        }
    }
    index
}

const fn reference<T>(holder: &PlaceHolder<T>) -> Option<u64> {
    match holder {
        PlaceHolder::Ref(Name::Entity(id)) => Some(*id),
        _ => None,
    }
}

/// Authored representation relationship with its original transform direction.
#[derive(Clone, Debug)]
pub struct StepPlacement {
    operator: ItemDefinedTransformation,
    /// Source and destination representations, in the operator's direction.
    pub representations: [u64; 2],
    /// Invert the relationship when its authored direction is parent to child.
    pub reversed: bool,
}

impl StepPlacement {
    /// Convert both frames to physical units, then orient child to parent.
    ///
    /// # Errors
    /// Unresolvable or non-invertible placement.
    pub fn matrix_in_spaces(
        &self,
        spaces: [StepModelSpace; 2],
    ) -> Result<Matrix4, StepConvertingError> {
        let matrix = self.operator.matrix_in_spaces(spaces[0], spaces[1])?;
        let result = if self.reversed {
            matrix
                .invert()
                .ok_or("failed to invert assembly relationship")?
        } else {
            matrix
        };
        if (0..4).any(|column| (0..4).any(|row| !result[column][row].is_finite())) {
            return Err("nonfinite assembly relationship".into());
        }
        Ok(result)
    }
}

#[derive(Clone, Debug, derive_more::From)]
pub enum NodeMatrix {
    Identity,
    Transform(Box<StepPlacement>),
}

pub use crate::step::common::PartAttributes;

pub type ProductEntity = NodeEntity<Vec<u64>, PartAttributes>;
pub type AssembleEntity = EdgeEntity<NodeMatrix, PartAttributes>;
pub type StepAssembly = Assembly<Vec<u64>, PartAttributes, NodeMatrix, PartAttributes>;

impl TryFrom<&NodeMatrix> for Matrix3 {
    type Error = StepConvertingError;
    fn try_from(value: &NodeMatrix) -> Result<Self, Self::Error> {
        match value {
            NodeMatrix::Identity => Ok(Self::identity()),
            NodeMatrix::Transform(placement) => {
                let matrix = Matrix3::try_from(&placement.operator)?;
                if placement.reversed {
                    matrix
                        .invert()
                        .ok_or_else(|| "failed to invert assembly relationship".into())
                } else {
                    Ok(matrix)
                }
            }
        }
    }
}

impl TryFrom<&NodeMatrix> for Matrix4 {
    type Error = StepConvertingError;
    fn try_from(value: &NodeMatrix) -> Result<Self, Self::Error> {
        match value {
            NodeMatrix::Identity => Ok(Self::identity()),
            NodeMatrix::Transform(placement) => {
                placement.matrix_in_spaces([StepModelSpace::AUTHORED; 2])
            }
        }
    }
}

impl Table {
    fn product_node_entity(
        &self,
        definition_id: u64,
        pd: &ProductDefinitionHolder,
        sdr: &ShapeDefinitionRepresentationHolder,
    ) -> Result<ProductEntity, StepConvertingError> {
        let PlaceHolder::Ref(Name::Entity(formation_idx)) = &pd.formation else {
            return Err("failed to reference `product_definition.formation`".into());
        };
        let Some(formation) = self.product_definition_formation.get(formation_idx) else {
            return Err("failed to reference `prouct_definition_formation`".into());
        };
        let PlaceHolder::Ref(Name::Entity(p_idx)) = &formation.of_product else {
            return Err("failed to reference `product_definition_formation.of_product`".into());
        };
        let Some(product) = self.product.get(p_idx) else {
            return Err("failed to reference `product`".into());
        };
        let attrs = PartAttributes {
            id: product.id.clone(),
            name: product.name.clone(),
            // `PartAttributes::description` is a display field shared with the
            // save side and is a plain `String`, so an UNSET STEP description
            // flattens to `""` here -- the one place the `Option` added for
            // spec 011 T6 loses the unset/empty distinction. Deliberate: keeping
            // it would change what `save` emits for these parts, which is a
            // separate decision from making the load stop dropping the record.
            description: product.description.clone().unwrap_or_default(),
            // Filled in below, once the representation has been RESOLVED. Set
            // here it would be a promise; set there it is a fact.
            shape_representation: None,
            source_entity: Some(definition_id),
        };

        let PlaceHolder::Ref(Name::Entity(sr_idx)) = &sdr.used_representation else {
            return Err(
                "failed to reference `shape_definition_representation.used_representation`".into(),
            );
        };
        let Some(sr) = self.shape_representation.get(sr_idx) else {
            return Err("failed to reference `shape_representation`".into());
        };
        // The id this whole function already had and used to discard. It is
        // recorded only on the `get` success path above, so
        // `PartAttributes::shape_representation` is `Some(id)` ONLY for an id
        // the table demonstrably holds -- there is no "carried but dangling"
        // state for a caller to have to guard against.
        let attrs = PartAttributes {
            shape_representation: Some(*sr_idx),
            ..attrs
        };
        let Some(shape) = sr
            .items
            .iter()
            .map(|place_holder| {
                if let &PlaceHolder::Ref(Name::Entity(item_idx)) = place_holder {
                    Some(item_idx)
                } else {
                    None
                }
            })
            .collect::<Option<Vec<_>>>()
        else {
            return Err("failed to reference an element of `shape_representation.items`".into());
        };

        Ok(ProductEntity { shape, attrs })
    }

    fn assy_node_entity(
        &self,
        occurrence_id: u64,
        next_assy: &NextAssemblyUsageOccurrenceHolder,
        cdsr: &ContextDependentShapeRepresentationHolder,
        representations: [u64; 2],
    ) -> Result<AssembleEntity, StepConvertingError> {
        let attrs = PartAttributes {
            id: next_assy.id.clone(),
            name: next_assy.name.clone(),
            description: next_assy.description.clone(),
            shape_representation: None,
            source_entity: Some(occurrence_id),
        };
        let PlaceHolder::Ref(Name::Entity(srrwt_idx)) = &cdsr.representation_relation else {
            return Err("failed to reference assembly representation relationship".into());
        };
        let srrwt = self
            .shape_representation_relationship_with_transformation
            .get(srrwt_idx)
            .ok_or("missing assembly representation relationship")?;
        let (PlaceHolder::Ref(Name::Entity(first)), PlaceHolder::Ref(Name::Entity(second))) =
            (&srrwt.rep_1, &srrwt.rep_2)
        else {
            return Err("assembly relationship lacks referenced representations".into());
        };
        let relationship = [*first, *second];
        let reversed = if relationship == representations {
            false
        } else if relationship == [representations[1], representations[0]] {
            true
        } else {
            return Err(
                "assembly relationship does not connect its product representations".into(),
            );
        };
        let operator = srrwt.transformation_operator.clone().into_owned(self)?;
        Ok(AssembleEntity {
            matrix: NodeMatrix::Transform(Box::new(StepPlacement {
                operator,
                representations: relationship,
                reversed,
            })),
            attrs,
        })
    }

    /// Resolve the product DAG in authored ID order, preserving usage IDs.
    ///
    /// # Errors
    /// Returns an error if assembly references cannot be resolved or converted.
    pub fn step_assy(&self) -> Result<StepAssembly, LoadError> {
        let representations =
            unique_reference_index(self.shape_definition_representation.values(), |record| {
                reference(&record.definition)
            });
        let placements = unique_reference_index(
            self.context_dependent_shape_representation.values(),
            |record| reference(&record.represented_product_relation),
        );
        let mut products = Vec::<ProductEntity>::new();
        let mut indices = HashMap::<u64, usize>::new();
        let mut usages = Vec::new();
        let mut shapes = self.product_definition_shape.iter().collect::<Vec<_>>();
        shapes.sort_unstable_by_key(|(id, _)| **id);
        for (&pds_idx, pds) in shapes {
            let &PlaceHolder::Ref(Name::Entity(idx)) = &pds.definition else {
                return Err("failed to reference product_definition_shape.definition".into());
            };
            if let Some(pd) = self.product_definition.get(&idx) {
                if indices.insert(idx, products.len()).is_some() {
                    return Err(format!("multiple product definition shapes for #{idx}").into());
                }
                let sdr = representations
                    .get(&pds_idx)
                    .copied()
                    .flatten()
                    .ok_or_else(|| {
                        format!(
                            "missing or ambiguous shape definition representation for #{pds_idx}"
                        )
                    })?;
                products.push(self.product_node_entity(idx, pd, sdr)?);
            } else if let Some(usage) = self.next_assembly_usage_occurrence.get(&idx) {
                usages.push((pds_idx, idx, usage));
            }
        }
        let mut adjacency = Vec::with_capacity(usages.len());
        let mut seen = HashSet::new();
        for (pds, id, usage) in usages {
            if !seen.insert(id) {
                return Err(format!("multiple placements for usage #{id}").into());
            }
            let (PlaceHolder::Ref(Name::Entity(parent)), PlaceHolder::Ref(Name::Entity(child))) = (
                &usage.relating_product_definition,
                &usage.related_product_definition,
            ) else {
                return Err("assembly usage lacks referenced product definitions".into());
            };
            let parent = *indices
                .get(parent)
                .ok_or("missing assembly parent product")?;
            let child = *indices.get(child).ok_or("missing assembly child product")?;
            let representations = [
                products[child]
                    .attrs
                    .shape_representation
                    .ok_or("missing child representation")?,
                products[parent]
                    .attrs
                    .shape_representation
                    .ok_or("missing parent representation")?,
            ];
            adjacency.push((
                parent,
                child,
                self.assy_node_entity(
                    id,
                    usage,
                    placements.get(&pds).copied().flatten().ok_or_else(|| {
                        format!("missing or ambiguous context dependent placement for #{pds}")
                    })?,
                    representations,
                )?,
            ));
        }
        if seen.len() != self.next_assembly_usage_occurrence.len() {
            return Err("assembly usage lacks a product definition shape".into());
        }
        StepAssembly::try_from_adjacency(products, adjacency)
            .ok_or_else(|| LoadError::from("maybe the assembly graph has a cycle."))
    }

    /// The representation a loaded assembly node came from -- the id it CARRIES
    /// if it has one, and the reverse match otherwise.
    ///
    /// This is what a caller holding a [`ProductEntity`] should ask. Since spec
    /// 012 the node carries the id directly
    /// ([`PartAttributes::shape_representation`]), which is exact by
    /// construction: [`Table::step_assy`] records it on the same success path
    /// that resolved the record. [`Table::shape_representation_of_items`] stays
    /// as the fallback for the nodes that legitimately carry none -- an
    /// assembly this crate did not load, i.e. one an application or the save
    /// side built, where the field is `Default`'s `None`.
    ///
    /// **Measured on the two Scania files (`scania_assembly_graphs_now_load_and_walk`):
    /// the two routes agree node for node, and the id route reaches the same
    /// 832 of 832 and 254 of 254 solids.** A disagreement would be a finding,
    /// not a rounding error, and that pin is where it would surface.
    #[must_use = "The optional shape representation of node outcome must be inspected to distinguish a value from absence."]
    pub fn shape_representation_of_node(&self, node: &ProductEntity) -> Option<u64> {
        node.attrs
            .shape_representation
            .or_else(|| self.shape_representation_of_items(&node.shape))
    }

    /// The representation whose `items` are EXACTLY `items` -- the bridge from a
    /// [`ProductEntity::shape`] back to the `SHAPE_REPRESENTATION` it came from.
    ///
    /// **Since spec 012 this is the FALLBACK, not the primary route.** A node
    /// loaded by [`Table::step_assy`] carries its representation id in
    /// [`PartAttributes::shape_representation`]; prefer
    /// [`Table::shape_representation_of_node`], which reads the field and only
    /// falls back to this search when there is none. This search remains public
    /// because it answers a question the field cannot: which representation, if
    /// any, holds an item list a caller constructed itself.
    ///
    /// [`Table::step_assy`] fills a node's `shape` from
    /// `shape_definition_representation.used_representation.items`. Before spec
    /// 012 it discarded the representation's own id, so a caller holding an
    /// assembly node could not ask anything else about that representation, and
    /// this inverse was the only bridge.
    ///
    /// Matching is on the whole id list, not on containment, and that is not
    /// caution for its own sake: **measured, `coffy.step` lists `#15756` in BOTH
    /// `#15521` and `#261`**, so a containment rule would answer that item's
    /// owner ambiguously. Whole-list matching is unique on every file measured --
    /// including the two Scania ones, where no representation item is shared at
    /// all (0 of 1,571 and 0 of 1,160). `None` when nothing matches; the FIRST
    /// match in ascending id order if several somehow do.
    ///
    /// `items` that are not all entity references cannot match anything, because
    /// `ProductEntity::shape` only exists when every item was one.
    #[must_use = "The optional shape representation of items outcome must be inspected to distinguish a value from absence."]
    pub fn shape_representation_of_items(&self, items: &[u64]) -> Option<u64> {
        let mut best: Option<u64> = None;
        for (&id, representation) in &self.shape_representation {
            if representation.items.len() != items.len() {
                continue;
            }
            let same = representation.items.iter().zip(items).all(
                |(held, want)| matches!(held, PlaceHolder::Ref(Name::Entity(held)) if held == want),
            );
            if same && best.is_none_or(|previous| id < previous) {
                best = Some(id);
            }
        }
        best
    }

    /// Index the non-transforming representation relationships once.
    #[must_use = "The graph is used to resolve all authored solid definitions."]
    pub fn representation_graph(&self) -> RepresentationGraph<'_> {
        let mut outgoing =
            HashMap::<u64, Vec<(u64, &ShapeRepresentationRelationshipHolder)>>::new();
        for (&id, relation) in &self.shape_representation_relationship {
            if let Some(first) = reference(&relation.rep_1) {
                outgoing.entry(first).or_default().push((id, relation));
            }
        }
        for relations in outgoing.values_mut() {
            relations.sort_unstable_by_key(|(id, _)| *id);
        }
        RepresentationGraph {
            table: self,
            outgoing,
        }
    }

    /// One line naming what `id` actually is, for a loss detail. The entity NAME
    /// is the whole point -- "not a solid" without it sends a reader back to the
    /// file with nothing but an id.
    fn describe_unheld(&self, id: u64) -> String {
        self.dummy.get(&id).map_or_else(
            || {
                if self.axis2_placement_3d.contains_key(&id) {
                    format!("#{id} is an AXIS2_PLACEMENT_3D")
                } else if self.shell_based_surface_model.contains_key(&id) {
                    format!("#{id} is a SHELL_BASED_SURFACE_MODEL")
                } else if self.geometric_curve_set.contains_key(&id) {
                    format!("#{id} is a GEOMETRIC_CURVE_SET")
                } else {
                    format!("#{id} is in no table map")
                }
            },
            |dummy| {
                // `Table::dummy` stores `format!("{record:?}")`, whose derived
                // `Debug` puts the entity name in the first quoted field.
                // Diagnostic convenience, not a contract: an unparseable shape
                // degrades to the record text itself.
                let name = dummy.record.split('"').nth(1).unwrap_or(&dummy.record);
                format!("#{id} is `{name}`, an entity type the loader has no arm for")
            },
        )
    }
}

/// Indexed, non-transforming representation graph in one DATA section.
pub struct RepresentationGraph<'a> {
    table: &'a Table,
    outgoing: HashMap<u64, Vec<(u64, &'a ShapeRepresentationRelationshipHolder)>>,
}

impl RepresentationGraph<'_> {
    /// Resolve unique solids in a representation and its directed descendants.
    ///
    /// Transforming assembly relationships are excluded. The report counts
    /// authored item occurrences; the result deduplicates solid definitions.
    #[must_use = "Inspect both the authored solid IDs and resolution report."]
    pub fn solids(&self, root: u64) -> (BTreeSet<u64>, ShellLoadReport) {
        let mut report = ShellLoadReport::default();
        let mut solids = BTreeSet::new();
        let mut visited = HashSet::new();
        let mut pending = vec![root];
        while let Some(id) = pending.pop() {
            if !visited.insert(id) {
                continue;
            }
            if let Some(representation) = self.table.shape_representation.get(&id) {
                for item in &representation.items {
                    report.note_listed(Cat::Solid, 1);
                    match reference(item) {
                        Some(item) if self.table.manifold_solid_brep.contains_key(&item) => {
                            report.note_kept(Cat::Solid, 1);
                            solids.insert(item);
                        }
                        item => report.note_lost(
                            Cat::Solid,
                            Why::RepresentationItemNotASolid,
                            item,
                            Some(item.map_or_else(
                                || "item is not an entity reference".to_owned(),
                                |id| self.table.describe_unheld(id),
                            )),
                        ),
                    }
                }
            }
            for &(relation_id, relation) in self.outgoing.get(&id).into_iter().flatten() {
                report.note_listed(Cat::Representation, 1);
                match reference(&relation.rep_2) {
                    Some(target) if self.table.shape_representation.contains_key(&target) => {
                        report.note_kept(Cat::Representation, 1);
                        pending.push(target);
                    }
                    target => report.note_lost(
                        Cat::Representation,
                        Why::RelatedRepresentationUnresolved,
                        Some(target.unwrap_or(relation_id)),
                        Some("unresolved related representation".to_owned()),
                    ),
                }
            }
        }
        (solids, report)
    }
}
