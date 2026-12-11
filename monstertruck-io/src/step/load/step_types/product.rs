//! Product structure and assembly entities.
//!
//! Contexts, products, product definitions, shape representations and the
//! transformations that relate them -- the non-geometric scaffolding that
//! says which shape belongs to which part, and where.

use super::{
    Axis2Placement, Axis2PlacementHolder, Deserialize, Holder, Matrix3, Matrix4,
    RepresentationContext, RepresentationContextHolder, RepresentationItem,
    RepresentationItemHolder, Result, Serialize, StepConvertingError, Table,
};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = application_context)]
#[holder(generate_deserialize)]
pub struct ApplicationContext {
    pub application: String,
}

impl Eq for ApplicationContextHolder {}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = product_context)]
#[holder(generate_deserialize)]
pub struct ProductContext {
    pub name: String,
    #[holder(use_place_holder)]
    pub frame_of_reference: ApplicationContext,
    pub discipline_type: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = product)]
#[holder(generate_deserialize)]
pub struct Product {
    pub id: String,
    pub name: String,
    /// `OPTIONAL text` in ISO 10303-41 `product`, so `$` is CONFORMANT here.
    /// Measured: 115 of 225 `PRODUCT` records in `Scania-8x4.stp` and 27 of 180
    /// in `Scania-Engine-V8-XT-Turbo.step` write `$`; while this was `String`
    /// every one of them was refused and dropped, taking the product out of
    /// `Table::product` and the part out of the assembly graph.
    pub description: Option<String>,
    #[holder(use_place_holder)]
    pub frame_of_reference: Vec<ProductContext>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = product_definition_formation)]
#[holder(generate_deserialize)]
pub struct ProductDefinitionFormation {
    pub id: String,
    /// `OPTIONAL text` in ISO 10303-41 `product_definition_formation`, so `$` is
    /// CONFORMANT. Measured: **100%** of the 225 + 180 records in the two Scania
    /// files write `$` here, which is why `Table::product_definition_formation`
    /// was completely empty for both and `Table::step_assy` had nothing to walk.
    pub description: Option<String>,
    #[holder(use_place_holder)]
    pub of_product: Product,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = product_definition_context)]
#[holder(generate_deserialize)]
pub struct ProductDefinitionContext {
    pub name: String,
    #[holder(use_place_holder)]
    pub frame_of_reference: ApplicationContext,
    pub life_cycle_stage: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = product_definition)]
#[holder(generate_deserialize)]
pub struct ProductDefinition {
    pub id: String,
    pub description: String,
    #[holder(use_place_holder)]
    pub formation: ProductDefinitionFormation,
    #[holder(use_place_holder)]
    pub frame_of_reference: ProductDefinitionContext,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(generate_deserialize)]
pub enum CharacterizedDefinition {
    #[holder(use_place_holder)]
    ProductDefinition(Box<ProductDefinition>),
    #[holder(use_place_holder)]
    ProductDefinitionShape(Box<ProductDefinitionShape>),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = product_definition_shape)]
#[holder(generate_deserialize)]
pub struct ProductDefinitionShape {
    /// `label`, and NOT optional in ISO 10303-41 `property_definition` -- so a
    /// `$` here is the EXPORTER being non-conformant, not the schema allowing it.
    /// Accepted anyway, and the reason is measured: 470 of 695 records in
    /// `Scania-8x4.stp` and 726 of 906 in `Scania-Engine-V8-XT-Turbo.step` are
    /// spelled `PRODUCT_DEFINITION_SHAPE($,$,#..)`. Refusing them is refusing the
    /// file's entire assembly over two display strings, which is the same trade
    /// [`Table::from_step_bytes`](crate::step::load::Table::from_step_bytes) already
    /// declines to make for its encoding fallback. `Option` rather than an empty
    /// `String` so the distinction between "unset" and "set to empty" survives --
    /// 225 records in the same file really do write `''`.
    pub name: Option<String>,
    /// `OPTIONAL text` in ISO 10303-41 `property_definition`: `$` is CONFORMANT.
    /// Measured at 100% of both files' records.
    pub description: Option<String>,
    #[holder(use_place_holder)]
    pub definition: CharacterizedDefinition,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = shape_representation)]
#[holder(generate_deserialize)]
pub struct ShapeRepresentation {
    pub name: String,
    #[holder(use_place_holder)]
    pub items: Vec<RepresentationItem>,
    #[holder(use_place_holder)]
    pub context_of_items: RepresentationContext,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = context_dependent_shape_representation)]
#[holder(generate_deserialize)]
pub struct ContextDependentShapeRepresentation {
    #[holder(use_place_holder)]
    pub representation_relation: ShapeRepresentationRelationshipWithTransformation,
    #[holder(use_place_holder)]
    pub represented_product_relation: ProductDefinitionShape,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = shape_definition_representation)]
#[holder(generate_deserialize)]
pub struct ShapeDefinitionRepresentation {
    #[holder(use_place_holder)]
    pub definition: ProductDefinitionShape,
    #[holder(use_place_holder)]
    pub used_representation: ShapeRepresentation,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = shape_representation_relationship)]
#[holder(generate_deserialize)]
pub struct ShapeRepresentationRelationship {
    /// `label`, mandatory in ISO 10303-43 `representation_relationship`; accepted
    /// as unset for the same measured reason as
    /// [`ProductDefinitionShape::name`].
    pub name: Option<String>,
    /// `OPTIONAL text` in ISO 10303-43 `representation_relationship`: `$` is
    /// CONFORMANT.
    pub description: Option<String>,
    #[holder(use_place_holder)]
    pub rep_1: ShapeRepresentation,
    #[holder(use_place_holder)]
    pub rep_2: ShapeRepresentation,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = shape_representation_relationship_with_transformation)]
#[holder(generate_deserialize)]
pub struct ShapeRepresentationRelationshipWithTransformation {
    /// `label`, mandatory in ISO 10303-43; accepted as unset. Measured: **100%**
    /// of the 470 + 726 `REPRESENTATION_RELATIONSHIP` sub-records of the complex
    /// `SHAPE_REPRESENTATION_RELATIONSHIP` instances in the two Scania files are
    /// spelled `REPRESENTATION_RELATIONSHIP($,$,#..,#..)`. These are the records
    /// that ATTACH the placement matrices to the parts, so all 1,086 solids lost
    /// their position to this one refusal.
    pub name: Option<String>,
    /// `OPTIONAL text` in ISO 10303-43: `$` is CONFORMANT.
    pub description: Option<String>,
    #[holder(use_place_holder)]
    pub rep_1: ShapeRepresentation,
    #[holder(use_place_holder)]
    pub rep_2: ShapeRepresentation,
    #[holder(use_place_holder)]
    pub transformation_operator: ItemDefinedTransformation,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = next_assembly_usage_occurrence)]
#[holder(generate_deserialize)]
pub struct NextAssemblyUsageOccurrence {
    pub id: String,
    pub name: String,
    pub description: String,
    #[holder(use_place_holder)]
    pub relating_product_definition: ProductDefinition,
    #[holder(use_place_holder)]
    pub related_product_definition: ProductDefinition,
    pub reference_designator: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Holder)]
#[holder(table = Table)]
#[holder(field = item_defined_transformation)]
#[holder(generate_deserialize)]
pub struct ItemDefinedTransformation {
    /// `label`, mandatory in ISO 10303-43 `item_defined_transformation`; accepted
    /// as unset. Measured: **100%** of the 470 + 726 records in the two Scania
    /// files are spelled `ITEM_DEFINED_TRANSFORMATION($,$,#..,#..)`. This entity
    /// carries the assembly's placement matrices.
    name: Option<String>,
    /// `OPTIONAL text` in ISO 10303-43: `$` is CONFORMANT.
    description: Option<String>,
    #[holder(use_place_holder)]
    transform_item_1: Axis2Placement,
    #[holder(use_place_holder)]
    transform_item_2: Axis2Placement,
}

impl TryFrom<&ItemDefinedTransformation> for Matrix3 {
    type Error = StepConvertingError;
    fn try_from(value: &ItemDefinedTransformation) -> Result<Self, Self::Error> {
        let mat1: Self = (&value.transform_item_1).try_into()?;
        let mat2: Self = (&value.transform_item_2).try_into()?;
        let inv = mat1
            .try_inverse()
            .ok_or("failed to invert transform_item_1 Matrix3")?;
        let result = mat2 * inv;
        if (0..3).any(|column| (0..3).any(|row| !result[(row, column)].is_finite())) {
            return Err("nonfinite physical placement".into());
        }
        Ok(result)
    }
}

impl ItemDefinedTransformation {
    /// Resolve both authored frame origins in their own physical units.
    ///
    /// The resulting transform maps frame 1 coordinates to frame 2.
    /// # Errors
    /// Invalid or non-invertible placements cannot define a transform.
    pub fn matrix_in_spaces(
        &self,
        first: super::super::StepModelSpace,
        second: super::super::StepModelSpace,
    ) -> Result<Matrix4, StepConvertingError> {
        fn frame(
            placement: &Axis2Placement,
            space: super::super::StepModelSpace,
        ) -> Result<Matrix4, StepConvertingError> {
            let mut matrix = Matrix4::try_from(placement)?;
            let [x, y, z] = space
                .position([matrix[(0, 3)], matrix[(1, 3)], matrix[(2, 3)]])
                .ok_or("nonfinite physical placement origin")?;
            matrix[(0, 3)] = x;
            matrix[(1, 3)] = y;
            matrix[(2, 3)] = z;
            if (0..4).any(|column| (0..4).any(|row| !matrix[(row, column)].is_finite())) {
                return Err("nonfinite placement frame".into());
            }
            // AXIS2_PLACEMENT_3D defines an orthonormal, right-handed frame.
            // Reject invalid axes rather than scaling or reflecting a solid.
            let [x, y, z] = [
                matrix.fixed_view::<3, 1>(0, 0).into_owned(),
                matrix.fixed_view::<3, 1>(0, 1).into_owned(),
                matrix.fixed_view::<3, 1>(0, 2).into_owned(),
            ];
            let error = (x.norm_squared() - 1.0)
                .abs()
                .max((y.norm_squared() - 1.0).abs())
                .max((z.norm_squared() - 1.0).abs())
                .max(x.dot(&y).abs())
                .max(x.dot(&z).abs())
                .max(y.dot(&z).abs())
                .max((x.cross(&y).dot(&z) - 1.0).abs());
            if !error.is_finite() || error > monstertruck_core::tolerance::KERNEL_EPSILON {
                return Err("nonrigid placement frame".into());
            }
            Ok(matrix)
        }
        let mat1 = frame(&self.transform_item_1, first)?;
        let mat2 = frame(&self.transform_item_2, second)?;
        let inv = mat1
            .try_inverse()
            .ok_or("failed to invert transform_item_1 Matrix4")?;
        let result = mat2 * inv;
        if (0..4).any(|column| (0..4).any(|row| !result[(row, column)].is_finite())) {
            return Err("nonfinite physical placement".into());
        }
        Ok(result)
    }
}

impl TryFrom<&ItemDefinedTransformation> for Matrix4 {
    type Error = StepConvertingError;
    fn try_from(value: &ItemDefinedTransformation) -> Result<Self, Self::Error> {
        value.matrix_in_spaces(
            super::super::StepModelSpace::AUTHORED,
            super::super::StepModelSpace::AUTHORED,
        )
    }
}
