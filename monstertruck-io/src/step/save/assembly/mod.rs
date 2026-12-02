//! STEP serialisation of [`monstertruck_assembly`] graphs.
//!
//! Emits a complete STEP product structure -- application context, units,
//! identity transform, plus one `SHAPE_DEFINITION_REPRESENTATION` chain per
//! assembly node and one `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` chain per
//! assembly edge -- from an [`Assembly`] whose node payload is a sequence of
//! [`StepFormat`]-displayable shapes and whose edge payload is a transform
//! matrix.
//!
//! The top-level entry point is [`StepDesign`], which is built from an
//! [`Assembly`] or from a single shape via [`StepDesign::from_model`] and
//! implements [`std::fmt::Display`] to produce the STEP data section.

use super::{
    ConstStepLength, Debug, Display, Formatter, IndexSliceDisplay, MatrixAsAxis, Result,
    StepDisplay, StepFormat, StepLength, StepMeasurementContext,
};
use crate::step::common::PartAttributes;
use monstertruck_assembly::assy::{Assembly, EdgeEntity, Node, NodeEntity};
use monstertruck_modeling::Matrix4;

/// Index of the `APPLICATION_CONTEXT` entity, always written first.
const GLOBAL_APPLICATION_CONTEXT_INDEX: usize = 1;
/// Index of the shared `GEOMETRIC_REPRESENTATION_CONTEXT` block.
const COMMON_REPRESENTATION_CONTEXT_INDEX: usize = 2;
/// Index of the identity transform that every node's shape references.
const GLOBAL_IDENTITY_MATRIX: usize =
    COMMON_REPRESENTATION_CONTEXT_INDEX + MonstertruckRepresentationContext::LENGTH;

/// Representation-context preamble used by every emitted STEP file: a
/// three-dimensional geometric context whose length unit and distance
/// accuracy come from the wrapped [`StepMeasurementContext`] (millimetre
/// lengths and a `1.0E-6` tolerance by default), with radian angles and
/// steradian solid angles.
#[derive(Clone, Copy, Debug)]
struct MonstertruckRepresentationContext(StepMeasurementContext);

impl StepFormat for MonstertruckRepresentationContext {
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result {
        let context_idx = idx;
        let length_unit_idx = idx + 1;
        let plane_angle_unit_idx = idx + 2;
        let solid_angle_unit_idx = idx + 3;
        let tolerance_idx = idx + 4;
        let length_prefix = self.0.length_prefix;
        let accuracy = self.0.accuracy();
        f.write_fmt(format_args!(
"#{context_idx} = (
    GEOMETRIC_REPRESENTATION_CONTEXT(3)
    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{tolerance_idx}))
    GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length_unit_idx}, #{plane_angle_unit_idx}, #{solid_angle_unit_idx}))
    REPRESENTATION_CONTEXT('Context #1', '3D Context with UNIT and UNCERTAINTY')
);
#{length_unit_idx} = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({length_prefix},.METRE.));
#{plane_angle_unit_idx} = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );
#{solid_angle_unit_idx} = ( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );
#{tolerance_idx} = UNCERTAINTY_MEASURE_WITH_UNIT({accuracy}, \
#{length_unit_idx}, 'distance_accuracy_value', 'confusion accuracy');\n"
        ))
    }
}
impl_const_step_length!(MonstertruckRepresentationContext, 5);

// Heterogeneous payload used while emitting a node's `SHAPE_REPRESENTATION`:
// each entry is either a per-edge transform matrix (one of the node's
// outgoing edges) or one of the node's shapes. Sharing a single
// `StepFormat` impl across both lets the emit loop be uniform.
#[derive(Clone, Debug)]
enum MatrixOrModel<Matrix, Model> {
    Matrix(Matrix),
    Model(Model),
}

impl<Matrix, Model> StepFormat for MatrixOrModel<Matrix, Model>
where
    Model: StepFormat + StepLength,
    Matrix: StepFormat + ConstStepLength,
{
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result {
        match self {
            Self::Matrix(mat) => StepFormat::fmt(mat, idx, f),
            Self::Model(model) => StepFormat::fmt(model, idx, f),
        }
    }
}

impl<Model, Models, Matrix> StepFormat
    for Node<'_, NodeEntity<Models, PartAttributes>, EdgeEntity<Matrix, PartAttributes>>
where
    Model: StepFormat + StepLength,
    for<'b> &'b Models: IntoIterator<Item = &'b Model>,
    Matrix: Copy,
    MatrixAsAxis<Matrix>: StepFormat + ConstStepLength,
{
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result {
        let NodeEntity {
            shape,
            attrs:
                PartAttributes {
                    id,
                    name,
                    description,
                    // DELIBERATELY DROPPED, and destructured explicitly so a
                    // future field cannot be dropped by accident. A load-side
                    // `SHAPE_REPRESENTATION` id indexes the file it was read
                    // out of; this emitter allocates its own numbering (the
                    // `representation_idx` below), so writing the carried id back would
                    // emit a dangling reference. See
                    // `PartAttributes::shape_representation`.
                    shape_representation: _,
                    source_entity: _,
                },
        } = self.entity();
        let shape_link_idx = idx;
        let property_idx = idx + 1;
        let definition_idx = idx + 2;
        let formation_idx = idx + 3;
        let product_idx = idx + 4;
        let design_context_idx = idx + 5;
        let mechanical_context_idx = idx + 6;
        let representation_idx = idx + 7;

        let mut shape_indices = vec![GLOBAL_IDENTITY_MATRIX];
        let mut cursor = idx + 8;
        let mut displays = Vec::new();
        for edge in self.edges() {
            let mat = MatrixAsAxis(*edge.matrix());
            shape_indices.push(cursor);
            displays.push(StepDisplay::new(MatrixOrModel::Matrix(mat), cursor));
            cursor += MatrixAsAxis::<Matrix>::LENGTH;
        }
        for shape in shape {
            shape_indices.push(cursor);
            displays.push(StepDisplay::new(MatrixOrModel::Model(shape), cursor));
            cursor += shape.step_length();
        }

        let shape_indices = IndexSliceDisplay(shape_indices);
        f.write_fmt(format_args!(
            "#{shape_link_idx} = SHAPE_DEFINITION_REPRESENTATION(#{property_idx}, #{representation_idx});
#{property_idx} = PRODUCT_DEFINITION_SHAPE('', '', #{definition_idx});
#{definition_idx} = PRODUCT_DEFINITION('design', '', #{formation_idx}, #{design_context_idx});
#{formation_idx} = PRODUCT_DEFINITION_FORMATION('', '', #{product_idx});
#{product_idx} = PRODUCT('{id}', '{name}', '{description}', (#{mechanical_context_idx}));
#{design_context_idx} = DESIGN_CONTEXT('', #{GLOBAL_APPLICATION_CONTEXT_INDEX}, 'design');
#{mechanical_context_idx} = MECHANICAL_CONTEXT('', #{GLOBAL_APPLICATION_CONTEXT_INDEX}, 'mechanical');
#{representation_idx} = SHAPE_REPRESENTATION('', {shape_indices}, #{COMMON_REPRESENTATION_CONTEXT_INDEX});\n"
        ))?;

        for display in &displays {
            Display::fmt(display, f)?;
        }
        Ok(())
    }
}

impl<Model, Models, Matrix> StepLength
    for Node<'_, NodeEntity<Models, PartAttributes>, EdgeEntity<Matrix, PartAttributes>>
where
    Model: StepLength,
    for<'b> &'b Models: IntoIterator<Item = &'b Model>,
    Matrix: Copy,
    MatrixAsAxis<Matrix>: ConstStepLength,
{
    fn step_length(&self) -> usize {
        8 + MatrixAsAxis::<Matrix>::LENGTH * self.edges().len()
            + (&self.entity().shape)
                .into_iter()
                .map(super::StepLength::step_length)
                .sum::<usize>()
    }
}

// Indices into the entity-number sequence emitted for a single assembly
// node, computed once per node and looked up per outgoing edge.
#[derive(Clone, Copy, Debug)]
struct NodeInEdge {
    product_definition_idx: usize,
    shape_representation_idx: usize,
}

impl NodeInEdge {
    const fn new(node_idx: usize) -> Self {
        Self {
            product_definition_idx: node_idx + 2,
            shape_representation_idx: node_idx + 7,
        }
    }
}

// Edge-emit helper: produces the five entities for a single assembly edge
// (context-dependent shape rep, the relationship variant, identity-defined
// transformation, product-definition shape, next-assembly-usage occurrence).
#[derive(Clone, Copy, Debug)]
struct EdgeDisplay<'a> {
    matrix_idx: usize,
    attrs: &'a PartAttributes,
    endpoint_nodes: (NodeInEdge, NodeInEdge),
}

impl StepFormat for EdgeDisplay<'_> {
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result {
        let cdsr_idx = idx;
        let rr_idx = cdsr_idx + 1;
        let idt_idx = rr_idx + 1;
        let mat_idx = self.matrix_idx;
        let property_idx = idt_idx + 1;
        let nauo_idx = property_idx + 1;

        let (
            NodeInEdge {
                product_definition_idx: parent_definition_idx,
                shape_representation_idx: parent_representation_idx,
            },
            NodeInEdge {
                product_definition_idx: child_definition_idx,
                shape_representation_idx: child_representation_idx,
            },
        ) = self.endpoint_nodes;

        let PartAttributes {
            name,
            id,
            description,
            // An edge never carries one (it is a usage occurrence, not a
            // product), and the emitter would have nothing to do with it if it
            // did. Same reasoning as the node impl above.
            shape_representation: _,
            source_entity: _,
        } = &self.attrs;

        f.write_fmt(format_args!(
            "#{cdsr_idx} = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{rr_idx}, #{property_idx});
#{rr_idx} = (
    REPRESENTATION_RELATIONSHIP('', '', #{child_representation_idx}, #{parent_representation_idx})
    REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{idt_idx})
    SHAPE_REPRESENTATION_RELATIONSHIP()
);
#{idt_idx} = ITEM_DEFINED_TRANSFORMATION('', '', #{GLOBAL_IDENTITY_MATRIX}, #{mat_idx});
#{property_idx} = PRODUCT_DEFINITION_SHAPE('', '', #{nauo_idx});
#{nauo_idx} = NEXT_ASSEMBLY_USAGE_OCCURRENCE('{id}', '{name}', '{description}', #{parent_definition_idx}, #{child_definition_idx}, $);\n"
        ))
    }
}

impl ConstStepLength for EdgeDisplay<'_> {
    const LENGTH: usize = 5;
}

impl StepLength for EdgeDisplay<'_> {
    #[inline]
    fn step_length(&self) -> usize { Self::LENGTH }
}

/// Complete STEP product representation derived from an [`Assembly`].
///
/// Construct with [`StepDesign::new`] from an explicit `Assembly`, or with
/// [`StepDesign::from_model`] from a single shape (creates a single-node
/// assembly). The default application context string is
/// `"generated shape data"`; override with [`StepDesign::with_application_context`].
///
/// `Display`-ing a [`StepDesign`] writes the body of the STEP `DATA;`
/// section -- entity references resolved -- without the surrounding
/// `ISO-10303-21;`/`HEADER;`/`ENDSEC;` boilerplate, which is provided by
/// [`CompleteStepDisplay`].
#[derive(Clone, Debug)]
pub struct StepDesign<Model, Models, Matrix = Matrix4> {
    assembly: Assembly<Models, PartAttributes, Matrix, PartAttributes>,
    application_context: String,
    measurement_context: StepMeasurementContext,
    _model_ty: std::marker::PhantomData<Model>,
}

impl<Model, Models, Matrix> StepDesign<Model, Models, Matrix> {
    /// Builds a `StepDesign` from an explicit assembly.
    #[inline]
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn new(assembly: Assembly<Models, PartAttributes, Matrix, PartAttributes>) -> Self {
        Self {
            assembly,
            application_context: "generated shape data".to_string(),
            measurement_context: StepMeasurementContext::default(),
            _model_ty: std::marker::PhantomData,
        }
    }

    /// Builds a `StepDesign` with a caller-provided application-context string.
    #[inline]
    #[must_use = "The constructed `StepDesign` with a caller-provided application-context string is returned rather than stored."]
    pub fn with_application_context(
        assembly: Assembly<Models, PartAttributes, Matrix, PartAttributes>,
        application_context: String,
    ) -> Self {
        Self {
            assembly,
            application_context,
            measurement_context: StepMeasurementContext::default(),
            _model_ty: std::marker::PhantomData,
        }
    }

    /// Overrides the length unit and distance accuracy written into the
    /// representation-context preamble. The default preserves millimetre
    /// lengths and a `1.0E-6` `distance_accuracy_value`.
    #[inline]
    #[must_use = "The returned writer carries the requested source measurement context; it must be retained."]
    pub const fn with_measurement_context(mut self, context: StepMeasurementContext) -> Self {
        self.measurement_context = context;
        self
    }

    /// Returns the length unit and distance accuracy written into the preamble.
    #[inline]
    #[must_use = "Ignoring this result discards the length unit and distance accuracy written into the preamble."]
    pub const fn measurement_context(&self) -> StepMeasurementContext { self.measurement_context }
}

impl<Model> StepDesign<Model, Option<Model>, Matrix4> {
    /// Wraps a single model in a one-node assembly.
    pub fn from_model(model: Model) -> Self {
        let mut assembly = Assembly::new();
        assembly.create_node(NodeEntity {
            shape: Some(model),
            attrs: PartAttributes::default(),
        });
        Self::new(assembly)
    }
}

impl<Model, Models, Matrix> Display for StepDesign<Model, Models, Matrix>
where
    Model: StepFormat + StepLength,
    for<'a> &'a Models: IntoIterator<Item = &'a Model>,
    Matrix: Copy + monstertruck_modeling::base::One,
    MatrixAsAxis<Matrix>: StepFormat + ConstStepLength,
{
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        use std::collections::HashMap;
        let representation_context_display = StepDisplay::new(
            MonstertruckRepresentationContext(self.measurement_context),
            COMMON_REPRESENTATION_CONTEXT_INDEX,
        );
        let application_context = &self.application_context;
        let identity_display =
            StepDisplay::new(MatrixAsAxis(Matrix::one()), GLOBAL_IDENTITY_MATRIX);
        f.write_fmt(format_args!(
            "#{GLOBAL_APPLICATION_CONTEXT_INDEX} = APPLICATION_CONTEXT('{application_context}');
{representation_context_display}{identity_display}",
        ))?;

        let mut idx = GLOBAL_IDENTITY_MATRIX + MatrixAsAxis::<Matrix>::LENGTH;
        let mut node_map = HashMap::new();
        let mut matrix_map = HashMap::new();
        for node in self.assembly.all_nodes() {
            node_map.insert(node.index(), NodeInEdge::new(idx));

            let mut cursor = idx + 8;
            for (edge_idx, _) in node.edges().enumerate() {
                matrix_map.insert((node.index(), edge_idx), cursor);
                cursor += MatrixAsAxis::<Matrix>::LENGTH;
            }

            StepFormat::fmt(&node, idx, f)?;
            idx += node.step_length();
        }

        for node in self.assembly.all_nodes() {
            for (i, edge) in node.edges().enumerate() {
                let (node_idx0, node_idx1) = edge.nodes();
                let Some(&parent_node) = node_map.get(&node_idx0) else {
                    return Err(std::fmt::Error);
                };
                let Some(&child_node) = node_map.get(&node_idx1) else {
                    return Err(std::fmt::Error);
                };
                let endpoint_nodes = (parent_node, child_node);

                let matrix_key = (node.index(), i);
                let Some(&matrix_idx) = matrix_map.get(&matrix_key) else {
                    return Err(std::fmt::Error);
                };

                let edge_display = EdgeDisplay {
                    endpoint_nodes,
                    matrix_idx,
                    attrs: edge.attributes(),
                };
                StepFormat::fmt(&edge_display, idx, f)?;
                idx += EdgeDisplay::LENGTH;
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests;
