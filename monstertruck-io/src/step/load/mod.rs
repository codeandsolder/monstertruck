#![expect(
    missing_docs,
    reason = "STEP schema re-exports preserve upstream entity names without duplicating generated documentation"
)]
#![expect(
    unused_qualifications,
    reason = "STEP schema paths intentionally retain explicit qualification to mirror source entities"
)]

/// re-export [`step_p21`](https://docs.rs/step-p21/latest/step_p21/)
pub use step_p21;

use monstertruck_assembly::assy::{Assembly, EdgeEntity, NodeEntity};
use serde::Deserialize;
use std::collections::HashMap;
use std::result::Result;
use step_p21::{
    ast::{DataSection, EntityInstance, Name, Parameter, Record, SubSuperRecord},
    tables::{EntityTable, IntoOwned, PlaceHolder},
};

pub mod convert;
mod document;
mod model_space;
pub mod source;
pub mod units;
pub use model_space::StepModelSpace;
mod rational_complex;
pub use document::{
    IndexedCadSection, ParsedStepSource, ResolvedStepDocument, StepCoordinateSpace,
};
/// Stable kernel identity assigned while importing STEP topology.
pub mod provenance;
/// Typed accounting for what a load kept and what it lost.
pub mod report;
/// Geometry parsed from STEP that can be handled by monstertruck.
pub mod step_geometry;
/// STEP type definitions: structs, enums, and their From/TryFrom impls.
mod step_types;

pub use provenance::{
    StepEntityProvenance, StepFaceProvenance, StepFaceSource, StepSolidImport,
    StepTopologyProvenance,
};
pub use report::{
    CategoryCount, EntityLoadReport, LossCategory, LossReason, LossTally, ShellLoadReport,
};
use step_geometry::StepConvertingError;

/// Public error type returned by STEP loading entry points.
///
/// Wraps both [`step_p21`] parser failures and the boxed [`StepConvertingError`]
/// produced internally by per-entity `TryFrom` impls. `LoadError` is [`Sized`]
/// and implements [`std::error::Error`] + `Send` + `Sync` + `'static`, so it
/// composes with `?` from any caller whose result type already accepts a
/// standard error -- including `anyhow::Result`.
#[derive(Debug, thiserror::Error)]
pub enum LoadError {
    /// The input could not be parsed as a STEP exchange structure.
    #[error("STEP parser error: {0}")]
    Parse(#[from] step_p21::error::Error),
    /// A per-entity conversion from STEP types into `monstertruck` types failed.
    #[error("STEP conversion error: {0}")]
    Conversion(String),
    /// Kernel-local stable identity could not be allocated for imported topology.
    #[error("stable ID allocation failed while importing STEP topology: {0}")]
    StableId(#[from] monstertruck_topology::StableIdExhausted),
    /// The load SUCCEEDED but lost part of the input.
    ///
    /// Never produced by the ordinary load path -- a lossy load still returns
    /// `Ok`, because every in-gate fixture is lossy today and making loss fatal
    /// would refuse files the kernel handles correctly. This variant exists so
    /// that a caller who WANTS strictness gets it in one line, via
    /// [`ShellLoadReport::require_lossless`] or
    /// [`EntityLoadReport::require_empty`].
    #[error("STEP load lost part of the input: {0}")]
    PartialLoss(String),
}

impl From<StepConvertingError> for LoadError {
    fn from(value: StepConvertingError) -> Self { Self::Conversion(value.to_string()) }
}

impl From<&str> for LoadError {
    fn from(value: &str) -> Self { Self::Conversion(value.to_owned()) }
}

impl From<String> for LoadError {
    fn from(value: String) -> Self { Self::Conversion(value) }
}

use step_geometry::{
    AffinePoint, Curve3D, IntersectionCurve, Invertible, KERNEL_EPSILON, Matrix3, Matrix4,
    MetricSpace, ParametricSurface3D, Point2, Point3, PolylineCurve, SearchNearestParameter,
    SearchParameter, Surface,
};
pub use step_types::*;

// The generated STEP holders are Eq exactly when their constituent fields are
// Eq. Keep the non-floating-point contracts explicit: the Holder derive cannot
// inspect a sibling `#[derive(Eq)]` attribute.
impl Eq for RepresentationHolder {}
impl Eq for ProductContextHolder {}
impl Eq for ProductHolder {}
impl Eq for ProductDefinitionFormationHolder {}
impl Eq for ProductDefinitionContextHolder {}
impl Eq for ProductDefinitionHolder {}
impl Eq for ShapeRepresentationHolder {}
impl Eq for ShapeRepresentationRelationshipHolder {}
impl Eq for NextAssemblyUsageOccurrenceHolder {}

/// the exchange structure corresponds to a graph in STEP file
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Table {
    // representation
    pub representation: HashMap<u64, RepresentationHolder>,
    pub representation_item: HashMap<u64, RepresentationItemHolder>,
    pub representation_context: HashMap<u64, RepresentationContextHolder>,

    // primitives
    pub cartesian_point: HashMap<u64, CartesianPointHolder>,
    pub direction: HashMap<u64, DirectionHolder>,
    pub vector: HashMap<u64, VectorHolder>,
    pub placement: HashMap<u64, PlacementHolder>,
    pub axis1_placement: HashMap<u64, Axis1PlacementHolder>,
    pub axis2_placement_2d: HashMap<u64, Axis2Placement2dHolder>,
    pub axis2_placement_3d: HashMap<u64, Axis2Placement3dHolder>,

    // curve
    pub line: HashMap<u64, LineHolder>,
    pub polyline: HashMap<u64, PolylineHolder>,
    pub b_spline_curve_with_knots: HashMap<u64, BsplineCurveWithKnotsHolder>,
    pub bezier_curve: HashMap<u64, BezierCurveHolder>,
    pub quasi_uniform_curve: HashMap<u64, QuasiUniformCurveHolder>,
    pub uniform_curve: HashMap<u64, UniformCurveHolder>,
    pub rational_b_spline_curve: HashMap<u64, RationalBsplineCurveHolder>,
    pub circle: HashMap<u64, CircleHolder>,
    pub ellipse: HashMap<u64, EllipseHolder>,
    pub hyperbola: HashMap<u64, HyperbolaHolder>,
    pub parabola: HashMap<u64, ParabolaHolder>,
    pub pcurve: HashMap<u64, PcurveHolder>,
    pub surface_curve: HashMap<u64, SurfaceCurveHolder>,

    // surface
    pub plane: HashMap<u64, PlaneHolder>,
    pub spherical_surface: HashMap<u64, SphericalSurfaceHolder>,
    pub cylindrical_surface: HashMap<u64, CylindricalSurfaceHolder>,
    pub toroidal_surface: HashMap<u64, ToroidalSurfaceHolder>,
    pub degenerate_toroidal_surface: HashMap<u64, DegenerateToroidalSurfaceHolder>,
    pub conical_surface: HashMap<u64, ConicalSurfaceHolder>,
    pub b_spline_surface_with_knots: HashMap<u64, BsplineSurfaceWithKnotsHolder>,
    pub uniform_surface: HashMap<u64, UniformSurfaceHolder>,
    pub quasi_uniform_surface: HashMap<u64, QuasiUniformSurfaceHolder>,
    pub bezier_surface: HashMap<u64, BezierSurfaceHolder>,
    pub rational_b_spline_surface: HashMap<u64, RationalBsplineSurfaceHolder>,
    pub surface_of_linear_extrusion: HashMap<u64, SurfaceOfLinearExtrusionHolder>,
    pub surface_of_revolution: HashMap<u64, SurfaceOfRevolutionHolder>,

    // topology
    pub vertex_point: HashMap<u64, VertexPointHolder>,
    pub edge_curve: HashMap<u64, EdgeCurveHolder>,
    pub oriented_edge: HashMap<u64, OrientedEdgeHolder>,
    pub edge_loop: HashMap<u64, EdgeLoopHolder>,
    pub vertex_loop: HashMap<u64, VertexLoopHolder>,
    pub face_bound: HashMap<u64, FaceBoundHolder>,
    pub face_surface: HashMap<u64, FaceSurfaceHolder>,
    pub oriented_face: HashMap<u64, OrientedFaceHolder>,
    pub shell: HashMap<u64, ShellHolder>,
    pub oriented_shell: HashMap<u64, OrientedShellHolder>,
    pub shell_based_surface_model: HashMap<u64, ShellBasedSurfaceModelHolder>,
    pub manifold_solid_brep: HashMap<u64, ManifoldSolidBrepHolder>,

    // assembly
    pub application_context: HashMap<u64, ApplicationContextHolder>,
    pub product_context: HashMap<u64, ProductContextHolder>,
    pub product: HashMap<u64, ProductHolder>,
    pub product_definition_formation: HashMap<u64, ProductDefinitionFormationHolder>,
    pub product_definition_context: HashMap<u64, ProductDefinitionContextHolder>,
    pub product_definition: HashMap<u64, ProductDefinitionHolder>,
    pub product_definition_shape: HashMap<u64, ProductDefinitionShapeHolder>,
    pub shape_definition_representation: HashMap<u64, ShapeDefinitionRepresentationHolder>,
    pub shape_representation: HashMap<u64, ShapeRepresentationHolder>,
    pub context_dependent_shape_representation:
        HashMap<u64, ContextDependentShapeRepresentationHolder>,
    pub shape_representation_relationship: HashMap<u64, ShapeRepresentationRelationshipHolder>,
    pub shape_representation_relationship_with_transformation:
        HashMap<u64, ShapeRepresentationRelationshipWithTransformationHolder>,
    pub next_assembly_usage_occurrence: HashMap<u64, NextAssemblyUsageOccurrenceHolder>,
    pub item_defined_transformation: HashMap<u64, ItemDefinedTransformationHolder>,

    // geometric sets
    pub geometric_curve_set: HashMap<u64, GeometricCurveSetHolder>,

    // others
    pub definitional_representation: HashMap<u64, DefinitionalRepresentationHolder>,

    // opaque
    pub opaque: HashMap<u64, OpaqueEntityHolder>,

    /// What the table-building pass SWALLOWED: records it refused and then
    /// dropped, tallied per entity type.
    ///
    /// The whole point of this field is that `from_step_bytes` returning `Ok` is
    /// no longer a claim that the file was fully understood. It used to be one --
    /// on both Scania corpus files the pass dropped 4,562 records, i.e. their
    /// entire assembly graph, printed one line per record on stderr, and returned
    /// `Ok`. Read [`EntityLoadReport`] for what the two swallow mechanisms are and
    /// why records with no arm at all are NOT counted here (they are in
    /// [`Self::opaque`], with their names).
    pub entity_report: EntityLoadReport,
}

#[derive(Clone, Copy)]
enum OrientedKind {
    Edge,
    Face,
    OpenShell,
    ClosedShell,
}

fn insert_decoded<'de, T: Deserialize<'de>>(
    table: &mut HashMap<u64, T>,
    id: u64,
    source: impl serde::Deserializer<'de, Error = step_p21::error::Error>,
) -> step_p21::error::Result<()> {
    table.insert(id, T::deserialize(source)?);
    Ok(())
}

impl Table {
    /// Record an entity instance the pass is about to swallow, then drop it.
    ///
    /// Called by [`FromIterator`] on the `Err` arm of [`Self::push_instance`],
    /// which is where the swallow physically happens: `push_instance` itself
    /// returns a typed error and swallows nothing. A caller driving
    /// `push_instance` by hand should call this on `Err` to get the same tally.
    pub fn record_refused_instance(
        &mut self,
        instance: &EntityInstance,
        error: &step_p21::error::Error,
    ) {
        let (id, name) = match instance {
            EntityInstance::Simple { id, record } => (*id, record.name.clone()),
            EntityInstance::Complex {
                id,
                subsuper: SubSuperRecord(records),
            } => (
                *id,
                records
                    .iter()
                    .map(|record| record.name.as_str())
                    .collect::<Vec<_>>()
                    .join("+"),
            ),
        };
        self.entity_report
            .note_refused(&name, id, error.to_string());
    }

    /// Record an entity that hit an arity-guarded arm whose guard did not match.
    ///
    /// These arms are written `if let Parameter::List(p) = .. && p.len() == N`
    /// with no `else`, so before this the record vanished with neither an error
    /// nor a [`Self::opaque`] entry -- invisible even to the census that went
    /// looking for losses.
    fn note_unexpected_shape(
        &mut self,
        entity_type: &str,
        id: u64,
        expected: &str,
        parameter: &Parameter,
    ) {
        let got = match parameter {
            Parameter::List(params) => format!("a list of {}", params.len()),
            _ => "a non-list parameter".to_owned(),
        };
        self.entity_report.note_shape_unexpected(
            entity_type,
            id,
            format!("expected {expected}, got {got}"),
        );
    }

    // Route a simple entity once. Ordinary holders use one common insertion
    // path; entities with CAD-specific projections keep named handlers.
    fn push_simple_instance(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        record: &Record,
    ) -> step_p21::error::Result<()> {
        match record.name.as_str() {
            "CARTESIAN_POINT" => insert_decoded(&mut self.cartesian_point, id, record),
            "DIRECTION" => insert_decoded(&mut self.direction, id, record),
            "VECTOR" => insert_decoded(&mut self.vector, id, record),
            "PLACEMENT" => insert_decoded(&mut self.placement, id, record),
            "AXIS1_PLACEMENT" => insert_decoded(&mut self.axis1_placement, id, &record.parameter),
            "AXIS2_PLACEMENT_2D" => {
                insert_decoded(&mut self.axis2_placement_2d, id, &record.parameter)
            }
            "AXIS2_PLACEMENT_3D" => {
                insert_decoded(&mut self.axis2_placement_3d, id, &record.parameter)
            }
            "LINE" => insert_decoded(&mut self.line, id, &record.parameter),
            "POLYLINE" => insert_decoded(&mut self.polyline, id, record),
            "B_SPLINE_CURVE_WITH_KNOTS" => {
                insert_decoded(&mut self.b_spline_curve_with_knots, id, &record.parameter)
            }
            "BEZIER_CURVE" => insert_decoded(&mut self.bezier_curve, id, record),
            "QUASI_UNIFORM_CURVE" => insert_decoded(&mut self.quasi_uniform_curve, id, record),
            "UNIFORM_CURVE" => insert_decoded(&mut self.uniform_curve, id, record),
            "CIRCLE" => insert_decoded(&mut self.circle, id, record),
            "ELLIPSE" => insert_decoded(&mut self.ellipse, id, record),
            "HYPERBOLA" => insert_decoded(&mut self.hyperbola, id, record),
            "PARABOLA" => insert_decoded(&mut self.parabola, id, record),
            "PCURVE" => insert_decoded(&mut self.pcurve, id, record),
            "PLANE" => insert_decoded(&mut self.plane, id, record),
            "SPHERICAL_SURFACE" => insert_decoded(&mut self.spherical_surface, id, record),
            "CYLINDRICAL_SURFACE" => insert_decoded(&mut self.cylindrical_surface, id, record),
            "TOROIDAL_SURFACE" => insert_decoded(&mut self.toroidal_surface, id, record),
            // A distinct five-attribute toroid; not interchangeable with TOROIDAL_SURFACE.
            "DEGENERATE_TOROIDAL_SURFACE" => {
                insert_decoded(&mut self.degenerate_toroidal_surface, id, record)
            }
            "CONICAL_SURFACE" => insert_decoded(&mut self.conical_surface, id, record),
            "B_SPLINE_SURFACE_WITH_KNOTS" => {
                insert_decoded(&mut self.b_spline_surface_with_knots, id, &record.parameter)
            }
            "UNIFORM_SURFACE" => insert_decoded(&mut self.uniform_surface, id, record),
            "QUASI_UNIFORM_SURFACE" => insert_decoded(&mut self.quasi_uniform_surface, id, record),
            "BEZIER_SURFACE" => insert_decoded(&mut self.bezier_surface, id, record),
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                insert_decoded(&mut self.surface_of_linear_extrusion, id, record)
            }
            "SURFACE_OF_REVOLUTION" => insert_decoded(&mut self.surface_of_revolution, id, record),
            _ => self.push_topology_or_product_instance(id, instance, record),
        }
    }

    fn push_topology_or_product_instance(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        record: &Record,
    ) -> step_p21::error::Result<()> {
        match record.name.as_str() {
            "VERTEX_POINT" => insert_decoded(&mut self.vertex_point, id, record),
            "EDGE_CURVE" => insert_decoded(&mut self.edge_curve, id, record),
            "EDGE_LOOP" => insert_decoded(&mut self.edge_loop, id, record),
            // Retain point boundaries for later geometry/loss accounting.
            "VERTEX_LOOP" => insert_decoded(&mut self.vertex_loop, id, record),
            "FACE_BOUND" => insert_decoded(&mut self.face_bound, id, record),
            "FACE_OUTER_BOUND" => insert_decoded(&mut self.face_bound, id, &record.parameter),
            "FACE_SURFACE" => insert_decoded(&mut self.face_surface, id, record),
            "ADVANCED_FACE" => insert_decoded(&mut self.face_surface, id, &record.parameter),
            "OPEN_SHELL" | "CLOSED_SHELL" => insert_decoded(&mut self.shell, id, &record.parameter),
            "SHELL_BASED_SURFACE_MODEL" => {
                insert_decoded(&mut self.shell_based_surface_model, id, &record.parameter)
            }
            "BREP_WITH_VOIDS" => {
                insert_decoded(&mut self.manifold_solid_brep, id, &record.parameter)
            }
            "GEOMETRIC_CURVE_SET" => {
                insert_decoded(&mut self.geometric_curve_set, id, &record.parameter)
            }
            "APPLICATION_CONTEXT" => {
                insert_decoded(&mut self.application_context, id, &record.parameter)
            }
            "PRODUCT_CONTEXT" => insert_decoded(&mut self.product_context, id, &record.parameter),
            "PRODUCT" => insert_decoded(&mut self.product, id, &record.parameter),
            "PRODUCT_DEFINITION_FORMATION" => insert_decoded(
                &mut self.product_definition_formation,
                id,
                &record.parameter,
            ),
            "PRODUCT_DEFINITION_CONTEXT" => {
                insert_decoded(&mut self.product_definition_context, id, &record.parameter)
            }
            "PRODUCT_DEFINITION" => {
                insert_decoded(&mut self.product_definition, id, &record.parameter)
            }
            "PRODUCT_DEFINITION_SHAPE" => {
                insert_decoded(&mut self.product_definition_shape, id, &record.parameter)
            }
            "SHAPE_DEFINITION_REPRESENTATION" => insert_decoded(
                &mut self.shape_definition_representation,
                id,
                &record.parameter,
            ),
            "SHAPE_REPRESENTATION"
            | "ADVANCED_BREP_SHAPE_REPRESENTATION"
            | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" => {
                insert_decoded(&mut self.shape_representation, id, &record.parameter)
            }
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => insert_decoded(
                &mut self.context_dependent_shape_representation,
                id,
                &record.parameter,
            ),
            "SHAPE_REPRESENTATION_RELATIONSHIP" => insert_decoded(
                &mut self.shape_representation_relationship,
                id,
                &record.parameter,
            ),
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => insert_decoded(
                &mut self.next_assembly_usage_occurrence,
                id,
                &record.parameter,
            ),
            "ITEM_DEFINED_TRANSFORMATION" => {
                insert_decoded(&mut self.item_defined_transformation, id, &record.parameter)
            }
            "ORIENTED_EDGE" => self.push_oriented(id, instance, record, OrientedKind::Edge),
            "ORIENTED_FACE" => self.push_oriented(id, instance, record, OrientedKind::Face),
            "ORIENTED_OPEN_SHELL" => {
                self.push_oriented(id, instance, record, OrientedKind::OpenShell)
            }
            "ORIENTED_CLOSED_SHELL" => {
                self.push_oriented(id, instance, record, OrientedKind::ClosedShell)
            }
            "MANIFOLD_SOLID_BREP" => self.push_manifold_solid(id, instance, record),
            "DEFINITIONAL_REPRESENTATION" => {
                self.push_definitional_representation(id, instance, record)
            }
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE" => {
                self.push_product_formation_with_source(id, instance, record)
            }
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                self.push_surface_curve(id, record)
            }
            _ => {
                self.opaque.insert(
                    id,
                    OpaqueEntityHolder {
                        entity_type: record.name.clone(),
                    },
                );
                Ok(())
            }
        }
    }

    fn push_surface_curve(&mut self, id: u64, record: &Record) -> step_p21::error::Result<()> {
        let kind = match record.name.as_str() {
            "SURFACE_CURVE" => step_types::SurfaceCurveEntityKind::Surface,
            "SEAM_CURVE" => step_types::SurfaceCurveEntityKind::Seam,
            _ => step_types::SurfaceCurveEntityKind::Intersection,
        };
        let curve: SurfaceCurveParams = Deserialize::deserialize(&record.parameter)?;
        self.surface_curve.insert(id, curve.into_holder(kind));
        Ok(())
    }

    fn push_oriented(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        record: &Record,
        kind: OrientedKind,
    ) -> step_p21::error::Result<()> {
        use step_schema_cad::{
            CAD_WIRE,
            ap214e3::automotive_design::attributes::{
                oriented_closed_shell, oriented_edge, oriented_face, oriented_open_shell,
                representation_item,
            },
        };
        let (element, orientation, expected) = match kind {
            OrientedKind::Edge => (
                oriented_edge::EDGE_ELEMENT,
                oriented_edge::ORIENTATION,
                "a list of 5",
            ),
            OrientedKind::Face => (
                oriented_face::FACE_ELEMENT,
                oriented_face::ORIENTATION,
                "a list of 4",
            ),
            OrientedKind::OpenShell => (
                oriented_open_shell::OPEN_SHELL_ELEMENT,
                oriented_open_shell::ORIENTATION,
                "a list of 4",
            ),
            OrientedKind::ClosedShell => (
                oriented_closed_shell::CLOSED_SHELL_ELEMENT,
                oriented_closed_shell::ORIENTATION,
                "a list of 4",
            ),
        };
        let (Some(label), Some(element), Some(orientation)) = (
            CAD_WIRE.attribute(instance, representation_item::NAME),
            CAD_WIRE.attribute(instance, element),
            CAD_WIRE.attribute(instance, orientation),
        ) else {
            self.note_unexpected_shape(&record.name, id, expected, &record.parameter);
            return Ok(());
        };
        let label = Deserialize::deserialize(label)?;
        let orientation = Deserialize::deserialize(orientation)?;
        match kind {
            OrientedKind::Edge => {
                self.oriented_edge.insert(
                    id,
                    OrientedEdgeHolder {
                        label,
                        edge_element: Deserialize::deserialize(element)?,
                        orientation,
                    },
                );
            }
            OrientedKind::Face => {
                self.oriented_face.insert(
                    id,
                    OrientedFaceHolder {
                        label,
                        face_element: Deserialize::deserialize(element)?,
                        orientation,
                    },
                );
            }
            OrientedKind::OpenShell | OrientedKind::ClosedShell => {
                self.oriented_shell.insert(
                    id,
                    OrientedShellHolder {
                        label,
                        shell_element: Deserialize::deserialize(element)?,
                        orientation,
                    },
                );
            }
        }
        Ok(())
    }

    fn push_manifold_solid(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        record: &Record,
    ) -> step_p21::error::Result<()> {
        use step_schema_cad::{
            CAD_WIRE,
            ap214e3::automotive_design::attributes::{manifold_solid_brep, representation_item},
        };
        let [Some(label), Some(outer)] = [representation_item::NAME, manifold_solid_brep::OUTER]
            .map(|slot| CAD_WIRE.attribute(instance, slot))
        else {
            self.note_unexpected_shape(
                &record.name,
                id,
                "a schema-compatible record",
                &record.parameter,
            );
            return Ok(());
        };
        self.manifold_solid_brep.insert(
            id,
            ManifoldSolidBrepHolder {
                label: Deserialize::deserialize(label)?,
                outer: Deserialize::deserialize(outer)?,
                voids: Vec::new(),
            },
        );
        Ok(())
    }

    fn push_definitional_representation(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        record: &Record,
    ) -> step_p21::error::Result<()> {
        use step_schema_cad::{CAD_WIRE, ap214e3::automotive_design::attributes::representation};
        let [Some(label), Some(items), Some(context)] = [
            representation::NAME,
            representation::ITEMS,
            representation::CONTEXT_OF_ITEMS,
        ]
        .map(|slot| CAD_WIRE.attribute(instance, slot)) else {
            self.note_unexpected_shape(
                &record.name,
                id,
                "a schema-compatible record",
                &record.parameter,
            );
            return Ok(());
        };
        self.definitional_representation.insert(
            id,
            DefinitionalRepresentationHolder {
                label: Deserialize::deserialize(label)?,
                representation_item: Deserialize::deserialize(items)?,
                context_of_items: match context {
                    Parameter::Ref(name) => PlaceHolder::Ref(name.clone()),
                    _ => PlaceHolder::Owned(OpaqueEntityHolder {
                        entity_type: match context {
                            Parameter::Typed { keyword, .. } => keyword.to_string(),
                            _ => "<inline context>".into(),
                        },
                    }),
                },
            },
        );
        Ok(())
    }

    fn push_product_formation_with_source(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        record: &Record,
    ) -> step_p21::error::Result<()> {
        use step_schema_cad::{
            CAD_WIRE,
            ap214e3::automotive_design::attributes::product_definition_formation as formation,
        };
        let [Some(identifier), Some(description), Some(product)] =
            [formation::ID, formation::DESCRIPTION, formation::OF_PRODUCT]
                .map(|slot| CAD_WIRE.attribute(instance, slot))
        else {
            self.note_unexpected_shape(
                &record.name,
                id,
                "a schema-compatible record",
                &record.parameter,
            );
            return Ok(());
        };
        self.product_definition_formation.insert(
            id,
            ProductDefinitionFormationHolder {
                id: Deserialize::deserialize(identifier)?,
                description: Deserialize::deserialize(description)?,
                of_product: Deserialize::deserialize(product)?,
            },
        );
        Ok(())
    }

    fn records_named(records: &[Record], expected: &[&str]) -> bool {
        records.len() == expected.len()
            && records
                .iter()
                .zip(expected)
                .all(|(record, expected)| record.name == *expected)
    }

    fn push_complex_relationship(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        records: &[Record],
    ) -> step_p21::error::Result<bool> {
        use step_schema_cad::{
            CAD_WIRE,
            ap214e3::automotive_design::attributes::{
                representation_relationship as rr,
                representation_relationship_with_transformation as transform,
            },
        };
        if !Self::records_named(
            records,
            &[
                "REPRESENTATION_RELATIONSHIP",
                "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
                "SHAPE_REPRESENTATION_RELATIONSHIP",
            ],
        ) {
            return Ok(false);
        }
        let malformed = || {
            step_p21::error::Error::DeserializeFailed(
                "invalid representation relationship component layout".to_owned(),
            )
        };
        CAD_WIRE
            .component(instance, "SHAPE_REPRESENTATION_RELATIONSHIP")
            .ok_or_else(malformed)?;
        let attribute = |slot| CAD_WIRE.attribute(instance, slot).ok_or_else(malformed);
        let entity = ShapeRepresentationRelationshipWithTransformationHolder {
            name: Deserialize::deserialize(attribute(rr::NAME)?)?,
            description: Deserialize::deserialize(attribute(rr::DESCRIPTION)?)?,
            rep_1: Deserialize::deserialize(attribute(rr::REP_1)?)?,
            rep_2: Deserialize::deserialize(attribute(rr::REP_2)?)?,
            transformation_operator: Deserialize::deserialize(attribute(
                transform::TRANSFORMATION_OPERATOR,
            )?)?,
        };
        self.shape_representation_relationship_with_transformation
            .insert(id, entity);
        Ok(true)
    }

    fn push_complex_instance(
        &mut self,
        id: u64,
        instance: &EntityInstance,
        records: &[Record],
    ) -> step_p21::error::Result<()> {
        let handled = match records.len() {
            7 => self.push_rational_complex(id, instance, records)?,
            3 => self.push_complex_relationship(id, instance, records)?,
            _ => false,
        };
        if !handled {
            self.opaque.insert(
                id,
                OpaqueEntityHolder {
                    entity_type: records
                        .iter()
                        .map(|record| record.name.as_str())
                        .collect::<Vec<_>>()
                        .join("+"),
                },
            );
        }
        Ok(())
    }

    /// Adds one parsed STEP entity to this table.
    ///
    /// # Errors
    ///
    /// Returns the underlying STEP deserialization error when a recognized
    /// entity cannot be decoded into its typed holder.
    pub fn push_instance(&mut self, instance: &EntityInstance) -> step_p21::error::Result<()> {
        match instance {
            EntityInstance::Simple { id, record } => {
                self.push_simple_instance(*id, instance, record)
            }
            EntityInstance::Complex {
                id,
                subsuper: SubSuperRecord(records),
            } => self.push_complex_instance(*id, instance, records),
        }
    }

    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_data_section(data_section: &DataSection) -> Self {
        Self::from_iter(&data_section.entities)
    }
    /// Parses a STEP file source and assembles a [`Table`] of entities.
    ///
    /// Returns the parser's error verbatim when the input is not a valid
    /// STEP exchange structure.
    ///
    /// # Errors
    /// Returns an error if the STEP input cannot be parsed or converted.
    pub fn from_step(step_str: &str) -> Result<Self, LoadError> {
        Self::from_step_bytes(step_str.as_bytes())
    }

    /// Parse STEP bytes using the canonical source loader, then return the
    /// first DATA section's typed entities. For all sections use
    /// [`ParsedStepSource::resolve`] instead.
    ///
    /// # Errors
    /// Returns an error for invalid Part 21 syntax or a missing DATA section.
    pub fn from_step_bytes(bytes: &[u8]) -> Result<Self, LoadError> {
        let parsed = ParsedStepSource::parse(bytes)?;
        let first = parsed.exchange.data.first().ok_or_else(|| {
            LoadError::Conversion("STEP exchange contains no DATA section".to_owned())
        })?;
        Ok(Self::from_data_section(first))
    }
}

impl<'a> FromIterator<&'a EntityInstance> for Table {
    /// Builds the table, RECORDING every record it has to swallow.
    ///
    /// Refusals are retained in [`Table::entity_report`]; loading is library code and
    /// does not write diagnostics to stderr. Callers decide how to present the report.
    fn from_iter<I: IntoIterator<Item = &'a EntityInstance>>(iter: I) -> Self {
        let mut res = Self::default();
        iter.into_iter().for_each(|instance| {
            if let Err(e) = res.push_instance(instance) {
                res.record_refused_instance(instance, &e);
            }
        });
        res
    }
}

#[cfg(test)]
mod rational_complex_tests;
