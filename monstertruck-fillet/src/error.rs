use thiserror::Error;

/// Errors that can occur during fillet operations.
#[derive(Debug, Error)]
pub enum FilletError {
    /// Variable radius on closed wires requires `f(0.0) ~= f(1.0)`.
    #[error("Variable radius on closed wire requires f(0.0) ~= f(1.0).")]
    VariableRadiusUnsupported,
    /// Asymmetric chamfer setbacks currently require a single selected edge.
    #[error("Asymmetric chamfer setbacks are only supported for single-edge fillets.")]
    AsymmetricChamferWireUnsupported,
    /// An asymmetric chamfer setback is non-finite or non-positive.
    #[error("Asymmetric chamfer setbacks must be finite and positive.")]
    InvalidAsymmetricChamferSetback,
    /// The wire is not continuous.
    #[error("Wire must be continuous.")]
    DiscontinuousWire,
    /// Could not find a shared face for the wire's front edge.
    #[error("Shared face not found.")]
    SharedFaceNotFound,
    /// Could not find adjacent faces for all edges in the wire.
    #[error("Adjacent faces not found.")]
    AdjacentFacesNotFound,
    /// Failed to compute fillet surfaces along the wire.
    #[error("Fillet surface computation failed.")]
    FilletSurfaceComputationFailed,
    /// A geometry computation failed.
    #[error("Geometry failed: {context}.")]
    GeometryFailed {
        /// Description of which step failed.
        context: &'static str,
    },
    /// The edge is shared by a non-manifold number of faces.
    #[error("Non-manifold edge: shared by {0} faces.")]
    NonManifoldEdge(usize),
    /// The same topological edge was requested more than once.
    #[error("Duplicate topological edge in fillet selection.")]
    DuplicateSelectedEdge,
    /// A selected edge has no unambiguous set of non-overlapping manifold
    /// successors after earlier topology edits in the same request.
    #[error("Selected edge has no unambiguous non-overlapping manifold successors.")]
    UnresolvableSelectedEdge,
    /// The requested edge was not found in the shell.
    #[error("Edge not found in shell.")]
    EdgeNotFound,
    /// Both the native analytic transaction and the general solver refused
    /// the request. Retain the distinct geometric causes for diagnostics.
    #[error("Native round construction: {native}; general solver: {general}")]
    RoundConstruction {
        /// Native analytic refusal.
        native: &'static str,
        /// General solver refusal.
        #[source]
        general: Box<Self>,
    },
    /// The shell contains geometry that cannot be converted for filleting.
    #[error("Unsupported geometry: {context}.")]
    UnsupportedGeometry {
        /// Description of which conversion failed.
        context: &'static str,
    },
    /// A radius is non-finite, zero, or negative.
    #[error("Fillet radii must be finite and strictly positive.")]
    InvalidRadius,
    /// The edge is too short for the requested fillet radius.
    #[error("Edge too short for fillet radius.")]
    DegenerateEdge,
    /// Per-edge radius count does not match the number of edges.
    #[error("Per-edge radius count ({given}) does not match edge count ({expected}).")]
    PerEdgeRadiusMismatch {
        /// Number of radii provided.
        given: usize,
        /// Number of edges requested.
        expected: usize,
    },
}
