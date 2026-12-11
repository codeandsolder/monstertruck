// The classic (0.3.2) boolean pipeline: the self-contained default backend.
// Compiled only when the marching SSI backend is enabled (the published
// default). Under `--no-default-features` it is absent and the boolean entry
// points in `integrate` return `ShapeOpsError::NoBackend`.
#[cfg(feature = "marching-ssi")]
mod classic;
mod integrate;
// Marching-SSI polyline chaining support consumed by the classic backend.
#[cfg(feature = "marching-ssi")]
mod polyline_construction;
pub use integrate::{
    IntersectionOrientationFailure, IntersectionOrientationWitness, IntersectionProjectionFailure,
    MaterialSideProbe, PlanarContactOp, PlaneCut, RegionClassificationFailure, ShapeOpsCurve,
    ShapeOpsError, ShapeOpsSurface, ShellOrientationHints, SurfaceIntersectionFailure, and,
    and_with_orientation_hints, clip_half_space_z, difference, or, plane_cut, symmetric_difference,
    try_planar_contact_many, try_planar_contact_union, try_planar_profile_boolean,
};
pub use monstertruck_traits::SnapCurveEndpoints;
