//! Boolean operations for solids. Fillets live in `monstertruck-fillet` and shape
//! healing in `monstertruck-healing`; both are post-CSG and kernel-independent.
//!
//! # Examples
//!
//! ```
//! use monstertruck_modeling::*;
//! use monstertruck_solid::{GeometryPolicy, or};
//!
//! // Two unit cubes overlapping in a 0.5 cube at one corner.
//! let v = builder::vertex(Point3::origin());
//! let cube_a: Solid = builder::extrude(
//!     &builder::extrude(&builder::extrude(&v, Vector3::unit_x()), Vector3::unit_y()),
//!     Vector3::unit_z(),
//! );
//! let cube_b = builder::translated(&cube_a, Vector3::new(0.5, 0.5, 0.5));
//!
//! // Boolean entry points are Result-shaped: `Ok(Solid)`, or a typed
//! // `ShapeOpsError` -- never a silent `None`.
//! // `monstertruck_modeling::*` brings its own 1-generic `Result` alias into
//! // scope, so leave the binding unannotated rather than shadowing it.
//! let union = or(&cube_a, &cube_b, GeometryPolicy::standard(0.05));
//! assert!(union.is_ok());
//! ```

#![cfg_attr(not(debug_assertions), deny(warnings))]
#![deny(clippy::all, rust_2018_idioms)]
// Under `--no-default-features` no boolean backend is compiled: the classic
// marcher (`marching-ssi`, the published default) is off and the boolean entry
// points return `ShapeOpsError::NoBackend`. Their generic helpers then go
// unused, so allow dead code in exactly that no-backend configuration.
#![cfg_attr(
    not(feature = "marching-ssi"),
    expect(
        dead_code,
        reason = "classic SSI helpers are retained when the marching implementation is disabled"
    )
)]

pub use monstertruck_core::geometry_policy::{GeometryPolicy, GeometryPolicyError};

mod transversal;
pub use transversal::{
    IntersectionOrientationFailure, IntersectionOrientationWitness, IntersectionProjectionFailure,
    MaterialSideProbe, PlanarContactOp, PlaneCut, RegionClassificationFailure, ShapeOpsCurve,
    ShapeOpsError, ShapeOpsSurface, ShellOrientationHints, SnapCurveEndpoints,
    SurfaceIntersectionFailure, and, and_with_orientation_hints, clip_half_space_z, difference, or,
    plane_cut, symmetric_difference, try_planar_contact_many, try_planar_contact_union,
    try_planar_profile_boolean,
};
mod alternative;
