//! Core types and traits for linear algebra, curves, surfaces, and tolerances.
//!
//! # Examples
//!
//! ```
//! use monstertruck_core::{math::*, tolerance::Tolerance, bounding_box::BoundingBox};
//!
//! let a = Point3::new(1.0, 2.0, 3.0);
//! let b = Point3::new(1.0 + 1e-7, 2.0, 3.0);
//! assert!(a.near(&b)); // within KERNEL_EPSILON (1e-6)
//!
//! let bb: BoundingBox<Point3> = vec![
//!     Point3::new(0.0, 0.0, 0.0),
//!     Point3::new(1.0, 2.0, 3.0),
//! ].into_iter().collect();
//! assert_eq!(bb.diagonal(), Vector3::new(1.0, 2.0, 3.0));
//! ```

#![cfg_attr(not(debug_assertions), deny(warnings))]
#![deny(clippy::all, rust_2018_idioms)]

/// Shared analytic carrier and affine facet models.
pub mod analytic_support;
/// Defines bounding box
pub mod bounding_box;
/// Deterministic content hashing for BRep cache invalidation.
pub mod content_hash;
/// Utilities for performing calculations related to differentiation
pub mod derivatives;
/// Differential geometry and rational control-point operations
pub mod differential;
/// Shared dense and sparse disjoint sets.
pub mod disjoint_set;
/// Utility
pub mod entry_map;
/// Generic point/vector/matrix aliases parameterized over scalar type.
pub mod generic_math;
/// Redefines vectors, matrices or points with scalar = f64.
pub mod math;
pub use content_hash::{ContentHasher, DeterministicContentHash};
/// Deterministic hash functions
pub mod hash;
/// Id structure with `Copy`, `Hash` and `Eq` using raw pointers
pub mod id;
pub use id::{StableId, StableIdAllocator, StableIdExhausted};
/// User-facing geometry accuracy contracts.
pub mod geometry_policy;
/// Outward-rounded interval arithmetic for numerical certificates.
pub mod interval;
pub mod newton;
/// Small dense numerical problems implemented by nalgebra.
pub mod numerical;
/// Signed polyhedral surface integrals.
pub mod polyhedral_volume;
/// Scalar trait hierarchy for scalar-generic kernel infrastructure.
pub mod scalar;
/// Setting Tolerance
pub mod tolerance;

pub use crate::math::*;
