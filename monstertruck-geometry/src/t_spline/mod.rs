//! # T-Splines
//! T-Splines are a superset of NURBS, Catmull and Clark surfaces, and B-Splines.
//! T-meshes and T-NURCCs are surfaces. It does not make sense to have a T-mesh
//! curve or T-NURCC curve, so the semantic distinction is omitted.
//!
//! # Bibliography:
//! - Sederberg, Thomas & Zheng, Jianmin & Sewell, David & Sabin, Malcolm. (1998).
//!     *Non-Uniform Recursive Subdivision Surfaces*. Proceedings of the 25th Annual
//!     Conference on Computer Graphics and Interactive Techniques, SIGGRAPH 1998.
//!     10.1145/280814.280942.
//!
//! - Sederberg, Thomas & Zheng, Jianmin & Bakenov, Almaz & Nasri, Ahmad. (2003).
//!     *T-splines and T-NURCCs*. ACM Transactions on Graphics (TOG). 22. 477-484.
//!     10.1145/882262.882295.

use crate::{Debug, prelude::*};
use monstertruck_core::cgmath64::control_point::ControlPoint;
use parking_lot::RwLock;
use std::sync::Arc;

/// The compound type which defines a connection within a tmesh.
///
/// The first element of the tuple is the (optional) point the connection interfaces to.
/// The second element of the tuple is the knot weight of the connection.
pub type TmeshConnection<P> = (Option<Arc<RwLock<TmeshControlPoint<P>>>>, f64);

#[derive(Clone, Copy, PartialEq, Eq, Debug)]

/// Describes the type of connections a Tmesh may have, and thus the expected structure of the
/// layout of the corresponding `TmeshConnection` type.
pub enum TmeshConnectionType {
    /// The connection is a standard connection with a control point and a weight associated with it.
    /// The connection must have a `some(TmeshControlPoint)` and the weight is not arbitrary.
    Point,
    /// The connection is an edge connection with no associated control point, but an associated weight.
    /// The connection must have a `none` control point and the weight is not arbitrary.
    Edge,
    /// The connection is void, there is no associated control point or weight.
    /// The connection must have a `none` control point and the weight is arbitrary.
    Tjunction,
}
/// # T-mesh control point
///
/// Described in \[Sederberg et al. 2003\].
#[derive(Debug)]
pub struct TmeshControlPoint<P> {
    point: P, // The control point location in Cartesian space

    // The four possible connections to other control points and their weights.
    // They are, from index 0-3, the top, right, bottom, and left connections, respectively.
    // A connection may still have a weight even if it does not connect to another control point;
    // For details, see Figure 8 of [Sederberg et al. 2003].
    connections: [Option<TmeshConnection<P>>; 4],

    // The "absolute" knot coordinates of the control point in the context of the mesh.
    // (horizontal, vertical), RIGHT and UP are the directions in which a delta corresponds
    // to a positive increase in knot coordinates
    knot_coordinates: (f64, f64),
}

/// # T-mesh
///
/// Described in \[Sederberg et al. 2003\].
/// A T-mesh is the structure behind a T-spline. Each point may have up to four
/// possible connections with other adjacent points in the mesh. Each connection has
/// a knot interval, which may be any number greater than or equal to 0.
#[derive(Debug)]
pub struct Tmesh<P> {
    control_points: Vec<Arc<RwLock<TmeshControlPoint<P>>>>,

    knot_vectors: RwLock<Option<Vec<(KnotVector, KnotVector)>>>,
}

/// # `TmeshDirection`
///
/// A C-style enum designed to enforce T-mesh control point directionality.
#[derive(Clone, PartialEq, Eq, Debug, Copy)]
pub enum TmeshDirection {
    /// The `+v` parametric direction
    Up = 0,
    /// The `+u` parametric direction
    Right = 1,
    /// The `-v` parametric direction
    Down = 2,
    /// The `-u` parametric direction
    Left = 3,
}

mod t_mesh;
mod t_mesh_control_point;
mod t_mesh_direction;
mod t_nurcc;

pub use t_nurcc::{Tnurcc, TnurccFaceSpec};
