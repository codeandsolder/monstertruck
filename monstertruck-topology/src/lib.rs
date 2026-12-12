//! Topological data structures: vertices, edges, wires, faces, shells, and solids.
//!
//! ## Examples
//! The following sample code is a description of a topological tetrahedron as a solid model
//! by this package.
//! ```
//! // Load topological structures with empty geometries.
//! monstertruck_topology::prelude!((), (), ());
//!
//! // Create vertices. A tetrahedron has four vertices.
//! let v = Vertex::from_points(&[(); 4]);
//!
//! // Create edges. Vertex is implemented the Copy trait.
//! let edge = [
//!     Edge::new_unchecked(&v[0], &v[1], ()),
//!     Edge::new_unchecked(&v[0], &v[2], ()),
//!     Edge::new_unchecked(&v[0], &v[3], ()),
//!     Edge::new_unchecked(&v[1], &v[2], ()),
//!     Edge::new_unchecked(&v[1], &v[3], ()),
//!     Edge::new_unchecked(&v[2], &v[3], ()),
//! ];
//!
//! // Create boundaries of faces as the wire.
//! // Edge is implemented the Copy trait.
//! let wire = vec![
//!     wire![&edge[0], &edge[3], &edge[1].inverse()],
//!     wire![&edge[1], &edge[5], &edge[2].inverse()],
//!     wire![&edge[2], &edge[4].inverse(), &edge[0].inverse()],
//!     wire![&edge[3], &edge[5], &edge[4].inverse()],
//! ];
//!
//! // Create faces by the boundary wires.
//! // The boundary of face must be simple and closed.
//! let mut face: Vec<Face> = wire.into_iter().map(|wire| Face::new_unchecked(vec![wire], ())).collect();
//! face[3].invert();
//!
//! // Create shell of faces. Shell can be created by `Vec<Face>``.
//! let shell: Shell = face.into();
//!
//! // Create a tetrahedron solid by the boundary shell.
//! // The boundaries of a solid must be closed and oriented.
//! let solid = Solid::new_unchecked(vec![shell]);
//! ```
//! ## Elements and containers
//! Main structures in `monstertruck_topology` consist 4 topological elements and 2 topological containers.
//! ### Topological elements
//! The following structures are topological elements.
//!
//! * [`Vertex`](./struct.Vertex.html)
//! * [`Edge`](./struct.Edge.html)
//! * [`Face`](./struct.Face.html)
//! * [`Solid`](./struct.Solid.html)
//!
//! Except `Solid`, each topological element has a unique `id` for each instance.
//! In higher-level packages, by mapping this `id` to geometric information, you can draw a solid shape.
//! ### Topological containers
//! The following structures are topological container.
//!
//! * [`Wire`](./struct.Wire.html)
//! * [`Shell`](./struct.Shell.html)
//!
//! The entities of `Wire` and `Shell` are `std::collections::VecDeque<Edge>` and `std::vec::Vec<Face>`,
//! respectively, and many methods inherited by `Deref` and `DerefMut`.
//! These containers are used for creating higher-dimensional topological elements and checked the
//! regularity (e.g. connectivity, closedness, and so on) before creating these elements.
//! ## Features
//! * `nightly` -- Use features available only in a `nightly` toolchain.
//! * `rclite` -- Use of `rclite::Arc` instead of `std::syn::Arc`. The latter
//!   uses more memory and is potentially slower than the former. On by default.

#![cfg_attr(not(debug_assertions), deny(warnings))]
#![deny(clippy::all, rust_2018_idioms)]

pub use monstertruck_core::{StableId, StableIdAllocator, StableIdExhausted};
use monstertruck_core::{
    id::Id,
    tolerance::{KERNEL_EPSILON, Tolerance},
};
use monstertruck_traits::{
    BoundedCurve, Concat, CurveParameter, Cut, ExactParameterBoundary2D, IncludeCurve, Invertible,
    ParameterTransform, ParametricCurve, ParametricSurface, SearchParameter,
};
use parking_lot::Mutex;
use std::collections::VecDeque;
use std::fmt::{Debug, Formatter};
use std::hash::{Hash, Hasher};

#[cfg(feature = "rclite")]
use rclite::Arc;
#[cfg(not(feature = "rclite"))]
use std::sync::Arc;

const SEARCH_PARAMETER_TRIALS: usize = 100;

/// Vertex, the minimum topological unit.
///
/// The constructor `Vertex::new()` creates a different vertex each time.
/// These vertices are uniquely identified by their `id`.
/// ```
/// use monstertruck_topology::Vertex;
/// let v0 = Vertex::new(()); // one vertex
/// let v1 = Vertex::new(()); // another vertex
/// assert_ne!(v0, v1); // two vertices are different
/// ```
#[derive(Debug)]
pub struct Vertex<P> {
    point: Arc<Mutex<P>>,
    stable_id: StableId,
}

/// Edge, which consists two vertices.
///
/// The constructors `Edge::new()` and `Edge::new_unchecked()`
/// create a different edge each time, even if the end vertices are the same one.
/// An edge is uniquely identified by their `id`.
/// ```
/// use monstertruck_topology::*;
/// let v = Vertex::from_points(&[(), ()]);
/// let edge0 = Edge::new_unchecked(&v[0], &v[1], ());
/// let edge1 = Edge::new_unchecked(&v[0], &v[1], ());
/// assert_ne!(edge0.id(), edge1.id());
/// ```
#[derive(Debug)]
pub struct Edge<P, C> {
    vertices: (Vertex<P>, Vertex<P>),
    orientation: bool,
    curve: Arc<Mutex<C>>,
    stable_id: StableId,
}

/// Wire, a path or cycle which consists some edges.
///
/// The entity of this struct is `VecDeque<Edge>` and almost methods are inherited from
/// `VecDeque<Edge>` by `Deref` and `DerefMut` traits.
#[derive(Debug)]
pub struct Wire<P, C> {
    edge_list: VecDeque<Edge<P, C>>,
}

/// Face, attached to a simple and closed wire.
///
/// The constructors `Face::new()` and `Face::new_unchecked()`
/// create a different faces each time, even if the boundary wires are the same one.
/// A face is uniquely identified by their `id`.
/// ```
/// use monstertruck_topology::*;
/// let v = Vertex::from_points(&[(), ()]);
/// let edge0 = Edge::new_unchecked(&v[0], &v[1], ());
/// let edge1 = Edge::new_unchecked(&v[1], &v[0], ());
/// let wire = wire![&edge0, &edge1];
/// let face0 = Face::new_unchecked(vec![wire.clone()], ());
/// let face1 = Face::new_unchecked(vec![wire], ());
/// assert_ne!(face0.id(), face1.id());
/// ```
#[derive(Debug)]
pub struct Face<P, C, S> {
    boundaries: Vec<Wire<P, C>>,
    orientation: bool,
    surface: Arc<Mutex<S>>,
    stable_id: StableId,
}

/// Shell, a connected compounded faces.
///
/// The entity of this struct is `Vec<Face>` and almost methods are inherited from
/// `Vec<Face>` by `Deref` and `DerefMut` traits.
#[derive(Debug)]
pub struct Shell<P, C, S> {
    face_list: Vec<Face<P, C, S>>,
}

/// Solid, attached to a closed shells.
#[derive(Clone, Debug)]
pub struct Solid<P, C, S> {
    boundaries: Vec<Shell<P, C, S>>,
    id_allocator: StableIdAllocator,
    attributes: SolidAttributes,
}

/// Borrowed access to the absolute geometry of a topological element.
///
/// The geometry lock is held for the duration of the callback. Do not
/// recursively access the same element's geometry within the callback.
pub trait GeometryAccess {
    /// Geometry carried by this element.
    type Geometry;

    /// Evaluates a callback without copying the underlying geometry.
    fn with_geometry<R>(&self, f: impl FnOnce(&Self::Geometry) -> R) -> R;

    /// Borrows both absolute geometries in argument order, without copying.
    ///
    /// Aliases share a single lock; distinct owners lock in address order.
    /// The callback must not reenter geometry access on either owner.
    fn with_geometry_pair<R>(
        &self,
        other: &Self,
        f: impl FnOnce(&Self::Geometry, &Self::Geometry) -> R,
    ) -> R;

    /// Consumes the element, moving its absolute geometry when uniquely owned.
    ///
    /// Shared geometry is copied without changing any surviving element.
    #[must_use = "consuming the topological element yields its geometry"]
    fn into_geometry(self) -> Self::Geometry
    where Self::Geometry: Clone;
}

fn borrow_geometry_pair<T, R>(
    lhs: &Arc<Mutex<T>>,
    rhs: &Arc<Mutex<T>>,
    f: impl FnOnce(&T, &T) -> R,
) -> R {
    let (a, b) = (Arc::as_ptr(lhs), Arc::as_ptr(rhs));
    if std::ptr::eq(a, b) {
        let geometry = lhs.lock();
        f(&geometry, &geometry)
    } else if a.addr() < b.addr() {
        let lhs = lhs.lock();
        let rhs = rhs.lock();
        f(&lhs, &rhs)
    } else {
        let rhs = rhs.lock();
        let lhs = lhs.lock();
        f(&lhs, &rhs)
    }
}

fn take_geometry<T: Clone>(geometry: Arc<Mutex<T>>) -> T {
    match Arc::try_unwrap(geometry) {
        Ok(mutex) => mutex.into_inner(),
        Err(shared) => shared.lock().clone(),
    }
}

impl<P> GeometryAccess for Vertex<P> {
    type Geometry = P;

    #[inline]
    fn with_geometry<R>(&self, f: impl FnOnce(&P) -> R) -> R { f(&self.point.lock()) }

    #[inline]
    fn with_geometry_pair<R>(&self, other: &Self, f: impl FnOnce(&P, &P) -> R) -> R {
        borrow_geometry_pair(&self.point, &other.point, f)
    }

    #[inline]
    fn into_geometry(self) -> P
    where P: Clone {
        take_geometry(self.point)
    }
}

impl<P, C> GeometryAccess for Edge<P, C> {
    type Geometry = C;

    #[inline]
    fn with_geometry<R>(&self, f: impl FnOnce(&C) -> R) -> R { f(&self.curve.lock()) }

    #[inline]
    fn with_geometry_pair<R>(&self, other: &Self, f: impl FnOnce(&C, &C) -> R) -> R {
        borrow_geometry_pair(&self.curve, &other.curve, f)
    }

    #[inline]
    fn into_geometry(self) -> C
    where C: Clone {
        take_geometry(self.curve)
    }
}

impl<P, C, S> GeometryAccess for Face<P, C, S> {
    type Geometry = S;

    #[inline]
    fn with_geometry<R>(&self, f: impl FnOnce(&S) -> R) -> R { f(&self.surface.lock()) }

    #[inline]
    fn with_geometry_pair<R>(&self, other: &Self, f: impl FnOnce(&S, &S) -> R) -> R {
        borrow_geometry_pair(&self.surface, &other.surface, f)
    }

    #[inline]
    fn into_geometry(self) -> S
    where S: Clone {
        take_geometry(self.surface)
    }
}

/// `Result` with crate's errors.
pub type Result<T> = std::result::Result<T, errors::Error>;

/// The id of vertex. `Copy` trait is implemented.
/// # Details
/// Since this struct is implemented `Copy` trait,
/// it is useful to use as a key of hashmaps.
/// ```
/// use monstertruck_topology::*;
/// use std::collections::HashMap;
///
/// let v = Vertex::new(0);
/// let v_id = v.id();
///
/// let mut entity_map = HashMap::new();
/// let mut id_map = HashMap::new();
///
/// entity_map.insert(v.clone(), 0); // v must be cloned for sign up the hashmap.
/// id_map.insert(v_id, 0); // v_id is implemented Copy trait!
/// ```
/// The id does not changed even if the value of point changes.
/// ```
/// use monstertruck_topology::*;
/// let v = Vertex::new(0);
///
/// let entity = v.point();
/// let v_id: VertexId<usize> = v.id();
///
/// // Change the point!
/// v.set_point(1);
///
/// assert_ne!(entity, v.point());
/// assert_eq!(v_id, v.id());
/// ```
pub type VertexId<P> = Id<Mutex<P>>;

/// The id that does not depend on the direction of the edge.
/// # Examples
/// ```
/// use monstertruck_topology::*;
/// let v = Vertex::from_points(&[(), ()]);
/// let edge0 = Edge::new_unchecked(&v[0], &v[1], ());
/// let edge1 = edge0.inverse();
/// assert_ne!(edge0, edge1);
/// assert_eq!(edge0.id(), edge1.id());
/// ```
pub type EdgeId<C> = Id<Mutex<C>>;

/// The id that does not depend on the direction of the face.
/// # Examples
/// ```
/// use monstertruck_topology::*;
/// let v = Vertex::from_points(&[(); 3]);
/// let wire = Wire::from(vec![
///     Edge::new_unchecked(&v[0], &v[1], ()),
///     Edge::new_unchecked(&v[1], &v[2], ()),
///     Edge::new_unchecked(&v[2], &v[0], ()),
/// ]);
/// let face0 = Face::new_unchecked(vec![wire.clone()], ());
/// let face1 = face0.inverse();
/// let face2 = Face::new_unchecked(vec![wire], ());
/// assert_ne!(face0, face1);
/// assert_ne!(face0, face2);
/// assert_eq!(face0.id(), face1.id());
/// assert_ne!(face0.id(), face2.id());
/// ```
pub type FaceId<S> = Id<Mutex<S>>;

/// configuration for vertex display format.
#[derive(Clone, Copy, Debug)]
pub enum VertexDisplayFormat {
    /// Display all data like `Vertex { id: 0x123456789ab, entity: [0.0, 1.0] }`.
    Full,
    /// Display id like `Vertex(0x123456789ab)`.
    IdTuple,
    /// Display entity point like `Vertex([0.0, 1.0])`.
    PointTuple,
    /// Display only entity point like `[0.0, 1.0]`.
    AsPoint,
}

/// Configuration for edge display format.
#[derive(Clone, Copy, Debug)]
pub enum EdgeDisplayFormat {
    /// Display all data like `Edge { id: 0x123456789ab, vertices: (0, 1), entity: BsplineCurve {..} }`.
    Full {
        /// vertex display format
        vertex_format: VertexDisplayFormat,
    },
    /// Display vertices tuple and id like `Edge { id: 0x123456789ab, vertices: (0, 1) }`.
    VerticesTupleAndID {
        /// vertex display format
        vertex_format: VertexDisplayFormat,
    },
    /// Display end vertices tuple and entity curve like `Edge { vertices: (1, 0), entity: BsplineCurve {..} }`.
    VerticesTupleAndCurve {
        /// vertex display format
        vertex_format: VertexDisplayFormat,
    },
    /// Display only end vertices like `Edge(0, 1)`.
    VerticesTupleStruct {
        /// vertex display format
        vertex_format: VertexDisplayFormat,
    },
    /// Display only end vertices like `(0, 1)`.
    VerticesTuple {
        /// vertex display format
        vertex_format: VertexDisplayFormat,
    },
    /// Display only entity curve like `BsplineCurve {..}`.
    AsCurve,
}

/// Configuration for wire display format.
#[derive(Clone, Copy, Debug)]
pub enum WireDisplayFormat {
    /// Display tuple struct of edge list like `Wire([Edge {..}, Edge {..}, ..])`.
    EdgesListTuple {
        /// edge display format
        edge_format: EdgeDisplayFormat,
    },
    /// Display as edge list like `[Edge {..}, Edge {..}, ..]`.
    EdgesList {
        /// edge display format
        edge_format: EdgeDisplayFormat,
    },
    /// Display as vertex list like `[Vertex {..}, Vertex {..}, ..]`.
    VerticesList {
        /// vertex display format
        vertex_format: VertexDisplayFormat,
    },
}

/// Configuration for face display format
#[derive(Clone, Copy, Debug)]
pub enum FaceDisplayFormat {
    /// Display all data like `Face { id: 0x123456789ab, boundaries: [Wire(..), Wire(..)], entity: BsplineSurface {..} }`.
    Full {
        /// display format for boundary wire
        wire_format: WireDisplayFormat,
    },
    /// Display boundary and id like `Face { id: 0x123456789ab, boundaries: [Wire(..), Wire(..)] }`.
    BoundariesAndID {
        /// display format for boundary wire
        wire_format: WireDisplayFormat,
    },
    /// Display boundary and entity surface like `Face { boundaries: [Wire(..), Wire(..)], entity: BsplineSurface {..} }`.
    BoundariesAndSurface {
        /// display format for boundary wire
        wire_format: WireDisplayFormat,
    },
    /// Display boundary loops list tuple like `Face([Wire(..), Wire(..)])`.
    LoopsListTuple {
        /// display format for boundary wire
        wire_format: WireDisplayFormat,
    },
    /// Display boundary loops list like `[Wire(..), Wire(..)]`.
    LoopsList {
        /// display format for boundary wire
        wire_format: WireDisplayFormat,
    },
    /// Display as surface like `BsplineSurface {..}`.
    AsSurface,
}

/// Configuration for shell display format
#[derive(Clone, Copy, Debug)]
pub enum ShellDisplayFormat {
    /// Display as faces list tuple struct like `Shell([Face {..}, Face {..}, ..])`.
    FacesListTuple {
        /// face display format
        face_format: FaceDisplayFormat,
    },
    /// Display as faces list like `[Face {..}, Face {..}, ..]`.
    FacesList {
        /// face display format
        face_format: FaceDisplayFormat,
    },
}

/// Configuration for solid display format
#[derive(Clone, Copy, Debug)]
pub enum SolidDisplayFormat {
    /// Display solid struct like `Solid { boundaries: [Shell(..), Shell(..), ..] }`.
    Struct {
        /// shell display format
        shell_format: ShellDisplayFormat,
    },
    /// Display as boundary shell list tuple struct like `Solid([Shell(..), Shell(..), ..])`.
    ShellsListTuple {
        /// shell display format
        shell_format: ShellDisplayFormat,
    },
    /// Display as boundary shell list like `[Shell(..), Shell(..), ..]`.
    ShellsList {
        /// shell display format
        shell_format: ShellDisplayFormat,
    },
}

/// Per-element attribute storage for topology elements.
pub mod attributes;
pub use attributes::{AttributeValue, ElementAttributes, SolidAttributes};

pub mod compress;
/// StableId-addressed transactional surgery for compressed exact-trim topology.
pub mod compressed_surgery;
/// Repair and canonicalization passes for malformed or intermediate topology.
pub mod repair;
pub use compress::SolidHashOptions;
mod edge;
/// classifies the errors that can occur in this crate.
pub mod errors;
/// Defines the boundary iterator.
pub mod face;
/// classifies shell conditions and defines the face iterators.
pub mod shell;
mod solid;
/// Runtime topology with face-local trim storage.
pub mod trimmed;
mod vertex;
/// define the edge iterators and the vertex iterator.
pub mod wire;

/// Display structs for debug or display topological elements
pub mod format {
    use crate::{Debug, Formatter, Mutex};

    /// struct for debug formatting
    #[derive(Clone, Copy)]
    pub struct DebugDisplay<'a, T, Format> {
        pub(super) entity: &'a T,
        pub(super) format: Format,
    }

    #[derive(Clone)]
    pub(super) struct MutexFmt<'a, T>(pub &'a Mutex<T>);

    impl<T: Debug> Debug for MutexFmt<'_, T> {
        fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
            f.write_fmt(format_args!("{:?}", self.0.lock()))
        }
    }
}
use format::{DebugDisplay, MutexFmt};

/// This module is an example of code generated by the macro [`prelude`].
///
/// This module is generated by the following code.
/// ```
/// mod prelude_macro {
///     // empty geometries
///     struct Point;
///     struct Curve;
///     struct Surface;
///
///     // import topological structures with empty geometries
///     monstertruck_topology::prelude!(Point, Curve, Surface, pub);
/// }
/// ```
pub mod imported;

/// Creates a Vec containing the arguments.
///
/// # Example
/// ```
/// use monstertruck_topology::*;
/// let v: Vec<Vertex<()>> = Vertex::from_points([(); 3]);
/// let wire: Wire<(), ()> = wire![
///     Edge::new_unchecked(&v[0], &v[1], ()),
///     Edge::new_unchecked(&v[1], &v[2], ()),
///     Edge::new_unchecked(&v[2], &v[0], ()),
/// ];
/// ```
#[macro_export]
macro_rules! wire { ($($t:expr),* $(,)?) => { $crate::Wire::from_iter([$($t),*]) }; }

/// Creates a Vec containing the arguments.
///
/// # Example
/// ```
/// use monstertruck_topology::*;
/// let v: Vec<Vertex<()>> = Vertex::from_points([(); 4]);
/// let wire0: Wire<(), ()> = wire![
///     Edge::new_unchecked(&v[0], &v[1], ()),
///     Edge::new_unchecked(&v[1], &v[2], ()),
///     Edge::new_unchecked(&v[2], &v[0], ()),
/// ];
/// let wire1: Wire<(), ()> = wire![
///     wire0[0].inverse(),
///     Edge::new_unchecked(&v[0], &v[3], ()),
///     Edge::new_unchecked(&v[3], &v[1], ()),
/// ];
/// let shell = shell![
///     Face::new_unchecked(vec![wire0], ()),
///     Face::new_unchecked(vec![wire1], ()),
/// ];
/// ```
#[macro_export]
macro_rules! shell { ($($t:expr),* $(,)?) => { $crate::Shell::from_iter([$($t),*]) }; }

#[cfg(test)]
mod geometry_ownership_tests {
    use super::*;

    #[test]
    fn geometry_pair_borrows_original_buffers_and_preserves_argument_order() {
        let vertices = Vertex::from_points(&[(), ()]);
        let a = Edge::new_unchecked(&vertices[0], &vertices[1], vec![1u8, 2]);
        let b = Edge::new_unchecked(&vertices[0], &vertices[1], vec![3u8, 4]);
        let alias = a.inverse();
        let (a_storage, b_storage) = (
            a.with_geometry(|v| v.as_ptr()),
            b.with_geometry(|v| v.as_ptr()),
        );
        a.with_geometry_pair(&alias, |lhs, rhs| {
            assert_eq!(lhs.as_ptr(), a_storage);
            assert!(std::ptr::eq(lhs, rhs));
        });
        a.with_geometry_pair(&b, |lhs, rhs| {
            assert_eq!(lhs.as_ptr(), a_storage);
            assert_eq!(rhs.as_ptr(), b_storage);
        });
        b.with_geometry_pair(&a, |lhs, rhs| {
            assert_eq!(lhs.as_ptr(), b_storage);
            assert_eq!(rhs.as_ptr(), a_storage);
        });
    }

    #[test]
    fn consuming_unique_geometry_reuses_allocation_and_shared_geometry_is_independent() -> Result<()>
    {
        let geometry = vec![1u8, 2, 3];
        let allocation = geometry.as_ptr();
        let face = Face::<(), (), _>::new(Vec::new(), geometry)?;
        let owned = face.into_geometry();
        assert_eq!(owned, [1, 2, 3]);
        assert_eq!(owned.as_ptr(), allocation);

        let face = Face::<(), (), _>::new(Vec::new(), owned)?;
        let shared = face.clone();
        let mut extracted = face.into_geometry();
        extracted[0] = 9;
        shared.with_geometry(|geometry| assert_eq!(geometry, &[1, 2, 3]));
        assert_eq!(extracted, [9, 2, 3]);
        Ok(())
    }
}
