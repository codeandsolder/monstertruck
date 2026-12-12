use crate::{
    Result,
    errors::Error,
    geom_impls::{self, ArcConnector, ExtrudeConnector, LineConnector, RevoluteConnector},
    topo_impls::connect_raw_wires,
    topo_traits::{ClosedSweep, Connector, Mapped, MultiSweep, Sweep},
};
use monstertruck_core::tolerance::KERNEL_EPSILON;
use monstertruck_geometry::prelude::*;
use monstertruck_geometry::rational_screw::RationalScrewMotion;

mod rational_screw;
mod screw_stock;
use monstertruck_topology::wire;
pub use rational_screw::rational_screw_sweep;
pub use screw_stock::{
    ScrewStockError, ScrewStockPartition, rational_screw_stock_boolean,
    rational_screw_stock_cut_host, rational_screw_stock_partition,
};
const PI: f64 = std::f64::consts::PI;

/// Sweep angle for revolve operations.
#[derive(Debug, Clone, Copy)]
pub enum SweepAngle {
    /// Partial revolution by the given angle.
    Partial(f64),
    /// Full 360° closed revolution.
    Closed,
}

/// One exact rigid-motion segment in a composite face sweep.
///
/// Translation segments create extrusion surfaces. Rotation segments create
/// revolution surfaces, so line/arc paths remain analytic instead of being
/// approximated by a polyline or a sampled skin.
#[derive(Debug, Clone, Copy)]
pub enum CompositeSweepSegment {
    /// Translate the current section by `vector`.
    Translation(Vector3),
    /// Sweep with a finite, piecewise rational-quadratic screw motion.
    Screw(RationalScrewMotion),
    /// Rotate the current section around an axis by a partial angle.
    Rotation {
        /// A point on the rotation axis.
        origin: Point3,
        /// Rotation axis. The vector is normalized internally.
        axis: Vector3,
        /// Signed rotation angle. Must be finite, non-zero, and no larger than one full turn.
        angle: f64,
        /// Number of topological subdivisions for the revolution. Must be non-zero.
        division: usize,
    },
}

type Vertex = monstertruck_topology::Vertex<Point3>;
type Edge<C> = monstertruck_topology::Edge<Point3, C>;
type Wire<C> = monstertruck_topology::Wire<Point3, C>;
type Face<C, S> = monstertruck_topology::Face<Point3, C, S>;
type Shell<C, S> = monstertruck_topology::Shell<Point3, C, S>;

/// Creates and returns a vertex by a three dimensional point.
/// # Examples
/// ```
/// use monstertruck_modeling::*;
///
/// // put a vertex
/// let vertex = builder::vertex(Point3::new(1.0, 2.0, 3.0));
/// # assert_eq!(vertex.point(), Point3::new(1.0, 2.0, 3.0));
/// ```
#[inline]
pub fn vertex<P: Into<Point3>>(p: P) -> Vertex { Vertex::new(p.into()) }

/// Creates and returns vertices by three dimensional points.
/// # Examples
/// ```
/// use monstertruck_modeling::*;
///
/// // put vertices of a unit cube
/// let vertices = builder::vertices([
///     Point3::new(0.0, 0.0, 0.0),
///     Point3::new(1.0, 0.0, 0.0),
///     Point3::new(0.0, 1.0, 0.0),
///     Point3::new(0.0, 0.0, 1.0),
///     Point3::new(0.0, 1.0, 1.0),
///     Point3::new(1.0, 0.0, 1.0),
///     Point3::new(1.0, 1.0, 0.0),
///     Point3::new(1.0, 1.0, 1.0),
/// ]);
/// # assert_eq!(vertices[3].point(), Point3::new(0.0, 0.0, 1.0));
/// ```
#[inline]
pub fn vertices<P: Into<Point3>>(points: impl IntoIterator<Item = P>) -> Vec<Vertex> {
    points.into_iter().map(|p| Vertex::new(p.into())).collect()
}

/// Returns a line from `vertex0` to `vertex1`.
/// # Examples
/// ```
/// use monstertruck_modeling::*;
///
/// // draw a line
/// let vertex0: Vertex = builder::vertex(Point3::new(1.0, 2.0, 3.0));
/// let vertex1: Vertex = builder::vertex(Point3::new(6.0, 5.0, 4.0));
/// let line: Edge = builder::line(&vertex0, &vertex1);
/// # let curve = line.oriented_curve();
/// # let pt0 = Point3::new(1.0, 2.0, 3.0);
/// # let pt1 = Point3::new(6.0, 5.0, 4.0);
/// # const N: usize = 10;
/// # for i in 0..=N {
/// #     let t = i as f64 / N as f64;
/// #     assert!(curve.evaluate(t).near2(&(pt0 + t * (pt1 - pt0))));
/// # }
/// ```
#[must_use = "retain the line edge connecting the input vertices"]
pub fn line<C>(vertex0: &Vertex, vertex1: &Vertex) -> Edge<C>
where Line<Point3>: ToSameGeometry<C> {
    let pt0 = vertex0.point();
    let pt1 = vertex1.point();
    Edge::new_unchecked(vertex0, vertex1, Line(pt0, pt1).to_same_geometry())
}

/// Additional constraint that, together with the two endpoints, determines a circular arc.
///
/// Both shapes -- through-point and start-tangent -- pick out the same kind
/// of curve (a single circular arc that travels less than a full
/// revolution from `vertex0` to `vertex1`) but supply the missing degree
/// of freedom in different ways:
///
/// - [`CircularArcConstraint::ThroughPoint`] names a third point on the arc.
///   The plane and radius follow from circumscribing the three points.
/// - [`CircularArcConstraint::StartTangent`] names the tangent direction
///   at `vertex0`. The plane is spanned by the tangent and the chord
///   `vertex1 - vertex0`; the radius is whatever value makes an arc with
///   that start tangent reach `vertex1`.
///
/// The enum implements `From<Point3>` and `From<Vector3>` so existing
/// call sites that already pass a [`Point3`] keep compiling.
#[derive(Clone, Copy, Debug, derive_more::From)]
pub enum CircularArcConstraint {
    /// A point that the arc must pass through.
    ThroughPoint(Point3),
    /// A tangent vector that the arc must have at the start point.
    StartTangent(Vector3),
}

/// Returns a circle arc from `vertex0` to `vertex1` satisfying `constraint`.
///
/// `constraint` is either a [`Point3`] the arc must pass through or a
/// [`Vector3`] the arc must have as its tangent at `vertex0`. See
/// [`CircularArcConstraint`] for the precise interpretation.
///
/// Returns an error if the supplied point/tangent constraint is degenerate
/// or cannot define a finite, non-degenerate circular arc.
///
/// # Examples
/// ```
/// use monstertruck_modeling::*;
/// # fn main() -> Result<()> {
///
/// // The upper unit semicircle, specified by a through-point.
/// let vertex0 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let vertex1 = builder::vertex(Point3::new(-1.0, 0.0, 0.0));
/// let semi_circle = builder::circle_arc(&vertex0, &vertex1, Point3::new(0.0, 1.0, 0.0))?;
/// # let curve = match semi_circle.oriented_curve() {
/// #       Curve::NurbsCurve(curve) => curve,
/// #       _ => unreachable!(),
/// # };
/// # const N: usize = 10;
/// # for i in 0..=N {
/// #       let t = curve.knot_vector()[0] + curve.knot_vector().range_length() * i as f64 / N as f64;
/// #       assert!(curve.evaluate(t).position_vector().norm().near(&1.0));
/// # }
/// # Ok(())
/// # }
/// ```
/// ```
/// use monstertruck_modeling::*;
/// # fn main() -> Result<()> {
///
/// // A quarter of the unit circle, specified by the start tangent direction.
/// let vertex0 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let vertex1 = builder::vertex(Point3::new(0.0, 1.0, 0.0));
/// let tangent = Vector3::new(0.0, 1.0, 0.0);
/// let quarter = builder::circle_arc(&vertex0, &vertex1, tangent)?;
/// # let curve = match quarter.oriented_curve() {
/// #       Curve::NurbsCurve(curve) => curve,
/// #       _ => unreachable!(),
/// # };
/// # const N: usize = 10;
/// # for i in 0..=N {
/// #       let t = curve.knot_vector()[0] + curve.knot_vector().range_length() * i as f64 / N as f64;
/// #       assert!(curve.evaluate(t).position_vector().norm().near(&1.0));
/// # }
/// # Ok(())
/// # }
/// ```
///
/// # Errors
///
/// Returns the same geometric validation errors as [`try_circle_arc`].
pub fn circle_arc<C>(
    vertex0: &Vertex,
    vertex1: &Vertex,
    constraint: impl Into<CircularArcConstraint>,
) -> Result<Edge<C>>
where
    Processor<TrimmedCurve<UnitCircle<Point3>>, Matrix4>: ToSameGeometry<C>,
{
    try_circle_arc(vertex0, vertex1, constraint)
}

/// Fallible variant of [`circle_arc`].
///
/// # Errors
///
/// Returns:
/// - [`Error::DegenerateCircularArcTangent`] if the tangent is zero or
///   near-zero.
/// - [`Error::CircularArcTangentParallelToChord`] if the tangent is
///   parallel to the chord between the endpoints.
pub fn try_circle_arc<C>(
    vertex0: &Vertex,
    vertex1: &Vertex,
    constraint: impl Into<CircularArcConstraint>,
) -> std::result::Result<Edge<C>, Error>
where
    Processor<TrimmedCurve<UnitCircle<Point3>>, Matrix4>: ToSameGeometry<C>,
{
    let pt0 = vertex0.point();
    let pt1 = vertex1.point();
    let curve = match constraint.into() {
        CircularArcConstraint::ThroughPoint(transit) => {
            geom_impls::circle_arc_by_three_points(pt0, pt1, transit)?
        }
        CircularArcConstraint::StartTangent(tangent) => {
            geom_impls::try_circle_arc_by_start_tangent(pt0, pt1, tangent)?
        }
    };
    Ok(Edge::new_unchecked(
        vertex0,
        vertex1,
        curve.to_same_geometry(),
    ))
}

/// Returns a Bezier curve from `vertex0` to `vertex1` with inter control points `inter_points`.
/// # Examples
/// ```
/// use monstertruck_modeling::*;
///
/// // draw a Bezier curve
/// let vertex0 = builder::vertex(Point3::origin());
/// let vertex1 = builder::vertex(Point3::new(3.0, 0.0, 0.0));
/// let inter_points = vec![Point3::new(1.0, 1.0, 0.0), Point3::new(2.0, -1.0, 0.0)];
/// let bezier: Edge = builder::bezier(&vertex0, &vertex1, inter_points);
/// # let curve = bezier.oriented_curve();
/// # const N: usize = 10;
/// # for i in 0..=N {
/// #       let t = i as f64 / N as f64;
/// #       let pt = Point3::new(t * 3.0, 6.0 * t * t * t - 9.0 * t * t + 3.0 * t, 0.0);
/// #       assert!(curve.evaluate(t).near(&pt));
/// # }
/// ```
#[must_use = "retain the Bezier edge interpolating the requested control points"]
pub fn bezier<C>(vertex0: &Vertex, vertex1: &Vertex, mut inter_points: Vec<Point3>) -> Edge<C>
where BsplineCurve<Point3>: ToSameGeometry<C> {
    let pt0 = vertex0.point();
    let pt1 = vertex1.point();
    let mut control_points = vec![pt0];
    control_points.append(&mut inter_points);
    control_points.push(pt1);
    let knot_vec = KnotVector::bezier_knot(control_points.len() - 1);
    let curve = BsplineCurve::new_unchecked(knot_vec, control_points);
    Edge::new_unchecked(vertex0, vertex1, curve.to_same_geometry())
}

/// Returns a homotopic face from `edge0` to `edge1`.
/// # Examples
/// ```
/// use monstertruck_modeling::*;
///
/// // homotopy between skew lines
/// let v0 = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let v1 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let v2 = builder::vertex(Point3::new(0.0, 1.0, 0.0));
/// let v3 = builder::vertex(Point3::new(0.0, 1.0, 1.0));
/// let line0 = builder::line(&v0, &v1);
/// let line1 = builder::line(&v2, &v3);
/// let homotopy: Face = builder::homotopy(&line0, &line1);
/// # let surface = homotopy.oriented_surface();
/// # const N: usize = 10;
/// # for i in 0..=N {
/// #       for j in 0..=N {
/// #           let s = i as f64 / N as f64;
/// #           let t = j as f64 / N as f64;
/// #           let pt = Point3::new(s * (1.0 - t), t, s * t);
/// #           assert!(surface.evaluate(s, t).near(&pt));
/// #       }
/// # }
/// ```
#[must_use = "retain the homotopy face interpolated between input edges"]
pub fn homotopy<C, S>(edge0: &Edge<C>, edge1: &Edge<C>) -> Face<C, S>
where
    C: Invertible,
    Line<Point3>: ToSameGeometry<C>,
    HomotopySurface<C, C>: ToSameGeometry<S>, {
    let wire = wire![
        edge0.clone(),
        line(edge0.back(), edge1.back()),
        edge1.inverse(),
        line(edge1.front(), edge0.front()),
    ];
    let curve0 = edge0.oriented_curve();
    let curve1 = edge1.oriented_curve();
    let homotopy = HomotopySurface::new(curve0, curve1);
    Face::new_unchecked(vec![wire], homotopy.to_same_geometry())
}

/// Returns a homotopic shell from `wire0` to `wire1`.
/// # Examples
/// ```
/// # fn main() -> anyhow::Result<()> {
/// // connecting two squares.
/// use monstertruck_modeling::*;
///
/// let v00 = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let v01 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let v02 = builder::vertex(Point3::new(2.0, 0.0, 0.0));
/// let v10 = builder::vertex(Point3::new(0.0, 1.0, 0.0));
/// let v11 = builder::vertex(Point3::new(1.0, 1.0, 0.0));
/// let v12 = builder::vertex(Point3::new(2.0, 1.0, 0.0));
/// let wire0 = wire![
///     builder::line(&v00, &v01),
///     builder::line(&v01, &v02),
/// ];
/// let wire1 = wire![
///     builder::line(&v10, &v11),
///     builder::line(&v11, &v12),
/// ];
///
/// let shell: Shell = builder::try_wire_homotopy(&wire0, &wire1)?;
/// assert_eq!(shell.len(), 2);
/// let boundary = shell.extract_boundaries();
/// assert_eq!(boundary.len(), 1);
/// assert_eq!(boundary[0].len(), 6);
/// # Ok(())
/// # }
/// ```
/// ```
/// # fn main() -> anyhow::Result<()> {
/// // a triangular tube
/// use monstertruck_modeling::*;
///
/// let v00 = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let v01 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let v02 = builder::vertex(Point3::new(0.5, 0.5, 0.0));
/// let v10 = builder::vertex(Point3::new(0.0, 0.0, 1.0));
/// let v11 = builder::vertex(Point3::new(1.0, 0.0, 1.0));
/// let v12 = builder::vertex(Point3::new(0.5, 0.5, 1.0));
/// let wire0 = wire![
///     builder::line(&v00, &v01),
///     builder::line(&v01, &v02),
///     builder::line(&v02, &v00),
/// ];
/// let wire1 = wire![
///     builder::line(&v10, &v11),
///     builder::line(&v11, &v12),
///     builder::line(&v12, &v10),
/// ];
///
/// let shell: Shell = builder::try_wire_homotopy(&wire0, &wire1)?;
/// assert_eq!(shell.len(), 3);
/// let boundary = shell.extract_boundaries();
/// assert_eq!(boundary.len(), 2);
/// assert_eq!(boundary[0].len(), 3);
/// assert_eq!(boundary[1].len(), 3);
/// # Ok(())
/// # }
/// ```
/// # Failures
/// If the wires have different numbers of edges, then return `Error::NotSameNumberOfEdges`.
/// ```
/// use monstertruck_modeling::{*, errors::Error};
///
/// let v00 = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let v01 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let v02 = builder::vertex(Point3::new(0.5, 0.5, 0.0));
/// let v10 = builder::vertex(Point3::new(0.0, 0.0, 1.0));
/// let v11 = builder::vertex(Point3::new(1.0, 0.0, 1.0));
/// let v12 = builder::vertex(Point3::new(0.5, 0.5, 1.0));
/// let wire0 = wire![
///     builder::line(&v00, &v01),
///     builder::line(&v01, &v02),
/// ];
/// let wire1 = wire![
///     builder::line(&v10, &v11),
///     builder::line(&v11, &v12),
///     builder::line(&v12, &v10),
/// ];
///
/// assert!(matches!(
///     builder::try_wire_homotopy::<Curve, Surface>(&wire0, &wire1),
///     Err(Error::NotSameNumberOfEdges),
/// ));
/// ```
///
/// # Errors
///
/// Returns [`Error::NotSameNumberOfEdges`] when the wires have different edge counts.
pub fn try_wire_homotopy<C, S>(wire0: &Wire<C>, wire1: &Wire<C>) -> Result<Shell<C, S>>
where
    C: Invertible,
    Line<Point3>: ToSameGeometry<C>,
    HomotopySurface<C, C>: ToSameGeometry<S>, {
    if wire0.len() != wire1.len() {
        return Err(Error::NotSameNumberOfEdges);
    }
    let mut vemap = monstertruck_core::entry_map::FxEntryMap::new(
        |(v0, v1): (&Vertex, &Vertex)| (v0.id(), v1.id()),
        |(v0, v1)| line(v0, v1),
    );
    let shell = wire0
        .edge_iter()
        .zip(wire1.edge_iter())
        .map(|(edge0, edge1)| {
            let (v0, v1) = (edge0.front(), edge1.front());
            let edge2 = vemap.entry_or_insert((v0, v1)).inverse();
            let (v0, v1) = (edge0.back(), edge1.back());
            let edge3 = vemap.entry_or_insert((v0, v1)).clone();
            let wire = wire![edge0.clone(), edge3, edge1.inverse(), edge2];
            let curve0 = edge0.oriented_curve();
            let curve1 = edge1.oriented_curve();
            let homotopy = HomotopySurface::new(curve0, curve1);
            Face::new_unchecked(vec![wire], homotopy.to_same_geometry())
        })
        .collect();
    Ok(shell)
}

/// Skins (lofts) a sequence of wires into a shell by connecting adjacent pairs
/// with homotopy faces.
///
/// Each adjacent pair of wires must have the same number of edges. The result
/// is a shell with `(N-1) * edges_per_wire` faces, where N is the number of
/// input wires. Shared edges between adjacent strips are automatically reused.
///
/// # Errors
///
/// - [`Error::NotSameNumberOfEdges`] if any adjacent pair has different edge counts.
/// - Returns an error if fewer than 2 wires are provided.
///
/// # Examples
///
/// ```
/// use monstertruck_modeling::*;
///
/// // Three parallel line segments skinned into two quad faces.
/// let v0 = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let v1 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let v2 = builder::vertex(Point3::new(0.0, 1.0, 0.0));
/// let v3 = builder::vertex(Point3::new(1.0, 1.0, 0.0));
/// let v4 = builder::vertex(Point3::new(0.0, 2.0, 0.0));
/// let v5 = builder::vertex(Point3::new(1.0, 2.0, 0.0));
/// let w0: Wire = vec![builder::line(&v0, &v1)].into();
/// let w1: Wire = vec![builder::line(&v2, &v3)].into();
/// let w2: Wire = vec![builder::line(&v4, &v5)].into();
/// let shell: Shell = builder::try_skin_wires(&[w0, w1, w2]).unwrap();
/// assert_eq!(shell.len(), 2);
/// ```
pub fn try_skin_wires<C, S>(wires: &[Wire<C>]) -> Result<Shell<C, S>>
where
    C: Invertible,
    Line<Point3>: ToSameGeometry<C>,
    HomotopySurface<C, C>: ToSameGeometry<S>, {
    if wires.len() < 2 {
        return Err(Error::NotSameNumberOfEdges);
    }
    // Vertex-edge map shared across all strips so adjacent strips reuse edges.
    let mut vemap = monstertruck_core::entry_map::FxEntryMap::new(
        |(v0, v1): (&Vertex, &Vertex)| (v0.id(), v1.id()),
        |(v0, v1)| line(v0, v1),
    );
    let mut shell = Shell::new();
    for pair in wires.windows(2) {
        let (w0, w1) = (&pair[0], &pair[1]);
        if w0.len() != w1.len() {
            return Err(Error::NotSameNumberOfEdges);
        }
        let strip: Shell<_, _> = w0
            .edge_iter()
            .zip(w1.edge_iter())
            .map(|(edge0, edge1)| {
                let (va, vb) = (edge0.front(), edge1.front());
                let edge2 = vemap.entry_or_insert((va, vb)).inverse();
                let (va, vb) = (edge0.back(), edge1.back());
                let edge3 = vemap.entry_or_insert((va, vb)).clone();
                let wire = wire![edge0.clone(), edge3, edge1.inverse(), edge2];
                let curve0 = edge0.oriented_curve();
                let curve1 = edge1.oriented_curve();
                let homotopy = HomotopySurface::new(curve0, curve1);
                Face::new_unchecked(vec![wire], homotopy.to_same_geometry())
            })
            .collect();
        shell.extend(strip);
    }
    Ok(shell)
}

/// Try attatiching a plane whose boundary is `wire`.
/// # Examples
/// ```
/// # fn main() -> anyhow::Result<()> {
/// use monstertruck_modeling::*;
/// use monstertruck_modeling::builder::SweepAngle;
///
/// // make a disk by attaching a plane into circle
/// let vertex: Vertex = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let circle: Wire = builder::revolve(&vertex, Point3::origin(), Vector3::y(), SweepAngle::Closed, 2)?;
/// let disk: Face = builder::try_attach_plane(vec![circle])?;
/// # let surface = disk.oriented_surface();
/// # let normal = surface.normal(0.5, 0.5);
/// # assert!(normal.near(&Vector3::y()));
/// # Ok(())
/// # }
/// ```
/// # Errors
///
/// Returns a topology error for invalid/open boundaries and [`Error::WireNotInOnePlane`]
/// when the sampled boundary points are not coplanar.
/// ```
/// use monstertruck_modeling::{*, errors::Error};
/// let v0 = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let v1 = builder::vertex(Point3::new(1.0, 0.0, 0.0));
/// let v2 = builder::vertex(Point3::new(0.0, 1.0, 0.0));
/// let v3 = builder::vertex(Point3::new(0.0, 0.0, 1.0));
/// let wire: Wire = vec![
///     builder::line(&v0, &v1),
///     builder::line(&v1, &v2),
/// ]
/// .into();
/// let mut wires = vec![wire];
/// // failed to attach plane, because wire is not closed.
/// assert_eq!(
///     builder::try_attach_plane::<_, Surface>(wires.clone()).unwrap_err(),
///     Error::FromTopology(monstertruck_topology::errors::Error::NotClosedWire),
/// );
///
/// wires[0].push_back(builder::line(&v2, &v3));
/// wires[0].push_back(builder::line(&v3, &v0));
/// // failed to attach plane, because wire is not in the plane.
/// assert_eq!(
///     builder::try_attach_plane::<_, Surface>(wires.clone()).unwrap_err(),
///     Error::WireNotInOnePlane,
/// );
///
/// wires[0].pop_back();
/// wires[0].pop_back();
/// wires[0].push_back(builder::line(&v2, &v0));
/// // success in attaching plane!
/// assert!(builder::try_attach_plane::<_, Surface>(wires).is_ok());
/// ```
pub fn try_attach_plane<C, S>(wires: impl Into<Vec<Wire<C>>>) -> Result<Face<C, S>>
where
    C: ParametricCurve3D + BoundedCurve,
    Plane: IncludeCurve<C> + ToSameGeometry<S>, {
    let wires = wires.into();
    let _ = Face::new(wires.clone(), ())?;
    let pts = wires
        .iter()
        .map(|wire| {
            wire.edge_iter()
                .flat_map(|edge| {
                    let p0 = edge.front().point();
                    let curve = edge.curve();
                    let (t0, t1) = curve.range_tuple();
                    let p1 = curve.evaluate(f64::midpoint(t0, t1));
                    [p0, p1]
                })
                .collect()
        })
        .collect::<Vec<_>>();

    let Some(plane) = geom_impls::attach_plane(pts) else {
        return Err(Error::WireNotInOnePlane);
    };
    Ok(Face::new_unchecked(wires, plane.to_same_geometry()))
}

/// Returns another topology whose points, curves, and surfaces are cloned.
/// # Examples
/// ```
/// use monstertruck_modeling::*;
/// let v = builder::vertex(Point3::origin());
/// let v0 = builder::clone(&v);
/// assert_eq!(v0.point(), Point3::origin());
/// assert_ne!(v0.id(), v.id());
/// ```
#[inline]
pub fn clone<T: Mapped<()>>(elem: &T) -> T { elem.mapped(()) }

/// Returns a transformed vertex, edge, wire, face, shell or solid.
#[inline]
pub fn transformed<T: Mapped<Matrix4>>(elem: &T, mat: Matrix4) -> T { elem.mapped(mat) }

/// Returns a translated vertex, edge, wire, face, shell or solid.
#[inline]
pub fn translated<T: Mapped<Matrix4>>(elem: &T, vector: Vector3) -> T {
    transformed(elem, Matrix4::new_translation(&vector))
}

/// Returns a rotated vertex, edge, wire, face, shell or solid.
pub fn rotated<T: Mapped<Matrix4>>(elem: &T, origin: Point3, axis: Vector3, angle: f64) -> T {
    let mat0 = Matrix4::new_translation(&-origin.position_vector());
    let mat1 = Matrix4::from_axis_angle(&Unit::new_unchecked(axis), angle);
    let mat2 = Matrix4::new_translation(&origin.position_vector());
    transformed(elem, mat2 * mat1 * mat0)
}

/// Returns a scaled vertex, edge, wire, face, shell or solid.
pub fn scaled<T: Mapped<Matrix4>>(elem: &T, origin: Point3, scalars: Vector3) -> T {
    let mat0 = Matrix4::new_translation(&-origin.position_vector());
    let mat1 = Matrix4::new_nonuniform_scaling(&Vector3::new(scalars[0], scalars[1], scalars[2]));
    let mat2 = Matrix4::new_translation(&origin.position_vector());
    transformed(elem, mat2 * mat1 * mat0)
}

/// Sweeps a vertex, an edge, a wire, a face, or a shell by a vector.
///
/// # Examples
/// ```
/// use monstertruck_modeling::*;
/// let vertex = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let line = builder::extrude(&vertex, Vector3::x());
/// let square = builder::extrude(&line, Vector3::y());
/// let cube: Solid = builder::extrude(&square, Vector3::z());
/// #
/// # let b_shell = &cube.boundaries()[0];
/// # assert_eq!(b_shell.len(), 6); // This solid is a cube!
/// # assert!(cube.is_geometric_consistent());
/// #
/// # let b_loop = &b_shell[0].boundaries()[0];
/// # let mut loop_iter = b_loop.vertex_iter();
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(0.0, 0.0, 0.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(0.0, 1.0, 0.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(1.0, 1.0, 0.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(1.0, 0.0, 0.0));
/// # assert_eq!(loop_iter.next(), None);
/// #
/// # let b_loop = &b_shell[3].boundaries()[0];
/// # let mut loop_iter = b_loop.vertex_iter();
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(1.0, 1.0, 0.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(0.0, 1.0, 0.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(0.0, 1.0, 1.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(1.0, 1.0, 1.0));
/// # assert_eq!(loop_iter.next(), None);
/// #
/// # let b_loop = &b_shell[5].boundaries()[0];
/// # let mut loop_iter = b_loop.vertex_iter();
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(0.0, 0.0, 1.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(1.0, 0.0, 1.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(1.0, 1.0, 1.0));
/// # assert_eq!(loop_iter.next().unwrap().point(), Point3::new(0.0, 1.0, 1.0));
/// # assert_eq!(loop_iter.next(), None);
/// ```
///
/// # Requirement
/// In order to apply this method to `Vertex<Point3>`, ..., `Shell<Point3, C, S>`, the following constraints must be satisfied.
/// ```ignore
/// C: Transformed<Matrix4>,
/// S: Transformed<Matrix4>,
/// Line<Point3>: ToSameGeometry<C>,
/// ExtrusionSurface<C, Vector3>: ToSameGeometry<S>
/// ```
pub fn extrude<T, Swept>(elem: &T, vector: Vector3) -> Swept
where T: Sweep<Matrix4, LineConnector, ExtrudeConnector, Swept> {
    let trsl = Matrix4::new_translation(&vector);
    elem.sweep(trsl, LineConnector, ExtrudeConnector { vector })
}

#[derive(Clone, Copy, Debug)]
enum ValidatedCompositeSegment {
    Translation(Vector3),
    Screw(RationalScrewMotion),
    Rotation {
        origin: Point3,
        axis: Vector3,
        angle: f64,
    },
}

impl ValidatedCompositeSegment {
    fn transform(self) -> Matrix4 {
        match self {
            Self::Translation(vector) => Matrix4::new_translation(&vector),
            Self::Screw(motion) => motion.end_transform(),
            Self::Rotation {
                origin,
                axis,
                angle,
            } => {
                Matrix4::new_translation(&origin.position_vector())
                    * Matrix4::from_axis_angle(&Unit::new_unchecked(axis), angle)
                    * Matrix4::new_translation(&-origin.position_vector())
            }
        }
    }
}

fn normalize_composite_segments(
    segments: impl IntoIterator<Item = CompositeSweepSegment>,
) -> Result<Vec<ValidatedCompositeSegment>> {
    let mut normalized = Vec::new();
    for segment in segments {
        match segment {
            CompositeSweepSegment::Translation(vector) => {
                let magnitude = vector.norm();
                if !magnitude.is_finite() || magnitude.so_small() {
                    return Err(Error::InvalidCompositeSweepSegment);
                }
                normalized.push(ValidatedCompositeSegment::Translation(vector));
            }
            CompositeSweepSegment::Screw(motion) => {
                normalized.push(ValidatedCompositeSegment::Screw(motion));
            }
            CompositeSweepSegment::Rotation {
                origin,
                axis,
                angle,
                division,
            } => {
                let axis_magnitude = axis.norm();
                if division == 0
                    || !axis_magnitude.is_finite()
                    || axis_magnitude.so_small()
                    || !angle.is_finite()
                    || angle.so_small()
                    || angle.abs() >= 2.0 * std::f64::consts::PI
                {
                    return Err(Error::InvalidCompositeSweepSegment);
                }
                // All segment connectors must agree on the oriented axis.
                // A negative arc around an unchanged revolution axis produces
                // a reversed surface normal when the final segment is joined
                // directly to the original wire instead of calling revolve().
                // Canonicalize signed rotations before either construction.
                let sign = angle.signum();
                let axis = axis * (sign / axis_magnitude);
                let part_angle = angle.abs() / crate::usize_to_f64(division);
                normalized.extend((0..division).map(|_| ValidatedCompositeSegment::Rotation {
                    origin,
                    axis,
                    angle: part_angle,
                }));
            }
        }
    }
    if normalized.is_empty() {
        return Err(Error::EmptyCompositeSweep);
    }
    Ok(normalized)
}

fn composite_edges_near(first: &crate::Edge, second: &crate::Edge, tolerance: f64) -> bool {
    let same_direction = first.front().point().distance(second.front().point()) <= tolerance
        && first.back().point().distance(second.back().point()) <= tolerance;
    let opposite_direction = first.front().point().distance(second.back().point()) <= tolerance
        && first.back().point().distance(second.front().point()) <= tolerance;
    if !(same_direction || opposite_direction) {
        return false;
    }
    let first_curve = first.oriented_curve();
    let second_curve = second.oriented_curve();
    let (a0, a1) = first_curve.range_tuple();
    let (b0, b1) = second_curve.range_tuple();
    [0.0, 0.25, 0.5, 0.75, 1.0].into_iter().all(|fraction| {
        let first_t = (a1 - a0).mul_add(fraction, a0);
        let second_t = if same_direction {
            (b1 - b0).mul_add(fraction, b0)
        } else {
            (b0 - b1).mul_add(fraction, b1)
        };
        first_curve
            .evaluate(first_t)
            .distance(second_curve.evaluate(second_t))
            <= tolerance
    })
}

fn composite_faces_near(first: &crate::Face, second: &crate::Face, tolerance: f64) -> bool {
    let first_edges = first.edge_iter().collect::<Vec<_>>();
    let second_edges = second.edge_iter().collect::<Vec<_>>();
    first_edges.len() == second_edges.len()
        && first_edges.iter().all(|first_edge| {
            second_edges
                .iter()
                .any(|second_edge| composite_edges_near(first_edge, second_edge, tolerance))
        })
}

struct CompositeSweepSection {
    side_faces: Vec<crate::Face>,
    end_cap: crate::Face,
}

fn sweep_composite_segment(
    face: &crate::Face,
    segment: ValidatedCompositeSegment,
) -> Result<CompositeSweepSection> {
    let solid = match segment {
        ValidatedCompositeSegment::Translation(vector) => extrude(face, vector),
        ValidatedCompositeSegment::Screw(motion) => {
            let end_cap = transformed(face, motion.end_transform());
            let side_faces = rational_screw::side_faces(face, &end_cap, motion)?;
            return Ok(CompositeSweepSection {
                side_faces,
                end_cap,
            });
        }
        ValidatedCompositeSegment::Rotation {
            origin,
            axis,
            angle,
        } => revolve(face, origin, axis, SweepAngle::Partial(angle), 1)?,
    };
    let mut shells = solid.into_boundaries();
    if shells.len() != 1 {
        return Err(Error::UnexpectedCompositeSweepTopology);
    }
    let shell = shells
        .pop()
        .ok_or(Error::UnexpectedCompositeSweepTopology)?;
    let expected_end = transformed(face, segment.transform());

    let mut start_cap = None;
    let mut end_cap = None;
    let mut side_faces = Vec::new();
    for candidate in shell {
        if composite_faces_near(&candidate, face, KERNEL_EPSILON) {
            if start_cap.replace(candidate).is_some() {
                return Err(Error::UnexpectedCompositeSweepTopology);
            }
        } else if composite_faces_near(&candidate, &expected_end, KERNEL_EPSILON) {
            if end_cap.replace(candidate).is_some() {
                return Err(Error::UnexpectedCompositeSweepTopology);
            }
        } else {
            side_faces.push(candidate);
        }
    }
    let _start_cap = start_cap.ok_or(Error::UnexpectedCompositeSweepTopology)?;
    let end_cap = end_cap.ok_or(Error::UnexpectedCompositeSweepTopology)?;
    Ok(CompositeSweepSection {
        side_faces,
        end_cap,
    })
}

fn append_composite_segment(
    output: &mut crate::Shell,
    cursor: &mut crate::Face,
    segment: ValidatedCompositeSegment,
) -> Result<()> {
    let section = sweep_composite_segment(cursor, segment)?;
    output.extend(section.side_faces);
    *cursor = section.end_cap;
    Ok(())
}

fn append_closing_composite_segment(
    output: &mut crate::Shell,
    cursor: &crate::Face,
    first: &crate::Face,
    segment: ValidatedCompositeSegment,
) -> Result<()> {
    let mapped = transformed(cursor, segment.transform());
    if !composite_faces_near(&mapped, first, KERNEL_EPSILON) {
        return Err(Error::CompositeSweepNotClosed);
    }

    let from = cursor.edge_iter().collect::<Vec<_>>();
    let to = first.edge_iter().collect::<Vec<_>>();
    match segment {
        ValidatedCompositeSegment::Screw(motion) => {
            output.extend(rational_screw::side_faces(cursor, first, motion)?);
        }
        ValidatedCompositeSegment::Translation(vector) => output.extend(connect_raw_wires(
            from,
            to,
            LineConnector.connector(),
            ExtrudeConnector { vector }.connector(),
        )),
        ValidatedCompositeSegment::Rotation {
            origin,
            axis,
            angle,
        } => output.extend(connect_raw_wires(
            from,
            to,
            ArcConnector {
                origin,
                axis,
                angle,
            }
            .connector(),
            RevoluteConnector { origin, axis }.connector(),
        )),
    }
    Ok(())
}

/// Sweep a face through a sequence of exact translation and rotation segments.
///
/// Unlike repeatedly sweeping a face into independent solids and boolean-unioning
/// the results, this function keeps the section topology shared across segment
/// boundaries and emits only the two true end caps. That makes it suitable for
/// bent prismatic parts such as pins, busbars, and pipes whose centerline is a
/// sequence of straight lines and circular arcs.
///
/// Translation segments are represented as exact extrusion surfaces and rotation
/// segments as exact revolution surfaces. No sampling or tessellation is involved.
///
/// # Errors
///
/// Returns [`Error::EmptyCompositeSweep`] when `segments` is empty,
/// [`Error::InvalidCompositeSweepSegment`] for zero/non-finite translations,
/// zero/non-finite rotations, zero-length rotation axes, or zero subdivisions,
/// and [`Error::UnexpectedCompositeSweepTopology`] if an internally generated
/// segment does not have the single-shell capped topology produced by the
/// primitive sweep builders. The final solid is validated with [`Solid::new`].
pub fn composite_sweep(
    face: &crate::Face,
    segments: impl IntoIterator<Item = CompositeSweepSegment>,
) -> Result<crate::Solid> {
    let segments = normalize_composite_segments(segments)?;
    let mut output = crate::Shell::from(vec![face.inverse()]);
    let mut cursor = face.clone();

    for segment in segments {
        append_composite_segment(&mut output, &mut cursor, segment)?;
    }

    output.push(cursor);
    Ok(crate::Solid::new(vec![output])?)
}

/// Sweep a face around an exactly closed composite path.
///
/// This is the cap-free counterpart of [`composite_sweep`]. Intermediate
/// sections share topology exactly, and the final segment is connected directly
/// back to the original section instead of creating a duplicate coincident cap.
/// It is therefore suitable for closed bent tubes, seals, frames, and similar
/// profiles made from straight and circular path pieces.
///
/// Rotation segments may request multiple subdivisions. If the final rotation
/// is subdivided, all but its last subdivision are emitted normally and the last
/// one performs the topological closure.
///
/// # Errors
///
/// Returns the same segment/topology errors as [`composite_sweep`], plus
/// [`Error::CompositeSweepNotClosed`] when the final rigid motion does not return
/// the section to its starting geometry within the modeling closure tolerance.
pub fn composite_closed_sweep(
    face: &crate::Face,
    segments: impl IntoIterator<Item = CompositeSweepSegment>,
) -> Result<crate::Solid> {
    let mut segments = normalize_composite_segments(segments)?;
    let final_segment = segments.pop().ok_or(Error::EmptyCompositeSweep)?;
    let first = face.clone();
    let mut cursor = face.clone();
    let mut output = crate::Shell::new();

    for segment in segments {
        append_composite_segment(&mut output, &mut cursor, segment)?;
    }
    append_closing_composite_segment(&mut output, &cursor, &first, final_segment)?;

    Ok(crate::Solid::new(vec![output])?)
}

/// Sweeps a vertex, an edge, a wire, a face, or a shell by the rotation.
/// # Details
/// If the absolute value of `angle` is more than 2π rad, then the result is closed shape.
/// For example, the result of sweeping a disk is a bent cylinder if `angle` is less than 2π rad
/// and a solid torus if `angle` is no less than 2π rad.
/// # Remarks
/// `axis` must be normalized. If not, panics occurs in debug mode.
/// # Panics
/// `ALways` `division > 0` must hold. Moreover, `division >= 2` must hold if `angle` is no less than 2π.
/// # Examples
/// ```
/// // Torus
/// use monstertruck_modeling::*;
/// use monstertruck_modeling::builder::SweepAngle;
///
/// let v = builder::vertex(Point3::new(3.0, 0.0, 0.0));
/// let circle = builder::revolve(&v, Point3::new(2.0, 0.0, 0.0), Vector3::z(), SweepAngle::Closed, 2)
///     .expect("valid torus profile sweep");
/// let torus = builder::revolve(&circle, Point3::origin(), Vector3::y(), SweepAngle::Closed, 2)
///     .expect("valid torus sweep");
/// let solid: Solid = Solid::new_unchecked(vec![torus]);
/// #
/// # assert!(solid.is_geometric_consistent());
/// # const N: usize = 100;
/// # let shell = &solid.boundaries()[0];
/// # for face in shell.iter() {
/// #   let surface = face.surface();
/// #   for i in 0..=N {
/// #       for j in 0..=N {
/// #           let u = i as f64 / N as f64;
/// #           let v = j as f64 / N as f64;
/// #           let pt = surface.evaluate(u, v);
/// #
/// #           // this surface is a part of torus.
/// #           let tmp = f64::sqrt(pt[0] * pt[0] + pt[2] * pt[2]) - 2.0;
/// #           let res = tmp * tmp + pt[1] * pt[1];
/// #           assert!(Tolerance::near(&res, &1.0));
/// #       }
/// #    }
/// # }
/// ```
/// ```
/// // Modeling a pipe.
/// use monstertruck_modeling::*;
/// use monstertruck_modeling::builder::SweepAngle;
/// const PI: f64 = (std::f64::consts::PI);
///
/// // Creates the base circle
/// let v: Vertex = builder::vertex(Point3::new(1.0, 0.0, 4.0));
/// let circle: Wire = builder::revolve(&v, Point3::new(2.0, 0.0, 4.0), -Vector3::z(), SweepAngle::Closed, 2)
///     .expect("valid pipe profile sweep");
///
/// // the result shell of the pipe.
/// let mut pipe: Shell = Shell::new();
///
/// // Draw the first line pipe
/// let mut first_line_part: Shell = builder::extrude(&circle, Vector3::new(0.0, 0.0, -4.0));
/// pipe.append(&mut first_line_part);
///
/// // Get the new wire
/// let boundaries: Vec<Wire> = pipe.extract_boundaries();
/// let another_circle: Wire = boundaries.into_iter().find(|wire| wire != &circle).unwrap().inverse();
///
/// // Draw the bent part
/// let mut bend_part: Shell = builder::revolve(
///     &another_circle,
///     Point3::origin(),
///     Vector3::y(),
///     SweepAngle::Partial(PI / 2.0),
///     2,
/// )
/// .expect("valid pipe bend sweep");
/// # let surface = bend_part[0].surface();
/// pipe.append(&mut bend_part);
///
/// // Get the new wire
/// let boundaries: Vec<Wire> = pipe.extract_boundaries();
/// let another_circle: Wire = boundaries.into_iter().find(|wire| wire != &circle).unwrap().inverse();
///
/// // Draw the second line pipe
/// let mut second_line_part: Shell = builder::extrude(&another_circle, Vector3::new(-4.0, 0.0, 0.0));
/// pipe.append(&mut second_line_part);
///
/// assert_eq!(pipe.shell_condition(), ShellCondition::Oriented);
/// # assert!(pipe.is_geometric_consistent());
/// # const N: usize = 100;
/// # for i in 0..=N {
/// #    for j in 0..=N {
/// #        let u = i as f64 / N as f64;
/// #        let v = j as f64 / N as f64;
/// #        let pt = surface.evaluate(u, v);
/// #
/// #        // the y coordinate is positive.
/// #        //assert!(pt[1] >= 0.0);
/// #
/// #        // this surface is a part of torus.
/// #        let tmp = f64::sqrt(pt[0] * pt[0] + pt[2] * pt[2]) - 2.0;
/// #        let res = tmp * tmp + pt[1] * pt[1];
/// #        assert!(Tolerance::near(&res, &1.0));
/// #    }
/// # }
/// ```
///
/// # Requirement
/// In order to apply this method to `Vertex<Point3>`, ..., `Shell<Point3, C, S>`, the following constraints must be satisfied.
/// ```ignore
/// C: Transformed<Matrix4>,
/// S: Transformed<Matrix4>,
/// Processor<TrimmedCurve<UnitCircle<Point3>>, Matrix4>: ToSameGeometry<C>,
/// RevolutionSurface<C>: ToSameGeometry<S>,
/// ```
fn validate_revolve_parameters(
    origin: Point3,
    axis: Vector3,
    sweep: SweepAngle,
    division: usize,
) -> Result<()> {
    let finite_point =
        |point: Point3| point.x.is_finite() && point.y.is_finite() && point.z.is_finite();
    let finite_vector =
        |vector: Vector3| vector.x.is_finite() && vector.y.is_finite() && vector.z.is_finite();
    let valid_sweep = match sweep {
        SweepAngle::Closed => division >= 2,
        SweepAngle::Partial(angle) => division >= 1 && angle.is_finite() && !angle.so_small(),
    };
    if finite_point(origin) && finite_vector(axis) && axis.norm().near(&1.0) && valid_sweep {
        Ok(())
    } else {
        Err(Error::InvalidRevolveParameters)
    }
}

/// Revolves a topological element around a finite unit axis.
///
/// # Errors
/// Returns [`Error::InvalidRevolveParameters`] for a non-finite origin/axis,
/// a non-unit axis, a non-finite or zero partial angle, or too few divisions.
pub fn revolve<T, Swept>(
    elem: &T,
    origin: Point3,
    axis: Vector3,
    sweep: SweepAngle,
    division: usize,
) -> Result<Swept>
where
    T: ClosedSweep<Matrix4, ArcConnector, RevoluteConnector, Swept>,
{
    validate_revolve_parameters(origin, axis, sweep, division)?;
    Ok(match sweep {
        SweepAngle::Closed => whole_revolve(elem, origin, axis, division),
        SweepAngle::Partial(angle) => {
            let sign = f64::signum(angle);
            partial_revolve(elem, origin, sign * axis, angle * sign, division)
        }
    })
}

fn partial_revolve<T: MultiSweep<Matrix4, ArcConnector, RevoluteConnector, Swept>, Swept>(
    elem: &T,
    origin: Point3,
    axis: Vector3,
    angle: f64,
    division: usize,
) -> Swept {
    let mat0 = Matrix4::new_translation(&-origin.position_vector());
    let mat1 = Matrix4::from_axis_angle(
        &Unit::new_unchecked(axis),
        angle / crate::usize_to_f64(division),
    );
    let mat2 = Matrix4::new_translation(&origin.position_vector());
    let trsl = mat2 * mat1 * mat0;
    elem.multi_sweep(
        trsl,
        ArcConnector {
            origin,
            axis,
            angle: angle / crate::usize_to_f64(division),
        },
        RevoluteConnector { origin, axis },
        division,
    )
}

fn whole_revolve<T: ClosedSweep<Matrix4, ArcConnector, RevoluteConnector, Swept>, Swept>(
    elem: &T,
    origin: Point3,
    axis: Vector3,
    division: usize,
) -> Swept {
    let mat0 = Matrix4::new_translation(&-origin.position_vector());
    let mat1 = Matrix4::from_axis_angle(
        &Unit::new_unchecked(axis),
        PI * 2.0 / crate::usize_to_f64(division),
    );
    let mat2 = Matrix4::new_translation(&origin.position_vector());
    let trsl = mat2 * mat1 * mat0;
    elem.closed_sweep(
        trsl,
        ArcConnector {
            origin,
            axis,
            angle: PI * 2.0 / crate::usize_to_f64(division),
        },
        RevoluteConnector { origin, axis },
        division,
    )
}

fn wire_endpoints_on_axis<C>(
    wire: &Wire<C>,
    origin: Point3,
    axis: Vector3,
) -> Result<(bool, bool)> {
    let (front, back) = wire
        .ends_vertices()
        .ok_or(Error::UnexpectedRevolveTopology)?;
    let on_axis = |point: Point3| (point - origin).cross(&axis).so_small();
    Ok((on_axis(front.point()), on_axis(back.point())))
}

fn split_single_edge_at_back_axis<C>(wire: &mut Wire<C>, back_on_axis: bool) -> Result<()>
where C: ParametricCurve3D + BoundedCurve + Cut {
    if wire.len() != 1 || !back_on_axis {
        return Ok(());
    }
    let edge = wire.pop_back().ok_or(Error::UnexpectedRevolveTopology)?;
    let front = edge.front().clone();
    let back = edge.back().clone();
    let mut curve = edge.curve();
    let (start, end) = curve.range_tuple();
    let midpoint = f64::midpoint(start, end);
    let middle = Vertex::new(curve.evaluate(midpoint));
    let trailing_curve = curve.cut(midpoint);
    wire.push_back(Edge::new_unchecked(&front, &middle, curve));
    wire.push_back(Edge::new_unchecked(&middle, &back, trailing_curve));
    Ok(())
}

/// Revolves a wire around an axis, automatically collapsing degenerate edges
/// where wire endpoints lie on the rotation axis.
///
/// Unlike [`revolve`] (which produces zero-length edges at on-axis points),
/// this function detects vertices on the axis and produces clean 3-sided
/// faces instead of degenerate 4-sided ones.
///
/// # Examples
///
/// ```
/// use monstertruck_modeling::*;
/// use std::f64::consts::PI;
/// # fn main() -> Result<()> {
///
/// let v0 = builder::vertex(Point3::new(0.0, 1.0, 0.0));
/// let v1 = builder::vertex(Point3::new(0.0, 0.0, 1.0));
/// let v2 = builder::vertex(Point3::new(0.0, 0.0, 0.0));
/// let wire: Wire = vec![
///     builder::line(&v0, &v1),
///     builder::line(&v1, &v2),
/// ].into();
/// let shell = builder::revolve_wire(
///     &wire,
///     Point3::origin(),
///     Vector3::y(),
///     builder::SweepAngle::Closed,
///     4,
/// )?;
/// // Degenerate edges are removed -- faces have 3 edges, not 4.
/// assert_eq!(shell[0].boundaries()[0].len(), 3);
/// // The result is a valid closed shell.
/// Solid::new_unchecked(vec![shell]);
/// # Ok(())
/// # }
/// ```
///
/// # Errors
///
/// Returns [`Error::InvalidRevolveParameters`] for invalid axis/sweep/division input and
/// [`Error::UnexpectedRevolveTopology`] if the generated sweep topology violates the
/// face/edge structure required for endpoint collapse.
pub fn revolve_wire<C, S>(
    wire: &Wire<C>,
    origin: Point3,
    axis: Vector3,
    sweep: SweepAngle,
    division: usize,
) -> Result<Shell<C, S>>
where
    C: ParametricCurve3D + BoundedCurve + Cut + Invertible + Transformed<Matrix4>,
    S: Invertible,
    Processor<TrimmedCurve<UnitCircle<Point3>>, Matrix4>: ToSameGeometry<C>,
    RevolutionSurface<C>: ToSameGeometry<S>,
{
    if wire.is_empty() {
        return Ok(Shell::new());
    }

    validate_revolve_parameters(origin, axis, sweep, division)?;

    let closed = matches!(sweep, SweepAngle::Closed);
    let mut wire = wire.clone();
    let (front_on_axis, back_on_axis) = wire_endpoints_on_axis(&wire, origin, axis)?;

    split_single_edge_at_back_axis(&mut wire, back_on_axis)?;

    let mut shell = revolve(&wire, origin, axis, sweep, division)?;
    if shell.is_empty() || shell.len() % wire.len() != 0 {
        return Err(Error::UnexpectedRevolveTopology);
    }
    let sweep_count = shell.len() / wire.len();

    // Collapse degenerate edges at the front of the wire (on-axis).
    if front_on_axis {
        let closing_edge = shell
            .first()
            .and_then(|face| face.boundaries().into_iter().next())
            .and_then(|wire| wire.front_edge().cloned())
            .ok_or(Error::UnexpectedRevolveTopology)?;
        let mut edge = closing_edge.clone();
        for i in 0..sweep_count {
            let idx = i * wire.len();
            let face = shell
                .get(idx)
                .cloned()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let surface = face.oriented_surface();
            let old_wire = face
                .into_boundaries()
                .pop()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let side = old_wire
                .get(1)
                .cloned()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let trailing = old_wire
                .get(2)
                .cloned()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let mut new_wire = Wire::new();
            new_wire.push_back(edge.clone());
            new_wire.push_back(side);
            let new_edge = if closed && i + 1 == sweep_count {
                closing_edge.inverse()
            } else {
                let curve = trailing.oriented_curve();
                Edge::new_unchecked(trailing.front(), edge.front(), curve)
            };
            new_wire.push_back(new_edge.clone());
            *shell.get_mut(idx).ok_or(Error::UnexpectedRevolveTopology)? =
                Face::new_unchecked(vec![new_wire], surface);
            edge = new_edge.inverse();
        }
    }

    // Collapse degenerate edges at the back of the wire (on-axis).
    if back_on_axis {
        let boundary_face = wire.len() - 1;
        let closing_edge = shell
            .get(boundary_face)
            .and_then(|face| face.boundaries().into_iter().next())
            .and_then(|wire| wire.front_edge().cloned())
            .ok_or(Error::UnexpectedRevolveTopology)?;
        let mut edge = closing_edge.clone();
        for i in 0..sweep_count {
            let idx = (i + 1) * wire.len() - 1;
            let face = shell
                .get(idx)
                .cloned()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let surface = face.oriented_surface();
            let old_wire = face
                .into_boundaries()
                .pop()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let trailing = old_wire
                .get(2)
                .cloned()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let side = old_wire
                .get(3)
                .cloned()
                .ok_or(Error::UnexpectedRevolveTopology)?;
            let mut new_wire = Wire::new();
            new_wire.push_back(edge.clone());
            let new_edge = if closed && i + 1 == sweep_count {
                closing_edge.inverse()
            } else {
                let curve = trailing.oriented_curve();
                Edge::new_unchecked(edge.back(), trailing.back(), curve)
            };
            new_wire.push_back(new_edge.clone());
            new_wire.push_back(side);
            *shell.get_mut(idx).ok_or(Error::UnexpectedRevolveTopology)? =
                Face::new_unchecked(vec![new_wire], surface);
            edge = new_edge.inverse();
        }
    }
    Ok(shell)
}

#[cfg(test)]
mod revolve_wire_tests {
    use super::*;

    fn profile_wire() -> Wire<crate::Curve> {
        let v0 = vertex(Point3::new(1.0, 0.0, 0.0));
        let v1 = vertex(Point3::new(1.0, 0.0, 1.0));
        vec![line::<crate::Curve>(&v0, &v1)].into()
    }

    #[test]
    fn rejects_invalid_parameters_without_entering_generic_revolve() {
        let wire = profile_wire();
        let bad_axis = revolve_wire::<crate::Curve, crate::Surface>(
            &wire,
            Point3::origin(),
            Vector3::new(0.0, 0.0, 2.0),
            SweepAngle::Closed,
            4,
        );
        assert!(matches!(bad_axis, Err(Error::InvalidRevolveParameters)));

        let bad_division = revolve_wire::<crate::Curve, crate::Surface>(
            &wire,
            Point3::origin(),
            Vector3::z(),
            SweepAngle::Closed,
            1,
        );
        assert!(matches!(bad_division, Err(Error::InvalidRevolveParameters)));

        let zero_sweep = revolve_wire::<crate::Curve, crate::Surface>(
            &wire,
            Point3::origin(),
            Vector3::z(),
            SweepAngle::Partial(0.0),
            1,
        );
        assert!(matches!(zero_sweep, Err(Error::InvalidRevolveParameters)));
    }

    #[test]
    fn on_axis_endpoints_are_collapsed_without_panics() -> Result<()> {
        let v0 = vertex(Point3::new(0.0, 1.0, 0.0));
        let v1 = vertex(Point3::new(0.0, 0.0, 1.0));
        let v2 = vertex(Point3::origin());
        let wire: Wire<crate::Curve> = vec![
            line::<crate::Curve>(&v0, &v1),
            line::<crate::Curve>(&v1, &v2),
        ]
        .into();
        let shell = revolve_wire::<crate::Curve, crate::Surface>(
            &wire,
            Point3::origin(),
            Vector3::y(),
            SweepAngle::Closed,
            4,
        )?;
        assert!(!shell.is_empty());
        assert!(shell.iter().all(|face| {
            face.boundaries()
                .into_iter()
                .all(|boundary| boundary.len() >= 3)
        }));
        Ok(())
    }
}

#[cfg(test)]
mod partial_torus;
