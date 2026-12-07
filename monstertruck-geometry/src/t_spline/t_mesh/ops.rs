use super::basis::basis_function;
use super::{
    Arc, BsplineSurface, ControlPoint, Debug, Error, KnotVector, Origin, Result, RwLock, Tmesh,
    TmeshConnectionType, TmeshControlPoint, TmeshDirection, Tnurcc,
};
use std::fmt::{self, Write as _};

impl<P> Tmesh<P>
where P: ControlPoint<f64>
{
    /// Attempts to insert a new control point between two existing control points using the technique from \[Sederberg et al. 2003\]
    /// called local knot insertion (LKI), returning the added control point if successful. In order to do so, the knot vectors perpendicular
    /// to the connection for two control points in both directions (including the control points which define the edge) must be equal.
    /// See the figure below for an example.
    ///
    /// ```text
    ///     t1   t2        t3   t4
    ///     +-----+----(+)----+-----+
    ///     |     |           |     |
    ///     +-(+)-+-----------+-----+
    ///     |     |           |     |
    ///  --<+>---{+}---[+]---<+>---<+>--
    ///     |     |           |     |
    ///     +-----+-(+)-------+-----+
    ///     |     |           |     |
    ///     +-----+-----------+-(+)-+
    /// ```
    ///
    /// - `{+}` is `p`, which must exist
    /// - `<+>` are the other points which must exist. Any other points (other than `p`) may or may not exist,
    ///   and LKI will succeed so long as the perpendicular knot vectors are equal for all points `<+>` and `{+}`.
    /// - `[+]` is the point to be inserted.
    /// - `t1 - t5` are the knot vectors perpendicular to the axis of insertion
    /// - `(+)` are points which will not affect or be affected by LKI
    ///
    /// In the above example, the vertical knot vectors t1, t2, t3, and t4 must be equal
    /// (tollerance is used, so exact floating point equality is not nescessary).
    ///
    /// Other points may exist on any of the horizontal connections, so long as they are not on the primary axis
    /// (that would change which points `<+>` or `{+}` would be). Some examples are shown in the diagram as `(+)`.
    /// There can be edges between them, and even induce a connection with the newly inserted point,
    /// which will be automatically added.
    ///
    /// # Errors
    /// - `TmeshControlPointNotFound` if an edge condition is encountered instead of a control point
    ///   along the axis of insertion (Rule 3 \[Sederberg et al. 2003\]).
    ///
    /// - `TmeshConnectionNotFound` if a T-junction is encountered instead of a control point
    ///   along the axis of insertion (Rule 3 \[Sederberg et al. 2003\]).
    ///
    /// - `TmeshInvalidKnotRatio` if `knot_ratio` is not in [0.0, 1.0].
    ///
    /// - `TmeshMalformedMesh` if a knot vector was unable to be constructed for any point.
    ///
    /// - `TmeshKnotVectorsNotEqual` if the knot vectors perpendicular to `dir` are not all equal (Rule 3 \[Sederberg et al. 2003\]).
    ///
    /// - `TmeshConnectionInvalidKnotInterval` if the connection between `p` and the point in the direction `dir` does
    ///   not have the same knot interval in both directions.
    ///
    /// - `Ok(Arc<RwLock<TmeshControlPoint<P>>>)` if the control point was successfully added, where the
    ///   returned control point is the newly added control point
    ///
    /// # Borrows
    /// Immutably borrows two points in the direction `dir` of `p` and one in the direction `dir.flip()`, as well as two points in
    /// either direction perpendicular to `dir` for those points.  
    ///
    /// Mutably borrows `p` and the point connecteed to `p` in the direction `dir`, as well as the newly created control point,
    /// which lies between the two.
    ///
    /// # Notes on Rule 3
    /// Though \[Sederberg et al. 2003\] is not explicitly clear about edge condition (T-junctions imply rule 3 is broken), testing has
    /// revealed that local knot insertion cannot be done on edges connected to a point with one or more edge conditionds.
    pub fn try_local_knot_insertion(
        &mut self,
        p: &Arc<RwLock<TmeshControlPoint<P>>>,
        dir: TmeshDirection,
        knot_ratio: f64,
    ) -> Result<Arc<RwLock<TmeshControlPoint<P>>>> {
        let connection_type = p.read().con_type(dir);
        match connection_type {
            TmeshConnectionType::Edge => return Err(Error::TmeshControlPointNotFound),
            TmeshConnectionType::Tjunction => return Err(Error::TmeshConnectionNotFound),
            TmeshConnectionType::Point => {}
        }

        if !(0.0..=1.0).contains(&knot_ratio) {
            return Err(Error::TmeshInvalidKnotRatio);
        }

        // Rule 3 of T-splines, [Sederberg et al. 2003], states that all (The paper does not specify existing or otherwise,
        // I am assuming that they may or may not exist, however, the connection from the inner two points must not be
        // a T-junction) perpendicular and in-line knot vectors of length 5 centered on the axis
        // of insertion and a distance of at most two knots from the point to be inserted must be equal. See Figure 10 in
        // [Sederberg et al. 2003] for details.
        let mut center_points: Vec<Arc<RwLock<TmeshControlPoint<P>>>> = Vec::with_capacity(4);

        // An example insertion for reference
        //
        //   --<+>--{+}--[+]---+--<+>--
        //      0    1    ~    2   3   <- center_points and knot_vectors indices
        // {+} is p
        // [+] is the new control point to be inserted
        // <+> may or may not exist (can only insert if they are replaced with edge conditions)
        center_points.push({
            let connection_type = p.read().con_type(dir.flip());
            match connection_type {
                // Retrieve connected point after the first read guard has been dropped.
                TmeshConnectionType::Point => p.read().try_connected_point(dir.flip())?,
                TmeshConnectionType::Edge => return Err(Error::TmeshControlPointNotFound),
                TmeshConnectionType::Tjunction => {
                    return Err(Error::TmeshConnectionNotFound);
                }
            }
        });
        center_points.push(Arc::clone(p));
        center_points.push({
            let borrow = p.read();
            borrow.try_connected_point(dir)?
        });
        center_points.push({
            let borrow = center_points[2].read();

            match borrow.con_type(dir.flip()) {
                // Retrieve connected point
                TmeshConnectionType::Point => borrow.try_connected_point(dir)?,
                TmeshConnectionType::Edge => return Err(Error::TmeshControlPointNotFound),
                TmeshConnectionType::Tjunction => {
                    return Err(Error::TmeshConnectionNotFound);
                }
            }
        });

        // Store the first knot vector to compare it to the rest. If any do not match, return an error
        let knot_vec_compare: KnotVector = {
            let point_knots = Self::point_knot_vectors(&center_points[1])?;

            // Depending on the direction of insertion, the S or T knot vectors are needed.
            if dir.horizontal() {
                point_knots.1
            } else {
                point_knots.0
            }
        };
        // Compare knot vectors
        for point in &center_points[1..] {
            // Get knot vectors in both directions for the point
            let point_knots =
                Self::point_knot_vectors(point).map_err(|_| Error::TmeshMalformedMesh)?;

            // Depending on the direction of insertion, the S or T knot vectors are needed.
            let cur_kv = if dir.horizontal() {
                point_knots.1
            } else {
                point_knots.0
            };

            // Compare knot vectors using so_small because knot vector construction uses
            // knot intervals which are prone to small errors.
            if !cur_kv
                .iter()
                .zip(knot_vec_compare.iter())
                .all(|t| (t.0 - t.1).so_small())
            {
                return Err(Error::TmeshKnotVectorsNotEqual);
            }
        }

        // Get d1 - d6. See Figure 10 in [Sederberg et al. 2003].
        let mut d: Vec<f64> = Vec::with_capacity(6);
        // d1 and d2
        for point in &center_points[0..2] {
            d.push(Self::cast_ray(point, dir.flip(), 1).map_err(|_| Error::TmeshMalformedMesh)?[0]);
        }
        // d3
        d.push(
            center_points[1]
                .read()
                .connection_knot(dir)
                .ok_or(Error::TmeshConnectionNotFound)?
                * knot_ratio,
        );
        // d4. `d3` was appended immediately above.
        let d3 = d[2];
        d.push(d3 * ((1.0 / knot_ratio) - 1.0));
        // d5 and d6
        for point in &center_points[2..4] {
            d.push(Self::cast_ray(point, dir, 1).map_err(|_| Error::TmeshMalformedMesh)?[0]);
        }

        let cartesian_points: Vec<P> = center_points.iter().map(|p| *p.read().point()).collect();

        // Equations 5, 6, and 7 from [Sederberg et al. 2003]. Remember that P3 is not a point in either
        // cartesian_points or center_points, and arrays in rust are 0 indexed,
        let p2_prime = ((cartesian_points[0] * d[3])
            + (cartesian_points[1].to_vec() * (d[0] + d[1] + d[2])))
            / (d[0] + d[1] + d[2] + d[3]);

        let p4_prime = ((cartesian_points[3] * d[2])
            + (cartesian_points[2].to_vec() * (d[3] + d[4] + d[5])))
            / (d[2] + d[3] + d[4] + d[5]);

        let p3_prime = ((cartesian_points[1] * (d[3] + d[4]))
            + (cartesian_points[2].to_vec() * (d[1] + d[2])))
            / (d[1] + d[2] + d[3] + d[4]);

        center_points[1].write().set_point(p2_prime);

        center_points[2].write().set_point(p4_prime);

        self.add_control_point(p3_prime, p, dir, knot_ratio)
    }

    /// Absolute knot coordinate interface for local knot insertion (LKI). Tries to insert a control point
    /// at the specified absolute knot coordinates `knot_coords` without changing the shape of the resulting surface.
    /// For details on LKI, see [`Tmesh::try_local_knot_insertion()`]. In order for the function to succeed, an edge must
    /// exist which passes through the knot coordinates `knot_coords`, that is, either two vertical points or horizontal
    /// points straddle the parametric coordinates where the new point is to be inserted.
    ///
    /// # Errors
    /// - `TmeshOutOfBoundsInsertion` if either component of `knot_coords` is not in the range `(0.0, 1.0)`.
    ///
    /// - `TmeshExistingControlPoint` if a control point already exists at the parametric coordinates `knot_coords`.
    ///
    /// - `TmeshMalformedMesh` if intersecting edges are found.
    ///
    /// - `TmeshConnectionNotFound` if no edges are found intersecting the knot coordinates `knot_coords`.
    ///
    /// # Borrows
    /// Immutably borrows every control point in `self`, immutably borrows two points in the direction `dir` of `p`
    /// and one in the direction `dir.flip()`, as well as two points in either direction perpendicular to `dir` for those points.  
    ///
    /// Mutably borrows the two control points which straddle the knot coordinates `knot_coords`, as well as the newly created control point,
    /// which lies at those knot coordinates.
    pub fn try_absolute_local_knot_insertion(
        &mut self,
        knot_coords: (f64, f64),
    ) -> Result<Arc<RwLock<TmeshControlPoint<P>>>> {
        let (point, direction, fraction) = self.locate_straddling_edge(knot_coords)?;
        self.try_local_knot_insertion(&point, direction, fraction)
    }

    /// Convenience wrapper for local knot insertion that automatically inserts intermediate edges
    /// when `try_absolute_local_knot_insertion` fails due to no straddling edge existing at `(s, t)`.
    ///
    /// The method first attempts direct insertion. If no edge straddles the target coordinates, it
    /// scans the mesh for the nearest horizontal or vertical edge that could be extended through
    /// the target point, inserts intermediate control points along that edge using LKI, and retries.
    ///
    /// This is shape-preserving: the surface is unchanged after refinement.
    ///
    /// # Errors
    /// - `TmeshOutOfBoundsInsertion` if coordinates are outside `[0.0, 1.0]`.
    /// - `TmeshExistingControlPoint` if a point already exists at the target.
    /// - `TmeshConnectionNotFound` if no suitable edges can be found even after intermediate insertions.
    /// - `Ok(Arc<RwLock<TmeshControlPoint<P>>>)` on success.
    ///
    /// # Borrows
    /// See [`Tmesh::try_absolute_local_knot_insertion`].
    pub fn refine_at(&mut self, s: f64, t: f64) -> Result<Arc<RwLock<TmeshControlPoint<P>>>> {
        // Try direct insertion first.
        match self.try_absolute_local_knot_insertion((s, t)) {
            Ok(cp) => return Ok(cp),
            Err(Error::TmeshConnectionNotFound) => {}
            Err(e) => return Err(e),
        }

        // No straddling edge found. Create one by inserting a full column or row of
        // intermediate points using LKI. Inferred connections (Rule 2) require matching
        // points on opposite face edges, so we must insert at ALL t-levels (or s-levels)
        // to build a connected column (or row). Insertions are done bottom-to-top (or
        // left-to-right) so each successive point finds its predecessor via Rule 2.

        // Strategy A: Insert a vertical column at s by finding all horizontal edges
        // that straddle s and inserting LKI points at (s, t_level) for each.
        let mut h_t_levels: Vec<f64> = Vec::new();
        for cp in &self.control_points {
            let candidate = {
                let point = cp.read();
                point.get(TmeshDirection::Right).map(|connection| {
                    let (cp_s, cp_t) = point.knot_coordinates();
                    (cp_s, cp_t, connection.1)
                })
            };
            if let Some((cp_s, cp_t, knot_interval)) = candidate
                && cp_s < s
                && cp_s + knot_interval > s
            {
                h_t_levels.push(cp_t);
            }
        }
        // Sort bottom-to-top so inferred connections chain upwards.
        // SAFETY: knot coordinates are finite `f64` values, so `partial_cmp` always returns `Some`.
        h_t_levels.sort_by(f64::total_cmp);
        h_t_levels.dedup_by(|a, b| (*a - *b).so_small());

        if h_t_levels.len() >= 2 {
            for &t_level in &h_t_levels {
                self.try_absolute_local_knot_insertion((s, t_level))?;
            }
            // Retry -- a vertical column now exists at s with edges straddling t.
            return self.try_absolute_local_knot_insertion((s, t));
        }

        // Strategy B: Insert a horizontal row at t.
        let mut v_s_levels: Vec<f64> = Vec::new();
        for cp in &self.control_points {
            let candidate = {
                let point = cp.read();
                point.get(TmeshDirection::Up).map(|connection| {
                    let (cp_s, cp_t) = point.knot_coordinates();
                    (cp_s, cp_t, connection.1)
                })
            };
            if let Some((cp_s, cp_t, knot_interval)) = candidate
                && cp_t < t
                && cp_t + knot_interval > t
            {
                v_s_levels.push(cp_s);
            }
        }
        // SAFETY: knot coordinates are finite `f64` values, so `partial_cmp` always returns `Some`.
        v_s_levels.sort_by(f64::total_cmp);
        v_s_levels.dedup_by(|a, b| (*a - *b).so_small());

        if v_s_levels.len() >= 2 {
            for &s_level in &v_s_levels {
                self.try_absolute_local_knot_insertion((s_level, t))?;
            }
            return self.try_absolute_local_knot_insertion((s, t));
        }

        Err(Error::TmeshConnectionNotFound)
    }

    /// Returns the cartesian point corresponding to the parametric coordinates for `self`. Usually the
    /// parametric coordinates are between 0 and 1 for both `s` and `t`.
    /// Parameters are not clamped to that range, but evaluation requires a finite
    /// parameter and positive basis support.
    ///
    /// # Errors
    /// - `TmeshConnectionNotFound` if `self` contains a non-rectangular grid, in which case generating knot vectors will fail.
    ///
    /// - `TmeshControlPointNotFound` if `self` contains an edge condition inside of its mesh.
    ///
    /// - `NonFiniteParameter` or `TmeshUndefinedParameter` if evaluation is undefined.
    /// - `Ok(P)` if the calculation succeeded. A `P` will be returned which is the T-mesh transformation
    ///   of `(s, t)` into cartesian space.
    ///
    /// # Borrows
    /// Immutably borrows every control point in `self`.
    pub fn try_evaluate(&self, s: f64, t: f64) -> Result<P> {
        if !s.is_finite() || !t.is_finite() {
            return Err(Error::NonFiniteParameter);
        }
        // Generate knot vectors if stale.
        if self.knot_vectors.read().is_none() {
            self.generate_knot_vectors()?;
        }

        let num = self.control_points.len();
        let basis_evaluations: Vec<f64> = {
            let knot_vectors = self.knot_vectors.read();
            let all_kvs = knot_vectors.as_ref().ok_or(Error::TmeshMalformedMesh)?;
            if all_kvs.len() != num {
                return Err(Error::TmeshMalformedMesh);
            }
            let evaluations = all_kvs
                .iter()
                .map(|kvs| {
                    basis_function(s, kvs.0.as_slice()) * basis_function(t, kvs.1.as_slice())
                })
                .collect();
            drop(knot_vectors);
            evaluations
        };

        let numerator = basis_evaluations
            .iter()
            .zip(self.control_points().iter().map(|c| *c.read().point()))
            .fold(P::origin(), |sum, (b, p)| sum + p.to_vec() * *b);

        let denominator: f64 = basis_evaluations.iter().sum();
        if !denominator.is_finite() || denominator <= 0.0 {
            return Err(Error::TmeshUndefinedParameter);
        }
        let point = numerator / denominator;
        if (0..P::DIM).any(|coordinate| !point[coordinate].is_finite()) {
            return Err(Error::TmeshUndefinedParameter);
        }
        Ok(point)
    }
}

/// A read-only glyph snapshot: the formatter does not repeatedly lock mesh
/// points or retain reference-counted geometry solely for display.
struct DisplayPoint {
    horizontal: f64,
    connections: [TmeshConnectionType; 4],
}

impl DisplayPoint {
    const fn connection(&self, direction: TmeshDirection) -> TmeshConnectionType {
        self.connections[direction as usize]
    }
}

struct DisplayRow {
    coordinate: f64,
    points: Vec<DisplayPoint>,
}

impl DisplayRow {
    fn point_at(&self, column: f64) -> Option<&DisplayPoint> {
        self.points
            .iter()
            .find(|point| (point.horizontal - column).so_small())
    }

    fn write(
        &self,
        f: &mut fmt::Formatter<'_>,
        columns: &[f64],
        vertical_connections: &mut [bool],
    ) -> fmt::Result {
        let mut line = String::new();
        let mut left_edge = false;
        let mut right_connected = false;
        for (&column, vertical) in columns.iter().zip(vertical_connections) {
            if let Some(point) = self.point_at(column) {
                if point.connection(TmeshDirection::Left) == TmeshConnectionType::Edge {
                    line.push_str("--");
                    left_edge = true;
                }
                line.push('+');
                *vertical =
                    point.connection(TmeshDirection::Down) != TmeshConnectionType::Tjunction;
                line.push_str(match point.connection(TmeshDirection::Right) {
                    TmeshConnectionType::Edge => "--",
                    TmeshConnectionType::Point => {
                        right_connected = true;
                        "---"
                    }
                    TmeshConnectionType::Tjunction => {
                        right_connected = false;
                        "   "
                    }
                });
            } else if *vertical {
                line.push_str("|   ");
            } else if right_connected {
                line.push_str("----");
            } else {
                line.push_str("    ");
            }
        }
        let padding = if left_edge { "" } else { "  " };
        writeln!(f, "{:.2} {padding}{line}", self.coordinate)
    }
}

struct MeshDisplay {
    columns: Vec<f64>,
    rows: Vec<DisplayRow>,
}

impl MeshDisplay {
    fn from_mesh<P>(mesh: &Tmesh<P>) -> Option<Self> {
        let mut columns = Vec::<f64>::new();
        let mut rows = Vec::<DisplayRow>::new();
        for point in &mesh.control_points {
            let (coordinates, connections) = {
                let guard = point.read();
                let snapshot = (
                    guard.knot_coordinates(),
                    [
                        guard.con_type(TmeshDirection::Up),
                        guard.con_type(TmeshDirection::Right),
                        guard.con_type(TmeshDirection::Down),
                        guard.con_type(TmeshDirection::Left),
                    ],
                );
                drop(guard);
                snapshot
            };
            let (horizontal, vertical) = coordinates;
            if !horizontal.is_finite() || !vertical.is_finite() {
                return None;
            }

            // Preserve the existing first-observed, tolerance-based level
            // representatives. Once grouped, sort by their actual coordinates.
            if !columns
                .iter()
                .any(|column| (column - horizontal).so_small())
            {
                columns.push(horizontal);
            }
            let point = DisplayPoint {
                horizontal,
                connections,
            };
            if let Some(row) = rows
                .iter_mut()
                .find(|row| (row.coordinate - vertical).so_small())
            {
                row.points.push(point);
            } else {
                rows.push(DisplayRow {
                    coordinate: vertical,
                    points: vec![point],
                });
            }
        }
        columns.sort_unstable_by(f64::total_cmp);
        rows.sort_unstable_by(|a, b| b.coordinate.total_cmp(&a.coordinate));
        Some(Self { columns, rows })
    }

    fn write(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Some(top) = self.rows.first() else {
            return f.write_str("<empty T-mesh>");
        };
        let mut vertical_connections = self
            .columns
            .iter()
            .map(|&column| {
                top.point_at(column).is_some_and(|point| {
                    point.connection(TmeshDirection::Up) != TmeshConnectionType::Tjunction
                })
            })
            .collect::<Vec<_>>();
        write_vertical_connections(f, &vertical_connections)?;
        for row in &self.rows {
            row.write(f, &self.columns, &mut vertical_connections)?;
            write_vertical_connections(f, &vertical_connections)?;
        }
        self.write_labels(f, &vertical_connections)
    }

    fn write_labels(
        &self,
        f: &mut fmt::Formatter<'_>,
        vertical_connections: &[bool],
    ) -> fmt::Result {
        let mut labels = [String::new(), String::new()];
        for (index, coordinate) in self.columns.iter().enumerate() {
            if index < 2 {
                write!(labels[index], "{coordinate:.2}")?;
            } else if index.is_multiple_of(2) {
                labels[0].push(if vertical_connections[index - 1] {
                    '|'
                } else {
                    ' '
                });
                write!(labels[0], "   {coordinate:.2}")?;
            } else {
                write!(labels[1], "    {coordinate:.2}")?;
            }
        }
        if self.columns.len().is_multiple_of(2)
            && vertical_connections
                .last()
                .is_some_and(|connected| *connected)
        {
            labels[0].push('|');
        }
        writeln!(f, "       {}", labels[0])?;
        writeln!(f, "           {}", labels[1])
    }
}

fn write_vertical_connections(f: &mut fmt::Formatter<'_>, connections: &[bool]) -> fmt::Result {
    f.write_str("       ")?;
    for &connected in connections {
        f.write_str(if connected { "|   " } else { "    " })?;
    }
    writeln!(f)
}

impl<P> fmt::Display for Tmesh<P> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(display) = MeshDisplay::from_mesh(self) {
            display.write(f)
        } else {
            f.write_str("<malformed T-mesh: nonfinite knot coordinates>")
        }
    }
}

impl<P> Tmesh<P>
where P: Clone
{
    /// Subdivides a mesh by inserting a new control point parametrically halfway between every pair of connected control points
    /// already present in the mesh. This includes any implicit edges created during the subdivision of the mesh. Thus, a 2x2
    /// mesh created with the `new` function will become a 3x3 mesh with a point in the center of the mesh. The cartesian coordinates
    /// of the new control points is determined with a caller-specified closure, `f`, which will be given the two control points
    /// which will be on either side of the new control point. The first point parameter passed to `f` will always be either the
    /// left or bottom control point in a pair, depending on the edge being subdivided.
    ///
    /// # Errors
    /// - `TmeshConnectionInvalidKnotInterval` if a connection is found which has mismatched knot intervals
    ///   depending on which point in the connection is referenced.
    ///
    /// - `Ok()` if the mesh was successfully subdivided.
    ///
    /// # Borrows
    /// Mutably borrows every control point in `self.control_points`.
    pub fn subdivide<F>(&mut self, f: F) -> Result<()>
    where F: Fn(P, P) -> P {
        // Get all (pairs of) control points with horizontal point to point connections
        let righties: Vec<_> = self
            .control_points()
            .iter()
            .filter(|p| p.read().con_type(TmeshDirection::Right) == TmeshConnectionType::Point)
            .map(Arc::clone)
            .collect();

        // Split all the connections in two
        for cont_p in righties {
            // Get the new control point using the caller supplied closure
            let connected = {
                let borrow = cont_p.read();
                borrow.try_connected_point(TmeshDirection::Right)?
            };
            let p = f(
                cont_p.read().point().clone(),
                connected.read().point().clone(),
            );

            self.add_control_point(p, &cont_p, TmeshDirection::Right, 0.5)?;
        }

        // The above for loop will create new connections in the DOWN direction through implicit connections.
        // Thus, the filtering of the downies must happen after addiing the righties.
        let uppies: Vec<_> = self
            .control_points()
            .iter()
            .filter(|p| p.read().con_type(TmeshDirection::Up) == TmeshConnectionType::Point)
            .map(Arc::clone)
            .collect();

        for cont_p in uppies {
            let connected = {
                let borrow = cont_p.read();
                borrow.try_connected_point(TmeshDirection::Up)?
            };
            let p = f(
                cont_p.read().point().clone(),
                connected.read().point().clone(),
            );

            self.add_control_point(p, &cont_p, TmeshDirection::Up, 0.5)?;
        }

        Ok(())
    }
}

impl<P> Clone for Tmesh<P>
where P: Clone
{
    fn clone(&self) -> Self {
        let points_copy = self
            .control_points
            .iter()
            .map(|point| {
                let (position, knot_coordinates) = {
                    let point = point.read();
                    (point.point().clone(), point.knot_coordinates())
                };
                let mut copy = TmeshControlPoint::new(position, 0.0);
                copy.knot_coordinates = knot_coordinates;
                Arc::new(RwLock::new(copy))
            })
            .collect::<Vec<_>>();

        for (index, point) in self.control_points.iter().enumerate() {
            let point = point.read();
            let connections = std::array::from_fn(|direction| {
                point.connections[direction]
                    .as_ref()
                    .and_then(|(connected, interval)| {
                        connected.as_ref().map_or_else(
                            || Some((None, *interval)),
                            |connected| {
                                self.control_points
                                    .iter()
                                    .position(|candidate| Arc::ptr_eq(candidate, connected))
                                    .map(|connected_index| {
                                        (Some(Arc::clone(&points_copy[connected_index])), *interval)
                                    })
                            },
                        )
                    })
            });
            points_copy[index].write().connections = connections;
        }

        Self {
            control_points: points_copy,
            knot_vectors: RwLock::new(None),
        }
    }
}

impl<T> Drop for Tmesh<T> {
    fn drop(&mut self) {
        // Destroy all connections in the mesh so that the only remaining reference to all the points is in
        // self.control_points to prevent leaks
        for p in &self.control_points {
            for dir in TmeshDirection::iter() {
                let _ = p.write().remove_connection(dir);
            }
        }
    }
}

impl<T> Tmesh<T>
where T: Debug + Clone
{
    /// Prints the knot vectors for every point in the mesh.
    ///
    /// # Borrows
    /// Immutably borrows every point in `self.control_points`
    pub fn print_knot_vectors(&self) {
        for point in self.control_points() {
            let cart = {
                let borrow = point.read();
                (*borrow.point()).clone()
            };
            println!("{cart:?}");
            match Self::point_knot_vectors(point) {
                Ok(knot_vectors) => {
                    println!("\tS: {:?}", knot_vectors.0);
                    println!("\tT: {:?}", knot_vectors.1);
                }
                Err(error) => println!("\t<malformed mesh: {error}>"),
            }
            println!();
        }
    }
}
impl<P> Tmesh<P>
where P: ControlPoint<f64> + Debug + Clone
{
    /// Creates a T-mesh from a quad mesh by converting to a T-NURCC, applying
    /// CC subdivision, and extracting a parametric surface patch.
    ///
    /// # Arguments
    /// * `positions` - Vertex positions of the quad mesh.
    /// * `quad_faces` - Quad face indices (each face is 4 vertex indices, CCW winding).
    /// * `subdivision_levels` - Number of CC subdivision iterations.
    ///
    /// # Errors
    /// Propagates quad-mesh validation, T-NURCC subdivision, and T-mesh extraction errors.
    pub fn from_quad_mesh(
        positions: Vec<P>,
        quad_faces: &[[usize; 4]],
        subdivision_levels: usize,
    ) -> Result<Self> {
        let tnurcc = Tnurcc::from_quad_mesh(positions, quad_faces)?;
        tnurcc.to_tmesh(subdivision_levels)
    }

    /// Converts a cubic `BsplineSurface` into a T-mesh with a regular rectangular grid.
    ///
    /// Any cubic B-spline surface is trivially a T-spline with no T-junctions.
    /// This enables converting existing NURBS/B-spline geometry into T-splines
    /// for further refinement or editing.
    ///
    /// # Errors
    /// Returns `TmeshNonCubicDegree` if the surface is not degree 3 in both directions,
    /// or `TmeshMalformedMesh` for invalid control-grid or knot data.
    pub fn from_bspline_surface(surface: &BsplineSurface<P>) -> Result<Self> {
        let control_grid = surface.control_points();
        let columns = control_grid.first().ok_or(Error::TmeshMalformedMesh)?.len();
        if columns == 0 || control_grid.iter().any(|row| row.len() != columns) {
            return Err(Error::TmeshMalformedMesh);
        }
        let horizontal_knots = surface.knot_vector_u();
        let vertical_knots = surface.knot_vector_v();
        let horizontal_degree = checked_degree(horizontal_knots, control_grid.len())?;
        let vertical_degree = checked_degree(vertical_knots, columns)?;
        if horizontal_degree != 3 || vertical_degree != 3 {
            return Err(Error::TmeshNonCubicDegree(
                horizontal_degree,
                vertical_degree,
            ));
        }
        let horizontal = normalized_cubic_centers(horizontal_knots, control_grid.len())?;
        let vertical = normalized_cubic_centers(vertical_knots, columns)?;
        Self::from_rectangular_grid(
            control_grid.iter().flatten().copied(),
            &horizontal,
            &vertical,
        )
    }

    /// Construct a rectangular T-mesh from points in horizontal-major order.
    pub(in crate::t_spline) fn from_rectangular_grid(
        points: impl IntoIterator<Item = P>,
        horizontal: &[f64],
        vertical: &[f64],
    ) -> Result<Self> {
        let count = horizontal
            .len()
            .checked_mul(vertical.len())
            .filter(|&count| count > 0)
            .ok_or(Error::TmeshMalformedMesh)?;
        let mut control_points = Vec::new();
        control_points
            .try_reserve_exact(count)
            .map_err(|_| Error::TmeshMalformedMesh)?;
        let mut points = points.into_iter();
        for &u in horizontal {
            for &v in vertical {
                let point = points.next().ok_or(Error::TmeshMalformedMesh)?;
                let mut control = TmeshControlPoint::new(point, 0.0);
                control.knot_coordinates = (u, v);
                control_points.push(Arc::new(RwLock::new(control)));
            }
        }
        if points.next().is_some() {
            return Err(Error::TmeshMalformedMesh);
        }
        connect_grid(&control_points, horizontal, vertical);
        initialize_boundary_weights(&control_points);
        Ok(Self {
            control_points,
            knot_vectors: RwLock::new(None),
        })
    }
}

type GridPoint<P> = Arc<RwLock<TmeshControlPoint<P>>>;

fn checked_degree(knots: &KnotVector, count: usize) -> Result<usize> {
    knots
        .len()
        .checked_sub(count)
        .and_then(|difference| difference.checked_sub(1))
        .ok_or(Error::TmeshMalformedMesh)
}

/// Each cubic basis uses five consecutive knots, centered at index i+2.
/// Compute its normalized coordinate once for construction and connections.
fn normalized_cubic_centers(knots: &KnotVector, count: usize) -> Result<Vec<f64>> {
    let values = knots.as_slice();
    let min = *values.first().ok_or(Error::TmeshMalformedMesh)?;
    let max = *values.last().ok_or(Error::TmeshMalformedMesh)?;
    let range = max - min;
    if !range.is_finite()
        || values.iter().any(|value| !value.is_finite())
        || values.windows(2).any(|pair| pair[0] > pair[1])
    {
        return Err(Error::TmeshMalformedMesh);
    }
    let centers = values
        .get(2..count.checked_add(2).ok_or(Error::TmeshMalformedMesh)?)
        .ok_or(Error::TmeshMalformedMesh)?;
    Ok(centers
        .iter()
        .map(|&value| {
            if range.so_small() {
                0.5
            } else {
                (value - min) / range
            }
        })
        .collect())
}

/// Link two newly constructed points whose coordinates are already assigned.
fn link_grid_points<P>(
    from: &GridPoint<P>,
    to: &GridPoint<P>,
    direction: TmeshDirection,
    interval: f64,
) {
    from.write().connections[direction as usize] = Some((Some(Arc::clone(to)), interval));
    to.write().connections[direction.flip() as usize] = Some((Some(Arc::clone(from)), interval));
}

fn connect_grid<P>(points: &[GridPoint<P>], horizontal: &[f64], vertical: &[f64]) {
    let width = vertical.len();
    let mut rows = points.chunks_exact(width);
    if let Some(mut left) = rows.next() {
        for (right, knots) in rows.zip(horizontal.windows(2)) {
            let interval = knots[1] - knots[0];
            for (from, to) in left.iter().zip(right) {
                link_grid_points(from, to, TmeshDirection::Right, interval);
            }
            left = right;
        }
    }
    for row in points.chunks_exact(width) {
        for (pair, knots) in row.windows(2).zip(vertical.windows(2)) {
            link_grid_points(&pair[0], &pair[1], TmeshDirection::Up, knots[1] - knots[0]);
        }
    }
}

fn initialize_boundary_weights<P>(points: &[GridPoint<P>]) {
    for point in points {
        let mut guard = point.write();
        for direction in TmeshDirection::iter() {
            let index = direction as usize;
            if !guard.connections[index]
                .as_ref()
                .is_some_and(|connection| connection.0.is_none() && connection.1 == 0.0)
            {
                continue;
            }
            // Preserve the existing nearest interior knot-interval policy.
            let weight = [
                direction.flip(),
                direction.clockwise(),
                direction.anti_clockwise(),
            ]
            .into_iter()
            .find_map(|other| {
                guard.connections[other as usize]
                    .as_ref()
                    .and_then(|connection| connection.0.is_some().then_some(connection.1))
            })
            .unwrap_or(0.1);
            guard.connections[index] = Some((None, weight));
        }
    }
}
