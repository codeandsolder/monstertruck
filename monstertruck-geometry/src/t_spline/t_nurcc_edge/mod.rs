use super::{
    Arc, Error, Result, RwLock, TnurccConnection, TnurccControlPoint, TnurccEdge, TnurccFace,
    TnurccFaceSide, TnurccVertexEnd,
};
use std::fmt;

type Incidences<'a, K, T> = [(K, Option<&'a Arc<RwLock<T>>>); 2];

/// Match authored topology by object identity, never by point coordinates or face indices.
fn shared_incidence<'a, K: Copy, T>(
    first: Incidences<'a, K, T>,
    other: Incidences<'a, K, T>,
) -> impl Iterator<Item = (K, K, &'a Arc<RwLock<T>>)> {
    first.into_iter().flat_map(move |(first_key, first_value)| {
        other
            .into_iter()
            .filter_map(move |(other_key, other_value)| {
                let first_value = first_value?;
                Arc::ptr_eq(first_value, other_value?).then_some((
                    first_key,
                    other_key,
                    first_value,
                ))
            })
    })
}

fn incidence_key<K: Copy, T>(
    incidences: Incidences<'_, K, T>,
    target: &Arc<RwLock<T>>,
) -> Option<K> {
    incidences.into_iter().find_map(|(key, candidate)| {
        candidate
            .filter(|candidate| Arc::ptr_eq(candidate, target))
            .map(|_| key)
    })
}

const CONNECTIONS: [TnurccConnection; 4] = [
    TnurccConnection::LeftCw,
    TnurccConnection::LeftAcw,
    TnurccConnection::RightCw,
    TnurccConnection::RightAcw,
];

const fn connection_at(side: TnurccFaceSide, end: TnurccVertexEnd) -> TnurccConnection {
    use TnurccConnection::{LeftAcw, LeftCw, RightAcw, RightCw};
    use TnurccFaceSide::{Left, Right};
    use TnurccVertexEnd::{Dest, Origin};
    match (side, end) {
        (Left, Origin) => LeftCw,
        (Left, Dest) => LeftAcw,
        (Right, Origin) => RightAcw,
        (Right, Dest) => RightCw,
    }
}

impl<P> TnurccEdge<P> {
    /// Creates a new edge with index `index` and knot interval `knot_interval`, spanning
    /// from `origin` to `dest`. All connections will be to itself, and faces will be set to `None`.
    pub fn new(
        index: usize,
        knot_interval: f64,
        origin: Arc<RwLock<TnurccControlPoint<P>>>,
        dest: Arc<RwLock<TnurccControlPoint<P>>>,
    ) -> Arc<RwLock<Self>> {
        origin.write().valence += 1;
        dest.write().valence += 1;

        let edge = Self {
            index,
            connections: [const { None }; 4],
            face_left: None,
            face_right: None,
            origin,
            dest,
            knot_interval,
        };
        let edge: Arc<RwLock<Self>> = Arc::new(RwLock::new(edge));

        {
            let edge_ref = edge.read();
            edge_ref.origin.write().incoming_edge = Some(Arc::clone(&edge));
            edge_ref.dest.write().incoming_edge = Some(Arc::clone(&edge));
        }

        edge.write()
            .connections
            .fill_with(|| Some(Arc::clone(&edge)));

        edge
    }

    /// Returns the connected edge, or `None` while the edge is incomplete.
    pub fn connection(&self, con: TnurccConnection) -> Option<Arc<RwLock<Self>>> {
        self.connections[con as usize].as_ref().map(Arc::clone)
    }

    /// Replaces the connection `con` with the new edge `other`, returning the old connection.
    pub const fn set_connection(
        &mut self,
        other: Arc<RwLock<Self>>,
        con: TnurccConnection,
    ) -> Option<Arc<RwLock<Self>>> {
        self.connections[con as usize].replace(other)
    }

    /// Returns the next anti-clockwise edge around `self`'s vertex `p`.
    ///
    /// # Returns
    /// - `None` if `p` is not an end of `self`.
    ///
    /// - `Some(edge)` otherwise.
    pub fn acw_edge_from_point(
        &self,
        p: &Arc<RwLock<TnurccControlPoint<P>>>,
    ) -> Option<Arc<RwLock<Self>>> {
        self.acw_edge_from_end(self.point_end(p)?)
    }

    /// Returns the next clockwise edge around `self`'s vertex `p`.
    ///
    /// # Returns
    /// - `None` if `p` is not an end of `self`.
    ///
    /// - `Some(edge)` otherwise.
    pub fn cw_edge_from_point(
        &self,
        p: &Arc<RwLock<TnurccControlPoint<P>>>,
    ) -> Option<Arc<RwLock<Self>>> {
        self.cw_edge_from_end(self.point_end(p)?)
    }

    /// Returns the `n`th anti-clockwise edge around `e`'s vertex `p`.
    ///
    /// # Returns
    /// - `None` if `p` is not a point connected to either end of any edge between and including `e` and
    ///   the destination edge.
    ///
    /// - `Some(edge)` otherwise.
    ///
    /// # Borrows
    /// Immutably borrows every edge connected to `p` between and including `e` and the destination edge.
    pub fn nth_acw_edge_from_point(
        e: Arc<RwLock<Self>>,
        p: &Arc<RwLock<TnurccControlPoint<P>>>,
        n: usize,
    ) -> Option<Arc<RwLock<Self>>> {
        let mut e = e;
        for _ in 0..n {
            e = {
                let borrow = e.read();
                borrow.acw_edge_from_point(p)?
            };
        }
        Some(e)
    }

    /// Returns the `n`th clockwise edge around `e`'s vertex `p`.
    ///
    /// # Returns
    /// - `None` if `p` is not a point connected to either end of any edge between and including `e` and
    ///   the destination edge.
    ///
    /// - `Some(edge)` otherwise.
    ///
    /// # Borrows
    /// Immutably borrows every edge connected to `p` between and including `e` and the destination edge.
    pub fn nth_cw_edge_from_point(
        e: Arc<RwLock<Self>>,
        p: &Arc<RwLock<TnurccControlPoint<P>>>,
        n: usize,
    ) -> Option<Arc<RwLock<Self>>> {
        let mut e = e;
        for _ in 0..n {
            e = {
                let borrow = e.read();
                borrow.cw_edge_from_point(p)?
            };
        }
        Some(e)
    }

    /// Returns the next anti-clockwise edge around `self`'s vertex `end`.
    pub fn acw_edge_from_end(&self, end: TnurccVertexEnd) -> Option<Arc<RwLock<Self>>> {
        // Determine which end the point is connected to on incoming_edge.
        let dir = match end {
            TnurccVertexEnd::Origin => TnurccConnection::LeftCw,
            TnurccVertexEnd::Dest => TnurccConnection::RightCw,
        };

        self.connection(dir)
    }

    /// Returns the next clockwise edge around `self`'s vertex `end`.
    pub fn cw_edge_from_end(&self, end: TnurccVertexEnd) -> Option<Arc<RwLock<Self>>> {
        // Determine which end the point is connected to on incoming_edge.
        let dir = match end {
            TnurccVertexEnd::Origin => TnurccConnection::RightAcw,
            TnurccVertexEnd::Dest => TnurccConnection::LeftAcw,
        };

        self.connection(dir)
    }

    /// Returns the next anti-clockwise edge around `self`'s face `f`.
    ///
    /// # Returns
    /// - `None` if `f` is not on either side of `self`.
    ///
    /// - `Some(edge)` otherwise.
    pub fn acw_edge_from_face(&self, f: &Arc<RwLock<TnurccFace<P>>>) -> Option<Arc<RwLock<Self>>> {
        self.acw_edge_from_side(self.face_side(f)?)
    }

    /// Returns the next anti-clockwise edge around `self`'s face `side`.
    pub fn acw_edge_from_side(&self, side: TnurccFaceSide) -> Option<Arc<RwLock<Self>>> {
        // Determine which end the point is connected to on incoming_edge.
        let dir = match side {
            TnurccFaceSide::Left => TnurccConnection::LeftAcw,
            TnurccFaceSide::Right => TnurccConnection::RightAcw,
        };

        self.connection(dir)
    }

    /// Returns the end that `point` is located on, if any.
    ///
    /// # Returns
    /// - `Some(end)` if `point` is connected to `self`.
    ///
    /// - `None` otherwise.
    pub fn point_end(&self, point: &Arc<RwLock<TnurccControlPoint<P>>>) -> Option<TnurccVertexEnd> {
        incidence_key(self.vertex_incidence(), point)
    }

    const fn vertex_incidence(&self) -> Incidences<'_, TnurccVertexEnd, TnurccControlPoint<P>> {
        [
            (TnurccVertexEnd::Origin, Some(&self.origin)),
            (TnurccVertexEnd::Dest, Some(&self.dest)),
        ]
    }

    /// Returns the point on the end `end`.
    pub fn point_at_end(&self, end: TnurccVertexEnd) -> Arc<RwLock<TnurccControlPoint<P>>> {
        match end {
            TnurccVertexEnd::Origin => Arc::clone(&self.origin),
            TnurccVertexEnd::Dest => Arc::clone(&self.dest),
        }
    }

    /// Returns which side the face `face` is on, if it is on any. Note that the side is always relative to the "vector"
    /// of the edge pointing "up", that is, the source point is the first anti-clockwise point out of the origin dest
    /// pair to be encountered on the left face, and the last anti-clockwise point out of the pair to be encountered on
    /// the right.
    ///
    /// # Returns
    /// - `Some(side)` if `face` is connected to `self`.
    ///
    /// - `None` if `self` is not connected to `face`.
    pub fn face_side(&self, face: &Arc<RwLock<TnurccFace<P>>>) -> Option<TnurccFaceSide> {
        incidence_key(self.face_incidence(), face)
    }

    const fn face_ref(&self, side: TnurccFaceSide) -> Option<&Arc<RwLock<TnurccFace<P>>>> {
        match side {
            TnurccFaceSide::Left => self.face_left.as_ref(),
            TnurccFaceSide::Right => self.face_right.as_ref(),
        }
    }

    fn face_incidence(&self) -> Incidences<'_, TnurccFaceSide, TnurccFace<P>> {
        [TnurccFaceSide::Left, TnurccFaceSide::Right].map(|side| (side, self.face_ref(side)))
    }

    /// Returns the face on the side `side`, if it exists.
    pub fn face_from_side(&self, side: TnurccFaceSide) -> Option<Arc<RwLock<TnurccFace<P>>>> {
        self.face_ref(side).map(Arc::clone)
    }

    /// Get the orientations in `self.connections` which correspond to the connections with the edge `other`.
    ///
    /// # Panics
    /// Panics if `self` has been incorrectly configured with `None` connections.
    #[cfg(test)]
    pub fn connection_orientation(&self, other: &Arc<RwLock<Self>>) -> Vec<TnurccConnection> {
        self.connections
            .iter()
            .enumerate()
            .filter(|(_, connection)| {
                connection
                    .as_ref()
                    .is_some_and(|edge| Arc::ptr_eq(edge, other))
            })
            .map(|(i, _)| TnurccConnection::from_usize(i))
            .collect()
    }

    /// Splits an edge into two, placing a new control point at `p` with index `point_index` between them.
    /// The edge `e` will remain as the edge connecting `e`'s `origin` to the new control point, and a new
    /// conjugate edge will be created between the new control point and `e`'s old `dest`. The index of the new
    /// edge will be `edge_index`. Both faces are copied from `e` to the new edge and connections from the
    /// `dest` end of `e` are connected to the conjugate edge using the `connect` function. All edges
    /// connected to `e.dest` are reconnected to the new edge.
    ///
    /// # Ratio
    /// `ratio` describes the relationship between the knot ratios of the two new edge and `e` prior to calling
    /// `split_edge`. Specifically, the knot interval of the new edge will be `e.knot_interval * (1.0 - ratio)` and
    /// the knot interval of `e` after calling `split_edge` will be `e.knot_interval * ratio`.
    ///
    /// # Returns
    /// - `TnurccMalformedFace` if the connections from the original edge cannot be transfered to the split
    ///   edge conjugate.
    ///
    /// - `Ok(TnurccControlPoint)` if the edge is successfully split.
    ///
    /// # Borrows
    /// Mutably borrows `e`.
    pub fn split_edge(
        e: &Arc<RwLock<Self>>,
        edge_index: usize,
        p: P,
        point_index: usize,
        ratio: f64,
    ) -> Result<Arc<RwLock<TnurccControlPoint<P>>>> {
        // Capture the old destination neighbors before reconnecting either slot:
        // a shared neighbor can occupy both face-side connections.
        let destination_neighbors = {
            let edge = e.read();
            [
                edge.connection(TnurccConnection::LeftAcw)
                    .ok_or(Error::TnurccMalformedFace)?,
                edge.connection(TnurccConnection::RightCw)
                    .ok_or(Error::TnurccMalformedFace)?,
            ]
        };
        let point = Arc::new(RwLock::new(TnurccControlPoint::new(point_index, p)));
        let conjugate = Self::new(
            edge_index,
            (1.0 - ratio) * e.read().knot_interval,
            Arc::clone(&point),
            Arc::clone(&e.read().dest),
        );

        // Creating conjugate increases the valence of dest, but splitting the edge
        // does not increase the valence of any point but p. Thus, decrement the valence
        // to keep the recorded valence correct.
        e.read().point_at_end(TnurccVertexEnd::Dest).write().valence -= 1;

        conjugate.write().face_right = e.read().face_right.as_ref().map(Arc::clone);
        conjugate.write().face_left = e.read().face_left.as_ref().map(Arc::clone);

        e.write().dest = Arc::clone(&point);
        e.write().knot_interval *= ratio;

        point.write().valence = 2;
        point.write().incoming_edge = Some(Arc::clone(e));

        conjugate.read().dest.write().incoming_edge = Some(Arc::clone(&conjugate));

        for (index, other) in destination_neighbors.iter().enumerate() {
            // Self connections are unconnected placeholders, not neighbors
            // to transfer. Connect each real neighbor just once.
            if Arc::ptr_eq(e, other)
                || destination_neighbors[..index]
                    .iter()
                    .any(|previous| Arc::ptr_eq(previous, other))
            {
                continue;
            }
            Self::connect(other, &conjugate).map_err(|_| Error::TnurccMalformedFace)?;
        }

        Self::connect(e, &conjugate).map_err(|_| Error::TnurccMalformedFace)?;

        Ok(point)
    }

    /// Returns the face shared between two edges.
    ///
    /// # Returns
    /// - `None` if no such face exists.
    ///
    /// - `Some(face)` if such a face exists.
    ///  
    /// # Borrows
    /// Immutably borrows `other`.
    ///
    /// # Panics
    /// Panics if any borrow fails.
    pub fn common_face(&self, other: &Arc<RwLock<Self>>) -> Option<Arc<RwLock<TnurccFace<P>>>> {
        shared_incidence(self.face_incidence(), other.read().face_incidence())
            .next()
            .map(|(_, _, face)| Arc::clone(face))
    }

    /// Returns the first shared point, preferring the origin.
    pub fn common_point(
        &self,
        other: &Arc<RwLock<Self>>,
    ) -> Option<Arc<RwLock<TnurccControlPoint<P>>>> {
        shared_incidence(self.vertex_incidence(), other.read().vertex_incidence())
            .next()
            .map(|(_, _, point)| Arc::clone(point))
    }

    /// Connects distinct edges at every consistently oriented shared face corner.
    /// Unrelated connections are left unchanged. A missing or ambiguous incidence
    /// is rejected before either edge's connections are modified.
    pub fn connect(first: &Arc<RwLock<Self>>, other: &Arc<RwLock<Self>>) -> Result<()> {
        if Arc::ptr_eq(first, other) {
            let index = first.read().index;
            return Err(Error::TnurccBadConnectionConditions(index, index));
        }

        let connections = {
            let first = first.read();
            let other = other.read();
            first.connection_plan(&other)?
        };

        // Release the read guards before writing the two edges.
        for (first_direction, other_direction) in CONNECTIONS.into_iter().zip(connections) {
            if let Some(other_direction) = other_direction {
                first
                    .write()
                    .set_connection(Arc::clone(other), first_direction);
                other
                    .write()
                    .set_connection(Arc::clone(first), other_direction);
            }
        }
        Ok(())
    }

    fn connection_plan(&self, other: &Self) -> Result<[Option<TnurccConnection>; 4]> {
        let error = || Error::TnurccBadConnectionConditions(self.index, other.index);
        let mut forward = [None; 4];
        let mut reverse = [None; 4];

        for (first_side, other_side, _) in
            shared_incidence(self.face_incidence(), other.face_incidence())
        {
            for (first_end, other_end, _) in
                shared_incidence(self.vertex_incidence(), other.vertex_incidence())
            {
                // In the same face orientation a boundary enters one edge and
                // leaves the other; reversing the face side reverses that rule.
                if (first_side == other_side) == (first_end == other_end) {
                    continue;
                }

                let first_direction = connection_at(first_side, first_end);
                let other_direction = connection_at(other_side, other_end);
                let first_slot = &mut forward[first_direction as usize];
                let other_slot = &mut reverse[other_direction as usize];
                if first_slot.is_some_and(|direction| direction != other_direction)
                    || other_slot.is_some_and(|direction| direction != first_direction)
                {
                    return Err(error());
                }
                *first_slot = Some(other_direction);
                *other_slot = Some(first_direction);
            }
        }

        if forward.iter().all(Option::is_none) {
            Err(error())
        } else {
            Ok(forward)
        }
    }
}

impl<P> Drop for TnurccEdge<P> {
    fn drop(&mut self) {
        for i in 0..self.connections.len() {
            self.connections[i] = None;
        }

        self.face_left = None;
        self.face_right = None;
    }
}

impl<P> fmt::Display for TnurccEdge<P> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let face_index = |face: &Option<Arc<RwLock<TnurccFace<P>>>>| {
            face.as_ref()
                .map_or_else(|| "-".to_owned(), |face| face.read().index.to_string())
        };
        let edge_index = |edge: &Option<Arc<RwLock<Self>>>| {
            edge.as_ref()
                .map_or_else(|| "-".to_owned(), |edge| edge.read().index.to_string())
        };
        write!(
            f,
            "Index: {}\n\tOrigin: {}\n\tDest: {}\n\tFace Left: {}\n\tFace Right: {}\n{}-----{}\n   |\n{}-----{}",
            self.index,
            self.origin.read().index,
            self.dest.read().index,
            face_index(&self.face_left),
            face_index(&self.face_right),
            edge_index(&self.connections[TnurccConnection::LeftAcw as usize]),
            edge_index(&self.connections[TnurccConnection::RightCw as usize]),
            edge_index(&self.connections[TnurccConnection::LeftCw as usize]),
            edge_index(&self.connections[TnurccConnection::RightAcw as usize]),
        )
    }
}

#[cfg(test)]
mod incidence_tests;
#[cfg(test)]
mod tests;
