use crate::{
    Attributes, Matrix4, Point3, StandardAttribute, StandardAttributes, StandardVertex, Transform,
    TransformedAttributes, Vector2, Vector3,
};

impl<T: Copy> Attributes<usize> for Vec<T> {
    type Output = T;
    fn get(&self, idx: usize) -> Option<T> { <[T]>::get(self, idx).copied() }
    fn has_vertex(&self, idx: usize) -> bool { idx < self.len() }
}

impl Attributes<StandardVertex> for StandardAttributes {
    type Output = StandardAttribute;
    fn get(&self, v: StandardVertex) -> Option<Self::Output> {
        Some(StandardAttribute {
            position: self.positions.get(v.pos)?,
            uv_coord: match v.uv {
                Some(i) => Some(self.uv_coords.get(i)?),
                None => None,
            },
            normal: match v.nor {
                Some(i) => Some(self.normals.get(i)?),
                None => None,
            },
        })
    }

    fn has_vertex(&self, v: StandardVertex) -> bool {
        v.pos < self.positions.len()
            && v.uv.is_none_or(|index| index < self.uv_coords.len())
            && v.nor.is_none_or(|index| index < self.normals.len())
    }
}

impl StandardAttributes {
    /// Returns the vector of all positions.
    #[inline]
    #[must_use = "Ignoring this result discards the vector of all positions."]
    pub const fn positions(&self) -> &Vec<Point3> { &self.positions }

    /// Returns the mutable slice of all positions.
    #[inline]
    pub fn positions_mut(&mut self) -> &mut [Point3] { &mut self.positions }

    /// Adds a position.
    #[inline]
    pub fn push_position(&mut self, position: Point3) { self.positions.push(position) }

    /// Extend positions by iterator.
    #[inline]
    pub fn extend_positions<I: IntoIterator<Item = Point3>>(&mut self, iter: I) {
        self.positions.extend(iter);
    }

    /// Returns the vector of all uv (texture) coordinates.
    #[inline]
    #[must_use = "Ignoring this result discards the vector of all uv (texture) coordinates."]
    pub const fn uv_coords(&self) -> &Vec<Vector2> { &self.uv_coords }

    /// Returns the mutable slice of all uv (texture) coordinates.
    #[inline]
    pub fn uv_coords_mut(&mut self) -> &mut [Vector2] { &mut self.uv_coords }

    /// Adds a uv (texture) coordinate.
    #[inline]
    pub fn push_uv_coord(&mut self, uv_coord: Vector2) { self.uv_coords.push(uv_coord) }

    /// Extend uv (texture) coordinates by iterator.
    #[inline]
    pub fn extend_uv_coords<I: IntoIterator<Item = Vector2>>(&mut self, iter: I) {
        self.uv_coords.extend(iter);
    }

    /// Returns the vector of all normals.
    #[inline]
    #[must_use = "Ignoring this result discards the vector of all normals."]
    pub const fn normals(&self) -> &Vec<Vector3> { &self.normals }

    /// Returns the mutable slice of all normals.
    #[inline]
    pub fn normals_mut(&mut self) -> &mut [Vector3] { &mut self.normals }

    /// Extend normals by iterator
    #[inline]
    pub fn extend_normals<I: IntoIterator<Item = Vector3>>(&mut self, iter: I) {
        self.normals.extend(iter);
    }
}

impl TransformedAttributes for Vec<Point3> {
    #[inline]
    fn transform_by(&mut self, trans: Matrix4) {
        for point in self.iter_mut() {
            *point = trans.transform_point(*point);
        }
    }
    #[inline]
    fn transformed(&self, trans: Matrix4) -> Self {
        self.iter().map(|p| trans.transform_point(*p)).collect()
    }
}

impl TransformedAttributes for Vec<StandardAttribute> {
    #[inline]
    fn transform_by(&mut self, trans: Matrix4) {
        for attr in self.iter_mut() {
            attr.position = trans.transform_point(attr.position);
            if let Some(normal) = &mut attr.normal {
                *normal = trans.transform_vector(*normal);
            }
        }
    }
    #[inline]
    fn transformed(&self, trans: Matrix4) -> Self {
        self.iter()
            .map(|attr| StandardAttribute {
                position: trans.transform_point(attr.position),
                uv_coord: attr.uv_coord,
                normal: attr.normal.map(|n| trans.transform_vector(n)),
            })
            .collect()
    }
}

impl TransformedAttributes for StandardAttributes {
    #[inline]
    fn transform_by(&mut self, trans: Matrix4) {
        self.positions_mut().iter_mut().for_each(|p| {
            *p = trans.transform_point(*p);
        });
        self.normals_mut().iter_mut().for_each(|n| {
            *n = trans.transform_vector(*n);
        });
    }
    #[inline]
    fn transformed(&self, trans: Matrix4) -> Self {
        Self {
            positions: self
                .positions()
                .iter()
                .map(|&p| trans.transform_point(p))
                .collect(),
            uv_coords: self.uv_coords().clone(),
            normals: self
                .normals()
                .iter()
                .map(|&n| trans.transform_vector(n))
                .collect(),
        }
    }
}
