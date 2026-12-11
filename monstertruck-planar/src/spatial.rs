//! Closed two-dimensional AABB broad phase for planar certificates.

#[derive(Clone, Copy, Debug)]
/// Finite closed axis-aligned box in a two-dimensional chart.
pub struct Bounds {
    min: [f64; 2],
    max: [f64; 2],
}

impl Bounds {
    /// Enclose all supplied finite points; empty or nonfinite input has no bounds.
    #[must_use = "a query or indexed entry requires finite bounds"]
    pub fn from_points<const N: usize>(points: [[f64; 2]; N]) -> Option<Self> {
        let first = *points.first()?;
        if !points.iter().flatten().all(|value| value.is_finite()) {
            return None;
        }
        let mut result = Self {
            min: first,
            max: first,
        };
        for point in points {
            result = result.union(Self {
                min: point,
                max: point,
            });
        }
        Some(result)
    }

    fn union(self, other: Self) -> Self {
        Self {
            min: std::array::from_fn(|i| self.min[i].min(other.min[i])),
            max: std::array::from_fn(|i| self.max[i].max(other.max[i])),
        }
    }

    fn intersects(self, other: Self) -> bool {
        (0..2).all(|i| self.min[i] <= other.max[i] && other.min[i] <= self.max[i])
    }
}

#[derive(Clone, Copy, Debug)]
/// A spatially indexed value with its complete closed bounds.
pub struct Entry<T> {
    /// Value returned for overlapping queries.
    pub value: T,
    /// Box enclosing the entire value.
    pub bounds: Bounds,
}

enum Node<T> {
    Leaf(Bounds, Vec<Entry<T>>),
    Branch(Bounds, Box<[Self; 2]>),
}

/// Immutable median-split spatial index for complete closed-box queries.
pub struct Tree<T>(Node<T>);

impl<T: Copy + Ord> Tree<T> {
    /// Build a deterministic index of the supplied entries.
    #[must_use = "an empty index has no queryable entries"]
    pub fn build(entries: Vec<Entry<T>>) -> Option<Self> { Node::build(entries).map(Self) }

    /// Visit every entry overlapping `query`, charging node and entry visits
    /// to `work`. Exhausted work or a declined visitor returns `None`.
    #[must_use = "only a complete query may certify absence of overlap"]
    pub fn visit(
        &self,
        query: Bounds,
        work: &mut usize,
        visit: &mut impl FnMut(T) -> Option<()>,
    ) -> Option<()> {
        self.0.visit(query, work, visit)
    }
}

impl<T: Copy + Ord> Node<T> {
    fn build(mut entries: Vec<Entry<T>>) -> Option<Self> {
        // A small leaf avoids per-entry allocation and pointer traversal.
        const LEAF_CAPACITY: usize = 8;
        let bounds = entries
            .iter()
            .map(|entry| entry.bounds)
            .reduce(Bounds::union)?;
        if entries.len() <= LEAF_CAPACITY {
            return Some(Self::Leaf(bounds, entries));
        }
        let extent = std::array::from_fn::<_, 2, _>(|i| bounds.max[i] - bounds.min[i]);
        let axis = usize::from(extent[1] > extent[0]);
        let middle = entries.len() / 2;
        entries.select_nth_unstable_by(middle, |a, b| {
            a.bounds.min[axis]
                .midpoint(a.bounds.max[axis])
                .total_cmp(&b.bounds.min[axis].midpoint(b.bounds.max[axis]))
                .then_with(|| a.value.cmp(&b.value))
        });
        let right = entries.split_off(middle);
        Some(Self::Branch(
            bounds,
            Box::new([Self::build(entries)?, Self::build(right)?]),
        ))
    }

    // Only closed-box overlaps reach the exact narrow phase. Neither
    // rounding a coordinate nor an intersection tolerance is necessary.
    fn visit(
        &self,
        query: Bounds,
        work: &mut usize,
        visit: &mut impl FnMut(T) -> Option<()>,
    ) -> Option<()> {
        *work = work.checked_sub(1)?;
        match self {
            Self::Leaf(bounds, entries) => {
                if bounds.intersects(query) {
                    for entry in entries {
                        *work = work.checked_sub(1)?;
                        if entry.bounds.intersects(query) {
                            visit(entry.value)?;
                        }
                    }
                }
            }
            Self::Branch(bounds, children) => {
                if bounds.intersects(query) {
                    for child in children.as_ref() {
                        child.visit(query, work, visit)?;
                    }
                }
            }
        }
        Some(())
    }
}
