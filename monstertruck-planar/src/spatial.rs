//! Closed two-dimensional AABB broad phase for planar certificates.

#[derive(Clone, Copy, Debug)]
#[expect(
    clippy::redundant_pub_crate,
    reason = "The broad phase is shared only within this crate and must not expose unreachable public types."
)]
pub(super) struct Bounds {
    min: [f64; 2],
    max: [f64; 2],
}

impl Bounds {
    pub(super) fn from_points<const N: usize>(points: [[f64; 2]; N]) -> Option<Self> {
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
#[expect(
    clippy::redundant_pub_crate,
    reason = "The broad phase is shared only within this crate and must not expose unreachable public types."
)]
pub(super) struct Entry<T> {
    pub(super) value: T,
    pub(super) bounds: Bounds,
}

#[expect(
    clippy::redundant_pub_crate,
    reason = "The broad phase is shared only within this crate and must not expose unreachable public types."
)]
pub(super) enum Tree<T> {
    Leaf(Bounds, Vec<Entry<T>>),
    Branch(Bounds, Box<[Self; 2]>),
}

impl<T: Copy + Ord> Tree<T> {
    pub(super) fn build(mut entries: Vec<Entry<T>>) -> Option<Self> {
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
    pub(super) fn visit(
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
