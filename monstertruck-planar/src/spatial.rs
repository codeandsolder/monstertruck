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

/// Recognize four unordered axis-aligned rectangle corners in a finite chart.
///
/// Each axis must exceed the caller's minimum extent. Match each point to
/// its nearest bounding-box corner, then require exactly one point per
/// corner. The caller supplies its coordinate comparison policy (e.g.
/// source uncertainty or a strict replay tolerance). This only recognizes
/// corner geometry; it does not certify the topology or order of a loop.
#[must_use = "Use only recognized rectangular bounds."]
pub fn axis_aligned_rectangle_bounds(
    points: &[[f64; 2]],
    min_extent: f64,
    mut coordinate_matches: impl FnMut(f64, f64) -> bool,
) -> Option<([f64; 2], [f64; 2])> {
    if !min_extent.is_finite() || min_extent < 0.0 {
        return None;
    }
    let points: [[f64; 2]; 4] = points.try_into().ok()?;
    let Bounds { min, max } = Bounds::from_points(points)?;
    if (0..2).any(|axis| {
        let extent = max[axis] - min[axis];
        !extent.is_finite() || extent <= min_extent
    }) {
        return None;
    }
    let mut matched = [false; 4];
    for point in points {
        let high = [0, 1].map(|axis| max[axis] - point[axis] < point[axis] - min[axis]);
        let corner = [0, 1].map(|axis| if high[axis] { max[axis] } else { min[axis] });
        if !(0..2).all(|axis| coordinate_matches(point[axis], corner[axis])) {
            return None;
        }
        let index = usize::from(high[0]) + 2 * usize::from(high[1]);
        if std::mem::replace(&mut matched[index], true) {
            return None;
        }
    }
    Some((min, max))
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

#[cfg(test)]
mod rectangle_tests {
    use super::*;

    #[test]
    fn rectangle_corners_are_order_independent_and_allow_explicit_coordinate_error() {
        let points = [[10.0, 4.0], [0.0, 0.0], [0.001, 4.001], [10.001, 0.001]];
        let expected = Some(([0.0, 0.0], [10.001, 4.001]));
        for shift in 0..4 {
            let mut corners = points;
            corners.rotate_left(shift);
            assert_eq!(
                axis_aligned_rectangle_bounds(&corners, 0.01, |a, b| (a - b).abs() <= 0.002),
                expected
            );
            corners.reverse();
            assert_eq!(
                axis_aligned_rectangle_bounds(&corners, 0.01, |a, b| (a - b).abs() <= 0.002),
                expected
            );
        }
        assert!(
            axis_aligned_rectangle_bounds(&points, 0.01, |a, b| (a - b).abs() <= 0.0001).is_none()
        );
    }

    #[test]
    fn rectangle_rejects_missing_corners_even_with_overlapping_tolerance() {
        let duplicate = [[0.0, 0.0], [0.0, 0.0], [0.1, 0.1], [0.1, 0.1]];
        assert!(
            axis_aligned_rectangle_bounds(&duplicate, 0.01, |a, b| (a - b).abs() <= 1.0).is_none()
        );
        let trapezoid = [[0.0, 0.0], [2.0, 0.0], [1.5, 1.0], [0.5, 1.0]];
        assert!(
            axis_aligned_rectangle_bounds(&trapezoid, 0.01, |a, b| (a - b).abs() <= 0.1).is_none()
        );
        let narrow = [[0.0, 0.0], [0.1, 0.0], [0.1, 2.0], [0.0, 2.0]];
        assert!(axis_aligned_rectangle_bounds(&narrow, 0.2, |_, _| true).is_none());
        let nonfinite = [[0.0, 0.0], [f64::NAN, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(axis_aligned_rectangle_bounds(&nonfinite, 0.01, |_, _| true).is_none());
    }
}
