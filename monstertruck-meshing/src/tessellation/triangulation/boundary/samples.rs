use super::{Point3, PolylineCurve};
use itertools::Either;
use std::borrow::Cow;

/// An oriented view of a sampled edge; regenerated samples can own their storage.
pub(in crate::tessellation::triangulation) struct OrientedSamples<'a> {
    points: Cow<'a, [Point3]>,
    forward: bool,
}

impl<'a> OrientedSamples<'a> {
    pub(in crate::tessellation::triangulation) const fn borrowed(
        points: &'a [Point3],
        forward: bool,
    ) -> Self {
        Self {
            points: Cow::Borrowed(points),
            forward,
        }
    }

    pub(in crate::tessellation::triangulation) fn owned(
        polyline: PolylineCurve,
        forward: bool,
    ) -> Self {
        Self {
            points: Cow::Owned(polyline.0),
            forward,
        }
    }

    pub(super) fn len(&self) -> usize { self.points.len() }

    pub(super) fn first(&self) -> Option<Point3> { self.iter().next() }

    pub(super) fn iter(&self) -> impl ExactSizeIterator<Item = Point3> + DoubleEndedIterator + '_ {
        if self.forward {
            Either::Left(self.points.iter().copied())
        } else {
            Either::Right(self.points.iter().rev().copied())
        }
    }
}

impl From<PolylineCurve> for OrientedSamples<'_> {
    fn from(polyline: PolylineCurve) -> Self { Self::owned(polyline, true) }
}

/// The projected wire's source points and indices at which edge chains begin.
#[derive(Default)]
pub(in crate::tessellation::triangulation) struct BoundarySamples {
    pub(super) points: Vec<Point3>,
    pub(super) starts: Vec<usize>,
}

impl BoundarySamples {
    /// Append the edge in traversal order, omitting its shared terminal point.
    pub(in crate::tessellation::triangulation) fn push(&mut self, edge: &OrientedSamples<'_>) {
        let count = edge.len().saturating_sub(1);
        if count != 0 {
            self.starts.push(self.points.len());
            self.points.extend(edge.iter().take(count));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oriented_wire_samples_preserve_shared_vertices_and_edge_starts() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let c = Point3::new(1.0, 1.0, 0.0);
        let mid = Point3::new(0.5, 0.0, 0.0);
        let first = [a, mid, b];
        let second = [c, b];
        let mut samples = BoundarySamples::default();
        samples.push(&OrientedSamples::borrowed(&first, true));
        samples.push(&OrientedSamples::borrowed(&second, false));
        samples.push(&OrientedSamples::owned(
            monstertruck_mesh::PolylineCurve(vec![a, c]),
            false,
        ));
        samples.push(&OrientedSamples::borrowed(&[a], true));
        assert_eq!(samples.points, [a, mid, b, c]);
        assert_eq!(samples.starts, [0, 2, 3]);
        assert_eq!(first, [a, mid, b]);
        assert_eq!(second, [c, b]);
    }
}
