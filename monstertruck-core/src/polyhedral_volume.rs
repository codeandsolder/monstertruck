//! Signed polyhedral integrals in an explicitly chosen coordinate frame.

use crate::{InnerSpace, Point3, Vector3};

/// Surface integral convention. Both yield the signed volume of a closed
/// oriented polyhedron, but represent different integrals on open surfaces.
#[derive(Clone, Copy, Debug)]
pub enum VolumeIntegral {
    /// Oriented tetrahedra with their fourth vertex at the frame origin.
    Tetrahedra,
    /// Integral of local x against the oriented yz area element.
    XFlux,
}

/// Compensated sum of oriented triangle contributions, with no mesh allocation.
/// A common frame origin avoids cancellation from large world coordinates.
#[derive(Clone, Copy, Debug)]
pub struct PolyhedralVolume {
    origin: Point3,
    integral: VolumeIntegral,
    six_volume: f64,
    compensation: f64,
}

impl PolyhedralVolume {
    /// Start an empty integral in the specified frame.
    #[must_use = "use the accumulator to measure the oriented surface"]
    pub const fn new(origin: Point3, integral: VolumeIntegral) -> Self {
        Self {
            origin,
            integral,
            six_volume: 0.0,
            compensation: 0.0,
        }
    }

    #[inline]
    fn add_local_triangle(&mut self, [a, b, c]: [Vector3; 3]) {
        let term = match self.integral {
            VolumeIntegral::Tetrahedra => a.dot(b.cross(c)),
            VolumeIntegral::XFlux => {
                let ab = b - a;
                let ac = c - a;
                (a.x + b.x + c.x) * ab.y.mul_add(ac.z, -ab.z * ac.y)
            }
        };
        let corrected = term - self.compensation;
        let next = self.six_volume + corrected;
        self.compensation = (next - self.six_volume) - corrected;
        self.six_volume = next;
    }

    /// Integrate one oriented triangle.
    #[inline]
    pub fn add_triangle(&mut self, points: [Point3; 3]) {
        self.add_local_triangle(points.map(|point| point - self.origin));
    }

    /// Integrate one polygon by its oriented fan, retaining the supplied
    /// start vertex. Reversing a nonplanar polygon can change its fan.
    /// Missing positions or fewer than three corners return `None` and
    /// leave the accumulator unchanged.
    #[inline]
    pub fn add_polygon(&mut self, points: impl IntoIterator<Item = Option<Point3>>) -> Option<()> {
        let origin = self.origin;
        let mut points = points
            .into_iter()
            .map(|point| point.map(|point| point - origin));
        let a = points.next()??;
        let mut b = points.next()??;
        let c = points.next()??;
        let mut next = *self;
        next.add_local_triangle([a, b, c]);
        b = c;
        for c in points {
            let c = c?;
            next.add_local_triangle([a, b, c]);
            b = c;
        }
        *self = next;
        Some(())
    }

    /// Finite signed integral. This is a geometric volume only for a
    /// closed oriented surface; it does not certify closure or embedding.
    #[must_use = "inspect the integral or its nonfinite indication"]
    pub fn volume(self) -> Option<f64> {
        let volume = self.six_volume / 6.0;
        volume.is_finite().then_some(volume)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translated_closed_tetrahedron_has_same_volume_in_both_forms() {
        let origin = Point3::new(1.0e12, -1.0e12, 1.0e12);
        let points = [
            origin,
            origin + Vector3::unit_x(),
            origin + Vector3::unit_y(),
            origin + Vector3::unit_z(),
        ];
        let faces = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
        for integral in [VolumeIntegral::Tetrahedra, VolumeIntegral::XFlux] {
            for forward in [true, false] {
                let mut sum = PolyhedralVolume::new(origin, integral);
                for mut face in faces {
                    if !forward {
                        face.reverse();
                    }
                    sum.add_polygon(face.map(|id| Some(points[id]))).unwrap();
                }
                let expected = if forward { 1.0 / 6.0 } else { -1.0 / 6.0 };
                assert!((sum.volume().unwrap() - expected).abs() < 1.0e-12);
            }
        }
    }

    #[test]
    fn open_face_retains_the_chosen_integral_and_rejects_missing_corners() {
        let points = [
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 1.0),
        ];
        let origin = Point3::new(0.0, 0.0, 0.0);
        let mut flux = PolyhedralVolume::new(origin, VolumeIntegral::XFlux);
        flux.add_triangle(points);
        assert!(
            flux.add_polygon([Some(points[0]), Some(points[1]), Some(points[2]), None])
                .is_none()
        );
        assert!((flux.volume().unwrap() - 1.0).abs() < 1.0e-12);
        let mut tetrahedra = PolyhedralVolume::new(origin, VolumeIntegral::Tetrahedra);
        tetrahedra.add_polygon(points.map(Some)).unwrap();
        assert!((tetrahedra.volume().unwrap() - 1.0 / 3.0).abs() < 1.0e-12);
    }
}
