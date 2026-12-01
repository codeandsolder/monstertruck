//! Deterministic area-stratified sampling against actual target triangles.
//! This is an inspection statistic, not a certified Hausdorff bound.

use super::{InnerSpace, Point3, point_cloud::distance2_point_triangle};
use crate::spatial_hierarchy::{Bounds, SpatialHierarchy};
use std::num::NonZeroU32;

#[derive(Clone, Copy, Debug)]
struct Triangle {
    points: [Point3; 3],
    area: f64,
}

impl Triangle {
    fn new(points: [Point3; 3]) -> Option<Self> {
        let [first, second, third] = points;
        let area = (second - first).cross(third - first).magnitude() * 0.5;
        area.is_finite().then_some(Self { points, area })
    }

    fn bounds(self) -> Bounds<3> {
        Bounds::from_points(self.points.map(|point| [point.x, point.y, point.z]))
    }

    fn sample(self, sample: u32) -> Point3 {
        let [first, second, third] = self.points;
        // The square root maps uniform square samples to uniform triangle
        // area. Independent radical-inverse coordinates avoid random state.
        let radial = radical_inverse(sample, 2).sqrt();
        let transverse = radical_inverse(sample, 3);
        first
            + (second - first) * (radial * (1.0 - transverse))
            + (third - first) * (radial * transverse)
    }
}

fn radical_inverse(mut index: u32, base: u32) -> f64 {
    let inverse = f64::from(base).recip();
    let mut factor = inverse;
    let mut result = 0.0;
    while index != 0 {
        result = f64::from(index % base).mul_add(factor, result);
        index /= base;
        factor *= inverse;
    }
    result
}

/// Area-stratified directed distance samples, expressed in the input's
/// coordinate units. The maximum is over sampled points only.
#[derive(Clone, Copy, Debug)]
pub struct SampledSurfaceDistance {
    /// Number of sampled surface points.
    pub samples: NonZeroU32,
    /// Root-mean-square distance to the target triangle surface.
    pub rms: f64,
    /// Largest measured distance to the target triangle surface.
    pub maximum: f64,
}

/// Immutable triangle-surface distance index. Uses the shared mesh spatial
/// hierarchy; input triangles may come from any tessellation or polygon soup.
#[derive(Debug)]
pub struct TriangleSurfaceIndex {
    triangles: Vec<Triangle>,
    hierarchy: SpatialHierarchy<3>,
    area: f64,
}

impl TriangleSurfaceIndex {
    /// Build an index from nondegenerate triangles. Returns no index for
    /// empty surfaces or nonfinite input geometry. Zero-area triangles
    /// contribute no area and are excluded from the represented surface.
    #[must_use = "The index is used for surface-distance queries."]
    pub fn new(triangles: impl IntoIterator<Item = [Point3; 3]>) -> Option<Self> {
        let mut entries = Vec::new();
        for points in triangles {
            if points
                .iter()
                .any(|point| !(0..3).all(|axis| point[axis].is_finite()))
            {
                return None;
            }
            let triangle = Triangle::new(points)?;
            if triangle.area > 0.0 {
                entries.push(triangle);
            }
        }
        let hierarchy = SpatialHierarchy::new(&mut entries, Triangle::bounds);
        let area = entries.iter().map(|triangle| triangle.area).sum::<f64>();
        (area.is_finite() && area > 0.0).then_some(Self {
            triangles: entries,
            hierarchy,
            area,
        })
    }

    /// Nearest surface distance squared from a finite point. The target is
    /// triangles, not a cloud of vertices, so different mesh densities are
    /// not themselves a source of distance error.
    #[must_use = "The measured squared distance is returned by this query."]
    pub fn distance2(&self, point: Point3) -> Option<f64> {
        if !(0..3).all(|axis| point[axis].is_finite()) {
            return None;
        }
        self.hierarchy
            .minimum_distance2([point.x, point.y, point.z], |range| {
                self.triangles[range]
                    .iter()
                    .map(|triangle| distance2_point_triangle(point, triangle.points))
                    .fold(f64::INFINITY, f64::min)
            })
    }

    /// Sample equal-area strata of this surface and measure the distance
    /// to another indexed surface. Deterministic, bounded by the requested
    /// sample count. Run both directions for a symmetric comparison.
    #[must_use = "The sampled deviation statistics are the result of the comparison."]
    pub fn sampled_distance_to(
        &self,
        target: &Self,
        samples: NonZeroU32,
    ) -> Option<SampledSurfaceDistance> {
        let count = f64::from(samples.get());
        let mut triangles = self.triangles.iter().copied();
        let mut triangle = triangles.next()?;
        let mut cumulative = triangle.area;
        let mut sum = 0.0;
        let mut maximum = 0.0_f64;
        for index in 0..samples.get() {
            let stratum = (f64::from(index) + 0.5) / count * self.area;
            if cumulative < stratum {
                triangle = triangles.by_ref().find(|next| {
                    cumulative += next.area;
                    cumulative >= stratum
                })?;
            }
            let distance2 = target.distance2(triangle.sample(index + 1))?;
            sum += distance2 / count;
            maximum = maximum.max(distance2);
        }
        Some(SampledSurfaceDistance {
            samples,
            rms: sum.sqrt(),
            maximum: maximum.sqrt(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::Context;

    fn point(x: f64, y: f64, z: f64) -> Point3 { Point3::new(x, y, z) }

    #[test]
    fn nearest_surface_matches_brute_force_for_disjoint_triangles() -> anyhow::Result<()> {
        let triangles = (0..256_u16)
            .map(|id| {
                let x = f64::from(id % 16);
                let y = f64::from(id / 16);
                let z = f64::from(id % 5) * 0.1;
                [point(x, y, z), point(x + 0.8, y, z), point(x, y + 0.8, z)]
            })
            .collect::<Vec<_>>();
        let index =
            TriangleSurfaceIndex::new(triangles.iter().copied()).context("surface index")?;
        for id in 0..128_u16 {
            let query = point(
                f64::from(id % 19) * 0.9,
                f64::from(id % 23) * 0.7,
                f64::from(id % 7) * 0.2,
            );
            let expected = triangles
                .iter()
                .map(|&triangle| distance2_point_triangle(query, triangle))
                .fold(f64::INFINITY, f64::min);
            assert_eq!(index.distance2(query), Some(expected), "{query:?}");
        }
        Ok(())
    }

    #[test]
    fn samples_measure_plane_offset_independently_of_tessellation_density() -> anyhow::Result<()> {
        let first = point(0., 0., 0.);
        let second = point(1., 0., 0.);
        let third = point(0., 1., 0.);
        let fine = point(0.5, 0.5, 0.125);
        let shifted = [first, second, third].map(|p| point(p.x, p.y, 0.125));
        let source = TriangleSurfaceIndex::new([[first, second, third]]).context("source")?;
        let target = TriangleSurfaceIndex::new([
            [shifted[0], shifted[1], fine],
            [shifted[0], fine, shifted[2]],
        ])
        .context("target")?;
        let samples = NonZeroU32::new(2048).context("samples")?;
        for (from, to) in [(&source, &target), (&target, &source)] {
            let distance = from
                .sampled_distance_to(to, samples)
                .context("sampled distance")?;
            assert!((distance.rms - 0.125).abs() < 1e-12);
            assert!((distance.maximum - 0.125).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn microscopic_triangle_interior_is_not_reduced_to_edges() -> anyhow::Result<()> {
        let index = TriangleSurfaceIndex::new([[
            point(0., 0., 0.),
            point(1e-7, 0., 0.),
            point(0., 1e-7, 0.),
        ]])
        .context("tiny triangle")?;
        assert_eq!(index.distance2(point(2e-8, 2e-8, 0.)), Some(0.));
        assert!(TriangleSurfaceIndex::new([[point(f64::NAN, 0., 0.); 3]]).is_none());
        assert!(TriangleSurfaceIndex::new([[point(0., 0., 0.); 3]]).is_none());
        Ok(())
    }
}
