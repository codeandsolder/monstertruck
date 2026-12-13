//! Continuous same-parameter deviation of a filled triangle from a rational
//! tensor surface. Reuse the rational product hull proof with a triangular
//! domain mask: a rectangular cell outside the actual triangle must never
//! be interpreted as a geometric violation of that triangle.

use super::{
    MAX_PRODUCT_TERMS, MAX_REFINEMENT_STEPS, Net, Proof, TensorDeviationCertificate,
    TensorDeviationOptions, difference_net, extract, validate_options,
};
use crate::{
    analytic_bezier_partition::active_knot_partition,
    analytic_tensor_partition::{extract_polynomial, restrict},
    prelude::{BsplineSurface, Point2, Point3, Vector4},
};
use monstertruck_core::interval::Interval;

type Barycentric = [Interval; 3];
type IntervalPoint = [Interval; 3];

#[derive(Clone, Copy)]
pub(super) struct TriangleMask([[Barycentric; 2]; 2]);

impl TriangleMask {
    // Each barycentric coordinate is affine, so the four corner extrema
    // enclose its values throughout a rectangle. Exclude only a cell
    // provably outside a complete triangle half-plane.
    pub(super) fn outside(self) -> bool {
        (0..3).any(|axis| self.0.iter().flatten().all(|corner| corner[axis].hi < 0.0))
    }

    pub(super) fn contains_corner(self, u: usize, v: usize) -> bool {
        self.0[u][v].iter().all(|coordinate| coordinate.lo >= 0.0)
    }

    pub(super) fn split(self, along_u: bool) -> [Self; 2] {
        let middle = |a: Barycentric, b: Barycentric| {
            std::array::from_fn(|axis| a[axis].scale(0.5).add_outward(b[axis].scale(0.5)))
        };
        let [[a, b], [c, d]] = self.0;
        if along_u {
            let mid = [middle(a, c), middle(b, d)];
            [Self([[a, b], mid]), Self([mid, [c, d]])]
        } else {
            let [left, right] = [middle(a, b), middle(c, d)];
            [Self([[a, left], [c, right]]), Self([[left, b], [right, d]])]
        }
    }
}

fn sub2(a: [Interval; 2], b: [Interval; 2]) -> [Interval; 2] {
    std::array::from_fn(|axis| a[axis].sub_outward(b[axis]))
}

fn cross(a: [Interval; 2], b: [Interval; 2]) -> Interval {
    a[0].mul_outward(b[1]).sub_outward(a[1].mul_outward(b[0]))
}

struct TriangleMap {
    uv: [Interval; 2],
    edges: [[Interval; 2]; 2],
    determinant: Interval,
    vertices: [IntervalPoint; 3],
    bounds: [[f64; 2]; 2],
}

impl TriangleMap {
    fn new(uv: [Point2; 3], points: [Point3; 3], origin: [f64; 3]) -> Option<Self> {
        if uv
            .iter()
            .any(|point| !point.x.is_finite() || !point.y.is_finite())
            || points
                .iter()
                .any(|point| !point.x.is_finite() || !point.y.is_finite() || !point.z.is_finite())
        {
            return None;
        }
        let bounds = std::array::from_fn(|axis| {
            let values = uv.map(|point| point[axis]);
            [
                values.into_iter().fold(f64::INFINITY, f64::min),
                values.into_iter().fold(f64::NEG_INFINITY, f64::max),
            ]
        });
        let [a, b, c] = uv.map(|point| [Interval::point(point.x), Interval::point(point.y)]);
        let edges = [sub2(b, a), sub2(c, a)];
        let determinant = cross(edges[0], edges[1]);
        if !determinant.finite() || !determinant.directed() {
            return None;
        }
        let vertices = points.map(|point| {
            std::array::from_fn(|axis| {
                Interval::point(point[axis]).sub_outward(Interval::point(origin[axis]))
            })
        });
        Some(Self {
            uv: a,
            edges,
            determinant,
            vertices,
            bounds,
        })
    }

    fn barycentric(&self, uv: [f64; 2]) -> Option<Barycentric> {
        let relative = sub2(uv.map(Interval::point), self.uv);
        let b = cross(relative, self.edges[1]).checked_div(self.determinant)?;
        let c = cross(self.edges[0], relative).checked_div(self.determinant)?;
        let a = Interval::point(1.0).sub_outward(b).sub_outward(c);
        a.finite().then_some([a, b, c])
    }

    fn mask(&self, u: [f64; 2], v: [f64; 2]) -> Option<TriangleMask> {
        Some(TriangleMask([
            [
                self.barycentric([u[0], v[0]])?,
                self.barycentric([u[0], v[1]])?,
            ],
            [
                self.barycentric([u[1], v[0]])?,
                self.barycentric([u[1], v[1]])?,
            ],
        ]))
    }

    // The affine extension of the actual physical triangle is exactly
    // represented by the degree (1,1) Bernstein control net of its
    // values at the four rectangle corners.
    fn affine_net(&self, mask: TriangleMask) -> Net {
        mask.0
            .into_iter()
            .map(|row| {
                row.into_iter()
                    .map(|[_, b, c]| {
                        let value = |axis: usize| {
                            let [start, end_b, end_c] = self.vertices.map(|point| point[axis]);
                            start
                                .add_outward(end_b.sub_outward(start).mul_outward(b))
                                .add_outward(end_c.sub_outward(start).mul_outward(c))
                        };
                        [value(0), value(1), value(2), Interval::point(1.0)]
                    })
                    .collect()
            })
            .collect()
    }
}

fn overlapping_intervals(cuts: &[f64], bounds: [f64; 2]) -> Option<std::ops::Range<usize>> {
    if bounds[0] < *cuts.first()? || bounds[1] > *cuts.last()? {
        return None;
    }
    let start = cuts
        .partition_point(|&cut| cut < bounds[0])
        .saturating_sub(1);
    let end = cuts
        .partition_point(|&cut| cut <= bounds[1])
        .min(cuts.len() - 1);
    Some(start..end)
}

/// Reusable interval Bernstein representation of a positive-weight rational
/// tensor surface, partitioned at every original positive knot interval.
///
/// Extract once per surface and reuse for every triangle. The model certifies
/// a physical displacement bound at corresponding UV locations, not just
/// distance to an infinite approximating carrier.
pub struct TensorFacetModel {
    u: Vec<f64>,
    v: Vec<f64>,
    patches: Vec<Net>,
    origin: [f64; 3],
}

impl TensorFacetModel {
    /// Extract the exact active-domain knot partition and outward-rounded
    /// homogeneous control nets. Invalid or resource-exhausted inputs
    /// have no model.
    #[must_use = "a continuous facet proof requires a valid tensor model"]
    pub fn new(surface: &BsplineSurface<Vector4>) -> Option<Self> {
        let controls = surface.control_points();
        let first = controls.first()?.first()?;
        let u = active_knot_partition(surface.knot_vector_u().as_ref(), controls.len())?;
        let v = active_knot_partition(surface.knot_vector_v().as_ref(), controls.first()?.len())?;
        let origin = [first.x / first.w, first.y / first.w, first.z / first.w];
        if !origin.iter().all(|value| value.is_finite()) {
            return None;
        }
        let patches = extract(surface, &u, &v, origin)?;
        Self::from_partition(u, v, patches, origin)
    }

    /// Build the same proof model directly from a polynomial tensor spline.
    #[must_use = "a continuous facet proof requires a valid tensor model"]
    pub fn from_polynomial(surface: &BsplineSurface<Point3>) -> Option<Self> {
        let controls = surface.control_points();
        let first = controls.first()?.first()?;
        let u = active_knot_partition(surface.knot_vector_u().as_ref(), controls.len())?;
        let v = active_knot_partition(surface.knot_vector_v().as_ref(), controls.first()?.len())?;
        let origin = [first.x, first.y, first.z];
        if !origin.iter().all(|value| value.is_finite()) {
            return None;
        }
        let patches = extract_polynomial(surface, &u, &v, origin)?;
        Self::from_partition(u, v, patches, origin)
    }

    fn from_partition(
        u: Vec<f64>,
        v: Vec<f64>,
        patches: Vec<Net>,
        origin: [f64; 3],
    ) -> Option<Self> {
        if patches.len() != (u.len() - 1).checked_mul(v.len() - 1)? {
            return None;
        }
        Some(Self {
            u,
            v,
            patches,
            origin,
        })
    }

    /// Certify the complete UV triangle against its actual filled physical
    /// triangle, using their common affine barycentric correspondence.
    ///
    /// The upper bound covers all corresponding points, even across knots.
    /// This implies both directed distances between these two parameterized
    /// patches; callers still own finite-trim membership and chart validity.
    /// None means the budget could not be proved, not necessarily a violation.
    #[must_use = "a sampled facet is not a continuous deviation certificate"]
    pub fn certify(
        &self,
        uv: [Point2; 3],
        points: [Point3; 3],
        options: TensorDeviationOptions,
    ) -> Option<TensorDeviationCertificate> {
        validate_options(options)?;
        let map = TriangleMap::new(uv, points, self.origin)?;
        let u = overlapping_intervals(&self.u, map.bounds[0])?;
        let v = overlapping_intervals(&self.v, map.bounds[1])?;
        let mut proof = Proof {
            options,
            visited: 0,
            upper: 0.0,
            work: MAX_REFINEMENT_STEPS,
        };
        let mut terms = MAX_PRODUCT_TERMS;
        let mut rectangles = 0_usize;
        for i in u {
            for j in v.clone() {
                let source = [[self.u[i], self.u[i + 1]], [self.v[j], self.v[j + 1]]];
                let region = std::array::from_fn(|axis| {
                    [
                        source[axis][0].max(map.bounds[axis][0]),
                        source[axis][1].min(map.bounds[axis][1]),
                    ]
                });
                let mask = map.mask(region[0], region[1])?;
                if mask.outside() {
                    continue;
                }
                rectangles = rectangles.checked_add(1)?;
                let patch = self
                    .patches
                    .get(i.checked_mul(self.v.len() - 1)?.checked_add(j)?)?;
                let restricted = restrict(patch, source, region, &mut proof.work)?;
                let difference = difference_net(&restricted, &map.affine_net(mask), &mut terms)?;
                proof.visit_domain(&difference, 0, Some(mask))?;
            }
        }
        (rectangles > 0).then_some(TensorDeviationCertificate {
            upper_bound: proof.upper,
            knot_rectangles: rectangles,
            visited_cells: proof.visited,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::{KnotVector, NurbsSurface, ParametricSurface};

    fn options(max_deviation: f64) -> TensorDeviationOptions {
        TensorDeviationOptions {
            max_deviation,
            max_depth: 24,
            cell_budget: 65_536,
        }
    }

    #[test]
    fn only_actual_triangle_domain_controls_the_certificate() {
        // z = u*v. The UV triangle u+v<=1 has zero-valued vertices and
        // a maximum filled-facet deviation of 1/4 at (1/2,1/2).
        // The enclosing rectangle has deviation 1, outside the triangle.
        let controls = (0..=1)
            .map(|u| {
                (0..=1)
                    .map(|v| Vector4::new(f64::from(u), f64::from(v), f64::from(u * v), 1.0))
                    .collect()
            })
            .collect();
        let surface = BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(1), KnotVector::bezier_knot(1)),
            controls,
        );
        let model = TensorFacetModel::new(&surface).expect("bilinear patch");
        let uv = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 1.0),
        ];
        let points = uv.map(|p| Point3::new(p.x, p.y, 0.0));
        let certificate = model
            .certify(uv, points, options(0.26))
            .expect("whole triangular region is within budget");
        assert!(certificate.upper_bound >= 0.25 && certificate.upper_bound <= 0.26);
        assert!(model.certify(uv, points, options(0.24)).is_none());
        assert!(
            model
                .certify(
                    [uv[0], uv[2], uv[1]],
                    [points[0], points[2], points[1]],
                    options(0.26)
                )
                .is_some()
        );
    }

    #[test]
    fn tiny_triangle_does_not_require_subdividing_the_whole_knot_span() {
        let controls = (0..=1)
            .map(|u| {
                (0..=1)
                    .map(|v| Vector4::new(f64::from(u), f64::from(v), f64::from(u * v), 1.0))
                    .collect()
            })
            .collect();
        let surface = BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(1), KnotVector::bezier_knot(1)),
            controls,
        );
        let model = TensorFacetModel::new(&surface).expect("bilinear patch");
        let uv = [
            Point2::new(0.3, 0.3),
            Point2::new(0.3000001, 0.3),
            Point2::new(0.3, 0.3000001),
        ];
        let points = uv.map(|p| Point3::new(p.x, p.y, p.x * p.y));
        let certificate = model
            .certify(
                uv,
                points,
                TensorDeviationOptions {
                    max_deviation: 1.0e-10,
                    max_depth: 0,
                    cell_budget: 1,
                },
            )
            .expect("actual tiny facet fits within its local control hull");
        assert!(certificate.upper_bound <= 1.0e-10);
    }

    #[test]
    fn narrow_original_knot_span_cannot_hide_a_facet_violation() {
        let peak = 0.5 + 1.0e-10;
        let end = 0.5 + 2.0e-10;
        let controls = [(0.0, 0.0), (0.5, 0.0), (peak, 0.1), (end, 0.0), (1.0, 0.0)]
            .into_iter()
            .map(|(u, z)| [0.0, 1.0].map(|v| Vector4::new(u, v, z, 1.0)).to_vec())
            .collect();
        let surface = BsplineSurface::new_unchecked(
            (
                KnotVector::from(vec![0.0, 0.0, 0.5, peak, end, 1.0, 1.0]),
                KnotVector::bezier_knot(1),
            ),
            controls,
        );
        let model = TensorFacetModel::new(&surface).expect("positive narrow knot intervals");
        let uv = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 1.0),
        ];
        let points = uv.map(|p| Point3::new(p.x, p.y, 0.0));
        assert!(model.certify(uv, points, options(0.09)).is_none());
        let certificate = model
            .certify(uv, points, options(0.101))
            .expect("bounded localized bump");
        assert!(certificate.upper_bound >= 0.1 && certificate.upper_bound <= 0.101);
        assert_eq!(certificate.knot_rectangles, 4);
    }

    #[test]
    fn actual_rational_facet_with_displaced_vertices_is_bounded() {
        let controls = vec![
            vec![
                Vector4::new(0.0, 0.0, 0.0, 1.0),
                Vector4::new(0.0, 2.0, 0.0, 2.0),
            ],
            vec![
                Vector4::new(3.0, 0.0, 0.0, 3.0),
                Vector4::new(4.0, 4.0, 0.0, 4.0),
            ],
        ];
        let surface = BsplineSurface::new_unchecked(
            (KnotVector::bezier_knot(1), KnotVector::bezier_knot(1)),
            controls,
        );
        let model = TensorFacetModel::new(&surface).expect("rational patch");
        let actual = NurbsSurface::new(surface);
        let uv = [
            Point2::new(0.2, 0.2),
            Point2::new(0.3, 0.2),
            Point2::new(0.2, 0.3),
        ];
        let points = uv.map(|p| actual.evaluate(p.x, p.y));
        assert!(model.certify(uv, points, options(0.01)).is_some());
        let shifted = points.map(|p| Point3::new(p.x, p.y, p.z + 0.02));
        assert!(model.certify(uv, shifted, options(0.01)).is_none());
    }
}
