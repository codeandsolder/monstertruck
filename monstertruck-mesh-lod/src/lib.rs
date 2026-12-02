//! Offline indexed-mesh optimization independent of CAD and GPU resource types.
//!
//! Preserve authored vertex identity, including normal and texture seams.
//! Simplification results reference the original source vertices. Cluster
//! construction may instead emit new snapped vertices and their provenance.

use rustc_hash::{FxHashMap, FxHashSet};

pub mod cluster_cut;
mod planar;

use backend::{
    Attributes, Error, Positions, SimplifyOptions, SimplifySettings, VertexFlags, Workspace,
    clusterlod::v2,
};
/// Mesh optimization backend types and algorithms used by offline consumers.
pub use meshoptimizer_rs as backend;

/// Axis-aligned bounds of the referenced source vertices.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds {
    /// Minimum coordinate on each axis.
    min: [f32; 3],
    /// Maximum coordinate on each axis.
    max: [f32; 3],
}

impl Bounds {
    /// Minimum coordinate on each axis.
    #[must_use = "Use the minimum for spatial bounds"]
    pub const fn min(self) -> [f32; 3] { self.min }

    /// Maximum coordinate on each axis.
    #[must_use = "Use the maximum for spatial bounds"]
    pub const fn max(self) -> [f32; 3] { self.max }

    /// Center of the axis-aligned bounds.
    #[must_use = "Use the mesh center when positioning local geometry"]
    pub fn center(self) -> [f32; 3] { std::array::from_fn(|i| self.min[i].midpoint(self.max[i])) }

    /// Radius of a sphere enclosing the axis-aligned bounds.
    ///
    /// # Errors
    /// Returns a numerical error if the radius cannot fit in a finite float.
    pub fn radius(self) -> Result<f32, Error> {
        let center = self.center();
        let delta: [f64; 3] = std::array::from_fn(|i| {
            (f64::from(self.max[i]) - f64::from(center[i]))
                .max(f64::from(center[i]) - f64::from(self.min[i]))
        });
        enclosing_radius(delta[0].hypot(delta[1]).hypot(delta[2]))
    }
}

// Radius is rounded toward the exterior, with one representable float of
// headroom for the much smaller f64 distance computation rounding error.
#[expect(
    clippy::cast_possible_truncation,
    reason = "The checked f64 distance is rounded outward for the f32 storage ABI."
)]
fn enclosing_radius(distance: f64) -> Result<f32, Error> {
    if !distance.is_finite() || distance > f64::from(f32::MAX) {
        return Err(Error::NumericalFailure);
    }
    let radius = distance as f32;
    Ok(if distance == 0.0 {
        0.0
    } else {
        radius.next_up().min(f32::MAX)
    })
}

fn validate_topology(indices: &[u32], vertex_count: usize) -> Result<(), Error> {
    if indices.is_empty() || !indices.len().is_multiple_of(3) {
        return Err(Error::InvalidTopology);
    }
    if indices.iter().any(|&index| index as usize >= vertex_count) {
        return Err(Error::IndexOutOfBounds);
    }
    Ok(())
}

fn extend_bounds(bounds: &mut Bounds, position: [f32; 3]) -> Result<(), Error> {
    if !position.into_iter().all(f32::is_finite) {
        return Err(Error::NumericalFailure);
    }
    for (axis, coordinate) in position.into_iter().enumerate() {
        bounds.min[axis] = bounds.min[axis].min(coordinate);
        bounds.max[axis] = bounds.max[axis].max(coordinate);
    }
    Ok(())
}

const EMPTY_BOUNDS: Bounds = Bounds {
    min: [f32::INFINITY; 3],
    max: [f32::NEG_INFINITY; 3],
};

/// Bounds of an indexed triangle list, without compacting vertex storage.
///
/// # Errors
/// Rejects empty or incomplete triangles, invalid indices and nonfinite positions.
pub fn indexed_bounds<V>(
    vertices: &[V],
    indices: &[u32],
    mut position: impl FnMut(&V) -> [f32; 3],
) -> Result<Bounds, Error> {
    validate_topology(indices, vertices.len())?;
    let mut bounds = EMPTY_BOUNDS;
    for &index in indices {
        extend_bounds(&mut bounds, position(&vertices[index as usize]))?;
    }
    Ok(bounds)
}

/// Enclose the referenced vertices in a sphere with a stable AABB center.
///
/// The returned radius is rounded outward in source coordinate units; no
/// fixed model-space padding or scale-dependent fudge factor is necessary.
/// Triangles are contained by convexity of the sphere.
///
/// # Errors
/// Rejects invalid topology, nonfinite vertices or an unrepresentable radius.
pub fn indexed_sphere<V>(
    vertices: &[V],
    indices: &[u32],
    position: impl Fn(&V) -> [f32; 3],
) -> Result<[f32; 4], Error> {
    let center = indexed_bounds(vertices, indices, &position)?.center();
    let center64 = center.map(f64::from);
    let mut distance = 0.0_f64;
    for &index in indices {
        let point = position(&vertices[index as usize]);
        if !point.into_iter().all(f32::is_finite) {
            return Err(Error::NumericalFailure);
        }
        let delta: [f64; 3] = std::array::from_fn(|i| f64::from(point[i]) - center64[i]);
        distance = distance.max(delta[0].hypot(delta[1]).hypot(delta[2]));
    }
    Ok([center[0], center[1], center[2], enclosing_radius(distance)?])
}

/// Maximum permitted pointwise displacement during planar reduction.
///
/// Attribute budgets use the original scalar channel units. Position error
/// is in source-space distance units, independent of the chosen chart.
#[derive(Clone, Copy, Debug)]
pub struct PlanarBudget<const N: usize> {
    /// Maximum two-sided geometric displacement.
    pub position: f64,
    /// Maximum absolute interpolation change per smoothly interpolated channel.
    pub attributes: [f64; N],
    /// Total spatial-tree and candidate comparisons allowed for tighter overlay proofs.
    /// Zero uses only affine residual envelopes.
    pub overlay_work_limit: usize,
}

impl<const N: usize> PlanarBudget<N> {
    /// Exact geometry and interpolation, without a numerical tolerance.
    pub const EXACT: Self = Self {
        position: 0.0,
        attributes: [0.0; N],
        overlay_work_limit: 0,
    };
}

/// Certificate for the reduction of one input triangle stream.
#[derive(Clone, Copy, Debug)]
pub struct PlanarReduction<const N: usize> {
    /// Number of indices removed.
    pub removed_indices: usize,
    /// Certified two-sided geometric displacement upper bound.
    pub position_error: f64,
    /// Certified maximum channel differences at matching chart coordinates.
    pub attribute_errors: [f64; N],
}

impl<const N: usize> Default for PlanarReduction<N> {
    fn default() -> Self {
        Self {
            removed_indices: 0,
            position_error: 0.0,
            attribute_errors: [0.0; N],
        }
    }
}

/// Compact referenced vertices, retaining their original index identities.
///
/// Attribute order is defined by the caller. A zero-component mesh is valid.
#[derive(Debug)]
pub struct CompactMesh<const N: usize> {
    indices: Vec<u32>,
    positions: Vec<[f32; 3]>,
    attributes: Vec<[f32; N]>,
    source: Vec<u32>,
    bounds: Bounds,
}

impl<const N: usize> CompactMesh<N> {
    /// Compact an indexed triangle list in deterministic first-use order.
    ///
    /// # Errors
    /// Rejects invalid topology, indices, nonfinite data and unsupported
    /// attribute widths.
    pub fn new<V>(
        vertices: &[V],
        indices: &[u32],
        mut extract: impl FnMut(&V) -> ([f32; 3], [f32; N]),
    ) -> Result<Self, Error> {
        validate_topology(indices, vertices.len())?;
        if N > 32 {
            return Err(Error::InvalidLayout);
        }
        let mut remap = FxHashMap::default();
        let mut mesh = Self {
            indices: Vec::with_capacity(indices.len()),
            positions: Vec::new(),
            attributes: Vec::new(),
            source: Vec::new(),
            bounds: EMPTY_BOUNDS,
        };
        for &global in indices {
            let local = match remap.entry(global) {
                std::collections::hash_map::Entry::Occupied(entry) => *entry.get(),
                std::collections::hash_map::Entry::Vacant(entry) => {
                    let local =
                        u32::try_from(mesh.source.len()).map_err(|_| Error::IndexOverflow)?;
                    let (position, attributes) = extract(&vertices[global as usize]);
                    extend_bounds(&mut mesh.bounds, position)?;
                    if !attributes.into_iter().all(f32::is_finite) {
                        return Err(Error::NumericalFailure);
                    }
                    mesh.source.push(global);
                    mesh.positions.push(position);
                    mesh.attributes.push(attributes);
                    entry.insert(local);
                    local
                }
            };
            mesh.indices.push(local);
        }
        Ok(mesh)
    }

    /// Original source indices in compact vertex order.
    #[must_use = "Use provenance to remap the generated geometry"]
    pub fn source_indices(&self) -> &[u32] { &self.source }

    /// Compact triangle indices.
    #[must_use = "Use the indices with the compact vertex arrays"]
    pub fn indices(&self) -> &[u32] { &self.indices }

    /// Compact vertex positions in source coordinates.
    #[must_use = "Use the positions with the compact indices"]
    pub fn positions(&self) -> &[[f32; 3]] { &self.positions }

    /// Bounds of the referenced vertices.
    #[must_use = "Use the bounds for quantization and spatial selection"]
    pub const fn bounds(&self) -> Bounds { self.bounds }

    /// Consume the mesh and retain its original vertex provenance.
    #[must_use = "Use provenance to remap the generated geometry"]
    pub fn into_source_indices(self) -> Vec<u32> { self.source }

    fn attributes(&self) -> Result<Attributes<'_>, Error> {
        Attributes::from_interleaved(self.attributes.as_flattened(), self.source.len(), N, N, 0)
    }

    /// Prepare a cluster builder input with checked attributes and provenance.
    ///
    /// Callers may supply materials, protected attributes, coverage and locks
    /// on the returned backend input before building the hierarchy.
    ///
    /// # Errors
    /// Reports an invalid attribute layout.
    pub fn cluster_input<'a>(&'a self, weights: &'a [f32]) -> Result<v2::BuildMesh<'a>, Error> {
        if weights.len() != N {
            return Err(Error::InvalidLayout);
        }
        let mut input = v2::BuildMesh::new(&self.indices, &self.positions);
        if N != 0 {
            input.attributes = Some(self.attributes()?);
        }
        input.attribute_weights = weights;
        Ok(input)
    }

    /// Reduce planar regions within explicit geometry and attribute budgets.
    ///
    /// Original vertex arrays and provenance remain available. Flags use
    /// compact order. Returned error is relative to the input of this call;
    /// subsequent lossy operations must account for it independently.
    /// Only smoothly interpolated fields are covered by this certificate.
    ///
    /// # Errors
    /// Rejects invalid flag layouts, budgets or unrepresentable source indices.
    pub fn reduce_planar(
        &mut self,
        flags: Option<&[VertexFlags]>,
        budget: PlanarBudget<N>,
    ) -> Result<PlanarReduction<N>, Error> {
        let (indices, reduction) = planar::reduce(self, flags, budget)?;
        if let std::borrow::Cow::Owned(indices) = indices {
            self.indices = indices;
        }
        Ok(reduction)
    }

    /// Bake independent index-only levels from the immutable source mesh.
    ///
    /// Relative backend errors are converted to source coordinate units.
    /// Returned levels strictly decrease in index count and their error is
    /// monotonically nondecreasing. Flags, if present, use compact order.
    /// The caller explicitly selects whether to attempt a zero-error tier.
    ///
    /// # Errors
    /// Reports invalid settings, flags, attributes or numerical results.
    pub fn index_lods(
        &self,
        weights: &[f32],
        flags: Option<&[VertexFlags]>,
        planar: PlanarPrepass,
        settings: impl IntoIterator<Item = SimplifySettings>,
        workspace: &mut Workspace,
    ) -> Result<Vec<IndexLod>, Error> {
        if weights.len() != N || flags.is_some_and(|flags| flags.len() != self.source.len()) {
            return Err(Error::InvalidLayout);
        }
        let reduced = match planar {
            PlanarPrepass::Skip => std::borrow::Cow::Borrowed(self.indices.as_slice()),
            PlanarPrepass::Exact => planar::reduce(self, flags, PlanarBudget::EXACT)?.0,
        };
        let mut levels: Vec<IndexLod> = Vec::new();
        if reduced.len() < self.indices.len() {
            levels.push(IndexLod {
                indices: reduced.iter().map(|&id| self.source[id as usize]).collect(),
                error: 0.0,
            });
        }
        let center = self.bounds.center();
        let centered: Vec<_> = self
            .positions
            .iter()
            .map(|p| std::array::from_fn(|i| p[i] - center[i]))
            .collect();
        let positions = Positions::from_packed(&centered);
        let attributes = self.attributes()?;
        let scale = backend::simplify_scale(positions)?;
        if scale == 0.0 {
            return Ok(levels);
        }
        let mut result = vec![0_u32; reduced.len()];
        let mut previous_count = reduced.len();
        for setting in settings {
            if setting.target_index_count >= previous_count {
                continue;
            }
            let simplified = backend::simplify_with_attributes_into(
                &mut result,
                &reduced,
                positions,
                attributes,
                weights,
                flags,
                setting,
                workspace,
            )?;
            let written = simplified.index_count;
            if written > result.len() || !written.is_multiple_of(3) {
                return Err(Error::InvalidTopology);
            }
            let error = if setting.options.contains(SimplifyOptions::ERROR_ABSOLUTE) {
                simplified.error
            } else {
                simplified.error * scale
            };
            if !error.is_finite() || error < 0.0 {
                return Err(Error::NumericalFailure);
            }
            if written == 0 || written >= previous_count {
                continue;
            }
            let indices = result[..written]
                .iter()
                .map(|&i| {
                    self.source
                        .get(i as usize)
                        .copied()
                        .ok_or(Error::IndexOutOfBounds)
                })
                .collect::<Result<Vec<_>, _>>()?;
            previous_count = written;
            levels.push(IndexLod {
                indices,
                error: levels
                    .last()
                    .map_or(error, |previous| previous.error.max(error)),
            });
            if written == 3 {
                break;
            }
        }
        Ok(levels)
    }
}

/// Explicit policy for the optional zero-error planar LOD tier.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlanarPrepass {
    /// Bake numeric LODs directly from the source stream.
    Skip,
    /// Attempt certified exact-affine retriangulation first.
    Exact,
}

/// One index-only level of detail referring to the original source vertices.
#[derive(Clone, Debug)]
pub struct IndexLod {
    /// Triangle indices in the original vertex array.
    pub indices: Vec<u32>,
    /// Nondecreasing simplifier error in source coordinate units.
    pub error: f32,
}

type PositionKey = [u32; 3];
type EdgeKey = (PositionKey, PositionKey);

fn position_key(position: [f32; 3]) -> PositionKey {
    position.map(|x| if x == 0.0 { 0 } else { x.to_bits() })
}

/// Lock geometric open borders and nonmanifold edges across attribute seams.
///
/// Opposite directed incidences form a manifold edge. All coincident vertex
/// identities at protected positions receive locks, including signed zeros.
///
/// # Errors
/// Rejects invalid topology, indices and nonfinite positions.
pub fn boundary_vertex_locks(
    indices: &[u32],
    positions: &[[f32; 3]],
) -> Result<Vec<VertexFlags>, Error> {
    validate_topology(indices, positions.len())?;
    if positions.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::NumericalFailure);
    }
    let keys: Vec<_> = positions.iter().copied().map(position_key).collect();
    let mut edges = FxHashMap::<EdgeKey, [usize; 2]>::default();
    let mut protected = FxHashSet::default();
    for triangle in indices.as_chunks::<3>().0 {
        let [a, b, c] = triangle.map(|index| keys[index as usize]);
        if a == b || b == c || c == a {
            protected.extend([a, b, c]);
            continue;
        }
        for (from, to) in [(a, b), (b, c), (c, a)] {
            let (edge, direction) = if from < to {
                ((from, to), 0)
            } else {
                ((to, from), 1)
            };
            edges.entry(edge).or_default()[direction] += 1;
        }
    }
    for (edge, counts) in edges {
        if counts != [1, 1] {
            protected.extend(<[PositionKey; 2]>::from(edge));
        }
    }
    Ok(keys
        .into_iter()
        .map(|key| {
            if protected.contains(&key) {
                VertexFlags::LOCK
            } else {
                VertexFlags::EMPTY
            }
        })
        .collect())
}

/// A conservative geometric normal cone, or a disabled cone.
///
/// The first three components are the axis and the fourth is the minimum
/// cosine. Degenerate triangles have no winding. Invalid, empty or folded
/// geometry returns a disabled cone with a negative cosine.
#[must_use = "Use the cone only when its cosine is positive"]
#[expect(
    clippy::cast_possible_truncation,
    reason = "Cone output is the f32 GPU ABI; its cosine is rounded conservatively."
)]
pub fn conservative_cone(positions: &[[f32; 3]], indices: &[u32]) -> [f32; 4] {
    const DISABLED: [f32; 4] = [0.0, 0.0, 0.0, -1.0];
    if validate_topology(indices, positions.len()).is_err() {
        return DISABLED;
    }
    let mut normals = Vec::with_capacity(indices.len() / 3);
    let mut sum = [0.0_f64; 3];
    for triangle in indices.as_chunks::<3>().0 {
        let [origin, second, third] =
            triangle.map(|index| positions[index as usize].map(f64::from));
        if origin
            .into_iter()
            .chain(second)
            .chain(third)
            .any(|x| !x.is_finite())
        {
            return DISABLED;
        }
        let [first_key, second_key, third_key] =
            triangle.map(|index| position_key(positions[index as usize]));
        if first_key == second_key || second_key == third_key || third_key == first_key {
            continue;
        }
        let first_edge: [f64; 3] = std::array::from_fn(|i| second[i] - origin[i]);
        let second_edge: [f64; 3] = std::array::from_fn(|i| third[i] - origin[i]);
        let cross: [f64; 3] = std::array::from_fn(|i| {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            first_edge[j].mul_add(second_edge[k], -first_edge[k] * second_edge[j])
        });
        // The two subtractions, two products and final difference in each
        // cross component have at most five rounding steps. Bound their
        // absolute error by the sum of magnitudes times a conservative gamma.
        let error: [f64; 3] = std::array::from_fn(|i| {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            let magnitude = first_edge[j].abs().mul_add(
                second_edge[k].abs(),
                first_edge[k].abs() * second_edge[j].abs(),
            );
            magnitude * (8.0 * f64::EPSILON)
        });
        let length = cross[0].hypot(cross[1]).hypot(cross[2]);
        let error_length = error[0].hypot(error[1]).hypot(error[2]);
        if length <= error_length {
            // An uncertain near-degenerate normal must not narrow the cone.
            return DISABLED;
        }
        let normal = cross.map(|x| x / length);
        let uncertainty = 2.0 * error_length / length;
        for (component, value) in sum.iter_mut().zip(normal) {
            *component += value;
        }
        normals.push((normal, uncertainty));
    }
    let length = sum[0].hypot(sum[1]).hypot(sum[2]);
    if length == 0.0 {
        return DISABLED;
    }
    let axis = sum.map(|x| (x / length) as f32);
    let axis64 = axis.map(f64::from);
    let axis_length = axis64[0].hypot(axis64[1]).hypot(axis64[2]);
    let min_cos = normals
        .iter()
        .map(|(normal, uncertainty)| {
            normal.iter().zip(axis64).map(|(a, b)| a * b).sum::<f64>() / axis_length - uncertainty
        })
        .fold(1.0_f64, f64::min);
    // Reserve room for f32 axis and dot-product rounding during GPU culling.
    let cosine = 8.0_f32.mul_add(-f32::EPSILON, (min_cos as f32).next_down());
    if cosine > 0.0 {
        [axis[0], axis[1], axis[2], cosine]
    } else {
        DISABLED
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use backend::clusterlod::{default_config, page::QuantGrid};

    #[test]
    fn compaction_preserves_source_index_identity_and_sparse_references() -> Result<(), Error> {
        let vertices = [
            ([f32::NAN; 3], [0.0]),
            ([0.0, 0.0, 0.0], [1.0]),
            ([1.0, 0.0, 0.0], [2.0]),
            ([0.0, 1.0, 0.0], [3.0]),
            ([0.0, 0.0, 0.0], [4.0]),
        ];
        let mesh = CompactMesh::new(&vertices, &[4, 2, 3, 1, 3, 2], |v| *v)?;
        assert_eq!(mesh.source_indices(), &[4, 2, 3, 1]);
        assert_eq!(mesh.indices(), &[0, 1, 2, 3, 2, 1]);
        assert_eq!(mesh.positions()[0], mesh.positions()[3]);
        assert_eq!(mesh.attributes[0], [4.0]);
        assert_eq!(mesh.attributes[3], [1.0]);
        assert_eq!(mesh.bounds().min(), [0.0; 3]);
        assert_eq!(mesh.bounds().max(), [1.0, 1.0, 0.0]);
        assert!(
            mesh.bounds().radius()? >= 0.5_f32.hypot(0.5),
            "radius must enclose every corner"
        );
        Ok(())
    }

    #[test]
    fn indexed_sphere_encloses_referenced_points_without_world_unit_padding() -> Result<(), Error> {
        for scale in [1.0e-20_f32, 1.0, 1.0e20] {
            let points = [
                [-scale, 0., 0.],
                [scale, 0., 0.],
                [0., scale, 0.],
                [f32::NAN; 3],
            ];
            let sphere = indexed_sphere(&points, &[0, 1, 2], |p| *p)?;
            let center = [sphere[0], sphere[1], sphere[2]].map(f64::from);
            for point in &points[..3] {
                let delta: [f64; 3] = std::array::from_fn(|i| f64::from(point[i]) - center[i]);
                assert!(
                    delta[0].hypot(delta[1]).hypot(delta[2]) <= f64::from(sphere[3]),
                    "sphere must contain every referenced point at scale {scale}"
                );
            }
            assert!(
                sphere[3] < 2.0 * scale,
                "radius must not include unrelated vertices or fixed world-unit padding"
            );
        }
        assert_eq!(
            indexed_sphere(&[[7., 8., 9.]], &[0, 0, 0], |p| *p)?,
            [7., 8., 9., 0.],
            "point sphere must have exactly zero radius"
        );
        Ok(())
    }

    #[test]
    fn invalid_inputs_are_rejected_before_backend_execution() {
        let points = [[0.0; 3], [1.0; 3], [f32::INFINITY; 3]];
        for indices in [&[][..], &[0, 1], &[0, 1, 3], &[0, 1, 2]] {
            assert!(
                CompactMesh::<0>::new(&points, indices, |p| (*p, [])).is_err(),
                "bad mesh accepted: {indices:?}"
            );
        }
        assert!(
            CompactMesh::new(&points, &[0, 1, 0], |p| (*p, [f32::NAN])).is_err(),
            "invalid attribute accepted"
        );
        assert!(
            CompactMesh::new(&points, &[0, 1, 0], |p| (*p, [0.0; 33])).is_err(),
            "unsupported attribute width accepted"
        );
    }

    fn grid() -> (Vec<[f32; 3]>, Vec<u32>) {
        const SIDE: u32 = 17;
        let points = (0..SIDE)
            .flat_map(|y| {
                (0..SIDE).map(move |x| {
                    [
                        f32::from(u16::try_from(x).unwrap()),
                        f32::from(u16::try_from(y).unwrap()),
                        0.0,
                    ]
                })
            })
            .collect();
        let indices = (0..SIDE - 1)
            .flat_map(|y| {
                (0..SIDE - 1).flat_map(move |x| {
                    let a = y * SIDE + x;
                    [a, a + 1, a + SIDE, a + 1, a + SIDE + 1, a + SIDE]
                })
            })
            .collect();
        (points, indices)
    }

    #[test]
    fn index_lods_keep_source_indices_and_monotonic_errors() -> Result<(), Error> {
        let (points, indices) = grid();
        let mesh = CompactMesh::<0>::new(&points, &indices, |p| (*p, []))?;
        let settings = [2, 4, 8, 16].map(|divisor| SimplifySettings {
            target_index_count: indices.len() / divisor / 3 * 3,
            target_error: 0.05,
            options: SimplifyOptions::EMPTY,
        });
        let levels = mesh.index_lods(
            &[],
            None,
            PlanarPrepass::Exact,
            settings,
            &mut Workspace::default(),
        )?;
        assert!(!levels.is_empty(), "planar geometry must simplify");
        let mut previous = (indices.len(), 0.0);
        for level in levels {
            assert!(
                level.indices.len() < previous.0,
                "tiers must reduce topology"
            );
            assert!(level.error >= previous.1, "errors must not decrease");
            assert!(
                level.indices.iter().all(|&i| (i as usize) < points.len()),
                "original source indices required"
            );
            previous = (level.indices.len(), level.error);
        }
        Ok(())
    }

    #[test]
    fn geometric_border_locks_include_signed_zero_seams_and_inconsistent_edges() -> Result<(), Error>
    {
        let positions = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [1., 1., 0.],
            [-0., 0., 0.],
        ];
        let flags = boundary_vertex_locks(&[0, 1, 2, 1, 3, 2], &positions)?;
        assert!(
            flags.iter().all(|f| f.contains(VertexFlags::LOCK)),
            "all square border identities must lock"
        );
        // Central fan, with two distinct identities for its center.
        let mut positions = positions[..4].to_vec();
        positions.extend([[0.5, 0.5, 0.], [0.5, 0.5, -0.]]);
        let fan = [0, 1, 4, 1, 3, 5, 3, 2, 4, 2, 0, 5];
        let flags = boundary_vertex_locks(&fan, &positions)?;
        assert!(
            !flags[4].contains(VertexFlags::LOCK) && !flags[5].contains(VertexFlags::LOCK),
            "seam at manifold interior must remain movable"
        );
        let flipped = [0, 1, 4, 1, 5, 3, 3, 2, 4, 2, 0, 5];
        let flags = boundary_vertex_locks(&flipped, &positions)?;
        assert!(
            flags[4].contains(VertexFlags::LOCK) && flags[5].contains(VertexFlags::LOCK),
            "inconsistent edge winding must protect all coincident identities"
        );
        Ok(())
    }

    #[test]
    fn normal_cone_is_scale_independent_and_disables_invalid_or_folded_geometry() {
        for scale in [1.0e-20_f32, 1.0, 1.0e20] {
            let points = [[0., 0., 0.], [scale, 0., 0.], [0., scale, 0.]];
            let cone = conservative_cone(&points, &[0, 1, 2]);
            assert!(
                cone[2] > 0.999 && cone[3] > 0.999,
                "planar cone must remain useful at scale {scale}"
            );
            assert!(
                conservative_cone(&points, &[0, 1, 2, 2, 1, 0])[3] < 0.0,
                "opposite normals must disable culling"
            );
            assert!(
                conservative_cone(&points, &[0, 1, 3])[3] < 0.0,
                "invalid index must disable culling"
            );
        }
    }

    #[test]
    fn cluster_input_preserves_attributes_and_provenance() -> Result<(), Box<dyn std::error::Error>>
    {
        let (points, indices) = grid();
        let mesh = CompactMesh::new(&points, &indices, |p| (*p, [p[0], p[1]]))?;
        let bounds = mesh.bounds();
        let quantization = QuantGrid::from_bounds(bounds.min(), bounds.max(), 24)?;
        let mut input = mesh.cluster_input(&[0.1, 0.1])?;
        input.attribute_protect_mask = 3;
        let locks = boundary_vertex_locks(mesh.indices(), mesh.positions())?;
        input.vertex_lock = Some(&locks);
        let built = v2::build(
            default_config(128)?,
            input,
            quantization,
            &mut Workspace::default(),
        )?;
        assert_eq!(built.attribute_stride, 2);
        assert_eq!(built.positions.len(), built.vertex_source.len());
        assert_eq!(built.attributes.len(), built.positions.len() * 2);
        for (attr, &local) in built
            .attributes
            .as_chunks::<2>()
            .0
            .iter()
            .zip(&built.vertex_source)
        {
            let global = mesh.source_indices()[local as usize];
            let p = points[global as usize];
            assert_eq!(*attr, [p[0], p[1]]);
        }
        assert!(
            !built.clusters.is_empty(),
            "cluster hierarchy must contain geometry"
        );
        Ok(())
    }
}
