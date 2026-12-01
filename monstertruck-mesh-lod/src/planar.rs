//! Certified affine region reduction with unchanged source boundaries.

use super::{CompactMesh, Error, PlanarBudget, PlanarReduction, VertexFlags};
use monstertruck_planar::{
    affine::{AffineGraph, ResidualEnvelope},
    domain, edge_key,
    overlay::GraphOverlay,
};
use rustc_hash::FxHashMap;
use std::borrow::Cow;

type Triangle = [usize; 3];

#[derive(Clone, Copy)]
struct Chart {
    axes: [usize; 2],
    height: usize,
    seed: Triangle,
}

impl Chart {
    fn new(positions: &[[f32; 3]], seed: Triangle) -> Option<Self> {
        let [a, b, c] = seed.map(|id| positions[id].map(f64::from));
        let turns = [0, 1, 2].map(|axis| {
            let project = |p: [f64; 3]| [p[(axis + 1) % 3], p[(axis + 2) % 3]];
            domain::turn(project(a), project(b), project(c))
        });
        let height =
            (0..3).max_by(|&left, &right| turns[left].abs().total_cmp(&turns[right].abs()))?;
        let mut axes = [(height + 1) % 3, (height + 2) % 3];
        let turn = turns[height];
        if !turn.is_finite() || turn == 0.0 {
            return None;
        }
        if turn < 0.0 {
            axes.swap(0, 1);
        }
        Some(Self { axes, height, seed })
    }

    fn project(self, p: [f32; 3]) -> [f64; 2] { self.axes.map(|axis| f64::from(p[axis])) }

    const fn sample(self, position: [f32; 3], field: f32) -> [f32; 3] {
        [position[self.axes[0]], position[self.axes[1]], field]
    }

    fn envelope<const N: usize>(
        self,
        mesh: &CompactMesh<N>,
        attribute: Option<usize>,
        budget: f64,
    ) -> Option<ResidualEnvelope> {
        let reference = self.seed.map(|id| {
            let position = mesh.positions[id];
            self.sample(
                position,
                attribute.map_or(position[self.height], |i| mesh.attributes[id][i]),
            )
        });
        ResidualEnvelope::new(AffineGraph::new(reference)?, budget)
    }
}

#[derive(Clone, Copy)]
struct Fields<const N: usize> {
    position: ResidualEnvelope,
    attributes: [ResidualEnvelope; N],
}

impl<const N: usize> Fields<N> {
    fn new(mesh: &CompactMesh<N>, chart: Chart, budget: PlanarBudget<N>) -> Option<Self> {
        let position = chart.envelope(mesh, None, budget.position)?;
        let mut attributes = [position; N];
        for (i, envelope) in attributes.iter_mut().enumerate() {
            *envelope = chart.envelope(mesh, Some(i), budget.attributes[i])?;
        }
        Some(Self {
            position,
            attributes,
        })
    }

    fn include(
        mut self,
        mesh: &CompactMesh<N>,
        chart: Chart,
        triangle: Triangle,
        certified: &[usize],
        stamp: usize,
    ) -> Option<Self> {
        let [a, b, c] = triangle.map(|id| chart.project(mesh.positions[id]));
        let turn = domain::turn(a, b, c);
        if !turn.is_finite() || turn <= 0.0 {
            return None;
        }
        for id in triangle {
            if certified[id] == stamp {
                continue;
            }
            let position = mesh.positions[id];
            self.position = self
                .position
                .extend(chart.sample(position, position[chart.height]))?;
            for (i, envelope) in self.attributes.iter_mut().enumerate() {
                *envelope = envelope.extend(chart.sample(position, mesh.attributes[id][i]))?;
            }
        }
        Some(self)
    }

    fn bounds(self) -> PlanarReduction<N> {
        PlanarReduction {
            removed_indices: 0,
            position_error: self.position.bound(),
            attribute_errors: self.attributes.map(ResidualEnvelope::bound),
        }
    }
}

fn fits<const N: usize>(bounds: PlanarReduction<N>, budget: PlanarBudget<N>) -> bool {
    bounds.position_error <= budget.position
        && bounds
            .attribute_errors
            .into_iter()
            .zip(budget.attributes)
            .all(|(error, limit)| error <= limit)
}

fn record<const N: usize>(reduction: &mut PlanarReduction<N>, bounds: PlanarReduction<N>) {
    reduction.position_error = reduction.position_error.max(bounds.position_error);
    for (accumulated, bound) in reduction
        .attribute_errors
        .iter_mut()
        .zip(bounds.attribute_errors)
    {
        *accumulated = accumulated.max(bound);
    }
}

#[derive(Default)]
struct EdgeUse {
    first: Option<(usize, usize, bool)>,
    second: Option<(usize, usize, bool)>,
    nonmanifold: bool,
}

fn adjacency(triangles: &[Triangle]) -> Vec<[Option<usize>; 3]> {
    let mut edges = FxHashMap::<[usize; 2], EdgeUse>::default();
    for (face, triangle) in triangles.iter().enumerate() {
        for (side, (a, b)) in domain::edges(triangle).take(3).enumerate() {
            let (key, forward) = edge_key(a, b);
            let edge = edges.entry(key).or_default();
            if edge.first.is_none() {
                edge.first = Some((face, side, forward));
            } else if edge.second.is_none() {
                edge.second = Some((face, side, forward));
            } else {
                edge.nonmanifold = true;
            }
        }
    }
    let mut neighbors = vec![[None; 3]; triangles.len()];
    for edge in edges.into_values() {
        if let (Some((a, side_a, forward_a)), Some((b, side_b, forward_b))) =
            (edge.first, edge.second)
            && !edge.nonmanifold
            && a != b
            && forward_a != forward_b
        {
            neighbors[a][side_a] = Some(b);
            neighbors[b][side_b] = Some(a);
        }
    }
    neighbors
}

struct Search<'a, const N: usize> {
    mesh: &'a CompactMesh<N>,
    triangles: &'a [Triangle],
    neighbors: &'a [[Option<usize>; 3]],
    vertex_uses: &'a [usize],
    flags: Option<&'a [VertexFlags]>,
    assigned: Vec<bool>,
    speculated: Vec<bool>,
    certified_vertices: Vec<usize>,
}

struct Patch {
    source: Vec<usize>,
    points: Vec<[f64; 2]>,
    original: Vec<Triangle>,
    retained: Vec<usize>,
}

impl Patch {
    fn tighten<const N: usize>(
        &self,
        mesh: &CompactMesh<N>,
        chart: Chart,
        replacement: &[Triangle],
        bounds: &mut PlanarReduction<N>,
        work: &mut usize,
    ) {
        if *work == 0
            || (bounds.position_error == 0.0
                && bounds.attribute_errors.into_iter().all(|v| v == 0.0))
        {
            return;
        }
        let Some(overlay) = GraphOverlay::new(&self.points, &self.original, replacement, work)
        else {
            return;
        };
        let mut values = Vec::with_capacity(self.source.len());
        let mut tighten = |bound: &mut f64, field: &dyn Fn(usize) -> f32| {
            if *bound > 0.0 {
                values.clear();
                values.extend(self.source.iter().map(|&id| f64::from(field(id))));
                if let Some(error) = overlay.bound(&values) {
                    *bound = bound.min(error);
                }
            }
        };
        tighten(&mut bounds.position_error, &|id| {
            mesh.positions[id][chart.height]
        });
        for (i, bound) in bounds.attribute_errors.iter_mut().enumerate() {
            tighten(bound, &|id| mesh.attributes[id][i]);
        }
    }
}

impl<const N: usize> Search<'_, N> {
    fn grow(
        &mut self,
        chart: Chart,
        seed: usize,
        budget: PlanarBudget<N>,
        speculative: bool,
        region: &mut Vec<usize>,
    ) -> Option<Fields<N>> {
        let mut fields = Fields::new(self.mesh, chart, budget)?;
        // Every seed is attempted at most once in each mode. A triangle
        // stream has at least three indices per seed, so both nonzero
        // stamps are representable without wrapping.
        let stamp = seed * 2 + usize::from(speculative) + 1;
        for id in chart.seed {
            self.certified_vertices[id] = stamp;
        }
        self.assigned[seed] = true;
        region.push(seed);
        let mut cursor = 0;
        while let Some(&face) = region.get(cursor) {
            for &neighbor in self.neighbors[face].iter().flatten() {
                if !(self.assigned[neighbor] || speculative && self.speculated[neighbor])
                    && let Some(next) = fields.include(
                        self.mesh,
                        chart,
                        self.triangles[neighbor],
                        &self.certified_vertices,
                        stamp,
                    )
                {
                    fields = next;
                    for id in self.triangles[neighbor] {
                        self.certified_vertices[id] = stamp;
                    }
                    self.assigned[neighbor] = true;
                    region.push(neighbor);
                }
            }
            cursor += 1;
        }
        Some(fields)
    }

    fn patch(&self, chart: Chart, region: &[usize]) -> Patch {
        let mut map = FxHashMap::<usize, usize>::default();
        let mut source = Vec::new();
        let mut points = Vec::new();
        let mut counts = Vec::<usize>::new();
        let mut original = Vec::with_capacity(region.len());
        for &face in region {
            original.push(self.triangles[face].map(|id| {
                let index = *map.entry(id).or_insert_with(|| {
                    let next = source.len();
                    source.push(id);
                    points.push(chart.project(self.mesh.positions[id]));
                    counts.push(0);
                    next
                });
                counts[index] += 1;
                index
            }));
        }
        // Keep external and explicitly protected vertices as constraints.
        let retained = source
            .iter()
            .enumerate()
            .filter_map(|(local, &id)| {
                (counts[local] != self.vertex_uses[id]
                    || self
                        .flags
                        .is_some_and(|flags| flags[id] != VertexFlags::EMPTY))
                .then_some(local)
            })
            .collect();
        Patch {
            source,
            points,
            original,
            retained,
        }
    }

    fn replacement(
        &self,
        chart: Chart,
        region: &[usize],
        fields: Fields<N>,
        budget: PlanarBudget<N>,
        work: &mut usize,
    ) -> Option<(Vec<Triangle>, PlanarReduction<N>)> {
        if region.len() <= 2 {
            return None;
        }
        let patch = self.patch(chart, region);
        let result = domain::retriangulate_patch(&patch.points, &patch.original, &patch.retained)?;
        let mut bounds = fields.bounds();
        patch.tighten(self.mesh, chart, &result, &mut bounds, work);
        fits(bounds, budget).then(|| {
            (
                result
                    .into_iter()
                    .map(|tri| tri.map(|id| patch.source[id]))
                    .collect(),
                bounds,
            )
        })
    }

    fn undo_speculation(&mut self, region: &mut Vec<usize>) {
        for face in region.drain(..) {
            self.assigned[face] = false;
            self.speculated[face] = true;
        }
    }
}

fn append_indices(
    output: &mut Vec<u32>,
    triangles: impl IntoIterator<Item = Triangle>,
) -> Result<(), Error> {
    for id in triangles.into_iter().flatten() {
        output.push(u32::try_from(id).map_err(|_| Error::IndexOverflow)?);
    }
    Ok(())
}

#[expect(
    clippy::redundant_pub_crate,
    reason = "Reduction is internal to CompactMesh; the private module must not export an unreachable public API."
)]
pub(super) fn reduce<'a, const N: usize>(
    mesh: &'a CompactMesh<N>,
    flags: Option<&[VertexFlags]>,
    budget: PlanarBudget<N>,
) -> Result<(Cow<'a, [u32]>, PlanarReduction<N>), Error> {
    if !std::iter::once(budget.position)
        .chain(budget.attributes)
        .all(|value| value.is_finite() && value >= 0.0)
    {
        return Err(Error::InvalidParameter);
    }
    if flags.is_some_and(|flags| flags.len() != mesh.positions.len()) {
        return Err(Error::InvalidLayout);
    }
    let triangles: Vec<_> = mesh
        .indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|triangle| triangle.map(|id| id as usize))
        .collect();
    let neighbors = adjacency(&triangles);
    let mut vertex_uses = vec![0_usize; mesh.positions.len()];
    for &id in &mesh.indices {
        vertex_uses[id as usize] += 1;
    }
    let mut search = Search {
        mesh,
        triangles: &triangles,
        neighbors: &neighbors,
        vertex_uses: &vertex_uses,
        flags,
        assigned: vec![false; triangles.len()],
        speculated: vec![false; triangles.len()],
        certified_vertices: vec![0; mesh.positions.len()],
    };
    let mut output = Vec::with_capacity(mesh.indices.len());
    let mut region = Vec::new();
    let mut reduction = PlanarReduction::default();
    let mut work = budget.overlay_work_limit;
    // A broad attempt permits arbitrary variation in nonzero-budget fields.
    // Only the final certified overlay (or sufficient residual envelope)
    // can accept it. Each face participates in at most one broad attempt.
    let relax = |limit: f64| if limit > 0.0 { f64::MAX } else { 0.0 };
    let broad = PlanarBudget {
        position: relax(budget.position),
        attributes: budget.attributes.map(relax),
        overlay_work_limit: 0,
    };
    let lossy = budget.position > 0.0 || budget.attributes.into_iter().any(|limit| limit > 0.0);
    for (seed, &triangle) in triangles.iter().enumerate() {
        if search.assigned[seed] {
            continue;
        }
        region.clear();
        if let Some(chart) = Chart::new(&mesh.positions, triangle) {
            if lossy && work > 0 && !search.speculated[seed] {
                if let Some(fields) = search.grow(chart, seed, broad, true, &mut region)
                    && let Some((replacement, bounds)) =
                        search.replacement(chart, &region, fields, budget, &mut work)
                {
                    record(&mut reduction, bounds);
                    append_indices(&mut output, replacement)?;
                    continue;
                }
                search.undo_speculation(&mut region);
            }
            if let Some(fields) = search.grow(chart, seed, budget, false, &mut region)
                && let Some((replacement, bounds)) =
                    search.replacement(chart, &region, fields, budget, &mut work)
            {
                record(&mut reduction, bounds);
                append_indices(&mut output, replacement)?;
                continue;
            }
        }
        if region.is_empty() {
            search.assigned[seed] = true;
            region.push(seed);
        }
        append_indices(&mut output, region.iter().map(|&face| triangles[face]))?;
    }
    // Preserve original triangle order when there was no certified reduction.
    if output.len() == mesh.indices.len() {
        return Ok((Cow::Borrowed(&mesh.indices), reduction));
    }
    reduction.removed_indices = mesh.indices.len() - output.len();
    Ok((Cow::Owned(output), reduction))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PlanarPrepass;
    use crate::backend::{SimplifyOptions, SimplifySettings, Workspace};

    const FAN: [u32; 12] = [0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4];
    const POINTS: [[f32; 3]; 5] = [
        [0., 0., 0.],
        [2., 0., 2.],
        [2., 2., 4.],
        [0., 2., 2.],
        [1., 1., 2.],
    ];

    #[test]
    fn unchanged_planar_prepass_retains_original_index_allocation() -> Result<(), Error> {
        let mut mesh = CompactMesh::new(&POINTS, &FAN, |p| (*p, [p[0] * p[1]]))?;
        let original = mesh.indices.as_ptr();
        let indices = mesh.indices.clone();
        let reduction = mesh.reduce_planar(None, PlanarBudget::EXACT)?;
        assert_eq!(reduction.removed_indices, 0);
        assert_eq!(mesh.indices.as_ptr(), original);
        assert_eq!(mesh.indices, indices);
        Ok(())
    }

    #[test]
    fn affine_tilted_patch_reduces_at_zero_error() -> Result<(), Error> {
        let mesh = CompactMesh::new(&POINTS, &FAN, |p| (*p, [p[0], p[1], p[2] * 2.]))?;
        let lods = mesh.index_lods(
            &[1.; 3],
            None,
            PlanarPrepass::Exact,
            [],
            &mut Workspace::default(),
        )?;
        assert_eq!(
            lods.len(),
            1,
            "certified reduction is available independently of approximate targets"
        );
        assert_eq!(lods[0].indices.len(), 6, "fan becomes two triangles");
        assert_eq!(
            lods[0].error.to_bits(),
            0.0_f32.to_bits(),
            "same affine geometry"
        );
        assert!(
            lods[0].indices.iter().all(|&id| id < 4),
            "only original boundary IDs"
        );
        Ok(())
    }

    #[test]
    fn nonaffine_channels_and_height_are_not_erased() -> Result<(), Error> {
        let mut mesh = CompactMesh::new(&POINTS, &FAN, |p| (*p, [p[0] * p[1]]))?;
        assert_eq!(
            mesh.reduce_planar(None, PlanarBudget::EXACT)?
                .removed_indices,
            0,
            "nonaffine interpolation needs a separate error allowance"
        );
        let mut points = POINTS;
        points[4][2] = points[4][2].next_up();
        let mut mesh = CompactMesh::<0>::new(&points, &FAN, |p| (*p, []))?;
        assert_eq!(
            mesh.reduce_planar(None, PlanarBudget::EXACT)?
                .removed_indices,
            0,
            "one ulp of nonplanarity must not be reported as zero error"
        );
        Ok(())
    }

    #[test]
    fn protected_and_externally_incident_vertices_survive() -> Result<(), Error> {
        let mut mesh = CompactMesh::<0>::new(&POINTS, &FAN, |p| (*p, []))?;
        let mut flags = vec![VertexFlags::EMPTY; mesh.positions.len()];
        let center = mesh
            .source_indices()
            .iter()
            .position(|&id| id == 4)
            .ok_or(Error::InvalidTopology)?;
        flags[center] = VertexFlags::LOCK;
        assert_eq!(
            mesh.reduce_planar(Some(&flags), PlanarBudget::EXACT)?
                .removed_indices,
            0,
            "locked interior vertex cannot disappear"
        );
        let mut points = POINTS.to_vec();
        points.extend([[1., 1., 3.], [1., 2., 3.]]);
        let mut indices = FAN.to_vec();
        indices.extend([4, 5, 6]);
        let mut mesh = CompactMesh::<0>::new(&points, &indices, |p| (*p, []))?;
        assert_eq!(
            mesh.reduce_planar(None, PlanarBudget::EXACT)?
                .removed_indices,
            0,
            "vertex incident on another region must survive"
        );
        Ok(())
    }

    #[test]
    fn protected_interior_vertex_does_not_prevent_reducing_dense_patch() -> Result<(), Error> {
        let points: Vec<_> = (0_u16..5)
            .flat_map(|y| {
                (0_u16..5).map(move |x| {
                    let (x, y) = (f32::from(x), f32::from(y));
                    [x, y, x + y]
                })
            })
            .collect();
        let indices: Vec<_> = (0_u32..4)
            .flat_map(|y| {
                (0_u32..4).flat_map(move |x| {
                    let a = y * 5 + x;
                    [a, a + 1, a + 6, a, a + 6, a + 5]
                })
            })
            .collect();
        let mut mesh = CompactMesh::new(&points, &indices, |p| (*p, [p[0], p[1]]))?;
        let mut flags = vec![VertexFlags::EMPTY; mesh.positions.len()];
        let center = mesh
            .source_indices()
            .iter()
            .position(|&id| id == 12)
            .ok_or(Error::InvalidTopology)?;
        flags[center] = VertexFlags::LOCK;
        let removed = mesh
            .reduce_planar(Some(&flags), PlanarBudget::EXACT)?
            .removed_indices;
        assert_eq!(
            removed, 48,
            "32 triangles become 16 with boundary and center retained"
        );
        assert_eq!(
            mesh.indices().len(),
            48,
            "all unlocked interior vertices can disappear"
        );
        assert!(
            mesh.indices().iter().any(|&id| id as usize == center),
            "protected interior vertex must survive"
        );
        Ok(())
    }

    #[test]
    fn bounded_nonplanar_height_and_attributes_use_independent_budgets() -> Result<(), Error> {
        // Seed triangle is horizontal; both interior deviation and the
        // change of the seed reference's slope contribute to the envelope.
        let points = [
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 2., 0.],
            [0., 2., 0.],
            [1., 1., 0.125],
        ];
        let create = || CompactMesh::new(&points, &FAN, |p| (*p, [p[2] * 2., p[0]]));
        let mut mesh = create()?;
        let result = mesh.reduce_planar(
            None,
            PlanarBudget {
                position: 0.26,
                attributes: [0.52, 0.],
                overlay_work_limit: 0,
            },
        )?;
        assert_eq!(
            result.removed_indices, 6,
            "explicit allowances permit the patch reduction"
        );
        assert!(
            (0.125..=0.26).contains(&result.position_error),
            "reported geometric bound must cover the removed center"
        );
        assert!(
            (0.25..=0.52).contains(&result.attribute_errors[0]),
            "reported field bound covers its displacement"
        );
        assert_eq!(
            result.attribute_errors[1].to_bits(),
            0.0_f64.to_bits(),
            "affine channel remains exact"
        );
        let mut mesh = create()?;
        let result = mesh.reduce_planar(
            None,
            PlanarBudget {
                position: 0.26,
                attributes: [0.1, 0.],
                overlay_work_limit: 0,
            },
        )?;
        assert_eq!(
            result.removed_indices, 0,
            "attribute budget independently prevents the reduction"
        );
        let mut mesh = create()?;
        let result = mesh.reduce_planar(
            None,
            PlanarBudget {
                position: 0.1,
                attributes: [1., 0.],
                overlay_work_limit: 0,
            },
        )?;
        assert_eq!(
            result.removed_indices, 0,
            "geometric budget independently prevents the reduction"
        );
        assert!(
            mesh.reduce_planar(
                None,
                PlanarBudget {
                    position: f64::NAN,
                    attributes: [0.; 2],
                    overlay_work_limit: 0,
                }
            )
            .is_err(),
            "invalid budget rejected"
        );
        Ok(())
    }

    #[test]
    fn overlay_accepts_bounded_patch_that_exceeds_seed_residual_width() -> Result<(), Error> {
        let points = [
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 2., 0.],
            [0., 2., 0.],
            [1., 1., 0.125],
        ];
        let create = || CompactMesh::new(&points, &FAN, |p| (*p, [p[2] * 2., p[0]]));
        let budget = PlanarBudget {
            position: 0.13,
            attributes: [0.26, 0.],
            overlay_work_limit: 0,
        };
        let mut mesh = create()?;
        assert_eq!(
            mesh.reduce_planar(None, budget)?.removed_indices,
            0,
            "seed residual width alone is insufficient"
        );
        let mut mesh = create()?;
        let report = mesh.reduce_planar(
            None,
            PlanarBudget {
                overlay_work_limit: 10_000,
                ..budget
            },
        )?;
        assert_eq!(
            report.removed_indices, 6,
            "overlay should accept the same patch with its true smaller error"
        );
        assert!(
            (0.125..0.13).contains(&report.position_error),
            "tight bound on the center height"
        );
        assert!(
            (0.25..0.26).contains(&report.attribute_errors[0]),
            "tight attribute bound"
        );
        assert_eq!(
            report.attribute_errors[1].to_bits(),
            0.0_f64.to_bits(),
            "zero-budget affine channel remains exact"
        );
        let mut mesh = create()?;
        let report = mesh.reduce_planar(
            None,
            PlanarBudget {
                overlay_work_limit: 1,
                ..budget
            },
        )?;
        assert_eq!(
            report.removed_indices, 0,
            "work exhaustion cannot accept uncertified approximation"
        );
        Ok(())
    }

    #[test]
    fn skipping_planar_prepass_leaves_exact_source_stream() -> Result<(), Error> {
        let mesh = CompactMesh::<0>::new(&POINTS, &FAN, |p| (*p, []))?;
        let tiers = mesh.index_lods(
            &[],
            None,
            PlanarPrepass::Skip,
            [],
            &mut Workspace::default(),
        )?;
        assert!(
            tiers.is_empty(),
            "no implicit exact-affine tier when prepass is disabled"
        );
        assert_eq!(mesh.indices().len(), FAN.len(), "source remains unchanged");
        Ok(())
    }

    #[test]
    fn numeric_simplification_can_follow_certified_reduction() -> Result<(), Error> {
        let mesh = CompactMesh::<0>::new(&POINTS, &FAN, |p| (*p, []))?;
        let lods = mesh.index_lods(
            &[],
            None,
            PlanarPrepass::Exact,
            [SimplifySettings {
                target_index_count: 3,
                target_error: 0.01,
                options: SimplifyOptions::LOCK_BORDER,
            }],
            &mut Workspace::default(),
        )?;
        assert_eq!(
            lods.first().map(|lod| lod.indices.len()),
            Some(6),
            "certified tier precedes approximate levels"
        );
        Ok(())
    }
}
