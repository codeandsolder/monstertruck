//! Preserve the spatial rank of boundary loops in the shared edge sample table.
//!
//! A chord error bound alone permits a small curved loop to collapse into a
//! line or point. Refining a face's private trim would introduce T-junctions;
//! refine the common topological edges before any incident face is meshed.

use super::ParametricSurface3D;
use super::edge_accuracy::{refine_incident_chains, refined_chain};
use super::{
    CompressedEdge, CompressedEdgeIndex, CompressedEdgeUse, CompressedFace, CompressedTrimmedFace,
    Edge, HashMap, InnerSpace, KERNEL_EPSILON, Parallelizable, Point3, PolylineCurve,
    PolylineableCurve, PreMeshableSurface, SP, Shell, Vector3,
    boundary::{BoundarySamples, OrientedSamples, PolyBoundaryPiece, needs_boundary_refinement},
    sample_curve_with_min_points,
};
use itertools::Itertools;
use monstertruck_topology::{EdgeId, GeometryAccess};
#[cfg(not(target_arch = "wasm32"))]
use rayon::prelude::*;
use rustc_hash::FxHashSet as HashSet;
use std::hash::Hash;

#[derive(Default)]
struct BoundaryRank {
    origin: Option<Point3>,
    axis: Option<Vector3>,
}

impl BoundaryRank {
    fn spans_area(&mut self, polyline: &PolylineCurve) -> bool {
        polyline.iter().any(|&point| {
            let origin = *self.origin.get_or_insert(point);
            let delta = point - origin;
            let epsilon2 = KERNEL_EPSILON * KERNEL_EPSILON;
            if let Some(axis) = self.axis {
                axis.cross(delta).magnitude2() > epsilon2 * axis.magnitude2()
            } else {
                if delta.magnitude2() > epsilon2 {
                    self.axis = Some(delta);
                }
                false
            }
        })
    }
}

/// Find a finer common sample chain with non-collinear spatial points. A
/// genuinely degenerate loop (for example a collapsed pole) is left alone.
fn refine_wire<'a, C: PolylineableCurve + 'a>(
    curves: &(impl Iterator<Item = (&'a C, usize)> + Clone),
    tolerance: f64,
) -> Option<Vec<PolylineCurve>> {
    if !tolerance.is_finite() {
        return None;
    }
    let mut chord = tolerance;
    loop {
        let samples = curves
            .clone()
            .map(|(curve, count)| {
                let minimum = count.saturating_mul(2).saturating_sub(1).max(3);
                sample_curve_with_min_points(curve, chord, minimum)
            })
            .collect::<Vec<_>>();
        let mut rank = BoundaryRank::default();
        if samples.iter().any(|polyline| rank.spans_area(polyline)) {
            return Some(samples);
        }
        if chord <= KERNEL_EPSILON {
            return None;
        }
        chord = (chord * 0.5).max(KERNEL_EPSILON);
    }
}

/// Refine rank-deficient indexed loops using their shared edge identities.
/// The resulting sample chains are shared by every incident face.
fn refine_indexed_boundaries<'a, C, E: 'a>(
    original: &[CompressedEdge<C>],
    sampled: &mut [CompressedEdge<PolylineCurve>],
    wires: impl Iterator<Item = &'a [E]>,
    index: impl Fn(&E) -> usize,
    tolerance: f64,
) where
    C: PolylineableCurve,
{
    for wire in wires.filter(|wire| !wire.is_empty()) {
        if wire.iter().any(|edge| index(edge) >= sampled.len()) {
            continue;
        }
        let mut rank = BoundaryRank::default();
        if wire
            .iter()
            .any(|edge| rank.spans_area(&sampled[index(edge)].curve))
        {
            continue;
        }
        let indices = wire.iter().map(&index).unique().collect::<Vec<_>>();
        let curves = indices
            .iter()
            .map(|&i| (&original[i].curve, sampled[i].curve.len()));
        if let Some(replacements) = refine_wire(&curves, tolerance) {
            for (i, curve) in indices.into_iter().zip(replacements) {
                sampled[i].curve = curve;
            }
        }
    }
}

/// The live topology uses the same rule as compressed and imported topology.
pub(super) fn refine_live_boundaries<C: PolylineableCurve, S>(
    shell: &Shell<Point3, C, S>,
    sampled: &HashMap<EdgeId<C>, Edge<Point3, PolylineCurve>>,
    tolerance: f64,
) {
    for wire in shell
        .face_iter()
        .flat_map(monstertruck_topology::Face::absolute_boundaries)
    {
        if wire.is_empty() || wire.iter().any(|edge| !sampled.contains_key(&edge.id())) {
            continue;
        }
        let mut rank = BoundaryRank::default();
        if wire
            .iter()
            .any(|edge| sampled[&edge.id()].with_geometry(|polyline| rank.spans_area(polyline)))
        {
            continue;
        }
        let edges = wire.iter().unique_by(|edge| edge.id()).collect::<Vec<_>>();
        let curves = edges
            .iter()
            .map(|edge| {
                (
                    edge.curve(),
                    sampled[&edge.id()].with_geometry(|polyline| polyline.len()),
                )
            })
            .collect::<Vec<_>>();
        if let Some(replacements) = refine_wire(
            &curves.iter().map(|(curve, count)| (curve, *count)),
            tolerance,
        ) {
            for (edge, curve) in edges.into_iter().zip(replacements) {
                sampled[&edge.id()].set_curve(curve);
            }
        }
    }
}

/// A cached face projection, including the topology check used to decide
/// whether the common edge sample table must be refined.
struct ProjectedBoundary {
    pieces: Option<Vec<PolyBoundaryPiece>>,
    needs_refinement: bool,
}

impl ProjectedBoundary {
    fn new(pieces: Option<Vec<PolyBoundaryPiece>>, surface: &impl PreMeshableSurface) -> Self {
        let needs_refinement = pieces
            .as_ref()
            .is_some_and(|pieces| needs_boundary_refinement(pieces.clone(), surface));
        Self {
            pieces,
            needs_refinement,
        }
    }

    const fn usable(&self) -> bool { self.pieces.is_some() && !self.needs_refinement }
}

struct ProjectedFaces<'a, F, K> {
    faces: &'a [F],
    projected: Vec<ProjectedBoundary>,
    incidence: Vec<Vec<K>>,
    initial_usable: Vec<bool>,
}

impl<F: Parallelizable, K: Clone + Eq + Hash> ProjectedFaces<'_, F, K> {
    fn reproject_changed<State: Parallelizable>(
        &mut self,
        state: &State,
        changed: &HashSet<K>,
        project: &(impl Fn(&State, usize, &F) -> ProjectedBoundary + Parallelizable),
    ) {
        let affected = self
            .incidence
            .iter()
            .enumerate()
            .filter(|(_, edges)| edges.iter().any(|edge| changed.contains(edge)))
            .map(|(index, _)| index)
            .collect::<Vec<_>>();
        let faces = self.faces;
        let reproject = |&index: &usize| (index, project(state, index, &faces[index]));
        #[cfg(not(target_arch = "wasm32"))]
        let replacements: Vec<_> = affected.par_iter().map(reproject).collect();
        #[cfg(target_arch = "wasm32")]
        let replacements: Vec<_> = affected.iter().map(reproject).collect();
        for (index, replacement) in replacements {
            self.projected[index] = replacement;
        }
    }

    /// Keep only shared-chain refinements that repair a projection. If a
    /// refinement invalidates a previously usable incident face, restore its
    /// touched edges too. Each iteration removes at least one tentative
    /// replacement; a repaired face whose supporting samples are restored is
    /// reconsidered on the next iteration.
    fn reconcile<State: Parallelizable>(
        &mut self,
        state: &mut State,
        mut original: HashMap<K, PolylineCurve>,
        project: &(impl Fn(&State, usize, &F) -> ProjectedBoundary + Parallelizable),
        mut restore: impl FnMut(&mut State, &K, PolylineCurve),
        requires_projection_repair: bool,
    ) {
        while !original.is_empty() {
            let transitions = self
                .projected
                .iter()
                .zip(&self.initial_usable)
                .zip(&self.incidence);
            let repaired: HashSet<_> = transitions
                .clone()
                .filter(|((face, initial), _)| !**initial && face.usable())
                .flat_map(|(_, edges)| edges.iter().cloned())
                .collect();
            let regressed: HashSet<_> = transitions
                .filter(|((face, initial), _)| **initial && !face.usable())
                .flat_map(|(_, edges)| edges.iter().cloned())
                .collect();
            let restore_keys: HashSet<_> = original
                .keys()
                .filter(|edge| {
                    (requires_projection_repair && !repaired.contains(edge))
                        || regressed.contains(edge)
                })
                .cloned()
                .collect();
            if restore_keys.is_empty() {
                break;
            }
            for edge in &restore_keys {
                if let Some(samples) = original.remove(edge) {
                    restore(state, edge, samples);
                }
            }
            self.reproject_changed(state, &restore_keys, project);
        }
    }
}

/// Project faces once, then invalidate only the incident faces of a changed
/// edge. Both projection and final tessellation consume the same sample table.
/// The cache is also the actual input to triangulation, not a second projection.
fn refine_projected_boundaries<State: Parallelizable, F: Parallelizable, K: Clone + Eq + Hash>(
    state: &mut State,
    faces: &[F],
    tolerance: f64,
    project: impl Fn(&State, usize, &F) -> ProjectedBoundary + Parallelizable,
    face_edges: impl Fn(&F) -> Vec<K>,
    (mut refine, mut restore): (
        impl FnMut(&mut State, &K, f64) -> Option<PolylineCurve>,
        impl FnMut(&mut State, &K, PolylineCurve),
    ),
    accuracy: impl FnOnce(&mut State, &[F], &[Vec<K>]) -> HashMap<K, PolylineCurve>,
) -> Vec<Option<Vec<PolyBoundaryPiece>>> {
    #[cfg(not(target_arch = "wasm32"))]
    let projected: Vec<_> = faces
        .par_iter()
        .enumerate()
        .map(|(index, face)| project(state, index, face))
        .collect();
    #[cfg(target_arch = "wasm32")]
    let projected: Vec<_> = faces
        .iter()
        .enumerate()
        .map(|(index, face)| project(state, index, face))
        .collect();
    let incidence = faces.iter().map(face_edges).collect::<Vec<_>>();
    let initial_usable = projected
        .iter()
        .map(ProjectedBoundary::usable)
        .collect::<Vec<_>>();
    let mut plan = ProjectedFaces {
        faces,
        projected,
        incidence,
        initial_usable,
    };
    let accuracy_changes = accuracy(state, faces, &plan.incidence);
    if !accuracy_changes.is_empty() {
        let changed = accuracy_changes.keys().cloned().collect();
        plan.reproject_changed(state, &changed, &project);
        plan.reconcile(state, accuracy_changes, &project, &mut restore, false);
        plan.initial_usable = plan
            .projected
            .iter()
            .map(ProjectedBoundary::usable)
            .collect();
    }
    let mut original = HashMap::default();
    let mut chord = tolerance;
    loop {
        if !chord.is_finite() || chord <= KERNEL_EPSILON {
            break;
        }
        let pending: HashSet<_> = plan
            .projected
            .iter()
            .zip(&plan.incidence)
            .filter(|(face, _)| face.needs_refinement)
            .flat_map(|(_, edges)| edges.iter().cloned())
            .collect();
        if pending.is_empty() {
            break;
        }
        chord = (chord * 0.5).max(KERNEL_EPSILON);
        let changed: HashSet<_> = pending
            .into_iter()
            .filter_map(|edge| {
                let previous = refine(state, &edge, chord)?;
                original.entry(edge.clone()).or_insert(previous);
                Some(edge)
            })
            .collect();
        if changed.is_empty() {
            continue;
        }
        plan.reproject_changed(state, &changed, &project);
    }
    plan.reconcile(state, original, &project, restore, true);
    plan.projected.into_iter().map(|face| face.pieces).collect()
}

fn refined_polyline(
    original: &impl PolylineableCurve,
    sampled: &PolylineCurve,
    chord: f64,
) -> Option<PolylineCurve> {
    let candidate = sample_curve_with_min_points(original, chord, sampled.len());
    (candidate != *sampled).then_some(candidate)
}

/// Common inputs for projecting a compressed face, with or without authored
/// face-local trims. The shared sample table is immutable during projection.
pub(super) struct IndexedProjectionContext<'a, C, P> {
    pub(super) original_edges: &'a [CompressedEdge<C>],
    pub(super) edges: &'a [CompressedEdge<PolylineCurve>],
    pub(super) tolerance: f64,
    pub(super) sp: &'a P,
}

pub(super) trait IndexedBoundaryFace {
    type EdgeUse;
    type Surface: PreMeshableSurface;

    fn wires(&self) -> &[Vec<Self::EdgeUse>];
    fn surface(&self) -> &Self::Surface;
    fn edge_index(edge: &Self::EdgeUse) -> usize;
}

impl<S: PreMeshableSurface> IndexedBoundaryFace for CompressedFace<S> {
    type EdgeUse = CompressedEdgeIndex;
    type Surface = S;

    fn wires(&self) -> &[Vec<Self::EdgeUse>] { &self.boundaries }
    fn surface(&self) -> &S { &self.surface }
    fn edge_index(edge: &Self::EdgeUse) -> usize { edge.index }
}

impl<S: PreMeshableSurface, T> IndexedBoundaryFace for CompressedTrimmedFace<S, T> {
    type EdgeUse = CompressedEdgeUse<T>;
    type Surface = S;

    fn wires(&self) -> &[Vec<Self::EdgeUse>] { &self.boundaries }
    fn surface(&self) -> &S { &self.surface }
    fn edge_index(edge: &Self::EdgeUse) -> usize { edge.index }
}

/// Both indexed representations refine the same shared edge table, rejecting
/// invalid source references rather than indexing through them.
pub(super) fn project_indexed_boundaries<C, F, P>(
    original: &[CompressedEdge<C>],
    sampled: &mut Vec<CompressedEdge<PolylineCurve>>,
    faces: &[F],
    tolerance: f64,
    sp: &P,
    collect: impl Fn(usize, &F, &IndexedProjectionContext<'_, C, P>) -> Option<Vec<PolyBoundaryPiece>>
    + Parallelizable,
) -> Vec<Option<Vec<PolyBoundaryPiece>>>
where
    C: PolylineableCurve,
    F: IndexedBoundaryFace + Parallelizable,
    P: SP<F::Surface>,
{
    refine_indexed_boundaries(
        original,
        sampled,
        faces
            .iter()
            .flat_map(|face| face.wires().iter().map(Vec::as_slice)),
        F::edge_index,
        tolerance,
    );
    refine_projected_boundaries(
        sampled,
        faces,
        tolerance,
        |edges, index, face| {
            let context = IndexedProjectionContext {
                original_edges: original,
                edges,
                tolerance,
                sp,
            };
            ProjectedBoundary::new(collect(index, face, &context), face.surface())
        },
        |face| face.wires().iter().flatten().map(F::edge_index).collect(),
        (
            |edges: &mut Vec<CompressedEdge<PolylineCurve>>, &index: &usize, chord| {
                let (sample, original) = edges.get_mut(index).zip(original.get(index))?;
                let candidate = refined_polyline(&original.curve, &sample.curve, chord)?;
                Some(std::mem::replace(&mut sample.curve, candidate))
            },
            |edges, &index, previous| {
                edges[index].curve = previous;
            },
        ),
        |edges, faces, incidence| {
            refine_incident_chains(
                faces,
                incidence,
                |face| face.surface().analytic_facet_model(),
                |&index, carriers| {
                    let (sample, original) = edges.get_mut(index).zip(original.get(index))?;
                    let candidate =
                        refined_chain(&original.curve, &sample.curve, carriers, tolerance)?;
                    Some(std::mem::replace(&mut sample.curve, candidate))
                },
            )
        },
    )
}

pub(super) fn project_live_boundaries<C: PolylineableCurve, S: PreMeshableSurface>(
    shell: &Shell<Point3, C, S>,
    sampled: &HashMap<EdgeId<C>, Edge<Point3, PolylineCurve>>,
    tolerance: f64,
    sp: &impl SP<S>,
) -> Vec<Option<Vec<PolyBoundaryPiece>>> {
    let originals: HashMap<_, _> = shell.edge_iter().map(|edge| (edge.id(), edge)).collect();
    let mut shared = sampled;
    refine_projected_boundaries(
        &mut shared,
        shell.as_ref(),
        tolerance,
        |sampled, index, face| {
            super::boundary::projection_debug_set_face(Some(index));
            face.with_geometry(|surface| {
                let pieces = face
                    .absolute_boundaries()
                    .iter()
                    .map(|wire| {
                        let mut wire_points = BoundarySamples::default();
                        for edge in wire {
                            if let Some(sample) = sampled.get(&edge.id()) {
                                sample.with_geometry(|curve| {
                                    wire_points.push(&OrientedSamples::borrowed(
                                        curve,
                                        edge.orientation(),
                                    ));
                                });
                            }
                        }
                        PolyBoundaryPiece::try_new(surface, wire_points, sp, tolerance)
                    })
                    .collect::<Option<Vec<_>>>();
                ProjectedBoundary::new(pieces, surface)
            })
        },
        |face| face.edge_iter().map(|edge| edge.id()).collect(),
        (
            |sampled, id, chord| {
                let (original, sample) = originals.get(id).zip(sampled.get(id))?;
                let candidate = original.with_geometry(|curve| {
                    sample.with_geometry(|polyline| refined_polyline(curve, polyline, chord))
                })?;
                let previous = sample.curve();
                sample.set_curve(candidate);
                Some(previous)
            },
            |sampled, id, previous| {
                sampled[id].set_curve(previous);
            },
        ),
        |sampled, faces, incidence| {
            refine_incident_chains(
                faces,
                incidence,
                |face| face.with_geometry(ParametricSurface3D::analytic_facet_model),
                |id, carriers| {
                    let (original, sample) = originals.get(id).zip(sampled.get(id))?;
                    let candidate = original.with_geometry(|curve| {
                        sample.with_geometry(|polyline| {
                            refined_chain(curve, polyline, carriers, tolerance)
                        })
                    })?;
                    let previous = sample.curve();
                    sample.set_curve(candidate);
                    Some(previous)
                },
            )
        },
    )
}
