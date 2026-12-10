use std::collections::{HashMap, VecDeque};
use std::env;

use crate::HashSet;

use monstertruck_core::tolerance::KERNEL_EPSILON;
use monstertruck_geometry::prelude::{NurbsSurface, Point3, Vector4};
use monstertruck_topology::shell::ShellCondition;
use monstertruck_traits::{
    BoundedCurve, ParametricCurve, ParametricSurface, SearchNearestParameter,
};
use smallvec::SmallVec;

use super::convert::{FilletableCurve, FilletableSurface, convert_shell_in, convert_shell_out};
use super::error::FilletError;
use super::ops;
use super::params::{FilletOptions, FilletProfile, RadiusSpec};
use super::topology::wire_edge_starts_and_spans;
use super::types::{
    Curve, Edge, EdgeId, Shell, VertexId, Wire, approximate_edge_length, squared_distance,
};

type Result<T> = std::result::Result<T, FilletError>;

/// Face list for an edge. Manifold edges always have exactly 2 faces,
/// so `SmallVec<[usize; 2]>` avoids heap allocation.
type FaceList = SmallVec<[usize; 2]>;

fn is_manifold_edge(edge_face_map: &HashMap<EdgeId, FaceList>, edge_id: EdgeId) -> bool {
    edge_face_map
        .get(&edge_id)
        .is_some_and(|faces| faces.len() == 2)
}

/// Builds a map from [`EdgeId`] to the face indices that contain it.
fn build_edge_face_map(shell: &Shell) -> HashMap<EdgeId, FaceList> {
    let mut map: HashMap<EdgeId, FaceList> = HashMap::new();
    shell.iter().enumerate().for_each(|(face_idx, face)| {
        face.edge_iter().for_each(|edge| {
            map.entry(edge.id())
                .and_modify(|v| {
                    if !v.contains(&face_idx) {
                        v.push(face_idx);
                    }
                })
                .or_insert_with(|| smallvec::smallvec![face_idx]);
        });
    });
    map
}

/// A projection is admissible only when its evaluated point lies on the
/// source curve within the kernel tolerance.
fn project_curve_parameter(source: &Curve, point: Point3) -> Option<f64> {
    let parameter = source.search_nearest_parameter(point, None, 100)?;
    if !parameter.is_finite() {
        return None;
    }
    let distance_squared = squared_distance(source.evaluate(parameter), point);
    (distance_squared < KERNEL_EPSILON * KERNEL_EPSILON).then_some(parameter)
}

/// Project a surviving edge onto the original curve. The projected samples
/// must follow one monotone interval; a loop, reversal, or deviation must not
/// accidentally classify an unrelated edge as one of its descendants.
fn curve_interval_on_original(original: &Curve, candidate: &Curve) -> Option<(f64, f64)> {
    let (candidate_start, candidate_end) = candidate.range_tuple();
    let (original_start, original_end) = original.range_tuple();
    let interval_epsilon = (original_end - original_start).abs() * KERNEL_EPSILON;
    let mut projected = [0.0; 5];
    for (sample, fraction) in projected.iter_mut().zip([0.0, 0.25, 0.5, 0.75, 1.0]) {
        let parameter = (candidate_end - candidate_start).mul_add(fraction, candidate_start);
        *sample = project_curve_parameter(original, candidate.evaluate(parameter))?;
    }
    let steps = || projected.windows(2).map(|pair| pair[1] - pair[0]);
    let direction = steps().sum::<f64>();
    if !direction.is_finite()
        || direction.abs() <= interval_epsilon
        || steps().any(|step| step * direction < -interval_epsilon * direction.abs())
    {
        return None;
    }
    let first = projected[0];
    let last = projected[4];
    Some((first.min(last), first.max(last)))
}

/// Return every non-overlapping manifold segment of the original curve in
/// its original parameter order. Overlapping matches are ambiguous topology,
/// not a reason to pick whichever surviving edge happens to be longest.
fn rematch_selected_edge_ids(
    shell: &Shell,
    original_curve: &Curve,
    used_ids: &HashSet<EdgeId>,
    edge_face_map: &HashMap<EdgeId, FaceList>,
) -> Option<Vec<EdgeId>> {
    let mut seen_ids = HashSet::new();
    let mut candidates = shell
        .edge_iter()
        .filter(|edge| {
            seen_ids.insert(edge.id())
                && !used_ids.contains(&edge.id())
                && is_manifold_edge(edge_face_map, edge.id())
        })
        .filter_map(|edge| {
            curve_interval_on_original(original_curve, &edge.curve())
                .map(|interval| (edge.id(), interval))
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|a, b| a.1.0.total_cmp(&b.1.0));
    let (start, end) = original_curve.range_tuple();
    let interval_epsilon = (end - start).abs() * KERNEL_EPSILON;
    if candidates.is_empty()
        || candidates
            .windows(2)
            .any(|pair| pair[1].1.0 < pair[0].1.1 - interval_epsilon)
    {
        return None;
    }
    Some(candidates.into_iter().map(|(id, _)| id).collect())
}

/// Exact identity takes precedence over geometry. A replaced edge may have
/// multiple non-overlapping successors; returning only the longest would omit
/// valid portions of the user's selection.
fn resolve_active_edge_ids(
    shell: &Shell,
    original_id: EdgeId,
    original_curve: &Curve,
    used_ids: &HashSet<EdgeId>,
    edge_face_map: &HashMap<EdgeId, FaceList>,
) -> Result<Vec<EdgeId>> {
    if is_manifold_edge(edge_face_map, original_id) && !used_ids.contains(&original_id) {
        return Ok(vec![original_id]);
    }
    rematch_selected_edge_ids(shell, original_curve, used_ids, edge_face_map)
        .ok_or(FilletError::UnresolvableSelectedEdge)
}

/// Visit every surviving fragment, including descendants created by a
/// preceding fillet in this same chain. Each pending fragment stores its own
/// curve so later rematching never falls back to an unrelated, longer portion
/// of the parent edge. The caller owns the surrounding shell transaction.
fn visit_surviving_fragments(
    shell: &mut Shell,
    segments: VecDeque<(EdgeId, EdgeId, Curve)>,
    mut apply: impl FnMut(&mut Shell, EdgeId, EdgeId) -> Result<()>,
) -> Result<()> {
    let mut pending = segments;
    let mut used = HashSet::<EdgeId>::new();
    // EdgeId is pointer-derived. Retain every pending and processed edge's
    // Arc-backed handle until the visit ends, preventing a freed ID from being
    // recycled for a new segment (the ABA problem).
    let mut pinned_edges: Vec<Edge> = pending
        .iter()
        .filter_map(|(_, id, _)| shell.edge_iter().find(|edge| edge.id() == *id))
        .collect();
    while let Some((original_id, active_id, hint_curve)) = pending.pop_front() {
        let edge_face_map = build_edge_face_map(shell);
        let successors =
            resolve_active_edge_ids(shell, active_id, &hint_curve, &used, &edge_face_map)?;
        let matched_edges: Vec<Edge> = successors
            .into_iter()
            .map(|id| {
                shell
                    .edge_iter()
                    .find(|edge| edge.id() == id)
                    .ok_or(FilletError::EdgeNotFound)
            })
            .collect::<Result<_>>()?;
        let first_id = matched_edges[0].id();
        // Descendants may be split again by the next topology edit. Queue
        // them with their actual geometry before touching the shell.
        for edge in matched_edges.iter().skip(1).rev() {
            pending.push_front((original_id, edge.id(), edge.oriented_curve()));
        }
        pinned_edges.extend(matched_edges);
        debug_assert!(pinned_edges.iter().any(|edge| edge.id() == first_id));
        used.insert(first_id);
        apply(shell, original_id, first_id)?;
    }
    Ok(())
}

fn sampled_curve_surface_max_distance(
    curve: &Curve,
    surface: &NurbsSurface<Vector4>,
    sample_count: u32,
) -> f64 {
    let (t0, t1) = curve.range_tuple();
    (0..=sample_count)
        .map(|i| t0 + (t1 - t0) * f64::from(i) / f64::from(sample_count))
        .map(|t| curve.evaluate(t))
        .filter_map(|point| {
            surface
                .search_nearest_parameter(point, None, 50)
                .map(|(u, v)| squared_distance(surface.evaluate(u, v), point).sqrt())
        })
        .fold(0.0, f64::max)
}

/// Scans all face boundaries and extracts contiguous runs of selected edges.
///
/// Returns `(face_idx, ordered edge IDs)` for each maximal run.
fn collect_boundary_runs(shell: &Shell, selected: &HashSet<EdgeId>) -> Vec<(usize, Vec<EdgeId>)> {
    let mut candidate_runs = Vec::new();

    for (face_idx, face) in shell.iter().enumerate() {
        for boundary in face.boundary_iters() {
            let boundary_edges: Vec<Edge> = boundary.collect();
            let n = boundary_edges.len();
            if n == 0 {
                continue;
            }

            let is_selected: Vec<bool> = boundary_edges
                .iter()
                .map(|e| selected.contains(&e.id()))
                .collect();

            let boundary_closed =
                n >= 2 && boundary_edges[0].front() == boundary_edges[n - 1].back();

            if boundary_closed {
                // Find a non-selected edge to start from so runs don't
                // get split at the wrap-around seam.
                if let Some(start) = is_selected.iter().position(|&s| !s) {
                    let mut run: Vec<EdgeId> = Vec::new();
                    for offset in 1..=n {
                        let idx = (start + offset) % n;
                        if is_selected[idx] {
                            run.push(boundary_edges[idx].id());
                        } else if !run.is_empty() {
                            candidate_runs.push((face_idx, std::mem::take(&mut run)));
                        }
                    }
                    if !run.is_empty() {
                        candidate_runs.push((face_idx, run));
                    }
                } else {
                    // ALL edges selected -> one closed run covering entire boundary.
                    let ids: Vec<EdgeId> = boundary_edges
                        .iter()
                        .map(monstertruck_topology::Edge::id)
                        .collect();
                    candidate_runs.push((face_idx, ids));
                }
            } else {
                // Open boundary: linear scan, split on non-selected gaps.
                let mut run: Vec<EdgeId> = Vec::new();
                for (i, &sel) in is_selected.iter().enumerate() {
                    if sel {
                        run.push(boundary_edges[i].id());
                    } else if !run.is_empty() {
                        candidate_runs.push((face_idx, std::mem::take(&mut run)));
                    }
                }
                if !run.is_empty() {
                    candidate_runs.push((face_idx, run));
                }
            }
        }
    }

    candidate_runs
}

/// An edge chain: a contiguous run of selected edges on a single face boundary.
///
/// `shared_face_idx` is the face whose boundary contains these edges.
/// The other face index is resolved at processing time (it may shift as
/// earlier chains mutate the shell).
#[derive(Debug)]
struct Chain {
    edge_ids: Vec<EdgeId>,
    shared_face_idx: usize,
}

/// Groups requested edges into chains by finding contiguous runs of selected
/// edges along each face boundary.
///
/// For each face boundary, maximal contiguous runs of selected edges are
/// extracted. Each selected edge appears in exactly two candidate runs (one per
/// adjacent face). The edge is assigned to the longer run (tiebreak: lower face
/// index). Final chains are sorted longest-first for processing stability.
fn group_edges_into_chains(
    shell: &Shell,
    edge_ids: &[EdgeId],
    edge_face_map: &HashMap<EdgeId, FaceList>,
) -> Result<Vec<Chain>> {
    // 1. Validate all edges are manifold.
    for &eid in edge_ids {
        let faces = edge_face_map.get(&eid).ok_or(FilletError::EdgeNotFound)?;
        if faces.len() != 2 {
            return Err(FilletError::NonManifoldEdge(faces.len()));
        }
    }

    let selected: HashSet<EdgeId> = edge_ids.iter().copied().collect();

    // 2. For each face boundary, find contiguous runs of selected edges.
    let candidate_runs = collect_boundary_runs(shell, &selected);

    // 3. Collect final chains: process runs longest-first, claiming unclaimed
    //    edges and splitting on gaps where edges were already claimed.
    let mut run_order: Vec<usize> = (0..candidate_runs.len()).collect();
    run_order.sort_by(|&a, &b| {
        candidate_runs[b]
            .1
            .len()
            .cmp(&candidate_runs[a].1.len())
            .then(candidate_runs[a].0.cmp(&candidate_runs[b].0))
    });

    let mut globally_claimed: HashSet<EdgeId> = HashSet::new();
    let mut chains: Vec<Chain> = Vec::new();

    for run_idx in run_order {
        let (face_idx, ref run_edges) = candidate_runs[run_idx];
        // Split this run on already-claimed edges, producing sub-chains.
        let mut current_run: Vec<EdgeId> = Vec::new();
        for &eid in run_edges {
            if globally_claimed.contains(&eid) {
                if !current_run.is_empty() {
                    chains.push(Chain {
                        edge_ids: std::mem::take(&mut current_run),
                        shared_face_idx: face_idx,
                    });
                }
            } else {
                current_run.push(eid);
            }
        }
        if !current_run.is_empty() {
            chains.push(Chain {
                edge_ids: current_run,
                shared_face_idx: face_idx,
            });
        }
        // Mark all original run edges as globally claimed.
        globally_claimed.extend(run_edges);
    }

    // 4. Sort final chains: longest first, then shared_face_idx for determinism.
    chains.sort_by(|a, b| {
        b.edge_ids
            .len()
            .cmp(&a.edge_ids.len())
            .then(a.shared_face_idx.cmp(&b.shared_face_idx))
    });

    Ok(chains)
}

/// Original parameterization of a selected edge within its initial wire.
/// Stored before modifying any chain, so later fragments retain the same
/// variable-radius function instead of independently restarting at t=0.
struct OriginalEdgeSpan {
    // Keep the selected topology's Arc-backed identity alive throughout the
    // whole request. Otherwise replacing an earlier chain can free a selected
    // edge, then pointer reuse may make its obsolete EdgeId match another edge.
    source_edge: Edge,
    start: f64,
    span: f64,
}

fn original_edge_spans(
    shell: &Shell,
    chains: &[Chain],
) -> Result<HashMap<EdgeId, OriginalEdgeSpan>> {
    let mut spans = HashMap::new();
    for chain in chains {
        let boundary_edges = chain
            .edge_ids
            .iter()
            .map(|&id| {
                shell[chain.shared_face_idx]
                    .edge_iter()
                    .find(|edge| edge.id() == id)
                    .ok_or(FilletError::EdgeNotFound)
            })
            .collect::<Result<Vec<_>>>()?;
        let wire: Wire = boundary_edges.into();
        let (starts, lengths) =
            wire_edge_starts_and_spans(&wire).ok_or(FilletError::DiscontinuousWire)?;
        for (edge, (start, span)) in wire.edge_iter().zip(starts.into_iter().zip(lengths)) {
            spans.insert(
                edge.id(),
                OriginalEdgeSpan {
                    source_edge: edge.clone(),
                    start,
                    span,
                },
            );
        }
    }
    Ok(spans)
}

/// A surviving edge's parameter domain mapped onto its original wire.
struct ActiveEdgeRadius<'a> {
    original: &'a OriginalEdgeSpan,
    radius: &'a dyn Fn(f64) -> f64,
    domain: RadiusDomain,
}

/// Identical topology can be mapped exactly, including reversed traversal.
/// Only a distinct surviving curve needs geometric projection.
enum RadiusDomain {
    Direct,
    Reversed,
    Projected(Box<CurveProjection>),
}

struct CurveProjection {
    source: Curve,
    fragment: Curve,
    source_range: (f64, f64),
    fragment_range: (f64, f64),
}

impl CurveProjection {
    fn new(source: Curve, fragment: Curve) -> Result<Self> {
        curve_interval_on_original(&source, &fragment)
            .ok_or(FilletError::UnresolvableSelectedEdge)?;
        let source_range = source.range_tuple();
        let fragment_range = fragment.range_tuple();
        Ok(Self {
            source,
            fragment,
            source_range,
            fragment_range,
        })
    }

    fn normalized_parameter(&self, t: f64) -> Option<f64> {
        let (fragment_start, fragment_end) = self.fragment_range;
        let (source_start, source_end) = self.source_range;
        let parameter = (fragment_end - fragment_start).mul_add(t, fragment_start);
        let point = self.fragment.evaluate(parameter);
        let source_parameter = project_curve_parameter(&self.source, point)?;
        let normalized = (source_parameter - source_start) / (source_end - source_start);
        normalized.is_finite().then_some(normalized)
    }
}

impl<'a> ActiveEdgeRadius<'a> {
    fn new(
        edge: &Edge,
        original: &'a OriginalEdgeSpan,
        radius: &'a dyn Fn(f64) -> f64,
    ) -> Result<Self> {
        let domain = if edge == &original.source_edge {
            RadiusDomain::Direct
        } else if edge.is_same(&original.source_edge) {
            RadiusDomain::Reversed
        } else {
            RadiusDomain::Projected(Box::new(CurveProjection::new(
                original.source_edge.oriented_curve(),
                edge.oriented_curve(),
            )?))
        };
        Ok(Self {
            original,
            radius,
            domain,
        })
    }

    fn evaluate(&self, t: f64) -> f64 {
        let parameter = match &self.domain {
            RadiusDomain::Direct => t,
            RadiusDomain::Reversed => 1.0 - t,
            RadiusDomain::Projected(projection) => {
                let Some(parameter) = projection.normalized_parameter(t) else {
                    // A failed projection is a hard radius error. Do not send
                    // NaN to a callback that might inadvertently accept it.
                    return f64::NAN;
                };
                parameter
            }
        };
        let global = self
            .original
            .span
            .mul_add(parameter, self.original.start)
            .clamp(0.0, 1.0);
        (self.radius)(global)
    }
}

#[derive(Clone, Copy)]
struct VariableRadiusMapping<'a> {
    original: &'a OriginalEdgeSpan,
    radius: &'a dyn Fn(f64) -> f64,
}

/// Finds the side face adjacent to a given vertex in a chain, if any.
///
/// A side face is one that shares the vertex and an edge with one of the two
/// main faces but is not itself one of the main faces.
fn find_side_face(
    shell: &Shell,
    shared_face_idx: usize,
    opposite_face_idx: usize,
    vertex_id: VertexId,
    edge_face_map: &HashMap<EdgeId, FaceList>,
) -> Option<usize> {
    // Find edges incident to vertex_id in face_a or face_b.
    [shared_face_idx, opposite_face_idx]
        .iter()
        .flat_map(|&fi| {
            shell[fi].edge_iter().filter_map(move |edge| {
                let (front, back) = edge.ends();
                if front.id() == vertex_id || back.id() == vertex_id {
                    edge_face_map.get(&edge.id()).and_then(|faces| {
                        faces
                            .iter()
                            .find(|&&f| f != shared_face_idx && f != opposite_face_idx)
                            .copied()
                    })
                } else {
                    None
                }
            })
        })
        .next()
}

fn apply_single_edge_fillet(
    shell: &mut Shell,
    edge_id: EdgeId,
    preferred_shared_face_idx: Option<usize>,
    options: &FilletOptions,
    radius_mapping: Option<VariableRadiusMapping<'_>>,
) -> Result<()> {
    let edge_face_map = build_edge_face_map(shell);
    let faces = edge_face_map
        .get(&edge_id)
        .ok_or(FilletError::EdgeNotFound)?;
    if faces.len() != 2 {
        return Err(FilletError::NonManifoldEdge(faces.len()));
    }

    // Asymmetric chamfer setbacks are tied to the two face roles: do not
    // arbitrarily swap them if a replaced fragment no longer touches the
    // originally selected shared face.
    if matches!(&options.profile, FilletProfile::AsymmetricChamfer { .. })
        && preferred_shared_face_idx.is_some_and(|idx| !faces.contains(&idx))
    {
        return Err(FilletError::SharedFaceNotFound);
    }
    let shared_face_idx = preferred_shared_face_idx
        .filter(|idx| faces.contains(idx))
        .unwrap_or(faces[0]);
    let opposite_face_idx = *faces
        .iter()
        .find(|&&f| f != shared_face_idx)
        .ok_or(FilletError::EdgeNotFound)?;

    let face_a = shell[shared_face_idx].clone();
    let face_b = shell[opposite_face_idx].clone();
    let edge = face_a
        .edge_iter()
        .find(|edge| edge.id() == edge_id)
        .ok_or(FilletError::EdgeNotFound)?;
    let (front_vertex_id, back_vertex_id) = {
        let (front, back) = edge.ends();
        (front.id(), back.id())
    };

    let side0_idx = find_side_face(
        shell,
        shared_face_idx,
        opposite_face_idx,
        front_vertex_id,
        &edge_face_map,
    );
    let side1_idx = find_side_face(
        shell,
        shared_face_idx,
        opposite_face_idx,
        back_vertex_id,
        &edge_face_map,
    );

    let side0 = side0_idx.map(|idx| shell[idx].clone());
    let side1 = side1_idx.map(|idx| shell[idx].clone());

    let mapped_radius = radius_mapping
        .map(|mapping| ActiveEdgeRadius::new(&edge, mapping.original, mapping.radius))
        .transpose()?;
    let evaluate_radius = |t| {
        mapped_radius
            .as_ref()
            .map_or(f64::NAN, |radius| radius.evaluate(t))
    };
    let fillet_result = ops::fillet_with_side_radius(
        &face_a,
        &face_b,
        edge_id,
        side0.as_ref(),
        side1.as_ref(),
        options,
        mapped_radius
            .as_ref()
            .map(|_| &evaluate_radius as &dyn Fn(f64) -> f64),
    );
    let (new_face_a, new_face_b, fillet, new_side0, new_side1) = match fillet_result {
        Ok(result) => result,
        Err(error) => {
            if env::var_os("MT_FILLET_DEBUG").is_some() {
                let curve = edge.oriented_curve();
                let surface_a = face_a.oriented_surface();
                let surface_b = face_b.oriented_surface();
                let drift_a = sampled_curve_surface_max_distance(&curve, &surface_a, 16);
                let drift_b = sampled_curve_surface_max_distance(&curve, &surface_b, 16);
                eprintln!(
                    "debug fillet edge {edge_id:?}: drift_a={drift_a:.3e}, drift_b={drift_b:.3e}, error={error}"
                );
            }
            return Err(error);
        }
    };

    shell[shared_face_idx] = new_face_a;
    shell[opposite_face_idx] = new_face_b;
    if let Some(new_side) = new_side0
        && let Some(idx) = side0_idx
    {
        shell[idx] = new_side;
    }
    if let Some(new_side) = new_side1
        && let Some(idx) = side1_idx
    {
        shell[idx] = new_side;
    }
    shell.push(fillet);
    Ok(())
}

/// Fillets the specified edges of a shell.
///
/// Resolves face adjacency automatically and dispatches to
/// [`fillet`](super::fillet)/[`fillet_with_side`](super::fillet_with_side)
/// for single edges or [`fillet_along_wire`](super::fillet_along_wire) for multi-edge chains.
///
/// # Errors
///
/// Returns [`FilletError`] when an edge is missing, duplicated, non-manifold,
/// or no longer uniquely resolvable, when radius/profile validation fails, or
/// when the required geometry/topology construction cannot be completed.
pub fn fillet_edges(
    shell: &mut Shell,
    edge_ids: &[EdgeId],
    params: Option<&FilletOptions>,
) -> Result<()> {
    // One request may contain several independent chains. Per-wire and
    // per-chain transactions are not enough: a hard failure in a later chain
    // must also roll back every chain successfully edited earlier.
    ops::edit_shell_transactionally(shell, |candidate| {
        fillet_edges_in_place(candidate, edge_ids, params)
    })
}

/// Immutable request data: pin the original topology for every chain and
/// retain its original radius parameterization throughout the transaction.
struct SelectionPlan<'a> {
    options: &'a FilletOptions,
    edge_indices: HashMap<EdgeId, usize>,
    spans: HashMap<EdgeId, OriginalEdgeSpan>,
}

#[derive(Clone, Copy, Debug)]
struct ResolvedEdge {
    original: EdgeId,
    active: EdgeId,
}

struct ResolvedChain {
    edges: Vec<ResolvedEdge>,
    shared_face: usize,
}

fn validate_selection(
    shell: &Shell,
    edge_ids: &[EdgeId],
    edge_faces: &HashMap<EdgeId, FaceList>,
    options: &FilletOptions,
) -> Result<()> {
    if matches!(&options.profile, FilletProfile::AsymmetricChamfer { .. }) && edge_ids.len() != 1 {
        return Err(FilletError::AsymmetricChamferWireUnsupported);
    }

    // Reject duplicate selections before validating topology or radius.
    let mut distinct_ids = HashSet::new();
    for &id in edge_ids {
        if !distinct_ids.insert(id) {
            return Err(FilletError::DuplicateSelectedEdge);
        }
    }
    for id in edge_ids {
        let faces = edge_faces.get(id).ok_or(FilletError::EdgeNotFound)?;
        if faces.len() != 2 {
            return Err(FilletError::NonManifoldEdge(faces.len()));
        }
    }
    if options.profile.uses_radius()
        && let RadiusSpec::PerEdge(radii) = &options.radius
        && radii.len() != edge_ids.len()
    {
        return Err(FilletError::PerEdgeRadiusMismatch {
            given: radii.len(),
            expected: edge_ids.len(),
        });
    }

    let radius_upper_bound = options.validated_radius_upper_bound()?;
    // Chamfer setbacks are transverse to the seam, not along its length.
    if options.profile.uses_radius() && !matches!(options.profile, FilletProfile::Chamfer) {
        for (index, &id) in edge_ids.iter().enumerate() {
            let effective_radius = match &options.radius {
                RadiusSpec::Constant(radius) => *radius,
                RadiusSpec::Variable(_) => radius_upper_bound,
                RadiusSpec::PerEdge(radii) => radii[index],
            };
            let edge = shell
                .edge_iter()
                .find(|edge| edge.id() == id)
                .ok_or(FilletError::EdgeNotFound)?;
            if approximate_edge_length(&edge, 16)
                .is_none_or(|length| length < 2.0 * effective_radius)
            {
                return Err(FilletError::DegenerateEdge);
            }
        }
    }
    Ok(())
}

impl SelectionPlan<'_> {
    fn original_span(&self, id: EdgeId) -> Result<&OriginalEdgeSpan> {
        self.spans.get(&id).ok_or(FilletError::EdgeNotFound)
    }

    fn per_edge_radius(&self, radii: &[f64], id: EdgeId) -> Result<f64> {
        self.edge_indices
            .get(&id)
            .and_then(|&index| radii.get(index))
            .copied()
            .ok_or(FilletError::EdgeNotFound)
    }

    /// Materialize a radius override only for a per-edge specification.
    fn options_with_radius(&self, radius: RadiusSpec) -> FilletOptions {
        FilletOptions {
            radius,
            divisions: self.options.divisions,
            profile: self.options.profile.clone(),
        }
    }

    fn single_edge_options(&self, id: EdgeId) -> Result<Option<FilletOptions>> {
        if self.options.profile.uses_radius()
            && let RadiusSpec::PerEdge(radii) = &self.options.radius
        {
            return Ok(Some(self.options_with_radius(RadiusSpec::Constant(
                self.per_edge_radius(radii, id)?,
            ))));
        }
        Ok(None)
    }

    fn variable_mapping(&self, id: EdgeId) -> Result<Option<VariableRadiusMapping<'_>>> {
        if self.options.profile.uses_radius()
            && let RadiusSpec::Variable(radius) = &self.options.radius
        {
            return Ok(Some(VariableRadiusMapping {
                original: self.original_span(id)?,
                radius: radius.as_ref(),
            }));
        }
        Ok(None)
    }

    fn resolve_chain(&self, shell: &Shell, chain: &Chain) -> Result<ResolvedChain> {
        // Earlier chains may have replaced faces or split selected edges.
        let edge_faces = build_edge_face_map(shell);
        let mut used = HashSet::new();
        let mut edges = Vec::new();
        for &original in &chain.edge_ids {
            let curve = self.original_span(original)?.source_edge.oriented_curve();
            for active in resolve_active_edge_ids(shell, original, &curve, &used, &edge_faces)? {
                used.insert(active);
                edges.push(ResolvedEdge { original, active });
            }
        }
        let first = edges.first().ok_or(FilletError::EdgeNotFound)?;
        let faces = edge_faces
            .get(&first.active)
            .ok_or(FilletError::EdgeNotFound)?;
        if faces.len() != 2 {
            return Err(FilletError::NonManifoldEdge(faces.len()));
        }
        let shared_face = if faces.contains(&chain.shared_face_idx) {
            chain.shared_face_idx
        } else {
            faces[0]
        };
        Ok(ResolvedChain { edges, shared_face })
    }

    fn wire_options(&self, wire: &Wire, resolved: &ResolvedChain) -> Result<Option<FilletOptions>> {
        if self.options.profile.uses_radius()
            && let RadiusSpec::PerEdge(radii) = &self.options.radius
        {
            let originals: HashMap<_, _> = resolved
                .edges
                .iter()
                .map(|edge| (edge.active, edge.original))
                .collect();
            let chain_radii = wire
                .edge_iter()
                .map(|edge| {
                    let original = originals
                        .get(&edge.id())
                        .copied()
                        .ok_or(FilletError::EdgeNotFound)?;
                    self.per_edge_radius(radii, original)
                })
                .collect::<Result<_>>()?;
            return Ok(Some(
                self.options_with_radius(RadiusSpec::PerEdge(chain_radii)),
            ));
        }
        Ok(None)
    }

    /// Evaluate variable radius against the original chain even when a
    /// surviving wire has different segment lengths or traversal direction.
    fn wire_radius_mapping(
        &self,
        wire: &Wire,
        resolved: &ResolvedChain,
    ) -> Result<Option<Vec<ActiveEdgeRadius<'_>>>> {
        let RadiusSpec::Variable(radius) = &self.options.radius else {
            return Ok(None);
        };
        let originals: HashMap<_, _> = resolved
            .edges
            .iter()
            .map(|edge| (edge.active, edge.original))
            .collect();
        let maps = wire
            .edge_iter()
            .map(|edge| {
                let original = originals
                    .get(&edge.id())
                    .copied()
                    .ok_or(FilletError::EdgeNotFound)?;
                ActiveEdgeRadius::new(edge, self.original_span(original)?, radius.as_ref())
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Some(maps))
    }

    /// Apply a contiguous, unsplit chain as a wire. Recoverable geometric
    /// failures leave the shell untouched and request per-fragment processing.
    fn try_wire(&self, shell: &mut Shell, chain: &Chain, resolved: &ResolvedChain) -> Result<bool> {
        if resolved.edges.len() != chain.edge_ids.len() {
            return Ok(false);
        }
        let active_ids: HashSet<_> = resolved.edges.iter().map(|edge| edge.active).collect();
        let wire: Option<Wire> = shell[resolved.shared_face]
            .boundary_iters()
            .into_iter()
            .find_map(|boundary| {
                let edges = boundary
                    .filter(|edge| active_ids.contains(&edge.id()))
                    .collect::<Vec<_>>();
                (edges.len() == resolved.edges.len()).then_some(edges.into())
            });
        let Some(wire) = wire else {
            if env::var_os("MT_FILLET_DEBUG").is_some() {
                eprintln!(
                    "debug fillet chain {:?}: no shared carrier wire; retrying per-edge.",
                    chain.edge_ids
                );
            }
            return Ok(false);
        };
        let options = self.wire_options(&wire, resolved)?;
        let mapped = self.wire_radius_mapping(&wire, resolved)?;
        let evaluate_radius = |index: usize, t| {
            mapped
                .as_ref()
                .and_then(|maps| maps.get(index))
                .map_or(f64::NAN, |radius| radius.evaluate(t))
        };
        let mapped_radius = mapped
            .as_ref()
            .map(|_| &evaluate_radius as &dyn Fn(usize, f64) -> f64);
        match ops::fillet_along_wire_with_radius(
            shell,
            &wire,
            options.as_ref().unwrap_or(self.options),
            mapped_radius,
        ) {
            Ok(()) => Ok(true),
            Err(
                error @ (FilletError::FilletSurfaceComputationFailed
                | FilletError::GeometryFailed { .. }
                | FilletError::SharedFaceNotFound
                | FilletError::AdjacentFacesNotFound
                | FilletError::DiscontinuousWire),
            ) => {
                if env::var_os("MT_FILLET_DEBUG").is_some() {
                    eprintln!(
                        "debug fillet chain {:?}: wire fillet failed ({error}), falling back per edge.",
                        chain.edge_ids
                    );
                }
                Ok(false)
            }
            Err(error) => Err(error),
        }
    }

    /// Visit every fragment against a detached shell. Publish only after the
    /// entire chain succeeds, and keep each fragment's original radius domain.
    fn apply_fragments(
        &self,
        shell: &mut Shell,
        chain: &Chain,
        resolved: &ResolvedChain,
    ) -> Result<()> {
        let pending = resolved
            .edges
            .iter()
            .map(|edge| {
                let curve = shell
                    .edge_iter()
                    .find(|active| active.id() == edge.active)
                    .map(|active| active.oriented_curve())
                    .ok_or(FilletError::EdgeNotFound)?;
                Ok((edge.original, edge.active, curve))
            })
            .collect::<Result<VecDeque<_>>>()?;
        let result = ops::edit_shell_transactionally(shell, |candidate| {
            visit_surviving_fragments(candidate, pending, |current, original, active| {
                let options = self.single_edge_options(original)?;
                apply_single_edge_fillet(
                    current,
                    active,
                    Some(chain.shared_face_idx),
                    options.as_ref().unwrap_or(self.options),
                    self.variable_mapping(original)?,
                )
            })
        });
        match result {
            Ok(()) | Err(FilletError::GeometryFailed { .. }) => Ok(()),
            Err(error) => Err(error),
        }
    }

    fn apply_chain(&self, shell: &mut Shell, chain: &Chain) -> Result<()> {
        let resolved = self.resolve_chain(shell, chain)?;
        if chain.edge_ids.len() == 1 && resolved.edges.len() == 1 {
            let edge = resolved.edges[0];
            let options = self.single_edge_options(edge.original)?;
            let mapping = self.variable_mapping(edge.original)?;
            return match apply_single_edge_fillet(
                shell,
                edge.active,
                Some(resolved.shared_face),
                options.as_ref().unwrap_or(self.options),
                mapping,
            ) {
                Ok(()) | Err(FilletError::GeometryFailed { .. }) => Ok(()),
                Err(error) => Err(error),
            };
        }
        if self.try_wire(shell, chain, &resolved)? {
            Ok(())
        } else {
            self.apply_fragments(shell, chain, &resolved)
        }
    }
}

fn fillet_edges_in_place(
    shell: &mut Shell,
    edge_ids: &[EdgeId],
    params: Option<&FilletOptions>,
) -> Result<()> {
    let default_options = FilletOptions::default();
    let options = params.unwrap_or(&default_options);
    let edge_faces = build_edge_face_map(shell);
    validate_selection(shell, edge_ids, &edge_faces, options)?;
    let chains = group_edges_into_chains(shell, edge_ids, &edge_faces)?;
    let plan = SelectionPlan {
        options,
        edge_indices: edge_ids
            .iter()
            .enumerate()
            .map(|(index, &id)| (id, index))
            .collect(),
        spans: original_edge_spans(shell, &chains)?,
    };
    for chain in &chains {
        plan.apply_chain(shell, chain)?;
    }
    Ok(())
}

/// Fillets the specified edges of a shell with arbitrary curve/surface types.
///
/// Converts the shell to internal NURBS types, runs [`fillet_edges`], and
/// converts back. This is the main entry point for external callers whose
/// shells use types like `monstertruck_modeling::Curve` / `monstertruck_modeling::Surface`.
///
/// # Errors
///
/// Returns [`FilletError`] when conversion to/from the internal NURBS representation fails or
/// when [`fillet_edges`] rejects or cannot construct the requested fillet.
pub fn fillet_edges_generic<C, S>(
    shell: &mut monstertruck_topology::Shell<Point3, C, S>,
    edges: &[monstertruck_topology::Edge<Point3, C>],
    params: Option<&FilletOptions>,
) -> Result<()>
where
    C: FilletableCurve,
    S: FilletableSurface,
{
    let default_options = FilletOptions::default();
    let options = params.unwrap_or(&default_options);
    let (mut internal_shell, internal_edge_ids) = convert_shell_in(shell, edges)?;
    let original_shell = internal_shell.clone();
    // The NURBS shell is already a detached conversion. No additional
    // request-level clone is needed: the caller's shell is only updated after
    // both filleting and conversion back have succeeded.
    fillet_edges_in_place(&mut internal_shell, &internal_edge_ids, Some(options))?;
    if internal_shell.shell_condition() != ShellCondition::Closed
        && env::var_os("MT_FILLET_STRICT_CLOSED").is_some()
    {
        if env::var_os("MT_FILLET_DEBUG").is_some() {
            eprintln!(
                "debug fillet generic: rollback to original shell (non-closed result, strict mode)."
            );
        }
        internal_shell = original_shell;
    }
    *shell = convert_shell_out(&internal_shell)?;
    Ok(())
}

#[cfg(test)]
mod rematch_tests {
    use super::*;
    use monstertruck_geometry::prelude::{BsplineCurve, BsplineSurface, KnotVector, NurbsCurve};
    use monstertruck_topology::{Face, Vertex};

    fn line(start: Point3, end: Point3) -> Curve {
        Curve::Nurbs(NurbsCurve::from(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(1),
            vec![start, end],
        )))
    }

    /// Each requested segment has two incident faces and its own topology.
    /// Segments may share coordinates without sharing edge identities.
    fn manifold_shell(curves: &[(Point3, Point3, Curve)]) -> (Shell, Vec<EdgeId>) {
        let mut faces = Vec::new();
        let mut ids = Vec::new();
        for (front, back, curve) in curves {
            let offset = monstertruck_geometry::prelude::Vector3::new(0.0, 1.0, 0.0);
            let vertices = Vertex::from_points([*front, *back, *back + offset, *front + offset]);
            let selected = Edge::new_unchecked(&vertices[0], &vertices[1], curve.clone());
            ids.push(selected.id());
            let other_edges = [(1, 2), (2, 3), (3, 0)];
            let mut boundary = vec![selected];
            for (a, b) in other_edges {
                boundary.push(Edge::new_unchecked(
                    &vertices[a],
                    &vertices[b],
                    line(vertices[a].point(), vertices[b].point()),
                ));
            }
            let knots = KnotVector::bezier_knot(1);
            let surface = NurbsSurface::from(BsplineSurface::new_unchecked(
                (knots.clone(), knots),
                vec![
                    vec![vertices[0].point(), vertices[3].point()],
                    vec![vertices[1].point(), vertices[2].point()],
                ],
            ));
            let face = Face::new_unchecked(vec![boundary.into()], surface);
            faces.push(face.clone());
            faces.push(face.inverse());
        }
        (Shell::from(faces), ids)
    }

    #[test]
    fn indistinguishable_manifold_edges_are_not_rematched_arbitrarily() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let original = line(a, b);
        let (shell, ids) = manifold_shell(&[(a, b, original.clone()), (a, b, original.clone())]);
        let faces = build_edge_face_map(&shell);
        assert_eq!(faces.get(&ids[0]).map(smallvec::SmallVec::len), Some(2));
        assert_eq!(faces.get(&ids[1]).map(smallvec::SmallVec::len), Some(2));
        assert_eq!(
            rematch_selected_edge_ids(&shell, &original, &HashSet::new(), &faces),
            None
        );

        let used = HashSet::from([ids[0]]);
        assert_eq!(
            rematch_selected_edge_ids(&shell, &original, &used, &faces),
            Some(vec![ids[1]])
        );
    }

    #[test]
    fn ambiguous_rematch_is_an_error_instead_of_a_partial_fillet() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let original = line(a, b);
        let (shell, ids) = manifold_shell(&[(a, b, original.clone()), (a, b, original.clone())]);
        let face_map = build_edge_face_map(&shell);
        let missing_id =
            Edge::new_unchecked(&Vertex::new(a), &Vertex::new(b), original.clone()).id();
        assert!(!face_map.contains_key(&missing_id));
        assert!(matches!(
            resolve_active_edge_ids(&shell, missing_id, &original, &HashSet::new(), &face_map),
            Err(FilletError::UnresolvableSelectedEdge),
        ));
        // The exact identity remains authoritative even if coincident
        // alternatives would make geometric matching ambiguous.
        assert_eq!(
            resolve_active_edge_ids(&shell, ids[0], &original, &HashSet::new(), &face_map).unwrap(),
            vec![ids[0]],
        );
    }

    #[test]
    fn nonmanifold_candidate_is_an_error_instead_of_a_silent_success() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let (mut shell, ids) = manifold_shell(&[(a, b, line(a, b))]);
        shell.pop();
        assert!(matches!(
            apply_single_edge_fillet(&mut shell, ids[0], None, &FilletOptions::default(), None),
            Err(FilletError::NonManifoldEdge(1)),
        ));
    }

    #[test]
    fn rematch_accepts_non_grid_aligned_subdivision() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let cut = Point3::new(0.37, 0.0, 0.0);
        let original = line(a, b);
        let (shell, ids) = manifold_shell(&[(a, cut, line(a, cut))]);
        let faces = build_edge_face_map(&shell);
        assert_eq!(
            rematch_selected_edge_ids(&shell, &original, &HashSet::new(), &faces),
            Some(vec![ids[0]])
        );
    }

    #[test]
    fn rematch_rejects_overlapping_survivors_even_when_lengths_differ() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let short = Point3::new(0.37, 0.0, 0.0);
        let long = Point3::new(0.72, 0.0, 0.0);
        let original = line(a, b);
        let (shell, ids) = manifold_shell(&[(a, short, line(a, short)), (a, long, line(a, long))]);
        let faces = build_edge_face_map(&shell);
        assert_eq!(
            rematch_selected_edge_ids(&shell, &original, &HashSet::new(), &faces),
            None,
        );
        assert_eq!(ids.len(), 2);
    }

    #[test]
    fn original_edge_snapshot_retains_selected_ids_after_topology_removal() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let (mut shell, selected) = manifold_shell(&[(a, b, line(a, b))]);
        let face_map = build_edge_face_map(&shell);
        let chains = group_edges_into_chains(&shell, &selected, &face_map).unwrap();
        let originals = original_edge_spans(&shell, &chains).unwrap();
        let source = &originals[&selected[0]].source_edge;
        assert_eq!(source.id(), selected[0]);
        shell.clear();
        assert_eq!(source.id(), selected[0]);
        assert!(curve_interval_on_original(&line(a, b), &source.oriented_curve()).is_some());

        // A selected ID represents an Arc allocation. As long as the original
        // snapshot owns a source handle, replacing the shell cannot recycle
        // that allocation for unrelated edges during a later chain.
        for _ in 0..128 {
            let candidate = Edge::new_unchecked(&Vertex::new(a), &Vertex::new(b), line(a, b));
            assert_ne!(candidate.id(), selected[0]);
        }
    }

    #[test]
    fn rematch_orders_all_fragments_with_gaps_and_reversed_orientation() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let original = line(a, b);
        // Both adjacent and disjoint fragments must be returned in their
        // original parameter order. Test each with both curve orientations.
        for (left_end, right_start) in [(0.37, 0.37), (0.24, 0.81)] {
            let left = Point3::new(left_end, 0.0, 0.0);
            let right = Point3::new(right_start, 0.0, 0.0);
            for reverse_right in [false, true] {
                // Deliberately insert the later fragment first, independently
                // of its orientation, to catch any dependence on shell order.
                let (start, end) = if reverse_right {
                    (b, right)
                } else {
                    (right, b)
                };
                let (shell, ids) =
                    manifold_shell(&[(start, end, line(start, end)), (a, left, line(a, left))]);
                let faces = build_edge_face_map(&shell);
                assert_eq!(
                    rematch_selected_edge_ids(&shell, &original, &HashSet::new(), &faces),
                    Some(vec![ids[1], ids[0]]),
                    "left_end={left_end}, right_start={right_start}, reverse_right={reverse_right}",
                );
            }
        }
    }

    #[test]
    fn visiting_survivors_handles_fragments_split_again_by_an_earlier_edit() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let first_cut = Point3::new(0.37, 0.0, 0.0);
        let second_cut = Point3::new(0.68, 0.0, 0.0);
        let (mut shell, ids) = manifold_shell(&[
            (a, first_cut, line(a, first_cut)),
            (first_cut, b, line(first_cut, b)),
        ]);
        let original_curve = line(a, b);
        let original_id =
            Edge::new_unchecked(&Vertex::new(a), &Vertex::new(b), original_curve.clone()).id();
        let mut visited = Vec::new();
        let mut expected_new_ids = Vec::new();
        visit_surviving_fragments(
            &mut shell,
            VecDeque::from([(original_id, original_id, original_curve)]),
            |shell, parent_id, current_id| {
                assert_eq!(parent_id, original_id);
                visited.push(current_id);
                if current_id == ids[0] {
                    // A fillet on the first fragment modifies topology before
                    // its sibling is processed. Emulate the resulting split.
                    shell.pop();
                    shell.pop();
                    let (later, fragment_ids) = manifold_shell(&[
                        (first_cut, second_cut, line(first_cut, second_cut)),
                        (second_cut, b, line(second_cut, b)),
                    ]);
                    expected_new_ids = fragment_ids;
                    shell.extend(later);
                }
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(visited, [ids[0], expected_new_ids[0], expected_new_ids[1]]);
        assert!(!visited.contains(&ids[1]));
    }

    #[test]
    fn variable_radius_uses_the_original_wire_position_for_reversed_fragments() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let original = OriginalEdgeSpan {
            source_edge: Edge::new_unchecked(&Vertex::new(a), &Vertex::new(b), line(a, b)),
            start: 0.2,
            span: 0.3,
        };
        let linear = line(Point3::new(0.75, 0.0, 0.0), Point3::new(0.25, 0.0, 0.0));
        let active = Edge::new_unchecked(
            &Vertex::new(Point3::new(0.75, 0.0, 0.0)),
            &Vertex::new(Point3::new(0.25, 0.0, 0.0)),
            linear,
        );
        let mapped = ActiveEdgeRadius::new(&active, &original, &|t| t).unwrap();
        assert!((mapped.evaluate(0.0) - 0.425).abs() < 1e-5);
        assert!((mapped.evaluate(0.5) - 0.35).abs() < 1e-5);
        assert!((mapped.evaluate(1.0) - 0.275).abs() < 1e-5);
    }

    #[test]
    fn variable_radius_tracks_nonlinear_reparameterized_fragment_geometry() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let original = OriginalEdgeSpan {
            source_edge: Edge::new_unchecked(&Vertex::new(a), &Vertex::new(b), line(a, b)),
            start: 0.2,
            span: 0.3,
        };
        let nonlinear = Curve::Nurbs(NurbsCurve::from(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(2),
            vec![
                Point3::new(0.25, 0.0, 0.0),
                Point3::new(0.25, 0.0, 0.0),
                Point3::new(0.75, 0.0, 0.0),
            ],
        )));
        let active = Edge::new_unchecked(
            &Vertex::new(Point3::new(0.25, 0.0, 0.0)),
            &Vertex::new(Point3::new(0.75, 0.0, 0.0)),
            nonlinear,
        );
        let mapped = ActiveEdgeRadius::new(&active, &original, &|t| t).unwrap();
        assert!((mapped.evaluate(0.0) - 0.275).abs() < 1e-5);
        // An endpoint-only affine map would incorrectly return 0.35 here.
        assert!((mapped.evaluate(0.5) - 0.3125).abs() < 1e-5);
        assert!((mapped.evaluate(1.0) - 0.425).abs() < 1e-5);
    }

    #[test]
    fn rematched_wire_keeps_each_original_radius_domain() {
        let vertices = Vertex::from_points([
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(0.5, 0.0, 0.0),
        ]);
        let make_edge = |start: usize, end: usize| {
            Edge::new_unchecked(
                &vertices[start],
                &vertices[end],
                line(vertices[start].point(), vertices[end].point()),
            )
        };
        let original_first = make_edge(0, 1);
        let original_second = make_edge(1, 2);
        let shortened = make_edge(1, 3);
        let reversed = original_second.inverse();
        let options = FilletOptions::variable(|t| t);
        let plan = SelectionPlan {
            options: &options,
            edge_indices: HashMap::new(),
            spans: HashMap::from([
                (
                    original_first.id(),
                    OriginalEdgeSpan {
                        source_edge: original_first.clone(),
                        start: 0.0,
                        span: 1.0 / 3.0,
                    },
                ),
                (
                    original_second.id(),
                    OriginalEdgeSpan {
                        source_edge: original_second.clone(),
                        start: 1.0 / 3.0,
                        span: 2.0 / 3.0,
                    },
                ),
            ]),
        };
        let resolved = ResolvedChain {
            edges: vec![
                ResolvedEdge {
                    original: original_first.id(),
                    active: shortened.id(),
                },
                ResolvedEdge {
                    original: original_second.id(),
                    active: reversed.id(),
                },
            ],
            shared_face: 0,
        };
        // Reorder and reverse a source edge in the active carrier traversal.
        let wire: Wire = [reversed, shortened].into_iter().collect();
        assert!(wire.is_continuous());
        let mapped = plan.wire_radius_mapping(&wire, &resolved).unwrap().unwrap();
        assert!(matches!(mapped[0].domain, RadiusDomain::Reversed));
        assert!(matches!(mapped[1].domain, RadiusDomain::Projected(_)));
        for (index, t, expected) in [
            (0, 0.0, 1.0),
            (0, 0.5, 2.0 / 3.0),
            (0, 1.0, 1.0 / 3.0),
            (1, 0.0, 1.0 / 3.0),
            (1, 0.5, 0.25),
            (1, 1.0, 1.0 / 6.0),
        ] {
            assert!((mapped[index].evaluate(t) - expected).abs() < 1e-5);
        }
        let unchanged =
            ActiveEdgeRadius::new(&original_first, &plan.spans[&original_first.id()], &|t| t)
                .unwrap();
        assert!(matches!(unchanged.domain, RadiusDomain::Direct));
        assert!((unchanged.evaluate(0.75) - 0.25).abs() < 1e-12);
    }

    #[test]
    fn rematch_ignores_boundary_edges_even_with_identical_geometry() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let original = line(a, b);
        let (mut shell, _) = manifold_shell(&[(a, b, original.clone())]);
        shell.pop(); // The remaining edge is incident to only one face.
        let faces = build_edge_face_map(&shell);
        assert_eq!(
            rematch_selected_edge_ids(&shell, &original, &HashSet::new(), &faces),
            None,
        );
    }

    #[test]
    fn rematch_rejects_curve_with_same_endpoints_and_midpoint() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let original = line(a, b);
        let different = Curve::Nurbs(NurbsCurve::from(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(3),
            vec![
                a,
                Point3::new(1.0 / 3.0, 1.0, 0.0),
                Point3::new(2.0 / 3.0, -1.0, 0.0),
                b,
            ],
        )));
        let (shell, _) = manifold_shell(&[(a, b, different)]);
        let faces = build_edge_face_map(&shell);
        assert_eq!(
            rematch_selected_edge_ids(&shell, &original, &HashSet::new(), &faces),
            None
        );
    }
}
