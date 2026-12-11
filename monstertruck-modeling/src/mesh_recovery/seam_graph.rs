//! Shared station constraints across arbitrary rectangular bilinear lattices.
//!
//! A selected C1 station generates two weighted endpoint links, one on
//! each rim. Neighboring spline charts share the same canonical edge
//! controls, not independently fitted approximations. A receiver can
//! elevate either or both axes while retaining necessary C0 knots.
//! Planar carriers participate through their exact projected trim loops.
//! Unsupported neighbors constrain the relevant handles to original lines.
//! Each trial rebuilds affected geometry from the original source; accepted
//! local edits never accumulate an unaccounted deviation budget.
mod handles;
mod joint;
mod lattice;
mod parametrize;

use super::coupled_seams::{
    CoupledSeamOptions, NativeShell, line_points, planar_motion, polynomial_points,
};
use crate::{
    BsplineCurve, BsplineSurface, Curve, Face, KERNEL_EPSILON, KnotVector, Point3, Shell, Surface,
    Wire, builder,
};
use handles::{Constraints, Handle, Handles, baseline, links, solve};
use lattice::{Lattice, affine_controls, line_motion_bound, recover_face};
use monstertruck_topology::{Edge, Vertex, shell::ShellCondition};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy)]
enum HandleProposal {
    Radius(f64),
    Joint,
}

type EdgeControls = BTreeMap<usize, [Point3; 4]>;

/// One original interior tensor parameter station.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, serde::Serialize)]
pub struct Station {
    /// Source face index.
    pub face: usize,
    /// Tensor direction (0 = u, 1 = v).
    pub axis: usize,
    /// Interior index into the distinct original parameter stations.
    pub index: usize,
}

/// Source parameterization policy for coupled spline reconstruction.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum GraphParameterization {
    /// Preserve every original knot value.
    Original,
    /// Coordinate chord-length ratios across shared station pairs.
    CoordinatedChordLength,
    /// Choose shared chord-length ratios within feasible endpoint-ball intervals.
    FeasibleChordLength,
}

/// Explicit resource and continuous geometry limits.
#[derive(Clone, Copy, Debug)]
pub struct GraphOptions {
    /// Source displacement, seam residual and proof limits.
    pub geometry: CoupledSeamOptions,
    /// Source-locus-preserving station parameter proposal.
    pub parameterization: GraphParameterization,
    /// Maximum total attempted station bundles.
    pub max_trials: usize,
    /// Maximum search passes through all eligible stations.
    pub max_passes: usize,
    /// Maximum affected faces in one atomic trial.
    pub max_trial_faces: usize,
    /// Maximum linked endpoint handles at one topological vertex.
    pub max_vertex_handles: usize,
    /// Maximum iterations of the numerical convex proposal solver.
    pub solver_iterations: usize,
    /// Maximum coefficient count of any individual candidate/reference tensor.
    pub max_control_points: usize,
}

/// Continuous certificate for a replacement tensor chart.
#[derive(Clone, Debug, serde::Serialize)]
pub struct FaceCertificate {
    /// Original face index.
    pub face: usize,
    /// Selected original C1 stations in both tensor axes.
    pub smooth_stations: [Vec<usize>; 2],
    /// Axes reparameterized by a strictly increasing piecewise-affine map.
    pub reparameterized_axes: [bool; 2],
    /// Full original-to-replacement same-parameter displacement.
    pub deviation: f64,
    /// Complete shared-boundary residual, including affine elevation rounding.
    pub seam_residual: f64,
    /// Common regular injective Cartesian projection axis.
    pub projection_axis: usize,
    /// Sign of the oriented projected Jacobian.
    pub positive: bool,
}

/// Continuous planar trim domain and incidence certificate.
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct PlaneCertificate {
    /// Original planar face index.
    pub face: usize,
    /// Boundary motion bound, hence planar-domain displacement.
    pub deviation: f64,
    /// Maximum distance from the stored supporting plane.
    pub plane_residual: f64,
}

/// Final graph-based shell reconstruction and proof inventory.
#[derive(Debug)]
pub struct SeamGraphRecovery {
    /// Native shell with unchanged vertices, edge uses and stable identities.
    pub shell: Shell,
    /// Number of exact source rectangular lattices eligible as receivers.
    pub eligible_charts: usize,
    /// Number of original interior stations considered.
    pub eligible_stations: usize,
    /// Selected C1 stations.
    pub selected: Vec<Station>,
    /// Successful final spline chart certificates.
    pub charts: Vec<FaceCertificate>,
    /// Successful final planar trim certificates.
    pub planes: Vec<PlaneCertificate>,
    /// Modified shared curve IDs and their source-line motion bounds.
    pub edges: BTreeMap<usize, f64>,
    /// Actual trial count.
    pub trials: usize,
    /// Number of bounded handle-radius proposals across the attempted bundles.
    pub proposals: usize,
    /// Failed proposal or proof stages.
    pub rejected: BTreeMap<&'static str, usize>,
}

#[derive(Default)]
struct EdgePolicy {
    movable: bool,
    planes: Vec<usize>,
    motion_limit: Option<f64>,
}

impl EdgePolicy {
    fn motion_budget(&self, options: GraphOptions) -> f64 {
        self.motion_limit
            .map_or(options.geometry.max_deviation, |limit| {
                limit.min(options.geometry.max_deviation)
            })
    }
}

struct Graph<'a> {
    source: &'a NativeShell,
    lattices: BTreeMap<usize, Lattice>,
    planar: BTreeSet<usize>,
    uses: Vec<Vec<usize>>,
    policies: Vec<EdgePolicy>,
    options: GraphOptions,
    face_budgets: Option<&'a [f64]>,
}

impl<'a> Graph<'a> {
    fn new(
        source: &'a NativeShell,
        options: GraphOptions,
        face_budgets: Option<&'a [f64]>,
    ) -> Option<Self> {
        let mut lattices = (0..source.faces.len())
            .filter_map(|i| {
                Some((
                    i,
                    Lattice::from_face(source, i, options.geometry.max_segments)?,
                ))
            })
            .collect::<BTreeMap<_, _>>();
        let planar = source
            .faces
            .iter()
            .enumerate()
            .filter(|(_, f)| {
                matches!(f.surface, Surface::Plane(_))
                    && f.boundaries
                        .iter()
                        .flatten()
                        .all(|e| polynomial_points(source, e.index).is_some())
            })
            .map(|(i, _)| i)
            .collect::<BTreeSet<_>>();
        let mut uses = vec![Vec::new(); source.edges.len()];
        for (i, f) in source.faces.iter().enumerate() {
            for edge in f.boundaries.iter().flatten() {
                uses.get_mut(edge.index)?.push(i);
            }
        }
        let policies: Vec<EdgePolicy> = uses
            .iter()
            .map(|u| {
                let movable = u.len() == 2
                    && u[0] != u[1]
                    && u.iter()
                        .all(|f| lattices.contains_key(f) || planar.contains(f));
                EdgePolicy {
                    movable,
                    planes: u.iter().filter(|f| planar.contains(f)).copied().collect(),
                    motion_limit: face_budgets.map(|b| {
                        u.iter()
                            .map(|&f| b[f])
                            .fold(options.geometry.max_deviation, f64::min)
                    }),
                }
            })
            .collect();
        if options.parameterization != GraphParameterization::Original {
            parametrize::coordinate(source, &mut lattices, &policies, options)?;
        }
        Some(Self {
            source,
            lattices,
            planar,
            uses,
            policies,
            options,
            face_budgets,
        })
    }

    fn face_options(&self, face: usize) -> GraphOptions {
        let mut options = self.options;
        if let Some(budgets) = self.face_budgets {
            let available = budgets[face];
            let residual = options.geometry.max_seam_residual.min(available * 0.5);
            options.geometry.max_seam_residual = residual;
            let surface = if residual == 0.0 {
                available
            } else {
                (available.next_down() - residual).next_down().max(0.0)
            };
            options.geometry.max_deviation = options.geometry.max_deviation.min(surface);
        }
        options
    }

    fn events(&self) -> Vec<Vec<Station>> {
        self.lattices
            .iter()
            .map(|(&face, lattice)| lattice.events(face))
            .filter(|e| !e.is_empty())
            .collect()
    }
}

#[derive(Default)]
struct State {
    selected: BTreeSet<Station>,
    constraints: Constraints,
    handles: Handles,
    edges: EdgeControls,
    charts: BTreeMap<usize, (BsplineSurface<Point3>, FaceCertificate)>,
    planes: BTreeMap<usize, PlaneCertificate>,
    trials: usize,
    proposals: usize,
    rejected: BTreeMap<&'static str, usize>,
}

struct Trial {
    selected: BTreeSet<Station>,
    constraints: Constraints,
    handles: Handles,
    edges: EdgeControls,
    charts: BTreeMap<usize, Option<(BsplineSurface<Point3>, FaceCertificate)>>,
    planes: BTreeMap<usize, Option<PlaneCertificate>>,
}

impl State {
    fn install(&mut self, trial: Trial) {
        self.selected = trial.selected;
        self.constraints.extend(trial.constraints);
        self.handles.extend(trial.handles);
        self.edges = trial.edges;
        for (face, value) in trial.charts {
            if let Some(value) = value {
                self.charts.insert(face, value);
            } else {
                self.charts.remove(&face);
            }
        }
        for (face, value) in trial.planes {
            if let Some(value) = value {
                self.planes.insert(face, value);
            } else {
                self.planes.remove(&face);
            }
        }
    }

    fn attempt(&mut self, graph: &Graph<'_>, events: &[Station]) -> bool {
        if events.is_empty() || self.trials >= graph.options.max_trials {
            return false;
        }
        self.trials += 1;
        let mut reason = "handle_constraints";
        // Endpoint control shifts can be larger than actual cubic motion.
        // 4/3 is safe for two equally displaced handles and 9/4 for one;
        // every proposal still requires the complete actual curve proof.
        for proposal in [
            HandleProposal::Radius(1.0),
            HandleProposal::Radius(4.0 / 3.0),
            HandleProposal::Radius(9.0 / 4.0),
            HandleProposal::Joint,
        ] {
            self.proposals += 1;
            match graph.plan(self, events, proposal) {
                Ok(trial) => {
                    self.install(trial);
                    return true;
                }
                Err(failure) => reason = failure,
            }
        }
        *self.rejected.entry(reason).or_default() += 1;
        false
    }
}

fn curve_for(source: &NativeShell, edge: usize, controls: &EdgeControls) -> Option<Curve> {
    if let Some(c) = controls.get(&edge) {
        Some(Curve::BsplineCurve(
            BsplineCurve::new(KnotVector::bezier_knot(3), c.to_vec()).ok()?,
        ))
    } else {
        Some(source.edges.get(edge)?.curve.clone())
    }
}

// The native IncludeCurve and vertex checks are run before accepting the
// local trial, as well as over the final shell. Build only the touched face;
// never reconstruct the entire source shell for a one-station attempt.
fn native_face_consistent(
    source: &NativeShell,
    face: usize,
    surface: Surface,
    controls: &EdgeControls,
) -> Option<()> {
    let f = source.faces.get(face)?;
    let mut vertices = BTreeMap::<usize, Vertex<Point3>>::new();
    let mut edges = BTreeMap::<usize, Edge<Point3, Curve>>::new();
    let mut wires = Vec::new();
    for wire in &f.boundaries {
        let mut output = Wire::new();
        for use_edge in wire {
            let item = source.edges.get(use_edge.index)?;
            let front = vertices
                .entry(item.vertices.0)
                .or_insert_with(|| builder::vertex(source.vertices[item.vertices.0]))
                .clone();
            let back = vertices
                .entry(item.vertices.1)
                .or_insert_with(|| builder::vertex(source.vertices[item.vertices.1]))
                .clone();
            let e = if let Some(edge) = edges.get(&use_edge.index) {
                edge.clone()
            } else {
                let edge =
                    Edge::new(&front, &back, curve_for(source, use_edge.index, controls)?).ok()?;
                edges.insert(use_edge.index, edge.clone());
                edge
            };
            output.push_back(if use_edge.orientation { e } else { e.inverse() });
        }
        wires.push(output);
    }
    let f = Face::new(wires, surface).ok()?;
    f.is_geometric_consistent().then_some(())
}

impl Graph<'_> {
    fn constraint_update(
        &self,
        state: &State,
        events: &[Station],
        proposal: HandleProposal,
    ) -> Option<(Constraints, Handles)> {
        let mut constraints = Constraints::new();
        for &event in events {
            if state.selected.contains(&event) || event.axis > 1 {
                return None;
            }
            let lattice = self.lattices.get(&event.face)?;
            if event.index == 0 || event.index + 1 >= lattice.stations[event.axis].len() {
                return None;
            }
            for (vertex, link) in links(self.source, lattice, event)? {
                constraints
                    .entry(vertex)
                    .or_insert_with(|| state.constraints.get(&vertex).cloned().unwrap_or_default())
                    .push(link);
            }
        }
        let HandleProposal::Radius(proposal_factor) = proposal else {
            let handles = joint::solve(
                self.source,
                &self.policies,
                &constraints,
                &state.handles,
                self.options,
            )?;
            return Some((constraints, handles));
        };
        let mut handles = Handles::new();
        for links in constraints.values() {
            handles.extend(solve(
                self.source,
                &self.policies,
                links,
                self.options,
                proposal_factor,
            )?);
        }
        Some((constraints, handles))
    }

    fn edge_update(
        &self,
        state: &State,
        handles: &Handles,
    ) -> Option<(EdgeControls, BTreeSet<usize>)> {
        let mut output = state.edges.clone();
        let mut affected = BTreeSet::new();
        let touched = handles.keys().map(|h| h.edge).collect::<BTreeSet<_>>();
        for edge in touched {
            if !self.policies.get(edge)?.movable {
                continue;
            }
            let ends = line_points(self.source, edge)?;
            let baseline_controls = affine_controls(ends);
            let mut controls = baseline_controls;
            for end in 0..2 {
                let key = Handle { edge, end };
                let h = handles
                    .get(&key)
                    .or_else(|| state.handles.get(&key))
                    .copied()
                    .unwrap_or(baseline(self.source, key)?);
                controls[if end == 0 { 1 } else { 2 }] = ends[end] + h;
            }
            line_motion_bound(
                ends,
                controls,
                self.policies[edge].motion_budget(self.options),
            )?;
            let changed = if controls == baseline_controls {
                output.remove(&edge).is_some()
            } else {
                let old = output.insert(edge, controls);
                old != Some(controls)
            };
            if changed {
                affected.extend(self.uses[edge].iter().copied());
            }
        }
        Some((output, affected))
    }

    fn plane(
        &self,
        face: usize,
        edges: &EdgeControls,
    ) -> Result<Option<PlaneCertificate>, &'static str> {
        let options = self.face_options(face).geometry;
        let mut updates = BTreeMap::new();
        let mut deviation = 0.0_f64;
        for e in self.source.faces[face].boundaries.iter().flatten() {
            if let Some(&c) = edges.get(&e.index) {
                deviation = deviation.max(
                    line_motion_bound(
                        line_points(self.source, e.index).ok_or("plane_line")?,
                        c,
                        options.max_deviation,
                    )
                    .ok_or("edge_bound")?,
                );
                updates.insert(e.index, c.to_vec());
            }
        }
        if updates.is_empty() {
            return Ok(None);
        }
        let plane_residual =
            planar_motion(self.source, face, &updates, options).ok_or("planar_isotopy")?;
        if deviation > options.max_deviation {
            return Err("plane_deviation");
        }
        native_face_consistent(
            self.source,
            face,
            self.source.faces[face].surface.clone(),
            edges,
        )
        .ok_or("native_plane")?;
        Ok(Some(PlaneCertificate {
            face,
            deviation,
            plane_residual,
        }))
    }

    fn plan(
        &self,
        state: &State,
        events: &[Station],
        proposal: HandleProposal,
    ) -> Result<Trial, &'static str> {
        let (constraints, handles) = self
            .constraint_update(state, events, proposal)
            .ok_or("handle_constraints")?;
        let (edges, mut affected) = self.edge_update(state, &handles).ok_or("edge_motion")?;
        let mut selected = state.selected.clone();
        selected.extend(events.iter().copied());
        affected.extend(events.iter().map(|e| e.face));
        if affected.len() > self.options.max_trial_faces {
            return Err("trial_face_limit");
        }
        let mut charts = BTreeMap::new();
        let mut planes = BTreeMap::new();
        for face in affected {
            if let Some(lattice) = self.lattices.get(&face) {
                let active = selected
                    .range(
                        Station {
                            face,
                            axis: 0,
                            index: 0,
                        }..=Station {
                            face,
                            axis: 1,
                            index: usize::MAX,
                        },
                    )
                    .next()
                    .is_some()
                    || lattice
                        .rims
                        .iter()
                        .flatten()
                        .flatten()
                        .any(|e| edges.contains_key(&e.edge));
                if !active {
                    charts.insert(face, None);
                    continue;
                }
                let (surface, report) = recover_face(
                    self.source,
                    face,
                    lattice,
                    &selected,
                    &edges,
                    self.face_options(face),
                )?;
                native_face_consistent(
                    self.source,
                    face,
                    Surface::BsplineSurface(surface.clone()),
                    &edges,
                )
                .ok_or("native_chart")?;
                charts.insert(face, Some((surface, report)));
            } else if self.planar.contains(&face) {
                planes.insert(face, self.plane(face, &edges)?);
            } else {
                return Err("unowned_face");
            }
        }
        Ok(Trial {
            selected,
            constraints,
            handles,
            edges,
            charts,
            planes,
        })
    }
}

fn valid(options: GraphOptions) -> bool {
    let g = options.geometry;
    g.max_deviation.is_finite()
        && g.max_deviation >= 0.0
        && g.max_seam_residual.is_finite()
        && (0.0..=KERNEL_EPSILON).contains(&g.max_seam_residual)
        && g.max_depth <= 64
        && g.cell_budget > 0
        && (2..=512).contains(&g.max_segments)
        && (1..=1_000_000).contains(&options.max_trials)
        && (1..=32).contains(&options.max_passes)
        && (1..=4096).contains(&options.max_trial_faces)
        && (2..=256).contains(&options.max_vertex_handles)
        && (1..=4096).contains(&options.solver_iterations)
        && (4..=65_536).contains(&options.max_control_points)
}

fn finish(
    shell: &Shell,
    graph: &Graph<'_>,
    state: State,
    eligible_stations: usize,
) -> Option<SeamGraphRecovery> {
    let mut output = graph.source.clone();
    let mut edge_reports = BTreeMap::new();
    for (&i, &c) in &state.edges {
        edge_reports.insert(
            i,
            line_motion_bound(
                line_points(graph.source, i)?,
                c,
                graph.policies[i].motion_budget(graph.options),
            )?,
        );
        output.edges[i].curve = curve_for(graph.source, i, &state.edges)?;
    }
    let mut charts = Vec::new();
    for (i, (surface, report)) in state.charts {
        output.faces[i].surface = Surface::BsplineSurface(surface);
        charts.push(report);
    }
    let result = Shell::extract(output).ok()?;
    if result.shell_condition() != ShellCondition::Closed
        || !result.singular_vertices().is_empty()
        || result.connected_components().len() != shell.connected_components().len()
        || !result.is_geometric_consistent()
    {
        return None;
    }
    Some(SeamGraphRecovery {
        shell: result,
        eligible_charts: graph.lattices.len(),
        eligible_stations,
        selected: state.selected.into_iter().collect(),
        charts,
        planes: state.planes.into_values().collect(),
        edges: edge_reports,
        trials: state.trials,
        proposals: state.proposals,
        rejected: state.rejected,
    })
}

fn run(
    shell: &Shell,
    options: GraphOptions,
    requested: Option<&[Station]>,
    face_budgets: Option<&[f64]>,
) -> Option<SeamGraphRecovery> {
    if face_budgets
        .is_some_and(|b| b.len() != shell.len() || b.iter().any(|x| !x.is_finite() || *x < 0.0))
        || !valid(options)
        || shell.shell_condition() != ShellCondition::Closed
        || !shell.singular_vertices().is_empty()
        || !shell.is_geometric_consistent()
    {
        return None;
    }
    let source = shell.compress();
    let graph = Graph::new(&source, options, face_budgets)?;
    let groups = graph.events();
    let eligible_stations = groups.iter().map(Vec::len).sum();
    let mut state = State::default();
    if let Some(events) = requested {
        // Explicit target mode is one indivisible graph transaction.
        if events.iter().copied().collect::<BTreeSet<_>>().len() != events.len() {
            return None;
        }
        state.attempt(&graph, events);
    } else {
        for _ in 0..options.max_passes {
            let before = state.selected.len();
            for group in &groups {
                if state.trials >= options.max_trials {
                    break;
                }
                let remaining = group
                    .iter()
                    .filter(|e| !state.selected.contains(e))
                    .copied()
                    .collect::<Vec<_>>();
                if remaining.is_empty() || state.attempt(&graph, &remaining) {
                    continue;
                }
                if remaining.len() > 1 {
                    for event in remaining {
                        state.attempt(&graph, &[event]);
                    }
                }
            }
            if state.selected.len() == before || state.trials >= options.max_trials {
                break;
            }
        }
    }
    finish(shell, &graph, state, eligible_stations)
}

/// Recover C1 lattice stations under bounded greedy search.
///
/// Each accepted change is an atomic shared-curve, tensor and planar trim
/// transaction; receivers on either tensor axis are rebuilt from the source.
#[must_use = "use the returned native shell and proof inventory together"]
pub fn recover_seam_graph(shell: &Shell, options: GraphOptions) -> Option<SeamGraphRecovery> {
    run(shell, options, None, None)
}

/// Attempt all specified stations as one coupled graph transaction.
/// The returned shell is unchanged if any requested constraint cannot be
/// certified. This makes multi-face joint proposals reproducible.
#[must_use = "use the returned native shell and proof inventory together"]
pub fn recover_seam_graph_stations(
    shell: &Shell,
    options: GraphOptions,
    stations: &[Station],
) -> Option<SeamGraphRecovery> {
    run(shell, options, Some(stations), None)
}

pub(super) fn recover_seam_graph_with_budgets(
    shell: &Shell,
    options: GraphOptions,
    face_budgets: &[f64],
) -> Option<SeamGraphRecovery> {
    run(shell, options, None, Some(face_budgets))
}

#[cfg(test)]
mod tests;
