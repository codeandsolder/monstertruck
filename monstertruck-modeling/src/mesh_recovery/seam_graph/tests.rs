use super::*;
use std::collections::BTreeMap;

struct FixtureBuilder {
    vertices: Vec<Vertex<Point3>>,
    edges: BTreeMap<(usize, usize), Edge<Point3, Curve>>,
}
impl FixtureBuilder {
    fn new(points: &[Point3]) -> Self {
        Self {
            vertices: points.iter().copied().map(builder::vertex).collect(),
            edges: BTreeMap::new(),
        }
    }
    fn wire(&mut self, ids: &[usize]) -> Wire {
        let mut wire = Wire::new();
        for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
            let key = (a.min(b), a.max(b));
            let edge = self
                .edges
                .entry(key)
                .or_insert_with(|| builder::line(&self.vertices[key.0], &self.vertices[key.1]));
            wire.push_back(if a < b { edge.clone() } else { edge.inverse() });
        }
        wire
    }
    fn spline(&mut self, ids: &[usize], surface: BsplineSurface<Point3>) -> anyhow::Result<Face> {
        Ok(Face::new(
            vec![self.wire(ids)],
            Surface::BsplineSurface(surface),
        )?)
    }
    fn plane(&mut self, ids: &[usize]) -> anyhow::Result<Face> {
        Ok(builder::try_attach_plane(vec![self.wire(ids)])?)
    }
}

fn options() -> GraphOptions {
    GraphOptions {
        geometry: CoupledSeamOptions {
            max_deviation: 0.1,
            max_seam_residual: 1e-8,
            max_depth: 24,
            cell_budget: 65_536,
            max_segments: 256,
            max_trials: 128,
        },
        parameterization: GraphParameterization::Original,
        max_trials: 64,
        max_passes: 2,
        max_trial_faces: 32,
        max_vertex_handles: 32,
        solver_iterations: 128,
        max_control_points: 4096,
    }
}

fn sleeve(conflicting_parameters: bool) -> anyhow::Result<Shell> {
    // Four nonplanar ruled lattice charts sharing the longitudinal seams.
    // The asymmetric intermediate cross section prevents the construction
    // from degenerating into planar neighbors.
    let mut points = Vec::new();
    for (x, middle) in [(0., 0.), (1., 1.), (2., 0.)] {
        points.extend([
            Point3::new(
                x,
                0.02_f64.mul_add(middle, -1.0),
                0.01_f64.mul_add(-middle, -1.0),
            ),
            Point3::new(
                x,
                0.07_f64.mul_add(middle, 1.0),
                0.03_f64.mul_add(middle, -1.0),
            ),
            Point3::new(
                x,
                0.04_f64.mul_add(-middle, 1.0),
                0.09_f64.mul_add(middle, 1.0),
            ),
            Point3::new(
                x,
                0.03_f64.mul_add(-middle, -1.0),
                0.04_f64.mul_add(middle, 1.0),
            ),
        ]);
    }
    let mut builder = FixtureBuilder::new(&points);
    let mut shell = Shell::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let end = if conflicting_parameters && i == 1 {
            3.0
        } else {
            2.0
        };
        let knots = KnotVector::from(vec![0., 0., 1., end, end]);
        let surface = BsplineSurface::new(
            (knots, KnotVector::bezier_knot(1)),
            (0..3)
                .map(|k| vec![points[4 * k + i], points[4 * k + j]])
                .collect(),
        )?;
        shell.push(builder.spline(&[i, i + 4, i + 8, j + 8, j + 4, j], surface)?);
    }
    shell.push(builder.plane(&[0, 1, 2, 3])?);
    shell.push(builder.plane(&[11, 10, 9, 8])?);
    Ok(shell)
}

fn roof() -> anyhow::Result<Shell> {
    // A doubly curved 3x3 roof and four rectangular spline walls.
    // The top chart can receive seam changes in BOTH axes from different
    // walls without itself requesting any C1 knot.
    let mut points = Vec::new();
    for x in [0., 1., 2.] {
        for y in [0., 1., 2.] {
            points.push(Point3::new(x, y, (0.03 * x).mul_add(x, 0.02 * y * y)));
        }
    }
    points.extend([
        Point3::new(0., 0., -1.),
        Point3::new(2., 0., -1.),
        Point3::new(2., 2., -1.),
        Point3::new(0., 2., -1.),
        Point3::new(1., 0., -1.),
        Point3::new(2., 1., -1.),
        Point3::new(1., 2., -1.),
        Point3::new(0., 1., -1.),
    ]);
    let mut builder = FixtureBuilder::new(&points);
    let k = KnotVector::from(vec![0., 0., 1., 2., 2.]);
    let mut shell = Shell::new();
    let roof = BsplineSurface::new(
        (k.clone(), k.clone()),
        (0..3).map(|i| points[i * 3..i * 3 + 3].to_vec()).collect(),
    )?;
    shell.push(builder.spline(&[0, 3, 6, 7, 8, 5, 2, 1], roof)?);
    // Each wall wire is top rim in the opposite orientation, then bottom.
    for (top, bottom) in [
        ([6, 3, 0], [10, 13, 9]),
        ([8, 7, 6], [11, 14, 10]),
        ([2, 5, 8], [12, 15, 11]),
        ([0, 1, 2], [9, 16, 12]),
    ] {
        let surface = BsplineSurface::new(
            (k.clone(), KnotVector::bezier_knot(1)),
            top.iter()
                .zip(bottom)
                .map(|(&a, b)| vec![points[a], points[b]])
                .collect(),
        )?;
        shell.push(builder.spline(
            &[top[0], top[1], top[2], bottom[2], bottom[1], bottom[0]],
            surface,
        )?);
    }
    shell.push(builder.plane(&[16, 12, 15, 11, 14, 10, 13, 9])?);
    Ok(shell)
}

fn degrees(shell: &Shell, face: usize) -> anyhow::Result<(usize, usize)> {
    let Surface::BsplineSurface(s) = shell[face].surface() else {
        anyhow::bail!("expected spline");
    };
    Ok(s.degrees())
}

#[test]
fn shared_nonplanar_neighbor_receives_same_cubic_edges() -> anyhow::Result<()> {
    let input = sleeve(false)?;
    assert_eq!(input.shell_condition(), ShellCondition::Closed);
    assert!(input.is_geometric_consistent());
    let event = Station {
        face: 0,
        axis: 0,
        index: 1,
    };
    let output = recover_seam_graph_stations(&input, options(), &[event])
        .ok_or_else(|| anyhow::anyhow!("graph"))?;
    assert_eq!(output.selected, vec![event], "{:?}", output.rejected);
    assert_eq!(output.charts.len(), 3);
    assert_eq!(output.edges.len(), 4);
    assert_eq!(degrees(&output.shell, 0)?, (3, 1));
    for f in [1, 3] {
        assert_eq!(degrees(&output.shell, f)?, (3, 1));
    }
    let a = input.compress();
    let b = output.shell.compress();
    assert_eq!(a.vertices, b.vertices);
    assert_eq!(
        a.faces
            .iter()
            .map(|f| (&f.boundaries, f.orientation))
            .collect::<Vec<_>>(),
        b.faces
            .iter()
            .map(|f| (&f.boundaries, f.orientation))
            .collect::<Vec<_>>()
    );
    assert!(output.shell.is_geometric_consistent());
    Ok(())
}

#[test]
fn jointly_selected_stations_share_weighted_tangents_and_reject_inconsistent_cycles()
-> anyhow::Result<()> {
    let requested = [
        Station {
            face: 0,
            axis: 0,
            index: 1,
        },
        Station {
            face: 1,
            axis: 0,
            index: 1,
        },
    ];
    let input = sleeve(false)?;
    let result = recover_seam_graph_stations(&input, options(), &requested)
        .ok_or_else(|| anyhow::anyhow!("joint graph"))?;
    assert_eq!(result.selected, requested, "{:?}", result.rejected);
    assert_eq!(result.edges.len(), 6);
    let incompatible = sleeve(true)?;
    let rejected = recover_seam_graph_stations(&incompatible, options(), &requested)
        .ok_or_else(|| anyhow::anyhow!("incompatible graph"))?;
    assert_eq!(rejected.selected, [] as [Station; 0]);
    assert_eq!(rejected.rejected.get("handle_constraints"), Some(&1));
    assert_eq!(
        serde_json::to_value(incompatible.compress())?,
        serde_json::to_value(rejected.shell.compress())?
    );
    Ok(())
}

#[test]
fn bicubic_receiver_accepts_two_independent_neighbor_axes() -> anyhow::Result<()> {
    let input = roof()?;
    assert_eq!(input.shell_condition(), ShellCondition::Closed);
    let requested = [
        Station {
            face: 1,
            axis: 0,
            index: 1,
        },
        Station {
            face: 2,
            axis: 0,
            index: 1,
        },
    ];
    let output = recover_seam_graph_stations(&input, options(), &requested)
        .ok_or_else(|| anyhow::anyhow!("roof graph"))?;
    assert_eq!(output.selected, requested, "{:?}", output.rejected);
    assert_eq!(degrees(&output.shell, 0)?, (3, 3));
    let receiver = output
        .charts
        .iter()
        .find(|f| f.face == 0)
        .ok_or_else(|| anyhow::anyhow!("receiver"))?;
    assert!(receiver.smooth_stations.iter().all(Vec::is_empty));
    assert!(output.shell.is_geometric_consistent());
    Ok(())
}

#[test]
fn chord_parameterization_reconciles_original_incompatible_ratios() -> anyhow::Result<()> {
    let input = sleeve(true)?;
    let requested = [
        Station {
            face: 0,
            axis: 0,
            index: 1,
        },
        Station {
            face: 1,
            axis: 0,
            index: 1,
        },
    ];
    let mut policy = options();
    policy.parameterization = GraphParameterization::CoordinatedChordLength;
    let output = recover_seam_graph_stations(&input, policy, &requested)
        .ok_or_else(|| anyhow::anyhow!("coordinated graph"))?;
    assert_eq!(output.selected, requested, "{:?}", output.rejected);
    assert!(output.charts.iter().any(|c| c.reparameterized_axes[0]));
    assert_eq!(input.compress().vertices, output.shell.compress().vertices);
    assert!(output.shell.is_geometric_consistent());
    Ok(())
}

#[test]
fn cubic_line_motion_is_bounded_over_the_actual_curve_not_its_control_hull() -> anyhow::Result<()> {
    let ends = [Point3::new(0., 0., 0.), Point3::new(1., 0., 0.)];
    let mut curve = affine_controls(ends);
    curve[1].y = 0.12;
    let bound = line_motion_bound(ends, curve, 0.06)
        .ok_or_else(|| anyhow::anyhow!("true cubic departure is below 0.06"))?;
    assert!((0.053_333_333_333_333_33..=0.06).contains(&bound));
    assert!(line_motion_bound(ends, curve, 0.05).is_none());
    curve[2].y = -0.12;
    let bound = line_motion_bound(ends, curve, 0.04)
        .ok_or_else(|| anyhow::anyhow!("opposing cubic control offsets"))?;
    assert!((0.034_641_016_151_377_54..=0.04).contains(&bound));
    Ok(())
}

#[test]
fn joint_motion_recovers_opposing_control_offsets_within_continuous_budget() -> anyhow::Result<()> {
    use super::handles::{Link, solve};
    use crate::{InnerSpace, Line, Vector3};
    use monstertruck_topology::compress::CompressedEdge;
    // The central edge is constrained at both ends by immovable tangent
    // extensions. Each required handle offset is 0.3, exceeding the
    // independent 2.25*0.1 control budget, but the two opposite offsets
    // produce a real maximum cubic displacement of sqrt(3)*0.05.
    let points = vec![
        Point3::new(0., 0., 0.),
        Point3::new(3., 0., 0.),
        Point3::new(-3., -0.9, 0.),
        Point3::new(6., 0.9, 0.),
    ];
    let shell = NativeShell {
        edges: [(0, 1), (0, 2), (1, 3)]
            .map(|(a, b)| CompressedEdge {
                vertices: (a, b),
                curve: Curve::Line(Line(points[a], points[b])),
            })
            .to_vec(),
        vertices: points,
        faces: Vec::new(),
        vertex_stable_ids: None,
        edge_stable_ids: None,
        face_stable_ids: None,
    };
    let policies = [
        EdgePolicy {
            movable: true,
            planes: Vec::new(),
            motion_limit: None,
        },
        EdgePolicy::default(),
        EdgePolicy::default(),
    ];
    let h = |edge, end| Handle { edge, end };
    let constraints = BTreeMap::from([
        (
            0,
            vec![Link {
                first: h(1, 0),
                last: h(0, 0),
                ratio: -1.0,
            }],
        ),
        (
            1,
            vec![Link {
                first: h(2, 0),
                last: h(0, 1),
                ratio: -1.0,
            }],
        ),
    ]);
    let policy = options();
    assert!(
        constraints
            .values()
            .all(|l| solve(&shell, &policies, l, policy, 2.25).is_none())
    );
    let result = joint::solve(&shell, &policies, &constraints, &Handles::new(), policy)
        .ok_or_else(|| anyhow::anyhow!("joint curve feasibility"))?;
    let ends = [shell.vertices[0], shell.vertices[1]];
    let controls = [
        ends[0],
        ends[0] + result[&h(0, 0)],
        ends[1] + result[&h(0, 1)],
        ends[1],
    ];
    assert!((result[&h(0, 0)] - Vector3::new(1., 0.3, 0.)).magnitude() < 1e-12);
    assert!((result[&h(0, 1)] - Vector3::new(-1., -0.3, 0.)).magnitude() < 1e-12);
    let bound = line_motion_bound(ends, controls, 0.1)
        .ok_or_else(|| anyhow::anyhow!("actual cubic departure"))?;
    assert!((0.086_602_540_378_443_86..=0.1).contains(&bound));
    assert!(line_motion_bound(ends, controls, 0.08).is_none());
    Ok(())
}
