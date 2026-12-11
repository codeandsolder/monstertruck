use anyhow::{Context, Result, ensure};
use std::borrow::Cow;
use step_redox::cad_ir::{CadModel, CadNode, NodeId};

/// Replay the selected graph occurrence rather than its unplaced definition.
/// Retain the enclosing placement and solver context, but not sibling solids
/// or subsequent modeling operations.
pub(super) fn replay_occurrence<'a>(
    model: &'a CadModel,
    root: NodeId,
    path: &[usize],
) -> Result<(Cow<'a, CadModel>, NodeId)> {
    ensure!(
        path.first() == Some(&root.0),
        "invalid constructive occurrence root"
    );
    let (selected, ancestors) = path.split_last().context("empty constructive occurrence")?;
    let mut child = NodeId(*selected);
    model.node(child)?;
    for edge in path.windows(2) {
        ensure!(
            model
                .node(NodeId(edge[0]))?
                .children()
                .contains(&NodeId(edge[1])),
            "invalid constructive occurrence edge"
        );
    }

    let mut replay = Cow::Borrowed(model);
    for &ancestor in ancestors.iter().rev() {
        let id = NodeId(ancestor);
        let wrapper = match model.node(id)? {
            CadNode::Transform { transform, .. } => CadNode::Transform {
                transform: *transform,
                child,
            },
            CadNode::SolverTolerance { tolerance_mm, .. } => CadNode::SolverTolerance {
                child,
                tolerance_mm: *tolerance_mm,
            },
            CadNode::Pattern { pattern, .. } => CadNode::Pattern {
                pattern: pattern.clone(),
                child,
            },
            _ => continue,
        };
        // Reuse an existing enclosing operation whenever its operand is
        // unchanged. Only a genuinely pruned branch needs a new wrapper.
        child = if &wrapper == model.node(id)? {
            id
        } else {
            replay.to_mut().add_node(wrapper)
        };
    }
    Ok((replay, child))
}

#[cfg(test)]
mod tests {
    use super::*;
    use step_redox::{
        cad_ir::{BooleanOp, Primitive, RigidTransform},
        cad_kernel::{CadKernel, monstertruck::MonstertruckKernel},
    };

    #[test]
    fn shared_definition_keeps_each_occurrence_in_body_coordinates() -> Result<()> {
        let mut model = CadModel::new();
        let base = model.add_node(CadNode::Primitive(Primitive::Box {
            size_mm: [2.0, 3.0, 4.0],
        }));
        let rotated = model.add_node(CadNode::Transform {
            child: base,
            transform: RigidTransform {
                matrix: [
                    [0.0, 0.0, 1.0, 10.0],
                    [0.0, 1.0, 0.0, 20.0],
                    [-1.0, 0.0, 0.0, 30.0],
                    [0.0, 0.0, 0.0, 1.0],
                ],
            },
        });
        let other = model.add_node(CadNode::Transform {
            child: base,
            transform: RigidTransform::translation_mm([-10.0, 0.0, 0.0]),
        });
        let union = model.add_node(CadNode::Boolean {
            op: BooleanOp::Union,
            children: vec![rotated, other],
        });
        let tolerance = model.add_node(CadNode::SolverTolerance {
            child: union,
            tolerance_mm: 0.001,
        });
        let root = model.add_node(CadNode::Transform {
            child: tolerance,
            transform: RigidTransform {
                matrix: [
                    [0.0, -1.0, 0.0, 5.0],
                    [1.0, 0.0, 0.0, 7.0],
                    [0.0, 0.0, 1.0, 9.0],
                    [0.0, 0.0, 0.0, 1.0],
                ],
            },
        });
        model.add_root(root)?;
        let kernel = MonstertruckKernel::project_standard();
        for (occurrence, expected_min, expected_max) in [
            (rotated, [-18.0, 17.0, 37.0], [-15.0, 21.0, 39.0]),
            (other, [2.0, -3.0, 9.0], [5.0, -1.0, 13.0]),
        ] {
            let path = [root.0, tolerance.0, union.0, occurrence.0, base.0];
            let (replay, selected) = replay_occurrence(&model, root, &path)?;
            let solid = kernel.evaluate(&replay, selected)?;
            let (min, max) = solid.solid().vertex_iter().fold(
                ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
                |(mut min, mut max), vertex| {
                    let p = vertex.point();
                    for i in 0..3 {
                        min[i] = min[i].min(p[i]);
                        max[i] = max[i].max(p[i]);
                    }
                    (min, max)
                },
            );
            for (actual, expected) in min
                .into_iter()
                .chain(max)
                .zip(expected_min.into_iter().chain(expected_max))
            {
                assert!(
                    (actual - expected).abs() < 1e-8,
                    "body-space bound {actual} != {expected}"
                );
            }
        }
        assert!(replay_occurrence(&model, root, &[root.0, base.0]).is_err());
        Ok(())
    }
}
