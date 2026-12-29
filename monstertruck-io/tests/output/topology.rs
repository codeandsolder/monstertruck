use super::{fixtures, watertight::assert_closed_manifold};
use monstertruck_io::step::save::*;

#[test]
fn authored_solid_and_shell_exports_are_closed_manifolds() -> anyhow::Result<()> {
    for (name, solid) in fixtures::suite()? {
        let solid = solid.compress();
        let step =
            CompleteStepDisplay::new(StepModel::from(&solid), StepHeaderDescriptor::default())
                .to_string();
        assert_closed_manifold(name, &step)?;
        if solid.boundaries.len() > 1 {
            assert!(
                step.contains("BREP_WITH_VOIDS("),
                "{name}: inner shell not exported as a void"
            );
        }
        for (i, shell) in solid.boundaries.iter().enumerate() {
            let step =
                CompleteStepDisplay::new(StepModel::from(shell), StepHeaderDescriptor::default())
                    .to_string();
            assert_closed_manifold(&format!("{name} shell {i}"), &step)?;
        }
    }
    Ok(())
}

#[test]
fn authored_multiple_solids_export_distinct_closed_manifolds() -> anyhow::Result<()> {
    let solids = fixtures::suite()?
        .into_iter()
        .map(|(_, solid)| solid.compress())
        .collect::<Vec<_>>();
    let step = CompleteStepDisplay::new(
        StepModels::from_iter(&solids),
        StepHeaderDescriptor::default(),
    )
    .to_string();
    assert_closed_manifold("multi-solid document", &step)?;
    let table = monstertruck_io::step::load::Table::from_step(&step)?;
    assert_eq!(table.manifold_solid_brep.len(), solids.len());
    Ok(())
}
