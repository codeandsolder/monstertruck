use anyhow::{Context, Result, ensure};
use monstertruck_geometry::{
    prelude::{EuclideanSpace, Point3, Vector3},
    rational_screw::RationalScrewMotion,
};
use monstertruck_io::step::save::{CompleteStepDisplay, StepHeaderDescriptor, StepModel};
use monstertruck_modeling::builder::{ScrewStockPartition, rational_screw_stock_partition};
use std::f64::consts::TAU;

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let output = args.next().context("output directory or --qualify FILE")?;
    if output == "--qualify" {
        let path = args.next().context("STEP input")?;
        ensure!(args.next().is_none(), "unexpected arguments");
        return qualify(&std::fs::read(path)?);
    }
    ensure!(args.next().is_none(), "unexpected arguments");
    let output = std::path::Path::new(&output);
    // Trapezoidal groove, stock chamfered at both ends. Cutter caps
    // are entirely outside the finite stock at the start and end.
    let section = [[3.5, 5.2], [2.8, 5.4], [2.8, 5.6], [3.5, 5.8]];
    let stock = [[2.7, 1.0], [3.5, 1.8], [3.5, 4.2], [2.7, 5.0]];
    let motion = RationalScrewMotion::new(Point3::origin(), Vector3::unit_z(), -5.0 * TAU, -5., 40)
        .context("regular screw motion")?;
    let solid = rational_screw_stock_partition(
        motion,
        Vector3::unit_x(),
        &section,
        &stock,
        ScrewStockPartition::RemainingStock,
    )?;
    ensure!(solid.is_geometric_consistent(), "authored screw solid");
    let [shell] = solid.boundaries().as_slice() else {
        anyhow::bail!("one shell required")
    };
    shell.check_solid_boundary()?;
    eprintln!("{} faces", shell.len());
    let compressed = solid.compress();
    let name = "synthetic_screw_groove.step";
    let header = StepHeaderDescriptor {
        file_name: name.to_owned(),
        time_stamp: "2000-01-01T00:00:00".to_owned(),
        authors: vec!["codeandsolder".to_owned()],
        organization: vec!["codeandsolder".to_owned()],
        organization_system: "authored screw meridian".to_owned(),
        ..Default::default()
    };
    let step = CompleteStepDisplay::new(StepModel::from(&compressed), header).to_string();
    std::fs::write(output.join(name), &step)?;
    qualify(step.as_bytes())
}

/// Keep recognition, local trim coverage, and whole-solid admission distinct.
/// A geometrically consistent native shell alone is not a recovery fixture.
fn qualify(bytes: &[u8]) -> Result<()> {
    use monstertruck_io::step::load::ParsedStepSource;
    use step_p21::ast::EntityInstance;
    use step_redox::{
        SourceEntity, boundary_proof::compare_analytic_boundaries,
        cad_kernel::monstertruck::MonstertruckKernel, cad_recovery::detect_rational_screw_grooves,
        complete_ir::recover_complete_ir_with_kernel_bytes,
    };
    let exchange = ParsedStepSource::parse(bytes)?.exchange;
    let [section] = exchange.data.as_slice() else {
        anyhow::bail!("expected one DATA section");
    };
    let entities = &section.entities;
    let sources: Vec<_> = entities
        .iter()
        .enumerate()
        .filter_map(|(ordinal, entity)| match entity {
            EntityInstance::Simple { id, record } if record.name == "MANIFOLD_SOLID_BREP" => {
                Some(SourceEntity {
                    data_section: 0,
                    ordinal,
                    id: *id,
                })
            }
            _ => None,
        })
        .collect();
    let [source] = sources.as_slice() else {
        anyhow::bail!("expected one manifold solid");
    };
    let grooves = detect_rational_screw_grooves(entities);
    eprintln!("{} screw groove candidates", grooves.len());
    for groove in &grooves {
        eprintln!("{groove:#?}");
        eprintln!(
            "local trim: {:#?}",
            groove.certify_local_trim(&exchange, *source)
        );
    }
    let comparison = compare_analytic_boundaries(source.id, entities, source.id, entities);
    eprintln!(
        "source boundary supported: {}; reason: {:?}",
        comparison.first.supported, comparison.first.reason
    );
    let report =
        recover_complete_ir_with_kernel_bytes(bytes, &MonstertruckKernel::project_standard())?;
    ensure!(
        report.source_boundary_verified_solids.contains(source),
        "source not verified: {:?}",
        report.kernel_recovery_failures
    );
    ensure!(!grooves.is_empty(), "no authored screw groove recognized");
    for groove in &grooves {
        groove.certify_local_trim(&exchange, *source)?;
    }
    Ok(())
}
