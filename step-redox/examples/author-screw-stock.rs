use anyhow::{Context, Result, ensure};
use monstertruck_geometry::{
    prelude::{EuclideanSpace, Point3, Vector3},
    rational_screw::RationalScrewMotion,
};
use monstertruck_io::step::save::{CompleteStepDisplay, StepHeaderDescriptor, StepModel};
use monstertruck_modeling::builder::{ScrewStockPartition, rational_screw_stock_partition};
use std::f64::consts::TAU;

fn main() -> Result<()> {
    let output = std::env::args_os().nth(1).context("output directory")?;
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
    std::fs::write(output.join(name), step)?;
    Ok(())
}
