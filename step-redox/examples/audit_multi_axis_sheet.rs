use anyhow::{Context, Result, ensure};
use std::path::{Path, PathBuf};
use step_redox::{cad_kernel::{CadKernel, monstertruck::MonstertruckKernel}, complete_ir::recover_complete_ir_with_kernel_bytes, compare_analytic_solid_boundaries_bytes};
fn main() -> Result<()> {
    let out = PathBuf::from(std::env::args_os().nth(1).context("missing audit directory")?);
    for item in std::env::args_os().skip(2) {
        let input = PathBuf::from(item);
        if let Err(error) = inspect(&input, &out) { eprintln!("{}: {error:#}", input.display()); }
    }
    Ok(())
}
fn inspect(input: &Path, out: &Path) -> Result<()> {
    let bytes = std::fs::read(input)?;
    let name = input.file_stem().and_then(|value| value.to_str()).context("source name")?;
    let kernel = MonstertruckKernel::project_standard();
    let report = recover_complete_ir_with_kernel_bytes(&bytes, &kernel)?;
    ensure!(report.body_count == 1 && report.constructively_recovered_solid_count == 1, "source not completely recovered");
    let original_id = report.body_scan.solids[0].source.id;
    let fragments = report.solid_extrusions.into_iter().chain(report.solid_lofts).chain(report.solid_revolutions).chain(report.radial_slot_revolutions).chain(report.solid_sweeps).chain(report.periodic_chains).chain(report.boundary_feature_composites).chain(report.edge_treatment_composites).chain(report.same_domain_normalized_solids).chain(report.extrusion_core_unions).map(|item| item.fragment).collect::<Vec<_>>();
    let [fragment] = fragments.as_slice() else { anyhow::bail!("expected one selected fragment"); };
    fragment.model.validate()?;
    let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
    ensure!(kernel.summarize(&evaluated).is_single_solid(), "invalid native solid");
    let rebuilt = kernel.to_step(&evaluated)?;
    let ids = rebuilt.lines().filter_map(|line| { let (id, value) = line.trim().split_once('=')?; if !value.trim_start().starts_with("MANIFOLD_SOLID_BREP(") {return None;} id.trim().trim_start_matches('#').parse::<u64>().ok() }).collect::<Vec<_>>();
    let [rebuilt_id] = ids.as_slice() else { anyhow::bail!("expected one exported solid"); };
    let comparison = compare_analytic_solid_boundaries_bytes(&bytes, original_id, rebuilt.as_bytes(), *rebuilt_id)?;
    std::fs::write(out.join(format!("{name}.rebuilt.step")), &rebuilt)?;
    std::fs::write(out.join(format!("{name}.boundary.json")), serde_json::to_vec_pretty(&comparison)?)?;
    println!("{} source={} rebuilt={} nodes={} equivalent={} family={:?}", name, original_id, rebuilt_id, fragment.model.nodes.len(), comparison.equivalent, fragment.source);
    Ok(())
}
