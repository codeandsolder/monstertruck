use monstertruck_io::step::load::{
    StepModelSpace, Table,
    step_geometry::{Curve3D, StepParameterCurve, Surface as StepSurface},
};
use monstertruck_modeling::Point3;
use monstertruck_topology::compress::CompressedTrimmedSolid;

pub type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;
pub type StepTrimmedSolid =
    CompressedTrimmedSolid<Point3, Curve3D, StepSurface, StepParameterCurve>;

/// Load the one-solid analytic fixtures used by healing regressions.
pub fn compressed_fixture(name: &str) -> TestResult<StepTrimmedSolid> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../resources/step")
        .join(name);
    let bytes = std::fs::read(path)?;
    let table = Table::from_step_bytes(&bytes)?;
    let mut solids = table.manifold_solid_brep.values();
    let holder = solids.next().ok_or("fixture has no MANIFOLD_SOLID_BREP")?;
    if solids.next().is_some() {
        return Err("fixture must contain exactly one MANIFOLD_SOLID_BREP".into());
    }
    Ok(table.to_compressed_trimmed_solid(holder, StepModelSpace::AUTHORED)?)
}
