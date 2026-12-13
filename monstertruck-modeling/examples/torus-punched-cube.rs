//! A cube punched by a torus.
//!
//! Generated json file can be visualized by `simple-shape-viewer`, an example of `monstertruck-render`.

#[path = "common/torus_punched_cube.rs"]
mod geometry;

fn main() -> anyhow::Result<()> {
    let solid = geometry::build()?;
    let json = serde_json::to_vec_pretty(&solid)?;
    std::fs::write("torus-punched-cube.json", json)?;
    Ok(())
}
