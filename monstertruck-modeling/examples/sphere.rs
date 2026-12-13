//! Modeling a sphere
//!
//! Generated json file can be visualized by `simple-shape-viewer`, an example of `monstertruck-render`.

#[path = "common/sphere.rs"]
mod geometry;

fn main() -> anyhow::Result<()> {
    let sphere = geometry::build()?;
    let json = serde_json::to_vec_pretty(&sphere)?;
    std::fs::write("sphere.json", json)?;
    Ok(())
}
