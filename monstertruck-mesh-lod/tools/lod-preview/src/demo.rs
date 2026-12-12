//! Procedural public test/demo asset; no game artwork.

use super::{Asset, AssetPolicy, Instance, Mesh, SCHEMA};
use anyhow::Result;

const fn vertex(position: [f32; 3], normal: [f32; 3], uv: [f32; 2]) -> [f32; 16] {
    [
        position[0],
        position[1],
        position[2],
        normal[0],
        normal[1],
        normal[2],
        uv[0],
        uv[1],
        1.0,
        1.0,
        1.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    ]
}

fn grid_indices(columns: u32, rows: u32, tube: bool) -> Vec<u32> {
    let mut indices = Vec::new();
    for row in 0..rows {
        for column in 0..columns {
            let a = row * (columns + 1) + column;
            let b = a + 1;
            let c = a + columns + 1;
            let d = c + 1;
            indices.extend(if tube {
                [a, c, b, b, c, d]
            } else {
                [a, b, d, a, d, c]
            });
        }
    }
    indices
}

fn panel() -> Mesh {
    let mut vertices = Vec::new();
    for y in 0_u16..=16 {
        for x in 0_u16..=16 {
            let u = f32::from(x) / 16.0;
            let v = f32::from(y) / 16.0;
            vertices.push(vertex([u - 0.5, v - 0.5, 0.0], [0.0, 0.0, 1.0], [u, v]));
        }
    }
    Mesh {
        vertices,
        indices: grid_indices(16, 16, false),
        external_levels: None,
    }
}

fn cylinder() -> Mesh {
    let mut vertices = Vec::new();
    for j in 0_u16..=8 {
        for i in 0_u16..=64 {
            let u = f64::from(i) / 64.0;
            let v = f64::from(j) / 8.0;
            let (z, x) = (u * std::f64::consts::TAU).sin_cos();
            #[expect(
                clippy::cast_possible_truncation,
                reason = "The asset wire format deliberately stores 32-bit vertex attributes"
            )]
            let vertex = vertex(
                [
                    (x * 0.32) as f32,
                    ((v - 0.5) * 1.6) as f32,
                    (z * 0.32) as f32,
                ],
                [x as f32, 0.0, z as f32],
                [u as f32, v as f32],
            );
            vertices.push(vertex);
        }
    }
    Mesh {
        vertices,
        indices: grid_indices(64, 8, true),
        external_levels: None,
    }
}

fn instance(mesh: usize, part: usize, material: &str, x: f32) -> Instance {
    Instance {
        mesh,
        part,
        reference: 0,
        submesh: 0,
        material: material.to_owned(),
        transform: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [x, 0.0, 0.0, 1.0],
        ],
    }
}

/// Generate the same public asset used in the actual comparison viewer.
/// # Errors
/// JSON serialization failure.
pub fn demo_asset() -> Result<String> {
    Ok(serde_json::to_string(&Asset {
        schema: SCHEMA.to_owned(),
        name: "Procedural tank and panels".to_owned(),
        units: "m".to_owned(),
        policy: AssetPolicy::Static,
        external_backend: None,
        meshes: vec![panel(), cylinder()],
        instances: vec![
            instance(0, 0, "Panel", -0.95),
            instance(1, 1, "Tank", 0.0),
            instance(0, 2, "Panel", 0.95),
        ],
    })?)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn procedural_asset_has_shared_panel_and_tank_geometry() -> Result<()> {
        let asset: Asset = serde_json::from_str(&demo_asset()?)?;
        assert_eq!(asset.meshes.len(), 2);
        assert_eq!(asset.instances.len(), 3);
        assert_eq!(
            asset
                .instances
                .iter()
                .map(|instance| instance.mesh)
                .collect::<Vec<_>>(),
            [0, 1, 0]
        );
        assert_eq!(asset.meshes[0].indices.len() / 3, 512);
        assert_eq!(asset.meshes[1].indices.len() / 3, 1024);
        for mesh in &asset.meshes {
            mesh.validate()?;
        }
        Ok(())
    }
}
