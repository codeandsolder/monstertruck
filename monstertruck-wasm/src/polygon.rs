use crate::{IntoWasm, Shell, Solid};
use derive_more::{Deref, DerefMut, From, Into};
use monstertruck_meshing::prelude::{obj, stl};
use wasm_bindgen::prelude::wasm_bindgen;

/// Wasm wrapper by Polygonmesh
#[wasm_bindgen]
#[derive(Clone, Debug, Into, From, Deref, DerefMut)]
pub struct PolygonMesh(monstertruck_meshing::prelude::PolygonMesh);

impl IntoWasm for monstertruck_meshing::prelude::PolygonMesh {
    type WasmWrapper = PolygonMesh;
}

fn parse_stl_type(name: &str) -> Option<stl::StlType> {
    match name {
        "automatic" => Some(stl::StlType::Automatic),
        "ascii" => Some(stl::StlType::Ascii),
        "binary" => Some(stl::StlType::Binary),
        _ => None,
    }
}

/// Buffer for rendering polygon
#[wasm_bindgen]
#[derive(Debug, Clone, Default)]
pub struct PolygonBuffer {
    vertices: Vec<f32>,
    indices: Vec<u32>,
}

#[wasm_bindgen]
impl PolygonMesh {
    /// input from obj format
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_obj(data: &[u8]) -> Option<Self> {
        obj::read::<&[u8]>(data)
            .map_err(|e| {
                gloo_console::error!(format!("{e}"));
            })
            .ok()
            .map(IntoWasm::into_wasm)
    }
    /// input from STL format.
    ///
    /// `stl_type` is one of `"automatic"`, `"ascii"`, or `"binary"`.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_stl(data: &[u8], stl_type: &str) -> Option<Self> {
        let stl_type = parse_stl_type(stl_type)?;
        stl::read::<&[u8]>(data, stl_type)
            .map_err(|e| {
                gloo_console::error!(format!("{e}"));
            })
            .ok()
            .map(IntoWasm::into_wasm)
    }
    /// output obj format
    #[must_use = "The converted representation is returned; ignoring it discards the conversion."]
    pub fn to_obj(&self) -> Option<Vec<u8>> {
        let mut res = Vec::new();
        obj::write(&self.0, &mut res)
            .map_err(|e| {
                gloo_console::error!(format!("{e}"));
            })
            .ok()?;
        Some(res)
    }
    /// output STL format.
    ///
    /// `stl_type` is one of `"automatic"`, `"ascii"`, or `"binary"`.
    #[must_use = "The converted representation is returned; ignoring it discards the conversion."]
    pub fn to_stl(&self, stl_type: &str) -> Option<Vec<u8>> {
        let stl_type = parse_stl_type(stl_type)?;
        let mut res = Vec::new();
        stl::write(&self.0, &mut res, stl_type)
            .map_err(|e| {
                gloo_console::error!(format!("{e}"));
            })
            .ok()?;
        Some(res)
    }
    /// Returns polygon buffer
    #[must_use = "The converted representation is returned; ignoring it discards the conversion."]
    pub fn to_buffer(&self) -> Option<PolygonBuffer> {
        let packed = self.0.triangle_buffers().ok()?;
        Some(PolygonBuffer {
            vertices: packed.vertices.into_flattened(),
            indices: packed.indices,
        })
    }
    /// meshing shell
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_shell(shell: &Shell, tol: f64) -> Self { shell.to_polygon(tol) }
    /// meshing solid
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_solid(solid: &Solid, tol: f64) -> Self { solid.to_polygon(tol) }
    /// Returns the bonding box
    #[must_use = "Ignoring this result discards the bonding box."]
    pub fn bounding_box(&self) -> Vec<f64> {
        let bdd = self.0.bounding_box();
        let min = bdd.min();
        let max = bdd.max();
        vec![min[0], min[1], min[2], max[0], max[1], max[2]]
    }
    /// merge two polygons: `self` and `other`.
    pub fn merge(&mut self, other: Self) { self.0.merge(other.0); }
}

#[wasm_bindgen]
impl PolygonBuffer {
    /// Takes the vertex buffer, leaving it empty. One attribute contains `position: [f32; 3]`, `uv_coord: [f32; 2]` and `normal: [f32; 3]`.
    #[must_use = "The computed vertex buffer collection is returned and must be retained or inspected."]
    pub fn take_vertex_buffer(&mut self) -> Vec<f32> { std::mem::take(&mut self.vertices) }
    /// The remaining length (bytes) of the vertex buffer. (Num of attributes) * 8 components * 4 bytes.
    #[must_use = "The computed vertex buffer size quantity is reported through this return value."]
    #[expect(
        clippy::missing_const_for_fn,
        reason = "wasm-bindgen rejects exported const functions"
    )]
    pub fn vertex_buffer_size(&self) -> usize { self.vertices.len() * 4 }
    /// Takes the index buffer, leaving it empty. `u32`.
    #[must_use = "The computed index buffer collection is returned and must be retained or inspected."]
    pub fn take_index_buffer(&mut self) -> Vec<u32> { std::mem::take(&mut self.indices) }
    /// The remaining length (bytes) of the index buffer. (Num of triangles) * 3 vertices * 4 bytes.
    #[must_use = "The computed index buffer size quantity is reported through this return value."]
    #[expect(
        clippy::missing_const_for_fn,
        reason = "wasm-bindgen rejects exported const functions"
    )]
    pub fn index_buffer_size(&self) -> usize { self.indices.len() * 4 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn buffer_transfer_preserves_contents_and_empties_only_taken_buffer() {
        let mut buffer = PolygonBuffer {
            vertices: vec![1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            indices: vec![0, 0, 0],
        };
        assert_eq!(buffer.vertex_buffer_size(), 32);
        assert_eq!(
            buffer.take_vertex_buffer(),
            [1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 0.0, 1.0]
        );
        assert_eq!(buffer.vertex_buffer_size(), 0);
        assert_eq!(buffer.index_buffer_size(), 12);
        assert_eq!(buffer.take_index_buffer(), [0, 0, 0]);
        assert_eq!(buffer.index_buffer_size(), 0);
        assert_eq!(buffer.take_vertex_buffer(), Vec::<f32>::new());
        assert_eq!(buffer.take_index_buffer(), Vec::<u32>::new());
    }
}
