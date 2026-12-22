//! Exercise the same binding-facing geometry API natively and in browser WASM.
use monstertruck_wasm::{Solid, builder};

#[cfg(target_arch = "wasm32")]
wasm_bindgen_test::wasm_bindgen_test_configure!(run_in_browser);

fn assert_near(actual: &[f64], expected: &[f64], tolerance: f64) {
    assert_eq!(actual.len(), expected.len());
    for (index, (&actual, &expected)) in actual.iter().zip(expected).enumerate() {
        assert!(
            (actual - expected).abs() <= tolerance,
            "component {index}: {actual} differs from {expected} by more than {tolerance}",
        );
    }
}

fn verify_round_trip(solid: &Solid, bounds: &[f64], tolerance: f64) -> Result<(), String> {
    let polygon = solid.to_polygon(0.01);
    let original_bounds = polygon.bounding_box();
    assert_near(&original_bounds, bounds, tolerance);
    let mut buffer = polygon.to_buffer().ok_or("valid indexed render mesh")?;
    let vertices = buffer.take_vertex_buffer();
    let indices = buffer.take_index_buffer();
    assert_eq!(buffer.vertex_buffer_size(), 0);
    assert_eq!(buffer.index_buffer_size(), 0);
    assert_ne!(
        indices,
        [] as [u32; 0],
        "a solid must contain tessellated triangles"
    );
    assert_eq!(indices.len() % 3, 0);
    assert_eq!(vertices.len() % 8, 0);
    assert!(
        indices
            .iter()
            .all(|index| usize::try_from(*index).is_ok_and(|index| index < vertices.len() / 8))
    );
    assert!(polygon.to_obj().is_some(), "exportable polygon mesh");
    let json = solid
        .to_json()
        .map_err(|error| format!("serialize native solid: {error:?}"))?;
    let decoded = Solid::from_json(&json).ok_or("deserialize native solid")?;
    let decoded = decoded.to_polygon(0.01);
    assert_near(&decoded.bounding_box(), &original_bounds, 1.0e-6);
    assert_eq!(
        decoded
            .to_buffer()
            .ok_or("round-trip render mesh")?
            .index_buffer_size(),
        indices.len() * size_of::<u32>()
    );
    Ok(())
}

#[cfg_attr(target_arch = "wasm32", wasm_bindgen_test::wasm_bindgen_test)]
#[cfg_attr(not(target_arch = "wasm32"), test)]
fn swept_cube_has_unit_geometry_and_json_round_trips() -> Result<(), String> {
    let vertex = builder::vertex(-0.5, -0.5, -0.5).upcast();
    let edge = builder::extrude(&vertex, &[1.0, 0.0, 0.0])
        .map_err(|error| format!("edge sweep: {error:?}"))?;
    let face = builder::extrude(&edge, &[0.0, 1.0, 0.0])
        .map_err(|error| format!("face sweep: {error:?}"))?;
    let solid = builder::extrude(&face, &[0.0, 0.0, 1.0])
        .map_err(|error| format!("solid sweep: {error:?}"))?
        .into_solid()
        .ok_or("swept solid")?;
    verify_round_trip(&solid, &[-0.5, -0.5, -0.5, 0.5, 0.5, 0.5], 1.0e-6)
}

#[cfg_attr(target_arch = "wasm32", wasm_bindgen_test::wasm_bindgen_test)]
#[cfg_attr(not(target_arch = "wasm32"), test)]
fn closed_torus_has_analytic_extents_and_json_round_trips() -> Result<(), String> {
    let vertex = builder::vertex(0.75, 0.0, 0.25).upcast();
    let wire = builder::revolve(&vertex, &[0.75, 0.0, 0.0], &[0.0, 1.0, 0.0], None, 2)
        .map_err(|error| format!("closed generating circle: {error:?}"))?;
    let solid = builder::revolve(&wire, &[0.0, 0.0, 0.0], &[0.0, 0.0, 1.0], None, 2)
        .map_err(|error| format!("closed toroidal sweep: {error:?}"))?
        .into_shell()
        .ok_or("toroidal shell")?
        .into_solid()
        .ok_or("closed torus")?;
    verify_round_trip(&solid, &[-1.0, -1.0, -0.25, 1.0, 1.0, 0.25], 0.02)
}
