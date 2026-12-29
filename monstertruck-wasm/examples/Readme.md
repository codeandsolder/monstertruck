# Rust/WASM mesh viewer

From this directory, run `trunk serve --locked` with Trunk and the workspace's
Rust toolchain (including `wasm32-unknown-unknown`). Trunk generates the
JavaScript loader; the viewer itself is Rust.

Drag the model to orbit. Open a modeled solid JSON or STEP file to replace
the initial cube. Download the triangulated model as OBJ.
