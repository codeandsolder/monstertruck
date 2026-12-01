# Monstertruck Recovery Lab

Browser-native inspection of STEP recovery, with the original authored reference
graph and three geometry views in a common physical, body-local coordinate frame:

- Original B-rep tessellation (per imported STEP face occurrence).
- Native STEP constructive recovery (step-redox kernel-backed recovery graph).
- Mesh-only analytic recovery (Monstertruck's stitched mesh recovery API).

The worker owns the parsed document and runs tessellation and both recovery
pipelines for the selected solid. Native recovery caches the current body report;
other solids are not imported for recovery. Only the transferable geometry streams and JSON inspection metadata
reach the UI. Yarugc owns retained WebGPU meshes, camera projection, ray picking,
shading and selection updates. Picking uses the engine’s shared spatial BVH. The application does not implement a second CAD
kernel or GPU renderer.

Selection uses section-qualified STEP identities and actual source-face
provenance, including the polygon journal returned by shell stitching.
Constructive nodes expose their existing proof and source evidence; the replayed
native result currently has **whole-solid** selection, not invented face-to-face
correspondence. Select a constructive node and isolate it to replay its
intermediate geometry without changing the other views. Intermediate replay
does not inherit the final solid’s boundary proof. No guessed geometry is used to fill failed regions. Native
recovery and tessellation recovery have distinct tolerance policies. The mesh
chord budget is explicitly supplied; it is not inferred as a verified bound
from the nominal tessellator setting.

## Build and run

Requires the repositories' pinned Rust toolchains and wasm32-unknown-unknown
target, wasm-bindgen-cli matching the locked binding version (both workspaces),
and an up-to-date browser with WebGPU.

```sh
./build-site.sh /path/to/yarugc
cd ../../../..
uv run --no-project python -m http.server 8080 --bind 127.0.0.1 --directory target/recovery-preview-site
```

Open http://127.0.0.1:8080. The output is static and can be served over HTTPS;
local STEP files are never sent to a server. Generated JS and WASM are build
artifacts, not committed. The example uses an existing repository test fixture.

Browser smoke test (requires Chromium and the Yarugc shared browser runner):

```sh
node test-browser.mjs /path/to/yarugc ../../../../target/recovery-preview-site
```

## Boundaries

STEP solids are inspected individually (no assembly occurrence transforms yet).
The full authored reference graph includes multiple DATA sections. Files without
importable manifold solids can still be inspected as a reference graph.
An unrecovered or partial result is displayed as such, never replaced with
original geometry. Browser rendering requires WebGPU.
