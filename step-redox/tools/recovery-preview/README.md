# Monstertruck Recovery Lab

Browser-native inspection of STEP recovery, with the original authored reference
graph and three geometry views in a common physical, body-local coordinate frame:

- Original B-rep tessellation (per imported STEP face occurrence).
- Native STEP constructive recovery (step-redox kernel-backed recovery graph).
- Mesh-only analytic recovery (Monstertruck's stitched mesh recovery API).

The worker owns the indexed, resolved document and runs tessellation and both
recovery pipelines for the selected solid. Native recovery caches the current
body report; other solids are not imported for recovery. Only transferable
geometry streams and JSON inspection metadata reach the UI. Yarugc owns retained
WebGPU meshes, camera projection, ray picking, shading and selection updates.
Picking uses asynchronous framebuffer-exact GPU depth/ID readback. The application does not implement
a second CAD kernel or GPU renderer. Recovery graph, carrier and region lists
use fixed-height DOM virtualization with source-reference search and a linked
selection filter. The browser test exercises a 100,000-row list independently
of CAD computation.

Selection uses section-qualified STEP identities and actual source-face
provenance, including the polygon journal returned by shell stitching.
Constructive nodes expose their existing proof and source evidence. Selecting
a graph occurrence replays its feature in the same body frame as the other
views, retaining enclosing placement transforms and solver tolerance but
excluding later modeling operations. Shared definitions retain distinct
root-to-node occurrence identities. Selecting a generating profile operation
shows its original recovered sketch in local XY millimetres: extrusion and
sweep profiles, revolution profiles with their axis, and all loft sections.
Interior loops and curved edges are retained; displayed curves are samples of
the recovered geometry, not outlines inferred from the solid tessellation.
Selecting the graph root restores the complete solid. Native
boundary selection reuses the full oriented analytic boundary proof's support
bijection and the STEP exporter's exact topology occurrence journal. Faces on
the same oriented carrier form a many-to-many group, so merged/split face
partitions are not assigned invented one-to-one identities. Disconnected
patches sharing a carrier remain grouped. Where the authored boundary proof is
unavailable, connected same-oriented analytic patches are locally selectable
with no claimed source correspondence. Intermediate replay does not inherit
the final solid's boundary proof. Select an authored entity
to retrieve its canonical Part 21 record on demand, without sending every record's
parameter text to the UI during loading. No guessed geometry is used to fill
failed regions. Native recovery and tessellation recovery have distinct tolerance policies. The mesh
chord budget is explicitly supplied; it is not inferred as a verified bound
from the nominal tessellator setting.

## Physical comparison statistics

Surface areas are accumulated from the original f64 triangles before GPU
normalization. Optional deviation measurement constructs Monstertruck triangle
surface indexes in a common translated millimetre frame. Equal-area strata and
deterministic low-discrepancy barycentric samples measure both directions to the
actual target triangles. The maximum is over samples only, not a Hausdorff bound
or a substitute for the independent native boundary proof. RMS is the equal
combination of the two directed RMS values. Partial surfaces and intermediate
replays do not receive full-body deviation estimates. Measurement timing is
reported separately from recovery. Disable sampling to avoid its index and
memory costs.

## Run diagnostics

The inspector's **Run diagnostics** view keeps source tessellation, native and
mesh recovery notes visible even when geometry is selected. It separates
computation outcomes from GPU upload errors and intermediate replay failures.
Search messages, kinds, region labels or section-qualified source references;
filter by stage, inspect the full message, follow authored references or jump
to the corresponding displayed region, and copy the filtered diagnostics.
The list is virtualized.

The run summary preserves the submitted settings and distinguishes queued,
running, completed, partial, unrecovered, errored, cancelled and unexecuted
stages. Cancelling retains only the results already received; the worker is
reopened, and constructive replay requires a fresh comparison. Export report
(`monstertruck-recovery-comparison-v3`) includes the run execution outcome,
submitted settings, physical statistics, source and recovery identities,
constructive graph, diagnostics and any isolated intermediate replay as JSON.
A cancelled comparison with no results cannot be exported. No file content
is uploaded.

### Report a visual issue

Use **Report visual issue** in either inspector to capture the currently rendered
Yarugc inspection canvas before a comment dialog opens. Review the captured
viewport and add reproduction steps; **Download report** creates a single local
TAR containing `screenshot.png`, `comments.txt`, `report.txt` and
`metadata.json`. The latter includes the exact built source revisions (when
available), capture time, viewport dimensions, camera, accepted render settings,
source/selection identities and the submitted comparison context. It does not
include the original STEP or LOD file or any other browser tab. Cancelling writes
nothing. It captures the actual GPU viewport, not the surrounding DOM chrome.
The site never sends the screenshot, comment or metadata to a server.

## Inspection host

The site delegates viewport scheduling, canvas resizing, pointer capture,
selection and GPU lifecycle to the shared Yarugc `InspectionHost`. The site
adapter owns only application controls, settings, and status presentation.
CPU navigation remains available after GPU device loss. The publishing workflow
pins a merged Yarugc revision.

## Build and run

Requires the repositories' pinned Rust toolchains and wasm32-unknown-unknown
target, wasm-bindgen-cli matching the locked binding version (both workspaces),
Trunk 0.22.2 for generated application and worker entrypoints, Node.js for copying the curated fixture manifest, and an up-to-date browser with WebGPU.

```sh
./build-site.sh /path/to/yarugc
cd ../../../..
uv run --no-project python -m http.server 8080 --bind 127.0.0.1 --directory target/recovery-preview-site
```

Open http://127.0.0.1:8080. The output is static and can be served over HTTPS;
local STEP files are never sent to a server. Both application controllers, worker protocols, and reusable browser widgets are written in Rust. Generated JS and WASM are build
artifacts, not committed. Five examples reuse existing repository validation
fixtures: box, conical and hollow frusta, nested boss, Rational prism, and a nested repeated-box assembly with mixed length units and a reversed relationship.

Browser smoke test (requires Chromium and the Yarugc shared browser runner):

```sh
bash test-site.sh ../../../../target/recovery-preview-site
```

## Publication

The `Recovery Lab website` workflow qualifies PR builds and publishes only on release tags
matching `v*`. The renderer is pinned to a full commit SHA from Yarugc main
containing the inspection renderer and its orientation ABI. The workflow
verifies its ancestry, installs both pinned compilers, uses mandatory shared
sccache, verifies the locked wasm-bindgen archive against its GitHub release
digest, validates the built site in Chromium, and records the two source
revisions in `build.json`.

GitHub Actions is the repository Pages source. The workflow uploads the static
site and deploys exactly the generated Pages artifact. PR builds validate the website without deploying it.

## Boundaries

STEP solids are recovered individually in definition space. The Assembly tab navigates authored product definitions and usage paths, composes their physical placements, and can orient all three centered panels in root assembly axes without uploading geometry again. The occurrence inspector and exported JSON include the complete placement and root-space body center. Simultaneous rendering of an entire assembled product is not yet supported.
The full authored reference graph includes multiple DATA sections. Files without
importable manifold solids can still be inspected as a reference graph.
An unrecovered or partial result is displayed as such, never replaced with
original geometry. Browser rendering requires WebGPU. A terminal device failure closes the GPU settings modal, stops rendering and leaves CPU analysis, source inspection and JSON export available. Both reports record the independent viewport failure; reopen the page to restore rendering.

## KSP LOD Lab

The **KSP LOD** tab (`lod.html`) imports local `*.lod.json` bundles. Its
independent compute module lives in
`monstertruck-mesh-lod/tools/lod-preview`. Both tabs use the same Yarugc
viewport, camera, wireframe and selection controller.

- Source geometry, Monstertruck index LODs, and historical external LODs
  retain the same source vertices, thirteen KSP simplification attributes,
  immutable mesh identities, and affine placement transforms. No welding
  across mesh/material boundaries. Repeated placements share baked levels.
- The equal-budget mode uses a fixed orthographic projected extent and the
  simplifier's reported error, scaled by a conservative affine norm. It is
  not a full perspective camera/visibility/hysteresis simulation. Ordinal
  mode directly steps each mesh's generated tiers, clamping shorter chains
  at their coarsest level.
- The current path calls `CompactMesh::index_lods` with KSP's vessel targets
  and alpha-tested exclusion policy. Certified exact planar reduction can
  be enabled explicitly; it is experimental for vessels, and appropriate
  for static geometry. The public demo is entirely procedural. Its
  meshoptimizer-only baseline uses the same pinned backend without that
  prepass; imported KSP bundles instead retain the real external
  `meshoptimizer-rs 0.2.19` tiers from the former application path.
- Optional area-stratified bidirectional surface sampling is in metres,
  independent of display normalization. Sample maxima are not certified
  Hausdorff bounds. The inspector currently displays geometry and normal
  shading, not original textures or alpha-test rasterization, and compares
  whole-mesh index tiers, not cluster DAG cuts.

Export a stock craft with the private KSP-native command:

```sh
ksp-native --export-lod-preview "$KSP_ROOT" "$CRAFT_FILE" "$OUTPUT.lod.json"
```

Validate exported assets directly with the native shared engine (no browser
site, Node, or generated Wasm required):

```sh
cargo run --locked --release -p monstertruck-lod-preview --bin validate-lod-assets -- "$OUTPUT.lod.json"
```

The command reports numeric and clustered cuts, immutable reference tiers,
cluster storage, representative projected-error transitions and sampled
deviation. It rejects disagreement between catalogue predictions and actual
geometry.

Open the file in the LOD tab. The schema
`monstertruck-lod-asset-v1` has metre-space source meshes (`vertices` as
16 floats: position XYZ, normal XYZ, primary UV, RGB, secondary UV,
alpha cutoff, local XZ; `indices` as triangle indices), optional per-mesh
`external_levels` (original-source indices and `error_m`), and instance
records (mesh index, part/reference/submesh IDs, material, column-major
affine transform). Imported external levels must carry consistent
`external_backend` provenance. Stock game assets and derived bundles stay
on the local host, never in the published site.

Build output must be absent or empty. The build records the two clean
source revisions in `build.json` and includes both project license texts.

Drop a STEP model or KSP LOD bundle anywhere in either tab, including on an
already loaded viewport. The full-page overlay distinguishes file drops from
camera gestures. Both file pickers accept either format, and the extension
selects the appropriate inspector. Cross-tab routing uses a single-use
same-origin IndexedDB handoff; the target consumes and deletes the file record.
No network upload is involved. Unsupported extensions and multiple simultaneous
files are rejected without replacing the active model.

### Configuring LOD generation

Open **LOD generation** after loading a model. Defaults are derived from the
asset's static/vessel policy and the largest source mesh. The editor shows the
affected unique definitions, instance counts, triangle totals and selected
mesh extent. Each tier accepts a retained percentage or exact per-mesh
triangle cap, relative (% of local extent) or absolute (metres) error limit,
border locks, permissive seam collapse and disconnected-component pruning.
The exact planar prepass, alpha-test preservation and small-mesh cutoff can
also be configured. Select an instance and choose **Customize mesh** to
override its shared definition; all occurrences use the same policy.
**Restore model defaults** removes overrides and restores the loaded asset's
preset. Click **Apply & compare** to commit edits. Only changed effective
policies rebake; imported historical tiers and source geometry stay immutable.
The budget slider snaps to the actual projected tier transitions of both
catalogues at the selected extent. Reports include the executed configuration.

### Error / triangle tradeoff

The LOD sidebar plots exact changes in indexed triangle count over the union
of reported projected-error thresholds from both baked catalogues. Its
horizontal axis uses a log-like scale including zero; the displayed paths
are quantized to subpixel bins, while selection and inverse budget searches
retain every transition. Choose whole model or selected instance. Clicking
the plot selects the nearest threshold. **Fit current** and **Fit external**
find the lowest shared error budget meeting a requested triangle count for
that catalogue; unreachable requests report the coarsest available count.
Counts describe indexed triangles before degenerate filtering, not sampled
surface error or a hard rendering cost guarantee. Neither search rebakes
geometry. The pure transition sweep regression is included in the browser test.

### Cluster hierarchy comparison

In **LOD generation**, select **Cluster hierarchy (experimental)** to compare
the actual retained MDAG builder and cut selector with the immutable historical
whole-mesh tiers. The default hierarchy configuration follows KSP scenery
(128 triangles per cluster, 24-bit quantization, 256 minimum source triangles,
protected open/nonmanifold boundaries and UV seams). The existing planar,
alpha-test and per-definition size policy also applies. Cluster-specific
settings are global; whole-mesh numeric targets are retained when switching.
Excluded definitions render their exact source geometry.

Ordinal zero is always the exact original; ordinal one is the finest snapped
cluster cut, followed by the complete DAG's coarsening transitions. These
are error transitions, not homogeneous hierarchy depths. The comparison uses
fixed orthographic projected scale, so each transition can be enumerated
without duplicating its geometry. A reusable Monstertruck cut-cost sweep
processes tied group replacements atomically; the actual backend cut selector
is checked against the catalogue whenever geometry is emitted. A reported
error floor includes maximum measured vertex snap displacement, not a
continuous Hausdorff certificate. The instance inspector shows hierarchy
depth, groups, pinned groups, stored triangles, snapped vertices and
cluster counts. The existing sampled deviation mode independently compares
the rendered cuts with the authored geometry. Vessel use is experimental;
this is not KSP's live scenery eligibility, perspective visibility,
streaming or GPU cluster rendering implementation.

### Live camera LOD

Live camera is the default comparison mode. Scroll the viewport or use
the zoom buttons and Fit to change both catalogues at the applied pixel
error budget. The projected extent follows Yarugc's normalized-frame
orthographic camera and actual framebuffer dimensions, including the
single/three-pane layout and display scaling. The common extent bounds
both screen axes in every visible pane. The original source stays fixed.
Only panels whose exact per-instance tier identities change require a
new worker geometry cut and GPU upload; otherwise the existing buffers
and sampled physical deviations are retained and projected errors updated.
At most one worker request is in flight, with the newest camera projection
checked on completion. The error/cost chart refreshes after zoom input settles.
Editing generation controls never rebakes during zoom; Apply commits them.
Fixed projected extent and explicit ordinal modes remain available for
controlled comparisons. Sampled surface deviation is optional and adds
work to changed cuts. Live mode is orthographic inspection, not a
perspective cluster-streaming simulation.

LOD reports use `monstertruck-lod-report-v3`: tier catalogues belong to
`summary.mesh_catalogue`, indexed by each instance's `mesh` identifier.
Instances carry placement metadata rather than copies of tier arrays. The
imported asset format remains `monstertruck-lod-asset-v1`; unknown input fields
are rejected. Geometry and deviation calculations subtract a shared placement
origin before transforming into the comparison frame, preserving local detail
under large common translations. Camera-only updates do not clone or serialize
generation policies, rebake geometry, or allocate replacement selection records
when the exact cut remains unchanged.


### Shared LOD budget and browser qualification

The baked normalized mesh catalogue is consumed by Rust `BudgetCatalogue` and
`BudgetCurve` in `monstertruck-lod-preview`. A retained WebAssembly catalogue
owns the exact error sweep, inverse triangle-count selection and selected-instance
filtering. The existing browser chart renders its snapshot and calls the same
Rust queries; tier lists remain stored once per definition. The procedural
sample is generated from Rust's asset schema, rather than a separate browser
geometry implementation. Native tests compare every transition against actual
numeric and cluster cuts. Chromium tests qualify the Rust recovery and LOD
bindings with the version-matched wasm-bindgen runner before website publication.

Assembly occurrence navigation is provided by the lightweight `monstertruck-inspection-model` crate, shared by native and browser hosts. It retains authored product definitions, emits only bounded compact occurrence rows, and composes selected physical placements in Rust. The browser initializes its small WASM binding on the UI thread; CAD recovery remains worker-owned.
The full-site test uses the generated wasm-bindgen browser runner with explicit Chromium/Vulkan. The Rust site suite drives actual recovery and LOD workers, GPU picking and modal input, browser device loss, exports, mobile control reachability, file handoffs and large virtual lists. Reports include the current shared camera, layout and wireframe state. No handwritten JavaScript test module is staged or deployed.

Recovery diagnostics also live in the shared model. Native stages publish a compact typed diagnostic projection, retaining computation outcomes separately from GPU failures. Browser filtering, ranking, stable selection and clipboard formatting use the same Rust snapshot; no repeated parsing of full stage geometry or constructive graph metadata.
