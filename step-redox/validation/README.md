# STEP validation harness

This directory is the regression suite for step-redox.

Routine tests and public examples should use independently authored
synthetic geometry. The synthetic smoke manifest resolves small local STEP
specimens with exact SHA-256 verification; no network or supplier archive is
needed. The external corpus manifest retains checksum-pinned manufacturer
download locations for explicit comparative qualification. All bundled
manufacturer archives have been retired. Some legacy extracted STEP
regressions remain until their behavioral replacements are qualified.
Do not add new supplier CAD or source-derived subsets.

Each case runs step-redox or the semantic count-generator CLI and validates
the result with several independent signals. The same manifest therefore covers
ordinary optimizer roundtrips and cross-model generation. The synthetic
manifest includes independently authored six-, seven-, and eight-site fused
rails with square through-holes, plus six- and eight-site housings with two
mapped pin rows. Count changes are compared with independently authored
targets in both directions; the supplier corpus is optional.

- OCCT import and BRepCheck validity
- solid, shell, face, edge, and vertex counts
- bounding-box center and extents
- compound-level volume, surface area, total edge length
- per-solid topology, position, extents, volume, and area
- summed per-solid material volume/area for multi-solid assemblies
- center of mass and inertia tensor
- deterministic software renders from +X, -X, +Y, -Y, +Z, -Z, and two isometric views
- render mean absolute error, changed-pixel fraction, and silhouette XOR

For mapped multi-solid assemblies, OpenCascade's one-shot compound volume can differ by several ppm even when every imported solid matches independently to numerical noise. The harness therefore keeps the compound integral visible but uses the summed per-solid volume as the stricter occupied-material invariant.

The independent embedded OCCT-WASM kernel performs tessellation. A Rust
software rasterizer generates the reference, candidate and difference images
without GPU or display-server dependencies. See the
[validator documentation](../tools/occt-wasm-validator/README.md).

Thresholds are explicit per test case in fixtures.json. Exact topology can be
required independently from geometric tolerances. A case comparing two
independent vendor models may use bbox-center alignment to permit a known rigid
translation without permitting scaling or shape changes.

Local invocation from the workspace root:

    cargo build --release -p step-redox --features cad-kernel-monstertruck \
      --bin step-redox --bin step-count-resize --bin step-chain-resize --bin step-validate-semantics
    cargo build --release --locked \
      --manifest-path step-redox/tools/occt-wasm-validator/Cargo.toml
    step-redox/tools/occt-wasm-validator/target/release/step-redox-occt-wasm-validator run \
      --manifest step-redox/validation/synthetic-smoke.json \
      --cache step-redox/.cache/step-redox-validation \
      --out step-redox/validation/out \
      --step-redox target/release/step-redox \
      --step-count-resize target/release/step-count-resize \
      --step-chain-resize target/release/step-chain-resize

The executable paths are explicit: use your actual exported artifact paths
when building with a managed Cargo wrapper. The runner skips disabled
manifest cases; repeat `--case NAME` for a targeted subset. The normal CI
validator smoke explicitly selects `box` and `nested_boss` with `/bin/cp`;
the full synthetic manifest also needs the two real resize executables.
For optional downloaded corpus qualification, select `fixtures.json`
instead.

After fixture acquisition, run the independent semantic probe:

    target/release/step-validate-semantics \
      --manifest step-redox/validation/fixtures.json \
      --cache step-redox/.cache/step-redox-validation \
      --out step-redox/validation/out/semantic-probes \
      --step-redox target/release/step-redox

It checks the cached fixture hashes independently before testing periodic-chain
topology, CAD proof provenance, instance patterns, and formed-sheet metadata.

The release workflow retains the aggregate report.json, summary.md, per-case
reports as an artifact. Source-derived models and renders stay local.

Fixture policy:

1. Author the smallest meaningful solid, surface, curve or topology that
   exercises the behavior. Use independently chosen dimensions, not
   reconstructed supplier-part geometry.
2. Keep the generation recipe in source control. For integration-level STEP
   specimens, prefer the independent OCCT generator in
   `generate-synthetic-fixtures.tcl`.
3. Test numerical invariants directly with deliberate perturbations and
   negative controls. Test complete constructive recovery on synthetic
   solids, without repeating a full recovery for each local assertion.
4. Never commit or publish downloaded manufacturer CAD, derived subsets,
   healed vendor snapshots, or their archives. Public preview examples
   must be synthetic or have explicitly documented redistribution rights.
5. Pin local STEP specimens and externally acquired corpus inputs by SHA-256.
   External corpus comparisons are for locally acquired validation; do
   not attach candidate STEP exports or vendor-derived assets to reports.

Regenerate the authored fixtures in an empty scratch directory using OCCT DRAW 7.9:

    DRAWEXE -b -f /path/to/step-redox/validation/generate-synthetic-fixtures.tcl

Compare the generated files against the checked-in specimens. The recipe uses
independent OCCT modeling, normalizes volatile STEP header metadata, and
explicitly refines the rational prism side curve without changing its locus.
The planar periodic fixtures remove optional parametric chart curves and
identify their authored outer wires; the coupled housing uses explicit
identity-source mapped pin rows with real presentation assignments.
The lanced-tab specimen is authored as an explicit closed analytic shell by
`generate-lanced-tab.tcl`, retaining opposite-oriented contact boundaries
that an ordinary Boolean union would erase. No manufacturer geometry is used.


## Analytic screw-stock fixture

The closed screw tool is authored independently in DRAW by
`generate-synthetic-fixtures.tcl`. The finite grooved-stock specimen uses
explicit independent meridian dimensions and exact rational screw motion:
five turns, 1 mm pitch, a trapezoidal groove with 3.5 mm mouth radius and
2.8 mm root radius, and two 0.8 mm end chamfers on a 4 mm high stock.
Regenerate the latter with the native analytic stock partition generator:

    cargo run --locked -p step-redox --features cad-kernel-monstertruck \
      --example author-screw-stock -- /path/to/empty/output-directory

The generator requires a closed geometrically consistent solid, recognized
screw strips, complete local trim certification, and verified whole-source
constructive recovery. OCCT independently checks the exported STEP shell.
The Rust regression suite exercises stock restoration, exact trim coverage,
both Boolean partitions, chart reversal, changed groove depth, disjoint and
interfering bores, complete IR replay, and preview provenance.

## Constructive recovery coverage survey

From the unified Monstertruck workspace root, run a batch of STEP documents in
one kernel-backed process:

    cargo +stable run -p step-redox --bin step-recovery-survey \
      --features cad-kernel-monstertruck -- \
      --output /tmp/step-recovery-survey.json \
      step-redox/validation/fixtures/synthetic_beveled_bar.step \
      step-redox/validation/fixtures/synthetic_rounded_channel.step \
      step-redox/validation/fixtures/synthetic_radial_slot.step

Without `--output`, the command writes JSON to stdout. Each input produces a
record (even if reading/parsing fails) with a SHA-256 for successfully read
bytes, elapsed time, body-level constructive/semantic/unrecovered counts,
recovered operation families, and original source IDs for unrecovered solids.
Aggregate counters distinguish fully and partly constructive documents from
semantic-only, wholly unrecovered, empty, and failed inputs.

This survey measures **automatic constructive IR selection**, not an independent
source-exact equality oracle. A recovered radial-slot body can be editable
while its exported B-rep differs from the original manufacturer geometry.
Track independent oriented analytic-boundary proofs, OCCT differential checks,
and explicit source-healing experiments separately. The checked-in `native_*`
fixtures contain a mixture of real-source captures and generated regressions;
never interpret their success rate as an unbiased JLC/catalog success rate.
For real manufacturer surveys, preserve input provenance and compare the
reported SHA-256 to the pinned hashes in `validation/fixtures.json`.

When `--output` is provided, a sibling `*.cases.jsonl` checkpoint journal is
also written. Each complete case is synchronized to disk before the next source is
attempted. Fresh runs refuse to overwrite either an existing report or an
existing journal. To resume an interrupted run, repeat the same command with
`--resume`. The checkpoint header binds the ordered absolute input paths and
the SHA-256 of the executable to the run; completed source files are rehashed
before their checkpoint results are reused. Changed source bytes or an
updated executable require a new output path. Only a torn, unterminated final
journal record is discarded; complete corrupt records fail closed. A file lock
prevents concurrent writers to the same journal. The aggregate report is
published atomically without replacing an existing file after every input has
a completed result. The journal format is identified by the v2 schema header.

## Source spline-to-carrier incidence audit

For source documents that fail independent boundary qualification, inspect the
actual authored spline edges against their own literal plane, cylinder and
cone carriers:

    cargo run --release -p step-redox --features cad-kernel-monstertruck \
      --bin step-spline-edge-audit -- input.step SOLID_ID --tolerance-mm 1e-5

The report resolves the solid's authored length unit, includes its declared
representation uncertainty when available, and brackets the maximum
whole-edge distance using positive-weight Bernstein control bounds. Complete
open edge coverage requires clamped continuous knots and unique endpoint
visits; a valid curved edge need not have a globally monotone chord projection.
Unsupported trim domains and unexamined face/curve families remain explicit.
The caller's tolerance classifies the reported bounds only: it does not
change the constructive recovery gate, source geometry or source uncertainty.

For explicit source-distinct repairs of a proven defective crossing-cylinder
spline, preserve the original carrier surfaces and edge/coedge/vertex
identities and construct a bounded finite 3D leader for the analytic branch:

    cargo run --release -p step-redox --features cad-kernel-monstertruck \
      --bin step-heal-source-edges -- original.step repaired.step \
      --endpoint-tolerance-mm 1e-8 --target-gap-mm 1e-9 \
      --max-source-displacement-mm 0.0004 \
      cylinders --repair 0:171:1049 --repair 0:171:1063 \
      --leader-tolerance-mm 2e-10 --max-leader-segments 8192

The command refuses existing destinations. The manifest records the full
source-to-analytic separation bracket, Hermite approximation and serialized
control-hull bounds, and all original and new entity identities. The new
document is independently checked as a new source; it is not admitted as
equivalent to the original defective source. The same CLI's `hyperbolas`
subcommand accepts the five-field DATA_SECTION:SOLID:EDGE:PLANE_FACE:CONE_FACE
repair specification and the same common error budgets. All subcommands
require `--max-source-displacement-mm` before the subcommand. This is the
whole-locus symmetric repair budget, including serialized leader error for
cylinders; the manifest records the budget and separation bounds. It is not
a tessellation tolerance or an increase of STEP uncertainty.


Regular intersections between an authored spline extrusion and a circular
cylinder use a separate finite rational leader, without changing either
carrier or the generating profile. For example, the first two discrepant
edges of the independently authored sixteen-edge coupon are selected below.
Repairs of these two alone do not repair the rest of the shell:

    cargo run --release -p step-redox --features cad-kernel-monstertruck \
      --bin step-heal-source-edges -- step-redox/validation/fixtures/synthetic_extrusion_cylinder_disagreement.step repaired.step \
      --endpoint-tolerance-mm 1e-7 --target-gap-mm 5e-6 \
      --max-source-displacement-mm 0.0005 \
      extrusion-cylinders --repair 0:15:4156:4168:4197 \
      --repair 0:15:4178:4190:4197 \
      --leader-tolerance-mm 1e-8 --max-leader-segments 8192

The five fields identify DATA section, solid, edge, extrusion face and
cylinder face. The proof requires a regular injective projected profile,
unique directed endpoint coverage and a separated quadratic intersection
branch. Outward-rounded interval bounds cover the whole leader, including
control conversion and serialization, and certify symmetric source-to-leader
locus displacement independently of parameterization. The original source
uncertainty is preserved even if larger than the requested repair budget:
a source-distinct representation is not a declaration that the exporter
violated its own tolerance. Independently qualify the resulting document's
mesh and boundary; edge repair alone does not establish solid closure.

The pristine `synthetic_extrusion_cylinder_control.step` has 18 faces.
Its independently calculated area is 79.033141714 mm² and its volume is
45.783933929 mm³. Its disagreement counterpart changes no carrier, only the
edge/vertex positions: the 32.6 pm endpoint mismatch deliberately separates
10 pm refusal from 100 pm acceptance; the midpoint departures from the
cylinder are 175–196 nm across the four authored parameter spans. The two
models are generated from the same rational equations, not fitted to a repair.

### Explicit generated-corpus headers

For repeat verification of generated single-body candidates, opt in to:

```sh
step-cad-rebuild --corpus-deterministic-header INPUT.step FRESH_OUTPUT.step
```

This changes only the generated `FILE_NAME` timestamp to the fixed synthetic
value `1970-01-01 00:00:00`. The output path must be new; ordinary generation
without this flag retains its current UTC timestamp and existing behavior.
A successful opt-in invocation emits a JSON export receipt with the actual
UTC header-generation time and exact input/output SHA-256 digests and sizes.
The placeholder is not the actual generation time.

The corpus runner must bind this mode and receipt to the exact generator
executable and normal kernel/settings identity, then verify the byte digests.
Reuse remains based on the complete unmodified candidate file and the exact
validator identity. Do not normalize headers for comparison/cache admission,
rewrite original inputs or frozen outputs, or reinterpret previous receipts
under the deterministic-header contract.
