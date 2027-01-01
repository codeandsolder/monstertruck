# Independent STEP validator using OCCT-WASM

The standalone Cargo workspace consumes the independent OCCT kernel directly
from [occt-wasm-truck](https://github.com/codeandsolder/occt-wasm-truck).
The fork contains and tests the embedded WASI kernel; consumers do not build
OCCT or apply source patches.

Until the first upstream-synchronized release passes its release-age gate,
the dependency is pinned to the validated fork revision. Subsequent releases
use stable SemVer tags and Renovate.

Build from the Monstertruck workspace root with the repository toolchain:

```sh
cargo build --manifest-path step-redox/tools/occt-wasm-validator/Cargo.toml --locked --release
```

Use the resulting `step-redox-occt-wasm-validator` executable:

```sh
step-redox-occt-wasm-validator analyze source.step
step-redox-occt-wasm-validator analyze-batch --mesh source1.step source2.step
step-redox-occt-wasm-validator compare-metrics reference.json candidate.json --thresholds thresholds.json
step-redox-occt-wasm-validator compare reference.step candidate.step --thresholds thresholds.json --out comparison
step-redox-occt-wasm-validator mesh-hash source.step
step-redox-occt-wasm-validator paired-volume reference.step candidate.step --absolute-tolerance 1e-10
```

The geometry report contains actual STEP transfer counts, repeated topology
occurrences, signed default BRepGProp mass properties, loose bounds and the
per-solid inventory. Batch analysis compiles the WASM module once and uses
isolated instances for each input.

Thresholds and case selection are described in
[the validation manifest documentation](../../validation/README.md).

When per-solid checks are enabled and both reports have the same inventory
size, `compare-metrics` adds a `solid_pairing` object with the deterministic
metric-pair indices and per-pair deltas. This is diagnostic only: it reuses
the gate's existing greedy pairing, does not change any threshold or result,
and is not proof of material identity.
The full comparison uses the same geometry tolerances and alignment modes
as the manifest. It produces eight reference, candidate and difference
views, a contact sheet, and per-view image metrics. The Rust software rasterizer
does not guarantee bit-identical Pillow pixels. Strict mesh hashing uses
double-precision world-space triangles and nearest-even quantization at
1e-9 mm. The digest report includes the original triangle count and SHA-256.
Enable the same measurement in analyze or analyze-batch with --mesh.
Exact digests are kernel-version-specific: native and WASM builds may produce
different coordinates at identical triangle counts. Compare these digests only
within the same kernel build and tessellation settings.
Paired volume integrates signed faces at two quadrature targets
and four common references.

For independent Boolean occupancy:

```sh
step-redox-occt-wasm-validator occupancy --operation difference \
  --left host.step --right cutter.step --result result.step \
  --point 0.1 0.2 0.3 --report occupancy.json
```

Use repeated `--point X Y Z`, a `--points-json` file, or `--box XMIN XMAX
YMIN YMAX ZMIN ZMAX --samples N --seed 42`. Operations are difference,
intersection, union and XOR. Boundary witnesses are inconclusive;
unknown classification is separately reported. Exit 1 means an actual
violation and exit 2 means insufficient conclusive evidence or unknown
classification. The report records all witness coordinates for exact replay.
The seeded sampler uses ChaCha12 rather than Python's Mersenne Twister.
Finite occupancy evidence is not a proof of complete geometric equivalence.

The release runner acquires SHA-256-verified fixtures, expands generator
arguments without a shell, reuses one compiled OCCT module for all cases,
and writes per-case and aggregate reports. See the validation README for
the complete invocation. Use `fetch-fixtures` for acquisition without
kernel initialization and repeat `--case NAME` to select a subset.

For explicitly bounded execution, see
`step-redox/tools/validate-occt-wasm.sh`.

For per-solid Boolean volume diagnostics, use:

```sh
step-redox-occt-wasm-validator boolean-residuals reference.step candidate.step \
  --absolute-tolerance 1e-9
```

This reports both directed cut volumes and the missing volume relative to
the common intersection for each matched solid occurrence. Matching uses
the same deterministic geometry metric correspondence as the release
validator, without truncating uneven inventories. The report identifies
both occurrence indices. Each operation reports either a measured nonnegative
solid volume (zero includes empty or lower-dimensional intersections) or an
explicit unavailable result. Invalid BReps and inverted solid volumes are rejected before integration.
The general OCCT Boolean API returns each operation's typed alert report;
warnings, alarms, and failures make the material measurement unavailable
even if its BRep is valid. Trace/info alerts do not invalidate it. Each
measurement retains its alert class, severity, and exact input topology
references, when available. Input 0 is the first operand of that operation
and input 1 the second (reversed for candidate-minus-reference). No new
geometry tolerances or automatic retries are introduced. The common and both cuts must conserve each
operand's volume within the requested absolute tolerance; inconsistent or
unavailable partitions cannot report a physical residual or pass. These are
diagnostics, not an exact boundary certificate or a proof of globally optimal
material correspondence. Exit status 0 denotes an accepted comparison, 1
a measured material difference, and 2 an unavailable or inconsistent
comparison (including unmatched solid inventories).

## Exact single-solid diagnostic comparison

Compare the same individual solid across independently exported STEP files,
including reconstructed solids with different face subdivisions:

```sh
step-redox-occt-wasm-validator solid-diagnostics source.step candidate.step
```

For a source containing repeated or overlapping solids, select the exact
Part 21 textual entity number (the `#123` label, **not** OCCT's model rank):

```sh
step-redox-occt-wasm-validator solid-diagnostics full-source.step recovered.step \
  --reference-entity-id 123
```

`--candidate-entity-id` selects a source entity in the other operand
independently. Without these options, each entire file must transfer to
exactly one solid. Entity selection uses OCCT's parsed STEP model, rejecting
missing, ambiguous, or nontransferable identifiers.

The JSON includes signed default BRep properties, topology, center/bounds,
native whole-solid adaptive Gauss–Kronrod volumes and relative error
estimates, the common and both directed Boolean cut measurements, and the
shared-reference paired absolute face-integral diagnostic. `geometry_equal` requires both
valid solids, consistent adaptive volumes, and a valid, volume-conserving
Boolean partition with both material cuts and the missing common volume
below the existing absolute/relative policy. The stricter paired-volume result
is reported **separately**, not used to override that decision. Face-count
equality is deliberately not required. Exit status 0 indicates equality,
1 a measured material mismatch, and 2 an inconclusive comparison. An
execution error fails separately with an error message.
The tolerances and adaptive integration targets retain the previous native
oracle's definitions; the new implementation uses the independently built
WASM kernel without native Python/OCP.

For diagnosing a nonzero paired-volume residual, add `--face-flux` to
`solid-diagnostics` or `paired-volume`. The optional detail is part of the
paired-volume report and reuses exactly its integration terms. This includes the ordered, oriented shell/face occurrences,
carrier types, bounds, UV bounds, surface areas, and signed integrals and
quadrature error estimates at the four shared reference points for both
quadrature tolerances. The report
also sums the signed contributions by carrier type using the same accurate
summation as paired volume. Carrier families can change under exact
reconstruction, so a family difference alone is not a geometric error or a
face correspondence. The optional report does not change acceptance policy.

For spherical faces, the optional geodesic diagnostic reports an independent
analytic signed area and volume flux for a convex single-wire polygon with
minor great-circle edges. Native circles are checked analytically; finite
nonperiodic rational B-spline trims are refined into homogeneous Bézier spans,
then the full span's plane, squared radius and angular progression are checked
using Bernstein coefficients. The bounds are computed in floating point,
not interval arithmetic. Unsupported or ambiguous patches include an explicit
reason. This result is diagnostic only and does not replace the quadrature
volume or change the acceptance gate.

When at least one spherical face can be independently evaluated, the report
also includes `analytic_substitution`: the mixed analytic and quadrature
volume at each reference, its direct signed-term difference, quadrature
drift, reference spread and substituted/unsupported face counts. The
original quadrature report and exit status remain unchanged.

The spatial spherical boundary diagnostic additionally integrates the actual
3-D trim rather than the imported UV pcurve. Native circle trims are
represented as exact rational quadratic spans; finite clamped rational
B-splines retain their homogeneous Bézier spans. Full-domain Bernstein
squared-radius bounds, directed wire closure by native vertex identity, and
two independent certified nonsingular gauges are required. Tiny gaps between
trim endpoints and successive spans are closed by explicit radially projected
short chords; their total normalized length is reported separately. Solid angle is recovered modulo the full
sphere using the actual face orientation, and vector area follows from
Stokes' boundary integral. Two quadrature tolerances, their estimated errors
and gauge disagreement are reported separately. Multiple wires, small-circle
trims and complementary spherical regions are supported; ambiguous empty/full
regions and unsupported curves remain explicit rejections. The
`spatial_substitution` diagnostic combines these fluxes with the original
quadrature for other faces, without changing the raw gate or its exit status.
Its separate `observed_within_tolerance` diagnostic requires every spherical
face to be covered and the measured paired difference, coarse/fine drift,
and shared-reference spread (plus the summed estimated spatial quadrature
error) to fit the requested absolute tolerance. This is not a rigorous
interval enclosure or an alternative process exit criterion.

## Spatial elementary-carrier volume diagnostic

For solids bounded by planes, circular cylinders and supported spherical
patches, use independent directed spatial-wire integration:

```sh
step-redox-occt-wasm-validator spatial-volume source.step candidate.step \
  --absolute-tolerance 1e-10 --boundary-tolerance-mm 2e-9
```

This path reads actual OCCT finite 3-D curve trims and topological vertex
occurrences. Positive-weight rational curves are decomposed into Bézier
spans. Lines, circles and ellipses use exact finite representations.
Planar flux follows from the oriented vector area of the wire; cylindrical
flux uses Green's theorem on the periodic angular/axial chart, without
imported pcurves. Spherical faces use the spatial two-gauge method.

The report includes per-face carrier incidence bounds and explicit endpoint
closure corrections, both quadrature resolutions, paired signed-term
differences at four common references and reference invariance. Unsupported
faces are reported with reasons; an incomplete inventory never yields a
whole-solid measurement. Finite-f64 Bernstein bounds and embedded
quadrature estimates are not interval arithmetic or a bound on the total
geometric volume error. Measurement consistency is separate from the
unchanged paired-volume acceptance gate; the command exit status indicates
execution success, not geometric equivalence.

For elementary plane/cylinder-only bodies, the report also provides a
`closed_boundary_measurement`. Native coedges are connected to their actual
topological vertices; each carrier projection is connected back to the shared
3-D spatial boundary by an explicitly integrated ruled ribbon. This removes
artificial gaps caused by independently projecting a slightly off-carrier
edge onto two incident faces. The separate projected measurement and each
face's incidence/closure residual remain available. This is one documented
closed-boundary interpretation of inexact STEP geometry, not a claim that
the original carriers and trims were mathematically exact.

### Optional long-lived analysis stream

`analyze-stream` is an opt-in JSON-lines transport for sparse analyses in one
scheduling lane. It compiles the embedded OCCT module once; each request gets
a fresh wasmtime Store, instance, and OCCT kernel, just like `analyze-batch`.
Neither geometry nor previous reports are cached.

After the bounded supervisor starts the process, its first line has
`ready:"occt-analyze-stream.v2"`, `engine_us`, `compile_us`, and
`max_requests:128`. Send one request at a time; each newline-terminated
JSON object must contain `id` (0, 1, and so forth), absolute `input` path,
`input_bytes`, lower-case hex `input_sha256`, and boolean `mesh`. The
worker verifies the very bytes imported into OCCT against that digest and
length. Success returns the matching identity, elapsed time, `ok:true`,
and the unchanged structured analysis `report`. Failure returns
`ok:false` with an error and no report, then retires the worker; the next
request needs a new worker. A malformed, oversized (>16 KiB), out-of-order,
or unterminated frame ends the transport, as does EOF or 128 requests.

The transport is intended for a process supervisor, not a network service.
The dependency-free `stream-client.cjs` helper is one example for a Node
harness. It checks the exact worker ELF and verifies the expected compressed
WASM bytes occur in that ELF, validates request and response identity, allows
only one outstanding request, applies a hard startup and per-request deadline,
sampled RSS and response-size limits, retires failed workers, and respects a
caller-provided cancellation callback. A campaign can seal startup evidence
using its callback, and call the idle-trimming helper before beginning a
concurrent native phase to bound aggregate memory. Run `node stream-client-test.cjs` for
fast negative controls. The supervisor must retain exact artifact/lock/kernel,
settings, source-byte and per-case receipt identities; it must never accept
missing/invalid/failed analyses as positive reports or silently reclassify
old ELF receipts under the stream ELF. The original CLI behavior, tolerances,
and comparison methods are unchanged.
