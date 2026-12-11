# Unscrew your STEP

A static browser application. STEP parsing, recovery, compact/compat output
and semantic editing run in the same Rust engine as the CLI. The browser
host retains typed reports and the exact editable file together, instead of
parsing its own JSON display. No user file is sent to a server.

When step-redox proves that a periodic body and instance rows share a single
count parameter, the UI exposes one atomic count control; coupled rows are
read-only in the standalone pattern panel. The compact browser profile
retains instances but omits translated spline-curve factoring so the
displayed periodic-body proof refers to the same editable graph.

Build with [Trunk](https://trunkrs.dev/) 0.21.14 and the repository's Rust toolchain
(with the wasm32-unknown-unknown target installed):

```sh
trunk build --release
```

Trunk generates the wasm-bindgen loader and initialization, and copies
the stylesheet into `dist/`. Serve that directory over HTTP (or run
`trunk serve` for local development). No handwritten JavaScript or
application backend is required. Keep Cargo's configured sccache enabled.

Run the shared native document tests from the sibling WASM crate:

```sh
cargo test --locked --manifest-path ../step-redox-wasm/Cargo.toml
```

Run the shared Chromium regression suite from the repository root (requires ChromeDriver):

```sh
bash step-redox/web/test-browser.sh
```
