#!/usr/bin/env bash
# Run Rust end-to-end tests with the actual built site served by wasm-bindgen.
set -euo pipefail
tool="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(git -C "$tool" rev-parse --show-toplevel)"
site="$(realpath "${1:?Usage: test-site.sh /path/to/built-site}")"
[[ -f "$site/build.json" && -f "$site/index.html" && -f "$site/lod.html" ]]
cd "$root"
artifact="$(cargo test --locked --release --target wasm32-unknown-unknown \
    -p monstertruck-recovery-preview --test site_browser --no-run --message-format=json \
    | jq -r 'select(.reason=="compiler-artifact" and .target.name=="site_browser" and .executable!=null) | .executable')"
[[ -f "$artifact" ]]
cd "$site"
CHROMEDRIVER="$(command -v chromedriver)" WASM_BINDGEN_TEST_WEBDRIVER_JSON="$tool/webdriver-vulkan.json" \
    WASM_BINDGEN_TEST_TIMEOUT=300 wasm-bindgen-test-runner "$artifact"
