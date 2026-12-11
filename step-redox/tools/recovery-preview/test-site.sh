#!/usr/bin/env bash
# The generated wasm-bindgen runner serves the built site from its CWD.
set -euo pipefail
tool="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(git -C "$tool" rev-parse --show-toplevel)"
site="$(realpath "${1:?Usage: test-site.sh /path/to/built-site [test-target]}")"
target="${2:-legacy_site_browser}"
[[ -f "$site/build.json" && -f "$site/index.html" && -f "$site/lod.html" ]]
cd "$root"
artifact="$(cargo test --locked --release --target wasm32-unknown-unknown \
    -p monstertruck-recovery-preview --test "$target" --no-run --message-format=json \
    | jq -r --arg target "$target" 'select(.reason=="compiler-artifact" and .target.name==$target and .executable!=null) | .executable')"
[[ -f "$artifact" ]]
cd "$site"
if [[ "$target" == legacy_site_browser ]]; then
    [[ ! -e "$site/test-browser.mjs" ]]
    cp "$tool/test-browser.mjs" "$site/test-browser.mjs"
    trap 'rm -f -- "$site/test-browser.mjs"' EXIT
fi
CHROMEDRIVER="$(command -v chromedriver)" WASM_BINDGEN_TEST_WEBDRIVER_JSON="$tool/webdriver-vulkan.json" \
    WASM_BINDGEN_TEST_TIMEOUT=300 wasm-bindgen-test-runner "$artifact"
