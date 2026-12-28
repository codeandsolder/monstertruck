#!/usr/bin/env bash
# Build the static browser application against two explicit source checkouts.
set -euo pipefail
tool="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
monstertruck="$(git -C "$tool" rev-parse --show-toplevel)"
yarugc="$(realpath "${1:?Usage: build-site.sh /path/to/yarugc [output-directory] [wasm-bindgen-cli]}")"
out="$(realpath -m "${2:-$monstertruck/target/recovery-preview-site}")"
# Never overlay stale JS/WASM or examples from a previous build.
if [[ -e "$out" ]]; then
    if [[ ! -d "$out" || -n "$(find "$out" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
        echo "Output must be absent or empty: $out" >&2
        exit 1
    fi
fi
source_revision() {
    local repository="$1"
    if ! git -C "$repository" diff --quiet HEAD --; then
        echo "Commit tracked source changes before building: $repository" >&2
        return 1
    fi
    git -C "$repository" rev-parse HEAD
}
monstertruck_revision="$(source_revision "$monstertruck")"
yarugc_revision="$(source_revision "$yarugc")"
bindgen_version="$(sed -n '/^name = "wasm-bindgen"$/ {n;s/version = "\(.*\)"/\1/p;}' "$monstertruck/Cargo.lock")"
yarugc_bindgen="$(sed -n '/^name = "wasm-bindgen"$/ {n;s/version = "\(.*\)"/\1/p;}' "$yarugc/Cargo.lock")"
bindgen="${3:-wasm-bindgen}"
if ! command -v "$bindgen" >/dev/null || [[ "$("$bindgen" --version)" != "wasm-bindgen $bindgen_version" ]]; then
    echo "Install wasm-bindgen-cli $bindgen_version, or add its executable to PATH" >&2
    exit 1
fi
renderer_cli="${YARUGC_WASM_BINDGEN:-$bindgen}"
if ! command -v "$renderer_cli" >/dev/null || [[ "$("$renderer_cli" --version)" != "wasm-bindgen $yarugc_bindgen" ]]; then
    echo "Set YARUGC_WASM_BINDGEN to a wasm-bindgen-cli $yarugc_bindgen executable" >&2
    exit 1
fi
# Optimized deliverables; both compilers still use the host's normal sccache policy.
(
    cd "$monstertruck"
    cargo build --locked -p monstertruck-recovery-preview -p monstertruck-lod-preview -p monstertruck-inspection-model --lib --release --target wasm32-unknown-unknown
)
(
    cd "$yarugc"
    cargo build --locked -p yarugc-inspection-web --lib --release --target wasm32-unknown-unknown
)
[[ "$(source_revision "$monstertruck")" == "$monstertruck_revision" && "$(source_revision "$yarugc")" == "$yarugc_revision" ]] || {
    echo "Source revisions changed during build" >&2
    exit 1
}
# Stage a complete static site so failed builds cannot replace an existing site.
mkdir -p "$(dirname "$out")"
staging="$(mktemp -d "$(dirname "$out")/.recovery-preview.XXXXXX")"
trap 'rm -rf -- "$staging"' EXIT
cp "$tool/web/"{index.html,style.css,app.js,sketch.js,worker.js,virtual-list.js,viewport.js,lod.html,lod.css,lod.js,lod-worker.js,file-drop.js,lod-policy.js,lod-budget.js} "$staging/"
mkdir -p "$staging/examples" "$staging/pkg/recovery" "$staging/pkg/viewport" "$staging/pkg/lod" "$staging/pkg/model"
bash "$tool/copy-examples.sh" "$monstertruck/step-redox/validation/fixtures" "$staging/examples"
"$bindgen" --target web --no-typescript --out-dir "$staging/pkg/recovery" "$monstertruck/target/wasm32-unknown-unknown/release/monstertruck_recovery_preview.wasm"
"$bindgen" --target web --no-typescript --out-dir "$staging/pkg/model" "$monstertruck/target/wasm32-unknown-unknown/release/monstertruck_inspection_model.wasm"
"$bindgen" --target web --no-typescript --out-dir "$staging/pkg/lod" "$monstertruck/target/wasm32-unknown-unknown/release/monstertruck_lod_preview.wasm"
"$renderer_cli" --target web --no-typescript --out-dir "$staging/pkg/viewport" "$yarugc/target/wasm32-unknown-unknown/release/yarugc_inspection_web.wasm"
printf '{"monstertruck":"%s","yarugc":"%s"}\n' "$monstertruck_revision" "$yarugc_revision" > "$staging/build.json"
cp "$monstertruck/LICENSE" "$staging/LICENSE-Monstertruck"
cp "$yarugc/LICENSE" "$staging/LICENSE-Yarugc"
if [[ -d "$out" ]]; then rmdir "$out"; fi
mv -T -- "$staging" "$out"
printf 'Static site: %s\n' "$out"
