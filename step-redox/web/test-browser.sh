#!/usr/bin/env bash
# Compile through the configured sccache and execute the generated Rust tests
# with the host's ChromeDriver, even when the compiler runs in a container.
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$root"
base="${1:-$root/target}"
mkdir -p "$base"
scratch="$(mktemp -d "$(realpath "$base")/browser-tests.XXXXXX")"
trap 'rm -rf -- "$scratch"' EXIT
version_from_lock() {
    sed -n '/^name = "wasm-bindgen"$/ {n;s/version = "\(.*\)"/\1/p;}' "$1"
}
version="$(version_from_lock Cargo.lock)"
[[ "$version" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]
[[ "$(version_from_lock step-redox/web/step-redox-wasm/Cargo.lock)" == "$version" ]]
runner="${2:-wasm-bindgen-test-runner}"
if ! command -v "$runner" >/dev/null; then
    # Match the checked-in crate version and verify the release's published
    # checksum without depending on the rate-limited GitHub API.
    archive="wasm-bindgen-$version-x86_64-unknown-linux-musl.tar.gz"
    release="https://github.com/wasm-bindgen/wasm-bindgen/releases/download/$version"
    checksum="$(curl -fsSL "$release/$archive.sha256sum")"
    read -r digest _ <<< "$checksum"
    [[ "$digest" =~ ^[0-9a-f]{64}$ ]]
    curl -fsSL "$release/$archive" -o "$scratch/$archive"
    (cd "$scratch"; printf '%s  %s\n' "$digest" "$archive" | sha256sum --check; tar -xzf "$archive")
    runner="$scratch/wasm-bindgen-$version-x86_64-unknown-linux-musl/wasm-bindgen-test-runner"
fi
command -v chromedriver >/dev/null
# A runner is invoked by Cargo while the leased compiler intermediates are
# still alive. Copy only the test executable out of that lease.
copy_runner="$(jq -cn --arg dir "$scratch" '["/bin/cp", "--target-directory=" + $dir]')"
cargo test --locked --manifest-path step-redox/web/step-redox-wasm/Cargo.toml \
    --target wasm32-unknown-unknown --lib \
    --config "target.wasm32-unknown-unknown.runner=$copy_runner"
"$runner" "$scratch"/step_redox_wasm-*.wasm
cargo test --locked -p monstertruck-wasm --test geometry \
    --target wasm32-unknown-unknown \
    --config "target.wasm32-unknown-unknown.runner=$copy_runner"
"$runner" "$scratch"/geometry-*.wasm
