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
# Each Cargo workspace can legitimately pin a different wasm-bindgen.
# Cargo builds each test with its own lock; the runner must match that ABI.
select_runner() {
    local lock="$1" preferred="$2" version archive release checksum digest downloaded
    version="$(version_from_lock "$lock")"
    if [[ ! "$version" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
        printf 'Missing or ambiguous wasm-bindgen version in %s\n' "$lock" >&2
        return 1
    fi
    if command -v "$preferred" >/dev/null && [[ "$("$preferred" --version)" == "wasm-bindgen-test-runner $version" ]]; then
        runner="$preferred"
        printf 'Browser test runner: %s → %s (installed)\n' "$lock" "$version"
        return
    fi
    downloaded="$scratch/wasm-bindgen-$version-x86_64-unknown-linux-musl"
    if [[ ! -x "$downloaded/wasm-bindgen-test-runner" ]]; then
        archive="wasm-bindgen-$version-x86_64-unknown-linux-musl.tar.gz"
        release="https://github.com/wasm-bindgen/wasm-bindgen/releases/download/$version"
        checksum="$(curl -fsSL "$release/$archive.sha256sum")"
        read -r digest _ <<< "$checksum"
        if [[ ! "$digest" =~ ^[0-9a-f]{64}$ ]]; then
            printf 'Invalid published checksum for %s\n' "$archive" >&2
            return 1
        fi
        curl -fsSL "$release/$archive" -o "$scratch/$archive"
        (cd "$scratch"; printf '%s  %s\n' "$digest" "$archive" | sha256sum --check; tar -xzf "$archive")
    fi
    runner="$downloaded/wasm-bindgen-test-runner"
    if [[ "$("$runner" --version)" != "wasm-bindgen-test-runner $version" ]]; then
        printf 'Unexpected test runner version for %s (expected %s)\n' "$lock" "$version" >&2
        return 1
    fi
    printf 'Browser test runner: %s → %s (verified release)\n' "$lock" "$version"
}
command -v chromedriver >/dev/null || { echo "ChromeDriver is required for browser tests" >&2; exit 1; }
# A runner is invoked by Cargo while the leased compiler intermediates are
# still alive. Copy only the test executable out of that lease.
copy_runner="$(jq -cn --arg dir "$scratch" '["/bin/cp", "--target-directory=" + $dir]')"
select_runner step-redox/web/step-redox-wasm/Cargo.lock "${2:-wasm-bindgen-test-runner}"
cargo test --locked --manifest-path step-redox/web/step-redox-wasm/Cargo.toml \
    --target wasm32-unknown-unknown --lib \
    --config "target.wasm32-unknown-unknown.runner=$copy_runner"
"$runner" "$scratch"/step_redox_wasm-*.wasm
select_runner Cargo.lock "${3:-${2:-wasm-bindgen-test-runner}}"
cargo test --locked -p monstertruck-wasm --test geometry \
    --target wasm32-unknown-unknown \
    --config "target.wasm32-unknown-unknown.runner=$copy_runner"
"$runner" "$scratch"/geometry-*.wasm
