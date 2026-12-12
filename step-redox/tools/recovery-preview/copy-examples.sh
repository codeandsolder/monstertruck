#!/usr/bin/env bash
# Copy only validated bundled fixture names; preserve the normalized manifest.
set -euo pipefail
tool=$(cd -- "$(dirname -- "$0")" && pwd -P)
fixtures=${1:?Fixture directory required}
output=${2:?Output directory required}
# Validate the complete manifest before copying any file. NUL-delimited names
# preserve spaces and avoid interpretation as flags.
jq -e 'type == "array" and all(.[]; .file | type == "string" and test("^[^/\u0000]+\\.step$"))' "$tool/examples.json" >/dev/null
manifest="$tool/../../validation/synthetic-smoke.json"
while IFS= read -r -d '' name; do
    digest=$(jq -er --arg name "$name" '
        [.fixtures[] | select(.filename == $name and .local_step == ("fixtures/" + $name)) | .sha256]
        | select(length == 1) | .[0] | select(test("^[a-f0-9]{64}$"))
    ' "$manifest")
    actual=$(sha256sum -- "$fixtures/$name")
    [[ "${actual%% *}" == "$digest" ]] || { echo "Unverified synthetic example: $name" >&2; exit 1; }
done < <(jq -j '.[] | .file, "\u0000"' "$tool/examples.json")
while IFS= read -r -d '' name; do
    cp -- "$fixtures/$name" "$output/$name"
done < <(jq -j '.[] | .file, "\u0000"' "$tool/examples.json")
jq -c . "$tool/examples.json" > "$output/index.json"
