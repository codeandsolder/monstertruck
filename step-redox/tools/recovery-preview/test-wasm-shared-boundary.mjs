import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const [site] = process.argv.slice(2);
if (!site) throw Error("Usage: node test-wasm-shared-boundary.mjs SITE");
const pkg = pathToFileURL(resolve(site, "pkg/recovery/monstertruck_recovery_preview.js"));
const { initSync, RecoveryDocument } = await import(pkg);
initSync({module: await readFile(new URL("monstertruck_recovery_preview_bg.wasm", pkg))});
const bytes = await readFile(new URL("../../validation/fixtures/native_split_ring_antenna.step", import.meta.url));
const document = new RecoveryDocument(bytes);
try {
    const source = document.tessellate(0, "4570", 0.01, 0);
    let sourceTriangles;
    try {
        const info = JSON.parse(source.info());
        assert.equal(info.status, "complete", JSON.stringify(info.notes));
        assert(info.triangles > 0, "Expected source geometry");
        sourceTriangles = info.triangles;
        console.log("Antenna source:", sourceTriangles, "triangles");
    } finally {
        source.free();
    }
    const mesh = document.recover_mesh(0.01);
    try {
        const info = JSON.parse(mesh.info());
        const refusals = new Map();
        for (const group of info.groups) {
            if (group.diagnostic) refusals.set(group.diagnostic, (refusals.get(group.diagnostic) ?? 0) + 1);
        }
        console.log("Antenna mesh:", JSON.stringify({
            status: info.status, triangles: info.triangles,
            input_polygons: info.input_polygons, covered_polygons: info.covered_polygons,
            notes: [...new Set(info.notes)],
            region_refusals: [...refusals].sort((a,b) => b[1] - a[1]).slice(0, 10)
        }));
        assert.equal(info.input_polygons, sourceTriangles, "Complete source shell must reach mesh recovery");
        assert(info.triangles > 0, "Mesh recognition emitted no geometry");
        assert(info.covered_polygons > 0 && info.covered_polygons <= sourceTriangles, "Invalid input polygon coverage");
        assert(info.groups.some(group => group.polygons > 0 && group.sources.length > 0), "No recovered regions retain source provenance");
    } finally {
        mesh.free();
    }
} finally {
    document.free();
}
