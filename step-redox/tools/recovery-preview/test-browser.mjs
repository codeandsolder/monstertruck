import { pathToFileURL } from "node:url";
import { resolve } from "node:path";

const [yarugc, directory, chromium = "chromium"] = process.argv.slice(2);
if (!yarugc || !directory) throw Error("Usage: node test-browser.mjs YARUGC SITE [CHROMIUM]");
const { runBrowserTest } = await import(pathToFileURL(resolve(yarugc, ".github/scripts/browser-test.mjs")));

await runBrowserTest({directory, chromium, webgpu: true, script: `
    const check = (condition, message) => { if (!condition) throw Error(message); };
    const iframe = document.createElement("iframe");
    iframe.style.cssText = "width:1440px;height:950px;border:0";
    const loaded = new Promise(resolve => iframe.addEventListener("load", resolve, {once:true}));
    iframe.src = "/index.html";
    document.body.append(iframe);
    await loaded;
    const d = iframe.contentDocument, w = iframe.contentWindow;
    const errors = [];
    w.console.error = (...args) => errors.push(args.map(String).join(" "));
    const $ = id => d.getElementById(id);
    const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));
    async function until(fn, description) {
        const deadline = performance.now() + 90000;
        while (!fn()) {
            if (performance.now() > deadline) throw Error(description + ": " + $("activity").textContent);
            await sleep(50);
        }
    }
    await until(() => $("activity").textContent.startsWith("WebGPU ready") ||
        !$("viewportError").hidden, "GPU initialization");
    check($("viewportError").hidden, $("viewportError").textContent);
    await sleep(500);
    check($("viewportError").hidden, "Initial render: "+$("viewportError").textContent);
    $("deviation").click();
    await until(() => !$("sample").disabled, "Example manifest");
    check($("sample").options.length >= 5, "Missing curated examples");
    $("sample").value = "native_body_corpus_box.step";
    $("sample").dispatchEvent(new w.Event("change"));
    await until(() => $("activity").textContent.startsWith("Comparison finished") ||
        $("activity").textContent.startsWith("Error:"), "Recovery");
    check($("activity").textContent.startsWith("Comparison finished"), $("activity").textContent);
    for (let i=0;i<3;i++) {
        const status = $("status"+i).dataset.state;
        check(status === "complete", "Stage "+i+": "+status+" "+errors.join(" | ")+" "+$("viewportError").textContent+" "+$("regions").textContent+" "+$("constructive").textContent);
        const metrics = $("stats").children[i].querySelectorAll(".metric strong");
        check(Number(metrics[0].textContent.replaceAll(",", "")) > 0, "No triangles in stage "+i);
    }
    for (const panel of [1,2]) {
        const metric = $("stats").children[panel].querySelector('[data-metric="Sampled max"] strong');
        check(metric.textContent.includes("mm") && parseFloat(metric.textContent) < 1e-8, "Unexpected box deviation: "+metric.textContent);
    }
    check($("constructive").querySelector("button"), "No constructive nodes");
    $("constructive").querySelector("button").click();
    const isolate = [...$("selection").querySelectorAll("button")].find(b => b.textContent === "Isolate this node");
    check(isolate && !isolate.disabled, "Missing node isolation control");
    isolate.click();
    await until(() => $("activity").textContent.startsWith("Intermediate replay") && !$("nativeReset").disabled, "Node replay");
    check($("nativeMode").textContent.includes("Intermediate"), "Intermediate mode not labelled");
    check($("stats").children[1].textContent.includes("Not applicable"), "Intermediate claimed final proof");
    $("nativeReset").click();
    await until(() => $("activity").textContent.startsWith("Full recovered solid restored"), "Restore");
    check($("nativeReset").hidden, "Restore did not reset isolation");
    const region = $("regions").querySelector("button");
    check(region, "No recovered regions");
    region.click();
    check(parseInt($("selectionCount").textContent, 10) >= 2, "Mesh-to-source correspondence failed");
    check($("selection").querySelector(".ref"), "Missing authored reference");
    check($("selection").querySelector(".parameters"), "Missing primitive parameters");
    $("search").value = "ADVANCED_FACE";
    $("search").dispatchEvent(new w.Event("input"));
    const face = $("tree").querySelector(".tree-row");
    check(face, "Missing source face");
    face.click();
    check(parseInt($("selectionCount").textContent,10) >= 2, "Source-to-mesh correspondence failed");
    await until(() => $("selection").querySelector(".source-record"), "Authored entity record");
    check($("selection").querySelector(".source-record").textContent.includes("ADVANCED_FACE("), "Wrong canonical record");
    $("wire").click();
    check($("wire").getAttribute("aria-pressed") === "true", "Wireframe control failed");
    $("viewTabs").querySelector('[data-view="1"]').click();
    check($("paneHeads").children[0].hidden && !$("paneHeads").children[1].hidden, "Single view failed");
    $("fit").click();
    $("clear").click();
    check($("selectionCount").textContent === "No selection", "Clear failed");
    await sleep(1000);
    check($("viewportError").hidden, $("viewportError").textContent);
`});
console.log("Recovery Lab: Chromium/WebGPU worker, three geometry stages, provenance selection and view controls passed");
