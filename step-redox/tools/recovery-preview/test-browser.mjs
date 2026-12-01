import { pathToFileURL } from "node:url";
import { resolve } from "node:path";

const [yarugc, directory, chromium = "chromium"] = process.argv.slice(2);
if (!yarugc || !directory) throw Error("Usage: node test-browser.mjs YARUGC SITE [CHROMIUM]");
const { runBrowserTest } = await import(pathToFileURL(resolve(yarugc, ".github/scripts/browser-test.mjs")));

await runBrowserTest({directory, chromium, webgpu: true, timeoutMs: 200000, script: `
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
    const nativeGroups=$("constructive").querySelectorAll("[data-group-id]");
    check(nativeGroups.length===6,"Box should have six certified native carrier groups");
    nativeGroups[0].click();
    check($("selection").textContent.includes("Certified native carrier group"),"Native carrier group missing");
    check(parseInt($("selectionCount").textContent,10)===3,"Box native cross-selection must select exactly one face in each panel");
    check($("stats").children[1].querySelector('[data-metric="Matched faces"] strong').textContent==="6 / 6","Missing certified face coverage");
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
    // Export must reflect the completed run rather than subsequently edited inputs.
    let exported;
    const createObjectURL=w.URL.createObjectURL,click=w.HTMLAnchorElement.prototype.click;
    w.URL.createObjectURL=blob=>{exported=blob;return createObjectURL.call(w.URL,blob);};
    w.HTMLAnchorElement.prototype.click=function(){};
    $("tol").value="0.123";
    check(!$("exportReport").disabled,"Comparison report unavailable");
    $("exportReport").click();
    w.URL.createObjectURL=createObjectURL;
    w.HTMLAnchorElement.prototype.click=click;
    check(exported,"No report generated");
    const report=JSON.parse(await exported.text());
    check(report.settings.tessellation_mm===0.01,"Report used edited rather than executed settings");
    check(report.settings.deviation_samples_per_direction===2048,"Report lost measurement settings");
    check(report.stages.every(stage=>stage.info.status==="complete"),"Report lost recovery stages");
    check(report.stages[1].info.nodes.length>0&&report.stages[2].info.surface_deviation,"Report lost recovery evidence");
    $("tol").value="0.01";
    $("wire").click();
    check($("wire").getAttribute("aria-pressed") === "true", "Wireframe control failed");
    $("viewTabs").querySelector('[data-view="1"]').click();
    check($("paneHeads").children[0].hidden && !$("paneHeads").children[1].hidden, "Single view failed");
    $("fit").click();
    $("clear").click();
    check($("selectionCount").textContent === "No selection", "Clear failed");
    await sleep(1000);
    check($("viewportError").hidden, $("viewportError").textContent);
    // Compare a nontrivial constructive graph, then replay an intermediate node.
    $("deviation").click();
    $("sample").value="boundary_boss_nested.step";
    $("sample").dispatchEvent(new w.Event("change"));
    await until(()=>$("filename").textContent.includes("Nested boss"),"Nested example open");
    await until(()=>$("activity").textContent.startsWith("Comparison finished")||$("activity").textContent.startsWith("Error:"),"Nested boss recovery");
    check($("status0").dataset.state==="complete","Nested source tessellation failed");
    check($("status1").dataset.state==="complete","Nested native recovery failed: "+$("constructive").textContent);
    const nestedNodes=$("constructive").querySelectorAll("button[data-node-id]");
    check(nestedNodes.length>1,"Nested fixture did not expose a constructive graph");
    nestedNodes[1].click();
    const nestedIsolate=[...$("selection").querySelectorAll("button")].find(b=>b.textContent==="Isolate this node");
    check(nestedIsolate&&!nestedIsolate.disabled,"No nested intermediate replay");
    nestedIsolate.click();
    await until(()=>$("activity").textContent.startsWith("Intermediate replay")&&!$("nativeReset").disabled,"Nested intermediate replay");
    check($("stats").children[1].textContent.includes("Not applicable"),"Nested intermediate claimed final proof");
    $("nativeReset").click();
    await until(()=>$("activity").textContent.startsWith("Full recovered solid restored"),"Nested restore");
    // On both phone orientations, the document controls must remain reachable.
    for (const [width,height] of [[390,844],[844,390],[320,568]]) {
        iframe.style.width=width+"px";iframe.style.height=height+"px";
        await sleep(250);
        const overflow=[...d.querySelectorAll("body *")].filter(el=>el.getBoundingClientRect().right>d.documentElement.clientWidth+1).slice(0,8).map(el=>el.tagName+"#"+el.id+"."+el.className+"="+Math.round(el.getBoundingClientRect().right));
        check(d.documentElement.scrollWidth<=d.documentElement.clientWidth+1,"Horizontal overflow at "+width+"x"+height+": "+overflow.join(", "));
        for (const id of ["body","tol","run","exportReport"]) {
            const control=$(id);control.scrollIntoView({block:"center"});
            await sleep(50);
            const r=control.getBoundingClientRect();
            const hit=d.elementFromPoint(r.left+r.width/2,r.top+r.height/2);
            check(hit===control||control.contains(hit),"Unreachable "+id+" at "+width+"x"+height);
        }
        check($("viewportError").hidden,$("viewportError").textContent);
    }
`});
console.log("Recovery Lab: Chromium/WebGPU worker, box and nested constructive comparison, deviation, export, provenance selection and view controls passed");
