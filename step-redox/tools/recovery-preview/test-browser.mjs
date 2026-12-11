import { pathToFileURL } from "node:url";
import { resolve } from "node:path";
import "./test-live-cut.mjs";
import "./test-catalogue.mjs";
import "./test-diagnostics.mjs";

const [yarugc, directory, chromium = "chromium"] = process.argv.slice(2);
if (!yarugc || !directory) throw Error("Usage: node test-browser.mjs YARUGC SITE [CHROMIUM]");
const { runBrowserTest } = await import(pathToFileURL(resolve(yarugc, ".github/scripts/browser-test.mjs")));

await runBrowserTest({directory, chromium, webgpu: "vulkan", timeoutMs: 200000, script: `
    const check = (condition, message) => { if (!condition) throw Error(message); };
    const settingsKey = "monstertruck.viewport.settings.v1";
    function seedGraphics(reconstruction,scale_percent){
      localStorage.setItem(settingsKey,JSON.stringify({graphics:{reconstruction,scale_percent,samples:1,vsync:true},bindings:[]}));
    }
    function checkRestoredGraphics(win,reconstruction,scale){
      const restored=JSON.parse(win.localStorage.getItem(settingsKey));
      check(restored.graphics.reconstruction===reconstruction&&restored.graphics.scale_percent===scale,"Restored graphics settings differ from requested mode: "+JSON.stringify(restored.graphics));
      check(restored.bindings.some(binding=>binding.id==="wire"&&binding.shortcut),"Startup did not persist the reconciled default action registry");
    }
    seedGraphics("TemporalUpscale",59);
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
    async function checkViewportSettings(doc, win, get) {
      const button=get("graphicsSettings"), canvas=get("canvas"), wire=get("wire");
      check(!button.disabled,"Settings unavailable after GPU initialization");
      const send=(code,options={})=>canvas.dispatchEvent(new win.KeyboardEvent("keydown",{code,key:code==="Escape"?"Escape":"w",bubbles:true,cancelable:true,...options}));
      const before=wire.getAttribute("aria-pressed");
      button.click();
      check(button.getAttribute("aria-pressed")==="true","Native settings did not open");
      await sleep(500);
      check(get("viewportError").hidden,"Settings overlay render failed: "+get("viewportError").textContent);
      send("KeyW");
      check(wire.getAttribute("aria-pressed")===before,"Modal leaked gameplay shortcut");
      send("Escape",{repeat:true});
      send("Escape",{isComposing:true});
      check(button.getAttribute("aria-pressed")==="true","Repeating or composing Escape closed the settings modal");
      const rect=canvas.getBoundingClientRect();
      const capture=canvas.setPointerCapture;
      canvas.setPointerCapture=()=>{};
      try{
        const at={clientX:rect.left+2,clientY:rect.top+2,bubbles:true,button:0,buttons:1};
        const sendPointer=(type,pointerId,pointerType,options={})=>
          canvas.dispatchEvent(new win.PointerEvent(type,{...at,pointerId,pointerType,...options}));
        sendPointer("pointerdown",12,"touch");
        sendPointer("pointerdown",13,"pen");
        sendPointer("pointercancel",13,"pen",{buttons:0});
        sendPointer("pointerup",12,"touch",{buttons:0});
        canvas.dispatchEvent(new win.WheelEvent("wheel",{...at,deltaY:1,deltaMode:1,cancelable:true}));
      }finally{canvas.setPointerCapture=capture;}
      check(button.getAttribute("aria-pressed")==="true","Pointer cancellation dismissed the modal");
      win.dispatchEvent(new win.Event("blur"));
      win.dispatchEvent(new win.Event("focus"));
      send("Escape");
      check(button.getAttribute("aria-pressed")==="false","Escape did not close settings");
      check(doc.activeElement===button,"Closing settings did not restore focus");
      canvas.focus();
      check(doc.activeElement===canvas,"Viewport keyboard focus missing");
      send("KeyW");
      check(wire.getAttribute("aria-pressed")!==before,"Viewport keybinding did not toggle wireframe");
      send("KeyW");
      check(wire.getAttribute("aria-pressed")===before,"Viewport keybinding did not restore wireframe");
    }
    checkRestoredGraphics(w,"TemporalUpscale",59);
    await checkViewportSettings(d,w,$);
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
    $("diagnosticsTab").click();
    check(!$("diagnosticsView").hidden&&$("evidenceView").hidden,"Diagnostics view did not replace evidence");
    check($("runSummary").querySelector('[data-phase="finished"]'),"Run completion not recorded");
    check($("runSummary").querySelectorAll('[data-outcome="complete"]').length===3,"Stage outcomes missing");
    check($("runSummary").textContent.includes("2048 samples/direction")||
      $("runSummary").textContent.includes("2,048 samples/direction"),"Executed settings missing");
    $("evidenceTab").click();
    // Cancel before the next worker response is delivered; no old result can survive.
    $("run").click();$("cancel").click();
    await until(()=>$("activity").textContent.startsWith("Cancelled · Run comparison"),"Cancel and reopen source");
    $("diagnosticsTab").click();
    check($("runSummary").querySelector('[data-phase="cancelled"]'),"Cancellation not retained");
    check($("runSummary").querySelectorAll('[data-outcome="cancelled"]').length===3,"Uncomputed stages not marked cancelled");
    check($("exportReport").disabled,"Cancelled run exported stale stages");
    check([...$("paneOverlay").querySelectorAll(".pane-notice")].every(node=>!node.hidden&&node.textContent.includes("Cancelled")),"Cancelled panels were left unexplained");
    $("run").click();
    await until(()=>$("activity").textContent.startsWith("Comparison finished"),"Rerun after cancellation");
    check($("runSummary").querySelectorAll('[data-outcome="complete"]').length===3,"Rerun did not replace cancelled outcomes");
    check([...$("paneOverlay").querySelectorAll(".pane-notice")].every(node=>node.hidden),"Successful geometry still covered by empty-panel notice");
    $("evidenceTab").click();
    for (const panel of [1,2]) {
        const metric = $("stats").children[panel].querySelector('[data-metric="Sampled max"] strong');
        check(metric.textContent.includes("mm") && parseFloat(metric.textContent) < 1e-8, "Unexpected box deviation: "+metric.textContent);
    }
    // Observe the actual shared camera supplied to the renderer rather than
    // inferring camera movement from a selection highlight.
    const {InspectionViewport}=await w.Function("return import('/pkg/viewport/yarugc_inspection_web.js')")();
    const renderFrame=InspectionViewport.prototype.render;
    let presentedCameras=[];
    InspectionViewport.prototype.render=function(controls,...rest){
      const result=renderFrame.call(this,controls,...rest);
      presentedCameras.push(Array.from(controls.camera_state()));
      return result;
    };
    // Exercise the real GPU readback through the pointer event handler.
    $("viewTabs").querySelector('[data-view="0"]').click();
    $("fit").click();
    $("clear").click();
    await new Promise(resolve=>w.requestAnimationFrame(()=>w.requestAnimationFrame(resolve)));
    const pickCanvas=$("canvas"),capture=pickCanvas.setPointerCapture;
    function clickViewport(x,y,jitter=0){
      pickCanvas.setPointerCapture=()=>{};
      try{
        const rect=pickCanvas.getBoundingClientRect();
        const options={pointerId:1,pointerType:"mouse",isPrimary:true,button:0,clientX:rect.left+x*rect.width,clientY:rect.top+y*rect.height,bubbles:true};
        pickCanvas.dispatchEvent(new w.PointerEvent("pointerdown",{...options,buttons:1}));
        const end={...options,clientX:options.clientX+jitter};
        if(jitter)pickCanvas.dispatchEvent(new w.PointerEvent("pointermove",{...end,button:-1,buttons:1}));
        pickCanvas.dispatchEvent(new w.PointerEvent("pointerup",{...end,buttons:0}));
      }finally{pickCanvas.setPointerCapture=capture;}
    }
    const beforePick=presentedCameras.at(-1);
    check(beforePick,"No presented camera before pixel selection");
    presentedCameras=[];
    clickViewport(.5,.5,2);
    await until(()=>$("selectionCount").textContent!=="No selection","GPU pixel selection with pointer jitter");
    await new Promise(resolve=>w.requestAnimationFrame(()=>w.requestAnimationFrame(resolve)));
    check(presentedCameras.length>0&&presentedCameras.every(camera=>camera.every((value,i)=>value===beforePick[i])),
      "A click with pointer jitter rotated or panned the comparison");
    InspectionViewport.prototype.render=renderFrame;
    check(parseInt($("selectionCount").textContent,10)===3,"Pixel selection did not cross-select all three panels");
    const picked=$("selectionCount").textContent;
    clickViewport(-.01,.5);
    await sleep(100);
    check($("selectionCount").textContent===picked,"Outside-frame query cleared selection");
    $("viewTabs").querySelector('[data-view="-1"]').click();
    $("clear").click();
    const nativeGroups=$("constructive").querySelectorAll("[data-group-id]");
    check(nativeGroups.length===6,"Box should have six certified native carrier groups");
    nativeGroups[0].click();
    check($("selection").textContent.includes("Certified native carrier group"),"Native carrier group missing");
    check(parseInt($("selectionCount").textContent,10)===3,"Box native cross-selection must select exactly one face in each panel");
    check($("stats").children[1].querySelector('[data-metric="Matched faces"] strong').textContent==="6 / 6","Missing certified face coverage");
    $("nativeLinked").click();
    $("meshLinked").click();
    check($("constructive").querySelectorAll("[data-group-id]").length===1,"Native linked filter lost the selected carrier");
    check($("regions").querySelectorAll("[data-group-id]").length===1,"Mesh linked filter lost the corresponding region");
    const authoredRef=$("selection").querySelector(".ref").textContent;
    $("nativeSearch").value=authoredRef;
    $("nativeSearch").dispatchEvent(new w.Event("input"));
    check($("constructive").querySelectorAll("[data-group-id]").length===1,"Native reference filter failed");
    $("nativeSearch").value="";
    $("nativeSearch").dispatchEvent(new w.Event("input"));
    $("nativeLinked").click();$("meshLinked").click();
    check($("constructive").querySelector("button"), "No constructive nodes");
    $("constructive").querySelector("button").click();
    const isolate = [...$("selection").querySelectorAll("button")].find(b => b.textContent === "Isolate this node");
    check(isolate && !isolate.disabled, "Missing node isolation control");
    isolate.click();
    await until(() => $("activity").textContent.startsWith("Intermediate replay") && !$("nativeReset").disabled, "Node replay");
    check($("nativeMode").textContent.includes("Intermediate"), "Intermediate mode not labelled");
    check($("stats").children[1].textContent.includes("Not applicable"), "Intermediate claimed final proof");
    $("diagnosticsTab").click();
    $("diagnosticStage").value="3";$("diagnosticStage").dispatchEvent(new w.Event("change"));
    $("diagnosticSearch").value="final-body boundary proof";$("diagnosticSearch").dispatchEvent(new w.Event("input"));
    const replayDiagnostic=$("diagnosticList").querySelector("button");
    check(replayDiagnostic&&replayDiagnostic.textContent.includes("Intermediate replay"),"Replay diagnostic filter lost actual WASM note");
    replayDiagnostic.click();
    check($("diagnosticDetail").textContent.includes("final-body boundary proof does not apply"),"Diagnostic detail lost full replay message");
    let copiedDiagnostics;
    const writeDiagnostics=w.navigator.clipboard.writeText;
    try{
      w.navigator.clipboard.writeText=async text=>{copiedDiagnostics=text;};
      $("copyDiagnostics").click();
      check(copiedDiagnostics.includes("final-body boundary proof does not apply"),"Copied diagnostics lost replay message");
      check(!copiedDiagnostics.includes("Native recovery · Stage note"),"Copied diagnostics ignored stage filter");
    }finally{w.navigator.clipboard.writeText=writeDiagnostics;}
    $("diagnosticSearch").value="no-such-diagnostic";$("diagnosticSearch").dispatchEvent(new w.Event("input"));
    check($("copyDiagnostics").disabled&&!$("diagnosticDetail").textContent.includes("boundary proof does not apply"),"Filtered-out diagnostic remained active");
    $("diagnosticSearch").value="";$("diagnosticSearch").dispatchEvent(new w.Event("input"));
    $("evidenceTab").click();
    $("nativeReset").click();
    await until(() => $("activity").textContent.startsWith("Full recovered solid restored"), "Restore");
    check($("nativeReset").hidden, "Restore did not reset isolation");
    $("diagnosticsTab").click();
    check($("copyDiagnostics").disabled&&!$("diagnosticList").querySelector("button"),"Restored solid retained stale replay diagnostics");
    $("diagnosticStage").value="all";$("diagnosticStage").dispatchEvent(new w.Event("change"));
    $("evidenceTab").click();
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
    check(report.schema==="monstertruck-recovery-comparison-v3"&&report.viewport_failure===null&&report.execution.phase==="finished"&&
      report.execution.stages.every(status=>status==="complete"),"Report lost execution state");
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
    const rootId=nestedNodes[0].dataset.nodeId, childId=nestedNodes[1].dataset.nodeId;
    nestedNodes[1].click();
    await until(()=>$("activity").textContent.startsWith("Intermediate replay")&&!$("nativeReset").disabled,"Single-click nested intermediate replay");
    check($("nativeMode").textContent.includes("Isolated node "+childId+" ·"),"Wrong graph operation replayed");
    check([...$("constructive").querySelectorAll("button[data-node-id].selected")].every(row=>row.dataset.nodeId===childId),"Graph selection leaked to other nodes");
    check($("constructive").querySelector('[data-node-id="'+childId+'"]').getAttribute("aria-pressed")==="true","Selected graph operation missing");
    check($("stats").children[1].textContent.includes("Not applicable"),"Nested intermediate claimed final proof");
    $("constructive").querySelector('[data-node-id="'+rootId+'"]').click();
    await until(()=>$("activity").textContent.startsWith("Full recovered solid restored"),"Graph root restores final solid");
    check($("nativeReset").hidden,"Root selection left the intermediate visible");
    // Selecting a node and immediately selecting the root must not leave the
    // earlier replay visible after the worker finishes.
    $("constructive").querySelector('[data-node-id="'+childId+'"]').click();
    $("constructive").querySelector('[data-node-id="'+rootId+'"]').click();
    await until(()=>$("nativeReset").hidden&&$("run").disabled===false,"Latest graph selection wins");
    check($("constructive").querySelector('[data-node-id="'+rootId+'"]').getAttribute("aria-pressed")==="true","Root selection lost during replay");
    // A real recovered revolution exposes its local generating profile
    // without replacing the placed 3D result with sketch-local geometry.
    $("sample").value="native_conical_frustum.step";
    $("sample").dispatchEvent(new w.Event("change"));
    await until(()=>$("filename").textContent.includes("Conical frustum"),"Frustum example open");
    await until(()=>$("activity").textContent.startsWith("Comparison finished"),"Frustum recovery");
    const revolution=[...$("constructive").querySelectorAll("button[data-node-path]")].find(row=>row.textContent.includes("Revolution"));
    check(revolution,"Missing recovered revolution occurrence");
    const revolutionPath=revolution.dataset.nodePath;
    revolution.click();
    check($("selection").querySelector(".profile-sketch svg"),"Recovered base sketch is not visible");
    check($("selection").querySelectorAll(".profile-sketch .profile-curve").length>=4,"Frustum sketch lost its profile boundary");
    check($("selection").querySelector(".profile-sketch .profile-axis"),"Revolution sketch lost its axis");
    await until(()=>$("activity").textContent.startsWith("Intermediate replay")&&!$("nativeReset").disabled,"Placed revolution replay");
    check([...$("constructive").querySelectorAll("button[data-node-path].selected")].every(row=>row.dataset.nodePath===revolutionPath),"Selection leaked between occurrence paths");
    check($("selection").querySelector(".profile-sketch svg"),"Replay removed the selected sketch");
    $("nativeReset").click();
    await until(()=>$("activity").textContent.startsWith("Full recovered solid restored"),"Restore frustum");
    // The U-shaped authored sweep is recovered as a rational extrusion.
    // The displayed profile must include actual curved samples, not merely
    // endpoints or the spline control polygon.
    $("sample").value="native_rational_u_sweep.step";
    $("sample").dispatchEvent(new w.Event("change"));
    await until(()=>$("filename").textContent.includes("U-shaped sweep"),"Rational extrusion example open");
    await until(()=>$("activity").textContent.startsWith("Comparison finished"),"Rational extrusion recovery");
    const extrusion=[...$("constructive").querySelectorAll("button[data-node-path]")].find(row=>row.textContent.includes("Extrusion"));
    check(extrusion,"Missing recovered rational extrusion");
    extrusion.click();
    const extrusionProfile=$("selection").querySelector(".profile-sketch svg");
    check(extrusionProfile,"Extrusion base sketch is missing");
    check([...extrusionProfile.querySelectorAll(".profile-curve")].some(curve=>curve.getAttribute("points").split(" ").length>2),
      "Rational extrusion profile lost its curved boundary");
    check(!extrusionProfile.querySelector(".profile-axis,.profile-axis-point"),"Extrusion acquired a spurious revolution axis");
    await until(()=>$("activity").textContent.startsWith("Intermediate replay")&&!$("nativeReset").disabled,"Placed rational extrusion replay");
    $("nativeReset").click();
    await until(()=>$("activity").textContent.startsWith("Full recovered solid restored"),"Restore extrusion");
    // Distinct repeated occurrences retain the same recovered definition and
    // have independent root-space positions and orientations.
    $("sample").value="native_repeated_box_assembly.step";
    $("sample").dispatchEvent(new w.Event("change"));
    await until(()=>$("filename").textContent.includes("Repeated box assembly"),"Assembly example open");
    await until(()=>$("activity").textContent.startsWith("Comparison finished"),"Assembly recovery");
    check($("assemblyMode").getAttribute("aria-pressed")==="true","Assembly hierarchy not selected");
    const assemblyStats=$("stats").textContent;
    const occurrence=path=>$("tree").querySelector('[data-occurrence-path="'+path+'"]');
    occurrence("0:#363/0:#440").querySelector(".arrow").click();
    occurrence("0:#363/0:#440/0:#420").click();
    const placement=()=>JSON.parse($("selection").querySelector(".parameters pre").textContent);
    const first=placement();
    const close=(actual,expected)=>actual.every((v,i)=>Math.abs(v-expected[i])<1e-8);
    check(close(first.child_to_root_mm.slice(0,3).map(row=>row[3]),[100,220,300]),"Wrong physical occurrence placement");
    check($("assemblyAxes").getAttribute("aria-pressed")==="true","Assembly axes not applied");
    $("assemblyAxes").click();
    check($("assemblyAxes").getAttribute("aria-pressed")==="false","Definition axes toggle failed");
    $("assemblyAxes").click();
    occurrence("0:#363/0:#450").querySelector(".arrow").click();
    occurrence("0:#363/0:#450/0:#430").click();
    const second=placement();
    check(close(second.child_to_root_mm.slice(0,3).map(row=>row[3]),[-60,200,300]),"Reversed relationship placement failed");
    check($("stats").textContent===assemblyStats,"Repeated occurrence recomputed definition");
    $("search").value="0:#15";
    $("search").dispatchEvent(new w.Event("input"));
    check($("tree").querySelectorAll('[data-body-key="0:#15"]').length===4,"Repeated body paths were collapsed");
    $("search").value="";$("search").dispatchEvent(new w.Event("input"));
    exported=null;
    w.URL.createObjectURL=blob=>{exported=blob;return createObjectURL.call(w.URL,blob);};
    w.HTMLAnchorElement.prototype.click=function(){};
    $("exportReport").click();
    w.URL.createObjectURL=createObjectURL;w.HTMLAnchorElement.prototype.click=click;
    const assemblyReport=JSON.parse(await exported.text());
    check(assemblyReport.assembly_occurrence.path.join("/")==="0:#363/0:#450/0:#430","Export lost occurrence identity");
    check(assemblyReport.assembly_occurrence.displayed_in_assembly_axes,"Export lost selected axes");
    check(assemblyReport.assembly_occurrence.center_in_root_mm.every(Number.isFinite),"Missing physical occurrence center");
    const {indexAssembly,assemblyRows}=await import("/assembly.js");
    const products=Array.from({length:51},(_,i)=>({key:String(i),name:i===50?"leaf":"part",identifier:"",representation:"",bodies:i===50?["body"]:[],usages:i===50?[]:[{key:"a"+i,child:String(i+1),name:""},{key:"b"+i,child:String(i+1),name:""}]}));
    const huge=assemblyRows(indexAssembly([{products,roots:["0"],notes:[]}]),new Set(),"leaf",800);
    check(huge.rows.length===800&&huge.more,"Repeated DAG search failed to honor row limit");
    let visited=0;
    const wide={key:"wide",bodies:[],usages:{*[Symbol.iterator](){for(let i=0;i<1000000;i++){visited++;yield {key:String(i),child:"child",name:""};}}}};
    const wideModel=indexAssembly([{products:[wide,{key:"child",bodies:[],usages:[]}],roots:["wide"],notes:[]}]);
    const limited=assemblyRows(wideModel,new Set(["wide"]),"",800);
    check(limited.rows.length===800&&limited.more&&visited===800,"Wide assembly eagerly traversed siblings");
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
    seedGraphics("Supersample",125);
    const lodFrame=document.createElement("iframe");
    lodFrame.style.cssText="width:1440px;height:950px;border:0";
    const lodLoaded=new Promise(resolve=>lodFrame.addEventListener("load",resolve,{once:true}));
    lodFrame.src="/lod.html";document.body.append(lodFrame);await lodLoaded;
    const ld=lodFrame.contentDocument,lw=lodFrame.contentWindow,L=id=>ld.getElementById(id);
    async function lodUntil(predicate,description){
      const deadline=performance.now()+90000;
      while(!predicate()){
        if(performance.now()>deadline||L("activity").textContent.startsWith("Error:"))throw Error(description+": "+L("activity").textContent);
        await sleep(50);
      }
    }
    await lodUntil(()=>!L("welcomeSample").disabled,"LOD demo ready");
    L("welcomeSample").click();
    await lodUntil(()=>L("activity").textContent.startsWith("Comparison finished"),"LOD demo comparison");
    check(L("viewportError").hidden,L("viewportError").textContent);
    checkRestoredGraphics(lw,"Supersample",125);
    await checkViewportSettings(ld,lw,L);
    check(L("meshCount").textContent==="2"&&L("instanceCount").textContent==="3","LOD sharing lost");
    check(L("status0").dataset.state==="complete"&&L("status1").dataset.state==="complete"&&L("status2").dataset.state==="complete","LOD panel failed");
    L("instances").querySelector('[data-instance="1"]').click();
    check(L("selectionCount").textContent==="Instance #1","LOD selection failed");
    check(L("currentTiers").querySelectorAll(".tier-row").length>1,"No exact planar tier");
    // Actual camera projection drives both current and historical cuts.
    const liveCount=panel=>Number(L("stats").children[panel].querySelector(".metric strong").textContent.replaceAll(",",""));
    const liveExtent=()=>Number(L("extentLabel").textContent.replaceAll(",","").replace(" px",""));
    const wheel=delta=>{
      const canvas=L("canvas"),rect=canvas.getBoundingClientRect();
      canvas.dispatchEvent(new lw.WheelEvent("wheel",{bubbles:true,cancelable:true,clientX:rect.left+rect.width*.5,clientY:rect.top+rect.height*.5,deltaY:delta}));
    };
    const readyLive=()=>!L("run").disabled&&!L("budgetSlider").disabled;
    check(L("mode").value==="live"&&L("extent").hidden,"Live camera must be the default");
    const fittedExtent=liveExtent(),bakeIdentity=L("filemeta").textContent,originalSource=liveCount(0);
    check(fittedExtent>0,"Live extent not initialized");
    // Select a real positive transition at the fitted view.
    const slider=L("budgetSlider");
    slider.value=String(Math.max(1,Math.floor(Number(slider.max)/2)));
    slider.dispatchEvent(new lw.Event("input"));slider.dispatchEvent(new lw.Event("change"));
    await lodUntil(readyLive,"Apply actual projected error budget");
    const configuredBudget=Number(L("budget").value);
    check(configuredBudget>0,"No positive error threshold for live test");
    wheel(10000);
    await lodUntil(()=>readyLive()&&liveExtent()<fittedExtent*.2,"Live zoom out");
    const coarse=[liveCount(1),liveCount(2)];
    // Rapid input while a previous cut may be in flight must converge.
    wheel(-6000);await sleep(16);wheel(500);wheel(-10000);
    await lodUntil(()=>readyLive()&&liveExtent()>fittedExtent*10,"Live zoom in and coalesced latest projection");
    const fine=[liveCount(1),liveCount(2)];
    check(fine.every((n,i)=>n>=coarse[i])&&fine.some((n,i)=>n>coarse[i]),"Zoom did not change the LOD cuts");
    check(liveCount(0)===originalSource&&L("filemeta").textContent===bakeIdentity,"Zoom regenerated the source or LOD catalogue");
    check(Number(L("budget").value)===configuredBudget,"Zoom changed the configured error policy");
    // A zero-error cut cannot change with scale. Preserve GPU geometry.
    L("budget").value="0";L("budget").dispatchEvent(new lw.Event("change"));
    await lodUntil(readyLive,"Zero-error live cut");
    const zero=[liveCount(1),liveCount(2)],retainedBefore=Number(L("liveStatus").textContent.match(/(\\d+) unchanged projections/)[1]);
    L("fit").click();
    await lodUntil(()=>readyLive()&&Math.abs(liveExtent()-fittedExtent)<1,"Live fit");
    check(liveCount(1)===zero[0]&&liveCount(2)===zero[1],"Zero-error zoom changed the cut");
    check(Number(L("liveStatus").textContent.match(/(\\d+) unchanged projections/)[1])>retainedBefore,"Unchanged geometry was not retained");
    L("zoomIn").click();
    await lodUntil(()=>readyLive()&&liveExtent()>fittedExtent*1.4,"Zoom button updates live projection");
    L("zoomOut").click();
    await lodUntil(()=>readyLive()&&Math.abs(liveExtent()-fittedExtent)<1,"Zoom out button");
    // An uncommitted policy edit cannot cause a rebake during camera movement.
    L("generation").open=true;
    const liveEditor=L("policyEditor");
    const cutoff=[...liveEditor.querySelectorAll("label")].find(l=>l.textContent==="Skip meshes below triangles").querySelector("input");
    cutoff.value="1000000";cutoff.dispatchEvent(new lw.Event("input"));
    L("zoomIn").click();
    await lodUntil(()=>readyLive()&&liveExtent()>fittedExtent*1.4,"Zoom with unapplied policy draft");
    check(L("filemeta").textContent===bakeIdentity&&L("policyStatus").textContent.includes("Edited"),"Live zoom applied an uncommitted generation policy");
    [...liveEditor.querySelectorAll("button")].find(b=>b.textContent==="Restore model defaults").click();
    L("generation").open=false;L("fit").click();
    await lodUntil(()=>readyLive()&&Math.abs(liveExtent()-fittedExtent)<1,"Restore camera");
    L("budget").value="1";L("budget").dispatchEvent(new lw.Event("change"));
    await lodUntil(readyLive,"Restore live budget");
    L("mode").value="tier";L("tier").value="0";L("mode").dispatchEvent(new lw.Event("change"));
    await lodUntil(()=>!L("run").disabled,"LOD source ordinal");
    const triangleCount=panel=>L("stats").children[panel].querySelector(".metric strong").textContent;
    check(triangleCount(0)===triangleCount(1)&&triangleCount(0)===triangleCount(2),"Ordinal zero differs from source");
    wheel(8000);await sleep(150);
    check(triangleCount(0)===triangleCount(1)&&triangleCount(0)===triangleCount(2)&&!L("run").disabled,"Manual ordinal changed while zooming");
    L("fit").click();
    L("tier").value="1";L("tier").dispatchEvent(new lw.Event("change"));
    await lodUntil(()=>!L("run").disabled,"LOD first ordinal");
    check(triangleCount(1)!==triangleCount(0),"First tier did not reduce geometry");
    check(L("currentTiers").querySelector(".tier-row.selected")?.textContent.startsWith("LOD 1"),"LOD tier highlight stale");
    // Customize one definition without rebaking its repeated occurrences or the reference.
    const beforeConfig=[triangleCount(0),triangleCount(1),triangleCount(2)];
    L("generation").open=true;
    const editorRoot=L("policyEditor");
    const customize=[...editorRoot.querySelectorAll("button")].find(b=>b.textContent==="Customize mesh #0");
    check(customize,"No mesh-specific configuration control");
    customize.click();
    check(editorRoot.textContent.includes("2 instances"),"Mesh policy does not reflect shared instances");
    const planar=[...editorRoot.querySelectorAll("label")].find(l=>l.textContent==="Exact planar prepass").querySelector("input");
    if(planar.checked)planar.click();
    const firstTarget=editorRoot.querySelector(".policy-tier");
    const triangleUnits=firstTarget.querySelector('select[aria-label="Tier triangle target units"]');
    triangleUnits.value="triangles";triangleUnits.dispatchEvent(new lw.Event("change"));
    const cap=[...editorRoot.querySelector(".policy-tier").querySelectorAll("label")].find(l=>l.textContent==="Triangles per mesh").querySelector("input");
    cap.value="200";cap.dispatchEvent(new lw.Event("input"));
    L("run").click();await lodUntil(()=>!L("run").disabled,"Apply exact triangle cap");
    check(L("filemeta").textContent.includes("1 rebaked"),"Exact cap edit was not selective");
    check(triangleCount(2)===beforeConfig[2],"Exact cap changed the external baseline");
    while(editorRoot.querySelector(".policy-tier")){
      const remove=[...editorRoot.querySelector(".policy-tier").querySelectorAll("button")].find(b=>b.textContent==="Remove");
      remove.click();
    }
    check(!L("run").disabled,"Edited model cannot be applied");
    L("run").click();
    await lodUntil(()=>!L("run").disabled,"Apply per-mesh LOD policy");
    check(triangleCount(0)===beforeConfig[0]&&triangleCount(2)===beforeConfig[2],"Editing current policy changed immutable source or external baseline");
    check(Number(triangleCount(1).replaceAll(",",""))>Number(beforeConfig[1].replaceAll(",","")),"Disabling simplification did not restore selected mesh");
    check(L("filemeta").textContent.includes("1 rebaked"),"Policy edit rebaked unchanged meshes");
    check(L("selection").textContent.includes("Custom mesh override"),"Applied mesh override not shown");
    const restore=[...editorRoot.querySelectorAll("button")].find(b=>b.textContent==="Restore model defaults");
    restore.click();L("run").click();await lodUntil(()=>!L("run").disabled,"Restore model defaults");
    check(triangleCount(1)===beforeConfig[1]&&triangleCount(2)===beforeConfig[2],"Restoring defaults changed original policy");
    check(Number(L("budgetSlider").max)>0,"Error threshold slider was not derived from model");
    L("generation").open=false;
    // Find a feasible triangle target using the actual baked transition curve.
    L("mode").value="budget";L("mode").dispatchEvent(new lw.Event("change"));
    await lodUntil(()=>!L("run").disabled,"Switch to projected budget");
    const plotRoot=L("budgetCurve");
    check(plotRoot.querySelectorAll("path.budget-series").length===2,"Missing cost/error curves");
    L("curveScope").value="selected";L("curveScope").dispatchEvent(new lw.Event("change"));
    check(Number(L("triangleBudget").max)===512,"Plot does not reflect selected mesh instance");
    L("triangleBudget").value="512";L("findCurrent").click();
    await lodUntil(()=>!L("run").disabled,"Solve feasible triangle budget");
    check(L("triangleBudgetStatus").textContent.includes("First feasible cut"),"Triangle budget inverse missing");
    check(Number(L("budget").value)===0,"Source-sized target should choose zero error");
    L("triangleBudget").value="1";L("findExternal").click();
    check(L("triangleBudgetStatus").textContent.includes("Unreachable"),"Unreachable triangle budget was not reported");
    L("curveScope").value="all";L("curveScope").dispatchEvent(new lw.Event("change"));
    check(Number(L("triangleBudget").max)===2048,"Whole-model triangle count not restored");
    const pr=plotRoot.getBoundingClientRect();
    plotRoot.dispatchEvent(new lw.PointerEvent("pointerdown",{bubbles:true,button:0,clientX:pr.right-2,clientY:pr.top+20}));
    await lodUntil(()=>!L("run").disabled,"Click error/cost curve");
    check(Number(L("budget").value)>0,"Plot click did not select a transition");
    L("mode").value="tier";L("tier").value="1";L("mode").dispatchEvent(new lw.Event("change"));
    await lodUntil(()=>!L("run").disabled,"Restore ordinal mode");
    // Build the real snapped cluster hierarchy and inspect both its finest and coarse cuts.
    L("generation").open=true;
    L("lodAlgorithm").value="cluster";L("lodAlgorithm").dispatchEvent(new lw.Event("change"));
    const clusterInput=label=>[...editorRoot.querySelectorAll("label")].find(l=>l.textContent===label)?.querySelector("input");
    const clusterCapacity=clusterInput("Max triangles per cluster");
    check(clusterCapacity,"Cluster build settings missing");
    clusterCapacity.value="32";clusterCapacity.dispatchEvent(new lw.Event("input"));
    const clusterMinimum=clusterInput("Cluster minimum triangles");
    clusterMinimum.value="0";clusterMinimum.dispatchEvent(new lw.Event("input"));
    L("run").click();await lodUntil(()=>!L("run").disabled,"Bake cluster hierarchy");
    check(L("currentMode").textContent.includes("Cluster DAG"),"Wrong clustered renderer mode: "+L("activity").textContent);
    check(L("selection").textContent.includes("Hierarchy depth"),"Missing hierarchy diagnostics");
    check(L("currentTiers").querySelectorAll(".tier-row").length>=2,"Missing finest cluster cut");
    check(L("stats").children[1].textContent.includes("Drawn clusters"),"No cluster draw statistics");
    check(triangleCount(0)===beforeConfig[0]&&triangleCount(2)===beforeConfig[2],"Cluster build changed original or historical cut");
    L("tier").value="0";L("tier").dispatchEvent(new lw.Event("change"));
    await lodUntil(()=>!L("run").disabled,"Cluster exact source");
    check(triangleCount(1)===triangleCount(0),"Explicit cluster source level lost exact geometry");
    L("tier").value=L("tier").max;L("tier").dispatchEvent(new lw.Event("change"));
    await lodUntil(()=>!L("run").disabled,"Coarse DAG cut");
    check(Number(triangleCount(1).replaceAll(",",""))<Number(triangleCount(0).replaceAll(",","")),"Cluster DAG did not reduce geometry");
    const backToNumeric=L("lodAlgorithm");backToNumeric.value="numeric";backToNumeric.dispatchEvent(new lw.Event("change"));
    L("run").click();await lodUntil(()=>!L("run").disabled,"Return to numeric tiers");
    L("tier").value="1";L("tier").dispatchEvent(new lw.Event("change"));
    await lodUntil(()=>!L("run").disabled,"Restore numeric comparison");
    check(triangleCount(1)===beforeConfig[1]&&triangleCount(2)===beforeConfig[2],"Switching algorithm failed to restore numeric settings");
    L("generation").open=false;
    let lodExport;const lodURL=lw.URL.createObjectURL,lodClick=lw.HTMLAnchorElement.prototype.click;
    lw.URL.createObjectURL=blob=>{lodExport=blob;return lodURL.call(lw.URL,blob);};lw.HTMLAnchorElement.prototype.click=function(){};
    L("exportReport").click();lw.URL.createObjectURL=lodURL;lw.HTMLAnchorElement.prototype.click=lodClick;
    const configuredReport=JSON.parse(await lodExport.text());
    check(configuredReport.settings.ordinal===1,"LOD report lost executed tier");
    check(configuredReport.summary.mesh_catalogue[0].current.length>0&&configuredReport.summary.instances.every(i=>!("current" in i)),"LOD report duplicates or omits shared tiers");
    check(configuredReport.summary.config.default.targets.length===3&&Object.keys(configuredReport.summary.config.overrides).length===0,"LOD report lost applied generation policy");
    for(const [width,height] of [[390,844],[320,568]]){
      lodFrame.style.width=width+"px";lodFrame.style.height=height+"px";await sleep(250);
      check(ld.documentElement.scrollWidth<=ld.documentElement.clientWidth+1,"LOD mobile overflow at "+width);
    }
    // Actual file drag events, including drops on loaded viewports and tabs.
    function dropFiles(frame,files){
      const win=frame.contentWindow,doc=frame.contentDocument;
      const transfer=new win.DataTransfer();
      for(const file of files)transfer.items.add(file);
      const canvas=doc.getElementById("canvas");
      for(const type of ["dragenter","dragover"]){
        check(!canvas.dispatchEvent(new win.DragEvent(type,{bubbles:true,cancelable:true,dataTransfer:transfer})),"File drag not accepted");
      }
      check(!doc.getElementById("fileDropOverlay").hidden,"Missing file drop overlay");
      check(!canvas.dispatchEvent(new win.DragEvent("drop",{bubbles:true,cancelable:true,dataTransfer:transfer})),"Drop would navigate browser");
    }
    const {default:initLod,demo_asset}=await import("/pkg/lod/monstertruck_lod_preview.js");
    await initLod();
    const lodBytes=demo_asset();
    dropFiles(lodFrame,[new lw.File(["not a model"],"notes.txt")]);
    check(!L("fileDropError").hidden&&L("fileDropOverlay").hidden,"Unsupported-file feedback missing");
    check(L("filename").textContent.includes("Procedural tank"),"Unsupported drop replaced loaded asset");
    dropFiles(lodFrame,[new lw.File([lodBytes],"one.lod.json"),new lw.File([lodBytes],"two.lod.json")]);
    check(L("fileDropError").textContent.includes("one model"),"Multiple files were silently discarded");
    dropFiles(lodFrame,[new lw.File([lodBytes],"Dropped vessel.LOD.JSON")]);
    await lodUntil(()=>L("activity").textContent.startsWith("Comparison finished")&&L("filename").textContent==="Dropped vessel.LOD.JSON","LOD file drop");
    check(L("fileDropOverlay").hidden&&L("fileDropError").hidden,"Drop feedback did not reset");
    const stepBytes=await (await fetch("/examples/native_body_corpus_box.step")).arrayBuffer();
    const transferred=()=>lodFrame.contentDocument.getElementById("filename")?.textContent;
    const complete=()=>lodFrame.contentDocument.getElementById("activity")?.textContent.startsWith("Comparison finished");
    dropFiles(lodFrame,[new lw.File([stepBytes],"Dropped box.STP")]);
    await until(()=>lodFrame.contentWindow.location.pathname.endsWith("/index.html")&&transferred()==="Dropped box.STP"&&complete(),"Cross-tab STEP drop");
    check(!lodFrame.contentWindow.location.hash,"Handoff token not consumed");
    const stepWin=lodFrame.contentWindow;
    dropFiles(lodFrame,[new stepWin.File([lodBytes],"Returned vessel.lod.json")]);
    await until(()=>lodFrame.contentWindow.location.pathname.endsWith("/lod.html")&&transferred()==="Returned vessel.lod.json"&&complete(),"Cross-tab LOD drop");
    check(!lodFrame.contentWindow.location.hash,"LOD handoff token not consumed");
    // All consumed handoffs must have been removed from the local database.
    const empty=await new Promise((resolve,reject)=>{
      const req=lodFrame.contentWindow.indexedDB.open("monstertruck-file-handoff",1);
      req.onerror=()=>reject(req.error);
      req.onsuccess=()=>{
        const db=req.result,tx=db.transaction("files","readonly");
        const count=tx.objectStore("files").count();
        count.onsuccess=()=>resolve(count.result===0);
        count.onerror=()=>reject(count.error);tx.oncomplete=()=>db.close();
      };
    });
    check(empty,"Consumed handoff retained local file data");
    lodFrame.remove();
    // Lose the actual GPU device while settings is open. Install the hook
    // before page scripts load, using a fresh iframe document with the app
    // modules loaded in its own realm.
    for(const mode of ["index","lod"]){
      const faultFrame=document.createElement("iframe");
      faultFrame.style.cssText="width:1440px;height:950px;border:0";
      const html=await (await fetch("/"+mode+".html")).text();
      const bootstrap='<script>const request=GPUAdapter.prototype.requestDevice;GPUAdapter.prototype.requestDevice=async function(...args){const device=await request.apply(this,args);window.testDevice=device;return device;};</'+'script>';
      faultFrame.srcdoc=html.replace("<head>","<head>"+bootstrap);
      document.body.append(faultFrame);
      const get=id=>faultFrame.contentDocument.getElementById(id);
      await until(()=>get("graphicsSettings")&&!get("graphicsSettings").disabled,mode+" fault fixture initialization");
      get("graphicsSettings").click();
      check(get("graphicsSettings").getAttribute("aria-pressed")==="true",mode+" settings did not open");
      faultFrame.contentWindow.testDevice.destroy();
      await until(()=>!get("viewportError").hidden&&get("viewportError").textContent.includes("WebGPU device lost"),mode+" device failure reporting");
      check(get("graphicsSettings").disabled&&get("graphicsSettings").getAttribute("aria-pressed")==="false",mode+" dead GPU left a modal open");
      // A subsequent file still yields CPU statistics and cannot erase the
      // viewport failure or submit geometry to the destroyed GPU.
      get("welcomeSample").click();
      await until(()=>get("activity").textContent.startsWith("Comparison finished"),mode+" CPU recovery after device loss");
      check(!get("viewportError").hidden&&get("viewportError").textContent.includes("WebGPU device lost"),mode+" lost persistent device error");
      check(Number(get("stats").children[0].querySelector(".metric strong")?.textContent.replaceAll(",",""))>0,mode+" lost CPU geometry statistics");
      check(!get("exportReport").disabled,mode+" lost CPU report");
      if(mode==="lod"){
        check(get("mode").value==="live","device loss disabled CPU live projection");
        const extent=()=>Number(get("extentLabel").textContent.replaceAll(",","").replace(" px",""));
        const before=extent();
        get("zoomIn").click();
        await until(()=>!get("run").disabled&&extent()>before*1.4,"CPU projection after GPU loss");
        check(!get("exportReport").disabled,"CPU live projection disabled report after GPU loss");
      }
      let failureReport;
      const fw=faultFrame.contentWindow;
      fw.URL.createObjectURL=blob=>{failureReport=blob;return "blob:failure-report";};
      fw.HTMLAnchorElement.prototype.click=()=>{};
      get("exportReport").click();
      check(failureReport&&JSON.parse(await failureReport.text()).viewport_failure.includes("WebGPU device lost"),mode+" report omitted device loss");
      faultFrame.remove();
    }
    // A large metadata list must not allocate a DOM node for every row.
    const {VirtualRows}=await import("/virtual-list.js");
    const css=document.createElement("link");css.rel="stylesheet";css.href="/style.css";
    await new Promise(resolve=>{css.onload=resolve;document.head.append(css);});
    const host=document.createElement("div");
    host.style.cssText="position:fixed;inset:0 auto auto 0;width:400px;height:220px;overflow:auto";
    document.body.append(host);
    let clicked=-1;
    const view=new VirtualRows(host,value=>{
        const row=document.createElement("button");
        row.className="list-row virtual-row";row.textContent="Region "+value;
        row.onclick=()=>{clicked=value;};return row;
    });
    view.setRows(Array.from({length:100000},(_,i)=>i),true);
    check(host.querySelectorAll("button").length<50,"Virtual list mounted the entire dataset");
    host.scrollTop=75000*28;
    await sleep(100);
    const target=host.querySelector('button[data-row-index="75000"]');
    check(target&&target.textContent==="Region 75000","Virtual list failed to reach distant row");
    target.click();check(clicked===75000,"Virtual row lost its backing identity");
    target.focus({preventScroll:true});
    target.dispatchEvent(new KeyboardEvent("keydown",{key:"ArrowDown",bubbles:true}));
    check(document.activeElement.dataset.rowIndex==="75001","Virtual keyboard navigation failed");
    view.setRows([123,456],true);
    check(host.querySelectorAll("button").length===2&&host.scrollTop===0,"Virtual list failed to shrink after filtering");
    host.remove();css.remove();

`});
console.log("Recovery Lab: Chromium/WebGPU worker, box and nested constructive comparison, certified native selection, deviation, assembly placements, export, responsive controls, LOD comparison, model-specific policy edits, error/cost curves, cluster DAG cuts, live camera LOD, cross-tab file drops and 100000-row virtualization passed");
