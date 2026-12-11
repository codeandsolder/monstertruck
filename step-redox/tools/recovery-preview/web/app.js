import {installFileDrop} from "./file-drop.js";
import initInspectionModel, {AssemblyModel,DiagnosticsModel} from "./pkg/model/monstertruck_inspection_model.js";
import {VirtualRows} from "./virtual-list.js";
import {inspectionView} from "./viewport.js";
import {profileSketchesForNode,renderProfileSketches} from "./sketch.js";
await initInspectionModel();
const $ = id => document.getElementById(id);
const fmt = new Intl.NumberFormat(undefined, {maximumFractionDigits:2});
const n = value => value == null ? "—" : fmt.format(value);
const mm = value => value == null ? "unknown" : Number(value).toPrecision(4) + " mm";
const ms = value => value == null ? "—" : value < 1000 ? n(value)+" ms" : n(value/1000)+" s";
const titles = ["Original tessellation","Native recovery","Mesh recovery"];
let renderer=null;
let worker = null, request = 0, file = null, doc = null, entities = new Map(), incoming = new Map(), currentBody = null;
let featureStage = null, nativeReady = false, pendingGraphReplay, activeGraphReplay;
let expandedGraphPaths=new Set();
let stages = [null,null,null], busy = false, pendingBody = null, reopening = false;
let selected = new Set(), selectedWhole = false, detail = null, entitySelection = 0;
let expanded = new Set(), showAll = false, treeLimit = 800;
let documentIntent = 0, comparisonOptions = null, comparisonBody = null, sourceRoots = [];
let renderErrors = [null,null,null], viewportFailure=null;
let runPhase="idle",activePanel=null,runError=null,replayIssue=null,replayPending=false;
const diagnostics=new DiagnosticsModel();
const diagnosticContext=()=>JSON.stringify({phase:runPhase,active_panel:activePanel,render_errors:renderErrors,error:runError,replay_issue:replayIssue,viewport_failure:viewportFailure});
const diagnosticPanel=()=>$("diagnosticStage").value==="all"?undefined:Number($("diagnosticStage").value);

let assembly=new AssemblyModel("[]"),assemblyMeta=JSON.parse(assembly.metadata()),assemblyExpanded=new Set(),sourceMode="step",currentOccurrence=null,assemblyAxes=true;
function replaceAssembly(sections){
  const next=new AssemblyModel(JSON.stringify(sections));
  const metadata=JSON.parse(next.metadata());
  assembly.free();assembly=next;assemblyMeta=metadata;
}

function el(tag, cls, value) {
  const node = document.createElement(tag);
  if(cls) node.className = cls;
  if(value != null) node.textContent = value;
  return node;
}
function state(panel, value, message) {
  const s=$("status"+panel);
  s.dataset.state=value;
  s.textContent=message ?? ({idle:"Idle",working:"Running",complete:"Complete",partial:"Partial",unrecovered:"Unrecovered",error:"Error",queued:"Queued"}[value] || value);
}
function activity(text) { $("activity").textContent=text; }
function gpuError(error) { $("viewportError").hidden=false; $("viewportError").textContent="WebGPU: "+String(error); }
const view=inspectionView({
  canvas:$("canvas"),viewport:$("viewport"),viewTabs:$("viewTabs"),paneHeads:$("paneHeads"),
  panels:[
    {title:titles[0],subtitle:"STEP B-rep → triangles"},
    {title:titles[1],subtitle:"STEP B-rep → constructive CAD",subtitleId:"nativeMode"},
    {title:titles[2],subtitle:"Triangles → analytic surfaces"}
  ],
  paneOverlay:$("paneOverlay"),stats:$("stats"),wire:$("wire"),fit:$("fit"),settingsButton:$("graphicsSettings"),clear:$("clear"),
  onPick:(panel,group)=>group?pickGroup(panel,group):clearSelection(),
  onError:gpuError,onRestored:()=>{if(!viewportFailure)$("viewportError").hidden=true;},
  onReady:value=>{renderer=value;updateOrientation();activity("WebGPU ready · Open a STEP document");},
  onUnavailable:message=>{
    renderer=null;viewportFailure=message;gpuError(message+" · Reopen the app to restore rendering.");
    updateOrientation();renderDiagnostics();
  }
});
const gpuReady=view.ready,invalidate=view.invalidate;
const identityOrientation=[1,0,0,0,1,0,0,0,1];
function updateOrientation(){
  const transform=currentOccurrence?.body===currentBody?.key?currentOccurrence?.transform_mm:null;
  const control=$("assemblyAxes");
  control.hidden=!transform;control.disabled=!view.controlsReady;
  let applied=!!transform&&assemblyAxes&&view.controlsReady;
  if(view.controlsReady){
    try{
      view.setOrientation(new Float32Array(applied?transform.slice(0,3).flatMap(row=>row.slice(0,3)):identityOrientation));
    }catch(error){
      view.setOrientation(new Float32Array(identityOrientation));
      applied=false;assemblyAxes=false;control.disabled=true;
      activity("Assembly orientation: "+String(error));
    }
  }
  control.setAttribute("aria-pressed",String(applied));
  updateScaleLabel();
  invalidate();
}
function updateScaleLabel(){
  const frame=stages[0]?.frame??stages[1]?.frame??stages[2]?.frame;
  $("scale").textContent=frame?"Body extent "+mm(frame.span_mm)+($("assemblyAxes").getAttribute("aria-pressed")==="true"?" · assembly axes":""):"";
}
$("assemblyAxes").onclick=()=>{assemblyAxes=!assemblyAxes;updateOrientation();};

const pathKey=path=>path?.join("/")??"";
const samePath=(left,right)=>pathKey(left)===pathKey(right);
function visibleStage(panel) { return panel === 1 && featureStage ? featureStage : stages[panel]; }
function nativeControls() {
  const button = $("nativeReset");
  button.hidden = !featureStage;
  button.disabled = busy || !nativeReady;
  $("nativeMode").textContent=featureStage ? "Isolated node "+featureStage.preview_node+" · Intermediate" : "STEP B-rep → constructive CAD";
}
function setBusy(value) {
  busy=value;$("cancel").disabled=!busy;$("run").disabled=busy||!currentBody;$("body").disabled=busy||!doc?.bodies.length;nativeControls();if(detail)renderSelection();
  $("exportReport").disabled=busy||!comparisonBody||!stages.some(Boolean);
  if(!busy)requestSourceRecord();
}
function resetStages() {
  diagnostics.clear();expandedGraphPaths.clear();pendingGraphReplay=undefined;stages=[null,null,null];renderErrors=[null,null,null];comparisonOptions=null;comparisonBody=null;$("exportReport").disabled=true;featureStage=null;nativeReady=false;nativeControls();renderer?.clear();
  for(let i=0;i<3;i++){state(i,"idle");renderStats(i);}
  runPhase="idle";activePanel=null;runError=null;replayIssue=null;replayPending=false;
  clearSelection();renderRecoveryLists();renderDiagnostics(true);$("scale").textContent="";invalidate();
}
function resetDocument() {
  doc=null;entities=new Map();incoming=new Map();sourceRoots=[];currentBody=null;expanded=new Set();treeLimit=800;
  replaceAssembly([]);assemblyExpanded=new Set();currentOccurrence=null;assemblyAxes=true;setSourceMode("step",false);$("search").value="";$("sourceTabs").hidden=true;updateOrientation();
  $("entityCount").textContent="—";$("body").replaceChildren(el("option",null,"Reading document…"));
  $("bodymeta").textContent="";$("tree").replaceChildren(el("div","empty-note","Parsing original STEP structure…"));
  resetStages();
}
function newWorker() {
  worker?.terminate();if(detail)detail.recordPending=false;nativeReady=false;pendingGraphReplay=undefined;nativeControls();
  const current=new Worker(new URL("./worker.js",import.meta.url),{type:"module"});
  worker=current;
  current.onmessage=({data})=>{if(worker===current)onWorker(data);};
  current.onerror=e=>{if(worker!==current)return;workerFailed("Worker error: "+e.message);};
}
async function openFile(input) {
  documentIntent++;file=input;const token=++request;pendingBody=null;reopening=false;newWorker();resetDocument();setBusy(true);
  $("filename").textContent=input.name;$("filemeta").textContent=n(input.size/1024)+" KiB · Local STEP";
  $("welcome").hidden=true;activity("Reading STEP document…");
  try {await gpuReady;const bytes=await input.arrayBuffer();if(token!==request)return;worker.postMessage({type:"open",request:token,bytes},[bytes]);}
  catch(error){activity(String(error));setBusy(false);}
}
const examplesReady=fetch("./examples/index.json").then(response=>{
  if(!response.ok)throw Error("Example manifest unavailable");
  return response.json();
}).then(examples=>{
  const picker=$("sample");
  for(const entry of examples){
    const option=el("option",null,entry.title);option.value=entry.file;picker.append(option);
  }
  picker.disabled=false;
  return examples;
}).catch(error=>{activity(String(error));return [];});
async function openSample(name) {
  const intent=++documentIntent;
  try {
    const examples=await examplesReady;
    const entry=name?examples.find(item=>item.file===name):examples[0];
    if(!entry)throw Error("Example unavailable");
    if(intent!==documentIntent)return;
    activity("Loading "+entry.title+"…");
    const res=await fetch("./examples/"+entry.file);if(!res.ok)throw Error("Example download failed");
    const blob=await res.blob();
    if(intent===documentIntent)await openFile(new File([blob],"Example · "+entry.title+".step"));
  }catch(error){if(intent===documentIntent)activity(String(error));}
}
function validInputs(){
  const tolerance=Number($("tol").value),chord=Number($("chord").value);
  if(!Number.isFinite(tolerance)||tolerance<Number($("tol").min)||!Number.isFinite(chord)||chord<Number($("chord").min)){activity("Enter finite tolerances at or above the displayed minimum in millimetres");return null;}
  const deviationSamples=$("deviation").checked?Number($("samples").value):0;
  if($("deviation").checked&&(!Number.isInteger(deviationSamples)||deviationSamples<1||deviationSamples>1048576)){
    activity("Choose a sample count between 1 and 1048576");return null;
  }
  return {tolerance,chord,deviationSamples};
}
$("deviation").onchange=()=>{$("sampleBudget").hidden=!$("deviation").checked;};
function runComparison() {
  const options=validInputs();if(!currentBody||!options)return false;
  const token=++request;resetStages();comparisonOptions=options;comparisonBody={...currentBody};setBusy(true);
  for(let i=0;i<3;i++)state(i,"queued");
  runPhase="running";activePanel=null;
  activity("Starting comparison for "+currentBody.key);renderDiagnostics(true);
  worker.postMessage({type:"run",request:token,section:currentBody.section,id:currentBody.id,...options});
  return true;
}
async function cancel() {
  if(!file)return;
  const body=currentBody?.key;
  if(runPhase==="running"){runPhase="cancelled";activePanel=null;}
  if(replayPending){replayIssue="Replay cancelled; rerun comparison to replay or restore geometry.";replayPending=false;}
  renderDiagnostics();
  const token=++request;newWorker();setBusy(true);pendingBody=body;reopening=true;
  activity("Computation cancelled · Reopening source index");
  for(let i=0;i<3;i++)if(!stages[i])state(i,"idle","Cancelled");
  try{const bytes=await file.arrayBuffer();if(token!==request)return;worker.postMessage({type:"open",request:token,bytes},[bytes]);}
  catch(error){activity(String(error));setBusy(false);}
}
function previewNode(path) {
  if(busy||!nativeReady)return;
  if(detail)detail.recordPending=false;
  const token=++request;
  activeGraphReplay=path;replayPending=true;replayIssue=null;setBusy(true);renderDiagnostics();
  worker.postMessage({type:"preview",request:token,path});
}
// Only the latest graph intent survives a busy worker. Null denotes the
// final solid; undefined means there is no queued selection.
function replayMatchesSelection(path){
  return !!detail?.nodePath && (pendingGraphReplay===undefined||samePath(pendingGraphReplay,path)) && samePath(detail.nodePath,path??[stages[1]?.root]);
}
function flushGraphReplay(){
  if(busy||!nativeReady||pendingGraphReplay===undefined)return;
  const path=pendingGraphReplay;pendingGraphReplay=undefined;
  if(!samePath(path,featureStage?.preview_path??null))previewNode(path);
}
$("nativeReset").onclick=()=>{
  const root=stages[1]?.nodes.find(node=>node.id===stages[1].root);
  if(root)pickNode(root,[root.id]);
};
function workerFailed(message) {
  pendingGraphReplay=undefined;
  if(runPhase==="running"){runPhase="failed";activePanel=null;}
  if(replayPending){replayIssue=message;replayPending=false;}
  else runError=message;
  activity(message);setBusy(false);renderDiagnostics();
}
function onWorker(data) {
  if(data.request!==request)return;
  switch(data.type) {
    case "document": {
      doc=data.summary;entities=new Map(doc.entities.map(e=>[e.key,e]));
      replaceAssembly(doc.assemblies??[]);
      $("sourceTabs").hidden=!assemblyMeta.roots.length&&!assemblyMeta.notes.length;
      const hasUsages=assemblyMeta.has_usages;
      if(!reopening){
        assemblyExpanded=new Set(assemblyMeta.roots);
        setSourceMode(hasUsages?"assembly":"step",false);
      }
      incoming=new Map();
      for(const e of doc.entities)for(const child of e.references){
        if(!incoming.has(child))incoming.set(child,[]);
        incoming.get(child).push(e.key);
      }
      $("entityCount").textContent=n(doc.entities.length);
      $("filemeta").textContent=n(doc.bytes/1024)+" KiB · "+n(doc.bodies.length)+" solids · "+ms(doc.parse_ms)+" parse";
      sourceRoots=doc.entities.filter(e=>e.kinds.some(k=>k==="PRODUCT"||k==="SHAPE_DEFINITION_REPRESENTATION"||k==="NEXT_ASSEMBLY_USAGE_OCCURRENCE"));
      const bodyOptions=document.createDocumentFragment();
      for(const b of doc.bodies){const option=el("option",null,b.key+" "+(entities.get(b.key)?.label??""));option.value=b.key;bodyOptions.append(option);}
      $("body").replaceChildren(bodyOptions);
      const wasCancelled=reopening;reopening=false;
      currentBody=doc.bodies.find(b=>b.key===pendingBody)||doc.bodies[0]||null;pendingBody=null;
      if(currentBody){$("body").value=currentBody.key;expanded.add(currentBody.key);}
      bodyMeta();renderTree();setBusy(false);
      if(!currentBody){activity("No supported manifold solid in this document; STEP graph remains available");return;}
      if(wasCancelled)activity("Cancelled · Run comparison to restart");else runComparison();
      break;
    }
    case "working":activePanel=data.panel;state(data.panel,"working");activity(titles[data.panel]+" · Computing in WASM worker");break;
    case "stage": {
      diagnostics.set_stage(data.panel,data.diagnostics);stages[data.panel]=data.info;
      if(data.panel===1){featureStage=null;nativeReady=data.info.root!=null;nativeControls();}
      state(data.panel,data.info.status);
      if(renderer){
        try{renderer.set_mesh(data.panel,data.vertices,data.groups,data.info.groups.length);}
        catch(error){renderErrors[data.panel]=String(error);state(data.panel,"error","GPU error");gpuError(error);}
      }
      updateScaleLabel();
      if(data.panel===0&&detail?.occurrence)detail.parameters.center_in_root_mm=occurrenceCenter(detail.occurrence,data.info.frame);
      renderStats(data.panel);renderRecoveryLists();applySelection();invalidate();break;
    }
    case "entity-record": {
      if(data.selection!==entitySelection||detail?.entityKey!==data.key)break;
      detail.recordPending=false;
      detail.record=data.text??null;
      detail.recordError=data.error??null;
      renderSelection();
      break;
    }
    case "feature-working":activity("Replaying constructive node · Computing in WASM worker");break;
    case "feature": {
      // Never publish an earlier occurrence after a newer graph or evidence
      // selection. The old geometry stays in its own frame until replay ends.
      if(!replayMatchesSelection(data.info.preview_path??null))break;
      if(!data.info.triangles){replayIssue=data.info.notes.join(" · ") || "No solid geometry for this node";activity(replayIssue);break;}
      try { renderer?.set_mesh(1,data.vertices,data.groups,data.info.groups.length); }
      catch(error){gpuError(error);replayIssue="Feature upload failed: "+String(error);activity(replayIssue);break;}
      featureStage=data.info.preview_node==null?null:data.info;
      if(featureStage)diagnostics.set_replay(data.diagnostics);
      else{diagnostics.set_stage(1,data.diagnostics);stages[1]=data.info;renderErrors[1]=null;}
      state(1,data.info.status,featureStage?(data.info.status==="partial"?"Partial replay":"Intermediate"):undefined);
      nativeControls();renderStats(1);renderRecoveryLists();applySelection();invalidate();
      activity(featureStage?"Intermediate replay · Final body proof does not apply":"Full recovered solid restored");
      break;
    }
    case "feature-error":if(replayMatchesSelection(activeGraphReplay)){replayIssue=data.error;activity("Feature replay: "+data.error);}break;
    case "feature-done": {
      const superseded=!replayMatchesSelection(activeGraphReplay);
      activeGraphReplay=undefined;replayPending=false;setBusy(false);flushGraphReplay();
      if(superseded&&!busy)activity(featureStage?"Selection changed · Intermediate replay retained":"Full recovered solid restored");
      break;
    }
    case "stage-error":diagnostics.set_failure(data.panel,data.error);stages[data.panel]={status:"error",notes:[data.error],groups:[],nodes:[]};state(data.panel,"error");renderStats(data.panel);renderRecoveryLists();applySelection();break;
    case "done":runPhase="finished";activePanel=null;setBusy(false);activity("Comparison finished · Select geometry or a source entity to inspect correspondence");flushGraphReplay();break;
    case "error":workerFailed("Error: "+data.error);if(!doc)$("tree").replaceChildren(el("div","note",data.error));break;
  }
  if(data.type!=="entity-record")renderDiagnostics();
}
function bodyMeta(){
  const root=$("bodymeta");
  root.replaceChildren();
  if(!currentBody){root.textContent="No manifold solid";return;}
  root.append(el("div",null,"Source uncertainty: "+mm(currentBody.uncertainty_mm)+" · body-local frame"));
  if(currentOccurrence?.body===currentBody.key){
    const label=el("button","occurrence-context",currentOccurrence.label);
    label.title="Inspect selected assembly occurrence";label.onclick=()=>inspectOccurrence(currentOccurrence);
    root.append(label);
  }
  updateOrientation();
}
$("body").onchange=()=>{
  currentBody=doc.bodies.find(b=>b.key===$("body").value)||null;
  currentOccurrence=null;updateOrientation();
  expanded=new Set(currentBody?[currentBody.key]:[]);bodyMeta();renderTree();if(!runComparison())resetStages();
};
$("run").onclick=runComparison;$("cancel").onclick=cancel;
$("exportReport").onclick=()=>{
  if(busy||!comparisonBody||!comparisonOptions)return;
  const report={
    schema:"monstertruck-recovery-comparison-v3",
    viewport_failure:viewportFailure,viewport_camera:view.camera,
    execution:JSON.parse(diagnostics.execution(diagnosticContext())),
    source:{name:file?.name??null,bytes:doc?.bytes??null,encoding:doc?.encoding??null,body:comparisonBody},
    settings:{tessellation_mm:comparisonOptions.tolerance,mesh_chord_budget_mm:comparisonOptions.chord,deviation_samples_per_direction:comparisonOptions.deviationSamples},
    stages:stages.map((info,panel)=>({panel:titles[panel],info,render_error:renderErrors[panel]})),
    intermediate_preview:featureStage,
    assembly_occurrence:currentOccurrence?.body===comparisonBody.key?{
      ...currentOccurrence,
      displayed_in_assembly_axes:$("assemblyAxes").getAttribute("aria-pressed")==="true",
      center_in_root_mm:occurrenceCenter(currentOccurrence,stages[0]?.frame),
    }:null,
  };
  const url=URL.createObjectURL(new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
  const link=el("a");link.href=url;link.download="recovery-"+comparisonBody.section+"-"+comparisonBody.id+".json";
  document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
};
for(const id of ["open","welcomeOpen"])$(id).onclick=()=>$("file").click();
$("welcomeSample").onclick=()=>openSample();
$("sample").onchange=()=>{const name=$("sample").value;$("sample").value="";if(name)void openSample(name);};
installFileDrop({mode:"step",input:$("file"),open:openFile,onError:activity});

function closure(keys) {
  const seen=new Set(),pending=[...keys];
  while(pending.length){const key=pending.pop();if(seen.has(key))continue;seen.add(key);for(const ref of entities.get(key)?.references??[])if(!seen.has(ref))pending.push(ref);}
  return seen;
}
function relatedSourceEntities(keys) {
  const result=closure(keys);
  const visited=new Set(),pending=[...keys];
  while(pending.length){
    const ref=pending.pop();if(visited.has(ref))continue;visited.add(ref);
    const node=entities.get(ref);
    if(node?.kinds.some(k=>k==="ADVANCED_FACE"||k==="FACE_SURFACE"||k==="ORIENTED_FACE"))result.add(ref);
    for(const parent of incoming.get(ref)??[])if(!visited.has(parent))pending.push(parent);
  }
  return result;
}
function pickEntity(key) {
  const e=entities.get(key);if(!e)return;
  pendingGraphReplay=undefined;
  showInspector(false);
  selected=relatedSourceEntities([key]);selectedWhole=selected.has(currentBody?.key);
  detail={entityKey:key,label:e.kinds.join(" + "),sources:[key],description:e.label||"",refs:e.references};entitySelection++;applySelection();requestSourceRecord();
}
function featureEvidence(keys) {
  // A body ID is context, not a local face correspondence for a feature.
  const local=keys.filter(key=>key!==currentBody?.key);
  const result=relatedSourceEntities(local);
  for(const key of keys)if(key!==currentBody?.key)result.add(key);
  return result;
}
function requestSourceRecord() {
  if(busy||!detail?.entityKey||detail.recordPending||detail.record!=null||detail.recordError)return;
  const entry=entities.get(detail.entityKey);
  if(!entry||!worker)return;
  detail.recordPending=true;
  worker.postMessage({type:"inspect",request,selection:entitySelection,key:entry.key,section:entry.section,id:entry.id});
}
function pickGroup(panel,id){
  const g=visibleStage(panel)?.groups.find(g=>g.id===id);if(!g)return;
  pendingGraphReplay=undefined;
  showInspector(false);
  selectedWhole=!(panel===1&&featureStage)&&g.sources.includes(currentBody?.key);
  selected=panel===1&&featureStage?featureEvidence(g.sources):new Set(g.sources);detail={groupStage:visibleStage(panel),groupId:id,label:g.label,kind:g.kind,sources:g.sources,description:g.diagnostic||"",faces:g.faces,polygons:g.polygons,inputPolygons:g.input_polygons,surfaceArea:g.surface_area_mm2,parameters:g.parameters};applySelection();
}
function pickNode(node,path) {
  showInspector(false);
  $("selection").scrollTop=0;
  selectedWhole=path.length===1;
  selected=selectedWhole?new Set(node.sources):featureEvidence(node.sources);detail={nodeId:node.id,nodePath:path,label:node.label,kind:node.proof,sources:node.sources,description:node.residual_mm==null?"":"Maximum residual: "+mm(node.residual_mm),parameters:node.parameters};applySelection();
  pendingGraphReplay=selectedWhole?null:path;
  flushGraphReplay();
}
function clearSelection(){pendingGraphReplay=undefined;selected.clear();selectedWhole=false;detail=null;applySelection();}
$("clear").onclick=clearSelection;
function groupSelected(g,panel){
  // The graph selects evaluated node geometry, not a set of authored IDs.
  if(panel===1&&detail?.nodeId!=null){
    return samePath(detail.nodePath,featureStage?.preview_path??[stages[1]?.root]);
  }
  return selectedWhole||(detail&&detail.groupStage===visibleStage(panel)?detail.groupId===g.id:g.sources.some(key=>selected.has(key)));
}
function applySelection(){
  let count=0;
  for(let i=0;i<3;i++) {
    const ids=(visibleStage(i)?.groups??[]).filter(g=>groupSelected(g,i)).map(g=>g.id);
    count+=ids.length;renderer?.select(i,new Uint32Array(ids));
  }
  $("selectionCount").textContent=detail? n(count)+" groups · "+n(selected.size)+" references":"No selection";
  renderSelection();updateSelectionRows();updateAssemblySelection();invalidate();
}
function updateSelectionRows(){
  for(const row of $("tree").querySelectorAll("[data-entity-key]")){
    row.classList.toggle("selected",selected.has(row.dataset.entityKey));
  }
  for(const panel of [1,2]){
    const state=recoveryLists[panel];
    if(state.linked){filterRecoveryRows(panel,false);continue;}
    const nodes=stages[1]?.nodes??[];
    const groups=visibleStage(panel)?.groups??[];
    for(const row of state.root.querySelectorAll("[data-node-id]")){
      const node=nodes[Number(row.dataset.nodeId)];
      const isSelected=!!node&&nodeSelected(node,row.dataset.nodePath);
      row.classList.toggle("selected",isSelected);row.setAttribute("aria-pressed",String(isSelected));
    }
    for(const row of state.root.querySelectorAll("[data-group-id]")){
      const group=groups[Number(row.dataset.groupId)-1];
      row.classList.toggle("selected",!!group&&groupSelected(group,panel));
    }
  }
}
function entityRef(key) {
  const b=el("button","ref",key);
  b.onclick=()=>{if(entities.has(key)){setSourceMode("step",false);expanded.add(key);pickEntity(key);$("search").value=key;treeLimit=800;renderTree();}};
  return b;
}
function renderSelection(){
  const root=$("selection");root.replaceChildren();
  if(!detail){
    root.textContent="Select a face, recovered region, or source entity.";

    return;
  }
  root.append(el("strong",null,detail.label));
  if(detail.nodePath) {
    const button=el("button","ref","Isolate this node");
    button.disabled=busy||!nativeReady;button.onclick=()=>previewNode(detail.nodePath);
    root.append(button);
  }
  const sketchNode=detail.nodeId??(featureStage&&detail.groupStage===featureStage?featureStage.preview_node:null);
  const sketches=profileSketchesForNode(stages[1]?.nodes??[],sketchNode);
  if(sketches.length)root.append(renderProfileSketches(sketches));
  if(detail.kind)root.append(el("p",null,detail.kind));
  if(detail.description)root.append(el("p",null,detail.description));
  if(detail.entityKey){
    const disclosure=el("details","parameters");disclosure.open=true;
    disclosure.append(el("summary",null,"Authored Part 21 record"));
    if(detail.record!=null){
      const pre=el("pre","source-record",detail.record);
      disclosure.append(pre);
      const copy=el("button","ref","Copy record");
      copy.onclick=async()=>{try{await navigator.clipboard.writeText(detail.record);activity("Source record copied");}catch(error){activity("Clipboard: "+String(error));}};
      disclosure.append(copy,el("p","small","Canonical reconstruction · original values, not original whitespace."));
    }else disclosure.append(el("p",null,detail.recordError??(busy?"Available when recovery is idle":"Loading source record…")));
    root.append(disclosure);
  }
  if(detail.faces!=null)root.append(el("p",null,n(detail.faces)+" faces · "+n(detail.polygons)+" render polygons"));
  if(detail.surfaceArea!=null)root.append(el("p",null,"Rendered surface area: "+detail.surfaceArea.toPrecision(6)+" mm²"));
  if(detail.inputPolygons!=null)root.append(el("p",null,n(detail.inputPolygons)+" contributing input polygons"));
  if(detail.parameters){
    const disclosure=el("details","parameters");disclosure.open=true;
    disclosure.append(el("summary",null,detail.parameters.failed_contacts?"Carrier and failure evidence":"Physical parameters"),el("pre",null,JSON.stringify(detail.parameters,null,2)));
    root.append(disclosure);
  }
  if(detail.sources.length){root.append(el("p",null,"Authored source references"));for(const key of detail.sources)root.append(entityRef(key));}
  if(detail.refs?.length){root.append(el("p",null,"Outgoing references"));for(const key of detail.refs.slice(0,100))root.append(entityRef(key));}
  if(!detail.sources.length)root.append(el("p",null,"No authored correspondence is available."));
}
function row(entry,depth,path,cycle){
  const r=el("div","tree-row");r.dataset.entityKey=entry.key;
  r.style.paddingLeft=(4+Math.min(depth,18)*12)+"px";r.classList.toggle("selected",selected.has(entry.key));
  const arrow=el("button","arrow",cycle?"↻":entry.references.length?(expanded.has(path)?"▾":"▸"):"·");
  arrow.tabIndex=entry.references.length&&!cycle?0:-1;arrow.disabled=cycle||!entry.references.length;
  arrow.setAttribute("aria-label",expanded.has(path)?"Collapse references":"Expand references");
  arrow.onclick=e=>{e.stopPropagation();if(expanded.has(path))expanded.delete(path);else expanded.add(path);renderTree();};
  r.append(arrow,el("span","id","#"+entry.id),el("span","entity-type",entry.kinds.join(" + ")+(entry.label?" · "+entry.label:"")));
  r.title=entry.key+" "+entry.kinds.join(" + ");r.onclick=()=>pickEntity(entry.key);r.tabIndex=0;
  r.onkeydown=e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();pickEntity(entry.key);}};
  return r;
}
function setSourceMode(mode,redraw=true){
  sourceMode=mode;
  $("stepMode").setAttribute("aria-pressed",String(mode==="step"));
  $("assemblyMode").setAttribute("aria-pressed",String(mode==="assembly"));
  $("all").hidden=mode==="assembly";
  $("search").placeholder=mode==="assembly"?"Find part, occurrence, #ID…":"Search entities, #IDs…";
  if(redraw){$("search").value="";treeLimit=800;renderTree();}
}
$("stepMode").onclick=()=>setSourceMode("step");
$("assemblyMode").onclick=()=>setSourceMode("assembly");
function occurrenceCenter(info,frame){
  if(!info.transform_mm||!frame)return null;
  return JSON.parse(assembly.center_in_root(JSON.stringify(info.path),info.body??undefined,Float64Array.from(frame.center_mm)));
}
function inspectOccurrence(info){
  pendingGraphReplay=undefined;
  const refs=[...new Set([...info.path,info.product,info.representation,...(info.body?[info.body]:[])])];
  selected=new Set(refs);
  selectedWhole=info.body===currentBody?.key;
  detail={occurrence:info,label:info.label,kind:info.body?"Solid occurrence · definition-space geometry":"Assembly product",
    description:info.diagnostics.length?info.diagnostics.join(" · "):"Child-to-root placement. All comparisons are centered on the solid; assembly axes change orientation only.",
    sources:refs,parameters:{root:info.root,body:info.body,child_to_root_mm:info.transform_mm,center_in_root_mm:occurrenceCenter(info,info.body===comparisonBody?.key?stages[0]?.frame:null)}};
  applySelection();updateAssemblySelection();
}
function selectOccurrence(row){
  const body=row.select_body;
  const info=JSON.parse(assembly.occurrence(JSON.stringify(row.path),body??undefined));
  if(!info)return;
  if(body){
    if(busy)return;
    const next=doc.bodies.find(candidate=>candidate.key===body);
    if(!next)return;
    const changed=currentBody?.key!==next.key;
    currentBody=next;currentOccurrence=info;
    $("body").value=body;expanded=new Set([body]);bodyMeta();
    if(changed||!comparisonBody||comparisonBody.key!==body){
      if(!runComparison())resetStages();
    }
  }else if(!assemblyExpanded.has(row.path_key)){
    assemblyExpanded.add(row.path_key);renderTree();
  }
  inspectOccurrence(info);
}
function updateAssemblySelection(){
  if(sourceMode!=="assembly")return;
  const path=currentOccurrence?.path.join("/");
  for(const row of $("tree").querySelectorAll("[data-occurrence-path]")){
    row.classList.toggle("selected",!!path&&(row.dataset.occurrencePath===path||row.dataset.occurrencePath===path+"/"+currentOccurrence.body));
  }
}
function renderAssemblyTree(){
  const root=$("tree"),scroll=root.scrollTop,query=$("search").value.trim().toLowerCase();
  const result=JSON.parse(assembly.rows(JSON.stringify([...assemblyExpanded]),query,treeLimit)),fragment=document.createDocumentFragment();
  for(const item of result.rows){
    const r=el("div","tree-row assembly-row");
    r.dataset.occurrencePath=item.path_key;
    if(item.body)r.dataset.bodyKey=item.body;
    r.style.paddingLeft=(4+Math.min(item.depth,18)*12)+"px";
    const expandable=item.expandable;
    const open=assemblyExpanded.has(item.path_key);
    const arrow=el("button","arrow",expandable?(open||query?"▾":"▸"):"·");
    arrow.disabled=!expandable;arrow.tabIndex=expandable?0:-1;
    arrow.setAttribute("aria-label",open?"Collapse assembly":"Expand assembly");
    arrow.onclick=e=>{e.stopPropagation();if(open)assemblyExpanded.delete(item.path_key);else assemblyExpanded.add(item.path_key);renderTree();};
    r.append(arrow,el("span","id",item.id),el("span","entity-type",item.label));
    r.title=item.title;
    r.tabIndex=0;r.onclick=()=>selectOccurrence(item);
    r.onkeydown=e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();selectOccurrence(item);}};
    fragment.append(r);
  }
  if(result.more){const more=el("button","tree-more","Show more occurrences");more.onclick=()=>{treeLimit+=800;renderTree();};fragment.append(more);}
  for(const note of assemblyMeta.notes)fragment.append(el("div","note",note));
  if(!result.rows.length&&!assemblyMeta.notes.length)fragment.append(el("div","empty-note","No matching assembly products"));
  root.replaceChildren(fragment);root.scrollTop=scroll;updateAssemblySelection();
}
function renderTree(){
  if(!doc)return;
  if(sourceMode==="assembly"){renderAssemblyTree();return;}
  const root=$("tree"),scroll=root.scrollTop,query=$("search").value.trim().toLowerCase();
  // Iterate lazily: rendering the first 800 matches need not scan or allocate
  // the remainder of a large STEP document's matching entities.
  function* candidates(){
    if(query){
      for(const e of doc.entities)if((e.key+" "+e.kinds.join(" ")+" "+(e.label??"")).toLowerCase().includes(query))yield e;
    }else if(showAll||!currentBody){yield* doc.entities;}
    else{yield entities.get(currentBody.key);yield* sourceRoots;}
  }
  const fragment=document.createDocumentFragment();let count=0,truncated=false;
  const visit=(entry,depth,path,ancestors)=>{
    if(!entry)return;
    if(count>=treeLimit){truncated=true;return;}
    const cycle=ancestors.has(entry.key);fragment.append(row(entry,depth,path,cycle));count++;
    if(cycle||!expanded.has(path))return;
    if(depth>=64){fragment.append(el("div","empty-note","Further references available through search"));return;}
    const next=new Set(ancestors);next.add(entry.key);
    for(const [i,key] of entry.references.entries()){if(count>=treeLimit){truncated=true;break;}visit(entities.get(key),depth+1,path+"/"+i+":"+key,next);}
  };
  for(const e of candidates()){if(count>=treeLimit){truncated=true;break;}if(e)visit(e,0,e.key,new Set());}
  if(truncated){const more=el("button","tree-more","Show more entities");more.onclick=()=>{treeLimit+=800;renderTree();};fragment.append(more);}
  if(!count)fragment.append(el("div","empty-note","No matching entities"));
  root.replaceChildren(fragment);root.scrollTop=scroll;
}
$("search").oninput=()=>{treeLimit=800;renderTree();};
$("all").onclick=()=>{showAll=!showAll;$("all").classList.toggle("active",showAll);treeLimit=800;renderTree();};
function renderStats(panel){
  const root=$("stats").children[panel],s=visibleStage(panel);root.replaceChildren();
  const valid=s?.status&&s.status!=="error";
  const deviation=s?.surface_deviation;
  const sourceArea=stages[0]?.surface_area_mm2;
  const comparable=panel!==0&&!(panel===1&&featureStage)&&s?.status==="complete"&&stages[0]?.status==="complete"&&sourceArea>0;
  const areaTip=comparable? "Difference from source tessellation: "+((s.surface_area_mm2/sourceArea-1)*100).toPrecision(4)+"%":"Area of emitted f64 triangles, not exact analytic surface area.";
  const reference=panel===0&&s?.deviation_reference_ms!=null;
  const max=deviation?Math.max(deviation.source_to_result.sampled_max_mm,deviation.result_to_source.sampled_max_mm):null;
  const rms=deviation?Math.hypot(deviation.source_to_result.rms_mm,deviation.result_to_source.rms_mm)/Math.SQRT2:null;
  const distanceTip=deviation?
    deviation.source_to_result.samples+" samples each direction · source → result: RMS "+mm(deviation.source_to_result.rms_mm)+", max "+mm(deviation.source_to_result.sampled_max_mm)+" · result → source: RMS "+mm(deviation.result_to_source.rms_mm)+", max "+mm(deviation.result_to_source.sampled_max_mm)+" · measurement "+ms(deviation.elapsed_ms)+". Sampled estimates, not a certified maximum.":
    reference?"Reference index built in "+ms(s.deviation_reference_ms):"Enable sampling and rerun. Incomplete geometry and intermediate replays do not receive full-body deviation estimates.";
  const rows=[
    ["Triangles",n(s?.triangles)],["Faces",n(s?.topology_faces)],["Recovery time",ms(s?.elapsed_ms)],
    ["Surface area",valid?s.surface_area_mm2.toPrecision(6)+" mm²":"—",areaTip],
    ["Sampled max",reference?"Reference":max==null?"—":mm(max),distanceTip],
    ["Sampled RMS",reference?"Reference":rms==null?"—":mm(rms),distanceTip]
  ];
  if(panel===0)rows.push(["STEP faces",valid?n(s.groups.length):"—"],["Skipped triangles",n(s?.degenerate_triangles)],["Reference index",ms(s?.deviation_reference_ms)]);
  if(panel===1)rows.push(featureStage?["Replay node",n(s.preview_node)]:["CAD nodes",valid?n(s.nodes.length):"—"],["Boundary proof",featureStage?"Not applicable":valid?(s.native_boundary_verified?"Verified":"Unverified"):"—"],featureStage?["Replay faces",n(s?.topology_faces)]:["Matched faces",s?.native_correspondence_faces==null?"—":n(s.native_correspondence_faces)+" / "+n(s.topology_faces),"Faces participating in the certified oriented-carrier correspondence. A group can contain multiple faces on either side."]);
  if(panel===2)rows.push(["Regions",valid?n(s.groups.length):"—"],["Input coverage",s?.input_polygons?n(100*s.covered_polygons/s.input_polygons)+"%":"—"],["Measurement",ms(deviation?.elapsed_ms)]);
  for(const [label,value,description] of rows){
    const item=el("div","metric");
    item.dataset.metric=label;item.title=description||value;
    item.append(el("small",null,label),el("strong",null,value));
    root.append(item);
  }
}
for(let i=0;i<3;i++)renderStats(i);
function nodeSelected(node,key){
  if(detail?.nodePath)return pathKey(detail.nodePath)===key;
  if(featureStage&&detail?.groupStage===featureStage)return pathKey(featureStage.preview_path)===key;
  return selectedWhole||node.sources.some(key=>selected.has(key));
}
function recoveryRowSelected(row,panel){
  if(row.node)return nodeSelected(row.node,row.pathKey);
  if(row.group)return groupSelected(row.group,panel);
  return false;
}
function renderRecoveryRow(row,panel){
  if(row.heading||row.empty)return el("div",row.heading?"virtual-heading":"virtual-empty",row.label);
  if(row.expandPath){
    const button=el("button","list-row virtual-row graph-disclosure",row.label);
    button.style.paddingLeft=(6+Math.min(row.depth,14)*10)+"px";
    button.setAttribute("aria-expanded",String(expandedGraphPaths.has(row.expandPath)));
    button.onclick=()=>{
      if(expandedGraphPaths.has(row.expandPath))expandedGraphPaths.delete(row.expandPath);
      else expandedGraphPaths.add(row.expandPath);
      recoveryLists[1].rows=buildRecoveryRows(1);
      filterRecoveryRows(1,false);
    };
    return button;
  }
  const button=el("button","list-row virtual-row");
  button.title=row.description||row.label;
  button.classList.toggle("selected",recoveryRowSelected(row,panel));
  if(row.node){
    button.dataset.nodeId=String(row.node.id);
    button.dataset.nodePath=row.pathKey;
    button.setAttribute("aria-pressed",String(nodeSelected(row.node,row.pathKey)));
    button.style.paddingLeft=(6+Math.min(row.depth,14)*10)+"px";
    button.onclick=()=>pickNode(row.node,row.path);
  }else if(row.group){
    button.dataset.groupId=String(row.group.id);
    button.onclick=()=>pickGroup(panel,row.group.id);
  }else{
    button.onclick=()=>{
      pendingGraphReplay=undefined;selected.clear();selectedWhole=false;
      detail={label:"Recovery diagnostic",kind:titles[panel],description:row.description,sources:[]};
      applySelection();
    };
  }
  button.append(el("span","virtual-label",row.label),el("span","secondary"+(row.warning?" warn":""),row.secondary??""));
  return button;
}
function buildRecoveryRows(panel){
  const stage=stages[panel];
  if(!stage)return [{empty:true,label:panel===1?"Native recovery nodes appear here.":"Mesh recovery regions appear here."}];
  const rows=[];
  if(panel===1){
    const nodes=new Map(stage.nodes.map(node=>[node.id,node]));
    const seen=new Set(),pending=stage.root==null?[]:[[stage.root]];
    while(pending.length){
      const path=pending.pop(),id=path.at(-1),depth=path.length-1,node=nodes.get(id);
      if(!node)continue;
      const key=pathKey(path),repeated=seen.has(id);seen.add(id);
      rows.push({node,path,pathKey:key,depth,label:(repeated?"↪ ":"")+node.label,secondary:node.proof??"node "+id,sources:node.sources});
      const open=!repeated||expandedGraphPaths.has(key);
      if(repeated&&node.children.length)rows.push({expandPath:key,depth:depth+1,label:open?"▾ Collapse shared subtree":"▸ Expand shared subtree"});
      if(open)for(let i=node.children.length-1;i>=0;i--)pending.push([...path,node.children[i]]);
    }
    if(!featureStage&&stage.groups.length)rows.push({heading:true,label:"Native boundary groups ("+n(stage.groups.length)+")"});
  }
  if(panel!==1||!featureStage){
    const groups=panel===2?[...stage.groups].sort((a,b)=>
      Number(!!b.diagnostic)-Number(!!a.diagnostic)||(b.input_polygons??0)-(a.input_polygons??0)):stage.groups;
    for(const group of groups){
      rows.push({group,label:group.label,secondary:panel===1?(group.sources.length?"Certified":"Local"):(group.diagnostic?"Unresolved · "+n(group.input_polygons??0):n(group.faces)+" faces"),
        sources:group.sources,description:group.diagnostic??group.kind,warning:!!group.diagnostic});
    }
  }
  for(const note of [...(stage.notes??[]),...(panel===1?featureStage?.notes??[]:[])]){
    rows.push({label:note,description:note,secondary:"Diagnostic",warning:true});
  }
  if(!rows.length)rows.push({empty:true,label:"No recovered geometry."});
  return rows;
}
const recoveryLists=[null,...[[1,"constructive","nativeSearch","nativeLinked"],[2,"regions","meshSearch","meshLinked"]].map(([panel,id,search,linked])=>{
  const root=$(id);
  const state={root,search:$(search),button:$(linked),linked:false,rows:[],stage:undefined,feature:undefined};
  state.view=new VirtualRows(root,row=>renderRecoveryRow(row,panel));
  state.search.oninput=()=>filterRecoveryRows(panel,true);
  state.button.onclick=()=>{
    state.linked=!state.linked;state.button.setAttribute("aria-pressed",String(state.linked));
    filterRecoveryRows(panel,true);
  };
  return state;
})];
function filterRecoveryRows(panel,resetScroll){
  const state=recoveryLists[panel],query=state.search.value.trim().toLowerCase();
  let rows=state.rows;
  if(query||state.linked){
    rows=rows.filter(row=>!row.heading&&!row.empty
      &&(!state.linked||recoveryRowSelected(row,panel))
      &&(!query||[row.label,row.secondary,row.description].some(text=>text?.toLowerCase().includes(query))
        ||row.sources?.some(key=>key.toLowerCase().includes(query))));
  }
  if(!rows.length)rows=[{empty:true,label:state.linked?"No linked recovery rows":"No matching recovery rows"}];
  state.view.setRows(rows,resetScroll);
}
function renderRecoveryLists(){
  for(const panel of [1,2]){
    const state=recoveryLists[panel],stage=stages[panel],feature=panel===1?featureStage:null;
    if(state.stage===stage&&state.feature===feature)continue;
    const newStage=state.stage!==stage;
    state.stage=stage;state.feature=feature;
    state.rows=buildRecoveryRows(panel);
    filterRecoveryRows(panel,newStage);
  }
}
renderRecoveryLists();

const diagnosticTitles=[...titles,"Intermediate replay","Worker","Viewport"];
let diagnosticRows=[],visibleDiagnostics=[],selectedDiagnostic=null;
const diagnosticView=new VirtualRows($("diagnosticList"),row=>{
  if(row.empty)return el("div","virtual-empty",row.message);
  const button=el("button","list-row virtual-row");
  button.title=row.message;
  button.append(el("span","virtual-label",row.label?row.label+": "+row.message:row.message),
    el("span","secondary",row.input_polygons!=null?n(row.input_polygons)+" polygons":diagnosticTitles[row.panel]));
  button.onclick=()=>showDiagnostic(row);
  return button;
});
function showDiagnostic(row){
  selectedDiagnostic=row;
  const root=$("diagnosticDetail");root.replaceChildren();
  root.append(el("strong",null,diagnosticTitles[row.panel]+" · "+row.kind));
  if(row.label)root.append(el("p",null,row.label));
  root.append(el("p","diagnostic-message",row.message));
  if(row.input_polygons!=null)root.append(el("p",null,n(row.input_polygons)+" affected input polygons"));
  if(row.parameters){
    const disclosure=el("details","parameters");disclosure.open=true;
    disclosure.append(el("summary",null,"Measured carrier evidence"),el("pre",null,JSON.stringify(row.parameters,null,2)));
    root.append(disclosure);
  }
  for(const key of row.sources??[]){
    const button=entityRef(key),navigate=button.onclick;
    button.onclick=()=>{showInspector(false);navigate();};root.append(button);
  }
  if(row.group!=null&&(row.panel!==1||!featureStage)){
    const button=el("button","ref","Inspect region");
    button.onclick=()=>{showInspector(false);pickGroup(row.panel===3?1:row.panel,row.group);};
    root.append(button);
  }
}
function showInspector(diagnostics){
  $("evidenceTab").setAttribute("aria-pressed",String(!diagnostics));
  $("diagnosticsTab").setAttribute("aria-pressed",String(diagnostics));
  $("evidenceView").hidden=diagnostics;$("diagnosticsView").hidden=!diagnostics;
}
$("evidenceTab").onclick=()=>showInspector(false);
$("diagnosticsTab").onclick=()=>showInspector(true);
function clearDiagnosticSelection(){
  selectedDiagnostic=null;
  $("diagnosticDetail").textContent="Select a diagnostic for its full message and source references.";
}
function applyDiagnosticFilter(resetScroll=true){
  visibleDiagnostics=Array.from(diagnostics.filter(diagnosticPanel(),$("diagnosticSearch").value),index=>diagnosticRows[index]);
  if(selectedDiagnostic&&!visibleDiagnostics.includes(selectedDiagnostic))clearDiagnosticSelection();
  diagnosticView.setRows(visibleDiagnostics.length?visibleDiagnostics:[{empty:true,message:diagnosticRows.length?"No matching diagnostics":"No diagnostic messages"}],resetScroll);
  $("copyDiagnostics").disabled=!visibleDiagnostics.length;
}
$("diagnosticStage").onchange=()=>applyDiagnosticFilter();
$("diagnosticSearch").oninput=()=>applyDiagnosticFilter();
$("copyDiagnostics").onclick=async()=>{
  const text=diagnostics.copy_filtered(diagnosticPanel(),$("diagnosticSearch").value);
  try{await navigator.clipboard.writeText(text);activity("Filtered diagnostics copied");}
  catch(error){activity("Clipboard: "+String(error));}
};
function renderDiagnostics(reset=false){
  if(reset){
    $("diagnosticSearch").value="";$("diagnosticStage").value="all";clearDiagnosticSelection();
  }
  const snapshot=JSON.parse(diagnostics.update(diagnosticContext())),execution=snapshot.execution;
  for(const panel of execution.stages.keys()){
    const root=$("paneOverlay").children[panel].querySelector(".pane-notice");
    const notice=snapshot.notices[panel];
    root.hidden=!notice;
    root.replaceChildren();
    if(notice)root.append(el("strong",null,notice.title),el("span",null,notice.message));
  }
  const summary=$("runSummary");summary.replaceChildren();
  const outcome=el("strong",null,({idle:"No comparison",running:"Comparison running",finished:"Comparison finished",cancelled:"Comparison cancelled",failed:"Comparison failed"})[runPhase]);
  outcome.dataset.phase=runPhase;summary.append(outcome);
  for(const [panel,status] of execution.stages.entries()){
    const item=el("span","run-stage",["Source","Native","Mesh"][panel]+": "+status);
    item.dataset.outcome=status;summary.append(item);
  }
  if(replayPending)summary.append(el("span","run-stage","Replay running"));
  if(comparisonOptions){
    const settings=comparisonOptions;
    summary.append(el("span","run-settings","Executed: "+mm(settings.tolerance)+" tessellation · "+mm(settings.chord)+" chord · "+n(settings.deviationSamples)+" samples/direction"));
  }
  diagnosticRows=snapshot.rows;
  if(selectedDiagnostic){
    const index=diagnostics.find_row(JSON.stringify(selectedDiagnostic));
    if(index!=null)showDiagnostic(diagnosticRows[index]);
    else clearDiagnosticSelection();
  }
  $("diagnosticCount").textContent=n(diagnosticRows.length);
  applyDiagnosticFilter(reset);
}
renderDiagnostics(true);
