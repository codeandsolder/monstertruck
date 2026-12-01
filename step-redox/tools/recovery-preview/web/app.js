import initViewport, {create_viewport} from "./pkg/viewport/yarugc_inspection_web.js";
const $ = id => document.getElementById(id);
const fmt = new Intl.NumberFormat(undefined, {maximumFractionDigits:2});
const n = value => value == null ? "—" : fmt.format(value);
const mm = value => value == null ? "unknown" : Number(value).toPrecision(4) + " mm";
const ms = value => value == null ? "—" : value < 1000 ? n(value)+" ms" : n(value/1000)+" s";
const titles = ["Original tessellation","Native recovery","Mesh recovery"];
const canvas = $("canvas");
let renderer = null, scheduled = false, drawFailed = false;
let camera = {yaw:0.65,pitch:0.5,zoom:1.35,x:0,y:0};
let wireframe = false, active = matchMedia("(max-width:720px)").matches ? 0 : -1;
let worker = null, request = 0, file = null, doc = null, entities = new Map(), incoming = new Map(), currentBody = null;
let featureStage = null, nativeReady = false;
let stages = [null,null,null], busy = false, pendingBody = null, reopening = false;
let selected = new Set(), selectedWhole = false, detail = null;
let expanded = new Set(), showAll = false, treeLimit = 800;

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
function invalidate() {
  if(scheduled || !renderer) return;
  scheduled = true;
  requestAnimationFrame(() => {
    scheduled = false;
    const rect=canvas.getBoundingClientRect();
    const dpr=Math.min(devicePixelRatio || 1,2);
    const w=Math.max(1,Math.round(rect.width*dpr)),h=Math.max(1,Math.round(rect.height*dpr));
    if(canvas.width!==w) canvas.width=w;
    if(canvas.height!==h) canvas.height=h;
    try {
      renderer.render(w,h,new Float32Array([camera.yaw,camera.pitch,camera.zoom,camera.x,camera.y]),wireframe,active);
      if(drawFailed) { $("viewportError").hidden=true; drawFailed=false; }
    } catch(error) { drawFailed=true;gpuError(error); }
  });
}
async function gpu() {
  try {
    await initViewport();
    renderer=await create_viewport(canvas,3);
    invalidate();
    activity("WebGPU ready · Open a STEP document");
  } catch(error) { gpuError(error);activity("Geometry inspection available; WebGPU initialization failed"); }
}
new ResizeObserver(invalidate).observe($("viewport"));
const gpuReady = gpu();
function setView(index) {
  active=index;
  for(const id of ["paneHeads","paneOverlay","stats"]) {
    $(id).classList.toggle("single",active>=0);
    for(const node of $(id).children) node.hidden=active>=0 && Number(node.dataset.panel)!==active;
  }
  for(const b of $("viewTabs").children) b.classList.toggle("active",Number(b.dataset.view)===active);
  invalidate();
}
setView(active);
$("viewTabs").onclick=e=>{const b=e.target.closest("[data-view]");if(b)setView(Number(b.dataset.view));};
$("wire").onclick=()=>{wireframe=!wireframe;$("wire").setAttribute("aria-pressed",String(wireframe));invalidate();};
$("fit").onclick=()=>{camera={yaw:0.65,pitch:0.5,zoom:1.35,x:0,y:0};invalidate();};

let drag=null;
function panelPosition(event) {
  const r=canvas.getBoundingClientRect();
  const x=event.clientX-r.left,y=event.clientY-r.top;
  const count=active>=0?1:3;
  const width=r.width/count;
  const column=Math.max(0,Math.min(count-1,Math.floor(x/width)));
  return {panel:active>=0?active:column,aspect:width/r.height,px:(x-column*width)/width*2-1,py:1-y/r.height*2,width,height:r.height};
}
canvas.addEventListener("pointerdown",e=>{
  if(e.button!==0 && e.button!==2)return;
  drag={id:e.pointerId,x:e.clientX,y:e.clientY,startX:e.clientX,startY:e.clientY,pan:e.shiftKey||e.button===2};
  canvas.setPointerCapture(e.pointerId);canvas.classList.add("dragging");
});
canvas.addEventListener("pointermove",e=>{
  if(!drag||drag.id!==e.pointerId)return;
  const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;
  if(drag.pan){const p=panelPosition(e);camera.x+=2*dx/p.width;camera.y-=2*dy/p.height;}
  else {camera.yaw+=dx*0.008;camera.pitch=Math.max(-1.55,Math.min(1.55,camera.pitch+dy*0.008));}
  invalidate();
});
canvas.addEventListener("pointerup",e=>{
  if(!drag||drag.id!==e.pointerId)return;
  const click=!drag.pan && Math.hypot(e.clientX-drag.startX,e.clientY-drag.startY)<4;
  drag=null;canvas.classList.remove("dragging");
  if(click&&renderer){const p=panelPosition(e);const group=renderer.pick(p.panel,p.aspect,p.px,p.py,new Float32Array([camera.yaw,camera.pitch,camera.zoom,camera.x,camera.y]));if(group)pickGroup(p.panel,group);else clearSelection();}
});
canvas.addEventListener("pointercancel",()=>{drag=null;canvas.classList.remove("dragging");});
canvas.addEventListener("contextmenu",e=>e.preventDefault());
canvas.addEventListener("wheel",e=>{e.preventDefault();camera.zoom=Math.max(.08,Math.min(100,camera.zoom*Math.exp(-e.deltaY*.0015)));invalidate();},{passive:false});

function visibleStage(panel) { return panel === 1 && featureStage ? featureStage : stages[panel]; }
function nativeControls() {
  const button = $("nativeReset");
  button.hidden = !featureStage;
  button.disabled = busy || !nativeReady;
  $("nativeMode").textContent=featureStage ? "Isolated node "+featureStage.preview_node+" · Intermediate" : "STEP B-rep → constructive CAD";
}
function setBusy(value) {
  busy=value;$("cancel").disabled=!busy;$("run").disabled=busy||!currentBody;$("body").disabled=busy||!doc?.bodies.length;nativeControls();if(detail)renderSelection();
}
function resetStages() {
  stages=[null,null,null];featureStage=null;nativeReady=false;nativeControls();renderer?.clear();
  for(let i=0;i<3;i++){state(i,"idle");renderStats(i);}
  clearSelection();renderRecoveryLists();$("scale").textContent="";invalidate();
}
function resetDocument() {
  doc=null;entities=new Map();incoming=new Map();currentBody=null;expanded=new Set();treeLimit=800;
  $("entityCount").textContent="—";$("body").replaceChildren(el("option",null,"Reading document…"));
  $("bodymeta").textContent="";$("tree").replaceChildren(el("div","empty-note","Parsing original STEP structure…"));
  resetStages();
}
function newWorker() {
  worker?.terminate();nativeReady=false;nativeControls();
  worker=new Worker(new URL("./worker.js",import.meta.url),{type:"module"});
  worker.onmessage=({data})=>onWorker(data);
  worker.onerror=e=>{activity("Worker error: "+e.message);setBusy(false);};
}
async function openFile(input) {
  file=input;const token=++request;pendingBody=null;reopening=false;newWorker();resetDocument();setBusy(true);
  $("filename").textContent=input.name;$("filemeta").textContent=n(input.size/1024)+" KiB · Local STEP";
  $("welcome").hidden=true;activity("Reading STEP document…");
  try {await gpuReady;const bytes=await input.arrayBuffer();if(token!==request)return;worker.postMessage({type:"open",request:token,bytes},[bytes]);}
  catch(error){activity(String(error));setBusy(false);}
}
async function openSample() {
  try {
    activity("Loading example…");
    const res=await fetch("./examples/box.step");if(!res.ok)throw Error("Example download failed");
    await openFile(new File([await res.blob()],"Example · box.step"));
  }catch(error){activity(String(error));}
}
function validInputs(){
  const tolerance=Number($("tol").value),chord=Number($("chord").value);
  if(!Number.isFinite(tolerance)||tolerance<=0||!Number.isFinite(chord)||chord<=0){activity("Enter positive finite tolerances in millimetres");return null;}
  return {tolerance,chord};
}
function runComparison() {
  const options=validInputs();if(!currentBody||!options)return;
  const token=++request;resetStages();setBusy(true);
  for(let i=0;i<3;i++)state(i,"queued");
  activity("Starting comparison for "+currentBody.key);
  worker.postMessage({type:"run",request:token,section:currentBody.section,id:currentBody.id,...options});
}
async function cancel() {
  if(!file)return;
  const body=currentBody?.key;
  const token=++request;newWorker();setBusy(true);pendingBody=body;reopening=true;
  activity("Computation cancelled · Reopening source index");
  for(let i=0;i<3;i++)if(!stages[i])state(i,"idle","Cancelled");
  try{const bytes=await file.arrayBuffer();if(token!==request)return;worker.postMessage({type:"open",request:token,bytes},[bytes]);}
  catch(error){activity(String(error));setBusy(false);}
}
function previewNode(node) {
  if(busy||!nativeReady)return;
  const token=++request;
  setBusy(true);
  worker.postMessage({type:"preview",request:token,node});
}
$("nativeReset").onclick=()=>previewNode(null);
function onWorker(data) {
  if(data.request!==request)return;
  switch(data.type) {
    case "document": {
      doc=data.summary;entities=new Map(doc.entities.map(e=>[e.key,e]));
      incoming=new Map();
      for(const e of doc.entities)for(const child of e.references){
        if(!incoming.has(child))incoming.set(child,[]);
        incoming.get(child).push(e.key);
      }
      $("entityCount").textContent=n(doc.entities.length);
      $("filemeta").textContent=n(doc.bytes/1024)+" KiB · "+n(doc.bodies.length)+" solids · "+ms(doc.parse_ms)+" parse";
      $("body").replaceChildren(...doc.bodies.map(b=>{const option=el("option",null,b.key+" "+(entities.get(b.key)?.label??""));option.value=b.key;return option;}));
      const wasCancelled=reopening;reopening=false;
      currentBody=doc.bodies.find(b=>b.key===pendingBody)||doc.bodies[0]||null;pendingBody=null;
      if(currentBody){$("body").value=currentBody.key;expanded.add(currentBody.key);}
      bodyMeta();renderTree();setBusy(false);
      if(!currentBody){activity("No supported manifold solid in this document; STEP graph remains available");return;}
      if(wasCancelled)activity("Cancelled · Run comparison to restart");else runComparison();
      break;
    }
    case "working":state(data.panel,"working");activity(titles[data.panel]+" · Computing in WASM worker");break;
    case "stage": {
      stages[data.panel]=data.info;
      if(data.panel===1){featureStage=null;nativeReady=data.info.root!=null;nativeControls();}
      state(data.panel,data.info.status);
      if(renderer){
        try{renderer.set_mesh(data.panel,data.vertices,data.groups,data.info.groups.length);}
        catch(error){state(data.panel,"error","GPU error");gpuError(error);}
      }
      $("scale").textContent="Body extent "+mm(data.info.frame.span_mm);
      renderStats(data.panel);renderRecoveryLists();applySelection();invalidate();break;
    }
    case "feature-working":activity("Replaying constructive node · Computing in WASM worker");break;
    case "feature": {
      if(!data.info.triangles){activity(data.info.notes.join(" · ") || "No solid geometry for this node");break;}
      try { renderer?.set_mesh(1,data.vertices,data.groups,data.info.groups.length); }
      catch(error){gpuError(error);activity("Feature upload failed: "+String(error));break;}
      featureStage=data.info.preview_node==null?null:data.info;
      if(!featureStage)stages[1]=data.info;
      state(1,data.info.status,featureStage?(data.info.status==="partial"?"Partial replay":"Intermediate"):undefined);
      nativeControls();renderStats(1);applySelection();invalidate();
      activity(featureStage?"Intermediate replay · Final body proof does not apply":"Full recovered solid restored");
      break;
    }
    case "feature-error":activity("Feature replay: "+data.error);break;
    case "feature-done":setBusy(false);break;
    case "stage-error":stages[data.panel]={status:"error",notes:[data.error],groups:[],nodes:[]};state(data.panel,"error");renderStats(data.panel);renderRecoveryLists();break;
    case "done":setBusy(false);activity("Comparison finished · Select geometry or a source entity to inspect correspondence");break;
    case "error":setBusy(false);activity("Error: "+data.error);$("tree").replaceChildren(el("div","note",data.error));break;
  }
}
function bodyMeta(){
  $("bodymeta").textContent=currentBody?"Source uncertainty: "+mm(currentBody.uncertainty_mm)+" · body-local frame":"No manifold solid";
}
$("body").onchange=()=>{
  currentBody=doc.bodies.find(b=>b.key===$("body").value)||null;
  expanded=new Set(currentBody?[currentBody.key]:[]);bodyMeta();renderTree();runComparison();
};
$("run").onclick=runComparison;$("cancel").onclick=cancel;
for(const id of ["open","welcomeOpen"])$(id).onclick=()=>$("file").click();
for(const id of ["sample","welcomeSample"])$(id).onclick=openSample;
$("file").onchange=()=>{const f=$("file").files[0];if(f)void openFile(f);$("file").value="";};
let dragDepth=0;
document.addEventListener("dragenter",e=>{if(!e.dataTransfer?.types.includes("Files"))return;e.preventDefault();dragDepth++;document.body.classList.add("drop-active");});
document.addEventListener("dragover",e=>{if(e.dataTransfer?.types.includes("Files"))e.preventDefault();});
document.addEventListener("dragleave",()=>{if(--dragDepth<=0){dragDepth=0;document.body.classList.remove("drop-active");}});
document.addEventListener("drop",e=>{e.preventDefault();dragDepth=0;document.body.classList.remove("drop-active");const f=e.dataTransfer?.files[0];if(f)void openFile(f);});

function closure(keys) {
  const seen=new Set(),pending=[...keys];
  while(pending.length){const key=pending.pop();if(seen.has(key))continue;seen.add(key);for(const ref of entities.get(key)?.references??[])if(!seen.has(ref))pending.push(ref);}
  return seen;
}
function pickEntity(key) {
  const e=entities.get(key);if(!e)return;
  selected=closure([key]);selectedWhole=selected.has(currentBody?.key);
  // An authored edge, surface, or point may be shared by multiple faces.
  // Walk only incoming references of the explicitly selected entity; do not
  // spread to other faces just because its descendants share a vertex.
  const visited=new Set(),pending=[key];
  while(pending.length){
    const ref=pending.pop();if(visited.has(ref))continue;visited.add(ref);
    const node=entities.get(ref);
    if(node?.kinds.some(k=>k==="ADVANCED_FACE"||k==="FACE_SURFACE"||k==="ORIENTED_FACE"))selected.add(ref);
    for(const parent of incoming.get(ref)??[])if(!visited.has(parent))pending.push(parent);
  }
  detail={label:e.kinds.join(" + "),sources:[key],description:e.label||"",refs:e.references};applySelection();
}
function pickGroup(panel,id){
  const g=visibleStage(panel)?.groups.find(g=>g.id===id);if(!g)return;
  selectedWhole=!(panel===1&&featureStage)&&g.sources.includes(currentBody?.key);
  selected=new Set(g.sources);detail={label:g.label,kind:g.kind,sources:g.sources,description:g.diagnostic||"",faces:g.faces,polygons:g.polygons,inputPolygons:g.input_polygons,parameters:g.parameters};applySelection();
}
function pickNode(node) {
  selectedWhole=node.id===stages[1]?.root;
  selected=new Set(node.sources);detail={nodeId:node.id,label:node.label,kind:node.proof,sources:node.sources,description:node.residual_mm==null?"":"Maximum residual: "+mm(node.residual_mm),parameters:node.parameters};applySelection();
}
function clearSelection(){selected.clear();selectedWhole=false;detail=null;applySelection();}
$("clear").onclick=clearSelection;
function groupSelected(g){return selectedWhole||g.sources.some(key=>selected.has(key));}
function applySelection(){
  let count=0;
  for(let i=0;i<3;i++) {
    const ids=(visibleStage(i)?.groups??[]).filter(groupSelected).map(g=>g.id);
    count+=ids.length;renderer?.select(i,new Uint32Array(ids));
  }
  $("selectionCount").textContent=detail? n(count)+" groups · "+n(selected.size)+" references":"No selection";
  renderSelection();renderTree();renderRecoveryLists();invalidate();
}
function entityRef(key) {
  const b=el("button","ref",key);
  b.onclick=()=>{if(entities.has(key)){expanded.add(key);pickEntity(key);$("search").value=key;treeLimit=800;renderTree();}};
  return b;
}
function renderSelection(){
  const root=$("selection");root.replaceChildren();
  if(!detail){root.textContent="Select a face, recovered region, or source entity.";return;}
  root.append(el("strong",null,detail.label));
  if(detail.nodeId!=null) {
    const button=el("button","ref","Isolate this node");
    button.disabled=busy||!nativeReady;button.onclick=()=>previewNode(detail.nodeId);
    root.append(button);
  }
  if(detail.kind)root.append(el("p",null,detail.kind));
  if(detail.description)root.append(el("p",null,detail.description));
  if(detail.faces!=null)root.append(el("p",null,n(detail.faces)+" faces · "+n(detail.polygons)+" render polygons"));
  if(detail.inputPolygons!=null)root.append(el("p",null,n(detail.inputPolygons)+" contributing input polygons"));
  if(detail.parameters){
    const disclosure=el("details","parameters");disclosure.open=true;
    disclosure.append(el("summary",null,"Physical parameters"),el("pre",null,JSON.stringify(detail.parameters,null,2)));
    root.append(disclosure);
  }
  if(detail.sources.length){root.append(el("p",null,"Authored source references"));for(const key of detail.sources)root.append(entityRef(key));}
  if(detail.refs?.length){root.append(el("p",null,"Outgoing references"));for(const key of detail.refs.slice(0,100))root.append(entityRef(key));}
  if(!detail.sources.length)root.append(el("p",null,"No authored correspondence is available."));
}
function row(entry,depth,path,cycle){
  const r=el("div","tree-row");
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
function renderTree(){
  if(!doc)return;
  const root=$("tree"),scroll=root.scrollTop,query=$("search").value.trim().toLowerCase();
  const candidates=query?doc.entities.filter(e=>(e.key+" "+e.kinds.join(" ")+" "+(e.label??"")).toLowerCase().includes(query)):
    showAll?doc.entities:currentBody?[entities.get(currentBody.key),...doc.entities.filter(e=>e.kinds.some(k=>k==="PRODUCT"||k==="SHAPE_DEFINITION_REPRESENTATION"||k==="NEXT_ASSEMBLY_USAGE_OCCURRENCE"))].filter(Boolean):doc.entities;
  const fragment=document.createDocumentFragment();let count=0,truncated=false;
  const visit=(entry,depth,path,ancestors)=>{
    if(!entry)return;
    if(count>=treeLimit){truncated=true;return;}
    const cycle=ancestors.has(entry.key);fragment.append(row(entry,depth,path,cycle));count++;
    if(cycle||!expanded.has(path))return;
    if(depth>=64){fragment.append(el("div","empty-note","Further references available through search"));return;}
    const next=new Set(ancestors);next.add(entry.key);
    entry.references.forEach((key,i)=>visit(entities.get(key),depth+1,path+"/"+i+":"+key,next));
  };
  for(const e of candidates){if(count>=treeLimit){truncated=true;break;}visit(e,0,e.key,new Set());}
  if(truncated){const more=el("button","tree-more","Show more entities");more.onclick=()=>{treeLimit+=800;renderTree();};fragment.append(more);}
  if(!count)fragment.append(el("div","empty-note","No matching entities"));
  root.replaceChildren(fragment);root.scrollTop=scroll;
}
$("search").oninput=()=>{treeLimit=800;renderTree();};
$("all").onclick=()=>{showAll=!showAll;$("all").classList.toggle("active",showAll);treeLimit=800;renderTree();};
function renderStats(panel){
  const root=$("stats").children[panel],s=visibleStage(panel);root.replaceChildren();
  const rows=[["Triangles",n(s?.triangles)],["Faces",n(s?.topology_faces)],["Time",ms(s?.elapsed_ms)]];
  if(s?.status && s.status!=="error") {
    if(panel===0)rows.push(["STEP faces",n(s.groups.length)]);
    if(panel===1)rows.push(featureStage?["Replay node",n(s.preview_node)]:["CAD nodes",n(s.nodes.length)],["Boundary proof",featureStage?"Not applicable":s.native_boundary_verified?"Verified":"Unverified"]);
    if(panel===2)rows.push(["Regions",n(s.groups.length)],["Input coverage",s.input_polygons? n(100*s.covered_polygons/s.input_polygons)+"%":"—"]);
  }
  for(const [label,value] of rows){const item=el("div","metric");item.append(el("small",null,label),el("strong",null,value));root.append(item);}
}
for(let i=0;i<3;i++)renderStats(i);
function renderRecoveryLists(){
  const native=$("constructive"),mesh=$("regions");native.replaceChildren();mesh.replaceChildren();
  const ns=stages[1],rs=stages[2];
  if(!ns)native.textContent="Native recovery nodes appear here.";
  else {
    const nodes=new Map(ns.nodes.map(n=>[n.id,n]));
    const seen=new Set();
    function visit(id,depth){
      const node=nodes.get(id);if(!node)return;
      const repeated=seen.has(id);seen.add(id);
      const b=el("button","list-row");b.style.paddingLeft=(6+Math.min(depth,14)*10)+"px";
      b.classList.toggle("selected",detail?.nodeId===node.id||selectedWhole||node.sources.some(k=>selected.has(k)));
      b.append(el("span",null,(repeated?"↪ ":"")+node.label),el("span","secondary",node.proof??"node "+id));b.onclick=()=>pickNode(node);native.append(b);
      if(!repeated)for(const child of node.children)visit(child,depth+1);
    }
    if(ns.root!=null)visit(ns.root,0);
    for(const note of ns.notes??[])native.append(el("p","note",note));
    for(const note of featureStage?.notes??[])native.append(el("p","note",note));
    if(!ns.nodes.length&&!ns.notes.length)native.textContent="No constructive nodes recovered.";
  }
  if(!rs)mesh.textContent="Mesh recovery regions appear here.";
  else {
    for(const g of rs.groups){
      const b=el("button","list-row");b.classList.toggle("selected",groupSelected(g));
      b.append(el("span",null,g.label),el("span","secondary"+(g.diagnostic?" warn":""),g.diagnostic?"Unresolved":n(g.faces)+" faces"));
      b.title=g.diagnostic??g.kind;b.onclick=()=>pickGroup(2,g.id);mesh.append(b);
    }
    for(const note of rs.notes??[])mesh.append(el("p","note",note));
  }
  const original=stages[0];
  if(original?.notes?.length&&!detail){renderSelection();for(const note of original.notes)$("selection").append(el("p","note",note));}
}
