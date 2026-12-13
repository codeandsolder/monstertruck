import {BudgetPlot} from "./lod-budget.js";
import {PolicyEditor} from "./lod-policy.js";
import {installFileDrop} from "./file-drop.js";
import {inspectionView} from "./viewport.js";
import initInspectionModel,{VirtualRows} from "./pkg/model/monstertruck_inspection_model.js";
import initLod,{LodBudgetCatalogue,demo_asset} from "./pkg/lod/monstertruck_lod_preview.js";
await Promise.all([initLod(),initInspectionModel()]);
const $=id=>document.getElementById(id);
const fmt=new Intl.NumberFormat(undefined,{maximumFractionDigits:2});
const n=v=>v==null?"—":fmt.format(v);
const precise=v=>v==null?"—":Number(v).toPrecision(4);
const el=(tag,cls,value)=>{const item=document.createElement(tag);if(cls)item.className=cls;if(value!=null)item.textContent=value;return item;};
let worker=null,request=0,file=null,summary=null,busy=false,selected=0,stages=[null,null,null],settings=null,rerun=false,completed=false,renderErrors=[null,null,null],thresholds=[0],curve=null,curveSignature=null,projectionTimer=null,liveUpdates=0,retainedUpdates=0;
let viewportFailure=null,budgetCatalogue=null;
const activity=value=>{$("activity").textContent=value;};
const gpuError=error=>{$("viewportError").hidden=false;$("viewportError").textContent="WebGPU: "+String(error);};
const view=inspectionView({
  canvas:$("canvas"),viewport:$("viewport"),viewTabs:$("viewTabs"),paneHeads:$("paneHeads"),panels:[
    {title:"Source geometry",subtitle:"Original authored vertices"},
    {title:"Monstertruck LOD",subtitle:"Index-only tiers",subtitleId:"currentMode"},
    {title:"External baseline",subtitle:"Historical whole-mesh LOD",subtitleId:"baseline"}
  ],
  paneOverlay:$("paneOverlay"),stats:$("stats"),wire:$("wire"),fit:$("fit"),settingsButton:$("graphicsSettings"),clear:$("clear"),
  zoomIn:$("zoomIn"),zoomOut:$("zoomOut"),onProjection:projectionChanged,
  onPick:(_panel,id)=>selectInstance(id),onError:gpuError,onRestored:()=>{if(!viewportFailure)$("viewportError").hidden=true;},
  onReady:()=>{activity("WebGPU ready · Open an asset");},
  onUnavailable:message=>{viewportFailure=message;gpuError(message+" · Reopen the app to restore rendering.");}
});
const editor=new PolicyEditor($("policyEditor"),$("policyStatus"),()=>{
  controls();
  $("run").textContent=editor.dirty?"Apply LOD settings":"Apply & compare";
});
const plot=new BudgetPlot($("budgetCurve"),$("budgetCaption"),budget=>applyBudget(budget));
const liveOption=$("mode").querySelector('option[value="live"]');
liveOption.disabled=true;
$("mode").value="budget";
const isLive=()=>$("mode").value==="live";
const extentNow=()=>isLive()?view.projectedExtent:2**Number($("extent").value);
const policyDirty=()=>!!summary&&editor.dirty;
function updateExtentLabel(){
  const extent=extentNow();
  $("extentLabel").textContent=n(extent)+" px";
  $("scale").textContent=isLive()?n(extent)+" px projected":"";
  if(summary)$("modelScale").textContent="Model extent "+precise(summary.frame.span_m)+" m · "+precise(extent/summary.frame.span_m)+" px/m";
}
function projectionChanged(){
  const available=view.projectedExtent!==null;
  const wasDisabled=liveOption.disabled;
  liveOption.disabled=!available;
  if(!available&&isLive()){
    $("mode").value="budget";
    labels();
    if(summary&&!busy)update();
    return;
  }
  if(available&&wasDisabled&&!file){
    $("mode").value="live";
    labels();
  }
  if(!isLive())return;
  updateExtentLabel();
  if(!summary)return;
  // Expensive chart layout is independent of the immediate cut selection.
  // Never apply a stale curve to the newly projected camera.
  plot.setBudget(Number($("budget").value)||0,false);
  $("budgetCaption").textContent="Updating projected error curve…";
  clearTimeout(projectionTimer);
  projectionTimer=setTimeout(()=>{projectionTimer=null;refreshThresholds();controls();},100);
  controls();
  if(!busy)update({liveOnly:true});
}
function applyBudget(budget){
  if(busy||!summary)return;
  if($("mode").value==="tier")$("mode").value="budget";$("budget").value=String(budget);labels();update();
}
function makeCurve(scale,scope){
  const handle=budgetCatalogue.curve(scale,scope);
  return {handle,source:handle.source,points:JSON.parse(handle.points())};
}
function releaseCurves(){
  plot.setCurve(null);
  if(curve&&curve!==curveSignature?.whole)curve.handle.free();
  curveSignature?.whole.handle.free();
  curve=null;curveSignature=null;
}
function releaseCatalogue(){
  releaseCurves();
  budgetCatalogue?.free();budgetCatalogue=null;
}
function refreshThresholds(){
  if(!summary)return;
  const scale=extentNow()/summary.frame.span_m;
  const scope=$("curveScope").value==="selected"&&selected?selected:0;
  if(curveSignature?.summary!==summary||curveSignature.scale!==scale||curveSignature.scope!==scope){
    const previous=curveSignature;
    const reuse=previous?.summary===summary&&previous.scale===scale;
    const whole=reuse?previous.whole:makeCurve(scale,0);
    const next=scope?makeCurve(scale,scope):whole;
    thresholds=whole.points.map(p=>p.error);
    if(curve&&curve!==previous?.whole)curve.handle.free();
    if(!reuse)previous?.whole.handle.free();
    curve=next;
    curveSignature={summary,scale,scope,whole};
    plot.setCurve(curve);
    $("triangleBudget").max=String(curve.source);
    if(previous?.summary!==summary||previous.scope!==scope){
      $("triangleBudget").value=String(Math.max(1,Math.round(curve.source/2)));
      $("triangleBudgetStatus").textContent="";
    }
  }
  const slider=$("budgetSlider");slider.max=String(thresholds.length-1);
  const budget=Number($("budget").value);
  let index=0,hi=thresholds.length;while(index+1<hi){const mid=index+Math.floor((hi-index)/2);if(thresholds[mid]<=budget)index=mid;else hi=mid;}
  slider.value=String(index);
  $("budgetLabel").textContent=thresholds.length+" cuts · "+precise(thresholds.at(-1))+" px max";
  updateExtentLabel();
  plot.setBudget(Number.isFinite(budget)&&budget>=0?budget:0,!busy&&$("mode").value!=="tier");
}
function fitTriangleBudget(panel){
  if(busy||!curve||projectionTimer)return;
  const count=Number($("triangleBudget").value);
  if(!Number.isSafeInteger(count)||count<1){$("triangleBudgetStatus").textContent="Enter a positive integer triangle count.";return;}
  const point=JSON.parse(curve.handle.budget_for(panel==='current'?1:2,count));
  if(!point){
    $("triangleBudgetStatus").textContent="Unreachable with baked tiers. Minimum "+n(curve.points.at(-1)[panel])+" triangles; edit generation targets.";
    return;
  }
  $("triangleBudgetStatus").textContent="First feasible cut: "+n(point[panel])+" tris at "+precise(point.error)+" px.";
  applyBudget(point.error);
}
function state(panel,value,label){const node=$("status"+panel);node.dataset.state=value;node.textContent=label??value;}
function controls(){
  $("run").disabled=busy||!file;$("cancel").disabled=!busy;
  $("exportReport").disabled=busy||!completed||!summary||!stages.every(Boolean)||policyDirty();
  for(const id of ["mode","extent","budget","tier","measure","budgetSlider"])$(id).disabled=busy||!summary;
  $("extent").disabled=busy||!summary||isLive();$("budgetSlider").disabled=busy||!summary||!!projectionTimer;
  editor.setBusy(busy);
  for(const id of ["curveScope","triangleBudget","findCurrent","findExternal"])$(id).disabled=busy||!curve||!!projectionTimer;
  $("curveScope").options[1].disabled=!selected;
  if(!selected)$("curveScope").value="all";
  if(curve&&!projectionTimer)plot.setBudget(Number($("budget").value)||0,!busy&&$("mode").value!=="tier");
}
function reset(){
  clearTimeout(projectionTimer);projectionTimer=null;liveUpdates=0;retainedUpdates=0;rerun=false;
  releaseCatalogue();summary=null;stages=[null,null,null];selected=0;settings=null;$("curveScope").value="all";$("triangleBudget").value="";$("triangleBudgetStatus").textContent="";editor.reset();$("search").value="";$("modelScale").textContent="";$("budgetLabel").textContent="—";completed=false;renderErrors=[null,null,null];view.renderer?.clear();
  for(let i=0;i<3;i++){state(i,"idle","Idle");renderStats(i);}
  filterInstances();renderSelection();view.invalidate();
}
function newWorker(){
  worker?.terminate();
  const current=new Worker(new URL("./lod-worker.js",import.meta.url),{type:"module"});
  worker=current;current.onmessage=({data})=>{if(worker===current&&data.request===request)onWorker(data);};
  current.onerror=e=>{if(worker===current){activity("Worker error: "+e.message);busy=false;controls();}};
}
function readSettings(){
  const budget=Number($("budget").value),extent=extentNow();
  if(!Number.isFinite(budget)||budget<0||!Number.isFinite(extent)||extent<=0){activity("Enter finite nonnegative error and positive extent.");return null;}
  return {mode:$("mode").value,extent,budget,samples:$("measure").checked?2048:0,ordinal:$("mode").value==="tier"?Number($("tier").value):null};
}
function labels(){
  updateExtentLabel();
  $("extent").hidden=isLive();$("liveStatus").hidden=!isLive();
  if(!isLive()){clearTimeout(projectionTimer);projectionTimer=null;$("liveStatus").textContent="";}else showLiveStatus();
  $("tierLabel").textContent=$("tier").value;
  $("tierSetting").hidden=$("mode").value!=="tier";
  $("budgetSetting").hidden=$("mode").value==="tier";$("budgetSliderSetting").hidden=$("mode").value==="tier";refreshThresholds();
}
async function openFile(input,planar=null,config=null){
  const token=++request;
  const newAsset=file!==input;
  if(newAsset){$("mode").value=view.projectedExtent===null?"budget":"live";$("extent").value="9";$("budget").value="1";$("tier").value="0";$("generation").open=false;}
  newWorker();file=input;reset();busy=true;labels();controls();
  $("filename").textContent=input.name;$("filemeta").textContent=n(input.size/1024)+" KiB · Local asset";
  $("welcome").hidden=true;if(!viewportFailure)$("viewportError").hidden=true;activity("Reading immutable mesh definitions…");
  try{
    await view.ready;if(token!==request)return;
    // The sample may have been opened before the WASM controller initialized.
    // Decide the default only once controls are ready, without overriding an
    // existing asset's selected manual mode.
    liveOption.disabled=view.projectedExtent===null;
    if(newAsset){$("mode").value=liveOption.disabled?"budget":"live";labels();}
    const bytes=await input.arrayBuffer();if(token!==request)return;
    // The exported KSP policy is vessel; static public demo opts in explicitly.
    settings=readSettings();if(!settings)throw Error("Invalid settings");
    worker.postMessage({type:"open",request:token,bytes,...settings,planar,config,panels:[0,1,2]},[bytes]);
  }catch(error){if(token===request){activity(String(error));busy=false;controls();}}
}
function showLiveStatus(){
  if(!isLive())return;
  $("liveStatus").textContent="Live · "+liveUpdates+" cut updates · "+retainedUpdates+" unchanged projections (retained GPU geometry)"+(busy?" · updating":"");
}
function update({applyPolicy=false,liveOnly=false}={}){
  if(!file)return;
  if(busy){if(!liveOnly)rerun=true;return;}
  if(!summary){if(!liveOnly)void openFile(file,null,editor.config);return;}
  if(applyPolicy){const invalid=editor.validate();if(invalid){activity(invalid);return;}}
  const next=readSettings();if(!next)return;
  const bake=applyPolicy&&editor.dirty;
  const previous=settings;
  let panels=stages[0]?[1,2]:[0,1,2];
  // Camera movement only selects cuts from the already applied catalogue.
  // Compare exact tier identities, not aggregate triangle counts.
  if(!bake&&isLive()&&completed&&previous?.samples===next.samples&&panels.length===2){
    if(previous.mode==="live"&&previous.extent===next.extent&&previous.budget===next.budget){
      if(applyPolicy){$("run").textContent="Apply & compare";controls();}
      return;
    }
    const scale=next.extent/summary.frame.span_m,changed=[];
    for(const panel of [1,2]){
      const stage=stages[panel];
      const retained=stage&&JSON.parse(budgetCatalogue.reproject(panel,scale,next.budget,JSON.stringify(stage.selected)));
      if(retained){
        for(const [i,error] of retained.errors.entries())stage.selected[i].error_px=error;
        stage.max_error_px=retained.max_error_px;
      }else changed.push(panel);
    }
    settings=next;
    for(const panel of panels)if(!changed.includes(panel))renderStats(panel);
    panels=changed;
    if(!panels.length){
      retainedUpdates++;showLiveStatus();controls();return;
    }
  }
  settings=next;busy=true;completed=false;if(isLive()){liveUpdates++;showLiveStatus();}controls();
  worker.postMessage({type:bake?"bake":"cut",request:++request,...settings,...(bake?{config:editor.config}:{}),panels});
}
function onWorker(data){
  switch(data.type){
    case "defaults":editor.reset(data.defaults,data.defaults);break;
    case "baking":activity("Baking reusable LOD catalogues…");break;
    case "summary":{
      releaseCatalogue();budgetCatalogue=new LodBudgetCatalogue(JSON.stringify(data.summary));summary=data.summary;editor.load(summary);editor.select(summary.instances.find(i=>i.id===selected)?.mesh??null);
      $("filemeta").textContent=n(summary.unique_meshes)+" unique meshes · "+n(summary.instances.length)+" instances · "+n(summary.bake_ms)+" ms bake · "+summary.rebaked_meshes+" rebaked";
      $("meshCount").textContent=n(summary.unique_meshes);$("instanceCount").textContent=n(summary.instances.length);
      $("baseline").textContent=summary.external_backend;
      $("currentMode").textContent=summary.config.cluster?"Cluster DAG · experimental":Object.keys(summary.config.overrides).length?"Custom per-mesh LOD policies":summary.config.default.planar?"Exact planar + numeric tiers":"Numeric index-only tiers";
      $("policyNote").textContent=summary.policy==="vessel"?"Vessel defaults preserve alpha-tested and tiny meshes. Exact planar prepass is experimental for vessels.":"Static geometry defaults enable certified exact planar reduction. Edit generation settings to compare alternatives.";
      let max=0;for(const {mesh} of summary.instances){const definition=summary.mesh_catalogue[mesh];max=Math.max(max,definition.current.length,definition.external.length);}
      $("tier").max=String(max);labels();filterInstances();renderSelection();break;
    }
    case "working":state(data.panel,"working","Running");activity("Building comparison cut…");break;
    case "stage":
      stages[data.panel]=data.info;renderErrors[data.panel]=null;
      try{view.renderer?.set_mesh(data.panel,data.vertices,data.groups,summary.instances.length);state(data.panel,"complete","Complete");}
      catch(error){renderErrors[data.panel]=String(error);state(data.panel,"error","GPU error");gpuError(error);}
      renderStats(data.panel);applySelection();view.invalidate();break;
    case "done":
      busy=false;completed=true;showLiveStatus();controls();$("run").textContent=policyDirty()?"Apply LOD settings":"Apply & compare";activity("Comparison finished · Select a part to inspect every tier");
      if(rerun){rerun=false;update();}
      else if(isLive())update({liveOnly:true});
      break;
    case "error":
      busy=false;controls();activity("Error: "+data.error);break;
  }
}
function metric(label,value){const row=el("div","metric");row.append(el("small",null,label),el("strong",null,value));return row;}
function renderStats(panel){
  const stage=stages[panel],root=$("stats").children[panel];root.replaceChildren();
  if(!stage)return;
  const count=stages[0]?.triangles;
  root.append(metric("Triangles",n(stage.triangles)),metric("Source retained",count?n(100*stage.triangles/count)+"%":"—"),metric("Max reported error",precise(stage.max_error_px)+" px"));
  if(panel===1&&summary?.config.cluster)root.append(metric("Drawn clusters",n(stage.selected_clusters)));
  if(panel!==0&&settings?.samples)root.append(metric("Sampled RMS",precise(stage.sampled_rms_m)+" m"),metric("Sampled max",precise(stage.sampled_max_m)+" m"),metric("Cut + sampling",n(stage.elapsed_ms)+" ms"));
}
const rows=new VirtualRows($("instances"),instance=>{
  const button=el("button","tree-row virtual-row");
  button.dataset.instance=String(instance.id);
  button.classList.toggle("selected",selected===instance.id);
  button.append(el("span","id","#"+instance.id),el("span","instance-label","Part "+(instance.part+1)+" · "+instance.material+" · "+n(summary.mesh_catalogue[instance.mesh].triangles)+" tris"));
  button.onclick=()=>selectInstance(instance.id);return button;
});
function filterInstances(){
  const query=$("search").value.trim().toLowerCase();
  rows.setRows((summary?.instances??[]).filter(i=>[i.id,i.part+1,i.mesh,i.material].join(" ").toLowerCase().includes(query)),true);
}
function selectInstance(id){selected=id;editor.select(summary?.instances.find(i=>i.id===id)?.mesh??null);controls();refreshThresholds();applySelection();}
function applySelection(){
  for(let i=0;i<3;i++)view.renderer?.select(i,new Uint32Array(selected?[selected]:[]));
  for(const row of $("instances").querySelectorAll("[data-instance]"))row.classList.toggle("selected",Number(row.dataset.instance)===selected);
  renderSelection();view.invalidate();
}
function renderSelection(){
  const root=$("selection"),instance=summary?.instances.find(i=>i.id===selected);
  root.replaceChildren();$("currentTiers").replaceChildren();$("externalTiers").replaceChildren();
  $("selectionCount").textContent=instance?"Instance #"+selected:"No instance selected";
  if(!instance){root.textContent="Select geometry or a mesh instance to inspect its complete LOD sequence.";return;}
  const meshInfo=summary.mesh_catalogue[instance.mesh];
  const fields={Part:instance.part+1,"Mesh definition":instance.mesh,"Submesh":instance.submesh,"Material":instance.material,"Source triangles":n(meshInfo.triangles),"Mesh extent":precise(meshInfo.extent_m)+" m","Referenced vertices":n(meshInfo.referenced_vertices),"Shared instances":meshInfo.instances,"Instance scale bound":precise(instance.scale),"Policy":Object.hasOwn(summary.config.overrides,instance.mesh)?"Custom mesh override":"Global defaults"};
  if(meshInfo.cluster)Object.assign(fields,{"Hierarchy depth":meshInfo.cluster.levels,"Stored clusters":n(meshInfo.cluster.clusters),"Hierarchy groups":n(meshInfo.cluster.groups),"Pinned groups":n(meshInfo.cluster.pinned),"Stored triangles":n(meshInfo.cluster.stored_triangles),"Snapped vertices":n(meshInfo.cluster.snapped_vertices),"Max snap displacement":precise(meshInfo.cluster.snap_error_m)+" m"});
  else if(summary.config.cluster)fields["Cluster hierarchy"]="Excluded by generation policy";
  const dl=el("dl");for(const [key,value] of Object.entries(fields))dl.append(el("dt",null,key),el("dd",null,value));root.append(dl);
  for(const [panel,key,id] of [[1,"current","currentTiers"],[2,"external","externalTiers"]]){
    const target=$(id),chosen=stages[panel]?.selected.find(i=>i.id===selected)?.tier;
    const levels=[{triangles:meshInfo.triangles,error_m:0},...meshInfo[key]];
    levels.forEach((level,i)=>{
      const row=el("button","list-row tier-row"+(i===chosen?" selected":""));
      const name=panel===1&&summary.config.cluster?(i===0?"Source":i===1?"Finest":"Cut "+(i-1)):"LOD "+i;
      row.append(el("span",null,name),el("span",null,n(level.triangles)+" tris"+(level.clusters==null?"":" · "+n(level.clusters)+" cl.")),el("span",null,precise(level.error_m)+" m"));
      row.onclick=()=>{if(busy)return;$("mode").value="tier";$("tier").value=String(i);labels();update();};target.append(row);
    });
  }
}
$("search").oninput=filterInstances;
$("clear").onclick=()=>selectInstance(0);
for(const id of ["extent","tier"])$(id).oninput=labels;
for(const id of ["extent","tier","budget","mode","measure"])$(id).onchange=()=>{labels();update();controls();};
$("budgetSlider").oninput=()=>{$("budget").value=String(thresholds[Number($("budgetSlider").value)]??0);refreshThresholds();};
$("budget").oninput=refreshThresholds;
$("curveScope").onchange=refreshThresholds;
$("triangleBudget").oninput=()=>{$("triangleBudgetStatus").textContent="";};
$("findCurrent").onclick=()=>fitTriangleBudget("current");
$("findExternal").onclick=()=>fitTriangleBudget("external");
$("budgetSlider").onchange=()=>update();
$("run").onclick=()=>update({applyPolicy:true});
$("cancel").onclick=()=>{clearTimeout(projectionTimer);projectionTimer=null;++request;worker?.terminate();worker=null;busy=false;releaseCatalogue();summary=null;rerun=false;controls();activity("Cancelled · Update comparison to reopen the asset");};
for(const id of ["open","welcomeOpen"])$(id).onclick=()=>$("file").click();

function sample(){void openFile(new File([demo_asset()],"Procedural tank and panels.lod.json",{type:"application/json"}),true);}
for(const id of ["sample","welcomeSample"]){$(id).disabled=false;$(id).onclick=sample;}
installFileDrop({mode:"lod",input:$("file"),open:input=>openFile(input),onError:activity});
$("exportReport").onclick=()=>{
  if(busy||!completed||!summary||!stages.every(Boolean))return;
  const report={schema:"monstertruck-lod-report-v3",viewport_failure:viewportFailure,viewport_camera:view.camera,summary,settings,stages:stages.map((info,panel)=>({info,render_error:renderErrors[panel]}))};
  const link=el("a");const url=URL.createObjectURL(new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
  link.href=url;link.download="lod-comparison.json";document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
};
labels();controls();
