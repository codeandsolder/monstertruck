import {installFileDrop} from "./file-drop.js";
import {inspectionView} from "./viewport.js";
import {VirtualRows} from "./virtual-list.js";
import {demoAsset} from "./lod-demo.js";
const $=id=>document.getElementById(id);
const fmt=new Intl.NumberFormat(undefined,{maximumFractionDigits:2});
const n=v=>v==null?"—":fmt.format(v);
const precise=v=>v==null?"—":Number(v).toPrecision(4);
const el=(tag,cls,value)=>{const item=document.createElement(tag);if(cls)item.className=cls;if(value!=null)item.textContent=value;return item;};
let worker=null,request=0,file=null,summary=null,busy=false,selected=0,stages=[null,null,null],settings=null,rerun=false,completed=false,renderErrors=[null,null,null];
const activity=value=>{$("activity").textContent=value;};
const gpuError=error=>{$("viewportError").hidden=false;$("viewportError").textContent="WebGPU: "+String(error);};
const view=inspectionView({
  canvas:$("canvas"),viewport:$("viewport"),viewTabs:$("viewTabs"),paneHeads:$("paneHeads"),panels:[
    {title:"Source geometry",subtitle:"Original authored vertices"},
    {title:"Monstertruck LOD",subtitle:"Index-only tiers",subtitleId:"currentMode"},
    {title:"External baseline",subtitle:"Historical whole-mesh LOD",subtitleId:"baseline"}
  ],
  paneOverlay:$("paneOverlay"),stats:$("stats"),wire:$("wire"),fit:$("fit"),
  onPick:(_panel,id)=>selectInstance(id),onError:gpuError,onRestored:()=>{$("viewportError").hidden=true;},
  onReady:renderer=>{activity(renderer?"WebGPU ready · Open an asset":"Geometry statistics available; GPU initialization failed");}
});
function state(panel,value,label){const node=$("status"+panel);node.dataset.state=value;node.textContent=label??value;}
function controls(){
  $("run").disabled=busy||!file;$("cancel").disabled=!busy;
  $("exportReport").disabled=busy||!completed||!summary||!stages.every(Boolean);
  for(const id of ["planar","mode","extent","budget","tier","measure"])$(id).disabled=busy;
}
function reset(){
  summary=null;stages=[null,null,null];selected=0;settings=null;completed=false;renderErrors=[null,null,null];view.renderer?.clear();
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
  const budget=Number($("budget").value),extent=2**Number($("extent").value);
  if(!Number.isFinite(budget)||budget<0||!Number.isFinite(extent)||extent<=0){activity("Enter finite nonnegative error and positive extent.");return null;}
  return {planar:$("planar").checked,extent,budget,samples:$("measure").checked?2048:0,ordinal:$("mode").value==="tier"?Number($("tier").value):null};
}
function labels(){
  $("extentLabel").textContent=n(2**Number($("extent").value))+" px";
  $("tierLabel").textContent=$("tier").value;
  $("tierSetting").hidden=$("mode").value!=="tier";
  $("budgetSetting").hidden=$("mode").value==="tier";
}
async function openFile(input,planar=null){
  const token=++request;
  newWorker();file=input;reset();busy=true;controls();
  $("filename").textContent=input.name;$("filemeta").textContent=n(input.size/1024)+" KiB · Local asset";
  $("welcome").hidden=true;$("viewportError").hidden=true;activity("Reading immutable mesh definitions…");
  try{
    await view.ready;
    const bytes=await input.arrayBuffer();if(token!==request)return;
    // The exported KSP policy is vessel; static public demo opts in explicitly.
    if(planar!=null)$("planar").checked=planar;
    settings=readSettings();if(!settings)throw Error("Invalid settings");
    worker.postMessage({type:"open",request:token,bytes,...settings,panels:[0,1,2]},[bytes]);
  }catch(error){if(token===request){activity(String(error));busy=false;controls();}}
}
function update(){
  if(!file)return;
  if(busy){rerun=true;return;}
  if(!summary){void openFile(file,$("planar").checked);return;}
  const next=readSettings();if(!next)return;
  const bake=next.planar!==summary.planar;
  settings=next;busy=true;completed=false;controls();
  worker.postMessage({type:bake?"bake":"cut",request:++request,...settings,panels:stages[0]?[1,2]:[0,1,2]});
}
function onWorker(data){
  switch(data.type){
    case "baking":activity("Baking reusable LOD catalogues…");break;
    case "summary":{
      summary=data.summary;
      $("filemeta").textContent=n(summary.unique_meshes)+" unique meshes · "+n(summary.instances.length)+" instances · "+n(summary.bake_ms)+" ms bake";
      $("meshCount").textContent=n(summary.unique_meshes);$("instanceCount").textContent=n(summary.instances.length);
      $("baseline").textContent=summary.external_backend;
      $("currentMode").textContent=summary.planar?"Exact planar + numeric tiers":"Numeric index-only tiers";
      $("policyNote").textContent=summary.policy==="vessel"?"KSP vessel policy preserves alpha-tested and tiny meshes. Exact planar prepass is experimental for vessels.":"Static geometry policy. Exact planar prepass certifies geometry and interpolated attributes before numeric simplification.";
      let max=0;for(const i of summary.instances)max=Math.max(max,i.current.length,i.external.length);
      $("tier").max=String(max);labels();filterInstances();renderSelection();break;
    }
    case "working":state(data.panel,"working","Running");activity("Building comparison cut…");break;
    case "stage":
      stages[data.panel]=data.info;renderErrors[data.panel]=null;
      try{view.renderer?.set_mesh(data.panel,data.vertices,data.groups,summary.instances.length);state(data.panel,"complete","Complete");}
      catch(error){renderErrors[data.panel]=String(error);state(data.panel,"error","GPU error");gpuError(error);}
      renderStats(data.panel);applySelection();view.invalidate();break;
    case "done":
      busy=false;completed=true;controls();activity("Comparison finished · Select a part to inspect every tier");
      if(rerun){rerun=false;update();}break;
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
  if(panel!==0&&settings?.samples)root.append(metric("Sampled RMS",precise(stage.sampled_rms_m)+" m"),metric("Sampled max",precise(stage.sampled_max_m)+" m"),metric("Cut + sampling",n(stage.elapsed_ms)+" ms"));
}
const rows=new VirtualRows($("instances"),instance=>{
  const button=el("button","tree-row virtual-row");
  button.dataset.instance=String(instance.id);
  button.classList.toggle("selected",selected===instance.id);
  button.append(el("span","id","#"+instance.id),el("span","instance-label","Part "+(instance.part+1)+" · "+instance.material+" · "+n(instance.source_triangles)+" tris"));
  button.onclick=()=>selectInstance(instance.id);return button;
});
function filterInstances(){
  const query=$("search").value.trim().toLowerCase();
  rows.setRows((summary?.instances??[]).filter(i=>[i.id,i.part+1,i.mesh,i.material].join(" ").toLowerCase().includes(query)),true);
}
function selectInstance(id){selected=id;applySelection();}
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
  const fields={Part:instance.part+1,"Mesh definition":instance.mesh,"Submesh":instance.submesh,"Material":instance.material,"Source triangles":n(instance.source_triangles),"Instance scale bound":precise(instance.scale)};
  const dl=el("dl");for(const [key,value] of Object.entries(fields))dl.append(el("dt",null,key),el("dd",null,value));root.append(dl);
  for(const [panel,key,id] of [[1,"current","currentTiers"],[2,"external","externalTiers"]]){
    const target=$(id),chosen=stages[panel]?.selected.find(i=>i.id===selected)?.tier;
    const levels=[{triangles:instance.source_triangles,error_m:0},...instance[key]];
    levels.forEach((level,i)=>{
      const row=el("button","list-row tier-row"+(i===chosen?" selected":""));
      row.append(el("span",null,"LOD "+i),el("span",null,n(level.triangles)+" tris"),el("span",null,precise(level.error_m)+" m"));
      row.onclick=()=>{if(busy)return;$("mode").value="tier";$("tier").value=String(i);labels();update();};target.append(row);
    });
  }
}
$("search").oninput=filterInstances;
$("clear").onclick=()=>selectInstance(0);
for(const id of ["extent","tier"])$(id).oninput=labels;
for(const id of ["extent","tier","budget","mode","measure","planar"])$(id).onchange=()=>{labels();update();};
$("run").onclick=update;
$("cancel").onclick=()=>{++request;worker?.terminate();worker=null;busy=false;summary=null;rerun=false;controls();activity("Cancelled · Update comparison to reopen the asset");};
for(const id of ["open","welcomeOpen"])$(id).onclick=()=>$("file").click();

function sample(){void openFile(new File([JSON.stringify(demoAsset())],"Procedural tank and panels.lod.json",{type:"application/json"}),true);}
for(const id of ["sample","welcomeSample"]){$(id).disabled=false;$(id).onclick=sample;}
installFileDrop({mode:"lod",input:$("file"),open:input=>openFile(input,false),onError:activity});
$("exportReport").onclick=()=>{
  if(busy||!completed||!summary||!stages.every(Boolean))return;
  const report={schema:"monstertruck-lod-report-v1",summary,settings,stages:stages.map((info,panel)=>({info,render_error:renderErrors[panel]}))};
  const link=el("a");const url=URL.createObjectURL(new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
  link.href=url;link.download="lod-comparison.json";document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
};
labels();controls();
