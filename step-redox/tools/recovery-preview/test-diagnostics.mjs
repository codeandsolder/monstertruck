import assert from "node:assert/strict";
import {collectDiagnostics, emptyPanelNotice, executionSummary, filterDiagnostics} from "./web/diagnostics.js";

const source={status:"complete",notes:["Skipped invalid trim"],groups:[]};
const native={status:"partial",notes:["Unresolved union"],groups:[
  {id:7,label:"Cylinder",diagnostic:"Open boundary",sources:["0:#123"]},
  {id:8,label:"Plane",diagnostic:null,sources:["0:#124"]},
]};
assert.deepEqual(executionSummary([null,null,null],"running",1,null,null).stages,["queued","running","queued"]);
assert.deepEqual(executionSummary([source,native,null],"cancelled",null,null,null).stages,["complete","partial","cancelled"]);
assert.deepEqual(executionSummary([source,null,null],"failed",null,"Worker crashed",null),{
  phase:"failed",stages:["complete","not run","not run"],error:"Worker crashed",replay_issue:null
});
const replay={status:"partial",notes:["Intermediate only"],groups:[{id:7,label:"Cone",diagnostic:"Missing cap",sources:["0:#333"]}]};
const rows=collectDiagnostics([source,native,null],[null,"GPU upload failed",null],replay,"Replay cancelled","Worker crashed");
assert.deepEqual(rows.map(row=>[row.panel,row.kind]),[[0,"Stage note"],[1,"Stage note"],[1,"Region"],[1,"GPU upload"],[3,"Replay note"],[3,"Region"],[3,"Replay"],[4,"Worker"]]);
assert.equal(filterDiagnostics(rows,"all","  INVALID TRIM ")[0].panel,0);
assert.deepEqual(filterDiagnostics(rows,"all","0:#123").map(row=>row.group),[7]);
assert.deepEqual(filterDiagnostics(rows,"3","cap").map(row=>row.label),["Cone"]);
assert.deepEqual(filterDiagnostics(rows,"1","cap"),[]);
assert.equal(filterDiagnostics(rows,"all","").length,8);
assert.equal(collectDiagnostics([null,null,null],[null,null,null],null,null,null).length,0);
console.log("Recovery diagnostics: outcome, cancellation, failure, provenance and filter checks passed");

assert.equal(emptyPanelNotice({status:"complete",triangles:63446},"complete",false,null),null);
assert.deepEqual(emptyPanelNotice({status:"unrecovered",triangles:0,notes:["No admitted constructive recovery"]},"unrecovered",false,null),{title:"No admitted recovery",message:"No admitted constructive recovery"});
assert.deepEqual(emptyPanelNotice({status:"partial",triangles:0,notes:["Shell 0: unmatched sample"]},"partial",false,null),{title:"No recovered geometry",message:"Shell 0: unmatched sample"});
assert.deepEqual(emptyPanelNotice({status:"complete",triangles:63446},"complete",false,"Buffer allocation failed"),{title:"GPU upload failed",message:"Buffer allocation failed"});
assert.equal(emptyPanelNotice(null,"cancelled",false,null).title,"Cancelled");
assert.equal(emptyPanelNotice(null,"idle",false,null),null);

const lost=collectDiagnostics([null,null,null],[null,null,null],null,null,null,"Device destroyed");
assert.deepEqual(lost,[{panel:5,kind:"GPU device",message:"Device destroyed"}]);
assert.deepEqual(filterDiagnostics(lost,"5","destroyed"),lost);
const mesh = {groups:[
  {id:1,label:"Tiny",diagnostic:"Unresolved trim",input_polygons:1},
  {id:2,label:"Largest",diagnostic:"Unresolved trim",input_polygons:1000},
  {id:3,label:"Covered",input_polygons:2000},
  {id:4,label:"Medium",diagnostic:"Invalid vertex",input_polygons:20},
]};
assert.deepEqual(collectDiagnostics([null,null,mesh],[null,null,null],null,null,null)
  .map(row=>[row.label,row.inputPolygons]),[["Largest",1000],["Medium",20],["Tiny",1]]);
assert.equal(mesh.groups[0].id,1,"Diagnostic ranking must not change GPU group identity");

const screw={sources:["0:#123"],input_polygons:1500,parameters:{pitch_per_turn_mm:.8,filled_facet_bound_mm:.009}};
const hypotheses=collectDiagnostics([null,null,{screw_candidates:[screw]}],[null,null,null],null,null,null);
assert.equal(hypotheses.length,1);
assert.equal(hypotheses[0].kind,"Screw hypothesis");
assert.equal(hypotheses[0].inputPolygons,1500);
assert.deepEqual(hypotheses[0].parameters,screw.parameters);
assert.deepEqual(filterDiagnostics(hypotheses,"2","#123"),hypotheses);
