import assert from "node:assert/strict";
import {budgetCurve,budgetFor,cutAt} from "./web/lod-budget.js";
const instances=[
 {source_triangles:100,scale:1,current:[{triangles:70,error_m:0},{triangles:45,error_m:.01},{triangles:20,error_m:.01}],external:[{triangles:60,error_m:.005}]},
 {source_triangles:80,scale:2,current:[{triangles:40,error_m:.0025}],external:[{triangles:50,error_m:0},{triangles:20,error_m:.01}]},
 {source_triangles:12,scale:1,current:[],external:[]}
];
for(const scale of [.001,1,1000]){
 const curve=budgetCurve(instances,scale);
 assert.equal(curve.source,192);
 for(const p of curve.points){
  for(const key of ["current","external"]){
   let expected=0;
   for(const i of instances){
    let triangles=i.source_triangles;
    for(const l of i[key]){
     if(Math.fround(l.error_m)*(i.scale*scale)>p.error)break;
     triangles=l.triangles;
    }
    expected+=triangles;
   }
   assert.equal(p[key],expected);
   assert.equal(cutAt(curve,p.error)[key],expected);
  }
 }
 for(const panel of ["current","external"])for(let count=0;count<=192;count++)assert.deepEqual(budgetFor(curve,panel,count),curve.points.find(p=>p[panel]<=count)??null);
}
assert.equal(budgetFor(budgetCurve(instances,1),"current",1),null);
assert.deepEqual(budgetCurve([],1),{source:0,points:[{error:0,current:0,external:0}]});
console.log("LOD transition sweep and inverse triangle budget passed");
