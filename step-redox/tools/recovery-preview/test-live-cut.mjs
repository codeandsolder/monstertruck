import assert from "node:assert/strict";
import {projectedExtent,selectedTier,reprojectUnchanged} from "./web/live-cut.js";
assert.equal(projectedExtent(2,1200,600,3),Math.max(Math.fround(2*Math.fround(400/600))*300,400));
assert.equal(projectedExtent(2,1200,600,1),600);
const instances=[
  {id:1,scale:1,current:[{error_m:0,triangles:20},{error_m:.02,triangles:10}]},
  {id:2,scale:2,current:[{error_m:.005,triangles:40},{error_m:.02,triangles:10}]}
];
for(const scale of [1,100,1000])for(const budget of [0,.5,1,3]){
  for(const i of instances){
    const expected=i.current.filter(l=>Math.fround(l.error_m)*(i.scale*scale)<=budget).length;
    assert.equal(selectedTier(i.current,i,scale,budget),expected);
  }
}
const stage={triangles:60,sampled_max_m:.05,selected:[{id:1,tier:1,triangles:20,error_px:0},{id:2,tier:1,triangles:40,error_px:.1}]};
const selected=stage.selected,first=selected[0],second=selected[1];
const retained=reprojectUnchanged(stage,instances,"current",50,.6);
assert.equal(retained,stage);assert.equal(retained.selected,selected);assert.equal(selected[0],first);assert.equal(selected[1],second);
assert.equal(retained.triangles,60);assert.equal(retained.sampled_max_m,.05);
assert.equal(retained.selected[1].error_px,Math.fround(.005)*100);
assert.equal(retained.max_error_px,retained.selected[1].error_px);
const before=JSON.stringify(stage);
assert.equal(reprojectUnchanged(stage,instances,"current",500,.6),null);
assert.equal(JSON.stringify(stage),before);
assert.equal(reprojectUnchanged({...stage,selected:[stage.selected[1],stage.selected[0]]},instances,"current",50,.6),null);
console.log("Live camera projection, exact cut identity and retained geometry passed");
