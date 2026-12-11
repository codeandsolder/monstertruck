// Validate real local bundles without shipping proprietary game assets.
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { resolve, basename } from "node:path";
import { pathToFileURL } from "node:url";
const [site,...files]=process.argv.slice(2);
if(!site||!files.length)throw Error("Usage: node validate-lod-assets.mjs SITE ASSET.lod.json ...");
const {resolveCatalogue}=await import(pathToFileURL(resolve(site,"lod-catalogue.js")));
const modulePath=resolve(site,"pkg/lod/monstertruck_lod_preview.js");
const {initSync,LodDocument,LodBudgetCatalogue}=await import(pathToFileURL(modulePath));
initSync({module:await readFile(resolve(site,"pkg/lod/monstertruck_lod_preview_bg.wasm"))});
const results=[];
for(const filename of files){
  const doc=new LodDocument(await readFile(filename));
  try{
    const config=JSON.parse(doc.default_config());
    const numeric=resolveCatalogue(JSON.parse(doc.bake(JSON.stringify(config))));
    const extent=512;
    const stage=(panel,budget,ordinal,samples=0)=>{
      const result=doc.stage(panel,extent,budget,samples,ordinal);
      try{return JSON.parse(result.info());}finally{result.free();}
    };
    const source=stage(0,0,0),reference=stage(2,1),original=stage(1,1);
    const clustered=resolveCatalogue(JSON.parse(doc.bake(JSON.stringify({...config,cluster:numeric.cluster_defaults}))));
    const catalogue=new LodBudgetCatalogue(JSON.stringify(clustered));
    const curve=catalogue.curve(extent/clustered.frame.span_m,0);
    const points=JSON.parse(curve.points());
    assert.deepEqual(clustered.instances.map(i=>i.external),numeric.instances.map(i=>i.external));
    const exact=stage(1,0,0);
    assert.equal(exact.triangles,source.triangles);
    const seen=new Set([0,1,points.at(-1).error]);
    for(let i=0;i<16;i++)seen.add(points[Math.floor((points.length-1)*i/15)].error);
    for(const budget of seen){
      const point=JSON.parse(curve.cut_at(budget));
      for(const [panel,key] of [[1,"current"],[2,"external"]]){
        const info=stage(panel,budget);
        assert.equal(info.selected.reduce((sum,i)=>sum+i.triangles,0),point[key]);
        assert.equal(info.selected.reduce((sum,i)=>sum+(i.clusters??0),0),info.selected_clusters);
      }
    }
    const cut=stage(1,1,undefined,2048);
    const coarsest=stage(1,points.at(-1).error);
    const definitions=new Map(clustered.instances.filter(i=>i.cluster).map(i=>[i.mesh,i.cluster]));
    assert.equal(stage(2,1).triangles,reference.triangles);
    doc.bake(JSON.stringify(config));
    assert.equal(stage(1,1).triangles,original.triangles);
    const result={asset:basename(filename),source_triangles:source.triangles,numeric_triangles:original.triangles,historical_triangles:reference.triangles,cluster_triangles:cut.triangles,drawn_clusters:cut.selected_clusters,coarsest_triangles:coarsest.triangles,clustered_definitions:definitions.size,stored_clusters:[...definitions.values()].reduce((sum,m)=>sum+m.clusters,0),stored_triangles:[...definitions.values()].reduce((sum,m)=>sum+m.stored_triangles,0),transitions:points.length,cluster_bake_ms:clustered.bake_ms,sampled_rms_m:cut.sampled_rms_m,sampled_max_m:cut.sampled_max_m};
    results.push(result);
    curve.free();catalogue.free();
  }finally{doc.free();}
}
console.log(JSON.stringify(results,null,2));
