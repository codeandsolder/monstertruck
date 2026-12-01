import init,{LodDocument} from "./pkg/lod/monstertruck_lod_preview.js";
const ready=init();
let document=null;
const send=(type,request,extra={})=>self.postMessage({type,request,...extra});
self.onmessage=async({data})=>{
  const {request,type}=data;
  try{
    await ready;
    if(type==="open"){
      document?.free();document=null;
      document=new LodDocument(new Uint8Array(data.bytes));
      const defaults=JSON.parse(document.default_config());
      data.config=data.config??defaults;
      if(data.planar!=null)data.config.default.planar=data.planar;
      send("defaults",request,{defaults});
    }
    if(!document)throw Error("No LOD asset");
    if(type==="open"||type==="bake"){
      send("baking",request);
      const summary=JSON.parse(document.bake(JSON.stringify(data.config)));
      send("summary",request,{summary});
    }
    if(["open","bake","cut"].includes(type)){
      for(const panel of data.panels){
        let stage;
        try{
          send("working",request,{panel});
          stage=document.stage(panel,data.extent,data.budget,data.samples,data.ordinal??undefined);
          const info=JSON.parse(stage.info()),vertices=stage.take_vertices(),groups=stage.take_triangle_groups();
          self.postMessage({type:"stage",request,panel,info,vertices,groups},[vertices.buffer,groups.buffer]);
        }finally{stage?.free();}
      }
      send("done",request);
    }
  }catch(error){send("error",request,{error:String(error)});}
};
