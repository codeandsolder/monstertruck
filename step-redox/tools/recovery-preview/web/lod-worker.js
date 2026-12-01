import init,{LodDocument} from "./pkg/recovery/monstertruck_recovery_preview.js";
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
    }
    if(!document)throw Error("No LOD asset");
    if(type==="open"||type==="bake"){
      send("baking",request);
      const summary=JSON.parse(document.bake(data.planar));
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
