import {projectedExtent} from "./live-cut.js";
import initViewport,{create_viewport} from "./pkg/viewport/yarugc_inspection_web.js";

const fitted=()=>({yaw:0.65,pitch:0.5,zoom:1.35,x:0,y:0});

// Retain the same renderer, framebuffer partition and interaction conventions
// for STEP recovery and indexed-mesh LOD inspection.
function renderPaneHeads(root,panels){
  root.replaceChildren(...panels.map(({title,subtitle,subtitleId},panel)=>{
    const row=document.createElement("div");row.dataset.panel=String(panel);
    const swatch=document.createElement("i");swatch.className="swatch "+["source","native","mesh"][panel];
    const label=document.createElement("div");
    const name=document.createElement("strong");name.textContent=title;
    const description=document.createElement("small");description.textContent=subtitle;
    if(subtitleId)description.id=subtitleId;
    label.append(name,description);
    const status=document.createElement("span");status.className="status";status.id="status"+panel;status.textContent="Idle";
    row.append(swatch,label,status);return row;
  }));
}

export function inspectionView({canvas,viewport,viewTabs,paneHeads,panels,paneOverlay,stats,wire,fit,onPick,onError,onReady,onRestored,onProjection,zoomIn,zoomOut}){
  renderPaneHeads(paneHeads,panels);
  let renderer=null,scheduled=false,drawFailed=false,drag=null,lastExtent=null;
  let camera=fitted(),wireframe=false,active=matchMedia("(max-width:720px)").matches?0:-1;
  const cameraState=()=>new Float32Array([camera.yaw,camera.pitch,camera.zoom,camera.x,camera.y]);
  function frameSize(){
    const rect=canvas.getBoundingClientRect(),dpr=Math.min(devicePixelRatio||1,2);
    return {w:Math.max(1,Math.round(rect.width*dpr)),h:Math.max(1,Math.round(rect.height*dpr))};
  }
  const extent=()=>{
    const {w,h}=frameSize();
    return projectedExtent(camera.zoom,w,h,active>=0?1:3);
  };
  function changeZoom(factor){
    camera.zoom=Math.max(.08,Math.min(100,camera.zoom*factor));invalidate();
  }
  function invalidate(){
    if(scheduled||(!renderer&&!onProjection))return;
    scheduled=true;
    requestAnimationFrame(()=>{
      scheduled=false;
      const {w,h}=frameSize();
      if(canvas.width!==w)canvas.width=w;
      if(canvas.height!==h)canvas.height=h;
      try{
        renderer?.render(w,h,cameraState(),wireframe,active);
        if(drawFailed){drawFailed=false;onRestored();}
      }catch(error){drawFailed=true;onError(error);}
      if(onProjection){
        const next=projectedExtent(camera.zoom,w,h,active>=0?1:3);
        if(next!==lastExtent){lastExtent=next;onProjection(next);}
      }
    });
  }
  function setView(index){
    active=index;
    for(const element of [paneHeads,paneOverlay,stats]){
      element.classList.toggle("single",active>=0);
      for(const node of element.children)node.hidden=active>=0&&Number(node.dataset.panel)!==active;
    }
    for(const button of viewTabs.children)button.classList.toggle("active",Number(button.dataset.view)===active);
    invalidate();
  }
  function panelPosition(event){
    const r=canvas.getBoundingClientRect(),x=(event.clientX-r.left)*canvas.width/r.width,y=(event.clientY-r.top)*canvas.height/r.height;
    const count=active>=0?1:3;
    let column=0;
    while(column+1<count&&x>=Math.floor(canvas.width*(column+1)/count))column++;
    const left=Math.floor(canvas.width*column/count);
    const width=Math.max(1,Math.floor(canvas.width*(column+1)/count)-left);
    return {panel:active>=0?active:column,aspect:width/canvas.height,px:2*(x-left)/width-1,py:1-2*y/canvas.height,width:width*r.width/canvas.width,height:r.height};
  }
  canvas.addEventListener("pointerdown",e=>{
    if(e.button!==0&&e.button!==2)return;
    drag={id:e.pointerId,x:e.clientX,y:e.clientY,startX:e.clientX,startY:e.clientY,pan:e.shiftKey||e.button===2};
    canvas.setPointerCapture(e.pointerId);canvas.classList.add("dragging");
  });
  canvas.addEventListener("pointermove",e=>{
    if(!drag||drag.id!==e.pointerId)return;
    const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;
    if(drag.pan){const p=panelPosition(e);camera.x+=2*dx/p.width;camera.y-=2*dy/p.height;}
    else{camera.yaw+=dx*.008;camera.pitch=Math.max(-1.55,Math.min(1.55,camera.pitch+dy*.008));}
    invalidate();
  });
  canvas.addEventListener("pointerup",async e=>{
    if(!drag||drag.id!==e.pointerId)return;
    const click=!drag.pan&&Math.hypot(e.clientX-drag.startX,e.clientY-drag.startY)<4;
    drag=null;canvas.classList.remove("dragging");
    if(click&&renderer){
      try{
        const p=panelPosition(e);
        const group=await renderer.pick(p.panel,p.aspect,p.px,p.py,cameraState());
        if(group!==undefined)onPick(p.panel,group);
      }
      catch(error){onError(error);}
    }
  });
  canvas.addEventListener("pointercancel",()=>{drag=null;canvas.classList.remove("dragging");});
  canvas.addEventListener("contextmenu",e=>e.preventDefault());
  canvas.addEventListener("wheel",e=>{
    e.preventDefault();
    const delta=e.deltaY*(e.deltaMode===1?16:e.deltaMode===2?canvas.clientHeight:1);
    changeZoom(Math.exp(-delta*.0015));
  },{passive:false});
  if(zoomIn)zoomIn.onclick=()=>changeZoom(1.5);
  if(zoomOut)zoomOut.onclick=()=>changeZoom(1/1.5);
  new ResizeObserver(invalidate).observe(viewport);
  viewTabs.onclick=e=>{const b=e.target.closest("[data-view]");if(b)setView(Number(b.dataset.view));};
  wire.onclick=()=>{wireframe=!wireframe;wire.setAttribute("aria-pressed",String(wireframe));invalidate();};
  fit.onclick=()=>{camera=fitted();invalidate();};
  setView(active);
  const ready=(async()=>{
    try{await initViewport();renderer=await create_viewport(canvas,3);onReady(renderer);invalidate();}
    catch(error){onError(error);onReady(null);}
  })();
  return {ready,invalidate,setView,get projectedExtent(){return extent();},get renderer(){return renderer;}};
}
