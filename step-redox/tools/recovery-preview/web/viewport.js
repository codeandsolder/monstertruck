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

export function inspectionView({canvas,viewport,viewTabs,paneHeads,panels,paneOverlay,stats,wire,fit,onPick,onError,onReady,onRestored}){
  renderPaneHeads(paneHeads,panels);
  let renderer=null,scheduled=false,drawFailed=false,drag=null;
  let camera=fitted(),wireframe=false,active=matchMedia("(max-width:720px)").matches?0:-1;
  const cameraState=()=>new Float32Array([camera.yaw,camera.pitch,camera.zoom,camera.x,camera.y]);
  function invalidate(){
    if(scheduled||!renderer)return;
    scheduled=true;
    requestAnimationFrame(()=>{
      scheduled=false;
      const rect=canvas.getBoundingClientRect(),dpr=Math.min(devicePixelRatio||1,2);
      const w=Math.max(1,Math.round(rect.width*dpr)),h=Math.max(1,Math.round(rect.height*dpr));
      if(canvas.width!==w)canvas.width=w;
      if(canvas.height!==h)canvas.height=h;
      try{
        renderer.render(w,h,cameraState(),wireframe,active);
        if(drawFailed){drawFailed=false;onRestored();}
      }catch(error){drawFailed=true;onError(error);}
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
  function framebufferPosition(event){
    const rect=canvas.getBoundingClientRect();
    if(rect.width<=0||rect.height<=0||!canvas.width||!canvas.height)return null;
    return {x:(event.clientX-rect.left)*canvas.width/rect.width,y:(event.clientY-rect.top)*canvas.height/rect.height,rect};
  }
  function panelDimensions(event){
    const position=framebufferPosition(event);
    if(!position)return null;
    const {x,rect}=position,count=active>=0?1:panels.length;
    let column=0;
    while(column+1<count&&x>=Math.floor(canvas.width*(column+1)/count))column++;
    const width=Math.floor(canvas.width*(column+1)/count)-Math.floor(canvas.width*column/count);
    if(!width)return null;
    return {width:width*rect.width/canvas.width,height:rect.height};
  }
  canvas.addEventListener("pointerdown",e=>{
    if(e.button!==0&&e.button!==2)return;
    drag={id:e.pointerId,x:e.clientX,y:e.clientY,startX:e.clientX,startY:e.clientY,pan:e.shiftKey||e.button===2};
    canvas.setPointerCapture(e.pointerId);canvas.classList.add("dragging");
  });
  canvas.addEventListener("pointermove",e=>{
    if(!drag||drag.id!==e.pointerId)return;
    const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;
    if(drag.pan){const p=panelDimensions(e);if(!p)return;camera.x+=2*dx/p.width;camera.y-=2*dy/p.height;}
    else{camera.yaw+=dx*.008;camera.pitch=Math.max(-1.55,Math.min(1.55,camera.pitch+dy*.008));}
    invalidate();
  });
  canvas.addEventListener("pointerup",async e=>{
    if(!drag||drag.id!==e.pointerId)return;
    const click=!drag.pan&&Math.hypot(e.clientX-drag.startX,e.clientY-drag.startY)<4;
    drag=null;canvas.classList.remove("dragging");
    if(click&&renderer){
      try{
        const p=framebufferPosition(e);
        if(!p)return;
        const hit=await renderer.pick(p.x,p.y);
        if(hit!==undefined)onPick(...hit);
      }
      catch(error){onError(error);}
    }
  });
  canvas.addEventListener("pointercancel",()=>{drag=null;canvas.classList.remove("dragging");});
  canvas.addEventListener("contextmenu",e=>e.preventDefault());
  canvas.addEventListener("wheel",e=>{e.preventDefault();camera.zoom=Math.max(.08,Math.min(100,camera.zoom*Math.exp(-e.deltaY*.0015)));invalidate();},{passive:false});
  new ResizeObserver(invalidate).observe(viewport);
  viewTabs.onclick=e=>{const b=e.target.closest("[data-view]");if(b)setView(Number(b.dataset.view));};
  wire.onclick=()=>{wireframe=!wireframe;wire.setAttribute("aria-pressed",String(wireframe));invalidate();};
  fit.onclick=()=>{camera=fitted();invalidate();};
  setView(active);
  const ready=(async()=>{
    try{await initViewport();renderer=await create_viewport(canvas,panels.length);onReady(renderer);invalidate();}
    catch(error){onError(error);onReady(null);}
  })();
  return {ready,invalidate,setView,get renderer(){return renderer;}};
}
