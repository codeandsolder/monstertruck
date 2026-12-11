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

export function inspectionView({canvas,viewport,viewTabs,paneHeads,panels,paneOverlay,stats,wire,fit,settingsButton,clear,onPick,onError,onReady,onUnavailable,onRestored,onProjection,zoomIn,zoomOut}){
  renderPaneHeads(paneHeads,panels);
  let renderer=null,scheduled=false,drawFailed=false,drag=null,lastExtent=null,failure=null;
  const settingsKey="monstertruck.viewport.settings.v1";
  let savedSettings;
  try{savedSettings=localStorage.getItem(settingsKey)??undefined;}catch{}
  function syncModal(){
    const open=renderer?.settings_open()??false;
    viewport.classList.toggle("graphics-settings-open",open);
    settingsButton.setAttribute("aria-pressed",String(open));
    return open;
  }
  function toggleSettings(open){
    if(!renderer)return;
    drag=null;canvas.classList.remove("dragging");
    renderer.set_settings_open(open);
    syncModal();
    if(open)canvas.focus({preventScroll:true});else settingsButton.focus({preventScroll:true});
    invalidate();
  }
  function unavailable(error){
    if(failure!==null)return;
    failure=String(error);
    // Stop presenting before notifying the host. A dead device cannot recover
    // by retrying uploads or submitting another frame.
    renderer=null;drag=null;drawFailed=false;
    canvas.classList.remove("dragging");
    settingsButton.disabled=true;
    syncModal();
    onUnavailable(failure);
  }
  function modalCursor(event){
    if(!renderer?.settings_open())return false;
    const point=framebufferPosition(event);
    if(point){renderer.settings_cursor(point.x,point.y);invalidate();}
    return true;
  }
  let camera=fitted(),wireframe=false,active=matchMedia("(max-width:720px)").matches?0:-1;
  const cameraState=()=>new Float32Array([camera.yaw,camera.pitch,camera.zoom,camera.x,camera.y]);
  function frameSize(){
    const rect=canvas.getBoundingClientRect(),dpr=Math.min(devicePixelRatio||1,2);
    return {w:Math.max(1,Math.round(rect.width*dpr)),h:Math.max(1,Math.round(rect.height*dpr)),dpr};
  }
  const extent=()=>{
    const {w,h}=frameSize();
    return projectedExtent(camera.zoom,w,h,active>=0?1:panels.length);
  };
  function changeZoom(factor){
    camera.zoom=Math.max(.08,Math.min(100,camera.zoom*factor));invalidate();
  }
  function invalidate(){
    if(scheduled||(!renderer&&!onProjection))return;
    scheduled=true;
    requestAnimationFrame(()=>{
      scheduled=false;
      const {w,h,dpr}=frameSize();
      if(canvas.width!==w)canvas.width=w;
      if(canvas.height!==h)canvas.height=h;
      try{
        if(renderer){
          const settling=renderer.render(w,h,cameraState(),wireframe,active,dpr);
          const update=renderer.take_settings_update();
          if(update!==undefined&&update!==null){
            try{localStorage.setItem(settingsKey,update);}catch{}
          }
          const wasOpen=viewport.classList.contains("graphics-settings-open");
          const open=syncModal();
          if(wasOpen&&!open)settingsButton.focus({preventScroll:true});
          if(settling||wasOpen!==open)invalidate();
        }
        if(drawFailed){drawFailed=false;onRestored();}
      }catch(error){drawFailed=true;onError(error);}
      if(onProjection){
        const next=projectedExtent(camera.zoom,w,h,active>=0?1:panels.length);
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
    if(modalCursor(e)){
      if(e.button===0){canvas.setPointerCapture(e.pointerId);renderer.settings_click(true);invalidate();}
      return;
    }
    if(e.button!==0&&e.button!==2)return;
    canvas.focus({preventScroll:true});
    drag={id:e.pointerId,x:e.clientX,y:e.clientY,startX:e.clientX,startY:e.clientY,pan:e.shiftKey||e.button===2,moved:false};
    canvas.setPointerCapture(e.pointerId);canvas.classList.add("dragging");
  });
  canvas.addEventListener("pointermove",e=>{
    if(modalCursor(e))return;
    if(!drag||drag.id!==e.pointerId)return;
    // A pick and an orbit are mutually exclusive. Do not accumulate pointer
    // jitter into the camera while the gesture is still a possible click.
    if(!drag.moved){
      if(Math.hypot(e.clientX-drag.startX,e.clientY-drag.startY)<4)return;
      drag.moved=true;
    }
    const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;
    if(drag.pan){const p=panelDimensions(e);if(!p)return;camera.x+=2*dx/p.width;camera.y-=2*dy/p.height;}
    else{camera.yaw+=dx*.008;camera.pitch=Math.max(-1.55,Math.min(1.55,camera.pitch+dy*.008));}
    invalidate();
  });
  canvas.addEventListener("pointerup",async e=>{
    if(modalCursor(e)){if(e.button===0)renderer.settings_click(false);invalidate();return;}
    if(!drag||drag.id!==e.pointerId)return;
    const click=!drag.pan&&!drag.moved&&Math.hypot(e.clientX-drag.startX,e.clientY-drag.startY)<4;
    drag=null;canvas.classList.remove("dragging");
    if(click&&renderer){
      try{
        const p=framebufferPosition(e);
        if(!p)return;
        const current=renderer;
        const hit=await current.pick(p.x,p.y);
        if(renderer===current&&hit!==undefined)onPick(...hit);
      }
      catch(error){if(renderer)onError(error);}
    }
  });
  canvas.addEventListener("pointercancel",()=>{drag=null;canvas.classList.remove("dragging");renderer?.settings_cancel_pointers();invalidate();});
  canvas.addEventListener("contextmenu",e=>e.preventDefault());
  canvas.addEventListener("wheel",e=>{
    e.preventDefault();
    const unit=e.deltaMode===1?16:e.deltaMode===2?canvas.clientHeight:1;
    if(modalCursor(e)){
      const dpr=canvas.width/Math.max(1,canvas.clientWidth);
      renderer.settings_scroll(-e.deltaX*unit*dpr,-e.deltaY*unit*dpr);invalidate();return;
    }
    changeZoom(Math.exp(-e.deltaY*unit*.0015));
  },{passive:false});
  if(zoomIn)zoomIn.onclick=()=>changeZoom(1.5);
  if(zoomOut)zoomOut.onclick=()=>changeZoom(1/1.5);
  new ResizeObserver(invalidate).observe(viewport);
  new ResizeObserver(invalidate).observe(canvas);
  settingsButton.onclick=()=>toggleSettings(!renderer?.settings_open());
  function keyboard(e,pressed){
    if(!renderer||e.isComposing)return;
    const modal=renderer.settings_open();
    if(!modal&&document.activeElement!==canvas)return;
    const modifiers=(e.shiftKey?1:0)|(e.ctrlKey?2:0)|(e.altKey?4:0)|(e.metaKey?8:0)|(e.getModifierState("AltGraph")?16:0);
    const action=renderer.keyboard(e.code,e.key,pressed,e.repeat,modifiers);
    if(modal||action){e.preventDefault();e.stopPropagation();}
    if(modal){if(!syncModal())settingsButton.focus({preventScroll:true});invalidate();return;}
    switch(action){
      case "fit":fit.click();break;
      case "wire":wire.click();break;
      case "compare":setView(-1);break;
      case "source":setView(0);break;
      case "native":setView(1);break;
      case "mesh":setView(2);break;
      case "clear":clear.click();break;
    }
  }
  window.addEventListener("keydown",event=>keyboard(event,true),true);
  window.addEventListener("keyup",event=>keyboard(event,false),true);
  window.addEventListener("blur",()=>{renderer?.settings_focus(false);drag=null;canvas.classList.remove("dragging");invalidate();});
  window.addEventListener("focus",()=>{renderer?.settings_focus(true);invalidate();});

  viewTabs.onclick=e=>{const b=e.target.closest("[data-view]");if(b)setView(Number(b.dataset.view));};
  wire.onclick=()=>{wireframe=!wireframe;wire.setAttribute("aria-pressed",String(wireframe));invalidate();};
  fit.onclick=()=>{camera=fitted();invalidate();};
  setView(active);
  const ready=(async()=>{
    try{
      await initViewport();
      renderer=await create_viewport(canvas,panels.length,savedSettings);
      const current=renderer;
      // The subscription is independent of requestAnimationFrame, so it
      // reports a device loss even when the viewport is idle or occluded.
      void current.wait_for_gpu_failure().then(
        message=>{if(renderer===current)unavailable(message);},
        error=>{if(renderer===current)unavailable(error);}
      );
      settingsButton.disabled=false;onReady(renderer);invalidate();
    }catch(error){unavailable(error);}
  })();
  return {ready,invalidate,setView,get projectedExtent(){return extent();},get renderer(){return renderer;},get failure(){return failure;}};
}
