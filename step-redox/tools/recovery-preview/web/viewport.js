import initViewport,{create_viewport,InspectionControls} from "./pkg/viewport/yarugc_inspection_web.js";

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
  let renderer=null,controls=null,scheduled=false,drawFailed=false,lastExtent=null,failure=null;
  const settingsKey="monstertruck.viewport.settings.v1";
  let savedSettings;
  try{savedSettings=localStorage.getItem(settingsKey)??undefined;}catch{}
  const contacts=new Set();
  function releasePointers(){
    const captured=[...contacts];
    contacts.clear();
    for(const id of captured){
      if(canvas.hasPointerCapture(id))canvas.releasePointerCapture(id);
    }
  }
  function syncModal(){
    const open=renderer?.settings_open()??false;
    if(viewport.classList.contains("graphics-settings-open")!==open)releasePointers();
    viewport.classList.toggle("graphics-settings-open",open);
    settingsButton.setAttribute("aria-pressed",String(open));
    return open;
  }
  function toggleSettings(open){
    if(!renderer)return;
    releasePointers();
    canvas.classList.remove("dragging");
    renderer.set_settings_open(controls,open);
    syncModal();
    if(open)canvas.focus({preventScroll:true});else settingsButton.focus({preventScroll:true});
    invalidate();
  }
  function unavailable(error){
    if(failure!==null)return;
    failure=String(error);
    // Keep the CPU navigation and projection controller; release the terminal
    // renderer and all held pointer state before notifying the host.
    const lost=renderer;
    renderer=null;
    drawFailed=false;
    controls?.focus(false);
    releasePointers();
    canvas.classList.remove("dragging");
    settingsButton.disabled=true;
    syncModal();
    lost?.free();
    onUnavailable(failure);
    invalidate();
  }
  let active=matchMedia("(max-width:720px)").matches?0:-1;
  function frameSize(){
    const rect=canvas.getBoundingClientRect(),dpr=Math.min(devicePixelRatio||1,2);
    return {w:rect.width>0?Math.max(1,Math.round(rect.width*dpr)):0,h:rect.height>0?Math.max(1,Math.round(rect.height*dpr)):0,dpr};
  }
  const extent=()=>{
    const {w,h}=frameSize();
    return controls?.projected_extent(w,h)??lastExtent;
  };
  function changeZoom(factor){
    controls?.zoom(factor);
    invalidate();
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
          const settling=renderer.render(controls,w,h,dpr);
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
        const next=controls?.projected_extent(w,h)??null;
        if(next!==null&&next!==lastExtent){lastExtent=next;onProjection(next);}
      }
    });
  }
  function setOrientation(rows){
    if(!controls)return false;
    if(renderer)renderer.set_orientation(controls,rows);
    else controls.set_orientation(rows);
    invalidate();
    return true;
  }
  function setView(index){
    controls?.set_view(index);
    active=index;
    for(const element of [paneHeads,paneOverlay,stats]){
      element.classList.toggle("single",active>=0);
      for(const node of element.children)node.hidden=active>=0&&Number(node.dataset.panel)!==active;
    }
    for(const button of viewTabs.children)button.classList.toggle("active",Number(button.dataset.view)===active);
    invalidate();
  }
  function dispatchPointer(event){
    if(!controls)return;
    const current=renderer;
    try{
      const pick=current?current.pointer(controls,event):controls.pointer(event);
      canvas.classList.toggle("dragging",!current?.settings_open()&&controls.dragging());
      invalidate();
      if(pick)void pick.then(
        hit=>{if(renderer===current&&hit!==undefined)onPick(...hit);},
        error=>{if(renderer===current)onError(error);}
      );
    }catch(error){onError(error);}
  }
  canvas.addEventListener("pointerdown",event=>{
    if(!controls)return;
    canvas.focus({preventScroll:true});
    canvas.setPointerCapture(event.pointerId);
    contacts.add(event.pointerId);
    dispatchPointer(event);
  });
  for(const type of ["pointermove","pointerenter","pointerleave"]){
    canvas.addEventListener(type,dispatchPointer);
  }
  for(const type of ["pointerup","pointercancel"]){
    canvas.addEventListener(type,event=>{
      contacts.delete(event.pointerId);
      dispatchPointer(event);
    });
  }
  canvas.addEventListener("lostpointercapture",event=>{
    if(contacts.delete(event.pointerId))dispatchPointer(event);
  });
  canvas.addEventListener("contextmenu",event=>event.preventDefault());
  canvas.addEventListener("wheel",event=>{
    if(!controls)return;
    event.preventDefault();
    if(renderer)renderer.wheel(controls,event);
    else controls.wheel(event);
    invalidate();
  },{passive:false});
  if(zoomIn)zoomIn.onclick=()=>changeZoom(1.5);
  if(zoomOut)zoomOut.onclick=()=>changeZoom(1/1.5);
  new ResizeObserver(invalidate).observe(viewport);
  new ResizeObserver(invalidate).observe(canvas);
  settingsButton.onclick=()=>toggleSettings(!renderer?.settings_open());
  function keyboard(e){
    if(!renderer)return;
    const modal=renderer.settings_open();
    if(!modal&&document.activeElement!==canvas)return;
    const action=renderer.keyboard(controls,e);
    if(modal||action){
      if(!e.isComposing)e.preventDefault();
      e.stopPropagation();
    }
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
  window.addEventListener("keydown",keyboard,true);
  window.addEventListener("keyup",keyboard,true);
  window.addEventListener("blur",()=>{
    if(renderer)renderer.focus(controls,false);
    else controls?.focus(false);
    releasePointers();
    canvas.classList.remove("dragging");
    invalidate();
  });
  window.addEventListener("focus",()=>{
    if(renderer)renderer.focus(controls,true);
    else controls?.focus(true);
    invalidate();
  });

  viewTabs.onclick=e=>{const b=e.target.closest("[data-view]");if(b)setView(Number(b.dataset.view));};
  wire.onclick=()=>{
    if(!controls)return;
    controls.set_wireframe(!controls.wireframe());
    wire.setAttribute("aria-pressed",String(controls.wireframe()));
    invalidate();
  };
  fit.onclick=()=>{controls?.fit();invalidate();};
  setView(active);
  const ready=(async()=>{
    try{
      await initViewport();
      controls=new InspectionControls(canvas,panels.length);
      controls.set_view(active);
      invalidate();
      renderer=await create_viewport(canvas,panels.length,savedSettings);
      const current=renderer;
      // Device loss may arrive without any frame scheduled.
      void current.wait_for_gpu_failure().then(
        message=>{if(renderer===current)unavailable(message);},
        error=>{if(renderer===current)unavailable(error);}
      );
      settingsButton.disabled=false;
      onReady(renderer);
      invalidate();
    }
    catch(error){unavailable(error);}
  })();
  return {ready,invalidate,setView,setOrientation,get controlsReady(){return controls!==null;},get projectedExtent(){return extent();},get camera(){if(!controls)return null;const [yaw,pitch,zoom,pan_x,pan_y]=controls.camera_state();return {yaw,pitch,zoom,pan:[pan_x,pan_y],view:active,wireframe:controls.wireframe()};},get renderer(){return renderer;},get failure(){return failure;}};
}
