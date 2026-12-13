import initViewport,{InspectionHost} from "./pkg/viewport/yarugc_inspection_web.js";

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

// Application chrome only: the Rust host owns the canvas, scheduling,
// capture, input routing, settings modal, and GPU incarnation.
export function inspectionView({canvas,viewport,viewTabs,paneHeads,panels,paneOverlay,stats,wire,fit,settingsButton,clear,onPick,onError,onReady,onUnavailable,onRestored,onProjection,zoomIn,zoomOut}){
  renderPaneHeads(paneHeads,panels);
  let host=null,lastExtent=null,failure=null;
  let active=matchMedia("(max-width:720px)").matches?0:-1;
  const settingsKey="monstertruck.viewport.settings.v1";
  let savedSettings;
  try{savedSettings=localStorage.getItem(settingsKey)??undefined;}catch{}
  const renderer=()=>host?.gpu_ready()?host:null;
  const extent=()=>host?.projected_extent()??lastExtent;
  function invalidate(){host?.invalidate();}
  function setOrientation(rows){
    if(!host)return false;
    host.set_orientation(rows);
    return true;
  }
  function setView(index){
    host?.set_view(index);
    active=index;
    for(const element of [paneHeads,paneOverlay,stats]){
      element.classList.toggle("single",active>=0);
      for(const node of element.children)node.hidden=active>=0&&Number(node.dataset.panel)!==active;
    }
    for(const button of viewTabs.children)button.classList.toggle("active",Number(button.dataset.view)===active);
  }
  function modal(open){
    viewport.classList.toggle("graphics-settings-open",open);
    settingsButton.setAttribute("aria-pressed",String(open));
    if(!open)settingsButton.focus({preventScroll:true});
  }
  function unavailable(error){
    if(failure!==null)return;
    failure=String(error);
    settingsButton.disabled=true;
    onUnavailable(failure);
  }
  function action(id){
    switch(id){
      case "fit":fit.click();break;
      case "wire":wire.click();break;
      case "compare":setView(-1);break;
      case "source":setView(0);break;
      case "native":setView(1);break;
      case "mesh":setView(2);break;
      case "clear":clear.click();break;
    }
  }
  function event(kind,value,resolve){
    switch(kind){
      case "ready":
        settingsButton.disabled=false;
        try{onReady(host);}finally{resolve();}
        break;
      case "unavailable":
        try{unavailable(value);}finally{resolve();}
        break;
      case "error":onError(value);break;
      case "restored":onRestored();break;
      case "pick":onPick(...value);break;
      case "projection":
        if(value!==null&&value!==lastExtent){lastExtent=value;onProjection?.(value);}
        break;
      case "settings":
        try{localStorage.setItem(settingsKey,value);}catch{}
        break;
      case "modal":modal(value);break;
      case "dragging":canvas.classList.toggle("dragging",value);break;
      case "action":action(value);break;
    }
  }
  if(zoomIn)zoomIn.onclick=()=>host?.zoom(1.5);
  if(zoomOut)zoomOut.onclick=()=>host?.zoom(1/1.5);
  settingsButton.onclick=()=>{const gpu=renderer();if(gpu)gpu.set_settings_open(!gpu.settings_open());};
  viewTabs.onclick=e=>{const b=e.target.closest("[data-view]");if(b)setView(Number(b.dataset.view));};
  wire.onclick=()=>{
    if(!host)return;
    host.set_wireframe(!host.wireframe());
    wire.setAttribute("aria-pressed",String(host.wireframe()));
  };
  fit.onclick=()=>host?.fit();
  setView(active);
  const ready=(async()=>{
    try{
      await initViewport();
      await new Promise(resolve=>{
        host=new InspectionHost(canvas,panels.length,savedSettings,(kind,value)=>event(kind,value,resolve));
        host.set_view(active);
      });
    }catch(error){unavailable(error);}
  })();
  return {ready,invalidate,setView,setOrientation,get controlsReady(){return host!==null;},get projectedExtent(){return extent();},get camera(){if(!host)return null;const [yaw,pitch,zoom,pan_x,pan_y]=host.camera_state();return {yaw,pitch,zoom,pan:[pan_x,pan_y],view:active,wireframe:host.wireframe()};},get renderer(){return renderer();},get failure(){return failure;}};
}
