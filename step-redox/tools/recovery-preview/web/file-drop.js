// Both inspectors share one file input and drag target. A cross-page handoff
// uses a single-use, same-origin local File record; nothing is uploaded.
const supported=".step,.stp,.p21,.json,.lod";
const handoffLifetime=60_000;

export function fileMode(name){
  if(/\.(step|stp|p21)$/i.test(name))return "step";
  if(/\.(json|lod)$/i.test(name))return "lod";
  return null;
}

function openHandoff(){
  return new Promise((resolve,reject)=>{
    const request=indexedDB.open("monstertruck-file-handoff",1);
    request.onupgradeneeded=()=>request.result.createObjectStore("files",{keyPath:"id"});
    request.onsuccess=()=>resolve(request.result);
    request.onerror=()=>reject(request.error);
    request.onblocked=()=>reject(Error("Local file handoff is blocked by another tab."));
  });
}

async function transaction(operation){
  const db=await openHandoff();
  try{
    return await new Promise((resolve,reject)=>{
      const tx=db.transaction("files","readwrite");
      let result;
      tx.oncomplete=()=>resolve(result);
      tx.onabort=()=>reject(tx.error??Error("Local file handoff failed."));
      operation(tx.objectStore("files"),value=>{result=value;});
    });
  }finally{db.close();}
}

function saveFile(file,mode){
  const id=Array.from(crypto.getRandomValues(new Uint8Array(16)),b=>b.toString(16).padStart(2,"0")).join("");
  return transaction((store,done)=>{
    const now=Date.now();
    const cursor=store.openCursor();
    cursor.onsuccess=()=>{
      const entry=cursor.result;
      if(entry){
        if(entry.value.expires<now)entry.delete();
        entry.continue();
      }else{
        store.put({id,file,mode,expires:now+handoffLifetime});
        done(id);
      }
    };
  });
}

function takeFile(id,mode){
  return transaction((store,done)=>{
    const request=store.get(id);
    request.onsuccess=()=>{
      const value=request.result;
      store.delete(id);
      done(value?.expires>=Date.now()&&value.mode===mode?value.file:null);
    };
  });
}

export function installFileDrop({mode,input,open,onError}){
  input.accept=supported;
  const overlay=document.createElement("div");
  overlay.id="fileDropOverlay";overlay.hidden=true;
  overlay.className="file-drop-overlay";overlay.setAttribute("aria-hidden","true");
  const message=document.createElement("div");
  const heading=document.createElement("strong");
  heading.textContent="Drop to inspect";
  const hint=document.createElement("span");
  hint.textContent="STEP model or KSP LOD asset";
  message.append(heading,hint);overlay.append(message);document.body.append(overlay);
  const error=document.createElement("div");
  error.className="file-drop-error";error.id="fileDropError";error.hidden=true;
  error.setAttribute("role","alert");
  const errorText=document.createElement("span");
  const dismiss=document.createElement("button");dismiss.type="button";dismiss.textContent="Dismiss";
  dismiss.onclick=()=>{error.hidden=true;};
  error.append(errorText,dismiss);document.body.append(error);
  function fail(text){errorText.textContent=text;error.hidden=false;onError(text);}
  let depth=0,transferring=false;
  const isFileDrag=e=>Array.from(e.dataTransfer?.types??[]).includes("Files");
  const reset=()=>{depth=0;overlay.hidden=true;};
  async function accept(files){
    if(transferring)return;
    if(files.length===0){fail("Drop a file, not a folder.");return;}
    if(files.length!==1){fail("Open one model at a time.");return;}
    const file=files[0],target=fileMode(file.name);
    if(!target){fail("Unsupported file. Choose a STEP (.step, .stp, .p21) model or KSP LOD (.lod.json, .lod) bundle.");return;}
    error.hidden=true;
    if(target===mode){await open(file);return;}
    transferring=true;
    try{
      const id=await saveFile(file,target);
      const url=new URL(target==="step"?"./index.html":"./lod.html",location.href);
      url.hash="open="+id;
      location.assign(url);
    }catch(cause){transferring=false;fail("Could not switch inspectors: "+String(cause)+". Open the other tab and drop the file there.");}
  }
  input.addEventListener("change",()=>{
    const files=Array.from(input.files);
    input.value="";
    if(files.length)void accept(files);
  });
  document.addEventListener("dragenter",e=>{
    if(!isFileDrag(e))return;
    e.preventDefault();depth++;overlay.hidden=false;
  });
  document.addEventListener("dragover",e=>{
    if(!isFileDrag(e))return;
    e.preventDefault();e.dataTransfer.dropEffect="copy";overlay.hidden=false;
  });
  document.addEventListener("dragleave",e=>{
    if(!isFileDrag(e))return;
    if(--depth<=0)reset();
  });
  document.addEventListener("dragend",reset);
  window.addEventListener("pagehide",reset);
  window.addEventListener("blur",reset);
  document.addEventListener("drop",e=>{
    if(!isFileDrag(e))return;
    e.preventDefault();reset();
    // Files must be captured synchronously, while the drop data store is readable.
    void accept(Array.from(e.dataTransfer.files));
  });
  const match=/^#open=([a-f0-9]{32})$/.exec(location.hash);
  if(match){
    history.replaceState(null,"",location.pathname+location.search);
    void takeFile(match[1],mode).then(file=>{
      if(!file){fail("The transferred file is no longer available. Drop it again.");return;}
      return accept([file]);
    }).catch(cause=>fail("Could not read the transferred file: "+String(cause)));
  }
}
