// Orthographic projection follows Yarugc's normalized-frame Camera::basis.
// One normalized model unit spans zoom * min(panel width, height) / 2
// framebuffer pixels. Use the widest pane to bound all visible panes.
export function projectedExtent(zoom,width,height,panes){
  let extent=0;
  for(let pane=0;pane<panes;pane++){
    const panelWidth=Math.max(1,Math.floor(width*(pane+1)/panes)-Math.floor(width*pane/panes));
    const aspect=Math.fround(panelWidth/height);
    const fit=Math.fround(Math.fround(zoom)*Math.min(1,aspect));
    // Include both axes of the f32 renderer basis so rounding cannot cause
    // a slightly larger horizontal error than the shared pixel budget.
    extent=Math.max(extent,fit*height/2,Math.fround(fit/aspect)*panelWidth/2);
  }
  return extent;
}

// Same multiplication order and f32 error widening as LodSession::geometry.
export function projectedError(level,instance,pixelsPerMetre){
  return Math.fround(level.error_m)*(instance.scale*pixelsPerMetre);
}
export function selectedTier(levels,instance,pixelsPerMetre,budget){
  let lo=0,hi=levels.length;
  while(lo<hi){
    const mid=lo+Math.floor((hi-lo)/2);
    if(projectedError(levels[mid],instance,pixelsPerMetre)<=budget)lo=mid+1;
    else hi=mid;
  }
  return lo;
}

// A cut is identified by its instance/tier identities, not its triangle count.
// Keep the original buffers and deviation samples if all identities match.
export function reprojectUnchanged(stage,instances,key,scale,budget){
  if(!stage||stage.selected.length!==instances.length)return null;
  // Check all identities before mutating retained metadata.

  for(let i=0;i<instances.length;i++){
    const instance=instances[i],previous=stage.selected[i];
    const tier=selectedTier(instance[key],instance,scale,budget);
    if(previous.id!==instance.id||previous.tier!==tier)return null;
  }
  let max=0;
  for(let i=0;i<instances.length;i++){
    const instance=instances[i],previous=stage.selected[i];
    previous.error_px=previous.tier?projectedError(instance[key][previous.tier-1],instance,scale):0;
    max=Math.max(max,previous.error_px);
  }
  stage.max_error_px=max;
  return stage;
}
