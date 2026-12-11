const svgNS="http://www.w3.org/2000/svg";
const number=value=>new Intl.NumberFormat(undefined,{maximumSignificantDigits:5}).format(value);

// A placement or tolerance wrapper owns the same authored base sketch as
// its operand. A Boolean or other composite does not invent a single sketch.
export function profileSketchesForNode(nodes,id){
  const seen=new Set();
  while(id!=null&&!seen.has(id)){
    seen.add(id);
    const node=nodes[id];
    if(!node)return [];
    if(node.sketches?.length)return node.sketches;
    const parameters=node.parameters;
    if(!(parameters?.Transform||parameters?.SolverTolerance||parameters?.Pattern))return [];
    id=node.children[0];
  }
  return [];
}

function element(tag,attributes={}){
  const node=document.createElementNS(svgNS,tag);
  for(const [key,value] of Object.entries(attributes))node.setAttribute(key,String(value));
  return node;
}

function bounds(loops){
  let min=[Infinity,Infinity],max=[-Infinity,-Infinity];
  for(const loop of loops)for(const curve of loop)for(const [x,y] of curve){
    min=[Math.min(min[0],x),Math.min(min[1],y)];
    max=[Math.max(max[0],x),Math.max(max[1],y)];
  }
  return min.every(Number.isFinite)&&max.every(Number.isFinite)?{min,max}:null;
}

function sketchFigure(sketch){
  const figure=document.createElement("figure");
  figure.className="profile-sketch";
  const caption=document.createElement("figcaption");
  caption.textContent=sketch.label+" · sketch-local XY (mm)";
  figure.append(caption);
  const extent=bounds(sketch.loops);
  if(!extent){
    const note=document.createElement("p");
    note.textContent=sketch.error||"No drawable profile curves";
    figure.append(note);
    return figure;
  }
  const {min,max}=extent;
  const width=max[0]-min[0],height=max[1]-min[1];
  const center=min.map((value,i)=>value+(max[i]-value)/2);
  const span=Math.max(width,height);
  const axis=sketch.axis;
  let axisPoint,axisDirection;
  if(axis){
    const [x,y]=axis.origin_mm,[dx,dy]=axis.direction;
    const length=Math.hypot(dx,dy);
    axisDirection=length>1e-12?[dx/length,dy/length]:null;
    const projection=axisDirection?(center[0]-x)*axisDirection[0]+(center[1]-y)*axisDirection[1]:0;
    axisPoint=axisDirection?[x+projection*axisDirection[0],y+projection*axisDirection[1]]:[x,y];
    for(let i=0;i<2;i++){
      min[i]=Math.min(min[i],axisPoint[i]);max[i]=Math.max(max[i],axisPoint[i]);
    }
  }
  const fitSpan=Math.max(max[0]-min[0],max[1]-min[1],span||1);
  const pad=fitSpan*.08;
  const view=[min[0]-pad,-max[1]-pad,max[0]-min[0]+2*pad,max[1]-min[1]+2*pad];
  const svg=element("svg",{viewBox:view.join(" "),role:"img","aria-label":sketch.label+" recovered profile",preserveAspectRatio:"xMidYMid meet"});
  if(axisPoint){
    const [x,y]=axisPoint;
    if(axisDirection){
      const [dx,dy]=axisDirection,d=2*fitSpan;
      svg.append(element("line",{class:"profile-axis",x1:x-d*dx,y1:-y+d*dy,x2:x+d*dx,y2:-y-d*dy,"vector-effect":"non-scaling-stroke"}));
    }else{
      svg.append(element("circle",{class:"profile-axis-point",cx:x,cy:-y,r:fitSpan*.015,"vector-effect":"non-scaling-stroke"}));
    }
  }
  for(const loop of sketch.loops)for(const curve of loop){
    if(curve.length<2)continue;
    svg.append(element("polyline",{class:"profile-curve",points:curve.map(([x,y])=>x+","+(-y)).join(" "),"vector-effect":"non-scaling-stroke"}));
  }
  figure.append(svg);
  const note=document.createElement("div");
  note.className="profile-caption";
  note.textContent=number(width)+" × "+number(height)+" mm · "+sketch.loops.length+(sketch.loops.length===1?" loop":" loops");
  if(axis){
    const inPlane=Math.abs(axis.origin_mm[2])<=Math.max(span,1)*1e-9&&Math.abs(axis.direction[2])<=1e-9;
    note.textContent+=" · "+(inPlane?"Rotation axis":"Rotation axis projected");
  }
  figure.append(note);
  return figure;
}

export function renderProfileSketches(sketches){
  const root=document.createElement("div");
  root.className="profile-sketches";
  for(const sketch of sketches)root.append(sketchFigure(sketch));
  return root;
}
