const SVG="http://www.w3.org/2000/svg";
function element(name,attributes={},text){
  const node=document.createElementNS(SVG,name);
  for(const [key,value] of Object.entries(attributes))node.setAttribute(key,String(value));
  if(text!=null)node.textContent=text;
  return node;
}
const fmt=new Intl.NumberFormat(undefined,{maximumSignificantDigits:4});
const integer=new Intl.NumberFormat();
const axis={left:44,right:274,top:15,bottom:112};
export class BudgetPlot{
  #svg;#onBudget;#curve=null;#budget=0;#active=false;#max=1;#knee=1;#marker;#current;#external;#cursor;#caption;
  constructor(svg,caption,onBudget){
    this.#svg=svg;this.#caption=caption;this.#onBudget=onBudget;
    svg.setAttribute("viewBox","0 0 288 140");
    svg.addEventListener("pointerdown",event=>{
      if(!this.#active||event.button!==0)return;
      const rect=svg.getBoundingClientRect();
      // The SVG is stretched to fill the plot width; map client coordinates
      // into the same viewBox used for the rendered transition points.
      const x=(event.clientX-rect.left)*288/rect.width;
      const fraction=Math.min(1,Math.max(0,(x-axis.left)/(axis.right-axis.left)));
      const target=axis.left+fraction*(axis.right-axis.left);
      let lo=0,hi=this.#curve.points.length-1;
      while(lo<hi){
        const mid=lo+Math.floor((hi-lo)/2);
        if(this.#x(this.#curve.points[mid].error)<target)lo=mid+1;else hi=mid;
      }
      const right=this.#curve.points[lo],left=this.#curve.points[Math.max(0,lo-1)];
      const nearest=target-this.#x(left.error)<=this.#x(right.error)-target?left:right;
      this.#onBudget(nearest.error);
    });
  }
  #x(error){return axis.left+(axis.right-axis.left)*Math.log1p(Math.max(0,error)/this.#knee)/Math.log1p(this.#max/this.#knee);}
  #y(triangles){return axis.bottom-(axis.bottom-axis.top)*triangles/Math.max(1,this.#curve.source);}
  setCurve(curve){
    this.#curve=curve;this.#svg.replaceChildren();
    if(!curve){this.#caption.textContent="Load a model to inspect its error/cost curve.";return;}
    this.#max=curve.points.at(-1).error||1;
    this.#knee=Math.max(Number.MIN_VALUE,this.#max*.01);
    const s=this.#svg;
    for(const fraction of [0,.5,1]){
      const y=this.#y(curve.source*fraction);
      s.append(element("line",{x1:axis.left,x2:axis.right,y1:y,y2:y,class:"budget-grid"}),
        element("text",{x:axis.left-5,y:y+3,"text-anchor":"end",class:"budget-axis"},fmt.format(curve.source*fraction)));
    }
    const ticks=[0,.5,1];
    for(const f of ticks){
      const error=this.#knee*Math.expm1(f*Math.log1p(this.#max/this.#knee));
      const x=this.#x(error);
      s.append(element("text",{x,y:128,"text-anchor":f===0?"start":f===1?"end":"middle",class:"budget-axis"},fmt.format(error)+" px"));
    }
    for(const key of ["external","current"]){
      const first=curve.points[0];
      let path="M"+axis.left+" "+this.#y(first[key]);
      let lastX=axis.left,lastY=this.#y(first[key]);
      const bins=new Map();
      for(const p of curve.points.slice(1))bins.set(Math.round(this.#x(p.error)*4)/4,this.#y(p[key]));
      for(const [x,y] of bins){
        if(y===lastY)continue;
        if(x!==lastX)path+="H"+x;
        path+="V"+y;
        lastX=x;lastY=y;
      }
      path+="H"+axis.right;
      s.append(element("path",{d:path,class:"budget-series "+key,fill:"none"}));
    }
    this.#marker=element("line",{y1:axis.top,y2:axis.bottom,class:"budget-marker"});
    this.#current=element("circle",{r:3,class:"budget-dot current"});
    this.#external=element("circle",{r:3,class:"budget-dot external"});
    this.#cursor=element("g");this.#cursor.append(this.#marker,this.#external,this.#current);s.append(this.#cursor);
    this.setBudget(this.#budget,this.#active);
  }
  setBudget(budget,active){
    this.#budget=budget;this.#active=active;
    if(!this.#curve)return;
    const point=JSON.parse(this.#curve.handle.cut_at(budget));
    const x=this.#x(Math.min(budget,this.#max));
    this.#cursor.style.display=active?"":"none";
    this.#marker.setAttribute("x1",x);this.#marker.setAttribute("x2",x);
    for(const [dot,key] of [[this.#current,"current"],[this.#external,"external"]]){
      dot.setAttribute("cx",x);dot.setAttribute("cy",this.#y(point[key]));
    }
    this.#caption.textContent=active
      ?"At "+fmt.format(budget)+" px: "+integer.format(point.current)+" current · "+integer.format(point.external)+" external tris"
      :"Switch to error-budget mode to select a cut on the curve.";
    this.#svg.classList.toggle("interactive",active);
  }
}
