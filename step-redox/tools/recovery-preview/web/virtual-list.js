// Fixed-height retained DOM window. Geometry metadata stays in the model;
// only rows near the scroll viewport become DOM nodes.
export class VirtualRows {
  #root;
  #content;
  #window;
  #render;
  #height;
  #rows=[];
  #start=-1;
  #end=-1;
  #scheduled=false;
  constructor(root, render, height=28) {
    this.#root=root;this.#render=render;this.#height=height;
    this.#content=document.createElement("div");
    this.#content.className="virtual-content";
    this.#window=document.createElement("div");
    this.#window.className="virtual-window";
    this.#content.append(this.#window);
    root.replaceChildren(this.#content);
    root.addEventListener("scroll",()=>this.#schedule(),{passive:true});
    new ResizeObserver(()=>this.#schedule()).observe(root);
    root.addEventListener("keydown",event=>this.#navigate(event));
  }
  setRows(rows, resetScroll=false) {
    this.#rows=rows;
    this.#content.style.height=rows.length*this.#height+"px";
    if(resetScroll)this.#root.scrollTop=0;
    this.#update(true);
  }
  #schedule() {
    if(this.#scheduled)return;
    this.#scheduled=true;
    requestAnimationFrame(()=>{this.#scheduled=false;this.#update(false);});
  }
  #update(force) {
    const count=this.#rows.length, overscan=12;
    const start=Math.min(count,Math.max(0,Math.floor(this.#root.scrollTop/this.#height)-overscan));
    const end=Math.min(count,Math.ceil((this.#root.scrollTop+this.#root.clientHeight)/this.#height)+overscan);
    if(!force&&start===this.#start&&end===this.#end)return;
    this.#start=start;this.#end=end;
    const focused=this.#root.contains(document.activeElement)?Number(document.activeElement.dataset.rowIndex):null;
    const fragment=document.createDocumentFragment();
    for(let i=start;i<end;i++){
      const row=this.#render(this.#rows[i]);
      row.dataset.rowIndex=String(i);
      row.style.height=this.#height+"px";
      fragment.append(row);
    }
    this.#window.style.transform="translateY("+start*this.#height+"px)";
    this.#window.replaceChildren(fragment);
    if(focused!=null)this.#window.querySelector('button[data-row-index="'+focused+'"]')?.focus({preventScroll:true});
  }
  #navigate(event) {
    if(event.key!=="ArrowDown"&&event.key!=="ArrowUp")return;
    const button=event.target.closest("button[data-row-index]");
    if(!button)return;
    const direction=event.key==="ArrowDown"?1:-1;
    let index=Number(button.dataset.rowIndex)+direction;
    while(index>=0&&index<this.#rows.length){
      this.#root.scrollTop=Math.max(0,index*this.#height-this.#root.clientHeight/2);
      this.#update(true);
      const next=this.#window.querySelector('button[data-row-index="'+index+'"]');
      if(next){event.preventDefault();next.focus({preventScroll:true});return;}
      index+=direction;
    }
  }
}
