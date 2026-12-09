// Edits the current generation policy, not the immutable external reference.
const clone=value=>structuredClone(value);
const el=(tag,cls,value)=>{const node=document.createElement(tag);if(cls)node.className=cls;if(value!=null)node.textContent=value;return node;};
const pretty=value=>Number(value.toPrecision(5)).toString();
const inputValue=value=>Number.isFinite(value)?String(value):"";
const targetCount=(size,source)=>size.kind==="triangles"?Math.min(source,size.value):Math.max(1,Math.floor(source*size.value));
function number(label,value,onChange,{min=0,max,step="any"}={}){
  const root=el("label","policy-field",label),input=el("input");
  input.type="number";input.min=String(min);if(max!=null)input.max=String(max);input.step=step;input.value=inputValue(value);
  input.addEventListener("input",()=>onChange(input.value===""?NaN:input.valueAsNumber));
  root.append(input);return root;
}
function toggle(label,value,change){
  const root=el("label","policy-check"),input=el("input");input.type="checkbox";input.checked=value;
  input.onchange=()=>change(input.checked);root.append(input,document.createTextNode(label));return root;
}
function button(label,action){
  const node=el("button",null,label);node.type="button";node.onclick=action;return node;
}
export class PolicyEditor{
  #root;#status;#change;#draft=null;#defaults=null;#summary=null;#scope=null;#selected=null;#busy=false;#dirty=false;#appliedSignature=null;
  constructor(root,status,onChange){this.#root=root;this.#status=status;this.#change=onChange;}
  get config(){return this.#draft;}
  get dirty(){return this.#dirty;}
  reset(defaults=null,config=null){
    this.#defaults=defaults?clone(defaults):null;this.#draft=config?clone(config):null;
    this.#summary=null;this.#scope=null;this.#selected=null;this.#dirty=false;this.#appliedSignature=null;this.render();
  }
  load(summary){
    this.#summary=summary;this.#draft=clone(summary.config);this.#appliedSignature=JSON.stringify(summary.config);this.#dirty=false;this.render();
  }
  select(mesh){if(this.#selected===mesh)return;this.#selected=mesh;this.render();}
  setBusy(value){if(this.#busy===value)return;this.#busy=value;this.#syncBusy();}
  #syncBusy(){for(const control of this.#root.querySelectorAll("input,select,button"))control.disabled=this.#busy;}
  #policy(){return this.#scope==null?this.#draft.default:this.#draft.overrides[this.#scope];}
  #changed(){this.#dirty=JSON.stringify(this.#draft)!==this.#appliedSignature;this.#status.textContent=this.#dirty?"Edited · apply":"Applied";this.#change();}
  validate(){
    if(!this.#draft)return "Load a model first.";
    const cluster=this.#draft.cluster;
    if(cluster&&(!Number.isInteger(cluster.max_triangles)||cluster.max_triangles<4||cluster.max_triangles>256||!Number.isInteger(cluster.quantization_bits)||cluster.quantization_bits<8||cluster.quantization_bits>24||!Number.isSafeInteger(cluster.minimum_triangles)||cluster.minimum_triangles<0||cluster.minimum_triangles>4294967295))return "Cluster capacity 4–256 triangles, quantization 8–24 bits and nonnegative minimum required.";
    const policies=[["all",this.#draft.default],...Object.entries(this.#draft.overrides)];
    for(const [scope,policy] of policies){
      if(!Number.isSafeInteger(policy.minimum_triangles)||policy.minimum_triangles<0||policy.minimum_triangles>4294967295)return "Minimum triangles must be a nonnegative integer.";
      let previous=null;
      for(const target of policy.targets){
        const {kind,value}=target.size;
        if(kind==="fraction"?(!Number.isFinite(value)||value<=0||value>=1):(!Number.isSafeInteger(value)||value<1||value>4294967295))return "Enter a retained percentage between 0 and 100 or a positive triangle count.";
        if(previous?.kind===kind&&previous.value<=value)return "Tier targets must strictly decrease.";
        if(!Number.isFinite(target.error)||target.error<0||target.error>3.402823466e38)return "Every tier error must be finite and nonnegative.";
        previous=target.size;
      }
      const affected=this.#summary.mesh_catalogue.filter(m=>scope==="all"?!Object.hasOwn(this.#draft.overrides,m.id):m.id===Number(scope));
      for(const mesh of affected){
        let count=mesh.triangles;
        for(const target of policy.targets){
          const next=targetCount(target.size,mesh.triangles);
          if(next>count)return "Mixed target units increase the triangle count for mesh #"+mesh.id+". Reorder the tiers or adjust their limits.";
          count=next;
        }
      }
    }
    return null;
  }
  render(){
    this.#root.replaceChildren();
    if(!this.#draft||!this.#summary){this.#status.textContent="Load a model";return;}
    if(this.#scope!=null&&!Object.hasOwn(this.#draft.overrides,this.#scope))this.#scope=null;
    const engine=el("label","policy-field","Generation algorithm");
    const selector=el("select");selector.id="lodAlgorithm";
    selector.append(new Option("Whole-mesh index tiers","numeric"),new Option("Cluster hierarchy (experimental)","cluster"));
    selector.value=this.#draft.cluster?"cluster":"numeric";
    selector.onchange=()=>{
      this.#draft.cluster=selector.value==="cluster"?clone(this.#summary.cluster_defaults):null;
      this.#changed();this.render();
    };
    engine.append(selector);this.#root.append(engine);
    const cluster=this.#draft.cluster;
    if(cluster){
      const section=el("div","policy-tier");
      section.append(el("strong",null,"Hierarchy settings"),
        number("Max triangles per cluster",cluster.max_triangles,value=>{cluster.max_triangles=value;this.#changed();},{min:4,max:256,step:1}),
        number("Quantization bits",cluster.quantization_bits,value=>{cluster.quantization_bits=value;this.#changed();},{min:8,max:24,step:1}),
        number("Cluster minimum triangles",cluster.minimum_triangles,value=>{cluster.minimum_triangles=value;this.#changed();},{step:1}),
        toggle("Lock geometric boundaries",cluster.lock_boundaries,value=>{cluster.lock_boundaries=value;this.#changed();}),
        toggle("Protect primary/secondary UV seams",cluster.protect_uv,value=>{cluster.protect_uv=value;this.#changed();}),
        el("p","small muted","Uses the actual cluster DAG builder and source-relative cut selector. Vessel clustering is experimental; excluded meshes retain source geometry."));
      this.#root.append(section);
    }
    const nav=el("div","policy-scope");
    nav.append(button("All meshes",()=>{this.#scope=null;this.render();}));
    const scope=el("select");scope.setAttribute("aria-label","Mesh policy scope");
    scope.append(new Option("Global defaults","all"));
    for(const key of Object.keys(this.#draft.overrides))scope.append(new Option("Mesh #"+key,key));
    scope.value=this.#scope==null?"all":String(this.#scope);
    scope.onchange=()=>{this.#scope=scope.value==="all"?null:Number(scope.value);this.render();};
    nav.append(scope);
    if(this.#selected!=null){
      const id=this.#selected,has=Object.hasOwn(this.#draft.overrides,id);
      nav.append(button((has?"Edit":"Customize")+" mesh #"+id,()=>{
        if(!has){this.#draft.overrides[id]=clone(this.#draft.default);this.#changed();}
        this.#scope=id;this.render();
      }));
    }
    const policy=this.#policy();
    const meshes=this.#scope==null?this.#summary.mesh_catalogue:this.#summary.mesh_catalogue.filter(m=>m.id===this.#scope);
    const affected=meshes.filter(m=>this.#scope!=null||!Object.hasOwn(this.#draft.overrides,m.id));
    const triangles=affected.reduce((sum,m)=>sum+m.triangles*m.instances,0);
    const count=affected.reduce((sum,m)=>sum+m.instances,0);
    const description=el("p","small muted",affected.length+" definitions · "+count+" instances · "+triangles.toLocaleString()+" source triangles");
    if(this.#scope!=null&&meshes.length)description.append(document.createTextNode(" · "+pretty(meshes[0].extent_m)+" m mesh extent"+(meshes[0].alpha_tested?" · alpha-tested":"")));
    this.#root.append(nav,description);
    const estimates=[];
    this.#root.append(
      toggle("Exact planar prepass",policy.planar,value=>{policy.planar=value;this.#changed();}),
      toggle("Preserve alpha-tested meshes",policy.preserve_alpha_tested,value=>{policy.preserve_alpha_tested=value;this.#changed();this.render();}),
      number("Skip meshes below triangles",policy.minimum_triangles,value=>{policy.minimum_triangles=value;for(const refresh of estimates)refresh();this.#changed();},{step:1})
    );
    if(!cluster){
    const note=el("p","small muted","Each numeric tier targets a percentage of the original triangles or an exact triangle cap per mesh. Error is relative to each mesh extent (%) or absolute (m); switching units reinterprets the stored limit. Topology and attributes may limit reduction.");
    this.#root.append(note);
    const rows=el("div","policy-tiers");
    for(const [index,target] of policy.targets.entries()){
      const card=el("div","policy-tier"),heading=el("div","policy-tier-heading");
      const estimate=el("span","muted small");
      const updateEstimate=()=>{
        let total=0;
        for(const m of affected){
          const skipped=m.triangles<policy.minimum_triangles||(policy.preserve_alpha_tested&&m.alpha_tested);
          total+=(skipped?m.triangles:targetCount(target.size,m.triangles))*m.instances;
        }
        estimate.textContent=Number.isFinite(total)?total.toLocaleString()+" target tris":"Invalid target";
      };
      heading.append(el("strong",null,"Target "+(index+1)),estimate,button("Remove",()=>{policy.targets.splice(index,1);this.#changed();this.render();}));
      card.append(heading);
      const fields=el("div","policy-target-fields");
      const absoluteCount=target.size.kind==="triangles";
      const sizeField=number(absoluteCount?"Triangles per mesh":"Retain %",target.size.value*(absoluteCount?1:100),value=>{
        target.size.value=value/(absoluteCount?1:100);updateEstimate();this.#changed();
      },absoluteCount?{min:1,step:1}:{max:100});
      const sizeUnits=el("select");sizeUnits.setAttribute("aria-label","Tier triangle target units");
      sizeUnits.append(new Option("Retained %","fraction"),new Option("Triangle cap","triangles"));
      sizeUnits.value=target.size.kind;
      sizeUnits.onchange=()=>{
        // Convert using the selected definition, or the largest affected definition.
        const source=affected.reduce((largest,m)=>Math.max(largest,m.triangles),2);
        const count=targetCount(target.size,source);
        target.size=sizeUnits.value==="triangles"?{kind:"triangles",value:Math.max(1,count)}:{kind:"fraction",value:Math.min(count,source-1)/source};
        this.#changed();this.render();
      };
      fields.append(sizeField,sizeUnits);
      const errorField=number(target.absolute?"Error (m)":"Error (% extent)",target.error*(target.absolute?1:100),value=>{target.error=value/(target.absolute?1:100);this.#changed();});
      fields.append(errorField);
      const units=el("select");units.setAttribute("aria-label","Tier error units");units.append(new Option("Relative (%)","relative"),new Option("Absolute (m)","absolute"));units.value=target.absolute?"absolute":"relative";
      units.onchange=()=>{target.absolute=units.value==="absolute";this.#changed();this.render();};
      fields.append(units);card.append(fields);
      for(const [key,label] of [["lock_border","Lock borders"],["permissive","Permit seam collapse"],["prune","Prune disconnected pieces"]])card.append(toggle(label,target[key],value=>{target[key]=value;this.#changed();}));
      estimates.push(updateEstimate);updateEstimate();rows.append(card);
    }
    this.#root.append(rows);
    if(policy.targets.length<64)this.#root.append(button("Add coarser reduction target",()=>{
      const last=policy.targets.at(-1),size=last?.size??{kind:"fraction",value:1};
      const value=size.kind==="triangles"?Math.floor(size.value/2):size.value/2;
      if(value<=0)return;
      policy.targets.push({size:{kind:size.kind,value},error:last?.error??.0025,absolute:last?.absolute??false,lock_border:last?.lock_border??false,permissive:last?.permissive??false,prune:last?.prune??false});
      this.#changed();this.render();
    }));
    }else this.#root.append(el("p","small muted","Cluster levels are generated by the hierarchy, not the whole-mesh target table. The numeric targets are retained when switching modes."));
    if(this.#scope!=null)this.#root.append(button("Use global policy for mesh #"+this.#scope,()=>{delete this.#draft.overrides[this.#scope];this.#scope=null;this.#changed();this.render();}));
    this.#root.append(button("Restore model defaults",()=>{this.#draft=clone(this.#defaults);this.#scope=null;this.#changed();this.render();}));
    this.#status.textContent=this.#dirty?"Edited · apply":"Applied";
    this.#syncBusy();
  }
}
