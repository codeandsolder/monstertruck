// The wire format is a product DAG, not a fully expanded instance tree.
// Paths distinguish repeated uses of one authored definition.
export function indexAssembly(sections) {
  const products=new Map(), roots=[],notes=[];
  for(const section of sections){
    for(const product of section.products)products.set(product.key,product);
    roots.push(...section.roots);
    notes.push(...section.notes);
  }
  return {products,roots,notes};
}

function multiply(a,b){
  return a.map(row=>b.map((_,column)=>row.reduce((sum,value,k)=>sum+value*b[k][column],0)));
}
const identity=()=>[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]];

// Only selected occurrence paths need composed matrices. Recovery geometry
// remains in physical definition space, so instances share the same results.
export function occurrenceInfo(model,path,body=null){
  let product=model.products.get(path[0]),matrix=identity(),names=[],diagnostics=[];
  if(!product)return null;
  const root=product.key;
  names.push(product.name||product.identifier||product.key);
  for(const id of path.slice(1)){
    const usage=product.usages.find(item=>item.key===id);
    if(!usage)return null;
    product=model.products.get(usage.child);
    if(!product)return null;
    names.push(usage.name||product.name||product.key);
    if(usage.transform_mm&&matrix)matrix=multiply(matrix,usage.transform_mm);
    else matrix=null;
    if(usage.diagnostic)diagnostics.push(id+": "+usage.diagnostic);
  }
  if(matrix&&!matrix.flat().every(Number.isFinite)){
    matrix=null;diagnostics.push("Composed placement is not finite.");
  }
  if(body!=null&&!product.bodies.includes(body))return null;
  return {root,path:[...path],label:names.join(" / "),product:product.key,
    representation:product.representation,body,transform_mm:matrix,diagnostics};
}

// Mark matching definitions and their ancestors once, without traversing
// every occurrence. Expansion below is bounded by the requested row budget.
function matchingProducts(model,query){
  const matches=new Set(),parents=new Map(),usageMatches=new Set();
  for(const product of model.products.values()){
    const text=[product.name,product.identifier,product.key,product.representation,...product.bodies].join(" ").toLowerCase();
    if(text.includes(query))matches.add(product.key);
    for(const usage of product.usages){
      if(!parents.has(usage.child))parents.set(usage.child,[]);
      parents.get(usage.child).push(product.key);
      if((usage.key+" "+usage.name).toLowerCase().includes(query)){
        usageMatches.add(usage.key);matches.add(product.key);
      }
    }
  }
  const pending=[...matches];
  while(pending.length){
    for(const parent of parents.get(pending.pop())??[]){
      if(!matches.has(parent)){matches.add(parent);pending.push(parent);}
    }
  }
  return {matches,usageMatches};
}

export function assemblyRows(model,expanded,query,limit){
  const rows=[],pending=[];
  const filter=query?matchingProducts(model,query):null;
  for(let i=model.roots.length-1;i>=0;i--){
    const key=model.roots[i];
    if(!filter||filter.matches.has(key))pending.push({key,path:[key],depth:0,matched:false});
  }
  while(pending.length&&rows.length<limit){
    const row=pending.pop(),product=model.products.get(row.key);
    if(!product)continue;
    const pathKey=row.path.join("/");
    if(row.body){rows.push({...row,product,pathKey:pathKey+"/"+row.body});continue;}
    rows.push({...row,product,pathKey});
    if(!expanded.has(pathKey)&&!filter)continue;
    for(let i=product.usages.length-1;i>=0;i--){
      const usage=product.usages[i];
      const matched=row.matched||filter?.usageMatches.has(usage.key);
      if(!filter||matched||filter.matches.has(usage.child))
        pending.push({key:usage.child,path:[...row.path,usage.key],depth:row.depth+1,usage,matched});
    }
    for(let i=product.bodies.length-1;i>=0;i--){
      pending.push({key:row.key,path:row.path,depth:row.depth+1,body:product.bodies[i]});
    }
  }
  return {rows,more:pending.length>0};
}
