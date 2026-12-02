// Synthetic public geometry; no stock KSP or mod artwork.
export function demoAsset(){
  const mesh=(vertices,indices)=>({vertices,indices});
  const vertex=(x,y,z,nx,ny,nz,u,v)=>[x,y,z,nx,ny,nz,u,v,1,1,1,0,0,0,0,0];
  const vertices=[],indices=[],size=16;
  for(let y=0;y<=size;y++)for(let x=0;x<=size;x++){
    const u=x/size,v=y/size;vertices.push(vertex(u-0.5,v-0.5,0,0,0,1,u,v));
  }
  for(let y=0;y<size;y++)for(let x=0;x<size;x++){
    const a=y*(size+1)+x,b=a+1,c=a+size+1,d=c+1;
    indices.push(a,b,d,a,d,c);
  }
  const cylinder=[],tubeIndices=[],sides=64,rings=8;
  for(let j=0;j<=rings;j++)for(let i=0;i<=sides;i++){
    const u=i/sides,v=j/rings,angle=u*Math.PI*2;
    const x=Math.cos(angle),z=Math.sin(angle);
    cylinder.push(vertex(x*.32,(v-.5)*1.6,z*.32,x,0,z,u,v));
  }
  for(let j=0;j<rings;j++)for(let i=0;i<sides;i++){
    const a=j*(sides+1)+i,b=a+1,c=a+sides+1,d=c+1;
    tubeIndices.push(a,c,b,b,c,d);
  }
  const instance=(mesh,part,material,x,y,z)=>({mesh,part,reference:0,submesh:0,material,transform:[[1,0,0,0],[0,1,0,0],[0,0,1,0],[x,y,z,1]]});
  return {schema:"monstertruck-lod-asset-v1",name:"Procedural tank and panels",units:"m",policy:"static",meshes:[mesh(vertices,indices),mesh(cylinder,tubeIndices)],
    instances:[instance(0,0,"Panel",-.95,0,0),instance(1,1,"Tank",0,0,0),instance(0,2,"Panel",.95,0,0)]};
}
