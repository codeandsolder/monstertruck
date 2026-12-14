use std::{collections::{HashMap, HashSet}, time::Instant, hint::black_box};
use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
type P = [f64;2];
type T = [usize;3];
type E = [usize;2];
struct Case { name: String, p: Vec<P>, rings: Vec<Vec<usize>>, retained: usize }
impl Case {
 fn edges(&self)->Vec<E> { self.rings.iter().flat_map(|r| r.iter().copied().zip(r.iter().copied().cycle().skip(1)).map(|(a,b)|[a,b])).collect() }
}
fn ori(a:P,b:P,c:P)->f64 { robust::orient2d(robust::Coord{x:a[0],y:a[1]},robust::Coord{x:b[0],y:b[1]},robust::Coord{x:c[0],y:c[1]}) }
fn canonical(mut t:T,p:&[P])->T { if ori(p[t[0]],p[t[1]],p[t[2]])<0. {t.swap(1,2)} t }
fn spade(c:&Case)->Result<Vec<T>,String>{
 let edges=c.edges(); let mut conflict=false;
 let cdt=ConstrainedDelaunayTriangulation::<Point2<f64>>::try_bulk_load_cdt(c.p.iter().map(|p|Point2::new(p[0],p[1])).collect(),edges.clone(),|_|conflict=true).map_err(|e|format!("{e:?}"))?;
 if conflict || cdt.num_constraints()!=edges.len() || cdt.num_vertices()!=c.p.len(){return Err("constraint or vertex loss".into())}
 let mut remaining:rustc_hash::FxHashSet<_>=edges.iter().copied().collect();
 let mut inside=vec![false;cdt.num_all_faces()]; let mut queue=Vec::new(); let mut outside=Vec::new();
 for edge in cdt.directed_edges().filter(|e|e.is_constraint_edge()){
  let pair=[edge.from().index(),edge.to().index()];
  if remaining.remove(&pair){
   let face=edge.face().as_inner().ok_or("boundary exterior")?;
   outside.push(edge.rev().face().index());
   if !inside[face.index()]{inside[face.index()]=true;queue.push(face)}
  }
 }
 if !remaining.is_empty(){return Err("missing edges".into())}
 while let Some(face)=queue.pop(){for edge in face.adjacent_edges(){if !edge.is_constraint_edge(){let other=edge.rev().face().as_inner().ok_or("exterior leak")?;if !inside[other.index()]{inside[other.index()]=true;queue.push(other)}}}}
 if outside.iter().any(|&i|inside[i]){return Err("outside leak".into())}
 Ok(cdt.inner_faces().filter(|f|inside[f.index()]).map(|f|f.vertices().map(|v|v.index())).collect())
}
fn cdt(c:&Case)->Result<Vec<T>,String>{
 let p=c.p.iter().map(|p|(p[0],p[1])).collect::<Vec<_>>();
 let e=c.edges().into_iter().map(|[a,b]|(a,b)).collect::<Vec<_>>();
 Ok(cdt::triangulate_with_edges(&p,&e).map_err(|e|format!("{e:?}"))?.into_iter().map(|(a,b,c)|[a,b,c]).collect())
}
fn ghx(c:&Case)->Result<Vec<T>,String>{
 use ghx_constrained_delaunay::{types::Edge,glam::DVec2,constrained_triangulation_from_2d_vertices,constrained_triangulation::ConstrainedTriangulationConfiguration,triangulation::TriangleOrientation};
 let p=c.p.iter().map(|p|DVec2::new(p[0],p[1])).collect::<Vec<_>>();
 let e=c.edges().into_iter().map(|[a,b]|Edge::new(b as _,a as _)).collect::<Vec<_>>();
 Ok(constrained_triangulation_from_2d_vertices(&p,&e,ConstrainedTriangulationConfiguration{triangle_orientation:TriangleOrientation::CounterClockwise}).map_err(|e|e.msg)?.triangles.into_iter().map(|t|t.map(|i|i as usize)).collect())
}
fn axiolid(c:&Case)->Result<Vec<T>,String>{
 use axiolid_triangulate::{Ring,triangulate_domain};
 let p=c.p.iter().map(|p|axiolid_core::Point2::new(p[0],p[1])).collect::<Vec<_>>();
 let rings=c.rings.iter().enumerate().map(|(i,r)|{let r=r.iter().map(|&v|v as u32).collect::<Vec<_>>();if i==0{Ring::outer(r)}else{Ring::hole(r)}}).collect::<Vec<_>>();
 let t=triangulate_domain(&p,&[],&rings).map_err(|e|format!("{e:?}"))?;
 Ok(t.triangles().chunks_exact(3).map(|t|[t[0] as usize,t[1] as usize,t[2] as usize]).collect())
}
fn itriangle(c:&Case)->Result<Vec<T>,String>{
 use i_triangle::float::triangulatable::Triangulatable;
 if c.retained!=0{return Err("not applicable: retained vertices".into())}
 let shape=c.rings.iter().map(|r|r.iter().map(|&i|c.p[i]).collect::<Vec<_>>()).collect::<Vec<_>>();
 let m=shape.triangulate_as::<i64>().to_triangulation::<u32>();
 let mut ids=HashMap::with_capacity(c.p.len());
 for (i,p) in c.p.iter().enumerate(){ids.insert(p.map(f64::to_bits),i);}
 // Strict original-coordinate identity, as required by Monstertruck planar.
 let mapping=m.points.iter().map(|p|ids.get(&p.map(f64::to_bits)).copied().ok_or("coordinate quantization or invented vertex".to_owned())).collect::<Result<Vec<_>,_>>()?;
 Ok(m.indices.chunks_exact(3).map(|t|[mapping[t[0] as usize],mapping[t[1] as usize],mapping[t[2] as usize]]).collect())
}
fn verify(c:&Case,t:&[T])->Result<(),String>{
 let expected=c.p.len()+c.retained+2*(c.rings.len()-1)-2;
 if t.len()!=expected{return Err(format!("face count {} != {expected}",t.len()))}
 let boundary:HashSet<_>=c.edges().into_iter().collect();let mut es=HashMap::<E,(usize,usize)>::new();let mut used=HashSet::new();
 for &tri in t{
  if tri.iter().any(|&i|i>=c.p.len()){return Err("invalid index".into())}
  let [a,b,d]=canonical(tri,&c.p);
  if ori(c.p[a],c.p[b],c.p[d])<=0.{return Err("degenerate face".into())}
  used.extend([a,b,d]);
  for [x,y,z] in [[a,b,d],[b,d,a],[d,a,b]]{
   if es.insert([x,y],(z,0)).is_some(){return Err("overlapping or duplicate directed edge".into())}
  }
 }
 if used.len()!=c.p.len(){return Err("vertex loss".into())}
 let recovered:HashSet<_>=es.keys().filter(|&&[a,b]|!es.contains_key(&[b,a])).copied().collect();
 if recovered!=boundary{return Err("incorrect directed boundary".into())}
 // Check local CDT property with adaptive exact-sign predicates.
 let coord=|i:usize|robust::Coord{x:c.p[i][0],y:c.p[i][1]};
 for (&[a,b],&(d,_)) in &es{if a<b{if let Some(&(e,_))=es.get(&[b,a]){
  if robust::incircle(coord(a),coord(b),coord(d),coord(e))>0. && ori(c.p[d],c.p[e],c.p[b])>0. && ori(c.p[e],c.p[d],c.p[a])>0.{return Err("non-Delaunay interior edge".into())}
 }}}
 Ok(())
}
fn case(name:&str,p:Vec<P>,rings:Vec<Vec<usize>>,retained:usize)->Case{Case{name:name.into(),p,rings,retained}}
fn cases()->Vec<Case>{
 let mut out=vec![
 case("mt-annulus",vec![[0.,0.],[4.,0.],[4.,4.],[0.,4.],[1.,1.],[1.,3.],[3.,3.],[3.,1.]],vec![vec![0,1,2,3],vec![4,5,6,7]],0),
 case("mt-concave-two-holes-retained",vec![[0.,0.],[8.,0.],[8.,8.],[5.,8.],[5.,3.],[3.,3.],[3.,8.],[0.,8.],[1.,4.],[1.,6.],[2.,6.],[2.,4.],[6.,4.],[6.,6.],[7.,6.],[7.,4.],[4.,1.]],vec![vec![0,1,2,3,4,5,6,7],vec![8,9,10,11],vec![12,13,14,15]],1),
 case("mt-adjacent-float",vec![[1.,1.],[1_f64.next_up(),1.],[1_f64.next_up(),1_f64.next_up()],[1.,1_f64.next_up()]],vec![vec![0,1,2,3]],0)
 ];
 for n in [2,8,24]{for sides in [8,32]{
  let width=n as f64*4.+2.;
  let mut p=vec![[0.,0.],[width,0.],[width,width],[0.,width]];
  let mut rings=vec![vec![0,1,2,3]];
  for y in 0..n{for x in 0..n{
   let start=p.len();for i in 0..sides{
    let a=-(i as f64)*std::f64::consts::TAU/sides as f64;
    p.push([3.+4.*x as f64+a.cos(),3.+4.*y as f64+a.sin()]);
   }
   rings.push((start..p.len()).collect());
  }}
  out.push(case(&format!("synthetic-perforated-{n}x{n}-{sides}"),p,rings,0))
 }}
 out
}
fn main(){
 let algs:[(&str,fn(&Case)->Result<Vec<T>,String>);5]=[("patched-spade",spade),("cdt",cdt),("ghx",ghx),("axiolid",axiolid),("i_triangle-i64",itriangle)];
 let args=std::env::args().skip(1).collect::<Vec<_>>();
 println!("case,vertices,holes,algorithm,status,median_us,min_us");
 for c in cases(){if !args.is_empty()&&!args.iter().any(|a|c.name.contains(a)){continue}
 let mut valid=Vec::new();
 for (name,f) in algs{
  let test=std::panic::catch_unwind(||f(&c).and_then(|t|verify(&c,&t)));
  match test{Ok(Ok(()))=>valid.push((name,f,Vec::new())),Ok(Err(e))=>println!("{},{},{},{},FAIL:{:?},,",c.name,c.p.len(),c.rings.len()-1,name,e),Err(_)=>println!("{},{},{},{},PANIC,,",c.name,c.p.len(),c.rings.len()-1,name)}
 }
 for r in 0..9{let n=valid.len();for i in 0..n{
  let (_,f,times)=&mut valid[(i+r)%n];
  let reps=(8192/c.p.len()).clamp(1,512);let start=Instant::now();
  for _ in 0..reps{black_box(f(black_box(&c)).unwrap());}
  times.push(start.elapsed().as_secs_f64()*1e6/reps as f64);
 }}
 for (name,_,mut times) in valid{times.sort_by(f64::total_cmp);println!("{},{},{},{},PASS,{:.3},{:.3}",c.name,c.p.len(),c.rings.len()-1,name,times[4],times[0])}
 }
}
