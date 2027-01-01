'use strict';
// A supervisor for the opt-in v2 JSON-line validator, not a result cache.
const fs=require('node:fs'),path=require('node:path'),cp=require('node:child_process'),crypto=require('node:crypto'),zlib=require('node:zlib'),assert=require('node:assert/strict');
const MAX=64*1024*1024;
const hash=b=>crypto.createHash('sha256').update(b).digest('hex');
function hashFile(p){
 const fd=fs.openSync(p,'r');try{const h=crypto.createHash('sha256');const b=Buffer.allocUnsafe(1024*1024);let n,bytes=0;while((n=fs.readSync(fd,b))>0){h.update(b.subarray(0,n));bytes+=n;}return {sha256:h.digest('hex'),bytes};}finally{fs.closeSync(fd);}
}
function error(kind,message){const e=new Error(message);e.kind=kind;return e;}
function verifyIdentity(identity){
 const {exe,elf_sha256,kernel_blob,compressed_sha256,wasm_sha256,source_tree_sha,cargo_lock_sha256,protocol}=identity;
 assert(path.isAbsolute(exe)&&path.isAbsolute(kernel_blob)&&protocol==='occt-analyze-stream.v2');
 for(const v of [elf_sha256,compressed_sha256,wasm_sha256,cargo_lock_sha256])assert.match(v,/^[0-9a-f]{64}$/);
 assert.match(source_tree_sha,/^[0-9a-f]{40}$/);assert.equal(hashFile(exe).sha256,elf_sha256);
 const blob=fs.readFileSync(kernel_blob);assert.equal(hash(blob),compressed_sha256);const wasm=zlib.brotliDecompressSync(blob,{maxOutputLength:128*1024*1024});assert.equal(hash(wasm),wasm_sha256);
 const elf=fs.readFileSync(exe),at=elf.indexOf(blob);assert(at>=0&&elf.indexOf(blob,at+1)===-1,'expected exactly one matching embedded kernel');
 return Object.freeze({...identity});
}
function isReport(r,input,bytes,mesh){
 return r&&r.path===input&&r.bytes===bytes&&typeof r.brep_valid==='boolean'
 &&Number.isInteger(r.roots)&&Number.isInteger(r.transferred)&&Number.isInteger(r.solids)
 &&Number.isFinite(r.volume)&&Array.isArray(r.bbox)&&r.bbox.length===6&&r.bbox.every(Number.isFinite)
 &&(mesh? r.mesh&&/^[0-9a-f]{64}$/.test(r.mesh.sha256)&&Number.isSafeInteger(r.mesh.triangles):r.mesh===undefined);
}
function rss(pid){try{const r=fs.readFileSync('/proc/'+pid+'/status','utf8').match(/^VmRSS:\s*(\d+)\s*kB/m);return Number(r?.[1]??0);}catch(e){if(e.code==='ENOENT'||e.code==='ESRCH')return 0;throw e;}}
const validKeys=(v,expected)=>v&&typeof v==='object'&&!Array.isArray(v)&&JSON.stringify(Object.keys(v).sort())===JSON.stringify([...expected].sort());
class OcctSession {
 constructor({identity,compileMs=80_000,caseMs=80_000,rssKiB=4*1024*1024,shouldStop=()=>false,onStarted=()=>{}}){
  this.identity=verifyIdentity(identity);this.compileMs=compileMs;this.caseMs=caseMs;this.rssKiB=rssKiB;this.shouldStop=shouldStop;this.onStarted=onStarted;
  this.live=null;this.retired=null;this.busy=false;this.starts=[];
 }
 _close(p,cause){if(!p||p.dead)return;p.dead=true;
  if(this.live===p){this.live=null;this.retired=p.closed;}
  clearInterval(p.monitor);clearTimeout(p.timer);const waiting=p.waiting;p.waiting=null;
  try{p.proc.kill('SIGKILL');}catch{}
  if(waiting)waiting.reject(cause);
 }
 cancel(){this._close(this.live,error('cancelled','oracle cancelled; no positive result'));}
 trimIdle(maxKiB=2*1024*1024,minAvailableKiB=2*1024*1024){
  assert(!this.busy,'do not trim an active request');const p=this.live;if(!p)return false;
  const available=Number(fs.readFileSync('/proc/meminfo','utf8').match(/^MemAvailable:\s*(\d+)\s*kB/m)?.[1]??0);
  if(rss(p.proc.pid)>maxKiB||available<minAvailableKiB){this.cancel();return true;}return false;
 }
 _arm(p,ms,cause){assert(!p.waiting&&!p.dead);return new Promise((resolve,reject)=>{
  p.waiting={resolve,reject};
  p.timer=setTimeout(()=>this._close(p,error(cause,'oracle deadline; no result')),ms);
 });}
 _data(p,buf){if(p.dead)return;
  // Accept one exact framed response; never carry bytes or responses to another session.
  if(!p.waiting||p.size+buf.length>MAX){this._close(p,error('invalid','unsolicited or oversized oracle output'));return;}
  const idx=buf.indexOf(10);
  if(idx>=0&&idx!==buf.length-1){this._close(p,error('invalid','extra oracle response'));return;}
  p.parts.push(buf);p.size+=buf.length;if(idx<0)return;
  let frame;try{frame=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(Buffer.concat(p.parts,p.size)));}catch(e){this._close(p,error('invalid',String(e)));return;}
  const waiting=p.waiting;p.waiting=null;clearTimeout(p.timer);p.parts=[];p.size=0;waiting.resolve(frame);
 }
 async _new(){
  if(this.retired){let timer;try{await Promise.race([this.retired,new Promise((_,reject)=>{timer=setTimeout(()=>reject(error('startup','prior worker did not retire')),3000);})]);}finally{clearTimeout(timer);}this.retired=null;}
  if(this.shouldStop())throw error('cancelled','STOP present before worker launch');
  const {exe,elf_sha256}=this.identity;assert.equal(hashFile(exe).sha256,elf_sha256,'worker identity changed');
  const env={...process.env,RAYON_NUM_THREADS:'1',OMP_NUM_THREADS:'1',OPENBLAS_NUM_THREADS:'1',MKL_NUM_THREADS:'1',RUST_BACKTRACE:'0',UV_THREADPOOL_SIZE:'1'};
  for(const key of Object.keys(env))if(key.startsWith('LD_')||key==='GLIBC_TUNABLES')delete env[key];
  const started=new Date().toISOString(), t=process.hrtime.bigint(),proc=cp.spawn(exe,['analyze-stream'],{stdio:['pipe','pipe','pipe'],env});
  const p={proc,dead:false,id:0,waiting:null,parts:[],size:0,stderr:'',peak:0,session:crypto.randomUUID()};
  p.closed=new Promise(resolve=>proc.once('close',resolve));
  this.live=p;
  const start=this._arm(p,this.compileMs,'startup_timeout');
  proc.stdout.on('data',v=>this._data(p,v));proc.stderr.on('data',v=>{p.stderr=(p.stderr+v.toString()).slice(-8192);});
  proc.once('error',e=>this._close(p,error('spawn',String(e))));proc.stdin.on('error',e=>this._close(p,error('transport',String(e))));
  proc.once('close',(c,s)=>this._close(p,error('exit','oracle exited '+(s||c)+': '+p.stderr)));
  p.monitor=setInterval(()=>{try{if(this.shouldStop()){this._close(p,error('cancelled','STOP present'));return;}const r=rss(proc.pid);p.peak=Math.max(p.peak,r);if(r>this.rssKiB)this._close(p,error('rss_limit','oracle RSS limit'));}catch(e){this._close(p,error('monitor',String(e)));}},200);
  let hello;
  try{hello=await start;
   assert(validKeys(hello,['ready','engine_us','compile_us','max_requests'])&&hello.ready===this.identity.protocol&&hello.max_requests===128&&Number.isSafeInteger(hello.compile_us)&&Number.isSafeInteger(hello.engine_us)&&hello.compile_us>=0&&hello.engine_us>=0);
  }catch(e){this._close(p,e);if(e.kind==='cancelled')throw e;throw error('startup',String(e));}
  p.start={schema:'monstertruck-occt-worker-start.v2',session:p.session,identity:this.identity,started_at:started,ready_at:new Date().toISOString(),elapsed_ms:Number(process.hrtime.bigint()-t)/1e6,hello};
  try{this.onStarted(p.start);}catch(e){this._close(p,e);throw error('startup',String(e));}
  this.starts.push(p.start);return p;
 }
 async analyze(input,mesh,expected){
  if(this.busy)throw error('protocol','one job per worker at a time');this.busy=true;
  let p,id,t,started;try {
   if(this.shouldStop())throw error('cancelled','STOP present before request');
   assert(path.isAbsolute(input)&&fs.statSync(input).isFile());assert.equal(typeof mesh,'boolean');
   assert.match(expected.sha256,/^[0-9a-f]{64}$/);assert(Number.isSafeInteger(expected.bytes)&&expected.bytes>=0);assert.deepEqual(hashFile(input),expected,'candidate input changed');
   p=this.live??await this._new();if(this.shouldStop())throw error('cancelled','STOP present after worker startup');
   id=p.id++;p.stderr='';t=process.hrtime.bigint();started=new Date().toISOString();p.peak=rss(p.proc.pid);
   const fields={id,input,input_sha256:expected.sha256,input_bytes:expected.bytes,mesh};
   const wire=Buffer.from(JSON.stringify(fields)+'\n');if(wire.length>16384)throw error('invalid','input identity exceeds protocol bound');
   const answer=this._arm(p,this.caseMs,'timeout');p.proc.stdin.write(wire);const frame=await answer;
   const keys=['id','ok','input_bytes','input_sha256','mesh','elapsed_us',frame?.ok?'report':'error'];
   if(!(validKeys(frame,keys)&&frame.id===id&&typeof frame.ok==='boolean'&&frame.input_sha256===expected.sha256&&frame.input_bytes===expected.bytes&&frame.mesh===mesh&&Number.isSafeInteger(frame.elapsed_us)&&frame.elapsed_us>=0&&(frame.ok?isReport(frame.report,input,expected.bytes,mesh):typeof frame.error==='string')))throw error('invalid','invalid response identity or report');
   assert.deepEqual(hashFile(input),expected,'candidate bytes changed after dispatch');
   if(this.shouldStop())throw error('cancelled','STOP present after analysis');
   p.peak=Math.max(p.peak,rss(p.proc.pid));if(p.peak>this.rssKiB)throw error('rss_limit','oracle RSS limit after response');
   const result={frame,start:p.start,request:fields,started_at:started,elapsed_ms:Number(process.hrtime.bigint()-t)/1e6,peak_rss_kib:Math.max(p.peak,rss(p.proc.pid)),stderr:p.stderr};
   if(!frame.ok||p.id===128)this.cancel();return result;
  }catch(e){this._close(p??this.live,e);
   // A bad startup/identity is infrastructure evidence and must stop a run.
   if(!p||!t||e.kind==='startup'||e.kind==='cancelled'||e.code==='ERR_ASSERTION')throw e;
   if(!['timeout','rss_limit','exit','transport','invalid','monitor','spawn'].includes(e.kind))throw e;
   return {frame:null,start:p.start,request:{id,input,input_sha256:expected.sha256,input_bytes:expected.bytes,mesh},started_at:started,elapsed_ms:Number(process.hrtime.bigint()-t)/1e6,peak_rss_kib:p.peak,stderr:p.stderr,failure:{kind:e.kind,message:e.message}};
  }finally{this.busy=false;}
 }
}
module.exports={OcctSession,verifyIdentity,hashFile,isReport};
