'use strict';
const fs=require('node:fs'),path=require('node:path'),os=require('node:os'),assert=require('node:assert/strict'),zlib=require('node:zlib'),crypto=require('node:crypto');
const {OcctSession,hashFile}=require('./stream-client.cjs');
const dir=fs.mkdtempSync(path.join(os.tmpdir(),'occt-stream-controls-'));const mock=path.join(dir,'mock.cjs'),kernel_blob=path.join(dir,'mock.br');
const wasm=Buffer.from('A fixed non-executable mock payload for the unit test'),blob=zlib.brotliCompressSync(wasm);
assert(!blob.includes(Buffer.from('*/')));fs.writeFileSync(kernel_blob,blob);
const worker="'use strict';const path=require('node:path'),fs=require('node:fs'),r=require('node:readline').createInterface({input:process.stdin});\nconsole.log(JSON.stringify({ready:'occt-analyze-stream.v2',max_requests:128,engine_us:0,compile_us:0}));\nr.on('line',l=>{const {id,input,mesh,input_sha256,input_bytes}=JSON.parse(l);const common={id,mesh,input_sha256,input_bytes,elapsed_us:1};switch(path.basename(input)){\ncase 'hang':return;\ncase 'crash':process.exit(17);\ncase 'invalid':console.log('not json');return;\ncase 'bad':console.log(JSON.stringify({...common,ok:false,error:'invalid STEP'}));return;\ncase 'id':console.log(JSON.stringify({...common,id:id+1,ok:false,error:'wrong id'}));return;\ncase 'wrongsha':console.log(JSON.stringify({...common,input_sha256:'0'.repeat(64),ok:false,error:'wrong SHA'}));return;\ndefault:console.log(JSON.stringify({...common,ok:true,report:{path:input,bytes:fs.statSync(input).size,brep_valid:true,roots:1,solids:1,transferred:1,volume:6,bbox:[0,0,0,1,2,3],...(mesh?{mesh:{triangles:12,sha256:'f'.repeat(64)}}:{})}}));\n}});" ;
fs.writeFileSync(mock,Buffer.concat([Buffer.from('#!/usr/bin/env node\n'+worker+'\n/*'),blob,Buffer.from('*/\n')]),{mode:0o700});
const identity={exe:mock,elf_sha256:hashFile(mock).sha256,kernel_blob,compressed_sha256:hashFile(kernel_blob).sha256,wasm_sha256:crypto.createHash('sha256').update(wasm).digest('hex'),source_tree_sha:'1'.repeat(40),cargo_lock_sha256:'2'.repeat(64),protocol:'occt-analyze-stream.v2'};
for(const n of ['a','bad','hang','crash','invalid','id','wrongsha'])fs.writeFileSync(path.join(dir,n),n);
let stop=false;
const session=new OcctSession({identity,compileMs:3000,caseMs:300,shouldStop:()=>stop});
const go=(n,mesh=false,s=session)=>s.analyze(path.join(dir,n),mesh,hashFile(path.join(dir,n)));
(async()=>{try{
 assert((await go('a')).frame.ok);assert((await go('a',true)).frame.report.mesh);assert.equal(session.starts.length,1);
 for(let i=2;i<128;i++)assert((await go('a')).frame.ok);assert.equal(session.starts.length,1);assert.equal(session.live,null);assert((await go('a')).frame.ok);assert.equal(session.starts.length,2);assert(session.trimIdle(1,0));assert.equal(session.live,null);assert((await go('a')).frame.ok);assert.equal(session.starts.length,3);
 assert(!(await go('bad')).frame.ok);assert.equal(session.live,null);assert((await go('a')).frame.ok);assert.equal(session.starts.length,4);
 for(const [n,kind] of [['hang','timeout'],['crash','exit'],['invalid','invalid'],['id','invalid'],['wrongsha','invalid']]){const before=session.starts.length;const r=await go(n);assert.equal(r.frame,null);assert.equal(r.failure.kind,kind);assert.equal(session.live,null);assert((await go('a')).frame.ok);assert.equal(session.starts.length,before+1);}
 const hung=go('hang');setTimeout(()=>{stop=true;},20);await assert.rejects(hung,/STOP present/);assert.equal(session.live,null);stop=false;assert((await go('a')).frame.ok);
 await assert.rejects(session.analyze(path.join(dir,'a'),false,{sha256:'0'.repeat(64),bytes:1}),/candidate input changed/);assert.equal(session.live,null);
 // An unexpectedly modified executable/embedded payload is a hard setup error.
 assert.throws(()=>new OcctSession({identity:{...identity,wasm_sha256:'0'.repeat(64)}}));
 const tiny=new OcctSession({identity,compileMs:3000,caseMs:2000,rssKiB:1});
 try{const r=await go('hang',false,tiny);assert.equal(r.failure.kind,'rss_limit');assert.equal(tiny.live,null);}finally{tiny.cancel();}
 console.log('PASS model error/retirement, timeout, crash, broken JSON, wrong id/hash, STOP during request, wrong input hash, kernel mismatch, RSS limit');
 }finally{session.cancel();fs.rmSync(dir,{recursive:true,force:true});}
})().catch(e=>{console.error(e);process.exitCode=1;});
