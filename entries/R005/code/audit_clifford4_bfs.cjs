// Independent semantic audit of verify_clifford4_bfs.cjs.
// Strings implement Pauli multiplication/commutation; the audited script is
// loaded only to expose its finite-state encoder and its precomputed transitions.
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const assert=require('node:assert/strict'),crypto=require('node:crypto');
const sourcePath=path.join(__dirname,'verify_clifford4_bfs.cjs');
const source=fs.readFileSync(sourcePath,'utf8');
const prefix=source.slice(0,source.indexOf('const start=key('));
assert(prefix.length>0);
const context={require,console,process:{argv:['node','audit','all']}};
vm.createContext(context);
vm.runInContext(prefix+'\nglobalThis.audit={symp,planeCode,planes,B,gates,trans,key,decode,score};',context);
const impl=context.audit;
const chars='IXZY',product={II:'I',IX:'X',IY:'Y',IZ:'Z',XI:'X',XX:'I',XY:'Z',XZ:'Y',YI:'Y',YX:'Z',YY:'I',YZ:'X',ZI:'Z',ZX:'Y',ZY:'X',ZZ:'I'};
function name(v){let s='';for(let j=0;j<4;j++)s+=chars[(Math.floor(v/2**j)%2)+2*(Math.floor(v/2**(j+4))%2)];return s;}
function label(s){let x=0,z=0;for(let j=0;j<4;j++){if(s[j]==='X'||s[j]==='Y')x+=2**j;if(s[j]==='Z'||s[j]==='Y')z+=2**(j+4);}return x+z;}
function commute(a,b){let odd=false;for(let j=0;j<4;j++)if(a[j]!=='I'&&b[j]!=='I'&&a[j]!==b[j])odd=!odd;return !odd;}
function multiply(a,b){return [...a].map((v,j)=>product[v+b[j]]).join('');}
function rotate(s,p){return commute(s,p)?s:multiply(s,p);}
function canonicalPlane(strings){return strings.map(label).sort((a,b)=>a-b).join(',');}
const strings=Array.from({length:256},(_,v)=>name(v));
let commutationChecks=0;for(let a=0;a<256;a++)for(let b=0;b<256;b++){
 assert.equal(impl.symp(a,b),commute(strings[a],strings[b])?0:1);commutationChecks++;
}
const independentPlanes=new Map();
for(const p of impl.planes){const s=p.map(v=>strings[v]);assert(!commute(s[0],s[1]));assert.equal(multiply(s[0],s[1]),s[2]);independentPlanes.set(canonicalPlane(s),true);}
assert.equal(independentPlanes.size,5440);
let transitionChecks=0;
for(let g=0;g<impl.gates.length;g++)for(let i=0;i<impl.B;i++){
 const expected=canonicalPlane(impl.planes[i].map(v=>rotate(strings[v],strings[impl.gates[g]])));
 const actual=impl.planes[impl.trans[g*impl.B+i]].slice().sort((a,b)=>a-b).join(',');
 assert.equal(actual,expected);transitionChecks++;
}
let rng=0x4a7c1593;function random(m){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%m;}
let encodingChecks=0;
for(let t=0;t<100000;t++){
 const tuple=Array.from({length:4},()=>random(impl.B));if(t===0)tuple.fill(impl.B-1);
 const sorted=tuple.slice().sort((a,b)=>a-b),packed=impl.key(...tuple);
 const exact=sorted.reduce((s,x)=>s*BigInt(impl.B)+BigInt(x),0n);
 assert.equal(BigInt(packed),exact);assert.deepEqual(Array.from(impl.decode(packed)),sorted);encodingChecks++;
}
const initialPlanes=Array.from({length:4},(_,j)=>['I'.repeat(j)+'X'+'I'.repeat(3-j),'I'.repeat(j)+'Z'+'I'.repeat(3-j),'I'.repeat(j)+'Y'+'I'.repeat(3-j)]);
function allFullImages(planeStrings){let images=['IIII'];for(const p of planeStrings)images=images.flatMap(s=>p.map(a=>multiply(s,a)));return images.sort();}
const fullInputs=allFullImages(initialPlanes);
function directScore(images){return images.reduce((sum,s)=>sum+3**([...s].filter(a=>a==='I').length),0);}
const planeIndex=new Map(impl.planes.map((p,i)=>[p.slice().sort((a,b)=>a-b).join(','),i]));
let stateChecks=0,fullImageChecks=0;
let planeStrings=initialPlanes,images=fullInputs;
for(let t=0;t<2000;t++){
 const gate=impl.gates[random(impl.gates.length)],p=strings[gate];
 planeStrings=planeStrings.map(plane=>plane.map(s=>rotate(s,p)));
 images=images.map(s=>rotate(s,p)).sort();
 assert.deepEqual(allFullImages(planeStrings),images);assert.equal(new Set(images).size,81);
 const ids=planeStrings.map(p=>planeIndex.get(canonicalPlane(p)));
 assert(ids.every(i=>Number.isInteger(i)));
 assert.equal(impl.score(ids),directScore(images));
 const packed=impl.key(...ids),permuted=ids.slice().reverse();assert.equal(impl.key(...permuted),packed);
 const rep=Array.from(impl.decode(packed)).map(i=>impl.planes[i].map(v=>strings[v]));
 assert.deepEqual(allFullImages(rep),images);stateChecks++;fullImageChecks+=81;
}
const witnesses=[];
for(const topology of ['all','chain']){
 const report=JSON.parse(fs.readFileSync(path.join(__dirname,`clifford4_bfs_${topology}.json`),'utf8'));
 let images=fullInputs;for(const p of report.word){assert.equal([...p].filter(a=>a!=='I').length,2);if(topology==='chain'){const sites=[...p].map((a,j)=>a!=='I'?j:-1).filter(j=>j>=0);assert.equal(sites[1]-sites[0],1);}images=images.map(s=>rotate(s,p));}
 assert.equal(directScore(images),449);assert.equal(report.word.length,report.minimumCnot);
 witnesses.push({topology,cnot:report.minimumCnot,score:449,rows:fullInputs.map((input,i)=>({input,outputIgnoringPhase:images[i],contribution:3**([...images[i]].filter(a=>a==='I').length)}))});
}
const result={status:'PASS',auditedFile:'verify_clifford4_bfs.cjs',sha256:crypto.createHash('sha256').update(source).digest('hex'),scope:'Independent audit of all finite transitions, integer encoding samples, 2000 reachable states, and both witnesses; not a second full 4-qubit BFS.',commutationChecks,transitionChecks,encodingChecks,stateChecks,fullImageChecks,planeCount:impl.B,maximumPackedInteger:(BigInt(impl.B)**4n-1n).toString(),maximumSafeInteger:Number.MAX_SAFE_INTEGER,witnesses};
fs.writeFileSync(path.join(__dirname,'clifford4_independent_audit.json'),JSON.stringify(result,null,2));
console.log(JSON.stringify({...result,witnesses:witnesses.map(({rows,...w})=>w)},null,2));
