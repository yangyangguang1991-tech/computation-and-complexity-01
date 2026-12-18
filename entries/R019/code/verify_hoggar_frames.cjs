'use strict';
// Standalone, exact arithmetic in Z[sqrt(2),i]. Node.js >= 18, no dependencies.
// Run: node verify_hoggar_frames.cjs
// Optional machine-readable report: node verify_hoggar_frames.cjs --json
const assert = require('node:assert/strict');
const qa=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const qn=a=>[-a[0],-a[1]];
const qm=(a,b)=>[a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const qz=a=>a[0]===0&&a[1]===0;
const ca=(a,b)=>[qa(a[0],b[0]),qa(a[1],b[1])];
const cc=a=>[a[0],qn(a[1])];
const cm=(a,b)=>[qa(qm(a[0],b[0]),qn(qm(a[1],b[1]))),qa(qm(a[0],b[1]),qm(a[1],b[0]))];
const cz=a=>qz(a[0])&&qz(a[1]);
const ce=(a,b)=>eq(a[0],b[0])&&eq(a[1],b[1]);
const cn=a=>[qn(a[0]),qn(a[1])];
const pc=n=>{let r=0;while(n){r+=n&1;n>>>=1;}return r;};
const sp=(p,q)=>pc(((p&15)&(q>>4))^((q&15)&(p>>4)))&1;
const zero=()=>[[0,0],[0,0]];
const tuple=t=>[[t[0],t[1]],[t[2],t[3]]];
const tuples=[[0,-1,0,2],...Array.from({length:7},()=>[0,1,0,0]),[1,0,-3,0],...Array.from({length:7},()=>[1,0,1,0])];
const cols=[0,1].map(k=>tuples.map((v,j)=>(j>>3)===k?tuple(v):zero()));
const phases=[[[1,0],[0,0]],[[0,0],[1,0]],[[-1,0],[0,0]],[[0,0],[-1,0]]];
function inner(u,v){let z=zero();for(let j=0;j<16;j++)z=ca(z,cm(cc(u[j]),v[j]));return z;}
assert.deepEqual(inner(cols[0],cols[0]),[[24,0],[0,0]]);
assert.deepEqual(inner(cols[1],cols[1]),[[24,0],[0,0]]);
assert(cz(inner(cols[0],cols[1])));
function acted(p,v){
  const x=p&15,z=p>>4,phase=pc(x&z)%4,out=Array.from({length:16},zero);
  for(let j=0;j<16;j++)out[j^x]=cm(phases[(phase+2*(pc(j&z)&1))%4],v[j]);
  return out;
}
function compress(p){
  const ap=cols.map(v=>acted(p,v));
  const m=cols.map(u=>ap.map(v=>inner(u,v)));
  const [d,e,f,g]=[m[0][0],m[0][1],m[1][0],m[1][1]];
  if([d,e,f,g].every(cz))return {p,type:'0',coef:[0,0]};
  if(cz(e)&&cz(f)&&qz(d[1])&&qz(g[1])){
    if(ce(d,g))return {p,type:'I',coef:d[0]};
    if(ce(d,cn(g)))return {p,type:'Z',coef:d[0]};
  }
  if(cz(d)&&cz(g)){
    if(qz(e[1])&&qz(f[1])&&ce(e,f))return {p,type:'X',coef:e[0]};
    if(qz(e[0])&&qz(f[0])&&eq(e[1],qn(f[1])))return {p,type:'Y',coef:f[1]};
  }
  throw Error('Not a scalar Pauli: '+p);
}
const types=Array.from({length:256},(_,p)=>compress(p));
const magnitude=d=>d.type==='0'?'0':Math.abs(d.coef[0])===24&&d.coef[1]===0?'1':Math.abs(d.coef[0])===8&&d.coef[1]===0?'b':d.coef[0]===0&&Math.abs(d.coef[1])===8?'a':'BAD';
const hist={};
for(const d of types){const key=d.type+':'+magnitude(d);hist[key]=(hist[key]||0)+1;}
assert.deepEqual(hist,{'I:1':1,'Z:b':63,'I:b':63,'0:0':56,'X:a':36,'Y:a':36,'Z:1':1});
const high=types.filter(d=>d.type==='X').map(d=>d.p);
const counts=Array(9).fill(0),maxsets=[];
function enumSets(chosen,candidates){
  counts[chosen.length]++;
  if(chosen.length===7)maxsets.push(chosen.slice());
  for(let j=0;j<candidates.length;j++){
    const p=candidates[j];
    enumSets(chosen.concat(p),candidates.slice(j+1).filter(q=>sp(p,q)===0));
  }
}
enumSets([],high);
assert.deepEqual(counts,[1,36,378,1512,2394,1512,504,72,0]);
function span(xs){let s=[0];for(const x of xs)if(!s.includes(x))s=s.concat(s.map(y=>y^x));return s.sort((a,b)=>a-b);}
const tags=['I','X','Y','Z'],F=128;
const logicalSp=(a,b)=>a!==0&&b!==0&&a!==b?1:0;
const seen=new Set(),frames=[],cover=Array.from({length:256},()=>[0,0,0,0]);
for(const set of maxsets){
  const A=span(set),K=A.filter(p=>types[p].type==='I'),Q=set[0];
  assert.equal(A.length,16);assert.equal(K.length,8);assert.deepEqual(span(K),K);
  assert(K.every(p=>K.every(q=>sp(p,q)===0)&&sp(p,Q)===0&&sp(p,F)===0));
  assert.equal(sp(Q,F),1);
  const cosets=[K,K.map(p=>p^Q),K.map(p=>p^Q^F),K.map(p=>p^F)];
  assert.equal(new Set(cosets.flat()).size,32);
  assert.deepEqual([...A].sort((a,b)=>a-b),cosets.slice(0,2).flat().sort((a,b)=>a-b));
  for(let r=0;r<4;r++)for(let s=0;s<4;s++)for(const p of cosets[r])for(const q of cosets[s])assert.equal(sp(p,q),logicalSp(r,s));
  const axis=Array(256).fill(-1);
  cosets.forEach((C,r)=>C.forEach(p=>{axis[p]=r;cover[p][r]++;assert.notEqual(types[p].type,'0');}));
  assert.equal(cosets[1].filter(p=>types[p].type==='X').length,7);
  assert.equal(cosets[1].filter(p=>types[p].type==='Y').length,1);
  assert.equal(cosets[2].filter(p=>types[p].type==='Y').length,7);
  assert.equal(cosets[2].filter(p=>types[p].type==='X').length,1);
  const key=A.join(',');assert(!seen.has(key));seen.add(key);
  frames.push({K,Q,cosets,axis});
}
for(const d of types){
  const r=tags.indexOf(d.type),m=magnitude(d);
  if(r<0){assert.deepEqual(cover[d.p],[0,0,0,0]);continue;}
  assert.equal(cover[d.p][r],m==='1'?72:m==='b'?8:14);
  if(d.type==='X')assert.deepEqual(cover[d.p],[0,14,2,0]);
  if(d.type==='Y')assert.deepEqual(cover[d.p],[0,2,14,0]);
}
// Direct enumeration over all 72^2 frames for every one of 36^2 XX pairs.
// The Bell stabilizer indices are II,XX,YY,ZZ, equivalently equal coset indices.
let bellMin=Infinity,bellMax=-Infinity;
for(const p of high)for(const q of high){
  let n=0;
  for(const f of frames)for(const g of frames)if(f.axis[p]>=0&&f.axis[p]===g.axis[q])n++;
  bellMin=Math.min(bellMin,n);bellMax=Math.max(bellMax,n);assert.equal(n,200);
}
for(const p of high){
  let n=0;for(const f of frames)for(const g of frames)if(f.axis[p]>=0&&f.axis[p]===g.axis[0])n++;
  assert.equal(n,0);
}
for(const d of types.filter(d=>d.type==='I'&&magnitude(d)==='b')){
  let n=0;for(const f of frames)for(const g of frames)if(f.axis[d.p]>=0&&f.axis[d.p]===g.axis[0])n++;
  assert.equal(n,576);
}
// Negative controls: incorrect "pure X coset" and incorrect flag must fail.
assert(frames.some(f=>f.cosets[1].some(p=>types[p].type==='Y')));
assert(frames.some(f=>sp(f.Q,1)!==1||f.K.some(p=>sp(p,1)!==0)));
const report={status:'PASS',arithmetic:'exact integer arithmetic in Z[sqrt(2),i]; no floating tolerances',compression:hist,independentSetCounts:counts,frames:72,frameDimension:3,matchingCoverage:{unit:'72/72',low:'8/72=1/9',high:'14/72=7/36'},crossAxisHighCoverage:'2/72=1/36',bell:{pairs:1296,framePairs:5184,min:bellMin,max:bellMax,coverage:'200/5184=25/648=50/1296',singleHigh:0,singleLow:'576/5184=1/9'},negativeControls:2};
if(process.argv.includes('--json'))console.log(JSON.stringify(report,null,2));
else console.log('PASS: 256 exact compressions; 72 rank-3 frames; all symplectic coset identities and 256 marginal counts; 1296 Bell pairs over 5184 frames each; 2 negative controls.');
module.exports={report,types,frames};
