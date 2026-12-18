// Independent exact reconstruction; seed is read-only. Ring Z[sqrt(2),i].
'use strict';
const fs=require('fs'),path=require('path');
const seed=JSON.parse(fs.readFileSync(path.join(__dirname,'density_seed.json'),'utf8'));
const d=16,zero=()=>[0,0,0,0];
const add=(a,b)=>a.map((x,k)=>x+b[k]);
const scale=(a,c)=>a.map(x=>x*c);
const mul=(a,b)=>[
 a[0]*b[0]+2*a[1]*b[1]-a[2]*b[2]-2*a[3]*b[3],
 a[0]*b[1]+a[1]*b[0]-a[2]*b[3]-a[3]*b[2],
 a[0]*b[2]+2*a[1]*b[3]+a[2]*b[0]+2*a[3]*b[1],
 a[0]*b[3]+a[1]*b[2]+a[2]*b[1]+a[3]*b[0]
];
const eq=(a,b)=>a.every((x,k)=>x===b[k]);
const conj=a=>[a[0],a[1],-a[2],-a[3]];
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
function matrix(coeff){
 const M=Array.from({length:d*d},zero);
 for(let v=0;v<256;v++)if(coeff[v].some(Boolean)){
  const x=v&15,z=v>>4;
  for(let j=0;j<d;j++){
   const ph=(pop(x&z)+2*pop(z&j))&3;
   M[(j^x)*d+j]=add(M[(j^x)*d+j],mul(coeff[v],[[1,0,0,0],[0,0,1,0],[-1,0,0,0],[0,0,-1,0]][ph]));
  }
 }
 return M;
}
const coeff=Array.from({length:256},zero),groups={one:[],root2:[],zero:[]};coeff[0]=[3,0,0,0];
let maxRoundError=0;
for(let v=1;v<256;v++){
 const m=seed.moments[v],s=Math.sign(m),a=Math.abs(m);
 let t;
 if(a<.1){groups.zero.push(v);t=0;}
 else if(a<.4){groups.one.push(s*v);coeff[v]=[s,0,0,0];t=s/3;}
 else {groups.root2.push(s*v);coeff[v]=[0,s,0,0];t=s*Math.SQRT2/3;}
 maxRoundError=Math.max(maxRoundError,Math.abs(m-t));
}
const M=matrix(coeff),M2=Array.from({length:256},zero);
for(let i=0;i<d;i++)for(let j=0;j<d;j++)for(let k=0;k<d;k++)M2[i*d+j]=add(M2[i*d+j],mul(M[i*d+k],M[k*d+j]));
const hermitian=M.every((a,k)=>eq(a,conj(M[(k%d)*d+Math.floor(k/d)])));
const idempotent=M2.every((a,k)=>eq(a,scale(M[k],48)));
let trace=zero();for(let i=0;i<d;i++)trace=add(trace,M[i*d+i]);
const active=groups.root2.filter(v=>seed.weights[Math.abs(v)]>.01);
const H=matrix(Array.from({length:256},(_,v)=>[active.includes(v)?1:active.includes(-v)?-1:0,0,0,0]));
const HM=Array.from({length:256},zero);
for(let i=0;i<d;i++)for(let j=0;j<d;j++)for(let k=0;k<d;k++)HM[i*d+j]=add(HM[i*d+j],mul(H[i*d+k],M[k*d+j]));
const candidateEig=[0,active.length/3,0,0];
const exactEigen=HM.every((a,k)=>eq(a,mul(candidateEig,M[k])));
const output={dimension:d,counts:Object.fromEntries(Object.entries(groups).map(([k,v])=>[k,v.length])),maxRoundError,hermitian,trace,idempotent,activeCount:active.length,activeSignedLabels:active,weightsOnActive:[...new Set(active.map(v=>Math.round(seed.weights[Math.abs(v)]*21)))],exactEigen,candidateEig,column0:M.filter((_,k)=>k%d===0),M00:M[0],threshold:Math.log(7/active.length)/Math.log(Math.SQRT2/3),groups};
console.log(JSON.stringify(output,null,2));
if(!hermitian||!idempotent||!eq(trace,[48,0,0,0]))throw Error('Exact pure-state reconstruction failed');
fs.writeFileSync(path.join(__dirname,'density_exact.json'),JSON.stringify(output,null,2));
