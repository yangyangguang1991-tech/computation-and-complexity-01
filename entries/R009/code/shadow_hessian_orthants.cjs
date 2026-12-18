"use strict";
const fs=require('node:fs'),path=require('node:path');
const {terms}=require('./shadow_hessian_formula.cjs');
function cert(par,anchors,free){
 const counts=par.map((p,j)=>p+2*anchors[j]);
 const ts=terms(par).map(([key,k])=>{const b=key.split(',').map(Number);return{b,c:-BigInt(k)*b.reduce((v,a,j)=>v*BigInt(a)**BigInt(counts[j]),1n)};});
 const out=[];
 for(let support=0;support<(1<<free.length);support++){
  const active=free.filter((j,i)=>(support>>i)&1),poly=new Map();
  for(const t of ts){if(active.some(j=>t.b[j]===1))continue;const mask=active.reduce((v,j,i)=>v|(t.b[j]===5?1<<i:0),0);poly.set(mask,(poly.get(mask)||0n)+t.c);}
  for(let mask=0;mask<(1<<active.length);mask++){
   let c=0n;for(const [s,x]of poly)if((mask&s)===mask)c+=x*3n**BigInt(bitcount(s^mask));
   out.push({support:active,monomial:active.filter((j,i)=>(mask>>i)&1),coefficient:c});
  }
 }
 return {par,anchors,free,counts,pass:out.every(x=>x.coefficient>=0n),zero:out.every(x=>x.coefficient===0n),constant:out[0].coefficient,first:free.map(j=>{const next=counts.slice();next[j]+=2;return exact(next)-exact(counts);}),negative:out.filter(x=>x.coefficient<0n),coefficients:out};
}
function bitcount(a){let n=0;while(a){n+=a&1;a>>>=1;}return n;}
function exact(counts){return terms(counts.map(x=>x%2)).reduce((s,[key,k])=>s-BigInt(k)*key.split(',').reduce((p,b,j)=>p*BigInt(b)**BigInt(counts[j]),1n),0n);}
function build(cut){const reports=[],failed=[],zeroBase=[];for(let p=0;p<16;p++){const par=[0,1,2,3].map(i=>(p>>i)&1);for(let b=0;b<(cut+1)**4;b++){let v=b;const anchors=[],free=[];for(let j=0;j<4;j++){const a=v%(cut+1);v=Math.floor(v/(cut+1));anchors.push(a);if(a===cut)free.push(j);}const r=cert(par,anchors,free);reports.push(r);if(!r.pass)failed.push(r);if(r.pass&&!r.constant)zeroBase.push(r);}}
 return{cut,regions:reports.length,failed:failed.length,zeroBase:zeroBase.length,identicallyZero:zeroBase.filter(x=>x.zero).length,failures:failed,zeroRegions:zeroBase,reports};
}
if(require.main===module){for(let cut=0;cut<=4;cut++){const r=build(cut);console.log(JSON.stringify({cut,regions:r.regions,failed:r.failed,zeroBase:r.zeroBase,identicallyZero:r.identicallyZero,firstFailure:r.failures[0]},(_,v)=>typeof v==='bigint'?String(v):v));if(!r.failed){fs.writeFileSync(path.join(__dirname,'shadow_hessian_orthants.json'),JSON.stringify(r,(_,v)=>typeof v==='bigint'?String(v):v,2));console.log(JSON.stringify(r.zeroRegions.map(({par,counts,free,zero,first})=>({par,counts,free,zero,first})),(_,v)=>typeof v==='bigint'?String(v):v));break;}}}
module.exports={cert,build,exact};
