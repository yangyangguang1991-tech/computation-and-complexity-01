"use strict";
const {symp,analyze}=require('./shadow_hessian.cjs');
const chi=(a,b)=>symp(a,b,1)?-1:1;
const f=(t,d)=>d===0?(t===0?3:-1):(t===0?5:(chi(t,d)===1?1:-3));
function c(v,eta){const a=v&1,b=(v>>1)&1;return (b^(eta*a))|(a<<1);}
function ci(v,eta){const a=v&1,b=(v>>1)&1;return b|((a^(eta*b))<<1);}
function terms(par){const n=par.reduce((a,b)=>a+b,0),eta=n%2,w=par.reduce((a,b,j)=>a^(b?j:0),0),d=ci(w,eta),out=new Map();
 function add(k,bases){let s=k;const abs=bases.map((b,j)=>{if(b<0&&par[j])s=-s;return Math.abs(b);});const key=abs.join(',');out.set(key,(out.get(key)||0)+s);}
 for(let v=0;v<4;v++)for(let t=0;t<4;t++){const k=chi(t,v),shift=c(v,eta);
 add(k,[0,1,2,3].map(a=>f(t,shift^a)));
 add(-k,[0,1,2,3].map(a=>f(t^a^d,shift^a)));
 add(-k,[0,1,2,3].map(a=>f(t,shift)));
 add(k,[0,1,2,3].map(a=>f(t^a^d,shift)));
 }
 return[...out].filter(([key,k])=>k).sort();
}
function delta(counts){return terms(counts.map(x=>x%2)).reduce((s,[key,k])=>s+BigInt(k)*key.split(',').reduce((p,b,j)=>p*BigInt(b)**BigInt(counts[j]),1n),0n)/8n;}
if(require.main===module){for(let p=0;p<16;p++){const par=[0,1,2,3].map(i=>(p>>i)&1);console.log(JSON.stringify({par,terms:terms(par)}));}let count=0;for(let n=1;n<=8;n++)for(const[k,v]of Object.entries(analyze(n).byCounts)){if(delta(k.split(',').map(Number))!==BigInt(v))throw Error('mismatch');count++;}console.log({checked:count});}
module.exports={delta,terms,c,ci};
