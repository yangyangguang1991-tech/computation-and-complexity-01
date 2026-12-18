"use strict";
const fs=require('node:fs'),path=require('node:path');
const {cert,exact}=require('./shadow_hessian_orthants.cjs');
const {terms}=require('./shadow_hessian_formula.cjs');
function diff(par,alpha){return terms(par).reduce((s,[key,k])=>s-BigInt(k)*key.split(',').reduce((v,b,j)=>v*BigInt(b)**BigInt(par[j])*BigInt(Number(b)**2-1)**BigInt(alpha[j]),1n),0n);}
const le=(a,b)=>a.every((x,j)=>x<=b[j]);
function kind(c){const n=c.reduce((a,b)=>a+b,0);if(c[0]===n)return'identity';if(c[0]===n-1&&c.slice(1).some(x=>x===1))return'output_local';
 const ins=n%2?[[0,0,1,n-1],[0,n-1,0,1],[0,1,n-1,0]]:[[0,0,n-1,1],[0,n-1,0,1],[1,0,0,n-1]];
 if(ins.some(a=>a.every((v,j)=>v===c[j])))return'input_local';if(n===2)return'exception_n2';if(n===4)return'exception_n4';return'UNEXPECTED';}
const rows=[],allZeroBoxes=[];let checks=0;
for(let p=0;p<16;p++){
 const par=[0,1,2,3].map(j=>(p>>j)&1),proof=cert(par,[0,0,0,0],[0,1,2,3]);if(!proof.pass)throw Error('positivity');
 const positive=[],zeroBoxes=[];
 for(let v=0;v<81;v++){let x=v;const m=[];for(let j=0;j<4;j++){m.push(x%3);x=Math.floor(x/3);}if(diff(par,m)>0n)positive.push(m);}
 const minimal=positive.filter(a=>!positive.some(b=>a.join()!==b.join()&&le(b,a)));
 for(let v=0;v<81;v++){let x=v;const m=[];for(let j=0;j<4;j++){m.push(x%3);x=Math.floor(x/3);}const c=par.map((a,j)=>a+2*m[j]),zero=!minimal.some(a=>le(a,m));if(zero!==(exact(c)===0n))throw Error('difference-zero correspondence');checks++;
  if(zero){const free=m.map((a,j)=>a===2?j:-1).filter(j=>j>=0),categories=new Set([kind(c)]);for(const j of free){const b=c.slice();b[j]+=2;categories.add(kind(b));const b2=c.slice();b2[j]+=12;categories.add(kind(b2));}if(categories.has('UNEXPECTED'))throw Error('unexpected zeros '+c);const record={counts:c,freePlusEven:free,categories:[...categories]};zeroBoxes.push(record);allZeroBoxes.push({par,...record});}
 }
 rows.push({par,minimalPositiveDifferences:minimal,zeroBoxes,coefficientCount:proof.coefficients.length,nonzeroCoefficientCount:proof.coefficients.filter(t=>t.coefficient>0n).length,polynomialCertificate:proof.coefficients});
}
const result={theorem:'For n=3 and n>=5, ker Hessian at Ustar is exactly the two-sided local-unitary orbit tangent; n=2,4 have extra zero modes.',checks,zeroBoxes:allZeroBoxes.length,rows};
fs.writeFileSync(path.join(__dirname,'shadow_hessian_certificate.json'),JSON.stringify(result,(_,v)=>typeof v==='bigint'?String(v):v,2));
console.log(JSON.stringify({checks,zeroBoxes:allZeroBoxes.length,rows:rows.map(({par,minimalPositiveDifferences,zeroBoxes,nonzeroCoefficientCount})=>({par,minimalPositiveDifferences,zeroBoxes,nonzeroCoefficientCount}))}));
