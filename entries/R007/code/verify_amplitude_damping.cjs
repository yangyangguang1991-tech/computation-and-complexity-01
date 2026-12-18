"use strict";
// Independent Kraus-output check + exact integer polynomial identity.
const fs=require("node:fs"),path=require("node:path");
const {eigSym,norm,normalize}=require("./readout_search.js");
const {hAD,psiFrom,f}=require("./amplitude_damping_search.cjs");
const P=require("./ad_symbolic_certificate.cjs");
const {one,add,sub,mul,pow,det,K,q,x,z,l,gamma}=P;
const d=sub(one(1),pow(x,2)),h=sub(one(1),mul(x,z));
const qg=mul(q,gamma),h2=pow(h,2),d2=pow(d,2);
const direct=det(K.map((row,i)=>row.map((v,j)=>sub(i===j?l:one(0),v))));
const c2=sub(sub(one(4),mul(sub(one(4),mul(one(6),q)),d)),mul(one(2),mul(qg,h2)));
const c1=mul(one(8),mul(q,mul(d,sub(one(1),mul(gamma,h)))));
const c0=mul(pow(q,2),mul(sub(mul(gamma,h2),d),add(mul(gamma,h2),mul(one(3),d))));
const claimed=add(sub(sub(pow(l,4),mul(c2,pow(l,2))),mul(c1,l)),c0);
const differenceTerms=sub(direct,claimed).size;
if(differenceTerms)throw Error("quartic exact identity failed");
const G=q=>q<=.4?1:q/2+q*Math.sqrt((q+2)/(4*q-1));
const optX=q=>q<=.4?1:2*(1-q)/Math.sqrt((4*q-1)*(q+2));
let seed=0x48bf9321;const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296;};
let checks=0,maxAttainmentError=0,maxOrientationExcess=0,maxRank1Excess=0,maxRank3Excess=0,maxMatrixError=0;
for(let j=0;j<=200;j++){
 const qn=j/200,xn=optX(qn),value=norm(hAD(psiFrom(xn,0),qn));
 maxAttainmentError=Math.max(maxAttainmentError,Math.abs(value-G(qn)));
 for(let k=0;k<100;k++){
  const xx=rand(),theta=rand()*Math.PI,zz=Math.cos(theta),nn=Math.sin(theta),ss=Math.sqrt(1-xx*xx),rr=Math.sqrt(qn),tt=(1-qn)*xx+qn*zz;
  const KK=[[xx+tt,rr*nn,-ss*qn*nn,ss*rr*(zz+1)],[rr*nn,xx-tt,ss*rr*(zz-1),ss*qn*nn],[-ss*qn*nn,ss*rr*(zz-1),-xx-tt,-rr*nn],[ss*rr*(zz+1),ss*qn*nn,-rr*nn,-xx+tt]];
  const HH=hAD(psiFrom(xx,theta),qn);
  for(let a=0;a<4;a++)for(let b=0;b<4;b++)maxMatrixError=Math.max(maxMatrixError,Math.abs(KK[a][b]-4*HH[a][b][0]));
  const es=eigSym(KK);maxRank1Excess=Math.max(maxRank1Excess,es[0]/2-f(qn,xx));maxRank3Excess=Math.max(maxRank3Excess,-es[3]/2-1);
  maxOrientationExcess=Math.max(maxOrientationExcess,norm(HH)-G(qn));checks++;
 }
}
let maxComplexExcess=0;
for(let i=0;i<20000;i++){const qn=rand(),psi=normalize(Array.from({length:4},()=>[rand()*2-1,rand()*2-1]));maxComplexExcess=Math.max(maxComplexExcess,norm(hAD(psi,qn))-G(qn));}
let maxRank2Excess=0,maxRank2ParameterError=0;
for(let j=0;j<50000;j++){
 const qn=rand(),gn=1-qn,theta=rand()*Math.PI/2,phi=rand()*Math.PI/2;
 const al=Math.cos(theta)*Math.cos(phi),be=Math.sin(theta)*Math.sin(phi);
 let r=Math.cos(theta)*Math.sin(phi),s=Math.sin(theta)*Math.cos(phi);if(r<s)[r,s]=[s,r];
 const exact=al*al+(gn*r>=qn*s?r*r+qn*s*s/gn:qn*(r+s)**2);
 const w=gn*r>=qn*s?gn-qn*qn*s*s/(gn*r*r):0;
 const value=al*al+(r*Math.sqrt(qn*(1-w))+Math.sqrt(qn*s*s+gn*r*r*w))**2;
 maxRank2ParameterError=Math.max(maxRank2ParameterError,Math.abs(exact-value));
 maxRank2Excess=Math.max(maxRank2Excess,exact-Math.max(1,2*qn));
}
// Exact rational witness q=9/20, x=11/14: both roots and norm are rational.
const witness={q:"9/20",x:"11/14",expected:"81/80",computed:norm(hAD(psiFrom(11/14,0),9/20))};
const result={status:"PASS",proof_role:"Numerics support, but do not replace, the analytic proof. Quartic equality is exact integer polynomial expansion.",quartic:{differenceTerms,coefficientArithmetic:"integer polynomial expansion modulo s²=1−x², n²=1−z², r²=q"},attainmentPoints:201,orientationCases:checks,complexRandomCases:20000,rank2ParameterCases:50000,maxAttainmentError,maxMatrixError,maxOrientationExcess,maxRank1Excess,maxRank3Excess,maxComplexExcess,maxRank2Excess,maxRank2ParameterError,witness};
for(const [key,val]of Object.entries(result))if(key.startsWith("max")&&val>1e-10)throw Error(key+" "+val);
fs.writeFileSync(path.join(__dirname,"amplitude_damping_verification.json"),JSON.stringify(result,null,2));console.log(JSON.stringify(result,null,2));
