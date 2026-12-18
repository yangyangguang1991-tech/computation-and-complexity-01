"use strict";
const fs=require("node:fs"),path=require("node:path");
const {norm,eigSym,normalize}=require("./readout_search.js");
const {hAD,psiFrom}=require("./amplitude_damping_search.cjs");
function hGAD(psi,q,t){if(q===1)return hAD(psi,1);const p=(1+t/(1-q))/2,H=hAD(psi,q),flipped=[psi[1],psi[0],psi[3],psi[2]],H2=hAD(flipped,q);return H.map((row,i)=>row.map((v,j)=>v.map((x,k)=>p*x+(1-p)*H2[i^1][j^1][k])));}
function matrixK(q,t,x,theta){const z=Math.cos(theta),n=Math.sin(theta),s=Math.sqrt(1-x*x),r=Math.sqrt(q),a=t*x+q*z;return[[x+a,r*n,-s*q*n,s*r*(z+1)],[r*n,x-a,s*r*(z-1),s*q*n],[-s*q*n,s*r*(z-1),-x-a,-r*n],[s*r*(z+1),s*q*n,-r*n,-x+a]];}
const C=(q,t)=>q<=.4?1:q/2+Math.sqrt(q*(1+t*t/(4*q-1)));
const Q=q=>q<=.5?1:2*q/Math.sqrt(4*q-1);
const candidate=(q,t)=>Math.max(1,C(q,Math.abs(t)),Q(q));
const optimalX=(q,t)=>q<=.4?1:2*Math.abs(t)*Math.sqrt(q)/Math.sqrt((4*q-1)*(4*q-1+t*t));
let seed=0x613ff2a;const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296;};
function main(){const report=[];let checks=0,maxExcess=0,maxRank1Excess=0,maxMatrixError=0,maxAttainmentError=0,maxImag=0;
 const qs=[0,.1,.3,.39,.4,.401,.425,.45,.475,.499,.5,.501,.51,.52,.535,.54,.55,.575,.6,.65,.7,.8,.9,1];
 for(const q of qs)for(let j=0;j<=20;j++){const t=(1-q)*j/20,bound=candidate(q,t);let best={value:1,x:1,theta:0};for(let k=0;k<=35;k++)for(let h=0;h<=35;h++){const x=k/35,theta=Math.PI*h/35,ev=eigSym(matrixK(q,t,x,theta)),value=ev.reduce((s,z)=>s+Math.abs(z),0)/4;if(value>best.value)best={value,x,theta};maxRank1Excess=Math.max(maxRank1Excess,ev[0]/2-Math.max(1,C(q,t)));checks++;}
  const witnesses=[1,optimalX(q,t),q>.5?1/Math.sqrt(4*q-1):1,0].map(x=>({x,value:norm(hGAD(psiFrom(x,0),q,t))})),attained=Math.max(...witnesses.map(x=>x.value));maxAttainmentError=Math.max(maxAttainmentError,Math.abs(attained-bound));maxExcess=Math.max(maxExcess,best.value-bound);report.push({q,t,bound,best,attained});}
 let complexChecks=0;for(let j=0;j<20000;j++){const q=rand(),t=(2*rand()-1)*(1-q),psi=normalize(Array.from({length:4},()=>[rand()*2-1,rand()*2-1])),value=norm(hGAD(psi,q,t));maxExcess=Math.max(maxExcess,value-candidate(q,t));complexChecks++;}
 for(let j=0;j<1000;j++){const q=rand(),t=rand()*(1-q),x=rand(),theta=rand()*Math.PI,H=hGAD(psiFrom(x,theta),q,t),K=matrixK(q,t,x,theta);for(let a=0;a<4;a++)for(let b=0;b<4;b++){maxMatrixError=Math.max(maxMatrixError,Math.abs(4*H[a][b][0]-K[a][b]));maxImag=Math.max(maxImag,Math.abs(H[a][b][1]));}}
 const result={model:"GAD Bloch diag(sqrt(q),sqrt(q),q), translation tZ",status:"numerical conjecture test, not proof",cases:report.length,checks,complexChecks,maxExcess,maxRank1Excess,maxAttainmentError,maxMatrixError,maxImag,report};fs.writeFileSync(path.join(__dirname,"axes_search_results.json"),JSON.stringify(result,null,2));console.log(JSON.stringify({...result,report:undefined},null,2));}
if(require.main===module)main();module.exports={hGAD,matrixK,C,Q,candidate,optimalX};
