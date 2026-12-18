"use strict";
const fs=require("node:fs"),path=require("node:path");
const {norm,normalize}=require("./readout_search.js");
function hAD(psi,q){
 const vs=[psi.map((z,i)=>z.map(x=>x*(i%2?Math.sqrt(q):1))),[psi[1].map(x=>x*Math.sqrt(1-q)),[0,0],psi[3].map(x=>x*Math.sqrt(1-q)),[0,0]]];
 const H=Array.from({length:4},()=>Array.from({length:4},()=>[0,0]));
 for(const v of vs)for(let i=0;i<4;i++)for(let j=0;j<4;j++){const [a,b]=v[i],[c,d]=v[j];H[i][j][0]+=a*c+b*d;H[i][j][1]+=b*c-a*d;}
 const red=Array.from({length:2},(_,i)=>Array.from({length:2},(_,j)=>H[i][j].map((x,k)=>x+H[i+2][j+2][k])));
 for(let a=0;a<2;a++)for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)H[2*a+i][2*a+j][k]-=red[i][j][k]/2;return H;
}
function psiFrom(x,theta){const r=Math.sqrt((1+x)/2),s=Math.sqrt((1-x)/2),c=Math.cos(theta/2),d=Math.sin(theta/2);return [[r*c,0],[r*d,0],[-s*d,0],[s*c,0]];}
const f=(q,x)=>(Math.sqrt(4*q+(1-4*q)*x*x)+Math.max(q+(1-q)*x,-x))/2;
const aligned=q=>{let best={value:1,x:1};for(let j=0;j<=20000;j++){let x=-1+2*j/20000,value=f(q,x);if(value>best.value)best={value,x};}return best;};
function main(){const qs=[.01,.1,.2,.3,.39,.4,.401,.41,.45,.5,.6,.8,1],report=[];
for(const q of qs){let best={value:1,x:1,theta:0};for(let i=0;i<=100;i++)for(let j=0;j<=100;j++){const x=i/100,theta=Math.PI*j/100,value=norm(hAD(psiFrom(x,theta),q));if(value>best.value)best={value,x,theta};}
 let step=.02;for(let k=0;k<18;k++){let change=true;while(change){change=false;for(const dx of [-1,0,1])for(const dt of [-1,0,1]){let x=Math.max(0,Math.min(1,best.x+dx*step)),theta=Math.max(0,Math.min(Math.PI,best.theta+dt*step)),value=norm(hAD(psiFrom(x,theta),q));if(value>best.value+1e-14){best={value,x,theta};change=true;}}}step/=2;}
 const r={q,aligned:aligned(q),best,excess:best.value-aligned(q).value};report.push(r);console.log(JSON.stringify(r));}
fs.writeFileSync(path.join(__dirname,"amplitude_damping_search_results.json"),JSON.stringify({model:"AD survival q",report},null,2));
}
if(require.main===module)main();
module.exports={hAD,psiFrom,f};

