'use strict';
// Exploratory floating-point search. Any strict witness requires a separate exact verifier.
const fs=require('node:fs'),path=require('node:path');
function cycle(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&((i-j+n)%n===1||(j-i+n)%n===1)?1:0));}
function complement(a){return a.map((row,i)=>row.map((v,j)=>i===j?0:1-v));}
function orProduct(a,b){const m=b.length;return Array.from({length:a.length*m},(_,i)=>Array.from({length:a.length*m},(_,j)=>a[Math.floor(i/m)][Math.floor(j/m)]||b[i%m][j%m]?1:0));}
function lexProduct(a,b){const m=b.length;return Array.from({length:a.length*m},(_,i)=>Array.from({length:a.length*m},(_,j)=>a[Math.floor(i/m)][Math.floor(j/m)]||(Math.floor(i/m)===Math.floor(j/m)&&b[i%m][j%m])?1:0));}
function parity(v){v^=v>>>16;v^=v>>>8;v^=v>>>4;return(0x6996>>>(v&15))&1;}
function popcount(v){let n=0;while(v){v&=v-1;n++;}return n;}
// Symplectic Gram elimination gives one irreducible Pauli representation.
function represent(graph){const m=graph.length,A=graph.map(row=>row.slice()),labels=Array.from({length:m},()=>({x:0,z:0}));let remaining=Array.from({length:m},(_,i)=>i),n=0;
 while(true){let u=-1,v=-1;outer:for(const i of remaining)for(const j of remaining)if(A[i][j]){u=i;v=j;break outer;}if(u<0)break;const bit=1<<n;labels[u].x|=bit;labels[v].z|=bit;
  const rest=remaining.filter(i=>i!==u&&i!==v);for(const i of rest){if(A[i][v])labels[i].x|=bit;if(A[i][u])labels[i].z|=bit;}
  for(const i of rest)for(const j of rest)if(i<j)A[i][j]=A[j][i]=A[i][j]^(A[i][v]&A[j][u])^(A[i][u]&A[j][v]);remaining=rest;n++;
 }
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)if((parity(labels[i].x&labels[j].z)^parity(labels[i].z&labels[j].x))!==graph[i][j])throw Error('Gram mismatch');
 if(n>20)throw Error('Exploratory Hilbert space cap');
 const d=2**n,ops=labels.map(p=>{const phase=popcount(p.x&p.z)%4,sgn=Int8Array.from({length:d},(_,b)=>(parity(b&p.z)^(phase>>1))?-1:1);return{...p,imag:phase&1,sgn};});return{n,d,labels,ops};
}
let seed=0x8a47c521;function random(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296;}
function dot(a,b){let v=0;for(let j=0;j<a.length;j++)v+=a[j]*b[j];return v;}
function normalize(v){const a=1/Math.sqrt(dot(v,v));for(let j=0;j<v.length;j++)v[j]*=a;return v;}
function expectations(rep,state){const d=rep.d;return rep.ops.map(p=>{let a=0;if(p.imag){for(let b=0;b<d;b++){const j=b^p.x;a+=p.sgn[b]*(state[j+d]*state[b]-state[j]*state[b+d]);}}else for(let b=0;b<d;b++){const j=b^p.x;a+=p.sgn[b]*(state[j]*state[b]+state[j+d]*state[b+d]);}return a;});}
function apply(rep,coeffs,state){const d=rep.d,out=new Float64Array(2*d);for(let k=0;k<rep.ops.length;k++){const p=rep.ops[k],c=coeffs[k];if(Math.abs(c)<1e-16)continue;if(p.imag){for(let b=0;b<d;b++){const j=b^p.x,a=c*p.sgn[b];out[j]-=a*state[b+d];out[j+d]+=a*state[b];}}else for(let b=0;b<d;b++){const j=b^p.x,a=c*p.sgn[b];out[j]+=a*state[b];out[j+d]+=a*state[b+d];}}return out;}
function crossExpectations(rep,a,b){const d=rep.d;return rep.ops.map(p=>{let v=0;if(p.imag){for(let k=0;k<d;k++){const j=k^p.x;v+=p.sgn[k]*(a[j+d]*b[k]-a[j]*b[k+d]);}}else for(let k=0;k<d;k++){const j=k^p.x;v+=p.sgn[k]*(a[j]*b[k]+a[j+d]*b[k+d]);}return 2*v;});}
function lineSearch(a,b,c){let A=0,B=0,C=0,D=0,E=0;for(let i=0;i<a.length;i++){A+=a[i]*a[i];B+=b[i]*b[i];C+=2*a[i]*b[i]+c[i]*c[i];D+=2*a[i]*c[i];E+=2*b[i]*c[i];}
 const f=t=>{const u=Math.cos(t),v=Math.sin(t);return A*u**4+B*v**4+C*u*u*v*v+D*u**3*v+E*u*v**3;};
 const grid=48,step=Math.PI/grid;let best=0,value=A;for(let i=1;i<grid;i++){const val=f(i*step);if(val>value){value=val;best=i*step;}}
 let lo=best-step,hi=best+step;const ratio=(Math.sqrt(5)-1)/2;let x=hi-ratio*(hi-lo),y=lo+ratio*(hi-lo),fx=f(x),fy=f(y);for(let i=0;i<42;i++){if(fx>fy){hi=y;y=x;fy=fx;x=hi-ratio*(hi-lo);fx=f(x);}else{lo=x;x=y;fx=fy;y=lo+ratio*(hi-lo);fy=f(y);}}const t=(lo+hi)/2;return f(t)>A?{t,value:f(t)}:{t:0,value:A};
}
function optimize(rep,{maxIterations=800,initial}={}){let state=initial?normalize(Float64Array.from(initial)):normalize(Float64Array.from({length:2*rep.d},()=>random()-.5)),previousGradient,previousDirection,previousNorm=0,last=-1,stalled=0,it=0;
 for(;it<maxIterations;it++){const a=expectations(rep,state),value=a.reduce((s,x)=>s+x*x,0),h=apply(rep,a,state),gradient=h.map((x,j)=>x-value*state[j]),norm=dot(gradient,gradient);if(norm<1e-18)break;
  let direction=gradient.slice();if(previousGradient&&it%30){let numer=0;for(let j=0;j<gradient.length;j++)numer+=gradient[j]*(gradient[j]-previousGradient[j]);const beta=Math.min(2,Math.max(0,numer/previousNorm)),projection=dot(previousDirection,state);for(let j=0;j<direction.length;j++)direction[j]+=beta*(previousDirection[j]-projection*state[j]);if(dot(direction,gradient)<=0)direction=gradient.slice();}normalize(direction);
  const b=expectations(rep,direction),c=crossExpectations(rep,state,direction),step=lineSearch(a,b,c);previousGradient=gradient;previousNorm=norm;previousDirection=direction;const u=Math.cos(step.t),v=Math.sin(step.t);for(let j=0;j<state.length;j++)state[j]=u*state[j]+v*direction[j];normalize(state);
  if(value-last<1e-12)stalled++;else stalled=0;last=value;if(stalled>=12)break;
 }
 const a=expectations(rep,state),value=a.reduce((s,x)=>s+x*x,0),h=apply(rep,a,state);let residual=0;for(let j=0;j<h.length;j++)residual+=(h[j]-value*state[j])**2;return{value,iterations:it,residual:Math.sqrt(residual),expectations:a,state:Array.from(state)};
}
function run(name,graph,starts,maxIterations){const rep=represent(graph),records=[],randomStateAtRunStart='0x'+(seed>>>0).toString(16);let best;const started=Date.now();console.log(JSON.stringify({event:'start',name,vertices:graph.length,n:rep.n,dimension:rep.d,starts}));for(let i=0;i<starts;i++){const r=optimize(rep,{maxIterations});records.push({start:i,value:r.value,iterations:r.iterations,residual:r.residual});if(!best||r.value>best.value)best=r;console.log(JSON.stringify({event:'sample',name,...records.at(-1)}));}
 const result={name,graph,representation:{n:rep.n,labels:rep.labels},method:'Exploratory floating-point Riemannian conjugate gradient with one-dimensional quartic line search; no global-optimality certificate',processInitialSeed:'0x8a47c521',randomStateAtRunStart,records,best,elapsedMs:Date.now()-started};fs.writeFileSync(path.join(__dirname,'beta_'+name+'.json'),JSON.stringify(result,null,2));console.log(JSON.stringify({event:'complete',name,best:best.value,elapsedMs:result.elapsedMs}));return result;}
if(require.main===module){const name=process.argv[2]||'C5_OR_C5',starts=Number(process.argv[3]||12),iterations=Number(process.argv[4]||800);const graphs={C5:cycle(5),antiC7:complement(cycle(7)),C5_OR_C5:orProduct(cycle(5),cycle(5)),C5_LEX_C5:lexProduct(cycle(5),cycle(5))};if(!graphs[name])throw Error('Unknown graph');run(name,graphs[name],starts,iterations);}
module.exports={cycle,complement,orProduct,lexProduct,represent,expectations,apply,optimize,run};
