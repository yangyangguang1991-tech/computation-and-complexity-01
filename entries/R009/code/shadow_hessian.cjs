"use strict";
const fs=require('node:fs'),path=require('node:path');
function wt(v,n){let w=0;for(let i=0;i<n;i++,v>>>=2)w+=!!(v&3);return w;}
function symp(a,b,n){let t=0;for(let i=0;i<n;i++,a>>>=2,b>>>=2)t^=((a&1)*((b>>1)&1))^(((a>>1)&1)*(b&1));return t;}
function swap(v,n){let r=0;for(let i=0;i<n;i++,v>>>=2)r|=(((v&1)<<1)|((v>>1)&1))<<(2*i);return r;}
function fwht(a){for(let h=1;h<a.length;h*=2)for(let i=0;i<a.length;i+=2*h)for(let j=i;j<i+h;j++){const x=a[j],y=a[j+h];a[j]=x+y;a[j+h]=x-y;}return a;}
function conv(a,b){const x=fwht(a.slice()),y=fwht(b.slice());for(let i=0;i<x.length;i++)x[i]*=y[i];fwht(x);for(let i=0;i<x.length;i++)x[i]=Math.round(x[i]/x.length);return x;}
function ustar(p,n){let a=0,b=0;for(let v=p,i=0;i<n;i++,v>>>=2){a^=v&1;b^=(v>>1)&1;}const c=(b^((n&1)*a))|(a<<1);let q=p;for(let i=0;i<n;i++)q^=c<<(2*i);return q;}
function score(n){return (3*5**n+(n%2?3**n:-(3**n))+(n%2?-6:2))/4;}
function analyze(n,direct=false){
 const N=4**n,f=new Float64Array(N),g=new Float64Array(N),sign=new Int8Array(N);
 for(let p=0;p<N;p++){const w=wt(p,n);g[p]=3**(n-w);sign[p]=(w&1)?-1:1;if(w===n)f[ustar(p,n)]=1;}
 let S=0;const fg=new Float64Array(N),sf=new Float64Array(N),sg=new Float64Array(N);
 for(let q=0;q<N;q++){S+=f[q]*g[q];fg[q]=f[q]*g[q];sf[q]=f[q]*sign[q];sg[q]=g[q]*sign[q];}
 if(S!==score(n))throw Error('base score');
 const c=conv(f,g),cs=conv(sf,sg),four=fwht(fg);let worst=-Infinity,directMaxError=0;const zeros=[],spec={},byCounts={};
 for(let a=1;a<N;a++){
  const d=(c[a]-S-sign[a]*cs[a]+four[swap(a,n)])/2;
  if(!Number.isInteger(d))throw Error('noninteger difference');
  worst=Math.max(worst,d);if(!d)zeros.push(a);spec[d]=(spec[d]||0)+1;
  const counts=[0,0,0,0];for(let v=a,i=0;i<n;i++,v>>>=2)counts[v&3]++;
  const k=counts.join(',');if(byCounts[k]!==undefined&&byCounts[k]!==d)throw Error('permutation symmetry');byCounts[k]=d;
  if(direct){let t=0;for(let q=0;q<N;q++)if(f[q]&&symp(a,q,n))t+=g[q^a]-g[q];directMaxError=Math.max(directMaxError,Math.abs(t-d));}
 }
 const local=new Set();for(let i=0;i<n;i++)for(let p=1;p<4;p++){const v=p<<(2*i);local.add(v);local.add(ustar(v,n));}
 const extraZeros=zeros.filter(a=>!local.has(a)),missingLocal=[...local].filter(a=>!zeros.includes(a));
 return{n,S,dimension:N-1,worst,zeroCount:zeros.length,localOrbitTangentDimension:local.size,extraZeros,missingLocal,directMaxError,spectrum:spec,byCounts};
}
if(require.main===module){const reports=[];for(let n=1;n<=10;n++){const r=analyze(n,n<=4);reports.push(r);console.log(JSON.stringify({...r,spectrum:undefined,byCounts:undefined,extraZeros:r.extraZeros.length}));}fs.writeFileSync(path.join(__dirname,'shadow_hessian_results.json'),JSON.stringify({reports},null,2));}
module.exports={wt,symp,fwht,conv,ustar,score,analyze};
