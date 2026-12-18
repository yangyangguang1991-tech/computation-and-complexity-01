"use strict";
const assert=require('node:assert/strict');
const qPow=(q,n)=>Array.from({length:q**n},(_,h)=>Array.from({length:n},()=>{const z=h%q;h=Math.floor(h/q);return z}));
function gcd(u,v){return v?gcd(v,u%v):u}
function frac(x,y){let h=gcd(x,y);return y===h?String(x/h):String(x/h)+'/'+String(y/h)}
function small(q,n,m){
 let W=qPow(q,n),Ch=W.filter(x=>x[0]===0&&Array.from({length:q},(_,a)=>x.filter(i=>i===a).length>=q).every(Boolean));
 let ok=W.map(y=>Ch.map(x=>new Set(x.map((v,i)=>q*v+y[i])).size===q*q));
 let total=0;
 function recurse(k,avail){if(!avail.length)return;if(k===m){total++;return}for(let j=0;j<W.length;j++)recurse(k+1,avail.filter(i=>ok[j][i]))}
 recurse(0,Ch.map((_,i)=>i));return frac(total,q**(n*m));
}
function extraBounds(n){
 const s=2/3,m=1e6,sz=Array.from({length:3},(_,i)=>Math.floor((n+2-i)/3)),lf=[0];
 for(let i=1;i<=n;i++)lf.push(lf[i-1]+Math.log(i));
 const lg=sz.reduce((v,l)=>v+Math.log1p(-3*s**l+3*(1/3)**l),0),ff=-Math.expm1(lg);
 const C=Array.from({length:9},(_,j)=>{let a=sz[Math.floor(j/3)],b=sz[j%3];return Array.from({length:Math.min(a,b)+1},(_,t)=>3*(s**(a+b-t)+2*s**(a+b-2*t)*(1/3)**t))});
 let total=0,offset=2*sz.reduce((v,i)=>v+lf[i],0)-lf[n];
 for(let a=0;a<=sz[0];a++)for(let b=0;b<=Math.min(sz[1],sz[0]-a);b++)for(let d=0;d<=Math.min(sz[1],sz[0]-a);d++)for(let e=0;e<=Math.min(sz[1]-b,sz[1]-d);e++){
   let c=sz[0]-a-b,h=sz[1]-d-e,x=sz[0]-a-d,y=sz[1]-b-e,z=sz[2]-c-h;
   if(z<0||c>sz[2]||h>sz[2])continue;
   const V=[a,b,c,d,e,h,x,y,z];
   total+=Math.exp(offset-V.reduce((v,t)=>v+lf[t],0)+m*(Math.min(lg,Math.log1p(-2*ff+V.reduce((v,t,i)=>v+C[i][t],0)))-2*lg));
 }
 return 1/total;
}
function finite(){
 const q=3,m=1e6,S=2/3;
 // Compute one-stack completion by a missing-symbol Markov recurrence, independent
 // of the closed inclusion-exclusion formula used by the rational Python code.
 let miss=[0,0,0,1],one=[];
 for(let l=0;l<=180;l++){one.push(Math.exp(m*Math.log1p(-Math.min(1,miss[1]+miss[2]+miss[3]))));let nxt=[0,0,0,0];for(let j=0;j<=3;j++){nxt[j]+=miss[j]*(3-j)/3;if(j)nxt[j-1]+=miss[j]*j/3}miss=nxt}
 const pm=one.map((v,i)=>v-(i?one[i-1]:0));let conv=[1];
 for(let i=0;i<3;i++){let b=Array(181).fill(0);for(let j=0;j<conv.length;j++)for(let z=0;j+z<=180;z++)b[j+z]+=conv[j]*pm[z];conv=b}
 let agg=0,cdf=conv.map(v=>agg+=v);
 const qu=[.05,.5,.95].map(t=>cdf.findIndex(v=>v>=t));
 const lf=[0];for(let j=1;j<=140;j++)lf.push(lf[j-1]+Math.log(j));
 const d=l=>3*S**l-3*(1/3)**l;
 const upp={};for(let n=85;n<=90;n++){let t=0;for(let a=3;a<=n-6;a++)for(let b=3;b<=n-3-a;b++){let c=n-a-b;t+=Math.exp(lf[n]-lf[a]-lf[b]-lf[c]+m*(Math.log1p(-d(a))+Math.log1p(-d(b))+Math.log1p(-d(c))))/6}upp[n]=Math.min(1,t)}
 const low={};for(const n of [90,93,96,99,102]){
  let L=n/3, lgood=3*Math.log1p(-d(L)),f=-Math.expm1(lgood),sum=0;
  const t=Array.from({length:L+1},(_,k)=>3*(S**(2*L-k)+2*S**(2*(L-k))*(1/3)**k));
  for(let a=0;a<=L;a++)for(let b=0;b<=L-a;b++)for(let d0=0;d0<=L-a;d0++)for(let e=0;e<=Math.min(L-b,L-d0);e++){
   let c=L-a-b,h=L-d0-e,x=L-a-d0,y=L-b-e,z=L-c-h;if(z<0)continue;
   let v=[a,b,c,d0,e,h,x,y,z],wt=6*lf[L]-lf[n]-v.reduce((s,j)=>s+lf[j],0);
   let upper=Math.min(lgood,Math.log1p(-2*f+v.reduce((s,j)=>s+t[j],0)));
   sum+=Math.exp(wt+m*(upper-2*lgood));
  }low[n]=1/sum;
 }for(const n of [85,86,87])low[n]=extraBounds(n);
 return {online_quantiles:qu,first_moment_diagnostics:upp,second_moment_diagnostics:low};
}
const sm={};for(const ab of [[2,4,1],[2,4,2],[2,4,3],[2,5,3],[2,6,3],[2,7,2]])sm['('+ab.join(', ')+')']=small(...ab);
console.log(JSON.stringify({...finite(),small_offline:sm},null,2));
