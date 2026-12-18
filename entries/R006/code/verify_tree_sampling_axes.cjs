// Exact, independent checks for the tree sampling proof in MANUSCRIPT.pdf. Node.js; no dependencies.
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}const d=gcd(a,b);return [a/d,b/d];}
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]);
const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const le=(x,y)=>x[0]*y[1]<=y[0]*x[1],show=x=>`${x[0]}/${x[1]}`,num=x=>Number(x[0])/Number(x[1]);
function integerRates(fracs){const d=fracs.reduce((d,f)=>d/gcd(d,f[1])*f[1],1n);return fracs.map(f=>f[0]*(d/f[1]));}
function graph(n,edges){const adj=Array(n).fill(0);for(const [u,v]of edges){adj[u]|=1<<v;adj[v]|=1<<u;}return adj;}
function exact(adj,rates){const memo=new Map([[0,new Map([[0,F(1)]])]]);function go(mask){if(memo.has(mask))return memo.get(mask);const out=new Map();let s=0n;for(let v=0;v<rates.length;v++)if(mask>>v&1)s+=rates[v];for(let v=0;v<rates.length;v++)if(mask>>v&1)for(const [I,p]of go(mask&~((1<<v)|adj[v]))){const J=I|(1<<v);out.set(J,add(out.get(J)||F(0),mul(F(rates[v],s),p)));}memo.set(mask,out);return out;}return go((1<<rates.length)-1);}
function independent(adj,mask){for(let v=0;v<adj.length;v++)if((mask>>v&1)&&(adj[v]&mask))return false;return true;}
function allMIS(adj){const out=[];for(let mask=0;mask<1<<adj.length;mask++){if(!independent(adj,mask))continue;let cover=mask;for(let v=0;v<adj.length;v++)if(mask>>v&1)cover|=adj[v];if(cover===(1<<adj.length)-1)out.push(mask);}return out;}
function tv(P,Q){let s=F(0);for(const I of new Set([...P.keys(),...Q.keys()])){const d=sub(P.get(I)||F(0),Q.get(I)||F(0));s=add(s,F(d[0]<0n?-d[0]:d[0],2n*d[1]));}return s;}
function canonical(adj){const n=adj.length;if(n===1)return'()';const d=adj.map(a=>a.length);let leaves=d.map((x,i)=>x===1?i:-1).filter(x=>x>=0),remaining=n;while(remaining>2){remaining-=leaves.length;const next=[];for(const v of leaves)for(const u of adj[v])if(--d[u]===1)next.push(u);leaves=next;}const rooted=(v,p)=>'('+adj[v].filter(u=>u!==p).map(u=>rooted(u,v)).sort().join('')+')';return leaves.map(v=>rooted(v,-1)).sort()[0];}
function grow(trees){const out=new Map();for(const adj of trees)for(let v=0;v<adj.length;v++){const a=adj.map(x=>x.slice());a.push([v]);a[v].push(adj.length);const key=canonical(a);if(!out.has(key))out.set(key,a);}return [...out.values()];}
function corona(adj){const n=adj.length,edges=[];for(let v=0;v<n;v++){edges.push([v,v+n]);for(const u of adj[v])if(u>v)edges.push([u,v]);}return graph(2*n,edges);}
let trees=[[[]]],coronaChecks=0,activityChecks=0,probabilityChecks=0;const coronaExamples=[],treeCounts=[];
for(let n=1;n<=6;n++){
  assert.equal(trees.length,[0,1,1,1,2,3,6][n]);treeCounts.push({n,count:trees.length});
  for(let ti=0;ti<trees.length;ti++)for(let pattern=0;pattern<3;pattern++){
    const adj=trees[ti],G=corona(adj),baseBits=adj.map(a=>a.reduce((s,u)=>s|(1<<u),0));
    const w=Array.from({length:2*n},(_,v)=>BigInt(pattern===0?1:1+((v*5+pattern*3)%7)+pattern*(v%2)));
    const depth=Array(n).fill(0),children=Array.from({length:n},()=>[]),z0=[],z1=[];
    function dp(v,p){for(const u of adj[v])if(u!==p){depth[u]=depth[v]+1;children[v].push(u);dp(u,v);}z0[v]=w[n+v];z1[v]=w[v];for(const u of children[v]){z0[v]*=z0[u]+z1[u];z1[v]*=z0[u];}}dp(0,-1);
    // Independently enumerate the target law on base independent sets.
    const weights=new Map();let Z=0n;for(let I=0;I<1<<n;I++)if(independent(baseBits,I)){let weight=1n,J=0;for(let v=0;v<n;v++){const u=(I>>v&1)?v:n+v;weight*=w[u];J|=1<<u;}weights.set(J,weight);Z+=weight;}
    assert.equal(Z,z0[0]+z1[0]);assert.deepEqual([...weights.keys()].sort((a,b)=>a-b),allMIS(G));const target=new Map([...weights].map(([I,w])=>[I,F(w,Z)]));activityChecks++;
    for(const M of [10n,100n]){
      const rates=Array(2*n);for(let v=0;v<n;v++){const d=(z0[v]+z1[v])*M**BigInt(depth[v]);rates[v]=F(z1[v],d);rates[n+v]=F(z0[v],d);}
      const E=exact(G,integerRates(rates));assert.equal(E.size,target.size);let sum=F(0);for(const [I,p]of E){assert(target.has(I));assert(p[0]>0n);sum=add(sum,p);probabilityChecks++;}assert(eq(sum,F(1)));
      const distance=tv(E,target),bound=F(n-1,M+1n);assert(le(distance,bound));coronaChecks++;
      if(n===6&&ti===0)coronaExamples.push({n,pattern,epsilon:`1/${M}`,tv:show(distance),tvApprox:num(distance),bound:show(bound)});
    }
  }
  if(n<6)trees=grow(trees);
}
const pathChecks=[];const m=[1,1,2];for(let n=3;n<=18;n++)m[n]=m[n-2]+m[n-3];
for(let n=1;n<=18;n++){
  const P=graph(n,Array.from({length:n-1},(_,v)=>[v,v+1])),sets=allMIS(P);assert.equal(sets.length,m[n]);
  if(n>=6){const c1=sets.filter(I=>I&1).length,c5=sets.filter(I=>I&16).length,c15=sets.filter(I=>(I&17)===17).length;assert.equal(c1,m[n-2]);assert.equal(c5,2*m[n-6]);assert.equal(c15,m[n-6]);const cov=F(m[n]*c15-c1*c5,m[n]**2),pred=F(m[n-6]*(m[n-3]-m[n-2]),m[n]**2);assert(eq(cov,pred));assert(cov[0]<0n);pathChecks.push({n,misCount:m[n],covariance:show(cov),tvLowerBound:show(F(-cov[0],3n*cov[1]))});}
}
const T7edges=[[0,1],[0,2],[0,3],[1,4],[2,5],[4,6]],T7=graph(7,T7edges),T7sets=allMIS(T7),T7target=new Map(T7sets.map(I=>[I,F(1,T7sets.length)]));assert.equal(T7sets.length,6);
const count=(sets,mask)=>sets.filter(I=>(I&mask)===mask).length;
assert.equal(6*count(T7sets,17)-count(T7sets,1)*count(T7sets,16),0);
const T7checks=[];for(const M of [2n,10n,100n,1000n]){const E=exact(T7,[M*M,1n,M,2n*M*M,M,M,M]),distance=tv(E,T7target),bound=add(F(4n*M+1n,3n*M*M+4n*M+1n),F(1n,3n*(2n*M+1n)));assert(le(distance,bound));T7checks.push({M:String(M),tv:show(distance),tvApprox:num(distance),bound:show(bound)});}
const C3=corona([[1],[0,2],[1]]),C3sets=allMIS(C3),C3pairs=[];assert.equal(C3sets.length,5);
for(let u=0;u<6;u++){const dist=Array(6).fill(-1),queue=[u];dist[u]=0;for(const v of queue)for(let w=0;w<6;w++)if((C3[v]>>w&1)&&dist[w]<0){dist[w]=dist[v]+1;queue.push(w);}for(let v=u+1;v<6;v++){const cov=5*count(C3sets,(1<<u)|(1<<v))-count(C3sets,1<<u)*count(C3sets,1<<v);assert(dist[v]%2?cov<0:cov>0);C3pairs.push({u,v,distance:dist[v],covariance:show(F(cov,25))});}}
const result={status:'PASS',method:'Exact BigInt weighted first-choice recursion, separately enumerated target weights, all-MIS bitmask enumeration; no Monte Carlo or floating point acceptance',treeCounts,activityChecks,coronaChecks,probabilityChecks,coronaExamples,pathCountsThrough18:m,pathChecks,T7:{edges:T7edges,mis:T7sets.map(I=>Array.from({length:7},(_,v)=>v).filter(v=>I>>v&1)),zeroCovariancePair:[0,4],checks:T7checks},coronaP3:{misCount:5,all15PairsHaveStrictParitySigns:C3pairs},scope:'Finite independent checks; the infinite-family claims and strict correlation theorem require the accompanying proofs.'};
fs.writeFileSync(path.join(__dirname,'tree_sampling_axes_checks.json'),JSON.stringify(result,null,2));console.log(JSON.stringify({status:result.status,activityChecks,coronaChecks,probabilityChecks,pathCountChecks:18,pathCovarianceChecks:pathChecks.length,T7Checks:T7checks.length,coronaP3PairChecks:C3pairs.length}));
