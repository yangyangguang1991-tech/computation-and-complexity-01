"use strict";
// Direct setting-row enumeration. All reported probabilities are exact integer ratios.
const assert=require("node:assert/strict");
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function ratio(a,b){const d=gcd(a,b);return b/d===1n?String(a/d):String(a/d)+"/"+String(b/d);}
function choose(n,k){let a=1n; for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;}
function product(a){return a.reduce((x,y)=>x*y,1n);}

function solve(weights,requirements,limit) {
  // One digit per active requirement, saturated at its quota.
  const m=requirements.length, k=requirements.map(r=>r[2]), strides=[];
  let states=1,done=0;
  for(const d of k){strides.push(states);done+=states*d;states*=d+1;}
  assert(Number.isSafeInteger(states));
  const rows=new Map();
  function rec(v,word,weight){
    if(v===weights.length){
      let mask=0;
      requirements.forEach(([sites,syms],j)=>{
        if(sites.every((u,i)=>word[u]===syms[i]))mask+=2**j;
      });
      rows.set(mask,(rows.get(mask)||0n)+weight);return;
    }
    weights[v].forEach((w,a)=>rec(v+1,word.concat(a),weight*BigInt(w)));
  }
  rec(0,[],1n);
  const denom=product(weights.map(ws=>ws.reduce((a,b)=>a+BigInt(b),0n)));
  assert.equal([...rows.values()].reduce((a,b)=>a+b,0n),denom);
  const cache=new Map(),out=[];
  let cur=new Map([[0,1n]]),size=1n;
  for(let n=0;n<=limit;n++){
    const hit=cur.get(done)||0n;
    out.push({fail:ratio(size-hit,size),pass:ratio(hit,size)});
    if(n===limit)break;
    const nxt=new Map();
    for(const [old,frequency] of cur){
      if(!cache.has(old)){
        const routes=new Map();
        for(const [mask,rw] of rows){
          let dest=old;
          for(let j=0;j<m;j++){
            const digit=Math.floor(old/strides[j])%(k[j]+1);
            if((mask&(2**j))&&digit<k[j])dest+=strides[j];
          }
          routes.set(dest,(routes.get(dest)||0n)+rw);
        }
        cache.set(old,routes);
      }
      for(const [dest,rw] of cache.get(old))
        nxt.set(dest,(nxt.get(dest)||0n)+rw*frequency);
    }
    cur=nxt;size*=denom;
    assert.equal([...cur.values()].reduce((a,b)=>a+b,0n),size);
  }
  return out;
}

const fixtures={
  frequent_singletons:[[[1,2],[1,3]],[[[0],[1],1],[[1],[1],2]]],
  frequent_star:[[[1,4],[1,4],[1,3]],[[[0,1],[1,1],1],[[0,2],[1,1],2]]],
  biased_conflict:[[[3,2],[4,3],[2,1]],[[[0,1],[1,0],1],[[1,2],[1,0],2]]],
  same_support:[[[1,1],[3,1]],[[[0,1],[0,0],1],[[0,1],[1,1],2]]],
  mixed_arity:[[[2,1],[1,1],[3,2]],[[[0],[1],2],[[0,2],[0,1],1],[[1,2],[1,0],1]]],
  rank_three:[[[2,3],[1,1],[5,2],[5,4]],[[[0,1,2],[1,0,1],1],[[1,2,3],[0,0,1],2]]],
  ternary:[[[3,2,1],[1,1,1],[1,2,1]],[[[0,1],[0,2],1],[[0,2],[1,1],2]]]
};
const failed={};
for(const [name,[p,req]] of Object.entries(fixtures))failed[name]=solve(p,req,name==="rank_three"?2:4).map(t=>t.fail);
function enumerateCuts(weights,req,n){
  const dens=weights.map(w=>BigInt(w.reduce((a,b)=>a+b,0)));
  const D=dens.reduce((a,b)=>a*b/gcd(a,b),1n),scale=D**BigInt(2*n);
  const L=[],R=[],leftMap=new Map(),rightMap=new Map(),arcs=[];
  function nod(side,v,axis,i){
    const nodes=side?R:L, map=side?rightMap:leftMap, key=[v,axis,i].join(".");
    if(!map.has(key)){
      const a=BigInt(weights[v][axis])*D/dens[v];
      const power=a**BigInt(i)*(D-a)**BigInt(n-i);
      map.set(key,nodes.length);nodes.push({power,cap:choose(n,i)*power*D**BigInt(n)});
    }
    return map.get(key);
  }
  for(const [[v,w],[a,b],k] of req)for(let i=0;i<=n;i++)for(let j=0;j<=n;j++){
    const l=nod(0,v,a,i),r=nod(1,w,b,j);
    let ways=0n;
    for(let t=Math.max(0,i+j-n);t<Math.min(k,i+1,j+1);t++)
      ways+=choose(n,i)*choose(i,t)*choose(n-i,j-t);
    if(ways)arcs.push([l,r,ways*L[l].power*R[r].power]);
  }
  assert(L.length<18);
  let best=scale;
  for(let mask=0;mask<2**L.length;mask++){
    let loss=L.reduce((sum,node,i)=>sum+((mask&(2**i))?0n:node.cap),0n);
    if(loss>=best)continue;
    const inflow=R.map(()=>0n);
    for(const [l,r,cap] of arcs)if(mask&(2**l))inflow[r]+=cap;
    R.forEach((node,j)=>loss+=inflow[j]<node.cap?inflow[j]:node.cap);
    if(loss<best)best=loss;
  }
  return ratio(best,scale);
}
const cuts={};
for(const [name,[prob,req]] of Object.entries(fixtures))if(req.every(x=>x[0].length===2)){
  cuts[name]=Array.from({length:5},(_,n)=>enumerateCuts(prob,req,n));
}
const flowers={};
for(const [A,B,m,k,U,V] of [[2,2,2,1,1,1],[2,2,2,1,2,2],[2,2,2,2,1,1],
                             [2,2,2,2,2,2],[1,3,2,2,1,3],[3,3,2,1,3,1]]){
  const weights=[Array(A).fill(1),...Array.from({length:m},()=>Array(B).fill(1))],req=[];
  for(let j=1;j<=m;j++)for(let c=0;c<U;c++)for(let s=0;s<V;s++)req.push([[0,j],[c,s],k]);
  flowers[[A,B,m,k,U,V].join(",")]=solve(weights,req,12).map(t=>t.pass);
}

function binTail(n,k){
  if(k>n)return 3n**BigInt(n);
  let total=0n;
  for(let i=0;i<k;i++)total+=choose(n,i)*2n**BigInt(n-i);
  return total;
}
const pivots={};
for(const m of [1000,1000000]){
  const byQuota={};
  for(const k of [1,Math.ceil(Math.log(m)),Math.ceil(Math.log(m)**2)]){
    function exceeds(h){return BigInt(m)*binTail(h,k)>3n**BigInt(h);}
    let a=k-1,b=k;
    while(exceeds(b))b*=2;
    while(b-a>1){const mid=Math.floor((a+b)/2); if(exceeds(mid))a=mid;else b=mid;}
    assert(exceeds(b-1)&&!exceeds(b));byQuota[k]=b;
  }
  pivots[m]=byQuota;
}

function millionStar(){
  const m=1e6,k=14;
  const lf=[0];
  for(let i=1;i<=1000;i++)lf[i]=lf[i-1]+Math.log(i);
  const logC=(n,j)=>lf[n]-lf[j]-lf[n-j], cache=new Map();
  function completed(h,all){
    const key=2*h+Number(all);
    if(cache.has(key))return cache.get(key);
    if((all&&h<3*k)||(!all&&h<k))return 0;
    let tail=0,both=0;
    for(let i=0;i<k;i++){
      tail+=Math.exp(logC(h,i)+(h-i)*Math.log(2)-h*Math.log(3));
      if(all)for(let j=0;j<k;j++)
        both+=Math.exp(logC(h,i)+logC(h-i,j)-h*Math.log(3));
    }
    const fail=Math.min(1,Math.max(0,all?3*(tail-both):tail));
    const v=Math.exp(m*Math.log1p(-fail));cache.set(key,v);return v;
  }
  function cdf(n,all){
    let t=0;
    for(let i=0;i<=n;i++){
      const ci=completed(i,all);
      if(ci===0)continue;
      if(!all)t+=Math.exp(logC(n,i)+(n-i)*Math.log(2)-n*Math.log(3))*ci;
      else for(let j=0;j<=n-i;j++){
        const rest=completed(j,true)*completed(n-i-j,true);
        if(rest)t+=Math.exp(lf[n]-lf[i]-lf[j]-lf[n-i-j]-n*Math.log(3))*ci*rest;
      }
    }
    return t;
  }
  const out={};
  for(const all of [false,true]){
    const mode=all?"all":"one";out[mode]={};
    for(const [label,target] of [["1/20",.05],["1/2",.5],["19/20",.95]]){
      let a=0,b=500;
      while(b-a>1){const v=Math.floor((a+b)/2);if(cdf(v,all)>=target)b=v;else a=v;}
      assert(cdf(b-1,all)<target-1e-9 && cdf(b,all)>target+1e-9);
      out[mode][label]=b;
    }
  }
  return out;
}

// Exponential-family dual for a binary full cell and a lower bound on the left marginal.
function dualBucket(s,h,k){
  const p=1/3, law=[(1-p)**2,p*(1-p),p*(1-p),p*p];
  const d=(u,p)=>(u===0?0:u*Math.log(u/p))+(u===1?0:(1-u)*Math.log((1-u)/(1-p)));
  function feasible(t){
    const z=k/t;if(z>=p*p)return true;
    const leftCap=Math.log(h)/t;
    let l=0,r=p;
    if(leftCap<d(0,p))for(let a=0;a<64;a++){
      const mid=(l+r)/2;
      if(d(mid,p)>leftCap)l=mid;else r=mid;
    }
    const lower=leftCap===0?p:l;
    function tilt(theta){
      const dB=law[3]*Math.exp(theta),dA=law[0]+law[2]+law[1]*Math.exp(theta);
      const lam=Math.max(0,Math.log((1-z)*dB/(z*dA)));
      const ws=[law[0],law[1]*Math.exp(theta),law[2],dB*Math.exp(-lam)];
      const norm=ws.reduce((a,b)=>a+b,0),q=ws.map(w=>w/norm);
      return {q,dual:theta*lower-lam*z-Math.log(norm)};
    }
    let theta=0;
    if(tilt(0).q[1]+tilt(0).q[3]<lower){
      let a=0,b=1;
      while(tilt(b).q[1]+tilt(b).q[3]<lower)b*=2;
      for(let i=0;i<64;i++){
        const mid=(a+b)/2,Q=tilt(mid).q;if(Q[1]+Q[3]<lower)a=mid;else b=mid;
      }
      theta=(a+b)/2;
    }
    const {q,dual}=tilt(theta),u=q[1]+q[3];
    const primal=q.reduce((sum,v,i)=>sum+v*Math.log(v/law[i]),0);
    assert(q[3]<=z+1e-12&&d(u,p)<=leftCap+2e-12&&Math.abs(primal-dual)<2e-11);
    return t*dual<=Math.log(s);
  }
  let lo=k/(p*p),hi=2*lo;
  while(feasible(hi))hi*=2;
  for(let i=0;i<65;i++){const mid=(lo+hi)/2;if(feasible(mid))lo=mid;else hi=mid;}
  return (lo+hi)/2;
}
const bucketBenchmarks={};
for(const [s,h] of [[64,1],[150,2],[1000,10],[1e6,1],[1e6,4],[1e6,1e6]])
  for(const k of [1,14,100])bucketBenchmarks[[s,h,k].join(",")]=dualBucket(s,h,k);

function rowDeletion(){
  // Correlated settings, different quotas. Enumerate histories and all one-row deletions.
  const patterns=[[1,0,1],[0,1,1],[1,1,0]], quotas=[2,3,4], L=12;
  const score=counts=>Math.min(...counts.map((v,j)=>v*L/quotas[j]));
  let checks=0;
  for(let n=2;n<=7;n++)for(let id=0;id<3**n;id++){
    let a=id;const rows=[],counts=[0,0,0];
    for(let t=0;t<n;t++){const r=patterns[a%3];a=Math.floor(a/3); rows.push(r);r.forEach((v,j)=>counts[j]+=v);}
    const accumulated=rows.reduce((s,r)=>s+score(counts.map((v,j)=>v-r[j])),0);
    assert(accumulated<=(n-1)*score(counts));checks++;
  }
  return checks;
}

// The critical lower-bound construction must preserve exact marginals on the common sites.
const pOld=[.43,.51],pNew=[.44,.49];
let sum=0,marg=[0,0],allOnes=0;
for(const x of [0,1])for(const y of [0,1])for(const z of [0,1]){
  const prob=(v,p)=>v?p:1-p,cond=x&&y?0:.37;
  const q=prob(x,pOld[0])*prob(y,pOld[1])*prob(z,cond);
  const modified=q*prob(x,pNew[0])*prob(y,pNew[1])/(prob(x,pOld[0])*prob(y,pOld[1]));
  sum+=modified;marg[0]+=x*modified;marg[1]+=y*modified;allOnes+=x*y*z*modified;
}
assert(Math.abs(sum-1)<1e-12&&pNew.every((v,j)=>Math.abs(v-marg[j])<1e-12)&&allOnes===0);
console.log(JSON.stringify({fixture_failures:failed,packing_cuts:cuts,sunflower_success:flowers,pivots,
                            million_star_quantiles:millionStar(),bucket_benchmarks:bucketBenchmarks,
                            row_deletion_histories:rowDeletion(),
                            preserved_forbidden_mass:allOnes},null,2));
