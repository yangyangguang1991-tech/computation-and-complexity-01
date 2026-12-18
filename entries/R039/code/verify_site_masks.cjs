"use strict";
// Positive integer counting of visited masks, with a separate closed formula for iid partners.
const assert=require("node:assert/strict");
const crypto=require("node:crypto");
const scale=10n**32n;
const ceil=(a,b)=>-floor(-a,b);
function floor(a,b){return a>=0n?a/b:-((-a+b-1n)/b);}
function scaledPower(value,n,up) {
  let a=value, out=scale;
  const rnd=up?ceil:floor;
  while(n>0) {
    if(n%2) out=rnd(out*a,scale);
    a=rnd(a*a,scale);
    n=Math.floor(n/2);
  }
  return out;
}
function printed(lo,hi,digits=12) {
  const unit=10n**BigInt(32-digits), d=10n**BigInt(digits);
  const str=x=>(x/d).toString()+"."+(x%d).toString().padStart(digits,"0");
  assert(0n<=lo && lo<=hi && hi<=scale);
  return [str(floor(lo,unit)),str(ceil(hi,unit))];
}
function destinations() {
  const values=Array.from({length:512},()=>[]);
  for(let mask=1;mask<512;mask+=2) {
    for(let k=0;k<9;k++) {
      let shifted=1;
      for(let j=0;j<9;j++) if(mask&(1<<j)) {
        const x=(3+j%3-k%3)%3, y=(3+Math.floor(j/3)-Math.floor(k/3))%3;
        shifted |= 1<<(x+3*y);
      }
      values[mask][k]=shifted;
    }
  }
  return values;
}
function count(p,q,checkIid=false) {
  const transitions=destinations(), a=p.reduce((s,v)=>s+v), b=q.reduce((s,v)=>s+v);
  const mult=a*b, inc=[];
  for(let k=0;k<9;k++) if(p[k%3] && q[Math.floor(k/3)])
    inc.push([k,p[k%3]*q[Math.floor(k/3)]]);
  const targets=[[1n,20n],[1n,2n],[19n,20n]];
  const quantiles={}, curve={}, goodPathCounts=[], digest=crypto.createHash("sha256");
  let v=Array(512).fill(0n), denom=1n, prev=[0n,0n];
  v[1]=1n;
  for(let n=1;n<=180;n++) {
    const good=v[511];
    goodPathCounts.push(good.toString());
    digest.update(n+" "+good.toString()+" "+denom.toString()+"\n","ascii");
    assert.equal(v.reduce((x,y)=>x+y),denom);
    if(checkIid) {
      const h=Math.floor(n/3),rem=n%3;
      const coupon=k=>k===0?0n:3n**BigInt(k)-3n*2n**BigInt(k)+3n;
      const all=[0,1,2].reduce((u,k)=>u*coupon(h+(k<rem?1:0)),1n);
      assert.equal(good*3n**BigInt(n),all*denom);
    }
    const lo=scaledPower(floor(good*scale,denom),1000000,false);
    const hi=scaledPower(ceil(good*scale,denom),1000000,true);
    if(n>=90 && n<=160) curve[n]=printed(lo,hi);
    for(const [num,div] of targets) {
      const key=num.toString()+"/"+div.toString();
      if(!(key in quantiles) && prev[1]*div<num*scale && lo*div>=num*scale)
        quantiles[key]={n,before:printed(...prev),at:printed(lo,hi)};
    }
    prev=[lo,hi];
    const next=Array(512).fill(0n);
    for(let mask=1;mask<512;mask+=2) if(v[mask])
      for(const [k,w] of inc) next[transitions[mask][k]]+=w*v[mask];
    v=next; denom*=mult;
  }
  assert.equal(Object.keys(quantiles).length,3);
  return {quantiles,curve,good_path_counts:goodPathCounts,integer_path_sequence_sha256:digest.digest("hex"),rounds_checked:180};
}
const clock=[0n,1n,0n];
const fair=count(clock,[1n,1n,0n]);
for(const weights of [[1n,0n,1n],[0n,1n,1n]]) assert.deepEqual(count(clock,weights),fair);
const iid=count(clock,[1n,1n,1n],true);
function uniformCurve() {
  const curve={}, bin=[1n,9n,36n,84n,126n,126n,84n,36n,9n,1n];
  for(let n=90;n<=160;n++) {
    const power=BigInt(n), denom=9n**power;
    let good=0n;
    for(let j=0;j<=9;j++) good+=(j%2?-1n:1n)*bin[j]*BigInt(9-j)**power;
    curve[n]=printed(scaledPower(floor(good*scale,denom),1000000,false),
                     scaledPower(ceil(good*scale,denom),1000000,true));
  }
  assert(curve[139][1]<"0.500000000000" && curve[140][0]>"0.500000000000");
  return curve;
}
console.log(JSON.stringify({fair_clock:fair,iid_partner_clock:iid,
  independent_uniform_curve:uniformCurve(),equal_fair_implementations:3},null,2));
