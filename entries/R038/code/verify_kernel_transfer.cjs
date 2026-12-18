"use strict";
// Independent transfer-matrix, finite coverage, and isospectral checks. Node >= 16.
const assert = require("node:assert/strict");
const S = 10n ** 26n;
const indices = n => Array.from({length:n}, (_,i) => i);
const sum = xs => xs.reduce((a,b) => a+b, 0n);
const floor = (a,b) => a >= 0n ? a/b : -((-a+b-1n)/b);
const ceil = (a,b) => -floor(-a,b);
function integerSqrt(x) {
  if (x < 2n) return x;
  let y = 1n << BigInt(Math.ceil(x.toString(2).length / 2));
  for (;;) {
    const z = (y+x/y)/2n;
    if (z >= y) return y;
    y = z;
  }
}
function fixed(x) {
  const sign = x.startsWith("-") ? -1n : 1n;
  const [a,b=""] = x.replace("-","").split(".");
  assert(b.length <= 26);
  return sign*(BigInt(a||0)*S+BigInt(b.padEnd(26,"0")));
}
function display(k, digits=10) {
  const q = 10n**BigInt(digits);
  const n = floor(k*q,S);
  return (n/q).toString()+"."+(n%q).toString().padStart(digits,"0");
}
function printBounds([a,b], digits=10) {
  assert(a<=b);
  const unit = 10n**BigInt(26-digits);
  return [display(a,digits),display(ceil(b,unit)*unit,digits)];
}
function rationalWeights(nums,den) {
  return nums.map(n=>[floor(n*S,den),ceil(n*S,den)]);
}
function optimalWeights() {
  // These rational enclosures are contained in the exact check interface.
  const tl=fixed("-.2169465573371"), th=fixed("-.2169465573370");
  const ul=fixed(".1666588670517"), uh=fixed(".1666588670518");
  const sl=integerSqrt(floor(ul*S,3n)), sh=1n+integerSqrt(ceil(uh*S,3n));
  const bl=floor(S-th,3n), bh=ceil(S-tl,3n);
  return [[floor(S+2n*tl,3n),ceil(S+2n*th,3n)],[bl+sl,bh+sh],[bl-sh,bh-sl]];
}
function reversibleWeights() {
  // The exact one-dimensional isolating interval proved in transition.
  const t0=fixed("-.256696972202"), t1=fixed("-.256696972201");
  const off=[floor(S-t1,3n),ceil(S-t0,3n)];
  return [[floor(S+2n*t0,3n),ceil(S+2n*t1,3n)],off,off];
}
function markov(p) {
  return indices(9).map(i=>indices(9).map(j=>{
    const a=p[(3+j%3-i%3)%3], b=p[(3+Math.floor(j/3)-Math.floor(i/3))%3];
    return [floor(a[0]*b[0],S),ceil(a[1]*b[1],S)];
  }));
}
function variants(mask) {
  const orbit = new Set();
  for (let a=0;a<3;a++) for (let b=0;b<3;b++) for (let swap=0;swap<2;swap++) {
    let next=0;
    for (let i=0;i<9;i++) if ((1<<i)&mask) {
      const x=i%3, y=Math.floor(i/3);
      const j=(a+(swap?y:x))%3+3*((b+(swap?x:y))%3);
      next |= 1<<j;
    }
    orbit.add(next);
  }
  return orbit;
}
function productPower(value,n,up) {
  const round=up?ceil:floor;
  let x=value, y=S;
  while (n>0) {
    if (n%2) y=round(y*x,S);
    x=round(x*x,S);
    n=Math.floor(n/2);
  }
  return y;
}
function finite(weights,m=1000000,max=150) {
  const matrix=markov(weights), seen=new Set(), failures=indices(max+1).map(()=>[0n,0n]);
  let orbits=0;
  for (let mask=1;mask<512;mask++) {
    if (seen.has(mask)) continue;
    const orbit=variants(mask);
    for (const other of orbit) seen.add(other);
    orbits++;
    const count=BigInt(orbit.size), ids=indices(9).filter(i=>!(mask&(1<<i)));
    if (!ids.length) continue;
    let lo=ids.map(()=>S), hi=lo.slice();
    for (let n=1;n<=max;n++) {
      const l=count*floor(sum(lo),9n), h=count*ceil(sum(hi),9n);
      if ((9-ids.length)%2) {failures[n][0]+=l; failures[n][1]+=h;}
      else {failures[n][0]-=h; failures[n][1]-=l;}
      const nextLo=ids.map(i=>floor(sum(ids.map((j,k)=>matrix[i][j][0]*lo[k])),S));
      const nextHi=ids.map(i=>ceil(sum(ids.map((j,k)=>matrix[i][j][1]*hi[k])),S));
      lo=nextLo; hi=nextHi;
    }
  }
  assert.equal(seen.size,511);
  const success=n=>[productPower(S-failures[n][1],m,false),productPower(S-failures[n][0],m,true)];
  for (let n=2;n<=max;n++) {
    if (failures[n-1][1] > S/1000n) continue;
    const left=success(n-1), right=success(n);
    if (left[1]*2n<S && right[0]*2n>S)
      return {median:n, success_previous:printBounds(left),success_at:printBounds(right),orbits};
  }
  throw Error("median not bracketed");
}
const mm=(a,b)=>a.map(row=>indices(b[0].length).map(j=>sum(row.map((v,k)=>v*b[k][j]))));
const eye=n=>indices(n).map(i=>indices(n).map(j=>BigInt(i===j)));
const kron=(a,b)=>a.flatMap(row=>b.map(r=>row.flatMap(v=>r.map(w=>w*v))));
const taboo=(a,i)=>a.filter((_,k)=>k!==i).map(row=>row.filter((_,k)=>k!==i));
function polynomial(a) {
  // Newton identities from traces of ordinary integer matrix powers.
  const n=a.length, traces=[0n], co=[1n];
  let power=eye(n);
  for(let k=1;k<=n;k++) {
    power=mm(power,a);
    traces.push(sum(power.map((r,i)=>r[i])));
    const numerator=-sum(co.map((v,i)=>v*traces[k-i]));
    assert.equal(numerator%BigInt(k),0n);
    co.push(numerator/BigInt(k));
  }
  return co;
}
const same=(a,b)=>a.every((x,i)=>x===b[i]);
function exactAudit(k) {
  const a=kron(k,k), p=polynomial(a), subs=indices(9).map(i=>polynomial(taboo(a,i)));
  assert(same(p.slice(0,-1).map((v,i)=>BigInt(9-i)*v),indices(9).map(i=>sum(subs.map(s=>s[i])))));
  return {p,allEqual:subs.every(s=>same(s,subs[0]))};
}
function perron(b,den) {
  let v=b.map(()=>1n);
  const step=vec=>b.map(row=>sum(row.map((x,i)=>x*vec[i])));
  for(let n=0;n<88;n++) v=step(v);
  const w=step(v);
  const lo=w.map((x,i)=>floor(S*x,den*v[i])), hi=w.map((x,i)=>ceil(S*x,den*v[i]));
  return [lo.reduce((a,b)=>a<b?a:b),hi.reduce((a,b)=>a>b?a:b)];
}
function spectralCheck() {
  const kernel=[[6n,19n,5n],[5n,6n,19n],[19n,5n,6n]], unit=eye(3), z=[1n,-1n,0n], w=[1n,1n,-2n];
  const shear=sign=>unit.map((row,i)=>row.map((v,j)=>20n*v+sign*z[i]*w[j]));
  const a=kernel.map(r=>r.map(v=>400n*v)), b=mm(mm(shear(1n),kernel),shear(-1n));
  assert(b.every(r=>r.every(v=>v>0n)&&sum(r)===12000n));
  assert(indices(3).every(i=>sum(b.map(r=>r[i]))===12000n));
  const as=exactAudit(a),bs=exactAudit(b);
  assert(same(as.p,bs.p) && as.allEqual && !bs.allEqual);
  const den=12000n**2n, prodA=kron(a,a), prodB=kron(b,b);
  const x=perron(taboo(prodA,0),den);
  const ys=indices(9).map(i=>perron(taboo(prodB,i),den));
  const best=ys.reduce((v,y)=>y[0]>v[0]?y:v), upper=ys.reduce((v,y)=>y[1]>v?y[1]:v,0n);
  assert(best[0]>x[1]);
  // A second entry rule with four decimal places has a strictly smaller taboo radius.
  const qr=[[1887n,6413n,1700n],[1700n,1887n,6413n],[6413n,1700n,1887n]];
  const approx=perron(taboo(kron(qr,qr),0),10000n**2n);
  assert(approx[1]<x[0]);
  return {same_characteristic_polynomial:true, nine_cofactors_checked:true,
          circulant_radius:printBounds(x,12),sheared_worst_radius:printBounds([best[0],upper],12),
          rational_rule_radius:printBounds(approx,12)};
}
const schedules={
  independent:rationalWeights([1n,1n,1n],3n),
  reversible_optimizer:reversibleWeights(),
  previous_directed:rationalWeights([6n,19n,5n],30n),
  rational_implementation:rationalWeights([1887n,6413n,1700n],10000n),
  algebraic_optimizer:optimalWeights()
};
let result={independent_spectral_audit:spectralCheck(),finite:{}};
for (const [name,weights] of Object.entries(schedules)) result.finite[name]=finite(weights);
console.log(JSON.stringify(result,null,2));
