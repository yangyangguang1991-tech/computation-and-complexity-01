"use strict";
// Enumerate minimal covers of one edge and independently compare the bipartite
// rate optimization (all ternary binary-indicator joint types) with its formula.
function countBits(x) {let c=0;while (x) {x &= x-1;c++;}return c;}
const gamma = j => 0.45 * 2**(1-j);
function covers(r) {
  const full=(1<<r)-1, faces=Array.from({length:full-1},(_,i)=>i+1);
  let checked=0, largest=0;
  function extend(parts,mask,index) {
    if (mask===full) {
      const privateNodes=parts.map((v,j)=>v & ~parts.reduce((rest,w,i)=>i===j?rest:rest|w,0));
      if (privateNodes.some(x=>!x)) return;
      checked++;
      const sum=parts.reduce((z,s)=>z+gamma(r-countBits(s)),0);
      if (sum>0.90000000001) throw Error("Minimal cover exponent exceeded 9/10");
      largest=Math.max(largest,sum);return;
    }
    if (parts.length===r) return;
    for(let j=index;j<faces.length;j++) if(faces[j]&~mask) extend([...parts,faces[j]],mask|faces[j],j+1);
  }
  extend([],0,0); return {r,checked,largest};
}
function div(x,y) {
  return x.reduce((sum,z,i)=>sum+(z>0?z*Math.log(z/y[i]):0),0);
}
function marg(a,p) {return div([a,1-a],[p,1-p]);}
function entropyCheck(r,q) {
  const p=1/q,b=-Math.log1p(-p), J=p**(r-1)*b, actual=[];
  const full=(1<<r)-1, pivot=1<<(r-1), joint=[];
  for (let x=0;x<=full;x++) {
    const parent=x&(pivot-1), weight=countBits(parent);
    const mass=p**weight * (1-p)**(r-1-weight);
    const last=parent===pivot-1 ? 0 : p;
    joint[x]=mass * ((x&pivot)?last:1-last);
  }
  if (Math.abs(joint.reduce((a,b)=>a+b,0)-1)>1e-12 || joint[full]!==0) throw Error("Bad joint law");
  for(let s=1;s<=r;s++){
    const keep=pivot|((1<<(s-1))-1), v=Array(1<<s).fill(0), ref=[];
    for(let x=0;x<=full;x++){
      const y=(x&keep&(pivot-1)) + ((x&pivot)?1<<(s-1):0);v[y]+=joint[x];
    }
    for(let y=0;y<v.length;y++)ref[y]=p**countBits(y)*(1-p)**(s-countBits(y));
    const ratio=div(v,ref)/J, j=r-s;
    const exact=j?marg(p*(1-p**j),p)/(b*p**j):1;
    if(Math.abs(ratio-exact)>2e-6 || (j&&ratio>=gamma(j)))throw Error("Marginal exponent");
    actual.push(exact);
  }return actual;
}
function phase(a) {
  const p=1/3,b=Math.log(1.5),c=Math.log(9/8);
  if(a>=marg(.25,p)/c)return 1/c;
  if(a===0)return 3/b;
  let lo=.25,hi=p;
  for(let i=0;i<60;i++){
    const u=(lo+hi)/2, d=marg(u,p);
    if(d/(d+b*u)>a)lo=u;else hi=u;
  }const u=(lo+hi)/2;return 1/(marg(u,p)+b*u);
}
function directRates(a, beta, grid) {
  // Maximize min(1/J, a/D_left, beta/D_right) over ALL avoiding joint laws.
  const p=1/3, ref=[(1-p)**2,p*(1-p),p*(1-p)], marginals=[];
  for(let i=0;i<=grid;i++)marginals[i]=Math.max(0,marg(i/grid,p));
  let best=0;
  for(let i=0;i<=grid;i++)for(let j=0;j<=grid-i;j++){
    const u=i/grid,v=j/grid,J=div([1-u-v,u,v],ref);
    const left=marginals[i] < 1e-14?Infinity:a/marginals[i];
    const right=marginals[j] < 1e-14?Infinity:beta/marginals[j];
    best=Math.max(best,Math.min(1/J,left,right));
  }return best;
}
const checked=[];
for(let r=2;r<=8;r++)for(const q of [2,3,4,5,8]){entropyCheck(r,q);checked.push([r,q]);}
const comparisons=[];
for(const a of [0,.01,.05,.10,.14,.5,1]){
  for(const b of new Set([Math.max(a,1-a),1])){
    const analytic=phase(a), numeric=directRates(a,b,600);
    if(numeric>analytic+1e-8 || analytic-numeric>.025) throw Error("Variational cross-check");
    comparisons.push({a,b,analytic,grid:numeric});
  }
}
console.log(JSON.stringify({minimal_covers:[2,3,4,5].map(covers),marginal_parameter_pairs:checked,
                          type_grid:600,biregular:comparisons},null,2));
