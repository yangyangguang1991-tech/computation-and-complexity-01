"use strict";
// Independent finite enumeration for the overlap paper. Node.js 18+.
const assert = require("node:assert/strict");

function gcd(a,b) { while (b) [a,b]=[b,a%b]; return a; }
function ratio(a,b){const g=gcd(a,b); return (b/g===1n)?String(a/g):String(a/g)+"/"+String(b/g);}
function choose(n,k){let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c;}
function labels(edges){return [...new Set(edges.flat())].sort((a,b)=>a-b);}
function words(base,len) {
  const out=[];
  for(let c=0;c<base**len;c++){let x=c;const row=[];
    for(let j=0;j<len;j++){row.push(x%base);x=Math.floor(x/base);}out.push(row);}
  return out;
}

function coverage(edges,q,n,all,targets=edges.map(()=>0)) {
  // State is the set of observed (edge, pattern) pairs. Identical row masks coalesce.
  const verts=labels(edges),cols=new Map(verts.map((v,i)=>[v,i]));
  const size=all?q**edges[0].length:1;
  const target=(1n<<BigInt(edges.length*size))-1n;
  const mult=new Map();
  for(const row of words(q,verts.length)){
    let mask=0n;
    edges.forEach((edge,j)=>{
      const patt=edge.reduce((k,v)=>q*k+row[cols.get(v)],0);
      if(all||patt===targets[j])mask|=1n<<BigInt(j*size+(all?patt:0));
    });
    mult.set(mask,(mult.get(mask)||0n)+1n);
  }
  let states=new Map([[0n,1n]]);
  for(let i=0;i<n;i++){
    const next=new Map();
    for(const [old,count] of states)for(const [row,weight] of mult){
      const key=old|row;next.set(key,(next.get(key)||0n)+count*weight);
    }
    states=next;
  }
  const denom=BigInt(q)**BigInt(n*verts.length);
  assert.equal([...states.values()].reduce((a,b)=>a+b,0n),denom);
  return [denom-(states.get(target)||0n),denom];
}

function bruteCut(edges,q,n){
  // Enumerate every cut of the type network, independently of augmenting paths or an LP.
  const nodeIds=new Map(),arcs=[];
  function node(side,v,i){const k=[side,v,i].join(".");
    if(!nodeIds.has(k))nodeIds.set(k,nodeIds.size);
    return nodeIds.get(k);}
  const d=BigInt(q),a=d-1n,scale=d**BigInt(2*n);
  for(const side of [0,1])for(const v of new Set(edges.map(e=>e[side])))for(let i=0;i<=n;i++){
    const k=node(side,v,i);
    const cap=choose(n,i)*a**BigInt(n-i)*d**BigInt(n);
    arcs.push(side===0?[-1,k,cap]:[k,-2,cap]);
  }
  for(const [v,u] of edges)for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++){
    const cap=choose(n,i)*choose(n-i,j)*a**BigInt(2*n-i-j);
    arcs.push([node(0,v,i),node(1,u,j),cap]);
  }
  assert(nodeIds.size<=16);
  let best=BigInt(edges.length)*scale;
  for(let mask=0;mask<2**nodeIds.size;mask++){
    let value=0n;
    for(const [from,to,cap] of arcs){
      if((from===-1||((mask>>from)&1))&&(to===-2||!((mask>>to)&1)))value+=cap;
      if(value>=best)break;
    }
    if(value<best)best=value;
  }
  return [best,scale];
}

function overlapChecks() {
  // Avoiding distribution Q on 00,10,01,11 is (1/4,1/2,1/4,0).
  // True bits have p=1/2. The left marginal is unchanged, the right is biased.
  const weight=[1,2,1,0];
  const results=[];
  for(const n of [1,2,3,4]) {
    const alphabet=words(2,n);
    function lik(left,right,cut){
      let joint=1,r=1;
      for(let t=0;t<n;t++){joint*=weight[left[t]+2*right[t]];r*=right[t]?0.5:1.5;}
      // Truncate the full and right faces, with fixed slack 0.24 in nats.
      const dR=0.25*Math.log(0.5)+0.75*Math.log(1.5),dFull=0.5*Math.log(2);
      return cut&&(r>Math.exp(n*(dR+0.24))||joint>Math.exp(n*(dFull+0.24)))?0:joint;
    }
    const sums={left_left:0,cross:0,right_right:0};
    let mean=0;
    for(const a of alphabet)for(const b of alphabet){
      mean+=lik(a,b,true);
      for(const c of alphabet){
        sums.left_left+=lik(a,b,true)*lik(a,c,true);
        sums.cross+=lik(a,b,true)*lik(b,c,true);
        sums.right_right+=lik(a,b,true)*lik(c,b,true);
      }
    }
    const denominator=alphabet.length**3;
    assert(sums.left_left<=denominator&&sums.cross<=denominator);
    const dR=0.25*Math.log(0.5)+0.75*Math.log(1.5);
    assert(sums.right_right/denominator<=Math.exp(n*(dR+0.24)));
    for(const a of alphabet){
      assert.equal(alphabet.reduce((v,b)=>v+lik(a,b,false),0),alphabet.length);
    }
    results.push({n,mean:ratio(BigInt(mean),BigInt(alphabet.length**2)),
      left_left:ratio(BigInt(sums.left_left),BigInt(denominator)),
      cross:ratio(BigInt(sums.cross),BigInt(denominator)),
      right_right:ratio(BigInt(sums.right_right),BigInt(denominator))});
  }
  return results;
}

const tests={matching:[[0,1],[2,3]],star:[[0,1],[0,2]],path:[[0,1],[1,2]],
             triangle:[[0,1],[0,2],[1,2]],rank3_shared_pair:[[0,1,2],[1,2,3]],
             rank3_shared_vertex:[[0,1,2],[2,3,4]]};
const exact={},cuts={},allPatterns={};
for(const [name,edges] of Object.entries(tests)){
  const rank=edges[0].length;
  exact[name]=[];
  for(let n=0;n<=(rank===2?3:2);n++){
    const [miss,d]=coverage(edges,3,n,false);
    exact[name].push(ratio(miss,d));
    if(rank===2 && (n<=2 || name!=="triangle")){
      const [f,scale]=bruteCut(edges,3,n);
      assert(miss*scale<=f*d);
      cuts[name+"_"+n]=ratio(f,scale);
    }
  }
}
assert.equal(exact.star[2],"668/729");
assert.equal(exact.matching[2],"6272/6561");
assert.equal(exact.path[2],exact.star[2]);
assert.notEqual(exact.star[2],exact.matching[2]);
for(const name of ["star","triangle"]){
  const edges=tests[name];
  for(const n of [4,8,12,16,24]){
    const [f,d]=coverage(edges,2,n,true);
    assert(f*4n**BigInt(n)<=d*BigInt(4*edges.length)*3n**BigInt(n));
    allPatterns[name+"_"+n]=ratio(f,d);
  }
}
const conflicting={};
const targetPatterns=[0,1,3], mixed=tests.triangle;
for(const n of [2,4,8,12,16]){
  const [miss,d]=coverage(mixed,2,n,false,targetPatterns);
  const [all,ad]=coverage(mixed,2,n,true);
  assert(miss*ad<=all*d);
  conflicting[n]=ratio(miss,d);
}
// On the three edges, no global assignment can realize all three patterns at once.
const matched=words(2,3).map(row=>mixed.filter(([v,u],i)=>2*row[v]+row[u]===targetPatterns[i]).length);
assert(Math.max(...matched)<3 && Math.max(...matched)>=3/4);
console.log(JSON.stringify({single_pattern:exact,cuts,all_patterns_binary:allPatterns,conflicting,
  shared_likelihood:overlapChecks()},null,2));
