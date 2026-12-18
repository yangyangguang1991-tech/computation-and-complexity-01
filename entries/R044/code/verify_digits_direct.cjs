"use strict";
// Independent of Python modules. Check explicit words by scanning every relative phase.
const fs=require("node:fs"), path=require("node:path"), assert=require("node:assert/strict");
function read(f){return JSON.parse(fs.readFileSync(path.join(__dirname,f),"utf8").replace(/^\uFEFF/,""))}
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function mod(x,n){return ((x%n)+n)%n}
function verify(row){
  const {period:n,stop:d,residual:l,left:A,right:B,alphabets:[a,b],words:[X,Y]}=row;
  assert.equal(n,a*b);assert.equal(d*l,n);assert.equal(A.length*B.length,l);
  assert.equal(a,d*B.length);assert.equal(b,A.length);assert.equal(X.length,n);assert.equal(Y.length,n);
  for(const mask of [A,B]){
    assert(mask.every(v=>Number.isInteger(v)&&v>=0&&v<l));
    assert.equal(mask[0],0);
    assert.equal(mask.reduce(gcd,l),1);
    assert.equal(new Set(mask).size,mask.length);
  }
  // Verify the two partitions and the explicit d-prefix, even with carry.
  const used=new Set(),diff=new Set();
  for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++){
    const t=(A[i]+B[j])%l;
    used.add(t);diff.add(mod(A[i]-B[j],l));
    for(let h=0;h<d;h++){
      assert.equal(X[t*d+h],j*d+h);
      assert.equal(Y[t*d+h],i);
    }
  }
  assert.equal(used.size,l);assert.equal(diff.size,l);
  // This pass derives all local fibers from the words alone, for every offset inside the block.
  let fibers=0;
  for(let h=0;h<d;h++)for(const W of [X,Y]){
    let groups=new Map();
    for(let t=0;t<l;t++){
      const s=W[h+t*d];
      if(!groups.has(s))groups.set(s,[]);
      groups.get(s).push(t);
    }
    assert.equal(groups.size,W===X?a/d:b);
    for(let V of groups.values()){
      assert.equal(V.reduce((k,t)=>gcd(k,t-V[0]),l),1);
      fibers++;
    }
  }
  let first=Int32Array.from(X,v=>v*b), twice=Int32Array.from([...Y,...Y]), seen=new Int32Array(n);
  for(let s=0;s<n;s++){
    for(let t=0;t<n;t++){
      const key=first[t]+twice[t+s];
      if(seen[key]===s+1)throw Error("repeated output at relative phase "+s);
      seen[key]=s+1;
    }
  }
  let match=[];
  for(let t=0;t<n;t++)if(X[mod(t+row.phases[0],n)]===row.settings[0]&&Y[mod(t+row.phases[1],n)]===row.settings[1])match.push(t);
  assert.equal(match.length,1);
  return {n,d,alphabet:[a,b],relativePhases:n,records:n*n,fibers,uniqueTime:match[0]};
}
let rows=read("digits_clocks.json").map(verify);
assert.deepEqual(rows.map(q=>[q.n,q.d]),[[1,1],[900,1],[1260,1],[2520,1],[4620,1],[30030,1],[27720,6],[2310,2310]]);
console.log(JSON.stringify({rows,totalRecords:rows.reduce((s,k)=>s+k.records,0),totalFibers:rows.reduce((s,k)=>s+k.fibers,0)},null,2));
