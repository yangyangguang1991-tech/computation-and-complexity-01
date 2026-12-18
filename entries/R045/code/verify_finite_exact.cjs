"use strict";
// Independent forward placement, not the inverse symbolic rule used by Python.
const fs=require("node:fs"), hash=require("node:crypto"), assert=require("node:assert/strict");
const data=n=>JSON.parse(fs.readFileSync(n,"utf8").replace(/^\uFEFF/,""));
const prod=v=>v.reduce((x,y)=>x*y,1);
function gcd(a,b){while(b){let r=a%b;a=b;b=r}return a}
function divisors(n){
  let ds=[];for(let i=1;i*i<=n;i++)if(n%i===0){ds.push(i);if(i*i<n)ds.push(n/i)}
  return ds.sort((x,y)=>y-x);
}
function coretable(m){
  let c=m.core, t=new Int32Array(c);t.fill(-1);
  const lens=m.U.map((u,j)=>u*m.V[j]), bases=lens.map(s=>{
    let v=c/s,b=v;while(b%s!==1)b+=v;return b
  });
  function digits(x,bs){
    let y=[];for(let i=2;i>=0;i--){y.unshift(x%bs[i]);x=Math.floor(x/bs[i])}return y
  }
  for(let a=0;a<prod(m.V);a++){
    const row=digits(a,m.V),start=row.map((h,l)=>h*m.U[l]);
    if(row[1]===0&&row[2]===1)start[0]++;
    if(row[2]===0&&row[0]===1)start[1]++;
    if(row[0]===0&&row[1]===1)start[2]++;
    for(let b=0;b<prod(m.U);b++){
      let col=digits(b,m.U), index=0;
      for(let l=0;l<3;l++)index+=(col[l]+start[l])*bases[l];
      index%=c;
      assert.equal(t[index],-1);t[index]=b;
    }
  }
  assert(!t.includes(-1));return t
}
function counts(w,q,n,ds){
  // All ordered equal-symbol pairs, bucketed by exact gcd, using one table of n counts.
  const cnt=new Uint32Array(n), start=new Uint32Array(q+1), order=new Uint32Array(n);
  for(let v of w)start[v+1]++;
  for(let j=1;j<=q;j++){assert.equal(start[j],n/q);start[j]+=start[j-1]}
  let head=start.slice();
  for(let t=0;t<n;t++)order[head[w[t]]++]=t;
  let exact=[];
  for(let d of ds){
    let total=0;
    for(let y=0;y<q;y++){
      for(let a=start[y];a<start[y+1];a++) total+=1+2*cnt[order[a]%d]++;
      for(let a=start[y];a<start[y+1];a++)cnt[order[a]%d]=0
    }
    for(let j=0;j<exact.length;j++)if(ds[j]%d===0)total-=exact[j];
    assert(total>=0&&Number.isSafeInteger(total));exact.push(total)
  }
  assert.equal(exact.reduce((a,b)=>a+b),n*n/q);return exact
}
function check(m,out){
  const n=prod(m.q),d=m.d,L=n/d,k=m.q.length,ds=divisors(n);
  assert(n*n<=Number.MAX_SAFE_INTEGER);
  assert.deepEqual([m.q,n,d],[out.q,out.n,out.d]);
  let tbl=L===1?null:coretable(m);
  let digest=hash.createHash("sha256"),seen=new Uint8Array(ds.length),masks=0;
  for(let j=0;j<k;j++){
    let w=new Uint32Array(n),p=gcd(d,m.q[j]),r=m.q[j]/p,fst=new Int32Array(r).fill(-1),step=new Uint32Array(r).fill(L);
    for(let z=0;z<L;z++){
      let v=0;
      if(tbl){
        const first=z%(m.U[0]*m.V[0]);
        const owner=j===m.owner;
        if(owner)v=tbl[z%tbl.length];
        else for(let a=0;a<3;a++)if(m.receivers[a]===j)
          v=v*m.V[a]+Math.floor(z/m.U[a])%m.V[a];
        const key=Number(owner?first<m.U[0]:first%m.U[0]===0);
        const h=m.old[j],f=m.fresh[j];
        v=(v*h+Math.floor(z/tbl.length)%h)*f+(z+f-key)%f
      }
      if(v>=r)throw Error("bad label");
      if(fst[v]===-1)fst[v]=z;else step[v]=gcd(step[v],z-fst[v]);
      for(let b=0;b<d;b++)w[z*d+b]=v*p+b%p
    }
    if(L>1){
      for(let a=0;a<r;a++){assert(fst[a]>=0);assert.equal(step[a],1)}
      masks+=r
    }
    const bytes=Buffer.from(w.buffer);
    if(require('node:os').endianness()!=='LE')bytes.swap32();
    digest.update(bytes);
    if(require('node:os').endianness()!=='LE')bytes.swap32();
    counts(w,m.q[j],n,ds).forEach((v,j)=>{if(!v)seen[j]=1})
  }
  assert.equal(digest.digest('hex'),out.sha256);
  assert(seen.slice(1).every(v=>v===1));
  return {n,d,sites:k,entries:n*k,separatorClasses:ds.length-1,fullMasks:masks}
}
const src=data("finite_profiles.json").examples,notes=data("finite_words.json");
assert.equal(src.length,notes.length);
const rows=src.map((m,j)=>check(m,notes[j]));
const s=x=>rows.reduce((a,b)=>a+b[x],0);
console.log(JSON.stringify({rows,entries:s('entries'),classes:s('separatorClasses'),fullMasks:s('fullMasks')}));
