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
  let c=prod(m.U)*prod(m.V), t=new Int32Array(c);t.fill(-1);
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
  const n=prod(m.q),d=m.stop,L=n/d,k=m.q.length,ds=divisors(n);
  assert(n*n<=Number.MAX_SAFE_INTEGER&&L*d===n);
  assert.deepEqual([m.q,n,d],[out.q,out.n,out.d]);
  let {blocks:b,leader:r}=m;
  let U=b.map(a=>a[0]),V=b.map(a=>a[1]),tbl=L===1?null:coretable({U,V});
  let digest=hash.createHash('sha256'),seen=new Uint8Array(ds.length),masks=0;
  for(let j=0;j<k;j++){
    let w=new Uint32Array(n);
    let pre=[],post=[],size=1;
    for(let key of Object.keys(m.pi).map(Number).sort((a,b)=>a-b)){
      let a=1,c=1;
      for(let x of m.pi[key]){
        if(x===j)size*=key;
        if(d%(a*key)===0){
          if(x===j)pre.push([key,a]);a*=key
        }else{
          if(x===j&&tbl.length%(c*key)!==0)post.push([key,c]);c*=key
        }
      }
    }
    assert.equal(size,m.q[j]);
    assert.deepEqual([pre,post],[m.prefix[j],m.rest[j]]);
    let resN=m.q[j]/prod(pre.map(x=>x[0])),fst=new Int32Array(resN).fill(-1),step=new Uint32Array(resN).fill(L);
    for(let time=0;time<n;time++){
      let z=Math.trunc(time/d),v=0;
      for(const [p,a] of pre)v=v*p+Math.trunc(time/a)%p;
      if(tbl){
        let code=0,base=1;
        if(j===r){code=tbl[z%tbl.length];base=prod(U)}
        else for(const [u,h,i] of b)if(i===j){code=code*h+Math.trunc(z/u)%h;base*=h}
        const key=Number(j===r?z%(U[0]*V[0])<U[0]:z%U[0]===0);
        for(const [p,a] of post){
          code=code*p+(a===1?(z-key+p)%p:Math.trunc(z/a)%p);base*=p
        }
        assert.equal(base,resN);
        if(time%d===0){
          if(fst[code]===-1)fst[code]=z;else step[code]=gcd(step[code],z-fst[code])
        }
        v=v*base+code
      }
      w[time]=v
    }
    if(L>1){
      for(let a=0;a<resN;a++){assert(fst[a]>=0);assert.equal(step[a],1)}
      masks+=resN
    }
    counts(w,m.q[j],n,ds).forEach((v,h)=>{if(!v)seen[h]=1});
    const bytes=Buffer.from(w.buffer);
    if(require('node:os').endianness()!=='LE')bytes.swap32();
    digest.update(bytes)
  }
  assert.equal(digest.digest('hex'),out.digest);
  assert(seen.slice(1).every(v=>v===1));
  return {n,d,sites:k,entries:n*k,separatorClasses:ds.length-1,fullMasks:masks}
}
const src=data("stopping_profiles.json").examples,notes=data("stopping_words.json").rows;
assert.equal(src.length,notes.length);
const rows=src.map((m,j)=>check(m,notes[j]));
const s=x=>rows.reduce((a,b)=>a+b[x],0);
console.log(JSON.stringify({rows,entries:s('entries'),classes:s('separatorClasses'),fullMasks:s('fullMasks')}));
