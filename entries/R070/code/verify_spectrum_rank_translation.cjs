"use strict";
/* Excluding nonzero translations on 39-word supports.
   Run with Node.js. All arithmetic on masks is exact. The complete 6-mode seed list is read from catalog_rank_data.json.
   A support means a set of words, invariant as a set. */
const assert=require("node:assert/strict")

function words(n,b){
 return Array.from({length:b**n},(_,i)=>i.toString(b).padStart(n,"0"))
}
function rot(w,k,r){return w.slice(r,k)+w.slice(0,r)+w.slice(k)}
function orbit(w,k=w.length){
 return [...new Set(Array.from({length:k},(_,j)=>rot(w,k,j)))]
}
function orbits(n,b){
 return words(n,b).map(w=>orbit(w)).filter(L=>L.every(x=>x>=L[0]))
}
function pop(w){return [...w].reduce((h,b)=>h+Number(b),0)}
function at(w,x){for(let i=0;i<x.length;i++)if(w[i]==x[i])return 0;return 1}
function mask(L,B){
 return B.reduce((s,x,i)=>s|((L.reduce((t,w)=>t^at(w,x),0))<<i),0)
}
function target(B,h){
 return B.reduce((s,x,i)=>s|((Number((pop(x)+h)%3!==0))<<i),0)
}
function check(L,n,k,expected){
 assert.equal(new Set(L).size,expected)
 assert.equal(L.length,expected)
 assert(L.every(w=>w.length===n&&/^[012]+$/.test(w)&&L.includes(rot(w,k,1))))
 for(let x of words(n,3))assert.equal(L.reduce((v,w)=>v^at(w,x),0),+(pop(x)%3!==0))
 return L
}

// Sparse profiles. Choose the matched pairs, then test consistency over F2.
function sparse(R6){
 let B=words(6,2)
 let ww=words(6,3)
 let W=ww.map(w=>B.reduce((t,b)=>2n*t+BigInt(at(w,b)),0n))
 let T=B.reduce((s,b)=>2n*s+BigInt((pop(b)+1)%3!==0),0n)
 let n=0,match=0,span=0,systems=0
 for(let h of words(6,2).map(w=>[...w].map(x=>1+ +x))) {
  let next=ww.map(w=>parseInt(h.map((x,i)=>(x+ +w[i])%3).join(""),3))
  let signs=[[1,1],[1,2],[2,1],[2,2]].filter(p=>(p[0]+p[1]+h.reduce((a,b)=>a+b))%3===0)
  for(let X of R6){
   let q=X.length-13,E=X.filter(i=>X.includes(next[i]))
   if(E.length<q)continue
   n++
   let Y=new Set(X),pairs=[]
   function test(){
    match++
    for(let [u,v] of signs){
     systems++
     function contrib(x,a,b){
      let z=0n
      for(let j=0;j<3;j++){
       if((a+j)%3!==0&&(v*(b+j))%3!==1)z^=W[x]
       x=next[x]
      }
      return z
     }
     let z=T
     for(let x of pairs)z^=contrib(x,1,1)
     let L=[]
     for(let x of Y){
      let t=contrib(x,1,2);z^=t
      let w=t^contrib(x,2,1)
      for(let g of L)if((w^g)<w)w^=g
      if(w)L.push(w)
     }
     for(let g of L)if((z^g)<z)z^=g
     if(!z)span++
    }
   }
   function rec(i){
    if(pairs.length===q)return test()
    for(let j=i;j<E.length;j++){
     let x=E[j],y=next[x]
     if(!Y.has(x)||!Y.has(y))continue
     Y.delete(x);Y.delete(y);pairs.push(x)
     rec(j+1)
     Y.add(x);Y.add(y);pairs.pop()
    }
   }
   rec(0)
  }
 }
 return {n,match,systems,span}
}

// Dense profiles. Each column uses masks for entries 1 and 2.
function dense(check){
 const P=Array.from({length:8192},(_,i)=>i.toString(2).split("1").length-1)
 const A=8191,encode=(x,y)=>x|(y<<13)
 function compatible(p,q){
  let x=p&A,y=p>>13,u=q&A,v=q>>13,x0=A^x^y,u0=A^u^v
  let s=P[(x&u)|(y&v)|(x0&u0)]
  if(s<4||s>5)return false
  let t=P[(x&u0)|(y&u)|(x0&v)]
  return t>=4&&s+t<=9
 }
 // Rows sorted first by the column relative to column zero.
 let first=encode(15<<5,15<<9),V=[]
 for(let x=0;x<=A;x++)if(P[x]===4)for(let y=A^x;y;y=(y-1)&(A^x))if(P[y]===4){
  let q=encode(x,y);if(compatible(q,first))V.push(q)
 }

 function desc(q){
  let x=q&A,y=q>>13,z=A^x^y
  return (x|y)&(z>>1)|y&(x>>1)
 }
 function ties(q){
  let x=q&A,y=q>>13
  return 4095&~((x^x>>1)|(y^y>>1))
 }
 let base3=Array.from({length:14},(_,i)=>3**i)
 function sorted(q,E){
  let x=q&A,y=q>>13,r=0
  for(let i=0;i<13;){
   let j=i;while(E>>j&1)j++
   let z=(2<<j)-(1<<i),a=P[x&z],b=P[y&z]
   r=r*base3[j-i+1]+(base3[a]-1)*base3[b]/2+base3[b]-1
   i=j+1
  }
  return r
 }
 let depth=[0,0,1,0,0,0,0],stack=[0,first]
 function rec(V,E){
  let k=stack.length
  let K=V.map(q=>sorted(q,E))
  for(let i=0;i<V.length;i++){
   let q=V[i]
   if(desc(q)&E)continue
   stack.push(q);depth[k+1]++
   if(k===5){if(check)check(stack)}
   else{
    let U=[]
    for(let j=0;j<V.length;j++)if(K[i]<=K[j]&&compatible(q,V[j]))U.push(V[j])
    rec(U,E&ties(q))
   }
   stack.pop()
  }
 }
 rec(V,ties(first))
 return {len:V.length,depth}
}
// Parallel F4 arithmetic on 13 entries represented with two bit planes.
function fourier(){
 const A=8191
 function mul(x,y){
  let r=x&A,s=x>>13,u=y&A,v=y>>13
  return ((r&u)^(s&v))|((((r^s)&(u^v))^(r&u))<<13)
 }
 function w(x){let r=x&A,s=x>>13;return s|((r^s)<<13)}
 function v(x){let r=x&A,s=x>>13;return (r^s)|(r<<13)}
 function norm(x,b){
  if(x&b)return x&(b<<13)?w(x):x
  return v(x)
 }
 let H=new Int32Array(13),R=new Int32Array(21)
 function rank(){
  H.fill(0);let d=0
  for(let x of R){
   while(x){
    let m=(x|(x>>13))&A,b=m&(-m),k=31-Math.clz32(b)
    x=norm(x,b)
    if(!H[k]){H[k]=x;d++;break}
    x^=H[k]
   }
  }
  if(d<13){
   for(let i=12;i>=0;i--)if(H[i]){
    let b=1<<i
    for(let j=0;j<i;j++)if(H[j]&&H[j]&((b<<13)|b)){
      let r=H[j]&b,s=H[j]&(b<<13)
      H[j]^=s?(r?v(H[i]):w(H[i])):H[i]
    }
   }
  }
  return d
 }
 let stats={},hits=[]
 function check(Q){
  for(let i=0;i<6;i++){
   let x=Q[i]&A,y=Q[i]>>13
   R[i]=(A^x)|((x|y)<<13)
  }
  let n=6
  for(let i=0;i<6;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)for(let l=0;l<k;l++)R[n++]=mul(mul(R[i],R[j]),mul(R[k],R[l]))
  let d=rank(),fail=H.some((x,i)=>x===(1<<i))
  let key=d+" "+fail;stats[key]=(stats[key]||0)+1
  if(!fail)hits.push([...Q])
 }
 return {check,stats,hits}
}
// Second matrix, this time with scalar F4 arithmetic.
function other(Q){
 let A=8191
 let row=Array.from({length:13},(_,i)=>Q.map(q=>(q>>i&1)+2*(q>>(13+i)&1)))
 let cols=Array.from({length:64},(_,i)=>i).filter(j=>j.toString(2).split("1").length%3===1)
 let prod=(x,y)=>x&&y?1+(x+y-2)%3:0,inv=x=>x===1?1:5-x
 let B=cols.map(h=>row.map(r=>1+r.reduce((s,x,k)=>s+(h>>k&1)*x,0)%3))
 function solve(j){
  let E=B.map((v,k)=>[...v,+(k===j)]),p=0
  for(let t=0;t<13;t++){
   let u=E.findIndex((r,i)=>i>=p&&r[t])
   if(u===-1)continue
   let x=inv(E[u][t]);[E[u],E[p]]=[E[p],E[u]]
   E[p]=E[p].map(y=>prod(x,y))
   for(let i=0;i<E.length;i++)if(i!==p&&E[i][t]){
    let z=E[i][t];E[i]=E[i].map((x,h)=>x^prod(z,E[p][h]))
   }
   p++
  }
  if(E.slice(p).some(v=>v[13]))return false
  if(E.slice(0,p).some(v=>!v[13]&&v.filter(x=>x).length===1))return false
  return true
 }
 return cols.map((u,j)=>solve(j)?u:-1).filter(x=>x>=0)
}
const fs=require("node:fs"),path=require("node:path")
const {R6}=JSON.parse(fs.readFileSync(process.argv[2]||path.join(__dirname,"catalog_rank_data.json"),"utf8").replace(/^\uFEFF/,""))
assert.equal(R6.length,805)
for(let [i,X] of R6.entries())check(X.map(j=>j.toString(3).padStart(6,"0")),6,1,i?16:15)
const small=sparse(R6)
assert.equal(small.span,0)
const {check:visit,stats,hits}=fourier(),counts=dense(visit)
assert.deepEqual(counts.depth,[0,0,1,15,631,36964,407953])
assert.equal(hits.length,131)
for(let Q of hits)assert.equal(other(Q).length,0)
console.log(JSON.stringify({status:"ok",small,counts,stats,final_tests:hits.length*22,solutions:0},null,2))

