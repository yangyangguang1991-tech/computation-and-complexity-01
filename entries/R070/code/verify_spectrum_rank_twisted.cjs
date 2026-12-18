"use strict";
/* Three-cycles with all permutation-fixed coordinates shifted.
   Run with Node.js. All arithmetic on masks is exact. Requires the complete 6-mode seeds from catalog_rank_data.json.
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

function perms(X){return X.length?X.flatMap(t=>perms(X.filter(a=>a!==t)).map(L=>[t,...L])):[[]]}
function sparse(R6,m){
 let B=words(6,2)
 let ww=words(6,3)
 let W=ww.map(w=>B.reduce((t,b)=>2n*t+BigInt(at(w,b)),0n))
 let T=B.reduce((s,b)=>2n*s+BigInt((pop(b)+1)%3!==0),0n)
 let n=0,match=0,span=0
 for(let p of perms([0,1,2,3,4,5])){
  if(!p.every((j,i)=>p[p[j]]===i)||p.filter((j,i)=>j!==i).length!==m)continue
  for(let t of ww){
   let h=[...t].map(Number)
   if(!p.every((j,i)=>j===i?h[i]:(h[i]+h[j]+h[p[j]])%3===0))continue
  let next=ww.map(w=>parseInt(h.map((x,i)=>(x+ +w[p[i]])%3).join(""),3))
  let signs=[[1,1],[1,2],[2,1],[2,2]].filter(p=>(p[0]+p[1]+h.reduce((a,b)=>a+b))%3===0)
  for(let X of R6){
   let q=X.length-13,E=X.filter(i=>i!==next[i]&&X.includes(next[i]))
   if(E.length<q)continue
   n++
   let Y=new Set(X),pairs=[]
   function test(){
    match++
    for(let [u,v] of signs){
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
 }
 return {n,match,span}
}

function thirds(){
 let W=words(3,3),B=words(3,2),P=mask(words(1,3).map(x=>x.repeat(3)),B)
 function rotate(w){return w.slice(1)+w[0]}
 let F=W.map(w=>{
   let u=rotate(w),v=rotate(u),m=mask([w,u,v],B)
   let e=mask([w,u],B),f=mask([u,v],B)
   return {w,m,e,f}
 })
 return {F,P}
}
function sums(){
 let {F,P}=thirds()

 let B=words(3,2),U=F.map(x=>mask([x.w],B))
 let D=new Uint8Array(256).fill(255);D[0]=0
 for(let u of U)for(let i=0;i<256;i++)D[i^u]=Math.min(D[i^u],D[i]+1)
 let idx=new Map()
 for(let a of [0,1,2,3])for(let b of [0,1,2,3]){
  function p(x,y){return x===0?0:x===1?y.e|(y.f<<8):x===2?y.f|((y.e^y.f)<<8):(y.e^y.f)|(y.e<<8)}
  idx.set(p(a,F[1])^p(b,F[4]),a|(b<<2))
 }
 let E=Array.from({length:4},()=>Array.from({length:16},()=>[]))
 for(let z=0;z<256;z++){
  let m=0,e=0,t=z
  for(let j=0;j<8;j++)if(z>>j&1){
   let w=[...B[j]].map(a=>1-a).join(""),v=F.find(x=>x.w===w)
   m^=v.m;e^=v.e^(v.f<<8)
  }
  E[D[z]][idx.get(e)].push(m)
 }
 assert.equal(idx.size,16)
 assert.equal(Math.max(...D),3)
 const quotient=m=>((m>>3)^(m>>1))&1
 assert(E[1].every(row=>row.length&&row.every(m=>quotient(m)===quotient(row[0]))))
 assert.equal(quotient(151),1);assert.equal(quotient(126),0)
 return E
}
function dense(check){
 const P=Array.from({length:8192},(_,i)=>i.toString(2).split("1").length-1)
 const A=8191,encode=(x,y)=>x|(y<<13)
 const col=x=>Array.from({length:13},(_,i)=>(x>>i&1)+2*(x>>(13+i)&1))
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
 let depth=[0,0,1,0,0,0],stack=[0,first]
 function rec(V,E){
  let k=stack.length
  let K=V.map(q=>sorted(q,E))
  for(let i=0;i<V.length;i++){
   let q=V[i]
   if(desc(q)&E)continue
   stack.push(q);depth[k+1]++
   if(k===4){if(check)check(stack)}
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
function eig(){
 let E=sums(),prod=(x,y)=>x&&y?1+(x+y-2)%3:0
 let hits=[],patterns=0,passes=0,nodes=0,rhsCount=0
 function check(Q){
  let X=Array.from({length:13},(_,i)=>Q.map(q=>(q>>i&1)+2*(q>>(13+i)&1)))
  let groups=[]
  for(let q of X){
   if(groups.length&&q.join("")===groups.at(-1).q.join(""))groups.at(-1).m++
   else groups.push({q,m:1})
  }
  groups.sort((a,b)=>b.m-a.m)
  if(groups[0].m>=4)return
  let n=groups.length
  let A=groups.map(({q})=>q.reduce((s,x,j)=>s+((1+(x+q.reduce((a,b)=>a+b))%3)<<(2*j)),0))
  let piv=[],src=[],basis=[],deps=[],free=[]
  for(let i=0;i<n;i++){
   let z=A[i],k=1<<i
   for(let j=0;j<piv.length;j++)if((z^piv[j])<z){z^=piv[j];k^=src[j]}
   if(z){piv.push(z);src.push(k);basis.push(i)}
   else{deps.push(k^(1<<i));free.push(i)}
  }
  let rhs=[]
  for(let b=1;b<=3;b++){
   let z=b,h=0
   for(let j=0;j<piv.length;j++)if((z^piv[j])<z){z^=piv[j];h^=src[j]}
   if(!z)rhs.push(h)
  }
  if(rhs.length!==3)return
  rhsCount+=rhs.length
  let B=Array.from({length:32},(_,i)=>i).filter(j=>j.toString(2).split("1").length%3===1)
  let R=B.map(h=>groups.map(({q})=>1+q.reduce((s,x,k)=>s+x*(1+(h>>k&1)),0)%3))
  let i=0,pc=[],fc=[]
  for(let c=0;c<n;c++){
   let u=R.findIndex((v,j)=>j>=i&&v[c])
   if(u<0){fc.push(c);continue}
   let z=R[u][c]===1?1:5-R[u][c];[R[i],R[u]]=[R[u],R[i]]
   R[i]=R[i].map(x=>prod(x,z))
   for(let j=0;j<R.length;j++)if(j!==i&&R[j][c]){
    let t=R[j][c];R[j]=R[j].map((x,k)=>x^prod(t,R[i][k]))
   }
   pc.push(c);i++
  }
  let sols=Array.from({length:4**fc.length},(_,t)=>{
   let V=new Uint8Array(n)
   for(let j=0;j<fc.length;j++)V[fc[j]]=t>>(2*j)&3
   for(let j=0;j<pc.length;j++)for(let k of fc)V[pc[j]]^=prod(V[k],R[j][k])
   return V
  })
  let options=Array(n),C=new Uint8Array(n)
  for(let U of sols)for(let V of sols){
   patterns++
   let r=0
   for(let j=0;j<n;j++){
    let v=U[j]+4*V[j]
    let D=E[groups[j].m][v];options[j]=D
    if(groups[j].m===1&&(((D[0]>>3)^(D[0]>>1))&1))r^=A[j]
   }
   // Apply the bit functional l = bit 1 XOR bit 3 to the invariant equation.
   let good=false
   for(let b=1;b<=3;b++){
    let w=r^b
    for(let j=0;j<piv.length&&groups[basis[j]].m>1;j++)if((w^piv[j])<w)w^=piv[j]
    if(!w)good=true
   }
   if(!good&&!process.argv.includes('--no-screen'))continue
   passes++
   function test(d){
    if(d===free.length){
     nodes++
     for(let k=0;k<3;k++){
      let h=rhs[k],g=rhs[(k+1)%3]
      let ok=true
      for(let j of basis)if(!options[j].includes(C[j]^((h>>j&1)?151:0)^((g>>j&1)?126:0))){ok=false;break}
      if(ok&&hits.length<10)hits.push({groups,h,U:[...U],V:[...V],C:[...C]})
     }
     return
    }
    for(let y of options[free[d]]){
     for(let j of basis)if(deps[d]>>j&1)C[j]^=y
     C[free[d]]=y;test(d+1)
     for(let j of basis)if(deps[d]>>j&1)C[j]^=y
    }
   }
   test(0)
  }
 }
 let counts=dense(check)
 return {patterns,passes,nodes,rhsCount,hits,counts}
}
const fs=require("node:fs"),path=require("node:path")
const {R6}=JSON.parse(fs.readFileSync(process.argv.slice(2).find(x=>x!=='--no-screen')||path.join(__dirname,"catalog_rank_data.json"),"utf8").replace(/^\uFEFF/,""))
assert.equal(R6.length,805)
for(let [i,X] of R6.entries())check(X.map(j=>j.toString(3).padStart(6,"0")),6,1,i?16:15)
const sparse_one=sparse(R6,3),sparse_two=sparse(R6,6),one_dense=eig()
assert.equal(sparse_one.span+sparse_two.span,0)
assert.equal(one_dense.hits.length,0)
console.log(JSON.stringify({status:"ok",sparse_one,sparse_two,one_dense},null,2))

