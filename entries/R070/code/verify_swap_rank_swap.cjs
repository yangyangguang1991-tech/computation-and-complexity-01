"use strict";
/* Finite proof for supports invariant under a transposition of coordinates.
   Run with Node.js. All arithmetic on masks is exact. Requires the marked T7 support classifications of restricted and 56.
   A support means a set of words, invariant as a set. */
const assert=require("node:assert/strict")
const report={status:"ok"}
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


function d6(X){
 let seen=new Set(),stack=[X],C=new Map(),hist={};
 while(stack.length){
   let Y=stack.pop().sort(),k=Y.join("");if(seen.has(k))continue;seen.add(k)
   for(let i=0;i<5;i++)stack.push(Y.map(w=>w.slice(0,i)+w[i+1]+w[i]+w.slice(i+2)))
   stack.push(Y.map(w=>((+w[0]+1)%3).toString()+((+w[1]+2)%3)+w.slice(2)))
   stack.push(Y.map(w=>[...w].map(a=>(3-a)%3).join("")))
 }
 assert.equal(seen.size,14580)
 let G=[null,new Map(),new Map()]
 for(let s of seen){
   let W=s.match(/.{6}/g)
   for(let h of [1,2]){
    let V=W.map(w=>String((+w[0]+3-h)%3)+w.slice(1))
    let Z=V.filter(x=>X.includes(x))
    if(Z.length>=3)G[h].set(Z.sort().join(""),V)
   }
 }
 let max=0,witness
 for(let [s,Y] of G[1])for(let [t,Z] of G[2]){
   let H=s.match(/.{6}/g).filter(w=>t.match(/.{6}/g).includes(w))
   if(H.length<=max)continue
   max=H.length
   witness=H.flatMap(w=>["01"+w,"10"+w])
   for(let [i,U] of [X,Z,Y].entries())witness.push(...U.filter(w=>!H.includes(w)).map(w=>String(i).repeat(2)+w))
 }
 assert.equal(max,3)
 return {phase0:seen.size,overlaps:[G[1].size,G[2].size],max,witness:check(witness,8,2,42)}
}
function residual(R7){
 let W=words(4,3),B=words(4,2),M=W.map(w=>mask([w],B)),T=[0,1,2].map(h=>target(B,h))
 let r=new Uint8Array(65536).fill(255);r[0]=0
 for(let t of M)for(let i=0;i<65536;i++)r[i^t]=Math.min(r[i^t],r[i]+1)
 function rank5(x,y){
   let v=100
   for(let i=0;i<65536;i++)v=Math.min(v,r[i]+r[i^x]+r[i^y])
   return v
 }
 function tensor(G,h,d,j){
  let a=T[(h+j)%3],b=T[(h+j+1)%3]
  for(let w of G)if(w[d]!=j){
    let u=w.slice(0,d)+w.slice(d+1),m=M[parseInt(u.slice(1),3)]
    if(u[0]!=0)a^=m
    if(u[0]!=1)b^=m
  }
  return rank5(a,b)
 }
 let out=[]
 for(let Y of R7)for(let i=0;i<7;i++)for(let x of [0,1,2]){
  let G=Y.filter(w=>w[i]==x).map(w=>w.slice(0,i)+w.slice(i+1))
  if(Y.length===25&&(G.length<5||G.length>7||[0,1,2].some(a=>a!==x&&Y.filter(w=>w[i]!=a).length>16)))continue
  let h=x,R=41-Y.length-G.length
  // G has label x. The two known T6 contractions at y!=x have phases y.
  let Z=[0,1,2,3,4,5].map(d=>[0,1,2].map(j=>tensor(G,h,d,j)))
  let L=Math.max(...Z.map(t=>Math.ceil((t[0]+t[1]+t[2])/2)))
  out.push({G,h,R,Z,L})
 }
 return out
}
function find11(G,h){
 let B=words(2,2),W=words(2,3)
 let C=new Uint8Array(16).fill(255);C[0]=0
 let M=W.map(w=>mask([w],B))
 let paths=Array.from({length:16},()=>[]);paths[0].push([])
 for(let j=0;j<9;j++){
  let t=M[j]
  for(let i=0;i<16;i++)if(C[i]+1<=C[i^t]){
    if(C[i]+1<C[i^t]){C[i^t]=C[i]+1;paths[i^t]=[]}
    for(let p of paths[i])paths[i^t].push(p.concat(W[j]))
  }
 }
 let D=[C]
 function join(x,y,i){return [y^i,x^i,i]}
 for(let d=3;d<=4;d++){
  let n=C.length,L=new Uint8Array(n*n).fill(255)
  for(let x=0;x<n;x++)for(let y=0;y<n;y++)for(let i=0;i<n;i++)L[x*n+y]=Math.min(L[x*n+y],C[i]+C[x^i]+C[y^i])
  D.push(L);C=L
 }
 let memo=new Map()
 function get(d,x,y){
  if(d===2)return paths[x]
  let k=[d,x,y].join("-")
  if(memo.has(k))return memo.get(k)
  let P=D[d-3],n=P.length
  if(d<5){y=Math.floor(x/n);x=x%n}
  let cost=255,I=[],Y=[]
  for(let i=0;i<n;i++){
    let a=P[i]+P[x^i]+P[y^i]
    if(a<cost){cost=a;I=[]}
    if(a===cost)I.push(i)
  }
  for(let i of I){
    let [A,B,C]=join(x,y,i).map(z=>get(d-1,z))
    for(let a of A)for(let b of B)for(let c of C)Y.push(a.map(w=>"0"+w).concat(b.map(w=>"1"+w),c.map(w=>"2"+w)))
  }
  memo.set(k,Y);return Y
 }
 function get5(j){
  let B=words(4,2),A=G.filter(w=>w[0]!=j).map(w=>w.slice(1)),K=[]
  for(let u of [0,1])K.push(mask(A.filter(w=>w[0]!=u).map(w=>w.slice(1)),B)^target(B,(h+j+u)%3))
  return get(5,K[0],K[1])
 }
 let P=[0,1,2].map(get5),sol
 assert(P.every(t=>t.length&&t.every(v=>v.length===7)))
 for(let i=0;i<3;i++)for(let j=0;j<i;j++){
   let k=3-i-j
   outer:for(let X of P[i])for(let Y of P[j]){
     if(X.filter(w=>Y.includes(w)).length!==3)continue
     sol=X.map(w=>(Y.includes(w)?k:j)+w).concat(Y.filter(w=>!X.includes(w)).map(w=>i+w));break outer
   }
 }
 return {counts:P.map(t=>t.length),sol}
}

const fs=require("node:fs"),path=require("node:path")
function read(name){return JSON.parse(fs.readFileSync(path.join(process.argv[2]||__dirname,name),"utf8").replace(/^\uFEFF/,""))}
const {R6,R7}=read("catalog_rank_data.json")
const {size25_reps}=read("catalog_rank.json")
function conv(X,d){return X.map(x=>x.toString(3).padStart(d,"0"))}
assert.equal(R7.length,5);assert.equal(size25_reps.length,151)
report.low=d6(check(conv(R6[0],6),6,1,15))
for(let [size,V] of [[24,R7],[25,size25_reps]]){
 let Y=V.map(v=>check(conv(v,7),7,1,size))
 let P=residual(Y),H={},late=[]
 for(let {G,h,R,Z,L} of P){
  let key=R+"_"+L;H[key]=(H[key]||0)+1
  if(L>R)continue
  assert.equal(R,11)
  let d=Z.findIndex(a=>a.every(t=>t===7))
  assert(d>=0)
  let {counts,sol}=find11(G.map(w=>w[d]+w.slice(0,d)+w.slice(d+1)),h)
  assert(!sol)
  late.push({G,h,Z,d,counts})
 }
 assert.equal(late.length,2)
 report["size"+size]={marks:P.length,H,late}
}
report.rank=42
console.log(JSON.stringify(report,null,2))
