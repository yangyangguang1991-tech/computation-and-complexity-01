"use strict";
/* Order-three affine actions with shifted and unshifted fixed coordinates.
   Run with Node.js. The five input seeds must be checked against restricted_rank.json.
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
function perms(X){return X.length?X.flatMap(t=>perms(X.filter(a=>a!==t)).map(L=>[t,...L])):[[]]}
function translate(w,t){return [...w].map((a,i)=>(+a+ +t[i])%3).join("")}
function affine(Y){
 let n=7,L=Array.from({length:n},(_,i)=>i),out={}
 let aut=[]
 for(let p of perms(L)){
   if(!L.every(i=>p[p[p[i]]]===i))continue
   let P=Y.map(w=>p.map(j=>w[j]).join(""))
   for(let w of Y){
    let t=[...w].map((a,i)=>(+a-P[0][i]+3)%3).join("")
    if([...t].reduce((s,x)=>s+(+x),0)%3||!L.every(i=>(+t[i]+ +t[p[i]] + +t[p[p[i]]])%3===0))continue
    let J=P.map(v=>Y.indexOf(translate(v,t)));if(J.includes(-1)||J.some((j,i)=>j===i))continue
    let k=[L.filter(i=>p[i]===i).length,L.filter(i=>p[i]===i&&t[i]==="0").length].join(",")
    if(!L.some(i=>p[i]===i&&t[i]!=="0"))continue
    out[k]=(out[k]||0)+1
    aut.push({p,t,J})
   }
 }
 return {out,aut}
}
function solve(Y,aut){
 let {p,t}=aut,step=w=>translate(p.map(j=>w[j]).join(""),t)
 let B=words(7,2)
 function code(V){
  let v=0n
  for(let x of B)v=2n*v+BigInt(V.reduce((s,w)=>s^at(w,x),0))
  return v
 }
 let f=B.reduce((s,x)=>2n*s+BigInt((pop(x)+1)%3!==0),0n)
 let O=words(7,3).map(w=>[w,step(w),step(step(w))]).filter(L=>L[0]<L[1]&&L[0]<L[2])
 assert.equal(O.length,729)
 let A=O.filter(L=>Y.includes(L[0])),V=O.filter(L=>!Y.includes(L[0]))
 let piv=[],src=[],M=A.map(code).concat(V.map(code),[f])
 for(let i=0;i<M.length;i++){
  let z=M[i],h=0n
  for(let j=0;j<piv.length;j++)if((z^piv[j])<z){z^=piv[j];h^=src[j]}
  if(z){let e=1n<<BigInt(piv.length);piv.push(z);src.push(e);h^=e}
  M[i]=h
  if(i===7)assert.equal(piv.length,8)
 }
 assert(piv.length<=70)
 let F=M.pop(),X=M.slice(8),N=X.length
 let Z=Int32Array.from(X.map(h=>Number((h>>8n)&0xffffffffn))),s=Number((F>>8n)&0xffffffffn)|0
 let H=Int32Array.from(X.map(h=>Number(h>>40n))),k=Number(F>>40n)|0
 const L=1<<21,head=new Uint32Array(L),links=new Uint32Array(N*N)
 let bucket=x=>Math.imul(x,0x9e3779b1)>>>11
 for(let a=0;a<N;a++)for(let b=0;b<a;b++){
  let j=bucket(Z[a]^Z[b]),i=N*a+b;links[i]=head[j];head[j]=i
 }
 assert.equal(s===0&&k===0,false)
 function noPair(z,h){
   for(let i=head[bucket(z)];i;i=links[i]){
     let u=(i/N)|0,v=i%N
     assert((Z[u]^Z[v])!==z||(H[u]^H[v])!==h)
   }
 }
 noPair(s,k)
 for(let a=0;a<N;a++){
  assert(Z[a]!==s||H[a]!==k)
  noPair(Z[a]^s,H[a]^k)
  for(let b=0;b<a;b++)noPair(Z[a]^Z[b]^s,H[a]^H[b]^k)
 }
 let hit={},solution
 for(let a=2;a<N-2;a++)for(let b=1;b<a;b++)for(let c=0;c<b;c++){
  let z=Z[a]^Z[b]^Z[c]^s
  for(let i=head[bucket(z)];i;i=links[i]){
    let u=(i/N)|0,v=i%N
    if(v<=a||(Z[u]^Z[v])!==z||(H[u]^H[v]^H[a]^H[b]^H[c])!==k)continue
    let h=Number(F^X[u]^X[v]^X[a]^X[b]^X[c])
    assert(h<256)
    let weight=h.toString(2).split("1").length-1
    hit[weight]=(hit[weight]||0)+1
    let Y8=A.flatMap((D,i)=>D.map(w=>((h>>i&1)?2:1)+w)).concat([u,v,a,b,c].flatMap(i=>V[i].map(w=>0+w)))
    if(!solution)solution=check(Y8,8,1,39)
  }
 }
 assert(!solution)
 return {dim:piv.length,hit}
}
const reps=[["0000001","0001120","0002212","0120111","0121002","0211221","0212100","0220020","1020102","1021011","1110020","1111112","1112201","1201200","1202121","1222212","2010210","2012022","2022201","2100222","2102010","2121120","2201112","2210001"],["0000001","0012120","0021210","0102201","0120021","0200112","0211002","0222221","1012212","1021122","1100220","1111112","1122000","1201011","1210101","1222222","2000000","2011221","2022111","2102022","2111110","2120202","2201100","2210010"],["0000001","0002202","0020022","0100110","0111000","0111112","0212121","0221211","0222220","1001010","1010100","1112211","1121121","1200222","1222002","2011112","2011221","2022111","2102022","2120202","2122220","2200001","2201100","2210010"],["0000001","0000210","0022011","0101022","0110121","0111112","0212202","0221100","0222220","1001121","1010022","1111200","1122102","1202010","1220211","2000112","2011011","2022200","2100011","2112120","2121222","2202201","2211122","2220000"],["0000001","0000020","0112221","0121200","0122112","0211212","0212100","0221121","1002210","1020222","1022001","1111112","1111120","1200201","1202022","1220010","2001102","2010111","2011020","2100120","2101011","2110002","2222200","2222222"]]
const records=[]
for(let Y of reps){
 check(Y,7,1,24)
 let {aut,out}=affine(Y)
 let systems=[]
 for(let {p,t,J} of aut){
  if(J[0]>J.indexOf(0))continue // g and g^2 have the same orbits.
  systems.push({p,t,...solve(Y,{p,t})})
 }
 assert.equal(2*systems.length,aut.length)
 records.push({types:out,systems})
}
console.log(JSON.stringify({status:"ok",reps,records},null,2))
