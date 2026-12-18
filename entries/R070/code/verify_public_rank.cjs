"use strict";
/* Finite proof for supports invariant under a cycle on five or seven coordinates.
   Run with Node.js. All arithmetic on masks is exact. No files or dependencies.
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
// A cycle of odd prime length has only singleton and full orbits.
function setup(k){
 const B=orbits(k,2).sort((a,b)=>a.length-b.length).map(U=>U[0])
 const G=orbits(k,3).filter(U=>U.length===k)
 const F=["0","1","2"].map(x=>x.repeat(k))
 return {B,G,F,Y:G.map(U=>mask(U,B)),Z:F.map(w=>mask([w],B)),T:[0,1,2].map(h=>target(B,h))}
}
function seven(){
 const {G,F,Y,Z,T,B}=setup(7)
 assert.equal(B.length,20);assert.equal(Y.length,312)
 // Each key records one pair with the prescribed XOR. Existence suffices.
 const P=new Map()
 for(let i=0;i<Y.length;i++)for(let j=0;j<i;j++)P.set(Y[i]^Y[j],[i,j])
 for(let h=0;h<8;h++){
  const z=Z.reduce((x,y,j)=>x^((h>>j&1)?y:0),0)
  for(const t of T){
   let b=z^t
   assert(b!==0&&!Y.includes(b)&&!P.has(b)&&!Y.some(a=>P.has(a^b)))
  }
 }
 let words7
 for(const [s,L] of P){
  if(P.has(s^T[0])){words7=L.concat(P.get(s^T[0])).flatMap(i=>G[i]);break}
 }
 // If the 8-mode length is <=42 all three contractions are >=28.
 // Hence each trailing letter has 14 rows, two whole 7-orbits and no fixed rows.
 let words8
 for(const [s,L] of P)assert(!P.has(s^T[0])||!P.has(s^T[1]))
 // Achieve length 43 with a single fixed prefix and three groups of two orbits.
 outer:for(let b=0;b<3;b++)for(let a=0;a<3;a++){
  let p=T[0]^(a!==0?Z[b]:0),q=T[1]^(a!==1?Z[b]:0)
  for(const [s,L] of P)if(P.has(s^p)&&P.has(s^q)){
   words8=[F[b]+a]
   for(const [j,I] of [P.get(s^q),P.get(s^p),L].entries())
    words8.push(...I.flatMap(i=>G[i].map(w=>w+j)))
   break outer
  }
 }
 report.cycle7={pair_keys:P.size,ranks:[28,43],witnesses:[
  check(words7,7,7,28),check(words8,8,7,43)]}
}
function fiveData(){
 const {G,F,Y,Z,T,B}=setup(5)
 assert.equal(B.length,8);assert.equal(Y.length,48)
 // Map the 3 fixed-prefix columns to the 3 low coordinate vectors.
 const conv=new Map([[0,0]])
 for(const k of [...Z,1,2,4,8,16,32,64,128])if(!conv.has(k)){
   let t=conv.size
   for(let [a,b] of [...conv])conv.set(a^k,b+t)
 }
 assert.equal(conv.size,256);assert.deepEqual(Z.map(a=>conv.get(a)),[1,2,4])
 const table=Y.map((y,i)=>[conv.get(y),G[i][0]])
 const twords=words(3,3),tail=words(3,2)
 const terms=twords.map(w=>mask([w],tail))
 const rows=Array.from({length:8},(_,i)=>tail.reduce((s,w,j)=>s|((conv.get(T[pop(w)%3])>>i&1)<<j),0))
 // The first three entries are along the fixed-prefix span. Others are the quotient.
 assert.deepEqual(rows,[126,233,151,0,126,126,233,233])
 assert(table.every(([c])=>![0,6,24,30].includes(c>>3)))
 return {G,F,Y,Z,T,table,twords,terms,rows}
}
function lowerOrders(D){
 const {Y,Z,T,G,F}=D
 const cost=new Uint8Array(256).fill(100),paths=Array(256)
 cost[0]=0;paths[0]=[]
 for(let [a,L] of [...Y.map((y,i)=>[y,G[i]]),...Z.map((z,i)=>[z,[F[i]]])])
  for(let i=0;i<256;i++)if(cost[i^a]>cost[i]+L.length){
    cost[i^a]=cost[i]+L.length;paths[i^a]=paths[i].concat(L)
  }
 assert(Math.max(...cost)<100)
 // Appending words ending in 2 contributes simultaneously to both slices.
 const cost6=new Uint8Array(65536).fill(255),pick=new Uint8Array(65536)
 for(let i=0;i<256;i++)for(let j=0;j<256;j++){
  let k=i+(j<<8)
  for(let v=0;v<256;v++){
    let c=cost[v]+cost[i^v]+cost[j^v]
    if(c<cost6[k]){cost6[k]=c;pick[k]=v}
  }
 }
 function join(p,q,r){return [q^r,p^r,r]}
 function w6(k){return join(k&255,k>>8,pick[k]).flatMap((z,j)=>paths[z].map(w=>w+j))}
 let x=T[0]+(T[1]<<8),y=T[1]+(T[2]<<8),c7=256,w7
 for(let i=0;i<65536;i++){
   let c=cost6[i]+cost6[i^x]+cost6[i^y]
   if(c<c7){
     c7=c;w7=join(x,y,i).flatMap((z,j)=>w6(z).map(w=>w+j))
   }
 }
 assert.deepEqual([cost[T[0]],cost6[x],c7],[11,17,28])
 report.cycle5={ranks:[11,17,28],witnesses:[check(paths[T[0]],5,5,11),check(w6(x),6,5,17),check(w7,7,5,28)]}
}
seven()
const D=fiveData()
lowerOrders(D)
const {terms,twords,table,rows}=D
const vals=Array.from({length:32},()=>[]),ix=new Map()
for(let [k,w] of table)if(!ix.has(k)){ix.set(k,w);vals[k>>3].push(k)}
const OK=vals.map(s=>s.length>0),good=vals.map((s,i)=>i).filter(i=>OK[i])
const dist=Array(256).fill(99),paths=Array(256);dist[0]=0;paths[0]=[]
for(let depth=0;depth<5;depth++)for(let i=0;i<256;i++)if(dist[i]==depth)for(let j=0;j<27;j++){
 let z=i^terms[j]
 if(dist[z]>depth+1){dist[z]=depth+1;paths[z]=[...paths[i],j]}
}
assert.equal(Math.max(...dist),3)
// Fewer than seven rotation orbits would give length <=6*5+3*3=39
// by replacing fixed rows with their minimum representatives, impossible
// because each contraction on the last coordinate has at least 28 words.
report.cycle5.search={}
function search(r){
 let G=new Uint16Array(9),K=new Uint16Array(9),Q=new Uint16Array(9),S=new Uint16Array(9),D2=new Uint16Array(9),sol=new Uint16Array(9),T=new Uint16Array(9)
 let peaks=Array.from({length:10},()=>[0,0,0]),cnt=0,best=99
 let mask=(1<<r)-1
 function base(){
   cnt++
   // Each dependency in Q contains its own nonbasis index and no other
   // nonbasis index, so the free coefficient must itself be in 'good'.
   let gr=0,used=0
   G.fill(0)
   for(let j=0;j<r;j++){
     let m=terms[T[j]],z=1<<j
     while(m){
       let b=31-Math.clz32(m)
       if(!G[b]){G[b]=m;K[b]=z;break}
       m^=G[b];z^=K[b]
     }
     if(!m){Q[gr++]=z;used|=z}
   }
   // An index absent from all dependencies would have forced quotient
   // coefficient in {0,6,24,30}, disjoint from all admissible columns.
   if(used!=mask)return
   let x=126,y=233,px=0,py=0
   while(x){let b=31-Math.clz32(x);if(!G[b])return;x^=G[b];px^=K[b]}
   while(y){let b=31-Math.clz32(y);if(!G[b])return;y^=G[b];py^=K[b]}
   assert(gr<=3)
   // target quotient rows [0,126,126,233,233]
   for(let i=0;i<r;i++)S[i]=((px>>i&1)*6)^((py>>i&1)*24)
   let P=peaks[gr];P[0]++
   // Order variables by earliest last occurrence in a dependency.
   for(let i=0;i<gr;i++)D2[i]=0
   for(let a=0;a<r;a++){
     let k=gr-1;while(!(Q[k]>>a&1))k--
     D2[k]|=1<<a
   }
   function choose(k){
     if(k==gr){
       P[1]++
       lift(0,126,233,151)
       return
     }
     let z=Q[k],check=D2[k]
     for(let c of good){
       let valid=true
       for(let t=check;t;t&=t-1)if(!OK[S[31-Math.clz32(t&-t)]^c]){valid=false;break}
       if(!valid)continue
       for(let t=z;t;t&=t-1)S[31-Math.clz32(t&-t)]^=c
       choose(k+1)
       for(let t=z;t;t&=t-1)S[31-Math.clz32(t&-t)]^=c
     }
   }
   function lift(k,x,y,z){
     if(k==r){
       P[2]++;let total=r*5+dist[x]+dist[y]+dist[z]
       if(total<best){
         best=total
         assert(total>=46)
         if(total<=46){
           let A=[]
           for(let i=0;i<r;i++){
             let w=ix.get(sol[i]);for(let j=0;j<5;j++)A.push(w.slice(j)+w.slice(0,j)+twords[T[i]])
           }
           for(let [f,e] of [x,y,z].entries())for(let j of paths[e])A.push(String(f).repeat(5)+twords[j])
           report.cycle5.witnesses[3]=check(A,8,5,46)
         }
       }
       return
     }
     let t=terms[T[k]]
     for(let v of vals[S[k]]){
       if(k&&T[k]==T[k-1]&&sol[k-1]>=v)continue
       sol[k]=v
       lift(k+1,(v&1)?x^t:x,(v&2)?y^t:y,(v&4)?z^t:z)
     }
   }
   choose(0)
 }
 function go(k,a){
   if(k==r){base();return}
   for(let i=a;i<27;i++){T[k]=i;go(k+1,i)}
 }
 go(0,0)
 assert.equal(best,({7:99,8:46,9:50})[r])
 report.cycle5.search[r]={multisets:cnt,counts_by_nullity:peaks.slice(0,4),minimum:best===99?null:best}
}
for(let r of [7,8,9])search(r)
assert.equal(report.cycle5.witnesses[3].length,46)
report.cycle5.ranks.push(46)
console.log(JSON.stringify(report,null,2))
