"use strict";
/* Finite proof for supports invariant under a cycle on three coordinates.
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

function enumerate(){
 // A support is encoded as the increasing string of base-3 word indices.
 const key=A=>String.fromCharCode(...A.sort((a,b)=>a-b))
 const ids=s=>Array.from(s,c=>c.charCodeAt(0))
 const digits=(s,d)=>ids(s).map(x=>x.toString(3).padStart(d,"0"))
 const at=(i,h)=>Math.floor(i/h)%3
 const inc=(x,h,t)=>x+h*((at(x,h)+t)%3-at(x,h))
 const swap=(x,h)=>x+(3*h-h)*(at(x,h)-at(x,h*3))
 const reflect=(x,d)=>{for(let j=0;j<d;j++)x=inc(x,3**j,at(x,3**j));return x}
 const record={}
 function orbit(seeds,d,k){
  let S=new Set(),R=[],gens=[x=>inc(inc(x,1,1),3,2)]
  for(let j=1;j<3**(d-1);j*=3)gens.push(x=>swap(x,j))
  let maps=gens.map(g=>Array.from({length:3**d},(_,i)=>g(i)))
  for(let s of seeds){
   if(S.has(s))continue
   R.push(s);S.add(s);let Q=[s]
   while(Q.length){
    let A=ids(Q.pop())
    for(let g of maps){
     let t=key(A.map(x=>g[x]))
     if(!S.has(t)){S.add(t);Q.push(t)}
    }
   }
  }
  record[d+"_"+k]=[R.length,S.size]
  const B=Array.from(S,s=>key(ids(s).map(x=>inc(x,3**(d-1),2))))
  return {S,R,B}
 }
 let B=words(3,2),W=words(3,3),M=W.map(w=>mask([w],B)),T=target(B,0),C=Array.from({length:7},()=>[])
 function rec(i,n,k,X=[]){
  if(!n){if(!k)C[X.length].push(key(X));return}
  for(let j=i;j+n<=W.length;j++)rec(j+1,n-1,k^M[j],X.concat(j))
 }
 for(let n=0;n<=6;n++)rec(0,n,T)
 assert(C.slice(0,3).every(a=>!a.length))
 let D={}
 for(let n=3;n<=6;n++)D[n]=orbit(C[n],3,n)
 function step(d,n,lower,prev,smaller){
  const U=new Set(),m=3**(d-1),Z=new Uint8Array(m)
  for(let s of smaller?.R||[]){
   let A=ids(s)
   for(let x of A)for(let j=1;j<3*m;j*=3){
    let a=inc(x,j,1),b=inc(x,j,2)
    if(!A.includes(a)&&!A.includes(b))U.add(key(A.filter(t=>t!==x).concat(a,b)))
   }
  }
  for(let a=lower;a<=2*n/3;a++)for(let b=a;b<=(2*n-a)/2;b++){
   let c=2*n-a-b;if(c>a+b)continue
   for(let s of prev[a].R){
    let A=ids(s);for(let x of A)Z[x]=1
    for(let t of prev[b].B){
     let r=0
     for(let i=0;i<b;i++)r+=Z[t.charCodeAt(i)]
     if(a+b-2*r!==c)continue
     let J=ids(t)
     U.add(key(A.map(x=>x+(1+Number(J.includes(x)))*m).concat(J.filter(x=>!Z[x]))))
    }
    for(let x of A)Z[x]=0
   }
  }
  for(let s of [...U])U.add(key(ids(s).map(x=>reflect(x,d))))
  return orbit(U,d,n)
 }
 assert.equal(step(4,5,3,D).S.size,0)
 let P={},Q={}
 P[6]=step(4,6,3,D);P[7]=step(4,7,3,D,P[6])
 Q[9]=step(5,9,6,P);Q[10]=step(5,10,6,P,Q[9])
 assert.equal(step(6,14,9,Q).S.size,0)
 let R=step(6,15,9,Q)
 assert.equal(R.S.size,14580)
 report.unrestricted=record
 return [Array.from(Q[9].S,s=>digits(s,5)),Array.from(R.S,s=>digits(s,6))]
}
function shortRanks(full){
 let B=words(3,2).filter(w=>orbit(w).every(v=>v>=w))
 let A=words(3,3).filter(w=>orbit(w).every(v=>v>=w))
 if(!full)A=A.filter(w=>new Set(w).size<3)
 let Z=new Uint8Array(16).fill(255),H=Array(16).fill(0n),paths=Array(16)
 Z[0]=0;H[0]=1n;paths[0]=[]
 for(let w of A){
  let L=orbit(w),t=mask(L,B)
  for(let x=0;x<16;x++){
   let y=x^t,z=Z[x]+L.length
   if(Z[y]>z){Z[y]=z;H[y]=H[x];paths[y]=paths[x].concat(L)}
   else if(Z[y]===z)H[y]+=H[x]
  }
 }
 assert(!Z.includes(255))
 let T=[0,1,2].map(h=>target(B,h)),R=[],read=z=>paths[z]
 function record(d,m,c,W){R.push({d,rank:m,count:String(c),support:check(W,d,3,m)})}
 function extend(Z,H,read,k){
  let n=Z.length,x=k%n,y=(k-x)/n,m=255,c=0n,r=0
  for(let i=0;i<n;i++){
   let z=Z[i]+Z[i^x]+Z[i^y]
   if(z>m)continue
   if(z<m){r=i;m=z;c=0n}
   c+=H[i]*H[i^x]*H[i^y]
  }
  return {m,c,read:()=>[r^y,r^x,r].flatMap((t,i)=>read(t).map(w=>w+i))}
 }
 record(3,Z[T[0]],H[T[0]],read(T[0]))
 for(let d=4;d<=6;d++){
  let n=Z.length
  T=T.map((x,i)=>x+n*T[(i+1)%3])
  let {m,c,read:get}=extend(Z,H,read,T[0])
  record(d,m,c,get())
  if(d===6)break
  let results=Array.from({length:n*n},(_,k)=>extend(Z,H,read,k))
  Z=Uint8Array.from(results,z=>z.m);H=results.map(z=>z.c);read=k=>results[k].read()
 }
 return R
}
function prefixTable(){
 let polys={}
 for(let w of words(3,3)){
  let L=orbit(w);if(L.some(x=>x<w))continue
  if(new Set(w).size===3){
   assert.equal(mask(L,words(3,2)),mask(["000","111","222"],words(3,2)));continue
  }
  let a=[0,1,2].map(i=>{
   const v=[0,1,2].map(b=>L.reduce((s,x)=>s^at(x,""+((i+1)%3)+((i+2)%3)+((b+i)%3)),0))
   if(!v.some(x=>x))return "-"
   assert.equal(v.reduce((a,b)=>a+b),2)
   return v.indexOf(0)
  }).join("")
  if(L.length===1){
   assert.equal(a,["0--","-0-","--0"][Number(w[0])])
  }else polys[a]=L
 }
 assert.deepEqual(Object.keys(polys).sort(),["112","121","122","211","212","221"])
 report.prefixes=polys;return polys
}
function rows(Y){
 let G=Y.filter(x=>x[0]!=0).map(x=>x.slice(1)).sort(),t=G.join("")
 let H=Y.filter(x=>x[0]==1).map(x=>x.slice(1))
 let M=G.reduce((x,w,i)=>x|(H.includes(w)<<i),0)
 let F=Y.filter(x=>x[0]==0).map(w=>w.slice(1))
 assert.equal(new Set(G.concat(F)).size,Y.length)
 assert.equal(G.length,2*F.length);assert.equal(H.length,F.length)
 return {t,M,F,G}
}
function grouped(P){
 const C=new Map(),hist={}
 for(let Y of P){
  let {t,M,F}=rows(Y)
  if(!C.has(t))C.set(t,[])
  C.get(t).push({M,F})
 }
 for(let V of C.values()){
  assert.equal(new Set(V.map(v=>v.M)).size,P.length===675?1:V.length)
  hist[V.length]=(hist[V.length]||0)+1
 }
 return {C,hist}
}
// Fix the first coordinate and preserve its zero label.
function fixedOrbits(P){
 const seen=new Set(),keys=new Set(P.map(X=>X.join(""))),A=[]
 for(let X of P){
  if(seen.has(X.join("")))continue
  let stack=[X],cnt=0
  while(stack.length){
   let Y=stack.pop().sort(),k=Y.join("");if(seen.has(k))continue
   assert(keys.has(k));seen.add(k);cnt++
   for(let i=1;i<5;i++)stack.push(Y.map(w=>w.slice(0,i)+w[i+1]+w[i]+w.slice(i+2)))
   stack.push(Y.map(w=>w[0]+((+w[1]+1)%3)+((+w[2]+2)%3)+w.slice(3)))
   stack.push(Y.map(w=>[...w].map(a=>(3-a)%3).join("")))
  }
  A.push({X,cnt})
 }
 assert.equal(seen.size,P.length)
 return A
}
function rank4(){
 let W=words(4,3),B=words(4,2),M=W.map(w=>mask([w],B)),T=target(B,1)
 let paths=Array.from({length:65536},()=>[])
 for(let a=0;a<81;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++)for(let d=0;d<c;d++)
  paths[M[a]^M[b]^M[c]^M[d]].push((a<<21)|(b<<14)|(c<<7)|d)
 function solve(t){return paths[t].map(v=>[0,7,14,21].map(i=>W[(v>>i)&127]))}
 return {solve,W,M,T}
}
function rank6(){
 let W=words(5,3),B=words(5,2),M=W.map(w=>mask([w],B)),T=target(B,1)
 let N=243*242*241/6,L=1<<22,head=new Uint32Array(L),val=new Uint32Array(N+1),next=new Uint32Array(N+1),V=new Int32Array(N+1),n=0
 let bucket=x=>Math.imul(x,0x9e3779b1)>>>10
 for(let a=0;a<243;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++){
   let s=M[a]^M[b]^M[c],j=bucket(s);n++;val[n]=(a<<16)|(b<<8)|c;V[n]=s;next[n]=head[j];head[j]=n
 }
 function decode(w){return [w&255,(w>>8)&255,w>>16].map(x=>W[x])}
 function solve(t){
  let F=[]
  for(let a=1;a<=n;a++){
   let q=V[a]^t
   for(let b=head[bucket(q)];b;b=next[b])if(V[b]===q&&(val[a]>>16)<(val[b]&255)){
    F.push([...decode(val[a]),...decode(val[b])])
   }
  }
  return F
 }
 return {solve,W,M,T}
}

function classify(P,d,table){
 let {C,hist}=grouped(P),r=P[0].length,g=2*r/3,B=(1<<g)-1
 // Lower-bound equality requires three minimum contractions with no constant column.
 for(let V of C.values())for(let {M:a} of V)for(let {M:b} of V)for(let {M:c} of V)
   assert((a&b&c)||(a|b|c)!==B)
 // At one above the lower bound choose the long row to be row two.
 let A=d===7?P.map(X=>({X,cnt:1})):fixedOrbits(P)
 let {W,M,T,solve}=d===7?rank4():rank6()
 let count=0,queries={},witness
 for(let {X,cnt} of A){
  let {t,M:a,F:U,G}=rows(X)
  let residual=h=>G.reduce((s,x,i)=>h>>i&1?s:s^M[W.indexOf(x)],T)
  for(let {M:b,F:V} of C.get(t))for(let c=0;c<=B;c++){
   if((a&b&c)||(a|b|c)!==B)continue
   let D=solve(residual(c));count+=cnt*D.length
   queries[D.length]=(queries[D.length]||0)+1
   for(let F of D){
    assert.equal(a,b);assert.deepEqual(U,V);assert.equal(c,B^a)
    assert(!F.some(w=>U.includes(w)||G.includes(w)))
    let Y=G.flatMap((w,i)=>table[[a,b,c].map(h=>2-(h>>i&1)).join("")].map(v=>v+w))
    for(let [i,R] of [U,V,F].entries())Y.push(...R.map(w=>String(i).repeat(3)+w))
    if(!witness)witness=check(Y,d,3,3*r+1)
   }
  }
 }
 assert.equal(3*count,d===7?3645:21870)
 return {d,rank:3*r+1,count:String(3*count),symmetric_count:String(3*count),groups:C.size,hist,
         representative_counts:d===7?"all":A.map(t=>t.cnt),queries,support:witness}
}
const S=shortRanks(false)
report.data=shortRanks(true)
for(let [i,v] of report.data.entries()){
 assert.equal(v.rank,S[i].rank);v.symmetric_count=S[i].count
}
const table=prefixTable()
for(let [i,P] of enumerate().entries())report.data.push(classify(P,7+i,table))
console.log(JSON.stringify(report,null,2))

