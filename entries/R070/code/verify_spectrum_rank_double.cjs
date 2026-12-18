"use strict";
/* Finite proof for supports invariant under a permutation of two simultaneous 3-cycles.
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

function r33(){
 let rotate=w=>w[1]+w[2]+w[0]+w[4]+w[5]+w[3]
 let O=b=>words(6,b).map(w=>[...new Set([w,rotate(w),rotate(rotate(w))])]).filter(X=>X.every(v=>v>=X[0]))
 let B=O(2).map(X=>X[0]),A=O(3),F=A.filter(X=>X.length===1),G=A.filter(X=>X.length===3)
 let M=G.map(X=>mask(X,B)),H=F.map(X=>mask(X,B)),T=[0,1,2].map(h=>target(B,h))

 let P=Array.from({length:3},()=>[[],[],[],[]])
 let L=240,R=1<<24,head=new Int32Array(R)
 let M3=240*239*238/6,next=new Int32Array(M3+1),V=new Int32Array(M3+1),n=0
 assert.equal(B.length,24);assert.equal(G.length,L);assert.equal(F.length,9)
 for(let i=0;i<L;i++)for(let j=0;j<i;j++){
  let s=M[i]^M[j]

  for(let k=0;k<j;k++){
   let z=s^M[k];n++;next[n]=head[z];head[z]=n;V[n]=(i<<16)|(j<<8)|k
  }
 }
 let pair=new Map()
 for(let i=0;i<L;i++)for(let j=0;j<i;j++){
  let s=M[i]^M[j]
  if(!pair.has(s))pair.set(s,[])
  pair.get(s).push([i,j])
 }
 for(let h=0;h<3;h++)for(let k=0;k<512;k++){
  let c=k.toString(2).split("1").length-1,s=H.reduce((s,x,j)=>s^((k>>j&1)?x:0),T[h])
  assert(s!==0&&!M.includes(s)&&!pair.has(s))
  function add(X){
   let z=c+3*X.length
   if(z<16)throw Error("z="+z)
   P[h][z-16].push([k,X])
  }
  {for(let q=head[s];q;q=next[q])add([V[q]&255,(V[q]>>8)&255,V[q]>>16])}
  if(c+12<=19)for(let a=0;a<L;a++)for(let b=0;b<a;b++){
   let z=s^M[a]^M[b]
   if(!pair.has(z))continue
   for(let [i,j] of pair.get(z))if(i<b)add([j,i,b,a])
  }
  if(c+15<=19)for(let a=0;a<L;a++)for(let b=0;b<a;b++){
   let z=s^M[a]^M[b]
   for(let q=head[z];q;q=next[q])if((V[q]>>16)<b)add([V[q]&255,(V[q]>>8)&255,V[q]>>16,b,a])
  }
  if(c+18<=19)for(let a=0;a<L;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++){
   let z=s^M[a]^M[b]^M[c]
   for(let q=head[z];q;q=next[q])if((V[q]>>16)<c)add([V[q]&255,(V[q]>>8)&255,V[q]>>16,c,b,a])
  }
 }
 return {P,cnt:P.map(X=>X.map(Y=>Y.length)),F,G,rotate}
}
function list7(P,d){
 let pop=Array.from({length:512},(_,i)=>i.toString(2).split("1").length-1)
 let L=new Set(),out={}
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
  for(let a=16;a<=2*d/3;a++)for(let b=a;b<=(2*d-a)/2;b++){
   let c=2*d-a-b,k=3-i-j
   if(a===b&&i>j)continue
   if(b===c&&j>k)continue
   let n=0,X=P[i][a-16],Y=P[j][b-16],r=a+b-d
   function emit(f,U,h,V){
     n++
     let W=U.map(z=>27+z*3+(V.includes(z)?k:j)).concat(V.filter(z=>!U.includes(z)).map(z=>27+z*3+i))
     for(let t=0;t<9;t++)if((f|h)>>t&1)W.push(t*3+((f&h)>>t&1?k:(f>>t&1)?j:i))
     let s=String.fromCharCode(...W.sort((u,v)=>u-v))
     if(L.has(s))throw Error("duplicate splice")
     L.add(s)
   }
   // Group by the fixed-orbit mask and index each pair of long orbits.
   function groups(Z){
    let E=new Map()
    for(let [f,U] of Z){if(!E.has(f))E.set(f,[]);E.get(f).push(U)}
    return E
   }
   let A=groups(X),B=groups(Y)
   for(let [f,J] of A)for(let [h,Q] of B){
    let m=r-pop[f&h]
    if(m!==0&&m!==3)continue
    for(let U of J)for(let V of Q){
      let z=m
      for(let x of U)if(V.includes(x))z-=3
      if(!z)emit(f,U,h,V)
    }
   }
   let pairs=[]
   for(let Z of Y){
    let V=Z[1]
    for(let p=0;p<V.length;p++)for(let q=0;q<p;q++){
     let z=256*V[p]+V[q];(pairs[z]??=[]).push(Z)
    }
   }
   for(let [f,U] of X)for(let p=0;p<U.length;p++)for(let q=0;q<p;q++){
    let Vlist=pairs[U[p]*256+U[q]];if(!Vlist)continue
    for(let [h,V] of Vlist){
     let m=r-pop[f&h]
     if(m<6||m%3)continue
     let ok=true
     for(let t=0;t<p;t++)if(t!==q&&V.includes(U[t])){ok=false;break}
     if(!ok)continue
     for(let t=p+1;t<U.length;t++)if(V.includes(U[t]))m-=3
     if(m===6)emit(f,U,h,V)
    }
   }
   if(n)out[[d,i,j,a,b,c].join("-")]=n
  }
 }
 return {L:[...L],out}
}
function split27(L,Y){
 let U=new Set(Y)
 for(let s of L){
  let Q=[...s].map(c=>c.charCodeAt(0))
  for(let x of Q)if(x<27){
   let V=Q.filter(t=>t!==x).concat(x+(x%3===0?2:-1),x+(x%3===2?-2:1)).sort((a,b)=>a-b)
   U.add(String.fromCharCode(...V))
  }
 }
 return [...U]
}
function match40(L,Y,overlap){
 let A=L.map(s=>[...s].map(c=>c.charCodeAt(0)))
 const M=new Map()
 function triples(W,fn){
  for(let i=0;i<W.length;i++)if(W[i]>=27)for(let j=0;j<i;j++)if(W[j]>=27)for(let k=0;k<j;k++)if(W[k]>=27)fn((W[i]<<20)|(W[j]<<10)|W[k])
 }
 for(let W of A)triples(W,k=>{if(!M.has(k))M.set(k,[]);M.get(k).push(W)})
 let Z=new Uint8Array(747)
 for(let s of Y){
  let V=[...s].map(c=>c.charCodeAt(0)).map(x=>x+(x%3===0?2:-1)).sort((a,b)=>a-b)
  for(let x of V)Z[x]=x<27?1:3
  let sol
  triples(V,k=>{
    if(!M.has(k))return
    for(let W of M.get(k)){
     let z=0
     for(let x of W)z+=Z[x]
     if(z===overlap)sol=[W,V]
    }
  })
  if(sol)return sol
  for(let x of V)Z[x]=0
 }
}
const {P,cnt,F,G,rotate}=r33()
assert.deepEqual(cnt,[[297,297,34065,40545],[108,2943,8460,35892],[108,2943,8460,35892]])
for(let d of [24,25])assert.equal(list7(P,d).L.length,0)
const L=list7(P,26).L,Q=list7(P,27).L,Y=split27(L,Q)
assert.deepEqual([L.length,Q.length,Y.length],[7317,49221,78921])
for(let s of L){
 let f=[...s].filter(c=>c.charCodeAt(0)<27).length
 assert(f===2||f===5)
}
// Any overlap >=12 between a short row and another uses at least three long orbits.
assert(!match40(L,L,13));assert(!match40(L,L,12));assert(!match40(L,Y,13))
const [U,V]=match40(L,Y,12)
function expand(W){
 return W.flatMap(x=>(x<27?F[Math.floor(x/3)]:G[Math.floor(x/3)-9]).map(w=>w+x%3))
}
function witness(X,d,n){
 assert(X.every(w=>X.includes(rotate(w.slice(0,6))+w.slice(6))))
 return check(X,d,1,n)
}
let W=expand(U),Z=expand(V)
const witness8=witness(W.map(w=>w+(Z.includes(w)?2:1)).concat(Z.filter(w=>!W.includes(w)).map(w=>w+0)),8,41)
let [f,J]=P[0][0][0],X=F.flatMap((D,i)=>f>>i&1?D:[]).concat(J.flatMap(i=>G[i]))
console.log(JSON.stringify({status:"ok",ranks:[16,26,41],phase_counts_6:cnt,
  order7:{min:L.length,unsplit:Q.length,total27:Y.length},
  witnesses:[witness(X,6,16),witness(W,7,26),witness8]},null,2))

