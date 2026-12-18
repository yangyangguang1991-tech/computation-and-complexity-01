"use strict";
/* Exclusion of the remaining order-three symmetry for 39-word trace supports.
   Run with Node.js. All arithmetic on masks is exact. See the manuscript for the earlier finite classifications.
   A support means a set of words, invariant as a set. */
const assert=require("node:assert/strict")
const fs=require("node:fs"),path=require("node:path")
const audit=process.argv.includes("--audit")
const {R6}=JSON.parse(fs.readFileSync(process.argv.slice(2).find(x=>x!=="--audit")||path.join(__dirname,"catalog_rank_data.json"),"utf8").replace(/^\uFEFF/,""))
assert.equal(R6.length,805)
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

for(let [i,X] of R6.entries())check(X.map(j=>j.toString(3).padStart(6,"0")),6,1,i?16:15)
// A fixed and a rotated coordinate. Edges of forced matched pairs are directed.
function mixed(R6,take){
 let H={},N=0,Z=0,P=0,full=0,examples=[]
 let W=Array.from({length:729},(_,i)=>[...i.toString(3).padStart(6,"0")].map(Number))
 let L=[0,1,2,3,4,5]
 for(let X0 of R6){
  let X=X0.map(i=>W[i]),m=X.length,n=m-13
  for(let c of L)for(let d of L)if(c!==d)for(let e of L)if(e!==c&&e!==d){
   let [f,g,h]=L.filter(j=>j!==c&&j!==d&&j!==e)
   for(let a=0;a<3;a++)for(let b=0;b<3;b++){
    let F=0,S=0,R=0,U=0
    for(let i=0;i<m;i++){
      let w=X[i],x=w[d]!==a,y=w[e]!==b
      if(x&&y)F|=1<<i
      else if(x)S|=1<<i
      else if(y)R|=1<<i
      else U|=1<<i
    }
    let pop=x=>{let k=0;while(x){x&=x-1;k++}return k}
    let p=pop(F)
    if(p%2||pop(U)>n)continue
    N++;if(!p)Z++
    let I=F|S,J=F|R,lists=new Int32Array(18*16)
    // For x->y the coordinate of y at d is determined. Its remaining label at e is independently nonzero.
    let trans=0
    for(let i=0;i<m;i++)if(I>>i&1)for(let j=0;j<m;j++)if(J>>j&1){
      let x=X[i],y=X[j]
      if((x[c]+2)%3!==y[c]||(x[e]+a+3-b)%3!==y[d])continue
      if((x[f]+x[g]+x[h]-y[f]-y[g]-y[h])%3)continue
      // Shifted coordinates f,g,h are f, g+r, h+s. Pure rotation requires
      // y_f=x_g+r, y_g+r=x_h+s and y_h+s=x_f.
      let k=((y[f]-x[g]+3)%3)*3+(x[f]-y[h]+3)%3
      let l=9+((y[f]-x[h]+3)%3)*3+(x[f]-y[g]+3)%3
      lists[k*16+i]|=1<<j;lists[l*16+i]|=1<<j
      trans|=(1<<k)|(1<<l)
    }
    for(let kk=trans;kk;kk&=kk-1){
     let k=31-Math.clz32(kk&-kk),r=Math.floor(k%9/3),s=k%3
     let G=k<9?g:h,Hh=k<9?h:g,pairs=[]
     function use(Y){
       full++
       let z=pairs.length-n,uu=pop(U)
       if(z<0||uu+pairs.length-p/2>n||uu+pairs.length-p/2+z<n)return
       let X1=X.map(w=>[(w[c]+a+b+6-r-s)%3,(w[d]+3-a)%3,(w[e]+3-b)%3,w[f],(w[G]+r)%3,(w[Hh]+s)%3])
       P++;let key=[n,z,p,uu].join(",");H[key]=(H[key]||0)+1
       let rec={X:X1,pairs:pairs.slice(),Y,z}
       if(take)take(rec)
       if(examples.length<2)examples.push(rec)
     }
     function force(M){
       if(!M){extra(S,R,U);return}
       let i=31-Math.clz32(M&-M)
       for(let jj=M&~(1<<i);jj;jj&=jj-1){
         let j=31-Math.clz32(jj&-jj),V=M^(1<<i)^(1<<j)
         if(lists[k*16+i]>>j&1){pairs.push([i,j]);force(V);pairs.pop()}
         if(lists[k*16+j]>>i&1){pairs.push([j,i]);force(V);pairs.pop()}
       }
     }
     function extra(A,B,V){
       if(!A){use(V|B);return}
       let i=31-Math.clz32(A&-A)
       extra(A^(1<<i),B,V|(1<<i))
       for(let jj=B&lists[k*16+i];jj;jj&=jj-1){
         let j=31-Math.clz32(jj&-jj)
         pairs.push([i,j]);extra(A^(1<<i),B^(1<<j),V);pairs.pop()
       }
     }
     force(F)
    }
   }
  }
 }
 return {N,Z,P,H,full,examples}
}
function mixall(R6){
 let B=words(6,2),Q=words(6,3)
 let B8=words(8,2),T=B8.reduce((s,b)=>2n*s+BigInt(pop(b)%3!==0),0n)
 let M=words(8,3).map(w=>B8.reduce((t,b)=>2n*t+BigInt(at(w,b)),0n))
 function val(a,b,[c,d,e,f,g,h]){
   let x=0n
   for(let j=0;j<3;j++){
    x^=M[2187*a+729*b+243*c+81*d+27*e+9*f+3*g+h]
    a=(a+1)%3;c=(c+2)%3;[b,d,e]=[d,e,b];[f,g,h]=[g,h,f]
   }
   return x
 }
 let W=Q.map(w=>[...w].map(Number)).filter(w=>w[1]===0).map(w=>val(1,0,w))
 let systems=0,passes=0
 function test({X,pairs,Y,z}){
   let P=[],r=T
   for(let [i,j] of pairs)r^=val(1,X[j][2],X[i])
   function reduce(v){for(let b of P)if((v^b)<v)v^=b;return v}
   for(let i=0;i<X.length;i++)if(Y>>i&1){
    let x=X[i],A=[]
    for(let a of [1,2])if(x[a]===0)for(let b of [1,2])A.push(val(a,b,x))
    r^=A[0]
    for(let v of A.slice(1)){let u=reduce(v^A[0]);if(u)P.push(u)}
   }
   r=reduce(r)
   for(let i=0;i<W.length;i++)for(let j=0;j<(z===1?1:i);j++){
    if(z<1||z>2)throw Error("z="+z)
    systems++
    if(!reduce(r^W[i]^(z===1?0n:W[j])))passes++
   }
 }
 let {examples,...H}=mixed(R6,test)
 return {H,systems,passes}
}
// Two coordinates in the same rotating triple. Lists describe surviving arcs at fixed keys.
function inner(R6,take){
 let H={},N=0,S=0,valid=0,examples=[]
 let W=Array.from({length:729},(_,i)=>[...i.toString(3).padStart(6,"0")].map(Number))
 let L=[0,1,2,3,4,5],cnt=new Int32Array(81),G=new Int32Array(16),E=new Int32Array(16),A=new Int32Array(16),C=new Int32Array(16)
 let R3=x=>3*(x%9)+Math.floor(x/9),p0=0,p1=0
 for(let X0 of R6){
  let X=X0.map(i=>W[i]),m=X.length,n=m-13
  for(let a of L)for(let c of L)if(c!==a)for(let e of L)if(e!==a&&e!==c){
   let T=L.filter(j=>j!==a&&j!==e&&j!==c)
   for(let o=0;o<2;o++)for(let r=0;r<3;r++)for(let s=0;s<3;s++)for(let b=1;b<=2;b++){
    let [f,g,h]=o?T:[T[0],T[2],T[1]],p=0
    cnt.fill(0)
    for(let i=0;i<m;i++){
      let w=X[i],t=b*w[a]%3,q=(w[c]*b+t)%3,y=(b*w[f]%3)*9+((b*w[g]+r)%3)*3+(b*w[h]+s)%3
      let k=G[i]=27*q+(t===0?y:t===2?R3(y):R3(R3(y)))
      A[i]=t;C[i]=q
      if(cnt[k]++)p++
    }
    if(p<n)continue
    N++
    for(let u=0;u<3;u++){
      for(let i=0;i<m;i++)E[i]=(b*X[i][e]+u)%3
      let P=[],J=[],M=[]
      for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(G[i]===G[j]&&A[j]===(A[i]+1)%3){
       if((E[i]===0&&E[j]!==0)||(E[i]===2&&E[j]===1))P.push([i,j])
       if(A[i]===0&&E[i]&&E[j])for(let k=0;k<m;k++)if(G[k]===G[i]&&A[k]===2&&E[k]){
         J.push([i,j,k])
         if(E[i]+E[j]+E[k]===6)M.push([i,j,k])
       }
      }
      function solve(mode,L){
       let D=[],save=0
       function use(U){
        let z=save-n
        if(mode===0)for(let i=0;i<m;i++)if(U>>i&1&&E[i]!==0)return
        S++
        let Y=D.concat(X.map((w,i)=>[i]).filter(([i])=>U>>i&1))
        let q=[0,0,0],R=[0,0,0],Z=[0,0,0],iShift=(6-r-s-u)%3
        for(let V of Y){
         let i=V[0],j=C[i];q[j]++
         let G0=G[i]%27
         for(let a=0;a<3;a++){R[G0%3]++;G0=Math.floor(G0/3)}
         for(let i of V)Z[E[i]]++
        }
        if(Math.max(...q)>5||q.filter(x=>x===5).length>1||Math.max(...R)>13)return
        let R0=Array(9).fill(0),R1=Array(9).fill(0),R2=Array(9).fill(0)
        for(let V of Y){
          let i=V[0],k=G[i]%27,j=C[i],w=[Math.floor(k/9),Math.floor(k/3)%3,k%3]
          for(let l=0;l<3;l++){
           R0[3*l+w[l]]++
           R1[3*l+w[(l+j)%3]]++
           R2[3*w[l]+w[(l+1)%3]]++
          }
        }
        for(let R of [R0,R1]){
          for(let i=0;i<3;i++)for(let j=0;j<3;j++){
           let x=R[3*i+j]
           if(x>5||x+z<4)return
          }
          for(let i=0;i<3;i++)if(R[3*i]+R[3*i+1]+R[3*i+2]!==13-z)throw Error("R")
        }
        let key=[mode,n,z].join(",");H[key]=(H[key]||0)+1;valid++
        if(take)take({X:X.map((w,i)=>[A[i],(C[i]-A[i]+3+iShift)%3,E[i],b*w[f]%3,(b*w[g]+r)%3,(b*w[h]+s)%3]),Y:Y.map(V=>V.slice()),mode,z})
       }
       function rec(t,U){
        if(save>=n)use(U)
        for(let i=t;i<L.length;i++){
         let V=L[i],p=0
         for(let x of V)p|=1<<x
         if((U&p)!==p)continue
         D.push(V);save+=V.length-1
         rec(i+1,U^p)
         D.pop();save-=V.length-1
        }
       }
       rec(0,(1<<m)-1)
      }
      if(2*J.length>=n)solve(0,J)
      if(P.length+2*M.length>=n)solve(1,P.concat(M))
    }
   }
  }
 }
 return {H,N,S,valid}
}
function allinner(R6){
 let B=words(6,2),Q=words(6,3),V=words(3,3)
 let M=Q.map(w=>B.reduce((t,b)=>2n*t+BigInt(at(w,b)),0n))
 let map=[0,1].map(mode=>{
  // First slice is normalized to T_6. With excluded labels 0,mode the full phase is -mode.
  let B8=words(8,2),T=B8.reduce((s,b)=>2n*s+BigInt((pop(b)+3-mode)%3!==0),0n)
  let classes={}
  for(let v of V){
   let key=[...v].map((w,a)=>w!=0&&v[(a+1)%3]!=mode?v[(a+2)%3]:"-").join("")
   ;(classes[key]??=[]).push(v)
  }
  function val(v,q,d){
   let s=0n
   for(let a=0;a<3;a++){
     let w=""+a+((q+3-a)%3)+v.slice(a)+v.slice(0,a)+d.slice(a)+d.slice(0,a)
     s^=B8.reduce((z,b)=>2n*z+BigInt(at(w,b)),0n)
   }
   return s
  }
  let empty=[]
  for(let d of V)for(let q=0;q<3;q++)for(let v of classes["---"])empty.push(val(v,q,d))
  return {T,classes,val,empty}
 })
 let pass=0,tests=0
 function take({X,Y,mode,z}){
   // For equal exclusions: if p rows have all three letters nonzero, the remaining invisible rows
   // have at least two zeros each, singletons exactly one.
   if(!mode&&2*z+Y.filter(V=>V.length===1).length>13)return
   let {T,classes,val,empty}=map[mode],P=[]
   let red=t=>{for(let x of P)if((t^x)<t)t^=x;return t}
   for(let V of Y){
    let key=["-","-","-"]
    for(let j of V)key[X[j][0]]=String(X[j][2])
    let [a,c,e,f,g,h]=X[V[0]],w=""+f+g+h,d=w.slice(3-a)+w.slice(0,3-a),q=(a+c)%3
    let U=classes[key.join("")].map(v=>val(v,q,d))
    T^=U[0]
    for(let t of U.slice(1)){
     let x=red(t^U[0]);if(x)P.push(x)
    }
   }
   if(z>3)throw Error("large")
   // Enumerate up to three missing contributions after reduction in the quotient.
   // Reduction by a triangular basis is linear.
   let H=empty.map(red),S=new Set(H),r=red(T)
   tests++
   if(!z){if(!r)pass++}
   if(z===1&&S.has(r))pass++
   if(z===2&&H.some(t=>S.has(r^t)))pass++
   if(z===3&&H.some(t=>H.some(u=>S.has(r^t^u))))pass++
 }
 let h=inner(R6,take)
 return {h,tests,pass}
}
// Dense branch. The two prefix components use binary and quaternary arithmetic.
function prefix(){
 let W=words(5,3),B=words(5,2)
 let step=w=>String((+w[0]+1)%3)+String((+w[1]+2)%3)+w[3]+w[4]+w[2]
 let K=words(4,3).map(w=>"0"+w)
 let U=K.map(w=>[w,step(w),step(step(w))].map(v=>mask([v],B)))
 let code=U.map(([a,b,c])=>[a^b^c,a^c,b^c])
 function select(pairs){
  let cols=[],basis=new Map()
  for(let [x,y] of pairs){
   while(x||y){
    let b=(x|y)&-(x|y)
    let k=x&b?(y&b?3:1):2
    if(k===3)[x,y]=[y,x^y]
    else if(k===2)[x,y]=[x^y,x]
    if(!basis.has(b)){basis.set(b,[x,y]);cols.push(b);break}
    let [u,v]=basis.get(b);x^=u;y^=v
   }
  }
  return cols
 }
 if(audit)code=code.map(row=>row.map(x=>((x<<11)|(x>>>21))))
 let C=select(code.map(([a])=>[a,0])),E=select(code.map(([a,b,c])=>[b,c]))
 let extract=(n,cols)=>cols.reduce((x,b,i)=>x|((+(!!(n&b)))<<i),0)
 const M=code.map(([a])=>extract(a,C)),T=[0,1,2].map(h=>extract(audit?((target(B,h)<<11)|(target(B,h)>>>21)):target(B,h),C)),Z=code.map(([a,b,c])=>extract(b,E)|(extract(c,E)<<10))
 return {M,T,Z,C,E}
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
 assert.equal(idx.size,16);assert.equal(Math.max(...D),3)
 let E=Array.from({length:4},()=>Array.from({length:16},()=>[]))
 for(let z=0;z<256;z++){
  let m=0,e=0,t=z
  for(let j=0;j<8;j++)if(z>>j&1){
   let w=[...B[j]].map(a=>1-a).join(""),v=F.find(x=>x.w===w)
   m^=v.m;e^=v.e^(v.f<<8)
  }
  E[D[z]][idx.get(e)].push(m)
 }
 return E
}
function tests(){
 let {M,T,Z,C,E}=prefix(),S=sums()
 assert.equal(C.length,12);assert.equal(E.length,10)
 assert.deepEqual([0,1].map(h=>target(words(3,2),h)),[126,151])
 const A=Array.from({length:4},()=>new Int32Array(256)),D=Array.from({length:4},()=>[])
 for(let m=1;m<=3;m++)for(let i=0;i<16;i++)for(let k of S[m][i])A[m][k]|=1<<i
 for(let m=1;m<=3;m++)for(let k=0;k<256;k++)if(A[m][k])D[m].push(k)
 const X=new Int32Array(13),mult=new Int32Array(13),pivot=new Int32Array(12),src=new Int32Array(12)
 const deps=new Int32Array(13),free=new Int32Array(13),sol=new Int32Array(3),vals=new Int32Array(13),indices=new Int32Array(13)
 let flow=0,count=0,valid=0,hits=0,nFull=0,nSpan=0,H={}
 let n=0,r=0,nullity=0
 const pivE=new Int32Array(10),srE=new Int32Array(10),tag=new Int32Array(10),depE=new Int32Array(13),freeE=new Int32Array(13)
 let ready=false,nn=0,attempts=0,prepared=0,examples=[]
 function mul(a,x,m){
  if(a<2)return a?x:0
  let r=x&((1<<m)-1),s=x>>m
  return a===2?s|((r^s)<<m):(r^s)|(r<<m)
 }
 function prepare(){
  ready=true;nn=0;prepared++
  let rank=0
  for(let pass=0;pass<2;pass++)for(let t=0;t<n;t++){
   let j=audit?n-t-1:t
   if((mult[j]===1)!==(pass===1))continue
   let z=Z[X[j]],e=1<<j
   for(let k=0;k<rank;k++){
     let b=tag[k],a=(z&b?1:0)|(z&(b<<10)?2:0)
     if(a){z^=mul(a,pivE[k],10);e^=mul(a,srE[k],13)}
   }
   if(!z){depE[nn]=e;freeE[nn++]=j;continue}
   let g=(z|(z>>10))&1023,b=g&-g,a=z&b?(z&(b<<10)?2:1):3
   tag[rank]=b;pivE[rank]=mul(a,z,10);srE[rank++]=mul(a,e,13)
  }
 }
 function evalE(k,a,b){
   if(k===nn){
    attempts++
    for(let j=0;j<n;j++){
     let c=(a>>j&1)|((a>>(j+13)&1)<<1)|((b>>j&1)<<2)|((b>>(j+13)&1)<<3)
     if(!(indices[j]>>c&1))return
    }
    hits++
    if(examples.length<5)examples.push({X:Array.from(X.slice(0,n)),m:Array.from(mult.slice(0,n)),idx:Array.from(indices.slice(0,n)),a,b})
    return
   }
   let z=depE[k]
   for(let u=indices[freeE[k]];u;u&=u-1){
    let j=31-Math.clz32(u&-u)
    evalE(k+1,a^mul(j&3,z,13),b^mul(j>>2,z,13))
   }
 }
 function examine(){
   if(!ready)prepare()
   evalE(0,0,0)
 }
 function walk(k){
  if(k===nullity){
   for(let h=0;h<3;h++){
    count++
    let a=sol[(h+2)%3],b=sol[h],ok=true
    for(let j=0;j<n;j++){
      let c=vals[j]^((a>>j&1)?126:0)^((b>>j&1)?151:0)
      if(!(indices[j]=A[mult[j]][c])){ok=false;break}
    }
    if(ok){valid++;examine()}
   }
   return
  }
  let d=deps[k]
  for(let y of D[mult[free[k]]]){
    for(let u=d;u;u&=u-1)vals[31-Math.clz32(u&-u)]^=y
    walk(k+1)
    for(let u=d;u;u&=u-1)vals[31-Math.clz32(u&-u)]^=y
  }
 }
 function push(x,d,o){
  while(d--){
   let a=x%27+o;x=x/27|0
   if(n&&X[n-1]===a)mult[n-1]++
   else{X[n]=a;mult[n++]=1}
  }
 }
 function visit(u,v,w){
  n=0;r=0;nullity=0
  push(u,5,0);push(v,4,27);push(w,4,54)
  for(let j=0;j<n;j++)if(mult[j]>3)return
  nFull++
  for(let t=0;t<n;t++){
   let j=audit?n-t-1:t
   let a=M[X[j]],e=1<<j
   for(let k=0;k<r;k++)if((a^pivot[k])<a){a^=pivot[k];e^=src[k]}
   if(a){src[r]=e;pivot[r++]=a;if(r===12&&!audit)return}
   else {deps[nullity]=e;free[nullity++]=j}
  }
  nSpan++
  for(let q=0;q<2;q++){
    let x=T[q],e=0
    for(let k=0;k<r;k++)if((x^pivot[k])<x){x^=pivot[k];e^=src[k]}
    if(x)return
    sol[q]=e
  }
  sol[2]=sol[0]^sol[1]
  flow++;ready=false
  walk(0)
 }
 return {visit,result:()=>({nFull,nSpan,flow,count,valid,hits,attempts,prepared,examples})}
}
// Group rows by the sum of fixed labels. M and J are the position and directed adjacency counts.
function tuplesK(k,near=true){
 let M=new Map(),D=Array.from({length:27},(_,i)=>[Math.floor(i/9),Math.floor(i/3)%3,i%3])
 let A=Array(6).fill(0),B=Array(9).fill(0),N=0
 function rec(n,p,code){
  if(!n){
   if(near&&B.some(x=>x>5))return
   let a=A.join(""),j=(B[0]<<12)|(B[1]<<8)|(B[3]<<4)|B[4]
   if(!M.has(a))M.set(a,new Map())
   let H=M.get(a);if(!H.has(j))H.set(j,[])
   H.get(j).push(code);N++
   return
  }
  for(let i=p;i<27;i++){
   let w=D[i]
   for(let t=0;t<3;t++){
    if(w[t]<2)A[2*t+w[t]]++
    B[w[t]*3+w[(t+1)%3]]++
   }
   rec(n-1,i,code*27+i)
   for(let t=0;t<3;t++){
    if(w[t]<2)A[2*t+w[t]]--
    B[w[t]*3+w[(t+1)%3]]--
   }
  }
 }
 rec(k,0,0)
 return {M,N,keys:M.size,groups:[...M.values()].reduce((a,b)=>a+b.size,0)}
}
function lines(){
 let P=[]
 for(let a of [0,1,2])for(let b of [0,1,2])if(a!==b)P.push([a,b,3-a-b])
 return P.map(p=>Array.from({length:6},(_,j)=>4+ +(p[j>>1]===(j&1))))
}
function units(M){
 let P=lines()
 let Q=new Map()
 function code(x){return x[0]+16*x[1]+256*x[2]+4096*x[3]+65536*x[4]+1048576*x[5]}
 let R=v=>v.slice(2).concat(v.slice(0,2)),T=(x,y)=>x.map((z,i)=>z-y[i])
 for(let [k,H] of M){
  let x=[...k].map(Number),w=R(x),t=code(w)-code(x)
  if(!Q.has(t))Q.set(t,[]);Q.get(t).push({k,x,H})
 }
 return {P,Q,code,R,T}
}

function transforms(){
 let D=Array.from({length:27},(_,i)=>[Math.floor(i/9),Math.floor(i/3)%3,i%3])
 let P=[]
 for(let a of [0,1,2])for(let b of [0,1,2])if(a!==b)P.push([a,b,3-a-b])
 let G=[]
 for(let a of [1,2])for(let b of [0,1])for(let r of [0,1,2])for(let l of [0,1,2]){
  let d=b?3-a:a
  let perm=(w,j)=>[0,1,2].map(t=>(a*w[(d*t+r+b*j)%3]+l)%3)
  let onW=[0,1,2].map(j=>D.map(w=>parseInt(perm(w,j).join(""),3)))
  let onP=P.map(w=>P.findIndex(v=>v.join("")===perm(w,0).join("")))
  if(a===1&&!b&&!r&&!l)continue
  let apply=onW.map((M,j)=>{
    let pairs=j===0?5:4,L=new Map()
    return x=>{
     let v=L.get(x)
     if(v!==undefined)return v
     let V=[],y=x
     for(let k=0;k<pairs;k++){V.push(M[y%27]);y=Math.floor(y/27)}
     let z=0;for(let i of V.sort((u,v)=>u-v))z=27*z+i
     L.set(x,z);return z
    }
  })
  G.push({a,b,onP,apply})
 }
 let classes=[]
 for(let p=0;p<6;p++)for(let q=0;q<6;q++){
   let k=6*p+q
   let perm=({onP,b})=>6*onP[b?q:p]+onP[b?p:q]
   if(!G.some(g=>perm(g)<k))classes.push({p,q,fix:G.filter(g=>perm(g)===k)})
 }
 return classes
}
function triplesM(M,L,take){
 let {P,Q,code,R,T}=units(L),Tr=P.map(p=>(p[0]<<12)|(p[1]<<8)|(p[2]<<4)|p[3])
 let out=[]
 for(let {p:pp,q:qq,fix} of transforms()){
  let p=P[pp],q=P[qq],all=0,n=0,keys=0,restored=0
  for(let [k,A] of M){
   let x=[...k].map(Number),w=T(p,x),r=T(T(q,x),R(R(w))),K=Q.get(-code(R(R(r))))
   if(!K)continue
   for(let {x:y,H:B} of K){
    let z=T(w,y),C=L.get(z.join(""))
    if(!C)continue
    for(let [i,U] of A)for(let [j,V] of B)for(let target of Tr){
      let W=C.get(target-i-j)
      if(!W)continue
      all+=U.length*V.length*W.length;keys++
      for(let u of U){
       let active=[],skip=false
       for(let g of fix){
         let c=g.apply[0](u)
         if(c<u){skip=true;break}
         if(c===u)active.push(g)
       }
       if(skip)continue
       for(let v of V)outer:for(let w of W){
        let stabilize=1
        for(let {a,apply:t} of active){
         let p=a===1?t[1](v):t[2](w)
         if(p<v)continue outer
         if(p===v){let q=a===1?t[2](w):t[1](v);if(q<w)continue outer;if(q===w)stabilize++}
        }
        n++
        restored+=36/stabilize
        if(take)take(u,v,w)
       }
      }
    }
   }
  }
  out.push({pp,qq,stab:fix.length+1,keys,all,n,restored})
 }
 return out
}
const mixed_result=mixall(R6),inside=allinner(R6)
assert.equal(mixed_result.H.Z,0)
assert.equal(mixed_result.passes,0);assert.equal(inside.pass,0)
const {M}=tuplesK(5),{M:L}=tuplesK(4),{visit,result}=tests(),classes=triplesM(M,L,visit)
const run=result(),population=classes.reduce((s,o)=>s+o.restored,0)
assert.equal(population,160552560);assert.equal(run.nFull,4467660)
assert.equal(run.hits,0)
console.log(JSON.stringify({status:"ok",audit,mixed:mixed_result,inside,classes,population,run},null,2))
