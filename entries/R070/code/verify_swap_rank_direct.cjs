"use strict"
const assert=require("node:assert/strict")
const fs=require("node:fs"),path=require("node:path")
const {R6}=JSON.parse(fs.readFileSync(process.argv[2]||path.join(__dirname,"catalog_rank_data.json"),"utf8").replace(/^\uFEFF/,""))
const digits=(x,n=6)=>Array.from({length:n},(_,i)=>Math.floor(x/3**(n-i-1))%3)
const num=q=>q.reduce((s,x)=>3*s+x,0)
const fullWords=Array.from({length:2187},(_,i)=>{
 let [a,c,x,y,z,f,g,h]=digits(i,8),row=[]
 for(let k=0;k<3;k++){
  row.push([a,c,x,y,z,f,g,h])
  a=(a+1)%3;c=(c+2)%3;[x,y,z]=[y,z,x];[f,g,h]=[g,h,f]
 }
 return row
})
const basis=Array.from({length:256},(_,i)=>Array.from({length:8},(_,j)=>i>>j&1))
const pure=w=>basis.reduce((z,b,i)=>w.every((x,j)=>x!==b[j])?z|(1n<<BigInt(i)):z,0n)
const value=fullWords.map(L=>L.reduce((s,w)=>s^pure(w),0n))
const target=basis.reduce((z,b,i)=>b.reduce((s,x)=>s+x,0)%3?z|(1n<<BigInt(i)):z,0n)
function perms(X){return X.length?X.flatMap(t=>perms(X.filter(x=>x!==t)).map(v=>[t,...v])):[[]]}
function run(mode){
 // Work in the original phase T8. Index every orbit by the set of observed suffixes.
 let index=new Map(),single=[],pairs=Array.from({length:729},()=>[]),empty=[]
 for(let i=0;i<2187;i++){
   let view=[]
   for(let [a,c,x,y,z,f,g,h] of fullWords[i]){
    if(mode<0){if(a&&x)view.push(num([c,y,z,f,g,h]))}
    else if(x&&y!==mode)view.push(num([a,c,z,f,g,h]))
   }
   if(new Set(view).size!==view.length)continue
   let key=view.sort((a,b)=>a-b).join("/")
   if(!index.has(key))index.set(key,{view,opts:[]})
   index.get(key).opts.push(i)
 }
 for(let obj of index.values()){
   let [x,y,z]=obj.view
   if(!obj.view.length)empty=obj.opts
   else if(obj.view.length===1)single[x]=obj
   else pairs[x].push({y,z:z===undefined?729:z,obj})
 }
 let d=mode===-1?81:27,T=Array.from({length:d},(_,i)=>{
   let [x,y,r,s]=digits(i,4),h=mode<0?[(12-x-y-r-s)%3,x,y,0,r,s]:[0,(12-y-r-s-mode)%3,y,0,r,s]
   return Int32Array.from({length:729},(_,j)=>num(digits(j).map((x,k)=>(x+h[k])%3)))
 })
 const ids=perms([0,1,2,3,4,5]).filter(p=>p[3]<p[4]&&p[3]<p[5])
 let maps=[]
 for(let p of ids)for(let e of [1,2])maps.push(Int32Array.from({length:729},(_,i)=>{
    let w=digits(i)
    return num(p.map(j=>w[j]*e%3))
 }))
 let X=new Int32Array(16),Z=new Int32Array(730),live=[],mask=[],cover=[],n=0
 let total=0,partial=0,full=0,stats={},passed=0
 // Keep the number of missing orbits exactly, relaxing only the choice of
 // visible alternatives to their affine span.
 function reduce(v,P){for(let b of P)if((v^b)<v)v^=b;return v}
 let nZero=fullWords.map(L=>L.filter(w=>!w[2]).length)
 function process(emptyCount){
   full++
   stats[emptyCount]=(stats[emptyCount]||0)+1
   let P=[],z=target
   if(emptyCount>3){
     let minimum=emptyCount*Math.min(...empty.map(i=>nZero[i]))
     for(let o of cover)minimum+=Math.min(...o.opts.map(i=>nZero[i]))
     assert(minimum>13)
     return
   }
   for(let o of cover){
    let a=value[o.opts[0]];z^=a
    for(let i=1;i<o.opts.length;i++){
     let v=reduce(a^value[o.opts[i]],P)
     if(v)P.push(v)
    }
   }
   z=reduce(z,P)
   if(!emptyCount){if(!z)passed++;return}
   let A=empty.map(i=>reduce(value[i],P)),S=new Set(A)
   if(emptyCount===1&&S.has(z))passed++
   if(emptyCount===2&&A.some(x=>S.has(z^x)))passed++
   if(emptyCount===3&&A.some(x=>A.some(y=>S.has(z^x^y))))passed++
 }
 function visit(k,used,savings){
   if(savings>=n-13){
    let before=cover.length,ok=true
    for(let t=0;t<n;t++)if(!(used>>t&1)){
      let v=single[X[t]]
      if(!v){ok=false;break}
      cover.push(v)
    }
    if(ok)process(13-cover.length)
    cover.length=before
   }
   for(let i=k;i<live.length;i++)if(!(used&mask[i])){
    cover.push(live[i]);visit(i+1,used|mask[i],savings+live[i].view.length-1);cover.pop()
   }
 }
 Z[729]=-1
 for(let A of R6){
   n=A.length
   for(let map of maps){
    let P=A.map(x=>map[x])
    for(let sh of T){
     total++
     for(let j=0;j<n;j++){let y=X[j]=sh[P[j]];Z[y]=1<<j}
     live.length=0;let upper=0
     for(let j=0;j<n;j++)for(let e of pairs[X[j]])if(Z[e.y]&&Z[e.z]){
      mask[live.length]=(1<<j)|Z[e.y]|(e.z===729?0:Z[e.z])
      live.push(e.obj);upper+=e.obj.view.length-1
     }
     if(upper>=n-13){partial++;visit(0,0,0)}
     for(let j=0;j<n;j++)Z[X[j]]=0
    }
   }
 }
 return {mode,total,partial,full,stats,passed}
}
// Count projected arrays without making any identification by symmetry.
// For L=M0+M1+M2 and N=M0+R M1+R^2 M2, the tuple
// (N-R L)=(I-R)M0 + (R^2-R)M2 selects the third multiset.
function rawPopulation(){
 function groups(d){
   let G=new Map(),A=[0,0,0,0,0,0],J=[0,0,0,0,0,0,0,0,0]
   const U=Array.from({length:27},(_,i)=>digits(i,3))
   function add(y,u){
    for(let t=0;t<3;t++){
     if(y[t]!==2)A[t*2+y[t]]+=u
     J[y[t]*3+y[(t+1)%3]]+=u
    }
   }
   function choose(d,m){
    if(!d){
     if(J.some(x=>x>5))return
     let id=A.join(""),key=1000000*J[0]+10000*J[1]+100*J[3]+J[4]
     if(!G.has(id))G.set(id,new Map())
     let F=G.get(id);F.set(key,1+(F.get(key)||0))
     return
    }
    for(let i=0;i<=m;i++){add(U[i],1);choose(d-1,i);add(U[i],-1)}
   }
   choose(d,26)
   return G
 }
 let A=groups(5),B=groups(4),Q=new Map(),R=x=>x.slice(2).concat(x.slice(0,2))
 let diff=(x,y)=>x.map((a,i)=>a-y[i])
 for(let [u,V] of B){
  let x=[...u].map(Number),h=diff(R(R(x)),R(x)).join(",")
  if(!Q.has(h))Q.set(h,[])
  Q.get(h).push([x,V])
 }
 let P=perms([0,1,2]).map(p=>p.flatMap(x=>[4+(x===0),4+(x===1)]))
 let W=P.map(p=>p[0]*1000000+p[1]*10000+p[2]*100+p[3])
 let total=0
 for(let [u,F] of A){
  let x=[...u].map(Number),c=diff(x,R(x))
  for(let L of P)for(let N of P){
   let h=diff(diff(N,R(L)),c).join(",")
   for(let [z,H] of Q.get(h)||[]){
    let G=B.get(diff(diff(L,x),z).join(""))
    if(!G)continue
    for(let [i,a] of F)for(let [j,b] of H)for(let t of W)total+=a*b*(G.get(t-i-j)||0)
   }
  }
 }
 return total
}
const projected=rawPopulation()
assert.equal(projected,160552560)
const records=[-1,0,1].map(run)
assert.deepEqual(records.map(r=>r.full),[302,8,38596])
assert(records.every(r=>!r.passed))
console.log(JSON.stringify({status:"ok",projected,records},null,2))
