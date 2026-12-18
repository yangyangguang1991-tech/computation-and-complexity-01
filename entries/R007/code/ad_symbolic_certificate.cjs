"use strict";
const names=["q","x","z","s","n","r","b","l"];
const zero=()=>new Map(),key=e=>e.join(","),one=c=>new Map([["0,0,0,0,0,0,0,0",c]]);
const add=(a,b)=>{let o=new Map(a);for(const[k,c]of b)o.set(k,(o.get(k)||0)+c);return new Map([...o].filter(([k,c])=>c));};
const neg=a=>new Map([...a].map(([k,c])=>[k,-c]));
const sub=(a,b)=>add(a,neg(b));
const v=i=>{let e=Array(8).fill(0);e[i]=1;return new Map([[key(e),1]]);};
const [q,x,z,s,n,r,b,l]=names.map((_,i)=>v(i));
const pow=(a,k)=>{let o=one(1);for(let i=0;i<k;i++)o=mul(o,a);return o;};
const relations={3:()=>sub(one(1),pow(x,2)),4:()=>sub(one(1),pow(z,2)),5:()=>q,6:()=>add(mul(one(4),q),mul(sub(one(1),mul(one(4),q)),pow(x,2)))};
function reduceTerm(e,c,o){for(const i of [3,4,5,6])if(e[i]>=2){const f=e.slice();f[i]-=2;for(const[k,a]of relations[i]()){const g=k.split(",").map(Number);reduceTerm(f.map((x,j)=>x+g[j]),c*a,o);}return;}const k=key(e);o.set(k,(o.get(k)||0)+c);}
function mul(a,b){let o=zero();for(const[ka,ca]of a)for(const[kb,cb]of b){let ea=ka.split(",").map(Number),eb=kb.split(",").map(Number);reduceTerm(ea.map((x,i)=>x+eb[i]),ca*cb,o);}return new Map([...o].filter(([k,c])=>c));}
function det(A){if(A.length===1)return A[0][0];let o=zero();for(let j=0;j<A.length;j++){const c=mul(A[0][j],det(A.slice(1).map(row=>row.filter((_,k)=>k!==j))));o=add(o,j%2?neg(c):c);}return o;}
const gamma=sub(one(1),q),t=add(mul(gamma,x),mul(q,z)),rn=mul(r,n),sqn=mul(mul(s,q),n),offPlus=mul(mul(s,r),add(z,one(1))),offMinus=mul(mul(s,r),sub(z,one(1)));
const K=[[add(x,t),rn,neg(sqn),offPlus],[rn,sub(x,t),offMinus,sqn],[neg(sqn),offMinus,neg(add(x,t)),neg(rn)],[offPlus,sqn,neg(rn),sub(t,x)]];
const A=add(q,mul(gamma,x)),lambda=add(A,b);
const B=K.map((row,i)=>row.map((e,j)=>i===j?sub(lambda,e):neg(e)));
function fmt(p){return [...p].sort((a,b)=>a[0].localeCompare(b[0])).map(([k,c])=>String(c)+"*"+k.split(",").map((d,i)=>+d?names[i]+(+d===1?"":"^"+d):"").filter(Boolean).join("*")).join(" + ");}
const D=det(B);
function replaceZwithOneMinusW(p){let o=zero();for(const[k,c]of p){let e=k.split(",").map(Number),d=e[2];e[2]=0;let base=new Map([[key(e),c]]);o=add(o,mul(base,pow(sub(one(1),z),d)));}return o;}
if(require.main===module){console.log("det(lambda0 I-K):",fmt(replaceZwithOneMinusW(D)));
for(let size=1;size<=3;size++)console.log("leadingMinor",size,fmt(replaceZwithOneMinusW(det(B.slice(0,size).map(row=>row.slice(0,size))))));}
module.exports={one,add,sub,neg,mul,pow,det,K,q,x,z,l,gamma,fmt};

