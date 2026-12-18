const names=['q','x','z','s','n','r','l','t'];
const one=c=>new Map([['0,0,0,0,0,0,0,0',c]]),zero=()=>new Map();
function add(a,b){const o=new Map(a);for(const[k,c]of b)o.set(k,(o.get(k)||0)+c);return new Map([...o].filter(([k,c])=>c));}
const neg=a=>new Map([...a].map(([k,c])=>[k,-c])),sub=(a,b)=>add(a,neg(b));
const variable=i=>{const e=Array(8).fill(0);e[i]=1;return new Map([[e.join(','),1]]);};
const [q,x,z,s,n,r,l,t]=names.map((_,i)=>variable(i));
function pow(a,k){let o=one(1);for(let i=0;i<k;i++)o=mul(o,a);return o;}
const rel={3:()=>sub(one(1),pow(x,2)),4:()=>sub(one(1),pow(z,2)),5:()=>q};
function reduce(e,c,o){for(const i of[3,4,5])if(e[i]>=2){const f=e.slice();f[i]-=2;for(const[k,b]of rel[i]()){const g=k.split(',').map(Number);reduce(f.map((a,j)=>a+g[j]),c*b,o);}return;}const k=e.join(',');o.set(k,(o.get(k)||0)+c);}
function mul(a,b){const o=zero();for(const[ka,ca]of a)for(const[kb,cb]of b){const ea=ka.split(',').map(Number),eb=kb.split(',').map(Number);reduce(ea.map((a,j)=>a+eb[j]),ca*cb,o);}return new Map([...o].filter(([k,c])=>c));}
function det(A){if(A.length===1)return A[0][0];let o=zero();for(let j=0;j<A.length;j++){const c=mul(A[0][j],det(A.slice(1).map(row=>row.filter((_,k)=>k!==j))));o=add(o,j%2?neg(c):c);}return o;}
function derivative(p,i){const o=zero();for(const[k,c]of p){const e=k.split(',').map(Number);if(e[i]){const a=e[i];e[i]--;o.set(e.join(','),c*a);}}return o;}
function fmt(p){return [...p].sort((a,b)=>a[0].localeCompare(b[0])).map(([k,c])=>c+'*'+k.split(',').map((a,j)=>+a?names[j]+(+a===1?'':'^'+a):'').filter(Boolean).join('*')).join(' + ');}
const T=add(mul(t,x),mul(q,z)),rn=mul(r,n),sqn=mul(mul(s,q),n),op=mul(mul(s,r),add(z,one(1))),om=mul(mul(s,r),sub(z,one(1)));
const K=[[add(x,T),rn,neg(sqn),op],[rn,sub(x,T),om,sqn],[neg(sqn),om,neg(add(x,T)),neg(rn)],[op,sqn,neg(rn),sub(T,x)]];
const P=det(K.map((row,i)=>row.map((v,j)=>i===j?sub(l,v):neg(v))));
if(require.main===module){console.log('P=',fmt(P));console.log('dPdz=',fmt(derivative(P,2)));}
module.exports={names,q,x,z,s,n,r,l,t,one,zero,add,neg,sub,mul,pow,derivative,det,fmt,K,P};
