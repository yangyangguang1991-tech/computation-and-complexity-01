'use strict';
// Verify the integer nonattainment examples with exact rational arithmetic.
const assert = require('node:assert/strict');
function gcd(a,b) { return b ? gcd(b,a%b) : a<0n ? -a : a; }
function fraction(n,d=1n) {
  n=BigInt(n);d=BigInt(d);
  if(d<=0n)throw Error('Nonpositive denominator');
  const g=gcd(n,d);
  return [n/g,d/g];
}
const add=([a,b],[c,d])=>fraction(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>fraction(a*c,b*d);
const equal=(a,b)=>a[0]*b[1]===a[1]*b[0];
const falling=(n,k)=>{let p=1n;for(let j=0n;j<BigInt(k);j++)p*=BigInt(n)-j;return p;};
function allowedTypes(a,b,t) {
  const types=[];
  for(let h=0; a[0]**BigInt(h)*t[1]>=a[1]**BigInt(h)*t[0]; h++) {
    let term=[a[0]**BigInt(h),a[1]**BigInt(h)];
    for(let l=0;term[0]*t[1]>=term[1]*t[0];l++) {
      types.push([h,l]); term=mul(term,b);
    }
  }
  return types;
}
for(const [a,b,t] of [[fraction(2,3),fraction(1,2),fraction(1,3)],
 [fraction(120,169),fraction(119,169),fraction(120n*119n,169n*169n)]])
  assert.deepEqual(allowedTypes(a,b,t),[[0,0],[0,1],[1,0],[1,1],[2,0]]);
assert.equal(12*12+5*5,13*13);
// A Pauli is stored by its binary X/Z masks. Enumerate maximal commuting
// families via pivoted Bron-Kerbosch in their commutation graph.
function parity(v) {let p=0;while(v){p^=1;v&=v-1;}return p;}
function examine(n) {
  const words=[];
  for(let i=0;i<n;i++) {
    words.push({x:1<<i,z:0,kind:'X'},{x:0,z:1<<i,kind:'Z'});
    for(let j=0;j<n;j++)if(j!==i)words.push({x:1<<i,z:1<<j,kind:'arc'});
    for(let j=i+1;j<n;j++)words.push({x:(1<<i)|(1<<j),z:0,kind:'XX'});
  }
  const bits=words.map((_,i)=>1n<<BigInt(i));
  const neighbors=words.map((p,i)=>words.reduce((mask,q,j)=>
    mask|(j!==i&&!parity((p.x&q.z)^(p.z&q.x))?bits[j]:0n),0n));
  const m=Math.floor(n/2);
  const weights=words.map(p=>{
    if(n===1)return 1;
    if(n===2)return Number((p.x===3&&!p.z)||(p.x===1&&p.z===2)||(!p.x&&p.z===1));
    if(n%2)return Number(p.kind==='arc');
    return p.kind==='arc'?m:Number(p.kind==='XX');
  });
  const indexes=new Map(bits.map((b,i)=>[b,i]));
  let maximum=0,families=0;
  function visit(candidates,done,weight) {
    if(!candidates && !done){families++;maximum=Math.max(maximum,weight);return;}
    let pivot=candidates|done;pivot&=-pivot;
    let test=candidates & ~neighbors[indexes.get(pivot)];
    while(test) {
      const bit=test&-test,i=indexes.get(bit);test^=bit;
      visit(candidates&neighbors[i],done&neighbors[i],weight+weights[i]);
      candidates^=bit;done|=bit;
    }
  }
  visit((1n<<BigInt(words.length))-1n,0n,0);
  const optimum=fraction(2*(2*m+1),m+1);
  assert.ok(equal(fraction(weights.reduce((s,v)=>s+v,0),maximum),optimum));
  // The proposed primal distribution picks a uniformly random subset of x
  // sites for X, the rest for Z. Verify every vertex has sufficient marginal.
  const choices=n===1?[[0,fraction(1,2)],[1,fraction(1,2)]]:
    n%2?[[m+1,fraction(1)]]:[[m,fraction(m+1,2*m+1)],[m+1,fraction(m,2*m+1)]];
  let hits=0;
  for(const w of words) {
    const h=w.kind==='XX'?2:w.x?1:0,l=w.z?1:0;
    let prob=fraction(0);
    for(const [x,r] of choices) {
      prob=add(prob,mul(r,fraction(falling(x,h)*falling(n-x,l),falling(n,h+l))));
    }
    assert.ok(prob[0]*optimum[0]>=prob[1]*optimum[1]);
    if(prob[0]*optimum[0]===prob[1]*optimum[1])hits++;
  }
  assert.ok(hits>0);
  return {n,vertices:words.length,maximalFamilies:families,dualMax:maximum,chi:optimum.map(String).join('/')};
}
const small=Array.from({length:7},(_,i)=>examine(i+1));
// General even-n bound: 2m*(f(m)-f(s))=(2m-1)(s-m)(s-m-1).
// Compare the three coefficients in s, as polynomials in m (ascending).
const sum=(a,b)=>{const v=Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));while(v.length>1&&!v.at(-1))v.pop();return v;};
const product=(a,b)=>a.reduce((v,x,i)=>sum(v,[...Array(i).fill(0),...b.map(y=>x*y)]),[0]);
assert.deepEqual(product([-1,2],[0,1,1]),[0,-1,1,2]);
assert.deepEqual(product([-1,2],[-1,-2]),[1,0,-4]);
assert.deepEqual(product([-1,2],[1]),[-1,2]);
// The prime-valuation matrix for reciprocal p=(1,27,56)/84.
const A=[[2,1,1],[2,-2,1],[-1,1,0]],counts=[1,27,56];
const det=([u,v,w])=>u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]);
assert.equal(det(A),-3);
assert.deepEqual([0,1,2].map(j=>A.reduce((t,row,i)=>t+counts[i]*row[j],0)),[0,3,28]);
const B=3n**3n*7n**28n;
assert.equal(84n**84n,B*27n**27n*56n**56n);
// For fixed k=1, centred sampling beats iid strictly, checked at a finite N.
const block=10;const numerator=counts.reduce((v,h)=>v*falling(block*h,h),1n);
assert.ok(numerator*B>falling(84*block,84));
console.log(JSON.stringify({status:'PASS',small,integerBase:B.toString(),valuationDeterminant:-3,proofScope:'Exact finite cases and algebraic identities; all copy numbers and all thresholds in the specified sequence follow from the analytic proofs.'},null,2));
