// Independent finite search. Node.js, no dependencies. Run node four-site.cjs.
// The low and high bits at a site are its X and Z labels modulo phases.
'use strict';
const assert=require('node:assert/strict');
const P=[], idx=new Int32Array(65536);idx.fill(-1);
const par=new Uint8Array(256),rev=new Uint8Array(256),weights=new Uint8Array(256);
for(let a=0;a<256;a++){
  par[a]=par[a>>>1]^(a&1);rev[a]=((a&85)<<1)|((a&170)>>>1);
  let w=1;
  for(let j=0;j<8;j+=2)if(!(a&(3<<j)))w*=3;
  weights[a]=w;
}
function bracket(a,b){return par[rev[a]&b];}
for(let a=1;a<256;a++)for(let b=a+1;b<256;b++){
  const c=a^b;
  if(c>b && bracket(a,b)){
    for(let x of [a,b,c])for(let y of [a,b,c])if(x!==y)idx[x*256+y]=P.length;
    P.push([a,b,c]);
  }
}
const R=P.length;
assert.equal(R,5440);
function lift(f){
  return Uint16Array.from(P,([x,y])=>{
    let i=idx[256*f(x)+f(y)];
    assert(i>=0);return i;
  });
}
function rotate(x,g){return bracket(x,g)?x^g:x;}
const frame=[];
for(let j=0;j<4;j++){
  frame.push(idx[256*(1<<(2*j))+(2<<(2*j))]);
}
const gate=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)gate.push({near:j===i+1,mask:(a<<(2*i))|(b<<(2*j))});
function key(a,b,c,d){
  let t;
  if(b<a){t=a;a=b;b=t;}
  if(d<c){t=c;c=d;d=t;}
  if(c<a){t=c;c=a;a=t;}
  if(d<b){t=d;d=b;b=t;}
  if(c<b){t=b;b=c;c=t;}
  return ((a*R+b)*R+c)*R+d;
}
function decode(x){
  let d=x%R;x=(x-d)/R;
  let c=x%R;x=(x-c)/R;
  let b=x%R;
  return [(x-b)/R,b,c,d];
}
function score(a,b,c,d){
  let sum=0;
  const A=P[a],B=P[b],C=P[c],D=P[d];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
    let v=A[i]^B[j]^C[k];
    sum+=weights[v^D[0]]+weights[v^D[1]]+weights[v^D[2]];
  }
  return sum;
}
const cols=lift(x=>rotate(rotate(x,170),85));
const dual=key(...frame.map(t=>cols[t]));
const group=[];
for(let j=0;j<4;j++)for(let x=1;x<=2;x++)group.push(lift(v=>rotate(v,x<<(2*j))));
for(let j=0;j<6;j+=2)group.push(lift(v=>{const diff=((v>>j)^(v>>(j+2)))&3;return v^(diff<<j)^(diff<<(j+2));}));
function orbit(k){
  const set=new Set([k]);
  for(let u of set){
    const [a,b,c,d]=decode(u);
    for(let m of group)set.add(key(m[a],m[b],m[c],m[d]));
  }
  return set;
}
const spec=orbit(dual);
assert.equal(spec.size,648);
function search(chain){
  const moves=gate.filter(g=>!chain||g.near).map(g=>lift(x=>rotate(x,g.mask)));
  const N=1523200,cap=1<<22;
  const table=new Float64Array(cap),q=new Float64Array(N);
  let n=0;
  function insert(x){
    let h=(Math.imul(x,0x45d9f3b)^Math.imul((x/4294967296)|0,0x9e3779b9))&(cap-1);
    while(table[h]!==0&&table[h]!==x)h=(h+1)&(cap-1);
    if(table[h]===0){table[h]=x;q[n++]=x;}
  }
  insert(key(...frame));
  let layers=[],head=0;const good=new Map();
  while(head<n){
    const stop=n,start=head;
    let peak=0,optimal=0;
    while(head<stop){
      const x=q[head++], d=x%R, y=(x-d)/R,c=y%R,z=(y-c)/R,b=z%R,a=(z-b)/R;
      let s=score(a,b,c,d);
      if(s>peak)peak=s;
      if(s===449){optimal++;good.set(x,layers.length);}
      for(let k=0;k<moves.length;k++){
        let m=moves[k];
        insert(key(m[a],m[b],m[c],m[d]));
      }
    }
    layers.push([stop-start,peak,optimal]);
  }
  assert.equal(n,N);assert.equal(good.size,4536);
  assert.equal(Math.max(...layers.map(v=>v[1])),449);
  const second=orbit([...good.keys()].find(v=>!spec.has(v)));
  assert.equal(second.size,3888);
  for(let k of spec){assert(!second.has(k));assert(good.has(k));}
  for(let k of second)assert(good.has(k));
  let cost=g=>Math.min(...Array.from(g,v=>good.get(v)));
  let opt=[cost(spec),cost(second)];
  assert.deepEqual(opt,chain?[8,7]:[6,6]);
  if(chain)assert.deepEqual(layers.map(x=>x[2]).slice(7).filter(Boolean),[1296,3240]);
  return {edges:chain?3:6,layers,reachable:n,optimal:good.size,orbitMinima:opt,dualAxisDistance:good.get(dual)};
}
console.log(JSON.stringify({planes:R,orbits:[648,3888],fields:['states','peak','optimal'],complete:search(false),path:search(true)}));
