/* Verify the complete proposed cover by a different exact construction.
 * Node.js 18+. This program uses the proposed boxes and polynomial indexes.
 * It recomputes every sign from Fourier products or a three-cycle determinant.
 */
'use strict';
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const receiptPath = path.join(__dirname, 'horizon_optimum_checks.json');
const receipt = JSON.parse(fs.readFileSync(receiptPath,'utf8').replace(/^\uFEFF/,''));
const num = a => [BigInt(a),0n,0n];
const root = [0n,1n,0n];
const add = (a,b) => [a[0]+b[0],a[1]+b[1],a[2]+b[2]];
const sub = (a,b) => [a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const scale = (a,n) => a.map(k=>k*BigInt(n));
function mul([a,b,c],[d,e,f]) {
  return [a*d+5n*(b*f+c*e), a*e+b*d+5n*c*f, a*f+b*e+c*d];
}
function choose(n,k) {
  let result=1n;
  for (let j=1;j<=k;j++) result=result*BigInt(n-j+1)/BigInt(j);
  return result;
}
const bounds=new Map();
function isolate(bits) {
  if (bounds.has(bits)) return bounds.get(bits);
  const den=1n<<BigInt(bits);
  let a=den,b=2n*den;
  while (b-a>1n) {
    const m=(a+b)>>1n;
    if (m**3n<5n*den**3n) a=m; else b=m;
  }
  assert(a**3n<5n*den**3n && 5n*den**3n<b**3n);
  bounds.set(bits,[a,b,den]);
  return [a,b,den];
}
function sign([a,b,c]) {
  if (b===0n && c===0n) return a>0n?1:a<0n?-1:0;
  for (let bits=80;;bits*=2) {
    const [lo,hi,d]=isolate(bits);
    const lower=a*d*d+b*(b>=0n?lo:hi)*d+c*(c>=0n?lo:hi)**2n;
    const upper=a*d*d+b*(b>=0n?hi:lo)*d+c*(c>=0n?hi:lo)**2n;
    if (lower>0n) return 1;
    if (upper<0n) return -1;
  }
}

// Multilinear interpolation is unnecessary: invert each ordinary Bernstein
// evaluation matrix by integer minors. Each row of adj(M) M is det(M) e_i.
function det(input) {
  const a=input.map(row=>row.slice());
  let previous=1n, orientation=1n;
  for (let k=0;k<a.length-1;k++) {
    let pivot=k;
    while (pivot<a.length && a[pivot][k]===0n) pivot++;
    if (pivot===a.length) return 0n;
    if (pivot!==k) { [a[pivot],a[k]]=[a[k],a[pivot]]; orientation=-orientation; }
    for (let i=k+1;i<a.length;i++) for (let j=k+1;j<a.length;j++) {
      const numerator=a[k][k]*a[i][j]-a[i][k]*a[k][j];
      assert(numerator%previous===0n);
      a[i][j]=numerator/previous;
    }
    previous=a[k][k];
  }
  return orientation*a.at(-1).at(-1);
}
const range=n=>Array.from({length:n},(_,j)=>j);
const transforms=new Map();
function inverseEvaluation(n) {
  if (transforms.has(n)) return transforms.get(n);
  const ids=range(n+1);
  const matrix=ids.map(i=>ids.map(k=>choose(n,k)*BigInt(i)**BigInt(k)*BigInt(n-i)**BigInt(n-k)));
  const denominator=det(matrix);
  assert(denominator>0n);
  const inverse=ids.map(i=>ids.map(j=>{
    const minor=matrix.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i));
    return det(minor)*((i+j)%2?-1n:1n);
  }));
  for (const i of ids) for (const j of ids) {
    assert.equal(ids.reduce((v,k)=>v+inverse[i][k]*matrix[k][j],0n),i===j?denominator:0n);
  }
  transforms.set(n,inverse);
  return inverse;
}
function coefficients(sample,dimensions,n) {
  let vals=sample;
  const row=inverseEvaluation(n), width=n+1;
  for (let ax=0;ax<dimensions;ax++) {
    const stride=width**(dimensions-1-ax), result=Array(vals.length);
    for (let block=0;block<vals.length;block+=stride*width) {
      for (let j=0;j<stride;j++) for (let out=0;out<width;out++) {
        const v=[0n,0n,0n];
        for (let k=0;k<width;k++) {
          const w=row[out][k], t=vals[block+j+stride*k];
          for (let l=0;l<3;l++) v[l]+=w*t[l];
        }
        result[block+j+stride*out]=v;
      }
    }
    vals=result;
  }
  return vals;
}

function omegaMul([a,b],[c,d]) {
  return [a*c-b*d,a*d+b*c-b*d];  // omega^2 = -1-omega
}
function spectra(kind,[i,d]) {
  const [a,b,c]=kind==='hold'?[d-i,i,0n]:[0n,i,d-i];
  return [[d,0n],[a-c,b-c],[a-b,c-b]];
}
function edgeTaylor(kinds,grid,h) {
  const left=spectra(kinds[0],grid[0]), right=spectra(kinds[1],grid[1]);
  const d=grid[0][1]*grid[1][1];
  let polynomial=[[1n,0n]];
  for (const l of left) for (const r of right) {
    const ev=omegaMul(l,r).map(v=>-2n*v);
    const next=Array.from({length:polynomial.length+1},()=>[0n,0n]);
    polynomial.forEach((a,k)=>{
      const t=omegaMul(a,ev);
      for (let j=0;j<2;j++) { next[k][j]+=t[j]; next[k+1][j]+=a[j]; }
    });
    polynomial=next;
  }
  const answer=[0n,0n,0n];
  for (let j=h;j<=8;j++) {
    const [a,b]=polynomial[j+1];
    assert.equal(b,0n);
    assert.equal(BigInt(j+1)*a%9n,0n);
    const e=j-h;
    answer[e%3]-=BigInt(j+1)*a/9n*choose(j,h)*d**BigInt(e)*5n**BigInt(Math.floor(e/3));
  }
  return answer;
}

function mixed(band,[[i,di],[j,dj],[q,dq]]) {
  // Boundary kernel h*I+(1-h)*C, h=13*i/(15*di).
  const den=15n*di, hold=13n*i, move=den-hold;
  const t=band===1
    ? add(num(-3n*dj),scale(add(root,num(1)),j))
    : add(scale(sub(root,num(2)),dj),scale(add(root,num(1)),2n*j));
  const c=scale(root,3n*dj);
  const span=band===1?add(num(6n*dj),scale(t,2)):sub(c,t);
  const a=add(scale(t,dq),scale(span,q)), b=sub(scale(t,dq),scale(span,q));
  const cy=scale(c,dq);
  function term(y) {
    const h=sub(scale(cy,den),scale(y,hold)), k=scale(y,move);
    const n=mul(h,h), v=add(add(n,mul(h,k)),mul(k,k));
    // The log derivative of (c-hold*x)^3-(move*x)^3.
    return {n,v,m:mul(scale(sub(cy,y),den),v)};
  }
  const one=term(num(6n*dj*dq)), x=term(a), y=term(b);
  if (band===1) return add(add(scale(mul(one.n,mul(x.m,y.m)),-2),
    scale(mul(x.n,mul(one.m,y.m)),-3)), scale(mul(y.n,mul(one.m,x.m)),-1));
  const et=scale(sub(c,t),den*dq);
  return add(add(scale(mul(one.n,mul(et,mul(x.v,y.v))),-2n*(dq*dq-q*q)),
    scale(mul(x.n,mul(one.m,y.v)),-3n*(dq+q)*dq)),
    scale(mul(y.n,mul(one.m,x.v)),-(dq-q)*dq));
}

function indices(dimensions,n) {
  let list=[[]];
  for (let ax=0;ax<dimensions;ax++) list=list.flatMap(p=>range(n).map(j=>[...p,j]));
  return list;
}
function same(r,num,den=1n) {
  return r!==null && r[0]*den===num*r[1];
}
function admissibleFace(name,p) {
  if (name==='mixed1') return same(p[0],0n) && same(p[1],0n);
  if (name==='mixed2') return false;
  const kinds=name.split('_');
  function clock(i) {return same(p[i],1n) || (kinds[i]==='move' && same(p[i],0n));}
  return (clock(0) && same(p[1],1n,2n)) || (clock(1) && same(p[0],1n,2n));
}
function audit(name,result) {
  const band=name.startsWith('mixed')?Number(name.slice(-1)):0;
  const dim=band?3:2, n=band?6:8;
  const coords=indices(dim,n+1), faces=indices(dim,3);
  const leafMap=new Map(result.partition);
  assert.equal(leafMap.size,result.partition.length);
  let boxes=0, points=0, facesChecked=0;
  const gridMemo=new Map();
  function visit(code,box) {
    if (!leafMap.has(code)) {
      assert(code.length<24 && result.partition.some(([p])=>p.startsWith(code+'0'))
             && result.partition.some(([p])=>p.startsWith(code+'1')));
      const ax=code.length%dim;
      for (let k=0;k<2;k++) {
        const child=box.slice();
        child[ax]=[2n*box[ax][0]+BigInt(k),2n*box[ax][1]];
        visit(code+k,child);
      }
      return;
    }
    const h=leafMap.get(code);
    assert(Number.isInteger(h) && h>=0 && h<(band?1:8));
    const samples=coords.map(p=>{
      const grid=p.map((v,j)=>[BigInt(n)*box[j][0]+BigInt(v),BigInt(n)*box[j][1]]);
      const key=grid.flat().join('/')+'#'+h;
      if (!gridMemo.has(key)) gridMemo.set(key,band?mixed(band,grid):edgeTaylor(name.split('_'),grid,h));
      return gridMemo.get(key);
    });
    const s=coefficients(samples,dim,n).map(sign);
    assert(s.every(v=>v>=0),name+' negative control on '+code);
    for (const f of faces) {
      const positive=coords.some((p,k)=>s[k]>0 && p.every((v,i)=>f[i]===0 || v===(f[i]-1)*n));
      const fixed=f.map((t,j)=>t===0?null:[box[j][0]+BigInt(t-1),box[j][1]]);
      assert(positive || admissibleFace(name,fixed),name+' uncovered face on '+code);
      facesChecked++;
    }
    boxes++;
    points+=coords.length;
  }
  visit('',Array.from({length:dim},()=>[0n,1n]));
  assert.equal(boxes,leafMap.size); // Also rules out extraneous descendants.
  assert.equal(boxes,result.leaves);
  return {boxes,bernstein_coefficients:points,relative_faces:facesChecked};
}
const proofs={};
for (const name of ['hold_hold','hold_move','move_move']) proofs[name]=audit(name,receipt.edge_certificates[name]);
for (const band of [1,2]) proofs['mixed'+band]=audit('mixed'+band,receipt.mixed_certificates[band]);
console.log(JSON.stringify(proofs,null,2));
