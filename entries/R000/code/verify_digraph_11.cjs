'use strict';
const assert=require('node:assert/strict');
function binom(n,k) {let value=1n;for(let j=1;j<=k;j++)value=value*BigInt(n-j+1)/BigInt(j);return value;}
const middle=k=>binom(k,Math.floor(k/2));
const capacity=k=>2n*middle(k-1);
const range=n=>Array.from({length:n},(_,i)=>i);
function permutations(values) {
  if(!values.length)return [[]];
  return values.flatMap((v,i)=>permutations(values.filter((_,j)=>i!==j)).map(t=>[v,...t]));
}
function arcList(n) {return range(n).flatMap(u=>range(n).filter(v=>v!==u).map(v=>[u,v]));}
function allArcColorings(n,k) {
  const arcs=arcList(n), colors=[],hist={};
  const perms=permutations(range(n)).map(p=>arcs.map(([u,v])=>arcs.findIndex(([x,y])=>x===p[u]&&y===p[v])));
  const conflicts=arcs.map(([u,v],i)=>arcs.slice(0,i).flatMap(([x,y],j)=>(v===x&&u!==y)||(u===y&&v!==x)?[j]:[]));
  function visit(i) {
    if(i===arcs.length) {
      const stabilizer=perms.filter(p=>p.every((j,h)=>colors[h]===colors[j])).length;
      hist[stabilizer]=(hist[stabilizer]||0)+1;return;
    }
    for(let c=0;c<k;c++)if(!conflicts[i].some(j=>colors[j]===c)){colors[i]=c;visit(i+1);}
  }
  visit(0);return hist;
}
function middleCodes(k) {
  const result=[];
  for(let mask=0;mask<2**k;mask++)if(mask.toString(2).split('1').length-1===Math.floor(k/2))result.push(mask);
  return result;
}
function coloring(n) {
  let k=1;while(capacity(k)<BigInt(n))k++;
  if(n===2||n===4)k++; // optimal distinguishing exceptions
  const paired=middle(k)<BigInt(n);
  const codes=middleCodes(paired?k-1:k).slice(0,paired?Math.ceil(n/2):n);
  const group=i=>paired?Math.floor(i/2):i;
  const normal=(a,b)=>range(k).filter(c=>((codes[a]>>c)&1)&&!((codes[b]>>c)&1));
  const color=range(n).map(u=>range(n).map(v=>u===v?-1:group(u)===group(v)?k-1:normal(group(u),group(v))[0]));
  if(paired)for(let a=0;2*a+1<n;a++){
    const b=codes.findIndex((_,j)=>j!==a && normal(j,a).length>1);assert.ok(b>=0);
    const second=normal(b,a)[1];
    for(const u of range(n).filter(i=>group(i)===b))color[u][2*a+1]=second;
  }
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)for(let l=0;l<n;l++)if(l!==i&&l!==j)assert.notEqual(color[i][j],color[j][l]);
  if(n<=8)for(const p of permutations(range(n)))if(p.some((j,i)=>i!==j))
    assert.ok(arcList(n).some(([u,v])=>color[u][v]!==color[p[u]][p[v]]));
  // For larger inputs verify a structural distinguishing certificate.
  for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(color[i][j]===color[j][i])assert.ok(paired&&group(i)===group(j));
  if(paired)for(let i=0;i+1<n;i+=2)assert.ok(codes.some((_,j)=>j!==group(i)&&
    range(n).filter(v=>group(v)===j).every(v=>color[v][i]!==color[v][i+1]&&color[v][i]===color[2*j][i]&&color[v][i+1]===color[2*j][i+1])));
  return {n,k,paired,color};
}
const q4=range(5).map(r=>Number(BigInt(r+1)*middle(4-r)));
assert.deepEqual(q4,[6,6,6,4,5]);
for(let k=3;k<=128;k++) {
  let max=0n;
  for(let r=0;r<=k;r++){const z=BigInt(r+1)*middle(k-r);if(z>max)max=z;}
  assert.equal(max,capacity(k));
}
const hist=allArcColorings(4,3);assert.deepEqual(hist,{4:24});assert.deepEqual(allArcColorings(3,2),{});
const examples=[2,3,4,5,6,7,8,11,12,13,24,35,36,40,41,71].map(coloring);
const e8=examples.find(e=>e.n===8);assert.equal(e8.k,5);
console.log(JSON.stringify({status:'PASS',fourColorBoundsByPairedColorCount:q4,
 labeledThreeColorK4AutomorphismCounts:hist,integerMaximaCheckedThrough:128,
 conjecture11AtEight:{left:5,right:4,distinguishingColorMatrix:e8.color},
 finiteConstructions:examples.map(({n,k,paired})=>({n,k,paired})),
 scope:'Exhaustion is used for the K4 distinguishing exception; the all-n lower bound is the permutation argument in the proof.'},null,2));
