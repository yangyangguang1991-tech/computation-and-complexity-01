"use strict";
// Verify the exported schedules directly, with no reliance on factor, Fourier, or divisor tests.
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");
function load(name) {
  return JSON.parse(fs.readFileSync(path.join(__dirname, name), "utf8").replace(/^\uFEFF/, ""));
}
function gcd(a,b) {
  while (b) [a,b]=[b,a%b];
  return a;
}
function validateSchedule(alphabets,words) {
  const n=alphabets.reduce((a,b)=>a*b,1);
  for (const [i,w] of words.entries()) {
    assert(w.length>0 && n%w.length===0);
    assert(w.every(v=>Number.isInteger(v) && v>=0 && v<alphabets[i]));
  }
  const shifts=[], timestamps=new Uint32Array(n);
  let orbits=0;
  function sweep(i,period) {
    if (i<words.length) {
      const size=words[i].length;
      const g=gcd(period,size);
      for (let a=0;a<g;a++) {
        shifts[i]=a;
        sweep(i+1,period/g*size);
      }
      return;
    }
    assert.equal(period,n);
    orbits++;
    for (let t=0;t<n;t++) {
      let key=0;
      for (let j=0;j<words.length;j++) {
        const w=words[j];
        key=key*alphabets[j]+w[(t+shifts[j])%w.length];
      }
      assert.notEqual(timestamps[key],orbits,"a joint setting was repeated");
      timestamps[key]=orbits;
    }
  }
  sweep(0,1);
  assert.equal(n*orbits,words.reduce((v,w)=>v*w.length,1));
  return {n, alphabets, orbits, checked:n*orbits};
}
function verifyNoStart(alphabets,words) {
  let classes=0;
  for (let i=0;i<words.length;i++) {
    const w=words[i];
    for (let symbol=0;symbol<alphabets[i];symbol++) {
      const hits=[];
      for (let t=0;t<900;t++) if (w[t%w.length]===symbol) hits.push(t);
      for (const p of [2,3,5]) assert(new Set(hits.map(t=>t%p)).size>1);
      classes++;
    }
  }
  return classes;
}
function verifyFactorization(data) {
  const {horizon:n, left, right, words}=data;
  assert.equal(n,900);
  assert.deepEqual([left.length,right.length],[30,30]);
  const sums=new Set(), differences=new Set();
  for (let i=0;i<left.length;i++) {
    for (let j=0;j<right.length;j++) {
      const t=(left[i]+right[j])%n;
      sums.add(t);
      differences.add((left[i]+n-right[j])%n);
      assert.deepEqual(words.map(w=>w[t]),[j,i]);
    }
  }
  assert.equal(sums.size,n);
  assert.equal(differences.size,n);
  return {distinct_sums:sums.size, distinct_differences:differences.size};
}
function parityClassifications(dims) {
  // Enumerate all pairwise intersecting subsets by extending cliques in increasing order.
  const points=[];
  for (let x=0;x<dims[0];x++) for (let y=0;y<dims[1];y++)
    for (let z=0;z<dims[2];z++) points.push([x,y,z]);
  const agree=(a,b)=>a.reduce((v,x,i)=>v+Number(x===b[i]),0);
  const tally={dims,nonempty:0,constant_axis:0,star:0,parity:0};
  function visit(chosen,pool) {
    for (let j=0;j<pool.length;j++) {
      const a=pool[j], family=[...chosen,a];
      tally.nonempty++;
      if ([0,1,2].some(i=>family.every(x=>x[i]===a[i]))) tally.constant_axis++;
      else if (points.some(c=>family.every(x=>agree(c,x)>=2))) tally.star++;
      else {
        const axes=[0,1,2].map(i=>[...new Set(family.map(x=>x[i]))]);
        assert(axes.every(s=>s.length===2));
        const parity=family.map(x=>x.reduce((v,t,i)=>v^axes[i].indexOf(t),0));
        assert.equal(family.length,4);
        assert.equal(new Set(parity).size,1);
        tally.parity++;
      }
      visit(family,pool.slice(j+1).filter(b=>agree(a,b)>0));
    }
  }
  visit([],points);
  return tally;
}
const witness=load("decoder_obstruction.json");
const ordinary=load("decoder_samples.json");
const split=[witness.words[0],...[2,3,5].map(p=>Array.from({length:p*p},(_,i)=>Math.floor(i/p)))];
const families=[[witness.alphabets,witness.words], [[30,2,3,5],split]];
const blocked=families.map(([abc,w])=>({...validateSchedule(abc,w),unforced_classes:verifyNoStart(abc,w)}));
const positive=validateSchedule(ordinary.alphabets,ordinary.words);
const check=ordinary.words.map((w,i)=>w[(317+ordinary.phases[i])%w.length]);
assert.deepEqual(ordinary.settings,check);
const grids=[[2,2,2],[2,3,3],[2,3,5],[3,3,3]].map(parityClassifications);
console.log(JSON.stringify({tiling:verifyFactorization(witness),blocked,positive,grids},null,2));
