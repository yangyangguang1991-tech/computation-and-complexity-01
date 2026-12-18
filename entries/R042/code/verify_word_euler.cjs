"use strict";
// Independent Euler-tour, cyclic-history, and phase checks. No Python routines are called.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const read = name => JSON.parse(fs.readFileSync(path.join(__dirname, name),"utf8").replace(/^\uFEFF/,""));
const mod = (x,n) => ((x%n)+n)%n;

function allSubwords(w,q,k) {
  const set = new Set();
  for(let i=0;i<w.length;i++) {
    let value = 0;
    for(let j=0;j<k;j++) value=value*q+w[(i+j)%w.length];
    set.add(value);
  }
  return set.size;
}
function span(w,q) {
  for(let i=1;i<=w.length;i++) if(allSubwords(w,q,i)===w.length) return i;
  throw Error("imprimitive word");
}
function columns(w,q) {
  const m=w.length/q;
  return Array.from({length:m},(_,s)=>new Set(Array.from({length:q},(_,j)=>w[s+j*m])).size).every(n=>n===q);
}

function eulerCounts(q,d) {
  const n=q**d, base=n/q, count={necklaces:0,perfect:0,nonzero_bands:{}};
  const used=new Uint8Array(n), w=Array(n).fill(0);
  used[0]=1; // Root at the unique all-zero d-window, eliminating rotations.
  function visit(length, suffix) {
    if(length===n) {
      const tail=[];
      for(let t=0;t<d-1;t++) {
        const edge=q*suffix+w[t];
        if(used[edge] || tail.includes(edge)) return;
        tail.push(edge);
        suffix=edge%base;
      }
      count.necklaces++;
      if(columns(w,q)) count.perfect++;
      if(q===4) {
        const bands=[];
        for(let step=2;step<=16;step*=2) {
          // Reduction of each integral mask polynomial modulo X^(step/2)+1.
          const h=step/2;
          const coeff=Array.from({length:q},()=>Array(h).fill(0));
          for(let t=0;t<n;t++) coeff[w[t]][t%h]+=(Math.floor(t/h)%2===0?1:-1);
          if(coeff.some(row=>row.some(x=>x!==0))) bands.push(Math.log2(step));
        }
        const key=bands.join(",");
        count.nonzero_bands[key]=(count.nonzero_bands[key]||0)+1;
      }
      return;
    }
    for(let a=0;a<q;a++) {
      const edge=q*suffix+a;
      if(used[edge]) continue;
      used[edge]=1;w[length]=a;
      visit(length+1,edge%base);
      used[edge]=0;
    }
  }
  visit(d,0);
  return count;
}

function binaryFamilies() {
  const result=[];
  for(let d=1;d<=5;d++) {
    const m=2**(d-1), histogram={};
    for(let mask=0;mask<2**m;mask++) {
      const a=Array.from({length:m},(_,j)=>(mask>>j)&1);
      const w=[...a,...a.map(x=>1-x)];
      const k=span(w,2);
      histogram[k]=(histogram[k]||0)+1;
      let state=Uint8Array.from(w);
      for(let t=1;t<=m+1;t++) {
        state=Uint8Array.from(state, (x,j)=>x^state[(j+1)%w.length]);
        if(t===m) assert(state.every(x=>x===1));
        if(t===m+1) assert(state.every(x=>x===0));
      }
    }
    assert.equal(Math.min(...Object.keys(histogram).map(Number)),d<3?d:d+1);
    result.push({depth:d,words:2**m,history_histogram:histogram});
  }
  return result;
}

function fkm(q,k) {
  const a=Array(k+1).fill(0), out=[];
  function visit(t,p) {
    if(t>k) {
      if(k%p===0) out.push(...a.slice(1,p+1));
      return;
    }
    a[t]=a[t-p];visit(t+1,p);
    for(let j=a[t-p]+1;j<q;j++) {a[t]=j;visit(t+1,t);}
  }
  visit(1,1);return out;
}

function modifiedLifts() {
  let instances=0;
  for(const [p,maxD] of [[2,12],[3,6],[5,4],[7,3]]) for(let d=2;d<=maxD;d++){
    if(p===2 && d===2) continue;
    const s=d-1;
    const raw=fkm(p,s), size=raw.length;
    assert.equal(allSubwords(raw,p,s),size);
    const start=a=>raw.findIndex((_,i)=>Array.from({length:s},(_,j)=>raw[(i+j)%size]).every(x=>x===a));
    const zero=start(0), one=start(1), z=[];
    for(let i=0;i<size;i++) {
      if(i!==zero) z.push(raw[i]);
      if(i===one) z.push(1);
    }
    assert.equal(z.length,size);
    assert.equal(z.reduce((x,y)=>x+y,0)%p,1);
    let x=0;const w=[];
    for(let a=0;a<p;a++)for(const y of z) {w.push(x);x=(x+y)%p;}
    assert.equal(allSubwords(w,p,d+1),p**d);
    assert(allSubwords(w,p,d)<p**d && columns(w,p));
    instances++;
  }
  return instances;
}

function checkParityProof() {
  function permutations(values) {
    if (values.length === 0) return [[]];
    return values.flatMap(x => permutations(values.filter(y => y !== x)).map(t => [x, ...t]));
  }
  function sign(row) {
    let parity = 0;
    for (let i = 0; i < row.length; i++) {
      for (let j = i + 1; j < row.length; j++) if (row[i] > row[j]) parity ^= 1;
    }
    return parity ? -1 : 1;
  }
  function checkLatin(q) {
    const symbols = Array.from({length:q}, (_,i) => i);
    const choices = permutations(symbols);
    let total = 0;
    function extend(rows) {
      if (rows.length === q) {
        const product = symbols.map(x => rows.reduce((a,row) => row[a], x));
        if (q === 4) assert.equal(sign(product), 1);
        else assert(product.some((x,i) => x === i));
        total++;
        return;
      }
      for (const row of choices) {
        if (rows.every(previous => row.every((x,i) => x !== previous[i]))) extend([...rows,row]);
      }
    }
    extend(q === 4 ? [symbols] : []);
    return total;
  }
  const counts = [checkLatin(3),checkLatin(4)];
  assert.deepEqual(counts,[12,24]);
  const bits = [0,0,1,1];
  for (let a=0; a<4; a++) for (let b=0; b<4; b++) {
    const pairs = new Set(bits.map((_,i) => 2*bits[(i+a)%4]+bits[(i+b)%4]));
    assert.equal(pairs.size === 4, (a+b)%2 === 1);
  }
  return {all_ternary_latin_squares:counts[0], quaternary_identity_first:counts[1], rotation_pairs:16};
}

const primary=read("word_memory.json"), clocks=read("word_clocks.json");
const t2=eulerCounts(3,2),t3=eulerCounts(3,3),q4=eulerCounts(4,2);
assert.deepEqual([t2.necklaces,t3.necklaces,q4.necklaces],[24,373248,20736]);
assert.deepEqual([t2.perfect,t3.perfect,q4.perfect],[0,0,0]);
assert.deepEqual(q4.nonzero_bands,primary.quaternary.band_counts);
assert.equal(t3.perfect,primary.ternary_columns[1].valid);
let phases=0;
const schedule=clocks.ternary_four.words;
assert.equal(span(schedule["4"],3),4);
assert(columns(schedule["4"],3));
for(let a=0;a<3;a++) for(let b=0;b<9;b++) for(let c=0;c<27;c++){
  const set = new Set();
  for(let t=0;t<81;t++) set.add(27*schedule["1"][(t+a)%3]+9*schedule["2"][(t+b)%9]
      +3*schedule["3"][(t+c)%27]+schedule["4"][t]);
  assert.equal(set.size,81);
  phases++;
}
for(const [qText,v] of Object.entries(clocks)) {
  if(qText==="ternary_four")continue;
  const q=Number(qText),w=v.slow_word;
  assert.equal(span(w,q),q===3||q===4?3:2);
  assert(columns(w,q));
  for(let d=0;d<q;d++) assert.equal(new Set(w.map((y,t)=>((t+d)%q)*q+y)).size,q*q);
}
for(const row of primary.rounding) {
  const c=BigInt(row.denominator),m=BigInt(row.replicas_sufficient_for_median_above_counting_limit);
  assert(2n*(c-1n)**m<c**m && 2n*(c-1n)**(m-1n)>=c**(m-1n));
}
const ternaryDeadline=81n;
const gapDenominator=ternaryDeadline**3n+4n*ternaryDeadline*4n;
const gapCopies=369265n;
const priorFailureFactor=(gapDenominator-1n)**(gapCopies-1n);
const priorScale=gapDenominator**(gapCopies-1n);
assert(2n*priorFailureFactor>=priorScale);
assert(2n*priorFailureFactor*(gapDenominator-1n)<priorScale*gapDenominator);

console.log(JSON.stringify({least_ternary_four_copies_from_gap:Number(gapCopies),ternary_order_two:t2,ternary_order_three:t3,quaternary_order_two:q4,
  exhaustive_binary_families:binaryFamilies(),alternative_constructions:modifiedLifts(), analytic_exception_checks:checkParityProof(),
  ternary_four_relative_phases:phases},null,2));

