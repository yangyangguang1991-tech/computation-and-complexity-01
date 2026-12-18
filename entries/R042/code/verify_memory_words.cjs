"use strict";
// An independent string-based construction and direct finite certificates.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const crypto = require("node:crypto");
const mod = (x,n) => ((x%n)+n)%n;
const data = JSON.parse(fs.readFileSync(path.join(__dirname,"memory_clocks.json"),"utf8").replace(/^\uFEFF/,""));

function checkWord(w,q,d,k) {
  const n=q**d, m=n/q;
  assert.equal(w.length,n);
  assert(w.every(x => Number.isInteger(x) && x>=0 && x<q));
  for(let j=0;j<m;j++) assert.equal(new Set(Array.from({length:q},(_,i)=>w[j+i*m])).size,q);
  function different(length) {
    const codes=new Set();
    for(let s=0;s<n;s++) {
      let code=0;
      for(let i=0;i<length;i++) code=q*code+w[(i+s)%n];
      codes.add(code);
    }
    return codes.size;
  }
  assert.equal(different(k),n);
  if(k>1) assert(different(k-1)<n);
}

function patterns(a,b) {
  const L=a.length;
  return Array.from({length:L+1},(_,k)=>a.substring(L-k)+"?"+b.substring(0,L-k));
}
function compatible(s,t) {
  return [...s].every((x,i)=>x==="?" || t[i]==="?" || x===t[i]);
}
function certificate(names,returnLetters) {
  const [a,b,c,d]=names, L=a.length;
  assert.equal(new Set(names).size,4);
  const holes=[...patterns(a,b),...patterns(c,d)];
  for(let i=0;i<holes.length;i++) for(let j=0;j<i;j++) assert(!compatible(holes[i],holes[j]));
  const back=[], input=b+returnLetters;
  for(let i=0;i<returnLetters.length;i++) {
    const word=input.slice(i,i+L+1);
    assert(holes.every(h=>!compatible(h,word)));
    back.push(word);
  }
  assert.equal(new Set(back).size,back.length);
  assert.equal(input.slice(-L),a);
  return {holes,back};
}
function independent(q,names,letters) {
  const [a,b,c,d]=names, L=a.length, {holes,back}=certificate(names,letters);
  const nodes=Array.from({length:q**L},(_,i)=>i.toString(q).padStart(L,"0"));
  const graph=new Map(nodes.map(s=>[s,[]]));
  for(const s of nodes) for(let digit=q-1;digit>=0;digit--) {
    const e=s+digit;
    if(holes.some(h=>compatible(e,h)) || back.includes(e)) continue;
    graph.get(s).push({from:s,to:e.slice(1),shift:Number(e[0])});
  }
  const points=[[a,b],[c,d]];
  const special=points.map(([from,to],family)=>Array.from({length:q},(_,index)=>({from,to,family,index})));
  for(const e of special.flat()) if(e!==special[0][0]) graph.get(e.from).push(e);
  let todo=[nodes[0]];
  const seen=new Set(todo), layers=[];
  while(todo.length) {
    layers.push(todo.length);
    const next=[];
    for(const s of todo) for(const e of graph.get(s)) if(!seen.has(e.to)) {
      seen.add(e.to);next.push(e.to);
    }
    todo=next;
  }
  assert.equal(seen.size,nodes.length);
  const stack=[{to:a}], reverse=[];
  while(stack.length) {
    const out=graph.get(stack.at(-1).to);
    if(out.length) stack.push(out.pop());
    else reverse.push(stack.pop());
  }
  reverse.pop();
  const tour=[special[0][0],...back.map(e=>({from:e.slice(0,-1),to:e.slice(1),shift:Number(e[0])})),...reverse.reverse()];
  const constants=Array.from({length:q},(_,i)=>i);
  function evaluate(initial,record) {
    let x=initial, node=a;
    for(const e of tour) {
      assert.equal(node,e.from);node=e.to;
      if(record) record.push(x);
      if(e.family===undefined) {x=(x+e.shift)%q;continue;}
      let y=x;
      for(const ch of e.from) {y=(y+Number(ch))%q;if(record) record.push(y);}
      x=mod((e.family===0?constants[e.index]:e.index)-x,q);
    }
    assert.equal(node,a);
    return x;
  }
  let tries=0;
  function choose(i) {
    if(i===q) {tries++;return evaluate(0,null)===1;}
    for(let j=i;j<q;j++) {
      [constants[i],constants[j]]=[constants[j],constants[i]];
      if(choose(i+1)) return true;
      [constants[i],constants[j]]=[constants[j],constants[i]];
    }
    return false;
  }
  assert(choose(0));
  let x=0;const word=[];
  for(let j=0;j<q;j++) x=evaluate(x,word);
  assert.equal(x,0);
  checkWord(word,q,L+2,L+2);
  return {q,depth:L+2,layers,assignments_tried:tries,
    alternate_word_sha256:crypto.createHash("sha256").update(Buffer.from(word)).digest("hex")};
}

function ternaryObstruction() {
  let viable=0, disjoint=0, candidates=0;
  for(let bits=0;bits<512;bits++) {
    const a=Array.from({length:9},(_,i)=>(bits>>i)&1);
    const changes=k=>a.filter((x,i)=>x!==a[(i+k)%9]).length;
    if(changes(1)!==6 || changes(2)!==6) continue;
    viable++;
    const r=a.map((x,i)=>x===a[(i+1)%9]?1:-1);
    const pairs=new Map();
    for(let i=0;i<9;i++) {
      const key=r[i]+","+r[(i+1)%9];
      pairs.set(key,(pairs.get(key)||0)+1);
    }
    assert.deepEqual([...pairs.values()].sort(),[3,3,3]);
    assert(!pairs.has("1,1"));
  }
  function triples(axis) {
    const lines=[];
    for(let u=0;u<3;u++) for(let v=0;v<3;v++){
      let mask=0;
      for(let w=0;w<3;w++){
        const digits=axis===0?[w,u,v]:axis===1?[u,w,v]:[u,v,w];
        mask |= 1<<(9*digits[0]+3*digits[1]+digits[2]);
      }
      lines.push(mask);
    }
    const out=[];
    for(let i=0;i<9;i++) for(let j=0;j<i;j++) for(let k=0;k<j;k++) out.push(lines[i]|lines[j]|lines[k]);
    return out;
  }
  const [xs,ys,zs]=[0,1,2].map(triples);
  for(const x of xs) for(const y of ys) for(const z of zs) {
    candidates++;
    if(!(x&y) && !(x&z) && !(y&z)) disjoint++;
  }
  assert.equal(candidates,84**3);
  assert.equal(disjoint,0);
  return {possible_sign_sequences:viable,axis_triples_examined:candidates,disjoint_tilings:disjoint};
}

function starCycles() {
  let cases=0;
  for(let q=5;q<=501;q+=2) {
    const rows=Array.from({length:3},()=>Array.from({length:q},(_,i)=>i));
    for(let i=0;i<q;i++) {
      const j=(i+1)%q, r=i===q-1?2:i%2;
      rows[r][i]=j;rows[r][j]=i;
    }
    const P=x=>rows[2][rows[1][rows[0][x]]];
    const expected=[0,1,2,3].flatMap(r=>{
      const xs=Array.from({length:q},(_,i)=>i).filter(i=>i%4===r);
      return r%2?xs.reverse():xs;
    });
    assert(expected.every((v,i)=>(P(mod(P(v)-2,q))+2)%q===expected[(i+1)%q]));
    cases++;
  }
  return cases;
}

function allTernaryPhases() {
  const w=Array.from({length:5},(_,j)=>data["3^"+(j+1)].word);
  const n=243, phases=[0,0,0,0,0], stamp=new Int32Array(n);
  let time=0;
  function visit(i) {
    if(i<4) {
      for(let s=0;s<w[i].length;s++){phases[i]=s;visit(i+1);}
      return;
    }
    time++;
    for(let j=0;j<n;j++) {
      let code=0;
      for(let k=0;k<5;k++) code=3*code+w[k][(j+phases[k])%w[k].length];
      assert.notEqual(stamp[code],time);
      stamp[code]=time;
    }
  }
  visit(0);
  assert.equal(time,59049);
  return time;
}

const required=["2^3","3^1","3^2","3^3","3^4","3^5","3^6","5^3","5^4","7^3","9^3"];
assert.deepEqual(Object.keys(data).sort(),required.sort());
for(const [key,row] of Object.entries(data)) {
  const [q,d]=key.split("^").map(Number);
  const cost=q===2 && d>=3 || q===3 && (d===2 || d===3)?d+1:d;
  assert.equal(row.q,q);assert.equal(row.depth,d);assert.equal(row.memory,cost);
  checkWord(row.word,q,d,cost);
}
const checkedSizes=[];
for(const L of [...Array.from({length:22},(_,i)=>i+4),32,48,64]) {
  const names=["0010","0110","0111","1001"].map((s,i)=>i%2?s.padEnd(L,"0"):s.padStart(L,"0"));
  certificate(names,L===4?"00010":"010");
  checkedSizes.push(L);
}
console.log(JSON.stringify({read_exact_words:required.length,
  independent_constructions:[independent(3,["001","002","021","102"],"001"),
                             independent(5,["01","02","03","04"],"01"),
                             independent(3,["0010","0110","0111","1001"],"00010")],
  extended_template_lengths:checkedSizes,ternary_three:ternaryObstruction(),
  star_cycle_sizes:starCycles(),five_site_phase_combinations:allTernaryPhases()},null,2));
