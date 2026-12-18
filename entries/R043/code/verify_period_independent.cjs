"use strict";
// Direct sliding-window, exhaustive relative-phase and independent small-calendar checks.
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");
const certificates = JSON.parse(fs.readFileSync(path.join(__dirname,"period_optimal.json"),"utf8").replace(/^\uFEFF/,""));
const gcd = (a,b) => b ? gcd(b,a%b) : a;
function primitive(w) {
  for(let d=1; d<=w.length; d++)
    if(w.length%d===0 && w.every((a,i)=>a===w[(i+d)%w.length])) return d;
}
function history(w){
  for(let k=1;k<=w.length;k++){
    const labels=new Set(w.map((_,i)=>Array.from({length:k},(_,j)=>w[(i+j)%w.length]).join(",")));
    if(labels.size===w.length) return k;
  }
}
function exhaustivePhases(words,q){
  const n=q**words.length, used=new Uint32Array(n);
  let orbits=0,records=0;
  const phases=[];
  function visit(site,step){
    if(site===words.length){
      const marker=++orbits;
      for(let t=0;t<n;t++){
        let target=0;
        for(let j=0;j<words.length;j++) target=target*q+words[j][(t+phases[j])%words[j].length];
        assert.notEqual(used[target],marker);
        used[target]=marker;
      }
      records+=n;
      return;
    }
    const size=words[site].length, choices=gcd(step,size);
    for(let j=0;j<choices;j++){ phases[site]=j; visit(site+1,step/choices*size); }
  }
  visit(0,1);
  assert.equal(records,words.reduce((k,w)=>k*w.length,1));
  return {relative_phases:orbits,settings_checked:records};
}
function timeGroup(n){
  const ds=Array.from({length:n-1},(_,i)=>i+1).filter(d=>n%d===0);
  const order=[],unused=new Set(Array.from({length:n},(_,i)=>i));
  let permutations=0,group=0;
  function next(){
    if(order.length===n){
      permutations++;
      const blocks=ds.every(d=>order.every((v,i)=>v%d===order[(i+d)%n]%d));
      const distances=order.every((v,i)=>order.every((u,j)=>gcd(Math.abs(v-u),n)===gcd(Math.abs(i-j),n)));
      assert.equal(blocks,distances);
      if(blocks) group++;
      return;
    }
    for(const v of Array.from(unused)){order.push(v);unused.delete(v);next();unused.add(v);order.pop();}
  }
  next();return {n,permutations,group};
}
function necklaces(n,q){
  const count=Array(q).fill(0),prefix=[],list=[];
  function gen(){
    if(prefix.length===n){
      const s=prefix.join("");
      if(prefix.every((_,j)=>s<=s.slice(j)+s.slice(0,j))) list.push([...prefix]);
      return;
    }
    for(let v=0;v<q;v++) if(count[v]<n/q){count[v]++;prefix.push(v);gen();prefix.pop();count[v]--;}
  }
  gen();return list;
}
function smallFamilies(alphabets){
  const n=alphabets.reduce((a,b)=>a*b,1);
  const lists=alphabets.map(q=>necklaces(n,q));
  const exact=Array.from({length:n-1},(_,j)=>gcd(j+1,n));
  const divisors=[...new Set(exact)];
  const profiles=lists.map(list=>list.map(w=>Array.from({length:n-1},(_,j)=>w.every((v,i)=>v!==w[(i+j+1)%n]))));
  let tested=0,tight=0;
  function choose(picked){
    const s=picked.length;
    if(s<lists.length){ for(let i=0;i<lists[s].length;i++)choose([...picked,i]);return; }
    tested++;
    const siteProfiles=picked.map((i,j)=>profiles[j][i]);
    const byOffset=exact.every((_,h)=>siteProfiles.some(p=>p[h]));
    const byDivisor=divisors.every(d=>siteProfiles.some(p=>exact.every((v,h)=>v!==d||p[h])));
    assert.equal(byOffset,byDivisor);
    if(byOffset)tight++;
  }
  choose([]);return {alphabets,rotation_representatives:lists.map(l=>l.length),tested,tight};
}
function alternatingTernary() {
  const permutations = [[0,1,2], [0,2,1], [1,0,2], [1,2,0], [2,0,1], [2,1,0]];
  const options = permutations.map((_,i) => i);
  const wrap = permutations.map(column =>
    permutations.findIndex(candidate => candidate.every((digit,row) => digit === column[(row+1)%3]))
  );
  // At a column boundary all three rows start on the same parity, since each row has 18 symbols.
  function tripleMask(first,second,last) {
    let mask = 0;
    for (let row=0; row<3; row++) {
      const code = 9*permutations[first][row]+3*permutations[second][row]+permutations[last][row];
      mask |= 1 << code;
    }
    return mask;
  }
  const triples = options.map(a => options.map(b => options.map(c => tripleMask(a,b,c))));
  const columns = [0];
  const usedTriples = [0,0];
  let tested = 0;
  function append(position) {
    if (position===20) return columns.slice(0,18);
    const candidates = position<18 ? options : [wrap[columns[position-18]]];
    const parity = position%2;
    for (const candidate of candidates) {
      tested++;
      const mask = position<2 ? 0 : triples[columns[position-2]][columns[position-1]][candidate];
      if (usedTriples[parity] & mask) continue;
      columns.push(candidate);
      usedTriples[parity] |= mask;
      const solution = append(position+1);
      if (solution) return solution;
      columns.pop();
      usedTriples[parity] ^= mask;
    }
    return null;
  }
  const col = append(1);
  const word = col ? [0,1,2].flatMap(row => col.map(i => permutations[i][row])).join("") : null;
  return {tested,col,word};
}
const examples={};
for(const [key,rep] of Object.entries(certificates)){
  assert.deepEqual(rep.words.map(primitive),rep.periods);
  assert.deepEqual(rep.words.map(history),rep.histories);
  assert.equal(Math.max(...rep.histories),rep.locality);
  const q=rep.primes[0]*rep.primes[1];
  for(const w of rep.words) assert(w.every(a=>Number.isInteger(a)&&a>=0&&a<q));
  if(q===6) examples[key]=exhaustivePhases(rep.words,q);
}
const wrapped=alternatingTernary();
assert.equal(certificates["2x3^3"].words[0].map(x=>Math.floor(x/2)).join(""),wrapped.word);
for(let j=0;j<18;j++)assert.equal(new Set([0,1,2].map(a=>wrapped.word[18*a+j])).size,3);
const small=[[2,2],[2,3],[2,2,2],[3,3]].map(smallFamilies);
const groups=[2,3,4,5,6,7,8,9].map(timeGroup);
assert.deepEqual(groups.map(g=>g.group),[2,6,8,120,12,5040,128,1296]);
console.log(JSON.stringify({examples,wrapped,small,groups},null,2));
