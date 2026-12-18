"use strict";
// Check all phase classes directly from the supplied clocks. No clock generator is imported.
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");
const data = JSON.parse(fs.readFileSync(path.join(__dirname,"cyclic_clocks.json"),"utf8").replace(/^\uFEFF/,""));
const words = data.words, roles = ["A","B","C","D"];
const lengths = [162,144,216,12], memories = [3,3,3,2];
for (let i=0;i<4;i++) {
  const w=words[roles[i]], n=lengths[i];
  assert.equal(w.length,n);
  assert.deepEqual([...new Set(w)].sort(),[0,1,2,3,4,5]);
  assert(w.every(x=>Number.isInteger(x) && x>=0 && x<6));
  assert.equal(data.periods[roles[i]],n);
  let k=0;
  for(let j=1;j<=3;j++) {
    const starts=new Set(w.map((_,i)=>Array.from({length:j},(_,l)=>w[(i+l)%n]).join("")));
    if(starts.size===n) {k=j;break;}
  }
  assert.equal(k,memories[i]);assert.equal(data.minimum_histories[roles[i]],k);
}
const steps=[["D","trit",1,3],["A","bit",3,6],["D","bit",2,4],["B","trit",12,36],
             ["C","whole",36,216],["B","bit",72,144],["A","trit",27,81]];
assert.deepEqual(steps,data.fibers);
const proj=(x,p)=>p==="trit"?Math.floor(x/2):p==="bit"?x%2:x;
const fiberCounts=[];
for(const [role,part,small,large] of steps) {
  const w=words[role], target=large/small;
  assert(w.every((x,t)=>proj(x,part)===proj(w[(t+large)%w.length],part)));
  for(let a=0;a<small;a++) {
    const fiber=Array.from({length:target},(_,i)=>proj(w[a+small*i],part)).sort();
    assert.deepEqual(fiber,Array.from({length:target},(_,i)=>i));
  }
  fiberCounts.push(small);
}
// Normalize A's origin, then use multiples of 162 to set B's origin modulo 18.
// No nontrivial global rotation remains once these two origins have been fixed.
const repeated=roles.map((r,i)=>Int8Array.from({length:1296+lengths[i]},(_,j)=>words[r][j%lengths[i]]));
const [wa,wb,wc,wd]=repeated, stamp=new Int32Array(1296);
let phases=0;
for(let b=0;b<18;b++) for(let c=0;c<216;c++) for(let d=0;d<12;d++){
  phases++;
  for(let t=0;t<1296;t++) {
    const code=216*wa[t]+36*wb[t+b]+6*wc[t+c]+wd[t+d];
    if(stamp[code]===phases)throw new Error("repeated joint setting at phases "+[0,b,c,d]+" and time "+t);
    stamp[code]=phases;
  }
}
assert.equal(phases,46656);
console.log(JSON.stringify({minimum_histories:memories,primitive_periods:lengths,
  fibers_per_step:fiberCounts,relative_phases:phases,joint_settings_checked:1296*phases,
  all_four_histories_unique:true},null,2));
